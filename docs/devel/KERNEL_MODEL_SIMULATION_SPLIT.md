# Kernel: separating the model graph from the simulation graphs

**Status: step 3 done (stages 0 to 4)** (2026-12-28); steps 1 and 2 of the
[roadmap](#roadmap) are done on the branch `feature/kernel_split_adaptive_hybrid` (see
[TIME_STEPPING_SCHEMES.md](TIME_STEPPING_SCHEMES.md#operators)). Written from a reading of the sources at
`e82e6cfcf` (branch `features/FEM_contact_python`); line numbers refer to that commit. The
memory and time figures are measured (see [Cost](#cost)); everything marked *estimate* is not.

The kernel is designed around a separation of modeling (`kernel/src/modeling`) and simulation
(`kernel/src/simulation`). This page reviews how far the code follows it, then details one step
of the clean-up: splitting `Topology`, so that the `NonSmoothDynamicalSystem` (NSDS) owns only
the graph of the model and each `Simulation` owns its topology: graphs and work data.

Contents:

- [Review: where the separation stands](#review)
- [Overall roadmap](#roadmap)
- [Why split `Topology`](#why)
- [Target design](#target)
- [Synchronization through the changelog](#sync)
- [Stages](#stages)
- [Call sites to migrate](#call-sites)
- [Points needing care](#care)
- [Defects found on the way](#defects)
- [Validation](#validation)
- [Cost](#cost)
- [What the split does not give](#limits)
- [Open decisions](#decisions)

<a name="review"></a>
## Review: where the separation stands

What works:

- `modeling/` includes simulation headers in one class only, `NonSmoothDynamicalSystem`
  (`Topology.hpp`, `SimulationGraphs.hpp`). No dynamical system (DS), relation or nonsmooth law
  calls an integrator (OSI) or a one-step nonsmooth problem (OSNS).
- The data of the schemes (iteration matrices, LU factors, work vectors) are graph properties,
  not members of the modeling classes: a deliberate choice, explained in `SimulationGraphs.hpp`.
- The physics does not depend on the scheme: neither the time step nor theta appears in a DS or
  a relation.

What does not:

1. **The model owns simulation storage** (solved by step 3). `NonSmoothDynamicalSystem` created a
   `simulation::Topology` (`NonSmoothDynamicalSystem.cpp:28`) holding the model graph, the index
   sets, the OSI of each DS and its W. Subject of this page.
2. **The model holds the discrete state.** `SiconosMemory`, `swapInMemory`, `LUMass` are in the
   DSs and interactions; the OSI changes the levels of an interaction and calls `reset()`, which
   reallocates y and lambda (`OneStepIntegrator.cpp:124`).
3. **The simulation depends on concrete types** (mostly solved by steps 1 and 2). About 60 lines of casts or type tests in
   `MoreauJeanOSI.cpp`; the OSNSs switch on the OSI type (`OneStepNSProblem::getOSIMatrix`,
   `LinearOSNS::computeDiagonalInteractionBlock`); `CvodeOSI` and D1Minus compare OSNS pointers
   to know which problem is solved; the kernel tests `StressLinearTIR`, a relation of the FEM
   (`MoreauJeanOSI.cpp:1781`).
4. **Concepts without a clear home.** One `_NSLEffectOnFreeOutput` visitor per OSI for the impact
   laws; the cohesive term added by overwriting lambda[1] in `MoreauJeanOSI::updateInput`.

<a name="roadmap"></a>
## Overall roadmap

| Step | Content | Risk |
|---|---|---|
| 1 (done) | The OSI provides its operators to the OSNS (`applyInverseIterationMatrix(ds, X)`, input scaling, compliance term): no more tests on the OSI type in the OSNSs | modest |
| 2 (done) | Common operator interface of the second-order DSs (`addMassTimes`, `addForces`, `assembleIterationMatrix(cM, cC, cK)`): merges most branches of `MoreauJeanOSI`, makes the FEM solid an ordinary DS | medium |
| 3 (done) | Split `Topology` (this page) | medium, wide |
| 4 (started) | Restart and adaptive time steps: variable step, rejection of a step and `AdaptiveTimeStepping` (violation of the constraints, optional comparison with two half steps) written, restart planned, see [KERNEL_RESTART_ADAPTIVE_STEPS.md](KERNEL_RESTART_ADAPTIVE_STEPS.md). They do not need the history (`SiconosMemory`) and the levels to move to the simulation, which becomes optional | medium; the optional part is high and touches the Python API |
| 5 (design) | Formulas of the integrators as standalone functions, with `MoreauJeanOSI` as example, see [KERNEL_INTEGRATOR_FUNCTIONS.md](KERNEL_INTEGRATOR_FUNCTIONS.md) | low to medium, in stages |

Step 3 does not depend on steps 1 and 2. Full purity is not a goal: nonsmooth laws and schemes
are coupled mathematically (a Newton impact law does not mean the same thing at the position and
at the velocity level). The aim is one explicit place for that coupling.

<a name="why"></a>
## Why split `Topology`

`Topology` mixes three things: the structure of the model (which interaction links which DSs),
the state of a simulation (index sets, `hasChanged`, OSI assignment) and work storage (W,
blocks, work vectors). Consequences:

- `modeling/` cannot be compiled without `simulation/`;
- two simulations cannot safely use the same NSDS, even one after the other: one slot for the OSI
  of a DS, one set of index sets, one W;
- the lifetime of the work data is that of the model, not of the simulation.

<a name="target"></a>
## Target design

```cpp
namespace siconos::modeling {

class NonSmoothDynamicalSystem {
  std::shared_ptr<ModelGraph> _dsGraph;  // vertices: DSs, edges: interactions
  std::unordered_map<const Interaction*, Link> _links;  // edge, revision of the link, name
  std::deque<Change> _changeLog;
  // NO edges between interactions, NO index set, NO OSI, NO matrix
};
}  // namespace siconos::modeling

namespace siconos::simulation {

class Topology {  // owned by Simulation, one per simulation
  std::shared_ptr<NonSmoothDynamicalSystem> _model;
  size_t _revision;                                      // of the model, applied
  std::shared_ptr<DynamicalSystemsGraph> _dsGraph;       // OSI, W, work vectors
  std::vector<std::shared_ptr<InteractionsGraph>> _indexSets;  // I0, I1, ...
 public:
  void sync();  // see below
};
}  // namespace siconos::simulation
```

The model is one graph: the DSs and the interactions that link them. What depends on a
simulation is its topology: I0 is the line graph of the graph of the model, so it belongs to the
simulation. An edge of the model graph carries which DS is the source, which one the target, their
positions and `forControl` (`linkProperties(inter)`). The edges are stored in the order of their
insertion, which `sync` gives to I0: otherwise the order of the contacts, hence the last digits of
the results, would change.

Where the content of `Topology` and of the graph properties goes:

| Today | Owner after the split |
|---|---|
| DS/interaction links, `source`, `target`, `source_pos`, `target_pos` | model (copied in the simulation graph by `sync`) |
| `name`, `groupId`, searches by name/number | model |
| `forControl`, `B`, `L`, `u`, `eVector`, `plugin*` | model (control data, set by actuators and observers before the simulation), read by the `ExtraAdditionalTerms` in the model graph |
| `tmpXdot`, `jacgx` | simulation (work arrays) |
| index sets of level > 0, `hasChanged`, `symmetric`, `_interactionEdges` | simulation |
| `osi_`, `osi1`, `osi2` | simulation |
| `iterationMatrix*`, `LUW`, `block`, `upper_block`, `lower_block`, `blockProj*` | simulation |
| `workVectors`, `workMatrices`, `workBlockVectors`, `absolute_position*` | simulation |
| `Ad`, `AdInt`, `Ld`, `Bd` (ZOH) | `ZeroOrderHoldOSI` (`Ad`, `AdInt`, `Bd` of the control interaction), `ControlZOHAdditionalTerms` (`Bd`, `Ld` of the actuators and observers) |
| `numberOfConstraints` | model, computed at each call ([defects](#defects)) |

### Why a second graph and not side tables

The alternative is one shared graph and tables (DS -> work data) in the simulation. Rejected:
about 400 lines access `properties(...)`, and all of them would change, with a table lookup in the
inner loops. With a second graph of the *same type*, the loops of the OSIs and OSNSs only change
the way they obtain the graph. The price is [memory](#cost), small as long as the model graph has
no edges between interactions.

<a name="sync"></a>
## Synchronization through the changelog

The NSDS records its changes (`changeLog()`), numbered by its `revision()`: `changeLog()[k]` leads
to the revision `changeLogStart() + k + 1`. `Topology::sync()` applies to the graphs of the
simulation the changes made since the revision it knows. It does nothing if there are none.

| Change | Action on the simulation graphs |
|---|---|
| `addDynamicalSystem` | add the vertex, DS to initialize; nothing if the DS has left the model since |
| `rmDynamicalSystem` | remove its interactions from every level, then the vertex |
| `addInteraction` | remove the former link from every level if there is one, add the edge and the vertex of I0, interaction to initialize. If the interaction has been removed or linked again *since* (`linkRevision(inter)` differs from the revision of the change), only remove the former link |
| `rmInteraction` | remove from I0 and from the graph of the DSs; the levels > 0 are left to `updateIndexSet` ([why](#care)) |
| `setControlProperty` | copy `forControl` |
| `clearTopology` | empty the graphs |

Any insertion or removal sets `hasChanged`. The replay in order gives I0 the order of the
interactions of the model, hence the same order of the contacts in the OSNS and the same NSGS
sweeps as before.

- **No DSs in the log.** `addInteraction` records the interaction only. The revision of the link,
  kept by the model, tells if the change is still the current one; its DSs are then those of the
  model. The intermediate states between two syncs are skipped: they need no initialization.
- **Log cleared** (`clearNSDSChangeLog()`, called at each step by `mechanics_run.py`). A simulation
  whose revision is older than the log, a new one for instance, compares its graphs with the model:
  what is not in the model, or has been linked after its revision, is removed; what is missing is
  added. The integrators already set are kept. The order of the interactions is still the one of the
  model; that of the DSs differs if a DS has been removed and inserted again.
- **Graph and initialization are two things.** `sync` records the objects inserted; the simulation
  takes them when it initializes them (`takeNewDynamicalSystems()`, `takeNewInteractions()`), once
  each and only if they are still there.

The graphs are filled when the simulation is constructed, then updated by `Simulation::initialize()`,
called at each step:

```
initializeOSIAssociations()   // sync; edges of I0 if an OSNS needs them, before any level > 0
                              // is filled; integrators declared with associate()
initializeIndexSets()
applyNSDSChangelogForDS()     // sync; initialize the new DSs, default OSI if none
updateWorldFromDS()
updateInteractions()          // the InteractionManager changes the MODEL
initializeNSDSChangelog()     // sync; initialize the new interactions, update the index sets
firstInitialize()
```

These functions are called one by one by `mechanics_run.py` and `initializeNSDSChangelog()` in the
Newton loop of `TimeStepping` (`NONLINEAR_FULL`): each of them calls `sync` itself.

Between a change of the model and the next `sync`, the graphs of the simulation are out of date.
Rule: code that runs in that window (collision managers, `InteractionManager`, user scripts)
reads the model only. The pointers `dSG(0)` and `indexSet(0)` remain valid as long as the
simulation: the graphs are updated in place.

<a name="stages"></a>
## Stages

Each stage can be merged alone, with the [validation](#validation) passing.

### Stage 0: safety net (done)

- Fix the mixed descriptors of `TimeStepping.cpp:249` ([below](#care)).
- Save full-precision reference trajectories of `TimeSteppingSchemesTest`
  (`SICONOS_TEST_DUMP_TRAJECTORIES=1`) and of a case with contacts created and removed (Bullet).
- Fix the [defects](#defects) in separate commits, before the baseline if they change results.

### Stage 1: access point, no change of behaviour (done)

The simulations, the integrators, the one-step problems, `ProjectionOnConstraintsTools`,
`OccTimeStepping` and `MBTB_internalTool.cpp` get the graphs from one accessor of the simulation
(`Simulation::graphs()` at this stage, `Simulation::topology()` since stage 2), including where
they used `nonSmoothDynamicalSystem()->dynamicalSystems()`. The collision managers and the control
component use the model, on purpose. Checked: the 73 trajectories of `TimeSteppingSchemesTest` and
two Bullet runs (boxes and spheres, births and deaths, `MoreauJeanOSI` and `MoreauJeanGOSI`) are
bitwise unchanged.

- Classify each use outside the kernel as *model* or *simulation* (table [below](#call-sites)).
- Remove `Simulation`-side accesses through the NSDS, so that stage 2 only changes the accessor.

<a name="stage2"></a>
### Stage 2: index sets and flags in the simulation (done)

`Topology` belongs to the simulation (`Simulation::topology()`). It stores the index sets of
level > 0, `hasChanged` and `symmetric`, assigns the integrators (`setOSI`), and gives access to the
graphs of the model. The NSDS has no `Topology` any more: its two graphs, `dynamicalSystems()` and
`interactions()` (I0), are attributes, and the functions of the former `Topology` on the model
(names, searches, `numberOfConstraints`, edges between interactions) are functions of the NSDS.

- The model no longer sets `hasChanged` when a system or an interaction is added or removed:
  `Simulation::initializeNSDSChangelog` does it when it reads the change in the changelog.
- A new simulation of a model starts with I0 only, and `setNonSmoothDynamicalSystemPtr` removes
  the sets of the former model. Two simulations of the same model have their own index sets, but
  still share the integrators and the iteration matrices, properties of the model graphs.
- `MechanicsIO::domains` has a python binding (it was missing: the option `output_domains` of
  `mechanics_run.py` could not work).

**API break**, for the user code (C++ with `->`, python with `.`):

| Before | After |
|---|---|
| `nsds->topology()->dSG(0)` | `nsds->dynamicalSystems()` |
| `nsds->topology()->indexSet0()`, `indexSet(0)` | `simulation->indexSet(0)` (stage 3) |
| `nsds.topology().getDynamicalSystem(name)`, `getInteraction(name)` | `nsds.dynamicalSystem(name)`, `nsds.interaction(name)` |
| `nsds->topology()->numberOfConstraints()`, `setName`, `interactionsForDS`... | same functions of the NSDS |
| `nsds.topology().indexSet(i)`, i > 0 | `simulation.indexSet(i)` |
| `nsds.topology().indexSetsSize()`, `numberOfIndexSet()` | `simulation.indexSetsSize()` |
| `nsds.topology().numberOfInvolvedDS(i)` | C++ `simulation->topology().numberOfInvolvedDS(i)`, python `simulation.numberOfInvolvedDS(i)` |
| `nsds->topology()->hasChanged()` | `simulation->topology().hasChanged()` |
| `nsds->setSymmetric(b)` | `simulation->setSymmetric(b)`, before the first initialization |
| `MechanicsIO`: `contactPoints(nsds, i)`, `contactInfo`, `contactContactWork`, `contactInternalVariables`, `domains` | same functions with the simulation as first argument |

`nsds->topology()` does not compile any more; in python it raises an error that names the
replacements.

Checked: the trajectories of `TimeSteppingSchemesTest` and the two Bullet runs of stage 1 are
bitwise unchanged; tests `indexSetsOfTheSimulation` and `NonSmoothDynamicalSystemTest`.

*Useful stopping point*: the index sets are out of the model; only the OSI, W and the work data
remain on the model graph.

<a name="stage3"></a>
### Stage 3: the simulation has its own level 0 (done)

`Topology` stores its own graph of the DSs and I0, with all the simulation data (OSI, W, blocks, work
vectors), updated by [`sync`](#sync). The NSDS keeps the graph of the DSs only.

- `hasInteractionEdges()` and `buildInteractionEdges()` are functions of `Topology`: the model has no
  edges between interactions.
- `ExtraAdditionalTerms` (control) read the control data (`B`, `L`, `u`, `eVector`, plugins) in the
  graph of the model and store the work data in the graph of the simulation (`modelVertex()`).
  They are not copied: an actuator may be initialized after the integrator.
- `link` inserts the DSs in the model if they are not there (before, they were in the graph but not
  in the changelog, hence without integrator).
- The optional properties of a DS (name, control data, `groupId`) are erased when it is removed:
  they are stored by descriptor, an address that may be reused.
- `removeInteraction` and `removeDynamicalSystem` throw if the object is not in the model.
- The names of the interactions are in the NSDS, no longer a property of `InteractionsGraph`.

**API break**, for the user code:

| Before (stage 2) | After |
|---|---|
| `nsds->interactions()`, a graph | `simulation->indexSet(0)` for the graph; `nsds->interactions()` is a `std::vector` (list in python), in the order of insertion |
| `graph->properties(vd).source`, on the graph of the model | `nsds->linkProperties(inter).source` |
| `nsds->dynamicalSystems()->properties(vd).osi()`, `iterationMatrix`, `workVectors` | same properties of `simulation->topology().dSG(0)`; they are empty in the graph of the model |
| `nsds->buildInteractionEdges()`, `hasInteractionEdges()` | same functions of `simulation->topology()` |
| `nsds->changeLog().begin()`, `clearChangeLogTo(iterator)` | `nsds->revision()`, `clearChangeLogTo(revision)` |
| `nsds->updateGraphIndices()` | removed |

Code that compiled with `auto interactions = nsds->interactions();` followed by graph functions no
longer compiles; there is no silent change, except for the properties of the simulation read in the
graph of the model. An interaction linked after the construction of the simulation appears in
`simulation->indexSet(0)` at the next `initialize()`, no longer at once.

Checked on the Mac: 216 tests in Release, 42 tests of the kernel, control, mechanics and io with
assertions and ASAN; the 74 trajectories of `TimeSteppingSchemesTest` and two Bullet runs are bitwise
identical to stage 2. Of the 149 C++ tutorials outside OCC and Mechanisms, 121 write identical files
(short runs). Four are not reproducible from one run to the next, at stage 2 already: the two LZB
chains of balls, `BuckledBouquetins`, and `shear_wall` (1 run out of 12 at stage 2). Not compared:
20 that the comparison script does not build, 2 stopped by its time limit, 2 without output file.
Not checked: Linux, the OCC and MBTB code (compiled only), the python tutorials.

<a name="stage4"></a>
### Stage 4: clean-up (done)

- The graph of the model has its own type, `ModelGraph` (`modeling/ModelGraph.hpp`). Its edges carry
  `LinkProperties` (source, target, positions, `forControl`), its vertices nothing but the optional
  properties: name, `groupId`, control data. `DynamicalSystemsGraph` keeps the simulation data and
  loses these optional properties: reading a property in the wrong graph, or passing the wrong
  graph, no longer compiles.
- The discretized matrices of the zero-order hold are no longer properties of a graph. `Ad`, `AdInt`
  and the `Bd` of the control interaction belong to `ZeroOrderHoldOSI`; the `Bd` and `Ld` of the
  actuators and observers to `ControlZOHAdditionalTerms`. The two `Bd` had the same storage: the
  second one built replaced the first. A DS initialized again gets new matrices (it was an error).
- No simulation header in `modeling/`. The target `kernel-modeling-alone` (built with the tests)
  compiles the sources of `modeling/` without `src/simulation` in the include directories.
- `computeInteractionJacobians(time, indexSet)` moves from the NSDS to `Simulation`: an index set is
  a simulation object.
- Serialization: the headers of io were already out of date and not built; not updated.

The new types showed a defect of stage 3: `ControlManager::initialize` gave the graph of the model
to `ExtraAdditionalTerms::init`, which expects the one of the simulation. A simulation initialized
before its control manager then failed at the first step (`testPIDZOHControlInitializedLast`).

**API break**, for the user code:

| Before (stage 3) | After |
|---|---|
| `DynamicalSystemsGraph::VIterator` and other types, on `nsds->dynamicalSystems()` | `ModelGraph::VIterator` |
| `InteractionProperties` returned by `nsds->linkProperties(inter)` | `LinkProperties`, same fields |
| `nsds->computeInteractionJacobians(t, indexSet)` | `simulation->computeInteractionJacobians(t, indexSet)` |
| `graph.Ad`, `graph.Bd` | `zoh->Ad(ds)`, `zoh->Bd(ds)` |
| `zoh->Bd(ds)` for the input of an actuator | exception: only for a control interaction |

Checked on the Mac, against stage 3: 216 tests in Release, 42 tests of the kernel, control, mechanics
and io with assertions and ASAN; the 74 trajectories of `TimeSteppingSchemesTest` and two Bullet runs
bitwise identical; 124 of the 149 C++ tutorials write identical files. The others are those of
[stage 3](#stage3): not reproducible, not built by the comparison script, or without output.
Not checked: Linux, the OCC and MBTB code (compiled only), the python tutorials.

<a name="call-sites"></a>
## Call sites to migrate

Lines containing `topology()` (`grep -rc`, 2026-12-27):

| File(s) | Lines | Needs |
|---|---|---|
| `Simulation.cpp`, `EventDriven.cpp` | 18 + 18 | simulation |
| `TimeSteppingDirectProjection.cpp`, `TimeSteppingCombinedProjection.cpp` | 14 + 14 | simulation |
| `TimeStepping.cpp`, `TimeSteppingD1Minus.cpp` | 9 + 8 | simulation |
| OSIs: `OneStepIntegrator` 4, `EulerMoreau` 4, `D1Minus*` 4 + 4, `ZeroOrderHold` 3, `MoreauJean` 1 | 20 | simulation |
| OSNSs: `GlobalFrictionContact` 4, `MultipleImpact` 4, `GlobalRollingFrictionContact` 3, `LinearOSNS` 2, `OneStepNSProblem` 2, `FrictionContact` 2, `RollingFrictionContact` 2, `GenericMechanical` 1, `CohesiveFrictionContact` 1 | 21 | simulation (`numberOfConstraints`: model) |
| `SpaceFilter.cpp`, `SiconosBulletCollisionManager.cpp` | 8 + 1 | model |
| `InteractionManager.cpp` (`groupId`) | - | model |
| control: `ControlSimulation` 6, `ControlZOHSimulation` 2, `ControlCvodeSimulation` 2, observers 4, `ControlManager`, `Actuator`, `CommonSMC` 1 each | 17 | model |
| `MechanicsIO.cpp` | 14 | index sets: simulation; DSs: model |
| `io/src/test/KernelTest.cpp`, `NonSmoothDynamicalSystemTest.cpp` | 2 + 9 | tests, `testInteractionEdges` moves to the simulation |
| mechanisms (`MBTB_*`) | 4 | `indexSet(1)`: simulation |
| `mechanics_run.py` | 13 | `indexSetsSize`: simulation; `getDynamicalSystem`, `getInteraction`: model |
| `friction_contact_trace.py` | 2 | simulation |
| FEM (`FEM-*.cpp`) | - | get the graphs through the OSNS/OSI; check after stage 1 |

Tutorials: 25 files use `topology()` (`BulletBouncingBox`, `JointsTests*`, `ColumnOfBeads`,
`ChainOfBalls`, `RockingBlock`, `Pendulum`, `RollingFriction`, `BouncingBallTS-Vkernel*`...); not
all of them use index sets. The vkernel examples and backend (Maurice) need a coordinated change.

<a name="care"></a>
## Points needing care

- **Descriptors are not shared between graphs.** They are pointers (`listS`).
  `TimeStepping::updateIndexSet` called `indexSet1->properties(*ui0)` with a descriptor of
  `indexSet0` (fixed in stage 0): it worked only because the two graphs have the same type. A descriptor of the model graph used on a simulation graph would
  compile (the descriptors come from a common proxy type) and read or write the wrong object.
  Always go through `descriptor(object)`; an assert in debug (`bundle(vd)` belongs to this graph)
  would catch the errors.
- **Properties are copied to the upper levels** by `copy_vertex`: the shared pointers are shared
  between I0 and I1, the scalars (`absolute_position`) are not. Unchanged by the split.
- **Edges of I0 before I1**: `Topology::buildInteractionEdges` throws if a level > 0 is not empty.
- **Interactions removed from the model but still in I1**: `TimeStepping::updateIndexSet` resets
  `hasChanged`, then sets it if it finds in I1 an interaction which is not in I0 any more. `sync`
  must therefore leave a removed interaction in I1, otherwise the OSNS would not see the change. It
  purges all the levels only when the index sets are updated and `hasChanged` is set right after
  (DS removed, interaction linked again: its properties in I1 would be those of the former link).
  `EventDriven` and `TimeSteppingD1Minus` only look at the interactions of I0: an interaction
  removed during such a simulation remains in I1 and I2, as before the split (open).
- **`OccTimeStepping`** and other classes derived from the simulation outside the kernel.
- **Removal of a DS with a current W**: the work data disappear with the vertex, as today.

<a name="defects"></a>
## Defects found on the way

Found by reading.

- `LinearOSNS.cpp:455`: for `LagrangianLinearDiagonalDS` or `MoreauJeanBilbaoOSI`, the diagonal
  block is assigned (`=`) in the loop over the two DSs where the general branch accumulates
  (`+=`). For an interaction between two such DSs the contribution of the first one is lost, and
  the block D set before the loop is overwritten. **Fixed** by step 1 (test
  `diagonalSystemMoreauJean`).
- `Topology::_numberOfConstraints` is increased by `link` and never decreased on removal: the
  default `_maxSize` of an OSNS created after removals was too large. **Fixed**: computed from the
  interactions present.
- `Simulation::setNonSmoothDynamicalSystemPtr` (`Simulation.hpp:323`) takes the changelog position
  from the *old* NSDS before replacing it. Harmless only if both are the same object. **Fixed**
  (test `beadsReplacedModelMoreauJean`).
- `friction_contact_trace.py` calls `topology().numberOfInvolvedDS`, and a code string of
  `mechanics_run.py:746` calls `numberOfConstraints`: neither was in the pybind11 bindings of
  `Topology`. **Fixed**.
- The searches by name threw `map::at: key not found` as soon as one DS or interaction had no
  name, and so did `name()` for an object without name. **Fixed** in stage 2.
- No use found for `DynamicalSystem::DSWorkVectorId`, no caller for
  `NonSmoothLaw::isActiveAtLevel`.

<a name="validation"></a>
## Validation

- `TimeSteppingSchemesTest`: trajectories **bitwise identical** before and after each stage, on the
  same machine and build type, not only within the 1e-8 of the references.
- Full ctest on the Mac, then the Linux devmode build (warnings) and the tutorials.
- New tests:
  - random sequences of add/remove/relink/clear on an NSDS; after `sync`, the simulation graph has
    the same objects, in the same order, as one built from scratch (`testTopologyRandomChanges`);
  - interaction added and removed between two syncs, changelog cleared, then a new simulation
    created (`testTopologySync`);
  - two simulations, with different OSIs, run one after the other on the same NSDS with a reset
    of the state: same results as with two NSDSs (`beadsTwoSimulationsOfTheSameModel`).
- Performance: memory and time per step before and after stage 3, on the pile of spheres of
  [Cost](#cost); not measured on Chute or RockFall.

<a name="cost"></a>
## Cost

Stages 1 and 2 move existing data: no measurable cost expected. Stage 3 adds a second graph. Measured
before and after it with `/scratch/vincent/claude/graph_split/bench.cpp` (Mac arm64, Release; cubic
pile of 19 683 spheres, 57 591 active frictional contacts, `MoreauJeanOSI`, `FrictionContact` with
NSGS, `NM_SPARSE_BLOCK`; heap size in use; 5 alternated runs, machine almost idle).

| | Stage 2 | Stage 3 |
|---|---|---|
| memory, model and simulation | 660 MB, 11.46 kB per contact | 689 MB, 11.96 kB per contact (+4.3 %) |
| time step, 1 NSGS iteration, same contacts | 11.5-12.2 us per contact | 11.2-11.8 us per contact |

The time of a step does not change measurably. `sync` alone, when contacts are replaced (removed
from the model and linked again) between two steps; share of a step of 0.66 s:

| Contacts replaced | `sync` | Share | with the edges between interactions | Share |
|---|---|---|---|---|
| none | 1.6 ns | 0 | 1.6 ns | 0 |
| 1 % | 1.5 ms | 0.2 % | 8.2 ms | 1.3 % |
| 10 % | 4.8 ms | 0.7 % | 17 ms | 2.6 % |
| 100 % | 42 ms | 6.4 % | 106 ms | 16 % |

These steps have no contact detection, one Newton iteration and one NSGS iteration (24 us per
contact with 100 iterations): the shares should be lower in real runs. It is not all additional
cost: at stage 2 the model updated I0 and its edges itself.

Stage 4, same benchmark: 680 MB, 11.80 kB per contact, 3 % more than stage 2. The time of a step does not
change measurably (11.4-11.8 us per contact, 11.5-12.1 at stage 3, 4 alternated runs).

The edges between interactions cost about 1.5 kB per contact in *each* index set, a quarter of the
memory here with I0 and I1. The `REDUCED_DIRECT` assembly does not need them: making it the default
when possible (see `TODO.md`) would save several times the cost of the split.

To rebuild the benchmark against the installed libraries, `-include SiconosConfig.h` is mandatory:
it defines `SICONOS_USE_MAP_FOR_HASH`, which changes the layout of the graphs (without it the
program runs and gives wrong sizes).

<a name="limits"></a>
## What the split does not give

Two simulations can use the same model *one after the other*, after a reset of the state. They
cannot be *interleaved*: q, v, y, lambda, the memories and the levels of the interactions stay in
the model objects (step 4 of the [roadmap](#roadmap)).

<a name="decisions"></a>
## Open decisions

1. **API break at stage 2**: accepted (2026-12-28), see [stage 2](#stage2).
2. **How far to go**: stages 3 and 4 done (2026-12-28).
3. **Control data** (`B`, `L`, `u`, `eVector`): on the model graph (done at stage 3); they could
   still move to the control component.
4. **Interactions in the model graph**: only the DS graph, whose edges are the interactions
   (decided 2026-12-28); I0 is in the `Topology` of the simulation.
