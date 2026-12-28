# Kernel: separating the model graph from the simulation graphs

**Status: stages 0, 1 and 2 of step 3 done, stages 3 and 4 not started** (2026-12-28); steps 1 and 2 of the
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

1. **The model owns simulation storage.** `NonSmoothDynamicalSystem` creates a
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
| **3** | **Split `Topology` (this page)** | medium, wide |
| 4 | Move the history (`SiconosMemory`) and the levels to the simulation; only if several interleaved simulations, restart or adaptive steps need it | high, touches the Python API |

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

class NonSmoothDynamicalSystem {  // owns the graph of the model directly, no Topology
  std::shared_ptr<DynamicalSystemsGraph> _dsGraph;  // vertices: DSs, edges: interactions
  // insertDynamicalSystem, removeDynamicalSystem, link, removeInteraction
  // names, groupId, search by name or number
  // interactionsForDS, interactionsForPairOfDS, dynamicalSystemsForInteraction
  // control data: B, L, u, eVector, pluginB, pluginL, pluginU, pluginJacgx
  // NO edges between interactions, NO index set, NO OSI, NO matrix
};
}  // namespace siconos::modeling

namespace siconos::simulation {

class Topology {  // owned by Simulation, one per simulation
  std::shared_ptr<DynamicalSystemsGraph> _dsg;           // same type as today
  std::vector<std::shared_ptr<InteractionsGraph>> _ig;   // I0, I1, ...
  bool _hasChanged{true}, _symmetric{false}, _interactionEdges{false};

 public:
  void sync(const modeling::NonSmoothDynamicalSystem& nsds);  // see below
  // indexSet(i), indexSetsSize, resize, setOSI, buildInteractionEdges, hasChanged, ...
};
}  // namespace siconos::simulation
```

The model is one graph: the DSs and the interactions that link them. What depends on a
simulation is its topology: I0 is the line graph of the graph of the model, so it goes to the
simulation as well (stage 3). An edge of `_dsGraph` must then carry what only the vertices of I0
know today: which DS is the source, which one the target, and their positions
(`source`, `target`, `source_pos`, `target_pos`); and `sync` must give I0 the insertion order of
the interactions, otherwise the results change in the last digits.

Where the content of `Topology` and of the graph properties goes:

| Today | Owner after the split |
|---|---|
| DS/interaction links, `source`, `target`, `source_pos`, `target_pos` | model (copied in the simulation graph by `sync`) |
| `name`, `groupId`, searches by name/number | model |
| `forControl`, `B`, `L`, `u`, `eVector`, `plugin*` | model (control data, set by actuators and observers before the simulation) |
| `tmpXdot`, `jacgx` | simulation (work arrays); to check with the control component |
| index sets of level > 0, `hasChanged`, `symmetric`, `_interactionEdges` | simulation |
| `osi_`, `osi1`, `osi2` | simulation |
| `iterationMatrix*`, `LUW`, `block`, `upper_block`, `lower_block`, `blockProj*` | simulation |
| `workVectors`, `workMatrices`, `workBlockVectors`, `absolute_position*` | simulation |
| `Ad`, `AdInt`, `Ld`, `Bd` (ZOH) | `ZeroOrderHoldOSI` |
| `numberOfConstraints` | model, computed or updated on removal ([defects](#defects)) |

### Why a second graph and not side tables

The alternative is one shared graph and tables (DS -> work data) in the simulation. Rejected:
about 400 lines access `properties(...)`, and all of them would change, with a table lookup in the
inner loops. With a second graph of the *same type*, the loops of the OSIs and OSNSs only change
the way they obtain the graph. The price is [memory](#cost), small as long as the model graph has
no edges between interactions.

<a name="sync"></a>
## Synchronization through the changelog

The NSDS already records its changes (`NonSmoothDynamicalSystem::Change`) for the simulation.
`sync` replays them on the graphs of the simulation. The current changelog is not sufficient:

1. **`Change` must store the DSs.** `addInteraction` records only the interaction. If it is added
   and removed before a sync, its DSs cannot be found any more in the model graph. Add `ds1`,
   `ds2`.
2. **Replace the list iterators by a revision number.** `clearChangeLogTo` erases the beginning
   of a `std::list`, which invalidates the position of any other simulation. Each simulation
   keeps the integer revision it has applied; the NSDS keeps the oldest revision still in the log.
3. **A new simulation starts from the graph, not from the log.** Today the constructor takes
   `changeLog().begin()`: after `clearNSDSChangeLog()` (called at each step by
   `mechanics_run.py`), a second simulation would miss what was inserted before. If the revision
   of a simulation is older than the log, build from the model graph.
4. **`clearTopology` must be handled**: the simulation ignores it today.

Semantics of the replay, each change in order:

| Change | Action on the simulation graphs |
|---|---|
| `addDynamicalSystem` | `add_vertex` in `_dsg`; DS put in the list to initialize |
| `rmDynamicalSystem` | remove its interactions from every level, then the vertex; `hasChanged` |
| `addInteraction` | if already present, remove it first (as `Topology::link` does); add edge/vertex, copy the link; interaction put in the list to initialize |
| `rmInteraction` | remove from every level; remove from the list to initialize; `hasChanged` |
| `clearTopology` | clear everything |

Replaying the changes in order gives the same insertion order as today, hence the same vertex
order, hence the same order of the contacts in the OSNS and the same NSGS sweeps.

Graph replay and initialization are two different things. Today
`applyNSDSChangelogForDS` reads the log for the DSs and *restores* its position so that
`initializeNSDSChangelog` reads it again for the interactions. With `sync`, the log is read once
and the simulation keeps two lists, DSs and interactions to initialize. New order in
`Simulation::initialize()`:

```
sync()                         // graphs up to date with the model
buildInteractionEdges()        // if an OSNS needs them, before any level > 0 is filled
initializeOSIAssociations()
initializeIndexSets()
initialize the new DSs         // default OSI if none
updateWorldFromDS()
updateInteractions()           // the InteractionManager changes the MODEL
sync()                         // second call: contacts added/removed just above
initialize the new interactions, updateIndexSets, initializeOneStepNSProblem
firstInitialize()
```

Between a change of the model and the next `sync`, the graphs of the simulation are out of date.
Rule: code that runs in that window (collision managers, `InteractionManager`, user scripts)
reads the model graph only.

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

- `hasInteractionEdges()` and `buildInteractionEdges()` stay in the NSDS until stage 3: `link` needs
  them to maintain the edges of I0. `Topology::buildInteractionEdges` checks that the sets of
  level > 0 of the simulation are empty, then calls the function of the NSDS.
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
| `nsds->topology()->indexSet0()`, `indexSet(0)` | `nsds->interactions()` |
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

### Stage 3: the simulation has its own level 0

- Changelog: `ds1`/`ds2` in `Change`, revision number, rebuild from the graph.
- `Topology` stores its own I0 and DS graph, and `_interactionEdges`; the NSDS keeps the graph of the
  DSs only, with `source`, `target` and their positions on its edges.
- `Topology::sync`, the two lists of objects to initialize, new `Simulation::initialize`.
- The OSIs receive the DS graph of the simulation (`setDynamicalSystemsGraph`).
- `EventDriven::_DSG0` points to the simulation graph.
- `ControlSimulation::_DSG0`/`_IG0` point to the model graph (names, `u`, `eVector`).
- The edges between interactions are built in the simulation graph only.
- Measure memory and time ([cost](#cost)) on Chute or RockFall before merging.

### Stage 4: clean-up

- Model graph with its own light property types; new types of the return values of
  `NonSmoothDynamicalSystem::dynamicalSystems()` and `interactions()`.
- `Ad`, `AdInt`, `Ld`, `Bd` in `ZeroOrderHoldOSI`.
- No simulation include in `modeling/`; a test target compiling `modeling/` without
  `simulation/` in its include path keeps it so.
- Serialization: the headers of io are already out of date and not built; nothing to preserve.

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
- **Edges of I0 before I1**: `buildInteractionEdges` throws if a level > 0 is not empty.
- **Interactions removed from the model but still in I1**: `updateIndexSet` handles this case by
  testing `indexSet0->is_vertex`. If `sync` removes them from every level, keep the reset of the
  properties and `setHasChanged(true)`, and check the other implementations
  (`EventDriven`, `TimeSteppingD1Minus`, `TimeSteppingCombinedProjection`).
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
    the same objects, in the same order, as one built from scratch with the same sequence;
  - interaction added and removed between two syncs;
  - changelog cleared, then a new simulation created;
  - two simulations, with different OSIs, run one after the other on the same NSDS with a reset
    of the state: same results as with two NSDSs.
- Performance: memory and time per step on Chute or RockFall, before and after stage 3.

<a name="cost"></a>
## Cost

Stages 1 and 2 move existing data: no measurable cost expected. Stage 3 adds a second graph,
measured with `/scratch/vincent/claude/graph_split/bench.cpp` (Mac arm64, `-O3`; cubic pile of
19 683 spheres, 57 591 active frictional contacts, `MoreauJeanOSI`, `FrictionContact` with NSGS,
`NM_SPARSE_BLOCK`; heap size in use). A pile of 1 728 spheres gives the same figures per contact.

| Memory | Per contact | Total | Share |
|---|---|---|---|
| kernel run today, model and simulation | 11.4 kB | 658 MB | 100 % |
| second graph, no edges between interactions | 0.73 kB | 42 MB | +6.4 % |
| second graph, with the edges | 2.27 kB | 131 MB | +20 % |

The second graph of the benchmark has the full simulation properties (152 bytes per interaction,
stored twice, 168 per DS). With the light properties of stage 4: about 0.5 kB per contact, 4 %
(*estimate*).

| Time | Per contact |
|---|---|
| time step, 1 NSGS iteration | 11.8 us |
| time step, 100 NSGS iterations | 24.2 us |
| construction of the second graph, once | 0.3-0.4 us |
| removal and insertion of a contact in the second graph | 0.4 us |

Hence, relative to these steps: nothing to replay when the contacts do not change, 0.2-0.4 % when
10 % of them are replaced at each step, 2-3.5 % when all are. The steps measured have no contact
detection and one Newton iteration, so the shares should be lower in real runs. The bookkeeping of
`sync` itself is not included (not written).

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
2. **How far to go**: stop here, or continue to stages 3 and 4.
3. **Control data** (`B`, `L`, `u`, `eVector`): on the model graph (proposal), or owned by the
   control component.
4. **Interactions in the model graph**: only the DS graph, whose edges are the interactions
   (decided 2026-12-28); I0 moves to the `Topology` of the simulation in stage 3.
