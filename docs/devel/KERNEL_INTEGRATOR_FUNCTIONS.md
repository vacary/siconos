# Kernel: formulas of the integrators as standalone functions

**Status: design for review** (2026-12-29), nothing implemented. `MoreauJeanOSI` is the worked
example. Written from a reading of the sources at `dc29c58f6` (branch `feature/kernel_split_adaptive_hybrid`);
line numbers refer to that commit. Names of new types and functions are proposals. Nothing on
this page was measured, unless stated.

It completes the [kernel roadmap](KERNEL_MODEL_SIMULATION_SPLIT.md#roadmap): steps 1 and 2 gave
the integrators (OSI) and the dynamical systems (DS) clear interfaces; this page is about what
remains *inside* an integrator.

Contents:

- [Summary](#summary)
- [Why keep the classes](#classes)
- [What is in `MoreauJeanOSI` today](#today)
- [Target: three layers](#target)
- [The iteration matrix](#iteration-matrix)
- [The formulas of the dynamics](#dynamics)
- [The right-hand side of the one-step problem](#free-output)
- [What the class becomes](#class)
- [The derived integrators](#derived)
- [Stages](#stages)
- [Points needing care](#care)
- [Defects found on the way](#defects)
- [Validation](#validation)
- [Cost](#cost)
- [Decisions to take](#decisions)

<a name="summary"></a>
## Summary

1. **The classes stay.** `Simulation`, the integrators and the one-step nonsmooth problems (OSNS)
   own a real state and are chosen at run time.
2. **The formulas leave the methods.** Residual, free velocity, end of the iteration, right-hand
   side of the contact problem become functions of a namespace `moreau_jean`: everything they
   read is an argument, everything they write is an argument or the returned value. They know
   neither the graph nor the simulation.
3. **The iteration matrix W becomes a type**, which knows how it is stored and factorized.
   Today five fields of the graph and a test on the DS share this knowledge.
4. The change is made in small stages, with bitwise identical trajectories at each of them.

<a name="classes"></a>
## Why keep the classes

- **There is a state to own**: W and its factors, work vectors, index sets, events, starting
  points of the solvers. Without objects it becomes a large structure passed everywhere.
- **The choice is made at run time**, from C++ or Python: integrator, OSNS, solver.
- **The virtual calls cost nothing here**: one per system and per phase of the step, next to a
  factorization or the solution of a contact problem.

A class is a poor place for a *formula*, however. A method can read any member, the graph and
the simulation: its signature does not say what it depends on, and testing one line takes a
model, a simulation and an OSNS.

<a name="today"></a>
## What is in `MoreauJeanOSI` today

About 1800 lines (`.cpp` + `.hpp`). Step 2 already removed most of the branches on the type of
DS: the formulas are short and use the interface of `SecondOrderDS` (`addMassTimes`,
`addForces`, `assembleIterationMatrix`…). In doing so it also replaced the free functions
`moreau_jean::computeIterationMatrix_*` and `updateVelocity` of `main`: they were one function
per type of DS, a role that belongs to the DS. The functions proposed here are different: one
per *formula of the scheme*, for every DS.

What remains mixed in the methods:

| Concern                                                 | Where                                                                                                            | Belongs to                           |
|---------------------------------------------------------|------------------------------------------------------------------------------------------------------------------|--------------------------------------|
| Loop on the DSs of this OSI, access to the work vectors | 10 loops, 21 uses of `wk_ds::`                                                                                   | class                                |
| Time and step                                           | 32 lines reading the simulation                                                                                  | class, then argument                 |
| Formulas of the scheme                                  | `computeResidu`, `computeFreeState`, `computeIteration`, `updateState`                                           | functions                            |
| Storage of W: dense, diagonal, sparse                   | `updateIterationMatrix`, `solveIterationMatrix`, `inverseIterationMatrix`, `applyInverseIterationMatrix`         | type of W                            |
| Prescribed velocities                                   | `computeIterationMatrixBoundaryConditions` (two versions), `applyBoundaryConditions`, half of `computeIteration` | type of W + functions                |
| Right-hand side of the OSNS, by type of relation        | `computeFreeOutput`, `computeFreeOutputPosition`                                                                 | functions + relation                 |
| Activation of the contacts                              | `addInteractionInIndexSet`                                                                                       | function of (y, ydot, h, parameters) |

Three consequences:

- **The meaning of a stored value depends on the case.** `props.iterationMatrix` holds W, but
  W⁻¹ for the diagonal systems (`MoreauJeanOSI.cpp:344`). `MoreauJeanGOSI` multiplies by this
  matrix, and is right only because the diagonal systems take its sparse branch. The work vector
  `vfree` holds successively the residual minus the input, the free velocity, and in
  `MoreauJeanGOSI` the right-hand side q of the global problem.
- **The order of the calls is a hidden argument.** `computeFreeState` is correct only after
  `computeResidu`; the q of `MoreauJeanGOSI` is computed in one or the other, according to the
  linearity of the system.
- **Code is copied.** The residual of the nonlinear systems is written twice, in
  `MoreauJeanOSI::computeResidu` and `MoreauJeanGOSI::computeResidu`.

Errors of this kind were found on `main` in 2026-12 (branch `fix/variable_time_step`): the
impacts of `NewMarkAlphaOSI` were solved with W in place of the mass matrix, and the Delassus
block of two diagonal systems was overwritten in place of accumulated.

<a name="target"></a>
## Target: three layers

| Layer      | Form                               | Knows                                            | Does not know                         |
|------------|------------------------------------|--------------------------------------------------|---------------------------------------|
| Formulas   | functions, namespace `moreau_jean` | DS interface, vectors, `Step`, `IterationMatrix` | graph, simulation, OSNS, work vectors |
| Integrator | class `MoreauJeanOSI`              | graph, its parameters, its work data             | algebra of the scheme, storage of W   |
| Time loop  | `Simulation`                       | order of the phases, events, index sets          | formulas                              |

The data of the step are gathered in a small value type:

```cpp
namespace siconos::integrators {
/** Time step from t_k to t_{k+1} */
struct Step {
  double t_k;
  double t_kp1;
  double h() const { return t_kp1 - t_k; }
};
}
```

`theta` stays a separate argument: it is a parameter of the scheme.

**These functions are not pure.** `updateMass`, `computeForces` and `assembleIterationMatrix`
store their results in the DS. The rule is weaker, and sufficient: a function changes only its
arguments, a DS argument only through its operators, never q nor v.

<a name="iteration-matrix"></a>
## The iteration matrix

```cpp
/** W = M + h theta C + h^2 theta^2 K, with its factorization and its boundary conditions */
class IterationMatrix {
 public:
  enum class Storage { dense, diagonal, sparse };

  IterationMatrix(const modeling::SecondOrderDS& ds, Storage storage);

  /** assemble W for the current state of ds, save the columns of the prescribed velocities,
   *  remove them, then factorize (dense, diagonal) */
  void update(modeling::SecondOrderDS& ds, double time, double h, double theta);

  /** x <- W^{-1} x; throws if W is not factorized (sparse) */
  void solve(Eigen::Ref<algebra::SiconosVector> x) const;
  void solve(algebra::SiconosMatrix& X) const;

  /** out <- W x, for every storage */
  void multiply(const Eigen::Ref<const algebra::SiconosVector>& x,
                Eigen::Ref<algebra::SiconosVector> out) const;

  /** column of the unconstrained matrix, for the i-th prescribed velocity */
  auto prescribedColumn(algebra::Index i) const;

  /** time step of the last update */
  double timeStep() const;
};
```

- It replaces, in `DynamicalSystemProperties`, the fields `iterationMatrix`,
  `iterationMatrixSparse`, `iterationMatrixBoundaryConditions`, `iterationMatrixInverse` and
  `LUW`, and the field `iterationMatrixTimeStep` of `fix/variable_time_step`.
- W and W⁻¹ are never stored under the same name: "is this W or its inverse?" cannot be asked
  outside the class.
- The object stays **in the graph of the simulation**, as today: one per DS, and the OSNSs reach
  it through the OSI (`applyInverseIterationMatrix`, step 1 of the roadmap).
- The storage is an internal `std::variant` or a switch, not a class hierarchy: the list is
  closed and short.

This part alone removes the tests on `hasDiagonalOperators()` from `MoreauJeanOSI`.

<a name="dynamics"></a>
## The formulas of the dynamics

```cpp
namespace siconos::integrators::moreau_jean {

/** linear systems, for v = v_k:
 *  r = h C v_k + h^2 theta K v_k + h K q_k - h F_ext,theta */
void residual_linear(modeling::SecondOrderDS& ds, const Step& step, double theta,
                     Eigen::Ref<algebra::SiconosVector> r);

/** other systems, for the iterate v:
 *  r = M(q)(v - v_k) - h theta F(v, q(v), t_{k+1}) - h (1 - theta) F_k
 *  q_work: q(v) = q_k + h theta v + h (1 - theta) v_k */
void residual_nonlinear(modeling::SecondOrderDS& ds, const Step& step, double theta,
                        const algebra::SiconosVector& v, algebra::SiconosVector& q_work,
                        Eigen::Ref<algebra::SiconosVector> r);

/** v_free = v - W^{-1} r */
void free_velocity(const IterationMatrix& W, const Eigen::Ref<const algebra::SiconosVector>& v,
                   const Eigen::Ref<const algebra::SiconosVector>& r,
                   Eigen::Ref<algebra::SiconosVector> v_free);

/** v = v_free + W^{-1} p, p zero on the prescribed velocities */
void end_velocity(const IterationMatrix& W, const modeling::BoundaryCondition* bc,
                  const Eigen::Ref<const algebra::SiconosVector>& v_free,
                  const Eigen::Ref<const algebra::SiconosVector>& p,
                  Eigen::Ref<algebra::SiconosVector> v);
}
```

and, in the same way, `prescribe_velocities` (from `applyBoundaryConditions`) and
`boundary_reaction` (the two pieces now in `computeIteration`).

The free velocity, today (`MoreauJeanOSI.cpp:607`):

```cpp
auto& vfree = *ds_work_vectors[tools::enum_to_index(wk_ds::vfree)];
vfree = *ds_work_vectors[tools::enum_to_index(wk_ds::residu_free)];
if (!ds.isLinear()) updateIterationMatrix(nextTime, ds, props);
solveIterationMatrix(ds, props, vfree);
vfree *= -1.0;
if (ds.isLinear())
  vfree += ds.velocityMemory().getSiconosVector(0);
else
  vfree += *ds_work_vectors[tools::enum_to_index(wk_ds::v_iter)];
```

and after:

```cpp
if (!ds.isLinear()) work.W.update(ds, step.t_kp1, step.h(), _theta);
moreau_jean::free_velocity(work.W, ds.isLinear() ? v_k(ds) : work.v_iter, work.residual,
                           work.v_free);
```

The number of lines matters less than the second form: the linearization point is visible, and
`free_velocity` can be tested with a 2 × 2 matrix.

<a name="free-output"></a>
## The right-hand side of the one-step problem

`computeFreeOutput` (`MoreauJeanOSI.cpp:657`) computes, according to the relation:

| Relation | Right-hand side, before the nonsmooth law |
|---|---|
| Scleronomous, linear, Newton–Euler | H v_free |
| Rheonomous | H v_free + ∂h/∂t |
| Compliant linear | h θ C v_free + C q_k + h (1 − θ) C v_k + e |

One function per row of this table, with explicit vectors:

```cpp
void free_output(const algebra::SiconosMatrix& H, const algebra::BlockVector& v_free,
                 algebra::SiconosVector& rhs);
void free_output_compliant(const algebra::SiconosMatrix& C, const algebra::BlockVector& v_free,
                           const algebra::BlockVector& q_k, const algebra::BlockVector& v_k,
                           const algebra::SiconosVector* e, double h, double theta,
                           algebra::SiconosVector& rhs);
/** position level: h theta H v_free + h (1 - theta) H v_k + y_k */
void free_output_position(const algebra::SiconosMatrix& H, const algebra::BlockVector& v_free,
                          const algebra::BlockVector& v_k, const algebra::SiconosVector& y_k,
                          double h, double theta, algebra::SiconosVector& rhs);
```

The `const` arguments exclude the [first defect below](#defects) at compile time.

The effect of the nonsmooth law stays a **visitor**: the choice of the formula depends on the
type of the law, which is what a visitor is for. Its methods become one-line calls to functions
such as `newton_impact(e, y_k, rhs)`, which the other velocity-level schemes can share.

<a name="class"></a>
## What the class becomes

The work vectors, today a vector of pointers indexed by an `enum`, become a structure with named
and documented members:

```cpp
struct MoreauJeanWork {
  IterationMatrix W;
  algebra::SiconosVector residual;    // without the nonsmooth input
  algebra::SiconosVector v_free;
  algebra::SiconosVector v_iter;      // current Newton iterate
  algebra::SiconosVector q_work;
  algebra::SiconosVector residual_bc; // rows of the prescribed velocities
};
```

and every phase has the same form:

```cpp
void MoreauJeanOSI::computeFreeState() {
  const Step step = currentStep();
  forEachSystem([&](modeling::SecondOrderDS& ds, MoreauJeanWork& work) {
    if (!ds.isLinear()) work.W.update(ds, step.t_kp1, step.h(), _theta);
    moreau_jean::free_velocity(work.W, ds.isLinear() ? v_k(ds) : work.v_iter, work.residual,
                               work.v_free);
  });
}
```

`forEachSystem` replaces the ten copies of the loop with `checkOSI` and the cast. The class
keeps: its parameters, the allocation of the work data, the order of the calls inside a phase,
the choice linear/nonlinear, and the interface of `OneStepIntegrator`, **which does not change**.
`Simulation`, the OSNSs, the Python bindings and the user scripts are not affected.

<a name="derived"></a>
## The derived integrators

Six classes derive from `MoreauJeanOSI`. Most of them inherit to reuse code.

| Class | What it needs | With the functions |
|---|---|---|
| `MoreauJeanGOSI` | same residual, no elimination of v | calls `residual_nonlinear`; q = W v − r with `IterationMatrix::multiply` |
| `MoreauJeanDirectProjectionOSI`, `MoreauJeanCombinedProjectionOSI` | same dynamics, other index sets | unchanged: a true specialization |
| `fem::MoreauJeanOSI`, `fem::MoreauJeanGOSI` | coupled system in (v, σ), own W | own functions for the coupled system; those of the velocities shared where they are the same |
| `MBTB_MoreauJeanOSI` | the same scheme | unchanged |

The inheritance is **not** removed in this work: scripts and `dynamic_cast` may rely on it. It
only stops being the means of sharing a formula.

<a name="stages"></a>
## Stages

Each stage is one or several commits, compiles, passes the tests, and can be the last one.

| Stage | Content                                                                                                                                                                                                                                | Risk                                                      |
|-------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|-----------------------------------------------------------|
| F0    | Tests that fix the present behaviour where it is not covered (two compliant contacts on one system, θ ≠ 1/2, prescribed velocities with contact); correction of the [defects](#defects), in separate commits since they change results | low                                                       |
| F1    | `IterationMatrix`, used by `MoreauJeanOSI` and `MoreauJeanGOSI`; the old fields stay for the other integrators                                                                                                                         | medium                                                    |
| F2    | Functions of the dynamics, `Step`, `forEachSystem`; unit tests of the functions                                                                                                                                                        | low                                                       |
| F3    | Functions of the right-hand side and of the impact laws                                                                                                                                                                                | low                                                       |
| F4    | `MoreauJeanWork` in place of the `enum` of work vectors                                                                                                                                                                                | medium: used by the derived classes and through the graph |
| F5    | `fem::` integrators                                                                                                                                                                                                                    | medium                                                    |

The other integrators follow only when they are modified for another reason. Next candidate:
`NewMarkAlphaOSI`, where four formulas of different levels share the same work vectors.

**Order with the other work.** `fix/variable_time_step` changes the same functions on `main`
	(W follows h). It should be merged and ported to `feature/kernel_split_adaptive_hybrid` *before* F1. In return, F1
and F2 help the [restart and adaptive steps](KERNEL_RESTART_ADAPTIVE_STEPS.md): a step computed
from explicit arguments can be computed again with another h.

<a name="care"></a>
## Points needing care

- **Order of the operations.** Bitwise identity requires the same sequence: `x ← −x`, then
  `x += v`, is not always `x = v − x` once the compiler uses fused operations. Move the code
  first; simplify in another commit, with a tolerance.
- **State read by the DS.** `assembleIterationMatrix` evaluates the Jacobians at the state stored
  in the DS, not at `v_iter`. In the mode `NONLINEAR` the state is written only at the end of the
  loop: W is then evaluated at (q_k, v_k) at every iteration (modified Newton). The functions
  keep this behaviour, but must document it.
- **`computePosition` reads the memory of the DS.** q_k and v_k are not arguments of this
  operator: the rule "everything read is an argument" stops at the DS.
- **T(q) of the Newton–Euler systems.** `prepareNewtonIteration` computes W, *then* T, which W
  uses. The order must be kept in F1 and F2.
- **Interactions between two integrators.** The block vector `v_free` of an interaction points to
  the work vectors of its two DSs. With `MoreauJeanWork`, the pointers must target members whose
  address is stable.
- **Serialization.** The graph properties are declared to the serialization: a new type in the
  graph needs its own declaration.

<a name="defects"></a>
## Defects found on the way

Found by reading, **not confirmed by a test**; not corrected.

1. **The velocity of the system is scaled in place.** For the compliant relation
   (`MoreauJeanOSI.cpp:740`) and at the position level for the Lagrangian relations (`:807`,
   cohesive contacts), the term h (1 − θ) H v_k is computed with
   `*ds_vars[q1] *= (1 - _theta) * h`. `ds_vars[q1]` is a view on `ds.velocity()`
   (`LagrangianR.cpp:43`), not a copy. With one interaction per system and one iteration there is
   no effect, since `updateState` rewrites the velocity. A second interaction of the same system,
   or a second Newton iteration, should read a velocity scaled once more. The Newton–Euler
   branch was corrected (`:835`, "original version that is bugged"), the other two were not.
2. **W is assembled and factorized twice per Newton iteration** for the nonlinear systems: in
   `prepareNewtonIteration` (`:629`), then in `computeFreeState` (`:610`), without a change of q
   or v between the two. The second one is needed only in the mode `LINEAR`, where
   `prepareNewtonIteration` is not called. Cost only, except for T(q) (see above).

<a name="validation"></a>
## Validation

- Trajectories of `TimeSteppingSchemesTest` (`SICONOS_TEST_DUMP_TRAJECTORIES=1`) **bitwise
  identical** before and after each stage, on the same machine and compiler. The corrections of
  F0 are compared with a tolerance, and explained.
- Unit tests of the functions, on systems of size 1 or 2 with a solution computed by hand, in the
  existing test class; no simulation is created.
- `IterationMatrix`: `solve` then `multiply` gives back the vector, for the storages that are
  factorized; the same system in dense and diagonal storage gives the same result.
- Full test suite, address sanitizer, Linux build with the strict warnings, mechanics examples of
  the tutorials.

<a name="cost"></a>
## Cost

- **Time**: no change expected. The functions receive references and allocate nothing; there is one
  more direct call per system and phase. Removing the second factorization (defect 2) is a gain
  for the nonlinear systems, to be measured.
- **Memory**: no change. `IterationMatrix` holds what the graph holds today.
- **Work**: the main cost is the review. F1 to F3 mostly move code.
- **API**: user scripts are not affected. C++ classes that derive from `MoreauJeanOSI` and use its
  protected methods or `wk_ds` must be adapted at F1 and F4.

<a name="decisions"></a>
## Decisions to take

1. **Where are the functions declared?** Proposed: an internal header
   `MoreauJeanFormulas.hpp`, not part of the public interface, so that signatures can still
   change.
2. **How far?** Proposed: F0 to F3, then stop and judge. F4 is mostly comfort; F5 depends on the
   work planned on the FEM.
3. **Evaluation point of W** in the mode `NONLINEAR`: keep (q_k, v_k), or evaluate at the current
   iterate for a full Newton? It changes the convergence, not the solution. Proposed: keep, and
   study it separately.
4. **Should `computePosition` receive q_k and v_k?** It would make the step independent of the
   memory of the DS, which is useful to compute a step again. It changes the operator interface
   of step 2. Proposed: decide with stage R2 of the restart plan.
