# Kernel: restart and adaptive time steps

**Status**: plan (2026-12-29). R1 and R2 are written (2026-12-30), and the controller of R3 as
`AdaptiveTimeStepping`; the rest is not. It details step 4 of the
[kernel roadmap](KERNEL_MODEL_SIMULATION_SPLIT.md#roadmap), oriented by two needs: restart a
simulation, and adapt the time step. Written from a reading of the sources at `0e5b47be3` (branch
`feature/kernel_split_adaptive_hybrid`). What was *measured* is in [Two experiments](#experiments); names of new
functions are proposals.

Contents:

- [Summary](#summary)
- [Where the state is, and who synchronizes it](#state)
- [Two experiments](#experiments)
- [What depends on the time step](#h)
- [Design: one list of the state per class](#list)
- [Design: accept or reject a step](#reject)
- [Design: choice of the step](#strategies)
- [Design: snapshot and restart file](#snapshot)
- [Stages](#stages)
- [Points needing care](#care)
- [Defects found on the way](#defects)
- [Decisions to take](#decisions)

<a name="summary"></a>
## Summary

1. The current state (q, v, x, y, lambda) **stays in the dynamical systems (DS) and the
   interactions**. It is the only copy: the user has nothing to synchronize.
2. **The history does not have to move to the simulation** for these two needs. Until
   `nextStep()`, the memories hold the state at the beginning of the step: they are what is
   needed to reject a step. The former step 4 (history and levels in the simulation) becomes an
   optional clean-up, last in the list.
3. The first work is a **correction**: a variable time step gives wrong results today for the
   linear systems, because W is computed once with the first h.
4. Then, in order: reject a step, choose the step, snapshot in memory, restart file.

| Stage | Content | Gives | Changes the API? |
|---|---|---|---|
| R1 | Every operator that depends on h follows h | correct variable steps | no |
| R2 | One list of the state per class; reject a step; set the next h | manual step control | additions |
| R3 | Controller based on failures and on the motion | adaptive steps | additions |
| R4 | Snapshot in memory | step doubling, trial computations | additions |
| R5 | Restart file, contacts included | restart | additions, HDF5 format |
| R6 (optional) | History and levels in the simulation graph | cleaner model, two schemes interleaved | **yes** |

<a name="state"></a>
## Where the state is, and who synchronizes it

| Data | Owner | Role in a rejected step | Role in a restart |
|---|---|---|---|
| q, v, x, r, p, acceleration, forces | DS | put back from the memory | saved |
| `qMemory`, `velocityMemory`, `totalForcesMemory`, `pMemory`, `twistMemory`, `dotqMemory`, `wrenchMemory`, `xMemory`, `rMemory` | DS | source of the values put back | saved |
| stress, plastic strain and their memories | `SolidLinearTIDS` | same | saved |
| y, lambda and their memories | interaction | recomputed / put back | saved (contacts: see [below](#contacts)) |
| internal variables (damage) and their previous values | interaction | put back | saved, cannot be recomputed |
| H, G, contact frames, T(q), M(q), forces at the current state | relation, DS | recomputed | recomputed |
| W, LU, work vectors | graph of the simulation | recomputed if h changes | recomputed |
| scheme data kept from step to step (acceleration-like vector of `NewMarkAlphaOSI`) | graph of the simulation | excluded at first | saved, later |
| `_z`, `_w` | one-step problem | starting point only | saved for a bitwise restart |
| starting point of the plasticity solver (`_warm_start`) | `fem::Plasticity` | starting point only | not saved (keys are addresses) |
| k, t_k, h, list of events | `EventsManager` | t_{k+1} changed | saved |
| internal state of the controllers (PID errors, SMC index, delays) | `control` | none: they act at events, once per accepted step | not saved at first |
| contact manifolds, link to the interactions | Bullet | kept | rebuilt by the detection |

**The solver does not work on the DSs.** The one-step problem gathers its data in contiguous
vectors (each interaction has its `absolute_position` in the graph of the simulation), numerics
works on `_z` and `_w`, and `LinearOSNS::postCompute` copies `_z` into `lambda(level)`; the
integrator then computes p, v and q in the DS. This copy, once per solve, is the only
synchronization. It exists today and does not change.

**For the user**, `ds.q()`, `ds.velocity()`, `inter.y(0)`, `inter.lambda(1)` and the numpy views
on them stay valid through a rejected step, a restored snapshot and a restart, since values are
copied into the existing vectors, never replaced by new ones. This is a rule of the design, to be
tested.

### The course of a step

```
computeOneStep()   initialize(): sync of the graphs, contact detection at q_k
                   newtonSolve(): y_k and H at q_k, index sets, W, solve, q_{k+1}, v_{k+1}
                   -> DSs hold k+1, memories still hold k         <- a step can be rejected here
nextStep()         TimeDiscretisationEvent::process: swapInMemory (memories hold k+1), k <- k+1
```

`TimeSteppingCombinedProjection::updateAndSwapAllOutput` already restarts a step this way, with
its own list of DS types: a precedent, and a duplicate to remove.

<a name="experiments"></a>
## Two experiments

Program `/scratch/vincent/claude/kernel_refactor/step4/step.cpp` (Mac, Release build, sources of
`0e5b47be3`, `MoreauJeanOSI`, `LagrangianLinearTIDS`).

**A. Variable step, linear oscillator** (m = 1, k = 100, theta = 1/2), against the exact
recurrence of the theta-method. Steps of 0.01 and 0.02, changed every 20 steps, given to
`TimeDiscretisation(std::vector<double>)`:

| Steps | max error on q |
|---|---|
| constant, 0.01 | 1.1e-15 |
| variable | **6.6e-2** |

The variable step is accepted without a message and the result is wrong. The residual uses the
new h, W keeps the first one.

**B. Rejected step**: two masses and a spring, one contact with impact, h = 2e-3, 1500 steps, 616
of them with a nonzero contact impulse. Each step is computed, q and v are put back from the
memories, and the step is computed again with the same h:

| Newton option | computed twice, with q and v put back | computed twice, nothing put back |
|---|---|---|
| linear | **bitwise identical** to the normal run | differs (max 13) |
| `NONLINEAR` | **bitwise identical** | differs (max 13) |

So the memories are enough in this case. Not tested: bodies in 3D, contact detection, friction,
the FEM, cohesion, a different h at the second computation.

<a name="h"></a>
## What depends on the time step

| Code | Computed | When h changes today |
|---|---|---|
| `MoreauJeanOSI`, `MoreauJeanGOSI`, nonlinear DS | W, LU | recomputed at each Newton iteration: correct |
| same, linear DS (dense, diagonal, sparse) | W once, in `initializeIterationMatrix` | **wrong** (experiment A) |
| `EulerMoreauOSI`, time-invariant DS | W once; recomputed by `prepareNewtonIteration`, not called with the option `LINEAR` or an all-linear model | to be tested |
| `SchatzmanPaoliOSI` | W once, and formula of the scheme for a constant h | **wrong**, W and scheme |
| `MoreauJeanBilbaoOSI` | iteration matrix once, when initialized | to be tested |
| `fem::MoreauJeanOSI`, `fem::MoreauJeanGOSI` | W with h theta B^T blocks | to be tested; the condensation of the plasticity problem depends on W and H |
| `ZeroOrderHoldOSI` | Ad, Bd by `MatrixIntegrator`, constant if `TimeDiscretisation::hConst()` | **wrong**: `MatrixIntegrator` works on a copy of the discretisation, and the copy is declared constant |
| `NewMarkAlphaOSI`, linear DS | W once | Newton loop slower or diverging, even with a constant discretisation: an impact splits the step |
| `LinearOSNS` | M (Delassus) assembled at each step | correct (an earlier version of this note said that M was kept: wrong) |
| `MLCPProjectOnConstraints` | M kept while the index sets do not change | **wrong** if h changes alone |
| `fem::nonsmooth_formulations::Plasticity` | W, H, q, b and the condensation kept (no contact) | **wrong** |
| compliance term D / h, cohesive terms c h | at each step | the first uses `timeStep()`, the second `currentTimeStep()` |

`Simulation::timeStep()` is `nextTime() - startingTime()`; `currentTimeStep()` is the step k of
the discretisation. They must be the same thing in a simulation without control events: a single
source is needed (`timeStep()`).

**Correction (R1).** The graph of the simulation keeps, with W, the h used to compute it. At the
beginning of a step, a W with another h is recomputed, and the one-step problems are told
(`setHasBeenUpdated(false)`).

The comparison needs care: with a constant step, `nextTime() - startingTime()` changes by some
round-off from step to step. An exact comparison would factorize W at each step, and change the
last digits of every reference. `hConst()` cannot be used: events of the control or impacts split
the steps of a constant discretisation. So W is computed again when h differs by more than
1e-10 h plus the round-off on the times (16 epsilon |t|).

<a name="list"></a>
## Design: one list of the state per class

Saving in memory, putting back, taking a snapshot and writing a file need the same list of
vectors. Today `initMemory` and `swapInMemory` repeat it in each class, and the combined
projection has a third version. A vector forgotten in one of them is a silent error. So each
class gives its list **once**:

```cpp
// DynamicalSystem, overridden by each class which calls its base class first
virtual void visitState(StateVisitor& v);

void LagrangianDS::visitState(StateVisitor& v) {
  v.vector("q", state_q_[0], &qMemory_);
  v.vector("velocity", state_q_[1], &velocityMemory_);
  v.vector("total_forces", totalForces_, &totalForcesMemory_);
  v.vector("p0", p_[0], &pMemory_[0]);  // ... p1, p2
}
```

Four visitors use it: `CommitState` (the present `swapInMemory`), `RollbackState` (current value
<- latest value of the memory, then `updateStateOperators()`, for example T(q) of the Newton-Euler
systems), `SaveState`, `LoadState`. `Interaction` has the same function for y, lambda and the
internal variables.

`swapInMemory()` remains, implemented with the first visitor: the user code and the tests do not
change, and the bitwise comparison of the trajectories checks that each list is complete.

<a name="reject"></a>
## Design: accept or reject a step

```cpp
class Simulation {
  /** Length of the next step (before computeOneStep). Refused if a step is computed and not
      accepted, or if t_k + h goes beyond the next event of another kind. */
  void setNextTimeStep(double h);
};
class TimeStepping {
  /** Put back the state at t_k; the next computeOneStep() starts again from it with h. */
  void rejectStep(double h);
  bool stepSucceeded() const;  // Newton converged and one-step solver ok
};
```

A loop written by the user, in C++ or in python:

```python
while s.hasNextEvent():
    s.computeOneStep()
    while not s.stepSucceeded() and s.timeStep() > h_min:
        s.rejectStep(s.timeStep() / 2)
        s.computeOneStep()
    s.nextStep()
```

**Time.** `EventsManager` creates the events k, k+1 and k+2 from t0 + k h or from a vector fixed in
advance. A new `TimeDiscretisation` with a controlled step stores t_k and h, and creates one event
ahead only. `rejectStep` moves the event k+1. The events of sensors and actuators keep their own
discretisation: a step ends at the next of them at the latest. h must be larger than the smallest
gap between two events (100 ticks of 1e-16).

**What `rejectStep` does:**

1. `RollbackState` on the DSs and the interactions;
2. the event k+1 is moved to t_k + h;
3. the next `computeOneStep()` **does not run the contact detection again**: the set of contacts
   depends on q_k, not on h, and a second detection could add points to the manifolds of Bullet;
4. y_k, H, index sets, W: recomputed by the normal course of the step.

**Restrictions at first** (an exception with a clear message): `NONLINEAR_FULL` (contacts updated
inside the Newton loop), `SchatzmanPaoliOSI` (two-step scheme), `NewMarkAlphaOSI`, `EventDriven`
(CVODE has its own step control), D1Minus, combined projection until it uses the same function.
Supported: `MoreauJeanOSI`, `MoreauJeanGOSI`, direct projection, `EulerMoreauOSI`, then the FEM.

<a name="strategies"></a>
## Design: choice of the step

**Detailed plan: [ADAPTIVE_TIME_STEPPING.md](ADAPTIVE_TIME_STEPPING.md)**, a class
`AdaptiveTimeStepping` which would replace the `StepController` below.

A small class, `StepController`, called after each computed step: it answers *accept* or *reject*,
and gives the next h. The user can write one, in python too.

**S1, failures** (R3, default). Reject if Newton did not converge or the solver failed: h <- h/2,
down to `h_min`, then the behaviour of today (warning, step accepted) or an exception, chosen by
the user. After n successes in a row (n = 10): h <- min(2h, h_max). Powers of two times a basic
step: few different values of h, so few factorizations for the linear systems.

**S2, motion** (R3, optional). Bounds that a person can choose: displacement per step |v| h <= a
length (a fraction of the smallest body, against tunnelling), **violation of the constraints**
smaller than a tolerance. The scheme is of order 0 at an impact, so this is the natural measure
there: penetration at the end of the step, *and* gap |y_k| at the beginning of the step where a
contact closes (y p = 0 violated). The penetration alone misses the impacts activated too early;
measured on a bouncing ball in
[TIME_STEPPING_SCHEMES.md](TIME_STEPPING_SCHEMES.md#step-choice-impacts).

**S3, error estimate** (R4, optional). One step h compared with two steps h/2, **on q only**:

- the velocity jumps at the impacts. When the computed impact times differ, the error on v stays
  of the order of the jump whatever h: an estimate on v would send h to `h_min` at each impact.
- over a step with an impact, the error on q is of the order of h; without impact, h^2 or
  smaller. The usual formula for the next h needs the order: a fixed factor (1/2, 2) is more robust.
- cost: three solves for two half steps kept, so 1.5 times the cost of the fine step; two states at
  hand, hence the snapshot of R4.

Further reading on step adaptation for the nonsmooth time-stepping schemes: Studer, Leine and
Glocker (IJNME, 2008, step size adjustment and extrapolation); Acary (APNUM, 2012, higher order
event-capturing schemes). *References quoted from memory: to be checked before publication.*

**What adaptive steps cost for the scheme.** The energy behaviour of the theta-method with
theta = 1/2 is known for a constant step; frequent changes of h can make the energy drift. This is
the reason for n successes before an increase, and for a test on the energy.

**Outputs.** With a variable step, "every n steps" is no longer "every dt". `mechanics_run.py` gets
`output_dt`, and the controller ends a step at the output times. The places using the number of
steps must be reviewed: `_k0 = 1 + int(t0 / h)`, `kT`, `output_frequency`, the backup.

<a name="snapshot"></a>
## Design: snapshot and restart file

```cpp
auto s = simulation->saveState();     // SimulationState: values only, no pointer to the model
simulation->restoreState(*s);         // copies into the existing vectors
```

**Principle: the script builds the model, the file gives the state.** The restart file contains
neither the relations, nor the laws, nor user functions: the user runs the same script, which
builds the same model, then the state is loaded. This avoids the boost serialization of `io`, whose
generated headers are out of date, and python functions cannot be saved anyway.

`SimulationState`: version of the format, t_k, k, h, state of the controller; for each DS, by
number, the named vectors of `visitState`; for each interaction, a key and its vectors; `_z` and
`_w`. A DS missing, in excess, or with another size: an exception naming it, never a partial load.

<a name="contacts"></a>
### Contacts

| Interactions | Key | Restored |
|---|---|---|
| created by the user (joints, fixed supports) | number, sizes checked | all |
| contacts, snapshot in memory, same set of contacts | the interaction | all |
| contacts, from a file | pair of bodies and nearest contact point in the frame of the first body | lambda (starting point of the solver) and internal variables |

The detection at q_k creates the contacts again. Bullet accumulates up to four points per pair over
several steps, so the set after a restart can differ from the set before. Two consequences:

- **with contact detection, the restart is not bitwise**: the trajectory is a valid one, which can
  move away from the first after some time, as in any system with many contacts;
- a contact **with damage** and no match in the new set is an error by default: its history is lost.

A snapshot in memory taken before contacts disappear has the same difficulty. First version: an
exception if the set has changed since the snapshot. For S3, the detection must then stay frozen
between the snapshot and the choice: the two half steps use the contacts of q_k.

### Levels of restart

| Level | Content | Result |
|---|---|---|
| today, "cold restart" of `mechanics_run.py` | position and velocity at the last **output** step | lost: contact impulses, forces of the previous step, damage, plastic strain |
| 1 | state of the DSs and of the interactions of the user | bitwise without contact detection |
| 2 | and lambda, internal variables of the contacts | as good as the scheme, not bitwise |

### File

HDF5, `<name>_restart.hdf5`, option `restart_frequency` (time or steps). Written under a temporary
name and then renamed, two generations kept: an interruption during the writing never destroys the
only good file. `run(restart=True)` uses it if it is there, otherwise the cold restart of today with
a message saying what is lost. The kernel gives the `SimulationState`; `io` writes it, so that the
kernel does not depend on HDF5.

**Cost** (*estimate*): 26 values per rigid body in 3D (q, v, dq/dt, wrench), about 200 bytes, twice
with the memory; about 100 bytes per contact. For 100 000 bodies and 400 000 contacts: about 80 MB.
A rejected step costs no memory: the memories exist.

<a name="stages"></a>
## Stages

Each one can be merged alone. For all: the trajectories of `TimeSteppingSchemesTest`, the Bullet
runs and the C++ tutorials stay **bitwise identical** when the new functions are not used.

### R1: the operators follow h

- h stored with W in `DynamicalSystemProperties`; recomputed in `MoreauJeanOSI`, `EulerMoreauOSI`,
  `MoreauJeanBilbaoOSI`, the FEM integrators; exception in `SchatzmanPaoliOSI` for a variable step.
- M of the one-step problems, condensation of the plasticity problems: updated with W.
- `currentTimeStep()` replaced in the one-step problems by `integrationTimeStep()`: the step of the
  discretisation (same bits as today), unless an event splits it.
- Copy constructor of `TimeDiscretisation`.
- State: written on `main` (branch `fix/variable_time_step`), documented in
  `TIME_STEPPING_SCHEMES.md#variable-step`; to be ported to this branch.
- **Accepted when**: experiment A at round-off for each integrator and storage (dense, diagonal,
  sparse), with and without contact; same for an RLCD circuit; an elastic and a plastic FEM case
  with h changed once, against a run started from that instant.

### R2: reject a step

- `visitState` for each DS class and `Interaction`; `swapInMemory`, the combined projection and
  `rejectStep` use it.
- Discretisation with a controlled step, `setNextTimeStep`, `rejectStep`, `stepSucceeded`, python.
- **Accepted when**: experiment B on all supported cases of `TimeSteppingSchemesTest`, a Bullet
  case, a cohesive case and a FEM case: (a) rejected and computed again with the same h =
  bitwise identical; (b) rejected with h/2 = run where h/2 was given from the start, bitwise.
  The numpy views are still valid afterwards.

### R3: controller

- S1 and S2, statistics (accepted, rejected, smallest h), options in `mechanics_run.py`, `output_dt`.
- **Accepted when**: a case where Newton fails with the constant step runs to the end; a constant
  step given to the controller gives the present trajectory bitwise; the energy of the oscillator
  and of a bouncing ball stays within a bound to be fixed on a first run; outputs at the requested
  times.

### R4: snapshot in memory

- `SimulationState`, `saveState`, `restoreState`, S3.
- **Accepted when**: save at step k, 50 steps, restore, 50 steps: bitwise identical, on the cases of
  R2 with a fixed set of contacts; clear exception if the set changed.

### R5: restart file

- Writing and reading in `io`, contact matching, options in `mechanics_run.py`, documentation for
  the user: what is saved, what the script must rebuild.
- **Accepted when**: 100 steps against 50 + restart in a new process + 50: bitwise without contact
  detection; with Bullet, a stack at rest stays at rest, with the number of solver iterations at the
  first step close to the one before the stop; damage and plastic strain unchanged by the
  restart; an interrupted writing leaves a usable file.

### R6 (optional): history and levels in the simulation

The memories become properties of the graph of the simulation, and `ds.qMemory()` becomes
`simulation.history(ds).q(k)`. It is useful for two *different* schemes interleaved on one model,
and for the clarity of the model. About 90 lines read or write the memories outside the model
classes (integrators, FEM, control, MBTB, bindings). With `visitState`, R2 prepares it: the list is
in one place. **Recommendation: not now.**

<a name="care"></a>
## Points needing care

- **State outside the kernel.** The user functions and the python hooks with their own state are not
  put back. Rule to document: external forces and laws depend on (t, q, v) only; hooks run once per
  accepted step.
- **Births and deaths of bodies** in `mechanics_run.py` happen before the step: they are kept by a
  rejected step (same t_k). After a restart, the script must rebuild the bodies alive at t_k.
- **Bullet**: calling the detection twice at the same q_k is avoided in R2; whether it changes the
  manifolds has not been tested.
- **Internal variables**: the laws compute the new damage from the previous value
  (`internalVariables_k`), so a repeated step should not accumulate. To be tested in R2.
- **`resetAllLambda`** sets lambda to zero at the beginning of each step; the starting point of the
  solver comes from the memory of lambda. An all-linear model with fixed contacts keeps `_z`: this
  is why it is saved.
- **Several integrators in one simulation**: one h for all.

<a name="defects"></a>
## Defects found on the way

1. Variable step and linear systems: wrong results without a message (experiment A). Fixed by R1.
2. Copy constructor of `TimeDiscretisation` (fixed by R1): it copied the functions `timeStep`
   and `getTk`, which hold the address of the *original* object (dangling if it is destroyed), and
   did not copy `gmp_is_on_` and `step_is_constant_`.
3. `TimeDiscretisation(std::vector)` must contain instants after the final time, because the events
   are created ahead; not documented.
4. `mechanics_run.py`, option `explode_computeOneStep_in_python`: the warning for the other
   simulation classes uses `self._time_stepping_clasimu`, which does not exist.
Defects 5 to 9 are fixed on `fix/variable_time_step` (2026-12-29), with tests; details in
`TIME_STEPPING_SCHEMES.md#newmark-alpha` and `#diagonal-constant-b` of that branch.

5. `NewMarkAlphaOSI::computeResidu`, linear DS: `hasStiffnessMatrix() * q` (a bool) instead of
   `K q`. Fixed.
6. `NewMarkAlphaOSI::computeFreeOutput`: nothing was computed for a linear relation
   (`LagrangianLinearTIR`), without a message; the impacts were ignored. Fixed.
7. `EventDriven` + `NewMarkAlphaOSI`, impact of a unit mass (linear DS, e = 1): velocity 15.7
   instead of 1.0 after the impact. The impact problem used W instead of the mass, and a
   right-hand side in h/gamma' without the restitution. Fixed, with two errors of the same path: free
   acceleration of the problem at the acceleration level, initial acceleration of the dense output.
8. `MatrixIntegrator`: a constant b of the DS was kept in the system integrated for Ad, so
   `ZeroOrderHoldOSI` was wrong as soon as b was constant and not zero. Fixed.
9. `MoreauJeanOSI`, `LagrangianLinearDiagonalDS`: wrong v_free, and impulse ignored in the
   velocity. Fixed, with the Delassus block of a contact between two such systems (`LinearOSNS`).
10. `LagrangianLinearDiagonalDS::setMassMatrix(C)` and `setDampingMatrix(C)` (one argument) are
    declared but not defined: link error. Not fixed.
11. `NewMarkAlphaOSI::prediction` sets a_n to the acceleration at each step, instead of the recursion
    of the generalized-alpha method. Not fixed (changes the results of the scheme).

<a name="decisions"></a>
## Decisions to take

1. **Order**: R1, R2, R3, then R4, R5? If the restart matters more, R1, R2 (`visitState` only), R5
   without S3 is possible. *Proposal: the order of the table.*
2. **R6**: left out for now? *Proposal: yes.*
3. **Restart with Bullet, not bitwise**: acceptable? The alternative, saving the manifolds of
   Bullet, ties the file to its version. *Proposal: accept.*
4. **At `h_min` and still failing**: warning and step accepted (as today), or exception?
   *Proposal: exception by default in adaptive mode, option for the other.*
5. **Default bounds of S2**: active or not? *Proposal: not active, they depend on the problem.*
6. **R1 as a separate correction** on `main`, before the rest: it is a wrong result today.
   *Proposal: yes.*
