# Kernel: `HybridTimeStepping` with friction and `NewtonEulerDS`

**Status**: design note of 2027-01-01 for stage H6 of [HYBRID_TIME_STEPPING.md](HYBRID_TIME_STEPPING.md). Stage H6a
(`NewtonEulerDS` without friction) is implemented: [result](#h6a). **The rest is a plan.** The measurements come from Python prototypes,
not from the kernel, except in the section on H6a. Names of new classes and functions are proposals.

Contents:

- [Summary](#summary)
- [States of a contact and events](#states)
- [Trials](#trials)
- [What must be made precise](#precise)
- [Systems with a quaternion](#quaternion)
- [Changes in the kernel](#kernel)
- [Stages](#stages)
- [Stage H6a: result](#h6a)
- [Not tried, limits](#limits)
- [Decisions to take](#decisions)

<a name="summary"></a>
## Summary

1. A closed contact *sticks* or *slides*. The changes between both are events, treated as the others: located, then enclosed in a
   critical interval integrated with Moreau's scheme and the friction problem of the user.
2. **In 2D, the order p is kept** (2 and 4 in the trials), with impacts, accumulation, sliding, sticking and restarts.
3. Two points are necessary, otherwise the order is lost or the simulation stops:
   [friction in the projection](#projection) of the velocities, and [admissible multipliers](#redundancy) for the
   redundant contacts. With friction, *a block on two corners in 2D is already redundant*.
4. **In 3D, the direction of sliding is singular when the sliding velocity vanishes.** With [shorter steps](#singular) near
   this point, the order is between 3.1 and 3.9 on the positions (p = 4), but a restart is expensive. 3D comes after 2D.
5. `NewtonEulerDS`: same Runge-Kutta (RK) methods, with `q' = T(q) v` and a normalization of the quaternion. Order 4 measured.
6. Proposed order of the work: `NewtonEulerDS` without friction, friction in 2D, then 3D.

<a name="states"></a>
## States of a contact and events

u_N and u_T: normal and tangential velocities at the contact; λ_N and λ_T: reactions; G_N and G_T: rows of the contact matrix.
In a smooth period, the state of each contact is constant:

| State | Equations in each RK stage | Event functions |
|---|---|---|
| open | λ = 0 | gap |
| sticking | G_N v' + G_N' v = 0 and G_T v' + G_T' v = 0 | μ λ_N - \|λ_T\| |
| sliding, direction s | G_N v' + G_N' v = 0 and λ_T = -μ λ_N s | λ_N, and u_T · s |

With R the rows of the constraints and C the directions of the reactions (`G_N - μ s^T G_T` for a sliding contact), the
multipliers are still the solution of a linear system, **not symmetric** if a contact slides:

    (R M^-1 C^T) x = -(R M^-1 F + R' v)

The direction s:

- *2D*: s = ±1, **constant during the step**. The equations remain smooth after the velocity has reversed, which makes the location
  of the event easy.
- *3D*: s = u_T / |u_T|, computed at each stage. If u_T is zero, or opposite to the direction s_0 at the beginning of the step, s_0 is used.
  Without the second condition, the computed velocity oscillates around zero and the event is missed: on the
  [ball](#ball), the order is lost.

When sticking ends, u_T is zero and s is not defined by the velocity. It is given by the problem on the accelerations below.

**After a critical interval**, the state of each contact is chosen in three steps:

1. closed or open: same rule as in [H2](HYBRID_TIME_STEPPING.md#h2);
2. a closed contact with |u_T| > ε slides, in the direction of u_T. Here `ε = 10 h̄ a`, with h̄ the length of the critical interval and a
   the scale of the accelerations: the change of velocity in the interval;
3. for the others, Coulomb's law on the accelerations: sticking, sliding in the direction of the tangential acceleration, or opening.

<a name="trials"></a>
## Trials

Scripts in `/scratch/vincent/claude/kernel_refactor/step4/friction/`. Explicit RK: midpoint (p = 2) and classical (p = 4). Critical
intervals of length `h^(p+1)` unless stated. Error: largest difference on q at the regular instants. In brackets, the observed order.

### Point on a plane, 2D (`t1.py`)

Spring, periodic force and variable normal force, μ = 0.2: sticking, then sliding with three reversals. Reference: same scheme with
Dormand-Prince, h = 0.0025.

| h | p = 2 | p = 4 | p = 4, h̄ = h^p | p = 4, h̄ = h^((p+1)/2) |
|---|---|---|---|---|
| 0.05 | 2.0e-2 | 9.2e-6 | 1.4e-5 | 2.8e-4 |
| 0.025 | 5.1e-3 (2.0) | 5.7e-7 (4.0) | 1.2e-6 (3.5) | 8.9e-5 (1.6) |
| 0.0125 | 1.3e-3 (2.0) | 3.6e-8 (4.0) | 7.2e-8 (4.1) | 9.7e-6 (3.2) |
| 0.00625 | 3.2e-4 (2.0) | 2.2e-9 (4.0) | 4.0e-9 (4.2) | 4.3e-6 (1.2) |

- The velocities have the same orders: there is no jump at these events.
- This absence of jump does **not** allow longer critical intervals (last column).

### Accumulation of impacts with friction (`t4.py`)

Point thrown on a plane, e = 1/2, μ = 0.3: impacts at 1, 2, 2.5..., sliding from t = 3, stop at t = 5. Exact solution. Error on x,
p = 4:

| h | friction in the projection | projection without friction |
|---|---|---|
| 0.05 | 1.3e-7 | 5.9e-4 |
| 0.025 | 4.1e-9 (5.0) | 1.5e-4 (2.0) |
| 0.0125 | 1.3e-10 (5.0) | 1.8e-5 (3.0) |
| 0.00625 | 4.0e-12 (5.0) | 4.6e-6 (2.0) |

The flights are exact, hence order 5. With h̄ = h^4, the orders are 4.0 and 2.0.

### Falling block, 2D, four corners (`t5.py`)

Dimensions 1 x 0.5, e = 1/2, μ = 0.3, initial angle 0.3 and horizontal velocity 1, T = 1.6. Reference: same scheme with Dormand-Prince,
h = 0.0025.

| h | real inertia, p = 2 | p = 4 | large inertia, p = 2 | p = 4 |
|---|---|---|---|---|
| 0.02 | 5.7e-5 | 6.4e-9 | 1.2e-4 | 2.1e-8 |
| 0.01 | 2.7e-6 (4.4) | 3.5e-10 (4.2) | 2.3e-5 (2.3) | 7.9e-10 (4.7) |
| 0.005 | 2.3e-7 (3.5) | 5.4e-12 (6.0) | 5.1e-6 (2.2) | 3.4e-11 (4.5) |

- *Real inertia*: impacts, accumulation, sliding on a corner, then sticking on two corners.
- *Large inertia*: pivoting on a corner which sticks.

### Block on two corners, gravity turning slowly (`t6.py`)

It sticks as long as tan(angle) < μ, then slides. Exact solution; sliding starts at t = 0.58291.

| Multipliers of the redundant contacts | h = 0.05 | 0.025 | 0.0125 |
|---|---|---|---|
| admissible ones are searched, p = 4 | 4.5e-9 | 2.8e-10 (4.0) | 1.8e-11 (4.0) |
| minimal norm only, as in the smooth parts of H2 | **stops at t = 0.476** | | |

<a name="ball"></a>
### Ball with a quaternion, 3D: sliding then rolling (`t3.py`, `gt3.py`)

Radius 1, μ = 0.1, initial rotation not aligned with the velocity. *Equal inertias*: exact solution, rolling starts at t = 0.639. *Different
inertias* (0.3, 0.4, 0.55): reference with Dormand-Prince and shorter steps, h = 0.005 (`fair3d.py`). p = 4, with the two conditions on s:

| h | equal inertias, constant steps | shorter steps near the stop | different inertias, constant steps | shorter steps |
|---|---|---|---|---|
| 0.1 | 5.9e-5 | 2.0e-5 | 3.2e-2 | 1.4e-5 |
| 0.05 | 3.5e-5 (0.8) | 1.4e-6 (3.8) | 1.7e-2 (0.9) | 1.6e-6 (3.1) |
| 0.025 | 5.1e-6 (2.8) | 1.0e-7 (3.7) | 1.5e-4 (6.8) | 1.1e-7 (3.8) |
| 0.0125 | 9.1e-8 (5.8) | 7.3e-9 (3.8) | 1.8e-3 (-3.6) | 7.8e-9 (3.9) |

With constant steps, up to 248 critical intervals are needed for one change of state; with shorter steps, only one.

### Point on a plane, 3D: curved sliding, stop, restart (`t2.py`, `gt2.py`)

Periodic forces in two directions, μ = 0.32, p = 4. Reference with Dormand-Prince and
shorter steps, h = 0.005 (`fair3d.py` for the constant steps).

| h | constant steps | shorter steps | RK steps | critical intervals |
|---|---|---|---|---|
| 0.05 | 3.2e-2 | 2.3e-5 | 310 | 44 |
| 0.025 | 1.5e-2 (1.1) | 1.6e-6 (3.8) | 578 | 101 |
| 0.0125 | 9.4e-3 (0.7) | 1.2e-7 (3.8) | 1106 | 235 |

Without event, 120, 240 and 480 RK steps would be enough. With a mass depending on the direction, the same forces make the point slide without any
stop: order 3.6 with shorter steps, 4.2 to 5.4 with constant steps.

<a name="precise"></a>
## What must be made precise

<a name="projection"></a>
### Friction in the projection of the velocities

At the closing, a small normal velocity ε of order sqrt(h̄) is removed by the projection. In the true motion, the neglected bounces have the
same total normal impulse as the lasting contact *plus the impulse of the projection*. This last one must therefore also produce friction:

    v <- v - M^-1 C^T (R M^-1 C^T)^-1 R v

with C instead of R on the left. Otherwise the tangential velocity keeps an error of order μ ε, that is h^(5/2) for p = 4: the order cannot
be 4. This is confirmed by the trial above. The positions are projected along the normals only, since sticking is a condition on the velocity.

<a name="redundancy"></a>
### Redundant contacts

Two corners on a line, both sticking: four multipliers for three degrees of freedom. The solution of minimal norm shares the
tangential force equally, and the less loaded corner leaves its cone although the block can stay.

**Rule**: if the multipliers of minimal norm are not admissible, there is an event only if *no* admissible multipliers give the same
accelerations. In 2D, each cone is generated by two vectors, (1, μ) and (1, -μ), and the question becomes a least-squares problem with
non-negative unknowns. It is a complementarity problem with a symmetric matrix, which `hybrid::solveComplementarity` may solve: **no new dependency**.
The non-negative least squares were checked on the two blocks (`t5n.py`, `t6n.py`): same results as with linear programming. `solveComplementarity`
itself, and its regularization 1e-12, were not tried here.

In 3D, the cones are not polyhedral: a small problem with second-order cones is necessary. Not tried.

<a name="states-accelerations"></a>
### Problem on the accelerations

Some contacts slide in a known direction, others may stick, slide or open. This mixed problem is not in `numerics`. The
prototype tries all the combinations: 4 states at most per contact in 2D, so 256 for four contacts. This is enough for a mechanism, not
for many contacts. Proposed in the kernel: start from the states of the previous step, change the contact which violates its conditions the most, and
start again; try all the combinations only if this fails, up to about six contacts; then an exception. The first method was not tried.

*Several solutions, or none*: with friction, both are possible (Painlevé). The sliding system is singular or has the wrong sign if
`W_NN - μ W_NT s <= 0`. Proposed: an exception with a clear message. If there are several solutions, the one with the most sticking contacts is taken.

<a name="singular"></a>
### 3D: sliding velocity close to zero

The direction s changes over a duration `t_s = |u_T| / (μ λ_N |W_TT|)`, which tends to zero with u_T. A RK step longer than t_s is inaccurate if the
sliding stops, and unstable if it starts. Tried, with success:

- a RK step is not longer than `t_s (h/τ)^((p-1)/(p+1))` if the sliding slows down, and than t_s otherwise;
- if `t_s < h_c = τ (h/τ)^((p+1)/2)`, a step of Moreau's scheme, of length h_c. This scheme is implicit for friction: it gives exactly u_T = 0 at a stop.

**Cost**: for the ball with equal inertias, a stop needs 16 more RK steps with h = 0.1, and 117 with h = 0.0125. At a restart, u_T grows like t², and t_s with it: the number of Moreau steps is about h^(-5/4) for p = 4 (estimate; 44,
101 and 235 measured). An implicit RK method ([H4](HYBRID_TIME_STEPPING.md#stages)) would not have this limit of stability.

With a chosen step (Dormand-Prince), the error estimate should reduce the steps near a stop by itself. Not tried.

<a name="problem-accuracy"></a>
### Accuracy of the friction problem

An error of the solver in a critical interval is an error on the velocity after the event, which remains. Its tolerance must therefore be
smaller than the error wanted: 1e-12 rather than the default value of an iterative solver. In 2D, `SICONOS_FRICTION_2D_LEMKE` and `SICONOS_FRICTION_2D_ENUM` are direct. As for
H2, a failure of the solver is an exception.

<a name="quaternion"></a>
## Systems with a quaternion

`NewtonEulerDS`: q has 7 components, the twist v has 6, and `q' = T(q) v`. Three differences with `LagrangianDS`:

1. **RK**: the derivative of q at a stage is `T(Q_i) V_i`. The quaternion is normalized at each stage and at the end of the step. Free rotation with
   inertias 1, 2, 3 around the unstable axis, h = 0.05 to 0.00625:

   | | p = 2 | p = 4 |
   |---|---|---|
   | with normalization | 1.3e-3 to 2.0e-5 (2.0) | 1.5e-6 to 3.7e-10 (4.0) |
   | without | 5.0e-3 to 8.1e-5 (2.0) | 3.9e-6 to 9.7e-10 (4.0) |

2. **Projection of the positions**: the correction is a small displacement d of dimension 6, applied with `q <- q + T(q) d` and a normalization.
3. **Derivative of the contact matrix**: the difference of `G v` along the motion moves q in the same way.

The gyroscopic term is already in `computeForces`, and the mass is constant.

*Alternative*: Runge-Kutta methods on the Lie group, with the exponential map, as `MoreauJeanOSI` does for the positions. The norm is then kept exactly, but
each stage needs a correction (derivative of the exponential). The order is the same. Not proposed.

<a name="kernel"></a>
## Changes in the kernel

| What | Where | Change |
|---|---|---|
| derivative of q | `RungeKutta.hpp`, `explicitStep` | optional function (q, v) -> q'; without it, q' = v and the same results as today. `Workspace`: derivatives of q and of v have different sizes |
| systems | `HybridTimeStepping::systems_` | `SecondOrderDS`, separate sizes and positions for q and v |
| mass | `SecondOrderDS` | `solveMass()` becomes virtual there; to be written for `NewtonEulerDS`, constant mass |
| states | `HybridTimeStepping::closed_` | state and direction for each contact; python: `contactStates()` in addition to `closedContacts()` |
| matrices | `contactMatrices()` | R and C instead of G only; W is not symmetric |
| laws | `updateSystems()` | `NewtonImpactFrictionNSL` with e_t = 0; exception otherwise |
| relations | `updateSystems()` | Lagrangian relations with 2 or 3 rows, `NewtonEuler1DR`, `NewtonEuler3DR` |
| multipliers | `lambda(1)` | normal and tangential impulses of the step |
| critical interval | `computeCriticalInterval()` | nothing: `MoreauJeanOSI` and `FrictionContact` already treat friction |

**Contact frame in 3D.** `orthoBaseFromVector` builds the tangents from the normal, and its result jumps when the z component of the normal
changes sign. For a vertical wall, round-off is enough. The difference of `G_T v` and the direction kept from the previous step would then be wrong. Each
new frame must be turned back to the previous one (rotation of 2 x 2). To be tested with a wall.

**Contact detection** (Bullet, `SpaceFilter`) remains refused. The points and the normals are constant between two detections, and the contacts appear
and disappear: the gap is not a smooth function of q, and a high order has no meaning. The user writes the gap as a function of q.

<a name="stages"></a>
## Stages

| Stage | Content | Accepted when |
|---|---|---|
| H6a (**done**) | `NewtonEulerDS`, smooth motion and contacts without friction | free rotation: orders 2 and 4; bouncing and resting solid; the Lagrangian results are unchanged **bit for bit** |
| H6b | friction in 2D, redundant contacts included | trials of this note found again; comparison with `TimeStepping` and a very small step |
| H6c | tutorial in 2D: falling block with friction | orders, balance of the impulses |
| H6d | friction in 3D, contacts not redundant | ball: exact solution; point in 3D; contact with a wall |
| H6e (separate) | 3D with redundant contacts | to be designed |

H6a and H6b are independent and useful alone. H6d is worth starting only if 3D with a high order is really needed: see decision 2.

<a name="h6a"></a>
## Stage H6a: result

`HybridTimeStepping` accepts `NewtonEulerDS`, alone or with `LagrangianDS`, and `NewtonImpactNSL` with any relation derived from
`NewtonEulerR`. Explicit RK, constant step unless stated. Tests: `hybridSmoothOrder` and `hybridSolids`.

**What was done**

- `runge_kutta::Coordinates`: derivative of q and normalization, given to `explicitStep()`. Empty without solids. All the results of the
  previous tests, with `LagrangianDS`, are the same **to the last digit** (17 digits compared).
- `SecondOrderDS::solveMass()`, written for `NewtonEulerDS`. Not available for `LagrangianSparseDS` (exception).
- The relations of `NewtonEulerDS` compute the contact points in `computeh()`, and do not update their matrix in `computeOutput()`:
  `updateContact()` does both, in the right order.
- `G' v`: always by a difference along the motion. The function given by `setComputeConstraintJacobianDotFunction()` is not used.

**Smooth motion** (largest error on q and v at t = 1): rotation around an unstable axis at 5 rad/s, with a mass attracted by the solid.

| h | order 2 | RK4 |
|---|---|---|
| 0.02 | 1.4e-3 | 1.7e-7 |
| 0.01 | 3.5e-4 (2.0) | 1.1e-8 (4.0) |
| 0.005 | 8.6e-5 (2.0) | 6.7e-10 (4.0) |

Dormand-Prince, h = 0.05 to 0.0125: 2.5e-8 to 2.9e-11, order 4.9.

**Block of H2, written with a quaternion** instead of an angle. The reference is the Lagrangian block, with Dormand-Prince: this compares two
different models of the same motion. Same closed contacts and openings.

| real inertia, h | order 2 | RK4 | large inertia, h | order 2 | RK4 |
|---|---|---|---|---|---|
| 0.0025 | 6.8e-5 | 1.3e-8 | 0.02 | 5.4e-5 | 8.6e-9 |
| 0.00125 | 2.2e-5 (1.6) | 1.3e-9 (3.3) | 0.01 | 1.7e-5 (1.7) | 3.3e-10 (4.7) |
| 0.000625 | 5.9e-6 (1.9) | 8.8e-11 (3.9) | 0.005 | 4.5e-6 (1.9) | 2.9e-11 (3.5) |

With Dormand-Prince, the difference goes down to 1e-13. **The flights are no longer exact**, unlike with an angle. With the real inertia, the block
turns at 47 rad/s between two impacts: for h > 0.0025, the error does not decrease regularly, and h must be chosen from the speed of rotation.

**In 3D** (T = 1; reference: same scheme with Dormand-Prince, h = 0.00125):

| h | cube, order 2 | cube, RK4 | h | stack, order 2 | stack, RK4 |
|---|---|---|---|---|---|
| 0.005 | 9.0e-3 | 3.1e-7 | 0.01 | 1.1e-4 | 8.9e-9 |
| 0.0025 | 4.1e-3 (1.1) | 1.6e-8 (4.3) | 0.005 | 2.1e-5 (2.4) | 4.5e-10 (4.3) |
| 0.00125 | 3.2e-4 (3.7) | 7.9e-10 (4.3) | 0.0025 | 3.1e-6 (2.8) | 5.9e-11 (2.9) |

- *Cube*: three different inertias, 23 rad/s, ends on four corners (redundant contacts). The sum of the impulses balances the weight.
- *Stack*: a box falls on another one, which lies on the ground; six contacts closed together.

**Two problems found with the solids, and corrected for all the systems**

1. *Cube on four corners*: the method of Lemke fails on the problem on the accelerations, whose solution is simply 1/4 of the weight on each corner,
   because the four contacts are equivalent up to the round-off errors. `solveComplementarity()` then uses an active set method (Lawson and Hanson,
   non-negative least squares).
2. *Very short critical intervals*: a contact which closes slowly (1e-5 m/s during 2e-14 s) moves by less than the round-off error of its position. Its
   gap did not become negative, it was not in the one-step problem, and the same event was found again. For the stack, the number of intervals was 174,
   504, then more than 1000 (exception) when h was divided by 2; it is now 171, 268, 332. The contact found by the location is always in the problem.

Also corrected: `NewtonEulerDS::init_lu_mass()` kept the old factorization after `setInertia()` or `setScalarMass()`.

**Limits**

- *Solver of the critical intervals*: with redundant contacts, its matrix is singular. `LCP` with Lemke failed on the cube (exception);
  `SICONOS_LCP_PGS` works. Without redundant contacts (stack), both give the same intervals.
- *Gap*: a smooth function of q. The contact points may move on the bodies, but contact detection is refused.
- *Refused, with an exception*: friction, joints, boundary conditions. *Not tried*: relations of the mechanics component.

<a name="limits"></a>
## Not tried, limits

- **3D with several contacts**, and impacts with friction in 3D.
- **Comparison with an independent program** for the falling block: its reference is the same scheme with a smaller step. The other cases in 2D have an exact
  solution, except the first one.
- **Several solutions or none** (Painlevé): no case.
- **Forces depending on q and v with friction**: only a spring.
- **Rolling friction, e_t ≠ 0, cohesive laws, joints**: refused.
- **Cost for many contacts**: as in H2, keep `TimeStepping` for granular materials.

<a name="decisions"></a>
## Decisions to take

1. **Order of the work**: H6a (`NewtonEulerDS`), then H6b (friction in 2D)? *Proposal: yes. If 2D friction is more urgent, H6b can be first.*
2. **3D**: shorter explicit steps (H6d), or wait for an implicit RK method (H4), or stop after 2D? *Proposal: decide after H6c. The trials show
   that H6d is possible, with a cost at each restart.*
3. **Quaternion**: normalization, or methods on the Lie group? *Proposal: normalization.*
4. **Accuracy of the friction solver**: exception if its tolerance is larger than a limit, or only documentation? *Proposal: documentation, since the useful
   value depends on the problem.*
5. **Problem on the accelerations**: own small solver in `HybridTimeStepping.cpp`, as for H2, or a new problem in `numerics`? *Proposal: own small solver,
   limited to a few contacts.*
6. **Several solutions**: the one with the most sticking contacts? *Proposal: yes, and written in the documentation.*
