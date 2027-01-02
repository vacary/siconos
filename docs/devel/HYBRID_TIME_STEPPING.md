# Kernel: a class `HybridTimeStepping`

**Status**: design note of 2026-12-31. Stages H0 ([result](#h0)), H1 ([result](#h1), impacts), H2
([result](#h2), lasting contacts), H3 ([tutorial](#h3)), H5 ([result](#h5)), H6a
([result](HYBRID_TIME_STEPPING_FRICTION.md#h6a), `NewtonEulerDS`) and H6b
([result](HYBRID_TIME_STEPPING_FRICTION.md#h6b), friction in 2D) are implemented; the others are a plan. With a contact
detection, another and simpler algorithm is used: [TERRAIN_CONTACT.md](TERRAIN_CONTACT.md). It details stage A5 of
[ADAPTIVE_TIME_STEPPING.md](ADAPTIVE_TIME_STEPPING.md). Source: V. Acary, *Higher order event
capturing time-stepping schemes for nonsmooth multibody systems with unilateral constraints and
impacts*, section 5 and Algorithm 1 ("the paper"; equation numbers are those of the paper). Names of
new classes and functions are proposals. The measurements come from Python prototypes, not from the
kernel, except in the sections on H0, H1, H2 and H5.

Contents:

- [Summary](#summary)
- [The scheme of the paper](#paper)
- [Trials](#trials)
- [What must be made precise](#precise)
- [Proposed algorithm](#algorithm)
- [Design in the kernel](#design)
- [Stages](#stages)
- [Stage H0: result](#h0)
- [Stage H5: embedded pairs, choice of the step](#h5)
- [Stage H1: impacts](#h1)
- [Stage H2: lasting contacts](#h2)
- [Stage H3: tutorial](#h3)
- [Limits](#limits)
- [Decisions to take](#decisions)

<a name="summary"></a>
## Summary

1. The smooth parts are integrated with a Runge-Kutta (RK) method of order p. Each event is enclosed
   in a *critical interval* of length h̄, integrated with Moreau's scheme. The event is only located
   to within h̄: this is not an event-driven scheme with exact events.
2. Prototypes recover the order p = 4 with impacts, accumulation, lasting contacts, reopening, and with
   several contacts (block with four corners).
3. Three points of Algorithm 1 must be completed, otherwise the order is lost or the simulation does not
   end: the [active set](#active-set), the [closing](#closing) of a contact after an accumulation, and
   a [projection](#projection) of the closed contacts.
4. `h̄ ~ h^p` is enough for the *global* order p. The paper takes `h^(p+1)`, the local order.
5. In the kernel: a class derived from `TimeStepping`, which uses the rejection of a step and the
   copies of the memories already written. The RK method and the location of the events are new.
6. For mechanisms with few contacts. Friction is not in the first stages.

<a name="paper"></a>
## The scheme of the paper

On a smooth period, the set I of closed contacts is constant. The dynamics is an index-1 DAE with
*bilateral* constraints (62), integrated by a RK method of order p:

    M(q) v' = F(t, q, v) + G_I(q)^T λ,    q' = v,    γ = d/dt (G_I(q) v) = 0

The multipliers are the solution of a linear system at each stage, not of a complementarity problem:

    (G M^-1 G^T) λ = -(G M^-1 F + G' v)

Over one step [t_k, t_k + h] (Algorithm 1):

1. integrate with the RK method and the set I;
2. if the set of closed contacts is the same at the end: the step is finished;
3. otherwise, locate roughly the first event: `t* in [t1, t2]`, with `t2 - t1 <= h̄ = C h^(p+1)`;
4. integrate with the RK method up to t1, then with **one step of Moreau's scheme** on [t1, t2];
5. update I, and start again on [t2, t_k + h].

The local error of Moreau's scheme on q is O(h̄) with an impact (Proposition 1), so the local error of
the whole step on q is O(h^(p+1)) (Theorem 1).

<a name="trials"></a>
## Trials

Scripts in `/scratch/vincent/claude/kernel_refactor/step4/adaptive/`: `hybrid.py` (one degree of
freedom), `hybrid4.py` (block), `hbar.py`. Explicit RK: midpoint (p = 2) and classical (p = 4).
Errors: maximum of |q - q_ref| over time. In brackets, the observed order.

### One degree of freedom

p = 4, C = 1. References: exact solution for the two first, the same scheme with h = 0.0025 for the third.

| h       | oscillator with a stop | ball: accumulation, then rest | forced ball: accumulation, lasting contact, reopening |
|---------|------------------------|-------------------------------|-------------------------------------------------------|
| 0.05    | 1.9e-4 (3.2)           | 4.7e-7 (5.0)                  | 9.8e-6 (4.1)                                          |
| 0.025   | 1.2e-5 (4.0)           | 1.5e-8 (5.0)                  | 5.9e-7 (4.1)                                          |
| 0.0125  | 7.5e-7 (4.0)           | 4.6e-10 (5.0)                 | 3.6e-8 (4.0)                                          |
| 0.00625 | 4.7e-8 (4.0)           | 1.4e-11 (5.0)                 | 2.2e-9 (4.1)                                          |

- The flights of the ball are exact: only the error of the critical intervals remains, in h̄ = h^5.
- p = 1 and p = 2 also give their order (p = 2 gives 3 on the ball, for the same reason).
- *Cost*: the oscillator needs 250 000 steps of Moreau's scheme (theta = 1/2) for an error of 1.4e-4. The
  hybrid scheme gives 1.9e-4 with 970 RK steps, those of the location included, and 10 critical intervals.
- The parameter gamma of the activation (1/2 or 1) has almost no effect: the event is always inside the
  critical interval.

### Block with four corners

The block of the tutorial `RockingBlockTS-Adaptive.cpp`: three degrees of freedom, four
contacts, no friction, e = 1/2, T = 2. Reference: the same scheme with p = 4, h = 0.00125.

- *Real inertia*: impacts of the four corners, accumulation, rest on two corners.
- *Inertia x 65*: a long pivoting on a corner. The constraint is nonlinear.

| h      | real inertia, p = 4 | inertia x 65, p = 4 | inertia x 65, p = 2 |
|--------|---------------------|---------------------|---------------------|
| 0.02   | 1.0e-6              | 9.7e-9              | 1.9e-4              |
| 0.01   | 2.8e-8 (5.2)        | 6.2e-10 (4.0)       | 5.1e-5 (1.9)        |
| 0.005  | 6.0e-10 (5.5)       | 5.7e-11 (3.4)       | 1.4e-5 (1.9)        |
| 0.0025 | 1.1e-13             | 4.0e-12 (3.8)       | 3.5e-6 (1.9)        |

Independent check, real inertia: the reference agrees with the kernel (`AdaptiveTimeStepping`,
tolerance 1e-9) to 4.9e-6 on y and 1.3e-7 on the angle, interpolation between the instants included.

The number of critical intervals grows slowly when h decreases: from 32 to 47 (real inertia).

<a name="hbar"></a>
### Length of the critical interval

The number of events does not grow like 1/h (it grows like log(1/h) in an accumulation). The
errors of the critical intervals therefore do not add up as those of the N = T/h steps do. Largest
error, p = 4, from h = 0.05 to 0.00625:

| h̄                     | oscillator       | observed order | ball              | observed order |
|-----------------------|------------------|----------------|-------------------|----------------|
| h^5 = h^(p+1) (paper) | 1.9e-4 to 4.7e-8 | 4.0            | 4.7e-7 to 1.4e-11 | 5.0            |
| **h^4 = h^p**         | 2.0e-4 to 4.9e-8 | **4.0**        | 9.4e-6 to 2.3e-9  | **4.0**        |
| h^3                   | 5.9e-4 to 1.2e-6 | 3.0            | 1.9e-4 to 3.7e-7  | 3.0            |

`h^p` keeps the global order p, but not the local order of Theorem 1. On the block with p = 4 the orders are
between 3.1 and 5.4 with `h^p`, with errors 20 to 350 times larger than with `h^(p+1)` where both are above
round-off. The gain is small: a few steps of bisection per event. Its real interest is
round-off: with p = 4 and h = 1e-3, `h^5 = 1e-15` is below the resolution of the time, `h^4 = 1e-12` is not.

<a name="precise"></a>
## What must be made precise

<a name="active-set"></a>
### Active set and events

Algorithm 1 takes `I = {g(q) <= 0}`. This is not enough:

- just after an impact, the gap may be slightly negative while the contact opens (velocity > 0);
- a contact with a zero gap and a zero velocity stays closed only if λ > 0.

Proposed rule. A contact has two states, and one event function for each:

| State  | Event function | Event                             |
|--------|----------------|-----------------------------------|
| open   | gap g          | g < 0 **and** normal velocity < 0 |
| closed | multiplier λ   | λ < 0 (reopening)                 |

After a critical interval, the closed contacts are the candidates (next section) for which the
complementarity problem on the accelerations, `0 <= γ ⊥ λ >= 0` (63), gives λ > 0. It is solved only there,
not at each RK stage.

*Short flights*: checking only the end of the step misses a flight, or a penetration, shorter than h. The
prototype checks four instants inside the step. A better solution is a dense output of the RK method, whose
roots are cheap to find.

<a name="closing"></a>
### Closing after an accumulation

In an accumulation, the bounces become smaller than round-off (heights of 1e-17 were seen on the block
with p = 4, h = 0.01). The gap has no usable sign any more, and the same event is found again without
end. A fixed velocity threshold would be a new parameter, without relation to the order.

**Rule**: a bounce lower than h̄ is neglected. With a the acceleration which closes the contact:

    closed if   g <= tol   and   |u| <= sqrt(2 a h̄)

*Justification (heuristic, not a proof)*: the height of the neglected bounce is `u^2 / (2a) <= h̄`. The impulse
of all the following bounces is the same as the one of the immediate closing, except for the change of G during
the end of the accumulation, whose duration is O(sqrt(h̄)). The error on q is thus O(h̄). The trials keep the
order 4, and a threshold ten times smaller gives the same errors.

<a name="projection"></a>
### Projection of the closed contacts

(62) imposes the constraint on the accelerations: errors on gaps and velocities stay and grow. In addition, the
closing rule leaves a velocity of O(sqrt(h̄)). At the end of each smooth step and at each
closing, q and v are projected on `g_I = 0`, `G_I v = 0`, in the metric of the mass:

    q <- q - M^-1 G^T (G M^-1 G^T)^-1 g_I,    v <- v - M^-1 G^T (G M^-1 G^T)^-1 G v

The matrix is the one of the multipliers. This keeps the order of a RK method (projection methods, Hairer
and Wanner, ch. VII.2).

Without projection, on the block with inertia x 65 and p = 4: 9.5e-4, 1.2e-4, 3.0e-5, 3.7e-6, instead of 9.7e-9 to
4.0e-12. **The projection is necessary**, not an option.

*Redundant contacts* (four corners on a plane in 3D): `G M^-1 G^T` is singular. λ is not unique and its sign
means nothing. Proposed: solution of minimal norm for the motion, and the complementarity problem to decide which
contacts open. To be studied in stage H2.

<a name="units"></a>
### The constant C has a unit

`h̄ = C h^(p+1)`: C is in s^(-p). C = 1 is right for the examples of the paper, whose times are close to 1 s. For the
slider-crank of the tutorials (150 rad/s, h = 1e-4), h^5 = 1e-20: far below round-off. Proposed:

    h̄ = max( τ (h/τ)^r, h̄_min ),   r = p + 1 or p

with τ a time of the problem, **given by the user, without default value**, as `h_max` in
`AdaptiveTimeStepping`. `h̄_min` is about 100 ulp of the final time (the paper also puts a lower bound).

<a name="algorithm"></a>
## Proposed algorithm

```
one step [t_k, t_k + h], state (q, v), closed set I

while t < t_k + h
  RK step over the rest of the step, with I constant
  look for the first event on the dense output (gaps of the open contacts, λ of the closed ones)
  no event:
    project on I; end
  event in [t1, t2], with t2 - t1 <= h̄:
    RK step up to t1, project on I                   (nothing if t1 = t)
    Moreau step on [t1, t2]
        contacts: I, and those with g + γ h̄ u <= threshold
    closed candidates: g <= tol and |u| <= sqrt(2 a h̄)
    complementarity on the accelerations -> new I
    project on I
```

- **Several events in the same h̄**: treated together by the Moreau step. This is an advantage over the
  event-driven scheme, which needs one event at a time, or a special treatment.
- **Accumulation**: finite number of critical intervals, by the closing rule. A limit per step stops the
  simulation with a clear message.
- **Impact at the initial time**, or inconsistent initial velocity: start with a critical interval.

<a name="design"></a>
## Design in the kernel

### The class

```cpp
struct HybridStepOptions {
  double characteristic_time;          // τ, required
  bool local_order = true;             // h̄ in h^(p+1) (true) or h^p (false)
  double minimal_interval;             // default: from the final time and round-off
  unsigned int max_events_per_step = 1000;
};

class HybridTimeStepping : public TimeStepping {
 public:
  HybridTimeStepping(nsds, td, rk, options, osi, osnspb);  // osi: MoreauJeanOSI, critical intervals
  void advanceToEvent() override;                          // the algorithm above
  const HybridStatistics& statistics() const;              // RK steps, events, critical intervals
};
```

The loop of the user does not change: `computeOneStep()`, `nextStep()`. The multipliers are not the ones of
`TimeStepping`: the critical intervals give impulses `lambda(1)`, the smooth parts give forces. Proposed: `lambda(1)`
holds the **total impulse over h** (integral of the forces, plus the impulses), so that the existing
post-processing stays right. `lambda(2)` holds the force at the end of the step.

### The smooth parts: which code?

`EventDriven` already computes the same dynamics (`computef`, `computeg`), with CVODE. Three ways:

| Way | For | Against |
|---|---|---|
| 1. New RK code, smooth dynamics as standalone functions | simple restart after an event; the order is known; independent from the loop | new code, `M^-1` and `G M^-1 G^T` to assemble |
| 2. `CvodeOSI` on the smooth parts | exists, stiff problems with BDF | bound to `EventDriven`; multistep: restart at order 1 after each event (also a remark of the paper); order variable, so h̄ must follow the tolerance |
| 3. An OSI "Runge-Kutta" beside `MoreauJeanOSI` | same style as the others | **a dynamical system has only one OSI** (`DynamicalSystemProperties::osi_`), and the levels, the work vectors and the matrix used by the one-step problem depend on it |

*Proposal: way 1*, in the direction of [KERNEL_INTEGRATOR_FUNCTIONS.md](KERNEL_INTEGRATOR_FUNCTIONS.md): a RK
method is a table of coefficients and one function, without virtual methods.

```cpp
namespace siconos::simulation::hybrid {
struct ButcherTable { SiconosMatrix a; SiconosVector b, c; int order; };   // midpoint, RK4, ...
// a, λ from (t, q, v) and the closed contacts: linear system
void smoothDynamics(double t, const ClosedContacts&, SmoothEvaluation& out);
void rungeKuttaStep(const ButcherTable&, double h, ...);
Interval locateFirstEvent(...);                                            // bisection, then dense output
double criticalLength(double h, int order, double tau, ...);
}
```

### What exists

| Need | In the kernel | Remark |
|---|---|---|
| Variable step, return to t_k | `setNextTimeStep`, `rejectStep` | the critical intervals are inside a step: see below |
| Copy of the state | `visitState`, `NonSmoothDynamicalSystem::copyMemories` / `restoreMemories` | |
| Moreau step on h̄ | `MoreauJeanOSI`, `W` follows h (`updateForTimeStep`) | `setConstraintActivationThreshold` about h̄: with g at round-off, a closed contact could be left out |
| `M^-1` | `SecondOrderDS::init_lu_mass` | |
| `G` | `LagrangianR::contactMatrix` | |
| `G' v` | `LagrangianScleronomousR::computeContactMatrixDotV`, `NewtonEulerR::computeContactMatrixDotV` | the user must give G' (`setComputeContactMatrixDotFunction`), as for `EventDriven`. Without it: difference of G along v |
| Complementarity on the accelerations | `EventDriven`, `SICONOS_OSNSP_ED_SMOOTH_ACC` | bound to the levels of `CvodeOSI`; a direct call of a LCP solver of numerics is simpler here |
| Level 2 (`y(2)`, `lambda(2)`) | allocated for `CvodeOSI` (levels 0 to 2) | `MoreauJeanOSI` stops at level 1: to be extended |
| RK method, dense output, location | - | new |

**Events manager.** The critical intervals and the RK parts are *inside* one step of the time
discretisation. As with the option `halving`, the memories are moved during the step, and the events manager sees only
t_k and t_k + h. To check: `MoreauJeanOSI` reads the length and the instants of its step from the simulation
(`startingTime`, `nextTime`), so these must be those of the critical interval during its computation.

### Data of the model

For `NewtonEulerDS`, q contains a quaternion: the RK stages must update it on the group (or normalise
it, which keeps the order for a projection at the end of the step). First version: `LagrangianDS` and
`LagrangianLinearTIDS` only; `NewtonEulerDS` since [H6a](HYBRID_TIME_STEPPING_FRICTION.md#h6a).

<a name="stages"></a>
## Stages

| Stage | Content | Accepted when |
|---|---|---|
| H0 (**done**) | Explicit RK (orders 2 and 4), smooth dynamics without contact, class without events | orders 2 and 4 on the oscillator, and on the slider-crank without contact, whose mass depends on q |
| H1 (**done**) | Impacts only: events, critical intervals, dense output or bisection, statistics, python | the oscillator of the paper: figures of [the trials](#trials) found again to round-off |
| H2 (**done**) | Closed contacts: linear system, projection, closing rule, reopening | ball, forced ball, block with four corners: orders of this note; redundant contacts: at least a clear message |
| H3 (**done**) | Total impulse in `lambda(1)`, tutorial, documentation | sum of the impulses = change of momentum |
| H4 (separate) | Implicit RK (Radau IIA, orders 3 and 5) | stiff problem; order 5 of Fig. 4 of the paper |
| H5 (**done** without contact) | Choice of h by an embedded pair, with the free functions of `step_control` | same error with fewer evaluations than a constant h |
| H6 (H6a, H6b **done**) | `NewtonEulerDS` (H6a), friction in 2D (H6b), then in 3D | separate note: [HYBRID_TIME_STEPPING_FRICTION.md](HYBRID_TIME_STEPPING_FRICTION.md) |

H0 is useful alone: `MoreauJeanOSI` is of order 1 when the mass depends on q, even with theta = 1/2
([measure](TIME_STEPPING_SCHEMES.md#adaptive-halving)).

Tests: extension of `TimeSteppingSchemesTest`, with a check of the order. Example: the slider-crank without friction, or
the block with four corners.

<a name="h0"></a>
## Stage H0: result

Files: `RungeKutta.hpp` (Butcher tables, one explicit step: functions without simulation) and
`HybridTimeStepping.hpp`. The motion is smooth only: a model with interactions throws an exception.

```cpp
auto s = std::make_shared<HybridTimeStepping>(nsds, td, runge_kutta::classicalRK4(), osi);
```

*Free slider-crank* (mass depending on q, no wall, T = 0.2 s, 150 rad/s): largest error on the angles at T (rad),
reference RK4 with h = 2e-6.

| h | Moreau-Jean, theta = 1/2 | midpoint (order 2) | RK4 |
|---|---|---|---|
| 1e-3 | 4.7 | 5.7e-2 | 5.4e-3 (4.4) |
| 5e-4 | 3.5 | 1.7e-2 (1.7) | 2.3e-4 (4.5) |
| 2.5e-4 | 2.0 | 4.8e-3 (1.8) | 1.2e-5 (4.3) |
| 1.25e-4 | 0.84 | 1.3e-3 (1.9) | 6.4e-7 (4.2) |

Tests: `hybridSmoothOrder` (orders 2 and 4 on q and v: force depending on the time, dense and diagonal
systems, two systems coupled by their forces, double pendulum with M(q); rejected step), `hybridErrors`,
and `test_hybrid_time_stepping` in python.

Differences from the design above:

- The Runge-Kutta step is computed on the vector of *all* the systems: the forces of one may depend on the position
  of another, so all of them need the state of the same stage.
- `LagrangianDS::solveMass(x)` is new. `LagrangianLinearDiagonalDS` stores its mass separately, and
  `init_lu_mass()` does not see it.
- The namespace is `runge_kutta`; the options of the critical intervals (tau...) come with H1.
- Refused with an exception at this stage: contacts, `NewtonEulerDS`, sparse systems (`LagrangianSparseDS`), boundary
  conditions, additional terms of control, integrators derived from `MoreauJeanOSI`.

<a name="h5"></a>
## Stage H5: embedded pairs, choice of the step

Two pairs are added to `runge_kutta`: two methods with the same stages, whose difference estimates the error
without additional evaluation (`errorEstimate`).

| Table | stages | order of the step | order of the estimate |
|---|---|---|---|
| `fehlberg45()`, RKF4(5) | 6 | 4 | 5 |
| `dormandPrince54()`, 5(4) | 7 | 5 | 4 |

```cpp
RungeKuttaStepOptions options;
options.h_min = 1e-10;  options.h_max = 1e-2;  options.position_tolerance = 1e-9;   // required
auto s = std::make_shared<HybridTimeStepping>(nsds, h0, options, runge_kutta::dormandPrince54(), osi);
```

- *Criterion*: `max_i |error_i| / (atol + rtol |q_i|) <= 1` on the positions, and on the velocities if
  `velocity_tolerance` is given. All the components of the model have the same tolerance.
- *Next length*: `h * clamp(0.9 error^(-1/(p+1)), 0.2, 5)`, p the smallest order of the pair (4 for both). No increase
  just after a rejection. A NaN rejects the step.
- *Rejected step*: nothing is written in the memories, and the first stage is not computed again.
- The last stage of Dormand-Prince is the first one of the next step. It is computed again, because the user may
  change the model between two steps: 7 evaluations by step instead of 6.
- The tolerance is on the error of **one step**. The error at the final time is larger: the table below shows it.

*Orbit of eccentricity 0.9* over one period (test `hybridAdaptiveStep`). Error on the position, and error with a
constant step and the same number of evaluations:

| tolerance | pair | evaluations | rejected steps | largest / smallest h | error | constant step |
|---|---|---|---|---|---|---|
| 1e-7 | Fehlberg | 746 | 28 | 207 | 2.3e-4 | 5.0 |
| 1e-7 | Dormand-Prince | 831 | 30 | 134 | 2.6e-5 | 1.7 |
| 1e-9 | Fehlberg | 1468 | 2 | 127 | 6.0e-6 | 0.89 |
| 1e-9 | Dormand-Prince | 1573 | 2 | 121 | 1.4e-7 | 1.3 |

*Free slider-crank*, position tolerance 1e-9: Dormand-Prince gives 1.2e-8 rad with 2801 evaluations, and 5.3e-7 with a
constant step and 2800 evaluations. The gain is smaller, since the motion is regular.

*Check of the coefficients*: the 17 order conditions up to order 5 hold exactly (rational arithmetic) for the two methods of
order 5, and those up to order 4 for the two methods of order 4. The four orders are also measured in `hybridSmoothOrder`.

*With contacts (H1)*: the length h changes at each step, so h̄ = C h^r changes too. A rejection for the error must be decided
before the event is treated, on the smooth part only: the estimate has no meaning across an impact.

<a name="h1"></a>
## Stage H1: impacts

```cpp
auto s = std::make_shared<HybridTimeStepping>(nsds, td, runge_kutta::classicalRK4(), osi, lcp);
CriticalIntervalOptions options;
options.characteristic_time = 1.;       // tau, required with contacts
s->setCriticalIntervalOptions(options); // options.local_order = false: h^p instead of h^(p+1)
```

**Course of a step.** The Runge-Kutta step is computed over the whole h without the contacts. If a gap becomes negative,
the first impact is located, and the step is replaced by: Runge-Kutta up to t1, critical interval [t1, t1 + h̄] with the scheme of
Moreau, Runge-Kutta up to t + h.

**Difference from the design: these parts are steps of the simulation, visible by the user**, and not
hidden in one `computeOneStep()`:

- the memories, `rejectStep()`, `startingTime()` and `timeStep()` keep their meaning, without copy of the memories;
- `lambda(1)` is the impulse of the step computed, as in `TimeStepping`: the "total impulse over h" (decision 4) is not
  needed. Without lasting contact, it is not zero in the critical intervals only (`isCriticalInterval()`);
- the regular instants t0 + k h are still reached. A loop on `hasNextEvent()` works; a loop on a number of steps known in
  advance does not, as with `AdaptiveTimeStepping`.

**Location.**

1. *Detection*: gaps at the end of the step and at 7 instants inside, on the cubic interpolation of the positions
   (no evaluation of the forces). If one is negative, it is checked with a true Runge-Kutta step.
2. *Reference of the gaps*: just after an impact, the gap may be slightly negative. Each gap is measured from its value at the
   beginning of the step if this one is negative.
3. *Reduction to h̄/4* with the ITP method (Oliveira and Takahashi, ACM TOMS 47, 2020), on true Runge-Kutta steps: at most about
   the number of evaluations of the bisection, and 7 to 9 steps per impact in the trials, instead of 30 to 40. A dense output
   was not needed.
4. The threshold of activation of `MoreauJeanOSI` is raised during the interval to the gap of the contacts which close, then
   put back: with a small velocity, y + h̄ u / 2 may stay positive.

**Length h̄**: `tau (h/tau)^(p+1)` (or p), between a smallest length (`minimal_length`, or about 400 ulp of the time) and h. With an
embedded pair, also at most `position_tolerance / (2 |v|)`: the error on q in the interval is h̄ times the jump of the velocity, and
h may be large.

**Oscillator with a stop** (largest error at all the instants, T = 5, 10 impacts):

| h | order 2 | RK4 | Dormand-Prince | RK4, h̄ in h^4 |
|---|---|---|---|---|
| 0.04 | 2.3e-2 | 6.7e-5 | 4.9e-7 | 7.5e-5 |
| 0.02 | 5.9e-3 (1.9) | 4.7e-6 (3.8) | 1.5e-8 (5.1) | 5.3e-6 (3.8) |
| 0.01 | 1.5e-3 (1.9) | 3.1e-7 (3.9) | 4.6e-10 (5.0) | 3.5e-7 (3.9) |
| 0.005 | 3.9e-4 (2.0) | 1.9e-8 (4.0) | 1.4e-11 (5.0) | 2.2e-8 (4.0) |

With a chosen step (Dormand-Prince), tolerances 1e-5, 1e-7, 1e-9: errors 1.7e-5, 2.3e-7, 2.6e-9 with 896, 1417 and 2512
evaluations.

**Block with four corners** until t = 1, before the end of the accumulation (nine impacts, scratch program): order 2 to 5 found; the
kernel and the Python prototype, written separately, agree to 1e-11.

**Tests**: `hybridFormulas`, `hybridImpacts` (orders, regular instants, sum of the impulses, chosen step, each step
rejected once), `hybridImpactsNonlinear` (double pendulum with M(q), beads which hit each other), `hybridErrors`, and python.

**Not implemented, with an exception**: friction (in 2D since [H6b](HYBRID_TIME_STEPPING_FRICTION.md#h6b)), relations depending on the time, equality constraints, contact detection
(`InteractionManager`).

**Known limits**: an impact with a very small velocity, or a penetration shorter than h/8, may be missed at one step. It is then
found at the next step if the gap is still negative and closing, and measured from its value otherwise.

<a name="h2"></a>
## Stage H2: lasting contacts

Nothing to add in the program of the user: accumulation, rest and reopening are treated by the same class.
`closedContacts()` gives the contacts closed at the end of the step.

**Smooth parts.** The closed contacts are bilateral constraints in each Runge-Kutta stage,
`(G M^-1 G^T) λ = -(G M^-1 F + G' v)`. `G' v` comes from `setComputeContactMatrixDotFunction` if it is given; otherwise from a
difference of `G v` along v, of order 4, with a step h/16 (decision 5). On the block, both give the same motion to less than 1e-9. At the
end of the step, q then v are projected, as proposed [above](#projection).

**Events.** The function located by the ITP method is the smallest of the gaps of the open contacts and of the multipliers of the
closed ones (made dimensionless). The multipliers are checked at the end of the step and at the stages, without additional
evaluation inside: an unloading shorter than the distance between two stages may be missed.

**Closing**, after each critical interval. Three points complete the [rule](#closing):

1. *Units*. The note compared a height with h̄, which is a time. The bounce is neglected if its height `u^2 / 2a` is
   smaller than `a τ h̄`, that is `|u| <= a sqrt(2 τ h̄)`: its duration is then smaller than `2 sqrt(2 τ h̄)`. With a chosen step,
   the height is also smaller than half of `position_tolerance`.
2. *Acceleration a*. With several contacts, a contact may be held by the reaction on another one:
   `a = max(-b_i, W_ii λ_i)`, with b the accelerations without reaction. The contacts whose velocity is too large are removed, and the
   complementarity problem is solved again.
3. *After the projection*, the choice is made again as long as it adds contacts: to close two supports of a beam also puts the third
   one at rest.

**Impulses.** In a smooth step, `lambda(1)` is the integral of the reaction (weights of the method) plus the impulse of the
projection. The sum of all the `lambda(1)` balances the change of momentum (checked in the tests). The mean force is
`lambda(1) / timeStep()`.

**Redundant contacts.** The smooth parts use the multipliers of minimal norm. A negative one is an event only if the complementarity
problem has no solution which keeps all the contacts closed. This problem is solved with `W + 1e-12 I` (after scaling), so its
solution is unique. *The one-step problem of the critical interval is the one of the user*, and its matrix is singular: on
36 falls of a block with three aligned contacts on each long side, Lemke (the default) fails 2 times, `SICONOS_LCP_PGS` and
`SICONOS_LCP_ENUM` never. **A failure is now an exception**: before, the simulation went on with a wrong result after a simple warning.

**Ball** (impacts at 1, 2, 2.5..., rest from t = 3, opening at t = 4, exact solution), h = 0.01: error 1.5e-10 with RK4 and e = 1/2,
3e-15 with e = 0.

**Order** (largest error at the regular instants, reference Dormand-Prince with h = 0.0025):

| h | forced ball, order 2 | RK4 | block, order 2 | RK4 |
|---|---|---|---|---|
| 0.02 | 2.1e-3 | 2.4e-7 | 2.0e-3 | 8.2e-7 |
| 0.01 | 5.1e-4 (2.0) | 1.5e-8 (4.0) | 2.6e-4 (3.0) | 2.5e-8 (5.0) |
| 0.005 | 1.3e-4 (2.0) | 9.1e-10 (4.0) | 3.2e-5 (3.0) | 7.9e-10 (5.0) |

The free flights of the block are exact, hence one order more.

**Comparison with the Python prototype** (RK4, h = 0.00125), t = 2, constant steps:

| h | real inertia, order 4 | order 5 | large inertia, order 2 | order 4 | order 5 |
|---|---|---|---|---|---|
| 0.02 | 8.2e-7 | 1.6e-8 | 1.8e-4 | 8.6e-9 | 4.0e-10 |
| 0.01 | 2.7e-8 | 2.5e-10 | 5.2e-5 | 4.7e-10 | 6.5e-12 |
| 0.005 | 8.2e-10 | 9.9e-12 | 1.4e-5 | 4.8e-11 | 8.6e-14 |
| 0.0025 | 5.7e-12 | 1.0e-11 | 3.5e-6 | 3.8e-12 | 9.9e-14 |

The closings and the opening (first corner, when the second one hits the ground) are at the same instants in both programs.

**Tests**: `hybridClosedContacts` (the cases above, chosen step, each step rejected once, redundant contact, `G'` given or not),
`hybridFormulas` (the two linear problems), and python (rest after an accumulation, e = 0.9).

**Limits**: friction in 2D only ([H6b](HYBRID_TIME_STEPPING_FRICTION.md#h6b)); a closed contact is kept closed if the user changes the state of a system between two steps; the mass is
factorized again for each closed contact when it depends on q; `max_per_step` (1000) critical intervals at most in one step, to be
increased for e close to 1.

<a name="h3"></a>
## Stage H3: tutorial

`RockingBlockTS-Hybrid.cpp` in `examples/mechanics/RockingBlock` of siconos-tutorials: block with four corners, orders
compared with `TimeStepping`, balance of the impulses. `tools/view_hybrid.py` draws the motion, the errors and the
impacts, with an animation (`--gif`). `lambda(1)` is the impulse of each visible step, see [H1](#h1) and [H2](#h2).

<a name="limits"></a>
## Limits

- **Trials on small systems**: one body, no friction, constant mass, no forces depending on the time in the case
  with several contacts.
- **Many contacts**: with an event in almost each step, the cost is the one of tiny Moreau steps, and the order
  has no meaning. For granular materials, keep `TimeStepping`.
- **Order on q only**: around an impact, the velocity has an error O(1) on an interval of length h̄, as
  any scheme which does not locate the impact exactly.
- **Friction**: a change between sticking and sliding is an event. A sliding velocity which vanishes, and the
  problem on the accelerations with friction, are not in Algorithm 1. The paper says that friction "may also be treated
  without any major technical difficulties". Implemented in 2D, see the
  [design, the trials and the result](HYBRID_TIME_STEPPING_FRICTION.md).
- **Round-off**: with p = 4, h̄ reaches it for h close to 1e-3 (times close to 1 s). A smaller h does not
  improve the result.
- **Stiff systems** (FEM, compliant contacts): not with explicit RK. Stage H4.
- **Grazing contact** (impact with a velocity close to zero): the location is badly conditioned, for this
  scheme as for the event-driven one.

<a name="decisions"></a>
## Decisions to take

1. **Critical length**: `h^(p+1)` (paper, local order p) or `h^p` (enough for the global order)? *Proposal: the
   paper by default, `h^p` as an option.*
2. **τ required**, or C = 1 as in the paper? *Proposal: τ required.*
3. **Own RK code** (way 1) or CVODE (way 2)? *Proposal: way 1, explicit first.*
4. **Contact forces**: total impulse over h in `lambda(1)`? *Proposal: yes.*
5. **G' v** not given by the user: exception, or difference of G along v? *Proposal: difference, with an error
   smaller than the one of the scheme, to be checked in H2.*
6. **First goal**: stop after H2 and decide on H4 to H6 with its results? *Proposal: yes.*
