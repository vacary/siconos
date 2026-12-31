# Kernel: a class `AdaptiveTimeStepping`

**Status**: stages A0 (reject a step), A1 (failures of the solvers, violation) and A2 (two steps h/2,
option `halving`) written on 2026-12-30, documented in [TIME_STEPPING_SCHEMES.md](TIME_STEPPING_SCHEMES.md#reject-step); see
[what differs from the plan](#done). A3 to A5: plan. Source: V. Acary, *Higher order
event capturing time-stepping schemes for nonsmooth multibody systems with unilateral constraints
and impacts* (called "the paper"; equation numbers are those of the paper). It uses the mechanism of
[KERNEL_RESTART_ADAPTIVE_STEPS.md](KERNEL_RESTART_ADAPTIVE_STEPS.md) (stages R2 and R4) and makes
its stage R3 precise. Names of new classes and functions are proposals.

Contents:

- [Summary](#summary)
- [What the paper proposes](#paper)
- [Trial of the strategy](#trial)
- [Proposed control](#control)
- [The class](#class)
- [Course of a step](#step)
- [What is missing in the kernel](#missing)
- [Cost](#cost)
- [Stages](#stages)
- [A0 to A2: differences with the plan](#done)
- [Limits](#limits)
- [Decisions to take](#decisions)

<a name="summary"></a>
## Summary

1. The paper compares one step h with two steps h/2, **on q only**, and deduces the next h.
2. A prototype on its two examples shows that this estimate **does not see some impacts** with the
   forecast coefficient gamma = 1/2, the default of `MoreauJeanOSI`: the error then stalls.
3. Two remedies: gamma = 1, or the estimate **together with the violation of the constraints**. The
   plan takes the second as default: it is the only one which converges in all the trials.
4. `AdaptiveTimeStepping` derives from `TimeStepping` and redefines `advanceToEvent()`: the usual
   loop `computeOneStep()` / `nextStep()` does not change.
5. The kernel cannot reject a step today: this comes first (R2).

<a name="paper"></a>
## What the paper proposes

**Why q only** (section 3). Over a step with an impact, the local error on q is O(h), and this
cannot be improved. The error on v is O(1) as soon as the impact is attributed to the wrong step,
the usual situation. An estimate on v does not decrease with h.

**Estimate** (61): `e = q_{1/2} - q_1`, with `q_1` after one step h and `q_{1/2}` after two steps
h/2. The usual division by `2^p - 1` (57) is impossible, since p = 0. The paper calls this heuristic,
justified by examples only.

**Norm** (59): `error = || e_i / (atol_i + rtol_i max(|q_{0,i}|, |q_i|)) ||`.

**Next step** (60):

    h_new = h min(alpha_max, max(alpha_min, alpha (1/error)^(1/(p+1))))

with alpha_min = 0.5, alpha_max = 5, alpha = 1. p = 0 with an event in the step. Without event, a
variant takes the order of the scheme in the smooth case; the paper says that it "improves a little
bit" and refers to an INRIA report of 2009, which I have not read.

**Higher order** (section 5, Algorithm 1): a Runge-Kutta method of order p for the smooth parts, and
Moreau's scheme only on a small step around each event, of length O(h^(p+1)). It is another
scheme, not a control of the step: see the last [stage](#stages).

<a name="trial"></a>
## Trial of the strategy

Python prototype of the scheme (16) on the two examples of the paper: ball (f = -2, restitution
1/2, accumulation of impacts at t = 3) and linear oscillator with a stop (no damping, period 1).
T = 5, initial h = 0.01, h_max = 0.05, theta = 1/2, rtol = 0. "Violation" adds the
[criterion below](#control) with the same tolerance. Scripts:
`/scratch/vincent/claude/kernel_refactor/step4/adaptive/`. In each cell: number of solves (three
per attempt, rejected ones included), then the error on q in the norm ||.||_1 of the paper.

Ball:

| gamma | criteria | tol 1e-3 | tol 1e-5 | tol 1e-7 | tol 1e-9 |
|---|---|---|---|---|---|
| 1/2 | estimate (paper) | 420: 2e-2 | 636: 2e-2 | 981: 2e-2 | 1443: **2e-2** |
| 1 | estimate (paper) | 459: 1e-3 | 933: 1e-5 | 1476: 7e-5 | 2325: **1e-5** |
| 1/2 | estimate + violation | 498: 2e-3 | 957: 2e-5 | 1620: 1e-7 | 2556: 3e-9 |
| 1 | estimate + violation | 462: 2e-3 | 990: 2e-5 | 1620: 2e-7 | 2547: 3e-9 |

Oscillator (p = 0 with an event, p = 2 otherwise):

| gamma | criteria | tol 1e-3 | tol 1e-5 | tol 1e-7 |
|---|---|---|---|---|
| 1/2 | estimate | 519: 5e-2 | 1434: 7e-3 | 5169: 6e-4 |
| 1 | estimate | 576: 5e-3 | 1701: 5e-4 | 5499: 3e-5 |
| 1/2 | estimate + violation | 564: 9e-3 | 1671: 5e-4 | 5517: 3e-5 |

**Constant step, for comparison** (gamma = 1/2): 1000 solves give an error of 5e-3 on the ball
and 4e-2 on the oscillator.

**Why the estimate misses impacts with gamma = 1/2.** The contact is activated if
`y_k + gamma h v_k <= 0`. If the true impact is in the last quarter of the step, neither the step h
nor the two steps h/2 activate it. The two results are then equal, and the estimate is zero,
although the body has crossed the obstacle by up to h |v| / 4. For a free flight at v = -1:

| Impact at | estimate / h | true error / h | gap at the end / h |
|---|---|---|---|
| 0.60 h | 0.375 | 0.225 | -0.025 |
| 0.80 h | **0** | 0.300 | -0.200 |
| 0.90 h | **0** | 0.150 | -0.100 |

With gamma = 1, one of the two computations always sees the impact and the estimate is 0.375 h
everywhere. The paper does not give its gamma and theta; its figure 3 shows errors down to 1e-11 on
the ball, which I did not reproduce with the estimate alone.

**Other results**:

- *Order p by event*: 25 % to 40 % fewer solves on the oscillator (gamma = 1) with a close error. No effect on
  the ball, whose flights are exact.
- *Without h_max*, the ball gives errors of 0.9 (gamma = 1/2) and 4 (gamma = 0): in an exact flight
  h grows five times per step and jumps over the impacts. **h_max is necessary.**
- *theta = 1*: no gain. With the same number of solves the constant step is as good, or up to
  four times better: the error of the smooth parts dominates. The adaptive step is useful with theta
  close to 1/2, or for robustness.

These are examples with one degree of freedom, without friction. Nothing is known for many contacts.

<a name="control"></a>
## Proposed control

A step is accepted if the four criteria hold. The three first cost no additional solve.

| Criterion | Measure | If not satisfied |
|---|---|---|
| solver | Newton converged, one-step problem solved | h/2 |
| penetration | increase over the step of `max(0, -y)`, <= `tol_y` | h/2 |
| early impact | gap `|y_k|` where the contact *closes* (`p_{k+1} > 0`, `p_k = 0`), <= `tol_y` | h/2 |
| estimate | norm (59) of `q_{1/2} - q_1`, <= 1 | formula (60) |

- *Increase* of the penetration: a penetration already there cannot be reduced by a smaller h, and
  would block the simulation at `h_min`. (The prototype uses the penetration itself.)
- *Closes*: with a lasting contact, `|y_k|` stays with p > 0 and must not count.
- *Two half steps*: the violation is measured on each of them.
- **Norm**: maximum over the bodies, not a mean: one body among 10 000 must be able to reject the
  step. For `NewtonEulerDS`, translation and rotation angle between the two quaternions, with their
  own tolerances: a length and a quaternion must not be mixed.
- **Order**: p = 0 if a contact opens or closes in the step, otherwise 2 for theta = 1/2 and 1 for
  the other values.
- **At h_min**: exception by default, or warning and step accepted (option). An accumulation of
  impacts always ends there or below `tol_y`.
- **Final time**: the last step is cut to end at T; if less than 2h remains, two equal steps.

<a name="class"></a>
## The class

```cpp
struct AdaptiveStepOptions {
  double h_min, h_max;               // both required
  double atol = 1e-4, rtol = 0.;     // on the positions
  double atol_rotation = 1e-4;       // rad
  double tol_violation = 1e-4;       // length; infinity: criterion not used
  double alpha = 1., alpha_min = 0.5, alpha_max = 5.;
  bool estimate = true;              // false: one solve per step, no comparison with h/2
  bool stop_at_h_min = true;
};

class AdaptiveTimeStepping : public TimeStepping {
 public:
  AdaptiveTimeStepping(nsds, double t0, double h0, AdaptiveStepOptions options);
  void advanceToEvent() override;    // attempts until a step is accepted
  double acceptedTimeStep() const;   // length of the last accepted step
  const StepStatistics& statistics() const;  // accepted, rejected per criterion, smallest h
  void setStepCriterion(std::function<double(const Simulation&)>);  // user criterion, rejects if > 1
};
```

The formulas are free functions without simulation, tested alone, in the direction of
[KERNEL_INTEGRATOR_FUNCTIONS.md](KERNEL_INTEGRATOR_FUNCTIONS.md):

```cpp
namespace siconos::simulation::step_control {
double scaledError(q1, q12, q0, atol, rtol);                               // (59), (61)
double nextStep(double h, double error, int p, alpha, alpha_min, alpha_max);  // (60)
double violation(double y_k, double y_k1, double p_k, double p_k1);
}
```

**A derived class or a controller?** The other plan has a small class `StepController` given to
`TimeStepping`. A derived class is simpler to use and leaves `TimeStepping` untouched, but it does
not combine with `TimeSteppingDirectProjection`. To keep this possible, rejecting a step
stays in `TimeStepping`, and the criteria in the free functions; the class contains only the loop. It
replaces `StepController`.

<a name="step"></a>
## Course of a step

```
advanceToEvent()
  initialize()                         once: graphs, contact detection at q_k
  save the state at t_k
  repeat
    step h                             -> keep a copy of q_1; solver failed: h/2, repeat
    put back t_k
    step h/2                           -> check solver and violation; commit in the memories
    step h/2                           -> check solver, violation, estimate
    accepted: h_next, end
    rejected: put back t_k, smaller h
```

- **The two half steps are kept**, not the step h: the result is better for the same cost.
- **One contact detection per accepted step.** The gaps and H are recomputed at the middle, on the
  same set of contacts. A second detection could change the manifolds of Bullet.
- With the violation checked after the first half step, a rejection there saves one solve.
- After `computeOneStep()`, the memories hold the middle of the step, and `timeStep()` gives h/2. The
  outputs are written at t_{k+1}, as today. The user reads `acceptedTimeStep()`.
- Sensors and actuators: the step ends at their next event at the latest.
- `estimate = false`: only one step h per attempt, no copy of the state besides the memories.

<a name="missing"></a>
## What is missing in the kernel

| Need | Today | Stage |
|---|---|---|
| Put back the state at t_k | written by hand in `TimeSteppingCombinedProjection`, for some DSs | R2 |
| Choose the next instant | instants fixed at the construction, two created ahead in `EventsManager`; `getTkp1()` reads the discretisation | R2 |
| Success of the step | `info` is local to `newtonSolve`; `isNewtonConverge()` stays false in the linear case | R2 |
| Run a step again without the detection | `advanceToEvent` calls `initialize()`, which does both | R2 |
| W follows h | done (`updateForTimeStep`); must be called at each attempt | - |
| Return to t_k **after** the first half step | the memories then hold the middle: a separate copy is needed | part of R4 |

Only a part of R4 is needed: a copy in memory, with a fixed set of contacts. Neither file, nor contact
matching.

<a name="cost"></a>
## Cost

- **Solves**: three per attempt with the estimate, for two half steps kept: 1.5 times the cost of the
  same trajectory without control, plus the rejections: 27 % to 56 % of the
  attempts in the prototype (estimate + violation), more as the tolerance decreases. A rejection
  found on the first half step costs two solves instead of three (not counted in the trial).
- **Factorizations**: for a linear system, W is computed once today. With h, h/2, h/2, it changes
  twice per attempt. Remedy: keep the last two W, and choose h among `h_max / 2^n`, so that they are
  used again. Not needed for the nonlinear systems, whose W is recomputed anyway. *To be
  measured*, as is the effect of the rounding of h on the number of steps.
- **Memory**: one copy of the state, about 200 bytes per rigid body in 3D (*estimate*).

<a name="stages"></a>
## Stages

| Stage | Content | Accepted when |
|---|---|---|
| A0 = R2 | Reject a step, choose the next instant, success of a step | criteria of R2: rejected and computed again with the same h = bitwise identical |
| A1 | Class with `estimate = false`: solver and violation; free functions; statistics; python | fixed h (h_min = h_max) = `TimeStepping` bitwise; bouncing ball: error close to `variableStepBouncingBall` for the same tolerance, in **one** simulation; a case where Newton fails with a constant step runs to the end |
| A2 | Copy of the state, two half steps, estimate | the two examples of the paper: numbers of solves and errors of the [trial](#trial); impact in the last quarter of a step detected |
| A3 | Two W kept, h among powers of two | same errors; number of factorizations and time measured on a FEM case |
| A4 | Rigid bodies in 3D, friction, Bullet; `mechanics_run.py` with `output_dt` | stack at rest stays at rest without a fall of h to `h_min`; time compared with a constant step at the same error |
| A5 (separate) | Algorithm 1: Runge-Kutta on the smooth parts, Moreau around the events | to be designed: needs a Runge-Kutta integrator for the index-1 problem, absent from the kernel |

A1 already gives the useful part when impacts dominate. Tests: extension of `TimeSteppingSchemesTest`;
example: the bouncing ball of the tutorials. Documentation: `TIME_STEPPING_SCHEMES.md`, Doxygen.

<a name="done"></a>
## A0 to A2: differences with the plan

- **Third measure of the violation**: distance `h max(0, -U_k)` travelled in the step where a contact
  closes. The gap and the penetration may both be small by chance with a large step. See
  [the measurements](TIME_STEPPING_SCHEMES.md#adaptive-step).
- **Growth**: without error estimate, formula (60) does not apply. h is doubled after 2 steps
  accepted at the first attempt.
- **Names**: `halving` (false by default) instead of `estimate`; `position_tolerance`,
  `relative_tolerance`, `rotation_tolerance`. The tolerances and `h_min`, `h_max` have no default value.
- **Estimate not used at the impacts** by default: the violation controls the steps in which a contact
  closes, the estimate the others. Option `halving_at_impacts` for both. Same result on the
  oscillator (1267 or 1272 solves, error 3.0e-4 at 1e-5).
- **Safety factor 0.9** instead of alpha = 1 (6 % to 10 % fewer solves at 1e-4 and 1e-5), and growth by 2 at most
  instead of 5, as in A1. No growth just after a rejection.
- **Cost against h_max**: on the oscillator, halving is not better than the violation alone with a
  well chosen `h_max`, see [the comparison](TIME_STEPPING_SCHEMES.md#adaptive-halving).
- **Damage**: `internalVariables_k` shared its vectors with the current internal variables, so the
  previous state was lost at each update. It is now a copy.
- **Not done**: sensors and actuators (exception), common function with
  `TimeSteppingCombinedProjection` (its own copy remains), measure of the energy on a nonlinear
  system, cohesive case.

<a name="limits"></a>
## Limits

- **Heuristic**: no proof of convergence in the paper, and no global error bound.
- **Many contacts**: with an impact in almost every step, p = 0 everywhere and h falls to `h_min`.
  The paper itself calls high accuracy "useless most of the time" for granular materials.
  Recommended there: solver criterion alone, and a large `tol_violation`.
- **Contacts recreated by the detection** have no `p_k`: a lasting contact would look like a closing
  one. To be treated before A4, and one reason for the test of the stack.
- **Energy**: a variable step loses the good behaviour of theta = 1/2 over long times; to be
  measured in A1.
- **Not supported at first** (exception): `NONLINEAR_FULL`, projections, `SchatzmanPaoliOSI`,
  `NewMarkAlphaOSI`, D1Minus. First-order systems: the state x would replace q; not studied.

<a name="decisions"></a>
## Decisions to take

1. **Class derived from `TimeStepping`**, instead of the `StepController` of the other plan?
   *Proposal: yes.*
2. **Violation active by default**, with the estimate? *Proposal: yes*, except with contact
   detection until A4.
3. **gamma**: leave 1/2 and rely on the violation, or set gamma = 1 in the adaptive mode? *Proposal:
   leave the integrator as the user set it.*
4. **Order**: A0, A1, A2, then A3 or A4? *Proposal: A3 only if the measure of A2 justifies it.*
5. **Default tolerances**: absolute lengths depend on the problem. *Proposal: no default for
   `atol` and `tol_violation`, required as `h_min` and `h_max`* (the values above are only examples).
