# Time-stepping schemes (kernel)

Developer notes on time-stepping schemes of the kernel (`kernel/src/simulation`). The FEM
elastoplastic scheme is in [FEM_PLASTICITY_SCHEME.md](FEM_PLASTICITY_SCHEME.md).

Contents:

- [operators: who owns what (DS, OSI, OSNS)](#operators)
- [projected Moreau–Jean schemes](#projection)
- [Schatzman–Paoli scheme](#schatzman-paoli)
- [variable time step](#variable-step)
- [Runge-Kutta in the smooth parts](#hybrid)
- [event-driven scheme with the generalized-α integrator](#newmark-alpha)
- [linear diagonal systems and constant forcing terms](#diagonal-constant-b)

<a id="operators"></a>

## Operators: who owns what

The scheme owns its coefficients, the dynamical system (DS) its operators and their storage,
and the one-step nonsmooth problem (OSNS) only combines what the integrator (OSI) gives it.
Two interfaces separate them; neither side tests the type of the other.

<a id="osi-operators"></a>

### Operators given by the OSI to the OSNS (`OneStepIntegrator`)

The discretised dynamics is `W v_{k+1} = q + H p_{k+1}`. The reduced problems need
`Hᵀ W⁻¹ H`, the global ones `W`, `q` and `H`.

| function | role | default |
|---|---|---|
| `applyInverseIterationMatrix(ds, X, osnsp)` | `X ← W⁻¹ X` | LU saved in the graph; throws if there is none |
| `discretizeInputBlock(inter, prop, ds, B, osnsp)` | first-order systems: `B ← W⁻¹ B`, returns the coefficient of the input (`h`) | `W⁻¹ B`, `h` |
| `applyCompliance(inter, block)` | compliant relations: `block ← θ block + D/h`, once per interaction | nothing |
| `inverseIterationMatrix(ds)` | `W⁻¹` as a matrix | throws |
| `theta()` | θ of the scheme | throws |
| `globalRhs(ds, q)`, `setGlobalVelocity(ds, v)` | right-hand side and solution of the global problem | throws |
| `NonSmoothLawContributionToOutput(inter, osnsp)`, `osnsp_rhs_position(vd, indexSet)` | terms of the right-hand side | throws |

`osnsp` is an argument because the matrix may depend on the problem being solved: with
`NewMarkAlphaOSI`, `W` is the mass matrix for the acceleration problem of the event-driven
scheme. Overrides: `CvodeOSI`, `D1MinusLinearOSI` (mass matrix), `NewMarkAlphaOSI`,
`ZeroOrderHoldOSI` (`B_d`, coefficient 1), `EulerMoreauOSI` (γ), `MoreauJeanBilbaoOSI`
(diagonal), `MoreauJeanOSI`, `MoreauJeanGOSI` and the two `fem` integrators.

An integrator without the requested operator throws. Before, a missing LU factorization was
silently replaced by the identity.

<a id="ds-operators"></a>

### Operators given by the DS to the OSI (`SecondOrderDS`)

With `C = −∂F/∂v` and `K = −∂F/∂q` (`−∂F/∂q T(q)` for a `NewtonEulerDS`):

| function | role |
|---|---|
| `velocity()`, `velocityMemory()` | `q̇` or the twist |
| `updateMass()`, `addMassTimes(v, out)` | `out += M v` |
| `solveMass(x)` (`LagrangianDS` only) | `x = M(q)⁻¹ x` |
| `addDampingTimes(v, c, out)`, `addStiffnessTimes(q, c, out)`, `addExternalForces(t, c, out)` | linear systems (`isLinear()`) |
| `computeForces(v, q, t)`, `addForces(c, out)`, `hasForces()` | `out += c F(v, q, t)` |
| `computePosition(a, v, b, q)` | `q = q_k ⊕ (a v + b v_k)`: a sum, or a composition of rigid motions |
| `assembleIterationMatrix(t, cM, cC, cK, W)` | `W = cM M + cC C + cK K`, dense or sparse (`hasSparseIterationMatrix()`) |
| `hasDiagonalOperators()` | `W` is inverted term by term |

`MoreauJeanOSI` uses `W = M + hθ C + h²θ² K`, that is `(cM, cC, cK) = (1, hθ, h²θ²)`, and two
residuals only:

- **linear system**: `r = h C v_k + h²θ K v_k + h K q_k − h F_ext,θ`, `v_free = v_k − W⁻¹ r`;
  `W` is computed once, and the Newton loop needs one iteration (norm 0);
- **other systems**: `r = M(q)(v − v_k) − hθ F(v, q(v), t) − h(1−θ) F(v_k, q_k, t_k)`,
  `v_free = v − W⁻¹ r`, `W` recomputed at each iteration.

The boundary conditions are applied to `W` before its factorization.

<a id="bc-reaction"></a>**Reaction to the boundary conditions**
(`SecondOrderDS::reactionToBoundaryConditions`). With the prescribed velocities, the equation of
the step is `M (v_{k+1} − v_k) = h F_θ + p + r`, where `r` is the impulse of the supports,
non-zero on the prescribed rows `j` only. `MoreauJeanOSI` stores the opposite, the impulse of the
system on its supports:

`−r_j = p_j + h F_θ,j − (M (v_{k+1} − v_k))_j = p_j − r_j^res(v^α) − W_j (v_{k+1} − v^α)`

with `r^res(v^α)` the residual above before the boundary conditions are applied (its rows `j` are
saved in the work vector `residu_bc`), `v^α = v_k` for the linear systems and the Newton iterate
for the others, and `W_j` the row of the unconstrained matrix. `W` is assumed symmetric (its
columns are stored); for the nonlinear systems the last term vanishes at convergence. The value is
an impulse: divide it by `h` to get a mean force. A body held against its weight gives `h m g`.

Until 2026-12-27 the value was `p_j − W_j v`, without the forces nor `v_k`, with `v = v_{k+1}` for
the Lagrangian systems and `v_k` for the `NewtonEulerDS`: it was dominated by the momentum `−M v`
and was not a reaction. Not computed by `MoreauJeanGOSI` (which rejects the boundary conditions)
nor by `fem::MoreauJeanGOSI`. Test: `movingBoundaryMoreauJean` (balance of the impulses at each
step).

The FEM solid (`SolidLinearTIDS`) is a linear system with the unknown `x = [v; σ]`:
`M = diag(M, S)`, `C = [0 Bᵀ; −B 0]`, `K = 0`. `assembleIterationMatrix` then gives
`W = [M hθBᵀ; −hθB S]`, without any special case in the assembly
([FEM_PLASTICITY_SCHEME.md](FEM_PLASTICITY_SCHEME.md)). What remains specific in
`fem::integrators` is the split of `x` between the velocity and the stress (work vectors, state,
plastic rate).

To add a second-order DS, implement these functions; `MoreauJeanOSI` and `MoreauJeanGOSI` need
no change. Two branches on `NewtonEulerDS` remain in `MoreauJeanOSI`, for its kinematics (first
value of `q̇`, `T(q)` in `prepareNewtonIteration`).

Validation (2026-12-27): 42 of the 44 reference trajectories of `TimeSteppingSchemesTest` are
bitwise unchanged, the other two (double pendulum) differ by 6e-16; the outputs of
`bernoulliBeam`, `ballAgainstBernoulliBeam`, `plasticBernoulliBeam` and `T3-GOSI` are bitwise
unchanged. The tests `diagonalSystemMoreauJean`, `clampedNonlinearSystemMoreauJean`,
`movingBoundaryMoreauJean`, `nonlinearSystemMoreauJeanGOSI` and
`compliantContactMoreauJean` compare descriptions of the
same system (diagonal, dense, sparse, nonlinear; one or two DSs).

<a id="operators-fixes"></a>

### Defects fixed, and open ones

Fixed by the common code:

- `LagrangianLinearDiagonalDS` with `MoreauJeanOSI` diverged in the presence of contacts
  (`v_free = r − W⁻¹ r + v_k`, input overwritten by `v_free`), and lost the contribution of the
  first DS of an interaction between two such systems; its total forces were accumulated from one
  call to the next.
- `LagrangianCompliantLinearTIR`: `θ` and `D/h` were applied once per DS, hence twice for an
  interaction between two systems.
- `MoreauJeanGOSI` with a nonlinear `LagrangianDS` or `LagrangianSparseDS`: null pointer.
- Nonlinear systems with boundary conditions: `W` was factorized before the boundary conditions
  were applied.
- `MoreauJeanOSI::applyBoundaryConditions`, prescribed velocities that vary (`HarmonicBC`): the
  increment solves `W Δv = −r`, so the known terms are `r += W_:j Δv_j`, with
  `Δv_j = g_j(t_{k+1}) − v_j`; they were subtracted. The rows `r_j = −W_jj Δv_j` are now set in a
  second loop: with several coupled prescribed dofs, the column of one modified the row already
  set for another. No effect if `Δv_j = 0` (clamped dofs) or if `W` does not couple `j`. The
  results of the linear systems change: 1e-3 relative on the position for a chain of 3 masses,
  which now agrees with the scheme written by hand (test `movingBoundaryMoreauJean`).
- <a id="gosi-rhs"></a>`MoreauJeanGOSI`, nonlinear systems: the Newton iteration
  `W (v − v^α) = −r(v^α) + H p`, with `r(v) = M (v − v_k) − h F_θ(v)`, gives the global problem
  `W v = q + H p` with `q = W v^α − M (v^α − v_k) + h F_θ(v^α)`. The code used
  `q = W v_k + h F_θ(v^α)`, so its converged solution satisfied the scheme with `W` instead of
  `M`. Both agree if `W = M` (no gyroscopic term, stiffness or damping). The residual of the
  Newton loop had the same error. `q` is now computed in `computeFreeState`, after the update of
  `W`: before, it used the matrix of the previous iteration, so that the results were also wrong
  with a single Newton iteration (`v^α = v_k`). The results change for a `NewtonEulerDS` whose moments of inertia differ:
  4e-4 relative on a position after 0.24 s for a box thrown at 20 rad/s. The global and the reduced
  formulations now agree to 4e-14 (tests `gyroscopicBodyMoreauJeanGOSI`,
  `nonlinearSystemMoreauJeanGOSI`).

Open (scheme changes, not done):

- `fem::MoreauJeanOSI` (non-global) is unusable: NaN before (factor `h` missing on `F_ext`,
  `W` factorized before the boundary conditions), wrong solution now (`bernoulliBeam`). Use
  `fem::MoreauJeanGOSI`.
- The relative convergence criterion always holds with `MoreauJeanOSI` and `MoreauJeanGOSI`: the
  positions are no longer updated in `computeIteration`.
- `EulerMoreauOSI`: γ is applied to the diagonal blocks only.

---

<a id="projection"></a>

## Projected Moreau–Jean time-stepping schemes

This note describes the two projected Moreau–Jean schemes of the kernel, their
variants and options, how they map onto the code, and how they were validated.

- `TimeSteppingDirectProjection` + `MoreauJeanDirectProjectionOSI`: **Algorithm 1**
  (direct projection);
- `TimeSteppingCombinedProjection` + `MoreauJeanCombinedProjectionOSI`: **Algorithm 2**
  (combined projection);
- both use `MLCPProjectOnConstraints` for the position projection and the helpers of
  `ProjectionOnConstraintsTools.hpp` for the position update.

Reference: V. Acary, *Projected event-capturing time-stepping schemes for nonsmooth
mechanical systems with unilateral contact and Coulomb's friction*, Computer Methods in
Applied Mechanics and Engineering 256 (2013) 224–250 (below: **CMAME 2013**).

---

### 1. Problem and notation

Lagrangian system with unilateral constraints and Newton impact law:

```
M(q) dv = F(t, q, v) dt + G(q)ᵀ di,     q̇ = v,
0 ≤ g(q) ⊥ λ ≥ 0,                         (position level)
G(q) v⁺ = −e G(q) v⁻   if g(q) = 0         (impact law)
```

| symbol | meaning | in Siconos |
|---|---|---|
| `q, v` | positions, velocities | `ds->q()`, `ds->velocity()` |
| `q_k, v_k` | values at the beginning of the step | DS memories `qMemory()`, `velocityMemory()` |
| `g(q)` | gaps (constraints `g ≥ 0`) | interaction output `y(0)` |
| `G(q) = ∇g(q)ᵀ` | Jacobian of the constraints | `LagrangianR::contactMatrix()` (computed by `computeJach`) |
| `ġ = G v` | relative velocity | output `y(1)`; at the beginning of the step: memory `y_k(1)` |
| `W` | iteration matrix `M + hθC + h²θ²K` | `MoreauJeanOSI` (graph property `iterationMatrix`) |
| `θ` | θ-method parameter | `MoreauJeanOSI(theta)` |
| `γ` | forecast parameter of the activation rule | `MoreauJeanOSI::setGamma()`, default 1/2 |
| `e` | restitution coefficient | `NewtonImpactNSL` |
| `h` | time step | `TimeDiscretisation` |
| `λ` (level 1), `μ` (level 0) | velocity impulse, projection multiplier | `lambda(1)`, `lambda(0)` |
| `p(1) = Gᵀλ`, `p(0) = Gᵀμ` | inputs of level 1 and 0 | `ds->p(1)`, `ds->p(0)` |

#### Why project?

Moreau–Jean enforces the constraints at the velocity level only:
`0 ≤ G v_{k+1} + e G v_k ⊥ λ ≥ 0` on the contacts considered active. Between an
activation and the impact, the position update
`q_{k+1} = q_k + h(θ v_{k+1} + (1−θ) v_k)` can go below `g = 0` (penetration of
order `h·|v|`), and with persistent contacts the penetration drifts. The projected
schemes add a projection of the positions on the admissible set at the end of the
step. The velocities are **not** modified by the projection.

---

### 2. Algorithm 1: direct projection

Classes: `TimeSteppingDirectProjection`, `MoreauJeanDirectProjectionOSI`.

One step from `(q_k, v_k)`:

1. **Activation** (`MoreauJeanDirectProjectionOSI::addInteractionInIndexSet`, indexSet 1;
   rule `FIRSTWAY_ACTIVATION` compiled in `MoreauJeanDirectProjectionOSI.cpp`). With the
   linear forecast of the gap computed from the outputs at the beginning of the step,

   ```
   g̃_α = g_α(q_k) + γ h ġ_α(q_k, v_k)       (y(0) + γ h y(1))
   ```

   - add α if `g̃_α ≤ activateYPosThreshold()` (default `1e-7`);
   - remove α if `g̃_α > deactivateYPosThreshold()` (1e-7) **and**
     `ġ_α ≥ deactivateYVelThreshold()` (0).

   `γ = 1/2` unless `setGamma()` (or the `(theta, gamma)` constructor) is used.
2. **Velocity step** (`TimeStepping::newtonSolve`, OSNS `SICONOS_OSNSP_TS_VELOCITY`, input/output
   level 1, on indexSet 1):

   ```
   v_free = v_k + h W⁻¹ (θ F_{k+1} + (1−θ) F_k − ...)
   v_{k+1} = v_free + W⁻¹ G_αᵀ λ,   0 ≤ G_α (v_{k+1} + e v_k) ⊥ λ ≥ 0,   G = G(q_k)
   a = q_k + h (θ v_{k+1} + (1−θ) v_k)                       (DS positions after the step)
   ```
3. **Projection** (OSNS `SICONOS_OSNSP_TS_POS` = `MLCPProjectOnConstraints`, input/output
   level 0) on the interactions of `indexSet(_indexSetLevelForProjection)`:
   - level 0 (constructor argument `level = 0`): all the constraints, the setting of
     Algorithm 1;
   - level 1 (default): only the contacts active in the velocity step.

   Loop while a constraint is violated
   (`max(−g_α) > _constraintTolUnilateral` for unilateral constraints,
   `|g_α| > _constraintTol` for equality constraints, both 1e-8) and at most
   `_projectionMaxIteration` (10) times: solve the linearized projection
   (a complementarity problem for unilateral constraints) and update the
   positions with the rule of §4 (`ProjectionUpdate`).
4. The velocities `v_{k+1}` are kept.

Options: `setDoProj(false)` (no projection), `setDoOnlyProj(true)` (projection without
velocity step), `setProjectionMaxIteration`, `setConstraintTol`,
`setConstraintTolUnilateral`, `setProjectionUpdate`, `setProjectionTolq`.

---

### 3. Algorithm 2: combined projection

Classes: `TimeSteppingCombinedProjection`, `MoreauJeanCombinedProjectionOSI`.

The active set is not guessed by a forecast. It is built inside the step: start with
the empty set, do the step, add the constraints violated at the end of the step, and
restart the step with the enlarged set. The velocity problem and the position
projection use **the same active set**, and the projection is an **equality**
projection (the active contacts are held closed: `_doCombinedProjOnEquality = true`).

One step from `(q_k, v_k)`, with `A_0 = ∅` (indexSet 1 and 2 are cleared at the beginning
of `advanceToEvent()`):

```
for i = 0, 1, ...  (index set iterations, _nbIndexSetsIteration ≤ _kIndexSetMax = 50)
  1. velocity step on A_i:
       0 ≤ G_α(q_k) (v_{k+1} + e v_k) ⊥ λ_α ≥ 0,  α ∈ A_i
       a = q_k + h (θ v_{k+1} + (1−θ) v_k)
  2. projection on A_i (equality):
       while |g_α(q_j)| ≥ _constraintTolUnilateral for some α ∈ A_i  (≤ _projectionMaxIteration)
         solve  G_j G_jᵀ μ = −(right-hand side of §4),   update q (§4)
  3. A_{i+1} = A_i ∪ { α : g_α(q_{k+1}) < −_constraintTolUnilateral }
     if A_{i+1} = A_i : stop (index sets stable)
```

Call sequence in `TimeSteppingCombinedProjection::advanceToEvent()`:

```
initialize(); clear indexSet 1 and 2
while (!_isIndexSetsStable):
    _nbIndexSetsIteration++
    TimeStepping::newtonSolve()            # step 1
      └─ initializeNewtonSolve()
           └─ updateAndSwapAllOutput()     # overridden, see below
              updateIndexSets(); initializeOneStepNSProblem(); ...
    updateIndexSet(2)                      # indexSet 2 = indexSet 1
    computeCriteria()                      # y(0) = g(q), H = G(q) on indexSet 2
    [from_origin: saveProjectionOrigin()]
    while (running projection):            # step 2
        [from_origin: shiftProjectionRhs()]
        computeOneStepNSProblem(SICONOS_OSNSP_TS_POS); updateInput(0)
        updatePositionsAfterProjection(); updateWorldFromDS(); computeCriteria()
    update forces of the DS
    updateIndexSet(1)                      # step 3: add violated constraints
```

Points that matter for the correctness of the algorithm:

- **Each index set iteration restarts the step.** `newtonSolve()` begins with
  `initializeNewtonSolve()` → `updateAndSwapAllOutput()`, which computes the outputs at
  the current state and saves them in memory (`y_k`). That is right for the first
  iteration only. For `i ≥ 1`, `TimeSteppingCombinedProjection::updateAndSwapAllOutput()`
  resets the DS states to `(q_k, v_k)` (memories) and recomputes the outputs and
  Jacobians there, **without** swapping the memories. Otherwise (behaviour before the
  fix):
  - `y_k(1)` held the end-of-step relative velocity of the previous iteration, so the
    Newton law used `e·G v_free` instead of `e·G v_k` (bouncing ball:
    `v⁺ = 4.0172` instead of `0.9 × 4.4145 = 3.97305`);
  - the velocity problem was built with `G` at the end of the previous iteration instead
    of `G(q_k)` (rocking block: θ̇ error 2e-2 at the second impact).
- **Only violated constraints are activated** (`MoreauJeanCombinedProjectionOSI::
  addInteractionInIndexSet(inter, 1)`: `g_α < −ε`, `ε = constraintTolUnilateral()`).
  With the former rule `g_α ≤ 0`, a contact closed by the projection (`g = 0` exactly)
  was activated at the next step, and the equality projection then held it closed:
  the bouncing ball stayed glued to the ground (`q = 0` with `v > 0`, `μ < 0`).
- indexSet 2 is the whole indexSet 1 (`addInteractionInIndexSet(inter, 2)` returns
  `true`).

Only indexSet level 2 for the projection and `MoreauJeanCombinedProjectionOSI` are
supported.

---

### 4. The position projection and its variants

#### 4.1 The projection problem

Let `a` be the positions after the velocity step. The projection is

```
min_q ½ ‖q − a‖²   s.t.   g_α(q) = 0, α ∈ A     (Algorithm 2, equality on the active set)
                    or    g(q) ≥ 0               (Algorithm 1)
```

with first-order (KKT) conditions

```
q = a + G(q)ᵀ μ,    g_α(q) = 0                     (Algorithm 2)
q = a + G(q)ᵀ μ,    0 ≤ g(q) ⊥ μ ≥ 0               (Algorithm 1)
```

The constraints are nonlinear, so it is solved by a sequence of linearized projections.
Each iteration solves one MLCP (`MLCPProjectOnConstraints`), with matrix `G_j G_jᵀ`,
`G_j = G(q_j)`, `q_0 = a`. The MLCP right-hand side is the output `y(0)`
(`MLCPProjectOnConstraints::computeqBlock`). The solution `μ` is stored in `lambda(0)`, and
`updateInput(0)` computes `p(0) = G_jᵀ μ`.

The blocks of `G_j G_jᵀ` are the index-set properties `blockProj` (one per interaction, of
size `OSNSMatrixProjectOnConstraints::computeSizeForProjection`: 1 for the normal part of a
Newton impact law) and `upper_blockProj`/`lower_blockProj` (one per edge), not the
velocity-level `block`, `upper_block`, `lower_block`. `OSNSMatrixProjectOnConstraints`
assembles them in the dense (`NM_DENSE`) or the sparse block (`NM_SPARSE_BLOCK`) storage;
before 2026-12-13 the sparse block storage used the velocity-level blocks, which are not
computed in the index set of the projection (null pointers). The numerics MLCP solvers do
not accept `NM_SPARSE_BLOCK` yet: `TimeSteppingSchemesTest::beadsDirectProjection` checks
only that both storages give the same matrix.

#### 4.2 Variants (`enum class ProjectionUpdate`)

| variant | right-hand side `y(0)` | update | converges to |
|---|---|---|---|
| single linearization (`_projectionMaxIteration = 1`) | `g(a)` | `q = a + G(a)ᵀ μ` | `g(q) = O(κ‖μ‖²)`: not exactly on the manifold |
| **`incremental`** (default) | `g(q_j)` | `q_{j+1} = q_j + G_jᵀ λ_j` | a point of `g = 0` (Gauss–Newton on `g`), **not** the projection |
| **`from_origin`** | `g(q_j) + G_j (a − q_j)` | `q_{j+1} = a + G_jᵀ μ_j` | the fixed point `q = a + G(q)ᵀ μ`, `g = 0`: the projection |

(`κ` = curvature of `g`.)

**incremental.** Each iteration projects the current point `q_j` on the linearized
manifold at `q_j`. The limit `q*` satisfies `g(q*) = 0`, but
`q* − a = Σ_j G(q_j)ᵀ λ_j` is a combination of normals at different points. It is not
normal to the manifold at `q*`, so `q*` is not the closest point to `a`. The distance
between the two limits is `O(κ‖μ‖²)`: second order, but it changes the trajectory,
and on chaotic systems (the rocking block) it is amplified.

**from_origin.** Each iteration linearizes the constraint at `q_j` but projects
**from `a`**:
`g(q_j) + G_j (q − q_j) = 0` with `q = a + G_jᵀ μ` gives
`G_j G_jᵀ μ = −[g(q_j) + G_j (a − q_j)]`.
At a fixed point, `q = a + G(q)ᵀ μ` and `g(q) = 0`: these are exactly the KKT
conditions, so `q` is the projection of `a`. This is the projection of the Scilab code
Hots (`ProjectedMoreau.sci`, `CombinedProjectedMoreau.sci`), which reproduces the
figures of CMAME 2013.

**Linear constraints** (`G` constant): both variants coincide, and one iteration is
enough (ball, column of beads: the results are identical to round-off).

**Cost.** Same matrix and the same number of MLCPs per iteration. from_origin needs the
saved origin `a` (one vector per DS) and one product `G_j (a − q_j)` per interaction.
Both iterations converge linearly, at a rate `O(κ‖μ‖)`.

**Stopping test.** The loop continues while a constraint is violated by more than the
tolerances (§2, §3). With from_origin it also continues while
`‖q_{j+1} − q_j‖_∞ > _projectionTolq` (default 1e-12, the `fptol` of Hots).
Otherwise the loop would stop as soon as `|g| < tol`, before the normality has
converged. On the rocking block, the default `_projectionMaxIteration` is enough
(10 and 100 iterations give identical results).

**Implementation** (`ProjectionOnConstraintsTools.hpp/.cpp`, shared by both
time-stepping classes):

- `saveProjectionOrigin(nsds, a)`: before the loop, `a[ds] = q`;
- `shiftProjectionRhs(indexSet, a)`: after `computeCriteria()` (which computes
  `y(0) = g(q_j)` and `H = G(q_j)`), `y(0) += H (a − q_j)`, with `a − q_j` concatenated
  over the source and target DS of the interaction (order of the columns of `H`).
  `y(0)` is recomputed by the next `computeCriteria()`, and `MLCPProjectOnConstraints`
  is unchanged;
- `updatePositionsAfterProjection(nsds, a, mode)`: `q += p(0)` or `q = a + p(0)`.
  It returns `‖q_{j+1} − q_j‖_∞`.

Usage:

```cpp
auto s = std::make_shared<siconos::simulation::TimeSteppingCombinedProjection>(
    nsds, td, osi, osnspb_velo, osnspb_pos);
s->setProjectionUpdate(siconos::simulation::ProjectionUpdate::from_origin);
s->setProjectionTolq(1e-12);  // default
```

```python
import siconos.simulation as ss

s = ss.TimeSteppingDirectProjection(nsds, td, osi, lcp, mlcp_pos, 0)
s.setProjectionUpdate(ss.ProjectionUpdate.from_origin)
```

(`TimeSteppingCombinedProjection` has no Python binding.)

#### 4.3 Metric

The projection is Euclidean (`MLCPProjectOnConstraints::_useMassNormalization = false`,
default). With `_useMassNormalization = true` the MLCP matrix is `G W⁻¹ Gᵀ` (projection
in the metric of `W`). The update, however, is still `q += Gᵀ λ` instead of
`q += W⁻¹ Gᵀ λ`, so the mass-weighted projection is currently **inconsistent**. It
would need to be fixed (update with `W⁻¹ Gᵀ λ`) before use.

---

### 5. Differences with the Scilab code Hots (and its Python port)

Hots is the Scilab code used for CMAME 2013. Its Python port, hots-python, reproduces
the Scilab results to 1e-13 and Figs. 4–7 and 9 of the article. Besides the projection
update (§4.2), the following conventions differ. Each one changes the results of the
rocking block (`RockingBlockTS-*` example data):

| | Siconos | Hots | effect on the rocking block |
|---|---|---|---|
| projection update (both algorithms) | `incremental` (default) or `from_origin` | from origin (fixed point, `fptol = 1e-12`) | 1.1e-6 at the first impact, 6e-6 over the run (Alg. 2) |
| forecast of the activation rule (Alg. 1) | linear: `g + γ h G v` | nonlinear: `g(q_k + γ h v_k)`, rule (61); rule (62) "free" forecast available | with the threshold below, the activation of a contact flips at t = 1.35 (nonlinear forecast gap 4.0e-7): max difference 1.6e-1 afterwards |
| `γ` (Alg. 1) | 1/2 | 1 (default of `projected_moreau_step`) | different impact sequence from the first impact: max difference 6.2 (the former `RockingBlockTSProj.ref` was computed with γ = 1) |
| activation threshold (Alg. 1) | 1e-7 | 1e-10 | same flip at t = 1.35 (with a threshold ≥ 1e-6, the nonlinear forecast gives the Siconos result) |
| Jacobian of the velocity Newton law (Alg. 1) | `G(q_k)` | `G` at the forecast point `q_k + γ h v_k` | first difference at the impact at t = 0.85, max difference 1.5 |
| projection (Alg. 1) | iterated until `g ≥ −tol` | one linearization (`fpitermax = 0`) by default | none on this example (one iteration was always enough) |
| activation (Alg. 2) | `g < −_constraintTolUnilateral` (1e-8 by default) | `g < −tolactive` (1e-10) | not measured (the comparisons use 1e-8 in both codes) |

With the Siconos conventions reproduced in Python, the two codes agree to round-off
(next section).

---

### 6. Validation

hots-python: <https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/hots-python>.
The comparison of the `TimeSteppingSchemesTest` trajectories with hots-python is a ctest
of the kernel, enabled with `-DWITH_HOTS_VALIDATION=ON` (hots-python is cloned at configure
time; `-DHOTS_PYTHON_DIR=<clone>` uses an existing clone, `HOTS_PYTHON_GIT_REPOSITORY` /
`HOTS_PYTHON_GIT_TAG` choose the repository and the version):

```bash
cmake -DWITH_HOTS_VALIDATION=ON .
ctest -R "TimeSteppingSchemesTest_dump|TimeSteppingSchemes_vs_hots"
```

#### 6.1 Procedure

hots-python is run on the time grid of the Siconos output, with a model built from the
data of the example. For the rocking block of `RockingBlockTS-*.cpp`:

```python
import math, numpy as np
from hots.model import Model
from hots.models import _zero_fint, _zero_kc
from hots.projected import combined_projected_moreau_fixed

LB, HB = 0.2, 0.1  # contact geometry of the example (LBlock, HBlock)
I = (1.5**2 + 1.0**2) / 12  # inertia (HeightBlock = 1.5, LengthBlock = 1)
M = np.diag([1.0, 1.0, I])
fext = np.array([0.0, -9.81, 0.0])


def g(q):
    c, s = math.cos(q[2]), math.sin(q[2])
    return np.array(
        [q[1] - 0.5 * LB * s - 0.5 * HB * c, q[1] + 0.5 * LB * s - 0.5 * HB * c]
    )


def G(q):
    c, s = math.cos(q[2]), math.sin(q[2])
    return np.array(
        [[0, 1, -0.5 * LB * c + 0.5 * HB * s], [0, 1, 0.5 * LB * c + 0.5 * HB * s]]
    )


model = Model(
    name="RB",
    q0=[0, 1.0, 0.2],
    v0=np.zeros(3),
    mass=lambda q, t: M,
    fint=_zero_fint(3),
    fext=lambda t: fext,
    nabla_fint=_zero_kc(3),
    h=g,
    nabla_h=G,
    e=0.5,
    is_linear=False,
)

dat = np.loadtxt("RockingBlockTS-Combined-FromOrigin.dat")
tr = combined_projected_moreau_fixed(
    dat[:, 0], model, theta=0.50001, tolactive=1e-8, fpitermax=100, fptol=1e-12
)
err = np.abs(dat[:, 1:7] - np.hstack([tr.q, tr.v])).max()
```

For Algorithm 1 with the Siconos conventions, the step of `hots/projected.py` is
modified accordingly: linear forecast, `γ = 1/2`, `G(q_k)` in the velocity problem,
threshold 1e-7, and a projection only when a constraint is violated by more than 1e-8.
For the `incremental` variant, the projection loop of Python is replaced by
`q ← q + G(q)ᵀλ, G Gᵀ λ = −g(q)` until `|g| < 1e-8`.

#### 6.2 Results

| example (siconos-tutorials) | variant | compared with | max error on (q, v) |
|---|---|---|---|
| `BouncingBallTS-MoreauJeanCombinedProjectionOSI` (e = 0.9, h = 5e-3, T = 10) | incremental | Hots Alg. 2 | 1e-10 (q), 2e-14 (v); identical to the existing ref |
| same | from_origin | ref | 9e-16 (linear constraint) |
| `ColumnOfBeadsTS-CombinedProjection` | from_origin | ref | 9e-16 (linear constraints) |
| `RockingBlockTS-CombinedProjection` | incremental | Hots Alg. 2 with incremental update | 2.2e-15 |
| same | incremental | Hots Alg. 2 (exact projection) | 6.3e-6 |
| same | **from_origin** | **Hots Alg. 2** | **4.0e-15** |
| `RockingBlockTS-ProjectOnConstraints` (Alg. 1, level 0) | incremental | Alg. 1 with γ = 1/2, `G(q_k)`, single linearization | 2.2e-15 |
| same | **from_origin** | Alg. 1, Siconos conventions, exact projection | **2.2e-15** |

Before the fixes of §3, the bouncing ball (combined) stayed on the ground after the first
impact (error 7.5 on the ref), and the rocking block (combined) differed from Hots by
0.157.

Reference files:

| file | content |
|---|---|
| `RockingBlock/RockingBlockTS-Combined.ref` | Alg. 2, incremental |
| `RockingBlock/RockingBlockTS-Combined-FromOrigin.ref` | Alg. 2, from_origin |
| `RockingBlock/RockingBlockTSProj.ref` | Alg. 1, incremental |
| `RockingBlock/RockingBlockTSProj-FromOrigin.ref` | Alg. 1, from_origin |
| `BouncingBall/BouncingBallTS-MoreauJeanCombinedProjectionOSI.ref` | Alg. 2 (unchanged) |

The two RockingBlock examples run both variants (`simulate(ProjectionUpdate, name)`).

---

### 7. Known limitations

- `ProjectionUpdate::from_origin` is implemented for Lagrangian systems only
  (`LagrangianDS`, `LagrangianSparseDS`, Lagrangian relations). With `NewtonEulerDS`, the
  positions contain a quaternion that is normalized after each update (`normalizeq`),
  which breaks the fixed point; an exception is thrown.
- The mass-weighted projection (`_useMassNormalization`) is inconsistent (§4.3).
- The new members (`_projectionUpdate`, `_projectionTolq`) are not in the generated
  serialization lists (`io/src/generation/SiconosFull*Generated.hpp`).
- Other examples using the combined scheme still fail against their refs
  (`SliderCrankMoreauJeanCombinedProjectionOSI`, `JointsTests_*_MoreauJeanCombinedProjection`,
  NewtonEuler), as on the main branch, as does `ColumnOfBeadsTS-ProjectOnConstraints`;
  they have not been compared with a reference implementation.

*(Formerly `docs/devel/PROJECTION_SCHEMES.md`.)*

<a id="schatzman-paoli"></a>

## Schatzman–Paoli time-stepping scheme (`SchatzmanPaoliOSI`)

This note describes the Schatzman–Paoli scheme of the kernel, how it maps onto the code,
the bugs fixed in November 2026 and how the scheme was validated.

References: M. Schatzman, *A class of nonlinear differential equations of second order
in time*, Nonlinear Analysis 2 (1978); L. Paoli, M. Schatzman, *A numerical scheme for
impact problems I & II*, SIAM J. Numer. Anal. 40 (2002); V. Acary, B. Brogliato,
*Numerical Methods for Nonsmooth Dynamical Systems*, Springer (2008), §10.

---

### 1. Problem and scheme

Linear time-invariant Lagrangian system (`LagrangianLinearTIDS` only) with unilateral
constraints and a Newton impact law:

```
M q'' + C q' + K q = F_ext(t) + Gᵀ λ,      g(q) = H q + b ≥ 0,   0 ≤ g(q) ⊥ λ ≥ 0
```

The scheme is a two-step (central difference) scheme on the positions. The impact law
is not written on the velocities but on the positions: the constraint is imposed on a
combination of the new and the old gaps. With `Δ²q = q_{k+1} − 2 q_k + q_{k−1}`:

```
M Δ²q + h² C (θ (q_{k+1} − q_{k−1}) / (2h) + (1 − θ) v_k)
      + h² K (θ² q_{k+1} + (1 − θ²) q_k)
      − h² (θ F_ext(t_{k+1}) + (1 − θ) F_ext(t_k))  =  Gᵀ r_{k+1}

0 ≤ g(q_{k+1}) + e g(q_{k−1})  ⊥  r_{k+1} ≥ 0

v_{k+1} = (q_{k+1} − q_{k−1}) / (2h)
```

For a ball arriving on the ground (`g(q_{k−1}) > 0`, `g(q_{k+1}) = −e g(q_{k−1}) < 0`),
the restitution is obtained on the positions over two steps: this is the discrete
counterpart of `g'(t⁺) = −e g'(t⁻)`. The scheme lets the gaps become slightly negative,
by O(h) at an impact.

### 2. Mapping onto the code

| step | formula | code (`SchatzmanPaoliOSI.cpp`) |
|---|---|---|
| iteration matrix | `W = M + (hθ/2) C + h² θ² K` | `initializeIterationMatrix` |
| free residual | left-hand side above at `q_{k+1} = q_k` | `computeResidu` (`RESIDU_FREE`) |
| free position | `q_free = q_k − W⁻¹ RESIDU_FREE` | `computeFreeState` (`FREE`) |
| LCP | `w = H W⁻¹ Hᵀ r + g(q_free) + e g(q_{k−1})` | `computeFreeOutput`, `_NSLEffectOnFreeOutput` |
| update | `q_{k+1} = q_free + W⁻¹ Hᵀ r`, `v_{k+1}` centred | `updateState` |

Notes:

- The LCP is written on index set 0 (all the constraints are always in the LCP).
- `g(q_{k−1})` is read in the memory of the output: `Interaction::yMemory(0)`, entry 1
  (entry 0 is `g(q_k)`). The memories have depth `_steps = 2`.
- r is stored in `p[0]`, `λ = r` at level 0.
- `θ` weighs the external forces, the damping and the stiffness. `θ = 1/2` gives a
  second-order scheme.

#### Start of the two-step scheme

At `t_0`, the position memory must hold `(q_0, q_{−1})`. `initializeWorkVectorsForDS`
sets

```
q_{−1} = q_0 − h v_0 + h²/2 M⁻¹ (F_ext(t_0) − K q_0 − C v_0)
```

so that the first free step gives the second-order Taylor expansion of `q_1` (exact for
constant forces). The output memory is filled with `g(q_0)` twice. This is only an
approximation of `g(q_{−1})`, and it matters only if a contact is active at `t_0` with
`e > 0`.

#### Memory of the output

`TimeStepping::initializeNewtonSolve` calls `OneStepIntegrator::updateAndSwapAllOutput`
at the beginning of every step, after the event of the previous step has pushed the
outputs in memory (`TimeDiscretisationEvent::process` → `pushInteractionsInMemory`). For
a one-step integrator (memory of depth 1), pushing the output again is harmless. For the
two-step integrator, it would replace `g(q_{k−1})` by `g(q_k)`. Once the memory holds
`_steps` values, `updateAndSwapAllOutput` therefore only refreshes the latest entry
(`Interaction::updateLatestInMemory`).

### 3. Bugs fixed (November 2026)

1. **One-step shift at the start.** The memories were started with
   `(q_{−1}, q_0) := (q_0, q_0 + h v_0)`: the whole trajectory was one step ahead (the
   value computed at `t_k` was the one of `t_{k+1}`).
2. **Impact law on `g(q_k)` instead of `g(q_{k−1})`.** The output was pushed three times
   per step (once by the event, twice by `updateAndSwapAllOutput`), so both entries of
   the memory held `g(q_k)`. The scheme solved `0 ≤ g(q_{k+1}) + e g(q_k) ⊥ r ≥ 0`, which
   is not consistent with the impact law: the restitution was wrong.
3. **Stiffness replaced by the identity.** `computeResidu` used
   `h² hasStiffnessMatrix() q_k` (a bool) instead of `h² K q_k` (regression of the
   refactoring; master used K).

Bugs 1 and 2 were found by comparing with hots-python. They were present on master too
(the reference of `BouncingBallTS-SchatzmanPaoliOSI` reproduced them).

### 4. Validation

Python script: `kernel/src/simulation/test/validate_with_hots.py` (run the CppUnit test
`TimeSteppingSchemesTest` with `SICONOS_TEST_DUMP_TRAJECTORIES=1` first).
It is also the ctest `TimeSteppingSchemes_vs_hots` when the kernel is configured with
`-DWITH_HOTS_VALIDATION=ON` (hots-python,
<https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/hots-python>, is then cloned at
configure time).

| case | reference | max \|q − q_ref\| |
|---|---|---|
| `beadsSchatzmanPaoli` (3 beads, 3 contacts, e = 0.8) | `hots.paoli_schatzman.paoli_schatzman_fixed` | 5.6e-12 |
| `springChainSchatzmanPaoli` (5 masses, K, C, 2 contacts) | `paoli_with_kc` (the formulas of §1 in Python) | 3.2e-15 |
| `BouncingBallTS-SchatzmanPaoliOSI` (tutorials), t ≤ 6 s | `paoli_schatzman_fixed` | 1.4e-13 |
| same, 6 s < t ≤ 10 s (ball at rest, \|q\| ≈ 1e-11) | same | 5.8e-7 (round-off in the micro-bounces) |

The hots scheme (a port of the Scilab `PaoliLinearOnestep`) starts with one Moreau step.
That start is the same as the Taylor start for constant forces. Its stiffness and damping
terms differ from §1: `h² K (θ q_{k+1} + (1 − θ) q_k)` and a damping term in
`(q_{k+1} + q_k)`. On `springChainSchatzmanPaoli` before the first impact (t < 0.0525), the
error against the exact solution (matrix exponential) is:

- Siconos (§1): 7.3e-5, which is O(h²) for h = 2.5e-3;
- hots: 3.5e-3.

So hots is not used as the reference for systems with K or C.

Kernel refs: `beadsSchatzmanPaoli.ref` (regenerated), `springChainSchatzmanPaoli.ref`
(new). Tutorials: `BouncingBallTS-SchatzmanPaoliOSI.ref` (regenerated).

*(Formerly `docs/devel/SCHATZMAN_PAOLI_SCHEME.md`.)*

<a id="variable-step"></a>

## Variable time step

The length of the step `h_k = t_{k+1} − t_k` changes in three cases:

- the `TimeDiscretisation` is built from a vector of instants (it must contain two instants
  after the last computed step: the events manager looks ahead);
- an event of another kind (sensor, actuator) falls between two instants of the discretisation;
- an impact is located inside a step (`EventDriven`): the step is split in two.

The last two cases occur with a constant discretisation, so `TimeDiscretisation::hConst()` does
not tell whether `h` is constant.

### 1. What depends on h

The iteration matrix `W` contains `h`: `M + hθC + h²θ²K` for the Moreau–Jean schemes, `M − hθA`
for Euler–Moreau, `M (1−α_m)/(βh²) + …` for the generalized-α scheme. For a nonlinear system it is
computed during each step. For a system with constant operators it is computed **once**, at the
initialization of the system. Before December 2026 it was never computed again, and a change of
`h` gave a wrong result without any message (`W` of the first step, residual with the new `h`).

`OneStepIntegrator::updateForTimeStep()`, called by `Simulation::initialize()` at the beginning of
each step, corrects this:

1. the graph of the dynamical systems keeps the `h` used for `W`
   (`DynamicalSystemProperties::iterationMatrixTimeStep`);
2. if `|h − h_W| > 1e-10 h + 16 ε max(|t_k|, |t_{k+1}|)`, `W` and everything computed from it
   (factorization, inverse, columns of the boundary conditions) are removed from the graph and
   computed by the initialization function of the integrator (`recomputeIterationMatrix`);
3. the one-step problems are told (`OneStepNSProblem::iterationMatricesChanged()`): what they keep
   from one step to the next and depends on `W` is assembled again.

The threshold is needed because `t_{k+1} − t_k` is only known up to the round-off on the times.
With a constant step, `W` is never computed again: the results do not change by a single bit.
With a change of `h` at each step, the cost is one assembly and one factorization of `W` per step
and per linear system.

| integrator | systems with a constant W | when h changes |
|---|---|---|
| `MoreauJeanOSI`, its projected variants, `MoreauJeanGOSI`, FEM versions | linear | recomputed |
| `MoreauJeanBilbaoOSI` | all (linear, diagonal) | recomputed, with its coefficients |
| `EulerMoreauOSI` | time-invariant (recomputed for all of them) | recomputed |
| `NewMarkAlphaOSI` | linear | recomputed |
| `SchatzmanPaoliOSI` | all | **exception**: the two-step formula is written for a constant step |
| `ZeroOrderHoldOSI` | matrices of `MatrixIntegrator`, on its own copy of the discretisation | integrated at each step if the discretisation is not constant |
| `D1MinusLinearOSI`, ODE integrators | none | nothing to do |

A new integrator which keeps `W` must implement `hasConstantIterationMatrix(ds)` and
`recomputeIterationMatrix(time, ds)`.

`fem::nonsmooth_formulations::Plasticity` keeps the assembled problem (W, H, q, b) and its
condensation: they are dropped when `W` changes. The warm start is kept.

### 2. h in the one-step problems

The one-step problems read `h` with `Simulation::integrationTimeStep()`: the step of the
discretisation, unless an event has split the step. They used the step of the discretisation
(`currentTimeStep()`) in all cases.

### 3. Copy of a TimeDiscretisation

`timeStep` and `getTk` are functions which refer to the attributes of their object. The copy
constructor copied them: they referred to the original (possibly destroyed), and the copy of a
variable discretisation was declared constant. They are now built for the copy. This is what
gave wrong matrices to `ZeroOrderHoldOSI` with a variable step.

### 4. Limitations

- `ZeroOrderHoldOSI` follows the discretisation, not the events which split a step.
- The controllers and observers (`PID`, `LuenbergerObserver`, `SlidingReducedOrderObserver`) use
  the step of the discretisation of the simulation.

### 5. Validation

Trajectories with steps `h, 2h, h/2, h` (40 to 100 steps of each) are compared with a sequence of
simulations with a constant step, each one started from the final state of the previous one
(`TimeSteppingSchemesTest::variableStep*`). Differences relative to the largest component (q, v or
x, gaps, multipliers):

| case | before | now |
|---|---|---|
| `springChain` (K, C, 2 contacts), dense and sparse, `MoreauJeanOSI` | 2.3e-3 | 2.3e-15 |
| same, first mass clamped | 2.5e-3 | 1.8e-15 |
| same, not clamped, direct projection | 1.9e-3 | 1.8e-15 |
| `frictionOscillator`, dense and sparse, `MoreauJeanOSI` and `MoreauJeanGOSI` | 8.1e-4 | 1.2e-15 |
| `oscillators` (diagonal stiffness), `MoreauJeanBilbaoOSI` | 9.7e-4 | 8.1e-14 |
| `circuitRLCD`, `EulerMoreauOSI` | 0.75 | 9.9e-14 |

Comparisons with exact solutions:

| case | before | now |
|---|---|---|
| plasticity, uniaxial tension, steps h, h/2, h, 2h (`testVonMisesTension`) | 0.2 | 2.0e-7 (same as with a constant step) |
| `NewMarkAlphaOSI`, oscillator, steps 3h/2 and h/2 alternately (error 2.9e-3 with a constant step) | diverges | 4.2e-3 |
| `ZeroOrderHoldOSI`, x' = −x (`ZOHTest::testVariableStep`) | abort (copy of the discretisation) | below 1e-10 |

The Newton loop of `EventDriven` with `NewMarkAlphaOSI` iterates on the residual: a wrong `W`
slowed it down, or made it diverge, but a converged step was correct.

<a id="step-choice-impacts"></a>

### 6. Choice of the step with impacts

The velocity jumps at an impact, and the event-capturing schemes are of order 0 there: an
estimate of the error based on the order of the scheme cannot choose the step. The violation of
the constraints can be measured instead. For the step `k → k+1`, with the gap `y` and the
impulse `p`:

- penetration: `max(0, −y_{k+1})`;
- gap at the impact: `|y_k|` if `p_{k+1} > 0` (violation of `y p = 0`).

Both are needed. The contact is activated on the forecast `y_k + γ h v_k ≤ 0`, so the impact may
come too early: the gap is open, there is no penetration, and the impact is at a wrong instant.

Example: ball dropped from 1 m, `e = 0.9`, `T = 3` (4 impacts), `θ = 1/2` (the flights are then
exact). The steps whose violation is larger than `tol` are cut in two with the step before them,
and the simulation is done again, starting from 60 equal steps:

| criterion | tol | steps | maximal error on q | constant step, same number |
|---|---|---|---|---|
| penetration only (prototype of the scheme in Python) | 1e-3 to 1e-5 | 82 | 9.0e-2 | 0.32 |
| both | 1e-3 | 125 | 1.5e-2 | 0.22 |
| both | 1e-4 | 171 | 7.6e-4 | 0.11 |
| both | 1e-5 | 209 | 6.6e-5 | 0.12 |

Test: `TimeSteppingSchemesTest::variableStepBouncingBall`; example of the tutorials:
`mechanics/BouncingBall/BouncingBallTS-VariableStep.cpp`. The discretisation is given before the
simulation starts there, hence the repeated simulations (14 for `tol = 1e-4`). The two next
sections avoid them.

<a id="reject-step"></a>

### 7. Reject a step

```cpp
simulation->setNextTimeStep(h);       // before computeOneStep(): this step and the following ones
simulation->computeOneStep();
while (!simulation->stepSucceeded()) {
  simulation->rejectStep(simulation->timeStep() / 2);  // state at t_k put back
  simulation->computeOneStep();                         // computed again, with the new length
}
simulation->nextStep();
```

(also in python). Between `computeOneStep()` and `nextStep()`, the dynamical systems hold the state
at `t_{k+1}` and the memories (`SiconosMemory`) still hold `t_k`. `rejectStep` copies the memories
into the current vectors, which keep their address: views and pointers stay valid.

- **One list per class.** `DynamicalSystem::visitState` gives each vector saved at the end of a step,
  with its memory. `swapInMemory` (save) and `rollbackState` (put back) both use it. A new class
  with additional saved vectors extends this function only.
- **The interactions** are put back too: `y`, `lambda`, internal variables (damage). `lambda` is then
  zero, its value at the start of a step, unless `setSkipResetLambdas(true)`.
- **Not computed again**: the changes of the model and the detection of the contacts. They
  depend on `q_k`, not on the length, and a second detection could change the contact points of Bullet.
- **Computed again**: `y_k`, `H`, the index sets, and `W` if the length changes
  ([variable step](#variable-step)).
- **Time.** `TimeDiscretisation::setTimeStep` replaces the constant step by a controlled one: one
  event ahead only, and a last step cut at `T`. With an unchanged length, `t_k = t_a + (k - a) h` from
  the step `a` of the last change, so a constant step keeps its instants bit for bit.

Available with `MoreauJeanOSI`, `MoreauJeanGOSI` (FEM versions included) and `EulerMoreauOSI`. There
is an exception, not a wrong result, for: the projection schemes, `SchatzmanPaoliOSI`,
`MoreauJeanBilbaoOSI`, `NewMarkAlphaOSI`, `NONLINEAR_FULL`, a discretisation built from a list of
instants or with GMP, and sensors or actuators in the simulation. The state kept by the user outside
of the model (hooks, functions with a memory) is not put back.

Tests: `TimeSteppingSchemesTest::rejectedStep` (17 systems: each step computed twice with the same
`h` gives the same trajectory bit for bit; trial with `2h` or `h/2`: difference below 1e-13),
`SolidLinearTIDSTest::testVonMisesTension` (plasticity), `test_bullet_body_attributes.py`.

<a id="adaptive-step"></a>

### 8. Adaptive step (`AdaptiveTimeStepping`)

```cpp
AdaptiveStepOptions options;
options.h_min = 1e-9;
options.h_max = 0.05;
options.violation_tolerance = 1e-4;  // a length
auto s = std::make_shared<AdaptiveTimeStepping>(nsds, h0, options, osi, osnspb);
while (s->hasNextEvent()) { s->computeOneStep(); s->nextStep(); }
```

`computeOneStep()` rejects the step and computes it again with `h / 2` until the solvers succeed, the
violation is below the tolerance for each contact, and the criterion of the user, if any, is
satisfied. After 2 steps accepted at the first attempt, `h` is doubled. `h` is thus divided and
multiplied by two, which limits the number of different `W`. When `h_min` is rejected: exception, or
step accepted and counted (`stop_at_h_min = false`).

**Violation of one step**, with `U` the normal velocity (`step_control::violation`): the largest of

- `max(0, -y_{k+1}) - max(0, -y_k)`: penetration added by the step (impact too late);
- if the contact closes (`p_{k+1} > 0`, `p_k = 0`): the gap `max(0, y_k)` (impact too early), and the
  distance `h max(0, -U_k)`.

**Why the distance.** The instant of the impact is known up to `h`. With a large step, the ball may
reach the obstacle just at the end of the step: the gap and the penetration are small by chance,
and the impact is wrong by `h`. Without this term, `h |U_k|` reached 20 times the tolerance at some
impacts, and the error 9 to 29 times the tolerance (python prototype, `e = 0.9`); for `e = 1`
nothing bounds it. With it:

| ball | tol | accepted steps | rejected | maximal error on q |
|---|---|---|---|---|
| `e = 0.9`, `T = 3` | 1e-3 | 128 | 32 | 3.5e-3 |
| | 1e-4 | 161 | 45 | 5.4e-4 |
| | 1e-5 | 192 | 59 | 3.8e-5 |
| `e = 1/2`, `T = 5`, accumulation at `t = 3` | 1e-3 | 150 | 26 | 1.8e-3 |
| | 1e-5 | 263 | 80 | 1.4e-5 |
| `e = 1`, `T = 3` | 1e-5 | 165 | 45 | 5.3e-5 |

<a id="adaptive-halving"></a>

**Smooth parts: option `halving`.** The violation says nothing about the flights between the impacts.
With the option, each step `h` is compared with two steps `h/2` (step doubling):

```cpp
options.halving = true;              // false by default
options.position_tolerance = 1e-4;   // required with halving
options.relative_tolerance = 0.;
options.rotation_tolerance = 1e-4;   // rad, required if there is a NewtonEulerDS
```

    error  = max_i |q_i(h) - q_i(h/2, h/2)| / (atol + rtol max |q_i|)     rejected if > 1
    h_next = h min(2, max(1/2, 0.9 error^(-1/(p+1))))

- *On the positions only* (`x` for the first order systems): after an impact attributed to another
  step, the difference of the velocities does not decrease with `h`. For a `NewtonEulerDS`, the
  difference of the orientations is the angle between them, with its own tolerance.
- *Order*: `p = 2` if `theta = 1/2` for all the integrators, 1 otherwise. It is the exponent of the
  difference of the positions over one step, in `h^(p+1)`.
- *Mass depending on the position*: the scheme uses `M(q_{k+1}) (v_{k+1} - v_k)`, and the error at a given
  time is of order 1 for any `theta` (slider-crank without contact, `theta = 1/2`: error halved with `h`).
  It comes from the velocities, in `h^2` at each step. The difference of the positions over one step
  stays in `h^3` (measured exponents 2.91, 2.96, 2.98), so `p = 2` is right for the choice of the step, but this
  difference does not show the error on the velocities: the error at the end is much larger than the
  tolerance. Reduce `h_max` or the tolerance, or add a criterion with `setStepCriterion`.
- *At the impacts*: the comparison is not used if a contact closes in one of the three
  computations; the violation of each step `h/2` controls it. `halving_at_impacts = true` uses both,
  with `p = 0`. The comparison alone does not see an impact in the last quarter of a step
  ([plan](ADAPTIVE_TIME_STEPPING.md#trial)): keep a finite `violation_tolerance`.
- *The two steps `h/2` are kept.* After `computeOneStep()`, `startingTime()`, `timeStep()`, the memories
  and the multipliers are those of the second one; `acceptedTimeStep()` gives `h`. **The impulses of the
  first step `h/2` are not in the interactions any more**: do not sum `lambda` over the steps in this
  mode. The contacts are detected once, at the beginning of `h`; `h_min` applies to `h`.
- *Rejection after the first step `h/2`*: the memories are then at the middle. They are copied before
  (`NonSmoothDynamicalSystem::copyMemories`, `restoreMemories`), and `EventsManager::returnTo` puts back
  the time.
- *Cost*: three computed steps per attempt, for two useful ones. The iteration matrix `W` is computed
  at each change between `h` and `h/2`, even for a linear system: two factorizations per attempt.

Oscillator with a stop at its equilibrium (period 1, `e = 1/2`, `T = 5`, `theta = 1/2`, `h_max = 0.05`,
same tolerance on the positions and the violation):

| tolerance | violation only: computed steps, error | with halving: computed steps, error |
|---|---|---|
| 1e-3 | 241, 1.3e-2 | 530, 4.6e-3 |
| 1e-4 | 341, 1.3e-2 | 792, 1.2e-3 |
| 1e-5 | 442, 1.3e-2 | 1267, 3.0e-4 |

Without halving the error stalls, with it the error decreases with the tolerance. The tolerance bounds the error of
*one step*: the global error is larger (5 to 30 times here) and decreases more slowly.

**Not a gain in cost here.** With the violation alone and `h_max` adjusted to get the same number of
computed steps (python prototype), the error is 1.4 to 2.7 times *smaller* than with halving for
`theta = 1/2`, and 1.1 to 1.7 times larger for `theta = 1`. The motion has a single time scale, so a constant `h_max`
is close to the best choice. The option finds this step without trials; it should be more
useful if the time scale changes during the simulation (not measured).

Tests: `TimeSteppingSchemesTest::adaptiveStep*`, `kernel/python/tests/test_adaptive_time_stepping.py`.

**Limits.**

- Without the option `halving`, the error of the smooth parts is *not* controlled: only `h_max` bounds
  it. The flights of the ball are exact with `theta = 1/2`, which is the favourable case.
- The gap is the first component of `y[0]` of the interactions with a Newton impact law. The other
  laws do not enter the criterion.
- With many contacts, an impact in almost every step keeps `h` small: use a large
  `violation_tolerance`, or infinity to keep the failures of the solvers only.
- A lasting contact created again by the contact detection counts as a closing one. Not tested with
  Bullet: the adaptive step is not recommended with a contact detection yet.

<a id="hybrid"></a>

## Runge-Kutta in the smooth parts (`HybridTimeStepping`)

Hybrid scheme (Acary, APNUM 2012, section 5): a Runge-Kutta method of order p in the smooth parts, and Moreau's scheme
in *critical intervals* of length h̄ ~ h^(p+1) which contain the impacts. The order p is kept with impacts, accumulations
and lasting contacts, with friction in 2D ([result](HYBRID_TIME_STEPPING_FRICTION.md#h6b)). Friction in 3D is not implemented
with this algorithm (exception).

**With a contact detection which gives the gaps** (`TerrainCollisionManager`), the algorithm is simpler and accepts
friction in 3D and rolling friction: Runge-Kutta in the flights, and during the contacts small steps of Moreau's scheme,
chosen from a tolerance. The order p holds in the flights only. See [TERRAIN_CONTACT.md](TERRAIN_CONTACT.md).

Each smooth step is one step of an explicit Runge-Kutta method for

    M(q) v' = F(t, q, v) + G^T λ,    q' = v,    G v' + G' v = 0

where G is the contact matrix of the closed contacts, computed for all the systems together, then projected on their constraints.
For `NewtonEulerDS`, `q' = T(q) v` and the quaternion is normalized at each stage
([result](HYBRID_TIME_STEPPING_FRICTION.md#h6a)). The order is the one of the method, also with a mass depending on
the position, where `MoreauJeanOSI` is of order 1. The method is explicit: h is limited by the stability with
stiff forces.

The step is constant, or chosen from the error estimate of an embedded pair (`fehlberg45()`,
`dormandPrince54()`) with `RungeKuttaStepOptions`: see [the result](HYBRID_TIME_STEPPING.md#h5). Plan and
measurements: [HYBRID_TIME_STEPPING.md](HYBRID_TIME_STEPPING.md).

<a id="newmark-alpha"></a>

## Event-driven scheme with the generalized-α integrator (`NewMarkAlphaOSI`)

`EventDriven` with `NewMarkAlphaOSI` solves three nonsmooth problems, on the same `H` (contact
matrix) but with different matrices and right-hand sides
(`NewMarkAlphaOSI::computeFreeOutput`, `NewMarkAlphaOSI::applyInverseIterationMatrix`):

| problem | when | matrix | right-hand side |
|---|---|---|---|
| `SICONOS_OSNSP_ED_IMPACT` | nonsmooth event, contact closing | `H M⁻¹ Hᵀ` | `H v⁻ + e H v⁻` (`MultipleImpactNSL`: `H v⁻`) |
| `SICONOS_OSNSP_ED_SMOOTH_ACC` | nonsmooth event, closed contacts; location of an opening | `H M⁻¹ Hᵀ` | `H M⁻¹ F(t, q, v) + Ḣ v` |
| `SICONOS_OSNSP_ED_SMOOTH_POS` | each iteration of the Newton loop of a step | `H W⁻¹ Hᵀ` | `g + H Δq_free`, or `(h/γ') ġ + H Δq_free` with the constraints at the velocity level |

with `Δq_free = −W⁻¹ (M q̈ − F)` and `γ' = γ/β`. The impulse of the impact problem is applied with the
mass, `M (v⁺ − v⁻) = p`: its matrix must be built with `M`, not with `W`. The relations
`LagrangianScleronomousR` and `LagrangianLinearTIR` (`Ḣ = 0`) are accepted; the others throw.

An event inside a step is located on a polynomial of order 5 which interpolates `q, v, q̈` at both
ends of the step (dense output).

### Bugs fixed (December 2026)

- Impact: the matrix was `H W⁻¹ Hᵀ` and the right-hand side `(h/γ') H v + H Δq_free`, without the
  restitution. The velocity after an impact depended on `h` and not on `e`: 15.7 instead of 1.0 for
  a unit mass with `h = 0.05`, `ρ∞ = 0.8`. The formula in `h/γ'` belongs to the position problem with
  the constraints at the velocity level, where it was missing.
- Acceleration level: the free acceleration was replaced by `Δq_free` of the last Newton iteration.
- `LagrangianLinearTIR`: the right-hand side was not computed (no message).
- Linear systems with a stiffness: the residual contained `q` instead of `K q`.
- Dense output: `q̈` at the beginning of the step was the one of the initial time.

### Remarks

- `q̈` and the reactions are recovered from the positions through `1/(βh²)`: the gap left by the
  location of an event (below `toleranceED`) is amplified by this factor. In
  `restingContactNewMarkAlpha`, 3e-10 on the gap gives 6e-5 on the reaction (relative), damped by the scheme.
- `prediction()` starts each step with the algorithmic acceleration `a_n = q̈_n`, instead of the
  recursion of the generalized-α method (Chung and Hulbert, Arnold and Brüls). Not changed.
- With impacts, the error on q is divided by about 1.9 when h is divided by 2 (order 1); the cause
  has not been studied.

### Validation

`TimeSteppingSchemesTest`, exact solutions, both types of relation:

| test | before | now |
|---|---|---|
| `impactsNewMarkAlpha`: oscillator with impacts, e = 1 and 0.5, 500 steps, error on q | 0.5 (e = 1), diverges with 1000 steps | 1.0e-3 (e = 1), 1.7e-4 (e = 0.5) |
| `restingContactNewMarkAlpha`: falling mass, e = 0, then at rest; reaction at rest | 0 | m g, relative error 6e-5 (position level), 0 (velocity level) |

<a id="diagonal-constant-b"></a>

## Linear diagonal systems and constant forcing terms

Three bugs fixed in December 2026.

**`LagrangianLinearDiagonalDS` with `MoreauJeanOSI`.** The iteration matrix is diagonal, and the
graph holds its **inverse** in `iterationMatrix` (as for `MoreauJeanBilbaoOSI`; the other systems
hold `W` and its factorization). The scheme is the same as for `LagrangianLinearTIDS`:

```
v_free = v_k − W⁻¹ r_free,     v_{k+1} = v_free + W⁻¹ p
```

The code computed `v_k + r_free − W⁻¹ r_free`, and `v_free + W⁻¹ v_free`: the impulse was ignored.

**Contact between two such systems** (`LinearOSNS::computeDiagonalInteractionBlock`, also with
`MoreauJeanBilbaoOSI`). The block of the Delassus matrix is a sum over the two systems,
`H₁W₁⁻¹H₁ᵀ + H₂W₂⁻¹H₂ᵀ`; only the second term was kept.

`diagonalSystemsMoreauJean` compares two systems (mass, damping, stiffness, force, an obstacle and
a contact between them) with the same model written with `LagrangianLinearTIDS`: no difference (900
steps, 7 impacts).

**`ZeroOrderHoldOSI` with a constant b.** `Ad = exp(A h)` is obtained by the integration of
`X' = A X` (`MatrixIntegrator`), on a copy of the system. The copy lost `b(t)` when it was a function,
but not when it was constant: the columns of `Ad` were integrated with `b`. `b` is now always removed;
its contribution comes from `∫ exp(A s) ds b`. Test: `ZOHTest::testVariableStep`, x' = −x + b, error
below 1e-10.
