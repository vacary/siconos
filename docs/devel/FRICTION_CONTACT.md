# Local friction-contact problem (FC3D)

Developer notes on the solvers of the local friction-contact problem

```
u = W r + q,      (u, r) satisfy Coulomb's law per contact,
```

(`numerics/src/FrictionContact/fc3d_*.c`). The global problem is in
[GLOBAL_FRICTION_CONTACT.md](GLOBAL_FRICTION_CONTACT.md), the error of all the solvers in
[NATURAL_MAP_ERROR.md](NATURAL_MAP_ERROR.md).

| solver (id) | method | notes |
|---|---|---|
| `FC3D_APGD` (526) | accelerated projected gradient descent, three variants | [APGD](#apgd) |
| `FC3D_NSGS` (500) + iparam ACCELERATION | Nesterov or Anderson acceleration of the sweeps | [NSGS acceleration](#nsgs-acc) |
| `GFC3D_APGD` (622), `GFC3D_APGD_WR` (621) | APGD on the reduced global problem, without / with W | [global APGD](#apgd-global) |
| `RFC3D_NSGS` (3000), `RFC2D_NSGS`, `GRFC3D_NSGS_WR`, `GRFC3D_IPM`, `RFC3D_ADMM` | rolling friction: the FrictionContact changes ported | [rolling friction](#rfc3d-nsgs) |

The Nesterov sequence and its restarts are shared by APGD and the NSGS acceleration
(`numerics/src/tools/nesterov_momentum.h`, [acceleration](#acceleration)).

<a id="apgd"></a>
## FC3D_APGD: accelerated projected gradient descent (2026-12-17)

`fc3d_apgd.c`, `fc3d_apgd()`. The first version is N. Parent's (2019, branch `sub_nicolas`,
never merged). It was rewritten from a Python prototype
(`/scratch/vincent/claude/apgd/apgd.py`), and its iterates are identical to the prototype's.

Reference: H. Mazhar, T. Heyn, D. Negrut, A. Tasora, *Using Nesterov's method to accelerate
multibody dynamics with friction and contact*, ACM Trans. Graph. 34(3):32, 2015 (Alg. 1).

### 1. The method

APGD minimizes the quadratic f(r) = ½ rᵀW r + cᵀr over the stack K of friction cones. Each
iteration does the following:

```
g        = W y + c                                gradient at the extrapolated point y
γ⁺       = P_K(y − g / L)                         projected step
           backtracking: L ← 2L while dxᵀ W dx > L ‖dx‖²,  dx = γ⁺ − y
θ⁺       = (−θ² + θ √(θ² + 4)) / 2,   β = θ(1 − θ)/(θ² + θ⁺)
y⁺       = γ⁺ + β (γ⁺ − γ)                        Nesterov momentum
           restart (iparam RESTART): if gᵀ(γ⁺ − γ) > 0 then y⁺ = γ⁺, θ⁺ = 1
L        ← 0.9 L                                  (dparam L_SHRINK)
```

- **Initial L:** L₀ = ‖W(r₀ − 1)‖ / ‖r₀ − 1‖ (one product), unless dparam L0 > 0 is given.
- **Products with W:** one per backtracking trial, about 1.15 per iteration. W y is obtained
  by linearity, W y⁺ = W γ⁺ + β (W γ⁺ − W γ), instead of by a product. The Python prototype
  computes it by a product, which gives 2.15 products per iteration for the same iterates.
- **Backtracking test:** the paper writes the test f(γ⁺) ≤ f(y) + gᵀdx + L/2 ‖dx‖². For the
  quadratic with c frozen it is exactly dxᵀW dx ≤ L‖dx‖², evaluated with W dx = Wγ⁺ − Wy. The
  difference of the values of f cancels: in that form, round-off made the test fail forever
  on Capsules and BoxesStack, and L overflowed.
- **Stopping test:** the error of `fc3d_compute_error` (`fc3d_compute_error_given_Mz` with
  W γ⁺, so no extra product). It uses the scope and norm set in the options.
- **Returned point:** the iterate with the smallest error. The accelerated sequence is not
  monotone. The velocity returned is W r + q of that iterate.

### 2. The variants: the linear term c (iparam VARIANT)

- **`SICONOS_FRICTION_3D_APGD_CONVEX` (0), c = q: the paper.** This is the cone
  complementarity problem of Anitescu and Tasora (the convex relaxation, CCP). A sliding
  contact gets a normal velocity u_N = μ‖u_T‖ instead of 0. The solution is a Coulomb
  solution only when every contact sticks or is open (BoxesStack, KaplasTower). The error
  stays at 1e-2 to 1e-1 on Capsules, Chain and Chute.
- **`SICONOS_FRICTION_3D_APGD_DE_SAXCE` (1, default), c = q + s e_N.** Here
  s = μ‖(W y + q)_T‖ is recomputed from y at each iteration and frozen during that
  iteration's backtracking. A fixed point satisfies r = P_K(r − û(r)/L), with û the De Saxcé
  velocity: it is a Coulomb solution.
  - û is not the gradient of a function (a non-monotone variational inequality), so neither
    Nesterov's convergence proof nor the meaning of the restart test (a descent direction)
    applies. It is a heuristic, but the best variant on these problems.
- **`SICONOS_FRICTION_3D_APGD_DE_SAXCE_OUTER` (2): fixed point on s (as in Cadoux's
  approach).**
  - s is computed from the current r. APGD then solves the convex problem with c = q + s e_N,
    warm-started in r and L, up to an inner tolerance.
  - The inner tolerance starts at 1e-2, then decreases to max(0.1 × outer error, 0.1 × tol).
  - The inner error is the same scaled natural map with the velocity W r + c and its
    reference |W r| + |c| (no De Saxcé term).
  - The run stops on the Coulomb error, after at most iparam MAX_OUTER (200) outer iterations
    or MAX_ITER iterations in total.
  - Every inner problem is convex, so APGD's theory applies to each of them. The price is 8
    to 70 outer iterations.

### 3. Results (macOS arm64, tol 1e-8, per-vector error, 20000 iterations, r₀ = 0)

These are fclib-library Local/siconos problems. A cell gives the error, then the number of
iterations (products with W in parentheses), then the time; "max" means the run stopped at
20000 iterations. NSGS and VI_EG use their default options.

| problem (nc) | cvx | ds | ds-outer | NSGS | VI_EG |
|---|---|---|---|---|---|
| BoxesStack1-i967-139 (68) | 1.0e-8, 4252 (4901), 0.02 s | 9.9e-9, 4276, 0.03 s | 2.3e-9, 7186, 0.04 s | 1.6e-6 max, 0.24 s | 1.8e-6 max |
| BoxesStack1-i668-1001 (200) | 1.0e-8, 5581, 0.09 s | 9.9e-9, 5618, 0.10 s | 1.3e-9, 8907, 0.14 s | 9.6e-7 max, 0.73 s | 5.3e-7 max |
| Capsules-i987-782 (267) | 8.3e-2 max | 8.6e-9, 558 (646), 0.01 s | 8.9e-9 max (45 outer) | 2.0e-9 max, 0.41 s | 6.6e-9, 6206, 0.24 s |
| Capsules-i4569-1036 (280) | 5.9e-2 max | 1.2e-8 max, 0.34 s | 9.5e-9, 5774 (68 outer), 0.09 s | 1.7e-8 max | 1.2e-8 max, 2086 |
| Chain-i81-41 (12) | 1.5e-2 max | 4.8e-9, 113 | 6.6e-9, 353 | 1.5e-9, 474 | 3.1e-9, 470 |
| Chute_1000-i1000-4845-118 (4845) | 1.9e-2 max, 15 s | 2.0e-6 max, 16 s | 2.0e-5 max, 15 s | **1.7e-7** max, 28 s | 5.6e-4 max, 40 s |
| KaplasTower-i157-1 (48) | 9.2e-9, 103 | 9.1e-9, 104 | 2.5e-9, 142 | 1.3e-9, 719 | 1.4e-10, 185 |
| KaplasTower-i4-198 (933) | 9.8e-9, 448, 0.07 s | 9.6e-9, 482, 0.08 s | 3.2e-9, 778, 0.12 s | 3.6e-9, 2474, 0.76 s | 2.0e-10, 14533, 6.1 s |

The APGD times are those of the C solver; NSGS and VI_EG ran in the Python benchmark. The
ds-outer run on Capsules-i987 stops at 12982 iterations in the Python prototype and at 20000
in C: the outer loop amplifies round-off.

- The `ds` variant reaches 1e-8 where NSGS and VI_EG stall: BoxesStack (stacked, sticking
  contacts, 1e-6 at 20000 sweeps for NSGS) and KaplasTower-i4 (5x fewer iterations than
  NSGS). On Capsules and Chain it needs 100 to 600 iterations.
- It does not converge on Capsules-i4569 (1.2e-8 at 20000) and on Chute_1000 (2e-6). On
  Chute, NSGS is better: 1.7e-7 in 28 s.
- `ds-outer` is the most accurate when it stops (it overshoots the tolerance) and solves
  Capsules-i4569. Elsewhere it is 1.5 to 20 times slower than `ds`.
- With the error per block (the default of the tests), Capsules-i101-404 needs 841
  iterations for 1e-5 with `ds` (5484 with `ds-outer`), and more than 20000 for 1e-6. Test:
  `fc3d_TEST_VI_BASED_COLLECTION_1`, which includes `cvx` expected to fail.

### 4. Open

- A rule to switch from `ds` to `ds-outer` when `ds` stalls (Capsules-i4569).
- Use it as a warm start of NSN, as VI_EG is used by `NSN_HYBRID_STRATEGY_VI_EG_NSN`.

<a id="apgd-global"></a>
## GFC3D_APGD and GFC3D_APGD_WR: APGD on the global problem (2026-12-17)

Both solve the reduced problem W = Hᵀ M⁻¹ H, q_red = Hᵀ M⁻¹ q + b with `fc3d_apgd`, then
return v = M⁻¹(q + H r).

- **`GFC3D_APGD_WR` (621)**, `gfc3d_solvers_wr.c`: forms W
  (`globalFrictionContact_reduce_to_FrictionContact_with_factors`, as the other `_WR`
  solvers) and calls `fc3d_apgd`.
- **`GFC3D_APGD` (622)**, `gfc3d_apgd.c`: no W, as `GFC3D_NSGS`. APGD only needs products
  W x, done as Hᵀ(Z x) with Z = M⁻¹ H, by `fc3d_apgd_with_product` (the product is a
  callback; `fc3d_apgd` passes NULL, i.e. `problem->M`). Z, v_free = M⁻¹ q, q_red and the
  diagonal blocks W_ii (balance ρ_i of the error) come from `gfc3d_reduced_operator.{h,c}`,
  shared with `gfc3d_nsgs.c` (the code was moved there unchanged): Z by the inverse of a
  block-diagonal M (blocks ≤ 64), the given `M_inverse`, or one sparse LU of M and 3 solves
  per contact.

Same iterates up to rounding (same iteration counts in the bench below). A product costs
nnz(Z) + nnz(H) against nnz(W). Which one is faster:

- **Block-diagonal M (rigid bodies):** Z is as sparse as H, so GFC3D_APGD is faster. It
  saves the assembly of W: 1.5 to 2.7 times faster on BoxStacks, Capsules and KaplasTower.
- **Connected M (FEM, LMA_block):** GFC3D_APGD_WR is faster, by 1.5 to 5 times. Z = M⁻¹H is
  nearly dense (n × m), against m × m for W. Building Z (one LU, 3 solves per contact) also
  costs more than the reduction of the `_WR` path, a Cholesky with `cs_spsolve`.

<a id="nsgs-acc"></a>
## NSGS acceleration: Nesterov and Anderson (2026-12-17)

`fc3d_nsgs_acceleration.{h,c}`, called from both loops of `fc3d_nsgs` (and so from
`GFC3D_NSGS`, through its hooks). One sweep is a fixed-point map r ↦ T(r). After each sweep:

- the full error of T(r) is computed (one product with W: it replaces the light error and the
  evaluation strategy of iparam `ERROR_EVALUATION`); it is the convergence test, and the best
  iterate is kept and returned;
- the start of the next sweep is changed (the reactions are written contact by contact through
  the `reaction_changed` hook, so `GFC3D_NSGS` keeps its velocity v up to date).

iparam `SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION` (21):

- **`NESTEROV` (1).** r = T(r) + β_k (T(r) − T(r_prev)), β_k from the Nesterov sequence, and
  function restart: when the error of T(r) is larger than the previous one, β = 0 and θ = 1
  (O'Donoghue–Candès). Output iparam 23: number of restarts. Safeguard below
  ([Nesterov safeguard](#nsgs-acc-safeguard)).
- **`ANDERSON` (2).** Type II Anderson over the last m sweeps (iparam 22, default 5): the pairs
  (T(x_i), f_i = T(x_i) − x_i), γ by least squares on the differences of f (normal equations,
  Cholesky with a 1e-10 trace regularization), candidate P_K(T(x) − ΔX γ). The candidate is
  evaluated (one more product) and kept only if its error is smaller than that of T(x);
  otherwise the start is T(x) and the memory is cleared. Output iparam 23: rejected candidates.

**Freezing (iparam `FREEZING_CONTACT`) is ignored with an acceleration** (2026-12-19, verbose
message). A frozen contact is skipped by the sweep: its extrapolated value is never projected
back on the cone (cone violation 3e-13 seen), and the sweep map changes from sweep to sweep.
On BoxesStack1-i668-1001 at 1e-8, Nesterov + freezing 10 did not converge (3.9e-5, 17349
restarts in 20000 sweeps; 4184 sweeps without freezing), and KaplasTower-i4-198 took 11099
sweeps instead of 271. Freezing also slows plain NSGS on these two problems.

<a id="nsgs-acc-safeguard"></a>
**Nesterov safeguard: switch to plain sweeps and back** (2026-12-19, iparam
`ACCELERATION_WINDOW` (28) W = 200, 0: none; output iparam `ACCELERATION_FALLBACK` (29): the
number of switches to plain sweeps).

- *Why.* On LMA_block (FEM), the NSGS error is not monotone: the function restart fires every
  other sweep (1576 restarts in 3000 sweeps on the 64-contact mesh), each restart keeps T(y)
  of a bad extrapolated point, and the error stays at 2e-3 (best at sweep 77) where plain
  sweeps reach 2e-6. No restart rule fixes it: the gradient restart
  ((T(y) − y)·(T(y) − r_prev) < 0, fewer sweeps on the stacks: BoxesStack 2335 → 1353,
  Capsules-i987 257 → 173) also fails there (1e-2) and loses Capsules-i4569.
- *The rule.* The best error "progresses" when it goes below 0.99 × its reference (the
  reference is then reset, and at each switch). Nesterov → plain sweeps when there was no
  progress for W sweeps *and* more than W/3 of them restarted; then W plain sweeps, and back to
  Nesterov in any case. Both go on from the current sweep result.
- *Tried and rejected* (prototypes `/scratch/vincent/claude/apgd/fallback*_proto.py`,
  `restart_proto.py`): a permanent fallback on stagnation alone (BoxesStack and
  Capsules-i4569 have long Nesterov plateaus and then converge: both lost); a 10 % progress
  threshold (plain sweeps on LMA_block also have long plateaus: the switch keeps giving the
  control back to Nesterov); restarting from the best iterate at a switch (the same
  trajectory is repeated: Capsules-i122-1617 cycles between 1.3e-3 plateaus); plain sweeps
  until they make no progress for W sweeps (first committed rule: plain sweeps that gain a
  few % per window never hand back, 13 of 255 Local BoxesStack problems lost at 1e-8, e.g.
  BoxesStack1-i8248-254: plain from sweep 720 at 7.3e-5, 1.7e-7 after 10000 sweeps, where
  Nesterov reaches 1e-8 at 2043; with the W-sweep probe: 2232).
- *Results* (C, sweeps): LMA_block, 5 smallest meshes at 1e-4 (GFC3D_NSGS, global stop):
  716 / 422 / 2937 / 3652 / 1846, all solved (plain 2467 / 2322 / 2092 / 3307 / 3480;
  Nesterov without safeguard fails). Capsules-i4569 (1e-8): 15332 (15267 without safeguard,
  35 switches); Capsules-i122-1617 (per-block error 1e-5, test collection): 3102 (3098
  without, plain NSGS fails). The 13 BoxesStack problems above: 1 to 18 % more sweeps than
  without safeguard. BoxesStack ×2, Capsules-i987, Chain, KaplasTower ×2: unchanged (no
  switch).

**Rejected: the ADMM restart rule** (Goldstein et al. 2014: restart when e > η e_old,
η = 0.999, and go back to the previous iterate). The NSGS error is not monotone even without
acceleration: going back makes it cycle (BoxesStack, Capsules-i4569 and Chute fail).

**Results.** Python prototype first (`/scratch/vincent/claude/apgd/nsgs_acc.py`, T = one
`FC3D_NSGS` iteration); the C sweeps and restarts are the same to the iteration. Sweeps to
1e-8 (per-vector error), fclib-library Local/siconos:

| problem | NSGS | Nesterov (restarts) | Anderson |
|---|---|---|---|
| BoxesStack1-i967-139 | max (1.6e-6) | 2335 (131) | fails |
| BoxesStack1-i668-1001 | max (9.6e-7) | 4184 (76) | fails |
| Capsules-i987-782 | max (2.0e-9) | 257 (18) | 1474 |
| Capsules-i4569-1036 | max (1.7e-8) | 15267 (13690) | fails |
| Chain-i81-41 | 474 | 75 (3) | 11 |
| KaplasTower-i157-1 | 719 | 80 (3) | 42 |
| KaplasTower-i4-198 | 2474 | 271 (7) | 324 |
| Chute_1000 (4845 contacts) | 1.7e-7 at 20000 | 5.5e-8 at 20000 | – |

Nesterov is the robust choice: 3 to 10 times fewer sweeps, and it reaches 1e-8 where plain
NSGS stalls. Anderson is faster on easy problems but fails on the stacks.

<a id="bench-global-acc"></a>
### Global problems (siconos_fclib_bench, 5 problems per class, per-vector error)

Solved / total sweeps or iterations / total time; `/scratch/vincent/claude/apgd/bench2`.

| class, tol | GFC3D_NSGS | + Nesterov | + Anderson | GFC3D_APGD | GFC3D_APGD_WR |
|---|---|---|---|---|---|
| BoxStacks 1e-4 | 5, 2187, 0.22 s | 5, 448, 0.08 s | 5, 792, 0.19 s | 5, 1064, 0.06 s | 5, 1033, 0.15 s |
| BoxStacks 1e-8 | 2, 2.4 s | 4, 2.6 s | 3, 6.6 s | 4, 1.9 s | 4, 5.1 s |
| Capsules 1e-4 | 5, 1328, 0.06 s | 5, 46, 0.005 s | 5, 36, 0.006 s | 5, 165, 0.006 s | 5, 165, 0.007 s |
| Capsules 1e-8 | 3, 0.9 s | 3, 1.1 s | 3, 2.4 s | 5, 0.31 s | 5, 0.28 s |
| KaplasTower 1e-4 | 5, 7727, 1.0 s | 5, 355, 0.08 s | 5, 524, 0.14 s | 5, 903, 0.05 s | 5, 903, 0.08 s |
| KaplasTower 1e-8 | 2, 4.4 s | 2, 5.9 s | 1, 9.2 s | 3, 3.0 s | 3, 5.1 s |
| Chute 1e-4 | 3, 34 s | 3, 21 s | 2, 68 s | 2, 39 s | 2, 43 s |
| Chute 1e-8 | 0 | 0 | 0 | 0 | 0 |
| Spheres 1e-4 | 5, 13588, 11 s | 5, 568, 0.8 s | 4, 25 s | 3, 21 s | 3, 18 s |
| Spheres 1e-8 | 3, 18 s | 3, 28 s | 3, 42 s | 2, 29 s | 2, 22 s |
| Spheres1mm 1e-4 | 5, 6104, 6.3 s | 5, 1060, 1.7 s | 4, 26 s | 3, 26 s | 2, 34 s |
| Spheres1mm 1e-8 | 0 | 1, 60 s | 1, 93 s | 1, 47 s | 1, 42 s |
| Spheres1mmScaled 1e-4 | 5, 3613, 4.0 s | 5, 443, 0.75 s | 4, 21 s | 1, 50 s | 1, 46 s |
| Spheres1mmScaled 1e-8 | 1, 39 s | 1, 57 s | 1, 92 s | 1, 50 s | 1, 43 s |
| LMA_block 1e-4 | 3, 89 s | **0**, 122 s | 4, 118 s | 5, 177 s | 5, 120 s |
| LMA_block 1e-8 | 2, 87 s | **0**, 163 s | 2, 91 s | 4, 131 s | 5, 124 s |

(timeout 120 s per run; LMA_block: 2 or 3 timeouts per solver except APGD.)
- **Nesterov, rigid bodies:** it divides the sweeps by 5 to 30 at 1e-4 (Spheres*: 7 to 24
  times faster than plain NSGS). At 1e-8 it solves more problems than plain NSGS on
  BoxStacks, but the error it computes after every sweep makes it slower at equal success.
- **Nesterov, FEM (LMA_block): it failed** before the [safeguard](#nsgs-acc-safeguard) (this
  table). On two problems it stops with an error of 1.0e-4 at 1e-4: it stops on the reduced
  error at tol exactly, and the global error of the bench is slightly larger (plain NSGS
  overshoots the tolerance). On the smallest mesh it really stalled: 2.2e-3 after 10000
  sweeps. Anderson is better there than plain NSGS (4/5 at 1e-4).

<a id="gfc3d-nsgs-global-stop"></a>
**GFC3D_NSGS stops on the error of the global problem** (2026-12-19). Its error hook computes
v = v_free + Z r, u = Hᵀv + b and `gfc3d_compute_error` (scale of the reduced problem: HᵀM⁻¹q
and ρ cached in the options; one more product with M and H per evaluation), the error it
reports at the end. With the reduced error, Nesterov runs stopped at the tolerance exactly
and were reported above it (global error 1.0e-4 at tol 1e-4). LMA_block, 5 smallest meshes,
1e-4, Nesterov (safeguard): all solved (2 of 5 with the reduced error); plain NSGS stops at the same sweep as before (2092 to 3480, its error
overshoots the tolerance). `test_gfc3d_nsgs_vs_wr` now compares the two solvers at a fixed
number of sweeps (negative tolerance): their stopping tests differ (18 of 3264 cases one sweep
apart at 1e-10).

<a id="gfc3d-nsgs-sweep-cost"></a>
**Cost of a sweep of GFC3D_NSGS** (2026-12-20). Nesterov evaluates the error after every sweep;
on FEM problems Z = M⁻¹H is dense and every product with it costs about half a plain sweep.
Profile (macOS `sample`, LMA_block nc 160): the local solves are negligible, the time is in
the products with Z (recomputation of v at the start of each sweep, updates v += Z_i δ_i).
Removed, iterates unchanged up to round-off:

- the error hook takes the v kept by the hooks (it recomputed v = v_free + Z r);
- it computes u = Hᵀv + b once (twice before) and only the complementarity part,
  `gfc3d_compute_error_complementarity` (the relative residual of M v = q + H r is round-off
  for this v); when that error is below the tolerance, the full `gfc3d_compute_error` decides
  (with tol = 1e-300 the complementarity error alone reached 0, and the run stopped with a
  final error above the tolerance);
- `RECOMPUTE_V` default 10 (was 1).

Time per sweep (ms, Mac, `VECLIB_MAXIMUM_THREADS=1`, `sweep_cost.py` in
`/scratch/vincent/claude/apgd`):

| problem | plain before | plain now | Nesterov before | Nesterov now |
|---|---|---|---|---|
| LMA_block-ndof-7205-nc-160-1 | 3.83 | 2.09 | 6.96 | 2.87 |
| Spheres1mm-ndof-12000-nc-2873-1 | 0.43 | 0.37 | 0.94 | 0.66 |
| Chute-ndof-10752-nc-2385-3278 | 0.38 | 0.34 | 0.72 | 0.46 |

LMA_block, 5 smallest meshes at 1e-4: same sweeps, plain 2.2–8.1 s (was 3.8–14.6 s),
Nesterov 0.7–11.4 s (was 1.4–26.6 s). FC3D_NSGS (Local) with Nesterov: the full error (a
product with W) costs 1.4–1.6 × a plain sweep on BoxesStack and Chute_1000, nothing on Capsules;
not changed.

<a id="bench-nsgs-nesterov"></a>
### Plain NSGS against Nesterov, whole fclib collection (2026-12-18, before the safeguard)

Workstation (`/scratch/vincent/claude/apgd_bench/nsgs`), default options (10000 sweeps), per
vector error, timeout 120 s. Solved, then median time per problem.

| class | 1e-4 plain → Nesterov | 1e-8 plain → Nesterov |
|---|---|---|
| Global BoxStacks (16) | 16 → 16, 0.10 → 0.027 s | 9 → 12 |
| Global Capsules (200) | 200 → 200, 0.030 → 0.003 s | 127 → 163 |
| Global KaplasTower (200) | 200 → 200, 0.24 → 0.037 s | 69 → 94 |
| Global PrimitiveSoup (190) | 190 → 189, 0.67 → 0.32 s | 48 → 76 |
| Global Spheres (200) | 198 → 199, 0.33 → 0.08 s | 132 → 139 |
| Global Spheres1mm (54) | 54 → 54, 5.1 → 1.3 s | 0 → 1 |
| Global Spheres1mmScaled (46) | 46 → 46, 3.8 → 0.9 s | 12 → 17 |
| Global Chute (175) | 114 → 126, 8.1 → 0.7 s | 11 → 13 |
| Global LMA_block (25) | 5 → **0** | 2 → **0** |
| Local BoxesStack (255) | 255 → 255, 0.14 → 0.013 s | 4 → 238 |
| Local Capsules (249) | 249 → 249, 0.023 → 0.003 s | 140 → 218 |
| Local Chain (239) | 239 → 239 | 223 → 238 |
| Local KaplasTower (201) | 201 → 201, 0.32 → 0.16 s | 201 → 201, 0.97 → 0.36 s |
| Local Chute_1000 (156) | 156 → 156, 4.8 → 0.42 s | 21 → 53 |
| Local Chute_4000 (40) | 39 → 40, 63 → 4.3 s | 0 → 0 |

**With the safeguard** (2026-12-20, `/scratch/vincent/claude/apgd_bench/nsgs3`, commit
7e487e908, before the [cheaper sweeps of GFC3D_NSGS](#gfc3d-nsgs-sweep-cost); the machine was
shared, times are comparable only within a run): plain NSGS solves the same problems; Nesterov
solves the same as without the safeguard on every class (Local BoxesStack 1e-8: 238, Capsules
218, Chain 239, Spheres1mm 1e-8: 1), except Chute 1e-4 (149 with the first safeguard rule,
148 now; 126 without the safeguard and the global stop of GFC3D_NSGS) and Chute_1000 1e-8 (53
→ 52), one problem each at the sweep limit, and LMA_block, where every failure is the 120 s
timeout (5/25 at 1e-4 against 0 without the safeguard; plain NSGS 5 to 7 depending on the
load). The first safeguard rule (plain sweeps until they stall) had lost 13 BoxesStack
problems at 1e-8.

Kernel tests and tutorials with Nesterov as the default of FC3D_NSGS (scratch library,
Mac): same results and times (102 → 103 s, 397 → 393 s), except the reference of
ColumnOfBeadsTS-MoreauJeanGOSI (GFC3D_NSGS_WR at tol 1e-14, difference 6.4e-12 against an
eps of 1e-12).
<a id="nsgs-default"></a>
#### Default acceleration AUTO (2026-12-20)

`SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO` (3) is the default of iparam 21:

- **FC3D_NSGS** (local problem): Nesterov. In Siconos the local problems come from rigid bodies
  (Moreau–Jean with `FrictionContact`); finite elements go through the global formulation. On
  the Local classes Nesterov solves the same problems as plain NSGS at 1e-4 and more at 1e-8
  (table above: BoxesStack 4 → 238, Capsules 140 → 218, Chute_1000 21 → 52).
- **GFC3D_NSGS, GFC3D_NSGS_WR:** Nesterov when M is the mass matrix of rigid bodies
  (`gfc3d_rigid_bodies_mass`: block diagonal, blocks of at most 12 dofs), none otherwise. On the
  rigid-body Global classes Nesterov solves at least as many problems (one fewer on
  PrimitiveSoup 1e-4); on LMA_block (finite elements) it solves fewer at 1e-8 (2 against 5 of
  25 with the cheaper sweeps, all failures being timeouts) and the extrapolation is often
  switched off by the safeguard. The AUTO value is resolved before `fc3d_nsgs` runs
  (`fc3d_nsgs_acceleration_resolve_auto`) and restored on return; `fc3d_nsgs` itself maps AUTO
  to Nesterov.
- **Pinned to plain sweeps:** the internal NSGS of FC3D_TFP (Tresca subproblems, one sweep loop
  per fixed-point iteration) and `test_gfc3d_nsgs_vs_wr` (the restarts are decided on the
  errors, which differ between GFC3D_NSGS and GFC3D_NSGS_WR).
- **Checks** (Mac): numerics, kernel and tutorial tests pass; the only result that changes is
  ColumnOfBeadsTS-MoreauJeanGOSI (GFC3D_NSGS_WR at tol 1e-14: 6.4e-12 absolute, 1.4e-12
  relative to the reference, eps 1e-12): reference regenerated in the tutorials.

- **APGD:** at 1e-8 it is the best on BoxStacks, Capsules, KaplasTower and LMA_block, and
  poor on the Spheres classes at 1e-4. GFC3D_APGD and GFC3D_APGD_WR take the same number
  of iterations; for their times, see [global APGD](#apgd-global).

<a id="nsn-ac-refactorize"></a>
## GFC3D_NSN_AC: refactorization of the Newton matrix with KLU (2026-12-20)

iparam `SICONOS_FRICTION_3D_NSN_NEWTON_FACTORIZATION` (19): `NEW` (0, the behaviour before:
a new LU of the regularized Newton matrix at each iteration, default sparse solver, CSparse)
or `KLU_REFACTORIZE` (1, default): KLU, one factorization, then refactorizations with the
same pivot sequence (`NM_LU_refactorize`; KLU factorizes again when the old pivots are unstable
for the new values: pivot growth, condition estimate).

- **Fixed pattern.** `update_jacobian_blocks` dropped the entries |x| ≤ DBL_EPSILON of the
  contact blocks A and B, so the pattern of J changed whenever a contact changed status (Chute
  3278: 55 factorizations and no refactorization in 100 iterations; LMA_block nc 160: 13 and
  1). With `KLU_REFACTORIZE` the 3×3 blocks are stored whole (explicit zeros): 1
  factorization, then refactorizations (Chute 1 + 54, LMA_block 1 + 13). The regularizations
  (PROXIMAL τD, ZERO_DIAGONAL, YES) add to the diagonal, which is in the pattern.
- **Storage.** The solver keeps a copy F of the regularized matrix in compressed columns
  (`NonsmoothNewtonFactorization`, `NonSmoothSolvers/nonsmooth_newton_factorization.h`, shared
  with GFC2D_NSN_AC); at each iteration the values of the new matrix are copied
  into F when the column pointers and row indices are the same, a new copy and factorization
  otherwise. The LM fallback and the line search are unchanged.
- **Results (Mac, tol 1e-8).** Same iterations and errors on 18 problems (one Chute problem,
  failed with both, ends at 2.3e-4 against 1.8e-4). LMA_block 1.7–2 × faster (nc 544: 42.6 →
  24.8 s; nc 2080: 6.6 → 3.7 s), Spheres 1.5–3 ×, BoxStacks, Capsules, KaplasTower 1.1–1.5 ×;
  Spheres1mm (1000 iterations, failed with both) 5–8 % slower, Chute ±10 %.
- **FCLIB Global collection** (workstation, 1106 problems, 1e-4 and 1e-8, timeout 120 s,
  `/scratch/vincent/claude/apgd_bench/nsn`): the same number of problems solved on every class
  and tolerance, except LMA_block 1e-8 (16 against 15); median times on the rigid-body
  classes 15–40 % lower. The machine was shared (load 60–90 besides the 36 workers):
  LMA_block nc 544 and nc 2080 timed one at a time are 2 × faster with KLU (nc-544-3 13.0 →
  5.8 s, nc-544-5 24.6 → 12.0 s, nc-2080-1 at 1e-8 11.5 → 6.0 s), the bench gave mixed times
  there.

**GFC2D_NSN_AC** (same iparam, `SICONOS_FRICTION_2D_NSN_NEWTON_FACTORIZATION` = 19, default
`KLU_REFACTORIZE`; the 2×2 blocks stored whole; the default ZERO_DIAGONAL regularization adds
to the diagonal of B, which is then in the pattern). Mac, tol 1e-8, LMA benchmark meshes of
`lma_benchmark --nx n --ny n` (case 1 unless stated): same iterations and final errors; nx 64
(16 576 dofs, 64 contacts, cases 1 to 5) 0.44–0.92 s → 0.21–0.46 s; nx 128 (65 920 dofs) 6.7 →
3.4 s (case 3: 3.4 → 1.6 s); nx 256 (262 912 dofs) 56 → 31 s; 1 factorization + 11 to 12
refactorizations. Granular 2D test problems and the small LMA files of the tests: same
iterations, times below 10 ms.

<a id="acceleration"></a>
## Shared Nesterov momentum (`nesterov_momentum.h`)

`NesterovMomentum` (θ, the previous error, the restart count) with
`nesterov_momentum_init`, `_advance` (θ_k → θ_{k+1}, returns
β_k = θ_k(1 − θ_k)/(θ_k² + θ_{k+1}) = (t_k − 1)/t_{k+1} with t = 1/θ, the FISTA form),
`_restart` and `_function_restart(e)` (restart if e > e_old). Used by `fc3d_apgd.c` (gradient
restart decided by APGD) and `fc3d_nsgs_acceleration.c` (function restart). The ADMM solvers
(`fc3d_admm.c`, `gfc3d_admm.c`) keep their own τ sequence: their restart goes back to the
previous iterate and scales the reference error by η, which the helper does not do.

### Open

- The `_WR` solvers stop on the error of the reduced problem and report the global error,
  slightly larger: an accelerated run that stops at the tolerance exactly is reported above
  it. GFC3D_NSGS stops on the global error since 2026-12-19 (below).
- The safeguarded Nesterov as the default of FC3D_NSGS / GFC3D_NSGS: the bench with the
  safeguard (above) has no loss against plain NSGS but LMA_block timeouts; the reference of
  ColumnOfBeadsTS-MoreauJeanGOSI would need regenerating.
- Nesterov on FC3D_NSGS: the full error each sweep (one product with W) costs 1.4–1.6 × a
  plain sweep on BoxesStack and Chute_1000; a light error between full checks would change
  the restart decisions (GFC3D_NSGS: [cost of a sweep](#gfc3d-nsgs-sweep-cost)).
- Anderson: a safeguard that keeps the memory (restart less often) on the stacks.

<a id="rfc3d-nsgs"></a>
## Rolling friction: port of the FrictionContact changes (2026-12-28)

`numerics/src/RollingFrictionContact/` received the changes made to FrictionContact since the
`2026.rc1` tag (the natural-map errors, convex sets, `solverState` and int indices were
already there). The block of a contact has size 5 (3D: r_N, r_T (2), r_R (2), the rolling cone
of `projection_rolling_cone.h`) or 3 (2D).

### RFC3D_NSGS and RFC2D_NSGS

- One loop for all the options, as `fc3d_nsgs.c` (the special loop of the most common options
  did the same operations), with the helpers of `nsgs_utils.h` (relaxation, light error,
  freezing counters, iteration table `nsgs_print_iteration_stats` at verbose > 0).
- Two errors: `incr_error`, the relative increment of the sweep, drives the tolerance of the
  local solver (ADAPTIVE strategies); `full_error`, the error of the problem, is the residual
  returned (the increment only with ERROR_EVALUATION_LIGHT). The tightening of the working
  tolerance when the increment passes but the full error does not is
  `tolerance_manager_check_convergence` (`utils/tolerance_manager.h`).
  `INTERNAL_ERROR_STRATEGY_TOL_SQRT_N_CONTACT` (tol / sqrt(nc)) is accepted.
- `*info = NUMERICS_ERR_MAX_ITER` when the iteration budget is exhausted.
- Shuffled sweeps: the order was never allocated (SHUFFLE_TRUE dereferenced NULL); now an int
  array, seeded by SHUFFLE_SEED.
- Freezing of contacts (default off, now also in 2D): a contact is skipped for
  iparam[FREEZING_CONTACT] sweeps when its squared increment is below
  tol² / (1000 nc²) × |r_c|², or |r_c|² below |r|² / (1000 nc²), tol the working tolerance.
  This is the threshold of 5238f2619, computed in double. fc3d_nsgs.c had 1000 tol² / nc²
  since dc402044b (int cleanup: `tmp = nc*nc/1000.; tol²/tmp`), 10⁶ times looser: fixed
  2026-12-28. The freezing collection of FC3D (`test_nsgs_freeze_1.c`) did not test it any more:
  with the default acceleration AUTO (Nesterov in `fc3d_nsgs`, 2b702729d) freezing is ignored;
  its entries now set ACCELERATION_NONE. Capsules problems at 1e-5, freezing 10 sweeps, NSGS
  sweeps with the inverted / fixed threshold: i100-1090 4878 / 4680, i100-889 4226 / 3400,
  i101-404 3424 / 2976, i103-990 7209 / 4978 (errors equal or smaller); i122-1617 fails with
  both (≈ 4e-5 after 10000).
- Results: identical sweeps on the rockfall collection (24/30 at 1e-3, ~1300 at 1e-5) and on
  the 9 configurations of `test_rfc2d_nsgs`; the shuffled order (each sweep, seed 1) needs
  67/42 sweeps at 1e-3, the 2D freezing (10 sweeps) converges on all the random chains.

Acceleration of the sweeps (iparam 21/22/28, as [FC3D_NSGS](#nsgs-acc)): the state and the
Nesterov / Anderson steps of `fc3d_nsgs_acceleration.c` take the block size and the
operations of the problem (`NSGS_AccelerationOps`: full error, projection of a block onto
its cone; `nsgs_acceleration_init/step/finish/free`); the `fc3d_nsgs_acceleration_*`
functions are these with dim 3, `computeError` and `soc_projection_3d` (same operations, FC3D
results unchanged). RFC3D_NSGS, default local solver, error per block as in the tests
(sweeps; the test problems regenerated on 2026-12-29, see [test data](#rfc3d-test-data)):

| tol | data | plain | Nesterov | Anderson (m = 5) |
|---|---|---|---|---|
| 1e-3 | rockfall_14_9756 | 18 | 14 | 17 |
| 1e-3 | rockfall_21_26008 | 21 | 10 | 8 |
| 1e-3 | spheres_pile_42_1720 | 17 | 1 | 1 |
| 1e-5 | rockfall_14_9756 | 390 | 151 | 332 |
| 1e-5 | rockfall_21_26008 | 526 | 174 | 426 |
| 1e-5 | spheres_pile_42_1720 | 317 | 8 | 10 |

**Default AUTO (Nesterov) since 2026-12-29**, as FC3D_NSGS; GRFC3D_NSGS_WR, which takes the
RFC3D_NSGS defaults, gets it too (rolling problems come from rigid bodies). NONE was the
default before: it had been chosen on the problems generated with the wrong contact Jacobian,
where Nesterov stalled at 7.7e-5 (6000 sweeps) on rockfall_21_54029 at 1e-5 (plain 1293,
Anderson 1247; rockfall_14_25792: 1299 / 194 / 1178). On the regenerated problems, the
default entries of `rolling_fc3d_TEST_FIRST_ORDER_COLLECTION` with AUTO against NONE (sweeps):

| tol | local solver | rockfall_14 | rockfall_21 | spheres_pile_42 | spin_pile_12 |
|---|---|---|---|---|---|
| 1e-3 | PLI | 18 → 14 | 21 → 10 | 15 → 1 | 58 → 12 |
| 1e-3 | POC | 68 → 52 | 241 → 295 | fails → 165 | fails → 102 |
| 1e-3 | NSN | 18 → 14 | 21 → 10 | 17 → 1 | 11 → 5 |
| 1e-5 | PLI | 390 → 151 | 526 → 174 | 317 → 8 | 18 → 5 |

POC (no local iterations) now converges on the two piles, so entries 6 and 7 are no longer
expected failures; PLI with freezing (freezing is ignored with an acceleration) and the plain
1e-5 entry set ACCELERATION_NONE explicitly, so plain sweeps stay tested.

### Test data {#rfc3d-test-data}

The problems of `numerics/src/RollingFrictionContact/test/data` were regenerated on
2026-12-29 with the fixed NewtonEulerVelocityAngularVelocityR (4d1784f1d: Jacobian of the
second body) and the body/terrain contact fix, by the tutorials (siconos-tutorials
`examples/mechanics/`) run against a numerics library with the problem dump enabled
(`FILE_OUTPUT` in `rolling_friction_3d_driver.c`, `FCLIB_OUTPUT` in
`global_rolling_friction_3d_driver.c`), sizes chosen to test the code, not the performance:

| file | generator | contacts | |
|---|---|---|---|
| rockfall_14_9756, rockfall_21_26008 | RockFall/simu_rockfall_biplan.py (seeded) | 14, 21 | block-terrain, non-symmetric W (gyroscopic term) |
| spheres_pile_42_1720 | RollingFriction/spheres_pile.py (250 spheres, `random.seed(0)`, 3 s) | 42 | sphere-sphere and sphere-ground |
| RFC3D_sphere_1, RFC3D_sphere_2 | RollingFriction/sphere.py, sphere_transverse.py | 1 | sphere-ground |
| RFC3D_cube_1 | RollingFriction/cube.py | 2 | cube-ground |
| GRFC3D_spheres_pile-ndof-60-nc-12-575 (.dat and FCLIB .hdf5) | RollingFriction/spheres_pile_MoreauJeanGOSI.py (128 spheres, `random.seed(0)`) | 12 | 10 spheres, sphere-sphere and sphere-ground |
| GRFC3D_spin_spheres_pile-ndof-60-nc-12-575, spin_spheres_pile_12_575 | built from the previous one ([spinning friction](#spinning-friction)) | 12 | dimension 6, global and reduced |

They replace rockfall_14_25792, rockfall_21_54029, spheres_pile_270_8290 and the Chute
problem GRFC3D_Chute-ndof-768-nc-4-3 (FCLIB library). `rfc3d_sphere_from_grfc3d*.dat`, not
used by the collections, were not regenerated. The file name is
`<example>_<contacts>_<solver call>.dat`.

### Local solvers

- ONECONTACT_NSN (3003): a singular Newton matrix (`solve_5x5_gepp_for_loop` ≠ 0) or a
  non-finite residual stops the local solve with the previous reaction (before, dR = F was
  added to r). Damped steps on option: iparam[NSN_LINESEARCH] = GOLDSTEINPRICE, Goldstein–Price
  line search on |F|²/2 along the Newton direction (at most LINESEARCH_MAX_ITER trials), as
  FC3D ONECONTACT_NSN_GP; default full steps. On the rockfall collection both converge like
  the projection with local iterations (each local problem is solved to round-off).
- Projection with local iterations: the FC3D `with_test` gate (no convergence test with at
  most 2 local iterations, aca372fc4) is not ported: the rolling loop tests the
  natural-map residual of the step it has just computed (no extra evaluation), and its
  defaults (1000 / 100 local iterations) always test.

### RFC3D_ADMM

As `fc3d_admm.c` (ff1b1c332, 36a948e15): residual balancing of rho by default, plain ADMM
restarts from (ξ, z), tolerance reduction max(r/s_p, s/s_d) tol / error, final error only after
the last iteration without convergence, error on the user's M with SYMMETRIZE, the sparse copy
of M freed, the asymmetric [M; I] triplet made the latest storage, m = 5 nc. rockfall_14
converges at 1e-4 in 705 iterations (it failed with the constant rho); rockfall_21 is at
1.2e-3 after 1000. rockfall_14 at 1e-3, 2000 iterations, before / after the port:

| SYMMETRY | rho | acceleration | before | after |
|---|---|---|---|---|
| FORCED_ASYMMETRY | constant | none | 6.9e-2 | 5.8e-2 |
| FORCED_ASYMMETRY | residual balancing | none / restart | 3.9e-2 | 3.9e-2 |
| SYMMETRIZE | constant | none | 6.2e-2 | 4.3e-2 |
| SYMMETRIZE | residual balancing | none | 818 it. | 412 it. |
| SYMMETRIZE | residual balancing | restart | 433 it. | 431 it. |

(rockfall_14_25792, the problem used before 2026-12-29.) The asymmetric formulation (ADMM
on [M; I]) did not converge on any problem: its projection on the dual of the rolling cone,
`rolling_cone_dual_projection`, was an empty stub (the vector left unchanged). Since
2026-12-29 it is computed by Moreau's decomposition, P_{K*}(u) = u + P_K(−u), with
K* = {u_N ≥ μ‖u_T‖ + μ_r‖w_R‖} (the dual of the intersection of the friction and rolling cones
is the sum of their duals); checked in `tools/test/test_projection.c` (membership, polar
residual in K, orthogonality, idempotence, equal to `soc_dual_projection_3d` when w_R = 0).
On [M; I], at 1e-3: RFC3D_sphere_2 11 iterations, RFC3D_cube_1 48 (no convergence before);
rockfall_21_26008 (non-symmetric W) 1.7 after 1000 iterations, 0.19 after 5000, where
SYMMETRIZE converges: the asymmetric formulation is still slow there.

### GRFC3D_NSGS_WR

One factorization of M (`globalFrictionContact_reduce_to_FrictionContact_with_factors`,
reused for v = M⁻¹(q + H r)); the reference H^T M⁻¹ q = q_W − b of the error is stored in the
cache of the options (no new factorization); `dparam[RESIDU]` is the error of the global
problem in the De Saxcé form (`global_rolling_friction_3d_compute_error(..., 1)`). Chute
768/4: 2 sweeps, 4.3e-14 (the convex form gives 0.26 on the same solution).

### GRFC3D_IPM

- Refuses mu ≤ 0 or mu_r ≤ 0 (the change of variable P_mu divides by both,
  `gfc3d_ipm_refuse_frictionless`); the user's M is kept (symmetrized copy); use-after-free of
  M in the loop and leaks of H^T removed; the driver opens the natural-map error cache.
- Stopping test on the original problem (as the
  [GFC3D IPMs](GLOBAL_FRICTION_CONTACT.md#ipm-stopping)): when the IPM test (residuals of the
  scaled problem ≤ ipm_tol) is met, the error of the original problem (reaction P_mu r,
  u = H^T v + b, `global_rolling_friction_3d_compute_error` in the form solved: convex by
  default, De Saxcé with UPDATE_S = 1) must be ≤ tol; otherwise ipm_tol /= 10 (down to
  `GFC3D_IPM_MIN_INTERNAL_TOL`). Chute 768/4: the scaled test stopped at iteration 5 with an
  error 4.2e-4 > tol = 1e-4; now iteration 6, 5.4e-5.
- The reaction and the velocity are returned in the original variables (r = P_mu r̃,
  u = H^T v + b; the scaled ones before); `dparam[RESIDU]` is the error of the original problem.
- A failed linear solve (`NM_LDLT_solve`, `NM_LU_solve`) stops the iterations
  (info 2), as a NaN Jacobian; the relative gap and the complementarity norm are `relGap` and
  `complemResidualNorm` of `gfc3d_ipm_tools.h` (the step length keeps its safeguard).

## Rolling and spinning friction: dimension 6 (2026-12-29) {#spinning-friction}

### Model

The rolling friction problems get a sixth component: the moment r_S around the normal
(spinning, or twisting, friction) and its dual velocity u_S, the relative angular velocity
around the normal. Each contact has r = (r_N, r_T, r_R, r_S) ∈ ℝ^(1+2+2+1) and the cone

  K = { r | ‖r_T‖ ≤ μ r_N, ‖r_R‖ ≤ μ_r r_N, |r_S| ≤ μ_s r_N },

μ_s a length like μ_r. The three friction laws are decoupled: each one has its own
coefficient and its own maximal dissipation, coupled only through r_N. A coupled law, such
as the ellipsoidal limit surfaces of Contensou-type models, is not done: it needs a contact
patch model and is not a product of cones. The dual cone is
K* = { u | u_N ≥ μ‖u_T‖ + μ_r‖u_R‖ + μ_s|u_S| } and the modified (De Saxcé) velocity is
u + (μ‖u_T‖ + μ_r‖u_R‖ + μ_s|u_S|) e_N. With μ_s = 0, r_S = 0 and u_S is free: the problem
is the dimension-5 one.

Data: `RollingFrictionContactProblem` and `GlobalRollingFrictionContactProblem` have a
field `mu_s` (NULL for dimension 5). The dimension is still `problem->dimension` (5 or 6) and
the solver ids are the same. The `.dat` files of dimension 6 have one more line, the μ_s
values after the μ_r ones. In Python, the constructors take `mu_s=` (required for
dimension 6, refused otherwise).

### Projection: cones of several blocks sharing the normal

The rolling cone (5D) and the rolling and spinning cone (6D) are both
K = { x | ‖x_b‖ ≤ c_b x_N, b = 1…k } (blocks of sizes {2, 2} and {2, 2, 1}, coefficients
{μ, μ_r} and {μ, μ_r, μ_s}). `shared_normal_cones_projection` (`projection_rolling_cone.h`)
projects onto any such cone (k ≤ 8):

- x ∈ K: unchanged. x in the polar cone (Σ c_b ‖x_b‖ ≤ −x_N): 0.
- Otherwise the projection p satisfies, for the active blocks A,
  p_b = c_b t x_b/‖x_b‖ (radial scaling onto the boundary), the other blocks unchanged, and
  the normal component t > 0 solves t = x_N + Σ_b c_b (‖x_b‖ − c_b t)_+ (stationarity of
  ½‖p − x‖² with the multipliers of the active constraints). The right-hand side minus t is
  strictly decreasing and piecewise linear, with breakpoints ‖x_b‖/c_b, so
  t = (x_N + Σ_A c_b ‖x_b‖)/(1 + Σ_A c_b²), A = { b | ‖x_b‖ > c_b t }. The breakpoints are
  sorted in decreasing order and the blocks added one by one while the root lies below the
  next breakpoint (sign test φ(breakpoint) > 0, robust to ties: the first version tested
  the consistency of A strictly and fell back to "all active" on a boundary point with tied
  breakpoints, which moved points already on the boundary). A block with c_b = 0 is always
  active (projected to 0).
- Jacobian of the projection (outside K and its polar): with g = (1, (c_b s_b)_A, 0),
  s_b = x_b/‖x_b‖ and D = 1 + Σ_A c_b², J = g gᵀ/D + Σ_A (c_b t/‖x_b‖)(I − s_b s_bᵀ) on the
  active blocks, identity on the inactive ones; 0 rows/columns for an active block with
  c_b = 0. Inside: I; polar: 0.
- Dual cone: Moreau, P_K*(u) = u + P_K(−u) (as the 5D `rolling_cone_dual_projection`).

The 5D `rolling_cone_projection` is kept (the solvers of dimension 5 call it; it agrees with
the generic projection to 1e-14 relative, Jacobian 1e-12, `test_projection.c`). The 6D
wrappers are `rolling_spinning_cone_projection`, `…_dual_projection`,
`…_projection_jacobian`; the status is `SHARED_NORMAL_CONES_POLAR`/`INSIDE` or
`SHARED_NORMAL_CONES_BOUNDARY` + the mask of the active blocks (friction 1, rolling 2,
spinning 4). `ConvexSet` (`convex_set3`, `p3` = μ_s) dispatches dimension 6 to them, so the
natural-map errors handle the 6D problems. The tests check, on random points for μ ∈
{0.3, 1, 2}, μ_r ∈ {0.05, 0.5, 1.5}, μ_s ∈ {0, 0.02, 0.4, 3}: P(x) ∈ K, P(x) − x ∈ K*,
orthogonality, idempotence, the dual projection, the Jacobian against central finite
differences, every active set, and the 5D projection when x_S = 0.

### Solvers

- Errors: `rolling_friction_3d_compute_error` and `global_rolling_friction_3d_compute_error`
  in dimension 5 or 6 (`…_compute_modified_local_velocity_dim`, `…_local_error_dim`).
- RFC3D_NSGS: blocks of size `problem->dimension`; the local problem has μ_s; the
  acceleration (Nesterov, Anderson) works on blocks of up to `NSGS_ACCELERATION_MAX_DIM` = 6
  (a `double r_old[5]` overflowed in dimension 6) with the 6D projection.
- Local solvers: ProjectionOnCone and ProjectionOnConeWithLocalIteration with the 6D shift
  and projection; ONECONTACT_NSN with the natural map
  F = R − P_K(R − ρ(v + (μ‖v_T‖ + μ_r‖v_R‖ + μ_s|v_S|)e_N)) and its Jacobian
  dF = A dv + B dR, A = H ρ(I + D), B = I − H, H the Jacobian of the projection, D the
  derivative of the shift (row 0: μ s_T, μ_r s_R, μ_s sign(v_S), with s = (1, 0) and
  sign = 1 at 0, the 5D conventions) (`rolling_spinning_friction_3D_computeNaturalMap`).
  The 6×6 dense operations are in `rolling_friction_3d_local_dense.h` (internal), which calls
  the 5×5 routines for dimension 5; the spectral ρ = 1/λ_max uses a power iteration on the
  symmetric part of W_cc in dimension 6.
- RFC3D_ADMM (symmetric and [M; I]): the 6D projection and dual projection.
- GRFC3D_NSGS_WR: the reduction is generic in the dimension. GRFC3D_IPM refuses
  dimension 6 (its change of variables is written for two cones): use NSGS_WR.

The results of dimension 5 do not change: NSGS with NSN, PLI and POC, ADMM symmetric and
[M; I] on RFC3D_sphere_1/2, RFC3D_cube_1, rockfall_14_9756 and spheres_pile_42_1720, and
NSGS_WR on GRFC3D_spheres_pile, give bit-identical reactions and iteration counts to the
library before the change (f1517f2cd). For PLI/POC this needed the same summation order of
v_N + μ‖v_T‖ + μ_r‖v_R‖ (the first version, v_N + (shift), differed in the last bits).

### Test data and checks

The numerics test data predate the kernel part and are built from
GRFC3D_spheres_pile-ndof-60-nc-12-575 (10 spheres, 12 contacts, one between two spheres):
the spinning row of a contact is the relative angular velocity along the normal,
n = t₁ × t₂ in the body frame, from the angular blocks c₁, c₂ of the two rolling rows of H
(dofs 3–5 of each 6-dof body); the sign of the second body comes from the translational parts
of the first tangent row; b_S = 0, μ_s = μ_r = 10⁻³
(`GRFC3D_spin_spheres_pile-ndof-60-nc-12-575.dat`, and its reduction
`spin_spheres_pile_12_575.dat`). Results (per-block error, tol 1e-8):

- NSGS-NSN 30 sweeps, NSGS-PLI 238 sweeps, NSGS_WR 30 sweeps; spin sliding where
  |r_S| = μ_s r_N, u_S = 0 (≤ 6e-12) where it sticks.
- With μ_s = 0, NSN and NSGS_WR give r_S = 0 and the 5D solution to 7e-12 (relative).
  PLI converges to another solution of the 5D problem (its 5D error is 1e-8): the pile has
  redundant contacts and the solution is not unique.
- POC (no local iterations) and ADMM do not converge on this problem, as on its 5D version.

In the collections: `rolling_fc3d_TEST_FIRST_ORDER_COLLECTION` (d = 3; expected failures
POC and ADMM as for the 5D pile), `grfc3d_TEST_IPM_COLLECTION_1` (IPM refused, NSGS_WR
converges).

### Kernel

- `NewtonImpactRollingFrictionNSL(en, et, mu, muR, muS, 6)` (python
  `NewtonImpactRollingFrictionNSL(en, et, mu, muR, muS, size)`, accessors `muS()`/`setMuS()`).
  The restitution coefficients act on the normal and tangential rows only (no change in
  `MoreauJeanOSI`/`MoreauJeanGOSI`).
- `NewtonEulerVelocityAngularVelocityR`: the number of rows is the size of the interaction
  (5 or 6, anything else throws in `initialize`). Row 6 of H is the spin
  n·(ω₁ − ω₂), i.e. `sign * contactFrame_.row(0) * R_body` on the angular columns of each
  body (rows 4–5 use rows 1–2 of the contact frame, the tangents).
- `RollingFrictionContact(6, …)` (driver `rolling_friction_3d_driver`) and
  `GlobalRollingFrictionContact(6, …)` (NSGS_WR; IPM refuses dimension 6) collect μ_s from
  the laws and set `mu_s` and the dimension of the numerics problem. A law whose size is not
  the dimension of the problem throws in `checkCompatibleNSLaw` (mixing sizes 5 and 6 gave
  wrong offsets).
- Two fixes found on the way in `GlobalRollingFrictionContact`: a private
  `_contactProblemDim = 5` hid the one of `GlobalFrictionContact`, set by the constructor;
  `updateMu()` filled `_mu_r` with μ and left `_mu` alone (harmless only because
  `updateMur()` was called right after it).
- Tests: `NewtonEulerRelationsTest` checks H of size 6 against the relative velocity and
  n·(ω₁ − ω₂), and the gap gradient (finite differences). In
  `TimeSteppingSchemesTest::sphereSpinningFriction`, a sphere rests on a plane and spins about
  the vertical, with the local and the global formulations. With size 6 the spin follows
  I ω̇ = −μ_s m g, ω(t) = ω₀ (1 − t/t*), stops at t* = 0.4 and then sticks (relative error
  3e-12). With size 5 it keeps ω₀. In both cases the sphere neither slides nor rolls. The
  contact needs an activation threshold (1e-10): the round-off gap of the resting sphere
  released it at step 2.

### Mechanics and io

- `add_Newton_impact_rolling_friction_nsl(name, mu, mu_r, e, gid1, gid2, mu_s=None)` writes
  the optional attribute `mu_s` (`format_v1.json`). In 3D, when one rolling law of the
  scene has it, `mechanics_run` builds every rolling law with size 6 (`mu_s` = 0 for the
  laws without it: the sizes of the laws must be the dimension of the problem) and the
  `RollingFrictionContact` / `GlobalRollingFrictionContact` of dimension 6
  (`_spinning_friction`, `_rolling_contact_dimension`).
- The Bullet manager creates the `BulletVelocityAngularVelocityR` of a rolling law of size 5
  or 6; the relation takes its number of rows from the interaction.
- `MechanicsIO::contactPoints`: a 3D rolling contact has 6 more columns after ds1, ds2 (31,
  32 in the cf table with t), the layout of the vnative backend: rolling velocity [3] and
  rolling reaction [3] (rows 3–5 of y[1] and λ[1]), the third components being the spin, zero
  for a law of size 5. Before 2026-12-29 the rolling rows were not written at all
  (25 columns). Rows of different widths are completed with zeros (the width was the one
  of the last contact).
- Test: `io/python/tests/test_bullet_body_attributes.py::test_spinning_friction`, a Bullet
  ball resting on the ground and spinning (ω₀ = 10, μ_s = 0.01, T = 0.2): ω_z(T) = ω₀ −
  μ_s m g T / I to 1e-3 (size 6) or ω₀ (size 5), no sliding or rolling, 32 columns, the spin
  reaction −sign(u_S) μ_s r_N.

### Open

- Real dimension-6 test data (from a Bullet scene) and a tutorial example.
- GRFC3D_IPM in dimension 6 (three cones in the change of variables).
- FCLIB: dimension 6 is not in the format (`.dat` only).
