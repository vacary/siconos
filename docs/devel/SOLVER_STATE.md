# Solver state and work arrays: who owns what in `SolverOptions`

A `SolverOptions` is reused from one call to the next: a time stepping calls the same solver
with the same options at every step, with problems whose sizes change, and a solver often hands
its options, or its internal solver options, to other code (a `*_WR` wrapper, an error function,
a local solver). This page gives the rules of ownership of the memory that a `SolverOptions`
carries (`solverState`, `dWork`/`iWork`, `solverData`, `errorData`, `solverParameters`,
`callback`), the patterns to follow in a solver, how to test them, what is left of the former
uses, and the target design.

Contents:

- [Why: the bugs of December 2026](#why)
- [The fields and their owners](#fields)
- [Rules](#rules)
- [Patterns](#patterns)
- [Copy and delete](#copy-delete)
- [Testing](#testing)
- [Status: converted solvers and legacy uses](#status)
- [Target design](#target)

<a id="why"></a>

## Why: the bugs of December 2026

The shear-compression test of the 3D masonry wall (siconos-tutorials,
`examples/mechanics/FEM/native/Masonry3D/shear_wall_3d.cpp`) calls the GFC3D solvers at every
time step with the same options. Two of them crashed at the second step:

- `GFC3D_NSN_AC_WR`: double free. `gfc3d_compute_error` left its scratch (2 n doubles) in
  `options->dWork`. The options of a WR solver are the options of its local fc3d solver
  (registered with the set_default of the local solver), and the local NSN solver
  (`fc3d_nonsmooth_Newton_solvers_solve`) took any non-NULL `dWork` for its own buffer, with a
  `NumericsMatrix` placed inside it.
- `GFC3D_IPM_FP` (and `IPM_SNM`, `FC3D_IPM_SNM`, `GRFC3D_IPM`): segfault. The end of a call
  freed the solver data and left an 8-byte block (the projection error) in `solverData`, while
  `dWork` was kept. The next call saw `dWork`, skipped the initialization, and read the 8-byte
  block as its data.

A review of every use of the fields then found the same kind of faults elsewhere:

- `convexQP_compute_error` allocated 2 n doubles in `dWork` but recorded 2 m + n, and summed
  into what the previous call had left (it assumed zeros); the ConvexQP and VI error functions
  used any `dWork` without checking its size.
- the GenericMechanical NSGS took any `dWork` as its 2 n workspace, without checking its size;
- the RFC2D projection local solver checked `dWorkSize < nc` where it needs 11 nc doubles and
  3 nc ints (the trivial-solution option), and could use a NULL `iWork`;
- `FC3D_TFP` and `FC3D_PFP` passed the slip thresholds to their internal solvers by setting the
  internal solver's `dWork`, and allocated a new `dWork` at each call without freeing the
  former one;
- the generic NSGS adapters stored the local solver (a function pointer) in the `solverData` of
  the local solver options;
- `solver_options_copy` shared `solverData`, which `solver_options_delete` frees: two copies,
  two frees.

All have the same cause: a buffer whose owner is not defined, written by one piece of code and
read by another that takes it for its own. The rules below define the owner of each one.

<a id="fields"></a>

## The fields and their owners

| Field | Content | Owner | Lifetime | `solver_options_copy` |
|---|---|---|---|---|
| `solverState` | state kept by a solver between its calls (factorizations, work arrays, data built for a problem) | the solver whose id is in its header | until a call with another solver or other sizes, `solver_state_free`, or `solver_options_delete` | not copied |
| `dWork`, `iWork` | legacy work arrays | the solver of these options only | that solver's init/free, or `solver_options_delete` | copied (contents) |
| `solverData` | input of a call given by the caller (the user rho of `SICONOS_FRICTION_3D_NSN_AC`), or the private data of a legacy solver | the caller (input), the legacy solver | the call; freed by `solver_options_delete` if still set | not copied |
| `errorData` | cache of the error computation (natural_map_error.h) | the error functions | a driver call | not copied |
| `solverParameters` | extra parameters (GAMS, Newton methods), set with `solver_options_set_parameters` | the options (released by `solverParametersFree`, `free()` if NULL) | until replaced, or `solver_options_delete` | deep copy with `solverParametersCopy`; NULL in the copy without it |
| `callback` | user callback (env and function) | the options (the env stays the user's) | `solver_options_delete` | new `Callback`, same env and function |

`SolverState` (`numerics/src/core/SolverOptions.h`):

```c
struct SolverState {
  int solver_id;                    /* owner: id of the solver that built the state */
  int sizes[3];                     /* sizes of the problem it was built for */
  void (*free)(SolverState* state); /* releases the state and the struct itself */
};
SolverState* solver_state_get(SolverOptions* options, int solver_id, int n0, int n1, int n2);
void solver_state_set(SolverOptions* options, SolverState* state, int solver_id,
                      int n0, int n1, int n2, void (*free_fn)(SolverState*));
void solver_state_free(SolverOptions* options);
```

`solver_state_get` returns the state if its owner and sizes match, else it frees it (with its own
free function) and returns NULL. `solver_state_set` frees the former state, unless it is the same
one.

<a id="rules"></a>

## Rules

1. **A solver keeps what it needs between calls in `solverState`**, in a struct whose first
   member is a `SolverState`, built for one solver id and three sizes of the problem, released
   by its own free function. Never in `solverData`, never in `dWork`.
2. **Scratch of a single call is a local array** (`malloc`/`free` in the call), or part of the
   state. An allocation per call is not a cost that matters next to a factorization.
3. **`dWork` and `iWork` belong to the solver of these options only.** Code of another solver
   (a parent, a `*_WR` wrapper, an error function, the driver) never writes them, and a solver
   never takes a non-NULL `dWork` for a buffer it did not allocate. A solver that still uses
   them allocates them in its own init (or at its entry), checks their size at each use, and
   frees them in its own free. New code does not use them.
4. **Error functions use local scratch** (or the `errorData` cache): they run on the options of
   the solver that calls them, which may be the options of another solver (WR).
5. **Data passed to an internal or local solver goes through the problem or an explicit
   argument**, never through the child's `dWork` or `solverData`. Examples:
   - `FC3D_TFP`, `FC3D_PFP`: the internal solvers receive a Tresca problem, a shallow copy of
     the problem whose `mu` holds the slip thresholds R_i = mu_i r_N,i
     (`fc3d_Tresca_compute_error`, the cylinder and disk projections read `problem->mu`);
   - the generic NSGS: the local solver chosen by the adapter is passed through
     `NSGSLocalToolkit::local_solver_data` to the `solve_local` callback.
6. **`solverData` is input, not state.** A caller that lends data there (the Python binding
   lends the user rho) removes it after the call: `solver_options_delete` frees what is left.
7. **A state does not change the results.** The converted solvers reset their state at each
   call (starting point, change of variable of the current mu, zero work arrays): a call with
   reused options gives the result of a call with fresh options. A warm start is a choice of the
   user (an iparam), never a side effect of the reuse of the options.
8. **Outputs go in `dparam`/`iparam`**, with a named index: e.g. the projection error of
   `GRFC3D_IPM` in `dparam[SICONOS_FRICTION_3D_IPM_DPARAM_PROJECTION_ERROR]`, not in a block
   left in `solverData`.
9. **The registry free function releases the state**: `solver_state_free(options)` (the former
   `*_free(problem, options)` functions do that now).
10. **Nothing is shared between two options.** `solverParameters` is set with
    `solver_options_set_parameters(options, params, copy_fn, free_fn)`: the options own them,
    `free_fn` releases them (when replaced or deleted) and `copy_fn` copies them for
    `solver_options_copy`. Without `copy_fn` the copy has no parameters, and the solver builds
    its defaults (Newton methods: `newton_LSA_param_copy`, plain values; GAMS:
    `SN_GAMS_set_default_params`, no copy). Never assign `options->solverParameters` directly.

<a id="patterns"></a>

## Patterns

### A state reset at each call

```c
typedef struct {
  SolverState header; /* first member */
  double* work;
  size_t work_size;
  NumericsMatrix* P;  /* built for the problem of the call */
} MySolverState;

static void my_state_free(SolverState* state) {
  MySolverState* st = (MySolverState*)state;
  if (!st) return;
  free(st->work);
  NM_free(st->P);
  free(st);
}

static MySolverState* my_state(Problem* problem, SolverOptions* options) {
  int n = ..., m = ...;
  MySolverState* st =
      (MySolverState*)solver_state_get(options, SICONOS_MY_SOLVER, n, m, 0);
  if (!st) {
    st = calloc(1, sizeof(MySolverState));
    st->work_size = (size_t)(2 * n + m);
    st->work = NV_calloc(st->work_size);
    solver_state_set(options, &st->header, SICONOS_MY_SOLVER, n, m, 0, my_state_free);
  }
  /* reset: what depends on the data of the problem, zero work arrays */
  memset(st->work, 0, st->work_size * sizeof(double));
  NM_free(st->P);
  st->P = build_P(problem);
  return st;
}

void my_solver(Problem* problem, double* z, double* w, int* info, SolverOptions* options) {
  MySolverState* st = my_state(problem, options);
  ...                 /* no free at the end: the state stays for the next call */
}

static void my_solver_free_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  solver_state_free(options);
}
```

Use a fixed solver id (`SICONOS_MY_SOLVER`), not `options->solverId`, when the same code runs on
the options of another solver (the fc3d ADMM under `GFC3D_ADMM_WR`): the owner is the code that
builds the state. When the sizes of the state depend on an option (the ADMM symmetry, the linear
system form of an IPM), put it in the three sizes, or allocate for every case.

Examples: `gfc3d_ipm_state` (`gfc3d_ipm_tools.c`), `gfc3d_nsn_ac_state`
(`gfc3d_nonsmooth_Newton_AlartCurnier.c`), `gfc3d_admm_state`, `fc3d_admm_state`,
`rolling_fc3d_admm_state`, `fc3d_ipm_snm_state`, `MixedProblemNSGSData` (`MixedProblem_nsgs.c`).

### A state rebuilt at each call

When the state is cheap to build next to the solve, or its initialization has many branches,
build it at each call (`solver_state_set` frees the former one): `global_rolling_friction_3d_IPM_init`.

### Passing data to a child

```c
/* the internal solver solves the Tresca problem of the current thresholds */
double* threshold = NV_alloc(nc);
FrictionContactProblem tresca_problem = *problem;
tresca_problem.mu = threshold;
for (...) {
  for (ic = 0; ic < nc; ic++) threshold[ic] = fmax(0.0, problem->mu[ic] * reaction[3 * ic]);
  internal_solver(&tresca_problem, reaction, velocity, info, internal_options);
}
free(threshold);
```

<a id="copy-delete"></a>

## Copy and delete

- `solver_options_delete` releases, in this order: `solverParameters`, `solverData`, the error
  cache, the state, the callback, the internal solver options (recursively), `iWork`, `dWork`,
  `iparam`, `dparam`.
- `solver_options_copy` shares nothing: it copies `iparam`, `dparam`, the contents of
  `dWork`/`iWork`, the internal solver options (deep copies), `solverParameters` (with
  `solverParametersCopy`, NULL without it) and the callback (a new `Callback` with the same env
  and function); it does not copy `solverState`, `solverData` and `errorData` (NULL in the
  copy). The copy and the source can be deleted in any order.

<a id="testing"></a>

## Testing

- `numerics/src/FrictionContact/test/test_gfc3d_reuse_options.c`: each GFC3D solver solves the
  problems A, A, B, A (two sizes) with one options object, in dense and sparse storage; the
  results must match those of fresh options (same info, reactions within 1e-4, error at most
  10 max(tol, error of the reference)). Each solver runs in a child process, so a crash fails
  the solver without stopping the others. Add a solver to its list when it gets a state.
- `numerics/src/tools/test/test_solver_state.c`: the API (owner and size checks, replacement,
  copy, delete), and the ownership of `solverParameters` and `callback` (deep copy, no
  parameters without a copy function, each options frees its own).
- For a conversion: compare the results of the test collections before and after (residuals
  and iteration counts must be identical, the state being reset at each call), and run the
  FCLIB subset (`siconos_fclib_bench`, `docs/devel/FCLIB_BENCHMARK.md`) for the timings.

<a id="status"></a>

## Status: converted solvers and legacy uses

State in `solverState` (branch `fix/solver_state_ownership`, December 2026):

| Family | Solvers |
|---|---|
| GFC3D | `IPM_FP` (and fixed variant), `IPM_SNM`, `NSN_AC`, `ADMM`; `NSGS`, `APGD`, `VI_*`, `IPM_ANM` use none |
| FC3D | `IPM_SNM`, `ADMM`; NSN core (`fc3d_nonsmooth_Newton_solvers_solve`) with local arrays only; `TFP`, `PFP` (Tresca problem) |
| Rolling | `GRFC3D_IPM`, `RFC3D_ADMM` |
| Mixed | `MIXED_NSGS`; `GENERIC_MECHANICAL_NSGS` (workspace of the call) |
| Error functions | `gfc3d_compute_error*`, `gfc2d_compute_error`, `convexQP_compute_error*`, `variationalInequality_computeError` (local scratch) |

Legacy uses left (they follow rule 3, unless noted):

- **Local solvers with their own per-contact arrays** (rho of the projections, LU factors,
  cached inverses), allocated by their initialize and freed by their free:
  `fc3d_projection.c`, `fc3d_onecontact_nonsmooth_Newton_solvers.c`,
  `plasticity_2d_druckerprager.c`, `plasticity_2d_onecone_nonsmooth_Newton_solvers.c`,
  `rolling_friction_2d_projection.c`, `rolling_friction_2d_enum.c`,
  `rolling_friction_3d_projection.c`, `rolling_friction_3d_onecone_nonsmooth_Newton_solvers.c`,
  `soclcp_projection.c`, `cohesive_friction_3d_projection.c`.
- **Solvers with their own legacy work arrays**: MLCP (`mlcp_driver.c` allocates them with
  `SICONOS_IPARAM_PREALLOC`, `mlcp_enum.c`, `mlcp_direct*.c`, `mlcp_path_enum.c`, `mlcp_FB.c`),
  LCP (`lcp_enum.c`, `lcp_pivot.c`), `GFC2D_NSN_AC` (same layout as the former GFC3D one).
- **`solverData` as private data**: `NCP_PathSearch.c`, `Newton_methods.c`
  (`VariationalInequality_box_AVI.c`), `ConvexQP_ADMM.c`.
- **To check**:
  - `soclcp_nsgs.c`: the local problem update reads `options->dWork` (`rsave`) of the options
    it is given;
  - `mcp_old_FischerBurmeister.c`: allocates `dWork` at each init without freeing the former
    one (and points the local problem into it).

The fields `dWork` and `iWork` stay in the API until these are converted; then they can be
removed (Python exposes neither).

<a id="target"></a>

## Target design

The fields have four roles; two fields only repeat what the others do.

| Role | Content | Lifetime | Field |
|---|---|---|---|
| configuration | `iparam`/`dparam`, and structured parameters (Newton line search, GAMS directories and options) | set by the user, read by the solver | `iparam`, `dparam`, `solverParameters` |
| persistent state | what a solver keeps between calls (factorizations, buffers sized for a problem, IPM data) | first call to another owner, other sizes or delete | `solverState` |
| error cache | balance rho of the natural-map error and its reference norms | nested calls of the error functions | `errorData` |
| scratch | buffers of one call | the call | local arrays (no field) |
| user hook | callback of the iterations | the options | `callback` |

`errorData` stays apart from `solverState`: it belongs to the error functions, which run on the
options of several solvers (a `*_WR` wrapper and its local solver, an outer call and the nested
ones). In `solverState`, a solver taking its state would release the cache, and the cache would
release the state of the solver. It may take the `SolverState` header (size check, own free
function) without moving.

`dWork`/`iWork` mix persistent state and scratch with no owner, size or free function: that mix
gave the bugs above, and `solverState` plus local arrays cover both uses. `solverData` mixes two
things that have no place in the options:

- input of a call lent by the caller: the user rho of `GFC3D_NSN_AC`
  (`gfc3d_nonsmooth_Newton_AlartCurnier.c`), the split problem in
  `FrictionContactProblem_as_VI.c`, the `NSGSProblemData` of `nsgs_generic.h`. It belongs in the
  problem or in an explicit argument or option (e.g. a user rho vector with its size);
- private state of legacy solvers: `NCP_PathSearch.c`, `Newton_methods.c` (`newton_LSA_data`),
  `VariationalInequality_box_AVI.c`, `ConvexQP_ADMM.c`. It belongs in `solverState`.

Target `SolverOptions`: `solverId`, `iparam`, `dparam`, `filterOn`, `internalSolvers`,
`callback`, `solverParameters` (with its copy and free functions), `solverState`, `errorData`;
no `dWork`, `iWork` or `solverData`.

Steps:

1. Convert the legacy `dWork`/`iWork` users listed in the [status](#status) (MLCP, LCP,
   `GFC2D_NSN_AC`; the local solvers move their per-contact arrays to a state), and settle the
   two to check (`soclcp_nsgs.c`, `mcp_old_FischerBurmeister.c`).
2. Move the private data in `solverData` to `solverState`, and the input lent there to the
   problem or to explicit arguments (the Python binding of the user rho included).
3. Remove `dWork`, `iWork` and `solverData` from `SolverOptions`, with a deprecation note in the
   changelog: user code that sets them (the user rho through `solverData`) must move first.

Done: `solverParameters` and `callback` are owned by each options (rule 10), so
`solver_options_copy` no longer shares a pointer that both options free.
