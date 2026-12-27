# Numerics framework: solver registry, error codes, generic NSGS, matrix storage versions

Infrastructure shared by the problem classes of numerics: how solvers are registered and found
(`numerics/src/utils/solver_registry.{h,c}`), the error codes and check macros
(`numerics/src/utils/numerics_errors.{h,c}`), and the generic Gauss–Seidel loop
(`numerics/src/NonSmoothSolvers/nsgs_generic.h`, `nsgs_local_problem.{h,c}`). The last section
lists the refactoring proposals of November 2026 and what became of them. The section on matrix
storage versions gives the rules of the storages of a `NumericsMatrix`.

Contents:

- [Solver registry](#solver-registry)
- [Indices of iparam and dparam](#option-indices)
- [Error codes and check macros](#error-codes)
- [Generic NSGS](#generic-nsgs)
- [Matrix storage versions](#storage-versions)
- [Refactoring proposals (2026-11)](#refactoring-proposals)

<a id="solver-registry"></a>

## Solver registry

### Registration

Each solver registers itself from its own source file; no central table lists the solvers:

```c
REGISTER_SOLVER(SICONOS_FRICTION_3D_NSGS, "FC3D_NSGS", "Nonsmooth Gauss-Seidel",
                init_fn, fc3d_nsgs, free_fn, error_fn, fc3d_nsgs_set_default,
                1000, 1e-4, false);                 /* max_iter, tol, is_local_solver */
REGISTER_SOLVER_3VAR(...)                            /* solve(problem, r, u, v, ...): GFC3D */
```

The macro defines a function with `__attribute__((constructor, used))` that calls
`solver_registry_register` with a static `SolverEntry` when the library is loaded. An entry holds
the id, the name used by `solver_options_create_by_name`, a description, the `init`, `solve` (or
`solve3`), `free`, `error` and `set_default` functions, the default `max_iter` and `tol`,
`is_local_solver` (a solver usable inside NSGS for one block) and `has_3var`. At most
`SOLVER_REGISTRY_MAX` = 256 entries. 151 registrations in 124 files (2026-12-15).

**Ids must be unique.** A duplicate id only prints a line on stderr, and
`solver_options_create(id)` then silently returns the options of the other solver. Before
choosing a new id, check the free ranges with `solver_registry_lookup`.

### Lookup and options

```c
const SolverEntry* solver_registry_lookup(solver_id_t id);
const SolverEntry* solver_registry_lookup_by_name(const char* name);
const SolverEntry** solver_registry_get_all(size_t* count);
size_t solver_registry_count(void);
int  solver_registry_exists(solver_id_t id);
void solver_registry_print(void);
```

`solver_options_create(id)` and `solver_options_create_by_name(name)` (`core/SolverOptions.c`)
take the defaults of the entry (`max_iter`, `tol`, then `set_default`), so a solver's defaults
are written once, next to the solver.

What a solver keeps in its options between calls (`solverState`), and who owns `dWork`, `iWork`
and `solverData`: [SOLVER_STATE.md](SOLVER_STATE.md). The registry free function of a solver
with a state calls `solver_state_free(options)`.

<a id="option-indices"></a>

## Indices of iparam and dparam

`SolverOptions::iparam` and `dparam` (`OPTIONS_PARAM_SIZE` = 32) are read by the solver, but
also by code shared by a whole family of solvers: the drivers (rescaling of `gfc3d_driver.c`),
the error functions (natural map error, `natural_map_error.h`), the Gauss–Seidel adapters,
the internal tolerance of the inner solvers. A parameter of a solver must therefore not sit at
an index that such shared code reads with another meaning. Rule: **one meaning per index for
everything that reads the options of a solver**; a concept shared by several families has one
index, given by a shared enum, and the names of the families are aliases of it.

| index | iparam | dparam | defined in |
|---|---|---|---|
| 0, 1 | max iterations, iterations done | tolerance, residual | `SICONOS_IPARAM`, `SICONOS_DPARAM` (`SolverOptions.h`) |
| 2–5 | family: internal error strategy (2), rescaling (3), rescaling of the cone (4), current block of a local solver (5) | solver | `SICONOS_FRICTION_3D_IPARAM`, `PLASTICITY_IPARAM` |
| 9–19, 23 | nonsmooth Newton (NSN) | 3, 4, 6: NSN | `SICONOS_NSN_IPARAM`, `SICONOS_NSN_DPARAM` (`nonsmooth_newton_options.h`) |
| 10–19 | Gauss–Seidel (NSGS) | 10, 11: NSGS | `SICONOS_NSGS_IPARAM`, `SICONOS_NSGS_DPARAM` (`NonSmoothGaussSeidel_options.h`) |
| 24–26, 30, 31 | error: norm, scope, reduction, rho, local residual | 24: alpha, 30: safeguard, 31: local s_min | `NATURAL_MAP_ERROR_OPTIONS` (`natural_map_error.h`) |
| 27 | sparse storage (fc3d family) | free | `SICONOS_FRICTION_3D_IPARAM_SPARSE_STORAGE` |
| 20–22 | solver | timings (`SICONOS_DPARAM_TIME_*`) | |
| other | solver | solver | the options header of the solver |

The NSN and NSGS ranges overlap because a solver is either one or the other; the options of
the local solver of an NSGS (`internalSolvers`) are a separate object, so an NSGS and its NSN
local solver may use the same indices. The indices a solver reads that are not in a shared
range are its own (IPM, ADMM, APGD, PROXIMAL, fc3d warm start and regularization, plasticity
continuation and globalization...).

Shared NSN indices (`SICONOS_NSN_*`): rho strategy 9, formulation 10, line search 11 and its
largest number of steps 12, sparse linear solver 13, hybrid strategy 14–16, memory flag 17,
MPI 18, Newton factorization 19, Levenberg–Marquardt fallback 23; dparam rho 3, regularization
4, LM coefficient 6. Only the indices are shared: the values keep the enums of each family. The
global `GFC3D_NSN_AC` and `GFC2D_NSN_AC`, which have no hybrid strategy, read index 14 as their
error evaluation frequency (the NSGS index).

Shared NSGS indices (`SICONOS_NSGS_*`): relaxation 10, shuffle 11, seed 12, error evaluation
13, its frequency 14, freezing 15, filter of the local solution 16, printing 17, trivial
solution of the local solver 18; dparam relaxation value 10, internal error ratio 11.

**Renumbering of 2026-12-27** (`fix/solver_options_indices`). The names did not change, so
code that uses them is unaffected; code that sets raw numbers must be updated.

| parameter | before | now |
|---|---|---|
| `NATURAL_MAP_ERROR_DPARAM_ALPHA` (and the `*_SCALING_ALPHA` aliases) | d5 (also the ADMM tau of the residual balancing and the nu of `FC3D_PROXIMAL`, whose error is computed with their options) | d24 |
| `PLASTICITY_SCALING_RHO` | 27, `ONE` = 0, `ELEMENT` = 1 | 30 (`NATURAL_MAP_ERROR_IPARAM_RHO`), `ELEMENT` = 0, `ONE` = 1, `GLOBAL` = 2 |
| plasticity NSGS: relaxation, shuffle, seed, error evaluation, frequency, freezing, filter; dparam relaxation value, internal error ratio | 4, 5, 6, 7, 8, 19, 14; d8, d2 | 10, 11, 12, 13, 14, 15, 16; d10, d11 |
| mixed NSGS: error evaluation, frequency, shuffle; dparam relaxation | 2, 3, 4; d2 | 13, 14, 11; d10 |
| `FC2D_NSGS` shuffle | 5 (`SICONOS_IPARAM_NSGS_SHUFFLE`) | 11 (`SICONOS_FRICTION_3D_NSGS_SHUFFLE`, as fc3d) |
| plasticity and mixed NSN: Newton factorization, LM fallback; dparam LM coefficient | 23, 28; d28 | 19, 23; d6 |
| gfc2d NSN: formulation, LM fallback | 23, 28 | 10, 23 |

Fixed at the same time: `fc3d_nsgs_velocity` stored its iterations in `iparam[7]` (never in
`ITER_DONE`) and wrote `dparam[2]` into its tolerance during the loop (the function is not
registered: `SICONOS_FRICTION_3D_NSGSV` is refused by `solver_options_create`, so only direct
calls reached it); the fc3d NSN
set_defaults wrote dead values at `iparam[1]`, `[3]` (`nzmax` = 100000, the rescaling index),
`[5]` and their error evaluation frequency at index 14, their hybrid strategy (overwritten
afterwards); `FC3D_HP` and `FC3D_SOCLCP` got their own names
(`SICONOS_FRICTION_3D_HP_*`, `SICONOS_FRICTION_3D_SOCLCP_DPARAM_ERROR_GAP`) instead of those of
PROXIMAL and NSN and a bare `dparam[2]`. Removed: the plasticity rescaling indices and values
(never implemented) and `PLASTICITY_NUMBER_OF_CONES`.

Check: every `iparam[...]`/`dparam[...]` access of the sources resolved to its index (enum
values, `#define` aliases, multi-line ones included), then grouped per file; an index reached
under two names that are not aliases is listed and checked by hand (the remaining pairs are an
NSGS and the options of its local solver).

### Drivers

The drivers of FC2D, FC3D, rolling FC2D/FC3D, cohesive FC3D and PLASTICITY_2D dispatch through the
registry: `solver_registry_lookup(options->solverId)`, checks (`NUMERICS_ERR_INVALID_SOLVER` when
the id is unknown or has no `solve`), then `solver->solve(...)`. `fc3d_driver.c` also provides
`fc3d_solver_options_create` (rejects local solvers) and `fc3d_list_available_solvers`. The
other drivers (GFC3D, LCP, MLCP, …) still use a `switch` on the id. `core/generic_driver_template.h`
(`GENERIC_DRIVER_IMPLEMENTATION(prefix, ProblemType, z, w)`) would generate such a driver with
its `*_solver_options_create` and `*_list_available_solvers`; no driver uses it yet.

<a id="error-codes"></a>

## Error codes and check macros

`numerics_errors.h` defines `NumericsError`; `numerics_error_string(err)` gives its message
(also exposed to Python, `numerics_errors_pybind11.h`):

| range | codes |
|---|---|
| 0 | `NUMERICS_OK` |
| −1 … −7, general | `NULL_POINTER`, `INVALID_ARGUMENT`, `INVALID_OPTION`, `INVALID_SOLVER`, `NOT_IMPLEMENTED`, `MEMORY`, `FILE_IO` |
| −20 … −25, solver | `MAX_ITER`, `DIVERGENCE`, `STAGNATION`, `LINEAR_SOLVER`, `LOCAL_SOLVER`, `PROJECTION` |
| −40 … −43, problem | `INFEASIBLE`, `UNBOUNDED`, `ILL_CONDITIONED`, `SINGULAR_MATRIX` |
| −99 | `UNKNOWN` |

(all `NUMERICS_ERR_*`). Solvers still return `info` = 0 (solved) / 1 (not solved) to their
callers; the negative codes are returned by drivers and checks on the arguments.

Macros, each logging `[ERROR] file:line (function) - type: message` through `numerics_log_error`
before returning the code (`numerics_log_warning`, `numerics_log_info` for the other levels):

- `CHECK_NULL(ptr)`, `CHECK_ZERO(v)`, `CHECK_COND(cond, err, msg)`, `CHECK_ARG(cond, msg)`
  (`INVALID_ARGUMENT`), `CHECK_OPTIONS(opts)`, `CHECK_DIMENSION(dim, expected)`,
  `CHECK_MATRIX(M)`, `CHECK_ALLOC(ptr)`, `CHECK_MAX_ITER(iter, max_iter)`,
  `CHECK_CONVERGENCE(error, tol, iter)` (warning only);
- the `NUMERICS_CHECK*` variants (`NUMERICS_CHECK(cond, err, fmt, ...)`, `_NULL`, `_SOLVER`,
  `_IPARAM`, `_DPARAM`, `_CONVERGENCE`, `_ITER`) with a formatted message.

Used in the registry-based drivers, the problem constructors and checks (FC2D/FC3D/GFC3D
problems, AVI, cohesive, mixed problems, plasticity). Older code calls `numerics_error`
(`tools/numerics_verbose.c`: prints, returns `NUMERICS_ERR_INVALID_ARGUMENT`) or the fatal path
of `core/sn_error_handling.c` (longjmp to the caller's handler, abort without one). New code:
return a code with the macros.

<a id="generic-nsgs"></a>

## Generic NSGS

### Loop

`nsgs_generic.h` (header only) runs the Gauss–Seidel loop over blocks for any problem that
provides callbacks in an `NSGSLocalToolkit`; `NSGSProblemData` holds the common data (number of
blocks, block size, q, M). Terms: *block* (a contact, an element), `var_z` the primal unknown
(reaction, stress), `var_x` the dual one (velocity, strain rate). Callbacks:

| callback | role |
|---|---|
| `update_local_problem` | build the local problem of a block from the current `var_z` |
| `solve_local` | solve it (local solver from the internal `SolverOptions`) |
| `copy_local`, `incremental_error` | warm start of the local unknown, squared change of a block |
| `accept_local` | write the local solution back (or filter it) |
| `compute_error` | full error of the problem |
| `alloc_freezing`, `alloc_shuffled` | optional; NULL uses the defaults |

The loop provides relaxation, shuffling (once or every sweep), freezing of converged blocks, a
cheap incremental error per sweep, scheduled full-error checks with loose local solves and
adaptation of the tolerance (`nsgs_check_convergence_with_full_error`,
`nsgs_early_tolerance_adapt`), and `NM_SPARSE` diagonal blocks extracted once
(`nsgs_generic_extract_diagonal_blocks`). `nsgs_generic_driver.h` wraps it for problems that
only give five functions (`NSGSProblemCallbacks`, `nsgs_driver`).

Users: `fc3d_nsgs_generic` (`fc3d_nsgs_generic_adapter.c`, not the default `FC3D_NSGS`; used by
the comparison tests `test_nsgs_debug*`, `test_simple_compare`) and `PLASTICITY_2D_NSGS_GENERIC`
(`plasticity_2d_nsgs_generic_adapter.c`). `fc3d_nsgs`, the rolling and cohesive NSGS keep their
own loops (the cohesive one uses the small helpers `nsgs_relaxation`, `nsgs_light_error_squared`) (`fc3d_nsgs.c`; GFC3D_NSGS reuses it through hooks, see
[GLOBAL_FRICTION_CONTACT.md](GLOBAL_FRICTION_CONTACT.md#nsgs-velocity)).

### One sweep, and the first design

`nsgs_solve` makes one pass per sweep, as `fc3d_nsgs`: for each non-frozen block, copy, solve,
relax, compute the block's squared change and squared norm, decide freezing at once (from the
10th sweep, against the norm of the previous sweep), accept, accumulate; error =
sqrt(Σ changes) / ‖var_z‖. Small vectors (block size ≤ 5) are copied by loops, not BLAS.

The first design, kept as `nsgs_solve_4stage` for comparison, did four passes (solve all
blocks; error from a difference vector; freezing; statistics). It did not reproduce
`fc3d_nsgs`: freezing took effect one sweep later and used the current norm, so iterates and
iteration counts differed; it also allocated `var_z_old` and the difference vector and called
BLAS on 3-vectors. The single-pass version fixed both; at the time it passed 124/125 of
`TEST_NSGS_COLLECTION_1` (as `fc3d_nsgs`) and 16/22 of collection 3 (13 before).
`test_nsgs_compare`, `test_nsgs_detailed_compare`, `test_nsgs_performance` and
`test_nsgs_profile` (with `nsgs_generic_instrumented.h`) compare it with `fc3d_nsgs`; they are
commented out in `numerics_tests.cmake` (large data, run by hand).

### Local problems

`nsgs_local_problem.{h,c}` is a uniform handle on one block's local problem:
`nsgs_local_problem_create(problem, block, ops)`, `_update(local, global_sol)`,
`_set_solver(local, name)` (looked up with `solver_registry_lookup_by_name`; any entry with
`is_local_solver`), `_solve`, `_free`, with operation tables `nsgs_fc3d_local_ops`,
`nsgs_fc2d_local_ops`, `nsgs_rfc3d_local_ops`, `nsgs_plasticity_2d_local_ops`
(`NSGSLocalProblemType`: FC3D, FC2D, RFC3D, RFC2D, PLASTICITY_2D, MC3D). No solver uses it yet:
the NSGS loops build their local problems themselves (for `NM_SPARSE` M, once, see CLAUDE.md /
`fc3d_local_problem_tools.c`).

### Possible extensions

Adapters for FC2D and rolling FC3D; an OpenMP sweep over independent blocks; selection of the
local solver from the problem; `fc3d_nsgs` itself on `nsgs_solve` once the overhead of the
callbacks is measured on the FCLIB collections.

<a id="storage-versions"></a>

## Matrix storage versions

A `NumericsMatrix` may hold several storages of the same matrix: dense (`M->dense`), sparse
block (`M->sparse_block`) and, in `M->sparse`, a triplet, a half triplet (one triangle of a
symmetric matrix), a CSC and a CSR, plus caches (the CSC transpose `trans_csc`, the diagonal
positions `diag_indx`). Each storage has a version (`linalg/NumericsMatrix.c`,
`NumericsSparseMatrix.c`):

- the storage of highest version holds the values: `M->storageType` and `M->sparse->origin`
  name it (`NM_version_sync`). `NM_triplet`, `NM_csc`, `NM_csr`, `NM_half_triplet` rebuild a
  storage that is missing or older, and give it the version it was built from;
- **every in-place write increments the version of the storage written**
  (`NSM_inc_version(M->sparse, NSM_CSC)` after writing `NM_csc(M)->x`, `NM_inc_version` for
  dense and SBM): the other storages are then rebuilt when read. `NM_entry`, `NM_zentry`,
  `NM_add_to_diag3/5`, `NM_insert`, `NM_gemm`, `NM_clear_cone_matrix_H`,
  `NM_inverse_diagonal_block_matrix_in_place` do it;
- a tie (a storage derived from another one has its version) keeps the current origin; a half
  triplet becomes the origin only when it is the only storage of that version
  (`NSM_latest_id`). Before 2026-12-24 the order TRIPLET > HALF_TRIPLET > CSC > CSR decided
  ties: deriving a half triplet (MUMPS LDLᵀ) from a CSC matrix made it the origin, and
  `NM_triplet`, `NM_get_value`, `NM_to_dense` then saw one triangle;
- caches: `trans_csc` records the CSC version it was computed from (`NM_csc_trans` recomputes
  it after an in-place write of the CSC); `diag_indx` (positions in the CSC values) is freed
  with the CSC or the CSR;
- duplicates: a triplet may hold several entries at the same position (`NM_entry` appends).
  `NM_csc` and `NM_csr` keep the last one written, with a warning
  (`CSparseMatrix_remove_duplicates_keep_last`), and `NM_get_value` reads it: an entry is
  set, never added. Before 2026-12-25 the compressed forms kept all of them (CSparse LU and
  Cholesky used one, LDL their sum, `NM_get_value` the first: silently wrong solves). Over
  the ctest suite no solver compresses a triplet with duplicates;
- writing entries into a compressed matrix: `NM_entry`/`NM_entries`/`NM_zentry` convert a
  CSC matrix to a triplet and compress it again (O(nnz) per call), with a warning; a CSR
  matrix is refused. Build the matrix as a triplet, or write its values in place
  (`NM_csc(M)->x`, then `NSM_inc_version(M->sparse, NSM_CSC)`). In the ctest suite only the
  unit tests do it;
- factorizations are stamped with the version of the matrix whose values they factorize
  (`NumericsMatrixInternalData::factors_version`, since 2026-12-25), see below.

### Factorizations

The factors of `A` (LU, Cholesky, LDLᵀ) are held by `A->destructible`: `A` itself (dense
factors in place of the values, sparse factors in the linear solver data of `A->sparse`), or
the copy made by `NM_preserve(A)`. With each factorization the version of `A` is recorded
(`factors_version`, the maximum of the storage versions):

- `NM_LU_factorized(A)`, `NM_Cholesky_factorized(A)`, `NM_LDLT_factorized(A)` are true only
  while `A` keeps that version (and, for a preserved copy, the copy is of that version);
- before a factorization (`NM_drop_stale_factors`), factors of a former version are freed and
  a preserved copy of former values is taken again. `NM_LU_refactorize` and
  `NM_LDLT_refactorize` keep the symbolic analysis of `A` itself (the new values are read
  from the storage), but a stale preserved copy is copied again and factorized; on success
  they record the new version (the LDLᵀ refactorization did not set the flag: the next solve
  factorized again);
- `NM_gesv_expert` / `NM_posv_expert` with `NM_KEEP_FACTORS` keep the dense factors in `A`
  itself and check its stamp the same way;
- the factorizations do not change the version of `A` (asserted in debug builds): an
  unchanged matrix is not factorized again. Over the whole ctest suite the number of
  backend factorizations (LAPACK, CSparse, KLU, LDL, CHOLMOD) is the same as before;
- a non-preserved dense matrix holds its factors in place of its values: writing new values
  means writing all of them (`NM_entries` of every entry, `NM_to_dense` into it…), not one
  entry over the factors.

Writes that bypass the API (into `NM_csc(A)->x` without `NSM_inc_version`, Python views of the
arrays) are not seen: they still need `NM_set_*_factorized(A, false)` (or the version
increment). Before 2026-12-25 every writer had to reset the flags and unpreserve, and a
missed reset solved with the factors of the former values (three fixes in December 2026);
`NM_gemm`, `NM_to_dense` and the Python `reset_wrapped_matrix` still drop the factors
explicitly, which is now redundant but harmless. `isInversed` (in-place inverse) is not
versioned: it describes the values themselves.

Python: `set_matrix_*_new` shares the numpy/scipy buffers: the problem wrappers drop the
derived storages and the factors of M and H at each solve (`reset_wrapped_matrix`), because an
in-place change of the array is not versioned.

<a id="refactoring-proposals"></a>

## Refactoring proposals (2026-11)

| proposal | status (2026-12-15) |
|---|---|
| 1. Solver registry instead of `switch` statements in drivers | done for FC2D, FC3D, rolling, cohesive, PLASTICITY_2D drivers and for `solver_options_create`; GFC3D, LCP, MLCP, … still `switch` |
| 2. Unified local-problem interface | `nsgs_local_problem.{h,c}` written, not used |
| 3. Error codes and check macros | done (`numerics_errors.h`), adopted in drivers and constructors |
| 4. Scope-based cleanup (`__attribute__((cleanup))`: `AUTO_FREE`, `AUTO_SOLVER_OPTIONS`) | not done; would need MSVC care. The ownership rules of `*_new`/`*_free` (CLAUDE.md §8) come first |
| 5. Generic NSGS (strategy pattern) | `nsgs_generic.h`, see [Generic NSGS](#generic-nsgs) |
| 6. Interned solver names | dropped: names are only compared when options are created by name |
| 7. Simpler vector operations | done differently: `NV_copy`, `NV_axpy`, `NV_axpby`, `NV_scal`, `NV_dot`, `NV_nrm2`, `NV_iamax` in `NumericsVector.h` (int sizes, BLAS level 1) |
| 8. Test framework without boilerplate | not done; the test collections (`*_test_collection.c.in`) cover the repeated cases |
