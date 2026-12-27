// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef SolverOptions_H
#define SolverOptions_H

/*!\file SolverOptions.h
  Structure used to send options (name, parameters and so on) to a specific
  solver-driver (mainly from Kernel to Numerics).
*/
#include <stdbool.h>  // for boolean type
#include <stdio.h>    // for size_t

#include "NumericsFwd.h"  // for SolverOptions

/* Forward declaration for solver registry (avoid circular include) */
typedef int solver_id_t;

/**
    Structure used to store user callbacks inside solvers
*/
typedef struct {
  void* env; /**< general user environment */
  void (*collectStatsIteration)(
      void* env, size_t size, double* reaction, double* velocity, double error,
      void* extra_data); /**<pointer on a function
                          * Its signature is: user env, problem size, reaction,
                          * velocity, error at end of solver iteration (when
                          * this makes sense) and an extra data structure */
} Callback;

// length of iparam/dparam arrays in solver options.
#define OPTIONS_PARAM_SIZE 32

/**
  Structure used to send options (name, parameters and so on) to a specific
  solver (mainly from Kernel to Numerics).

  Creation, update and destruction:

  - solver_options_create()

  - solver_options_update_internal()

  - solver_options_delete()


  Details in users'guide.

*/
/** Header of the state that a solver keeps in SolverOptions::solverState between its calls
 *  (factorizations, work arrays, warm start). A solver puts it as the first member of its
 *  own state struct:
 *  \code
 *  typedef struct { SolverState header; double* work; ... } MySolverState;
 *  \endcode
 *  The owner (solver id) and the sizes of the problem it was built for are checked at each
 *  call (solver_state_get), and the state is released by its own free function
 *  (solver_state_free, solver_options_delete). Unlike solverData and dWork, the state is never
 *  taken for its own by another solver sharing the options (e.g. the local solver of a
 *  *_WR solver), nor reused for a problem of another size.
 */
typedef struct SolverState SolverState;
struct SolverState {
  int solver_id;                    /**< owner: id of the solver that built the state */
  int sizes[3];                     /**< sizes of the problem it was built for */
  void (*free)(SolverState* state); /**< releases the state and the struct itself */
};

struct SolverOptions {
  int solverId;     /**< id number of the solver. */
  bool isSet;       /**< true(1) if the structure is ready to be used by a numerics
                       driver. */
  size_t iSize;     /**< iSize size of vector iparam */
  int* iparam;      /**< list of solver parameters (integer type); Check solvers doc
                       for details. */
  size_t dSize;     /**< size of vector dparam */
  double* dparam;   /**< list of solver parameters (double type); Check solvers
                       doc for details. */
  bool filterOn;    /**< if true (1), check solution validity after the driver
                       call. Default = 1.    For example if filterOn = 1 for a LCP,
                       lcp_compute_error()    will be called at the end of the
                       process). */
  size_t dWorkSize; /**< size of dWork (number of doubles) */
  double* dWork;    /**< legacy work array of the solver of these options only (its own
                       init/free; never written by another solver, wrapper or error
                       function; size checked at each use). New code: local arrays or
                       solverState. See docs/devel/SOLVER_STATE.md */
  size_t iWorkSize; /**< size of iWork */
  int* iWork;       /**< legacy integer work array, same rules as dWork */
  size_t numberOfInternalSolvers;         /**< the number of internal or local
                                             'sub-solvers' used by the solver         (size of
                                             internalSolvers) .*/
  struct SolverOptions** internalSolvers; /**< list of internal solver options*/
  Callback* callback;                     /**< user-defined callback; owned (freed by
                                             solver_options_delete), the copy gets its own
                                             Callback with the same env and function */
  void* solverParameters;                 /**< additional parameters specific to the solver
                                             (GAMS and Newton methods only); owned, set with
                                             solver_options_set_parameters, released by
                                             solverParametersFree (free() if NULL) */
  void* (*solverParametersCopy)(const void* parameters); /**< deep copy of solverParameters
                                             for solver_options_copy; NULL: the copy has no
                                             parameters (the solver builds its defaults) */
  void (*solverParametersFree)(void* parameters);        /**< release of solverParameters */
  void* solverData;         /**< input of a call given by the caller (e.g. the
                               user rho of SICONOS_FRICTION_3D_NSN_AC), or the
                               private data of a legacy solver; never the state
                               of a solver (solverState). Freed by
                               solver_options_delete, not copied by
                               solver_options_copy: a caller that lends data
                               removes it after the call. See
                               docs/devel/SOLVER_STATE.md */
  void* errorData;          /**< cache of the error computation (balance rho of
                               natural_map_error.h), valid during a driver call; owned, freed by
                               solver_options_delete, not copied by solver_options_copy */
  SolverState* solverState; /**< state kept by the solver between its calls (see
                               SolverState, solver_state_get); owned, freed by
                               solver_options_delete, not copied by solver_options_copy */
};

/** iparam indices common to all solvers.

    Indices of iparam and dparam (OPTIONS_PARAM_SIZE = 32), see
   docs/devel/NUMERICS_FRAMEWORK.md
    ("Indices of iparam and dparam"): one meaning per index for everything that reads the
    options of a solver (solver, driver, error function, NSGS adapter):
    - 0, 1: this enum and SICONOS_DPARAM (iterations, tolerance, residual);
    - 2-5: per family (fc3d: internal error strategy, rescaling, rescaling of the cone, current
      contact of a local solver; plasticity: the same at 2 and 5);
    - 9-19 and 23, dparam 3, 4, 6: nonsmooth Newton solvers (SICONOS_NSN_IPARAM,
      SICONOS_NSN_DPARAM, nonsmooth_newton_options.h);
    - 10-19, dparam 10, 11: Gauss-Seidel solvers (SICONOS_NSGS_IPARAM, SICONOS_NSGS_DPARAM,
      NonSmoothGaussSeidel_options.h);
    - 24-26, 30, 31, dparam 24, 30, 31: natural map error (natural_map_error.h);
    - 27: sparse storage of the fc3d family; dparam 20-22: timings;
    - the other indices belong to the solver.
    The indices 2, 3, 5 and 19 below are those of a few solvers only (SOCLCP NSGS, PATH
    search, ...): an fc3d solver reads 2 and 3 with the meanings above. */
enum SICONOS_IPARAM {
  SICONOS_IPARAM_MAX_ITER = 0,
  SICONOS_IPARAM_ITER_DONE = 1,
  /** solvers that preallocate their work memory */
  SICONOS_IPARAM_PREALLOC = 2,
  /** SOCLCP_NSGS (the NSGS of the other families use SICONOS_NSGS_SHUFFLE, 11) */
  SICONOS_IPARAM_NSGS_SHUFFLE = 5,
  /** SOCLCP_NSGS (the NSGS of the other families use SICONOS_NSGS_ERROR_EVALUATION_TYPE,
      13) */
  SICONOS_IPARAM_ERROR_EVALUATION = 3,
  /** path search solvers */
  SICONOS_IPARAM_PATHSEARCH_STACKSIZE = 19
};

/** allowed values for iparam[SICONOS_IPARAM_ERROR_EVALUATION */
enum SICONOS_IPARAM_ERROR_EVALUATION_ENUM {
  /** Complete error computation, including v computation*/
  SICONOS_ERROR_FULL_EVALUATION = 0,
  /** Light error computation with incremental values on r verification of
     absolute error at the end */
  SICONOS_ERROR_LIGHT_EVALUATION = 1,
  /**  only light error computation, do not update v unknown) */
  SICONOS_ERROR_LIGHT_EVALUATION_NO_UPDATE = 2
};

/** Some values for dparam index */
enum SICONOS_DPARAM {
  SICONOS_DPARAM_TOL = 0,
  SICONOS_DPARAM_RESIDU = 1,
  SICONOS_DPARAM_TIME_BEFORE_LOOP = 20,  // time before while loop in fc2d_nsgs_graph_permut
  SICONOS_DPARAM_TIME_IN_LOOP = 21,      // time inside while loop in fc2d_nsgs_graph_permut
  SICONOS_DPARAM_TIME_AFTER_LOOP = 22    // time after while loop in fc2d_nsgs_graph_permut
};

#if defined(__cplusplus)
extern "C" {
#endif

/**
    screen display of solver parameters

    \param options the structure to be displayed
*/
void solver_options_print(SolverOptions* options);

/**
   Clear and free all pointer members of the structure, then
   release memory

   \param options the structure to be cleared.
*/
void solver_options_delete(SolverOptions* options);

/** The state kept in the options by a solver, if it is its own and was built for a problem
 *  of these sizes; otherwise the state found (if any) is released and NULL is returned (the
 *  solver then builds a new one and gives it with solver_state_set).
 *  \param options the options
 *  \param solver_id id of the calling solver
 *  \param n0,n1,n2 sizes of the problem (e.g. number of dofs, of contacts, dimension)
 *  \return the state (to be cast to the solver's state struct) or NULL
 */
SolverState* solver_state_get(SolverOptions* options, int solver_id, int n0, int n1, int n2);

/** Give the options a new state (the previous one, if any, is released first).
 *  \param options the options
 *  \param state the state; its header is filled here
 *  \param solver_id id of the solver that owns it
 *  \param n0,n1,n2 sizes of the problem it is built for
 *  \param free_fn releases the state and the struct itself
 */
void solver_state_set(SolverOptions* options, SolverState* state, int solver_id, int n0,
                      int n1, int n2, void (*free_fn)(SolverState* state));

/** Release the state kept in the options (if any). */
void solver_state_free(SolverOptions* options);

/** Set the solver-specific parameters of the options, which then own them; the previous
 *  ones are released (unless they are the same pointer).
 *
 *  \param options the options
 *  \param parameters the new parameters (NULL to release the current ones)
 *  \param copy_fn deep copy used by solver_options_copy (NULL: not copied)
 *  \param free_fn releases the parameters (NULL: free())
 */
void solver_options_set_parameters(SolverOptions* options, void* parameters,
                                   void* (*copy_fn)(const void* parameters),
                                   void (*free_fn)(void* parameters));

/**
   Copy an existing set of options, to create a new one. Nothing is shared: solverParameters
   is copied with solverParametersCopy (NULL in the copy without it), the callback is a new
   Callback with the same env and function, dWork and iWork are copied (contents);
   solverData, errorData and the solver state (solverState) are not copied (NULL in the
   copy).

   \param source an existing solver options structure
   \return a pointer to options set, ready to use by a driver.
*/
SolverOptions* solver_options_copy(SolverOptions* source);

/**
   Change one of the internal solver of a previously defined SolverOptions set.
   Allocate internal memories and set default values for the internal solver.
   Warning : the actual internal solver in position internal_solver_number and
   all its content will be destroyed and replaced by a new one.

   \param parent the top-level SolverOptions which contains the internal solver
   to be updated
   \param internal_solver_number number of the internal solver to
   be update (warning : this is the position in the list of internal solvers,
   not the id!)
   \param solver_id id number of the new internal solver to be
   created/updated
*/
void solver_options_update_internal(SolverOptions* parent, size_t internal_solver_number,
                                    int solver_id);

/** return the id of a solver based on its name
 *
 *  \param pName the name of the solver
 *  \return the id of the solver or 0 if it failed
 */
int solver_options_name_to_id(const char* pName);

/** return the name of a solver given its id
 *
 *  \param Id the id of the solver
 *  \return the name of the solver
 */
const char* solver_options_id_to_name(int Id);

/**
    return the internal solver options set

    \param options parent options
    \param number of the targeted solver
    \return a pointer to the internal solver options set
*/
SolverOptions* solver_options_get_internal_solver(SolverOptions* options, size_t n);

/**
   set internal solver

   \param options parent options
   \param number of the targeted solver
   \param the solver options to be used as internal solver number n
*/
void solver_options_set_internal_solver(SolverOptions* options, size_t n, SolverOptions* NSO);

/* ===========================================================================
 * Registry-based Solver Options (NEW)
 * =========================================================================== */

/**
 * Create solver options using registration system.
 *
 * This uses the solver registry to:
 * 1. Look up solver metadata (name, defaults)
 * 2. Set default parameters from registration
 * 3. Call solver-specific initialization if available
 *
 * \param solver_id The solver ID (e.g., SICONOS_FRICTION_3D_NSGS)
 * \return Pointer to created options, or NULL if solver not found
 */
SolverOptions* solver_options_create(int solver_id);

/**
 * Create solver options by name.
 *
 * Convenience function to create options using solver name instead of ID.
 *
 * \param solver_name The solver name (e.g., "FC3D_NSGS")
 * \return Pointer to created options, or NULL if name not found
 */
SolverOptions* solver_options_create_by_name(const char* solver_name);

/**
 * Create options and apply solver initialization.
 *
 * Creates options AND calls the solver's init function (if provided).
 *
 * \param solver_id The solver ID
 * \param problem Optional problem pointer (for problem-specific init)
 * \return Pointer to created and initialized options, or NULL on failure
 */
SolverOptions* solver_options_create_and_init(int solver_id, void* problem);

/**
 * Reset options to registered defaults.
 *
 * Restores all parameters to their registered default values.
 *
 * \param options The options to reset (modified in place)
 */
void solver_options_reset_to_defaults(SolverOptions* options);

#if defined(__cplusplus)
}
#endif

#endif
