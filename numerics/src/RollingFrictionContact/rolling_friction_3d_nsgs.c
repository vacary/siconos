// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for pow, fabs, sqrt, isinf
#include <stdlib.h>  // for calloc, malloc, srand
#include <string.h>  // for NULL, memcpy

#include "FrictionContact_options.h"  // for SICONOS_FRICTION_3D_IP...
#include "NumericsArrays.h"           // for int_shuffle
#include "NumericsFwd.h"              // for SolverOptions, Rolling...
#include "NumericsMatrix.h"
#include "NumericsVector.h"  // for NV_alloc, NV_memcpy...
#include "RollingFrictionContact_options.h"
#include "SiconosBlas.h"    // for cblas_dnrm2
#include "SolverOptions.h"  // for SolverOptions, SICONOS...
#include "SparseBlockMatrix.h"
#include "fc3d_nsgs_acceleration.h"  // for NSGS_Acceleration
#include "naming_conventions.h"
#include "natural_map_error.h"  // for natural_map_error_request_local_residual
#include "nsgs_utils.h"
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "projection_rolling_cone.h"                  // for rolling_cone_projection
#include "rolling_fc_Solvers.h"                       // for RollingComputeErrorPtr
#include "rolling_friction_3d_compute_error.h"        // for rolling_friction_3d_compute_e...
#include "rolling_friction_3d_local_problem_tools.h"  // for rolling_friction_3d_local_pro...
#include "rolling_friction_3d_onecone_nonsmooth_Newton_solvers.h"  // for rolling_friction_3d_projectio...
#include "rolling_friction_3d_projection.h"  // for rolling_friction_3d_projectio...
#include "siconos_debug.h"                   // for DEBUG_PRINTF, DEBUG_BEGIN
#include "solver_registry.h"
#include "tolerance_manager.h"  // for ToleranceManager

// #define FCLIB_OUTPUT

#ifdef FCLIB_OUTPUT
static int fccounter = -1;
#include "fclib_interface.h"
#endif

#pragma GCC diagnostic ignored "-Wmissing-prototypes"

int rolling_friction_3d_nsgs_initialize_local_solver(
    RollingSolverPtr* solve, RollingUpdatePtr* update, RollingFreeSolverNSGSPtr* freeSolver,
    RollingComputeErrorPtr* computeError, RollingFrictionContactProblem* problem,
    RollingFrictionContactProblem* localproblem, SolverOptions* options) {
  SolverOptions* local_opts = options->internalSolvers[0];
  /** Connect to local solver */

  switch (local_opts->solverId) {
    case SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration: {
      *solve = &rolling_friction_3d_projectionOnConeWithLocalIteration_solve;
      *update = &rolling_friction_3d_projection_update;
      *freeSolver =
          (RollingFreeSolverNSGSPtr)&rolling_friction_3d_projectionOnConeWithLocalIteration_free;
      *computeError = &rolling_friction_3d_compute_error;
      rolling_friction_3d_projectionOnConeWithLocalIteration_initialize(problem, localproblem,
                                                                        local_opts);
      break;
    }
    case SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnCone: {
      *solve = &rolling_friction_3d_projectionOnCone_solve;
      *update = &rolling_friction_3d_projection_update;
      *freeSolver = (RollingFreeSolverNSGSPtr)&rolling_friction_3d_projection_free;
      *computeError = &rolling_friction_3d_compute_error;
      rolling_friction_3d_projection_initialize(problem, localproblem);
      break;
    }
    case SICONOS_ROLLING_FRICTION_3D_ONECONTACT_NSN: {
      *solve = &rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve;
      *update = &rolling_friction_3d_onecone_nonsmooth_Newton_update;
      *freeSolver =
          (RollingFreeSolverNSGSPtr)&rolling_friction_3d_onecone_nonsmooth_Newton_solvers_free;
      *computeError = &rolling_friction_3d_compute_error;
      rolling_friction_3d_onecone_nonsmooth_Newton_solvers_initialize(
          problem, localproblem, options->internalSolvers[0]);
      break;
    }
    default: {
      return numerics_error(
          "rolling_friction_3d_nsgs_initialize_local_solver",
          "Numerics, rolling_friction_3d_nsgs failed. Unknown internal solver : %s.\n",
          solver_options_id_to_name(local_opts->solverId));
    }
  }
  return 0;
}

static int* alloc_shuffled_contacts(RollingFrictionContactProblem* problem,
                                    SolverOptions* options) {
  int* scontacts = NULL;
  int nc = problem->numberOfContacts;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
      options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP) {
    if (options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] > 0) {
      srand((unsigned int)options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED]);
    } else
      srand(1);
    scontacts = (int*)malloc((size_t)nc * sizeof(int));
    for (int i = 0; i < nc; ++i) {
      scontacts[i] = i;
    }
    int_shuffle(scontacts, nc);
  }
  return scontacts;
}

static int* alloc_freezing_contacts(RollingFrictionContactProblem* problem,
                                    SolverOptions* options) {
  int* fcontacts = NULL;
  int nc = problem->numberOfContacts;
  if (options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0)
    fcontacts = (int*)calloc((size_t)nc, sizeof(int));
  return fcontacts;
}

static int solve_local_reaction(RollingUpdatePtr update_localproblem,
                                RollingSolverPtr local_solver, int contact,
                                RollingFrictionContactProblem* problem,
                                RollingFrictionContactProblem* localproblem, double* reaction,
                                SolverOptions* local_opts, double r_local[6]) {
  (*update_localproblem)(contact, problem, localproblem, reaction, local_opts);

  local_opts->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] = contact;

  const int dim = problem->dimension;
  NV_copy(dim, &reaction[contact * dim], r_local);

  return (*local_solver)(localproblem, r_local, local_opts);
}

static void accept_local_reaction_filtered(RollingFrictionContactProblem* localproblem,
                                           SolverOptions* local_opts, int contact, int iter,
                                           double* reaction, double r_local[6]) {
  if (isnan(SOLVER_RESIDUAL(local_opts)) || isinf(SOLVER_RESIDUAL(local_opts)) ||
      SOLVER_RESIDUAL(local_opts) > 1.0) {
    DEBUG_EXPR(rollingFrictionContact_display(localproblem));
    DEBUG_PRINTF(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e\n",
        contact, iter, SOLVER_RESIDUAL(local_opts));

    numerics_printf(
        "Discard local reaction for contact %i at iteration %i "
        "with local_error = %e",
        contact, iter, SOLVER_RESIDUAL(local_opts));
  } else
    NV_memcpy(&reaction[contact * localproblem->dimension], r_local, localproblem->dimension);
}

static void accept_local_reaction_unconditionally(int contact, int dim, double* reaction,
                                                  double r_local[6]) {
  NV_memcpy(&reaction[contact * dim], r_local, dim);
}

static double calculate_light_error(double light_error_sum, int nc, int dim, double* reaction,
                                    double* norm_r) {
  DEBUG_BEGIN("calculate_light_error(...)\n");
  double error = sqrt(light_error_sum);
  *norm_r = NV_nrm2(nc * dim, reaction);
  if (fabs(*norm_r) > DBL_EPSILON) error /= (*norm_r);
  DEBUG_PRINTF("error = %f\n", error);
  DEBUG_END("calculate_light_error(...)\n");
  return error;
}

static double calculate_full_error_adaptive_interval(RollingFrictionContactProblem* problem,
                                                     RollingComputeErrorPtr computeError,
                                                     SolverOptions* options, int iter,
                                                     double* reaction, double* velocity,
                                                     double tolerance, double norm_q) {
  double error = 1e+24;
  if (options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] > 0) {
    if (iter % options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] == 0) {
      (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &error);
      if (error > tolerance && options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                                   SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE)
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] *= 2;
    }
    numerics_printf(
        "--------------- RFC3D - NSGS - Iteration %i "
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = %i, "
        "options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] = % i",
        iter, options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY],
        options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION]);
  } else
    (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &error);

  return error;
}

static double calculate_full_error_final(RollingFrictionContactProblem* problem,
                                         SolverOptions* options,
                                         RollingComputeErrorPtr computeError, double* reaction,
                                         double* velocity, double tolerance, double norm_q) {
  double absolute_error;
  (*computeError)(problem, reaction, velocity, tolerance, options, norm_q, &absolute_error);

  if (verbose > 0) {
    if (absolute_error > SOLVER_TOL(options)) {
      numerics_printf(
          "------- RFC3D - NSGS - Warning absolute "
          "Residual = %14.7e is larger than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    } else {
      numerics_printf(
          "------- RFC3D - NSGS - absolute "
          "Residual = %14.7e is smaller than required precision = %14.7e",
          absolute_error, SOLVER_TOL(options));
    }
  }
  return absolute_error;
}

/* Convergence test on the incremental error (below the working tolerance), then on the full
 * error, with the adaptation of the working tolerance or of the local tolerance by the
 * ToleranceManager (utils/tolerance_manager.h), as fc3d_nsgs.
 * \return 0 if converged, 1 otherwise */
static int check_convergence_with_adaptation(RollingFrictionContactProblem* problem,
                                             SolverOptions* options,
                                             RollingComputeErrorPtr computeError,
                                             double* reaction, double* velocity,
                                             ToleranceManager* tm, double norm_q,
                                             double incr_error, double* full_error) {
  if (incr_error >= tm->working_tolerance) return 1;

  *full_error = calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                           SOLVER_TOL(options), norm_q);
  SolverOptions* local_opts =
      (options->numberOfInternalSolvers > 0) ? options->internalSolvers[0] : NULL;
  int not_converged =
      tolerance_manager_check_convergence(tm, local_opts, *full_error, incr_error, verbose);
  if (not_converged == 0)
    numerics_printf(
        "------- RFC3D - NSGS - The incremental precision is sufficient to reach accuracy "
        "to %e",
        tm->working_tolerance);
  return not_converged;
}

static void stats_iteration_callback(RollingFrictionContactProblem* problem,
                                     SolverOptions* options, double* reaction,
                                     double* velocity, double error) {
  if (options->callback) {
    options->callback->collectStatsIteration(
        options->callback->env, (size_t)problem->numberOfContacts * (size_t)problem->dimension,
        reaction, velocity, error, NULL);
  }
}

/* What the acceleration of the sweeps needs (fc3d_nsgs_acceleration.h, generic since
   2026-12-28): the full error of the solver and the projection onto the rolling cone */
typedef struct {
  RollingFrictionContactProblem* problem;
  RollingComputeErrorPtr computeError;
  double norm_q;
} rfc3d_acceleration_data;

static void rfc3d_acceleration_error(void* data, double* reaction, double* velocity,
                                     double tolerance, SolverOptions* options, double* error) {
  rfc3d_acceleration_data* d = (rfc3d_acceleration_data*)data;
  (*d->computeError)(d->problem, reaction, velocity, tolerance, options, d->norm_q, error);
}

static void rfc3d_acceleration_project(void* data, int contact, double* r) {
  RollingFrictionContactProblem* problem = ((rfc3d_acceleration_data*)data)->problem;
  if (problem->dimension == 6)
    rolling_spinning_cone_projection(r, problem->mu[contact], problem->mu_r[contact],
                                     problem->mu_s[contact]);
  else
    rolling_cone_projection(r, problem->mu[contact], problem->mu_r[contact]);
}

void rolling_friction_3d_nsgs(RollingFrictionContactProblem* problem, double* reaction,
                              double* velocity, int* info, SolverOptions* options) {
  int* iparam = options->iparam;
  double* dparam = options->dparam;

  /* Number of contacts */
  int nc = problem->numberOfContacts;
  /* 5 (rolling friction) or 6 (rolling and spinning friction) */
  const int dim = problem->dimension;

  /* Maximum number of iterations */
  int itermax = SOLVER_MAX_ITER(options);

  double norm_q = NV_nrm2(nc * dim, problem->q);
  double omega = dparam[SICONOS_FRICTION_3D_NSGS_RELAXATION_VALUE];

  double norm_r[] = {1e24};

  if (options->numberOfInternalSolvers < 1) {
    *info = numerics_error("rolling_friction_3d_nsgs",
                           "The NSGS method needs options for the internal solvers, "
                           "options[0].numberOfInternalSolvers should be >= 1");
    return;
  }
  SolverOptions* local_opts = options->internalSolvers[0];

  /*****  Check solver options *****/
  if (!(iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] == SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE ||
        iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] == SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
        iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
            SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP)) {
    *info = numerics_error("rolling_friction_3d_nsgs",
                           "iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] must be equal to "
                           "SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE (0), "
                           "SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE (1) or "
                           "SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP (2)");
    return;
  }

  if (!(iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL ||
        iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL ||
        iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT ||
        iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
            SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE)) {
    *info =
        numerics_error("rolling_friction_3d_nsgs",
                       "iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] must be equal to "
                       "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL (0), "
                       "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL (1), "
                       "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT (2) or "
                       "SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_ADAPTIVE (3)");
    return;
  }

  /* working tolerance (adapted when the incremental error is met but not the full one) and
     local tolerance restored at the end (utils/tolerance_manager.h) */
  ToleranceManager tol_manager;
  tolerance_manager_init(&tol_manager, SOLVER_TOL(options), local_opts);

  RollingSolverPtr local_solver = NULL;
  RollingUpdatePtr update_localproblem = NULL;
  RollingFreeSolverNSGSPtr freeSolver = NULL;
  RollingComputeErrorPtr computeError = NULL;

  double r_local[6];

  /*****  NSGS Iterations *****/
  int iter = 0; /* Current iteration number */
  /* incremental error: 1 at the first sweep, as before 2026-12-28 (it drives the ADAPTIVE
     local tolerance), full error: INFINITY until computed */
  double incr_error = 1.;
  double full_error = INFINITY;
  int hasNotConverged = 1;
  int contact; /* Number of the current row of blocks in M */

  SparseBlockStructuredMatrix* matrix1 = problem->M->sparse_block;
  if (problem->M->storageType == NM_SPARSE) {
    if (problem->M->sparse_block) {
      printf("Warning matrix 1 different from NULL");
    }
    problem->M->sparse_block = NM_extract_diagonal_blocks(problem->M, problem->dimension);
  }

  /*****  Initialize various solver options *****/
  RollingFrictionContactProblem* localproblem =
      rolling_friction_3d_local_problem_allocate(problem);

  rolling_friction_3d_nsgs_initialize_local_solver(
      &local_solver, &update_localproblem, (RollingFreeSolverNSGSPtr*)&freeSolver,
      &computeError, problem, localproblem, options);

  /* the shuffled order was never allocated before 2026-12-28 (SHUFFLE_TRUE dereferenced NULL)
   */
  int* scontacts = alloc_shuffled_contacts(problem, options);
  int* freeze_contacts = alloc_freezing_contacts(problem, options);

  /* acceleration of the sweeps (Nesterov / Anderson, as FC3D_NSGS,
     docs/devel/FRICTION_CONTACT.md#nsgs-acc): the full error after each sweep replaces the
     error evaluation chosen below; no freezing (a frozen contact would never be projected
     back onto its cone) */
  rfc3d_acceleration_data acceleration_data = {problem, computeError, norm_q};
  const NSGS_AccelerationOps acceleration_ops = {
      rfc3d_acceleration_error, rfc3d_acceleration_project, &acceleration_data};
  NSGS_Acceleration acceleration;
  const int with_acceleration =
      nsgs_acceleration_init(&acceleration, nc, dim, "RFC3D", options, reaction);

  /* short cuts on the options */
  const int with_freezing_contact =
      iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0 && !with_acceleration;
  if (with_acceleration && iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] > 0)
    numerics_printf_verbose(1,
                            "---- RFC3D - NSGS - freezing of contacts ignored with the "
                            "acceleration of the sweeps");
  const int with_shuffle =
      iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] == SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE ||
      iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
          SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP;
  const int with_shuffle_each_loop = iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] ==
                                     SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP;
  const int with_relaxation =
      iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] == SICONOS_FRICTION_3D_NSGS_RELAXATION_TRUE;
  const int with_filter_local_solution =
      iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] ==
      SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_TRUE;
  const int with_error_evaluation_light =
      iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT;
  const int with_error_evaluation_light_with_full_final =
      iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL;
  const int with_error_evaluation_full = iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] ==
                                         SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_FULL;

  /* the local solvers compute their residual only if the filter reads it */
  natural_map_error_request_local_residual(local_opts, with_filter_local_solution);

  /* loose local solves (local tolerance driven by NSGS): scheduled full-error checks, and the
     s_min of the local errors from the global evaluations (nsgs_utils.h, natural_map_error.h,
     docs/devel/NATURAL_MAP_ERROR.md section 7) */
  const int with_full_check_schedule =
      iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] !=
      SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE;
  NSGSFullCheckSchedule full_check = nsgs_full_check_schedule_init();
  const double local_smin_original = natural_map_error_local_smin(local_opts);
  natural_map_error_cache_begin(options);
  double local_tolerance_cap = DBL_MAX;

  double* light_error_2 = NV_calloc(nc);

  /* One loop for all the options (the special loop of the most common options is gone, as in
     fc3d_nsgs: it did the same operations). */
  while ((iter < itermax) && (hasNotConverged > 0)) {
    ++iter;
    double light_error_sum = 0.0;

    rolling_friction_3d_set_internalsolver_tolerance(problem, options, local_opts, incr_error);
    if (with_full_check_schedule) nsgs_local_tolerance_cap(&local_tolerance_cap, local_opts);
    natural_map_error_pass_local_smin(options, local_opts);

    /* freezing: a contact whose increment is below tol^2 / (1000 nc^2) times its squared
       reaction, or whose squared reaction is below |r|^2 / (1000 nc^2), is skipped for
       iparam[FREEZING_CONTACT] sweeps (5238f2619; in double: the int product nc * nc * 1000
       overflows from 1466 contacts, 5fedb3f0d) */
    const double criteria_scale = 1000.0 * (double)nc * (double)nc;
    const double tmp_criteria1 =
        tol_manager.working_tolerance * tol_manager.working_tolerance / criteria_scale;
    const double tmp_criteria2 = *norm_r * *norm_r / criteria_scale;
    int number_of_freezed_contact =
        nsgs_check_freezing_reset(freeze_contacts, nc, with_freezing_contact);
    numerics_printf_verbose(2, "Number of freezed contacts  = %i", number_of_freezed_contact);

    for (int i = 0; i < nc; ++i) {
      if (with_shuffle) {
        if (with_shuffle_each_loop) int_shuffle(scontacts, nc);
        contact = scontacts[i];
      } else
        contact = i;

      if (with_freezing_contact && freeze_contacts[contact] > 0) {
        /* we skip frozen contacts */
        freeze_contacts[contact] -= 1;
        light_error_sum += light_error_2[contact];
        continue;
      }

      solve_local_reaction(update_localproblem, local_solver, contact, problem, localproblem,
                           reaction, local_opts, r_local);

      if (with_relaxation) nsgs_relaxation(r_local, &reaction[contact * dim], dim, omega);

      light_error_2[contact] =
          nsgs_light_error_squared(r_local, &reaction[contact * dim], dim);
      light_error_sum += light_error_2[contact];

      if (with_freezing_contact && iter >= 10) {
        double squared_norm_localreaction = nsgs_squared_norm(r_local, dim);
        int relative_convergence_criteria =
            light_error_2[contact] <= tmp_criteria1 * squared_norm_localreaction;
        int small_reaction_criteria = squared_norm_localreaction <= tmp_criteria2;
        nsgs_update_freeze_counter(freeze_contacts, contact,
                                   iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT],
                                   relative_convergence_criteria || small_reaction_criteria);
      }

      if (with_filter_local_solution)
        accept_local_reaction_filtered(localproblem, local_opts, contact, iter, reaction,
                                       r_local);
      else
        accept_local_reaction_unconditionally(contact, dim, reaction, r_local);
    }

    if (with_acceleration) {
      /* full error of the sweep result (convergence test), then the start of the next sweep */
      incr_error = calculate_light_error(light_error_sum, nc, dim, reaction, norm_r);
      hasNotConverged =
          nsgs_acceleration_step(&acceleration, &acceleration_ops, options, reaction, velocity,
                                 SOLVER_TOL(options), &full_error, NULL);
    } else if (with_error_evaluation_light) {
      incr_error = calculate_light_error(light_error_sum, nc, dim, reaction, norm_r);
      hasNotConverged = (incr_error >= tol_manager.working_tolerance);
    } else if (with_error_evaluation_light_with_full_final) {
      incr_error = calculate_light_error(light_error_sum, nc, dim, reaction, norm_r);
      if (with_full_check_schedule && incr_error >= tol_manager.working_tolerance &&
          nsgs_full_check_due(&full_check, iter)) {
        /* loose local solves: scheduled full check (incr_error, which drives the local
           tolerance, is kept) */
        full_error = calculate_full_error_final(problem, options, computeError, reaction,
                                                velocity, SOLVER_TOL(options), norm_q);
        hasNotConverged = (full_error > SOLVER_TOL(options));
        nsgs_full_check_schedule_update(&full_check, iter);
        numerics_printf_verbose(1,
                                "---- RFC3D - NSGS - Iteration %i scheduled full error %e,"
                                " next check at %i",
                                iter, full_error, full_check.next);
      } else
        hasNotConverged = check_convergence_with_adaptation(problem, options, computeError,
                                                            reaction, velocity, &tol_manager,
                                                            norm_q, incr_error, &full_error);
    } else if (with_error_evaluation_full) {
      full_error = calculate_full_error_adaptive_interval(
          problem, computeError, options, iter, reaction, velocity,
          tol_manager.working_tolerance, norm_q);
      incr_error = full_error;
      hasNotConverged = (full_error >= tol_manager.working_tolerance);
    }

    stats_iteration_callback(problem, options, reaction, velocity, incr_error);
    if (verbose > 0)
      nsgs_print_iteration_stats(
          iter, incr_error, full_error, tol_manager.working_tolerance, SOLVER_TOL(options),
          nsgs_count_frozen_percent(freeze_contacts, nc, with_freezing_contact),
          hasNotConverged, verbose);
  }
  free(light_error_2);

  /* Full criterium */
  if (with_acceleration) {
    /* the best iterate (an extrapolated point may be outside the cones) */
    nsgs_acceleration_finish(&acceleration, &acceleration_ops, options, reaction, velocity,
                             SOLVER_TOL(options), &full_error, NULL);
    hasNotConverged = (full_error > SOLVER_TOL(options));
    nsgs_acceleration_free(&acceleration);
  } else if (with_error_evaluation_light_with_full_final) {
    full_error = calculate_full_error_final(problem, options, computeError, reaction, velocity,
                                            tol_manager.working_tolerance, norm_q);
    hasNotConverged = (full_error >= SOLVER_TOL(options));
  }

  *info = hasNotConverged;
  if (iter == itermax && hasNotConverged > 0) *info = NUMERICS_ERR_MAX_ITER;

  /** return parameter values: the full error when computed, the incremental one otherwise
      (ERROR_EVALUATION_LIGHT) */
  SET_SOLVER_RESIDUAL(options, isfinite(full_error) ? full_error : incr_error);
  SET_SOLVER_ITER_DONE(options, iter);
  tolerance_manager_restore_local(&tol_manager, local_opts);
  if (local_opts->dSize > NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN)
    local_opts->dparam[NATURAL_MAP_ERROR_DPARAM_LOCAL_SMIN] = local_smin_original;
  natural_map_error_cache_end(options);
  numerics_printf_verbose(1, "---- RFC3D - NSGS - %i scheduled full-error checks",
                          full_check.count);

  if (problem->M->storageType == NM_SPARSE) {
    SBM_free(problem->M->sparse_block, SBM_FREE_ALL);
    problem->M->sparse_block = matrix1;
  }

  /** Free memory **/
  (*freeSolver)(problem, localproblem, local_opts);
  rolling_friction_3d_local_problem_free(localproblem, problem);
  free(freeze_contacts);
  free(scontacts);
}

void rolling_friction_3d_nsgs_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION] =
      SICONOS_FRICTION_3D_NSGS_ERROR_EVALUATION_LIGHT_WITH_FULL_FINAL;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
      SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE;
  /* options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
   * SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE; */
  /* options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
   * SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE_N_CONTACT; */
  options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] = SICONOS_FRICTION_3D_NSGS_SHUFFLE_FALSE;
  options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] = 0;
  options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] = 0;
  /* acceleration of the sweeps: AUTO (Nesterov in the loop), as FC3D_NSGS, since 2026-12-29
     (NONE before: Nesterov stalled on the problems generated with the wrong contact
     Jacobian; on the regenerated ones it needs 2-40x fewer sweeps,
     docs/devel/FRICTION_CONTACT.md#rfc3d-nsgs). GRFC3D_NSGS_WR uses these defaults too
     (rigid bodies only). Freezing is ignored with an acceleration. */
  options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION_WINDOW] = 200;
  options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] =
      SICONOS_FRICTION_3D_NSGS_ACCELERATION_AUTO;
  options->iparam[SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION] =
      SICONOS_FRICTION_3D_NSGS_FILTER_LOCAL_SOLUTION_FALSE;
  options->iparam[SICONOS_FRICTION_3D_NSGS_RELAXATION] =
      SICONOS_FRICTION_3D_NSGS_RELAXATION_FALSE;
  options->iparam[SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY] = 0;
  options->dparam[SICONOS_DPARAM_TOL] = 1e-4;
  options->dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] = 10.0;
  if (options->numberOfInternalSolvers == 0) {
    options->numberOfInternalSolvers = 1;
    options->internalSolvers = calloc(1, sizeof(SolverOptions*));
  } else {
    solver_options_delete(options->internalSolvers[0]);
  }
  assert(options->numberOfInternalSolvers == 1);
  options->internalSolvers[0] =
      solver_options_create(SICONOS_ROLLING_FRICTION_3D_ONECONTACT_NSN);
}

/* Solver registration wrapper functions */
static int rolling_friction_3d_nsgs_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int rolling_friction_3d_nsgs_solve_wrap(void* problem, double* reaction,
                                               double* velocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  rolling_friction_3d_nsgs((RollingFrictionContactProblem*)problem, reaction, velocity, &info,
                           options);
  return info;
}

static void rolling_friction_3d_nsgs_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_ROLLING_FRICTION_3D_NSGS, "RFC3D_NSGS",
                "Non-smooth Gauss-Seidel for 3D Rolling Friction Contact",
                rolling_friction_3d_nsgs_init_wrap, rolling_friction_3d_nsgs_solve_wrap,
                rolling_friction_3d_nsgs_free_wrap, NULL,   /* error function */
                rolling_friction_3d_nsgs_set_default, 1000, /* default_max_iter */
                1e-4,                                       /* default_tol */
                0 /* is_local_solver */);
