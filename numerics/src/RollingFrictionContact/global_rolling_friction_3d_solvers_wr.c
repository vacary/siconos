// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>  // for assert
#include <math.h>    // for INFINITY
#include <stdio.h>   // for printf, fclose, fopen
#include <stdlib.h>  // for malloc, free, exit
#include <string.h>  // for memset

#include "FrictionContactProblem.h"               // for FrictionContactProblem
#include "GlobalFrictionContactProblem.h"         // for GlobalFrictionContac...
#include "GlobalRollingFrictionContactProblem.h"  // for GlobalRollingFrictionContac...
#include "NumericsFwd.h"                          // for NumericsMatrix, Fric...
#include "NumericsMatrix.h"                       // for NumericsMatrix, NM_gemv
#include "NumericsVector.h"
#include "RollingFrictionContactProblem.h"  // for GlobalFrictionContac...
#include "RollingFrictionContact_options.h"
#include "SiconosBlas.h"  // for cblas_dcopy, cblas_d...
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "rolling_fc_Solvers.h"  // for fc3d_DeSaxceFixedPoint
// #include "gfc3d_compute_error.h"
#include "SolverOptions.h"  // for SICONOS_DPARAM_TOL
#include "global_rolling_friction_3d_compute_error.h"
#include "natural_map_error.h"  // for natural_map_error_cache_store_reference
/* Solver registration system */
#include "naming_conventions.h"  // for SOLVER_TOL
#include "solver_registry.h"
/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */
#include "siconos_debug.h"  // for DEBUG_EXPR, DEBUG_P...

#pragma GCC diagnostic ignored "-Wmissing-prototypes"

/* The global problem seen by the FrictionContact reduction (same M, H, q, b; the cone of
   each contact is the rolling cone, of dimension 5, or the rolling and spinning cone, of
   dimension 6) */
static void grfc3d_as_gfc3d(GlobalRollingFrictionContactProblem* problem,
                            GlobalFrictionContactProblem* gfc3d) {
  memset(gfc3d, 0, sizeof(*gfc3d));
  gfc3d->numberOfContacts = problem->numberOfContacts;
  gfc3d->dimension = problem->dimension;
  gfc3d->M = problem->M;
  gfc3d->H = problem->H;
  gfc3d->q = problem->q;
  gfc3d->b = problem->b;
  gfc3d->mu = problem->mu;
}

/* Reduction onto the local variables (W = H^T M^-1 H, q_W = H^T M^-1 q + b) with one
   factorization of M, kept in *factors for the global velocity, as gfc3d_nsgs_wr
   (globalFrictionContact_reduce_to_FrictionContact_with_factors). Before 2026-12-28 M was
   factorized by the reduction and again by the global velocity and the error. */
static RollingFrictionContactProblem* grfc3d_reduce_with_factors(
    GlobalRollingFrictionContactProblem* problem, GlobalFrictionContactFactors** factors) {
  GlobalFrictionContactProblem gfc3d;
  grfc3d_as_gfc3d(problem, &gfc3d);
  FrictionContactProblem* fc3d =
      globalFrictionContact_reduce_to_FrictionContact_with_factors(&gfc3d, factors);
  if (!fc3d) return NULL;
  RollingFrictionContactProblem* reduced = rollingFrictionContactProblem_new();
  reduced->numberOfContacts = problem->numberOfContacts;
  reduced->dimension = problem->dimension;
  reduced->M = fc3d->M;
  reduced->q = fc3d->q;
  reduced->mu = fc3d->mu;
  reduced->mu_r = NV_alloc(problem->numberOfContacts);
  NV_copy(problem->numberOfContacts, problem->mu_r, reduced->mu_r);
  if (problem->mu_s) {
    reduced->mu_s = NV_alloc(problem->numberOfContacts);
    NV_copy(problem->numberOfContacts, problem->mu_s, reduced->mu_s);
  }
  free(fc3d);
  return reduced;
}

void global_rolling_friction_3d_nsgs_wr(GlobalRollingFrictionContactProblem* problem,
                                        double* reaction, double* velocity,
                                        double* globalVelocity, int* info,
                                        SolverOptions* options) {
  DEBUG_BEGIN("global_rolling_friction_3d_nsgs_wr\n");
  NumericsMatrix* H = problem->H;
  DEBUG_PRINTF("Number of contacts = %i \n", H->size1 / problem->dimension);
  if (H->size1 > 0) {
    numerics_printf_verbose(1,
                            "Reformulation info a reduced problem onto local variables ...\n");
    GlobalFrictionContactFactors* factors = NULL;
    RollingFrictionContactProblem* localproblem =
        grfc3d_reduce_with_factors(problem, &factors);
    if (!localproblem) {
      *info = NUMERICS_ERR_LINEAR_SOLVER;
      numerics_error_log("global_rolling_friction_3d_nsgs_wr", "reduction failed (M)");
      DEBUG_END("global_rolling_friction_3d_nsgs_wr\n");
      return;
    }
    DEBUG_EXPR(rollingFrictionContact_display(localproblem););

    /* reference of the error H^T M^-1 q = q_W - b, taken before the local solver uses the
       options (gfc3d_wr_reference) */
    const int m = H->size1;
    double* Hq = NV_alloc(m);
    for (int i = 0; i < m; i++) Hq[i] = localproblem->q[i] - problem->b[i];

    numerics_printf_verbose(1, "Call to the rfc3d solver ...");
    rolling_friction_3d_nsgs(localproblem, reaction, velocity, info, options);

    GlobalFrictionContactProblem gfc3d;
    grfc3d_as_gfc3d(problem, &gfc3d);
    if (globalFrictionContact_computeGlobalVelocity_with_factors(&gfc3d, factors, reaction,
                                                                 globalVelocity))
      *info = NUMERICS_ERR_LINEAR_SOLVER;

    /* error of the global problem (the reduced error before 2026-12-28), with the stored
       reference: no new factorization of M */
    natural_map_error_cache_store_reference(options, problem->M, problem->H, problem->q, m,
                                            Hq);
    free(Hq);
    double error = INFINITY;
    global_rolling_friction_3d_compute_error(problem, reaction, velocity, globalVelocity,
                                             SOLVER_TOL(options), options, &error, 1);
    options->dparam[SICONOS_DPARAM_RESIDU] = error;

    rollingFrictionContactProblem_free(localproblem);
    globalFrictionContact_factors_free(factors);
  } else {
    globalRollingFrictionContact_computeGlobalVelocity(problem, reaction, globalVelocity);
    *info = 0;
  }
  DEBUG_END("global_rolling_friction_3d_nsgs_wr\n");
}
REGISTER_SOLVER_3VAR(
    SICONOS_GLOBAL_ROLLING_FRICTION_3D_NSGS_WR, "GRFC3D_NSGS_WR",
    "Non-smooth Gauss-Seidel for Global 3D Rolling Friction Contact with reduction", NULL,
    NULL, NULL, NULL,                     /* error function */
    rolling_friction_3d_nsgs_set_default, /* set_default */
    1000,                                 /* default_max_iter */
    1e-4,                                 /* default_tol */
    0 /* is_local_solver */);
