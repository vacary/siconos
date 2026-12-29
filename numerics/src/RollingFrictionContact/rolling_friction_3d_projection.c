// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "rolling_friction_3d_projection.h"  // for rolling_friction_3d_projectio...

#include <assert.h>  // for assert
#include <math.h>    // for sqrt
#include <stdlib.h>  // for calloc, realloc, free
#include <string.h>  // for memcpy, NULL

#include "FrictionContact_options.h"  // for SICONOS_FRICTION_3D_NS...
#include "NumericsFwd.h"              // for SolverOptions, Rolling...
#include "NumericsMatrix.h"           // IWYU pragma: keep
#include "NumericsVector.h"           // for NV_alloc, NV_memcpy...
#include "RollingFrictionContact_options.h"
#include "SolverOptions.h"  // for SolverOptions, solver_...
#include "naming_conventions.h"
#include "natural_map_error.h"  // for the local error
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "op5x5.h"
#include "projection_rolling_cone.h"  // for rolling_cone_projection
#include "rolling_fc_Solvers.h"
#include "rolling_friction_3d_compute_error.h"
#include "rolling_friction_3d_local_dense.h"          // for rfc3d_dense_solve
#include "rolling_friction_3d_local_problem_tools.h"  // for rolling_friction_3d_local_pro...
#include "siconos_debug.h"                            // for DEBUG_PRINTF, DEBUG_END
#include "solver_registry.h"

#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif

void rolling_friction_3d_projection_update(int contact, RollingFrictionContactProblem* problem,
                                           RollingFrictionContactProblem* localproblem,
                                           double* reaction, SolverOptions* options) {
  /* Build a local problem for a specific contact
     reaction corresponds to the global vector (size n) of the global problem.
  */

  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific contact
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  rolling_friction_3d_local_problem_fill_M(problem, localproblem, contact);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current contact. ****/
  rolling_friction_3d_local_problem_compute_q(problem, localproblem, reaction, contact);

  /* Friction coefficient for current block*/
  localproblem->mu[0] = problem->mu[contact];
  /* Rolling Friction coefficient for current block*/
  localproblem->mu_r[0] = problem->mu_r[contact];
  /* Spinning friction coefficient (dimension 6) */
  if (problem->dimension == 6) localproblem->mu_s[0] = problem->mu_s[contact];
}

/* Helpers in dimension d = 5 (rolling friction) or 6 (rolling and spinning friction); for
   d = 5 they evaluate the same expressions in the same order as the former 5x5 code. */

/* v = M r + q, M column-major d x d */
static inline void rfc3d_local_velocity(int d, const double* M, const double* q,
                                        const double* r, double* v) {
  for (int i = 0; i < d; i++) {
    double vi = M[i] * r[0] + q[i];
    for (int j = 1; j < d; j++) vi += M[i + j * d] * r[j];
    v[i] = vi;
  }
}

/* De Saxce shift mu ||v_T|| + mu_r ||v_R|| (+ mu_s |v_S|) of the normal velocity, and the
   shifted normal velocity v_N + shift, summed from the left as the former code */
static inline double rfc3d_shift(int d, const double* v, double mu, double mur, double mus,
                                 double* shifted_normal) {
  const double normUT = sqrt(v[1] * v[1] + v[2] * v[2]);
  const double normOmegaT = sqrt(v[3] * v[3] + v[4] * v[4]);
  double shift = mu * normUT + mur * normOmegaT;
  double vn = v[0] + mu * normUT + mur * normOmegaT;
  if (d == 6) {
    shift += mus * fabs(v[5]);
    vn += mus * fabs(v[5]);
  }
  if (shifted_normal) *shifted_normal = vn;
  return shift;
}

/* projection onto the rolling (d = 5) or rolling and spinning (d = 6) cone */
static inline unsigned rfc3d_cone_projection(int d, double* r, double mu, double mur,
                                             double mus) {
  return (d == 6) ? rolling_spinning_cone_projection(r, mu, mur, mus)
                  : rolling_cone_projection(r, mu, mur);
}

void rolling_friction_3d_projection_initialize(RollingFrictionContactProblem* problem,
                                               RollingFrictionContactProblem* localproblem) {}

void rolling_friction_3d_projection_free(RollingFrictionContactProblem* problem,
                                         RollingFrictionContactProblem* localproblem,
                                         SolverOptions* localsolver_options) {}

int rolling_friction_3d_projectionOnCone_solve(RollingFrictionContactProblem* localproblem,
                                               double* reaction_local,
                                               SolverOptions* options) {
  DEBUG_BEGIN("rolling_friction_3d_projectionOnCone_solve(...)\n");

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  double mu_i = localproblem->mu[0];
  double mu_r_i = localproblem->mu_r[0];
  const int d = localproblem->dimension; /* 5, or 6 with spinning friction */
  double mu_s_i = (d == 6) ? localproblem->mu_s[0] : 0.0;

  /* this part is critical for the success of the projection */
  /*double an = 1./(MLocal[0]);*/
  /*   double alpha = MLocal[nLocal+1] + MLocal[2*nLocal+2]; */
  /*   double det = MLocal[1*nLocal+1]*MLocal[2*nLocal+2] - MLocal[2*nLocal+1] +
   * MLocal[1*nLocal+2]; */
  /*   double beta = alpha*alpha - 4*det; */
  /*   double at = 2*(alpha - beta)/((alpha + beta)*(alpha + beta)); */

  // double an = 1./(MLocal[0]+mu_i);
  double an = 1. / (MLocal[0]);
  for (int i = 1; i < d; i++) {
    an = fmin(an, 1. / (MLocal[i + i * d]));
  }

  /* int incx = 1, incy = 1; */
  double velocity_local[6];
  rfc3d_local_velocity(d, MLocal, qLocal, reaction_local, velocity_local);
  DEBUG_EXPR(NV_display(velocity_local, d););

  double vn;
  rfc3d_shift(d, velocity_local, mu_i, mu_r_i, mu_s_i, &vn);
  reaction_local[0] -= an * vn;
  for (int i = 1; i < d; i++) reaction_local[i] -= an * velocity_local[i];

  rfc3d_cone_projection(d, reaction_local, mu_i, mu_r_i, mu_s_i);

  DEBUG_EXPR(NV_display(reaction_local, d););
  DEBUG_END("rolling_friction_3d_projectionOnCone_solve(...)\n");
  return 0;
}

void rolling_friction_3d_projectionOnConeWithLocalIteration_initialize(
    RollingFrictionContactProblem* problem, RollingFrictionContactProblem* localproblem,
    SolverOptions* localsolver_options) {
  size_t nc = (size_t)problem->numberOfContacts;
  localsolver_options->iparam[SICONOS_FRICTION_3D_NUMBER_OF_CONTACTS] = (int)nc;
  localsolver_options->dWork =
      (double*)realloc(localsolver_options->dWork, nc * sizeof(double));
  localsolver_options->dWorkSize = nc;

  for (size_t c = 0; c < nc; c++) {
    localsolver_options->dWork[c] = 1.0;
  }
}

void rolling_friction_3d_projectionOnConeWithLocalIteration_free(
    RollingFrictionContactProblem* problem, RollingFrictionContactProblem* localproblem,
    SolverOptions* localsolver_options) {
  free(localsolver_options->dWork);
  localsolver_options->dWork = NULL;
}

static int rolling_friction_3d_check_trivial_solution(int d, double* M, double* q, double mu,
                                                      double mur, double mus,
                                                      double* reaction) {
  /* 1: take-off (r = 0); 2: sticking, r = -M^{-1} q inside the cone (u = 0) */
  if (q[0] > 0) {
    for (int i = 0; i < d; i++) reaction[i] = 0.0;
    return 1;
  }
  for (int i = 0; i < d; i++) reaction[i] = q[i];
  rfc3d_dense_solve(d, M, reaction);

  double normT = sqrt(reaction[1] * reaction[1] + reaction[2] * reaction[2]);
  double normMT = sqrt(reaction[3] * reaction[3] + reaction[4] * reaction[4]);

  if ((normT <= mu * -reaction[0]) && (normMT <= mur * -reaction[0]) &&
      (d == 5 || fabs(reaction[5]) <= mus * -reaction[0])) {
    for (int i = 0; i < d; i++) reaction[i] = -reaction[i];
    return 2;
  }
  return 0;
}

int rolling_friction_3d_projectionOnConeWithLocalIteration_solve(
    RollingFrictionContactProblem* localproblem, double* reaction_local,
    SolverOptions* options) {
  DEBUG_BEGIN("rolling_friction_3d_projectionOnConeWithLocalIteration_solve(...)\n");
  // DEBUG_EXPR(rollingFrictionContact_display(localproblem););
  /* Access solver options through macros */
  // int* iparam = options->iparam;

  double* MLocal = localproblem->M->dense;
  double* qLocal = localproblem->q;
  double mu_i = localproblem->mu[0];
  double mu_r_i = localproblem->mu_r[0];
  const int d = localproblem->dimension; /* 5, or 6 with spinning friction */
  double mu_s_i = (d == 6) ? localproblem->mu_s[0] : 0.0;

  DEBUG_EXPR(NM_dense_display(MLocal, d, d, d););

  double rho = options->dWork[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]];
  DEBUG_PRINTF("Contact number = %i,\t",
               options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]);
  DEBUG_PRINTF("saved rho = %14.7e\n", rho);
  assert(rho > 0.0);

  double velocity_local[6], velocity_k[6], reaction_k[6];

  int trivial = rolling_friction_3d_check_trivial_solution(d, MLocal, qLocal, mu_i, mu_r_i,
                                                           mu_s_i, reaction_k);
  if (trivial) {
    /* rolling_friction_3d_unitary_compute_and_add_error(reaction_k , velocity_k, */
    /*                                            mu_i, mu_r_i, */
    /*                                            &trivial_error, worktmp); */
    /* assert(trivial_error < 1e-14); */
    /* printf( "found trivial solution = %i\t error = %e\n", trivial, trivial_error );  */
    SET_SOLVER_RESIDUAL(options, 0.0);
    NV_memcpy(reaction_local, reaction_k, d);
    /* NV_display(reaction,5); */
    /* NV_display(velocity_k,5); */
    numerics_printf_verbose(2, "found trivial solution = %i\t error = %e", trivial,
                            options->dparam[SICONOS_DPARAM_RESIDU]);

    DEBUG_END("rolling_friction_3d_projectionOnConeWithLocalIteration_solve(...)\n");
    return 0;
  } else
    numerics_printf_verbose(2, "trivial solution not found = %i", trivial);

  double localerror = 1.0;
  // printf ("localerror = %14.7e\n",localerror );
  int localiter = 0;
  double localtolerance = SOLVER_TOL(options);
  const double local_smin = natural_map_error_local_smin(options);

  /* Variable for Line_search */
  double a1, a2;

  double tau = 2.0 / 3.0, tauinv = 3.0 / 2.0, L = 0.9, Lmin = 0.3;

  int status = -1;
  numerics_printf_verbose(
      2, "--  rolling_friction_3d_projectionOnConeWithLocalIteration_solve contact = %i",
      options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]);
  numerics_printf_verbose(2,
                          "--  rolling_friction_3d_projectionOnConeWithLocalIteration_solve | "
                          "localiter \t| rho \t\t\t| error\t\t\t| status\t|");
  numerics_printf_verbose(2,
                          "--                                                        | %i "
                          "\t\t| %.10e\t| %.10e\t|%i \t\t|",
                          localiter, rho, localerror, status);

  /*     printf ("localtolerance = %14.7e\n",localtolerance ); */
  while ((localerror > localtolerance) && (localiter < SOLVER_MAX_ITER(options))) {
    DEBUG_PRINT("\n Local iteration starts \n");
    localiter++;

    double rho_k;
    double shift_k; /* mu ||v_T|| + mu_r ||v_R|| (+ mu_s |v_S|) at r_k */
    double vn_k;    /* v_N + shift_k */
    double localerror_k;

    /* Store the error */
    localerror_k = localerror;

    /* store the reaction at the beginning of the iteration */
    /* NV_copy(nLocal, reaction, reaction_k); */
    NV_memcpy(reaction_k, reaction_local, d);
    /* reaction_k[0]=reaction[0]; */
    /* reaction_k[1]=reaction[1]; */
    /* reaction_k[2]=reaction[2]; */
    /* reaction_k[3]=reaction[3]; */
    /* reaction_k[4]=reaction[4]; */
    /* DEBUG_EXPR(NV_display(reaction_k,5);); */

    /* /\* velocity_k <- q  *\/ */
    /* cblas_dcopy_msan(nLocal , qLocal , 1 , velocity_k, 1); */
    /* /\* velocity_k <- q + M * reaction  *\/ */
    /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0,
       MLocal, 3, reaction, incx, 1.0, velocity_k, incy); */

    rfc3d_local_velocity(d, MLocal, qLocal, reaction_local, velocity_k);

    /* NV_memcpy(velocity_k, qLocal, 5); */
    /* mvp5x5(MLocal, reaction, velocity_k); */
    /* DEBUG_EXPR(NV_display(velocity_k,5);); */

    int ls_iter = 0;
    int ls_itermax = 100;
    int success = 0;

    rho_k = rho / tau;

    shift_k = rfc3d_shift(d, velocity_k, mu_i, mu_r_i, mu_s_i, &vn_k);
    /* ls_itermax=1; */
    /* DEBUG_PRINTF("ls_itermax =%i\n", ls_itermax); */
    while (!success && (ls_iter < ls_itermax)) {
      rho_k = rho_k * tau;
      reaction_local[0] = reaction_k[0] - rho_k * vn_k;
      for (int i = 1; i < d; i++) reaction_local[i] = reaction_k[i] - rho_k * velocity_k[i];
      /* DEBUG_PRINT("r-rho tilde v before projection") */
      /* DEBUG_EXPR(NV_display(reaction,5);); */
      /* #ifdef DEBUG_MESSAGES */
      /*       rolling_cone_projection_status_display(rolling_cone_projection(&reaction[0],
       * mu_i, mu_r_i)); */
      /* #else */
      status = (int)rfc3d_cone_projection(d, &reaction_local[0], mu_i, mu_r_i, mu_s_i);
      /* #endif */
      /* DEBUG_EXPR(NV_display(reaction,5);); */
      /* velocity <- q  */
      /* NV_copy(nLocal, qLocal, velocity); */
      /* velocity <- q + M * reaction  */
      /* cblas_dgemv(CblasColMajor,CblasNoTrans, nLocal, nLocal, 1.0, MLocal, 3, reaction,
       * incx, 1.0, velocity, incy); */

      rfc3d_local_velocity(d, MLocal, qLocal, reaction_local, velocity_local);

      /* /\* DEBUG_EXPR(NV_display(velocity,5);); *\/ */

      /* The evaluation of Lipschitz constant takes into account the nonlinear part
       *  M r + q +  g(Wr+q) */
      /* double normUT_1 = sqrt(velocity[1] * velocity[1] + velocity[2] * velocity[2]); */
      /* double normOmegaT_1 = sqrt(velocity[3] * velocity[3] + velocity[4] * velocity[4]); */

      /* a1 = sqrt( */
      /*   (velocity_k[0] + mu_i * normUT + mu_r_i*normOmegaT - velocity[0] - mu_i * normUT_1 -
       * mu_r_i*normOmegaT_1) * */
      /*   (velocity_k[0] + mu_i * normUT + mu_r_i*normOmegaT - velocity[0] - mu_i * normUT_1 -
       * mu_r_i*normOmegaT_1) + */
      /*   (velocity_k[1] - velocity[1]) * (velocity_k[1] - velocity[1]) + */
      /*   (velocity_k[2] - velocity[2]) * (velocity_k[2] - velocity[2]) + */
      /*   (velocity_k[3] - velocity[3]) * (velocity_k[3] - velocity[3]) + */
      /*   (velocity_k[4] - velocity[4]) * (velocity_k[4] - velocity[4])); */

      /* The evaluation of Lipschitz constant is only made with the linear part
       * M r + q */
      a1 = 0.0;
      a2 = 0.0;
      for (int i = 0; i < d; i++) {
        a1 += (velocity_k[i] - velocity_local[i]) * (velocity_k[i] - velocity_local[i]);
        a2 += (reaction_k[i] - reaction_local[i]) * (reaction_k[i] - reaction_local[i]);
      }
      a1 = sqrt(a1);
      a2 = sqrt(a2);

      success = (rho_k * a1 <= L * a2) ? 1 : 0;

      DEBUG_PRINTF("rho_k = %12.8e\t", rho_k);
      DEBUG_PRINTF("a1 = %12.8e\t", a1);
      DEBUG_PRINTF("a2 = %12.8e\t", a2);
      DEBUG_PRINTF("a1/a2 = %12.8e\t", a1 / a2);
      DEBUG_PRINTF("success = %i\n", success);

      ls_iter++;
    } /* end of the line search loop  */

    /* printf("--  localiter = %i\t, rho= %.10e\t, error = %.10e \n", localiter, rho,
     * localerror); */

    /* compute local error */
    /* scaled natural map at r_k (docs/devel/NATURAL_MAP_ERROR.md section 7): F = r_k - r_k+1,
       the step, with the accepted rho_k; before 2026-12-11 the absolute step a2 (reaction
       units) was compared to the tolerance */
    {
      double F_k[6];
      for (int j = 0; j < d; j++) F_k[j] = reaction_k[j] - reaction_local[j];
      localerror = natural_map_error_newton_residual(d, F_k, reaction_k, velocity_k, qLocal,
                                                     &rho_k, 0, shift_k, local_smin);
    }
    /* rolling_friction_3d_unitary_compute_and_add_error(reaction , velocity, */
    /*                                            mu_i, mu_r_i, */
    /*                                            &localerror, worktmp); */
    /* DEBUG_EXPR(NV_display(reaction,5);); */
    /* DEBUG_EXPR(NV_display(velocity,5);); */

    /*Update rho*/
    if ((rho_k * a1 < Lmin * a2) && (localerror < localerror_k)) {
      rho = rho_k * tauinv;
    } else
      rho = rho_k;

    /* rho_k=1e-4; */
    /* rho=1e-4; */
    /* numerics_printf_verbose(3,"--                                                        |
     * %i \t\t| %.10e\t| %.10e\t|%i \t\t|", localiter, rho, localerror, status); */

  } /* end of the global while loop  */

  numerics_printf_verbose(2,
                          "--                                                        | %i "
                          "\t\t| %.10e\t| %.10e\t|%i \t\t|",
                          localiter, rho, localerror, status);
  options->dWork[options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]] = rho;
  /* the loop stops on the step ||r_{k+1} - r_k||; the reported residual is the error of the
     local problem (docs/devel/NATURAL_MAP_ERROR.md section 7), computed only when the caller
     reads it (-1 otherwise) */
  SET_SOLVER_RESIDUAL(options, natural_map_error_local_residual_requested(options)
                                   ? rolling_friction_3d_local_error_dim(
                                         d, MLocal, qLocal, mu_i, mu_r_i, mu_s_i,
                                         reaction_local, natural_map_error_local_smin(options))
                                   : -1.0);

  DEBUG_PRINTF("final rho  =%e\n", rho);
  DEBUG_END("rolling_friction_3d_projectionOnConeWithLocalIteration_solve(...)\n");
  if (localerror > localtolerance) return 1;
  return 0;
}

void rolling_friction_3d_poc_withLocalIteration_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] =
      0;  // this will be set by external solver
}

void rolling_friction_3d_poc_set_default(SolverOptions* options) {
  options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] =
      0;  // this will be set by external solver
}

/* Solver registration wrapper functions for ProjectionOnCone */
static int rolling_friction_3d_poc_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int rolling_friction_3d_poc_solve_wrap(void* problem, double* reaction,
                                              double* velocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  (void)velocity;
  info = rolling_friction_3d_projectionOnCone_solve((RollingFrictionContactProblem*)problem,
                                                    reaction, options);
  return info;
}

static void rolling_friction_3d_poc_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnCone, "RFC3D_OC_PROJ",
                "Projection on Rolling Cone for 3D Rolling Friction Contact",
                rolling_friction_3d_poc_init_wrap, rolling_friction_3d_poc_solve_wrap,
                rolling_friction_3d_poc_free_wrap, NULL,  /* error function */
                rolling_friction_3d_poc_set_default, 100, /* default_max_iter */
                1e-6,                                     /* default_tol */
                1 /* is_local_solver */);

/* Solver registration wrapper functions for ProjectionOnConeWithLocalIteration */
static int rolling_friction_3d_poc_li_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  return NUMERICS_OK;
}

static int rolling_friction_3d_poc_li_solve_wrap(void* problem, double* reaction,
                                                 double* velocity, SolverOptions* options) {
  int info = NUMERICS_OK;
  (void)velocity;
  /* called directly by a driver: the caller reads the residual */
  natural_map_error_request_local_residual(options, 1);
  info = rolling_friction_3d_projectionOnConeWithLocalIteration_solve(
      (RollingFrictionContactProblem*)problem, reaction, options);
  return info;
}

static void rolling_friction_3d_poc_li_free_wrap(void* problem, SolverOptions* options) {
  /* Cleanup if needed */
  (void)problem;
  (void)options;
}

REGISTER_SOLVER(
    SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration,
    "RFC3D_OC_PROJ_LI",
    "Projection on Rolling Cone with Local Iteration for 3D Rolling Friction Contact",
    rolling_friction_3d_poc_li_init_wrap, rolling_friction_3d_poc_li_solve_wrap,
    rolling_friction_3d_poc_li_free_wrap, NULL,                   /* error function */
    rolling_friction_3d_poc_withLocalIteration_set_default, 1000, /* default_max_iter */
    1e-8, /* default_tol: on the scaled residual of the local iterations, keep it about as
             tight as the NSGS tolerance (1e-7 stalls at 3e-8 on rockfall_21, see
             docs/devel/NATURAL_MAP_ERROR.md) */
    1 /* is_local_solver */);
