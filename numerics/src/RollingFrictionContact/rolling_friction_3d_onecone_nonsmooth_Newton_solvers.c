// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "rolling_friction_3d_onecone_nonsmooth_Newton_solvers.h"  // for computeNonsmoo...

#include <float.h>   // for DBL_EPSILON
#include <math.h>    // for sqrt, fabs, isinf
#include <stdio.h>   // for NULL, printf
#include <stdlib.h>  // for calloc, realloc

#include "NSSTools.h"         // for max
#include "NonSmoothNewton.h"  // for nonSmoothDirec...
#include "NumericsFwd.h"      // for SolverOptions
#include "NumericsMatrix.h"
#include "RollingFrictionContactProblem.h"  // IWYU pragma: keep
#include "RollingFrictionContact_options.h"
#include "SiconosBlas.h"  // for cblas_ddot
#include "naming_conventions.h"
#include "natural_map_error.h"  // for natural_map_error_local_smin
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "op5x5.h"  // for cpy3, mvp3x3
#include "rolling_friction_3d_compute_error.h"
#include "rolling_friction_3d_local_dense.h"  // for rfc3d_dense_solve
#include "rolling_friction_3d_local_problem_tools.h"
#include "rolling_naturalmap_functions.h"

/* #define DEBUG_CHECK */
/* #define DEBUG_NOCOLOR */
/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */
#include "siconos_debug.h"  // for DEBUG_PRINTF

#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif
static computeNonsmoothFunction Function = NULL;

/* natural map and its Jacobian in dimension d: Function (5, rolling friction) or the rolling
   and spinning natural map (6) */
static void natural_map(int d, double* r, double* v, double mu, double mur, double mus,
                        double* rho, double* F, double* A, double* B) {
  if (d == 6)
    rolling_spinning_friction_3D_computeNaturalMap(r, v, mu, mur, mus, rho, F, A, B);
  else
    Function(r, v, mu, mur, rho, F, A, B);
}

/* De Saxce shift mu ||v_T|| + mu_r ||v_R|| (+ mu_s |v_S|) */
static double desaxce_shift(int d, const double* v, double mu, double mur, double mus) {
  double shift = mu * sqrt(v[1] * v[1] + v[2] * v[2]) + mur * sqrt(v[3] * v[3] + v[4] * v[4]);
  if (d == 6) shift += mus * fabs(v[5]);
  return shift;
}

static double norm_d(int d, const double* x) {
  double s2 = 0.0;
  for (int i = 0; i < d; i++) s2 += x[i] * x[i];
  return sqrt(fmax(0, s2));
}
static NewtonFunctionPtr F = NULL;
static NewtonFunctionPtr jacobianF = NULL;

/* size of a block */
static int Fsize;

/* error of the local problem: the global error restricted to the contact
 * (rolling_friction_3d_local_error, docs/devel/NATURAL_MAP_ERROR.md section 7); before,
 * ||F|| / ||q_loc|| with rho = 1 */
static double rolling_friction_3d_compute_local_error(
    RollingFrictionContactProblem* localproblem, double* local_reaction,
    SolverOptions* options) {
  const int d = localproblem->dimension;
  return rolling_friction_3d_local_error_dim(
      d, localproblem->M->dense, localproblem->q, localproblem->mu[0], localproblem->mu_r[0],
      (d == 6) ? localproblem->mu_s[0] : 0.0, local_reaction,
      natural_map_error_local_smin(options));
}

static void compute_rho_spectral_norm(RollingFrictionContactProblem* localproblem,
                                      double* rho) {
  rho[0] = 1.0 / rfc3d_dense_lambda_max(localproblem->dimension, localproblem->M->dense);
}

static void rolling_friction_3d_onecone_nonsmooth_newton_initialize(
    RollingFrictionContactProblem* main_problem, SolverOptions* options) {
  /** In initialize, these operators are "connected" to their corresponding static variables,
   * that will be used to build local problem for each considered cone.
   * Local problem is built during call to update (which depends on the storage type for M).
   */

  DEBUG_PRINTF(
      "rolling_friction_3d_onecone_nonsmooth_newton_initialize starts with "
      "options->iparam[SICONOS_FRICTION_3D_NSN_FORMULATION] = "
      "%i\n",
      options->iparam[SICONOS_FRICTION_3D_NSN_FORMULATION]);

  if (options->iparam[SICONOS_FRICTION_3D_NSN_FORMULATION] ==
      SICONOS_FRICTION_3D_NSN_FORMULATION_NATURALMAP) {
    numerics_printf(
        " SICONOS_FRICTION_3D_NSN_FORMULATION =   "
        "SICONOS_FRICTION_3D_NSN_FORMULATION_NATURALMAP");
    Function = &(rolling_friction_3D_computeNaturalMap);
  } else if (options->iparam[SICONOS_FRICTION_3D_NSN_FORMULATION] ==
             SICONOS_FRICTION_3D_NSN_FORMULATION_NULL) {
    Function = NULL;
  }

  /* Compute and store default value of rho value */
  size_t nc = (size_t)main_problem->numberOfContacts;

  /* rho of each cone */
  if (!options->dWork || options->dWorkSize < nc) {
    options->dWork = (double*)realloc(options->dWork, nc * sizeof(double));
    options->dWorkSize = nc;
  }
  RollingFrictionContactProblem* local_p =
      rolling_friction_3d_local_problem_allocate(main_problem);

  double* rho = 0;
  for (size_t cone = 0; cone < nc; cone++) {
    rho = &options->dWork[cone];
    numerics_printf_verbose(2,
                            "rolling_friction_3d_onecone_nonsmooth_newton_initialize"
                            " rolling_friction_3d_compute rho for cone = %i",
                            cone);

    switch (options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY]) {
      case SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM: {
        rolling_friction_3d_local_problem_fill_M(main_problem, local_p, (int)cone);
        compute_rho_spectral_norm(local_p, rho);
        break;
      }
      case SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_CONSTANT: {
        rho[0] = options->dparam[SICONOS_FRICTION_3D_NSN_RHO];
        break;
      }
      case SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_ADAPTIVE: {
        numerics_warning("rolling_friction_3d_onecone_nonsmooth_newton_initialize",
                         "Adaptive strategy for computing rho not yet implemented");
        break;
      }
      default: {
        numerics_printf_verbose(2, "rolling_friction_3d_onecone_nonsmooth_newton_initialize",
                                "strategy for computing rho is unknown");
        numerics_printf_verbose(2, "rolling_friction_3d_onecone_nonsmooth_newton_initialize",
                                "switch back to RHO_STRATEGY_SPECTRAL_NORM");
        rolling_friction_3d_local_problem_fill_M(main_problem, local_p, (int)cone);
        compute_rho_spectral_norm(local_p, rho);
      }
    }

    double avg_rho = 0.0;

    if (verbose > 0) {
      avg_rho += rho[0];

      double m_row_norm = 0.0, sum;
      const int d = local_p->dimension;
      for (int i = 0; i < d; i++) {
        sum = 0.0;
        for (int j = 0; j < d; j++) {
          sum += fabs(local_p->M->dense[i + j * d]);
        }
        m_row_norm = max(sum, m_row_norm);
      }
      // to be updated
      numerics_printf_verbose(2,
                              "rolling_friction_3d_onecone_nonsmooth_newton_initialize : "
                              "cone = %i, rho[0] = %4.2e\t,"
                              "||M||^-1 = %4.2e, ||M||_row^-1 = %4.2e ",
                              cone, rho[0], 1.0 / NM_norm_inf(local_p->M), 1.0 / m_row_norm);
    }
    numerics_printf(
        "rolling_friction_3d_onecone_nonsmooth_newton_initialize"
        " Avg. rho value = %e\t",
        avg_rho / (double)nc);
  }
  rolling_friction_3d_local_problem_free(local_p, main_problem);
}

static void rolling_friction_3d_free(RollingFrictionContactProblem* problem,
                                     RollingFrictionContactProblem* localproblem,
                                     SolverOptions* localsolver_options) {
  F = NULL;
  jacobianF = NULL;
  free(localsolver_options->dWork);
  localsolver_options->dWork = NULL;
}

int rolling_friction_3d_onecone_nonsmooth_Newton_solvers_initialize(
    RollingFrictionContactProblem* problem, RollingFrictionContactProblem* localproblem,
    SolverOptions* localsolver_options) {
  /* Initialize solver (Connect F and its jacobian, set local size ...) according to the chosen
   * formulation. */

  if (localsolver_options->solverId == SICONOS_ROLLING_FRICTION_3D_ONECONTACT_NSN) {
    rolling_friction_3d_onecone_nonsmooth_newton_initialize(problem, localsolver_options);
  } else {
    return numerics_error("rolling_friction_3d_onecone_nonsmooth_Newton_solvers_initialize",
                          "Unknown formulation type.");
  }
  return 0;
}

int rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve(
    RollingFrictionContactProblem* localproblem, double* r_local, SolverOptions* options) {
  /* numerics_printf_verbose( */
  /*     2, "--------------- rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve starts
   * for cone %i",
   */
  /*     options->iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]); */

  int info = 1;

  /*  check trivial solution */

  double* q = localproblem->q;
  if (q[0] > -DBL_EPSILON) {
    for (int i = 0; i < localproblem->dimension; i++) r_local[i] = 0.0;
    numerics_printf_verbose(
        2, "rolling_friction_3d_nsn  take off, trivial solution reaction = 0, velocity = q.");
    info = 0;
    SET_SOLVER_ITER_DONE(options, 0);
    SET_SOLVER_RESIDUAL(options, 0.0);
    /* numerics_printf_verbose( */
    /*     2, "--------------- rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve
     * ends"); */
    return info;
  }
  // to be updated
  if (options->solverId == SICONOS_ROLLING_FRICTION_3D_ONECONTACT_NSN) {
    info = rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve_direct(localproblem,
                                                                             r_local, options);
  } else {
    info = nonSmoothDirectNewton(Fsize, r_local, &F, &jacobianF, options);
  }
  if (info > 0) {
    if (verbose > 0) {
      if (SOLVER_MAX_ITER(options) == SOLVER_ITER_DONE(options)) {
        numerics_printf_verbose(
            2, "rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve",
            "reached max. number of iterations (%i) for cone %i. Residual = %12.8e",
            SOLVER_MAX_ITER(options), SOLVER_CURRENT_BLOCK(options), SOLVER_RESIDUAL(options));
      } else {
        numerics_printf_verbose(2,
                                "rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve",
                                "no convergence for cone %i with error = %12.8e",
                                SOLVER_CURRENT_BLOCK(options), SOLVER_RESIDUAL(options));
      }
      /* note : exit on failure should be done in DefaultCheckSolverOutput */
    }
  }
  /* the Newton steps stop on their internal residual; the reported residual is the error of
     the local problem, computed only when the caller reads it (-1 otherwise) */
  SET_SOLVER_RESIDUAL(
      options, natural_map_error_local_residual_requested(options)
                   ? rolling_friction_3d_compute_local_error(localproblem, r_local, options)
                   : -1.0);
  /* numerics_printf_verbose(2, */
  /*                         "---------------
   * rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve ends"); */
  return info;
  /*  (*postSolver)(cone,reaction); */
}

void rolling_friction_3d_onecone_nonsmooth_Newton_solvers_free(
    RollingFrictionContactProblem* problem, RollingFrictionContactProblem* localproblem,
    SolverOptions* localsolver_options) {
  F = NULL;
  jacobianF = NULL;
  if (localsolver_options->solverId == SICONOS_ROLLING_FRICTION_3D_ONECONTACT_NSN) {
    rolling_friction_3d_free(problem, localproblem, localsolver_options);
  }
}

void rolling_friction_3d_onecone_nonsmooth_Newton_solvers_computeError(int n, double* velocity,
                                                                       double* reaction,
                                                                       double* error) {}

void rolling_friction_3d_onecone_nonsmooth_Newton_update(
    int cone, RollingFrictionContactProblem* problem,
    RollingFrictionContactProblem* localproblem, double* reaction, SolverOptions* options) {
  /* Build a local problem for a specific cone
     reaction corresponds to the global vector (size n) of the global problem.
  */
  /* Call the update function which depends on the storage for MGlobal/MBGlobal */
  /* Build a local problem for a specific cone
   reaction corresponds to the global vector (size n) of the global problem.
  */

  /* The part of MGlobal which corresponds to the current block is copied into MLocal */
  rolling_friction_3d_local_problem_fill_M(problem, localproblem, cone);

  /****  Computation of qLocal = qBlock + sum over a row of blocks in MGlobal of the products
     MLocal.reactionBlock, excluding the block corresponding to the current cone. ****/
  rolling_friction_3d_local_problem_compute_q(problem, localproblem, reaction, cone);

  /*  coefficient for current block*/
  localproblem->mu[0] = problem->mu[cone];
  localproblem->mu_r[0] = problem->mu_r[cone];
  if (problem->dimension == 6) localproblem->mu_s[0] = problem->mu_s[cone];
}

/* Goldstein-Price line search on the merit function q(t) = |F(r + t dR)|^2 / 2 along the
 * Newton direction dR, -(A W + B) dR = F (minus_AWplusB), as line_search_gp of
 * fc3d_onecontact_nonsmooth_Newton_solvers.c (SICONOS_FRICTION_3D_NSN_LINESEARCH =
 * GOLDSTEINPRICE). t_opt holds the first trial step and returns the accepted one.
 * \return 0 on success, -1 if the step was not accepted in LSitermax trials (t_opt then holds
 * the last trial) or if dR is not a descent direction (t_opt unchanged) */
static int line_search_gp(RollingFrictionContactProblem* localproblem, double* t_opt,
                          const double* r_local, const double* dR, double* rho, int LSitermax,
                          const double* F0, const double* minus_AWplusB) {
  const int d = localproblem->dimension;
  const double mu = localproblem->mu[0];
  const double mu_r = localproblem->mu_r[0];
  const double mu_s = (d == 6) ? localproblem->mu_s[0] : 0.0;
  const double* qLocal = localproblem->q;
  const double* MLocal = localproblem->M->dense;
  const double inf = 1e20;
  const double m1 = 0.1, m2 = 0.9;
  double alpha = *t_opt, alphamin = 0.0, alphamax = inf;

  /* q(0) and q'(0) = F . (A W + B) dR */
  double q0 = 0.0;
  for (int i = 0; i < d; i++) q0 += F0[i] * F0[i];
  q0 *= 0.5;
  double JdR[6] = {0., 0., 0., 0., 0., 0.};
  rfc3d_dense_mv_add(d, minus_AWplusB, dR, JdR);
  double dqdt0 = 0.0;
  for (int i = 0; i < d; i++) dqdt0 -= F0[i] * JdR[i];
  if (!(dqdt0 < 0.0)) return -1;

  double tmp[6], v_local[6], F[6];
  for (int iter = 0; iter < LSitermax; iter++) {
    for (int i = 0; i < d; i++) tmp[i] = r_local[i] + alpha * dR[i];
    for (int i = 0; i < d; i++) v_local[i] = qLocal[i];
    rfc3d_dense_mv_add(d, MLocal, tmp, v_local);
    natural_map(d, tmp, v_local, mu, mu_r, mu_s, rho, F, NULL, NULL);
    double q = 0.0;
    for (int i = 0; i < d; i++) q += F[i] * F[i];
    q *= 0.5;
    double slope = (q - q0) / alpha;
    int C1 = (slope >= m2 * dqdt0);
    int C2 = (slope <= m1 * dqdt0);
    if (C1 && C2) {
      *t_opt = alpha;
      numerics_printf_verbose(
          2, "-- rolling line_search_gp success number of iteration = %i  alpha = %.10e", iter,
          alpha);
      return 0;
    } else if (!C1)
      alphamin = alpha; /* too small */
    else
      alphamax = alpha; /* too big */
    alpha = (alphamax < inf) ? 0.5 * (alphamin + alphamax) : 10 * alpha;
  }
  *t_opt = alpha;
  return -1;
}

int rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve_direct(
    RollingFrictionContactProblem* localproblem, double* r_local, SolverOptions* options) {
  int* iparam = options->iparam;
  // double* dparam = options->dparam;
  /* numerics_printf_verbose( */
  /*     2, "--------------- rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve_direct
   * starts"); */

  /* 5 (rolling friction) or 6 (rolling and spinning friction) */
  const int d = localproblem->dimension;
  double mu = localproblem->mu[0];
  double mu_r = localproblem->mu_r[0];
  double mu_s = (d == 6) ? localproblem->mu_s[0] : 0.0;
  double* qLocal = localproblem->q;
  double smin = natural_map_error_local_smin(options);

  double* MLocal = localproblem->M->dense;

  /* store the increment */
  double dR[6] = {0., 0., 0., 0., 0., 0.};
  /* store the value fo the function */
  double F[6] = {0., 0., 0., 0., 0., 0.};
  /* Store the (sub)-gradient of the function */
  double A[36] = {0.};
  double B[36] = {0.};
  /* Value of AW+B */
  double AWplusB[36] = {0.};

  /* retrieve value of rho */
  double* rho = &options->dWork[iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER]];

  /* compute the velocity */
  double v_local[6] = {0., 0., 0., 0., 0., 0.};
  for (int i = 0; i < d; i++) v_local[i] = qLocal[i];
  rfc3d_dense_mv_add(d, MLocal, r_local, v_local);

  int itermax = SOLVER_MAX_ITER(options);
  /* damped Newton (Goldstein-Price line search) on option, as FC3D ONECONTACT_NSN_GP */
  const int with_line_search = iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH] ==
                               SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE;
  const int LSitermax = iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER];

  /* Newton iteration */
  int inew = 0;
  // int info_solv5x5;

  /* compute first residue */
  natural_map(d, r_local, v_local, mu, mu_r, mu_s, rho, F, NULL, NULL);

  double residual_old = natural_map_error_newton_residual(
      d, F, r_local, v_local, qLocal, rho, 0, desaxce_shift(d, v_local, mu, mu_r, mu_s), smin);

  SET_SOLVER_RESIDUAL(options, residual_old);

  // double error = rolling_friction_3d_compute_local_error(localproblem, R);
  // printf("New local error = %e\n", error);
  if (iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER] == 0)
    numerics_printf_verbose(2, "%-12s %-6s %-4s %-12s %-12s %-12s %-12s",
                            "rolling_friction_3d_nsn", "cone", "it", "|dR|", "residu", "error",
                            "tol");
  numerics_printf_verbose(
      2, "%-12s %-6d %-4d %-12.4e %-12.4e %-12.4e %-12.4e", "rolling_friction_3d_nsn",
      iparam[SICONOS_FRICTION_3D_CURRENT_CONTACT_NUMBER], inew, norm_d(d, dR),
      SOLVER_RESIDUAL(options),
      (verbose >= 2) ? rolling_friction_3d_compute_local_error(localproblem, r_local, options)
                     : 0.0,
      SOLVER_TOL(options));
  if (SOLVER_RESIDUAL(options) < SOLVER_TOL(options)) {
    SET_SOLVER_ITER_DONE(options, inew);
    return 0;
  }

  for (inew = 1; inew < itermax; ++inew) {
    /* Update function and gradient */
    natural_map(d, r_local, v_local, mu, mu_r, mu_s, rho, F, A, B);
    /* compute -(A MLocal +B) */
    rfc3d_dense_mm(d, A, MLocal, AWplusB);
    for (int i = 0; i < d * d; i++) AWplusB[i] = -(B[i] + AWplusB[i]);

    /* Solve the linear system: a singular -(A W + B) stops the local solve with the current
       reaction (its failure left dR = F, added to r_local, before 2026-12-28) */
    for (int i = 0; i < d; i++) dR[i] = F[i];
    if (rfc3d_dense_solve(d, AWplusB, dR)) {
      numerics_printf_verbose(2, "%-12s singular Newton matrix cone %-6d %-4d",
                              "rolling_friction_3d_nsn", SOLVER_CURRENT_BLOCK(options), inew);
      SET_SOLVER_ITER_DONE(options, inew);
      return 1;
    }
    double t = 1.0;
    if (with_line_search)
      line_search_gp(localproblem, &t, r_local, dR, rho, LSitermax, F, AWplusB);
    if (t != 1.0)
      for (int i = 0; i < d; i++) dR[i] *= t;
    double r_backup[6];
    for (int i = 0; i < d; i++) r_backup[i] = r_local[i];

    /* update iterates */
    for (int i = 0; i < d; i++) r_local[i] += dR[i];

    /* compute new residue */
    for (int i = 0; i < d; i++) v_local[i] = qLocal[i];
    rfc3d_dense_mv_add(d, MLocal, r_local, v_local);
    natural_map(d, r_local, v_local, mu, mu_r, mu_s, rho, F, NULL, NULL);

    residual_old = SOLVER_RESIDUAL(options);
    double residual =
        natural_map_error_newton_residual(d, F, r_local, v_local, qLocal, rho, 0,
                                          desaxce_shift(d, v_local, mu, mu_r, mu_s), smin);
    if (!isfinite(residual)) {
      /* non-finite step: back to the previous reaction, the local solve stops */
      for (int i = 0; i < d; i++) r_local[i] = r_backup[i];
      numerics_printf_verbose(2, "%-12s non-finite residual cone %-6d %-4d",
                              "rolling_friction_3d_nsn", SOLVER_CURRENT_BLOCK(options), inew);
      SET_SOLVER_ITER_DONE(options, inew);
      return 1;
    }
    SET_SOLVER_RESIDUAL(options, residual);

    numerics_printf_verbose(
        2, "%-12s %-6d %-4d %-12.4e %-12.4e %-12.4e %-12.4e", "rolling_friction_3d_nsn",
        SOLVER_CURRENT_BLOCK(options), inew, norm_d(d, dR), SOLVER_RESIDUAL(options),
        (verbose >= 2)
            ? rolling_friction_3d_compute_local_error(localproblem, r_local, options)
            : 0.0,
        SOLVER_TOL(options));

    if (SOLVER_RESIDUAL(options) < SOLVER_TOL(options)) {
      SET_SOLVER_ITER_DONE(options, inew);
      return 0;
    }
    if (fabs(SOLVER_RESIDUAL(options) - residual_old) < DBL_EPSILON) {
      SET_SOLVER_ITER_DONE(options, inew);
      numerics_printf_verbose(2,
                              "%-12s no further progress.  %-6d %-4d  residual-residual-old = "
                              " %-12.4e  |dr| = %-12.4e",
                              "rolling_friction_3d_nsn", SOLVER_CURRENT_BLOCK(options), inew,
                              fabs(SOLVER_RESIDUAL(options) - residual_old), norm_d(d, dR));
      return 1;
    }
    /* if (sqrt(fmax(0.,rel_error_2)) < DBL_EPSILON) { */
    /*     SET_SOLVER_ITER_DONE(options, inew); */
    /* 	numerics_printf_verbose(2, "%-12s no further progress cone   %-6d %-4d  |dr| =%-12.4e",
     * "rolling_friction_3d_nsn", */
    /*                         SOLVER_CURRENT_BLOCK(options), inew, */
    /*                         sqrt(fmax(0,rel_error_2))); */

    /*   return 1; */
    /* } */
  }  // End of the Newton iteration
  SET_SOLVER_ITER_DONE(options, inew);
  return 1;
}

void rolling_friction_3d_onecone_nsn_set_default(SolverOptions* options) {
  /* Value of rho parameter */
  options->dparam[SICONOS_FRICTION_3D_NSN_RHO] = 1.0;

  /* full Newton steps; GOLDSTEINPRICE: damped steps (line search of at most
     LINESEARCH_MAX_ITER trials), as FC3D ONECONTACT_NSN_GP */
  options->iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH] = SICONOS_FRICTION_3D_NSN_LINESEARCH_NO;
  options->iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH_MAX_ITER] = 10;

  options->iparam[SICONOS_FRICTION_3D_NSN_RHO_STRATEGY] =
      SICONOS_FRICTION_3D_NSN_FORMULATION_RHO_STRATEGY_SPECTRAL_NORM;

  /* Choice of formulation */
  options->iparam[SICONOS_FRICTION_3D_NSN_FORMULATION] =
      SICONOS_FRICTION_3D_NSN_FORMULATION_NATURALMAP;
}

static int oc_nsn_init_wrap(void* problem, SolverOptions* options) {
  (void)problem;
  (void)options;
  /* this initialize is called when the onde contact solver is called directly by the driver */
  rolling_friction_3d_onecone_nonsmooth_newton_initialize(problem, options);
  return NUMERICS_OK;
}

static int oc_nsn_solve_wrap(void* problem, double* reaction, double* velocity,
                             SolverOptions* options) {
  int info = NUMERICS_OK;
  /* called directly by a driver: the caller reads the residual */
  natural_map_error_request_local_residual(options, 1);
  rolling_friction_3d_onecone_nonsmooth_Newton_solvers_solve(
      (RollingFrictionContactProblem*)problem, reaction, options);
  return info;
}

/* ===========================================================================
 * Solver Registration for Local/One-Contact Solvers
 * ===========================================================================
 * These are local solvers used within NSGS for single contact problems.
 */

#include "solver_registry.h"

REGISTER_SOLVER(SICONOS_ROLLING_FRICTION_3D_ONECONTACT_NSN, "ONECONE_RFC3D_NSN",
                "One-contact nonsmooth Newton solver", oc_nsn_init_wrap, oc_nsn_solve_wrap,
                NULL, NULL, rolling_friction_3d_onecone_nsn_set_default, /* set_default */
                10, 1e-12, 1); /* is_local_solver=1 */
