// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* FC3D_ADMM on a non-symmetric W (fc3d_admm_asymmetric, constraint matrix A = [W; I]) given
   dense and given as an NM_SPARSE matrix whose CSC is the origin (as from python/scipy or
   NM_add): the iterates must be the same. Before 2026-12-24 the m x m CSC copied from W stayed
   the latest storage of A after the identity was appended to its triplet: the products with A
   used W alone (a different iteration, hidden by the final error computed with W). */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "CSparseMatrix.h"
#include "FrictionContactProblem.h"
#include "FrictionContact_options.h"
#include "NonSmoothDrivers.h"
#include "NumericsMatrix.h"
#include "NumericsSparseMatrix.h"
#include "SolverOptions.h"

#define NC 2
#define N (3 * NC)

static int solve(NumericsMatrix* W, double* r, double* u, int* iter) {
  double q[N] = {-1.0, 0.3, 0.0, -0.5, 0.0, 0.2};
  double mu[NC] = {0.3, 0.5};
  FrictionContactProblem* p = frictionContactProblem_new_with_data(3, NC, W, q, mu);
  SolverOptions* o = solver_options_create(SICONOS_FRICTION_3D_ADMM);
  o->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  o->iparam[SICONOS_IPARAM_MAX_ITER] = 20000;
  o->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] =
      SICONOS_FRICTION_3D_ADMM_CHECK_SYMMETRY;
  int info = fc3d_driver(p, r, u, o);
  *iter = o->iparam[SICONOS_IPARAM_ITER_DONE];
  solver_options_delete(o);
  free(p); /* W, q and mu belong to the caller */
  return info;
}

int main(void) {
  double* Wd = (double*)calloc(N * N, sizeof(double));
  for (int i = 0; i < N; i++) Wd[i + N * i] = 3.0 + 0.3 * i;
  Wd[0 + N * 1] = 0.6;
  Wd[1 + N * 0] = -0.2;
  Wd[3 + N * 0] = 0.4;
  Wd[0 + N * 3] = 0.1;
  Wd[4 + N * 2] = 0.3;
  NumericsMatrix* W_dense = NM_create_with_data(NM_DENSE, N, N, Wd);

  /* the same W, NM_SPARSE with only a CSC */
  CSparseMatrix* T = cs_spalloc(N, N, N * N, 1, 1);
  for (int j = 0; j < N; j++)
    for (int i = 0; i < N; i++)
      if (Wd[i + N * j] != 0.0) CSparseMatrix_entry(T, i, j, Wd[i + N * j]);
  NumericsMatrix* W_csc = NM_create(NM_SPARSE, N, N);
  numericsSparseMatrix(W_csc)->csc = cs_compress(T);
  cs_spfree(T);
  W_csc->sparse->origin = NSM_CSC;
  NSM_inc_version(W_csc->sparse, NSM_CSC);

  double r_dense[N] = {0}, u_dense[N] = {0}, r_csc[N] = {0}, u_csc[N] = {0};
  int iter_dense, iter_csc;
  int info_dense = solve(W_dense, r_dense, u_dense, &iter_dense);
  int info_csc = solve(W_csc, r_csc, u_csc, &iter_csc);
  double diff = 0.0;
  for (int k = 0; k < N; k++) diff = fmax(diff, fabs(r_dense[k] - r_csc[k]));
  printf("dense: info %d, %d iterations; csc: info %d, %d iterations; |r_dense - r_csc| %e\n",
         info_dense, iter_dense, info_csc, iter_csc, diff);

  NM_free(W_dense);
  NM_free(W_csc);
  int failed = info_dense || info_csc || iter_dense != iter_csc || diff > 1e-14;
  printf("fc3d_admm_asymmetric_csc_test: %s\n", failed ? "FAILED" : "passed");
  return failed;
}
