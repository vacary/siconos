// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <math.h>    // for fabs
#include <stdio.h>   // for printf, fclose, fopen, FILE
#include <stdlib.h>  // for malloc, free
#include <string.h>  // for memcmp

#include "NonSmoothDrivers.h"  // for soclcp_driver
#include "NumericsFwd.h"       // for SolverOptions
#include "NumericsMatrix.h"    // for NM_create, NM_to_dense
#include "NumericsVector.h"    // for NV_calloc
#include "SOCLCP_cst.h"        // for SICONOS_SOCLCP_NSGS, SICONOS_SOCLC...
#include "SecondOrderConeLinearComplementarityProblem.h"
#include "SolverOptions.h"         // for SolverOptions, solver_options_delete
#include "soclcp_test_function.h"  // for soclcp_test_function

/* NSGS with the regularized projection (rho > 0) on the NM_SPARSE_BLOCK M of the file: M is
   unchanged (rho was added to the diagonal blocks of M at each local update before
   2026-12-24) and the solution is the one of the plain projection */
static int test_regularized_projection_keeps_M(void) {
  SecondOrderConeLinearComplementarityProblem* problem =
      (SecondOrderConeLinearComplementarityProblem*)malloc(
          sizeof(SecondOrderConeLinearComplementarityProblem));
  int info = secondOrderConeLinearComplementarityProblem_newFromFilename(
      problem, "./data/Example1_SOCLCP_SBM.dat");
  if (info) return info;
  int n = problem->n;
  NumericsMatrix* M_before = NM_create_with_data(NM_DENSE, n, n, NV_calloc(n * n));
  NM_to_dense(problem->M, M_before);

  /* reference: plain projection */
  SolverOptions* options = solver_options_create(SICONOS_SOCLCP_NSGS);
  options->dparam[SICONOS_DPARAM_TOL] = 1e-14;
  solver_options_update_internal(options, 0, SICONOS_SOCLCP_ProjectionOnCone);
  double* r_ref = NV_calloc(n);
  double* v_ref = NV_calloc(n);
  int info_ref = soclcp_driver(problem, r_ref, v_ref, options);
  solver_options_delete(options);

  options = solver_options_create(SICONOS_SOCLCP_NSGS);
  options->dparam[SICONOS_DPARAM_TOL] = 1e-14;
  options->iparam[SICONOS_IPARAM_MAX_ITER] = 100000;
  /* SICONOS_SOCLCP_ProjectionOnConeWithRegularization is not registered (no options of its
     own): the options of the plain projection with its id, as soclcp_nsgs dispatches on it */
  solver_options_update_internal(options, 0, SICONOS_SOCLCP_ProjectionOnCone);
  options->internalSolvers[0]->solverId = SICONOS_SOCLCP_ProjectionOnConeWithRegularization;
  options->internalSolvers[0]->dparam[SICONOS_DPARAM_SOCLCP_PROJECTION_RHO] = 1.0;
  double* r = NV_calloc(n);
  double* v = NV_calloc(n);
  info = soclcp_driver(problem, r, v, options);

  NumericsMatrix* M_after = NM_create_with_data(NM_DENSE, n, n, NV_calloc(n * n));
  NM_to_dense(problem->M, M_after);
  int M_changed = memcmp(M_before->dense, M_after->dense, (size_t)(n * n) * sizeof(double));
  double dr = 0.0;
  for (int k = 0; k < n; k++) dr = fmax(dr, fabs(r[k] - r_ref[k]));
  printf("regularized projection: info %d (plain %d), M changed %d, |r - r_ref| %.3e\n", info,
         info_ref, M_changed, dr);
  if (info_ref || M_changed || dr > 1e-8) info = 1;

  free(r);
  free(v);
  free(r_ref);
  free(v_ref);
  NM_free(M_before);
  NM_free(M_after);
  solver_options_delete(options);
  freeSecondOrderConeLinearComplementarityProblem(problem);
  return info;
}

int main(void) {
  int info = 0;
  printf("Test on ./data/Example1_SOCLCP_SBM.dat\n");

  FILE* finput = fopen("./data/Example1_SOCLCP_SBM.dat", "r");
  SolverOptions* options = solver_options_create(SICONOS_SOCLCP_NSGS);
  /* the scaled natural-map error is relative, with a floor of order the machine precision:
     1e-16 (reachable with the former error divided by |q| + 1) is below it */
  options->dparam[SICONOS_DPARAM_TOL] = 1e-14;
  solver_options_update_internal(options, 0, SICONOS_SOCLCP_ProjectionOnCone);
  printf(" atroizeoieo zi e %d %d", options->solverId, options->internalSolvers[0]->solverId);
  info = soclcp_test_function(finput, options);

  solver_options_delete(options);
  options = NULL;

  fclose(finput);
  printf("\nEnd of test on ./data/Example1_SOCLCP_SBM.dat\n");
  info += test_regularized_projection_keeps_M();
  return info;
}
