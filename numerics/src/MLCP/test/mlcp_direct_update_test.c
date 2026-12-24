// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* MLCP solvers called as the kernel calls them (problem given with M, storage 1).

   1. MLCP_DIRECT_ENUM over several calls with SICONOS_IPARAM_MLCP_UPDATE_REQUIRED and
      mlcp_driver_init before each call (kernel MLCP::solve), M changing between the calls:
      the stored complementarity configurations must be factorized with the current M (only
      the first one was; a configuration added with an older M passed the sign test with the
      solution of that M), and must survive the new work arrays of each mlcp_driver_init (they
      were allocated in them).
   2. MLCP_LCP_LEMKE on a problem with n != m: the problem of the caller is neither freed nor
      changed (mlcp_to_lcp freed it), u is computed (A, C, a were read in the problem, NULL
   with storage 1), the solver id is restored, and the A, B, C, D of
      mixedLinearComplementarity_fromMtoABCD have the right layout. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "MLCP_Solvers.h"
#include "MixedLinearComplementarityProblem.h"
#include "NonSmoothDrivers.h"
#include "NumericsMatrix.h"
#include "SolverOptions.h"
#include "mlcp_cst.h"

#define N_EQ 1
#define M_CP 2
#define SIZE (N_EQ + M_CP)

/* column-major (n + m) x (n + m): one equality, two complementarity rows */
static const double M1[SIZE * SIZE] = {2.0, -1.0, -1.0, 1.0, 2.0, 0.5, 1.0, 0.5, 2.0};

static MixedLinearComplementarityProblem* new_problem(double scale, const double* q) {
  MixedLinearComplementarityProblem* p = mixedLinearComplementarity_new();
  p->isStorageType1 = 1;
  p->n = N_EQ;
  p->m = M_CP;
  p->M = NM_create_with_data(NM_DENSE, SIZE, SIZE, calloc(SIZE * SIZE, sizeof(double)));
  for (int k = 0; k < SIZE * SIZE; k++) p->M->dense[k] = scale * M1[k];
  p->q = (double*)malloc(SIZE * sizeof(double));
  memcpy(p->q, q, SIZE * sizeof(double));
  return p;
}

/* reference solution by enumeration on a separate problem */
static int enum_solution(double scale, const double* q, double* z, double* w) {
  MixedLinearComplementarityProblem* p = new_problem(scale, q);
  SolverOptions* o = solver_options_create(SICONOS_MLCP_ENUM);
  mlcp_driver_init(p, o);
  int info = mlcp_driver(p, z, w, o);
  mlcp_driver_reset(p, o);
  solver_options_delete(o);
  mixedLinearComplementarity_free(p);
  return info;
}

static double max_diff(const double* a, const double* b) {
  double d = 0.0;
  for (int k = 0; k < SIZE; k++) d = fmax(d, fabs(a[k] - b[k]));
  return d;
}

static int test_direct_enum_update(void) {
  const double q1[SIZE] = {0.0, -1.0, 1.0};
  const double q2[SIZE] = {0.0, 1.0, -1.0};
  /* (scale of M, q) of the successive calls: two configurations, then M doubled */
  const double scales[3] = {1.0, 1.0, 2.0};
  const double* qs[3] = {q1, q2, q1};
  SolverOptions* o = solver_options_create(SICONOS_MLCP_DIRECT_ENUM);
  o->iparam[SICONOS_IPARAM_MLCP_UPDATE_REQUIRED] = 1;
  MixedLinearComplementarityProblem* p = new_problem(1.0, q1);
  int failed = 0;
  for (int call = 0; call < 3; call++) {
    for (int k = 0; k < SIZE * SIZE; k++) p->M->dense[k] = scales[call] * M1[k];
    memcpy(p->q, qs[call], SIZE * sizeof(double));
    double z[SIZE] = {0}, w[SIZE] = {0}, zr[SIZE] = {0}, wr[SIZE] = {0};
    mlcp_driver_init(p, o); /* as kernel MLCP::solve: new work arrays at each call */
    int info = mlcp_driver(p, z, w, o);
    int info_ref = enum_solution(scales[call], qs[call], zr, wr);
    double dz = max_diff(z, zr), dw = max_diff(w, wr);
    printf("DIRECT_ENUM call %d: info %d (ref %d), |z - z_ref| %.3e, |w - w_ref| %.3e\n", call,
           info, info_ref, dz, dw);
    if (info || info_ref || dz > 1e-10 || dw > 1e-10) failed = 1;
  }
  mlcp_driver_reset(p, o);
  solver_options_delete(o);
  mixedLinearComplementarity_free(p);
  return failed;
}

static int test_lcp_lemke_storage_1(void) {
  const double q[SIZE] = {0.5, -1.0, 1.0};
  MixedLinearComplementarityProblem* p = new_problem(1.0, q);
  double M_before[SIZE * SIZE];
  memcpy(M_before, p->M->dense, sizeof(M_before));
  int failed = 0;

  /* layout of A, B, C, D (C is n x m, D is m x n) */
  MixedLinearComplementarityProblem* abcd = mixedLinearComplementarity_fromMtoABCD(p);
  for (int i = 0; i < N_EQ; i++)
    for (int j = 0; j < M_CP; j++)
      if (abcd->C[i + j * N_EQ] != M1[i + (j + N_EQ) * SIZE]) failed = 1;
  for (int i = 0; i < M_CP; i++)
    for (int j = 0; j < N_EQ; j++)
      if (abcd->D[i + j * M_CP] != M1[i + N_EQ + j * SIZE]) failed = 1;
  mixedLinearComplementarity_free(abcd);
  if (failed)
    printf("LCP_LEMKE: wrong C or D layout in mixedLinearComplementarity_fromMtoABCD\n");

  SolverOptions* o = solver_options_create(SICONOS_MLCP_LCP_LEMKE);
  double z[SIZE] = {0}, w[SIZE] = {0}, zr[SIZE] = {0}, wr[SIZE] = {0};
  mlcp_driver_init(p, o);
  int info = mlcp_driver(p, z, w, o);
  int info_ref = enum_solution(1.0, q, zr, wr);
  double dz = max_diff(z, zr);
  printf("LCP_LEMKE: info %d (ref %d), |z - z_ref| %.3e, solver id %d\n", info, info_ref, dz,
         o->solverId);
  if (info || info_ref || dz > 1e-10) failed = 1;
  if (o->solverId != SICONOS_MLCP_LCP_LEMKE) failed = 1;
  if (p->n != N_EQ || p->m != M_CP || !p->isStorageType1 ||
      memcmp(M_before, p->M->dense, sizeof(M_before)))
    failed = 1;
  mlcp_driver_reset(p, o);
  solver_options_delete(o);
  mixedLinearComplementarity_free(p);
  return failed;
}

int main(void) {
  int failed = test_direct_enum_update();
  failed += test_lcp_lemke_storage_1();
  printf("mlcp_direct_update_test: %s\n", failed ? "FAILED" : "passed");
  return failed;
}
