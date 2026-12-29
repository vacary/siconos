// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef ROLLING_FRICTION_3D_LOCAL_DENSE_H
#define ROLLING_FRICTION_3D_LOCAL_DENSE_H

/*!\file rolling_friction_3d_local_dense.h

  Internal (not installed): dense helpers of the one-contact rolling friction solvers in
  dimension d = 5 (rolling friction) or d = 6 (rolling and spinning friction). Matrices are
  column-major d x d. For d = 5 they call the 5x5 routines of op5x5.h, so the results of the
  dimension-5 solvers do not change.
*/

#include <math.h>

#include "op5x5.h"

/** y += M x */
static inline void rfc3d_dense_mv_add(int d, const double* M, const double* x, double* y) {
  if (d == 5) {
    mvp5x5(M, x, y);
    return;
  }
  for (int j = 0; j < d; j++)
    for (int i = 0; i < d; i++) y[i] += M[i + j * d] * x[j];
}

/** C = A B */
static inline void rfc3d_dense_mm(int d, double* A, double* B, double* C) {
  if (d == 5) {
    mm5x5(A, B, C);
    return;
  }
  for (int j = 0; j < d; j++)
    for (int i = 0; i < d; i++) {
      double s = 0.0;
      for (int k = 0; k < d; k++) s += A[i + k * d] * B[k + j * d];
      C[i + j * d] = s;
    }
}

/** Solve M x = b in place (b <- x), Gaussian elimination with partial pivoting.
    \return 0, or the 1-based index of a zero pivot (|pivot| < 1e-16) */
static inline int rfc3d_dense_solve(int d, const double* M, double* b) {
  if (d == 5) return solve_5x5_gepp_for_loop(M, b);
  double A[36];
  for (int i = 0; i < d * d; ++i) A[i] = M[i];
  for (int i = 0; i < d; ++i) {
    int max_row = i;
    double max_val = fabs(A[i * d + i]);
    for (int k = i + 1; k < d; ++k)
      if (fabs(A[i * d + k]) > max_val) {
        max_val = fabs(A[i * d + k]);
        max_row = k;
      }
    if (max_val < 1e-16) return i + 1;
    if (max_row != i) {
      for (int j = 0; j < d; ++j) {
        double tmp = A[j * d + i];
        A[j * d + i] = A[j * d + max_row];
        A[j * d + max_row] = tmp;
      }
      double tmp = b[i];
      b[i] = b[max_row];
      b[max_row] = tmp;
    }
    for (int k = i + 1; k < d; ++k) {
      double factor = A[i * d + k] / A[i * d + i];
      for (int j = i; j < d; ++j) A[j * d + k] -= factor * A[j * d + i];
      b[k] -= factor * b[i];
    }
  }
  for (int i = d - 1; i >= 0; --i) {
    double sum = 0;
    for (int j = i + 1; j < d; ++j) sum += A[j * d + i] * b[j];
    b[i] = (b[i] - sum) / A[i * d + i];
  }
  return 0;
}

/** Largest eigenvalue of the symmetric part of M (d = 5: eigvals_sym5x5_for_loop; d = 6:
    power iteration, enough for the scaling rho = 1 / lambda_max of the local Newton) */
static inline double rfc3d_dense_lambda_max(int d, double* M) {
  if (d == 5) {
    double eigvals[5];
    eigvals_sym5x5_for_loop(M, eigvals);
    return eigvals[4];
  }
  double S[36], x[6], y[6], lambda = 0.0;
  for (int j = 0; j < d; j++)
    for (int i = 0; i < d; i++) S[i + j * d] = 0.5 * (M[i + j * d] + M[j + i * d]);
  for (int i = 0; i < d; i++) x[i] = 1.0 / sqrt((double)d);
  for (int it = 0; it < 200; it++) {
    for (int i = 0; i < d; i++) y[i] = 0.0;
    rfc3d_dense_mv_add(d, S, x, y);
    double ny = 0.0, rq = 0.0;
    for (int i = 0; i < d; i++) {
      ny += y[i] * y[i];
      rq += x[i] * y[i];
    }
    ny = sqrt(ny);
    if (!(ny > 0.0)) return 0.0;
    for (int i = 0; i < d; i++) x[i] = y[i] / ny;
    if (fabs(rq - lambda) <= 1e-12 * fabs(rq)) return rq;
    lambda = rq;
  }
  return lambda;
}

#endif
