// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "projection_rolling_cone.h"

#include "op5x5.h"  // for SET3, eig_3x3
                    //
#include <math.h>   // for sqrt
#include <stdio.h>  // for printf

#include "numerics_errors.h"

unsigned int rolling_cone_projection(double* r, double mu, double mur) {
  double normT = sqrt(r[1] * r[1] + r[2] * r[2]);
  double normMT = sqrt(r[3] * r[3] + r[4] * r[4]);
  /* hypot of libm is sure but really slow */
  /* double normT = hypot(r[1], r[2]); */
  /* double normMT = hypot(r[3], r[4]); */

  if (mu * normT + mur * normMT <= -r[0]) {
    r[0] = 0.0;
    r[1] = 0.0;
    r[2] = 0.0;
    r[3] = 0.0;
    r[4] = 0.0;
    return ROLLING_CONE_PROJECTION_POLAR;
  } else if ((normT <= mu * r[0]) && (normMT <= mur * r[0])) {
    return ROLLING_CONE_PROJECTION_INSIDE;
  } else {
    double mu2 = mu * mu;
    double mur2 = mur * mur;

    double trial_rn = (mu * normT + mur * normMT + r[0]) / (mur2 + mu2 + 1.0);
    if ((normT > mu * trial_rn) && (normMT > mur * trial_rn)) {
      r[0] = trial_rn;
      r[1] = mu * r[0] * r[1] / normT;
      r[2] = mu * r[0] * r[2] / normT;
      r[3] = mur * r[0] * r[3] / normMT;
      r[4] = mur * r[0] * r[4] / normMT;
      return ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING;
    }

    trial_rn = (mu * normT + r[0]) / (mu2 + 1.0);
    if ((normT > mu * trial_rn) && (normMT <= mur * trial_rn)) {
      r[0] = trial_rn;
      r[1] = mu * r[0] * r[1] / normT;
      r[2] = mu * r[0] * r[2] / normT;
      // r[3] = r[3] ;
      // r[4] = r[4] ;
      return ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION;
    }
    trial_rn = (mur * normMT + r[0]) / (mur2 + 1.0);
    if ((normT <= mu * trial_rn) && (normMT > mur * trial_rn)) {
      r[0] = trial_rn;
      // r[1] = r[1] ;
      // r[2] = r[2] ;
      r[3] = mur * r[0] * r[3] / normMT;
      r[4] = mur * r[0] * r[4] / normMT;
      return ROLLING_CONE_PROJECTION_BOUNDARY_ROLLING;
    } else
      return 20;
  }
}
unsigned int rolling_cone_2d_projection(double* r, double mu, double mur) {
  double normT = fabs(r[1]);
  double normMT = fabs(r[2]);

  if (mu * normT + mur * normMT <= -r[0]) {
    r[0] = 0.0;
    r[1] = 0.0;
    r[2] = 0.0;
    return ROLLING_CONE_PROJECTION_POLAR;
  } else if ((normT <= mu * r[0]) && (normMT <= mur * r[0])) {
    return ROLLING_CONE_PROJECTION_INSIDE;
  } else {
    double mu2 = mu * mu;
    double mur2 = mur * mur;

    double trial_rn = (mu * normT + mur * normMT + r[0]) / (mur2 + mu2 + 1.0);
    if ((normT > mu * trial_rn) && (normMT > mur * trial_rn)) {
      r[0] = trial_rn;
      r[1] = mu * r[0] * r[1] / normT;
      r[2] = mur * r[0] * r[2] / normMT;
      return ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING;
    }

    trial_rn = (mu * normT + r[0]) / (mu2 + 1.0);
    if ((normT > mu * trial_rn) && (normMT <= mur * trial_rn)) {
      r[0] = trial_rn;
      r[1] = mu * r[0] * r[1] / normT;
      // r[2] = r[2] ;
      return ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION;
    }
    trial_rn = (mur * normMT + r[0]) / (mur2 + 1.0);
    if ((normT <= mu * trial_rn) && (normMT > mur * trial_rn)) {
      r[0] = trial_rn;
      // r[1] = r[1] ;
      r[2] = mur * r[0] * r[2] / normMT;
      return ROLLING_CONE_PROJECTION_BOUNDARY_ROLLING;
    } else
      return 20;
  }
}
unsigned rolling_cone_dual_projection(double* u, double mu, double mur) {
  /* Moreau's decomposition: the polar cone of K* is -K, so u = P_{K*}(u) + P_{-K}(u) and
     P_{K*}(u) = u + P_K(-u). Before 2026-12-29 this function was an empty stub (u left
     unchanged), used by the [M; I] version of RFC3D_ADMM. */
  double v[5];
  for (int i = 0; i < 5; i++) v[i] = -u[i];
  unsigned status = rolling_cone_projection(v, mu, mur);
  for (int i = 0; i < 5; i++) u[i] += v[i];
  /* -u in the polar cone of K (P_K(-u) = 0): u in K*; -u in K: u in -K, the polar cone of K*
   */
  if (status == ROLLING_CONE_PROJECTION_POLAR) return ROLLING_CONE_PROJECTION_INSIDE;
  if (status == ROLLING_CONE_PROJECTION_INSIDE) {
    for (int i = 0; i < 5; i++) u[i] = 0.0; /* exact zero, not the round-off of u - u */
    return ROLLING_CONE_PROJECTION_POLAR;
  }
  return status;
}

void rolling_cone_projection_status_display(unsigned int status) {
  // printf("status = %u\n", status);
  if (status == ROLLING_CONE_PROJECTION_INSIDE) {
    printf("ROLLING_CONE_PROJECTION_INSIDE reaction was inside the cone\n");
  } else if (status == ROLLING_CONE_PROJECTION_POLAR) {
    printf("ROLLING_CONE_PROJECTION_POLAR reaction was inside the dual cone\n");
  } else if (status == ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION) {
    printf(
        "ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION reaction is projected on the friction "
        "cone\n");
  } else if (status == ROLLING_CONE_PROJECTION_BOUNDARY_ROLLING) {
    printf(
        "ROLLING_CONE_PROJECTION_BOUNDARY_ROLLING reaction is projected on the rolling "
        "cone\n");
  } else if (status == ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING) {
    printf(
        "ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING reaction is projected on the both "
        "cones\n");
  }
}
unsigned rolling_cone_projection_jacobian(double* H, double* r, double mu, double mur) {
  double normT = sqrt(r[1] * r[1] + r[2] * r[2]);
  double normMT = sqrt(r[3] * r[3] + r[4] * r[4]);
  if (mu * normT + mur * normMT <= -r[0]) {
    // printf("We are in the polar cone\n");
    zero5x5(H);
    return ROLLING_CONE_PROJECTION_POLAR;
  } else if ((normT <= mu * r[0]) && (normMT <= mur * r[0])) {
    eye5x5(H);
    // printf("We are in the cone\n");
    return ROLLING_CONE_PROJECTION_INSIDE;
  } else {
    double mu2 = mu * mu;
    double mur2 = mur * mur;
    // zero5x5(H);
    SET5X5(H);
    double a_1 = mu * normT + mur * normMT + r[0];
    double oneoveroneplusmu2 = 1. / (1. + mu2 + mur2);
    double trial_rn = a_1 * oneoveroneplusmu2;
    if ((normT > mu * trial_rn) && (normMT > mur * trial_rn)) {
      *H00 = 1. * oneoveroneplusmu2;
      double s1 = r[1] / normT;
      double s2 = r[2] / normT;

      double muoveroneplusmu2 = mu * oneoveroneplusmu2;
      *H01 = muoveroneplusmu2 * s1;
      *H02 = muoveroneplusmu2 * s2;

      double s3 = r[3] / normMT;
      double s4 = r[4] / normMT;
      double muroveroneplusmu2 = mur * oneoveroneplusmu2;
      *H03 = muroveroneplusmu2 * s3;
      *H04 = muroveroneplusmu2 * s4;

      *H10 = *H01;
      *H20 = *H02;
      *H30 = *H03;
      *H40 = *H04;

      double muoveroneplusmu2overnormT = muoveroneplusmu2 / normT;

      double a_2 = r[0] + mur * normMT;

      *H11 = muoveroneplusmu2overnormT * (-a_2 * s1 * s1 + a_1);
      *H12 = muoveroneplusmu2overnormT * (-a_2 * s1 * s2);
      *H13 = muoveroneplusmu2 * s1 * mur * s3;
      *H14 = muoveroneplusmu2 * s1 * mur * s4;

      *H21 = muoveroneplusmu2overnormT * (-a_2 * s1 * s2);
      *H22 = muoveroneplusmu2overnormT * (-a_2 * s2 * s2 + a_1);
      *H23 = muoveroneplusmu2 * s2 * mur * s3;
      *H24 = muoveroneplusmu2 * s2 * mur * s4;

      double muroveroneplusmu2overnormMT = muroveroneplusmu2 / normMT;

      double a_3 = r[0] + mu * normT;
      *H33 = muroveroneplusmu2overnormMT * (-a_3 * s3 * s3 + a_1);
      *H34 = muroveroneplusmu2overnormMT * (-a_3 * s3 * s4);
      *H31 = *H13;
      *H32 = *H23;
      *H43 = muroveroneplusmu2overnormMT * (-a_3 * s3 * s4);
      *H44 = muroveroneplusmu2overnormMT * (-a_3 * s4 * s4 + a_1);
      *H41 = *H14;
      *H42 = *H24;

      return ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING;
    }
    zero5x5(H00);
    double b_1 = r[0] + mu * normT;
    oneoveroneplusmu2 = 1. / (1. + mu2);

    trial_rn = b_1 * oneoveroneplusmu2;
    if ((normT > mu * trial_rn) && (normMT <= mur * trial_rn)) {
      *H00 = 1. * oneoveroneplusmu2;

      double s1 = r[1] / normT;
      double s2 = r[2] / normT;

      double muoveroneplusmu2 = mu * oneoveroneplusmu2;
      *H10 = muoveroneplusmu2 * s1;
      *H20 = muoveroneplusmu2 * s2;

      *H01 = *H10;
      *H02 = *H20;

      double muoveroneplusmu2overnormT = muoveroneplusmu2 / normT;

      *H11 = muoveroneplusmu2overnormT * (-r[0] * s1 * s1 + b_1);
      *H12 = muoveroneplusmu2overnormT * (-r[0] * s1 * s2);
      *H21 = muoveroneplusmu2overnormT * (-r[0] * s1 * s2);
      *H22 = muoveroneplusmu2overnormT * (-r[0] * s2 * s2 + b_1);

      *H33 = 1.;
      *H44 = 1.;

      return ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION;
    }

    double c_1 = mur * normMT + r[0];
    double oneoveroneplusmur2 = 1. / (1. + mur2);
    trial_rn = c_1 * oneoveroneplusmur2;

    if ((normT <= mu * trial_rn) && (normMT > mur * trial_rn)) {
      *H00 = 1. * oneoveroneplusmur2;

      double s3 = r[3] / normMT;
      double s4 = r[4] / normMT;
      double muroveroneplusmu2 = mur * oneoveroneplusmur2;

      *H30 = muroveroneplusmu2 * s3;
      *H40 = muroveroneplusmu2 * s4;

      *H03 = *H30;
      *H04 = *H40;

      double muroveroneplusmu2overnormMT = muroveroneplusmu2 / normMT;

      *H33 = muroveroneplusmu2overnormMT * (-r[0] * s3 * s3 + c_1);
      *H34 = muroveroneplusmu2overnormMT * (-r[0] * s3 * s4);
      *H43 = muroveroneplusmu2overnormMT * (-r[0] * s3 * s4);
      *H44 = muroveroneplusmu2overnormMT * (-r[0] * s4 * s4 + c_1);

      *H11 = 1.;
      *H22 = 1.;

      return ROLLING_CONE_PROJECTION_BOUNDARY_ROLLING;
    } else
      return 20;
  }
}

/* ===========================================================================
 * Cones of several blocks sharing the normal component (rolling and spinning)
 * =========================================================================== */

/* Active set of the projection of x: status, normal component t of the projection, norms n
   of the blocks and their offsets. On the boundary, active[b] = 1 for the active blocks. */
static unsigned shared_normal_cones_active_set(const double* x, int nblocks, const int* sizes,
                                               const double* c, double* n, int* offset,
                                               int* active, double* t) {
  int off = 1;
  double polar = 0.0;
  int inside = 1;
  for (int b = 0; b < nblocks; b++) {
    offset[b] = off;
    double n2 = 0.0;
    for (int k = 0; k < sizes[b]; k++) n2 += x[off + k] * x[off + k];
    n[b] = sqrt(n2);
    off += sizes[b];
    polar += c[b] * n[b];
    if (n[b] > c[b] * x[0]) inside = 0;
    active[b] = 0;
  }
  if (polar <= -x[0]) {
    *t = 0.0;
    return SHARED_NORMAL_CONES_POLAR;
  }
  if (inside) {
    *t = x[0];
    return SHARED_NORMAL_CONES_INSIDE;
  }
  /* blocks of positive coefficient and norm, sorted by decreasing breakpoint n_b / c_b; the
     blocks of coefficient 0 and positive norm are always active (projected to 0) */
  int order[SHARED_NORMAL_CONES_MAX_BLOCKS];
  double breakpoint[SHARED_NORMAL_CONES_MAX_BLOCKS];
  int m = 0;
  unsigned mask = 0;
  for (int b = 0; b < nblocks; b++) {
    if (c[b] > 0.0) {
      if (n[b] > 0.0) {
        const double bp = n[b] / c[b];
        int j = m++;
        while (j > 0 && breakpoint[j - 1] < bp) {
          breakpoint[j] = breakpoint[j - 1];
          order[j] = order[j - 1];
          j--;
        }
        breakpoint[j] = bp;
        order[j] = b;
      }
    } else if (n[b] > 0.0) {
      active[b] = 1;
      mask |= 1u << b;
    }
  }
  /* phi(t) = t - x_N - sum_b c_b (n_b - c_b t)_+ is strictly increasing: the root is above the
     breakpoint j iff phi(breakpoint[j]) <= 0, where only the first j blocks of the order
     contribute, phi = breakpoint[j] den_j - num_j. The first such j gives the active set and
     t = num_j / den_j. Comparing signs, and not t_j with the two breakpoints around it, keeps
     the choice right when breakpoints are equal up to round-off (a point on the boundary of
     several blocks: the strict test then failed for every j). */
  double num = x[0], den = 1.0;
  int j = 0;
  while (j < m && breakpoint[j] * den - num > 0.0) {
    const int b = order[j];
    num += c[b] * n[b];
    den += c[b] * c[b];
    j++;
  }
  *t = num / den;
  for (int a = 0; a < j; a++) {
    active[order[a]] = 1;
    mask |= 1u << order[a];
  }
  return SHARED_NORMAL_CONES_BOUNDARY + mask;
}

unsigned shared_normal_cones_projection(double* x, int nblocks, const int* sizes,
                                        const double* c) {
  double n[SHARED_NORMAL_CONES_MAX_BLOCKS], t;
  int offset[SHARED_NORMAL_CONES_MAX_BLOCKS], active[SHARED_NORMAL_CONES_MAX_BLOCKS];
  unsigned status =
      shared_normal_cones_active_set(x, nblocks, sizes, c, n, offset, active, &t);
  if (status == SHARED_NORMAL_CONES_INSIDE) return status;
  if (status == SHARED_NORMAL_CONES_POLAR) {
    int dim = 1;
    for (int b = 0; b < nblocks; b++) dim += sizes[b];
    for (int k = 0; k < dim; k++) x[k] = 0.0;
    return status;
  }
  x[0] = t;
  for (int b = 0; b < nblocks; b++) {
    if (!active[b]) continue;
    const double scale = (c[b] > 0.0) ? c[b] * t / n[b] : 0.0;
    for (int k = 0; k < sizes[b]; k++) x[offset[b] + k] *= scale;
  }
  return status;
}

unsigned shared_normal_cones_projection_jacobian(double* J, const double* x, int nblocks,
                                                 const int* sizes, const double* c) {
  double n[SHARED_NORMAL_CONES_MAX_BLOCKS], t;
  int offset[SHARED_NORMAL_CONES_MAX_BLOCKS], active[SHARED_NORMAL_CONES_MAX_BLOCKS];
  unsigned status =
      shared_normal_cones_active_set(x, nblocks, sizes, c, n, offset, active, &t);
  int dim = 1;
  for (int b = 0; b < nblocks; b++) dim += sizes[b];
  for (int k = 0; k < dim * dim; k++) J[k] = 0.0;
  if (status == SHARED_NORMAL_CONES_POLAR) return status;
  if (status == SHARED_NORMAL_CONES_INSIDE) {
    for (int k = 0; k < dim; k++) J[k + dim * k] = 1.0;
    return status;
  }
  /* g = (1, c_b s_b for the active blocks of positive coefficient, 0 elsewhere):
     J = g g^T / D + blocks (c_b t / n_b)(I - s_b s_b^T) + identity on the inactive blocks */
  double g[SHARED_NORMAL_CONES_MAX_DIM];
  double den = 1.0;
  for (int k = 0; k < dim; k++) g[k] = 0.0;
  g[0] = 1.0;
  for (int b = 0; b < nblocks; b++) {
    if (active[b] && c[b] > 0.0) {
      den += c[b] * c[b];
      for (int k = 0; k < sizes[b]; k++) g[offset[b] + k] = c[b] * x[offset[b] + k] / n[b];
    }
  }
  for (int col = 0; col < dim; col++)
    for (int row = 0; row < dim; row++) J[row + dim * col] = g[row] * g[col] / den;
  for (int b = 0; b < nblocks; b++) {
    const int o = offset[b];
    if (!active[b]) {
      for (int k = 0; k < sizes[b]; k++) J[(o + k) + dim * (o + k)] = 1.0;
    } else if (c[b] > 0.0) {
      const double a = c[b] * t / n[b];
      for (int k = 0; k < sizes[b]; k++)
        for (int l = 0; l < sizes[b]; l++) {
          const double sk = x[o + k] / n[b], sl = x[o + l] / n[b];
          J[(o + k) + dim * (o + l)] += a * ((k == l ? 1.0 : 0.0) - sk * sl);
        }
    }
  }
  return status;
}

static const int rolling_spinning_cone_sizes[3] = {2, 2, 1};

unsigned rolling_spinning_cone_projection(double* r, double mu, double mur, double mus) {
  const double c[3] = {mu, mur, mus};
  return shared_normal_cones_projection(r, 3, rolling_spinning_cone_sizes, c);
}

unsigned rolling_spinning_cone_dual_projection(double* u, double mu, double mur, double mus) {
  const double c[3] = {mu, mur, mus};
  double v[6];
  for (int i = 0; i < 6; i++) v[i] = -u[i];
  unsigned status = shared_normal_cones_projection(v, 3, rolling_spinning_cone_sizes, c);
  if (status == SHARED_NORMAL_CONES_POLAR) return SHARED_NORMAL_CONES_INSIDE;
  if (status == SHARED_NORMAL_CONES_INSIDE) {
    for (int i = 0; i < 6; i++) u[i] = 0.0;
    return SHARED_NORMAL_CONES_POLAR;
  }
  for (int i = 0; i < 6; i++) u[i] += v[i];
  return status;
}

unsigned rolling_spinning_cone_projection_jacobian(double* H, const double* r, double mu,
                                                   double mur, double mus) {
  const double c[3] = {mu, mur, mus};
  return shared_normal_cones_projection_jacobian(H, r, 3, rolling_spinning_cone_sizes, c);
}
