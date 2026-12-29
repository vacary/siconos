// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <assert.h>                   // for assert
#include <projection_ball.h>          // for ball_projection_jacobian
#include <projection_rolling_cone.h>  // for rolling_cone_projection_status_display
#include <projection_soc.h>           // for soc_dual_projection_3d
#include <stdio.h>                    // for printf
#include <stdlib.h>                   // for rand

#include "math.h"           // for sqrt
#include "siconos_debug.h"  // for DEBUG_EXPR

#ifdef DEBUG_MESSAGES
#include "NumericsVector.h"
#endif

static double orthogonality(double* reaction, double* reaction_ori) {
  double ortho = 0.0;
  for (int i = 0; i < 5; i++) {
    ortho += (reaction_ori[i] - reaction[i]) * (reaction[i]);
  }
  return ortho;
}

static double compute_diff(double* reaction, double* reaction_again) {
  double diff = 0.0;
  for (int i = 0; i < 5; i++) {
    diff += (reaction_again[i] - reaction[i]) * (reaction_again[i] - reaction[i]);
  }
  return sqrt(diff);
}

static int test_projection(double* reaction, double mu, double mur) {
  printf("################################ \n");
  printf("start test \n");
  printf("################################ \n");
  unsigned int status;
  unsigned int status_again;
  double reaction_ori[5];
  double reaction_again[5];
  double ortho = 0.0, diff = 0.0;
  DEBUG_EXPR(NV_display(reaction, 5););

  for (int i = 0; i < 5; i++) reaction_ori[i] = reaction[i];
  status = rolling_cone_projection(reaction, mu, mur);
  DEBUG_EXPR(NV_display(reaction, 5););
  rolling_cone_projection_status_display(status);
  ortho = orthogonality(reaction, reaction_ori);
  printf("ortho = %f\n", ortho);
  assert(ortho < 1e-14);

  for (int i = 0; i < 5; i++) reaction_again[i] = reaction[i];
  status_again = rolling_cone_projection(reaction_again, mu, mur);
  DEBUG_EXPR(NV_display(reaction_again, 5););
  rolling_cone_projection_status_display(status_again);
  diff = compute_diff(reaction, reaction_again);
  printf("diff = %f\n", diff);
  assert(diff < 1e-14);

  return status;
}
/* projection y of x on the dual cone K* = {u_N >= mu |u_T| + mur |u_R|}: y in K*, y - x in K
   (the polar cone of K* is -K), <y - x, y> = 0, idempotent; on (x_N, x_T, 0) it is the dual
   projection on the second order cone. Returns the number of failed checks. */
static int test_dual_projection(const double* x, double mu, double mur) {
  int info = 0;
  double y[5], d[5], z[5], tol = 1e-12;
  double nx = 0.0;
  for (int i = 0; i < 5; i++) {
    y[i] = x[i];
    nx += x[i] * x[i];
  }
  nx = sqrt(nx);
  rolling_cone_dual_projection(y, mu, mur);
  double yT = sqrt(y[1] * y[1] + y[2] * y[2]), yR = sqrt(y[3] * y[3] + y[4] * y[4]);
  if (y[0] < mu * yT + mur * yR - tol * nx) info++;
  for (int i = 0; i < 5; i++) d[i] = y[i] - x[i];
  double dT = sqrt(d[1] * d[1] + d[2] * d[2]), dR = sqrt(d[3] * d[3] + d[4] * d[4]);
  if (dT > mu * d[0] + tol * nx || dR > mur * d[0] + tol * nx) info++;
  double ortho = 0.0;
  for (int i = 0; i < 5; i++) ortho += d[i] * y[i];
  if (fabs(ortho) > tol * nx * nx) info++;
  for (int i = 0; i < 5; i++) z[i] = y[i];
  rolling_cone_dual_projection(z, mu, mur);
  for (int i = 0; i < 5; i++)
    if (fabs(z[i] - y[i]) > tol * nx) info++;
  double s[3] = {x[0], x[1], x[2]}, w[5] = {x[0], x[1], x[2], 0.0, 0.0};
  soc_dual_projection_3d(s, mu);
  rolling_cone_dual_projection(w, mu, mur);
  for (int i = 0; i < 3; i++)
    if (fabs(s[i] - w[i]) > tol * nx) info++;
  if (w[3] != 0.0 || w[4] != 0.0) info++;
  return info;
}

int main(void) {
  int info = 0;
  unsigned int status;
  double reaction[5];
  double mu = 1.0, mur = 1.0;

  reaction[0] = 1.0;
  reaction[1] = 0.0;
  reaction[2] = 0.0;
  reaction[3] = 0.0;
  reaction[4] = 0.0;

  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_INSIDE) {
    info += 1;
  }
  reaction[0] = -1.0;
  reaction[1] = 0.5;
  reaction[2] = 0.0;
  reaction[3] = 0.5;
  reaction[4] = 0.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_POLAR) {
    info += 1;
  }

  reaction[0] = 1.0;
  reaction[1] = 2.0;
  reaction[2] = 0.0;
  reaction[3] = 0.0;
  reaction[4] = 0.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION) {
    info += 1;
  }

  reaction[0] = 1.0;
  reaction[1] = 0.0;
  reaction[2] = 0.0;
  reaction[3] = 2.0;
  reaction[4] = 0.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_BOUNDARY_ROLLING) {
    info += 1;
  }

  reaction[0] = 1.0;
  reaction[1] = 2.0;
  reaction[2] = 0.0;
  reaction[3] = 2.0;
  reaction[4] = 0.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING) {
    info += 1;
  }

  reaction[0] = 1.0;
  reaction[1] = 2.0;
  reaction[2] = 1.0;
  reaction[3] = 2.0;
  reaction[4] = 1.0;
  status = test_projection(reaction, mu, mur);
  if (status != ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING) {
    info += 1;
  }

  /* zero radius: the projection on {0} is constant, its Jacobian is 0, also at x = 0 (it was
     I there, and the tangential block of the cylinder too) */
  {
    double x[3] = {0.0, 0.0, 0.0}, J[9];
    ball_projection_jacobian(J, x, 3, 0.0);
    for (int k = 0; k < 9; k++)
      if (J[k] != 0.0) info += 1;
    x[0] = 2.0;
    cylinder_projection_jacobian(J, x, 3, 0.0);
    for (int k = 0; k < 9; k++)
      if (J[k] != (k == 0 ? 1.0 : 0.0)) info += 1;
    /* positive radius, point inside: identity */
    x[0] = 0.0;
    ball_projection_jacobian(J, x, 3, 1.0);
    for (int k = 0; k < 9; k++)
      if (J[k] != ((k % 4 == 0) ? 1.0 : 0.0)) info += 1;
    printf("zero-radius ball/cylinder Jacobians: %s\n", info ? "wrong" : "ok");
  }

  /* dual projection: special points and random vectors (2026-12-29, the function was an empty
     stub before) */
  {
    int info_dual = 0;
    double mus[3] = {0.3, 1.0, 2.0}, murs[3] = {0.05, 0.5, 1.5};
    double special[4][5] = {{1.0, 0.0, 0.0, 0.0, 0.0},
                            {-1.0, 0.1, 0.0, 0.1, 0.0},
                            {0.0, 1.0, 0.5, 0.0, 0.0},
                            {0.0, 0.0, 0.0, 1.0, -2.0}};
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++) {
        for (int k = 0; k < 4; k++)
          info_dual += test_dual_projection(special[k], mus[a], murs[b]);
        srand(1);
        for (int k = 0; k < 1000; k++) {
          double x[5];
          for (int i = 0; i < 5; i++) x[i] = 2.0 * rand() / (double)RAND_MAX - 1.0;
          info_dual += test_dual_projection(x, mus[a], murs[b]);
        }
      }
    double inside[5] = {3.0, 1.0, 0.0, 1.0, 0.0}, polar[5] = {-3.0, 1.0, 0.0, 1.0, 0.0};
    if (rolling_cone_dual_projection(inside, 1.0, 1.0) != ROLLING_CONE_PROJECTION_INSIDE)
      info_dual++;
    if (rolling_cone_dual_projection(polar, 1.0, 1.0) != ROLLING_CONE_PROJECTION_POLAR)
      info_dual++;
    printf("rolling cone dual projection: %d failed checks\n", info_dual);
    info += info_dual;
  }

  return info;
}
