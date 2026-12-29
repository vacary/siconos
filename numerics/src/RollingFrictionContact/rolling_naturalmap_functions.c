// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "rolling_naturalmap_functions.h"

#include <assert.h>  // for assert
#include <math.h>    // for sqrt

#include "op5x5.h"  // for SET3, eig_3x3
#include "projection_rolling_cone.h"

/* #define DEBUG_NOCOLOR */
/* #define DEBUG_MESSAGES */
/* #define DEBUG_STDOUT */
#include "siconos_debug.h"  // for DEBUG_PRINTF

void rolling_friction_3D_computeNaturalMap(double R[5], double velocity[5], double mu,
                                           double mur, double Rho[1], double F[5],
                                           double A[25], double B[25]) {
  DEBUG_PRINT("rolling_friction_3D_computeNaturalMap\n");
  DEBUG_EXPR_WE(for (int i = 0; i < 5; i++) printf("R[%i]= %12.8e,\t velocity[%i]= %12.8e,\n",
                                                   i, R[i], i, velocity[i]););

  SET5(R);
  SET5(velocity);

  double RV[5]; /* = {0. , 0., 0.}; */
  double rho = *Rho;
  double normVT, normOmegaT;

  normVT = sqrt(*velocity1 * *velocity1 + *velocity2 * *velocity2);
  normOmegaT = sqrt(*velocity3 * *velocity3 + *velocity4 * *velocity4);

  RV[0] = *R0 - rho * (*velocity0 + mu * normVT + mur * normOmegaT);
  RV[1] = *R1 - rho * *velocity1;
  RV[2] = *R2 - rho * *velocity2;
  RV[3] = *R3 - rho * *velocity3;
  RV[4] = *R4 - rho * *velocity4;

  cpy5(RV, F);

  DEBUG_PRINTF("mu= %12.8e \n", mu);
  DEBUG_PRINTF("mur= %12.8e \n", mur);
  DEBUG_PRINTF("rho= %12.8e \n", rho);
  unsigned int where = rolling_cone_projection(F, mu, mur);
  // rolling_cone_projection_status_display(where);
  DEBUG_EXPR_WE(printf("projection F\n"); display5(F););

  F[0] = *R0 - F[0];
  F[1] = *R1 - F[1];
  F[2] = *R2 - F[2];
  F[3] = *R3 - F[3];
  F[4] = *R4 - F[4];

  DEBUG_EXPR_WE(display5(F););

  DEBUG_EXPR_WE(
      if (where == ROLLING_CONE_PROJECTION_POLAR) {
        printf("We are in the polar cone\n");
      } else if (where == ROLLING_CONE_PROJECTION_INSIDE) {
        printf("We are in the cone\n");
      } else printf("We are outside the cone and its polar\n"););
  if (A && B) {
    SET5X5(A);
    SET5X5(B);
    double s1, s2, s3, s4;
    if (where == ROLLING_CONE_PROJECTION_POLAR) {
      zero5x5(A00);
      eye5x5(B00);
    } else if (where == ROLLING_CONE_PROJECTION_INSIDE) {
      if (normVT <= 0.0) {
        s1 = 1.;
        s2 = 0.;
      } else {
        s1 = *velocity1 / normVT;
        s2 = *velocity2 / normVT;
      }
      if (normOmegaT <= 0.0) {
        s3 = 1.;
        s4 = 0.;
      } else {
        s3 = *velocity3 / normOmegaT;
        s4 = *velocity4 / normOmegaT;
      }
      DEBUG_PRINTF("normVT = %6.4e\t, s1 = %6.4e\t, s2 = %6.4e\n ", normVT, s1, s2);
      DEBUG_PRINTF("normOmegaT = %6.4e\t, s3 = %6.4e\t, s4 = %6.4e\n ", normOmegaT, s3, s4);
      zero5x5(A00);

      *A00 = rho;
      *A01 = rho * mu * s1;
      *A02 = rho * mu * s2;
      *A03 = rho * mur * s3;
      *A04 = rho * mur * s4;

      *A11 = rho;
      *A22 = rho;
      *A33 = rho;
      *A44 = rho;

      zero5x5(B00);
    } else {
      if (normVT <= 0.0) {
        s1 = 1.;
        s2 = 0.;
      } else {
        s1 = *velocity1 / normVT;
        s2 = *velocity2 / normVT;
      }
      if (normOmegaT <= 0.0) {
        s3 = 1.;
        s4 = 0.;
      } else {
        s3 = *velocity3 / normOmegaT;
        s4 = *velocity4 / normOmegaT;
      }
      DEBUG_PRINTF("normVT = %6.4e\t, s1 = %6.4e\t, s2 = %6.4e\n ", normVT, s1, s2);
      DEBUG_PRINTF("normOmegaT = %6.4e\t, s3 = %6.4e\t, s4 = %6.4e\n ", normOmegaT, s3, s4);

      double H[25];
      /* //zero5x5(H); */
      // unsigned int where2 =
      rolling_cone_projection_jacobian(H, RV, mu, mur);
      // printf("where2 ");rolling_cone_projection_status_display(where2);
      DEBUG_EXPR_WE(printf("H:"); display5x5(H););

      // A =  H * rho * (I+D)

      // B = rho * (I+D) we use B for storage
      zero5x5(B00);

      *B00 = rho;
      *B01 = rho * mu * s1;
      *B02 = rho * mu * s2;
      *B03 = rho * mur * s3;
      *B04 = rho * mur * s4;

      *B11 = rho;
      *B22 = rho;
      *B33 = rho;
      *B44 = rho;

      DEBUG_EXPR_WE(printf("rho * (I+D):"); display5x5(B00););
      mm5x5(H, B00, A00);
      // B = I - H
      eye5x5(B00);
      sub5x5(H, B00);
    }
    DEBUG_EXPR_WE(printf("B"); display5x5(B00););
    DEBUG_EXPR_WE(printf("A:"); display5x5(A00););
  }
}

void rolling_spinning_friction_3D_computeNaturalMap(const double reaction[6],
                                                    const double velocity[6], double mu,
                                                    double mur, double mus,
                                                    const double rho[1], double result[6],
                                                    double A[36], double B[36]) {
  const double r = *rho;
  const double* v = velocity;
  const double normVT = sqrt(v[1] * v[1] + v[2] * v[2]);
  const double normOmegaT = sqrt(v[3] * v[3] + v[4] * v[4]);
  double RV[6];
  RV[0] = reaction[0] - r * (v[0] + mu * normVT + mur * normOmegaT + mus * fabs(v[5]));
  for (int i = 1; i < 6; i++) RV[i] = reaction[i] - r * v[i];
  for (int i = 0; i < 6; i++) result[i] = RV[i];
  unsigned where = rolling_spinning_cone_projection(result, mu, mur, mus);
  for (int i = 0; i < 6; i++) result[i] = reaction[i] - result[i];
  if (!(A && B)) return;

  for (int i = 0; i < 36; i++) A[i] = B[i] = 0.0;
  if (where == SHARED_NORMAL_CONES_POLAR) {
    for (int i = 0; i < 6; i++) B[i + 6 * i] = 1.0;
    return;
  }
  /* rho (I + D): D = derivative of the shift, row 0, with the unit directions of v_T, v_R and
     the sign of v_S (the conventions of rolling_friction_3D_computeNaturalMap at 0) */
  double s[6] = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  if (normVT > 0.0) {
    s[1] = v[1] / normVT;
    s[2] = v[2] / normVT;
  }
  if (normOmegaT > 0.0) {
    s[3] = v[3] / normOmegaT;
    s[4] = v[4] / normOmegaT;
  }
  if (v[5] < 0.0) s[5] = -1.0;
  const double c[6] = {0.0, mu, mu, mur, mur, mus};
  double ID[36] = {0.0}; /* rho (I + D) */
  for (int i = 0; i < 6; i++) ID[i + 6 * i] = r;
  for (int j = 1; j < 6; j++) ID[0 + 6 * j] = r * c[j] * s[j];
  if (where == SHARED_NORMAL_CONES_INSIDE) {
    for (int i = 0; i < 36; i++) A[i] = ID[i];
    return;
  }
  double H[36];
  rolling_spinning_cone_projection_jacobian(H, RV, mu, mur, mus);
  /* A = H rho (I + D), B = I - H */
  for (int j = 0; j < 6; j++)
    for (int i = 0; i < 6; i++) {
      double sum = 0.0;
      for (int k = 0; k < 6; k++) sum += H[i + 6 * k] * ID[k + 6 * j];
      A[i + 6 * j] = sum;
      B[i + 6 * j] = ((i == j) ? 1.0 : 0.0) - H[i + 6 * j];
    }
}
