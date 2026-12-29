// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef ROLLING_FRICTION_naturalmap_functions_H
#define ROLLING_FRICTION_naturalmap_functions_H

/*!\file rolling_naturalmap_functions.h

  Typedef and functions declarations related to naturalmap map
  formulation for rolling friction contact problems.


 */
#if defined(__cplusplus)
extern "C" {
#endif

void rolling_friction_3D_computeNaturalMap(double reaction[5], double velocity[5], double mu,
                                           double mur, double rho[1], double result[5],
                                           double A[25], double B[25]);

/** Natural map of the rolling and spinning friction contact (dimension 6) and its
    generalized Jacobian: F = R - P_K(R - rho (v + (mu ||v_T|| + mu_r ||v_R|| + mu_s |v_S|)
    e_N)), K the rolling and spinning cone (rolling_spinning_cone_projection()). With A and B
    not NULL, dF = A dv + B dR (column-major 6x6): A = H rho (I + D), B = I - H, H the
    Jacobian of the projection and D the derivative of the De Saxce shift (row 0).
    \param reaction R (6)
    \param velocity v (6)
    \param mu friction coefficient
    \param mur rolling friction coefficient
    \param mus spinning friction coefficient
    \param rho the scaling rho
    \param[out] result F (6)
    \param[out] A 6x6 or NULL
    \param[out] B 6x6 or NULL */
void rolling_spinning_friction_3D_computeNaturalMap(const double reaction[6],
                                                    const double velocity[6], double mu,
                                                    double mur, double mus,
                                                    const double rho[1], double result[6],
                                                    double A[36], double B[36]);

#if defined(__cplusplus)
}
#endif

#endif
