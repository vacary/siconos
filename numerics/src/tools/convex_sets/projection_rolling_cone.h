// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef projection_rolling_cone_H
#define projection_rolling_cone_H

/*!\file projection_rolling_cone.h
  \brief Euclidean projection on rolling friction cones and its Jacobian.

  Rolling friction cone in \f$ \mathbb{R}^5 \f$ (3D: normal, 2 tangential, 2 rolling
  components) or \f$ \mathbb{R}^3 \f$ (2D: normal, tangential, rolling):
  \f$ K = \{ r \mid \|r_T\| \leq \mu r_N, \|r_R\| \leq \mu_r r_N \} \f$.

  Rolling and spinning friction cone in \f$ \mathbb{R}^6 \f$ (3D, the sixth component is
  the moment around the normal):
  \f$ K = \{ r \mid \|r_T\| \leq \mu r_N, \|r_R\| \leq \mu_r r_N, |r_S| \leq \mu_s r_N
  \} \f$.

  Both are cones of several blocks sharing the normal component,
  \f$ K = \{ x \mid \|x_b\| \leq c_b x_N, b = 1 \dots k \} \f$, whose projection is computed
  by shared_normal_cones_projection (docs/devel/FRICTION_CONTACT.md#spinning-friction): for
  a point outside \f$ K \f$ and its polar cone, the projected normal component is the root
  \f$ t > 0 \f$ of the strictly increasing, piecewise linear equation
  \f$ t = x_N + \sum_b c_b (\|x_b\| - c_b t)_+ \f$, i.e.
  \f$ t = (x_N + \sum_{b \in A} c_b \|x_b\|) / (1 + \sum_{b \in A} c_b^2) \f$ with the active
  blocks \f$ A = \{ b \mid \|x_b\| > c_b t \} \f$ found by sorting the breakpoints
  \f$ \|x_b\| / c_b \f$; the active blocks are scaled radially to \f$ \|x_b\| = c_b t \f$,
  the others are unchanged. A block of coefficient \f$ c_b = 0 \f$ is projected to 0.
*/

/** largest number of blocks of shared_normal_cones_projection */
#define SHARED_NORMAL_CONES_MAX_BLOCKS 8
/** largest dimension of shared_normal_cones_projection */
#define SHARED_NORMAL_CONES_MAX_DIM 16

/** Status of shared_normal_cones_projection: the point was in the polar cone (result 0) */
#define SHARED_NORMAL_CONES_POLAR 0u
/** Status of shared_normal_cones_projection: the point was in the cone (unchanged) */
#define SHARED_NORMAL_CONES_INSIDE 1u
/** Status of shared_normal_cones_projection on the boundary: SHARED_NORMAL_CONES_BOUNDARY +
    the bit mask of the active blocks (bit b for block b) */
#define SHARED_NORMAL_CONES_BOUNDARY 2u

/** Bits of the active blocks of the rolling and spinning cone in the boundary status
    (SHARED_NORMAL_CONES_BOUNDARY + mask) */
enum ROLLING_SPINNING_CONE_ACTIVE_BLOCK {
  ROLLING_SPINNING_CONE_ACTIVE_FRICTION = 1,
  ROLLING_SPINNING_CONE_ACTIVE_ROLLING = 2,
  ROLLING_SPINNING_CONE_ACTIVE_SPINNING = 4
};

/** Region of the space where the projected point was (return value of the projections) */
enum ROLLING_CONE_PROJECTION_STATUS {
  ROLLING_CONE_PROJECTION_POLAR,
  ROLLING_CONE_PROJECTION_INSIDE,
  ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION,
  ROLLING_CONE_PROJECTION_BOUNDARY_ROLLING,
  ROLLING_CONE_PROJECTION_BOUNDARY_FRICTION_ROLLING
};
#if defined(__cplusplus)
extern "C" {
#endif

/**
    rolling_cone_projection Projection on the second Order Cone in \f$ R^3 \f$, \f$ K
   \{ r, r_1 \geq 0, 0 \sqrt(r_2^2+r_3^2) \geq mu r_1, 0 \sqrt(r_3^2+r_4^2) \geq mu_r r_1  \}
   \f$

    \param[in,out] r the vector to be projected
    \param[in] mu the angle of the cone in reaction
    \param[in] mu_r the angle of the cone in moment
    \return the type of projection
*/
unsigned int rolling_cone_projection(double* r, double mu, double mur);

/**
   rolling_cone_projection Projection on the second Order Cone in \f$ R^3 \f$, \f$ K \{
   r, r_1 \geq 0, 0 \sqrt(r_2^2+r_3^2) \geq mu r_1, 0 \sqrt(r_3^2+r_4^2) \geq mu_r r_1  \} \f$

   \param[in,out] r the vector to be projected
   \param[in] mu the angle of the cone in reaction
   \param[in] mu_r the angle of the cone in moment
   \return the type of projection
*/
unsigned int rolling_cone_2d_projection(double* r, double mu, double mur);

/**
   rolling_cone_dual_projection: projection on the dual cone of the rolling cone,
   \f$ K^* = \{ u, u_1 \geq \mu \sqrt{u_2^2+u_3^2} + \mu_r \sqrt{u_4^2+u_5^2} \} \f$
   (the dual of the intersection of the two cones of rolling_cone_projection is the sum of
   their duals), computed by Moreau's decomposition \f$ P_{K^*}(u) = u + P_K(-u) \f$.

   \param[in,out] u the vector to be projected
   \param[in] mu the coefficient of the friction cone
   \param[in] mur the coefficient of the rolling cone
   \return the status of the projection in ROLLING_CONE_PROJECTION_STATUS: INSIDE when u is
   in \f$ K^* \f$, POLAR when u is in \f$ -K \f$ (result 0), otherwise the boundary
   reached by the projection of -u on K (FRICTION: the term in \f$ \mu \f$ is active
   for the dual, ...)
*/
unsigned rolling_cone_dual_projection(double* u, double mu, double mur);

void rolling_cone_projection_status_display(unsigned int status);

/**
   rolling_cone_projection_jacobian.
   Compute an element of the the subdifferential of the
   projection on the second Order Cone in \f$ R^5 \f$, \f$ K \{
   r, r_1 \geq 0, 0 \sqrt(r_2^2+r_3^2) \geq mu r_1, 0 \sqrt(r_3^2+r_4^2) \geq mu_r r_1  \} \f$

   \param[out] H an element of the the subdifferential
   \param[in] r the vector to be projected
   \param[in] mu the angle of the cone in reaction
   \param[in] mu_r the angle of the cone in moment
   \return the type of projection
*/

unsigned rolling_cone_projection_jacobian(double* H, double* r, double mu, double mur);

/** Projection on the cone of several blocks sharing the normal component (see the file
    documentation), in place.

    \param[in,out] x the vector: x[0] normal component, then the blocks one after the other
    \param nblocks number of blocks (at most SHARED_NORMAL_CONES_MAX_BLOCKS)
    \param sizes sizes of the blocks (1 + sum of the sizes at most
    SHARED_NORMAL_CONES_MAX_DIM)
    \param c coefficients of the blocks (\f$ c_b \geq 0 \f$)
    \return SHARED_NORMAL_CONES_POLAR, SHARED_NORMAL_CONES_INSIDE, or
    SHARED_NORMAL_CONES_BOUNDARY + the bit mask of the active blocks
*/
unsigned shared_normal_cones_projection(double* x, int nblocks, const int* sizes,
                                        const double* c);

/** An element of the generalized Jacobian of shared_normal_cones_projection, dense
    dim x dim (symmetric), with dim = 1 + sum of the sizes. On the boundary, for the active
    blocks of positive coefficient, \f$ D = 1 + \sum_{b \in A} c_b^2 \f$, \f$ s_b = x_b /
    \|x_b\| \f$: \f$ J_{NN} = 1/D \f$, \f$ J_{Nb} = c_b s_b^T / D \f$,
    \f$ J_{ab} = c_a c_b s_a s_b^T / D + \delta_{ab} (c_b t / \|x_b\|) (I - s_b s_b^T) \f$; the
    inactive blocks have the identity, the active blocks of coefficient 0 a zero block.

    \param[out] J the Jacobian
    \param x the point (not modified)
    \param nblocks number of blocks
    \param sizes sizes of the blocks
    \param c coefficients of the blocks
    \return the status of the projection of x (as shared_normal_cones_projection)
*/
unsigned shared_normal_cones_projection_jacobian(double* J, const double* x, int nblocks,
                                                 const int* sizes, const double* c);

/** Projection on the rolling and spinning friction cone in \f$ \mathbb{R}^6 \f$,
    \f$ \{ \|r_T\| \leq \mu r_N, \|r_R\| \leq \mu_r r_N, |r_S| \leq \mu_s r_N \} \f$, in place.

    \param[in,out] r the vector (r_N, r_T1, r_T2, r_R1, r_R2, r_S)
    \param mu friction coefficient
    \param mur rolling friction coefficient (a length)
    \param mus spinning friction coefficient (a length)
    \return as shared_normal_cones_projection, the bits of the boundary status in
    ::ROLLING_SPINNING_CONE_ACTIVE_BLOCK
*/
unsigned rolling_spinning_cone_projection(double* r, double mu, double mur, double mus);

/** Projection on the dual of the rolling and spinning friction cone,
    \f$ K^* = \{ u \mid u_N \geq \mu \|u_T\| + \mu_r \|u_R\| + \mu_s |u_S| \} \f$, by
    Moreau's decomposition \f$ P_{K^*}(u) = u + P_K(-u) \f$, in place.

    \param[in,out] u the vector
    \param mu friction coefficient
    \param mur rolling friction coefficient
    \param mus spinning friction coefficient
    \return SHARED_NORMAL_CONES_INSIDE when u is in \f$ K^* \f$, SHARED_NORMAL_CONES_POLAR
    when u is in \f$ -K \f$ (result 0), otherwise the boundary status of the projection of
    -u on K
*/
unsigned rolling_spinning_cone_dual_projection(double* u, double mu, double mur, double mus);

/** An element of the generalized Jacobian of rolling_spinning_cone_projection, dense 6x6.

    \param[out] H the Jacobian
    \param r the point (not modified)
    \param mu friction coefficient
    \param mur rolling friction coefficient
    \param mus spinning friction coefficient
    \return the status of the projection of r
*/
unsigned rolling_spinning_cone_projection_jacobian(double* H, const double* r, double mu,
                                                   double mur, double mus);

#if defined(__cplusplus)
}
#endif

#endif
