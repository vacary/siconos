// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file RungeKutta.hpp
 *  \brief Runge-Kutta methods for second-order systems, without simulation
 */
#ifndef RungeKutta_H
#define RungeKutta_H

#include <algorithm>
#include <functional>
#include <vector>

#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

namespace siconos::simulation::runge_kutta {

/** Coefficients of a Runge-Kutta method with s stages (Butcher table) */
struct ButcherTable {
  /** coefficients of the stages, s x s */
  siconos::algebra::SiconosDenseMatrix a{};
  /** weights */
  siconos::algebra::SiconosVector b{};
  /** instants of the stages, in [0, 1] */
  siconos::algebra::SiconosVector c{};
  /** order of the method */
  int order{0};
  /** weights of the embedded method, used to estimate the error: same stages, other order.
   *  Empty: no estimate */
  siconos::algebra::SiconosVector b_embedded{};
  /** order of the embedded method */
  int embedded_order{0};

  /** \return true if the table gives an estimate of the error */
  bool hasErrorEstimate() const { return b_embedded.size() > 0; }

  /** \return p, such that the estimate is in \f$ h^{p+1} \f$: the smallest of the two orders
   */
  int estimateOrder() const { return std::min(order, embedded_order); }
};

/** \return the explicit midpoint method: 2 stages, order 2 */
ButcherTable explicitMidpoint();

/** \return the classical method: 4 stages, order 4 */
ButcherTable classicalRK4();

/** \return the pair of Fehlberg, RKF4(5): 6 stages. The step uses the method of order 4, the
 *  one of order 5 gives the estimate (E. Fehlberg, NASA TR R-315, 1969) */
ButcherTable fehlberg45();

/** \return the pair of Dormand and Prince, 5(4): 7 stages. The step uses the method of order
 *  5, the one of order 4 gives the estimate (J.R. Dormand, P.J. Prince, J. Comput. Appl. Math.
 *  6, 1980). The last stage is computed at the end of the step; it is not reused by the next
 *  one, since the user may modify the model between two steps. */
ButcherTable dormandPrince54();

/** Check the coefficients: sizes, explicit method (a strictly lower triangular), positive
 *  order, \f$ \sum_j a_{ij} = c_i \f$ and \f$ \sum_i b_i = 1 \f$. An exception if one of them
 *  does not hold. Same conditions for the embedded weights, if any. The orders themselves are
 *  not checked.
 *
 *  \param table the coefficients
 */
void checkExplicit(const ButcherTable& table);

/** Acceleration of the system: function (t, q, v, a) which computes a */
using Acceleration = std::function<void(double, const siconos::algebra::SiconosVector&,
                                        const siconos::algebra::SiconosVector&,
                                        Eigen::Ref<siconos::algebra::SiconosVector>)>;

/** Systems whose positions are not the integrals of the velocities, for example a quaternion
 * and an angular velocity: \f$ \dot q = T(q) v \f$. Both functions are empty if
 *  \f$ \dot q = v \f$. */
struct Coordinates {
  /** function (q, v, rate) which computes the derivative of q, of the size of q */
  std::function<void(const siconos::algebra::SiconosVector&,
                     const siconos::algebra::SiconosVector&,
                     Eigen::Ref<siconos::algebra::SiconosVector>)>
      rate{};
  /** puts q exactly on its manifold (quaternion of norm 1), at each stage and at the end of
   * the step. The correction is of the order of the local error. */
  std::function<void(siconos::algebra::SiconosVector&)> normalize{};
};

/** Vectors of the stages, kept from step to step to avoid allocations */
struct Workspace {
  siconos::algebra::SiconosVector q{}, v{};
  /** derivatives of q: the velocities if \f$ \dot q = v \f$ */
  std::vector<siconos::algebra::SiconosVector> stage_rates{};
  std::vector<siconos::algebra::SiconosVector> stage_accelerations{};
};

/** One step of an explicit method for \f$ \dot q = v,\ \dot v = a(t, q, v) \f$, or for
 *  \f$ \dot q = T(q) v \f$ with Coordinates
 *
 *  \param table coefficients, see checkExplicit()
 *  \param acceleration the function a
 *  \param t beginning of the step
 *  \param h length of the step
 *  \param[in,out] q position, at the beginning then at the end of the step
 *  \param[in,out] v velocity, at the beginning then at the end of the step
 *  \param work vectors of the stages, resized if needed
 *  \param first_stage_known the first stage is already in work: same t, q and v as for the
 * last call, only h changes (rejected step)
 *  \param coordinates derivative of q, if it is not v
 */
void explicitStep(const ButcherTable& table, const Acceleration& acceleration, double t,
                  double h, siconos::algebra::SiconosVector& q,
                  siconos::algebra::SiconosVector& v, Workspace& work,
                  bool first_stage_known = false, const Coordinates& coordinates = {});

/** Estimate of the error of the last explicitStep(): difference between the results of the two
 *  methods of the table, \f$ h \sum_i (b_i - \hat b_i) k_i \f$.
 *
 *  \param table coefficients, with an embedded method
 *  \param h length of the step
 *  \param work vectors of the stages, filled by explicitStep()
 *  \param[out] q_error difference of the positions
 *  \param[out] v_error difference of the velocities
 */
void errorEstimate(const ButcherTable& table, double h, const Workspace& work,
                   siconos::algebra::SiconosVector& q_error,
                   siconos::algebra::SiconosVector& v_error);

}  // namespace siconos::simulation::runge_kutta
#endif  // RungeKutta_H
