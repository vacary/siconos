// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file HybridFriction.hpp
  Linear and complementarity problems of HybridTimeStepping with Coulomb's friction in 2D
*/

#ifndef HybridFriction_H
#define HybridFriction_H

#include <vector>

#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

namespace siconos::simulation::hybrid {

/** State of a contact in a smooth part of the motion. Without friction (mu = 0), a closed
 *  contact is always sliding, with the direction 0. */
struct ContactState {
  enum class Mode { open, sticking, sliding };
  Mode mode{Mode::open};
  /** sign of the sliding velocity, constant during a step */
  double direction{0.};

  bool operator==(const ContactState&) const = default;
};

/** Accelerations and reactions of contacts in 2D.
 *
 *  All the vectors have two components for each contact, normal then tangential:
 *  \f$ w = W \lambda + b \f$ with \f$ W = G M^{-1} G^\top \f$ and b the accelerations of the
 *  contacts without reaction. In a given state, the constraints are
 *  - sticking: \f$ w_N = 0,\ w_T = 0 \f$;
 *  - sliding in the direction s: \f$ w_N = 0,\ \lambda_T = - \mu s \lambda_N \f$;
 *  - open: \f$ \lambda = 0 \f$.
 *
 *  They are linear equations \f$ P_R W P_C^\top x + P_R b = 0,\ \lambda = P_C^\top x \f$, with
 *  a matrix which is not symmetric if a contact slides with friction.
 */
struct FrictionProblem {
  siconos::algebra::SiconosDenseMatrix W{};
  siconos::algebra::SiconosVector b{};
  std::vector<double> mu{};
  /** scale of the accelerations, for the tolerances and the margins */
  double scale{0.};
};

/** Reactions for given states */
struct FrictionSolution {
  siconos::algebra::SiconosVector lambda{};
  /** smallest of \f$ \mu \lambda_N - |\lambda_T| \f$ (sticking) and \f$ \lambda_N \f$
   * (sliding), multiplied by W_NN / scale: < 0 if a contact must change its state. */
  double margin{0.};
  /** false if the equations have no solution: redundant contacts which do not agree */
  bool consistent{true};
  /** false if a contact slides with \f$ W_{NN} - \mu s W_{NT} \le 0 \f$ (paradox of
   *  Painleve): a larger reaction does not prevent the penetration */
  bool regular{true};
};

/** Reactions for given states. The contacts may be redundant: the solution is then the one of
 *  minimal norm if it is in the friction cones, another one which is in the cones if there is
 *  one (same accelerations), and the one of minimal norm otherwise.
 *
 *  \param problem data
 *  \param states state of each contact
 *  \return the reactions, zero for the open contacts
 */
FrictionSolution solveStates(const FrictionProblem& problem,
                             const std::vector<ContactState>& states);

/** Change of the velocities which puts the closed contacts exactly on their constraints, with
 *  reactions in the directions given by their states: a sliding contact gives friction.
 *
 *  \param W see FrictionProblem
 *  \param u velocities of the contacts
 *  \param mu friction coefficients
 *  \param states state of each contact
 *  \return the impulses
 */
siconos::algebra::SiconosVector projectVelocities(
    const siconos::algebra::SiconosDenseMatrix& W, const siconos::algebra::SiconosVector& u,
    const std::vector<double>& mu, const std::vector<ContactState>& states);

/** States of contacts with a zero gap and a zero normal velocity: Coulomb's law on the
 *  accelerations.
 *
 *  All the combinations are tried, those with the most sticking contacts first: when there are
 *  several solutions, the first one is taken. An exception if there is none (possible with
 *  friction), or with more than max_friction_contacts contacts.
 *
 *  \param problem data
 *  \param imposed for each contact, the direction of its sliding velocity, or 0 if this
 * velocity is zero: the contact may then stick, or slide in the direction of its acceleration
 *  \return state of each contact
 */
std::vector<ContactState> chooseStates(const FrictionProblem& problem,
                                       const std::vector<double>& imposed);

/** largest number of contacts in chooseStates(): \f$ 4^6 = 4096 \f$ combinations at most */
constexpr std::size_t max_friction_contacts = 6;

/** accelerations and multipliers below this value, relative to the accelerations of the
 *  contacts without reaction, are zero */
constexpr double acceleration_tolerance = 1e-10;

}  // namespace siconos::simulation::hybrid
#endif  // HybridFriction_H
