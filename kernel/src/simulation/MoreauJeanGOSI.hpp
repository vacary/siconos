// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file  MoreauJeanGOSI.hpp */

#ifndef MoreauJeanGOSI_H
#define MoreauJeanGOSI_H

#include <limits>
#include <memory>

#include "MoreauJeanOSI.hpp"
#include "SiconosVector.hpp"

namespace siconos::integrators {

/**
    A global version of the MoreauJeanOSI integrator

    The impact laws (NewtonImpactNSL, NewtonImpactFrictionNSL) add to b the restitution term
    e y_k, the output at the beginning of the step. y_k is recomputed at the beginning of every
    step after the contact detection (TimeStepping::updateAndSwapAllOutput, after
    Simulation::updateInteractions): y_k = C v_k with the contact matrix C assembled in H, also
    when a contact detection moves the contact frames of existing interactions (Bullet). Hence
    b_N = e_n H_N^T v_k, the necessary condition H_N^T v + b_N >= 0 of a solution always holds
    (v = -e_n v_k), and b^T r = -e_n v_k^T H_T r_T on a self-stress r (H r = 0). See
    docs/devel/GLOBAL_FRICTION_CONTACT.md#existence (restitution term).
*/

class MoreauJeanGOSI : public MoreauJeanOSI {
 protected:
  ACCEPT_SERIALIZATION(MoreauJeanGOSI);

  /** W is kept sparse, without LU factorization (the global problem uses W itself), for the
   *  linear systems with sparse operators and without boundary conditions; the other systems
   *  as MoreauJeanOSI */
  bool useSparseIterationMatrix(const siconos::modeling::SecondOrderDS& ds) const override;

 public:
  using MoreauJeanOSI::MoreauJeanOSI;

  /** destructor */
  virtual ~MoreauJeanGOSI() noexcept = default;

  virtual siconos::algebra::SiconosVector& get_v_iter(
      std::vector<std::shared_ptr<algebra::SiconosVector>> ds_works) {
    return *ds_works[tools::enum_to_index(wk_ds::v_iter)];
  };

  /** Compute the residuals of the dynamical systems and, for the linear ones, the right-hand
   *  side q of the global problem \f$ W v = q + H r \f$.
   *
   *  \return the maximum of the norms of the residuals
   *  \f$ M (v - v_k) - h F_\theta - p \f$ (0 for the linear systems)
   */
  virtual double computeResidu() override;

  /** Right-hand side q of the global problem for the nonlinear systems, from the current
   *  iterate \f$ v^\alpha \f$ and the updated iteration matrix:
   *  \f$ q = W v^\alpha - M (v^\alpha - v_k) + h F_\theta(v^\alpha) \f$. At convergence the
   *  solution satisfies \f$ M (v - v_k) = h F_\theta(v) + H r \f$, as with MoreauJeanOSI. See
   *  docs/devel/TIME_STEPPING_SCHEMES.md#gosi-rhs
   */
  void computeFreeState() override;

  /** integrate the system, between tinit and tend (->iout=true), with possible
   *  stop at tout (->iout=false)
   *
   *  \param tinit the initial time
   *  \param tend the end time
   *  \param tout the real end time
   *  \param notUsed useless flag (for MoreauJeanGOSI, used in CvodeOSI)
   */
  void integrate(double& tinit, double& tend, double& tout, int& notUsed) override;

  /** compute the current iteration
   */
  void computeIteration() override;

  /** see OneStepIntegrator::globalRhs */
  void globalRhs(std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
                 Eigen::Ref<siconos::algebra::SiconosVector> q) override;

  /** see OneStepIntegrator::setGlobalVelocity */
  void setGlobalVelocity(std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
                         const Eigen::Ref<const siconos::algebra::SiconosVector>& v) override;

  /** Compute the nonsmooth law contribution to the output
   *
   *  \param inter the interaction (for y_k)
   *  \param osnsp the non-smooth integrator
   */
  void NonSmoothLawContributionToOutput(
      std::shared_ptr<siconos::modeling::Interaction> inter,
      siconos::nonsmooth_formulations::OneStepNSProblem& osnsp) override;

  /** Displays the data of the MoreauJeanGOSI's integrator
   */
  void display() const override;
};
}  // namespace siconos::integrators
#endif  // MoreauJeanGOSI_H
