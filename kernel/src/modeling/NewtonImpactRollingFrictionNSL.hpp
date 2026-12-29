// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file NewtonImpactRollingFrictionNSL.hpp
  Newton-Impact Non-Smooth Law
*/

#ifndef NEWTONIMPACTROLLINGFRICTIONNSLAW_H
#define NEWTONIMPACTROLLINGFRICTIONNSLAW_H

#include "NonSmoothLaw.hpp"

namespace siconos::modeling {
/** Newton impact law with Coulomb friction, rolling friction and, in 3D, spinning friction.

  The local variables of a contact are, in the contact frame (normal, tangents):
  - size 3 (2D): normal and tangential velocities, rolling (angular) velocity;
  - size 5 (3D): normal velocity, 2 tangential velocities, the 2 tangential components of the
    relative angular velocity (rolling);
  - size 6 (3D): the same and the normal component of the relative angular velocity
    (spinning, or twisting).

  The reactions lie in the cone
  \f$ \|r_T\| \leq \mu r_N, \|r_R\| \leq \mu_r r_N \f$ (and \f$ |r_S| \leq \mu_s r_N \f$
  for size 6), with the maximal dissipation of each friction law; \f$ \mu_r \f$ and
  \f$ \mu_s \f$ are lengths. The Newton restitution coefficients en, et act on the normal
  and the tangential velocities only. See docs/devel/FRICTION_CONTACT.md#spinning-friction.
 */
class NewtonImpactRollingFrictionNSL : public NonSmoothLaw {
 private:
  ACCEPT_SERIALIZATION(NewtonImpactRollingFrictionNSL);

  /** The Newton coefficient of restitution
   */
  double _en{0.};
  double _et{0.};
  /** friction coefficient */
  double _mu{0.};

  /** rolling friction coefficient (a length) */
  double _muR{0.};

  /** spinning friction coefficient (a length, used when size() == 6) */
  double _muS{0.};

  /** default constructor
   */
  NewtonImpactRollingFrictionNSL() = default;

 public:
  /** basic constructor
   *
   *  \param size size of the ns law
   */
  explicit NewtonImpactRollingFrictionNSL(siconos::algebra::Index size)
      : NonSmoothLaw(size) {};

  /** constructor with the value of the NewtonImpactRollingFrictionNSL
   *  attributes \param en double : normal e coefficient
   *
   *  \param et double tangent e coefficient
   *  \param mu double : friction coefficient
   *  \param muR double : rolling friction coefficient
   *  \param size size of the ns law
   */
  NewtonImpactRollingFrictionNSL(double en, double et, double mu, double muR,
                                 siconos::algebra::Index size)
      : NonSmoothLaw(size), _en(en), _et(et), _mu(mu), _muR(muR) {};

  /** constructor with the spinning friction coefficient (size 6: rolling and spinning
   *  friction in 3D)
   *
   *  \param en double : normal e coefficient
   *  \param et double tangent e coefficient
   *  \param mu double : friction coefficient
   *  \param muR double : rolling friction coefficient
   *  \param muS double : spinning friction coefficient
   *  \param size size of the ns law (6)
   */
  NewtonImpactRollingFrictionNSL(double en, double et, double mu, double muR, double muS,
                                 siconos::algebra::Index size)
      : NonSmoothLaw(size), _en(en), _et(et), _mu(mu), _muR(muR), _muS(muS) {};

  /** Destructor */
  ~NewtonImpactRollingFrictionNSL() noexcept = default;

  /** check the ns law to see if it is verified
   *
   *  \return a boolean value whioch determines if the NS Law is verified
   */
  bool isVerified(void) const override;

  // GETTERS/SETTERS

  /** \return the value of en
   */
  inline double en() const { return _en; };

  /** setter of en
   *
   *  \param newVal a double to set en
   */
  inline void setEn(double newVal) { _en = newVal; };

  /** \return the value of et
   */
  inline double et() const { return _et; };

  /** setter of et
   *
   *  \param newVal a double to set et
   */
  inline void setEt(double newVal) { _et = newVal; };

  /** \return the value of mu
   */
  inline double mu() const { return _mu; };

  /** \return the value of muR (rolling friction coefficient)
   */
  inline double muR() const { return _muR; };

  /** \return the value of muS (spinning friction coefficient)
   */
  inline double muS() const { return _muS; };

  /** setter of mu
   *
   *  \param newVal a double to set mu
   */
  inline void setMu(double newVal) { _mu = newVal; };

  /** setter of muR
   *
   *  \param newVal a double to set muR
   */
  inline void setMuR(double newVal) { _muR = newVal; };

  /** setter of muS
   *
   *  \param newVal a double to set muS
   */
  inline void setMuS(double newVal) { _muS = newVal; };

  // OTHER FUNCTIONS

  /** print the data to the screen
   */
  void display() const override;

  // visitors hook
  virtual void accept(nonsmooth_laws::Visitor& tourist) const override {
    tourist.visit(*this);
  }

  Type acceptType(types::FindType& ft) const override { return ft.visit(*this); }
};
}  // namespace siconos::modeling

#endif  // NewtonImpactRollingFrictionNSL_H
