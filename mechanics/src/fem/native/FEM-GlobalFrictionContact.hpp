// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! @file FEM-GlobalFrictionContact.hpp
  specific implementation of Primal Fricton-Contact Non-Smooth Problem
  with SolidLinearTIDS
*/
#ifndef FEMGlobalFrictionContact_H
#define FEMGlobalFrictionContact_H

#include "GlobalFrictionContact.hpp"

namespace siconos::mechanics::fem::nonsmooth_formulations {

/**
   Formalization and Resolution of a Friction-Contact Problem
   when SolidLinearTIDS are used in the NSDS.

   Nothing differs from the base class: the unknowns [velocity; stress] of a SolidLinearTIDS
   are handled by its integrator (OneStepIntegrator::globalRhs and setGlobalVelocity,
   implemented in fem::integrators::MoreauJeanGOSI). The class is kept for the existing
   codes; siconos::nonsmooth_formulations::GlobalFrictionContact can be used as well.
*/
class GlobalFrictionContact : public siconos::nonsmooth_formulations::GlobalFrictionContact {
 protected:
  ACCEPT_SERIALIZATION(GlobalFrictionContact);

 public:
  using siconos::nonsmooth_formulations::GlobalFrictionContact::GlobalFrictionContact;

  /** destructor
   */
  virtual ~GlobalFrictionContact() noexcept = default;
};
}  // namespace siconos::mechanics::fem::nonsmooth_formulations

#endif
