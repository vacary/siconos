// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NewtonEulerVelocityAngularVelocityR.hpp"

#include "BlockVector.hpp"
#include "Interaction.hpp"
#include "RotationQuaternion.hpp"  // siconos::geometry::computeRotationMatrix
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"
// #define DEBUG_NOCOLOR
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES
#include "siconos_debug.h"

void siconos::modeling::NewtonEulerVelocityAngularVelocityR::initialize(Interaction& inter) {
  const auto qSize = 7 * (inter.getSizeOfDS() / 6);
  // 5 rows (friction and rolling) or 6 (and spinning)
  const auto ySize = inter.dimension();
  if (ySize != 5 && ySize != 6)
    THROW_EXCEPTION(
        "NewtonEulerVelocityAngularVelocityR::initialize: the interaction must be of size 5 "
        "(rolling friction) or 6 (rolling and spinning friction)");
  constraintJacobian_storage_.resize(ySize, qSize);
  constraintJacobian_view_ = std::make_shared<siconos::algebra::MapType>(
      constraintJacobian_storage_.data(), ySize, qSize);
  constraintJacobian_view_->setZero();
  NewtonEulerR::initialize(inter);
}

void siconos::modeling::NewtonEulerVelocityAngularVelocityR::computeContactMatrix(
    const Interaction& inter, const siconos::algebra::BlockVector& q0) {
  DEBUG_BEGIN(
      "siconos::modeling::NewtonEulerVelocityAngularVelocityR::computeContactMatrix\n");

  // Rows 0-2: relative velocity at the contact point, in the contact frame
  computeContactFrame_(true);
  computeContactVelocityJacobian_(q0, 3);

  // Rows 3-4: tangential components of the relative angular velocity,
  // [t1 t2]^T (R1 Omega1 - R2 Omega2); row 5 (size 6): its normal component (spin),
  // n^T (R1 Omega1 - R2 Omega2). The columns of the translational velocities stay zero.
  const bool spin = contactMatrix_->rows() == 6;
  siconos::algebra::SiconosMatrix33 R;
  for (Eigen::Index body = 0; body < static_cast<Eigen::Index>(q0.numberOfBlocks()); ++body) {
    const double sign = (body == 0) ? 1.0 : -1.0;
    siconos::geometry::computeRotationMatrix(*q0.vector(body), R);
    contactMatrix_->block(3, 6 * body + 3, 2, 3) = sign * contactFrame_.bottomRows(2) * R;
    if (spin) contactMatrix_->block(5, 6 * body + 3, 1, 3) = sign * contactFrame_.row(0) * R;
  }

  DEBUG_EXPR(siconos::algebra::print(*contactMatrix_););
  DEBUG_END("siconos::modeling::NewtonEulerVelocityAngularVelocityR::computeContactMatrix\n");
}
