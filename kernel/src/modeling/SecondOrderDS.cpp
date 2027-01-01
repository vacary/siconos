// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "SecondOrderDS.hpp"

#include <iostream>

#include "BoundaryCondition.hpp"
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

void siconos::modeling::SecondOrderDS::setBoundaryConditions(
    std::shared_ptr<siconos::modeling::BoundaryCondition> newbd) {
  if (boundaryConditions_) {
    std::cout << "Warning : SecondOrderDS::setBoundaryConditions. old boundary conditions "
                 "were pre-existing. \n";
  }
  boundaryConditions_ = newbd;
  reactionToBoundaryConditions_ =
      std::make_shared<siconos::algebra::SiconosVector>(boundaryConditions_->size());
  reactionToBoundaryConditions_->setZero();
};

void siconos::modeling::SecondOrderDS::addDampingTimes(
    const Eigen::Ref<const siconos::algebra::SiconosVector>&, double,
    Eigen::Ref<siconos::algebra::SiconosVector>) const {
  THROW_EXCEPTION(
      "siconos::modeling::SecondOrderDS::addDampingTimes: not available for this type of "
      "dynamical system");
}

void siconos::modeling::SecondOrderDS::addStiffnessTimes(
    const Eigen::Ref<const siconos::algebra::SiconosVector>&, double,
    Eigen::Ref<siconos::algebra::SiconosVector>) const {
  THROW_EXCEPTION(
      "siconos::modeling::SecondOrderDS::addStiffnessTimes: not available for this type of "
      "dynamical system");
}

void siconos::modeling::SecondOrderDS::addExternalForces(
    double, double, Eigen::Ref<siconos::algebra::SiconosVector>) {
  THROW_EXCEPTION(
      "siconos::modeling::SecondOrderDS::addExternalForces: not available for this type of "
      "dynamical system");
}

void siconos::modeling::SecondOrderDS::solveMass(Eigen::Ref<siconos::algebra::SiconosVector>) {
  THROW_EXCEPTION(
      "siconos::modeling::SecondOrderDS::solveMass: not available for this type of "
      "dynamical system");
}

void siconos::modeling::SecondOrderDS::assembleIterationMatrix(
    double, double, double, double, siconos::algebra::SiconosSparseMatrix&) {
  THROW_EXCEPTION(
      "siconos::modeling::SecondOrderDS::assembleIterationMatrix: not available for this type "
      "of "
      "dynamical system");
}
