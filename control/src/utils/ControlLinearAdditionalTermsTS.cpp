// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "ControlLinearAdditionalTermsTS.hpp"

#include "NonSmoothDynamicalSystem.hpp"

void siconos::control::ControlLinearAdditionalTermsTS::init(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::modeling::NonSmoothDynamicalSystem& nsds,
    std::shared_ptr<siconos::simulation::TimeDiscretisation> td) {
  _modelGraph = nsds.dynamicalSystems();
}

void siconos::control::ControlLinearAdditionalTermsTS::addSmoothTerms(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double h,
    siconos::algebra::SiconosVector& xfree) {
  auto& MG = *_modelGraph;
  const auto mvd = modelVertex(DSG0, dsgVD);
  // check whether we have a system with a control input
  if (MG.u.hasKey(mvd)) {
    assert(MG.B.hasKey(mvd));
    xfree.noalias() += h * *MG.B[mvd] * *MG.u[mvd];  // xfree += h*B*u
  }
  // check whether the DynamicalSystem is an Observer
  if (MG.eVector.hasKey(mvd)) {
    assert(MG.L.hasKey(mvd));
    xfree.noalias() += h * *MG.L[mvd] * *MG.eVector[mvd];  // xfree += -h*L*e
  }
}

void siconos::control::ControlLinearAdditionalTermsTS::addJacobianRhsContribution(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double t,
    siconos::algebra::SiconosVector& jacRhs) {
  // nothing to be done here
}
