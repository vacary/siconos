// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "ControlZOHAdditionalTerms.hpp"

#include "MatrixIntegrator.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "SiconosVector.hpp"
// #define DEBUG_WHERE_MESSAGES

// #define DEBUG_NOCOLOR
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES

#include "siconos_debug.h"

void siconos::control::ControlZOHAdditionalTerms::init(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::modeling::NonSmoothDynamicalSystem& nsds,
    std::shared_ptr<siconos::simulation::TimeDiscretisation> td) {
  DEBUG_BEGIN("void siconos::control::ControlZOHAdditionalTerms::init(...)\n")
  siconos::graphs::DynamicalSystemsGraph::VIterator dsvi, dsvdend;
  _modelGraph = nsds.dynamicalSystems();
  auto& MG = *_modelGraph;
  for (std::tie(dsvi, dsvdend) = DSG0.vertices(); dsvi != dsvdend; ++dsvi) {
    const auto mvd = modelVertex(DSG0, *dsvi);
    auto& ds = *DSG0.bundle(*dsvi);
    if (MG.B.hasKey(mvd)) {
      DSG0.Bd[*dsvi] =
          std::make_shared<siconos::simulation::MatrixIntegrator>(ds, nsds, td, *MG.B[mvd]);
      if (DSG0.Bd.at(*dsvi)->isConst()) DSG0.Bd.at(*dsvi)->integrate();
    }
    if (MG.L.hasKey(mvd)) {
      DSG0.Ld[*dsvi] =
          std::make_shared<siconos::simulation::MatrixIntegrator>(ds, nsds, td, *MG.L[mvd]);
      if (DSG0.Ld.at(*dsvi)->isConst()) DSG0.Ld.at(*dsvi)->integrate();
    }
    if (MG.pluginB.hasKey(mvd))
      DSG0.Bd[*dsvi] = std::make_shared<siconos::simulation::MatrixIntegrator>(
          ds, nsds, td, MG.pluginB[mvd], MG.u[mvd]->size());
    if (MG.pluginL.hasKey(mvd))
      DSG0.Ld[*dsvi] = std::make_shared<siconos::simulation::MatrixIntegrator>(
          ds, nsds, td, MG.pluginL[mvd], MG.eVector[mvd]->size());
  }
  DEBUG_END("void siconos::control::ControlZOHAdditionalTerms::init(...)\n")
}

void siconos::control::ControlZOHAdditionalTerms::addSmoothTerms(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double h,
    siconos::algebra::SiconosVector& xfree) {
  DEBUG_BEGIN("void siconos::control::ControlZOHAdditionalTerms::addSmoothTerms(...)\n")
  auto& MG = *_modelGraph;
  const auto mvd = modelVertex(DSG0, dsgVD);
  // check whether we have a system with a control input
  if (MG.u.hasKey(mvd)) {
    DEBUG_PRINT("a system has a control input\n");
    assert(DSG0.Bd.hasKey(dsgVD));
    if (!DSG0.Bd.at(dsgVD)->isConst()) {
      DSG0.Bd.at(dsgVD)->integrate();
    }
    DEBUG_EXPR(siconos::algebra::print(DSG0.Bd.at(dsgVD)->mat()));
    DEBUG_EXPR(siconos::algebra::print(xfree));
    DEBUG_EXPR(siconos::algebra::print(*MG.u.at(mvd)));
    xfree.noalias() += DSG0.Bd.at(dsgVD)->mat() * *MG.u.at(mvd);  // xfree += Bd*u
  }
  // check whether the DynamicalSystem is an Observer
  if (MG.eVector.hasKey(mvd)) {
    assert(DSG0.Ld.hasKey(dsgVD));
    if (!DSG0.Ld.at(dsgVD)->isConst()) {
      DSG0.Ld.at(dsgVD)->integrate();
    }
    xfree.noalias() += DSG0.Ld.at(dsgVD)->mat() * *MG.eVector.at(mvd);  // xfree += -Ld*e
  }
  DEBUG_END("void siconos::control::ControlZOHAdditionalTerms::addSmoothTerms(...)\n");
}

void siconos::control::ControlZOHAdditionalTerms::addJacobianRhsContribution(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double h,
    siconos::algebra::SiconosVector& jacRhs) {
  // nothing to be done here
}
