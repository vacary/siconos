// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "ControlZOHAdditionalTerms.hpp"

#include "MatrixIntegrator.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "SiconosException.hpp"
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
    auto& operators = _operators[&ds];
    operators = InputOperators{};
    if (MG.B.hasKey(mvd)) {
      operators.Bd =
          std::make_shared<siconos::simulation::MatrixIntegrator>(ds, nsds, td, *MG.B[mvd]);
      if (operators.Bd->isConst()) operators.Bd->integrate();
    }
    if (MG.L.hasKey(mvd)) {
      operators.Ld =
          std::make_shared<siconos::simulation::MatrixIntegrator>(ds, nsds, td, *MG.L[mvd]);
      if (operators.Ld->isConst()) operators.Ld->integrate();
    }
    if (MG.pluginB.hasKey(mvd))
      operators.Bd = std::make_shared<siconos::simulation::MatrixIntegrator>(
          ds, nsds, td, MG.pluginB[mvd], MG.u[mvd]->size());
    if (MG.pluginL.hasKey(mvd))
      operators.Ld = std::make_shared<siconos::simulation::MatrixIntegrator>(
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
    const auto& Bd = _operators.at(DSG0.bundle(dsgVD).get()).Bd;
    if (!Bd)
      THROW_EXCEPTION("ControlZOHAdditionalTerms: control input u without B nor pluginB");
    if (!Bd->isConst()) Bd->integrate();
    DEBUG_EXPR(siconos::algebra::print(Bd->mat()));
    DEBUG_EXPR(siconos::algebra::print(xfree));
    DEBUG_EXPR(siconos::algebra::print(*MG.u.at(mvd)));
    xfree.noalias() += Bd->mat() * *MG.u.at(mvd);  // xfree += Bd*u
  }
  // check whether the DynamicalSystem is an Observer
  if (MG.eVector.hasKey(mvd)) {
    const auto& Ld = _operators.at(DSG0.bundle(dsgVD).get()).Ld;
    if (!Ld) THROW_EXCEPTION("ControlZOHAdditionalTerms: observer without L nor pluginL");
    if (!Ld->isConst()) Ld->integrate();
    xfree.noalias() += Ld->mat() * *MG.eVector.at(mvd);  // xfree += -Ld*e
  }
  DEBUG_END("void siconos::control::ControlZOHAdditionalTerms::addSmoothTerms(...)\n");
}

void siconos::control::ControlZOHAdditionalTerms::addJacobianRhsContribution(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double h,
    siconos::algebra::SiconosVector& jacRhs) {
  // nothing to be done here
}
