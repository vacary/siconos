// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "ControlLinearAdditionalTermsED.hpp"

#include <cstddef>

#include "BlockVector.hpp"
#include "DynamicalSystem.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

namespace siconos::control {

typedef void (*AdditionalTermsEDfctU)(double, size_t, double*, size_t, double*, double*,
                                      size_t, double*);
}

void siconos::control::ControlLinearAdditionalTermsED::init(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::modeling::NonSmoothDynamicalSystem& nsds,
    std::shared_ptr<siconos::simulation::TimeDiscretisation> td) {
  siconos::graphs::DynamicalSystemsGraph::VIterator dsvi, dsvdend;
  _modelGraph = nsds.dynamicalSystems();
  auto& MG = *_modelGraph;
  for (std::tie(dsvi, dsvdend) = DSG0.vertices(); dsvi != dsvdend; ++dsvi) {
    const auto mvd = modelVertex(DSG0, *dsvi);
    auto& ds = *DSG0.bundle(*dsvi);
    if (MG.pluginU.hasKey(mvd)) {
      DSG0.tmpXdot[*dsvi] = std::make_shared<siconos::algebra::SiconosVector>(ds.dimension());
    }
    if (MG.pluginJacgx.hasKey(mvd)) {
      DSG0.jacgx[*dsvi] =
          std::make_shared<siconos::algebra::SiconosMatrix>(ds.dimension(), ds.dimension());
    }
  }
}

void siconos::control::ControlLinearAdditionalTermsED::addSmoothTerms(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double t,
    siconos::algebra::SiconosVector& xdot) {
  auto& MG = *_modelGraph;
  const auto mvd = modelVertex(DSG0, dsgVD);
  // check whether we have a system with a control input
  if (MG.u.hasKey(mvd)) {
    if (MG.B.hasKey(mvd)) {
      xdot.noalias() += MG.B.getRef(mvd) * MG.u.getRef(mvd);
    } else if (MG.pluginU.hasKey(mvd)) {
      auto& ds = *DSG0.bundle(dsgVD);
      auto& u = MG.u.getRef(mvd);
      auto tmpXdot = DSG0.tmpXdot[dsgVD];
      siconos::algebra::BlockVector xb;
      xb.insertPtr(ds.x());
      siconos::algebra::BlockVector xdotb;
      xdotb.insertPtr(tmpXdot);
      (MG.pluginU[mvd])(xb, t, u, xdotb);
      xdot += *tmpXdot;  // xdot += g(x, u)
    } else {
      THROW_EXCEPTION(
          "siconos::control::ControlLinearAdditionalTermsED :: input u but no B nor pluginU");
    }
  }
  // check whether the DynamicalSystem is an Observer
  if (MG.eVector.hasKey(mvd)) {
    assert(MG.L.hasKey(mvd));
    xdot.noalias() += *MG.L[mvd] * *MG.eVector[mvd];  // xdot += -L*e
  }
}

void siconos::control::ControlLinearAdditionalTermsED::addJacobianRhsContribution(
    siconos::graphs::DynamicalSystemsGraph& DSG0,
    const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double t,
    siconos::algebra::SiconosVector& jacRhs) {
  auto& MG = *_modelGraph;
  const auto mvd = modelVertex(DSG0, dsgVD);
  // check whether we have a system with a control input
  if (MG.pluginJacgx.hasKey(mvd)) {
    auto& ds = *DSG0.bundle(dsgVD);
    auto& u = MG.u.getRef(mvd);
    auto& tmpJacgx = DSG0.jacgx.getRef(dsgVD);
    siconos::algebra::BlockVector xb;
    xb.insertPtr(ds.x());
    MG.pluginJacgx[mvd](xb, t, u, tmpJacgx);
    const double* result_data = tmpJacgx.data();
    for (auto i = 0; i < jacRhs.size(); ++i) {
      jacRhs(i) +=
          result_data[i];  // remind that the jacobian is saved as a flat vector (column-major)
    }
  } else {
    THROW_EXCEPTION(
        "siconos::control::ControlLinearAdditionalTermsED :: input u but no B nor "
        "pluginJacgx");
  }
}
