// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "MoreauJeanGOSI.hpp"

#include "Interaction.hpp"
#include "OneStepNSProblem.hpp"
#include "Relation.hpp"
#include "SecondOrderDS.hpp"
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"
#include "Simulation.hpp"
// #define DEBUG_STDOUT
// #define DEBUG_NOCOLOR
// #define DEBUG_MESSAGES
// #define DEBUG_WHERE_MESSAGES
#include "siconos_debug.h"

bool siconos::integrators::MoreauJeanGOSI::useSparseIterationMatrix(
    const siconos::modeling::SecondOrderDS& ds) const {
  return ds.isLinear() && ds.hasSparseIterationMatrix() && !ds.boundaryConditions();
}

double siconos::integrators::MoreauJeanGOSI::computeResidu() {
  // Compute the residual of each dynamical system, and return the maximum of their norms, and
  // for the linear systems the right-hand side q of the global problem W v = q + H r (saved in
  // vfree). For the others, q depends on W, updated after this function: see computeFreeState.
  auto sim = simulation();
  const double t = sim->nextTime();         // End of the time step
  const double told = sim->startingTime();  // Beginning of the time step
  const double h = t - told;                // time step length

  double maxResidu = 0;
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto& ds =
        static_cast<siconos::modeling::SecondOrderDS&>(*_dynamicalSystemsGraph->bundle(*dsi));
    if (ds.boundaryConditions())
      THROW_EXCEPTION(
          "siconos::integrators::MoreauJeanGOSI::computeResidu - boundary conditions not "
          "yet implemented for this type of Dynamical system\n");
    const auto& props = _dynamicalSystemsGraph->properties(*dsi);
    auto& ds_work_vectors = *props.workVectors;
    const auto& v_iter = *ds_work_vectors[tools::enum_to_index(wk_ds::v_iter)];
    auto& residu = *ds_work_vectors[tools::enum_to_index(wk_ds::residu_free)];
    auto& free_rhs = *ds_work_vectors[tools::enum_to_index(wk_ds::vfree)];
    const auto& vold = ds.velocityMemory().getSiconosVector(0);
    double normResidu = 0.;

    if (ds.isLinear()) {
      // q = W v_k - h C v_k - h^2 theta K v_k - h K q_k + h F_ext,theta
      // The solution v of the problem is the one of the step: the norm is not computed (0).
      if (props.iterationMatrixSparse)
        free_rhs = *props.iterationMatrixSparse * vold;
      else
        free_rhs = *props.iterationMatrix * vold;
      residu.setZero();
      ds.addDampingTimes(vold, -h, free_rhs);
      ds.addStiffnessTimes(vold, -(h * h * _theta), free_rhs);
      ds.addStiffnessTimes(ds.qMemory().getSiconosVector(0), -h, free_rhs);
      addExternalImpulse(ds, told, t, 1., free_rhs);
    } else {
      // residu = M(q) (v - v_k) - h theta F(v, q(v), t) - h (1-theta) F(v_k, q_k, t_k),
      // for the current iterate v = v_iter and q(v) = q_k + h theta v + h (1-theta) v_k
      auto& buffer = *ds_work_vectors[tools::enum_to_index(wk_ds::buffer)];
      free_rhs = v_iter - vold;
      residu.setZero();
      ds.updateMass();
      ds.addMassTimes(free_rhs, residu);
      if (ds.hasForces()) {
        residu -= h * (1. - _theta) * ds.forcesMemory().getSiconosVector(0);
        ds.computePosition(h * _theta, v_iter, h * (1. - _theta), buffer);
        ds.computeForces(v_iter, buffer, t);
        ds.addForces(-h * _theta, residu);
      }
      free_rhs = residu;
      if (ds.p(1)) free_rhs -= ds.p_read(1);
      normResidu = free_rhs.norm();
    }
    if (normResidu > maxResidu) maxResidu = normResidu;
  }
  return maxResidu;
}

void siconos::integrators::MoreauJeanGOSI::computeFreeState() {
  // Newton iteration of the nonlinear systems: W (v - v_iter) = -residu + H r, i.e.
  //   W v = q + H r,  q = W v_iter - residu,
  // with the matrix W given to the problem (updated by prepareNewtonIteration, after
  // computeResidu). The q of the linear systems is computed once, in computeResidu.
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    const auto& ds = static_cast<const siconos::modeling::SecondOrderDS&>(
        *_dynamicalSystemsGraph->bundle(*dsi));
    if (ds.isLinear()) continue;
    const auto& props = _dynamicalSystemsGraph->properties(*dsi);
    auto& ds_work_vectors = *props.workVectors;
    auto& q = *ds_work_vectors[tools::enum_to_index(wk_ds::vfree)];
    q = *props.iterationMatrix * *ds_work_vectors[tools::enum_to_index(wk_ds::v_iter)];
    q -= *ds_work_vectors[tools::enum_to_index(wk_ds::residu_free)];
  }
}

void siconos::integrators::MoreauJeanGOSI::globalRhs(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
    Eigen::Ref<siconos::algebra::SiconosVector> q) {
  auto& DSG = *_dynamicalSystemsGraph;
  q = *(*DSG.properties(DSG.descriptor(ds)).workVectors)[tools::enum_to_index(wk_ds::vfree)];
}

void siconos::integrators::MoreauJeanGOSI::setGlobalVelocity(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
    const Eigen::Ref<const siconos::algebra::SiconosVector>& v) {
  auto& DSG = *_dynamicalSystemsGraph;
  get_v_iter(*DSG.properties(DSG.descriptor(ds)).workVectors) = v;
}

void siconos::integrators::MoreauJeanGOSI::NonSmoothLawContributionToOutput(
    std::shared_ptr<siconos::modeling::Interaction> inter,
    siconos::nonsmooth_formulations::OneStepNSProblem& osnsp) {
  if (inter->relation()->getType() == siconos::modeling::RelationType::Lagrangian ||
      inter->relation()->getType() == siconos::modeling::RelationType::NewtonEuler) {
    auto& indexSet = *osnsp.simulation()->indexSet(osnsp.indexSetLevel());
    auto ivd = indexSet.descriptor(inter);
    double h = simulation()->timeStep();
    struct MoreauJeanOSI::_NSLEffectOnFreeOutput nslEffectOnFreeOutput =
        _NSLEffectOnFreeOutput(osnsp, *inter, indexSet.properties(ivd), _theta, h);
    auto& osnsp_rhs =
        *(*indexSet.properties(ivd).workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs)];
    osnsp_rhs.setZero();
    inter->nonSmoothLaw()->accept(nslEffectOnFreeOutput);
  }
}

void siconos::integrators::MoreauJeanGOSI::integrate(double& tinit, double& tend, double& tout,
                                                     int& notUsed) {}

void siconos::integrators::MoreauJeanGOSI::computeIteration() {
  // The velocities are given by the one-step problem (setGlobalVelocity). The positions are
  // updated in updateState: there is no increment to compare with the relative tolerance.
  auto sim = simulation();
  if (sim->useRelativeConvergenceCriteron()) sim->setRelativeConvergenceCriterionHeld(true);
}

void siconos::integrators::MoreauJeanGOSI::display() const {
  OneStepIntegrator::display();

  std::cout << "====== MoreauJeanGOSI OSI display ======\n";
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  if (_dynamicalSystemsGraph) {
    for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
      if (!checkOSI(dsi)) continue;
      auto ds = _dynamicalSystemsGraph->bundle(*dsi);

      std::cout << "--------------------------------\n";
      std::cout << "--> W of dynamical system number " << ds->number() << ": " << "\n";
      if (_dynamicalSystemsGraph->properties(*dsi).iterationMatrix)
        siconos::algebra::print(*_dynamicalSystemsGraph->properties(*dsi).iterationMatrix);
      else if (auto Ws = _dynamicalSystemsGraph->properties(*dsi).iterationMatrixSparse)
        std::cout << "sparse, " << Ws->rows() << " x " << Ws->cols() << ", " << Ws->nonZeros()
                  << " nonzeros\n";
      else
        std::cout << "-> nullptr" << "\n";
      std::cout << "--> and corresponding theta is: " << _theta << "\n";
    }
  }
  std::cout << "================================\n";
}
