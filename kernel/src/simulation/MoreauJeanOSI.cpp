// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "MoreauJeanOSI.hpp"

#include <boost/smart_ptr/shared_ptr.hpp>
#include <memory>

#include "BlockVector.hpp"
#include "BoundaryCondition.hpp"  // IWYU pragma: keep
#include "CohesiveZoneModelNIFNSL.hpp"
#include "DynamicalSystem.hpp"
#include "FremondImpactFrictionNSL.hpp"
#include "Interaction.hpp"
#include "LagrangianCompliantLinearTIR.hpp"
#include "LagrangianRheonomousR.hpp"
#include "MohrCoulombPlasticityNSL.hpp"
#include "NewtonEulerDS.hpp"
#include "NewtonEulerR.hpp"
#include "NewtonImpactFrictionNSL.hpp"         // for nslaw visitor
#include "NewtonImpactNSL.hpp"                 // for nslaw visitor
#include "NewtonImpactRollingFrictionNSL.hpp"  // for nslaw visitor
#include "OneStepNSProblem.hpp"
#include "Relation.hpp"
#include "SecondOrderDS.hpp"
#include "SiconosAlgebraAddons.hpp"
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"
#include "Simulation.hpp"
#include "Tools.hpp"

// #define DEBUG_NOCOLOR
// #define DEBUG_STDOUT
// #define DEBUG_MESSAGES
// #define DEBUG_BEGIN_END_ONLY
// #define DEBUG_WHERE_MESSAGES
#include "siconos_debug.h"

siconos::integrators::MoreauJeanOSI::_NSLEffectOnFreeOutput::_NSLEffectOnFreeOutput(
    siconos::nonsmooth_formulations::OneStepNSProblem& p,
    siconos::modeling::Interaction& inter, siconos::graphs::InteractionProperties& interProp,
    double theta, double h)
    : _osnsp{p}, _inter{inter}, _interProp{interProp}, _theta{theta}, _h{h} {};

void siconos::integrators::MoreauJeanOSI::_NSLEffectOnFreeOutput::visit(
    const siconos::modeling::NewtonImpactNSL& nslaw) {
  auto e = nslaw.e();
  auto& osnsp_rhs = *(*_interProp.workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs)];
  osnsp_rhs += e * _inter.y_k(_osnsp.inputOutputLevel());
}

void siconos::integrators::MoreauJeanOSI::_NSLEffectOnFreeOutput::visit(
    const siconos::modeling::NewtonImpactFrictionNSL& nslaw) {
  auto& osnsp_rhs = *(*_interProp.workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs)];

  // The normal part is multiplied depends on en
  if (nslaw.en() > 0.0) {
    osnsp_rhs(0) += nslaw.en() * _inter.y_k(_osnsp.inputOutputLevel())(0);
  }
  // The tangential part is multiplied depends on et
  if (nslaw.et() > 0.0) {
    osnsp_rhs(1) += nslaw.et() * _inter.y_k(_osnsp.inputOutputLevel())(1);
    if (_inter.nonSmoothLaw()->size() > 2) {
      osnsp_rhs(2) += nslaw.et() * _inter.y_k(_osnsp.inputOutputLevel())(2);
    }
  }
}

void siconos::integrators::MoreauJeanOSI::_NSLEffectOnFreeOutput::visit(
    const siconos::modeling::FremondImpactFrictionNSL& nslaw) {
  auto& osnsp_rhs = *(*_interProp.workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs)];

  // compute the local tangential velocity at t_{k+theta}
  osnsp_rhs = _theta * osnsp_rhs + (1. - _theta) * _inter.y_k(_osnsp.inputOutputLevel());

  // The normal part is multiplied depends on en
  osnsp_rhs(0) += (_theta * (1. + nslaw.en()) - 1.) * _inter.y_k(_osnsp.inputOutputLevel())(0);

  // The tangential part is multiplied depends on et

  if (nslaw.et() > 0.0) {
    THROW_EXCEPTION(
        "MoreauJeanOSI::computeFreeOutput : do  not know how to take into account a "
        "tangential coefficient of restitution with Fremon NSL");
    // osnsp_rhs(1) +=  nslaw.et()  * _inter.y_k(_osnsp.inputOutputLevel())(1);
    // if(_inter.nonSmoothLaw()->size()>2)
    // 	{
    // 	  osnsp_rhs(2) +=  nslaw.et()  * _inter.y_k(_osnsp.inputOutputLevel())(2);    }
  }
}

void siconos::integrators::MoreauJeanOSI::_NSLEffectOnFreeOutput::visit(
    const siconos::modeling::NewtonImpactRollingFrictionNSL& nslaw) {
  auto& osnsp_rhs = *(*_interProp.workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs)];

  // The normal part is multiplied depends on en
  if (nslaw.en() > 0.0) {
    osnsp_rhs(0) += nslaw.en() * _inter.y_k(_osnsp.inputOutputLevel())(0);
  }
  // The tangential part is multiplied depends on et
  if (nslaw.et() > 0.0) {
    osnsp_rhs(1) += nslaw.et() * _inter.y_k(_osnsp.inputOutputLevel())(1);
    if (_inter.nonSmoothLaw()->size() > 2) {
      osnsp_rhs(2) += nslaw.et() * _inter.y_k(_osnsp.inputOutputLevel())(2);
    }
  }
}
void siconos::integrators::MoreauJeanOSI::_NSLEffectOnFreeOutput::visit(
    const siconos::modeling::MohrCoulombPlasticityNSL& nslaw) {
  auto& osnsp_rhs = *(*_interProp.workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs)];

  // The normal part is multiplied depends on en
  // int dimension = 2;  // 2D ou 3D ???
  if (nslaw.c() > 0.0) {
    // osnsp_rhs(0) += nslaw.c() / (tan(nslaw.phi()) * dimension);
    osnsp_rhs(0) += nslaw.c();
  }
}

void siconos::integrators::MoreauJeanOSI::_NSLEffectOnFreeOutput::visit(
    const siconos::modeling::CohesiveZoneModelNIFNSL& nslaw) {
  auto& osnsp_rhs = *(*_interProp.workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs)];

  // The normal part is multiplied depends on en
  if (nslaw.en() > 0.0) {
    osnsp_rhs(0) += nslaw.en() * _inter.y_k(_osnsp.inputOutputLevel())(0);
  }
  // The tangential part is multiplied depends on et
  if (nslaw.et() > 0.0) {
    osnsp_rhs(1) += nslaw.et() * _inter.y_k(_osnsp.inputOutputLevel())(1);
    if (_inter.nonSmoothLaw()->size() > 2) {
      osnsp_rhs(2) += nslaw.et() * _inter.y_k(_osnsp.inputOutputLevel())(2);
    }
  }

  // // For cohesive zone models, the cohesion force contributes to the OSNSP_RHS_COHESION
  // // This is handled separately from the standard contact force
  // auto& osnsp_rhs_position =
  // *(*_interProp.workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs_position)];

  // // Get the cohesion force from the internal variables
  // double* r_cohesion = nslaw.r_cohesion(_inter);
  // if (r_cohesion) {
  //   // Copy cohesion force to osnsp_rhs_position
  //   for (unsigned int i = 0; i < _inter.nonSmoothLaw()->size(); ++i) {
  //     osnsp_rhs_position(i) = _h * r_cohesion[i];
  //   }
  // }
}

// --- constructor from a set of data ---
siconos::integrators::MoreauJeanOSI::MoreauJeanOSI(double theta, double gamma)
    : OneStepIntegrator(IntegratorType::MOREAUJEANOSI, 1, 0, 1, 1, 1) {
  _theta = theta;
  if (!std::isnan(gamma)) {
    _gamma = gamma;
    _useGamma = true;
  } else {
    _gamma = 1.0 / 2.0;
    _useGamma = false;
  }
}

void siconos::integrators::MoreauJeanOSI::initializeWorkVectorsForDS(
    double t, std::shared_ptr<siconos::modeling::DynamicalSystem> ds) {
  auto sods = std::dynamic_pointer_cast<siconos::modeling::SecondOrderDS>(ds);
  if (!sods || sods->real_size() != sods->dimension())
    THROW_EXCEPTION(
        "siconos::integrators::MoreauJeanOSI::initializeWorkVectorsForDS - not implemented "
        "for "
        "Dynamical system of type: " +
        siconos::types::type_name(*ds));

  // Compute W (iteration matrix)
  initializeIterationMatrix(t, sods);

  // Initialize work vectors (buffers saved in the graph)
  auto& ds_work_vectors = *_initializeDSWorkVectors(sods);
  ds_work_vectors.resize(tools::enum_to_index(wk_ds::size));
  auto allocate = [&ds_work_vectors](wk_ds id, siconos::algebra::Index size) {
    auto& work = ds_work_vectors[tools::enum_to_index(id)];
    work = std::make_shared<siconos::algebra::SiconosVector>(size);
    work->setZero();
  };
  allocate(wk_ds::residu_free, sods->dimension());
  allocate(wk_ds::vfree, sods->dimension());
  allocate(wk_ds::v_iter, sods->dimension());
  allocate(wk_ds::buffer, sods->q()->size());  // a position
  if (sods->boundaryConditions())
    allocate(wk_ds::residu_bc,
             static_cast<siconos::algebra::Index>(sods->boundaryConditions()->size()));

  // Compute a first value of dotq, to store it in memory
  if (auto neds = std::dynamic_pointer_cast<siconos::modeling::NewtonEulerDS>(ds))
    *neds->dotq() = neds->T() * neds->twist_read();
  // Compute a first value of the forces, to store it in memory
  sods->computeForces(sods->velocity_read(), sods->q_read(), t);

  // Update memories of the dynamical system
  ds->swapInMemory();
}

void siconos::integrators::MoreauJeanOSI::initializeWorkVectorsForInteraction(
    siconos::modeling::Interaction& inter, siconos::graphs::InteractionProperties& interProp,
    siconos::graphs::DynamicalSystemsGraph& DSG) {
  auto ds1 = interProp.source;
  assert(ds1);
  auto is_ds1_integrated_by_this_osi = checkOSI(DSG.descriptor(ds1));

  auto ds2 = interProp.target;
  assert(ds2);
  auto use_two_ds = ds1 != ds2;
  bool is_ds2_integrated_by_this_osi = use_two_ds && checkOSI(DSG.descriptor(ds2));

  if (!interProp.workVectors) {
    interProp.workVectors = std::make_shared<siconos::algebra::blocks::SharedVector>(
        tools::enum_to_index(wk_inter::size));
  }

  if (!interProp.workBlockVectors) {
    interProp.workBlockVectors =
        std::make_shared<std::vector<std::shared_ptr<siconos::algebra::BlockVector>>>(
            tools::enum_to_index(wkb_inter::size));
  }

  auto& inter_work = *interProp.workVectors;
  auto& inter_work_block = *interProp.workBlockVectors;

  inter.relation()->checkSize(inter);

  if (!inter_work[tools::enum_to_index(wk_inter::osnsp_rhs)]) {
    inter_work[tools::enum_to_index(wk_inter::osnsp_rhs)] =
        std::make_shared<siconos::algebra::SiconosVector>(inter.dimension());
    inter_work[tools::enum_to_index(wk_inter::osnsp_rhs)]->setZero();
  }

  // Check if interaction uses a cohesive zone model and allocate cohesion work vector
  auto nslaw = inter.nonSmoothLaw();
  auto cohesive_nslaw =
      std::dynamic_pointer_cast<siconos::modeling::CohesiveZoneModelNIFNSL>(nslaw);
  if (cohesive_nslaw) {
    if (!inter_work[tools::enum_to_index(wk_inter::osnsp_rhs_position)]) {
      inter_work[tools::enum_to_index(wk_inter::osnsp_rhs_position)] =
          std::make_shared<siconos::algebra::SiconosVector>(inter.dimension());
      inter_work[tools::enum_to_index(wk_inter::osnsp_rhs_position)]->setZero();
    }
    _hasInputInIndexSet0 = true;
  }

  // Check if interations levels (i.e. y and lambda sizes) are compliant with
  // the current osi.
  _check_and_update_interaction_levels(inter);
  // Initialize/allocate memory buffers in interaction.
  inter.initializeMemory(_steps);

  /* allocate and set work vectors for the osi */
  auto label_xfree = tools::enum_to_index(wkb_inter::xfree);

  if (use_two_ds) {
    if ((!inter_work_block[label_xfree]) ||
        (inter_work_block[label_xfree]->numberOfBlocks() != 2))
      inter_work_block[label_xfree] = std::make_shared<siconos::algebra::BlockVector>(2);
  } else {
    if ((!inter_work_block[label_xfree]) ||
        (inter_work_block[label_xfree]->numberOfBlocks() != 1))
      inter_work_block[label_xfree] = std::make_shared<siconos::algebra::BlockVector>(1);
  }

  if (is_ds1_integrated_by_this_osi) {
    assert(DSG.properties(DSG.descriptor(ds1)).workVectors);
    auto& workVds1 = *DSG.properties(DSG.descriptor(ds1)).workVectors;
    inter_work_block[label_xfree]->setVectorPtr(0,
                                                workVds1[tools::enum_to_index(wk_ds::vfree)]);
  }

  if (is_ds2_integrated_by_this_osi) {
    assert(DSG.properties(DSG.descriptor(ds2)).workVectors);
    auto& workVds2 = *DSG.properties(DSG.descriptor(ds2)).workVectors;
    inter_work_block[label_xfree]->setVectorPtr(1,
                                                workVds2[tools::enum_to_index(wk_ds::vfree)]);
  }
}

void siconos::integrators::MoreauJeanOSI::initialize_nonsmooth_problems() {
  auto sim = simulation();
  if (sim->numberOfOSNSProblems() < 1) return;
  auto allOSNS = sim->oneStepNSProblems();
  ((*allOSNS)[siconos::simulation::SICONOS_OSNSP_TS_VELOCITY])->setIndexSetLevel(1);
  ((*allOSNS)[siconos::simulation::SICONOS_OSNSP_TS_VELOCITY])->setInputOutputLevel(1);
  //  ((*allOSNS)[SICONOS_OSNSP_TS_VELOCITY])->initialize(simulation());
}

void siconos::integrators::MoreauJeanOSI::initializeIterationMatrix(
    double time, std::shared_ptr<siconos::modeling::SecondOrderDS> ds) const {
  // Allocate W in the graph and compute it for the initial state: it is computed only once
  // for the linear time-invariant systems.
  assert(ds);
  if (!(checkOSI(_dynamicalSystemsGraph->descriptor(ds))))
    THROW_EXCEPTION(
        "siconos::integrators::MoreauJeanOSI::initializeIterationMatrix(t,ds) - ds does not "
        "belong to the OSI.");
  auto& props = _dynamicalSystemsGraph->properties(_dynamicalSystemsGraph->descriptor(ds));
  assert(!props.iterationMatrix && !props.iterationMatrixSparse);
  auto size = ds->real_size();

  if (ds->boundaryConditions()) {
    assert(!props.iterationMatrixBoundaryConditions);
    props.iterationMatrixBoundaryConditions =
        std::make_shared<siconos::algebra::SiconosDenseMatrix>(
            size, ds->boundaryConditions()->size());
    props.iterationMatrixBoundaryConditions->setZero();
  }

  if (useSparseIterationMatrix(*ds)) {
    const double h = simulation()->timeStep();
    props.iterationMatrixSparse =
        std::make_shared<siconos::algebra::SiconosSparseMatrix>(size, size);
    auto& W = *props.iterationMatrixSparse;
    ds->assembleIterationMatrix(time, 1.0, h * _theta, h * h * _theta * _theta, W);
    if (ds->boundaryConditions())
      computeIterationMatrixBoundaryConditions(*ds, *props.iterationMatrixBoundaryConditions,
                                               W);
  } else {
    props.iterationMatrix = std::make_shared<siconos::algebra::SiconosDenseMatrix>(size, size);
    updateIterationMatrix(time, *ds, props);
  }
}

void siconos::integrators::MoreauJeanOSI::updateIterationMatrix(
    double time, siconos::modeling::SecondOrderDS& ds,
    siconos::graphs::DynamicalSystemProperties& props) const {
  const double h = simulation()->timeStep();
  auto& W = *props.iterationMatrix;
  ds.assembleIterationMatrix(time, 1.0, h * _theta, h * h * _theta * _theta, W);
  // before the factorization, which must be the one of the constrained matrix
  if (ds.boundaryConditions())
    computeIterationMatrixBoundaryConditions(ds, *props.iterationMatrixBoundaryConditions, W);
  if (ds.hasDiagonalOperators())
    W.diagonal() = W.diagonal().array().inverse();  // W^{-1} saved in place of W
  else
    props.LUW = std::make_shared<siconos::algebra::SiconosDenseLUMatrix>(W);
}

void siconos::integrators::MoreauJeanOSI::solveIterationMatrix(
    const siconos::modeling::SecondOrderDS& ds,
    const siconos::graphs::DynamicalSystemProperties& props,
    siconos::algebra::SiconosVector& x) const {
  if (ds.hasDiagonalOperators())
    x.array() *= props.iterationMatrix->diagonal().array();  // holds W^{-1}
  else
    siconos::algebra::solve(*props.LUW, *props.iterationMatrix, x, x);
}

void siconos::integrators::MoreauJeanOSI::addExternalImpulse(
    siconos::modeling::SecondOrderDS& ds, double told, double t, double sign,
    Eigen::Ref<siconos::algebra::SiconosVector> out) const {
  const double h = t - told;
  ds.addExternalForces(told, sign * (h * (1 - _theta)), out);
  ds.addExternalForces(t, sign * (h * _theta), out);
}

void siconos::integrators::MoreauJeanOSI::computeIterationMatrixBoundaryConditions(
    const siconos::modeling::SecondOrderDS& ds,
    siconos::algebra::SiconosDenseMatrix& IterationMatrixBoundaryConditions,
    siconos::algebra::SiconosDenseMatrix& iteration_matrix) const {
  DEBUG_BEGIN(
      "siconos::integrators::MoreauJeanOSI::computeIterationMatrixBoundaryConditions\n");
  // Compute IterationMatrixBoundaryConditions matrix of the Dynamical System ds, at
  // time t and for the current ds state.

  // When this function is called, IterationMatrixBoundaryConditionsMap[ds] is
  // supposed to exist and not to be null. Memory allocation has been
  // done during initializeIterationMatrixBoundaryConditions.

  if (!siconos::algebra::isSymmetric(
          iteration_matrix,
          1e-10))  // Warning this operation could be quite expensive
  {
    // siconos::algebra::print(iteration_matrix);
    std::cout << "Warning, we apply boundary conditions assuming W symmetric" << std::endl;
  }

  siconos::algebra::Index columnindex = 0;
  for (auto itindex : ds.boundaryConditions()->velocityIndices()) {
    /*\warning we assume that W is symmetric
      we store only the column and not the row */
    IterationMatrixBoundaryConditions.col(columnindex) = iteration_matrix.col(itindex);
    columnindex++;
  }

  for (auto itindex : ds.boundaryConditions()->velocityIndices()) {
    double diag = iteration_matrix(itindex, itindex);
    iteration_matrix.col(itindex).setZero();
    iteration_matrix.row(itindex).setZero();
    iteration_matrix(itindex, itindex) = diag;
  }
  DEBUG_EXPR(siconos::algebra::print(iteration_matrix););
  DEBUG_EXPR(siconos::algebra::print(IterationMatrixBoundaryConditions););
}

void siconos::integrators::MoreauJeanOSI::computeIterationMatrixBoundaryConditions(
    const siconos::modeling::SecondOrderDS& ds,
    siconos::algebra::SiconosDenseMatrix& IterationMatrixBoundaryConditions,
    siconos::algebra::SiconosSparseMatrix& iteration_matrix) const {
  const auto& indices = ds.boundaryConditions()->velocityIndices();
  std::vector<char> prescribed(static_cast<std::size_t>(iteration_matrix.rows()), 0);
  siconos::algebra::Index column = 0;
  for (auto i : indices) {
    IterationMatrixBoundaryConditions.col(column++) = iteration_matrix.col(i);
    prescribed[static_cast<std::size_t>(i)] = 1;
  }
  iteration_matrix.prune([&prescribed](const siconos::algebra::Index& r,
                                       const siconos::algebra::Index& c, const double&) {
    return r == c || (!prescribed[static_cast<std::size_t>(r)] &&
                      !prescribed[static_cast<std::size_t>(c)]);
  });
}

std::shared_ptr<siconos::algebra::SiconosDenseMatrix>
siconos::integrators::MoreauJeanOSI::iterationMatrixInverse(
    std::shared_ptr<siconos::modeling::SecondOrderDS> ds,
    const siconos::algebra::SiconosDenseLUMatrix& LUW) {
  /* We compute and return the current inverse of W matrix */

  // WARNING FP: we assume that LUW is up to date and contains the LU factorization of W

  const auto& dsv = _dynamicalSystemsGraph->descriptor(ds);
  if (!_dynamicalSystemsGraph->properties(dsv).iterationMatrixInverse) {
    // Allocate iterationMatrixInverse at first call
    auto sizeW = ds->dimension();
    _dynamicalSystemsGraph->properties(dsv).iterationMatrixInverse =
        std::make_shared<siconos::algebra::SiconosDenseMatrix>(sizeW, sizeW);
    siconos::algebra::inverse(LUW, *_dynamicalSystemsGraph->properties(dsv).iterationMatrix,
                              *_dynamicalSystemsGraph->properties(dsv).iterationMatrixInverse);
  } else {
    if (ds->isLinear()) {
      // nothing, Winverse is constant and has been created at first call
    } else {
      siconos::algebra::inverse(
          LUW, *_dynamicalSystemsGraph->properties(dsv).iterationMatrix,
          *_dynamicalSystemsGraph->properties(dsv).iterationMatrixInverse);
    }
  }

  return _dynamicalSystemsGraph->properties(dsv).iterationMatrixInverse;
}

void siconos::integrators::MoreauJeanOSI::applyInverseIterationMatrix(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds, siconos::algebra::SiconosMatrix& X,
    const siconos::nonsmooth_formulations::OneStepNSProblem& osnsp) {
  auto sods = std::dynamic_pointer_cast<siconos::modeling::SecondOrderDS>(ds);
  if (sods && sods->hasDiagonalOperators())
    X = iterationMatrix(ds)->diagonal().asDiagonal() * X;  // iterationMatrix holds W^{-1}
  else
    OneStepIntegrator::applyInverseIterationMatrix(ds, X, osnsp);
}

void siconos::integrators::MoreauJeanOSI::applyCompliance(
    const siconos::modeling::Interaction& inter,
    siconos::algebra::SiconosMatrix& block) const {
  auto relation = std::dynamic_pointer_cast<siconos::modeling::LagrangianCompliantLinearTIR>(
      inter.relation());
  if (!relation) return;
  block *= _theta;
  block += relation->D() / simulation()->timeStep();
}

std::shared_ptr<siconos::algebra::SiconosMatrix>
siconos::integrators::MoreauJeanOSI::inverseIterationMatrix(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds) {
  auto sods = std::dynamic_pointer_cast<siconos::modeling::SecondOrderDS>(ds);
  assert(sods);
  if (sods->hasDiagonalOperators()) return iterationMatrix(ds);  // holds W^{-1}
  auto luw = LUiterationMatrix(ds);
  if (!luw)
    THROW_EXCEPTION(
        "siconos::integrators::MoreauJeanOSI::inverseIterationMatrix: the iteration matrix is "
        "not factorized (sparse iteration matrix of MoreauJeanGOSI)");
  return iterationMatrixInverse(sods, *luw);
}

void siconos::integrators::MoreauJeanOSI::computeInitialNewtonState() {
  // The first iterate is the velocity at the beginning of the step: the goal is to save one
  // Newton iteration for nearly linear systems
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto& ds =
        static_cast<siconos::modeling::SecondOrderDS&>(*_dynamicalSystemsGraph->bundle(*dsi));
    auto& ds_work_vectors = *_dynamicalSystemsGraph->properties(*dsi).workVectors;
    *ds_work_vectors[tools::enum_to_index(wk_ds::v_iter)] = ds.velocity_read();
  }
}

void siconos::integrators::MoreauJeanOSI::applyBoundaryConditions(
    const siconos::modeling::SecondOrderDS& sds, siconos::algebra::SiconosVector& residu,
    siconos::graphs::DynamicalSystemsGraph::VIterator dsi, double t,
    const siconos::algebra::SiconosVector& v) const {
  if (!sds.boundaryConditions()) return;
  // The increment dv solves W dv = -residu, with dv_j = g_j(t) - v_j prescribed. The known
  // terms are moved to the right-hand side with the columns of W saved before its rows and
  // columns j were removed: residu += W(:,j) dv_j. Then the rows j give W_jj dv_j = -residu_j:
  // they are set in a second loop, since the prescribed dofs may be coupled together.
  auto& bc = *sds.boundaryConditions();
  bc.computePrescribedVelocity(t);
  const auto& Wbc =
      *_dynamicalSystemsGraph->properties(*dsi).iterationMatrixBoundaryConditions;
  auto prescribedVelocity = bc.prescribedVelocity();

  siconos::algebra::Index column = 0;
  for (auto j : bc.velocityIndices()) {
    residu += (prescribedVelocity(column) - v(j)) * Wbc.col(column).head(residu.size());
    column++;
  }
  column = 0;
  for (auto j : bc.velocityIndices()) {
    residu(j) = -(prescribedVelocity(column) - v(j)) * Wbc(j, column);
    column++;
  }
}

double siconos::integrators::MoreauJeanOSI::computeResidu() {
  // Compute the residual of each dynamical system, and return the maximum of their norms.
  // The operators computed at told have index k, and k+1 at t. The memory of the systems
  // holds the values at the beginning of the step (k).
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
    auto& ds_work_vectors = *_dynamicalSystemsGraph->properties(*dsi).workVectors;
    // The rows of the prescribed velocities, overwritten by applyBoundaryConditions, give the
    // reaction to the boundary conditions (computeIteration).
    auto saveBoundaryRows = [&ds, &ds_work_vectors](const auto& residu) {
      if (!ds.boundaryConditions()) return;
      auto& residuBC = *ds_work_vectors[tools::enum_to_index(wk_ds::residu_bc)];
      siconos::algebra::Index column = 0;
      for (auto j : ds.boundaryConditions()->velocityIndices()) residuBC(column++) = residu(j);
    };
    const auto& v_iter = *ds_work_vectors[tools::enum_to_index(wk_ds::v_iter)];
    auto& residuFree = *ds_work_vectors[tools::enum_to_index(wk_ds::residu_free)];
    auto& free = *ds_work_vectors[tools::enum_to_index(wk_ds::vfree)];
    const auto& vold = ds.velocityMemory().getSiconosVector(0);
    double normResidu = 0.;

    residuFree.setZero();
    if (ds.isLinear()) {
      // residuFree = h C v_k + h^2 theta K v_k + h K q_k - h F_ext,theta
      // This is the residual for v = v_k, solved in one iteration: v = vfree + W^{-1} p, with
      // vfree = v_k - W^{-1} residuFree. The norm is not computed (0).
      ds.addDampingTimes(vold, h, residuFree);
      ds.addStiffnessTimes(vold, h * h * _theta, residuFree);
      ds.addStiffnessTimes(ds.qMemory().getSiconosVector(0), h, residuFree);
      addExternalImpulse(ds, told, t, -1., residuFree);
      saveBoundaryRows(residuFree);
      applyBoundaryConditions(ds, residuFree, dsi, t, vold);
      free = residuFree;
      if (ds.p(1)) free -= ds.p_read(1);
    } else {
      // residuFree = M(q) (v - v_k) - h theta F(v, q(v), t) - h (1-theta) F(v_k, q_k, t_k),
      // for the current iterate v = v_iter and q(v) = q_k + h theta v + h (1-theta) v_k
      free = v_iter - vold;
      ds.updateMass();
      ds.addMassTimes(free, residuFree);
      if (ds.hasForces()) {
        residuFree -= h * (1. - _theta) * ds.forcesMemory().getSiconosVector(0);
        auto& q = *ds_work_vectors[tools::enum_to_index(wk_ds::buffer)];
        ds.computePosition(h * _theta, v_iter, h * (1. - _theta), q);
        ds.computeForces(v_iter, q, t);
        ds.addForces(-h * _theta, residuFree);
      }
      saveBoundaryRows(residuFree);
      applyBoundaryConditions(ds, residuFree, dsi, t, v_iter);
      free = residuFree;
      if (ds.p(1)) free -= ds.p_read(1);  // the residual is saved in vfree
      applyBoundaryConditions(ds, free, dsi, t, v_iter);
      normResidu = free.norm();
    }
    if (normResidu > maxResidu) maxResidu = normResidu;
  }
  return maxResidu;
}

void siconos::integrators::MoreauJeanOSI::computeFreeState() {
  // "Free" state of the systems, without the nonsmooth input:
  //   vfree = v - W^{-1} residuFree,
  // with v = v_k for the linear systems and v = v_iter, the current iterate, for the others.
  const double nextTime = simulation()->nextTime();
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto& ds =
        static_cast<siconos::modeling::SecondOrderDS&>(*_dynamicalSystemsGraph->bundle(*dsi));
    auto& props = _dynamicalSystemsGraph->properties(*dsi);
    auto& ds_work_vectors = *props.workVectors;
    auto& vfree = *ds_work_vectors[tools::enum_to_index(wk_ds::vfree)];

    vfree = *ds_work_vectors[tools::enum_to_index(wk_ds::residu_free)];
    if (!ds.isLinear()) updateIterationMatrix(nextTime, ds, props);
    solveIterationMatrix(ds, props, vfree);
    vfree *= -1.0;
    if (ds.isLinear())
      vfree += ds.velocityMemory().getSiconosVector(0);
    else
      vfree += *ds_work_vectors[tools::enum_to_index(wk_ds::v_iter)];
  }
}

void siconos::integrators::MoreauJeanOSI::prepareNewtonIteration(double time) {
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto& ds =
        static_cast<siconos::modeling::SecondOrderDS&>(*_dynamicalSystemsGraph->bundle(*dsi));
    auto& props = _dynamicalSystemsGraph->properties(*dsi);
    // nothing to update for a linear system, nor for a sparse matrix (linear systems only)
    if (ds.isLinear() || !props.iterationMatrix) continue;
    updateIterationMatrix(time, ds, props);
  }

  if (!_explicitNewtonEulerDSOperators) {
    siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;

    for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
      if (!checkOSI(dsi)) continue;

      std::shared_ptr<siconos::modeling::DynamicalSystem> ds =
          _dynamicalSystemsGraph->bundle(*dsi);

      //  VA <2016-04-19 Tue> We compute T to be consistent with the Jacobian
      //   at the beginning of the Newton iteration and not at the end
      if (auto neds = std::dynamic_pointer_cast<siconos::modeling::NewtonEulerDS>(ds)) {
        neds->computeT(neds->q_read());
      }
    }
  }
  if (!_explicitJacobiansOfRelation) {
    simulation()->nonSmoothDynamicalSystem()->computeInteractionJacobians(time);
  }

  DEBUG_END(
      " siconos::integrators::MoreauJeanOSI::prepareNewtonIteration(double "
      "time)\n");
}

void siconos::integrators::MoreauJeanOSI::computeFreeOutput(
    siconos::graphs::InteractionsGraph::VDescriptor& vertex_inter,
    siconos::nonsmooth_formulations::OneStepNSProblem* osnsp) {
  /** \warning: ensures that it can also work with two different osi for two
   * different ds ?
   */
  DEBUG_BEGIN("siconos::integrators::MoreauJeanOSI::computeFreeOutput(...)\n");
  auto sim = simulation();
  auto allOSNS = sim->oneStepNSProblems();
  auto& indexSet = *osnsp->simulation()->indexSet(osnsp->indexSetLevel());
  assert(indexSet.bundle(vertex_inter));

  auto& inter = *indexSet.bundle(vertex_inter);

  assert(inter.relation());
  auto relationType = inter.relation()->getType();
  assert(!(inter.relation()->getType() == siconos::modeling::RelationType::FirstOrder) &&
         "You can not use MoreauJeanOSI with first-order type relations");

  auto& inter_work_block = *indexSet.properties(vertex_inter).workBlockVectors;

  auto& osnsp_rhs = *(*indexSet.properties(vertex_inter)
                           .workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs)];

  auto xfree = inter_work_block[tools::enum_to_index(wkb_inter::xfree)];
  assert(xfree);

  // 1 - product H Xfree{}
  if (relationType == siconos::modeling::RelationType::Lagrangian) {
    auto H = std::dynamic_pointer_cast<siconos::modeling::LagrangianR>(inter.relation())
                 ->contactMatrix();
    siconos::algebra::matrixBlockVector_prod(H, *xfree, osnsp_rhs, true);
  } else if (relationType == siconos::modeling::RelationType::NewtonEuler) {
    auto H = std::dynamic_pointer_cast<siconos::modeling::NewtonEulerR>(inter.relation())
                 ->contactMatrix();
    siconos::algebra::matrixBlockVector_prod(H, *xfree, osnsp_rhs, true);
  }

  auto relationSubType = inter.relation()->getSubType();

  // 2 -  compute additional terms for ScleronomousR and CompliantLinearTIR

  // Get relation and non smooth law types

  if ((relationType == siconos::modeling::RelationType::Lagrangian) &&
      (relationSubType != siconos::modeling::RelationSubType::ScleronomousR)) {
    const auto& ds_vars = inter.read_dynamical_systems_variables();

    // For the relation of type LagrangianRheonomousR
    if (relationSubType == siconos::modeling::RelationSubType::RheonomousR) {
      assert(((*allOSNS)[siconos::simulation::SICONOS_OSNSP_TS_VELOCITY]).get() == osnsp);

      auto rheoR =
          std::static_pointer_cast<siconos::modeling::LagrangianRheonomousR>(inter.relation());
      rheoR->computedhdt(*ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q0)],
                         simulation()->getTkp1());

      // siconos::algebra::SiconosDenseMatrix ID =
      //     siconos::algebra::SiconosDenseMatrix::Identity(sizeY, sizeY);
      // This should be optimized -- vacary
      // y += hDot
      // auto hDot = rheoR->dhdt();
      // osnsp_rhs += ID * hDot;
      osnsp_rhs += rheoR->dhdt();
    }
    if (relationSubType == siconos::modeling::RelationSubType::CompliantLinearTIR) {
      assert(((*allOSNS)[siconos::simulation::SICONOS_OSNSP_TS_VELOCITY]).get() == osnsp);
      auto compR = std::static_pointer_cast<siconos::modeling::LagrangianCompliantLinearTIR>(
          inter.relation());

      auto C = compR->contactMatrix();
      double h = sim->timeStep();
      osnsp_rhs *= h * _theta;

      /* we have to check that the value are at the beginnning of the time
       * step */
      // + C q_k
      siconos::algebra::matrixBlockVector_prod(
          C, *ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q0)], osnsp_rhs,
          false);

      // + h(1-_theta)v_k

      *ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q1)] *= (1 - _theta) * h;
      siconos::algebra::matrixBlockVector_prod(
          C, *ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q1)], osnsp_rhs,
          false);

      if (compR->haseVector()) {
        osnsp_rhs += compR->eVector();
      }
    }
    DEBUG_EXPR(siconos::algebra::print(osnsp_rhs););
  }

  // 3 - add part due to NonSmoothLaw
  double h = simulation()->timeStep();
  _NSLEffectOnFreeOutput nslEffectOnFreeOutput(*osnsp, inter,
                                               indexSet.properties(vertex_inter), _theta, h);

  inter.nonSmoothLaw()->accept(nslEffectOnFreeOutput);

  DEBUG_EXPR(siconos::algebra::print(osnsp_rhs););

  DEBUG_END(
      "siconos::integrators::MoreauJeanOSI::computeFreeOutput("
      "InteractionsGraph::VDescriptor& "
      "vertex_inter, siconos::nonsmooth_formulations::OneStepNSProblem* "
      "osnsp)\n");
}

void siconos::integrators::MoreauJeanOSI::computeFreeOutputPosition(
    siconos::graphs::InteractionsGraph::VDescriptor& vertex_inter,
    siconos::nonsmooth_formulations::OneStepNSProblem* osnsp) {
  /** \warning: ensures that it can also work with two different osi for two
   * different ds ?
   */
  DEBUG_BEGIN("siconos::integrators::MoreauJeanOSI::computeFreeOutputPosition(...)\n");
  auto allOSNS = simulation()->oneStepNSProblems();
  auto& indexSet = *osnsp->simulation()->indexSet(osnsp->indexSetLevel());
  assert(indexSet.bundle(vertex_inter));

  auto& inter = *indexSet.bundle(vertex_inter);

  assert(inter.relation());
  auto relationType = inter.relation()->getType();
  assert(!(inter.relation()->getType() == siconos::modeling::RelationType::FirstOrder) &&
         "You can not use MoreauJeanOSI with first-order type relations");

  auto& inter_work_block = *indexSet.properties(vertex_inter).workBlockVectors;

  auto& osnsp_rhs_position =
      *(*indexSet.properties(vertex_inter)
             .workVectors)[tools::enum_to_index(wk_inter::osnsp_rhs_position)];

  auto xfree = inter_work_block[tools::enum_to_index(wkb_inter::xfree)];
  assert(xfree);
  double h = simulation()->timeStep();

  // 1 - product h * theta * H Xfree{}
  if (relationType == siconos::modeling::RelationType::Lagrangian) {
    auto relation =
        std::dynamic_pointer_cast<siconos::modeling::LagrangianR>(inter.relation());
    auto H = relation->contactMatrix();
    siconos::algebra::matrixBlockVector_prod(H, *xfree, osnsp_rhs_position, true);
    osnsp_rhs_position *= h * _theta;

    const auto& ds_vars = inter.read_dynamical_systems_variables();

    // +  h * (1-theta) * H v_k
    *ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q1)] *= (1 - _theta) * h;
    siconos::algebra::matrixBlockVector_prod(
        H, *ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q1)],
        osnsp_rhs_position, false);

    // // should be better to use the previous value of y_k    //
    // // + H * q_k
    // siconos::algebra::matrixBlockVector_prod(
    //     H, *ds_vars[tools::enum_to_index(modeling::LagrangianR::ds_var::q0)],
    //     osnsp_rhs_position, false);

    // if (relation->haseVector()) {
    //     osnsp_rhs += relation->eVector();

    //+ y_k
    osnsp_rhs_position += inter.y_k(0);

    DEBUG_EXPR(std::cout << "osnsp_rhs_position : ";
               siconos::algebra::print(osnsp_rhs_position););

  } else if (relationType == siconos::modeling::RelationType::NewtonEuler) {
    auto H = std::dynamic_pointer_cast<siconos::modeling::NewtonEulerR>(inter.relation())
                 ->contactMatrix();
    const auto& ds_vars = inter.read_dynamical_systems_variables();

    siconos::algebra::matrixBlockVector_prod(H, *xfree, osnsp_rhs_position, true);
    osnsp_rhs_position *= h * _theta;

    // // +  h * (1-theta) * H v_k
    // original version that is bugged
    // *ds_vars[tools::enum_to_index(modeling::NewtonEulerR::ds_var::velocity)] *=
    //    (1 - _theta) * h;

    // siconos::algebra::matrixBlockVector_prod(
    //     H, *ds_vars[tools::enum_to_index(modeling::NewtonEulerR::ds_var::velocity)],
    //     osnsp_rhs_position, false);

    std::shared_ptr<siconos::algebra::SiconosVector> tmp =
        std::make_shared<siconos::algebra::SiconosVector>(osnsp_rhs_position);
    tmp->setZero();
    siconos::algebra::matrixBlockVector_prod(
        H, *ds_vars[tools::enum_to_index(modeling::NewtonEulerR::ds_var::velocity)], *tmp,
        false);
    *tmp *= (1 - _theta) * h;
    osnsp_rhs_position += *tmp;

    //+ y_k

    osnsp_rhs_position += inter.y_k(0);
    // std::cout << "Moreau displacement jump y_k :" ;
    // siconos::algebra::print(inter.y_k(0));

    // // inter.nonSmoothLaw();
    // auto nslaw = (std::dynamic_pointer_cast<siconos::modeling::CohesiveZoneModelNIFNSL>(
    //     inter.nonSmoothLaw()));
    // if (nslaw) {
    //   const auto& internalVars = inter.internalVariables();
    //   auto& internalVariables = *internalVars;

    //   siconos::algebra::SiconosVector3 displacement_jump = (*internalVariables[2]);

    //   std::cout << "Moreau displacement jump u :" << displacement_jump.transpose()
    //             << std::endl;
    //   osnsp_rhs_position += displacement_jump;
    // }
  }

  DEBUG_EXPR(std::cout << "osnsp_rhs_position : ";
             siconos::algebra::print(osnsp_rhs_position););

  DEBUG_END(
      "siconos::integrators::MoreauJeanOSI::computeFreeOutputPosition("
      "InteractionsGraph::VDescriptor& "
      "vertex_inter, siconos::nonsmooth_formulations::OneStepNSProblem* "
      "osnsp)\n");
}

void siconos::integrators::MoreauJeanOSI::integrate(double& tinit, double& tend, double& tout,
                                                    int& notUsed) {
  // Last parameter is not used (required for CvodeOSI but not for
  // MoreauJeanOSI).

  double h = tend - tinit;
  tout = tend;

  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto& ds =
        static_cast<siconos::modeling::SecondOrderDS&>(*_dynamicalSystemsGraph->bundle(*dsi));
    if (!ds.isLinear())
      THROW_EXCEPTION(
          "siconos::integrators::MoreauJeanOSI::integrate - not yet implemented ds of "
          "type:" +
          siconos::types::type_name(ds));

    // v = v_k + W^{-1} (p - h C v_k - h^2 theta K v_k - h K q_k + h F_ext,theta)
    const auto& vold = ds.velocityMemory().getSiconosVector(0);
    auto& v = *ds.velocity();
    v = ds.p_read(1);
    ds.addDampingTimes(vold, -h, v);
    ds.addStiffnessTimes(vold, -(h * h * _theta), v);
    ds.addStiffnessTimes(ds.qMemory().getSiconosVector(0), -h, v);
    addExternalImpulse(ds, tinit, tout, 1., v);
    solveIterationMatrix(ds, _dynamicalSystemsGraph->properties(*dsi), v);
    v += vold;
  }
}

void siconos::integrators::MoreauJeanOSI::updateState(const unsigned int) {
  const double h = simulation()->timeStep();
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto& ds =
        static_cast<siconos::modeling::SecondOrderDS&>(*_dynamicalSystemsGraph->bundle(*dsi));
    auto& ds_work_vectors = *_dynamicalSystemsGraph->properties(*dsi).workVectors;
    *ds.velocity() = *ds_work_vectors[tools::enum_to_index(wk_ds::v_iter)];
    ds.computePosition(h * _theta, ds.velocity_read(), h * (1. - _theta), *ds.q());
  }
}

void siconos::integrators::MoreauJeanOSI::computeIteration() {
  // v = vfree + W^{-1} p
  auto sim = simulation();
  // The positions are not updated here but in updateState: there is no increment to compare
  // with the relative tolerance.
  if (sim->useRelativeConvergenceCriteron()) sim->setRelativeConvergenceCriterionHeld(true);

  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto& ds =
        static_cast<siconos::modeling::SecondOrderDS&>(*_dynamicalSystemsGraph->bundle(*dsi));
    const auto& props = _dynamicalSystemsGraph->properties(*dsi);
    auto& ds_work_vectors = *props.workVectors;
    auto& v_iter = *ds_work_vectors[tools::enum_to_index(wk_ds::v_iter)];
    const auto& vfree = *ds_work_vectors[tools::enum_to_index(wk_ds::vfree)];
    const auto& bc = ds.boundaryConditions();
    const bool hasInput = ds.p(_levelMaxForInput) && ds.p(_levelMaxForInput)->size() > 0;

    // Rows j of the prescribed velocities: W_j (v - v^a) = -residu_j(v^a) + p_j + r_j, with
    // W_j the rows of the unconstrained matrix, v^a the velocity at which the residual was
    // computed and r the impulse of the supports on the system. The reaction to the boundary
    // conditions is -r = p_j - residu_j(v^a) - W_j (v - v^a).
    // W is assumed symmetric: W_j is the saved column j. For the nonlinear systems, v - v^a
    // vanishes when the Newton iterations converge, and so does the error of this assumption.
    if (bc) {
      const auto& Wbc = *props.iterationMatrixBoundaryConditions;
      const auto& residuBC = *ds_work_vectors[tools::enum_to_index(wk_ds::residu_bc)];
      ds.reactionToBoundaryConditions()->noalias() =
          Wbc.transpose() *
              (ds.isLinear() ? ds.velocityMemory().getSiconosVector(0) : v_iter) -
          residuBC;
    }

    if (hasInput) {
      v_iter = ds.p_read(_levelMaxForInput);
      if (bc)
        for (auto itindex : bc->velocityIndices()) v_iter(itindex) = 0.0;
      solveIterationMatrix(ds, props, v_iter);
      v_iter += vfree;
    } else
      v_iter = vfree;

    if (bc) {
      siconos::algebra::Index column = 0;
      for (auto itindex : bc->velocityIndices()) {
        double& reaction = (*ds.reactionToBoundaryConditions())(column);
        reaction -= props.iterationMatrixBoundaryConditions->col(column).dot(v_iter);
        if (hasInput) reaction += ds.p_read(_levelMaxForInput)(itindex);
        column++;
      }
    }
  }
}

bool siconos::integrators::MoreauJeanOSI::addInteractionInIndexSet(
    std::shared_ptr<siconos::modeling::Interaction> inter,
    siconos::graphs::InteractionsGraph::size_type i) {
  DEBUG_PRINT(
      "addInteractionInIndexSet(std::shared_ptr<siconos::modeling::Interaction>"
      " inter, "
      "unsigned int i)\n");

  assert(i == 1);
  auto relationSubType = inter->relation()->getSubType();
  if (relationSubType ==
      modeling::RelationSubType::StressLinearTIR) {  // Special case of stress interaction
    return true;
  } else  // other interaction (Contact...)
  {
    double h = simulation()->timeStep();
    double y = (*inter->y(i - 1))(0);   // for i=1 y(i-1) is the position
    double yDot = (*(inter->y(i)))(0);  // for i=1 y(i) is the velocity
#ifdef DEBUG_ACTIVATION
    double yDot_k = (inter->y_k(i))(0);
    // for i=1 y(i) is the velocity et the beginning of the time step
#endif
    double gamma = 1.0 / 2.0;
    if (_useGamma) {
      gamma = _gamma;
    }
    DEBUG_PRINTF(
        "siconos::integrators::MoreauJeanOSI::addInteractionInIndexSet of level "
        "= %i yref=%e, "
        "yDot=%e, y_estimated=%e.,  _constraintActivationThreshold=%e\n",
        i, y, yDot, y + gamma * h * yDot, _constraintActivationThreshold);
    y += gamma * h * yDot;
    assert(!std::isnan(y));

    if (_activateWithNegativeRelativeVelocity) {
#ifdef DEBUG_ACTIVATION
      if (fabs(yDot - yDot_k) > 1e-10) {
        std::cout << "MoreauJeanOSI::addInteractionInIndexSet ACTIVATE." << y
                  << "<= " << _constraintActivationThreshold << std::endl;

        getchar();
      }

      if (y <= _constraintActivationThreshold) {
        if (not(yDot <= _constraintActivationThresholdVelocity)) {
          std::cout << "\n MoreauJeanOSI::addInteractionInIndexSet activation at the position "
                       "level but not at the velocity level."
                    << "\n number :" << inter->number() << " y=" << y
                    << "<= " << _constraintActivationThreshold << " yDot_k =" << yDot_k
                    << " > " << _constraintActivationThresholdVelocity << " yDot =" << yDot
                    << " > " << _constraintActivationThresholdVelocity << std::endl;
          // getchar();
        } else {
          std::cout << "\n MoreauJeanOSI::addInteractionInIndexSet activation at the position "
                       "level but not at the velocity level."
                    << "\n number :" << inter->number() << " y=" << y
                    << "<= " << _constraintActivationThreshold << " yDot_k =" << yDot_k
                    << "<= " << _constraintActivationThresholdVelocity << " yDot =" << yDot
                    << " <= " << _constraintActivationThresholdVelocity << std::endl;
        }
      }
      DEBUG_EXPR_WE(
          if ((y <= _constraintActivationThreshold) and
              (yDot_k <= _constraintActivationThreshold)) std::cout
              << "MoreauJeanOSI::addInteractionInIndexSet ACTIVATE with velocity threshold."
              << " gamma " << gamma << " y=" << y << "<= " << _constraintActivationThreshold
              << " yDot_k =" << yDot_k << "<= " << _constraintActivationThresholdVelocity
              << std::endl;);
#endif
      return ((y <= _constraintActivationThreshold) and
              (yDot <= _constraintActivationThresholdVelocity));
    } else {
#ifdef DEBUG_ACTIVATION
      if (fabs(yDot - yDot_k) > 1e-10) {
        if (y <= _constraintActivationThreshold)
          std::cout << "MoreauJeanOSI::addInteractionInIndexSet ACTIVATE." << y
                    << "<= " << _constraintActivationThreshold << std::endl;

        getchar();
      }
      if (y <= _constraintActivationThreshold) {
        std::cout << "ACTIVATED " << "number :" << inter->number() << " y=" << y
                  << "<= " << _constraintActivationThreshold << " yDot_k =" << yDot_k
                  << " yDot =" << yDot << std::endl;
      } else {
        std::cout << "NOT ACTIVATED " << " number :" << inter->number() << " y=" << y
                  << "<= " << _constraintActivationThreshold << " yDot_k =" << yDot_k
                  << " yDot =" << yDot << std::endl;
        // getchar();
      }

#endif
      DEBUG_EXPR_WE(if (y <= _constraintActivationThreshold) std::cout
                        << "MoreauJeanOSI::addInteractionInIndexSet ACTIVATE." << y
                        << "<= " << _constraintActivationThreshold << std::endl;);
      return (y <= _constraintActivationThreshold);
    }
  }
}

bool siconos::integrators::MoreauJeanOSI::removeInteractionFromIndexSet(
    std::shared_ptr<siconos::modeling::Interaction> inter,
    siconos::graphs::InteractionsGraph::size_type i) {
  return !(addInteractionInIndexSet(inter, i));
}

siconos::algebra::SiconosDenseMatrix siconos::integrators::MoreauJeanOSI::computeWorkForces() {
  // For each system with forces: its number and the work of the forces over the step,
  //   h (theta F(v, q, t) + (1-theta) F(v_k, q_k, t_k)) . (theta v + (1-theta) v_k)
  auto sim = simulation();
  const double t = sim->nextTime();          // End of the time step
  const double h = t - sim->startingTime();  // time step length

  auto number_of_ds = sim->nonSmoothDynamicalSystem()->getNumberOfDS();
  siconos::algebra::SiconosDenseMatrix workForces(number_of_ds, 2);
  workForces.setZero();
  siconos::algebra::Index cnt_ds = 0;

  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
    if (!checkOSI(dsi)) continue;
    auto& ds =
        static_cast<siconos::modeling::SecondOrderDS&>(*_dynamicalSystemsGraph->bundle(*dsi));
    if (!ds.hasForces()) continue;
    siconos::algebra::SiconosVector f_k_theta =
        (1. - _theta) * ds.forcesMemory().getSiconosVector(0);
    siconos::algebra::SiconosVector v_k_theta =
        (1. - _theta) * ds.velocityMemory().getSiconosVector(0);

    ds.computeForces(ds.velocity_read(), ds.q_read(), t);
    ds.addForces(_theta, f_k_theta);
    v_k_theta += _theta * ds.velocity_read();

    workForces(cnt_ds, 0) =
        static_cast<siconos::algebra::SiconosDenseMatrix::Scalar>(ds.number());
    workForces(cnt_ds, 1) = h * f_k_theta.dot(v_k_theta);
    cnt_ds++;
  }
  return workForces;  // RVO
}

void siconos::integrators::MoreauJeanOSI::display() const {
  OneStepIntegrator::display();

  std::cout << "====== MoreauJeanOSI OSI display ======" << std::endl;
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsend;
  if (_dynamicalSystemsGraph) {
    for (std::tie(dsi, dsend) = _dynamicalSystemsGraph->vertices(); dsi != dsend; ++dsi) {
      if (!checkOSI(dsi)) continue;
      std::shared_ptr<siconos::modeling::DynamicalSystem> ds =
          _dynamicalSystemsGraph->bundle(*dsi);

      std::cout << "--------------------------------" << std::endl;
      std::cout << "--> W of dynamical system number " << ds->number() << ": " << std::endl;
      if (_dynamicalSystemsGraph->properties(*dsi).iterationMatrix)
        siconos::algebra::print(*_dynamicalSystemsGraph->properties(*dsi).iterationMatrix);
      else
        std::cout << "-> nullptr" << std::endl;
      std::cout << "--> and corresponding theta is: " << _theta << std::endl;
    }
  }
  std::cout << "================================" << std::endl;
}

void siconos::integrators::MoreauJeanOSI::updateInteractionInternalState() {
  DEBUG_BEGIN("MoreauJeanOSI::updateInteractionInternalState()\n");
  siconos::graphs::InteractionsGraph& indexSet0 =
      *simulation()->indexSet(0); /* we work all the nslaw for indexSet0 */
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  for (std::tie(ui, uiend) = indexSet0.vertices(); ui != uiend; ++ui) {
    siconos::modeling::Interaction& inter = *indexSet0.bundle(*ui);
    // this is a simple update of the interaction based on the current value in the interaction
    if (inter.internalVariables()) {
      inter.nonSmoothLaw()->updateInternalVariables(inter);
    }
  }
  DEBUG_END("MoreauJeanOSI::updateInteractionInternalState()\n");
}

// CZM-specific: updateInput override for cohesive zone models
void siconos::integrators::MoreauJeanOSI::updateInput(double time, unsigned int level) {
  // Warning: This reset may be prone to issue with multiple osis.
  // We compute input using lambda(level).
  DEBUG_BEGIN(
      "siconos::integrators::MoreauJeanOSI::updateInput(double time, unsigned int level)\n");
  DEBUG_PRINTF("level = %u\n", level);

  auto& indexSet0 = *simulation()->topology().indexSet(0);

  // we first compute p[1] from lambda[1] on indexSet0, as in
  // OneStepIntegrator::updateInput: lambda[1] is zero for the interactions that are not
  // in indexSet1, and the relations must also update their own input-related data there
  // (e.g. NewtonEulerR::contactForce, which would otherwise keep its last value once the
  // contact opens).
  for (auto [ui, uiend] = indexSet0.vertices(); ui != uiend; ++ui) {
    DEBUG_PRINT("MoreauJeanOSI::updateInput. compute p[1] from lambda[1] on indexSet 0 \n");
    if (!checkInteractionOSI(indexSet0, ui)) continue;
    auto& inter = *indexSet0.bundle(*ui);
    assert(inter.lowerLevelForInput() <= level);
    assert(inter.upperLevelForInput() >= level);
    inter.computeInput(time, level);
  }

  // we compute the additional (cohesive) terms of p[1] on indexSet0
  // we use lambda(1) temporarily to compute the input since we want to add the term to p[1]
  // This implementation is more a hack that a elegant solution
  // perhaps it would have better to compute p[0] = H \lambda[0] and then use it in
  // computeIteration

  if (_hasInputInIndexSet0) {
    double h = simulation()->timeStep();
    for (auto [ui, uiend] = indexSet0.vertices(); ui != uiend; ++ui) {
      DEBUG_PRINT("MoreauJeanOSI::updateInput. compute p[1] from lambda[1] on indexSet 0\n");

      if (!checkInteractionOSI(indexSet0, ui)) continue;
      auto& inter = *indexSet0.bundle(*ui);
      assert(inter.lowerLevelForInput() <= level);
      assert(inter.upperLevelForInput() >= level);

      auto& nslaw = *inter.nonSmoothLaw();
      auto cohesive_nslaw = dynamic_cast<siconos::modeling::CohesiveZoneModelNIFNSL*>(&nslaw);
      if (cohesive_nslaw) {
        // Save current lambda[1]
        auto lambda_1_save =
            std::make_shared<siconos::algebra::SiconosVector>(*inter.lambda(level));

        // Set lambda[1] to h * r_coh for computing cohesion input
        for (int k = 0; k < nslaw.size(); k++) {
          (*inter.lambda(level))(k) = h * (*inter.lambda(0))(k);
        }

        // Compute input with cohesion force
        inter.computeInput(time, level);

        // Restore original lambda[1]
        *inter.lambda(level) = *lambda_1_save;
      }
    }
  }

  DEBUG_END(
      "siconos::integrators::MoreauJeanOSI::updateInput(double time, unsigned int level)\n");
}

bool siconos::integrators::MoreauJeanOSI::hasConstantIterationMatrix(
    const siconos::modeling::DynamicalSystem& ds) const {
  return ds.isLinear();
}

void siconos::integrators::MoreauJeanOSI::recomputeIterationMatrix(
    double time, std::shared_ptr<siconos::modeling::DynamicalSystem> ds) {
  initializeIterationMatrix(time,
                            std::static_pointer_cast<siconos::modeling::SecondOrderDS>(ds));
}
