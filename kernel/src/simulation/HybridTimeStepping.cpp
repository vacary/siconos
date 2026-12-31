// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "HybridTimeStepping.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <typeinfo>

#include "AdaptiveTimeStepping.hpp"
#include "EventsManager.hpp"
#include "LagrangianDS.hpp"
#include "MoreauJeanOSI.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "OneStepIntegrator.hpp"
#include "SiconosException.hpp"
#include "TimeDiscretisation.hpp"

using siconos::algebra::SiconosVector;

siconos::simulation::HybridTimeStepping::HybridTimeStepping(
    std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> nsds,
    std::shared_ptr<TimeDiscretisation> td, const runge_kutta::ButcherTable& table,
    std::shared_ptr<siconos::integrators::OneStepIntegrator> osi,
    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem> osnspb)
    : TimeStepping(nsds, td, osi, osnspb), table_{table} {
  runge_kutta::checkExplicit(table_);
  // no problem at all, rather than an empty pointer that the integrator would use
  if (!osnspb) _allNSProblems->clear();
}

siconos::simulation::HybridTimeStepping::HybridTimeStepping(
    std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> nsds, double h0,
    const RungeKuttaStepOptions& options, const runge_kutta::ButcherTable& table,
    std::shared_ptr<siconos::integrators::OneStepIntegrator> osi,
    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem> osnspb)
    : HybridTimeStepping(nsds, std::make_shared<TimeDiscretisation>(nsds->t0(), h0), table,
                         osi, osnspb) {
  adaptive_ = true;
  options_ = options;
  next_step_ = h0;
  const auto& o = options_;
  if (!table_.hasErrorEstimate())
    THROW_EXCEPTION(
        "HybridTimeStepping: the choice of the step needs a table with an embedded method, "
        "for example runge_kutta::dormandPrince54().");
  if (!(o.h_min > 0.) || !(o.h_min <= o.h_max) || !std::isfinite(o.h_max))
    THROW_EXCEPTION("HybridTimeStepping: 0 < h_min <= h_max required, both must be given.");
  if (!(h0 >= o.h_min && h0 <= o.h_max))
    THROW_EXCEPTION("HybridTimeStepping: the first step must be between h_min and h_max.");
  if (!(o.position_tolerance > 0.) || !(o.velocity_tolerance > 0.) ||
      !(o.relative_tolerance >= 0.))
    THROW_EXCEPTION(
        "HybridTimeStepping: position_tolerance must be given and positive, "
        "velocity_tolerance > 0 and relative_tolerance >= 0 are required.");
  if (!(o.safety_factor > 0. && o.safety_factor < 1.) ||
      !(o.decrease_factor > 0. && o.decrease_factor < 1.) || !(o.increase_factor >= 1.))
    THROW_EXCEPTION(
        "HybridTimeStepping: safety_factor and decrease_factor in ]0, 1[, and "
        "increase_factor >= 1 are required.");
}

void siconos::simulation::HybridTimeStepping::updateSystems() {
  auto nsds = nonSmoothDynamicalSystem();
  if (nsds->getNumberOfInteractions() > 0)
    THROW_EXCEPTION(
        "HybridTimeStepping: contacts are not implemented yet, use TimeStepping or "
        "AdaptiveTimeStepping.");
  for (auto& osi : *_allOSI) {
    const auto& integrator = *osi;
    // the class itself: the derived ones (MoreauJeanGOSI...) may have the same getType()
    if (typeid(integrator) != typeid(siconos::integrators::MoreauJeanOSI))
      THROW_EXCEPTION("HybridTimeStepping: the integrator must be a MoreauJeanOSI.");
    if (osi->extraAdditionalTerms())
      THROW_EXCEPTION("HybridTimeStepping: additional terms (control) are not implemented.");
  }
  systems_.clear();
  siconos::algebra::Index size = 0;
  auto& graph = *nsds->dynamicalSystems();
  for (auto& vi : graph) {
    auto ds = std::dynamic_pointer_cast<siconos::modeling::LagrangianDS>(graph.bundle(vi));
    if (!ds) THROW_EXCEPTION("HybridTimeStepping: implemented for LagrangianDS only.");
    if (ds->boundaryConditions())
      THROW_EXCEPTION("HybridTimeStepping: boundary conditions are not implemented.");
    systems_.push_back(ds);
    size += ds->dimension();
  }
  q_.resize(size);
  v_.resize(size);
}

void siconos::simulation::HybridTimeStepping::setState(const SiconosVector& q,
                                                       const SiconosVector& v) {
  siconos::algebra::Index first = 0;
  for (auto& ds : systems_) {
    const auto n = ds->dimension();
    *ds->q() = q.segment(first, n);
    *ds->velocity() = v.segment(first, n);
    first += n;
  }
}

void siconos::simulation::HybridTimeStepping::computeAcceleration(
    double t, const SiconosVector& q, const SiconosVector& v, Eigen::Ref<SiconosVector> a) {
  // the forces of a system may depend on the others: all the states first
  setState(q, v);
  a.setZero();
  siconos::algebra::Index first = 0;
  for (auto& ds : systems_) {
    auto acceleration = a.segment(first, ds->dimension());
    ds->computeForces(ds->velocity_read(), ds->q_read(), t);
    ds->addForces(1., acceleration);
    ds->solveMass(acceleration);
    first += ds->dimension();
  }
  statistics_.evaluations++;
}

void siconos::simulation::HybridTimeStepping::setNextTimeStep(double h) {
  if (!adaptive_) {
    TimeStepping::setNextTimeStep(h);
    return;
  }
  if (stepIsPending())
    THROW_EXCEPTION(
        "HybridTimeStepping::setNextTimeStep: a step is computed, call nextStep() or "
        "rejectStep() first.");
  if (!(h > 0.)) THROW_EXCEPTION("HybridTimeStepping::setNextTimeStep: h must be positive.");
  next_step_ = std::clamp(h, options_.h_min, options_.h_max);
}

void siconos::simulation::HybridTimeStepping::loadInitialState() {
  siconos::algebra::Index first = 0;
  for (auto& ds : systems_) {
    q_.segment(first, ds->dimension()) = ds->qMemory().getSiconosVector(0);
    v_.segment(first, ds->dimension()) = ds->velocityMemory().getSiconosVector(0);
    first += ds->dimension();
  }
}

void siconos::simulation::HybridTimeStepping::computeRungeKuttaStep(bool first_stage_known) {
  loadInitialState();
  runge_kutta::explicitStep(
      table_,
      [this](double t, const SiconosVector& q, const SiconosVector& v,
             Eigen::Ref<SiconosVector> a) { computeAcceleration(t, q, v, a); },
      startingTime(), timeStep(), q_, v_, work_, first_stage_known);
  statistics_.runge_kutta_steps++;
}

double siconos::simulation::HybridTimeStepping::scaledError() {
  runge_kutta::errorEstimate(table_, timeStep(), work_, q_error_, v_error_);
  const double errors[] = {
      step_control::scaledDifference(q_, q_ - q_error_, options_.position_tolerance,
                                     options_.relative_tolerance),
      step_control::scaledDifference(v_, v_ - v_error_, options_.velocity_tolerance,
                                     options_.relative_tolerance)};
  // a NaN must reject the step
  return std::isnan(errors[0]) || errors[0] > errors[1] ? errors[0] : errors[1];
}

void siconos::simulation::HybridTimeStepping::computeAdaptiveStep() {
  const double remaining = _eventsManager->finalTime() - startingTime();
  bool first_attempt = true;
  while (true) {
    const double h = timeStep();
    computeRungeKuttaStep(!first_attempt);
    const double error = scaledError();
    double factor =
        step_control::stepFactor(error, table_.estimateOrder(), options_.safety_factor,
                                 options_.decrease_factor, options_.increase_factor);
    const bool accepted = error <= 1.;
    const bool at_h_min = h <= options_.h_min * (1. + 1e-10);
    if (!accepted && at_h_min) {
      if (options_.stop_at_h_min)
        THROW_EXCEPTION("HybridTimeStepping: step rejected with h_min, near time " +
                        std::to_string(startingTime()) + ".");
      statistics_.forced++;
    }
    if (accepted || at_h_min) {
      // no increase just after a rejection
      if (!first_attempt) factor = std::min(1., factor);
      next_step_ = std::clamp(factor * h, options_.h_min, options_.h_max);
      if (h < remaining * (1. - 1e-10)) {
        statistics_.smallest_step = std::min(statistics_.smallest_step, h);
        statistics_.largest_step = std::max(statistics_.largest_step, h);
      }
      return;
    }
    statistics_.rejected++;
    first_attempt = false;
    TimeStepping::setNextTimeStep(
        std::max(options_.h_min, std::min(factor, options_.safety_factor) * h));
  }
}

void siconos::simulation::HybridTimeStepping::advanceToEvent() {
  if (_stepIsRejected)
    updateForTimeStep();  // same model, only the length of the step changes
  else {
    if (adaptive_)
      TimeStepping::setNextTimeStep(
          step_control::fitToEnd(next_step_, _eventsManager->finalTime() - startingTime()));
    initialize();
  }
  _stepIsRejected = false;
  _stepIsComputed = false;
  updateSystems();

  if (adaptive_)
    computeAdaptiveStep();
  else
    computeRungeKuttaStep(false);

  // state at the end of the step, with the forces saved in the memories by nextStep()
  setState(q_, v_);
  for (auto& ds : systems_) {
    ds->computeForces(ds->velocity_read(), ds->q_read(), nextTime());
    ds->resetAllNonSmoothParts();
  }

  _solverInfo = 0;
  _linearStep = true;  // no Newton loop, see stepSucceeded()
  _stepIsComputed = true;
  _computedStepIndex = _eventsManager->index();
}
