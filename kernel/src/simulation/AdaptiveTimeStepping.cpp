// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "AdaptiveTimeStepping.hpp"

#include <algorithm>
#include <cmath>
#include <string>

#include "EventsManager.hpp"
#include "Interaction.hpp"
#include "NewtonEulerDS.hpp"
#include "NewtonImpactFrictionNSL.hpp"
#include "NewtonImpactNSL.hpp"
#include "NewtonImpactRollingFrictionNSL.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "OneStepIntegrator.hpp"
#include "SecondOrderDS.hpp"
#include "SiconosException.hpp"
#include "TimeDiscretisation.hpp"

namespace {

/** relative difference below which two lengths of step are the same */
constexpr double same_step = 1e-10;

/** largest = max(largest, value). A NaN is kept, whatever the values which follow */
void keepLargest(double& largest, double value) {
  if (std::isnan(value) || value > largest) largest = value;
}

/** \return true if y[0](0) is a gap and lambda[1](0) its impulse */
bool isUnilateralContact(const siconos::modeling::Interaction& inter) {
  auto* law = inter.nonSmoothLaw().get();
  if (!dynamic_cast<const siconos::modeling::NewtonImpactNSL*>(law) &&
      !dynamic_cast<const siconos::modeling::NewtonImpactFrictionNSL*>(law) &&
      !dynamic_cast<const siconos::modeling::NewtonImpactRollingFrictionNSL*>(law))
    return false;
  return inter.lowerLevelForOutput() == 0 && inter.upperLevelForOutput() >= 1 &&
         inter.lowerLevelForInput() <= 1 && inter.upperLevelForInput() >= 1;
}

/** apply a function to the unilateral contacts of a simulation */
template <class F>
void forEachContact(const siconos::simulation::Simulation& simulation, F&& f) {
  if (simulation.indexSetsSize() == 0) return;
  auto indexSet0 = simulation.topology().indexSet0();
  if (!indexSet0) return;
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  for (std::tie(ui, uiend) = indexSet0->vertices(); ui != uiend; ++ui) {
    auto inter = indexSet0->bundle(*ui);
    if (isUnilateralContact(*inter)) f(inter);
  }
}

bool isClosed(const siconos::modeling::Interaction& inter) {
  auto lambda = inter.lambda(1);
  return lambda && lambda->size() > 0 && (*lambda)(0) > 0.;
}

}  // namespace

double siconos::simulation::step_control::violation(double y_k, double y_kp1, double travel,
                                                    bool was_closed, bool is_closed) {
  if (std::isnan(y_k) || std::isnan(y_kp1) || std::isnan(travel))
    return std::numeric_limits<double>::quiet_NaN();
  const double penetration = std::max(0., -y_kp1) - std::max(0., -y_k);
  if (!is_closed || was_closed) return std::max(0., penetration);
  return std::max({0., penetration, y_k, travel});
}

double siconos::simulation::step_control::scaledDifference(
    const Eigen::Ref<const siconos::algebra::SiconosVector>& a,
    const Eigen::Ref<const siconos::algebra::SiconosVector>& b, double atol, double rtol) {
  double result = 0.;
  for (Eigen::Index i = 0; i < a.size(); ++i) {
    const double d =
        std::abs(a(i) - b(i)) / (atol + rtol * std::max(std::abs(a(i)), std::abs(b(i))));
    keepLargest(result, d);
  }
  return result;
}

double siconos::simulation::step_control::rotationAngle(
    const Eigen::Ref<const Eigen::Vector4d>& a, const Eigen::Ref<const Eigen::Vector4d>& b) {
  // vector and scalar parts of conj(a) b
  const Eigen::Vector3d va = a.tail<3>(), vb = b.tail<3>();
  const Eigen::Vector3d v = a(0) * vb - b(0) * va - va.cross(vb);
  return 2. * std::atan2(v.norm(), std::abs(a.dot(b)));
}

double siconos::simulation::step_control::stepFactor(double error, int order, double safety,
                                                     double f_min, double f_max) {
  if (std::isnan(error)) return f_min;
  if (error <= 0.) return f_max;
  return std::clamp(safety * std::pow(error, -1. / (order + 1)), f_min, f_max);
}

double siconos::simulation::step_control::fitToEnd(double h, double remaining) {
  if (remaining > h * (1. + same_step) && remaining < 2. * h * (1. - same_step))
    return 0.5 * remaining;
  return h;
}

siconos::simulation::AdaptiveTimeStepping::AdaptiveTimeStepping(
    std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> nsds, double h0,
    const AdaptiveStepOptions& options,
    std::shared_ptr<siconos::integrators::OneStepIntegrator> osi,
    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem> osnspb)
    : TimeStepping(nsds, std::make_shared<TimeDiscretisation>(nsds->t0(), h0), osi, osnspb),
      options_{options},
      next_step_{h0} {
  const auto& o = options_;
  if (!(o.h_min > 0.) || !(o.h_min <= o.h_max) || !std::isfinite(o.h_max))
    THROW_EXCEPTION("AdaptiveTimeStepping: 0 < h_min <= h_max required, both must be given.");
  if (!(o.violation_tolerance > 0.))
    THROW_EXCEPTION(
        "AdaptiveTimeStepping: violation_tolerance must be given and positive (infinity: "
        "criterion not used).");
  if (!(h0 >= o.h_min && h0 <= o.h_max))
    THROW_EXCEPTION("AdaptiveTimeStepping: the first step must be between h_min and h_max.");
  if (!(o.decrease_factor > 0. && o.decrease_factor < 1.) || !(o.increase_factor >= 1.))
    THROW_EXCEPTION(
        "AdaptiveTimeStepping: 0 < decrease_factor < 1 and increase_factor >= 1 required.");
  if (o.halving && (!(o.position_tolerance > 0.) || !(o.relative_tolerance >= 0.) ||
                    !(o.safety_factor > 0. && o.safety_factor <= 1.)))
    THROW_EXCEPTION(
        "AdaptiveTimeStepping: with halving, position_tolerance must be given and positive, "
        "relative_tolerance >= 0 and 0 < safety_factor <= 1 are required.");
}

void siconos::simulation::AdaptiveTimeStepping::setNextTimeStep(double h) {
  if (stepIsPending())
    THROW_EXCEPTION(
        "AdaptiveTimeStepping::setNextTimeStep: a step is computed, call nextStep() first.");
  if (!(h > 0.)) THROW_EXCEPTION("AdaptiveTimeStepping::setNextTimeStep: h must be positive.");
  next_step_ = std::clamp(h, options_.h_min, options_.h_max);
  successes_ = 0;
}

void siconos::simulation::AdaptiveTimeStepping::saveClosedContacts() {
  closed_contacts_.clear();
  forEachContact(*this, [this](auto& inter) {
    if (isClosed(*inter)) closed_contacts_.push_back(inter);
  });
  std::sort(closed_contacts_.begin(), closed_contacts_.end());
}

double siconos::simulation::AdaptiveTimeStepping::computeViolation() const {
  const double h = timeStep();
  double result = 0.;
  forEachContact(*this, [&](auto& inter) {
    const bool was_closed =
        std::binary_search(closed_contacts_.begin(), closed_contacts_.end(), inter);
    const double velocity = inter->y_k(1)(0);
    const double travel = std::isnan(velocity) ? velocity : h * std::max(0., -velocity);
    const double v = step_control::violation(inter->y_k(0)(0), (*inter->y(0))(0), travel,
                                             was_closed, isClosed(*inter));
    keepLargest(result, v);
  });
  return result;
}

bool siconos::simulation::AdaptiveTimeStepping::contactCloses() const {
  bool closes = false;
  forEachContact(*this, [&](auto& inter) {
    closes = closes ||
             (isClosed(*inter) &&
              !std::binary_search(closed_contacts_.begin(), closed_contacts_.end(), inter));
  });
  return closes;
}

std::vector<siconos::algebra::SiconosVector>
siconos::simulation::AdaptiveTimeStepping::positions() const {
  std::vector<siconos::algebra::SiconosVector> result;
  auto& graph = *nonSmoothDynamicalSystem()->dynamicalSystems();
  for (auto& vi : graph) {
    auto ds = graph.bundle(vi);
    if (auto second = std::dynamic_pointer_cast<siconos::modeling::SecondOrderDS>(ds))
      result.emplace_back(second->q_read());
    else
      result.emplace_back(ds->x_read());
  }
  return result;
}

double siconos::simulation::AdaptiveTimeStepping::difference(
    const std::vector<siconos::algebra::SiconosVector>& other) const {
  const auto current = positions();
  const auto& o = options_;
  double result = 0.;
  std::size_t i = 0;
  auto& graph = *nonSmoothDynamicalSystem()->dynamicalSystems();
  for (auto& vi : graph) {
    const auto &a = current[i], &b = other.at(i);
    ++i;
    double d;
    if (std::dynamic_pointer_cast<siconos::modeling::NewtonEulerDS>(graph.bundle(vi))) {
      if (!(o.rotation_tolerance > 0.))
        THROW_EXCEPTION(
            "AdaptiveTimeStepping: with halving, rotation_tolerance must be given and "
            "positive for a NewtonEulerDS.");
      d = step_control::scaledDifference(a.head<3>(), b.head<3>(), o.position_tolerance,
                                         o.relative_tolerance);
      const double angle =
          step_control::rotationAngle(a.tail<4>(), b.tail<4>()) / o.rotation_tolerance;
      keepLargest(d, angle);
    } else
      d = step_control::scaledDifference(a, b, o.position_tolerance, o.relative_tolerance);
    keepLargest(result, d);
  }
  return result;
}

int siconos::simulation::AdaptiveTimeStepping::smoothOrder() const {
  for (auto& osi : *_allOSI)
    if (osi->theta() != 0.5) return 1;
  return 2;
}

void siconos::simulation::AdaptiveTimeStepping::computeAndCheck(Trial& trial) {
  TimeStepping::advanceToEvent();
  statistics_.computed++;
  unsigned int* rejection = nullptr;
  if (!stepSucceeded())
    rejection = &statistics_.rejected_solver;
  else if (std::isfinite(options_.violation_tolerance)) {
    const double violation = computeViolation();
    keepLargest(trial.violation, violation);
    if (!(violation <= options_.violation_tolerance))
      rejection = &statistics_.rejected_violation;
  }
  if (!trial.rejection) trial.rejection = rejection;
}

siconos::simulation::AdaptiveTimeStepping::Trial
siconos::simulation::AdaptiveTimeStepping::computeWithHalving(
    double h, bool complete,
    std::shared_ptr<const siconos::modeling::NonSmoothDynamicalSystem::Memories>& start) {
  Trial trial;
  trial.factor = options_.increase_factor;

  // one step h: only its positions are used, its violation is not a criterion
  TimeStepping::advanceToEvent();
  statistics_.computed++;
  if (!stepSucceeded()) {
    trial.rejection = &statistics_.rejected_solver;
    if (!complete) return trial;
  }
  const auto coarse = positions();
  bool closing = contactCloses();

  // first step h/2
  start = nonSmoothDynamicalSystem()->copyMemories();
  rejectStep(0.5 * h);
  computeAndCheck(trial);
  if (trial.rejection && !complete) return trial;
  closing = closing || contactCloses();

  // The state at the middle goes to the memories, and the next event is the end of the second
  // step. The flag of the rejected steps is also right here: same model and same contacts for
  // the next step, which must be computed before nextStep().
  Simulation::processEvents();
  _stepIsRejected = true;
  saveClosedContacts();

  // second step h/2
  computeAndCheck(trial);
  if (trial.rejection && !complete) return trial;
  closing = closing || contactCloses();

  if (!closing || options_.halving_at_impacts) {
    const double error = difference(coarse);
    trial.factor =
        step_control::stepFactor(error, closing ? 0 : smoothOrder(), options_.safety_factor,
                                 options_.decrease_factor, options_.increase_factor);
    if (!(error <= 1.) && !trial.rejection) trial.rejection = &statistics_.rejected_error;
  }
  return trial;
}

void siconos::simulation::AdaptiveTimeStepping::advanceToEvent() {
  checkRejectStep();
  if (std::isfinite(options_.violation_tolerance) && _skip_last_updateOutput)
    THROW_EXCEPTION(
        "AdaptiveTimeStepping: the violation needs the output at the end of the step, see "
        "setSkipLastUpdateOutput().");

  // before the multipliers are reset
  saveClosedContacts();

  const double remaining = _eventsManager->finalTime() - startingTime();
  const unsigned int k = _eventsManager->index();
  double h = step_control::fitToEnd(next_step_, remaining);
  TimeStepping::setNextTimeStep(h);

  std::shared_ptr<const siconos::modeling::NonSmoothDynamicalSystem::Memories> start;
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> closed_at_start;
  if (options_.halving) closed_at_start = closed_contacts_;

  bool first_attempt = true;
  Trial trial;
  while (true) {
    h = timeStep();
    const bool at_h_min = step_control::isSmallest(h, options_.h_min);
    if (options_.halving)
      trial = computeWithHalving(h, at_h_min && !options_.stop_at_h_min, start);
    else {
      trial = Trial{};
      computeAndCheck(trial);
    }
    if (!trial.rejection && user_criterion_ && !(user_criterion_(*this) <= 1.))
      trial.rejection = &statistics_.rejected_user;

    if (trial.rejection && at_h_min) {
      if (options_.stop_at_h_min)
        THROW_EXCEPTION(
            "AdaptiveTimeStepping: step rejected with h_min, near time " +
            std::to_string(startingTime()) + " (" +
            (trial.rejection == &statistics_.rejected_solver ? "solver or Newton loop"
             : trial.rejection == &statistics_.rejected_violation
                 ? "violation of the constraints"
             : trial.rejection == &statistics_.rejected_error ? "comparison with two steps h/2"
                                                              : "criterion of the user") +
            ").");
      statistics_.forced++;
    }
    if (!trial.rejection || at_h_min) break;

    (*trial.rejection)++;
    first_attempt = false;
    // the estimate gives its own factor, always smaller than 1 after a rejection
    const double factor = trial.rejection == &statistics_.rejected_error
                              ? std::min(trial.factor, options_.safety_factor)
                              : options_.decrease_factor;
    next_step_ = std::max(options_.h_min, factor * h);
    if (_eventsManager->index() != k) {
      // rejected after the first step h/2: back to the beginning of the step
      _eventsManager->returnTo(k);
      nonSmoothDynamicalSystem()->restoreMemories(*start);
      closed_contacts_ = closed_at_start;
      _computedStepIndex = k;
    }
    rejectStep(next_step_);
  }

  accepted_step_ = h;
  statistics_.accepted++;
  if (h < remaining * (1. - same_step)) {
    statistics_.smallest_step = std::min(statistics_.smallest_step, h);
    statistics_.largest_step = std::max(statistics_.largest_step, h);
  }
  statistics_.largest_violation = std::max(statistics_.largest_violation, trial.violation);

  // length of the next step
  if (options_.halving) {
    const double factor = first_attempt ? trial.factor : std::min(1., trial.factor);
    next_step_ = std::clamp(factor * h, options_.h_min, options_.h_max);
    return;
  }
  successes_ = first_attempt ? successes_ + 1 : 0;
  if (successes_ >= options_.steps_before_increase) {
    next_step_ = std::min(options_.h_max, options_.increase_factor * next_step_);
    successes_ = 0;
  }
}
