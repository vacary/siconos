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
#include "Event.hpp"
#include "EventsManager.hpp"
#include "Interaction.hpp"
#include "LagrangianDS.hpp"
#include "LagrangianScleronomousR.hpp"
#include "LinearComplementarityProblem.h"
#include "MoreauJeanOSI.hpp"
#include "NewtonImpactNSL.hpp"
#include "NonSmoothDrivers.h"
#include "NonSmoothDynamicalSystem.hpp"
#include "NumericsMatrix.h"
#include "NumericsSolversNamespace.h"
#include "OneStepNSProblem.hpp"
#include "Relation.hpp"
#include "SiconosException.hpp"
#include "TimeDiscretisation.hpp"
#include "lcp_cst.h"

using siconos::algebra::Index;
using siconos::algebra::SiconosDenseMatrix;
using siconos::algebra::SiconosVector;

namespace {

/** interpolated positions checked inside a step, to find a flight or a penetration shorter
 *  than the step */
constexpr int samples = 8;

/** accelerations and multipliers below this value, relative to the accelerations of the
 *  contacts without reaction, are zero */
constexpr double acceleration_tolerance = 1e-10;

/** scaling 1 / sqrt(W_ii), 1 for a row of zeros */
SiconosVector scaling(const SiconosDenseMatrix& W) {
  return W.diagonal().unaryExpr([](double x) { return x > 0. ? 1. / std::sqrt(x) : 1.; });
}

}  // namespace

double siconos::simulation::hybrid::criticalLength(double h, int order,
                                                   const CriticalIntervalOptions& options,
                                                   double smallest) {
  const double tau = options.characteristic_time;
  const int exponent = options.local_order ? order + 1 : order;
  return std::min(h, std::max(smallest, tau * std::pow(h / tau, exponent)));
}

siconos::simulation::hybrid::Bracket siconos::simulation::hybrid::reduceBracket(
    const std::function<double(double)>& f, Bracket x, double width) {
  if (!(x.f_lower > 0.) || !(x.f_upper < 0.) || !(x.lower < x.upper) || !(width > 0.))
    THROW_EXCEPTION("hybrid::reduceBracket: f(lower) > 0, f(upper) < 0 and width > 0.");
  const double k1 = 0.2 / (x.upper - x.lower);
  // slightly less than the width: no additional evaluation because of the round-off errors
  const double target = 0.99 * width;
  const int most = static_cast<int>(std::ceil(std::log2((x.upper - x.lower) / target))) + 1;
  for (int j = 0; x.upper - x.lower > width; ++j) {
    const double length = x.upper - x.lower, middle = x.lower + 0.5 * length;
    const double secant =
        (x.f_lower * x.upper - x.f_upper * x.lower) / (x.f_lower - x.f_upper);
    // secant point moved towards the middle, then kept in the reach of the bisection
    const double side = middle >= secant ? 1. : -1.;
    const double shift = std::max(k1 * length * length, 0.25 * width);
    const double moved = shift <= std::abs(middle - secant) ? secant + side * shift : middle;
    const double reach = 0.5 * target * std::ldexp(1., most - j) - 0.5 * length;
    double s = std::abs(moved - middle) <= reach ? moved : middle - side * std::max(0., reach);
    if (!(s > x.lower && s < x.upper)) s = middle;
    if (!(s > x.lower && s < x.upper)) break;  // two consecutive numbers
    const double value = f(s);
    if (std::isnan(value)) THROW_EXCEPTION("hybrid::reduceBracket: the function is NaN.");
    if (value > 0.) {
      x.lower = s;
      x.f_lower = value;
    } else if (value < 0.) {
      x.upper = s;
      x.f_upper = value;
    } else {  // exact zero: the interval starts there
      x.lower = s;
      x.f_lower = 0.;
      x.upper = std::min(x.upper, s + width);
      break;
    }
  }
  return x;
}

SiconosVector siconos::simulation::hybrid::solveClosed(const SiconosDenseMatrix& W,
                                                       const SiconosVector& b) {
  const SiconosVector d = scaling(W);
  const SiconosDenseMatrix S = d.asDiagonal() * W * d.asDiagonal();
  Eigen::CompleteOrthogonalDecomposition<SiconosDenseMatrix> decomposition;
  decomposition.setThreshold(1e-10);
  decomposition.compute(S);
  const SiconosVector x = decomposition.solve(-d.cwiseProduct(b));
  return d.cwiseProduct(x);
}

SiconosVector siconos::simulation::hybrid::solveComplementarity(const SiconosDenseMatrix& W,
                                                                const SiconosVector& b) {
  const auto n = static_cast<int>(b.size());
  const SiconosVector d = scaling(W);
  SiconosVector q = d.cwiseProduct(b);
  const double size = q.lpNorm<Eigen::Infinity>();
  if (!std::isfinite(size))
    THROW_EXCEPTION("hybrid::solveComplementarity: the accelerations are not finite.");
  if (q.minCoeff() >= 0.) return SiconosVector::Zero(n);
  q /= size;
  SiconosDenseMatrix S = d.asDiagonal() * W * d.asDiagonal();
  S.diagonal().array() += 1e-12;
  // S keeps the ownership of the values
  auto release = [](NumericsMatrix* m) {
    m->dense = nullptr;
    NM_free(m);
  };
  std::unique_ptr<NumericsMatrix, decltype(release)> M(
      NM_create_with_data(NM_DENSE, n, n, S.data()), release);
  std::unique_ptr<SolverOptions, decltype(&solver_options_delete)> solver(
      solver_options_create(SICONOS_LCP_LEMKE), &solver_options_delete);
  LinearComplementarityProblem problem;
  problem.size = n;
  problem.M = M.get();
  problem.q = q.data();
  SiconosVector z = SiconosVector::Zero(n), w = z;
  const int info = linearComplementarity_driver(&problem, z.data(), w.data(), solver.get());
  w = S * z + q;
  if (info != 0 || !(z.minCoeff() >= -1e-9) || !(w.minCoeff() >= -1e-9) ||
      !(z.cwiseMin(w).maxCoeff() <= 1e-9))
    THROW_EXCEPTION(
        "hybrid::solveComplementarity: the problem on the accelerations of the contacts is "
        "not solved.");
  return size * d.cwiseProduct(z);
}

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
  moreau_ = nullptr;
  for (auto& osi : *_allOSI) {
    const auto& integrator = *osi;
    // the class itself: the derived ones (MoreauJeanGOSI...) may have the same getType()
    if (typeid(integrator) != typeid(siconos::integrators::MoreauJeanOSI))
      THROW_EXCEPTION("HybridTimeStepping: the integrator must be a MoreauJeanOSI.");
    if (osi->extraAdditionalTerms())
      THROW_EXCEPTION("HybridTimeStepping: additional terms (control) are not implemented.");
    moreau_ = std::static_pointer_cast<siconos::integrators::MoreauJeanOSI>(osi);
  }

  contacts_.clear();
  if (nsds->getNumberOfInteractions() > 0) {
    if (_allOSI->size() != 1)
      THROW_EXCEPTION("HybridTimeStepping: a single integrator is needed with contacts.");
    if (_allNSProblems->empty() || !(*_allNSProblems)[SICONOS_OSNSP_TS_VELOCITY])
      THROW_EXCEPTION("HybridTimeStepping: a one-step problem is needed with contacts.");
    if (_interman)
      THROW_EXCEPTION("HybridTimeStepping: contact detection is not implemented.");
    if (!(critical_options_.characteristic_time > 0.))
      THROW_EXCEPTION(
          "HybridTimeStepping: with contacts, setCriticalIntervalOptions() is required.");
    auto indexSet0 = topology().indexSet0();
    siconos::graphs::InteractionsGraph::VIterator ui, uiend;
    for (std::tie(ui, uiend) = indexSet0->vertices(); ui != uiend; ++ui) {
      auto inter = indexSet0->bundle(*ui);
      const auto& law = *inter->nonSmoothLaw();
      const auto type = inter->relation()->getSubType();
      if (typeid(law) != typeid(siconos::modeling::NewtonImpactNSL) ||
          (type != siconos::modeling::RelationSubType::ScleronomousR &&
           type != siconos::modeling::RelationSubType::LinearTIR))
        THROW_EXCEPTION(
            "HybridTimeStepping: implemented for unilateral contacts without friction "
            "(NewtonImpactNSL with LagrangianScleronomousR or LagrangianLinearTIR) only.");
      contacts_.push_back(inter);
    }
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

  // columns of the contact matrices, and closed contacts which still exist
  columns_.clear();
  closed_.clear();
  if (contacts_.empty()) {
    closed_now_.clear();
    return;
  }
  auto columns = [&](const std::shared_ptr<siconos::modeling::DynamicalSystem>& system,
                     Index local) {
    Index first = 0;
    for (auto& ds : systems_) {
      if (ds == system) return Columns{local, first, ds->dimension()};
      first += ds->dimension();
    }
    THROW_EXCEPTION("HybridTimeStepping: contact with a system out of the model.");
  };
  auto indexSet0 = topology().indexSet0();
  for (auto& inter : contacts_) {
    const auto& properties = indexSet0->properties(indexSet0->descriptor(inter));
    auto& c = columns_.emplace_back();
    c.push_back(columns(properties.source, properties.source_pos));
    if (properties.target && properties.target != properties.source)
      c.push_back(columns(properties.target, properties.target_pos));
  }
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> kept;
  for (std::size_t i = 0; i < contacts_.size(); ++i)
    if (std::find(closed_now_.begin(), closed_now_.end(), contacts_[i]) != closed_now_.end()) {
      closed_.push_back(static_cast<Index>(i));
      kept.push_back(contacts_[i]);
    }
  closed_now_ = kept;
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

void siconos::simulation::HybridTimeStepping::computeFreeAcceleration(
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

siconos::simulation::HybridTimeStepping::ContactMatrices
siconos::simulation::HybridTimeStepping::contactMatrices(double t,
                                                         const std::vector<Index>& set) {
  const auto n = static_cast<Index>(set.size());
  ContactMatrices m;
  m.G = SiconosDenseMatrix::Zero(n, q_.size());
  for (Index i = 0; i < n; ++i) {
    const auto c = static_cast<std::size_t>(set[static_cast<std::size_t>(i)]);
    auto& inter = *contacts_[c];
    inter.computeOutput(t, 1);  // updates the matrix
    const auto H = std::static_pointer_cast<siconos::modeling::LagrangianR>(inter.relation())
                       ->contactMatrix();
    for (const auto& x : columns_[c])
      m.G.row(i).segment(x.global, x.size) = H.row(0).segment(x.local, x.size);
  }
  m.MiG = m.G.transpose();
  Index first = 0;
  for (auto& ds : systems_) {
    for (Index i = 0; i < n; ++i) {
      auto x = m.MiG.col(i).segment(first, ds->dimension());
      if (!x.isZero(0.)) ds->solveMass(x);
    }
    first += ds->dimension();
  }
  m.W = m.G * m.MiG;
  return m;
}

SiconosVector siconos::simulation::HybridTimeStepping::contactMatrixDotV(
    double t, const std::vector<Index>& set, const SiconosVector& q, const SiconosVector& v) {
  SiconosVector result = SiconosVector::Zero(static_cast<Index>(set.size()));
  setState(q, v);
  std::vector<Index> differentiated;  // positions in the result
  for (std::size_t i = 0; i < set.size(); ++i) {
    auto& inter = *contacts_[static_cast<std::size_t>(set[i])];
    auto relation = std::dynamic_pointer_cast<siconos::modeling::LagrangianScleronomousR>(
        inter.relation());
    if (!relation) continue;  // linear
    if (relation->hasContactMatrixDot()) {
      relation->computeContactMatrixDotV(t, inter);
      result(static_cast<Index>(i)) = relation->contactMatrixDotV()(0);
    } else
      differentiated.push_back(static_cast<Index>(i));
  }
  if (!differentiated.empty()) {
    const double s = difference_;
    for (const auto& [shift, weight] :
         {std::pair{-2., 1.}, std::pair{-1., -8.}, std::pair{1., 8.}, std::pair{2., -1.}}) {
      setState(q + shift * s * v, v);
      for (Index i : differentiated) {
        auto& inter = *contacts_[static_cast<std::size_t>(set[static_cast<std::size_t>(i)])];
        inter.computeOutput(t, 1);
        result(i) += weight * (*inter.y(1))(0) / (12. * s);
      }
    }
  }
  setState(q, v);
  return result;
}

double siconos::simulation::HybridTimeStepping::reactionMargin(const SiconosDenseMatrix& W,
                                                               const SiconosVector& b,
                                                               const SiconosVector& lambda,
                                                               double scale) {
  // slightly more than the tolerance used to close them: no event just after a closing
  const double tolerance = 2. * acceleration_tolerance;
  if (!(scale > 0.)) return tolerance;
  const double margin = W.diagonal().cwiseProduct(lambda).minCoeff() / scale + tolerance;
  if (margin >= 0.) return margin;
  // the multipliers may be not unique
  const SiconosVector w = W * hybrid::solveComplementarity(W, b) + b;
  return w.maxCoeff() <= acceleration_tolerance * scale ? tolerance : margin;
}

void siconos::simulation::HybridTimeStepping::computeAcceleration(
    double t, const SiconosVector& q, const SiconosVector& v, Eigen::Ref<SiconosVector> a) {
  computeFreeAcceleration(t, q, v, a);
  if (closed_.empty()) return;
  const auto m = contactMatrices(t, closed_);
  const SiconosVector curvature = contactMatrixDotV(t, closed_, q, v);
  const SiconosVector b = m.G * a + curvature;
  const double scale = (m.G.cwiseAbs() * a.cwiseAbs() + curvature.cwiseAbs()).maxCoeff();
  const SiconosVector lambda = hybrid::solveClosed(m.W, b);
  a += m.MiG * lambda;
  stage_margins_.push_back(reactionMargin(m.W, b, lambda, scale));
  stage_lambdas_.push_back(lambda);
}

SiconosVector siconos::simulation::HybridTimeStepping::project(double t) {
  double previous = std::numeric_limits<double>::infinity();
  for (int i = 0; i < 10; ++i) {
    const SiconosVector all = gaps(t, q_, v_);
    SiconosVector g(static_cast<Index>(closed_.size()));
    for (std::size_t j = 0; j < closed_.size(); ++j)
      g(static_cast<Index>(j)) = all(closed_[j]);
    // stops at the round-off errors, or with redundant contacts which do not agree
    const double largest = g.lpNorm<Eigen::Infinity>();
    if (!(largest > 0.) || largest > 0.5 * previous) break;
    previous = largest;
    const auto m = contactMatrices(t, closed_);
    q_ += m.MiG * hybrid::solveClosed(m.W, g);
  }
  setState(q_, v_);
  const auto m = contactMatrices(t, closed_);
  const SiconosVector impulses = hybrid::solveClosed(m.W, m.G * v_);
  v_ += m.MiG * impulses;
  return impulses;
}

void siconos::simulation::HybridTimeStepping::chooseClosedContacts(
    double t, double h, const SiconosVector& speeds) {
  closed_.clear();
  closed_next_.clear();
  SiconosVector a(q_.size());
  computeFreeAcceleration(t, q_, v_, a);
  std::vector<Index> all(contacts_.size());
  for (std::size_t i = 0; i < all.size(); ++i) all[i] = static_cast<Index>(i);
  const auto m = contactMatrices(t, all);
  const SiconosVector u = m.G * v_, curvature = contactMatrixDotV(t, all, q_, v_),
                      b = m.G * a + curvature, g = gaps(t, q_, v_);
  const double tau = critical_options_.characteristic_time;

  // height of a neglected bounce, for an acceleration
  auto height = [&](double acceleration) {
    const double x = acceleration * tau * h;
    return adaptive_ ? std::min(x, 0.5 * options_.position_tolerance) : x;
  };
  auto small = [&](Index i, double acceleration) {
    const double x = height(acceleration);
    // errors of the critical interval on the gap and on the velocity
    const double gap = 2. * h * (speeds(i) + std::abs(u(i)));
    const double velocity =
        (10. * h / tau + 1e-12) * (m.G.row(i).cwiseAbs() * v_.cwiseAbs())(0);
    return g(i) <= x + gap && std::abs(u(i)) <= std::sqrt(2. * acceleration * x) + velocity;
  };

  // candidates, with the largest possible acceleration, then with their own one
  const SiconosVector scales = m.G.cwiseAbs() * a.cwiseAbs() + curvature.cwiseAbs();
  const double scale = scales.maxCoeff();
  std::vector<Index> set;
  for (Index i : all)
    if (small(i, scale)) set.push_back(i);
  while (!set.empty()) {
    const SiconosDenseMatrix W = m.W(set, set);
    const SiconosVector bs = b(set), lambda = hybrid::solveComplementarity(W, bs),
                        w = W * lambda + bs;
    std::vector<Index> kept;
    for (std::size_t j = 0; j < set.size(); ++j) {
      const auto k = static_cast<Index>(j);
      if (small(set[j], std::max({0., -bs(k), W(k, k) * lambda(k)}))) kept.push_back(set[j]);
    }
    if (kept.size() == set.size()) {
      for (std::size_t j = 0; j < set.size(); ++j)
        if (w(static_cast<Index>(j)) <= acceleration_tolerance * scale)
          closed_.push_back(set[j]);
      break;
    }
    set = kept;
  }
  for (Index i : closed_) closed_next_.push_back(contacts_[static_cast<std::size_t>(i)]);
}

void siconos::simulation::HybridTimeStepping::setNextTimeStep(double h) {
  if (!adaptive_) {
    TimeStepping::setNextTimeStep(h);
    grid_is_cut_ = false;  // new regular instants, from the current one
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

void siconos::simulation::HybridTimeStepping::computeRungeKuttaStep(double h,
                                                                    bool first_stage_known) {
  loadInitialState();
  stage_lambdas_.resize(first_stage_known && !closed_.empty() ? 1 : 0);
  stage_margins_.resize(stage_lambdas_.size());
  runge_kutta::explicitStep(
      table_,
      [this](double t, const SiconosVector& q, const SiconosVector& v,
             Eigen::Ref<SiconosVector> a) { computeAcceleration(t, q, v, a); },
      startingTime(), h, q_, v_, work_, first_stage_known);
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
    computeRungeKuttaStep(h, !first_attempt);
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

void siconos::simulation::HybridTimeStepping::setCriticalIntervalOptions(
    const CriticalIntervalOptions& options) {
  if (!(options.characteristic_time > 0.) || !std::isfinite(options.characteristic_time) ||
      !(options.minimal_length >= 0.))
    THROW_EXCEPTION(
        "HybridTimeStepping: characteristic_time must be given and positive, and "
        "minimal_length >= 0.");
  critical_options_ = options;
}

double siconos::simulation::HybridTimeStepping::smallestStep() const {
  return 2. * static_cast<double>(_eventsManager->getGapLimitEvents()) *
         _eventsManager->currentEvent()->getTick();
}

void siconos::simulation::HybridTimeStepping::chooseStepEnd() {
  const double t = startingTime();
  if (adaptive_) {
    TimeStepping::setNextTimeStep(
        step_control::fitToEnd(next_step_, _eventsManager->finalTime() - t));
    return;
  }
  if (!grid_is_cut_) {
    // the instants of the time discretisation
    grid_origin_ = t;
    grid_count_ = 1;
    grid_step_ = timeStep();
    return;
  }
  double end = grid_origin_ + grid_count_ * grid_step_;
  while (end - t <= std::max(smallestStep(), 1e-10 * grid_step_))
    end = grid_origin_ + ++grid_count_ * grid_step_;
  TimeStepping::setNextTimeStep(end - t);
}

SiconosVector siconos::simulation::HybridTimeStepping::gaps(double t, const SiconosVector& q,
                                                            const SiconosVector& v) {
  setState(q, v);
  moreau_->updateOutput(t, 0);
  SiconosVector result(static_cast<siconos::algebra::Index>(contacts_.size()));
  siconos::algebra::Index i = 0;
  for (auto& inter : contacts_) result(i++) = (*inter->y(0))(0);
  return result;
}

bool siconos::simulation::HybridTimeStepping::locateEvent(double& h, double critical_length) {
  const double t = startingTime(), H = h;
  const SiconosVector q_end = q_, v_end = v_;
  loadInitialState();
  const SiconosVector q_start = q_, v_start = v_;

  // Just after an impact, the gap may be slightly negative while the contact opens: each gap
  // is measured from this value. A contact at the beginning of the step is then at zero.
  const SiconosVector start = gaps(t, q_start, v_start);
  const SiconosVector reference = start.cwiseMin(0.);
  std::vector<bool> is_open(contacts_.size(), true);
  for (Index i : closed_) is_open[static_cast<std::size_t>(i)] = false;
  auto smallest_gap = [&](const SiconosVector& g) {
    double value = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < is_open.size(); ++i) {
      if (!is_open[i]) continue;
      const auto k = static_cast<Index>(i);
      if (std::isnan(g(k))) THROW_EXCEPTION("HybridTimeStepping: a gap is NaN.");
      value = std::min(value, g(k) - reference(k));
    }
    return value;
  };
  // event function: gaps of the open contacts, reactions of the closed ones
  SiconosVector unused(q_.size());
  auto smallest = [&](double s, const SiconosVector& q, const SiconosVector& v) {
    const double value = smallest_gap(gaps(t + s, q, v));
    if (closed_.empty()) return value;
    computeAcceleration(t + s, q, v, unused);
    return std::min(value, stage_margins_.back());
  };
  // true value after a duration s, and the state before the impact
  SiconosVector q_before = q_start, v_before = v_start;
  bool other_steps = false;
  auto f = [&](double s) {
    other_steps = true;
    computeRungeKuttaStep(s, true);
    statistics_.location_steps++;
    const double value = smallest(s, q_, v_);
    if (value >= 0.) {
      q_before = q_;
      v_before = v_;
    }
    return value;
  };

  // 1 - an interval with a change of sign. Inside the step, cubic interpolation of the
  // positions and reactions at the stages (cheap), then check with the Runge-Kutta method if
  // one is negative
  std::vector<double> suspects;
  for (std::size_t i = 1; i < stage_margins_.size(); ++i) {
    const double c = table_.c(static_cast<Index>(i));
    if (stage_margins_[i] < 0. && c > 0. && c < 1.) suspects.push_back(c);
  }
  for (int i = 1; i < samples; ++i) {
    const double r = static_cast<double>(i) / samples, m = 1. - r;
    const SiconosVector q = m * m * (1. + 2. * r) * q_start + r * r * (3. - 2. * r) * q_end +
                            r * m * H * (m * v_start - r * v_end);
    if (smallest_gap(gaps(t + r * H, q, v_start)) < 0.) suspects.push_back(r);
  }
  std::sort(suspects.begin(), suspects.end());
  double f_start = smallest_gap(start);
  if (!closed_.empty()) f_start = std::min(f_start, stage_margins_.front());
  hybrid::Bracket x{0., H, f_start, smallest(H, q_end, v_end)};
  for (double r : suspects) {
    const double value = f(r * H);
    if (value >= 0.) continue;  // grazing
    x.upper = r * H;
    x.f_upper = value;
    break;
  }
  // the multipliers of the stages are those of the step kept
  auto keep = [&](double length, const SiconosVector& q, const SiconosVector& v) {
    if (other_steps && !closed_.empty() && length > 0.)
      computeRungeKuttaStep(length, true);
    else {
      q_ = q;
      v_ = v;
    }
  };
  if (x.f_upper >= 0.) {
    keep(H, q_end, v_end);
    return false;
  }

  // 2 - lower end: a contact which has just opened is at zero at the beginning of the step
  const double width = 0.25 * critical_length;
  if (!(x.f_lower > 0.)) {
    double s = x.upper;
    while (!(x.f_lower > 0.) && (s *= 0.5) > width) {
      const double value = f(s);
      if (value > 0.) {
        x.lower = s;
        x.f_lower = value;
      } else {
        x.upper = s;
        x.f_upper = value;
      }
    }
  }

  // 3 - location
  if (x.f_lower > 0. && x.f_upper < 0.) x = hybrid::reduceBracket(f, x, width);
  h = x.f_lower >= 0. && x.lower > std::max(width, smallestStep()) ? x.lower : 0.;
  keep(h, q_before, v_before);
  return true;
}

void siconos::simulation::HybridTimeStepping::finishState() {
  setState(q_, v_);
  for (auto& ds : systems_) ds->computeForces(ds->velocity_read(), ds->q_read(), nextTime());
  if (!contacts_.empty()) moreau_->updateOutput(nextTime());
}

void siconos::simulation::HybridTimeStepping::finishSmoothStep() {
  // impulses of the closed contacts: integral of the reactions, and projection
  SiconosVector impulses = SiconosVector::Zero(static_cast<Index>(closed_.size()));
  if (!closed_.empty()) {
    for (Index i = 0; i < table_.b.size(); ++i)
      impulses += timeStep() * table_.b(i) * stage_lambdas_[static_cast<std::size_t>(i)];
    impulses += project(nextTime());
  }
  finishState();
  for (auto& ds : systems_) ds->resetAllNonSmoothParts();
  for (auto& inter : contacts_) inter->resetAllLambda();
  for (std::size_t i = 0; i < closed_.size(); ++i) {
    auto& inter = *contacts_[static_cast<std::size_t>(closed_[i])];
    (*inter.lambda(1))(0) = impulses(static_cast<Index>(i));
    inter.computeInput(nextTime(), 1);
  }
  closed_next_ = closed_now_;
  is_critical_ = false;
  _solverInfo = 0;
  _linearStep = true;  // no Newton loop, see stepSucceeded()
}

void siconos::simulation::HybridTimeStepping::computeCriticalInterval(double h) {
  if (++intervals_in_step_ > critical_options_.max_per_step)
    THROW_EXCEPTION(
        "HybridTimeStepping: more than " + std::to_string(critical_options_.max_per_step) +
        " critical intervals in one step, near time " + std::to_string(startingTime()) +
        ", see CriticalIntervalOptions::max_per_step.");
  if (std::abs(timeStep() - h) > 1e-10 * h) TimeStepping::setNextTimeStep(h);
  updateForTimeStep();
  // the location has modified the state
  nonSmoothDynamicalSystem()->rollbackState();

  // The contacts which close, and the closed ones, must be in the one-step problem. Their
  // distance may be larger than the prediction of the integrator, h |u| / 2, when the
  // velocity is small.
  double largest = 0.;
  loadInitialState();
  const SiconosVector now = gaps(startingTime(), q_, v_);
  moreau_->updateOutput(startingTime(), 1);
  SiconosVector speeds(now.size());
  for (Index i = 0; i < now.size(); ++i)
    speeds(i) = (*contacts_[static_cast<std::size_t>(i)]->y(1))(0);
  computeRungeKuttaStep(h, false);
  const SiconosVector end = gaps(startingTime() + h, q_, v_);
  for (Index i = 0; i < now.size(); ++i)
    if (end(i) <= 0.) largest = std::max(largest, now(i));
  for (Index i : closed_) largest = std::max(largest, now(i) + h * std::max(0., speeds(i)));
  nonSmoothDynamicalSystem()->rollbackState();
  const double threshold = moreau_->constraintActivationThreshold();
  moreau_->setConstraintActivationThreshold(std::max(threshold, largest));
  try {
    resetLambdas();
    newtonSolve(_newtonTolerance, _newtonMaxIteration);
  } catch (...) {
    moreau_->setConstraintActivationThreshold(threshold);
    throw;
  }
  moreau_->setConstraintActivationThreshold(threshold);
  if (_solverInfo != 0)
    THROW_EXCEPTION(
        "HybridTimeStepping: the one-step problem of a critical interval is not "
        "solved, near time " +
        std::to_string(startingTime()) +
        ". With redundant contacts its matrix is singular: try another solver, "
        "for example LCP(SICONOS_LCP_PGS) or LCP(SICONOS_LCP_ENUM).");

  // closed contacts after the interval
  closed_.clear();
  Index first = 0;
  for (auto& ds : systems_) {
    q_.segment(first, ds->dimension()) = ds->q_read();
    v_.segment(first, ds->dimension()) = ds->velocity_read();
    first += ds->dimension();
  }
  // The projection may put other contacts at rest on their constraints, which are then closed
  // too (third support of a beam): the choice is made again as long as it adds contacts
  std::size_t previous;
  do {
    previous = closed_.size();
    chooseClosedContacts(nextTime(), h, speeds.cwiseAbs());
    if (closed_.empty()) break;
    const SiconosVector impulses = project(nextTime());
    for (std::size_t i = 0; i < closed_.size(); ++i)
      (*contacts_[static_cast<std::size_t>(closed_[i])]->lambda(1))(0) +=
          impulses(static_cast<Index>(i));
  } while (closed_.size() > previous);
  finishState();
  for (auto& ds : systems_) ds->resetAllNonSmoothParts();
  for (auto& inter : contacts_) inter->computeInput(nextTime(), 1);
  is_critical_ = true;
  statistics_.critical_intervals++;
  statistics_.longest_critical_interval = std::max(statistics_.longest_critical_interval, h);
}

void siconos::simulation::HybridTimeStepping::advanceToEvent() {
  bool critical = critical_is_next_ && !_stepIsRejected;
  critical_is_next_ = false;
  const bool rejected = _stepIsRejected;
  if (rejected)
    updateForTimeStep();  // same model, only the length of the step changes
  else {
    if (critical)
      TimeStepping::setNextTimeStep(critical_length_);
    else
      chooseStepEnd();
    initialize();
  }
  // the length asked by the user, in rejectStep(), is not estimated
  const bool estimate = adaptive_ && !rejected && !critical;
  _stepIsRejected = false;
  _stepIsComputed = false;
  if (!rejected) closed_now_ = closed_next_;
  updateSystems();
  if (!contacts_.empty()) {
    const double h = adaptive_ ? next_step_ : grid_step_;
    difference_ = std::max(h / 16., 1e-6 * critical_options_.characteristic_time);
  }

  if (critical)
    computeCriticalInterval(timeStep());
  else {
    if (estimate)
      computeAdaptiveStep();
    else
      computeRungeKuttaStep(timeStep(), false);

    double h = timeStep();
    bool complete = true;
    if (!contacts_.empty()) {
      const double epsilon = std::numeric_limits<double>::epsilon();
      const double smallest = std::max(
          {smallestStep(), critical_options_.minimal_length,
           400. * epsilon * std::max(std::abs(startingTime()), std::abs(nextTime()))});
      double length = hybrid::criticalLength(adaptive_ ? h : grid_step_, table_.order,
                                             critical_options_, smallest);
      if (adaptive_) {
        // the error on the positions is the length times the jump of the velocity
        const double speed = std::max(v_.lpNorm<Eigen::Infinity>(), 1e-300);
        length =
            std::max(smallest, std::min(length, 0.5 * options_.position_tolerance / speed));
      }
      const double whole = h;
      if (locateEvent(h, length)) {
        grid_is_cut_ = true;
        complete = false;
        if (whole - h < smallest) {
          // event at the very end of the step: the interval starts earlier
          h = whole - length > smallest ? whole - length : 0.;
          if (h > 0.) computeRungeKuttaStep(h, true);
        }
        // no tiny step after the interval
        critical_length_ = whole - h - length > smallestStep() ? length : whole - h;
        critical = h == 0.;
        if (critical)
          computeCriticalInterval(critical_length_);
        else {
          critical_is_next_ = true;
          TimeStepping::setNextTimeStep(h);
        }
      }
    }
    if (!critical) finishSmoothStep();
    if (complete) intervals_in_step_ = 0;
  }

  _stepIsComputed = true;
  _computedStepIndex = _eventsManager->index();
}
