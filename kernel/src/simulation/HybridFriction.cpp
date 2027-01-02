// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "HybridFriction.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <string>
#include <utility>

#include "SiconosException.hpp"

using siconos::algebra::Index;
using siconos::algebra::SiconosDenseMatrix;
using siconos::algebra::SiconosVector;
using Mode = siconos::simulation::hybrid::ContactState::Mode;

namespace siconos::simulation::hybrid {
namespace {

/** rows of the constraints and directions of the reactions, see FrictionProblem */
struct Selection {
  SiconosDenseMatrix R{}, C{};
  std::vector<std::size_t> contact{};  // of each row
};

Selection select(const std::vector<double>& mu, const std::vector<ContactState>& states) {
  Selection s;
  for (std::size_t i = 0; i < states.size(); ++i)
    for (int k = 0; k < (states[i].mode == Mode::open       ? 0
                         : states[i].mode == Mode::sticking ? 2
                                                            : 1);
         ++k)
      s.contact.push_back(i);
  const auto rows = static_cast<Index>(s.contact.size());
  s.R = SiconosDenseMatrix::Zero(rows, 2 * static_cast<Index>(states.size()));
  s.C = s.R;
  for (Index r = 0; r < rows; ++r) {
    const auto i = s.contact[static_cast<std::size_t>(r)];
    const auto n = 2 * static_cast<Index>(i);
    const bool tangential = r > 0 && s.contact[static_cast<std::size_t>(r - 1)] == i;
    s.R(r, tangential ? n + 1 : n) = 1.;
    s.C(r, tangential ? n + 1 : n) = 1.;
    if (states[i].mode == Mode::sliding) s.C(r, n + 1) = -mu[i] * states[i].direction;
  }
  return s;
}

/** solution of minimal norm of A x = b, with a scaling of the unknowns and of the equations */
struct Linear {
  SiconosVector x{};
  double residual{0.};
  bool redundant{false}, positive{true};
};

Linear solveLinear(const SiconosDenseMatrix& A, const SiconosVector& b) {
  Linear result;
  result.positive = A.diagonal().minCoeff() > 0.;
  const SiconosVector d = A.diagonal().unaryExpr(
      [](double x) { return x != 0. ? 1. / std::sqrt(std::abs(x)) : 1.; });
  Eigen::CompleteOrthogonalDecomposition<SiconosDenseMatrix> decomposition;
  decomposition.setThreshold(1e-10);
  decomposition.compute(d.asDiagonal() * A * d.asDiagonal());
  const SiconosVector y = decomposition.solve(d.cwiseProduct(b));
  result.x = d.cwiseProduct(y);
  result.residual = (A * result.x - b).lpNorm<Eigen::Infinity>();
  result.redundant = decomposition.rank() < b.size();
  return result;
}

/** Smallest |B z - c| for z >= 0: method of Lawson and Hanson (Solving least squares problems,
 *  1974, chapter 23) */
SiconosVector nonNegativeLeastSquares(const SiconosDenseMatrix& B, const SiconosVector& c) {
  const Index n = B.cols();
  SiconosVector z = SiconosVector::Zero(n);
  std::vector<Index> set, rows(static_cast<std::size_t>(B.rows()));
  std::iota(rows.begin(), rows.end(), 0);
  const double tolerance = 1e-13 * B.cwiseAbs().maxCoeff() * c.lpNorm<Eigen::Infinity>();
  for (Index iteration = 0; iteration < 10 * n; ++iteration) {
    SiconosVector gradient = B.transpose() * (c - B * z);
    for (Index i : set) gradient(i) = 0.;
    Index added;
    if (!(gradient.maxCoeff(&added) > tolerance)) break;
    set.push_back(added);
    while (!set.empty()) {
      const SiconosVector target = B(rows, set).colPivHouseholderQr().solve(c);
      double step = 1.;
      for (std::size_t i = 0; i < set.size(); ++i) {
        const double end = target(static_cast<Index>(i)), start = z(set[i]);
        if (end <= 0.) step = std::min(step, start > 0. ? start / (start - end) : 0.);
      }
      std::vector<Index> kept;
      for (std::size_t i = 0; i < set.size(); ++i) {
        const double end = target(static_cast<Index>(i));
        double& x = z(set[i]);
        const bool removed = end <= 0. && x + step * (end - x) <= 1e-14 * std::abs(end);
        x = removed ? 0. : x + step * (end - x);
        if (!removed) kept.push_back(set[i]);
      }
      if (kept.size() == set.size()) break;
      set = kept;
    }
  }
  return z;
}

/** smallest distance to the limits of the cones, see FrictionSolution::margin */
double margin(const FrictionProblem& p, const std::vector<ContactState>& states,
              const SiconosVector& lambda) {
  double value = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < states.size(); ++i) {
    const auto n = 2 * static_cast<Index>(i);
    if (states[i].mode == Mode::open) continue;
    const double x = states[i].mode == Mode::sticking
                         ? p.mu[i] * lambda(n) - std::abs(lambda(n + 1))
                         : lambda(n);
    value = std::min(value, p.W(n, n) * x);
  }
  return p.scale > 0. ? value / p.scale : 0.;
}

}  // namespace

FrictionSolution solveStates(const FrictionProblem& p,
                             const std::vector<ContactState>& states) {
  const auto s = select(p.mu, states);
  FrictionSolution result;
  result.lambda = SiconosVector::Zero(p.b.size());
  if (s.contact.empty()) {
    result.margin = std::numeric_limits<double>::infinity();
    return result;
  }
  const SiconosDenseMatrix A = s.R * p.W * s.C.transpose();
  const SiconosVector b = -s.R * p.b;
  const auto linear = solveLinear(A, b);
  result.lambda = s.C.transpose() * linear.x;
  result.consistent = linear.residual <= 1e-8 * p.scale;
  result.regular = linear.positive;
  result.margin = margin(p, states, result.lambda);
  if (result.margin >= 0. || !linear.redundant) return result;

  // Other multipliers in the cones? Each one is a combination with coefficients >= 0 of the
  // two edges of a cone (sticking), or of one direction (sliding)
  std::vector<SiconosVector> edges;
  for (std::size_t i = 0; i < states.size(); ++i) {
    const auto n = 2 * static_cast<Index>(i);
    if (states[i].mode == Mode::open) continue;
    for (double side : {1., -1.}) {
      if (states[i].mode == Mode::sliding && side < 0.) continue;
      SiconosVector edge = SiconosVector::Zero(p.b.size());
      edge(n) = 1.;
      edge(n + 1) = p.mu[i] * (states[i].mode == Mode::sliding ? -states[i].direction : side);
      edges.push_back(edge / std::sqrt(std::max(p.W(n, n), 1e-300)));
    }
  }
  SiconosDenseMatrix D(p.b.size(), static_cast<Index>(edges.size()));
  for (std::size_t i = 0; i < edges.size(); ++i) D.col(static_cast<Index>(i)) = edges[i];
  const SiconosDenseMatrix B = s.R * p.W * D;
  const SiconosVector z = nonNegativeLeastSquares(B, b);
  if ((B * z - b).lpNorm<Eigen::Infinity>() <= acceleration_tolerance * p.scale) {
    result.lambda = D * z;
    result.margin = std::max(0., margin(p, states, result.lambda));
  }
  return result;
}

SiconosVector projectVelocities(const SiconosDenseMatrix& W, const SiconosVector& u,
                                const std::vector<double>& mu,
                                const std::vector<ContactState>& states) {
  const auto s = select(mu, states);
  if (s.contact.empty()) return SiconosVector::Zero(u.size());
  return s.C.transpose() * solveLinear(s.R * W * s.C.transpose(), -s.R * u).x;
}

std::vector<ContactState> chooseStates(const FrictionProblem& p,
                                       const std::vector<double>& imposed) {
  const std::size_t n = imposed.size();
  if (n > max_friction_contacts)
    THROW_EXCEPTION("hybrid::chooseStates: more than " +
                    std::to_string(max_friction_contacts) +
                    " contacts close together with friction, not implemented.");
  const ContactState stick{Mode::sticking, 0.}, open{};
  std::vector<std::vector<ContactState>> combinations{{}};
  for (std::size_t i = 0; i < n; ++i) {
    std::vector<ContactState> choices;
    if (p.mu[i] == 0.)
      choices = {{Mode::sliding, 0.}};
    else if (imposed[i] != 0.)
      choices = {{Mode::sliding, imposed[i]}};
    else
      choices = {stick, {Mode::sliding, 1.}, {Mode::sliding, -1.}};
    choices.push_back(open);
    std::vector<std::vector<ContactState>> longer;
    for (const auto& x : combinations)
      for (const auto& choice : choices) {
        longer.push_back(x);
        longer.back().push_back(choice);
      }
    combinations = std::move(longer);
  }
  // most sticking contacts first, then most closed ones
  auto rank = [](const std::vector<ContactState>& x) {
    return std::pair(std::ranges::count(x, Mode::sticking, &ContactState::mode),
                     -std::ranges::count(x, Mode::open, &ContactState::mode));
  };
  std::ranges::stable_sort(combinations, std::ranges::greater{}, rank);

  for (double tolerance : {acceleration_tolerance, 1e3 * acceleration_tolerance})
    for (const auto& states : combinations) {
      const auto solution = solveStates(p, states);
      if (!solution.consistent || !solution.regular || !(solution.margin >= -tolerance))
        continue;
      const SiconosVector w = p.W * solution.lambda + p.b;
      bool valid = true;
      for (std::size_t i = 0; i < n && valid; ++i) {
        const auto k = 2 * static_cast<Index>(i);
        if (states[i].mode == Mode::open)
          valid = w(k) >= -tolerance * p.scale;
        else if (states[i].mode == Mode::sliding && imposed[i] == 0.)
          valid = w(k + 1) * states[i].direction >= -tolerance * p.scale;
      }
      if (valid) return states;
    }
  THROW_EXCEPTION(
      "hybrid::chooseStates: no state of the contacts satisfies Coulomb's law on the "
      "accelerations. With friction, this problem may have no solution (paradox of "
      "Painleve).");
}

}  // namespace siconos::simulation::hybrid
