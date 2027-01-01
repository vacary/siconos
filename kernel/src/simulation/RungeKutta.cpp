// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "RungeKutta.hpp"

#include <cmath>

#include "SiconosException.hpp"

using siconos::algebra::SiconosDenseMatrix;
using siconos::algebra::SiconosVector;

namespace siconos::simulation::runge_kutta {

ButcherTable explicitMidpoint() {
  ButcherTable table;
  table.a = SiconosDenseMatrix::Zero(2, 2);
  table.a(1, 0) = 0.5;
  table.b.resize(2);
  table.b << 0., 1.;
  table.c.resize(2);
  table.c << 0., 0.5;
  table.order = 2;
  return table;
}

ButcherTable classicalRK4() {
  ButcherTable table;
  table.a = SiconosDenseMatrix::Zero(4, 4);
  table.a(1, 0) = table.a(2, 1) = 0.5;
  table.a(3, 2) = 1.;
  table.b.resize(4);
  table.b << 1. / 6., 1. / 3., 1. / 3., 1. / 6.;
  table.c.resize(4);
  table.c << 0., 0.5, 0.5, 1.;
  table.order = 4;
  return table;
}

ButcherTable fehlberg45() {
  ButcherTable table;
  table.a = SiconosDenseMatrix::Zero(6, 6);
  table.a.row(1).head(1) << 1. / 4.;
  table.a.row(2).head(2) << 3. / 32., 9. / 32.;
  table.a.row(3).head(3) << 1932. / 2197., -7200. / 2197., 7296. / 2197.;
  table.a.row(4).head(4) << 439. / 216., -8., 3680. / 513., -845. / 4104.;
  table.a.row(5).head(5) << -8. / 27., 2., -3544. / 2565., 1859. / 4104., -11. / 40.;
  table.b.resize(6);
  table.b << 25. / 216., 0., 1408. / 2565., 2197. / 4104., -1. / 5., 0.;
  table.c.resize(6);
  table.c << 0., 1. / 4., 3. / 8., 12. / 13., 1., 1. / 2.;
  table.order = 4;
  table.b_embedded.resize(6);
  table.b_embedded << 16. / 135., 0., 6656. / 12825., 28561. / 56430., -9. / 50., 2. / 55.;
  table.embedded_order = 5;
  return table;
}

ButcherTable dormandPrince54() {
  ButcherTable table;
  table.a = SiconosDenseMatrix::Zero(7, 7);
  table.a.row(1).head(1) << 1. / 5.;
  table.a.row(2).head(2) << 3. / 40., 9. / 40.;
  table.a.row(3).head(3) << 44. / 45., -56. / 15., 32. / 9.;
  table.a.row(4).head(4) << 19372. / 6561., -25360. / 2187., 64448. / 6561., -212. / 729.;
  table.a.row(5).head(5) << 9017. / 3168., -355. / 33., 46732. / 5247., 49. / 176.,
      -5103. / 18656.;
  table.b.resize(7);
  table.b << 35. / 384., 0., 500. / 1113., 125. / 192., -2187. / 6784., 11. / 84., 0.;
  table.a.row(6) = table.b.transpose();
  table.c.resize(7);
  table.c << 0., 1. / 5., 3. / 10., 4. / 5., 8. / 9., 1., 1.;
  table.order = 5;
  table.b_embedded.resize(7);
  table.b_embedded << 5179. / 57600., 0., 7571. / 16695., 393. / 640., -92097. / 339200.,
      187. / 2100., 1. / 40.;
  table.embedded_order = 4;
  return table;
}

void checkExplicit(const ButcherTable& table) {
  const auto s = table.b.size();
  if (s == 0 || table.c.size() != s || table.a.rows() != s || table.a.cols() != s)
    THROW_EXCEPTION("Runge-Kutta table: a (s x s), b (s) and c (s) required, s > 0.");
  if (table.order < 1) THROW_EXCEPTION("Runge-Kutta table: the order must be positive.");
  constexpr double tolerance = 1e-12;
  // the comparisons are written so that a NaN is refused
  if (!(std::abs(table.b.sum() - 1.) <= tolerance))
    THROW_EXCEPTION("Runge-Kutta table: the sum of b must be 1.");
  if (table.hasErrorEstimate()) {
    if (table.b_embedded.size() != s || table.embedded_order < 1)
      THROW_EXCEPTION("Runge-Kutta table: s embedded weights and their order required.");
    if (!(std::abs(table.b_embedded.sum() - 1.) <= tolerance))
      THROW_EXCEPTION("Runge-Kutta table: the sum of the embedded weights must be 1.");
    if (table.b_embedded == table.b)
      THROW_EXCEPTION("Runge-Kutta table: the embedded method must be another method.");
  }
  for (siconos::algebra::Index i = 0; i < s; ++i) {
    for (siconos::algebra::Index j = i; j < s; ++j)
      if (table.a(i, j) != 0.)
        THROW_EXCEPTION(
            "Runge-Kutta table: explicit method required (a strictly lower triangular).");
    if (!(std::abs(table.a.row(i).sum() - table.c(i)) <= tolerance))
      THROW_EXCEPTION("Runge-Kutta table: the sum of each row of a must be c.");
  }
}

void explicitStep(const ButcherTable& table, const Acceleration& acceleration, double t,
                  double h, SiconosVector& q, SiconosVector& v, Workspace& work,
                  bool first_stage_known, const Coordinates& coordinates) {
  const auto s = static_cast<std::size_t>(table.b.size());
  work.stage_rates.resize(s);
  work.stage_accelerations.resize(s);
  for (std::size_t i = first_stage_known ? 1 : 0; i < s; ++i) {
    const auto row = static_cast<siconos::algebra::Index>(i);
    work.q = q;
    work.v = v;
    for (std::size_t j = 0; j < i; ++j) {
      const double a = table.a(row, static_cast<siconos::algebra::Index>(j));
      if (a == 0.) continue;
      work.q += h * a * work.stage_rates[j];
      work.v += h * a * work.stage_accelerations[j];
    }
    if (coordinates.normalize) coordinates.normalize(work.q);
    if (coordinates.rate) {
      work.stage_rates[i].resize(q.size());
      coordinates.rate(work.q, work.v, work.stage_rates[i]);
    } else
      work.stage_rates[i] = work.v;
    work.stage_accelerations[i].resize(v.size());
    acceleration(t + table.c(row) * h, work.q, work.v, work.stage_accelerations[i]);
  }
  for (std::size_t i = 0; i < s; ++i) {
    const double b = table.b(static_cast<siconos::algebra::Index>(i));
    if (b == 0.) continue;
    q += h * b * work.stage_rates[i];
    v += h * b * work.stage_accelerations[i];
  }
  if (coordinates.normalize) coordinates.normalize(q);
}

void errorEstimate(const ButcherTable& table, double h, const Workspace& work,
                   SiconosVector& q_error, SiconosVector& v_error) {
  if (!table.hasErrorEstimate())
    THROW_EXCEPTION("Runge-Kutta: this table has no embedded method.");
  q_error = SiconosVector::Zero(work.q.size());
  v_error = SiconosVector::Zero(work.v.size());
  for (std::size_t i = 0; i < work.stage_rates.size(); ++i) {
    const auto row = static_cast<siconos::algebra::Index>(i);
    const double d = table.b(row) - table.b_embedded(row);
    if (d == 0.) continue;
    q_error += h * d * work.stage_rates[i];
    v_error += h * d * work.stage_accelerations[i];
  }
}

}  // namespace siconos::simulation::runge_kutta
