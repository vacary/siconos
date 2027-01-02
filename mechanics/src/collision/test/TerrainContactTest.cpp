// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "TerrainContactTest.hpp"

#include <cmath>
#include <iostream>
#include <random>

#include "FrictionContact.hpp"
#include "HybridTimeStepping.hpp"
#include "Interaction.hpp"
#include "MoreauJeanOSI.hpp"
#include "NewtonImpactFrictionNSL.hpp"
#include "NewtonImpactRollingFrictionNSL.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "NumericsSolversNamespace.h"
#include "RigidBodyDS.hpp"
#include "RollingFrictionContact.hpp"
#include "RotationQuaternion.hpp"
#include "SiconosException.hpp"
#include "SiconosShape.hpp"
#include "TerrainCollisionManager.hpp"
#include "TimeDiscretisation.hpp"
#include "VertexPlaneR.hpp"

using namespace siconos::collision;
namespace alg = siconos::algebra;
namespace mod = siconos::modeling;
namespace sim = siconos::simulation;
using Vector3 = alg::SiconosVector3;

CPPUNIT_TEST_SUITE_REGISTRATION(TerrainContactTest);

namespace {
constexpr double g = 9.81;

using Height = std::function<double(double, double)>;

/** terrain z(x, y) on [-l, l]^2, 2 n^2 triangles */
std::shared_ptr<SiconosContactorSet> terrain(const Height& z, double l, unsigned int n) {
  auto vertices = std::make_shared<alg::SiconosMatrix>(3, (n + 1) * (n + 1));
  auto indexes = std::make_shared<std::vector<unsigned int>>();
  for (unsigned int j = 0; j <= n; ++j)
    for (unsigned int i = 0; i <= n; ++i) {
      const double x = -l + 2. * l * i / n, y = -l + 2. * l * j / n;
      vertices->col(j * (n + 1) + i) = Vector3(x, y, z(x, y));
      if (i == n || j == n) continue;
      const unsigned int a = j * (n + 1) + i, b = a + 1, c = a + n + 1, d = c + 1;
      // the two orientations
      for (unsigned int k : {a, b, d, a, d, c}) indexes->push_back(k);
      if ((i + j) % 2 == 1) std::swap(*(indexes->end() - 1), *(indexes->end() - 2));
    }
  auto set = std::make_shared<SiconosContactorSet>();
  set->push_back(std::make_shared<SiconosContactor>(
      std::make_shared<SiconosMesh>(indexes, vertices), alg::SiconosVector::Unit(7, 3), 1));
  return set;
}

/** cube of half side a, mass 1 */
std::shared_ptr<RigidBodyDS> cube(double a, const Vector3& x, const Eigen::Quaterniond& r,
                                  const alg::SiconosVector6& v) {
  auto vertices = std::make_shared<alg::SiconosMatrix>(8, 3);
  for (int i = 0; i < 8; ++i)
    vertices->row(i) << (i & 1 ? a : -a), (i & 2 ? a : -a), (i & 4 ? a : -a);
  alg::SiconosVector7 q;
  q << x, r.w(), r.x(), r.y(), r.z();
  const alg::SiconosMatrix33 inertia = alg::SiconosMatrix33::Identity() * (2. / 3. * a * a);
  auto ds = std::make_shared<RigidBodyDS>(q, v, 1., inertia);
  ds->setUseContactorInertia(false);
  ds->setConstantFext(Vector3(0., 0., -g), alg::copy_t);
  auto set = std::make_shared<SiconosContactorSet>();
  set->push_back(
      std::make_shared<SiconosContactor>(std::make_shared<SiconosConvexHull>(vertices)));
  ds->setContactors(set);
  return ds;
}

struct Case {
  std::shared_ptr<mod::NonSmoothDynamicalSystem> nsds;
  std::shared_ptr<RigidBodyDS> ds;
  std::shared_ptr<TerrainCollisionManager> detection =
      std::make_shared<TerrainCollisionManager>();
  std::shared_ptr<siconos::integrators::MoreauJeanOSI> osi =
      std::make_shared<siconos::integrators::MoreauJeanOSI>(0.5);
  std::shared_ptr<siconos::nonsmooth_formulations::LinearOSNS> problem;
  std::shared_ptr<sim::TimeStepping> simulation;

  Case(std::shared_ptr<RigidBodyDS> body, std::shared_ptr<SiconosContactorSet> ground,
       double T, std::shared_ptr<mod::NonSmoothLaw> law)
      : nsds{std::make_shared<mod::NonSmoothDynamicalSystem>(0., T)}, ds{body} {
    nsds->insertDynamicalSystem(ds);
    detection->addStaticBody(ground);
    detection->insertNonSmoothLaw(law, 0, 1);
    if (law->size() == 3)
      problem = std::make_shared<siconos::nonsmooth_formulations::FrictionContact>(3);
    else
      problem = std::make_shared<siconos::nonsmooth_formulations::RollingFrictionContact>(
          static_cast<int>(law->size()));
    auto& options = *problem->numericsSolverOptions();
    options.iparam[SICONOS_IPARAM_MAX_ITER] = 10000;
    options.dparam[SICONOS_DPARAM_TOL] = 1e-10;
  }

  Case& moreau(double h) {
    simulation = std::make_shared<sim::TimeStepping>(
        nsds, std::make_shared<sim::TimeDiscretisation>(0., h), osi, problem);
    return finish();
  }

  /** option "fast": Runge-Kutta in flight, steps of Moreau of length at least h_min */
  Case& hybrid(double h_min, double tolerance) {
    sim::RungeKuttaStepOptions options;
    options.h_min = 1e-6;
    options.h_max = 0.05;
    options.position_tolerance = 1e-9;
    auto s = std::make_shared<sim::HybridTimeStepping>(
        nsds, 1e-2, options, sim::runge_kutta::dormandPrince54(), osi, problem);
    s->setContactStepOptions({h_min, 1e-2, tolerance});
    simulation = s;
    return finish();
  }

  Case& finish() {
    simulation->setNewtonTolerance(1e-10);
    simulation->setNewtonMaxIteration(50);
    simulation->insertInteractionManager(detection);
    return *this;
  }

  Case& run() {
    while (simulation->hasNextEvent()) {
      simulation->computeOneStep();
      simulation->nextStep();
    }
    return *this;
  }
};

std::shared_ptr<mod::NonSmoothLaw> friction(double mu, double e = 0.) {
  return std::make_shared<mod::NewtonImpactFrictionNSL>(e, 0., mu, 3);
}

alg::SiconosVector6 twist(double x, double y, double z) {
  alg::SiconosVector6 v = alg::SiconosVector6::Zero();
  v.head<3>() << x, y, z;
  return v;
}

double waves(double x, double y) { return 0.3 * std::sin(x) * std::cos(1.3 * y) - 0.5 * x; }

}  // namespace

// the grid gives the same triangle as a test of all of them
void TerrainContactTest::testSearch() {
  std::cout << "--> Test: triangle under a point." << std::endl;
  TerrainCollisionManager detection;
  detection.addStaticBody(terrain(waves, 5., 17));
  const auto& s = detection.surface();
  CPPUNIT_ASSERT_EQUAL(std::size_t(2 * 17 * 17), s.triangles().size());
  std::mt19937 random(1);
  std::uniform_real_distribution<double> uniform(-5.5, 5.5);
  for (int i = 0; i < 5000; ++i) {
    const Vector3 p(uniform(random), uniform(random), uniform(random));
    const bool in = std::abs(p(0)) <= 5. && std::abs(p(1)) <= 5.;
    const std::size_t k = s.under(p);
    CPPUNIT_ASSERT_EQUAL(in, k != TerrainSurface::none);
    if (!in) continue;
    const auto& t = s.triangles()[k];
    CPPUNIT_ASSERT(t.normal(2) > 0.);
    // barycentric coordinates of the projection
    Eigen::Matrix3d m;
    m << t.a(0), t.b(0), t.c(0), t.a(1), t.b(1), t.c(1), 1., 1., 1.;
    CPPUNIT_ASSERT(m.inverse().operator*(Vector3(p(0), p(1), 1.)).minCoeff() > -1e-8);
  }
  // vertices and edges of the mesh belong to the surface
  for (const auto& t : s.triangles())
    for (const Vector3& p : {t.a, t.b, t.c, Vector3(0.3 * t.a + 0.7 * t.b)}) {
      const std::size_t k = s.under(p);
      CPPUNIT_ASSERT(k != TerrainSurface::none);
      CPPUNIT_ASSERT(std::abs(s.distance(k, p)) < 1e-10);
    }
}

// two planes in a valley, one on a ridge or on a plane
void TerrainContactTest::testConstraints() {
  std::cout << "--> Test: planes which limit the motion of a point." << std::endl;
  auto count = [](const Height& z, const Vector3& p, double radius) {
    TerrainCollisionManager detection;
    detection.addStaticBody(terrain(z, 4., 8));  // edges at x = 0
    std::vector<std::size_t> planes;
    detection.surface().constraints(p, radius, planes);
    for (std::size_t k : planes)  // constraints for the points above the surface only
      CPPUNIT_ASSERT(detection.surface().distance(k, p) > 0.);
    return planes.size();
  };
  auto valley = [](double x, double) { return std::abs(x); };
  auto ridge = [](double x, double) { return -std::abs(x); };
  auto plane = [](double x, double y) { return 0.3 * x - 0.2 * y; };
  const Vector3 p(0.05, 0.13, 0.2);
  CPPUNIT_ASSERT_EQUAL(std::size_t(2), count(valley, p, 0.1));
  CPPUNIT_ASSERT_EQUAL(std::size_t(1), count(valley, p, 0.01));  // too far from the edge
  CPPUNIT_ASSERT_EQUAL(std::size_t(1), count(ridge, p, 0.1));
  CPPUNIT_ASSERT_EQUAL(std::size_t(1), count(plane, p, 2.));
  CPPUNIT_ASSERT_EQUAL(std::size_t(0), count(plane, Vector3(4.1, 0., 0.), 2.));
}

// the velocity of the contact is the derivative of the gap
void TerrainContactTest::testRelation() {
  std::cout << "--> Test: relation between a vertex and a plane." << std::endl;
  const Vector3 vertex(0.3, -0.2, 0.5), origin(0.1, 0.2, 0.3),
      normal = Vector3(0.2, -0.3, 1.).normalized();
  const Eigen::Quaterniond r = Eigen::Quaterniond(0.5, 0.3, -0.6, 0.4).normalized();
  alg::SiconosVector6 v;
  v << 0.3, -0.5, 0.7, 1.1, -0.4, 0.9;
  auto relation = std::make_shared<VertexPlaneR>(vertex, origin, normal);
  auto gap = [&](double s) {
    // exact motion: rotation around a fixed axis, in the frame of the body
    const Vector3 w = v.tail<3>();
    const Eigen::Quaterniond now =
        r * Eigen::Quaterniond(Eigen::AngleAxisd(s * w.norm(), w.normalized()));
    alg::SiconosVector7 q;
    q << Vector3(1., 2., 3.) + s * Vector3(v.head<3>()), now.w(), now.x(), now.y(), now.z();
    alg::SiconosVector y(3);
    relation->computeh(q, std::nullopt, y);
    CPPUNIT_ASSERT_DOUBLES_EQUAL(normal.dot(q.head<3>() + now * vertex - origin), y(0), 1e-13);
    return y(0);
  };
  const double s = 1e-3, rate = (gap(s) - gap(-s)) / (2. * s);

  auto body = cube(1., Vector3(1., 2., 3.), r, v);
  auto nsds = std::make_shared<mod::NonSmoothDynamicalSystem>(0., 1.);
  nsds->insertDynamicalSystem(body);
  auto inter = std::make_shared<mod::Interaction>(friction(0.5), relation);
  nsds->link(inter, body);
  auto osi = std::make_shared<siconos::integrators::MoreauJeanOSI>(0.5);
  auto simulation = std::make_shared<sim::TimeStepping>(
      nsds, std::make_shared<sim::TimeDiscretisation>(0., 1e-9), osi,
      std::make_shared<siconos::nonsmooth_formulations::FrictionContact>(3));
  simulation->computeOneStep();
  CPPUNIT_ASSERT_DOUBLES_EQUAL(rate, (*inter->y(1))(0), 1e-5);
}

// block which slides on an inclined plane made of many triangles: no effect of the edges
void TerrainContactTest::testSliding() {
  std::cout << "--> Test: block sliding across the triangles of a plane." << std::endl;
  const double slope = 0.5, mu = 0.3, a = 0.2, T = 0.8;
  const Eigen::Quaterniond frame(Eigen::AngleAxisd(slope, Vector3::UnitY()));
  const Vector3 normal = frame * Vector3::UnitZ(), down = frame * Vector3::UnitX();
  Case c(cube(a, Vector3(-1., 0.07, std::tan(slope)) + a * normal, frame, twist(0., 0., 0.)),
         terrain([&](double x, double) { return -std::tan(slope) * x; }, 3., 20), T,
         friction(mu));
  const Vector3 start = c.ds->q_read().head<3>();
  c.moreau(1e-3).run();
  const double travel = (c.ds->q_read().head<3>() - start).dot(down),
               exact = 0.5 * g * (std::sin(slope) - mu * std::cos(slope)) * T * T;
  CPPUNIT_ASSERT_DOUBLES_EQUAL(exact, travel, 1e-3 * exact);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0., (c.ds->q_read().head<3>() - start).dot(normal), 1e-5);
  CPPUNIT_ASSERT(c.ds->twist_read().tail<3>().norm() < 1e-6);
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), c.detection->numberOfContacts());
}

// a cube on its edge in a valley of the same angle: it stays at rest on the two sides
void TerrainContactTest::testValley() {
  std::cout << "--> Test: cube at rest in a valley." << std::endl;
  const double a = 0.2;
  const Eigen::Quaterniond r(Eigen::AngleAxisd(0.25 * M_PI, Vector3::UnitY()));
  auto z = [](double x, double) { return std::abs(x); };
  for (bool hybrid : {false, true}) {
    Case c(cube(a, Vector3(0., 0.05, std::sqrt(2.) * a + 0.01), r, twist(0., 0., 0.)),
           terrain(z, 2., 8), 0.5, friction(0.2));
    if (hybrid)
      c.hybrid(1e-5, 1e-5).run();
    else
      c.moreau(1e-3).run();
    CPPUNIT_ASSERT((c.ds->q_read().head<3>() - Vector3(0., 0.05, std::sqrt(2.) * a)).norm() <
                   2e-3);
    CPPUNIT_ASSERT(c.ds->twist_read().norm() < 1e-3);
  }
}

// without contact: no interaction, exact parabola, whatever the other parameters are
void TerrainContactTest::testFlight() {
  std::cout << "--> Test: flight above a terrain." << std::endl;
  Case c(cube(0.2, Vector3(-3., 0.1, 9.), Eigen::Quaterniond(0.9, 0.1, 0.3, 0.2).normalized(),
              twist(3., 0., 1.)),
         terrain(waves, 5., 20), 1., friction(0.5));
  c.hybrid(1e-4, 1e-4);
  int steps = 0;
  while (c.simulation->hasNextEvent()) {
    c.simulation->computeOneStep();
    CPPUNIT_ASSERT_EQUAL(std::size_t(0), c.detection->numberOfContacts());
    CPPUNIT_ASSERT_EQUAL(std::size_t(0), c.nsds->getNumberOfInteractions());
    c.simulation->nextStep();
    ++steps;
  }
  CPPUNIT_ASSERT(steps < 40);
  CPPUNIT_ASSERT((c.ds->q_read().head<3>() - Vector3(0., 0.1, 9. + 1. - 0.5 * g)).norm() <
                 1e-9);
}

// block with impacts on a wavy terrain: TimeStepping and HybridTimeStepping converge to the
// same motion, the second one with much fewer steps
void TerrainContactTest::testHybrid() {
  std::cout << "--> Test: impacts on a wavy terrain, friction and rolling friction."
            << std::endl;
  const auto rolling =
      std::make_shared<mod::NewtonImpactRollingFrictionNSL>(0., 0., 0.6, 0.05, 5);
  for (const std::shared_ptr<mod::NonSmoothLaw>& law :
       {friction(0.6), std::static_pointer_cast<mod::NonSmoothLaw>(rolling)}) {
    auto make = [&] {
      return Case(cube(0.3, Vector3(-2., 0.1, 2.6),
                       Eigen::Quaterniond(0.9, 0.1, 0.3, 0.2).normalized(), twist(1., 0., 0.)),
                  terrain(waves, 5., 20), 0.9, law);
    };
    auto fine = make(), coarse = make(), accurate = make(), fast = make();
    fine.moreau(1e-4).run();
    coarse.moreau(1e-3).run();
    accurate.hybrid(1e-7, 1e-7).run();
    fast.hybrid(1e-5, 1e-5).run();
    auto error = [&](const Case& c) {
      return (c.ds->q_read().head<3>() - accurate.ds->q_read().head<3>()).norm();
    };
    const auto& s =
        std::static_pointer_cast<sim::HybridTimeStepping>(fast.simulation)->statistics();
    std::cout << "errors: Moreau 1e-3 " << error(coarse) << ", 1e-4 " << error(fine)
              << ", hybrid 1e-5 " << error(fast) << " with " << s.contact_steps
              << " steps with contacts, " << s.rejected_contact_steps << " rejected, "
              << s.runge_kutta_steps << " Runge-Kutta steps" << std::endl;
    CPPUNIT_ASSERT(s.contact_steps > 0 && s.runge_kutta_steps > 0);
    CPPUNIT_ASSERT(error(coarse) < 0.05);
    CPPUNIT_ASSERT(error(fine) < 5e-3);
    CPPUNIT_ASSERT(error(fast) < 1e-3);
  }
}

void TerrainContactTest::testErrors() {
  std::cout << "--> Test: unsupported models." << std::endl;
  TerrainSurface surface;
  CPPUNIT_ASSERT_THROW(
      surface.add(Vector3(0., 0., 0.), Vector3(1., 0., 0.), Vector3(0., 0., 1.), 0),
      siconos::exception);
  TerrainCollisionManager detection;
  auto sphere = std::make_shared<SiconosContactorSet>();
  sphere->push_back(std::make_shared<SiconosContactor>(std::make_shared<SiconosSphere>(1.f)));
  CPPUNIT_ASSERT_THROW(detection.addStaticBody(sphere), siconos::exception);
  CPPUNIT_ASSERT_THROW(detection.setMargin(-1.), siconos::exception);

  auto flat = [](double, double) { return 0.; };
  auto make = [&] {
    return Case(
        cube(0.2, Vector3(0., 0., 0.3), Eigen::Quaterniond::Identity(), twist(0., 0., 0.)),
        terrain(flat, 1., 2), 0.3, friction(0.5));
  };
  auto inertia = make();
  inertia.ds->setUseContactorInertia(true);
  CPPUNIT_ASSERT_THROW(inertia.moreau(1e-3).run(), siconos::exception);

  // the steps with contacts have no default values
  auto missing = make();
  sim::RungeKuttaStepOptions options;
  options.h_min = 1e-6;
  options.h_max = 0.05;
  options.position_tolerance = 1e-9;
  auto s = std::make_shared<sim::HybridTimeStepping>(missing.nsds, 1e-2, options,
                                                     sim::runge_kutta::dormandPrince54(),
                                                     missing.osi, missing.problem);
  missing.simulation = s;
  missing.finish();
  CPPUNIT_ASSERT_THROW(missing.simulation->computeOneStep(), siconos::exception);
  CPPUNIT_ASSERT_THROW(s->setContactStepOptions({1e-3, 1e-4, 0.}), siconos::exception);

  // a step with contacts, or a flight, rejected by the user
  auto rejected = make();
  rejected.hybrid(1e-4, 1e-5);
  while (rejected.simulation->hasNextEvent()) {
    rejected.simulation->computeOneStep();
    const double h = rejected.simulation->timeStep();
    if (h > 2e-4) {
      rejected.simulation->rejectStep(0.5 * h);
      rejected.simulation->computeOneStep();
      CPPUNIT_ASSERT(rejected.simulation->timeStep() <= 0.5 * h * (1. + 1e-10));
    }
    rejected.simulation->nextStep();
  }
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0.2, rejected.ds->q_read()(2), 1e-4);
}
