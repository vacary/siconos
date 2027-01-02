// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "TimeSteppingSchemesTest.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <deque>
#include <filesystem>
#include <functional>
#include <limits>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

#include "BoundaryCondition.hpp"
#include "FirstOrderType2R.hpp"
#include "HarmonicBC.hpp"
#include "LagrangianSparseLinearTIDS.hpp"
#include "NumericsMatrix.h"
#include "OSNSMatrixProjectOnConstraints.hpp"
#include "SiconosKernel.hpp"
#include "io.hpp"

CPPUNIT_TEST_SUITE_REGISTRATION(TimeSteppingSchemesTest);

namespace {

using siconos::algebra::SiconosDenseMatrix;
using siconos::algebra::SiconosVector;
using siconos::modeling::Interaction;
using siconos::modeling::NonSmoothDynamicalSystem;
using siconos::simulation::TimeDiscretisation;

namespace mod = siconos::modeling;
namespace integ = siconos::integrators;
namespace sim = siconos::simulation;
namespace osns = siconos::nonsmooth_formulations;

constexpr double g = 9.81;
constexpr int number_of_samples = 10;
// Relative tolerance of the comparison, column by column:
// max_i |x_ij - ref_ij| <= tolerance * (1 + max_i |ref_ij|).
constexpr double tolerance = 1e-8;

// ---------------------------------------------------------------------------------------
// A test case: the system, the simulation, the storage the relations alias, and what to
// record at each step.
// ---------------------------------------------------------------------------------------
struct Case {
  std::shared_ptr<NonSmoothDynamicalSystem> nsds;
  std::shared_ptr<sim::Simulation> simulation;
  std::vector<std::shared_ptr<mod::DynamicalSystem>> dss;
  std::vector<std::shared_ptr<Interaction>> interactions;
  // LagrangianLinearTIR and friends alias their matrices/vectors: keep them alive here.
  std::deque<siconos::algebra::SiconosMatrix> matrices;
  std::deque<SiconosVector> vectors;
  // level of lambda to record (1 for the velocity-level schemes, 0 for Schatzman-Paoli)
  unsigned int lambda_level{1};
  // additional values to record (e.g. for interactions created during the simulation)
  std::function<void(std::vector<double>&)> extra;
  // record the multipliers (not when they are not unique, e.g. a box resting on 4 points)
  bool record_lambda{true};
};

void append(std::vector<double>& row, const Eigen::Ref<const Eigen::VectorXd>& x) {
  for (Eigen::Index i = 0; i < x.size(); ++i) row.push_back(x(i));
}

/* One row of the trajectory: time, then q and v of each dynamical system (x for a
   first-order one), then for each interaction the first component of y[0] (the gap) and
   of lambda[level] (the normal multiplier). */
std::vector<double> record(Case& c) {
  std::vector<double> row{c.simulation->nextTime()};
  for (auto& ds : c.dss) {
    // Lagrangian (dense or sparse) and Newton-Euler systems (velocity = twist)
    if (auto sods = std::dynamic_pointer_cast<mod::SecondOrderDS>(ds)) {
      append(row, sods->q_read());
      append(row, sods->velocity_read());
    } else if (auto fods = std::dynamic_pointer_cast<mod::FirstOrderNonLinearDS>(ds)) {
      append(row, fods->x_read());
    }
  }
  for (auto& inter : c.interactions) {
    row.push_back((*inter->y(0))(0));
    if (!c.record_lambda) continue;
    auto lambda = inter->lambda(c.lambda_level);
    row.push_back((lambda && lambda->size() > 0) ? (*lambda)(0) : 0.0);
  }
  if (c.extra) c.extra(row);
  return row;
}

/* Run nsteps steps and return 10 rows of the trajectory, evenly spaced, the last one at
   the final time. With SICONOS_TEST_DUMP_TRAJECTORIES set, the whole trajectory is also
   written to <name>.dat in the working directory (for inspection). */
SiconosDenseMatrix run(Case& c, int nsteps, const std::string& name = "") {
  std::vector<std::vector<double>> rows;
  try {
    for (int k = 0; k < nsteps; ++k) {
      c.simulation->advanceToEvent();
      rows.push_back(record(c));
      c.simulation->processEvents();
    }
  } catch (...) {
    std::cerr << "\n" << name << ": exception at step " << rows.size() << "\n";
    siconos::exception::process();  // prints the details of a siconos exception
    throw;
  }
  if (std::getenv("SICONOS_TEST_DUMP_TRAJECTORIES") && !name.empty()) {
    SiconosDenseMatrix all(static_cast<Eigen::Index>(rows.size()),
                           static_cast<Eigen::Index>(rows[0].size()));
    for (std::size_t k = 0; k < rows.size(); ++k)
      for (std::size_t j = 0; j < rows[k].size(); ++j)
        all(static_cast<Eigen::Index>(k), static_cast<Eigen::Index>(j)) = rows[k][j];
    siconos::algebra::io::write(name + ".dat", all, siconos::algebra::io::ASCII_OUT,
                                siconos::algebra::io::WriteType::nodim);
  }
  SiconosDenseMatrix samples(number_of_samples, static_cast<Eigen::Index>(rows[0].size()));
  for (int s = 0; s < number_of_samples; ++s) {
    auto k = static_cast<std::size_t>(((s + 1) * nsteps) / number_of_samples - 1);
    for (std::size_t j = 0; j < rows[k].size(); ++j)
      samples(s, static_cast<Eigen::Index>(j)) = rows[k][j];
  }
  return samples;
}

/* Compare two sets of samples, column by column (see `tolerance`). */
void compare(const std::string& name, const SiconosDenseMatrix& samples,
             const SiconosDenseMatrix& ref) {
  CPPUNIT_ASSERT_EQUAL_MESSAGE(name + ": number of samples", ref.rows(), samples.rows());
  CPPUNIT_ASSERT_EQUAL_MESSAGE(name + ": number of columns", ref.cols(), samples.cols());
  for (Eigen::Index j = 0; j < ref.cols(); ++j) {
    double scale = 1.0 + ref.col(j).cwiseAbs().maxCoeff();
    Eigen::Index i;
    double err = (samples.col(j) - ref.col(j)).cwiseAbs().maxCoeff(&i) / scale;
    if (!(err <= tolerance)) {
      std::ostringstream msg;
      msg.precision(16);
      msg << name << ": column " << j << ", sample " << i << " (t = " << samples(i, 0)
          << "): " << samples(i, j) << " instead of " << ref(i, j) << " (relative error "
          << err << " > " << tolerance << ")";
      CPPUNIT_FAIL(msg.str());
    }
  }
}

/* Compare the samples with <name>.ref (copied in the working directory of the test), or
   (re)generate the reference in the source directory if SICONOS_REGENERATE_TEST_REFS is
   set. */
void check(const std::string& name, const SiconosDenseMatrix& samples) {
  const std::string file = name + ".ref";
  CPPUNIT_ASSERT_MESSAGE(name + ": NaN in the trajectory", samples.allFinite());
  if (std::getenv("SICONOS_REGENERATE_TEST_REFS")) {
    std::string src = std::string(SICONOS_TEST_REF_DIR) + "/" + file;
    siconos::algebra::io::write(src, samples);
    siconos::algebra::io::write(file, samples);
    std::cout << "\n  [regenerated " << src << "]";
    return;
  }
  if (!std::filesystem::exists(file))
    CPPUNIT_FAIL(name + ": no reference file " + file +
                 " (run the test with SICONOS_REGENERATE_TEST_REFS=1 to create it)");
  compare(name, samples, siconos::algebra::io::readDenseMatrix(file));
}

void setTolerance(osns::OneStepNSProblem& pb, double tol, int maxiter = 0) {
  pb.numericsSolverOptions()->dparam[SICONOS_DPARAM_TOL] = tol;
  if (maxiter > 0) pb.numericsSolverOptions()->iparam[SICONOS_IPARAM_MAX_ITER] = maxiter;
}

// ---------------------------------------------------------------------------------------
// Simulation setups
// ---------------------------------------------------------------------------------------
enum class Scheme {
  moreau_jean,
  combined_projection,
  combined_projection_from_origin,
  direct_projection,
  d1minus_acceleration,
  d1minus_velocity,
  schatzman_paoli,
};

/* Time stepping with one LCP (or MLCP if `mixed`) at the velocity level, and the
   position-level problem of the projection schemes. */
/* `tune`, if given, configures the velocity-level problem (storage, assembly). */
void setupSimulation(Case& c, Scheme scheme, std::shared_ptr<TimeDiscretisation> td,
                     double theta = 0.5, bool mixed = false,
                     std::function<void(osns::LinearOSNS&)> tune = nullptr) {
  auto velocity_problem = [&]() -> std::shared_ptr<osns::OneStepNSProblem> {
    std::shared_ptr<osns::LinearOSNS> pb;
    if (mixed) {
      pb = std::make_shared<osns::MLCP>(SICONOS_MLCP_ENUM);
      setTolerance(*pb, 1e-12);
    } else {
      pb = std::make_shared<osns::LCP>();
    }
    if (tune) tune(*pb);
    return pb;
  };
  auto position_problem = [&]() {
    auto pb = std::make_shared<osns::MLCPProjectOnConstraints>(SICONOS_MLCP_ENUM);
    // the enumerative solver accepts z, w >= -tol: keep tol far below the gaps
    setTolerance(*pb, 1e-12, 2000);
    return pb;
  };
  switch (scheme) {
    case Scheme::moreau_jean: {
      auto osi = std::make_shared<integ::MoreauJeanOSI>(theta);
      c.simulation = std::make_shared<sim::TimeStepping>(c.nsds, td, osi, velocity_problem());
      break;
    }
    case Scheme::combined_projection:
    case Scheme::combined_projection_from_origin: {
      auto osi = std::make_shared<integ::MoreauJeanCombinedProjectionOSI>(theta);
      auto s = std::make_shared<sim::TimeSteppingCombinedProjection>(
          c.nsds, td, osi, velocity_problem(), position_problem());
      s->setConstraintTol(1e-10);
      s->setConstraintTolUnilateral(1e-10);
      if (scheme == Scheme::combined_projection_from_origin)
        s->setProjectionUpdate(sim::ProjectionUpdate::from_origin);
      c.simulation = s;
      break;
    }
    case Scheme::direct_projection: {
      auto osi = std::make_shared<integ::MoreauJeanDirectProjectionOSI>(theta);
      auto s = std::make_shared<sim::TimeSteppingDirectProjection>(
          c.nsds, td, osi, velocity_problem(), position_problem(), 0);
      s->setConstraintTol(1e-10);
      s->setConstraintTolUnilateral(1e-10);
      c.simulation = s;
      break;
    }
    case Scheme::d1minus_acceleration:
    case Scheme::d1minus_velocity: {
      auto type = scheme == Scheme::d1minus_acceleration
                      ? integ::D1MinusLinearOSI::Type::halfexplicit_acceleration_level
                      : integ::D1MinusLinearOSI::Type::halfexplicit_velocity_level;
      auto osi = std::make_shared<integ::D1MinusLinearOSI>(type);
      auto s = std::make_shared<sim::TimeSteppingD1Minus>(c.nsds, td, 2);
      s->insertIntegrator(osi);
      s->insertNonSmoothProblem(std::make_shared<osns::LCP>(), sim::SICONOS_OSNSP_TS_VELOCITY);
      s->insertNonSmoothProblem(std::make_shared<osns::LCP>(),
                                sim::SICONOS_OSNSP_TS_VELOCITY + 1);
      c.simulation = s;
      break;
    }
    case Scheme::schatzman_paoli: {
      auto osi = std::make_shared<integ::SchatzmanPaoliOSI>(theta);
      c.simulation =
          std::make_shared<sim::TimeStepping>(c.nsds, td, osi, std::make_shared<osns::LCP>());
      c.lambda_level = 0;
      break;
    }
  }
  if (auto ts = std::dynamic_pointer_cast<sim::TimeStepping>(c.simulation)) {
    ts->setNewtonTolerance(1e-12);
    ts->setNewtonMaxIteration(50);
  }
}

void setupSimulation(Case& c, Scheme scheme, double h, double theta = 0.5, bool mixed = false,
                     std::function<void(osns::LinearOSNS&)> tune = nullptr) {
  setupSimulation(c, scheme, std::make_shared<TimeDiscretisation>(c.nsds->t0(), h), theta,
                  mixed, tune);
}

// ---------------------------------------------------------------------------------------
// Systems
// ---------------------------------------------------------------------------------------

constexpr double beads_radius = 0.1;
constexpr double beads_e = 0.8;

/* Interaction between two beads i < i+1: y = z_{i+1} - z_i - 2R. */
std::shared_ptr<Interaction> beadsInteraction(Case& c) {
  auto& H = c.matrices.emplace_back(1, 2);
  H << -1.0, 1.0;
  auto& b = c.vectors.emplace_back(1);
  b << -2 * beads_radius;
  return std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(beads_e),
                                       std::make_shared<mod::LagrangianLinearTIR>(H, b));
}

/* Interaction manager creating the bead/bead interactions when the beads get closer than
   `link_gap`, and removing them when they get farther than `unlink_gap`, as a contact
   detection would. */
class BeadsContactDetection : public sim::InteractionManager {
  Case& case_;
  double link_gap_, unlink_gap_;

 public:
  std::vector<std::shared_ptr<Interaction>> pairs;  // pairs[i]: beads i and i+1 (or null)
  int links{0}, unlinks{0};

  BeadsContactDetection(Case& c, double link_gap, double unlink_gap)
      : case_{c}, link_gap_{link_gap}, unlink_gap_{unlink_gap}, pairs(c.dss.size() - 1) {}

  void updateInteractions(std::shared_ptr<sim::Simulation> simulation) override {
    for (std::size_t i = 0; i + 1 < case_.dss.size(); ++i) {
      double zi = std::static_pointer_cast<mod::LagrangianDS>(case_.dss[i])->q_read()(0);
      double zj = std::static_pointer_cast<mod::LagrangianDS>(case_.dss[i + 1])->q_read()(0);
      double gap = zj - zi - 2 * beads_radius;
      if (!pairs[i] && gap < link_gap_) {
        pairs[i] = beadsInteraction(case_);
        simulation->link(pairs[i], case_.dss[i], case_.dss[i + 1]);
        links++;
      } else if (pairs[i] && gap > unlink_gap_) {
        simulation->unlink(pairs[i]);
        pairs[i].reset();
        unlinks++;
      }
    }
  }
};

/* Column of 3 beads (1 dof each, radius 0.1) above the ground, falling with different
   velocities: impacts with the ground and between beads (simultaneous ones included),
   then resting contacts. 3 unilateral contacts, linear relations, a single restitution
   coefficient (as in the hots-python models, see validate_with_hots.py).
   If `managed`, only the ground contact is given: the bead/bead interactions are created
   and removed during the simulation by BeadsContactDetection (see beadsManaged). */
Case beads(bool managed = false) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  const double R = beads_radius;
  const double z0[3] = {0.15, 0.45, 0.8};
  const double v0[3] = {0.0, -1.0, -2.0};
  for (int i = 0; i < 3; ++i) {
    SiconosVector q{1}, v{1}, f{1};
    q << z0[i];
    v << v0[i];
    f << -g;
    siconos::algebra::SiconosDenseMatrix M =
        siconos::algebra::SiconosDenseMatrix::Identity(1, 1);
    auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, siconos::algebra::copy_t);
    ds->setConstantFext(f, siconos::algebra::copy_t);
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
  }
  // ground: y = z0 - R
  auto& H0 = c.matrices.emplace_back(1, 1);
  H0 << 1.0;
  auto& b0 = c.vectors.emplace_back(1);
  b0 << -R;
  auto inter0 =
      std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(beads_e),
                                    std::make_shared<mod::LagrangianLinearTIR>(H0, b0));
  c.nsds->link(inter0, c.dss[0]);
  c.interactions.push_back(inter0);
  if (managed) return c;
  // bead/bead: y = z_{i+1} - z_i - 2R
  for (int i = 0; i < 2; ++i) {
    auto inter = beadsInteraction(c);
    c.nsds->link(inter, c.dss[i], c.dss[i + 1]);
    c.interactions.push_back(inter);
  }
  return c;
}

/* Chain of 5 masses on a line, linked by springs and dampers (sparse stiffness and damping
   matrices, LagrangianSparseLinearTIDS), moving towards two obstacles: the last mass hits
   a wall, the middle one a stop behind it. The first mass is either clamped by a boundary
   condition (`clamped`) or attached to a fixed wall by a spring. */
Case springChain(bool clamped, bool dense = false) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  const int n = 5;
  const double k = 100.0, damping = 0.01;
  SiconosVector q = SiconosVector::Zero(n), v = SiconosVector::Constant(n, 1.0);
  if (clamped) v(0) = 0.0;
  std::vector<Eigen::Triplet<double>> tk, tm;
  for (int i = 0; i < n; ++i) {
    tm.emplace_back(i, i, 1.0);
    // spring between i-1 (or the wall for i = 0) and i
    tk.emplace_back(i, i, k);
    if (i > 0) {
      tk.emplace_back(i - 1, i - 1, k);
      tk.emplace_back(i - 1, i, -k);
      tk.emplace_back(i, i - 1, -k);
    }
  }
  siconos::algebra::SiconosSparseMatrix M(n, n), K(n, n);
  M.setFromTriplets(tm.begin(), tm.end());
  K.setFromTriplets(tk.begin(), tk.end());
  siconos::algebra::SiconosSparseMatrix C = damping * K;
  std::shared_ptr<mod::SecondOrderDS> ds;
  if (dense) {  // for the integrators restricted to LagrangianLinearTIDS (SchatzmanPaoliOSI)
    auto dds = std::make_shared<mod::LagrangianLinearTIDS>(
        q, v, siconos::algebra::SiconosDenseMatrix(M), siconos::algebra::copy_t);
    dds->setStiffnessMatrix(siconos::algebra::SiconosDenseMatrix(K), siconos::algebra::copy_t);
    dds->setDampingMatrix(siconos::algebra::SiconosDenseMatrix(C), siconos::algebra::copy_t);
    ds = dds;
  } else {
    auto sds =
        std::make_shared<mod::LagrangianSparseLinearTIDS>(q, v, M, siconos::algebra::copy_t);
    sds->setStiffnessMatrix(K, siconos::algebra::copy_t);
    sds->setDampingMatrix(C, siconos::algebra::copy_t);
    ds = sds;
  }
  if (clamped)
    ds->setBoundaryConditions(
        std::make_shared<mod::BoundaryCondition>(mod::BoundaryCondition::Indices{0}));
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  // wall at q_4 = 0.05 (y = 0.05 - q_4), stop at q_2 = 0.08 (y = 0.08 - q_2)
  for (auto [dof, position] : {std::pair{4, 0.05}, std::pair{2, 0.08}}) {
    auto& H = c.matrices.emplace_back(1, n);
    H.setZero();
    H(0, dof) = -1.0;
    auto& b = c.vectors.emplace_back(1);
    b << position;
    auto inter =
        std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(0.5),
                                      std::make_shared<mod::LagrangianLinearTIR>(H, b));
    c.nsds->link(inter, ds);
    c.interactions.push_back(inter);
  }
  return c;
}

/* Descriptions of the same linear system M v' + C v + K q = f by different classes. */
enum class Model { diagonal, dense, sparse, nonlinear, nonlinear_sparse };

std::shared_ptr<mod::SecondOrderDS> linearSystem(
    Model model, const SiconosVector& q, const SiconosVector& v, const SiconosDenseMatrix& M,
    const SiconosDenseMatrix& C, const SiconosDenseMatrix& K, const SiconosVector& f) {
  const auto copy = siconos::algebra::copy_t;
  auto fint = [C, K](const auto& velocity, const auto& position, double, auto&& result) {
    result = C * velocity + K * position;
  };
  siconos::algebra::SiconosSparseMatrix Ms = M.sparseView(), Cs = C.sparseView(),
                                        Ks = K.sparseView();
  switch (model) {
    case Model::diagonal: {
      auto ds = std::make_shared<mod::LagrangianLinearDiagonalDS>(
          q, v, SiconosVector(K.diagonal()), copy);
      ds->setMassMatrix(SiconosVector(M.diagonal()), copy);
      ds->setDampingMatrix(SiconosVector(C.diagonal()), copy);
      ds->setConstantFext(f, copy);
      return ds;
    }
    case Model::dense: {
      auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, copy);
      ds->setStiffnessMatrix(K, copy);
      ds->setDampingMatrix(C, copy);
      ds->setConstantFext(f, copy);
      return ds;
    }
    case Model::sparse: {
      auto ds = std::make_shared<mod::LagrangianSparseLinearTIDS>(q, v, Ms, copy);
      ds->setStiffnessMatrix(Ks, copy);
      ds->setDampingMatrix(Cs, copy);
      ds->setConstantFext(f, copy);
      return ds;
    }
    case Model::nonlinear: {
      auto ds = std::make_shared<mod::LagrangianDS>(q, v, copy);
      ds->setConstantMass(M, copy);
      ds->setComputeFintFunction(fint);
      ds->setConstantJacobianFintOver_q(K, copy);
      ds->setConstantJacobianFintOver_velocity(C, copy);
      ds->setConstantFext(f, copy);
      return ds;
    }
    case Model::nonlinear_sparse: {
      auto ds = std::make_shared<mod::LagrangianSparseDS>(q, v, copy);
      ds->setConstantMass(Ms, copy);
      ds->setComputeFintFunction(fint);
      ds->setConstantJacobianFintOver_q(Ks, copy);
      ds->setConstantJacobianFintOver_velocity(Cs, copy);
      ds->setConstantFext(f, copy);
      return ds;
    }
  }
  return nullptr;
}

/* Unilateral contact y = H q + b >= 0 (restitution e). */
void addContact(Case& c, const SiconosDenseMatrix& H0, double b0,
                std::shared_ptr<mod::DynamicalSystem> ds1,
                std::shared_ptr<mod::DynamicalSystem> ds2 = nullptr, double e = 0.6) {
  auto& H = c.matrices.emplace_back(H0);
  auto& b = c.vectors.emplace_back(1);
  b << b0;
  auto inter = std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(e),
                                             std::make_shared<mod::LagrangianLinearTIR>(H, b));
  if (ds2)
    c.nsds->link(inter, ds1, ds2);
  else
    c.nsds->link(inter, ds1);
  c.interactions.push_back(inter);
}

/* Two bodies with diagonal matrices, on springs, thrown against each other; body 1 also
   hits a wall: diagonal and extra-diagonal blocks, interaction with two systems. */
Case twoOscillators(Model model1, Model model2) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  auto diag = [](double a, double b) {
    SiconosDenseMatrix D = SiconosDenseMatrix::Zero(2, 2);
    D.diagonal() << a, b;
    return D;
  };
  SiconosVector q1{2}, v1{2}, q2{2}, v2{2}, f1{2}, f2{2};
  q1 << -0.1, 0.1;
  v1 << 1.0, 0.5;
  f1 << 1.0, -2.0;
  q2 << 0.2, 0.0;
  v2 << -2.0, 1.0;
  f2 << -3.0, 0.0;
  c.dss.push_back(
      linearSystem(model1, q1, v1, diag(1.0, 2.0), diag(0.1, 0.3), diag(100.0, 50.0), f1));
  c.dss.push_back(
      linearSystem(model2, q2, v2, diag(3.0, 0.5), diag(0.2, 0.0), diag(80.0, 20.0), f2));
  for (auto& ds : c.dss) c.nsds->insertDynamicalSystem(ds);
  SiconosDenseMatrix H12(1, 4), H1(1, 2);
  H12 << -1.0, -0.5, 1.0, 0.2;
  H1 << 1.0, 0.3;
  addContact(c, H12, 0.0, c.dss[0], c.dss[1]);
  addContact(c, H1, 0.15, c.dss[0]);
  return c;
}

/* Chain of 3 masses, the first one clamped by a boundary condition and submitted to the force
   f0 (balanced by its support), against a wall. */
Case clampedChain(Model model, double f0 = 0.0) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  SiconosDenseMatrix K(3, 3), M = SiconosDenseMatrix::Identity(3, 3);
  K << 100.0, -100.0, 0.0,    //
      -100.0, 200.0, -100.0,  //
      0.0, -100.0, 100.0;
  SiconosVector q = SiconosVector::Zero(3), v{3}, f = SiconosVector::Zero(3);
  v << 0.0, 1.0, 1.0;
  f(0) = f0;
  auto ds = linearSystem(model, q, v, M, 0.01 * K, K, f);
  ds->setBoundaryConditions(
      std::make_shared<mod::BoundaryCondition>(mod::BoundaryCondition::Indices{0}));
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  SiconosDenseMatrix H(1, 3);
  H << 0.0, 0.0, -1.0;
  addContact(c, H, 0.05, ds);
  return c;
}

/* Two masses on springs pushed together through a compliant contact: one system with two
   degrees of freedom, or two systems. */
Case compliantContact(bool two_systems) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  SiconosVector q{2}, v{2}, f{2}, k{2};
  q << 0.0, 0.1;
  v << 1.0, -1.0;
  f << 5.0, -5.0;
  k << 10.0, 20.0;
  auto& H = c.matrices.emplace_back(1, 2);
  H << -1.0, 1.0;
  auto& D = c.matrices.emplace_back(1, 1);
  D << 1e-3;
  auto inter =
      std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(0.0),
                                    std::make_shared<mod::LagrangianCompliantLinearTIR>(H, D));
  auto body = [&](Eigen::Index first, Eigen::Index n) {
    SiconosDenseMatrix Z = SiconosDenseMatrix::Zero(n, n),
                       I = SiconosDenseMatrix::Identity(n, n), K = Z;
    K.diagonal() = k.segment(first, n);
    auto ds = linearSystem(Model::dense, q.segment(first, n), v.segment(first, n), I, Z, K,
                           f.segment(first, n));
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
  };
  if (two_systems) {
    body(0, 1);
    body(1, 1);
    c.nsds->link(inter, c.dss[0], c.dss[1]);
  } else {
    body(0, 2);
    c.nsds->link(inter, c.dss[0]);
  }
  c.interactions.push_back(inter);
  return c;
}

/* Two independent linear oscillators (diagonal stiffness) hitting obstacles. */
Case oscillators() {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  SiconosVector q{2}, v{2}, k{2};
  q << 0.5, 0.3;
  v << 0.0, 1.0;
  k << 100.0, 400.0;
  auto ds =
      std::make_shared<mod::LagrangianLinearDiagonalDS>(q, v, k, siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  for (int i = 0; i < 2; ++i) {
    // obstacle at q_i = -0.2: y = q_i + 0.2
    auto& H = c.matrices.emplace_back(1, 2);
    H.setZero();
    H(0, i) = 1.0;
    auto& b = c.vectors.emplace_back(1);
    b << 0.2;
    auto inter =
        std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(0.7),
                                      std::make_shared<mod::LagrangianLinearTIR>(H, b));
    c.nsds->link(inter, ds);
    c.interactions.push_back(inter);
  }
  return c;
}

/* Disk (z, x, theta) thrown with a horizontal velocity onto the ground, Coulomb friction
   in 2D: bounces, sliding, then rolling without sliding. */
Case disk2D(Model model = Model::dense, double k = 0.0) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  const double R = 0.1, m = 1.0;
  SiconosVector q{3}, v{3}, f{3};
  q << R + 0.2, 0.0, 0.0;
  v << 0.0, 2.0, 0.0;
  f << -m * g, 0.0, 0.0;
  SiconosDenseMatrix M = SiconosDenseMatrix::Zero(3, 3);
  M(0, 0) = m;
  M(1, 1) = m;
  M(2, 2) = 0.5 * m * R * R;
  // springs of stiffness k and dampers on z and x
  SiconosDenseMatrix K = SiconosDenseMatrix::Zero(3, 3);
  K(0, 0) = K(1, 1) = k;
  auto ds = linearSystem(model, q, v, M, 0.01 * K, K, f);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  // normal: z - R, tangent: velocity of the contact point x' + R theta'
  auto& H = c.matrices.emplace_back(2, 3);
  H << 1.0, 0.0, 0.0, 0.0, 1.0, R;
  auto& b = c.vectors.emplace_back(2);
  b << -R, 0.0;
  auto inter = std::make_shared<Interaction>(
      std::make_shared<mod::NewtonImpactFrictionNSL>(0.5, 0.0, 0.3, 2),
      std::make_shared<mod::LagrangianLinearTIR>(H, b));
  c.nsds->link(inter, ds);
  c.interactions.push_back(inter);
  return c;
}

/* Sphere (x, y, z, rotation vector) with initial sliding velocity and spin, Coulomb
   friction in 3D. */
Case sphere3D() {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  const double R = 0.1, m = 1.0, I = 0.4 * m * R * R;
  SiconosVector q{6}, v{6}, f{6};
  q << 0.0, 0.0, R + 0.3, 0.0, 0.0, 0.0;
  v << 1.5, 0.5, 0.0, 10.0, 0.0, 3.0;
  f << 0.0, 0.0, -m * g, 0.0, 0.0, 0.0;
  SiconosDenseMatrix M = SiconosDenseMatrix::Zero(6, 6);
  M.diagonal() << m, m, m, I, I, I;
  auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, siconos::algebra::copy_t);
  ds->setConstantFext(f, siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  // contact point at (0, 0, -R) from the center: u_c = v + w x r = v + (-R w_y, R w_x, 0)
  auto& H = c.matrices.emplace_back(3, 6);
  H << 0, 0, 1, 0, 0, 0,  //
      1, 0, 0, 0, -R, 0,  //
      0, 1, 0, R, 0, 0;
  auto& b = c.vectors.emplace_back(3);
  b << -R, 0.0, 0.0;
  auto inter = std::make_shared<Interaction>(
      std::make_shared<mod::NewtonImpactFrictionNSL>(0.6, 0.0, 0.3, 3),
      std::make_shared<mod::LagrangianLinearTIR>(H, b));
  c.nsds->link(inter, ds);
  c.interactions.push_back(inter);
  return c;
}

/* Rocking block (x, y, theta) released with an angle on one corner: rotation about the
   corner, impacts alternating between the two corners. Nonlinear relations. */
Case rockingBlock() {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  constexpr double L = 0.2, Hb = 0.1, m = 1.0;
  const double theta0 = 0.3;
  SiconosVector q{3}, v{3}, f{3};
  // corner 1 (-L/2, -H/2 in the block frame) on the ground
  q << 0.5 * L * std::cos(theta0) - 0.5 * Hb * std::sin(theta0),
      0.5 * L * std::sin(theta0) + 0.5 * Hb * std::cos(theta0), theta0;
  v << 0.0, 0.0, 0.0;
  f << 0.0, -m * g, 0.0;
  SiconosDenseMatrix M = SiconosDenseMatrix::Zero(3, 3);
  M.diagonal() << m, m, m * (L * L + Hb * Hb) / 12.0;
  auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, siconos::algebra::copy_t);
  ds->setConstantFext(f, siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  for (double s : {-1.0, 1.0}) {
    // corner (s L/2, -H/2): y = q1 + s L/2 sin(theta) - H/2 cos(theta)
    auto r = std::make_shared<mod::LagrangianScleronomousR>();
    r->setComputehFunction(
        [s](const siconos::algebra::BlockVector& q, Eigen::Ref<SiconosVector> y) {
          y(0) = q(1) + s * 0.5 * L * std::sin(q(2)) - 0.5 * Hb * std::cos(q(2));
        });
    r->setComputeContactMatrixFunction(
        [s](const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::MapType> H) {
          H(0, 0) = 0.0;
          H(0, 1) = 1.0;
          H(0, 2) = s * 0.5 * L * std::cos(q(2)) + 0.5 * Hb * std::sin(q(2));
        });
    r->setComputeContactMatrixDotFunction([s](const siconos::algebra::BlockVector& q,
                                              const siconos::algebra::BlockVector& qdot,
                                              Eigen::Ref<siconos::algebra::MapType> Hdot) {
      Hdot(0, 0) = 0.0;
      Hdot(0, 1) = 0.0;
      Hdot(0, 2) = (-s * 0.5 * L * std::sin(q(2)) + 0.5 * Hb * std::cos(q(2))) * qdot(2);
    });
    auto inter = std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(0.5), r);
    c.nsds->link(inter, ds);
    c.interactions.push_back(inter);
  }
  return c;
}

/* Double pendulum (angles from the vertical, nonlinear mass, gyroscopic and gravity
   forces) released against a wall x = 0 hit by both masses (e = 0.8 and e = 0). */
Case doublePendulum(bool walls = true, double restitution = -1.0) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  constexpr double m1 = 1.0, m2 = 1.0, l1 = 1.0, l2 = 1.0;
  SiconosVector q{2}, v{2};
  q << 0.6, 1.2;
  v << 0.0, 0.0;
  auto ds = std::make_shared<mod::LagrangianDS>(q, v, siconos::algebra::copy_t);
  ds->setComputeMassFunction(
      [](const Eigen::Ref<const SiconosVector>& q, Eigen::Ref<siconos::algebra::MapType> M) {
        M(0, 0) = (m1 + m2) * l1 * l1;
        M(0, 1) = M(1, 0) = m2 * l1 * l2 * std::cos(q(0) - q(1));
        M(1, 1) = m2 * l2 * l2;
      });
  // M(q) q'' + fgyr(q, v) + fint(q) = p,
  // fgyr = m2 l1 l2 sin(q0 - q1) (v1^2, -v0^2), fint = g (( m1 + m2) l1 sin q0, m2 l2 sin q1)
  ds->setComputeFgyrFunction([](const Eigen::Ref<const SiconosVector>& v,
                                const Eigen::Ref<const SiconosVector>& q,
                                Eigen::Ref<siconos::algebra::MapVectorType> fgyr) {
    double c = m2 * l1 * l2 * std::sin(q(0) - q(1));
    fgyr(0) = c * v(1) * v(1);
    fgyr(1) = -c * v(0) * v(0);
  });
  ds->setComputeJacobianFgyrOver_qFunction([](const Eigen::Ref<const SiconosVector>& v,
                                              const Eigen::Ref<const SiconosVector>& q,
                                              Eigen::Ref<siconos::algebra::MapType> J) {
    double c = m2 * l1 * l2 * std::cos(q(0) - q(1));
    J(0, 0) = c * v(1) * v(1);
    J(0, 1) = -c * v(1) * v(1);
    J(1, 0) = -c * v(0) * v(0);
    J(1, 1) = c * v(0) * v(0);
  });
  ds->setComputeJacobianFgyrOver_velocityFunction([](const Eigen::Ref<const SiconosVector>& v,
                                                     const Eigen::Ref<const SiconosVector>& q,
                                                     Eigen::Ref<siconos::algebra::MapType> J) {
    double c = m2 * l1 * l2 * std::sin(q(0) - q(1));
    J(0, 0) = 0.0;
    J(0, 1) = 2 * c * v(1);
    J(1, 0) = -2 * c * v(0);
    J(1, 1) = 0.0;
  });
  ds->setComputeFintFunction([](const Eigen::Ref<const SiconosVector>&,
                                const Eigen::Ref<const SiconosVector>& q, double,
                                Eigen::Ref<siconos::algebra::MapVectorType> fint) {
    fint(0) = (m1 + m2) * g * l1 * std::sin(q(0));
    fint(1) = m2 * g * l2 * std::sin(q(1));
  });
  ds->setComputeJacobianFintOver_qFunction([](const Eigen::Ref<const SiconosVector>&,
                                              const Eigen::Ref<const SiconosVector>& q, double,
                                              Eigen::Ref<siconos::algebra::MapType> J) {
    J(0, 0) = (m1 + m2) * g * l1 * std::cos(q(0));
    J(0, 1) = 0.0;
    J(1, 0) = 0.0;
    J(1, 1) = m2 * g * l2 * std::cos(q(1));
  });
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  if (!walls) return c;
  // wall x = 0 (x = l1 sin q0 for the first mass, + l2 sin q1 for the second)
  for (int k = 0; k < 2; ++k) {
    auto r = std::make_shared<mod::LagrangianScleronomousR>();
    r->setComputehFunction(
        [k](const siconos::algebra::BlockVector& q, Eigen::Ref<SiconosVector> y) {
          y(0) = l1 * std::sin(q(0)) + (k == 1 ? l2 * std::sin(q(1)) : 0.0);
        });
    r->setComputeContactMatrixFunction(
        [k](const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::MapType> H) {
          H(0, 0) = l1 * std::cos(q(0));
          H(0, 1) = k == 1 ? l2 * std::cos(q(1)) : 0.0;
        });
    r->setComputeContactMatrixDotFunction([k](const siconos::algebra::BlockVector& q,
                                              const siconos::algebra::BlockVector& qdot,
                                              Eigen::Ref<siconos::algebra::MapType> Hdot) {
      Hdot(0, 0) = -l1 * std::sin(q(0)) * qdot(0);
      Hdot(0, 1) = k == 1 ? -l2 * std::sin(q(1)) * qdot(1) : 0.0;
    });
    auto inter = std::make_shared<Interaction>(
        std::make_shared<mod::NewtonImpactNSL>(restitution >= 0.0 ? restitution
                                               : k == 0           ? 0.8
                                                                  : 0.0),
        r);
    c.nsds->link(inter, ds);
    c.interactions.push_back(inter);
  }
  return c;
}

/* Point mass in Cartesian coordinates, attached by a rigid rod of length L (bilateral
   constraint x^2 + y^2 - L^2 = 0), swinging down onto a floor y = -0.8 L (unilateral). */
Case bilateralPendulum() {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  constexpr double L = 1.0, m = 1.0;
  SiconosVector q{2}, v{2}, f{2};
  q << L, 0.0;
  v << 0.0, 0.0;
  f << 0.0, -m * g;
  SiconosDenseMatrix M = m * SiconosDenseMatrix::Identity(2, 2);
  auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, siconos::algebra::copy_t);
  ds->setConstantFext(f, siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  auto rod = std::make_shared<mod::LagrangianScleronomousR>();
  rod->setComputehFunction(
      [](const siconos::algebra::BlockVector& q, Eigen::Ref<SiconosVector> y) {
        y(0) = q(0) * q(0) + q(1) * q(1) - L * L;
      });
  rod->setComputeContactMatrixFunction(
      [](const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::MapType> H) {
        H(0, 0) = 2 * q(0);
        H(0, 1) = 2 * q(1);
      });
  auto inter_rod =
      std::make_shared<Interaction>(std::make_shared<mod::EqualityConditionNSL>(1), rod);
  c.nsds->link(inter_rod, ds);
  c.interactions.push_back(inter_rod);
  auto& H = c.matrices.emplace_back(1, 2);
  H << 0.0, 1.0;
  auto& b = c.vectors.emplace_back(1);
  b << 0.8 * L;
  auto inter_floor =
      std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(0.5),
                                    std::make_shared<mod::LagrangianLinearTIR>(H, b));
  c.nsds->link(inter_floor, ds);
  c.interactions.push_back(inter_floor);
  return c;
}

/* Contact of a point of a Newton-Euler body (given in the body frame) with the plane
   z = 0. Base is NewtonEulerNormalVelocityR (frictionless) or NewtonEulerVelocityR (with
   Coulomb friction). */
template <class Base>
class PointOnPlaneR : public Base {
  siconos::algebra::SiconosVector3 point_;

 public:
  explicit PointOnPlaneR(const siconos::algebra::SiconosVector3& point)
      : Base{}, point_{point} {}

  void computeh(const Eigen::Ref<const siconos::algebra::SiconosVector7>& q,
                const std::optional<Eigen::Ref<const siconos::algebra::SiconosVector7>>&,
                Eigen::Ref<SiconosVector> y) override {
    Eigen::Quaterniond rotation(q(3), q(4), q(5), q(6));
    Eigen::Vector3d p = q.head<3>() + rotation.normalized() * point_;
    this->contactPoint1_ = p;
    this->contactPoint2_ << p(0), p(1), 0.0;
    this->nc_ << 0.0, 0.0, 1.0;
    y.setZero();
    y(0) = p(2);
  }
};

/* Cube (side 0.2) dropped with a tilt, a horizontal velocity and a spin onto the plane
   z = 0: impacts of one or several corners, rocking, sliding/sticking, rest. One
   contact per corner (8 interactions). */
Case cube(bool friction, bool linked = true, bool gyroscopic = false) {
  Case c;
  c.record_lambda = false;  // 4 contacts at rest on a rigid face: not unique
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  const double a = 0.2, m = 1.0;
  siconos::algebra::SiconosVector7 q;
  Eigen::Quaterniond tilt(Eigen::AngleAxisd(0.3, Eigen::Vector3d(1, 1, 0).normalized()));
  q << 0.0, 0.0, 0.25, tilt.w(), tilt.x(), tilt.y(), tilt.z();
  siconos::algebra::SiconosVector6 v;
  v << 0.5, 0.0, 0.0, 0.0, 2.0, 1.0;
  siconos::algebra::SiconosMatrix33 I =
      (m * a * a / 6.0) * siconos::algebra::SiconosMatrix33::Identity();
  if (gyroscopic) {  // three different moments of inertia, fast rotation
    I(1, 1) *= 1.5;
    I(2, 2) *= 2.0;
    v.tail(3) << 3.0, 20.0, 10.0;
  }
  auto ds = std::make_shared<mod::NewtonEulerDS>(q, v, m, I, siconos::algebra::copy_t);
  siconos::algebra::SiconosVector3 weight(0.0, 0.0, -m * g);
  ds->setConstantFext(weight, siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  for (double sx : {-1.0, 1.0})
    for (double sy : {-1.0, 1.0})
      for (double sz : {-1.0, 1.0}) {
        siconos::algebra::SiconosVector3 corner(sx * a / 2, sy * a / 2, sz * a / 2);
        std::shared_ptr<mod::Relation> r;
        std::shared_ptr<mod::NonSmoothLaw> nslaw;
        if (friction) {
          r = std::make_shared<PointOnPlaneR<mod::NewtonEulerVelocityR>>(corner);
          nslaw = std::make_shared<mod::NewtonImpactFrictionNSL>(0.5, 0.0, 0.3, 3);
        } else {
          r = std::make_shared<PointOnPlaneR<mod::NewtonEulerNormalVelocityR>>(corner);
          nslaw = std::make_shared<mod::NewtonImpactNSL>(0.5);
        }
        if (!linked) continue;
        auto inter = std::make_shared<Interaction>(nslaw, r);
        c.nsds->link(inter, ds);
        c.interactions.push_back(inter);
      }
  return c;
}

/* Interaction manager of the cube: creates the contact of a corner when the
   corner is below the plane (z < 0), i.e. a contact active at its first step, and removes it
   when the corner is above 0.05 (for cube(true, false), without contacts). */
class CubeCornerDetection : public sim::InteractionManager {
  Case& case_;
  std::vector<std::shared_ptr<Interaction>> corners_{8};

 public:
  int links{0};

  explicit CubeCornerDetection(Case& c) : case_{c} {}

  void updateInteractions(std::shared_ptr<sim::Simulation> simulation) override {
    auto ds = std::static_pointer_cast<mod::NewtonEulerDS>(case_.dss[0]);
    const auto& q = ds->q_read();
    Eigen::Quaterniond rotation(q(3), q(4), q(5), q(6));
    const double a = 0.2;
    std::size_t k = 0;
    for (double sx : {-1.0, 1.0})
      for (double sy : {-1.0, 1.0})
        for (double sz : {-1.0, 1.0}) {
          siconos::algebra::SiconosVector3 corner(sx * a / 2, sy * a / 2, sz * a / 2);
          double z = q(2) + (rotation * corner)(2);
          if (!corners_[k] && z < 0.0) {
            corners_[k] = std::make_shared<Interaction>(
                std::make_shared<mod::NewtonImpactFrictionNSL>(0.5, 0.0, 0.3, 3),
                std::make_shared<PointOnPlaneR<mod::NewtonEulerVelocityR>>(corner));
            simulation->link(corners_[k], ds);
            links++;
          } else if (corners_[k] && z > 0.05) {
            simulation->unlink(corners_[k]);
            corners_[k].reset();
          }
          k++;
        }
  }
};

/* Mass (x, y, z) held in the plane by springs and dampers (stiffness and damping
   matrices), launched on a plane with Coulomb friction: stick-slip oscillations. Dense
   (LagrangianLinearTIDS) or sparse (LagrangianSparseLinearTIDS) storage. */
Case frictionOscillator(bool sparse) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  const double m = 1.0, kx = 50.0, ky = 80.0, cd = 0.2;
  SiconosVector q{3}, v{3}, f{3};
  q << 0.1, -0.05, 0.02;
  v << 0.0, 1.0, 0.0;
  f << 0.0, 0.0, -m * g;
  SiconosDenseMatrix M = m * SiconosDenseMatrix::Identity(3, 3),
                     K = SiconosDenseMatrix::Zero(3, 3), C = SiconosDenseMatrix::Zero(3, 3);
  K(0, 0) = kx;
  K(1, 1) = ky;
  K(0, 1) = K(1, 0) = 10.0;
  C(0, 0) = C(1, 1) = cd;
  std::shared_ptr<mod::LagrangianDS> lds;
  if (sparse) {
    siconos::algebra::SiconosSparseMatrix Ms = M.sparseView(), Ks = K.sparseView(),
                                          Cs = C.sparseView();
    auto ds =
        std::make_shared<mod::LagrangianSparseLinearTIDS>(q, v, Ms, siconos::algebra::copy_t);
    ds->setStiffnessMatrix(Ks, siconos::algebra::copy_t);
    ds->setDampingMatrix(Cs, siconos::algebra::copy_t);
    ds->setConstantFext(f, siconos::algebra::copy_t);
    c.dss.push_back(ds);
  } else {
    auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, siconos::algebra::copy_t);
    ds->setStiffnessMatrix(K, siconos::algebra::copy_t);
    ds->setDampingMatrix(C, siconos::algebra::copy_t);
    ds->setConstantFext(f, siconos::algebra::copy_t);
    c.dss.push_back(ds);
  }
  c.nsds->insertDynamicalSystem(c.dss[0]);
  auto& H = c.matrices.emplace_back(3, 3);
  H << 0, 0, 1,  //
      1, 0, 0,   //
      0, 1, 0;
  auto inter = std::make_shared<Interaction>(
      std::make_shared<mod::NewtonImpactFrictionNSL>(0.0, 0.0, 0.3, 3),
      std::make_shared<mod::LagrangianLinearTIR>(H));
  c.nsds->link(inter, c.dss[0]);
  c.interactions.push_back(inter);
  return c;
}

/* Contact of a point of body 1 (given in its frame) with a face of body 2 (point and
   outward normal of the face given in the frame of body 2): the face is taken as an
   infinite plane. */
template <class Base>
class PointOnFaceR : public Base {
  siconos::algebra::SiconosVector3 point_, face_point_, face_normal_;

 public:
  PointOnFaceR(const siconos::algebra::SiconosVector3& point,
               const siconos::algebra::SiconosVector3& face_point,
               const siconos::algebra::SiconosVector3& face_normal)
      : Base{}, point_{point}, face_point_{face_point}, face_normal_{face_normal} {}

  void computeh(const Eigen::Ref<const siconos::algebra::SiconosVector7>& q1,
                const std::optional<Eigen::Ref<const siconos::algebra::SiconosVector7>>& q2,
                Eigen::Ref<SiconosVector> y) override {
    assert(q2);
    Eigen::Quaterniond r1(q1(3), q1(4), q1(5), q1(6)),
        r2((*q2)(3), (*q2)(4), (*q2)(5), (*q2)(6));
    Eigen::Vector3d p = q1.head<3>() + r1.normalized() * point_;
    Eigen::Vector3d a = q2->head<3>() + r2.normalized() * face_point_;
    Eigen::Vector3d n = r2.normalized() * face_normal_;
    double gap = (p - a).dot(n);
    this->contactPoint1_ = p;
    this->contactPoint2_ = p - gap * n;
    this->nc_ = n;
    y.setZero();
    y(0) = gap;
  }
};

/* Two boxes (side 0.2): the lower one lies on the ground (3 bottom points), the upper one
   is dropped with a tilt and a spin on the top face of the lower one (3 bottom points):
   3 interactions between the same pair of bodies, the lower box is pushed into the
   ground.
   \warning With TimeSteppingCombinedProjection, the simulation diverges when the upper box
   settles on its 3 contacts (t = 0.164: the upper box is projected to z = 1.3e7), see
   setupSimulation(c, Scheme::combined_projection, 4e-3) on this system. (Not used with
   friction: resting on 4 frictional contacts is an indeterminate problem on which the friction
   solvers converge very slowly.) */
Case stack(bool friction, double T = 1.0) {
  Case c;
  c.record_lambda = false;  // 4 contacts at rest on a rigid face: not unique
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
  const double a = 0.2, m = 1.0;
  siconos::algebra::SiconosMatrix33 I =
      (m * a * a / 6.0) * siconos::algebra::SiconosMatrix33::Identity();
  siconos::algebra::SiconosVector3 weight(0.0, 0.0, -m * g);
  Eigen::Quaterniond tilt(Eigen::AngleAxisd(0.15, Eigen::Vector3d(1, 2, 0).normalized()));
  siconos::algebra::SiconosVector7 q_low, q_up;
  q_low << 0.0, 0.0, a / 2, 1.0, 0.0, 0.0, 0.0;
  q_up << 0.01, -0.01, 1.5 * a + 0.05, tilt.w(), tilt.x(), tilt.y(), tilt.z();
  siconos::algebra::SiconosVector6 v_low = siconos::algebra::SiconosVector6::Zero(), v_up;
  v_up << 0.1, 0.0, -0.5, 0.0, 0.0, 1.5;
  auto low =
      std::make_shared<mod::NewtonEulerDS>(q_low, v_low, m, I, siconos::algebra::copy_t);
  auto up = std::make_shared<mod::NewtonEulerDS>(q_up, v_up, m, I, siconos::algebra::copy_t);
  for (auto& ds : {low, up}) {
    ds->setConstantFext(weight, siconos::algebra::copy_t);
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
  }
  auto nslaw = [&]() -> std::shared_ptr<mod::NonSmoothLaw> {
    if (friction) return std::make_shared<mod::NewtonImpactFrictionNSL>(0.3, 0.0, 0.4, 3);
    return std::make_shared<mod::NewtonImpactNSL>(0.3);
  };
  // 3 points of the bottom face of each box (2 corners and the middle of the opposite
  // edge, around the center of mass): with the 4 corners, the 4 coplanar contacts are
  // redundant and the projection of the combined projection scheme (G G^T singular)
  // blows up when the upper box lands.
  for (auto [sx, sy] : {std::pair{-1.0, -1.0}, std::pair{1.0, -1.0}, std::pair{0.0, 1.0}}) {
    siconos::algebra::SiconosVector3 corner(sx * a / 2, sy * a / 2, -a / 2);
    std::shared_ptr<mod::Relation> ground, face;
    siconos::algebra::SiconosVector3 top(0.0, 0.0, a / 2), ez(0.0, 0.0, 1.0);
    if (friction) {
      ground = std::make_shared<PointOnPlaneR<mod::NewtonEulerVelocityR>>(corner);
      face = std::make_shared<PointOnFaceR<mod::NewtonEulerVelocityR>>(corner, top, ez);
    } else {
      ground = std::make_shared<PointOnPlaneR<mod::NewtonEulerNormalVelocityR>>(corner);
      face = std::make_shared<PointOnFaceR<mod::NewtonEulerNormalVelocityR>>(corner, top, ez);
    }
    auto inter_ground = std::make_shared<Interaction>(nslaw(), ground);
    c.nsds->link(inter_ground, low);
    c.interactions.push_back(inter_ground);
    auto inter_face = std::make_shared<Interaction>(nslaw(), face);
    c.nsds->link(inter_face, up, low);
    c.interactions.push_back(inter_face);
  }
  return c;
}

/* Time stepping with a (global) frictional contact problem, solved to convergence. */
void setupFrictionSimulation(Case& c, int dim, bool global,
                             std::shared_ptr<TimeDiscretisation> td, double theta = 0.5,
                             std::function<void(osns::LinearOSNS&)> tune = nullptr) {
  std::shared_ptr<osns::OneStepNSProblem> pb;
  std::shared_ptr<integ::OneStepIntegrator> osi;
  if (global) {
    pb = std::make_shared<osns::GlobalFrictionContact>(
        dim,
        dim == 2 ? SICONOS_GLOBAL_FRICTION_2D_NSGS_WR : SICONOS_GLOBAL_FRICTION_3D_NSGS_WR);
    osi = std::make_shared<integ::MoreauJeanGOSI>(theta);
  } else {
    pb = std::make_shared<osns::FrictionContact>(
        dim, dim == 2 ? SICONOS_FRICTION_2D_LEMKE : SICONOS_FRICTION_3D_NSGS);
    osi = std::make_shared<integ::MoreauJeanOSI>(theta);
  }
  // the results must not depend on where an iterative solver stops
  if (tune) tune(static_cast<osns::LinearOSNS&>(*pb));
  setTolerance(*pb, 1e-14, 100000);
  auto ts = std::make_shared<sim::TimeStepping>(c.nsds, td, osi, pb);
  ts->setNewtonTolerance(1e-12);
  ts->setNewtonMaxIteration(50);
  c.simulation = ts;
}

/* Contact of a sphere (radius R, center q.head<3>()) with the plane z = 0, for the rolling
   friction relation NewtonEulerVelocityAngularVelocityR: contact point below the center. */
class SphereOnPlaneR : public mod::NewtonEulerVelocityAngularVelocityR {
  double radius_;

 public:
  explicit SphereOnPlaneR(double radius) : radius_{radius} {}

  void computeh(const Eigen::Ref<const siconos::algebra::SiconosVector7>& q,
                const std::optional<Eigen::Ref<const siconos::algebra::SiconosVector7>>&,
                Eigen::Ref<SiconosVector> y) override {
    contactPoint1_ << q(0), q(1), q(2) - radius_;
    contactPoint2_ << q(0), q(1), 0.0;
    nc_ << 0.0, 0.0, 1.0;
    y.setZero();
    y(0) = q(2) - radius_;
  }
};

/* Sphere resting on the plane z = 0 and spinning about the vertical axis (omega_z = w0),
   rolling friction law of size dim (5: no spinning friction, 6: |r_S| <= mu_s r_N), local
   (RollingFrictionContact, MoreauJeanOSI) or global (GlobalRollingFrictionContact,
   MoreauJeanGOSI) formulation. The spin decreases linearly,
   I dw/dt = -mu_s m g, until it stops at t* = I w0 / (mu_s m g) and stays 0 (dim 6), or
   stays w0 (dim 5).
   Returns the largest error of omega_z over the run, relative to w0, and checks that the
   sphere neither slides nor rolls. */
double spinningSphereError(int dim, bool global) {
  auto nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  const double R = 0.1, m = 1.0, I = 0.4 * m * R * R;
  const double mu = 0.3, mu_r = 0.01, mu_s = 0.01, h = 1e-3;
  // the spin stops at t_stop = I w0 / (mu_s m g) = 0.4 (a multiple of h), then sticks
  const double t_stop = 0.4, w0 = mu_s * m * g * t_stop / I;
  siconos::algebra::SiconosVector7 q;
  q << 0.0, 0.0, R, 1.0, 0.0, 0.0, 0.0;
  siconos::algebra::SiconosVector6 v;
  v << 0.0, 0.0, 0.0, 0.0, 0.0, w0;
  auto ds = std::make_shared<mod::NewtonEulerDS>(
      q, v, m, (I * siconos::algebra::SiconosMatrix33::Identity()).eval(),
      siconos::algebra::copy_t);
  siconos::algebra::SiconosVector3 weight(0.0, 0.0, -m * g);
  ds->setConstantFext(weight, siconos::algebra::copy_t);
  nsds->insertDynamicalSystem(ds);
  auto nslaw =
      (dim == 6)
          ? std::make_shared<mod::NewtonImpactRollingFrictionNSL>(0.0, 0.0, mu, mu_r, mu_s, 6)
          : std::make_shared<mod::NewtonImpactRollingFrictionNSL>(0.0, 0.0, mu, mu_r, 5);
  auto inter = std::make_shared<Interaction>(nslaw, std::make_shared<SphereOnPlaneR>(R));
  nsds->link(inter, ds);

  auto td = std::make_shared<TimeDiscretisation>(0.0, h);
  std::shared_ptr<osns::OneStepNSProblem> pb;
  std::shared_ptr<integ::OneStepIntegrator> osi;
  if (global) {
    pb = std::make_shared<osns::GlobalRollingFrictionContact>(
        dim, SICONOS_GLOBAL_ROLLING_FRICTION_3D_NSGS_WR);
    auto mj = std::make_shared<integ::MoreauJeanGOSI>(0.5);
    mj->setConstraintActivationThreshold(1e-10);  // round-off gap of the resting sphere
    osi = mj;
  } else {
    pb = std::make_shared<osns::RollingFrictionContact>(dim, SICONOS_ROLLING_FRICTION_3D_NSGS);
    auto mj = std::make_shared<integ::MoreauJeanOSI>(0.5);
    mj->setConstraintActivationThreshold(1e-10);
    osi = mj;
  }
  setTolerance(*pb, 1e-12, 10000);
  auto ts = std::make_shared<sim::TimeStepping>(nsds, td, osi, pb);
  ts->setNewtonTolerance(1e-12);
  ts->setNewtonMaxIteration(50);

  double err = 0.0;
  while (ts->hasNextEvent()) {
    ts->computeOneStep();
    ts->nextStep();
    const double t = ts->startingTime();
    const auto& vel = ds->velocity_read();
    const double w_ref = (dim == 6) ? std::max(0.0, w0 * (1.0 - t / t_stop)) : w0;
    err = std::max(err, std::abs(vel(5) - w_ref) / w0);
    // no sliding, no rolling, no rebound
    err = std::max(err, vel.head<5>().lpNorm<Eigen::Infinity>());
  }
  return err;
}

void setupFrictionSimulation(Case& c, int dim, bool global, double h, double theta = 0.5,
                             std::function<void(osns::LinearOSNS&)> tune = nullptr) {
  setupFrictionSimulation(c, dim, global,
                          std::make_shared<TimeDiscretisation>(c.nsds->t0(), h), theta, tune);
}

/* RLC circuit with an ideal diode (complementarity), as in CircuitRLCD of the tutorials. */
Case circuit() {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 5e-3);
  const double L = 1e-2, C = 1e-6, R = 1e3;
  SiconosVector x0{2};
  x0 << 10.0, 0.0;
  auto ds = std::make_shared<mod::FirstOrderLinearDS>(x0, siconos::algebra::copy_t);
  auto& A = c.matrices.emplace_back(2, 2);
  A << 0.0, -1.0 / C, 1.0 / L, 0.0;
  ds->setConstantA(A, siconos::algebra::alias_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  auto& Cm = c.matrices.emplace_back(1, 2);
  Cm << -1.0, 0.0;
  auto& Bm = c.matrices.emplace_back(2, 1);
  Bm << -1.0 / C, 0.0;
  auto& Dm = c.matrices.emplace_back(1, 1);
  Dm << R;
  auto r = std::make_shared<mod::FirstOrderLinearTIR>(Cm, Bm);
  r->setConstantD(Dm);
  auto inter =
      std::make_shared<Interaction>(std::make_shared<mod::ComplementarityConditionNSL>(1), r);
  c.nsds->link(inter, ds);
  c.interactions.push_back(inter);
  c.lambda_level = 0;
  return c;
}

// ---------------------------------------------------------------------------------------
// Variable time step
// ---------------------------------------------------------------------------------------

/* Lengths of the steps: h, then 2h, then h/2, then h again. */
std::vector<double> phases(double h) { return {h, 2 * h, 0.5 * h, h}; }

/* Instants for n steps of each length, and two more: the events manager looks ahead. */
std::vector<double> instants(const std::vector<double>& steps, int n) {
  std::vector<double> tk{0.0};
  for (double h : steps)
    for (int i = 0; i < n; ++i) tk.push_back(tk.back() + h);
  for (int i = 0; i < 2; ++i) tk.push_back(tk.back() + steps.back());
  return tk;
}

SiconosVector state(Case& c) {
  auto row = record(c);
  // without the time
  return Eigen::Map<SiconosVector>(row.data() + 1, static_cast<Eigen::Index>(row.size()) - 1);
}

/* A one-step scheme with steps of variable length must give the same trajectory as a sequence
   of simulations with a constant step, each one starting from the final state of the previous
   one. `build(td, x)` returns the case with the discretisation td, and the initial state x of
   the dynamical system (empty: the default one). */
void checkVariableStep(const std::string& name, double h, int n,
                       const std::function<Case(std::shared_ptr<TimeDiscretisation>,
                                                const SiconosVector&)>& build,
                       double tol = 1e-10) {
  const auto steps = phases(h);
  auto variable =
      build(std::make_shared<TimeDiscretisation>(instants(steps, n)), SiconosVector{});
  SiconosVector x;
  double error = 0.0, scale = 1.0;
  for (double hp : steps) {
    auto constant = build(std::make_shared<TimeDiscretisation>(0.0, hp), x);
    for (int k = 0; k < n; ++k) {
      SiconosVector states[2];
      int i = 0;
      for (Case* c : {&variable, &constant}) {
        c->simulation->advanceToEvent();
        states[i++] = state(*c);
        c->simulation->processEvents();
      }
      error = std::max(error, (states[0] - states[1]).cwiseAbs().maxCoeff());
      scale = std::max(scale, states[1].cwiseAbs().maxCoeff());
    }
    auto ds = constant.dss[0];
    if (auto sods = std::dynamic_pointer_cast<mod::SecondOrderDS>(ds)) {
      x.resize(sods->q_read().size() + sods->velocity_read().size());
      x << sods->q_read(), sods->velocity_read();
    } else {
      x = std::dynamic_pointer_cast<mod::FirstOrderNonLinearDS>(ds)->x_read();
    }
  }
  std::cout << "\n  " << name << ": variable step, relative difference " << error / scale;
  CPPUNIT_ASSERT_MESSAGE(name + ": variable time step", error <= tol * scale);
}

void setInitialState(Case& c, const SiconosVector& x) {
  if (x.size() == 0) return;
  auto n = x.size() / 2;
  SiconosVector q = x.head(n), v = x.tail(n);
  if (auto ds = std::dynamic_pointer_cast<mod::LagrangianDS>(c.dss[0])) {
    ds->reset_q0(q);
    ds->reset_velocity0(v);
  } else if (auto sds = std::dynamic_pointer_cast<mod::LagrangianSparseDS>(c.dss[0])) {
    sds->reset_q0(q);
    sds->reset_velocity0(v);
  } else {
    CPPUNIT_FAIL("setInitialState: unexpected type of system");
  }
  c.dss[0]->resetToInitialState();
}

/* Two systems of two masses, each mass with its spring, damper and force; an obstacle for a
   mass of the first system, and a contact between the two systems. All the operators are
   diagonal: LagrangianLinearDiagonalDS, or LagrangianLinearTIDS with the same matrices. */
Case diagonalSystems(bool diagonal) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  for (int i = 0; i < 2; ++i) {
    SiconosVector q{2}, v{2}, m{2}, k{2}, d{2}, f{2};
    q << 0.5 - i, 0.3;
    v << -i, 1.0;
    m << 2.0 + i, 0.5;
    k << 100.0, 400.0;
    d << 0.4, 0.1;
    f << 1.0, -3.0;
    std::shared_ptr<mod::LagrangianDS> ds;
    if (diagonal) {
      auto lds =
          std::make_shared<mod::LagrangianLinearDiagonalDS>(q, v, k, siconos::algebra::copy_t);
      lds->setMassMatrix(m, siconos::algebra::copy_t);
      lds->setDampingMatrix(d, siconos::algebra::copy_t);
      lds->setConstantFext(f, siconos::algebra::copy_t);
      ds = lds;
    } else {
      SiconosDenseMatrix M = m.asDiagonal(), K = k.asDiagonal(), D = d.asDiagonal();
      auto lds =
          std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, siconos::algebra::copy_t);
      lds->setStiffnessMatrix(K, siconos::algebra::copy_t);
      lds->setDampingMatrix(D, siconos::algebra::copy_t);
      lds->setConstantFext(f, siconos::algebra::copy_t);
      ds = lds;
    }
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
  }
  for (bool obstacle : {true, false}) {
    // obstacle: y = q1_1 + 0.2; contact between the systems: y = q1_0 - q2_0
    auto& H = c.matrices.emplace_back(1, obstacle ? 2 : 4);
    H.setZero();
    H(0, obstacle ? 1 : 0) = 1.0;
    if (!obstacle) H(0, 2) = -1.0;
    auto& b = c.vectors.emplace_back(1);
    b << (obstacle ? 0.2 : 0.0);
    auto inter =
        std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(0.7),
                                      std::make_shared<mod::LagrangianLinearTIR>(H, b));
    if (obstacle)
      c.nsds->link(inter, c.dss[0]);
    else
      c.nsds->link(inter, c.dss[0], c.dss[1]);
    c.interactions.push_back(inter);
  }
  return c;
}

/* Point mass above an obstacle, y = q >= 0, restitution e, with an EventDriven simulation and
   NewMarkAlphaOSI. Mass m, stiffness k, force f, initial position 1 without velocity. The
   relation is linear (LagrangianLinearTIR) or not (LagrangianScleronomousR). */
Case massOnObstacle(double m, double k, double f, double e, bool linear, double T, int n,
                    bool velocityConstraints) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
  SiconosVector q{1}, v{1}, force{1};
  q << 1.0;
  v << 0.0;
  force << f;
  SiconosDenseMatrix M = SiconosDenseMatrix::Constant(1, 1, m);
  SiconosDenseMatrix K = SiconosDenseMatrix::Constant(1, 1, k);
  auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, siconos::algebra::copy_t);
  if (k > 0.0) ds->setStiffnessMatrix(K, siconos::algebra::copy_t);
  ds->setConstantFext(force, siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  std::shared_ptr<mod::LagrangianR> relation;
  if (linear) {
    auto& H = c.matrices.emplace_back(1, 1);
    H << 1.0;
    relation = std::make_shared<mod::LagrangianLinearTIR>(H);
  } else {
    auto r = std::make_shared<mod::LagrangianScleronomousR>();
    r->setComputehFunction([](const siconos::algebra::BlockVector& x,
                              Eigen::Ref<SiconosVector> y) { y(0) = x(0); });
    r->setComputeContactMatrixFunction(
        [](const siconos::algebra::BlockVector&,
           Eigen::Ref<siconos::algebra::MapType> result) { result(0, 0) = 1.0; });
    r->setComputeContactMatrixDotFunction(
        [](const siconos::algebra::BlockVector&, const siconos::algebra::BlockVector&,
           Eigen::Ref<siconos::algebra::MapType> result) { result.setZero(); });
    relation = r;
  }
  auto inter =
      std::make_shared<Interaction>(std::make_shared<mod::NewtonImpactNSL>(e), relation);
  c.nsds->link(inter, ds);
  c.interactions.push_back(inter);
  auto s = std::make_shared<sim::EventDriven>(
      c.nsds, std::make_shared<TimeDiscretisation>(0.0, T / n));
  s->insertIntegrator(std::make_shared<integ::NewMarkAlphaOSI>(0.8, velocityConstraints));
  for (auto level : {sim::SICONOS_OSNSP_ED_IMPACT, sim::SICONOS_OSNSP_ED_SMOOTH_ACC,
                     sim::SICONOS_OSNSP_ED_SMOOTH_POS})
    s->insertNonSmoothProblem(std::make_shared<osns::LCP>(), level);
  s->setToleranceED(1e-9);
  ds->initRhs(0.0);
  c.simulation = s;
  return c;
}

}  // namespace

// ---------------------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------------------

/* Rolling and spinning friction (NewtonImpactRollingFrictionNSL of size 6): the spin of a
   sphere resting on a plane decreases linearly and stops (analytical solution), with the
   local and the global formulations; with the law of size 5 (no spinning friction) it is
   kept. */
void TimeSteppingSchemesTest::sphereSpinningFriction() {
  for (int dim : {6, 5})
    for (bool global : {false, true}) {
      const double err = spinningSphereError(dim, global);
      std::ostringstream msg;
      msg << "spinning sphere, dimension " << dim << (global ? ", global" : ", local")
          << ": relative error " << err;
      std::cout << msg.str() << std::endl;
      CPPUNIT_ASSERT_MESSAGE(msg.str(), err < 1e-8);
    }
}

void TimeSteppingSchemesTest::beadsMoreauJean() {
  auto c = beads();
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  check("beadsMoreauJean", run(c, 300, "beadsMoreauJean"));
}

void TimeSteppingSchemesTest::beadsReplacedModelMoreauJean() {
  // simulation built on a model which is then replaced by another one: the systems and the
  // interactions of the new model must be initialized
  auto c = beads();
  auto other = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
  auto model = c.nsds;
  c.nsds = other;
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  c.nsds = model;
  c.simulation->setNonSmoothDynamicalSystemPtr(model);
  check("beadsMoreauJean", run(c, 300, "beadsReplacedModelMoreauJean"));
}

void TimeSteppingSchemesTest::indexSetsOfTheSimulation() {
  // the graphs belong to the simulation
  auto c = beads();
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  CPPUNIT_ASSERT_EQUAL(size_t(1), size_t(c.simulation->indexSetsSize()));
  run(c, 300);
  auto first = c.simulation;
  auto active = first->indexSet(1);
  const auto n_active = active->size();
  CPPUNIT_ASSERT_EQUAL(size_t(2), size_t(first->indexSetsSize()));
  CPPUNIT_ASSERT_MESSAGE("contacts expected", n_active > 0);
  CPPUNIT_ASSERT_EQUAL(c.nsds->getNumberOfInteractions(), size_t(first->indexSet(0)->size()));
  CPPUNIT_ASSERT_THROW(first->indexSet(2), siconos::exception);

  // a second simulation of the same model has its own sets and leaves the first ones alone
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  CPPUNIT_ASSERT_EQUAL(size_t(1), size_t(c.simulation->indexSetsSize()));
  c.simulation->initialize();
  CPPUNIT_ASSERT_EQUAL(size_t(2), size_t(c.simulation->indexSetsSize()));
  CPPUNIT_ASSERT(c.simulation->indexSet(1) != active);
  CPPUNIT_ASSERT(c.simulation->indexSet(0) != first->indexSet(0));
  for (auto& ds : c.nsds->dynamicalSystemsVector()) {
    auto& g1 = *first->topology().dSG(0);
    auto& g2 = *c.simulation->topology().dSG(0);
    auto& p1 = g1.properties(g1.descriptor(ds));
    auto& p2 = g2.properties(g2.descriptor(ds));
    CPPUNIT_ASSERT(p1.osi() && p2.osi() && p1.osi() != p2.osi());
    CPPUNIT_ASSERT(p1.iterationMatrix && p1.iterationMatrix != p2.iterationMatrix);
    CPPUNIT_ASSERT(p1.workVectors != p2.workVectors);
  }
  CPPUNIT_ASSERT(first->indexSet(1) == active);
  CPPUNIT_ASSERT_EQUAL(n_active, active->size());

  // the simulation sees an interaction removed from the model
  c.simulation->topology().setHasChanged(false);
  c.simulation->initialize();
  CPPUNIT_ASSERT_MESSAGE("nothing changed", !c.simulation->topology().hasChanged());
  auto I0 = c.simulation->indexSet(0);
  c.nsds->removeInteraction(I0->bundle(*I0->begin()));
  c.simulation->initialize();
  CPPUNIT_ASSERT_MESSAGE("interaction removed", c.simulation->topology().hasChanged());
}

void TimeSteppingSchemesTest::beadsTwoSimulationsOfTheSameModel() {
  // a simulation with another scheme, then the state is reset: the second simulation must give
  // the same results as with a new model
  auto c = beads();
  setupSimulation(c, Scheme::direct_projection, 2e-3);
  run(c, 300);
  auto first = c.simulation;
  for (auto& ds : c.nsds->dynamicalSystemsVector()) ds->resetToInitialState();
  for (auto& inter : c.nsds->interactions()) inter->resetAllLambda();
  c.nsds->setCurrentTime(c.nsds->t0());
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  check("beadsMoreauJean", run(c, 300, "beadsTwoSimulationsOfTheSameModel"));
}

void TimeSteppingSchemesTest::beadsCombinedProjection() {
  auto c = beads();
  setupSimulation(c, Scheme::combined_projection, 2e-3);
  check("beadsCombinedProjection", run(c, 300, "beadsCombinedProjection"));
}

/* The position-level matrix of the projection, built with the dense and the sparse block
   storages from the same index set, must be the same (the MLCP solvers do not accept the
   sparse block storage: the matrix is checked alone). The beads have parallel edges
   (interactions sharing two dynamical systems). Returns the number of coupled matrices
   checked. */
int checkProjectionSparseBlockMatrix(sim::Simulation& simulation) {
  auto pb = simulation.oneStepNSProblem(sim::SICONOS_OSNSP_TS_POS);
  auto& indexSet = *simulation.indexSet(pb->indexSetLevel());
  if (indexSet.size() == 0 || indexSet.edges_number() == 0) return 0;
  // only after a projection that computed every block
  for (auto [vi, viend] = indexSet.vertices(); vi != viend; ++vi)
    if (!indexSet.blockProj[*vi]) return 0;
  for (auto [ei, eiend] = indexSet.edges(); ei != eiend; ++ei)
    if (!indexSet.upper_blockProj[*ei] || !indexSet.lower_blockProj[*ei]) return 0;
  osns::OSNSMatrixProjectOnConstraints dense(0, 0, NM_DENSE), blocks(0, 0, NM_SPARSE_BLOCK);
  dense.fillM(indexSet);
  blocks.fillM(indexSet);
  CPPUNIT_ASSERT_EQUAL(dense.rows(), blocks.rows());
  const auto& M = *dense.defaultMatrix();
  const NumericsMatrix* B = blocks.numericsMatrix().get();
  for (int i = 0; i < static_cast<int>(dense.rows()); ++i)
    for (int j = 0; j < static_cast<int>(dense.rows()); ++j)
      CPPUNIT_ASSERT_EQUAL(M(i, j), NM_get_value(B, i, j));
  return 1;
}

void TimeSteppingSchemesTest::beadsDirectProjection() {
  auto c = beads();
  setupSimulation(c, Scheme::direct_projection, 2e-3);
  int checked = 0;
  c.extra = [&](std::vector<double>&) {
    checked += checkProjectionSparseBlockMatrix(*c.simulation);
  };
  check("beadsDirectProjection", run(c, 300, "beadsDirectProjection"));
  CPPUNIT_ASSERT_MESSAGE("no coupled projection matrix checked", checked > 0);
}

void TimeSteppingSchemesTest::beadsD1MinusAccelerationLevel() {
  auto c = beads();
  setupSimulation(c, Scheme::d1minus_acceleration, 2e-3);
  check("beadsD1MinusAccelerationLevel", run(c, 300, "beadsD1MinusAccelerationLevel"));
}

void TimeSteppingSchemesTest::beadsD1MinusVelocityLevel() {
  auto c = beads();
  setupSimulation(c, Scheme::d1minus_velocity, 2e-3);
  check("beadsD1MinusVelocityLevel", run(c, 300, "beadsD1MinusVelocityLevel"));
}

void TimeSteppingSchemesTest::beadsSchatzmanPaoli() {
  auto c = beads();
  setupSimulation(c, Scheme::schatzman_paoli, 2e-3);
  check("beadsSchatzmanPaoli", run(c, 300, "beadsSchatzmanPaoli"));
}

void TimeSteppingSchemesTest::oscillatorsMoreauJeanBilbao() {
  auto c = oscillators();
  auto td = std::make_shared<TimeDiscretisation>(0.0, 2e-3);
  c.simulation = std::make_shared<sim::TimeStepping>(
      c.nsds, td, std::make_shared<integ::MoreauJeanBilbaoOSI>(),
      std::make_shared<osns::LCP>());
  check("oscillatorsMoreauJeanBilbao", run(c, 400, "oscillatorsMoreauJeanBilbao"));
}

void TimeSteppingSchemesTest::disk2DFrictionMoreauJean() {
  auto c = disk2D();
  setupFrictionSimulation(c, 2, false, 5e-3);
  check("disk2DFrictionMoreauJean", run(c, 200, "disk2DFrictionMoreauJean"));
}

void TimeSteppingSchemesTest::sphere3DFrictionMoreauJean() {
  auto c = sphere3D();
  setupFrictionSimulation(c, 3, false, 5e-3);
  check("sphere3DFrictionMoreauJean", run(c, 200, "sphere3DFrictionMoreauJean"));
}

void TimeSteppingSchemesTest::sphere3DFrictionMoreauJeanGOSI() {
  auto c = sphere3D();
  setupFrictionSimulation(c, 3, true, 5e-3);
  check("sphere3DFrictionMoreauJeanGOSI", run(c, 200, "sphere3DFrictionMoreauJeanGOSI"));
}

void TimeSteppingSchemesTest::rockingBlockMoreauJean() {
  auto c = rockingBlock();
  setupSimulation(c, Scheme::moreau_jean, 5e-3);
  check("rockingBlockMoreauJean", run(c, 200, "rockingBlockMoreauJean"));
}

void TimeSteppingSchemesTest::rockingBlockCombinedProjection() {
  auto c = rockingBlock();
  setupSimulation(c, Scheme::combined_projection, 5e-3);
  check("rockingBlockCombinedProjection", run(c, 200, "rockingBlockCombinedProjection"));
}

void TimeSteppingSchemesTest::rockingBlockCombinedProjectionFromOrigin() {
  auto c = rockingBlock();
  setupSimulation(c, Scheme::combined_projection_from_origin, 5e-3);
  check("rockingBlockCombinedProjectionFromOrigin",
        run(c, 200, "rockingBlockCombinedProjectionFromOrigin"));
}

void TimeSteppingSchemesTest::rockingBlockDirectProjection() {
  auto c = rockingBlock();
  setupSimulation(c, Scheme::direct_projection, 5e-3);
  check("rockingBlockDirectProjection", run(c, 200, "rockingBlockDirectProjection"));
}

void TimeSteppingSchemesTest::rockingBlockD1Minus() {
  auto c = rockingBlock();
  setupSimulation(c, Scheme::d1minus_acceleration, 5e-3);
  check("rockingBlockD1Minus", run(c, 200, "rockingBlockD1Minus"));
}

void TimeSteppingSchemesTest::doublePendulumMoreauJean() {
  auto c = doublePendulum();
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  check("doublePendulumMoreauJean", run(c, 400, "doublePendulumMoreauJean"));
}

void TimeSteppingSchemesTest::doublePendulumD1Minus() {
  auto c = doublePendulum();
  setupSimulation(c, Scheme::d1minus_acceleration, 2e-3);
  check("doublePendulumD1Minus", run(c, 400, "doublePendulumD1Minus"));
}

void TimeSteppingSchemesTest::bilateralPendulumMoreauJean() {
  auto c = bilateralPendulum();
  setupSimulation(c, Scheme::moreau_jean, 2e-3, 0.5, true);
  check("bilateralPendulumMoreauJean", run(c, 400, "bilateralPendulumMoreauJean"));
}

void TimeSteppingSchemesTest::bilateralPendulumCombinedProjection() {
  auto c = bilateralPendulum();
  setupSimulation(c, Scheme::combined_projection, 2e-3, 0.5, true);
  check("bilateralPendulumCombinedProjection",
        run(c, 400, "bilateralPendulumCombinedProjection"));
}

void TimeSteppingSchemesTest::cubeFrictionMoreauJean() {
  // until t = 0.5: afterwards the cube rests on 4 frictional contacts, an indeterminate
  // problem on which NSGS converges very slowly (and the Newton solvers are much slower)
  auto c = cube(true);
  setupFrictionSimulation(c, 3, false, 4e-3);
  check("cubeFrictionMoreauJean", run(c, 125, "cubeFrictionMoreauJean"));
}

void TimeSteppingSchemesTest::cubeFrictionMoreauJeanGOSI() {
  // until t = 0.5: afterwards the cube rests on 4 frictional contacts, an indeterminate
  // problem on which NSGS converges very slowly (and the Newton solvers are much slower)
  auto c = cube(true);
  setupFrictionSimulation(c, 3, true, 4e-3);
  check("cubeFrictionMoreauJeanGOSI", run(c, 125, "cubeFrictionMoreauJeanGOSI"));
}

void TimeSteppingSchemesTest::cubeFrictionMoreauJeanGOSIRestitutionTerm() {
  // restitution term of MoreauJeanGOSI: at every step, b_N = e_n (H^T v_k)_N with H the
  // assembled matrix (current contact matrices) and v_k the twist at the beginning of the
  // step, i.e. the stored e_n y_k is consistent with H (TimeStepping::updateAndSwapAllOutput
  // recomputes y_k after the contact detection), including for the contacts created during
  // the simulation (CubeCornerDetection: corner already below the plane).
  auto c = cube(true, false);
  setupFrictionSimulation(c, 3, true, 4e-3);
  auto detection = std::make_shared<CubeCornerDetection>(c);
  c.simulation->insertInteractionManager(detection);
  auto pb = std::dynamic_pointer_cast<osns::GlobalFrictionContact>(
      (*c.simulation->oneStepNSProblems())[0]);
  CPPUNIT_ASSERT(pb);
  auto ds = std::static_pointer_cast<mod::NewtonEulerDS>(c.dss[0]);
  const double en = 0.5;
  int steps_with_contacts = 0;
  double max_change = 0.0;  // max |b_N - e_n y_k| (y_k: the stored output)
  for (int k = 0; k < 125; ++k) {
    c.simulation->advanceToEvent();
    const auto& b = *pb->b();
    if (b.size() > 0) {
      steps_with_contacts++;
      SiconosVector v_k = ds->twistMemory().getSiconosVector(0);
      SiconosVector u(b.size());
      NM_tgemv(1.0, &*pb->H()->numericsMatrix(), v_k.data(), 0.0, u.data());
      for (Eigen::Index i = 0; i < b.size(); i += 3) {
        CPPUNIT_ASSERT_DOUBLES_EQUAL(en * u(i), b(i), 1e-14 * (1.0 + std::abs(u(i))));
        CPPUNIT_ASSERT_EQUAL(0.0, b(i + 1));  // e_t = 0
      }
      auto& indexSet = *c.simulation->indexSet(pb->indexSetLevel());
      siconos::graphs::InteractionsGraph::VIterator ui, uiend;
      for (std::tie(ui, uiend) = indexSet.vertices(); ui != uiend; ++ui) {
        auto pos = static_cast<Eigen::Index>(indexSet.properties(*ui).absolute_position);
        max_change =
            std::max(max_change, std::abs(b(pos) - en * indexSet.bundle(*ui)->y_k(1)(0)));
      }
    }
    c.simulation->processEvents();
  }
  CPPUNIT_ASSERT(detection->links > 1);
  CPPUNIT_ASSERT(steps_with_contacts > 10);
  CPPUNIT_ASSERT(max_change <= 1e-14);
}

void TimeSteppingSchemesTest::cubeMoreauJean() {
  auto c = cube(false);
  setupSimulation(c, Scheme::moreau_jean, 4e-3);
  check("cubeMoreauJean", run(c, 200, "cubeMoreauJean"));
}

void TimeSteppingSchemesTest::cubeDirectProjection() {
  auto c = cube(false);
  setupSimulation(c, Scheme::direct_projection, 4e-3);
  check("cubeDirectProjection", run(c, 200, "cubeDirectProjection"));
}

void TimeSteppingSchemesTest::cubeCombinedProjection() {
  auto c = cube(false);
  setupSimulation(c, Scheme::combined_projection, 4e-3);
  check("cubeCombinedProjection", run(c, 200, "cubeCombinedProjection"));
}

void TimeSteppingSchemesTest::freeRigidBodyMoreauJean() {
  // rotation close to the intermediate principal axis: unstable (Dzhanibekov effect)
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 2.0);
  siconos::algebra::SiconosVector7 q;
  q << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0;
  siconos::algebra::SiconosVector6 v;
  // growth rate of the instability w sqrt((I2 - I1)(I3 - I2) / (I1 I3)) = 2.9 / s: the
  // perturbation 0.1 leads to a flip around t = 1.35
  v << 0.0, 0.0, 0.0, 0.1, 5.0, 0.1;
  siconos::algebra::SiconosMatrix33 I = siconos::algebra::SiconosMatrix33::Zero();
  I.diagonal() << 1.0, 2.0, 3.0;
  auto ds = std::make_shared<mod::NewtonEulerDS>(q, v, 1.0, I, siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  setupSimulation(c, Scheme::moreau_jean, 1e-2);
  check("freeRigidBodyMoreauJean", run(c, 200, "freeRigidBodyMoreauJean"));
}

void TimeSteppingSchemesTest::circuitRLCDEulerMoreau() { circuitRLCD(false); }

void TimeSteppingSchemesTest::circuitRLCDEulerMoreauResiduals() {
  // Newton loop with the residual-based convergence criteria on y and r
  circuitRLCD(true);
}

void TimeSteppingSchemesTest::circuitRLCD(bool residuals) {
  auto c = circuit();
  auto td = std::make_shared<TimeDiscretisation>(0.0, 1e-5);
  c.simulation = std::make_shared<sim::TimeStepping>(
      c.nsds, td, std::make_shared<integ::EulerMoreauOSI>(0.5), std::make_shared<osns::LCP>());
  std::string name = residuals ? "circuitRLCDEulerMoreauResiduals" : "circuitRLCDEulerMoreau";
  if (residuals) {
    auto ts = std::static_pointer_cast<sim::TimeStepping>(c.simulation);
    ts->setComputeResiduY(true);
    ts->setComputeResiduR(true);
  }
  check(name, run(c, 500, name));
}

void TimeSteppingSchemesTest::stepSystemEulerMoreauType2R() {
  // Piecewise-linear gene regulatory network (SignSystem of the tutorials, biology/
  // StepSystem): x' = f(x) + g(lambda), y = h(x), relay law -1 <= lambda <= 1 (sign of y),
  // with a nonlinear g (FirstOrderType2R relation). EulerMoreauOSI with the Newton loop
  // on the linearised relation and the residual of the output. The trajectory reaches the
  // switching surfaces and slides on them.
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 3.0);
  SiconosVector x0{2};
  x0 << 1.0, 6.0;
  auto ds = std::make_shared<mod::FirstOrderNonLinearDS>(x0, siconos::algebra::copy_t);
  ds->setComputefVectorFunction([](const Eigen::Ref<const SiconosVector>& x, double,
                                   Eigen::Ref<siconos::algebra::MapVectorType> f) {
    f(0) = -4.5 * x(0);
    f(1) = -1.5 * x(1);
  });
  ds->setComputeJacobianfOver_xFunction([](const Eigen::Ref<const SiconosVector>&, double,
                                           Eigen::Ref<siconos::algebra::MapType> J) {
    J.setZero();
    J(0, 0) = -4.5;
    J(1, 1) = -1.5;
  });
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);

  auto r = std::make_shared<mod::FirstOrderType2R>();
  r->setComputehFunction([](const siconos::algebra::BlockVector& x,
                            const Eigen::Ref<const SiconosVector>&,
                            Eigen::Ref<SiconosVector> y) {
    y(0) = x(0) - 4;
    y(1) = x(1) - 4;
    y(2) = x(0) - 8;
    y(3) = x(1) - 8;
  });
  r->setComputegFunction(
      [](const Eigen::Ref<const SiconosVector>& l, siconos::algebra::BlockVector& g) {
        g(0) = 10.0 * (1 + l(2)) * (1 - l(1));
        g(1) = 10.0 * (1 - l(0)) * (1 + l(3));
      });
  auto& C = c.matrices.emplace_back(4, 2);
  C << 1, 0, 0, 1, 1, 0, 0, 1;
  r->setConstantJacobianhOver_state(C);
  r->setComputeJacobiangOver_lambdaFunction(
      [](const Eigen::Ref<const SiconosVector>& l, Eigen::Ref<siconos::algebra::MapType> B) {
        B.setZero();
        B(1, 0) = -10.0 * (1 + l(3));
        B(0, 1) = -10.0 * (1 + l(2));
        B(0, 2) = 10.0 * (1 - l(1));
        B(1, 3) = 10.0 * (1 - l(0));
      });
  auto inter = std::make_shared<Interaction>(std::make_shared<mod::RelayNSL>(4, -1.0, 1.0), r);
  c.nsds->link(inter, ds);
  c.interactions.push_back(inter);

  auto td = std::make_shared<TimeDiscretisation>(0.0, 1e-3);
  auto osnsp = std::make_shared<osns::Relay>(SICONOS_RELAY_LEMKE);
  osnsp->numericsSolverOptions()->dparam[0] = 1e-8;
  auto ts = std::make_shared<sim::TimeStepping>(
      c.nsds, td, std::make_shared<integ::EulerMoreauOSI>(0.5), osnsp);
  ts->setComputeResiduY(true);
  ts->setUseRelativeConvergenceCriteron(false);
  ts->setNewtonTolerance(5e-4);
  ts->setNewtonMaxIteration(20);
  ts->setResetAllLambda(false);
  c.simulation = ts;
  c.lambda_level = 0;
  // the number of Newton iterations is part of the result: with a correct linearisation
  // the Newton loop converges in a few iterations (it reached the maximum, 20, at each
  // step when the linearisation was wrong)
  unsigned int maxNewton = 0;
  c.extra = [&maxNewton, ts, inter](std::vector<double>& row) {
    append(row, *inter->lambda(0));  // the 4 multipliers
    maxNewton = std::max(maxNewton, ts->getNewtonNbIterations());
    row.push_back(ts->getNewtonNbIterations());
  };
  auto samples = run(c, 3000, "stepSystemEulerMoreauType2R");
  CPPUNIT_ASSERT_MESSAGE("Newton loop not converged (max iterations reached)", maxNewton < 20);
  check("stepSystemEulerMoreauType2R", samples);
}

// ---------------------------------------------------------------------------------------
// Variants added to cover more of the time-stepping code (see the coverage report)
// ---------------------------------------------------------------------------------------

void TimeSteppingSchemesTest::beadsManagedMoreauJean() {
  // Same beads as beadsMoreauJean, but the bead/bead interactions are created and removed
  // by an interaction manager: same trajectory (the interactions exist whenever they can
  // become active).
  auto c = beads(true);
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  auto detection = std::make_shared<BeadsContactDetection>(c, 0.05, 0.1);
  c.simulation->insertInteractionManager(detection);
  c.extra = [detection](std::vector<double>& row) {
    for (auto& inter : detection->pairs) {
      row.push_back(inter ? (*inter->y(0))(0) : 0.0);
      row.push_back(inter ? (*inter->lambda(1))(0) : 0.0);
    }
  };
  auto samples = run(c, 300, "beadsManagedMoreauJean");
  CPPUNIT_ASSERT_MESSAGE("no interaction created", detection->links > 0);
  CPPUNIT_ASSERT_MESSAGE("no interaction removed", detection->unlinks > 0);
  check("beadsManagedMoreauJean", samples);
}

void TimeSteppingSchemesTest::beadsMoreauJeanSparseBlockStorage() {
  auto c = beads();
  setupSimulation(c, Scheme::moreau_jean, 2e-3, 0.5, false, [](osns::LinearOSNS& pb) {
    // the sparse block storage needs a block solver (not Lemke)
    pb.setMStorageType(NM_SPARSE_BLOCK);
    pb.setSolverId(SICONOS_LCP_NSGS_SBM);
    setTolerance(pb, 1e-14, 100000);
  });
  check("beadsMoreauJeanSparseBlockStorage", run(c, 300, "beadsMoreauJeanSparseBlockStorage"));
}

void TimeSteppingSchemesTest::sphere3DFrictionMoreauJeanReducedDirect() {
  // the reduced direct assembly is implemented for the sparse storage only (and the LCP
  // driver handles dense matrices only: the frictional contact problem is used here)
  auto c = sphere3D();
  setupFrictionSimulation(c, 3, false, 5e-3, 0.5, [](osns::LinearOSNS& pb) {
    pb.setMStorageType(NM_SPARSE);
    pb.setAssemblyType(osns::LinearOSNSAssemblyType::REDUCED_DIRECT);
  });
  check("sphere3DFrictionMoreauJeanReducedDirect",
        run(c, 200, "sphere3DFrictionMoreauJeanReducedDirect"));
}

void TimeSteppingSchemesTest::springChainClampedMoreauJean() {
  auto c = springChain(true);
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  check("springChainClampedMoreauJean", run(c, 400, "springChainClampedMoreauJean"));
}

void TimeSteppingSchemesTest::springChainSchatzmanPaoli() {
  // stiffness and damping terms of the Schatzman-Paoli scheme
  auto c = springChain(false, true);
  setupSimulation(c, Scheme::schatzman_paoli, 2.5e-3);
  check("springChainSchatzmanPaoli", run(c, 400, "springChainSchatzmanPaoli"));
}

void TimeSteppingSchemesTest::springChainMoreauJean() {
  auto c = springChain(false);
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  check("springChainMoreauJean", run(c, 400, "springChainMoreauJean"));
}

void TimeSteppingSchemesTest::frictionOscillatorMoreauJean() {
  auto c = frictionOscillator(false);
  setupFrictionSimulation(c, 3, false, 5e-3);
  check("frictionOscillatorMoreauJean", run(c, 200, "frictionOscillatorMoreauJean"));
}

void TimeSteppingSchemesTest::frictionOscillatorMoreauJeanGOSI() {
  auto c = frictionOscillator(false);
  setupFrictionSimulation(c, 3, true, 5e-3);
  check("frictionOscillatorMoreauJeanGOSI", run(c, 200, "frictionOscillatorMoreauJeanGOSI"));
}

void TimeSteppingSchemesTest::frictionOscillatorSparseMoreauJean() {
  auto c = frictionOscillator(true);
  setupFrictionSimulation(c, 3, false, 5e-3);
  check("frictionOscillatorSparseMoreauJean",
        run(c, 200, "frictionOscillatorSparseMoreauJean"));
}

void TimeSteppingSchemesTest::frictionOscillatorSparseMoreauJeanGOSI() {
  auto c = frictionOscillator(true);
  setupFrictionSimulation(c, 3, true, 5e-3);
  check("frictionOscillatorSparseMoreauJeanGOSI",
        run(c, 200, "frictionOscillatorSparseMoreauJeanGOSI"));
}

void TimeSteppingSchemesTest::sphere3DFrictionMoreauJeanGOSIGlobalReduced() {
  auto c = sphere3D();
  setupFrictionSimulation(c, 3, true, 5e-3, 0.5, [](osns::LinearOSNS& pb) {
    pb.setAssemblyType(osns::LinearOSNSAssemblyType::GLOBAL_REDUCED);
  });
  check("sphere3DFrictionMoreauJeanGOSIGlobalReduced",
        run(c, 200, "sphere3DFrictionMoreauJeanGOSIGlobalReduced"));
}

void TimeSteppingSchemesTest::bilateralPendulumDirectProjection() {
  auto c = bilateralPendulum();
  setupSimulation(c, Scheme::direct_projection, 2e-3, 0.5, true);
  check("bilateralPendulumDirectProjection", run(c, 400, "bilateralPendulumDirectProjection"));
}

void TimeSteppingSchemesTest::doublePendulumMoreauJeanNonlinearFull() {
  // Newton loop with the update of the interactions and index sets at each iteration
  // (the residual-based criteria are not implemented for MoreauJeanOSI, see
  // circuitRLCDEulerMoreauResiduals)
  auto c = doublePendulum();
  setupSimulation(c, Scheme::moreau_jean, 2e-3);
  auto ts = std::static_pointer_cast<sim::TimeStepping>(c.simulation);
  ts->setNewtonOptions(sim::TimeSteppingType::NONLINEAR_FULL);
  check("doublePendulumMoreauJeanNonlinearFull",
        run(c, 400, "doublePendulumMoreauJeanNonlinearFull"));
}

void TimeSteppingSchemesTest::stackMoreauJean() {
  auto c = stack(false);
  setupSimulation(c, Scheme::moreau_jean, 4e-3);
  check("stackMoreauJean", run(c, 200, "stackMoreauJean"));
}

void TimeSteppingSchemesTest::stackMoreauJeanSymmetricGraph() {
  // same as stackMoreauJean, with the symmetric version of the interaction graphs
  // (OneStepNSProblem::updateInteractionBlocks, symmetric case): same trajectory
  auto c = stack(false);
  setupSimulation(c, Scheme::moreau_jean, 4e-3);
  c.simulation->setSymmetric(true);
  check("stackMoreauJeanSymmetricGraph", run(c, 200, "stackMoreauJeanSymmetricGraph"));
}

void TimeSteppingSchemesTest::stackDirectProjection() {
  auto c = stack(false);
  setupSimulation(c, Scheme::direct_projection, 4e-3);
  check("stackDirectProjection", run(c, 200, "stackDirectProjection"));
}

// The tests below have no reference file: they compare the trajectories given by two
// descriptions of the same system.

void TimeSteppingSchemesTest::diagonalSystemMoreauJean() {
  // LagrangianLinearDiagonalDS, alone or in contact with another type of system
  auto trajectory = [](Model model1, Model model2, const std::string& name) {
    auto c = twoOscillators(model1, model2);
    setupSimulation(c, Scheme::moreau_jean, 2e-3);
    auto samples = run(c, 400, name);
    CPPUNIT_ASSERT_MESSAGE(name + ": NaN in the trajectory", samples.allFinite());
    return samples;
  };
  auto ref = trajectory(Model::dense, Model::dense, "twoOscillatorsDense");
  compare("twoOscillatorsSparse",
          trajectory(Model::sparse, Model::sparse, "twoOscillatorsSparse"), ref);
  compare("twoOscillatorsMixed",
          trajectory(Model::diagonal, Model::sparse, "twoOscillatorsMixed"), ref);
  compare("twoOscillatorsDiagonal",
          trajectory(Model::diagonal, Model::diagonal, "twoOscillatorsDiagonal"), ref);
}

void TimeSteppingSchemesTest::clampedNonlinearSystemMoreauJean() {
  // boundary conditions on the systems whose iteration matrix is updated
  auto trajectory = [](Model model, const std::string& name) {
    auto c = clampedChain(model);
    setupSimulation(c, Scheme::moreau_jean, 2e-3);
    return run(c, 400, name);
  };
  auto ref = trajectory(Model::dense, "clampedChainDense");
  compare("clampedChainNonlinear", trajectory(Model::nonlinear, "clampedChainNonlinear"), ref);
  compare("clampedChainNonlinearSparse",
          trajectory(Model::nonlinear_sparse, "clampedChainNonlinearSparse"), ref);
}

void TimeSteppingSchemesTest::movingBoundaryMoreauJean() {
  // velocities prescribed on one dof, or on two coupled dofs: linear systems (one solve)
  // against the nonlinear description (Newton iterations on the residual)
  const double h = 2e-3;
  for (int n = 1; n <= 2; ++n) {
    // the mean velocity pushes the chain against the wall
    const SiconosVector a = SiconosVector::Constant(n, 0.3), phi = SiconosVector::Zero(n);
    const SiconosVector b = SiconosVector::LinSpaced(2, 0.5, 0.3).head(n);
    const SiconosVector omega = SiconosVector::LinSpaced(2, 20.0, 35.0).head(n);
    auto trajectory = [&](Model model, const std::string& name) {
      const double f0 = 7.0;
      auto c = clampedChain(model, f0);
      mod::BoundaryCondition::Indices dofs;
      for (int i = 0; i < n; ++i) dofs.push_back(i);
      auto ds = std::static_pointer_cast<mod::SecondOrderDS>(c.dss[0]);
      ds->setBoundaryConditions(std::make_shared<mod::HarmonicBC>(dofs, a, b, omega, phi));
      setupSimulation(c, Scheme::moreau_jean, h);
      // reaction to the boundary conditions: balance of the impulses over the step, with
      // M = Id, C = 0.01 K and theta = 1/2, checked at each step and recorded
      c.extra = [ds, n, h, f0, name](std::vector<double>& row) {
        SiconosDenseMatrix K(3, 3);
        K << 100.0, -100.0, 0.0, -100.0, 200.0, -100.0, 0.0, -100.0, 100.0;
        const SiconosVector q = ds->q_read(), v = ds->velocity_read();
        const auto& qk = ds->qMemory().getSiconosVector(0);
        const auto& vk = ds->velocityMemory().getSiconosVector(0);
        SiconosVector r = ds->p_read(1) - (v - vk) - 0.5 * h * K * (q + qk + 0.01 * (v + vk));
        r(0) += h * f0;
        for (int i = 0; i < n; ++i) {
          const double value = (*ds->reactionToBoundaryConditions())(i);
          CPPUNIT_ASSERT_DOUBLES_EQUAL_MESSAGE(name + ": reaction", r(i), value, 1e-11);
          row.push_back(value);
        }
      };
      return run(c, 400, name + std::to_string(n));
    };
    auto ref = trajectory(Model::nonlinear, "movingBoundaryNonlinear");
    // the impacts fall between the samples: the driven mass passes the wall (0.05) and the
    // last one is held by it (columns t, q, v, gap, impulse)
    CPPUNIT_ASSERT_MESSAGE("no contact",
                           ref.col(1).maxCoeff() > 0.15 && ref.col(7).minCoeff() > -0.01);
    for (Model model : {Model::dense, Model::sparse}) {
      const std::string name =
          model == Model::dense ? "movingBoundaryDense" : "movingBoundarySparse";
      auto samples = trajectory(model, name);
      // columns t, q, v: the prescribed velocities are reached
      for (Eigen::Index k = 1; k < samples.rows(); ++k)
        for (int i = 0; i < n; ++i)
          CPPUNIT_ASSERT_DOUBLES_EQUAL(a(i) + b(i) * std::cos(omega(i) * samples(k, 0)),
                                       samples(k, 4 + i), 1e-10);
      compare(name + std::to_string(n), samples, ref);
    }
  }
}

void TimeSteppingSchemesTest::nonlinearSystemMoreauJeanGOSI() {
  // the global formulation gives the solution of the reduced one, also when the iteration
  // matrix is not the mass matrix (springs and dampers)
  for (double k : {0.0, 200.0}) {
    const std::string suffix = k > 0.0 ? "Springs" : "";
    auto trajectory = [&](Model model, bool global, const std::string& name) {
      auto c = disk2D(model, k);
      setupFrictionSimulation(c, 2, global, 5e-3);
      return run(c, 200, name + suffix);
    };
    auto ref = trajectory(Model::dense, false, "disk2DOSIDense");
    const std::vector<std::pair<Model, std::string>> models{
        {Model::dense, "disk2DGOSIDense"},
        {Model::diagonal, "disk2DGOSIDiagonal"},
        {Model::sparse, "disk2DGOSISparse"},
        {Model::nonlinear, "disk2DGOSINonlinear"},
        {Model::nonlinear_sparse, "disk2DGOSINonlinearSparse"}};
    for (const auto& model : models)
      compare(model.second + suffix, trajectory(model.first, true, model.second), ref);
  }
}

void TimeSteppingSchemesTest::gyroscopicBodyMoreauJeanGOSI() {
  // rigid body with three different moments of inertia: the iteration matrix contains the
  // Jacobian of the gyroscopic moment. Same solution as the reduced formulation.
  auto trajectory = [](bool global, const std::string& name) {
    auto c = cube(true, true, true);
    setupFrictionSimulation(c, 3, global, 4e-3);
    return run(c, 60, name);
  };
  auto ref = trajectory(false, "gyroscopicBodyOSI");
  compare("gyroscopicBodyGOSI", trajectory(true, "gyroscopicBodyGOSI"), ref);
}

void TimeSteppingSchemesTest::compliantContactMoreauJean() {
  // compliant contact between two systems, or in one system with all the degrees of freedom:
  // the columns (q1, q2, v1, v2) and (q1, v1, q2, v2) are ordered in the same way
  auto trajectory = [](bool two_systems, const std::string& name) {
    auto c = compliantContact(two_systems);
    setupSimulation(c, Scheme::moreau_jean, 2e-3);
    return run(c, 400, name);
  };
  auto ref = trajectory(false, "compliantContactOneSystem");
  auto samples = trajectory(true, "compliantContactTwoSystems");
  samples.col(2).swap(samples.col(3));
  CPPUNIT_ASSERT_MESSAGE("no contact", ref.rightCols(1).maxCoeff() > 0.0);
  compare("compliantContactTwoSystems", samples, ref);
}

void TimeSteppingSchemesTest::variableStepSecondOrder() {
  // All the integrators which keep W from one step to the next, with each storage of the
  // matrices, impacts, friction and boundary conditions.
  using Td = std::shared_ptr<TimeDiscretisation>;
  for (bool dense : {true, false})
    for (bool clamped : {false, true})
      checkVariableStep(std::string("springChain ") + (dense ? "dense" : "sparse") +
                            (clamped ? ", clamped" : ""),
                        2e-3, 60, [=](Td td, const SiconosVector& x) {
                          auto c = springChain(clamped, dense);
                          setInitialState(c, x);
                          setupSimulation(c, Scheme::moreau_jean, td);
                          return c;
                        });
  for (bool sparse : {false, true})
    for (bool global : {false, true})
      checkVariableStep(std::string("frictionOscillator ") + (sparse ? "sparse" : "dense") +
                            (global ? ", MoreauJeanGOSI" : ", MoreauJeanOSI"),
                        5e-3, 40, [=](Td td, const SiconosVector& x) {
                          auto c = frictionOscillator(sparse);
                          setInitialState(c, x);
                          setupFrictionSimulation(c, 3, global, td);
                          return c;
                        });
  checkVariableStep("oscillators, MoreauJeanBilbaoOSI", 2e-3, 80,
                    [](Td td, const SiconosVector& x) {
                      auto c = oscillators();
                      setInitialState(c, x);
                      c.simulation = std::make_shared<sim::TimeStepping>(
                          c.nsds, td, std::make_shared<integ::MoreauJeanBilbaoOSI>(),
                          std::make_shared<osns::LCP>());
                      return c;
                    });
  checkVariableStep("oscillators, MoreauJeanOSI", 2e-3, 80, [](Td td, const SiconosVector& x) {
    auto c = oscillators();
    setInitialState(c, x);
    setupSimulation(c, Scheme::moreau_jean, td);
    return c;
  });
  // the problem at the position level is updated only when W or the index sets change
  checkVariableStep("springChain, direct projection", 2e-3, 60,
                    [](Td td, const SiconosVector& x) {
                      auto c = springChain(false, true);
                      setInitialState(c, x);
                      setupSimulation(c, Scheme::direct_projection, td);
                      return c;
                    });
}

void TimeSteppingSchemesTest::variableStepEulerMoreau() {
  checkVariableStep("circuitRLCD", 1e-5, 100,
                    [](std::shared_ptr<TimeDiscretisation> td, const SiconosVector& x) {
                      auto c = circuit();
                      if (x.size() > 0) {
                        c.dss[0]->setX0(x, siconos::algebra::copy_t);
                        c.dss[0]->resetToInitialState();
                      }
                      c.simulation = std::make_shared<sim::TimeStepping>(
                          c.nsds, td, std::make_shared<integ::EulerMoreauOSI>(0.5),
                          std::make_shared<osns::LCP>());
                      return c;
                    });
}

void TimeSteppingSchemesTest::variableStepSchatzmanPaoliThrows() {
  // two-step scheme written for a constant step: an exception, not a wrong result
  auto c = springChain(false, true);
  setupSimulation(c, Scheme::schatzman_paoli,
                  std::make_shared<TimeDiscretisation>(instants({2e-3, 1e-3}, 3)));
  for (int k = 0; k < 3; ++k) {
    c.simulation->advanceToEvent();
    c.simulation->processEvents();
  }
  CPPUNIT_ASSERT_THROW(c.simulation->advanceToEvent(), siconos::exception);
}

void TimeSteppingSchemesTest::variableStepNewMarkAlpha() {
  // Unit mass and spring, q(t) = cos(t), with an EventDriven simulation without contact. The
  // steps are 3 h / 2 and h / 2 alternately: with the W of the first step, the Newton loop
  // diverges at the second one.
  const double T = 10.0;
  auto error = [&](bool uneven, int n) {
    auto nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
    SiconosVector q{1}, v{1};
    q << 1.0;
    v << 0.0;
    SiconosDenseMatrix M = SiconosDenseMatrix::Identity(1, 1);
    auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, v, M, siconos::algebra::copy_t);
    ds->setStiffnessMatrix(M, siconos::algebra::copy_t);
    nsds->insertDynamicalSystem(ds);
    std::vector<double> tk{0.0};
    for (int k = 0; k < n + 2; ++k)
      tk.push_back(tk.back() + T / n * (uneven ? (k % 2 ? 0.5 : 1.5) : 1.0));
    auto s =
        std::make_shared<sim::EventDriven>(nsds, std::make_shared<TimeDiscretisation>(tk));
    s->insertIntegrator(std::make_shared<integ::NewMarkAlphaOSI>(0.8, false));
    for (auto level : {sim::SICONOS_OSNSP_ED_IMPACT, sim::SICONOS_OSNSP_ED_SMOOTH_ACC,
                       sim::SICONOS_OSNSP_ED_SMOOTH_POS})
      s->insertNonSmoothProblem(std::make_shared<osns::LCP>(), level);
    ds->initRhs(0.0);
    double err = 0.0;
    for (int k = 0; k < n; ++k) {
      s->advanceToEvent();
      s->processEvents();
      const double e = std::abs(ds->q_read()(0) - std::cos(s->startingTime()));
      if (!std::isfinite(e)) return e;
      err = std::max(err, e);
    }
    return err;
  };
  const double constant = error(false, 200), uneven = error(true, 200),
               uneven2 = error(true, 400);
  std::cout << "\n  NewMarkAlphaOSI: error " << constant << " (constant step), " << uneven
            << " (variable step), " << uneven2 << " (variable step, h / 2)";
  CPPUNIT_ASSERT_MESSAGE("NewMarkAlphaOSI: variable step", uneven < 2.0 * constant);
  CPPUNIT_ASSERT_MESSAGE("NewMarkAlphaOSI: convergence", uneven2 < 0.5 * uneven);
}

void TimeSteppingSchemesTest::variableStepBouncingBall() {
  // Ball dropped from q = 1 (restitution 0.9), 4 impacts. The scheme is of order 0 at the
  // impacts: the step is chosen with the violation of the constraints y >= 0 and y p = 0, not
  // with an estimate of the error. The steps whose violation is too large are cut in two, and
  // the simulation is done again. The exact solution is used only to check the result.
  const double g = 9.81, e = 0.9, T = 3.0;
  std::vector<double> impacts{std::sqrt(2.0 / g)};
  for (double v = e * g * impacts[0]; impacts.back() < T; v *= e)
    impacts.push_back(impacts.back() + 2.0 * v / g);
  auto exact = [&](double t) {
    if (t < impacts[0]) return 1.0 - 0.5 * g * t * t;
    double v = e * g * impacts[0];
    std::size_t k = 0;
    for (; impacts[k + 1] <= t; ++k) v *= e;
    const double s = t - impacts[k];
    return v * s - 0.5 * g * s * s;
  };
  struct Result {
    std::vector<double> violation;  // of each step
    double error{0.0};              // on the position
  };
  auto simulate = [&](std::vector<double> tk) {
    const auto n = tk.size() - 1;
    for (int i = 1; i <= 2; ++i) tk.push_back(T + 0.05 * i);  // the events manager looks ahead
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
    const SiconosVector q = SiconosVector::Ones(1), v = SiconosVector::Zero(1);
    const SiconosVector weight = SiconosVector::Constant(1, -g);
    auto ball = std::make_shared<mod::LagrangianLinearTIDS>(
        q, v, SiconosDenseMatrix::Identity(1, 1), siconos::algebra::copy_t);
    ball->setConstantFext(weight, siconos::algebra::copy_t);
    c.nsds->insertDynamicalSystem(ball);
    c.dss.push_back(ball);
    addContact(c, SiconosDenseMatrix::Identity(1, 1), 0.0, ball, nullptr, e);
    setupSimulation(c, Scheme::moreau_jean, std::make_shared<TimeDiscretisation>(tk));
    Result r;
    double y = 1.0;  // gap at the beginning of the step
    while (c.simulation->hasNextEvent()) {
      c.simulation->advanceToEvent();
      const double t = c.simulation->nextTime();
      const double ynew = ball->q_read()(0);
      const bool impact = ball->p_read(1)(0) > 0.0;
      r.violation.push_back(std::max(-ynew, impact ? std::abs(y) : 0.0));
      CPPUNIT_ASSERT_DOUBLES_EQUAL(tk[r.violation.size()], t, 1e-14);
      const double error = std::abs(ynew - exact(t));
      if (t < impacts[0] && !impact)
        CPPUNIT_ASSERT_MESSAGE("bouncing ball: free fall", error < 1e-12);
      r.error = std::max(r.error, error);
      y = ynew;
      c.simulation->processEvents();
    }
    CPPUNIT_ASSERT_EQUAL(n, r.violation.size());
    return r;
  };
  auto constant = [&](std::size_t n) {
    std::vector<double> tk;
    for (std::size_t k = 0; k <= n; ++k)
      tk.push_back(T * static_cast<double>(k) / static_cast<double>(n));
    return tk;
  };
  double previous = 0.0;
  for (double tol : {1e-3, 1e-4, 1e-5}) {
    auto tk = constant(60);
    auto r = simulate(tk);
    int passes = 1;
    for (; *std::max_element(r.violation.begin(), r.violation.end()) > tol; ++passes) {
      CPPUNIT_ASSERT_MESSAGE("bouncing ball: too many refinements", passes < 40);
      std::vector<double> refined{tk[0]};
      for (std::size_t k = 0; k + 1 < tk.size(); ++k) {
        // the impact is in this step or in the previous one
        if (r.violation[k] > tol || (k + 1 < r.violation.size() && r.violation[k + 1] > tol))
          refined.push_back(0.5 * (tk[k] + tk[k + 1]));
        refined.push_back(tk[k + 1]);
      }
      tk = refined;
      r = simulate(tk);
    }
    const auto n = tk.size() - 1;
    const double reference = simulate(constant(n)).error;
    std::cout << "\n  bouncing ball, violation <= " << tol << ": " << n << " steps, " << passes
              << " simulations, error " << r.error << " (constant step: " << reference << ")";
    CPPUNIT_ASSERT_MESSAGE("bouncing ball: error bounded by the violation",
                           r.error < 20.0 * tol);
    CPPUNIT_ASSERT_MESSAGE("bouncing ball: gain of the variable step",
                           r.error < 0.2 * reference);
    if (previous > 0.0)
      CPPUNIT_ASSERT_MESSAGE("bouncing ball: convergence", r.error < 0.2 * previous);
    previous = r.error;
  }
}

/* The cases whose steps can be rejected: name, step, number of steps, constructor. */
struct RejectionCase {
  std::string name;
  double h;
  int nsteps;
  std::function<Case()> build;
};

std::vector<RejectionCase> rejectionCases() {
  auto velocity = [](auto system, double h, bool mixed = false) {
    return [=]() {
      Case c = system();
      setupSimulation(c, Scheme::moreau_jean, h, 0.5, mixed);
      return c;
    };
  };
  auto friction = [](auto system, int dim, bool global, double h) {
    return [=]() {
      Case c = system();
      setupFrictionSimulation(c, dim, global, h);
      return c;
    };
  };
  auto rlcd = []() {
    auto c = circuit();
    c.simulation = std::make_shared<sim::TimeStepping>(
        c.nsds, std::make_shared<TimeDiscretisation>(0.0, 1e-5),
        std::make_shared<integ::EulerMoreauOSI>(0.5), std::make_shared<osns::LCP>());
    return c;
  };
  return {
      {"beads", 2e-3, 300, velocity([] { return beads(); }, 2e-3)},
      {"springChain, dense", 2e-3, 400,
       velocity([] { return springChain(false, true); }, 2e-3)},
      {"springChain, sparse, clamped", 2e-3, 400,
       velocity([] { return springChain(true); }, 2e-3)},
      {"diagonalSystems", 2e-3, 400, velocity([] { return diagonalSystems(true); }, 2e-3)},
      {"compliantContact", 2e-3, 400, velocity([] { return compliantContact(true); }, 2e-3)},
      {"disk2D", 5e-3, 200, friction([] { return disk2D(); }, 2, false, 5e-3)},
      {"sphere3D", 5e-3, 200, friction([] { return sphere3D(); }, 3, false, 5e-3)},
      {"sphere3D, GOSI", 5e-3, 200, friction([] { return sphere3D(); }, 3, true, 5e-3)},
      {"frictionOscillator, sparse", 5e-3, 200,
       friction([] { return frictionOscillator(true); }, 3, false, 5e-3)},
      {"frictionOscillator, sparse, GOSI", 5e-3, 200,
       friction([] { return frictionOscillator(true); }, 3, true, 5e-3)},
      {"rockingBlock", 5e-3, 200, velocity([] { return rockingBlock(); }, 5e-3)},
      {"doublePendulum", 2e-3, 400, velocity([] { return doublePendulum(); }, 2e-3)},
      {"bilateralPendulum", 2e-3, 400,
       velocity([] { return bilateralPendulum(); }, 2e-3, true)},
      {"cube", 4e-3, 200, velocity([] { return cube(false); }, 4e-3)},
      {"cube with friction", 4e-3, 125, friction([] { return cube(true); }, 3, false, 4e-3)},
      {"stack", 4e-3, 100, velocity([] { return stack(false); }, 4e-3)},
      {"circuitRLCD", 1e-5, 500, rlcd},
  };
}

void TimeSteppingSchemesTest::noOneStepProblem() {
  // Without one-step problem: a model without contact is simulated, one with a contact is
  // refused (the ball would go through the ground).
  const double h = 1e-2, g = 10.0;
  for (bool empty_pointer : {true, false})
    for (bool contact : {false, true}) {
      Case c;
      c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
      auto ball = std::make_shared<mod::LagrangianLinearTIDS>(
          SiconosVector::Ones(1), SiconosVector::Zero(1), SiconosDenseMatrix::Identity(1, 1),
          siconos::algebra::copy_t);
      ball->setConstantFext(SiconosVector::Constant(1, -g), siconos::algebra::copy_t);
      c.nsds->insertDynamicalSystem(ball);
      if (contact) addContact(c, SiconosDenseMatrix::Identity(1, 1), 0.0, ball, nullptr, 0.5);
      auto td = std::make_shared<TimeDiscretisation>(0.0, h);
      auto osi = std::make_shared<integ::MoreauJeanOSI>(0.5);
      std::shared_ptr<sim::TimeStepping> s;
      if (empty_pointer)
        s = std::make_shared<sim::TimeStepping>(c.nsds, td, osi, nullptr);
      else {
        s = std::make_shared<sim::TimeStepping>(c.nsds, td);
        s->insertIntegrator(osi);
      }
      CPPUNIT_ASSERT_THROW(s->oneStepNSProblem(0), siconos::exception);
      if (contact) {
        CPPUNIT_ASSERT_THROW(s->computeOneStep(), siconos::exception);
        continue;
      }
      while (s->hasNextEvent()) {
        s->computeOneStep();
        s->nextStep();
      }
      const double t = s->startingTime();
      CPPUNIT_ASSERT_DOUBLES_EQUAL(1.0, t, 1e-10);
      CPPUNIT_ASSERT_DOUBLES_EQUAL(-g * t, ball->velocity_read()(0), 1e-11);
      CPPUNIT_ASSERT_DOUBLES_EQUAL(1.0 - 0.5 * g * t * t, ball->q_read()(0), 1e-11);
    }
}

void TimeSteppingSchemesTest::rejectedStep() {
  // Each step is computed with the length `trial` h, rejected, and computed again with h: same
  // trajectory as without rejection. Bit for bit when the trial has the same length; the
  // order of the active contacts may differ otherwise.
  for (auto& test : rejectionCases()) {
    auto reference = test.build();
    std::vector<double> instants;
    std::vector<decltype(state(reference))> states;
    int contacts = 0;  // steps with a reaction
    for (int k = 0; k + 1 < test.nsteps; ++k) {
      reference.simulation->advanceToEvent();
      states.push_back(state(reference));
      bool reaction = false;
      for (auto& inter : reference.interactions)
        for (unsigned int level = inter->lowerLevelForInput();
             level <= inter->upperLevelForInput(); ++level)
          reaction = reaction || inter->lambda(level)->cwiseAbs().maxCoeff() > 0.0;
      contacts += reaction;
      reference.simulation->processEvents();
      instants.push_back(reference.simulation->startingTime());
    }
    std::cout << "\n  " << test.name << ": " << contacts << " steps with a reaction";
    CPPUNIT_ASSERT_MESSAGE(test.name + ": no reaction", contacts > 0);
    for (double trial : {1.0, 2.0, 0.5}) {
      auto c = test.build();
      auto ts = std::dynamic_pointer_cast<sim::TimeStepping>(c.simulation);
      auto position = [&]() -> const double* {
        if (auto ds = std::dynamic_pointer_cast<mod::SecondOrderDS>(c.dss[0]))
          return ds->q_read().data();
        return std::dynamic_pointer_cast<mod::FirstOrderNonLinearDS>(c.dss[0])
            ->x_read()
            .data();
      };
      const double* address = position();
      double difference = 0.0, scale = 1.0, effect = 0.0;
      for (int k = 0; k + 1 < test.nsteps; ++k) {
        const auto& expected = states[static_cast<std::size_t>(k)];
        const auto before = k > 0 ? state(c) : expected;
        if (trial != 1.0) ts->setNextTimeStep(trial * test.h);
        ts->computeOneStep();
        effect = std::max(effect, (state(c) - before).cwiseAbs().maxCoeff());
        ts->rejectStep(test.h);
        CPPUNIT_ASSERT_THROW(ts->nextStep(), siconos::exception);
        ts->computeOneStep();
        CPPUNIT_ASSERT_DOUBLES_EQUAL(instants[static_cast<std::size_t>(k)], ts->nextTime(),
                                     1e-12);
        difference = std::max(difference, (state(c) - expected).cwiseAbs().maxCoeff());
        scale = std::max(scale, expected.cwiseAbs().maxCoeff());
        ts->nextStep();
      }
      std::cout << "\n  " << test.name << ", trial step " << trial
                << " h: relative difference " << difference / scale;
      CPPUNIT_ASSERT_MESSAGE(test.name + ": nothing computed", effect > 0.0);
      CPPUNIT_ASSERT_MESSAGE(test.name + ": rejected step, address of the state",
                             address == position());
      CPPUNIT_ASSERT_MESSAGE(test.name + ": rejected step",
                             trial == 1.0 ? difference == 0.0 : difference <= 1e-9 * scale);
    }
  }
}

void TimeSteppingSchemesTest::rejectedStepErrors() {
  // no silent wrong result
  auto h = 2e-3;
  for (auto scheme :
       {Scheme::direct_projection, Scheme::combined_projection, Scheme::schatzman_paoli}) {
    auto c = beads();
    setupSimulation(c, scheme, h);
    auto ts = std::dynamic_pointer_cast<sim::TimeStepping>(c.simulation);
    ts->advanceToEvent();
    CPPUNIT_ASSERT_THROW(ts->rejectStep(h / 2), siconos::exception);
  }
  auto c = beads();
  setupSimulation(c, Scheme::moreau_jean, h);
  auto ts = std::dynamic_pointer_cast<sim::TimeStepping>(c.simulation);
  CPPUNIT_ASSERT(!ts->stepSucceeded());
  CPPUNIT_ASSERT_THROW(ts->rejectStep(h), siconos::exception);  // nothing computed
  ts->computeOneStep();
  CPPUNIT_ASSERT(ts->stepSucceeded());
  CPPUNIT_ASSERT_THROW(ts->setNextTimeStep(h), siconos::exception);  // step not accepted
  ts->nextStep();
  CPPUNIT_ASSERT_THROW(ts->rejectStep(h), siconos::exception);  // already accepted
  CPPUNIT_ASSERT_THROW(ts->setNextTimeStep(-h), siconos::exception);
  ts->computeOneStep();
  ts->setNewtonOptions(sim::TimeSteppingType::NONLINEAR_FULL);
  CPPUNIT_ASSERT_THROW(ts->rejectStep(h), siconos::exception);

  // instants fixed in advance
  auto d = beads();
  setupSimulation(d, Scheme::moreau_jean,
                  std::make_shared<TimeDiscretisation>(instants({h}, 5)));
  auto fixed = std::dynamic_pointer_cast<sim::TimeStepping>(d.simulation);
  CPPUNIT_ASSERT_THROW(fixed->setNextTimeStep(h), siconos::exception);
}

/* Same model and integrator as c, with an adaptive simulation. */
std::shared_ptr<sim::AdaptiveTimeStepping> makeAdaptive(
    Case& c, double h0, const sim::AdaptiveStepOptions& options,
    std::shared_ptr<osns::OneStepNSProblem> pb = std::make_shared<osns::LCP>()) {
  auto s = std::make_shared<sim::AdaptiveTimeStepping>(
      c.nsds, h0, options, std::make_shared<integ::MoreauJeanOSI>(0.5), pb);
  s->setNewtonTolerance(1e-12);
  s->setNewtonMaxIteration(50);
  c.simulation = s;
  return s;
}

sim::AdaptiveStepOptions stepOptions(double h_min, double h_max, double tol) {
  sim::AdaptiveStepOptions options;
  options.h_min = h_min;
  options.h_max = h_max;
  options.violation_tolerance = tol;
  return options;
}

constexpr double no_tolerance = std::numeric_limits<double>::infinity();

void TimeSteppingSchemesTest::adaptiveStepConstant() {
  // h_min = h_max: the trajectory of TimeStepping, bit for bit, instants included
  const double h = 2e-3;
  for (auto system : {std::function<Case()>([] { return beads(); }),
                      std::function<Case()>([] { return doublePendulum(); })}) {
    auto reference = system(), c = system();
    setupSimulation(reference, Scheme::moreau_jean, h);
    auto s = makeAdaptive(c, h, stepOptions(h, h, no_tolerance));
    unsigned int n = 0;
    while (reference.simulation->hasNextEvent()) {
      CPPUNIT_ASSERT(s->hasNextEvent());
      reference.simulation->advanceToEvent();
      s->computeOneStep();
      const auto expected = record(reference), row = record(c);
      for (std::size_t i = 0; i < row.size(); ++i) CPPUNIT_ASSERT_EQUAL(expected[i], row[i]);
      reference.simulation->processEvents();
      s->nextStep();
      ++n;
    }
    CPPUNIT_ASSERT(!s->hasNextEvent());
    CPPUNIT_ASSERT_EQUAL(n, s->statistics().accepted);
    CPPUNIT_ASSERT_EQUAL(0u, s->statistics().rejected());
  }
}

void TimeSteppingSchemesTest::adaptiveStepBouncingBall() {
  // The ball of variableStepBouncingBall, in one simulation: the steps are rejected on the
  // violation of the constraints. Then restitution 1/2: infinite number of impacts before
  // t = 3, and contact afterwards (Acary, APNUM 2012, example 1).
  auto simulate = [](double weight, double e, double T, double tol, double h_max,
                     const std::function<double(double)>& exact) {
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
    const SiconosVector q = SiconosVector::Ones(1), v = SiconosVector::Zero(1);
    auto ball = std::make_shared<mod::LagrangianLinearTIDS>(
        q, v, SiconosDenseMatrix::Identity(1, 1), siconos::algebra::copy_t);
    ball->setConstantFext(SiconosVector::Constant(1, -weight), siconos::algebra::copy_t);
    c.nsds->insertDynamicalSystem(ball);
    c.dss.push_back(ball);
    addContact(c, SiconosDenseMatrix::Identity(1, 1), 0.0, ball, nullptr, e);
    auto s = makeAdaptive(c, h_max, stepOptions(1e-9, h_max, tol));
    double error = 0.0;
    while (s->hasNextEvent()) {
      s->computeOneStep();
      error = std::max(error, std::abs(ball->q_read()(0) - exact(s->nextTime())));
      s->nextStep();
    }
    const auto& stat = s->statistics();
    std::cout << "\n  bouncing ball, e = " << e << ", violation <= " << tol << ": "
              << stat.accepted << " steps, " << stat.rejected() << " rejected, error " << error
              << ", smallest step " << stat.smallest_step;
    CPPUNIT_ASSERT_DOUBLES_EQUAL(T, s->startingTime(), 1e-14);
    CPPUNIT_ASSERT(stat.largest_violation <= tol);
    CPPUNIT_ASSERT_EQUAL(0u, stat.forced);
    return error;
  };
  // free flights between the impacts, exact until the instant `end` of the accumulation
  auto trajectory = [](double weight, double e, double end) {
    return [=](double t) {
      double start = std::sqrt(2.0 / weight), v = e * weight * start;
      if (t < start) return 1.0 - 0.5 * weight * t * t;
      if (t >= end) return 0.0;
      while (t >= start + 2.0 * v / weight && v > 1e-14) {
        start += 2.0 * v / weight;
        v *= e;
      }
      return v * (t - start) - 0.5 * weight * (t - start) * (t - start);
    };
  };
  double previous[3] = {0.0, 0.0, 0.0};
  for (double tol : {1e-3, 1e-4, 1e-5}) {
    const double errors[3] = {
        simulate(9.81, 0.9, 3.0, tol, 0.05, trajectory(9.81, 0.9, 100.0)),
        simulate(2.0, 0.5, 5.0, tol, 0.05, trajectory(2.0, 0.5, 3.0)),
        simulate(9.81, 1.0, 3.0, tol, 0.05, trajectory(9.81, 1.0, 100.0))};
    for (int i = 0; i < 3; ++i) {
      CPPUNIT_ASSERT_MESSAGE("adaptive bouncing ball: error bounded by the violation",
                             errors[i] < 20.0 * tol);
      if (previous[i] > 0.0)
        CPPUNIT_ASSERT_MESSAGE("adaptive bouncing ball: convergence",
                               errors[i] < 0.3 * previous[i]);
      previous[i] = errors[i];
    }
  }
}

void TimeSteppingSchemesTest::adaptiveStepFailures() {
  // violation of one step
  using sim::step_control::violation;
  CPPUNIT_ASSERT_EQUAL(0.0, violation(1.0, 0.5, 0.5, false, false));
  CPPUNIT_ASSERT_EQUAL(0.5, violation(1.0, -0.5, 1.5, false, false));
  CPPUNIT_ASSERT_EQUAL(1.0, violation(1.0, 0.5, 0.1, false, true));    // impact, open gap
  CPPUNIT_ASSERT_EQUAL(2.0, violation(0.0, 0.0, 2.0, false, true));    // impact in a long step
  CPPUNIT_ASSERT_EQUAL(0.0, violation(1.0, 1.0, 2.0, true, true));     // lasting contact
  CPPUNIT_ASSERT_EQUAL(0.0, violation(-1.0, -1.0, 0.0, false, true));  // old penetration
  CPPUNIT_ASSERT(std::isnan(violation(1.0, std::nan(""), 0.0, false, false)));

  // The Newton loop, limited to 3 iterations, does not converge with h = 0.05
  const double h = 0.05;
  auto constant = doublePendulum();
  setupSimulation(constant, Scheme::moreau_jean, h);
  auto ts = std::dynamic_pointer_cast<sim::TimeStepping>(constant.simulation);
  ts->setNewtonMaxIteration(3);
  ts->setNewtonTolerance(1e-8);
  ts->setNewtonWarningOnNonConvergence(false);
  int failures = 0;
  while (ts->hasNextEvent()) {
    ts->computeOneStep();
    if (!ts->stepSucceeded()) ++failures;
    ts->nextStep();
  }
  CPPUNIT_ASSERT_MESSAGE("Newton loop: no failure with the constant step", failures > 0);

  auto adaptive = [&](double h_min, bool stop) {
    auto c = doublePendulum();
    auto options = stepOptions(h_min, h, no_tolerance);
    options.stop_at_h_min = stop;
    auto s = makeAdaptive(c, h, options);
    s->setNewtonMaxIteration(3);
    s->setNewtonTolerance(1e-8);
    s->setNewtonWarningOnNonConvergence(false);
    while (s->hasNextEvent()) {
      s->computeOneStep();
      CPPUNIT_ASSERT(!stop || s->stepSucceeded());
      s->nextStep();
    }
    return s->statistics();
  };
  auto stat = adaptive(1e-5, true);
  std::cout << "\n  double pendulum, 3 Newton iterations: " << failures
            << " failures with the constant step; adaptive: " << stat.accepted << " steps, "
            << stat.rejected_solver << " rejected, smallest step " << stat.smallest_step;
  CPPUNIT_ASSERT(stat.rejected_solver > 0);
  CPPUNIT_ASSERT_EQUAL(0u, stat.forced);
  CPPUNIT_ASSERT_THROW(adaptive(h, true), siconos::exception);
  CPPUNIT_ASSERT(adaptive(h, false).forced > 0);

  // criterion of the user, and parameters
  auto c = beads();
  auto s = makeAdaptive(c, 4e-3, stepOptions(1e-5, 4e-3, 1e-3));
  s->setStepCriterion([](const sim::TimeStepping& sim) { return sim.timeStep() / 1.5e-3; });
  s->computeOneStep();
  CPPUNIT_ASSERT_DOUBLES_EQUAL(1e-3, s->timeStep(), 1e-15);
  CPPUNIT_ASSERT_EQUAL(2u, s->statistics().rejected_user);
  CPPUNIT_ASSERT_THROW(makeAdaptive(c, 1e-3, sim::AdaptiveStepOptions{}), siconos::exception);
  CPPUNIT_ASSERT_THROW(makeAdaptive(c, 1.0, stepOptions(1e-5, 1e-2, 1e-3)),
                       siconos::exception);
}

void TimeSteppingSchemesTest::adaptiveStepHalvingRejection() {
  // Halving with rejections after the two steps h/2 (every third attempt, criterion of the
  // user): the accepted steps h/2, computed one after the other by TimeStepping, give the same
  // trajectory. The order of the active contacts may differ, hence the tolerance.
  for (auto& test : rejectionCases()) {
    auto reference = test.build(), c = test.build();
    auto old = std::dynamic_pointer_cast<sim::TimeStepping>(c.simulation);
    auto options = stepOptions(test.h / 64, 2 * test.h, no_tolerance);
    options.halving = true;
    options.position_tolerance = options.rotation_tolerance = 1e10;
    auto s = std::make_shared<sim::AdaptiveTimeStepping>(
        c.nsds, test.h, options, *old->oneStepIntegrators()->begin(),
        old->oneStepNSProblem(sim::SICONOS_OSNSP_TS_VELOCITY));
    s->setNewtonTolerance(1e-12);
    s->setNewtonMaxIteration(50);
    c.simulation = s;
    int attempts = 0;
    s->setStepCriterion(
        [&attempts](const sim::TimeStepping&) { return ++attempts % 3 ? 0. : 2.; });
    auto ts = std::dynamic_pointer_cast<sim::TimeStepping>(reference.simulation);
    double difference = 0.0, scale = 1.0;
    for (int k = 0; k < test.nsteps / 4; ++k) {
      const double start = s->startingTime();
      s->computeOneStep();
      const double h = s->acceptedTimeStep();
      CPPUNIT_ASSERT_DOUBLES_EQUAL(start + h, s->nextTime(), 1e-13);
      CPPUNIT_ASSERT_DOUBLES_EQUAL(0.5 * h, s->timeStep(), 1e-13);
      for (int half = 0; half < 2; ++half) {
        ts->setNextTimeStep(0.5 * h);
        ts->computeOneStep();
        if (half == 0) ts->nextStep();
      }
      const auto expected = state(reference);
      difference = std::max(difference, (state(c) - expected).cwiseAbs().maxCoeff());
      scale = std::max(scale, expected.cwiseAbs().maxCoeff());
      ts->nextStep();
      s->nextStep();
    }
    std::cout << "\n  halving, " << test.name << ": " << s->statistics().rejected_user
              << " rejected, relative difference " << difference / scale;
    CPPUNIT_ASSERT(s->statistics().rejected_user > 10);
    CPPUNIT_ASSERT_EQUAL(0u, s->statistics().rejected_error);
    CPPUNIT_ASSERT_MESSAGE(test.name + ": halving with rejections",
                           difference <= 1e-9 * scale);
  }
}

void TimeSteppingSchemesTest::adaptiveStepHalving() {
  // formulas
  using namespace sim::step_control;
  const SiconosVector a = SiconosVector::LinSpaced(3, 0.0, 2.0);
  SiconosVector b = a;
  b(2) += 0.5;
  CPPUNIT_ASSERT_DOUBLES_EQUAL(5.0, scaledDifference(a, b, 0.1, 0.0), 1e-14);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0.5 / (0.1 + 0.25), scaledDifference(a, b, 0.1, 0.1), 1e-14);
  b(0) = std::nan("");
  CPPUNIT_ASSERT(std::isnan(scaledDifference(a, b, 0.1, 0.0)));
  const Eigen::Vector4d r0(1.0, 0.0, 0.0, 0.0);
  for (double angle : {1e-9, 0.3, 3.0}) {
    const Eigen::Vector4d r(std::cos(angle / 2), 0.0, std::sin(angle / 2), 0.0);
    CPPUNIT_ASSERT_DOUBLES_EQUAL(angle, rotationAngle(r0, r), 1e-15 + 1e-14 * angle);
    CPPUNIT_ASSERT_DOUBLES_EQUAL(angle, rotationAngle(r0, -r), 1e-15 + 1e-14 * angle);
  }
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0.5, stepFactor(8.0, 2, 1.0, 0.1, 5.0), 1e-14);
  CPPUNIT_ASSERT_EQUAL(5.0, stepFactor(0.0, 2, 0.9, 0.1, 5.0));
  CPPUNIT_ASSERT_EQUAL(0.1, stepFactor(std::nan(""), 2, 0.9, 0.1, 5.0));

  // Oscillator with a stop at its equilibrium, period 1, e = 1/2 (Acary, APNUM 2012,
  // example 2). The violation alone does not control the error between the impacts.
  const double omega = 2.0 * std::numbers::pi, e = 0.5, T = 5.0;
  auto oscillator = [&](double tol, bool halving) {
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
    const SiconosVector q = SiconosVector::Ones(1), v = SiconosVector::Zero(1);
    auto ds = std::make_shared<mod::LagrangianLinearTIDS>(
        q, v, SiconosDenseMatrix::Identity(1, 1), siconos::algebra::copy_t);
    ds->setStiffnessMatrix(SiconosDenseMatrix::Constant(1, 1, omega * omega),
                           siconos::algebra::copy_t);
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
    addContact(c, SiconosDenseMatrix::Identity(1, 1), 0.0, ds, nullptr, e);
    auto options = stepOptions(1e-9, 0.05, tol);
    options.halving = halving;
    options.position_tolerance = tol;
    auto s = makeAdaptive(c, 0.01, options);
    double error = 0.0;
    while (s->hasNextEvent()) {
      s->computeOneStep();
      const double phase = omega * s->nextTime();
      const double impacts = std::floor(phase / std::numbers::pi + 0.5);
      error = std::max(
          error, std::abs(ds->q_read()(0) - std::pow(e, impacts) * std::abs(std::cos(phase))));
      s->nextStep();
    }
    const auto& stat = s->statistics();
    std::cout << "\n  oscillator with a stop, tolerance " << tol
              << (halving ? ", halving: " : ", violation only: ") << stat.computed
              << " computed steps, " << stat.accepted << " accepted, "
              << stat.rejected_violation << " + " << stat.rejected_error << " rejected, error "
              << error;
    CPPUNIT_ASSERT_DOUBLES_EQUAL(T, s->startingTime(), 1e-13);
    CPPUNIT_ASSERT_EQUAL(0u, stat.forced);
    if (!halving) CPPUNIT_ASSERT_EQUAL(stat.accepted + stat.rejected(), stat.computed);
    return error;
  };
  double previous = 1.0;
  for (double tol : {1e-3, 1e-4, 1e-5}) {
    const double error = oscillator(tol, true), without = oscillator(tol, false);
    CPPUNIT_ASSERT_MESSAGE("halving: better than the violation alone", error < 0.5 * without);
    CPPUNIT_ASSERT_MESSAGE("halving: convergence", error < 0.5 * previous);
    previous = error;
  }

  // Free rotation of a solid with three different moments of inertia: the estimate is on the
  // angle
  auto solid = [&](double tol, double h_max) {
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
    siconos::algebra::SiconosVector7 q = siconos::algebra::SiconosVector7::Zero();
    q(3) = 1.0;
    siconos::algebra::SiconosVector6 v = siconos::algebra::SiconosVector6::Zero();
    v.tail<3>() << 0.1, 5.0, 0.1;  // unstable axis
    SiconosDenseMatrix I = SiconosDenseMatrix::Zero(3, 3);
    I.diagonal() << 1.0, 2.0, 3.0;
    auto ds = std::make_shared<mod::NewtonEulerDS>(q, v, 1.0, I, siconos::algebra::copy_t);
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
    auto options = stepOptions(1e-7, h_max, no_tolerance);
    options.halving = true;
    options.position_tolerance = 1.0;
    options.rotation_tolerance = tol;
    auto s = makeAdaptive(c, std::min(h_max, 1e-2), options);
    while (s->hasNextEvent()) {
      s->computeOneStep();
      s->nextStep();
    }
    return std::make_pair(Eigen::Vector4d(ds->q_read().tail(4)), s->statistics());
  };
  const auto exact = solid(1e10, 1e-3).first;  // order 2: error < 1e-7
  double errors[2];
  int i = 0;
  for (double tol : {1e-4, 1e-6}) {
    const auto [rotation, stat] = solid(tol, 0.1);
    errors[i] = rotationAngle(rotation, exact);
    std::cout << "\n  free rotation, tolerance " << tol << " rad: " << stat.accepted
              << " steps, " << stat.rejected_error << " rejected, steps " << stat.smallest_step
              << " to " << stat.largest_step << ", error " << errors[i++];
  }
  CPPUNIT_ASSERT_MESSAGE("halving, rotation: convergence", errors[1] < 0.2 * errors[0]);
  CPPUNIT_ASSERT_THROW(solid(std::nan(""), 0.1), siconos::exception);

  // position_tolerance is required
  auto c = beads();
  auto options = stepOptions(1e-5, 1e-2, 1e-3);
  options.halving = true;
  CPPUNIT_ASSERT_THROW(makeAdaptive(c, 1e-3, options), siconos::exception);
}

/* Same model as c, with the hybrid scheme and a constant step. */
std::shared_ptr<sim::HybridTimeStepping> makeHybrid(
    Case& c, const sim::runge_kutta::ButcherTable& table, double h,
    std::shared_ptr<integ::OneStepIntegrator> osi =
        std::make_shared<integ::MoreauJeanOSI>(0.5),
    std::shared_ptr<osns::OneStepNSProblem> pb = nullptr) {
  auto s = std::make_shared<sim::HybridTimeStepping>(
      c.nsds, std::make_shared<TimeDiscretisation>(0.0, h), table, osi, pb);
  c.simulation = s;
  return s;
}

void TimeSteppingSchemesTest::hybridSmoothOrder() {
  // Smooth motion: the order of the Runge-Kutta method must be found, for the positions and
  // for the velocities
  using Exact = std::function<SiconosVector(double)>;  // positions, then velocities
  struct Model {
    std::string name;
    std::function<Case()> build;
    Exact exact;  // empty: computed with a small step
    double h;     // largest step: small enough to observe the order...
    double h5;    // ... and large enough to stay above round-off with order 5
  };
  // q'' + 4 q = cos(t), q(0) = 1, v(0) = 0
  auto forced = [](bool diagonal) {
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 2.0);
    const SiconosVector q = SiconosVector::Ones(1), v = SiconosVector::Zero(1);
    std::shared_ptr<mod::LagrangianDS> ds;
    if (diagonal) {
      auto linear = std::make_shared<mod::LagrangianLinearDiagonalDS>(
          q, v, SiconosVector::Constant(1, 12.0), siconos::algebra::copy_t);
      linear->setMassMatrix(SiconosVector::Constant(1, 3.0), siconos::algebra::copy_t);
      ds = linear;
    } else {
      auto linear = std::make_shared<mod::LagrangianLinearTIDS>(
          q, v, SiconosDenseMatrix::Constant(1, 1, 3.0), siconos::algebra::copy_t);
      linear->setStiffnessMatrix(SiconosDenseMatrix::Constant(1, 1, 12.0),
                                 siconos::algebra::copy_t);
      ds = linear;
    }
    ds->setComputeFextFunction([](double t, Eigen::Ref<siconos::algebra::MapVectorType> f) {
      f(0) = 3.0 * std::cos(t);
    });
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
    return c;
  };
  const Exact forced_exact = [](double t) {
    SiconosVector x(2);
    x << (2.0 * std::cos(2.0 * t) + std::cos(t)) / 3.0,
        -(4.0 * std::sin(2.0 * t) + std::sin(t)) / 3.0;
    return x;
  };
  // two masses, forces which depend on the position of the other one: each stage needs the
  // state of both. Modes q0 + q1 (pulsation 1) and q0 - q1 (pulsation 3).
  auto coupled = [] {
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 2.0);
    std::weak_ptr<mod::LagrangianDS> others[2];
    std::shared_ptr<mod::LagrangianDS> masses[2];
    for (int i = 0; i < 2; ++i) {
      const SiconosVector q = SiconosVector::Constant(1, i == 0 ? 1.0 : 0.0),
                          v = SiconosVector::Zero(1);
      masses[i] = std::make_shared<mod::LagrangianDS>(q, v, siconos::algebra::copy_t);
      others[1 - i] = masses[i];
      c.nsds->insertDynamicalSystem(masses[i]);
      c.dss.push_back(masses[i]);
    }
    for (int i = 0; i < 2; ++i)
      masses[i]->setComputeFintFunction(
          [other = others[i]](const Eigen::Ref<const SiconosVector>&,
                              const Eigen::Ref<const SiconosVector>& q, double,
                              Eigen::Ref<siconos::algebra::MapVectorType> f) {
            f(0) = 5.0 * q(0) - 4.0 * other.lock()->q_read()(0);
          });
    return c;
  };
  const Exact coupled_exact = [](double t) {
    SiconosVector x(4);
    x << 0.5 * (std::cos(t) + std::cos(3.0 * t)), 0.5 * (std::cos(t) - std::cos(3.0 * t)),
        -0.5 * (std::sin(t) + 3.0 * std::sin(3.0 * t)),
        -0.5 * (std::sin(t) - 3.0 * std::sin(3.0 * t));
    return x;
  };
  // rotation around an unstable axis (quaternion), and a mass attracted by the solid: q and v
  // of the second system do not start at the same place
  auto solid_and_mass = [] {
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, 1.0);
    siconos::algebra::SiconosVector7 q = siconos::algebra::SiconosVector7::Zero();
    q(3) = 1.0;
    siconos::algebra::SiconosVector6 v;
    v << 1.0, 0.0, 0.0, 0.1, 5.0, 0.1;
    SiconosDenseMatrix I = SiconosDenseMatrix::Zero(3, 3);
    I.diagonal() << 1.0, 2.0, 3.0;
    auto solid = std::make_shared<mod::NewtonEulerDS>(q, v, 2.0, I, siconos::algebra::copy_t);
    solid->setConstantFext(siconos::algebra::SiconosVector3(0.0, 0.0, -2.0),
                           siconos::algebra::copy_t);
    auto mass = std::make_shared<mod::LagrangianDS>(
        SiconosVector::Ones(1), SiconosVector::Zero(1), siconos::algebra::copy_t);
    mass->setComputeFintFunction([other = std::weak_ptr<mod::NewtonEulerDS>(solid)](
                                     const Eigen::Ref<const SiconosVector>&,
                                     const Eigen::Ref<const SiconosVector>& x, double,
                                     Eigen::Ref<siconos::algebra::MapVectorType> f) {
      f(0) = 4.0 * (x(0) - other.lock()->q_read()(0) - other.lock()->q_read()(5));
    });
    for (std::shared_ptr<mod::DynamicalSystem> ds :
         {std::static_pointer_cast<mod::DynamicalSystem>(solid),
          std::static_pointer_cast<mod::DynamicalSystem>(mass)}) {
      c.nsds->insertDynamicalSystem(ds);
      c.dss.push_back(ds);
    }
    return c;
  };
  auto final_state = [](const Case& c) {
    SiconosVector q(0), v(0);
    for (auto& ds : c.dss) {
      auto second = std::dynamic_pointer_cast<mod::SecondOrderDS>(ds);
      const auto nq = second->q_read().size(), nv = second->dimension();
      q.conservativeResize(q.size() + nq);
      v.conservativeResize(v.size() + nv);
      q.tail(nq) = second->q_read();
      v.tail(nv) = second->velocity_read();
    }
    SiconosVector x(q.size() + v.size());
    x << q, v;
    return x;
  };
  auto run = [&](Case c, const sim::runge_kutta::ButcherTable& table, double h) {
    auto s = makeHybrid(c, table, h);
    unsigned int n = 0;
    while (s->hasNextEvent()) {
      s->computeOneStep();
      CPPUNIT_ASSERT(s->stepSucceeded());
      s->nextStep();
      ++n;
    }
    CPPUNIT_ASSERT_DOUBLES_EQUAL(c.nsds->finalT(), s->startingTime(), 1e-12);
    CPPUNIT_ASSERT_EQUAL(n, s->statistics().runge_kutta_steps);
    CPPUNIT_ASSERT_EQUAL(n * static_cast<unsigned int>(table.b.size()),
                         s->statistics().evaluations);
    return final_state(c);
  };
  using namespace sim::runge_kutta;
  for (const auto& model :
       {Model{"forced oscillator", [&] { return forced(false); }, forced_exact, 0.05, 0.05},
        Model{"forced oscillator, diagonal", [&] { return forced(true); }, forced_exact, 0.05,
              0.05},
        Model{"coupled masses", coupled, coupled_exact, 0.05, 0.05},
        Model{"solid and mass", solid_and_mass, {}, 0.02, 0.05},
        Model{
            "double pendulum, M(q)", [] { return doublePendulum(false); }, {}, 0.01, 0.04}}) {
    const SiconosVector exact = model.exact
                                    ? model.exact(model.build().nsds->finalT())
                                    : run(model.build(), dormandPrince54(), model.h / 8.0);
    // the embedded methods are checked as the others
    auto embedded = [](ButcherTable table) {
      std::swap(table.b, table.b_embedded);
      std::swap(table.order, table.embedded_order);
      return table;
    };
    for (const auto& table :
         {explicitMidpoint(), classicalRK4(), fehlberg45(), embedded(fehlberg45()),
          dormandPrince54(), embedded(dormandPrince54())}) {
      const double h0 = table.order == 5 ? model.h5 : model.h;
      double errors[3];
      for (int i = 0; i < 3; ++i)
        errors[i] =
            (run(model.build(), table, h0 / (1 << i)) - exact).lpNorm<Eigen::Infinity>();
      const double order = std::log2(errors[1] / errors[2]);
      std::cout << "\n  hybrid, " << model.name << ", Runge-Kutta " << table.order << " ("
                << table.b.size() << " stages): errors " << errors[0] << ", " << errors[1]
                << ", " << errors[2] << ", order " << order;
      CPPUNIT_ASSERT_DOUBLES_EQUAL_MESSAGE(model.name + ": order", table.order, order, 0.3);
    }
  }

  // A rejected step does not change the trajectory. Same result with a longer trial step.
  auto reference = doublePendulum(false), c = doublePendulum(false);
  const double h = 1e-2;
  auto expected = makeHybrid(reference, classicalRK4(), h);
  auto s = makeHybrid(c, classicalRK4(), h);
  for (int k = 0; k < 50; ++k) {
    expected->computeOneStep();
    s->setNextTimeStep(1.5 * h);
    s->computeOneStep();
    CPPUNIT_ASSERT((final_state(c) - final_state(reference)).cwiseAbs().maxCoeff() > 0.0);
    s->rejectStep(h);
    s->computeOneStep();
    CPPUNIT_ASSERT((final_state(c) - final_state(reference)).cwiseAbs().maxCoeff() < 1e-12);
    expected->nextStep();
    s->nextStep();
  }
}

void TimeSteppingSchemesTest::hybridAdaptiveStep() {
  // Orbit of eccentricity 0.9 (Kepler): fast near the center, slow far from it. After one
  // period, the initial state is found again.
  using namespace sim::runge_kutta;
  const double eccentricity = 0.9, period = 2.0 * std::numbers::pi;
  SiconosVector q0(2), v0(2);
  q0 << 1.0 - eccentricity, 0.0;
  v0 << 0.0, std::sqrt((1.0 + eccentricity) / (1.0 - eccentricity));
  auto orbit = [&] {
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, period);
    auto ds = std::make_shared<mod::LagrangianDS>(q0, v0, siconos::algebra::copy_t);
    ds->setComputeFintFunction(
        [](const Eigen::Ref<const SiconosVector>&, const Eigen::Ref<const SiconosVector>& q,
           double,
           Eigen::Ref<siconos::algebra::MapVectorType> f) { f = q / std::pow(q.norm(), 3); });
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
    return c;
  };
  auto adaptive = [&](Case& c, const ButcherTable& table, sim::RungeKuttaStepOptions options,
                      double h0 = 1e-2) {
    auto s = std::make_shared<sim::HybridTimeStepping>(
        c.nsds, h0, options, table, std::make_shared<integ::MoreauJeanOSI>(0.5));
    c.simulation = s;
    return s;
  };
  auto options = [](double tol) {
    sim::RungeKuttaStepOptions o;
    o.h_min = 1e-10;
    o.h_max = 1.0;
    o.position_tolerance = o.velocity_tolerance = tol;
    return o;
  };
  auto finish = [&](const Case& c, sim::HybridTimeStepping& s) {
    unsigned int accepted = 0;
    double time = 0.0;
    while (s.hasNextEvent()) {
      s.computeOneStep();
      time += s.timeStep();
      s.nextStep();
      ++accepted;
    }
    CPPUNIT_ASSERT_DOUBLES_EQUAL(period, s.startingTime(), 1e-12);
    CPPUNIT_ASSERT_DOUBLES_EQUAL(period, time, 1e-11);
    const auto& stat = s.statistics();
    CPPUNIT_ASSERT_EQUAL(accepted + stat.rejected, stat.runge_kutta_steps);
    // the first stage is not computed again after a rejection
    CPPUNIT_ASSERT_EQUAL(
        stat.runge_kutta_steps * static_cast<unsigned int>(s.table().b.size()) - stat.rejected,
        stat.evaluations);
    return (std::dynamic_pointer_cast<mod::SecondOrderDS>(c.dss[0])->q_read() - q0).norm();
  };
  for (const auto& table : {fehlberg45(), dormandPrince54()}) {
    double previous = 1.0;
    for (double tol : {1e-5, 1e-7, 1e-9}) {
      auto c = orbit(), d = orbit();
      auto s = adaptive(c, table, options(tol));
      const double error = finish(c, *s);
      const auto stat = s->statistics();
      // constant step, same number of evaluations
      const auto n = stat.evaluations / static_cast<unsigned int>(table.b.size());
      const double constant = finish(d, *makeHybrid(d, table, period / n));
      std::cout << "\n  orbit, order " << table.order << "(" << table.embedded_order
                << "), tolerance " << tol << ": " << stat.runge_kutta_steps << " steps, "
                << stat.rejected << " rejected, " << stat.evaluations << " evaluations, steps "
                << stat.smallest_step << " to " << stat.largest_step << ", error " << error
                << ", with a constant step " << constant;
      CPPUNIT_ASSERT(stat.rejected > 0 && stat.forced == 0);
      CPPUNIT_ASSERT(stat.largest_step > 20.0 * stat.smallest_step);
      CPPUNIT_ASSERT_MESSAGE("adaptive Runge-Kutta: convergence", error < 0.1 * previous);
      CPPUNIT_ASSERT_MESSAGE("adaptive Runge-Kutta: better than constant",
                             error < 0.1 * constant);
      previous = error;
    }
  }

  // very large tolerance and h_min = h_max: the constant step, bit for bit
  auto fixed = options(1e10);
  const double h = period / 200;
  fixed.h_min = fixed.h_max = h;
  auto c = orbit(), d = orbit();
  auto s = adaptive(c, dormandPrince54(), fixed, h);
  auto reference = makeHybrid(d, dormandPrince54(), h);
  for (int k = 0; k < 100; ++k) {
    s->computeOneStep();
    reference->computeOneStep();
    CPPUNIT_ASSERT(state(c) == state(d));
    s->nextStep();
    reference->nextStep();
  }

  // the length given by the user after a rejection is kept
  auto e = orbit();
  auto t = adaptive(e, dormandPrince54(), options(1e-3));
  t->computeOneStep();
  t->rejectStep(1e-3);
  t->computeOneStep();
  CPPUNIT_ASSERT_DOUBLES_EQUAL(1e-3, t->timeStep(), 1e-15);

  // h_min rejected: exception, or accepted and counted
  auto strict = options(1e-12);
  strict.h_min = 1e-2;
  auto f = orbit(), g = orbit();
  CPPUNIT_ASSERT_THROW(adaptive(f, dormandPrince54(), strict)->computeOneStep(),
                       siconos::exception);
  strict.stop_at_h_min = false;
  auto forced = adaptive(g, dormandPrince54(), strict);
  forced->computeOneStep();
  CPPUNIT_ASSERT_EQUAL(1u, forced->statistics().forced);

  // parameters
  auto r = orbit();
  CPPUNIT_ASSERT_THROW(adaptive(r, classicalRK4(), options(1e-6)), siconos::exception);
  CPPUNIT_ASSERT_THROW(adaptive(r, dormandPrince54(), {}), siconos::exception);
  CPPUNIT_ASSERT_THROW(adaptive(r, dormandPrince54(), options(-1.0)), siconos::exception);
}

void TimeSteppingSchemesTest::hybridFormulas() {
  using namespace sim::hybrid;
  sim::CriticalIntervalOptions options;
  options.characteristic_time = 2.0;
  CPPUNIT_ASSERT_DOUBLES_EQUAL(2.0 * std::pow(0.05, 5), criticalLength(0.1, 4, options, 1e-13),
                               1e-20);
  CPPUNIT_ASSERT_EQUAL(1e-3, criticalLength(0.1, 4, options, 1e-3));  // smallest length
  CPPUNIT_ASSERT_EQUAL(3.0, criticalLength(3.0, 4, options, 1e-13));  // at most h
  options.local_order = false;
  CPPUNIT_ASSERT_DOUBLES_EQUAL(2.0 * std::pow(0.05, 4), criticalLength(0.1, 4, options, 1e-13),
                               1e-19);

  // zeros: regular, triple, jump, close to an end
  struct Function {
    std::function<double(double)> f;
    double zero;
  };
  for (const auto& test :
       {Function{[](double x) { return std::cos(x) - x; }, 0.7390851332151607},
        Function{[](double x) { return -std::pow(x - 1.0, 3); }, 1.0},
        Function{[](double x) { return x < 0.3 ? 1.0 : -1e-3; }, 0.3},
        Function{[](double x) { return 1e-6 - x; }, 1e-6}})
    for (double width : {1e-3, 1e-8, 1e-13}) {
      int evaluations = 0;
      auto f = [&](double x) {
        ++evaluations;
        return test.f(x);
      };
      const auto x = reduceBracket(f, {0.0, 2.0, test.f(0.0), test.f(2.0)}, width);
      const int bisection = static_cast<int>(std::ceil(std::log2(2.0 / width)));
      std::cout << "\n  zero " << test.zero << ", width " << width << ": " << evaluations
                << " evaluations, " << bisection << " with a bisection";
      CPPUNIT_ASSERT(x.upper - x.lower <= width * (1.0 + 1e-12));
      CPPUNIT_ASSERT(x.lower <= test.zero + 1e-15 && x.upper >= test.zero - 1e-15);
      CPPUNIT_ASSERT(evaluations <= bisection + 1);
    }
  CPPUNIT_ASSERT_THROW(reduceBracket([](double x) { return x; }, {0.0, 1.0, 0.0, 1.0}, 0.1),
                       siconos::exception);

  // problems on the accelerations: regular, redundant (rank 2, a beam on three supports),
  // contradictory (body between two walls), zero
  SiconosDenseMatrix G(3, 2);
  G << 1.0, -1.0, 1.0, 1.0, 1.0, 0.0;
  const SiconosDenseMatrix W = G * G.transpose();
  const SiconosVector weight = G * SiconosVector{{-2.0, 0.5}},
                      up = G * SiconosVector{{1.0, 3.0}};
  const SiconosVector closed = solveClosed(W, weight), x = solveComplementarity(W, weight),
                      y = solveComplementarity(W, up), w = W * y + up;
  CPPUNIT_ASSERT((W * closed + weight).lpNorm<Eigen::Infinity>() < 1e-12);
  CPPUNIT_ASSERT((W * x + weight).lpNorm<Eigen::Infinity>() < 1e-9 && x.minCoeff() >= 0.0);
  CPPUNIT_ASSERT(y.minCoeff() >= 0.0 && w.minCoeff() > -1e-9 &&
                 y.cwiseMin(w).maxCoeff() < 1e-9);
  // contacts of a solid in 3D: points of a face (a cube on its four corners, for which the
  // method of Lemke fails because of the round-off errors), accelerations towards the ground,
  // away from it, or rotating
  std::srand(1);
  for (int k = 0; k < 2000; ++k) {
    const int n = 4 + k % 5;  // rank 3
    SiconosDenseMatrix P(n, 3);
    for (int i = 0; i < n; ++i) {
      const double angle = (2 * i + 1) * std::numbers::pi / n + (k % 2) * 1e-16 * k;
      P.row(i) << 1.0, std::sqrt(3.0) * std::cos(angle), std::sqrt(3.0) * std::sin(angle);
    }
    SiconosVector a = SiconosVector::Random(3);
    if (k % 4 < 2) a << -1.0, 1e-16 * a(1), 1e-16 * a(2);
    const SiconosVector b = P * a;
    const SiconosDenseMatrix D = P * P.transpose();
    const SiconosVector z = solveComplementarity(D, b), v = D * z + b;
    CPPUNIT_ASSERT(z.minCoeff() > -1e-8 && v.minCoeff() > -1e-8 &&
                   z.cwiseMin(v).maxCoeff() < 1e-8);
  }
  CPPUNIT_ASSERT(y(0) > 0.0);
  SiconosDenseMatrix walls(2, 2);
  walls << 1.0, -1.0, -1.0, 1.0;
  const SiconosVector push{{-1.0, 1.0}}, z = solveComplementarity(walls, push);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(1.0, z(0), 1e-9);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0.0, z(1), 1e-9);
  CPPUNIT_ASSERT(solveComplementarity(walls, SiconosVector::Zero(2)).isZero(0.0));
}

/* Oscillator with a stop at its equilibrium, period 1, e = 1/2 (Acary, APNUM 2012, example 2),
   and its position. The impacts are at 1/4, 3/4... */
Case impactOscillator(double T) {
  Case c;
  const double omega = 2.0 * std::numbers::pi;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
  const SiconosVector q = SiconosVector::Ones(1), v = SiconosVector::Zero(1);
  auto ds = std::make_shared<mod::LagrangianLinearTIDS>(
      q, v, SiconosDenseMatrix::Identity(1, 1), siconos::algebra::copy_t);
  ds->setStiffnessMatrix(SiconosDenseMatrix::Constant(1, 1, omega * omega),
                         siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  addContact(c, SiconosDenseMatrix::Identity(1, 1), 0.0, ds, nullptr, 0.5);
  return c;
}

double impactOscillatorPosition(double t) {
  return std::pow(0.5, std::floor(2.0 * t + 0.5)) *
         std::abs(std::cos(2.0 * std::numbers::pi * t));
}

void TimeSteppingSchemesTest::hybridImpacts() {
  using namespace sim::runge_kutta;
  const double T = 5.0;
  auto position = [](const Case& c) {
    return std::dynamic_pointer_cast<mod::SecondOrderDS>(c.dss[0])->q_read()(0);
  };
  // the order of the smooth parts is kept, with the two lengths of the critical intervals
  for (const auto& table : {explicitMidpoint(), classicalRK4(), dormandPrince54()})
    for (bool local_order : {true, false}) {
      double errors[4];
      const double h0 = 0.04;
      for (int i = 0; i < 4; ++i) {
        const double h = h0 / (1 << i);
        auto c = impactOscillator(T);
        auto s = makeHybrid(c, table, h, std::make_shared<integ::MoreauJeanOSI>(0.5),
                            std::make_shared<osns::LCP>());
        sim::CriticalIntervalOptions options;
        options.characteristic_time = 1.0;
        options.local_order = local_order;
        s->setCriticalIntervalOptions(options);
        double error = 0.0, impulse = 0.0;
        int regular = 0;  // the regular instants must be reached
        while (s->hasNextEvent()) {
          s->computeOneStep();
          CPPUNIT_ASSERT(s->stepSucceeded());
          error =
              std::max(error, std::abs(position(c) - impactOscillatorPosition(s->nextTime())));
          const double lambda = (*c.interactions[0]->lambda(1))(0);
          CPPUNIT_ASSERT_EQUAL(s->isCriticalInterval(), lambda > 0.0);
          impulse += lambda;
          if (std::abs(s->nextTime() - (regular + 1) * h) < 1e-12) ++regular;
          s->nextStep();
        }
        CPPUNIT_ASSERT_EQUAL(static_cast<int>(std::lround(T / h)), regular);
        CPPUNIT_ASSERT_EQUAL(10u, s->statistics().critical_intervals);
        CPPUNIT_ASSERT_DOUBLES_EQUAL(T, s->startingTime(), 1e-12);
        // sum of (1 + e) omega e^n
        CPPUNIT_ASSERT_DOUBLES_EQUAL(
            1.5 * 2.0 * std::numbers::pi * 2.0 * (1.0 - std::pow(0.5, 10)), impulse,
            50.0 * error + 1e-3);
        errors[i] = error;
        if (i == 3)
          std::cout << "\n  oscillator with a stop, Runge-Kutta " << table.order
                    << ", interval in h^" << table.order + (local_order ? 1 : 0) << ": errors "
                    << errors[0] << ", " << errors[1] << ", " << errors[2] << ", " << errors[3]
                    << ", order " << std::log2(errors[2] / errors[3]) << ", "
                    << s->statistics().runge_kutta_steps << " Runge-Kutta steps, "
                    << s->statistics().location_steps << " for the location";
      }
      CPPUNIT_ASSERT_MESSAGE("hybrid, impacts: order",
                             std::log2(errors[2] / errors[3]) > table.order - 0.3);
    }

  // step chosen by the embedded pair
  double previous = 1.0;
  for (double tol : {1e-5, 1e-7, 1e-9}) {
    auto c = impactOscillator(T);
    sim::RungeKuttaStepOptions options;
    options.h_min = 1e-9;
    options.h_max = 0.2;
    options.position_tolerance = tol;
    auto s = std::make_shared<sim::HybridTimeStepping>(
        c.nsds, 1e-3, options, dormandPrince54(), std::make_shared<integ::MoreauJeanOSI>(0.5),
        std::make_shared<osns::LCP>());
    c.simulation = s;
    sim::CriticalIntervalOptions critical;
    critical.characteristic_time = 1.0;
    s->setCriticalIntervalOptions(critical);
    double error = 0.0;
    while (s->hasNextEvent()) {
      s->computeOneStep();
      error = std::max(error, std::abs(position(c) - impactOscillatorPosition(s->nextTime())));
      s->nextStep();
    }
    const auto& stat = s->statistics();
    std::cout << "\n  oscillator with a stop, tolerance " << tol << ": error " << error << ", "
              << stat.evaluations << " evaluations, " << stat.critical_intervals
              << " critical intervals, longest " << stat.longest_critical_interval;
    CPPUNIT_ASSERT_EQUAL(10u, stat.critical_intervals);
    CPPUNIT_ASSERT_MESSAGE("hybrid, impacts: tolerance", error < 0.1 * previous);
    CPPUNIT_ASSERT(error < 200.0 * tol);
    previous = error;
  }

  // Each step rejected once, critical intervals included: same trajectory
  auto c = impactOscillator(1.0), d = impactOscillator(1.0);
  std::shared_ptr<sim::HybridTimeStepping> both[2];
  int i = 0;
  for (Case* x : {&c, &d}) {
    both[i] = makeHybrid(*x, classicalRK4(), 0.02, std::make_shared<integ::MoreauJeanOSI>(0.5),
                         std::make_shared<osns::LCP>());
    sim::CriticalIntervalOptions options;
    options.characteristic_time = 1.0;
    both[i++]->setCriticalIntervalOptions(options);
  }
  while (both[0]->hasNextEvent()) {
    both[0]->computeOneStep();
    both[1]->computeOneStep();
    both[1]->rejectStep(both[1]->timeStep());
    both[1]->computeOneStep();
    CPPUNIT_ASSERT_DOUBLES_EQUAL(both[0]->nextTime(), both[1]->nextTime(), 1e-9);
    CPPUNIT_ASSERT_DOUBLES_EQUAL(position(c), position(d), 1e-8);
    both[0]->nextStep();
    both[1]->nextStep();
  }
}

void TimeSteppingSchemesTest::hybridImpactsNonlinear() {
  // Double pendulum against a wall, mass depending on q, and beads which hit each other and
  // the ground: no exact solution, comparison with a small step at the regular instants
  using namespace sim::runge_kutta;
  auto simulate = [](Case c, double T, const ButcherTable& table, double h, int every) {
    auto s = makeHybrid(c, table, h, std::make_shared<integ::MoreauJeanOSI>(0.5),
                        std::make_shared<osns::LCP>());
    sim::CriticalIntervalOptions options;
    options.characteristic_time = 1.0;
    s->setCriticalIntervalOptions(options);
    s->setNewtonTolerance(1e-10);
    std::vector<double> q;
    int k = 1;
    while (s->hasNextEvent() && s->startingTime() < T - 1e-10) {
      s->computeOneStep();
      if (std::abs(s->nextTime() - k * h) < 1e-12 && k++ % every == 0)
        for (auto& ds : c.dss) {
          const auto& x = std::dynamic_pointer_cast<mod::SecondOrderDS>(ds)->q_read();
          for (Eigen::Index i = 0; i < x.size(); ++i) q.push_back(x(i));
        }
      s->nextStep();
    }
    return std::make_pair(q, s->statistics());
  };
  struct Model {
    std::string name;
    std::function<Case()> build;
    double T;
  };
  for (const auto& model :
       {Model{"double pendulum", [] { return doublePendulum(true, 0.8); }, 1.0},
        Model{"beads", [] { return beads(); }, 0.4}}) {
    const auto reference =
        simulate(model.build(), model.T, dormandPrince54(), 0.00125, 16).first;
    CPPUNIT_ASSERT(reference.size() >= 40);
    for (const auto& table : {explicitMidpoint(), classicalRK4()}) {
      double errors[3] = {0.0, 0.0, 0.0};
      unsigned int impacts = 0;
      for (int i = 0; i < 3; ++i) {
        const auto [q, stat] =
            simulate(model.build(), model.T, table, 0.01 / (1 << i), 2 << i);
        CPPUNIT_ASSERT_EQUAL(reference.size(), q.size());
        for (std::size_t j = 0; j < q.size(); ++j)
          errors[i] = std::max(errors[i], std::abs(q[j] - reference[j]));
        impacts = stat.critical_intervals;
      }
      const double order = std::log2(errors[1] / errors[2]);
      std::cout << "\n  " << model.name << " with impacts, Runge-Kutta " << table.order
                << ": errors " << errors[0] << ", " << errors[1] << ", " << errors[2]
                << ", order " << order << ", " << impacts << " critical intervals";
      CPPUNIT_ASSERT(impacts > 1);
      CPPUNIT_ASSERT_MESSAGE("hybrid, impacts: order", order > table.order - 0.3);
    }
  }
}

/* Ball of mass 1 above the ground, in q = q0, with a force F(t, q, v) */
Case ballOnGround(double T, double q0, double e,
                  const std::function<double(double, double, double)>& force) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
  const SiconosVector q = SiconosVector::Constant(1, q0), v = SiconosVector::Zero(1);
  auto ds = std::make_shared<mod::LagrangianDS>(q, v, siconos::algebra::copy_t);
  ds->setConstantMass(SiconosDenseMatrix::Identity(1, 1), siconos::algebra::copy_t);
  ds->setComputeFintFunction([force](const Eigen::Ref<const SiconosVector>& velocity,
                                     const Eigen::Ref<const SiconosVector>& position, double t,
                                     Eigen::Ref<siconos::algebra::MapVectorType> f) {
    f(0) = -force(t, position(0), velocity(0));
  });
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  addContact(c, SiconosDenseMatrix::Identity(1, 1), 0.0, ds, nullptr, e);
  return c;
}

/* Block of length 0.2 and height 0.1 falling on the ground, tilted. Contacts at the corners,
   and at the middle of the two long sides if redundant. */
Case fallingBlock(double T, double inertia, bool redundant, bool with_derivative) {
  Case c;
  constexpr double L = 0.2, Hb = 0.1;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
  SiconosVector q(3), f = SiconosVector::Zero(3);
  q << 0.0, 1.0, 0.2;
  f(1) = -9.81;
  SiconosDenseMatrix M = SiconosDenseMatrix::Identity(3, 3);
  M(2, 2) = inertia;
  auto ds = std::make_shared<mod::LagrangianLinearTIDS>(q, SiconosVector::Zero(3), M,
                                                        siconos::algebra::copy_t);
  ds->setConstantFext(f, siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  for (double y : {-0.5 * Hb, 0.5 * Hb})
    for (double x : {-0.5 * L, 0.5 * L, 0.0}) {
      if (x == 0.0 && !redundant) continue;
      auto r = std::make_shared<mod::LagrangianScleronomousR>();
      r->setComputehFunction(
          [x, y](const siconos::algebra::BlockVector& p, Eigen::Ref<SiconosVector> g) {
            g(0) = p(1) + x * std::sin(p(2)) + y * std::cos(p(2));
          });
      r->setComputeContactMatrixFunction([x, y](const siconos::algebra::BlockVector& p,
                                                Eigen::Ref<siconos::algebra::MapType> G) {
        G << 0.0, 1.0, x * std::cos(p(2)) - y * std::sin(p(2));
      });
      if (with_derivative)
        r->setComputeContactMatrixDotFunction(
            [x, y](const siconos::algebra::BlockVector& p,
                   const siconos::algebra::BlockVector& v,
                   Eigen::Ref<siconos::algebra::SiconosMatrix> G) {
              G << 0.0, 0.0, (-x * std::sin(p(2)) - y * std::cos(p(2))) * v(2);
            });
      auto inter =
          std::make_shared<mod::Interaction>(std::make_shared<mod::NewtonImpactNSL>(0.5), r);
      c.nsds->link(inter, ds);
      c.interactions.push_back(inter);
    }
  return c;
}

/* Result of a simulation with the hybrid scheme */
struct HybridResult {
  std::vector<double> q;  // at the regular instants
  double impulse{0.0}, penetration{0.0}, velocity{0.0}, smallest_lambda{0.0};
  double tangential_impulse{0.0}, outside_cone{0.0};  // with friction
  std::size_t closed{0}, most_closed{0};
  int openings{0};
  sim::HybridStatistics statistics;
};

/* Simulation with contacts. tolerance > 0: step chosen by the pair */
HybridResult simulateHybrid(Case c, const sim::runge_kutta::ButcherTable& table, double h,
                            int every, double tolerance = 0.0, bool reject = false,
                            int solver = 0) {
  // default solver (Lemke), or one which accepts the singular matrix of redundant contacts
  const bool friction = std::dynamic_pointer_cast<mod::NewtonImpactFrictionNSL>(
                            c.interactions[0]->nonSmoothLaw()) != nullptr;
  if (!solver)
    solver = friction ? static_cast<int>(SICONOS_FRICTION_2D_LEMKE)
                      : static_cast<int>(c.interactions.size() > 4 ? SICONOS_LCP_PGS
                                                                   : SICONOS_LCP_LEMKE);
  std::shared_ptr<osns::OneStepNSProblem> lcp;
  if (friction)
    lcp = std::make_shared<osns::FrictionContact>(2, solver);
  else
    lcp = std::make_shared<osns::LCP>(solver);
  std::shared_ptr<sim::HybridTimeStepping> s;
  if (tolerance > 0.0) {
    sim::RungeKuttaStepOptions options;
    options.h_min = 1e-11;
    options.h_max = h;
    options.position_tolerance = tolerance;
    s = std::make_shared<sim::HybridTimeStepping>(
        c.nsds, 1e-3, options, table, std::make_shared<integ::MoreauJeanOSI>(0.5), lcp);
    c.simulation = s;
  } else
    s = makeHybrid(c, table, h, std::make_shared<integ::MoreauJeanOSI>(0.5), lcp);
  sim::CriticalIntervalOptions critical;
  critical.characteristic_time = 1.0;
  s->setCriticalIntervalOptions(critical);
  s->setNewtonTolerance(1e-10);
  HybridResult r;
  auto ds = std::dynamic_pointer_cast<mod::SecondOrderDS>(c.dss[0]);
  int k = 1;
  while (s->hasNextEvent()) {
    s->computeOneStep();
    if (reject) {
      s->rejectStep(s->timeStep());
      s->computeOneStep();
    }
    CPPUNIT_ASSERT(s->stepSucceeded());
    double impulse = 0.0;
    for (auto& inter : c.interactions) {
      impulse += (*inter->lambda(1))(0);
      r.smallest_lambda = std::min(r.smallest_lambda, (*inter->lambda(1))(0));
      r.penetration = std::max(r.penetration, -(*inter->y(0))(0));
      if (friction) {
        const double mu =
            std::dynamic_pointer_cast<mod::NewtonImpactFrictionNSL>(inter->nonSmoothLaw())
                ->mu();
        const auto& x = *inter->lambda(1);
        r.tangential_impulse += x(1);
        r.outside_cone = std::max(r.outside_cone, std::abs(x(1)) - mu * x(0));
      }
    }
    r.impulse += impulse;
    // without closed contacts, an interval starts because one closes: it must not be missed,
    // even if it moves by less than the round-off errors in a very short interval
    CPPUNIT_ASSERT(!s->isCriticalInterval() || r.closed > 0 || impulse > 0.0);
    // the closed contacts are exactly on their constraints
    for (auto& inter : s->closedContacts()) {
      CPPUNIT_ASSERT(std::abs((*inter->y(0))(0)) < 1e-13);
      CPPUNIT_ASSERT(std::abs((*inter->y(1))(0)) < 1e-13);
    }
    if (friction) {
      const auto directions = s->slidingDirections();
      CPPUNIT_ASSERT_EQUAL(s->closedContacts().size(), directions.size());
      for (std::size_t i = 0; i < directions.size(); ++i)
        if (directions[i] == 0 && std::dynamic_pointer_cast<mod::NewtonImpactFrictionNSL>(
                                      s->closedContacts()[i]->nonSmoothLaw())
                                          ->mu() > 0.0)  // sticking
          CPPUNIT_ASSERT(std::abs((*s->closedContacts()[i]->y(1))(1)) < 1e-13);
    }
    if (s->closedContacts().size() < r.closed) ++r.openings;
    r.closed = s->closedContacts().size();
    r.most_closed = std::max(r.most_closed, r.closed);
    if (tolerance == 0.0 && std::abs(s->nextTime() - k * h) < 1e-12 && k++ % every == 0)
      for (Eigen::Index i = 0; i < ds->q_read().size(); ++i) r.q.push_back(ds->q_read()(i));
    s->nextStep();
  }
  r.velocity = ds->velocity_read()(0);
  if (r.q.empty())
    for (Eigen::Index i = 0; i < ds->q_read().size(); ++i) r.q.push_back(ds->q_read()(i));
  r.statistics = s->statistics();
  return r;
}

/* largest difference */
double difference(const std::vector<double>& x, const std::vector<double>& y) {
  CPPUNIT_ASSERT_EQUAL(x.size(), y.size());
  double error = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i) error = std::max(error, std::abs(x[i] - y[i]));
  return error;
}

void TimeSteppingSchemesTest::hybridClosedContacts() {
  using namespace sim::runge_kutta;
  // 1 - impacts at 1, 2, 2.5..., at rest from t = 3, then the force 2 (t - 4) opens the
  // contact at t = 4: q = (t - 4)^3 / 3
  auto lifted = [](double e) {
    return ballOnGround(5.0, 1.0, e, [](double t, double, double) {
      return t < 3.0 ? -2.0 : 2.0 * (t - 4.0);
    });
  };
  for (double e : {0.5, 0.0})
    for (const auto& table : {explicitMidpoint(), classicalRK4()}) {
      const auto r = simulateHybrid(lifted(e), table, 0.01, 1);
      double error = 0.0;
      for (std::size_t i = 0; i < r.q.size(); ++i) {
        const double t = 0.01 * static_cast<double>(i + 1);
        double exact = 1.0 - t * t;
        if (t > 1.0) {
          exact = 0.0;
          double start = 1.0;
          for (double width = 2.0 * e; width > 1e-12; width *= e) {
            if (t >= start && t < start + width) exact = (t - start) * (start + width - t);
            start += width;
          }
          if (t > 4.0) exact = std::pow(t - 4.0, 3) / 3.0;
        }
        error = std::max(error, std::abs(r.q[i] - exact));
      }
      std::cout << "\n  ball, e = " << e << ", Runge-Kutta " << table.order << ": error "
                << error << ", " << r.statistics.critical_intervals << " critical intervals, "
                << r.openings << " opening";
      CPPUNIT_ASSERT_EQUAL(std::size_t(500), r.q.size());
      CPPUNIT_ASSERT_MESSAGE("hybrid, rest then opening",
                             error < (table.order == 4 ? 1e-8 : 1e-4));
      CPPUNIT_ASSERT_EQUAL(1, r.openings);
      CPPUNIT_ASSERT(r.smallest_lambda > -1e-12);
      // momentum: v(5) = 1 = integral of the force (-6) + impulses
      const double tolerance = table.order == 4 ? 1e-7 : 1e-3;
      CPPUNIT_ASSERT_DOUBLES_EQUAL(1.0, r.velocity, tolerance);
      CPPUNIT_ASSERT_DOUBLES_EQUAL(7.0, r.impulse, 10.0 * tolerance);
    }

  // 2 - several accumulations, lasting contacts and openings; block with four corners:
  // impacts, accumulation and rest (real inertia), or a pivoting on one corner (large inertia)
  constexpr double real = (0.2 * 0.2 + 0.1 * 0.1) / 12.0, large = 3.25 / 12.0;
  struct Model {
    std::string name;
    std::function<Case()> build;
    std::size_t closed;
    int openings;
  };
  for (const auto& model :
       {Model{"forced ball",
              [] {
                return ballOnGround(6.0, 0.3, 0.3, [](double t, double q, double v) {
                  return -6.0 + 9.0 * std::sin(std::numbers::pi * t) - 0.3 * v - 5.0 * q;
                });
              },
              1, 2},
        Model{"block", [] { return fallingBlock(2.0, real, false, false); }, 2, 0},
        Model{"block, large inertia", [] { return fallingBlock(2.0, large, false, false); }, 1,
              1}}) {
    const auto reference = simulateHybrid(model.build(), dormandPrince54(), 0.005, 4);
    CPPUNIT_ASSERT_EQUAL(model.closed, reference.most_closed);
    CPPUNIT_ASSERT_EQUAL(model.openings, reference.openings);
    std::vector<double> accepted;  // Runge-Kutta 4, h = 0.02
    for (const auto& table : {explicitMidpoint(), classicalRK4()}) {
      double errors[3];
      for (int i = 0; i < 3; ++i) {
        const auto r = simulateHybrid(model.build(), table, 0.02 / (1 << i), 1 << i);
        errors[i] = difference(r.q, reference.q);
        if (i == 0) accepted = r.q;
        if (i == 2)
          std::cout << "\n  " << model.name << ", Runge-Kutta " << table.order << ": errors "
                    << errors[0] << ", " << errors[1] << ", " << errors[2] << ", order "
                    << std::log2(errors[0] / errors[2]) / 2.0 << ", "
                    << r.statistics.critical_intervals << " critical intervals, " << r.openings
                    << " openings, penetration " << r.penetration;
      }
      CPPUNIT_ASSERT_MESSAGE("hybrid, closed contacts: order",
                             std::log2(errors[0] / errors[2]) / 2.0 > table.order - 0.4);
    }
    const auto end = [&](const HybridResult& r) {
      const std::ptrdiff_t n = model.name == "forced ball" ? 1 : 3;
      return std::vector<double>(r.q.end() - n, r.q.end());
    };
    const auto chosen = simulateHybrid(model.build(), dormandPrince54(), 0.05, 1, 1e-8);
    std::cout << "\n  " << model.name << ", tolerance 1e-8: error at the end "
              << difference(end(chosen), end(reference)) << ", "
              << chosen.statistics.evaluations << " evaluations";
    CPPUNIT_ASSERT(difference(end(chosen), end(reference)) < 2e-6);
    // each step rejected once: same trajectory
    CPPUNIT_ASSERT(
        difference(accepted,
                   simulateHybrid(model.build(), classicalRK4(), 0.02, 1, 0.0, true).q) <
        1e-7);
  }

  // 3 - same motion with a redundant contact under the block, and with the derivative of the
  // contact matrix given by the user
  for (double inertia : {real, large}) {
    const auto r =
        simulateHybrid(fallingBlock(2.0, inertia, false, false), classicalRK4(), 0.01, 1);
    const auto redundant =
        simulateHybrid(fallingBlock(2.0, inertia, true, false), classicalRK4(), 0.01, 1);
    const auto given =
        simulateHybrid(fallingBlock(2.0, inertia, false, true), classicalRK4(), 0.01, 1);
    std::cout << "\n  block: difference with a redundant contact "
              << difference(r.q, redundant.q) << ", with the derivative of G "
              << difference(r.q, given.q);
    CPPUNIT_ASSERT(difference(r.q, redundant.q) < 1e-7);
    CPPUNIT_ASSERT(difference(r.q, given.q) < 1e-9);
    CPPUNIT_ASSERT_EQUAL(std::size_t(inertia == real ? 3 : 1), redundant.closed);
  }
  // two contacts which close at the same time, just after the critical interval because of the
  // projection: they must be treated together (the angle was wrong by 0.4)
  auto flat = [] { return fallingBlock(1.5, 1.25 / 12.0, true, true); };
  const auto reference = simulateHybrid(flat(), dormandPrince54(), 0.005, 3).q;
  for (int n : {74, 75, 81, 88, 95}) {
    const auto q = simulateHybrid(flat(), classicalRK4(), 1.5 / n, n).q;
    CPPUNIT_ASSERT(difference(q, std::vector<double>(reference.end() - 3, reference.end())) <
                   1e-6);
  }
}

/* fallingBlock() with a NewtonEulerDS, in the plane y = 0 */
Case fallingSolidBlock(double T, double inertia) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
  siconos::algebra::SiconosVector7 q;
  q << 0.0, 0.0, 1.0, std::cos(0.1), 0.0, -std::sin(0.1), 0.0;
  const SiconosDenseMatrix I = inertia * SiconosDenseMatrix::Identity(3, 3);
  auto ds = std::make_shared<mod::NewtonEulerDS>(q, siconos::algebra::SiconosVector6::Zero(),
                                                 1.0, I, siconos::algebra::copy_t);
  ds->setConstantFext(siconos::algebra::SiconosVector3(0.0, 0.0, -9.81),
                      siconos::algebra::copy_t);
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  for (double z : {-0.05, 0.05})
    for (double x : {-0.1, 0.1}) {
      auto inter = std::make_shared<Interaction>(
          std::make_shared<mod::NewtonImpactNSL>(0.5),
          std::make_shared<PointOnPlaneR<mod::NewtonEulerNormalVelocityR>>(
              siconos::algebra::SiconosVector3(x, 0.0, z)));
      c.nsds->link(inter, ds);
      c.interactions.push_back(inter);
    }
  return c;
}

void TimeSteppingSchemesTest::hybridSolids() {
  using namespace sim::runge_kutta;
  // 1 - the block of hybridClosedContacts() with a quaternion: same motion as with an angle
  constexpr double real = (0.2 * 0.2 + 0.1 * 0.1) / 12.0, large = 3.25 / 12.0;
  for (double inertia : {real, large}) {
    // the first one turns at 47 rad/s between two impacts: small steps for the quaternion
    const double h0 = inertia == real ? 0.0025 : 0.02;
    const int every = inertia == real ? 8 : 1;
    const double T = inertia == real ? 1.2 : 2.0;  // at rest from t = 1, or pivoting
    const auto plane =
        simulateHybrid(fallingBlock(T, inertia, false, false), dormandPrince54(), 0.005, 4);
    std::vector<double> expected;
    for (std::size_t i = 0; i < plane.q.size(); i += 3) {
      const double half = 0.5 * plane.q[i + 2];
      for (double x :
           {plane.q[i], 0.0, plane.q[i + 1], std::cos(half), 0.0, -std::sin(half), 0.0})
        expected.push_back(x);
    }
    for (const auto& table : {explicitMidpoint(), classicalRK4()}) {
      double errors[3];
      for (int i = 0; i < 3; ++i) {
        const auto r =
            simulateHybrid(fallingSolidBlock(T, inertia), table, h0 / (1 << i), every << i);
        errors[i] = difference(r.q, expected);
        CPPUNIT_ASSERT_EQUAL(plane.closed, r.closed);
        CPPUNIT_ASSERT_EQUAL(plane.openings, r.openings);
      }
      const double order = std::log2(errors[0] / errors[2]) / 2.0;
      std::cout << "\n  solid block, inertia " << inertia << ", Runge-Kutta " << table.order
                << ": errors " << errors[0] << ", " << errors[1] << ", " << errors[2]
                << ", order " << order;
      CPPUNIT_ASSERT_MESSAGE("hybrid, solid block: order", order > table.order - 0.5);
      CPPUNIT_ASSERT(errors[2] < (table.order == 4 ? 1e-9 : 1e-4));
    }
    // step chosen by the pair, and each step rejected once
    const std::vector<double> end(expected.end() - 7, expected.end());
    const auto chosen =
        simulateHybrid(fallingSolidBlock(T, inertia), dormandPrince54(), 0.05, 1, 1e-8);
    std::cout << "\n  solid block, tolerance 1e-8: error at the end "
              << difference(chosen.q, end) << ", " << chosen.statistics.evaluations
              << " evaluations";
    CPPUNIT_ASSERT(difference(chosen.q, end) < 2e-6);
    const auto once = simulateHybrid(fallingSolidBlock(T, inertia), classicalRK4(), h0, every),
               twice = simulateHybrid(fallingSolidBlock(T, inertia), classicalRK4(), h0, every,
                                      0.0, true);
    CPPUNIT_ASSERT(difference(once.q, twice.q) < 1e-7);
    if (inertia == real) {  // at rest: the impulses balance the weight
      CPPUNIT_ASSERT_DOUBLES_EQUAL(T * 9.81, once.impulse, 1e-6);
    }
  }

  // 2 - in 3D: tilted cube which turns fast, and ends on four corners (redundant contacts),
  // and a box falling on another one. No exact solution.
  struct Model {
    std::string name;
    std::function<Case()> build;
    int solver;
    std::size_t closed;
    double h;
  };
  for (const auto& model :
       {Model{"cube", [] { return cube(false, true, true); }, SICONOS_LCP_PGS, 4, 0.005},
        Model{"stack", [] { return stack(false, 0.25); }, SICONOS_LCP_LEMKE, 6, 0.05}}) {
    const double sampling = std::max(0.01, model.h);
    const auto every = [&](double h) { return static_cast<int>(std::lround(sampling / h)); };
    const double fine = sampling / 4.0 < 0.01 ? 0.0025 : sampling / 4.0;
    const auto reference = simulateHybrid(model.build(), dormandPrince54(), fine, every(fine),
                                          0.0, false, model.solver);
    CPPUNIT_ASSERT_EQUAL(model.closed, reference.most_closed);
    if (model.name == "cube")  // at rest: the impulses balance the weight
      CPPUNIT_ASSERT_DOUBLES_EQUAL(g, reference.impulse, 1e-6);
    for (const auto& table : {explicitMidpoint(), classicalRK4()}) {
      double errors[3];
      unsigned int intervals = 0;
      for (int i = 0; i < 3; ++i) {
        const double h = model.h / (1 << i);
        const auto r =
            simulateHybrid(model.build(), table, h, every(h), 0.0, false, model.solver);
        errors[i] = difference(r.q, reference.q);
        intervals = r.statistics.critical_intervals;
        CPPUNIT_ASSERT_EQUAL(model.closed, r.most_closed);
      }
      const double order = std::log2(errors[0] / errors[2]) / 2.0;
      std::cout << "\n  " << model.name << ", Runge-Kutta " << table.order << ": errors "
                << errors[0] << ", " << errors[1] << ", " << errors[2] << ", order " << order
                << ", " << intervals << " critical intervals";
      CPPUNIT_ASSERT_MESSAGE("hybrid, solids: order", order > table.order - 0.5);
    }
  }
  // the factorization of the mass follows its modifications
  mod::NewtonEulerDS ds(siconos::algebra::SiconosVector7::Unit(3),
                        siconos::algebra::SiconosVector6::Zero(), 2.0,
                        SiconosDenseMatrix::Identity(3, 3), siconos::algebra::copy_t);
  SiconosVector x = SiconosVector::Ones(6);
  ds.solveMass(x);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0.5, x(2), 1e-15);
  ds.setScalarMass(4.0);
  ds.setInertia(1.0, 2.0, 5.0);
  x.setOnes();
  ds.solveMass(x);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0.25, x(2), 1e-15);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0.2, x(5), 1e-15);
}

/* Body (x, y, angle) with points which touch the ground y = 0, friction in 2D. No points: a
   material point. */
Case bodyWithFriction(double T, const SiconosVector& q, const SiconosVector& v, double inertia,
                      const std::vector<std::array<double, 2>>& points, double e, double mu,
                      const std::function<void(double, double, SiconosVector&)>& force) {
  Case c;
  c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
  SiconosDenseMatrix M = SiconosDenseMatrix::Identity(3, 3);
  M(2, 2) = inertia;
  auto ds = std::make_shared<mod::LagrangianDS>(q, v, siconos::algebra::copy_t);
  ds->setConstantMass(M, siconos::algebra::copy_t);
  ds->setComputeFintFunction([force](const Eigen::Ref<const SiconosVector>&,
                                     const Eigen::Ref<const SiconosVector>& x, double t,
                                     Eigen::Ref<siconos::algebra::MapVectorType> f) {
    SiconosVector F = SiconosVector::Zero(3);
    force(t, x(0), F);
    f = -F;
  });
  c.nsds->insertDynamicalSystem(ds);
  c.dss.push_back(ds);
  for (auto [a, b] : points) {
    auto r = std::make_shared<mod::LagrangianScleronomousR>();
    r->setComputehFunction(
        [a, b](const siconos::algebra::BlockVector& p, Eigen::Ref<SiconosVector> g) {
          g(0) = p(1) + a * std::sin(p(2)) + b * std::cos(p(2));
          g(1) = 0.0;
        });
    r->setComputeContactMatrixFunction([a, b](const siconos::algebra::BlockVector& p,
                                              Eigen::Ref<siconos::algebra::MapType> G) {
      const double co = std::cos(p(2)), si = std::sin(p(2));
      G << 0.0, 1.0, a * co - b * si, 1.0, 0.0, -a * si - b * co;
    });
    auto inter = std::make_shared<Interaction>(
        std::make_shared<mod::NewtonImpactFrictionNSL>(e, 0.0, mu, 2), r);
    c.nsds->link(inter, ds);
    c.interactions.push_back(inter);
  }
  return c;
}

void TimeSteppingSchemesTest::hybridFriction() {
  using namespace sim::runge_kutta;
  const std::vector<std::array<double, 2>> point{{0.0, 0.0}};
  auto at = [](double x, double y, double angle) {
    SiconosVector q(3);
    q << x, y, angle;
    return q;
  };
  const std::vector<double> comparison_steps{2e-3};
  // exact solutions: position x only
  // 1 - impacts at 1, 2, 2.5... with friction (mu = 0.3), sliding from t = 3, stop at t = 5
  auto thrown = [](double t) {
    double x = 0.0, v = 3.0, start = 0.0, impact = 1.0;
    for (double width = 2.0; width > 1e-15 && t > impact; impact += (width *= 0.5)) {
      x += v * (impact - start);
      v -= 0.3 * 1.5 * width;
      start = impact;
    }
    if (t <= 3.0) return x + v * (t - start);
    const double s = std::min(t, 5.0) - 3.0;
    return x + 1.2 * s - 0.3 * s * s;
  };
  // 2 - gravity which turns at 0.5 rad/s: sticking until tan(angle) = mu, then sliding
  const double ts = 2.0 * std::atan(0.3);
  auto ramp = [ts](double t) {
    if (t < ts) return 0.0;
    auto P = [](double s) { return 40.0 * (-std::sin(0.5 * s) + 0.3 * std::cos(0.5 * s)); };
    const double V = -20.0 * (std::cos(0.5 * ts) + 0.3 * std::sin(0.5 * ts));
    return P(t) - P(ts) - V * (t - ts);
  };
  struct Model {
    std::string name;
    std::function<Case()> build;
    std::function<double(double)> exact;  // empty: computed
    double h;
    double x_end;  // computed by an independent program (prototype in python)
    std::size_t closed;
    double error;  // largest one with RK4 and the smallest step
  };
  const std::vector<std::array<double, 2>> corners{
      {-0.5, -0.25}, {0.5, -0.25}, {0.5, 0.25}, {-0.5, 0.25}};
  for (const auto& model :
       {Model{"point, accumulation",
              [&] {
                return bodyWithFriction(5.5, at(0, 1, 0), at(3, 0, 0), 1.0, point, 0.5, 0.3,
                                        [](double, double, SiconosVector& F) { F(1) = -2.0; });
              },
              thrown, 0.05, std::nan(""), 1, 4e-10},
        Model{"point, reversals",
              [&] {
                return bodyWithFriction(6.0, at(1, 0, 0), at(0, 0, 0), 1.0, point, 0.0, 0.2,
                                        [](double t, double x, SiconosVector& F) {
                                          F(0) = -4.0 * x + 3.5 * std::cos(2.3 * t);
                                          F(1) = -10.0 - 4.0 * std::sin(3.0 * t);
                                        });
              },
              {},
              0.05,
              std::nan(""),
              1,
              1e-7},
        Model{"block on two corners",
              [&] {
                return bodyWithFriction(1.0, at(0, 0.4, 0), at(0, 0, 0), 1.64 / 12.0,
                                        {{-0.5, -0.4}, {0.5, -0.4}}, 0.0, 0.3,
                                        [](double t, double, SiconosVector& F) {
                                          F(0) = 10.0 * std::sin(0.5 * t);
                                          F(1) = -10.0 * std::cos(0.5 * t);
                                        });
              },
              ramp, 0.05, std::nan(""), 2, 5e-11},
        Model{"falling block",
              [&] {
                return bodyWithFriction(
                    1.6, at(0, 0.6, 0.3), at(1, 0, 0), 1.25 / 12.0, corners, 0.5, 0.3,
                    [](double, double, SiconosVector& F) { F(1) = -10.0; });
              },
              {},
              0.02,
              0.513648884575,
              2,
              3e-11},
        Model{"falling block, large inertia",
              [&] {
                return bodyWithFriction(
                    1.6, at(0, 0.6, 0.3), at(1, 0, 0), 1.2, corners, 0.5, 0.3,
                    [](double, double, SiconosVector& F) { F(1) = -10.0; });
              },
              {},
              0.02,
              0.29885102264,
              1,
              1e-10}}) {
    std::vector<double> reference;
    if (!model.exact) {
      reference = simulateHybrid(model.build(), dormandPrince54(), model.h / 8.0, 8).q;
      if (!std::isnan(model.x_end))
        CPPUNIT_ASSERT_DOUBLES_EQUAL(model.x_end, reference[reference.size() - 3], 1e-9);
    }
    auto error = [&](const HybridResult& r) {
      if (!model.exact) return difference(r.q, reference);
      double value = 0.0;
      for (std::size_t j = 0; j < r.q.size(); j += 3)
        value = std::max(
            value, std::abs(r.q[j] - model.exact(model.h * static_cast<double>(j / 3 + 1))));
      return value;
    };
    for (const auto& table : {explicitMidpoint(), classicalRK4()}) {
      double errors[3], largest_ratio = 0.0;
      HybridResult r;
      for (int i = 0; i < 3; ++i) {
        r = simulateHybrid(model.build(), table, model.h / (1 << i), 1 << i);
        errors[i] = error(r);
        CPPUNIT_ASSERT_EQUAL(model.closed, r.closed);
        // At the start of a lasting contact, the projection removes at once a velocity of the
        // order of sqrt(length). Friction would need a time of this order: the impulse of this
        // step may be outside the cone.
        const double length = std::pow(model.h / (1 << i), table.order + 1);
        largest_ratio = std::max(largest_ratio, r.outside_cone / std::sqrt(length));
        CPPUNIT_ASSERT(r.outside_cone < 3.0 * std::sqrt(length));
        CPPUNIT_ASSERT(r.smallest_lambda > -1e-10);
      }
      const double order = 0.5 * std::log2(errors[0] / errors[2]);
      std::cout << "\n  " << model.name << ", Runge-Kutta " << table.order << ": errors "
                << errors[0] << ", " << errors[1] << ", " << errors[2] << ", order " << order
                << ", " << r.statistics.critical_intervals
                << " critical intervals, outside the cone / sqrt(length) " << largest_ratio;
      CPPUNIT_ASSERT(order > table.order - 0.1);
      if (table.order == 4) CPPUNIT_ASSERT(errors[2] < model.error);
      if (model.name ==
          "point, accumulation") {  // at rest at the end: balance of the impulses
        CPPUNIT_ASSERT_DOUBLES_EQUAL(2.0 * 5.5, r.impulse, 1e-9);
        CPPUNIT_ASSERT_DOUBLES_EQUAL(-3.0, r.tangential_impulse, 1e-9);
      }
    }
    // each step rejected once: same trajectory; step chosen by the pair
    const auto once = simulateHybrid(model.build(), classicalRK4(), model.h, 1),
               twice = simulateHybrid(model.build(), classicalRK4(), model.h, 1, 0.0, true);
    std::cout << "\n    rejected steps: difference " << difference(once.q, twice.q) << ", "
              << std::abs(once.impulse - twice.impulse);
    CPPUNIT_ASSERT(difference(once.q, twice.q) < 1e-6);  // errors of the scheme: 1e-5 to 1e-8
    CPPUNIT_ASSERT_DOUBLES_EQUAL(once.impulse, twice.impulse, 1e-6);
    const auto chosen = simulateHybrid(model.build(), dormandPrince54(), 0.1, 1, 1e-9);
    const double x_end = model.exact ? model.exact(model.build().nsds->finalT())
                                     : reference[reference.size() - 3];
    std::cout << "\n    chosen step: error " << std::abs(chosen.q[0] - x_end);
    CPPUNIT_ASSERT_DOUBLES_EQUAL(x_end, chosen.q[0], 1e-7);

    // other scheme, of order 1: TimeStepping with constant steps
    for (double h : comparison_steps) {
      auto c = model.build();
      auto problem = std::make_shared<osns::FrictionContact>(2, SICONOS_FRICTION_2D_LEMKE);
      auto ts = std::make_shared<sim::TimeStepping>(
          c.nsds, std::make_shared<TimeDiscretisation>(0.0, h),
          std::make_shared<integ::MoreauJeanOSI>(0.5), problem);
      ts->setNewtonTolerance(1e-10);
      while (ts->hasNextEvent()) {
        ts->computeOneStep();
        ts->nextStep();
      }
      const double x = std::dynamic_pointer_cast<mod::SecondOrderDS>(c.dss[0])->q_read()(0);
      std::cout << "\n    TimeStepping, h = " << h << ": difference " << std::abs(x - x_end);
      CPPUNIT_ASSERT_DOUBLES_EQUAL(x_end, x, 20.0 * h);
    }
  }

  // problem on the accelerations: block on two corners (redundant) on a slope
  sim::hybrid::FrictionProblem slope;
  SiconosDenseMatrix G(4, 3), Mi = SiconosDenseMatrix::Identity(3, 3);
  G << 0.0, 1.0, -0.5, 1.0, 0.0, 0.4, 0.0, 1.0, 0.5, 1.0, 0.0, 0.4;
  Mi(2, 2) = 12.0 / 1.64;
  slope.W = G * Mi * G.transpose();
  slope.mu = {0.3, 0.3};
  slope.scale = 10.0;
  using Mode = sim::hybrid::ContactState::Mode;
  for (double tangent : {0.0, 0.29, 0.2999, 0.3001, 0.5, -0.5}) {
    SiconosVector f(3);
    f << 10.0 * tangent, -10.0, 0.0;
    slope.b = G * f;
    const auto states = sim::hybrid::chooseStates(slope, {0.0, 0.0});
    const SiconosVector a =
        f + Mi * (G.transpose() * sim::hybrid::solveStates(slope, states).lambda);
    const bool sticks = std::abs(tangent) < 0.3;
    for (const auto& state : states) {
      CPPUNIT_ASSERT(state.mode == (sticks ? Mode::sticking : Mode::sliding));
      CPPUNIT_ASSERT_EQUAL(sticks ? 0.0 : std::copysign(1.0, tangent), state.direction);
    }
    CPPUNIT_ASSERT_DOUBLES_EQUAL(
        sticks ? 0.0 : std::copysign(10.0 * (std::abs(tangent) - 0.3), tangent), a(0), 1e-11);
    CPPUNIT_ASSERT(std::abs(a(1)) + std::abs(a(2)) < 1e-11);
  }
  // paradox of Painleve: W_NN - mu W_NT s < 0
  sim::hybrid::FrictionProblem paradox;
  paradox.W = SiconosDenseMatrix(2, 2);
  paradox.W << 1.0, 2.0, 2.0, 5.0;
  paradox.b = SiconosVector{{-1.0, 0.0}};
  paradox.mu = {1.0};
  paradox.scale = 1.0;
  CPPUNIT_ASSERT(!sim::hybrid::solveStates(paradox, {{Mode::sliding, 1.0}}).regular);
  CPPUNIT_ASSERT(sim::hybrid::solveStates(paradox, {{Mode::sliding, -1.0}}).regular);
  CPPUNIT_ASSERT_THROW(sim::hybrid::chooseStates(paradox, {1.0}), siconos::exception);
  paradox.mu.resize(7, 1.0);  // too many contacts
  CPPUNIT_ASSERT_THROW(sim::hybrid::chooseStates(paradox, std::vector<double>(7, 0.0)),
                       siconos::exception);
}

void TimeSteppingSchemesTest::hybridErrors() {
  // what is not implemented must not give a silent wrong result
  using namespace sim::runge_kutta;
  const double h = 1e-3;
  auto refused = [&](Case c, std::shared_ptr<integ::OneStepIntegrator> osi =
                                 std::make_shared<integ::MoreauJeanOSI>(0.5)) {
    auto s = makeHybrid(c, classicalRK4(), h, osi);
    CPPUNIT_ASSERT_THROW(s->computeOneStep(), siconos::exception);
  };
  refused(doublePendulum(true));  // contacts without one-step problem

  // contacts: options required, no friction
  auto contacts = [&](Case c, bool with_options, std::shared_ptr<osns::OneStepNSProblem> pb) {
    auto s =
        makeHybrid(c, classicalRK4(), 1e-2, std::make_shared<integ::MoreauJeanOSI>(0.5), pb);
    sim::CriticalIntervalOptions options;
    CPPUNIT_ASSERT_THROW(s->setCriticalIntervalOptions(options), siconos::exception);
    options.characteristic_time = 1.0;
    if (with_options) s->setCriticalIntervalOptions(options);
    while (s->hasNextEvent()) {
      s->computeOneStep();
      s->nextStep();
    }
    return s->statistics().critical_intervals;
  };
  auto ball = [](double e, double T) {
    Case c;
    c.nsds = std::make_shared<NonSmoothDynamicalSystem>(0.0, T);
    const SiconosVector q = SiconosVector::Ones(1), v = SiconosVector::Zero(1);
    auto ds = std::make_shared<mod::LagrangianLinearTIDS>(
        q, v, SiconosDenseMatrix::Identity(1, 1), siconos::algebra::copy_t);
    ds->setConstantFext(SiconosVector::Constant(1, -2.0), siconos::algebra::copy_t);
    c.nsds->insertDynamicalSystem(ds);
    c.dss.push_back(ds);
    addContact(c, SiconosDenseMatrix::Identity(1, 1), 0.0, ds, nullptr, e);
    return c;
  };
  // impacts at 1, 2, 2.5, 2.75... with e = 1/2: at rest at t = 3
  CPPUNIT_ASSERT_THROW(contacts(ball(0.5, 2.9), false, std::make_shared<osns::LCP>()),
                       siconos::exception);
  CPPUNIT_ASSERT_EQUAL(4u, contacts(ball(0.5, 2.8), true, std::make_shared<osns::LCP>()));
  CPPUNIT_ASSERT_EQUAL(1u, contacts(ball(0.0, 1.1), true, std::make_shared<osns::LCP>()));
  CPPUNIT_ASSERT(contacts(ball(0.5, 3.1), true, std::make_shared<osns::LCP>()) < 30u);
  refused(doublePendulum(false), std::make_shared<integ::MoreauJeanGOSI>(0.5));
  auto pendulum = doublePendulum(false);
  std::dynamic_pointer_cast<mod::SecondOrderDS>(pendulum.dss[0])
      ->setBoundaryConditions(
          std::make_shared<mod::BoundaryCondition>(mod::BoundaryCondition::Indices{0}));
  refused(pendulum);
  // friction: in 2D only, et = 0, and a one-step problem with friction
  CPPUNIT_ASSERT_THROW(contacts(sphere3D(), true, std::make_shared<osns::FrictionContact>(3)),
                       siconos::exception);
  auto tangential = disk2D();
  std::dynamic_pointer_cast<mod::NewtonImpactFrictionNSL>(
      tangential.interactions[0]->nonSmoothLaw())
      ->setEt(0.5);
  CPPUNIT_ASSERT_THROW(contacts(tangential, true, std::make_shared<osns::FrictionContact>(2)),
                       siconos::exception);
  CPPUNIT_ASSERT_THROW(contacts(disk2D(), true, std::make_shared<osns::LCP>()),
                       siconos::exception);
  // solids: no friction, no contact detection
  CPPUNIT_ASSERT_THROW(contacts(cube(true), true, std::make_shared<osns::FrictionContact>(3)),
                       siconos::exception);

  // tables
  checkExplicit(explicitMidpoint());
  checkExplicit(classicalRK4());
  auto implicit = explicitMidpoint(), weights = implicit, instants = implicit, size = implicit,
       order = implicit;
  implicit.a(0, 0) = 0.5;
  weights.b(0) = 0.5;
  instants.c(1) = 1.0;
  size.c.resize(3);
  order.order = 0;
  auto embedded = dormandPrince54(), same = embedded;
  checkExplicit(embedded);
  checkExplicit(fehlberg45());
  embedded.b_embedded(0) += 0.1;
  same.b_embedded = same.b;
  for (const auto& table :
       {implicit, weights, instants, size, order, ButcherTable{}, embedded, same})
    CPPUNIT_ASSERT_THROW(checkExplicit(table), siconos::exception);
}

void TimeSteppingSchemesTest::diagonalSystemsMoreauJean() {
  // LagrangianLinearDiagonalDS stores W^{-1}, LagrangianLinearTIDS the LU factors of W: same
  // scheme, same trajectories (with impacts, one of them between two systems)
  auto diagonal = diagonalSystems(true), dense = diagonalSystems(false);
  setupSimulation(diagonal, Scheme::moreau_jean, 1e-3);
  setupSimulation(dense, Scheme::moreau_jean, 1e-3);
  double error = 0.0;
  int impacts[2] = {0, 0};
  for (int k = 0; k < 900; ++k) {
    SiconosVector states[2];
    int i = 0;
    for (Case* c : {&diagonal, &dense}) {
      c->simulation->advanceToEvent();
      states[i++] = state(*c);
      c->simulation->processEvents();
    }
    error = std::max(error, (states[0] - states[1]).cwiseAbs().maxCoeff());
    for (int j = 0; j < 2; ++j)
      if ((*dense.interactions[static_cast<size_t>(j)]->lambda(1))(0) > 0.0) ++impacts[j];
  }
  std::cout << "\n  diagonal and dense linear systems: difference " << error << ", "
            << impacts[0] << " and " << impacts[1] << " impacts";
  CPPUNIT_ASSERT_MESSAGE("each contact must be active", impacts[0] > 0 && impacts[1] > 0);
  CPPUNIT_ASSERT_MESSAGE("diagonal and dense linear systems", error < 1e-10);
}

void TimeSteppingSchemesTest::impactsNewMarkAlpha() {
  // Oscillator (m = 2, k = 8, omega = 2) with impacts at each half-period:
  // q(t) = e^n |cos(omega t)| after n impacts
  const double omega = 2.0, T = 5.0;
  for (bool linear : {false, true})
    for (double e : {1.0, 0.5}) {
      double errors[2];
      int i = 0;
      for (int n : {500, 1000}) {
        auto c = massOnObstacle(2.0, 8.0, 0.0, e, linear, T, n, false);
        auto ds = std::static_pointer_cast<mod::LagrangianDS>(c.dss[0]);
        double error = 0.0;
        while (c.simulation->hasNextEvent()) {
          c.simulation->advanceToEvent();
          c.simulation->processEvents();
          const double phase = omega * c.simulation->startingTime();
          const double impacts = std::floor(phase / std::numbers::pi + 0.5);
          const double q = std::pow(e, impacts) * std::abs(std::cos(phase));
          error = std::max(error, std::abs(ds->q_read()(0) - q));
        }
        errors[i++] = error;
      }
      std::cout << "\n  NewMarkAlphaOSI, impacts, e = " << e
                << (linear ? ", linear" : ", scleronomous") << " relation: error " << errors[0]
                << ", " << errors[1] << " (h / 2)";
      CPPUNIT_ASSERT_MESSAGE("NewMarkAlphaOSI: impacts", errors[0] < 5e-3);
      CPPUNIT_ASSERT_MESSAGE("NewMarkAlphaOSI: impacts, convergence",
                             errors[1] < 0.6 * errors[0]);
    }
}

void TimeSteppingSchemesTest::restingContactNewMarkAlpha() {
  // Mass falling on the obstacle without restitution: it stays there, with the reaction m g.
  // The gap left by the location of the event (tolerance 1e-9) is amplified by 1 / (beta h^2)
  // in the forces, hence their tolerance.
  const double m = 2.0;
  for (bool linear : {false, true})
    for (bool velocityConstraints : {false, true}) {
      auto c = massOnObstacle(m, 0.0, -m * g, 0.0, linear, 1.0, 200, velocityConstraints);
      auto ds = std::static_pointer_cast<mod::LagrangianDS>(c.dss[0]);
      const double t_impact = std::sqrt(2.0 / g);
      double error = 0.0, error_force = 0.0;
      int resting = 0;
      while (c.simulation->hasNextEvent()) {
        c.simulation->advanceToEvent();
        c.simulation->processEvents();
        const double t = c.simulation->startingTime();
        const bool contact = t > t_impact + 1e-6;
        const double q = contact ? 0.0 : std::max(0.0, 1.0 - 0.5 * g * t * t);
        error = std::max(error, std::abs(ds->q_read()(0) - q));
        if (contact) {
          ++resting;
          error_force = std::max(error_force,
                                 std::abs((*c.interactions[0]->lambda(2))(0) / (m * g) - 1.0));
        }
      }
      std::cout << "\n  NewMarkAlphaOSI, resting contact, constraints at the "
                << (velocityConstraints ? "velocity" : "position") << " level, "
                << (linear ? "linear" : "scleronomous") << " relation: error " << error
                << ", reaction " << error_force;
      CPPUNIT_ASSERT(resting > 100);
      CPPUNIT_ASSERT_MESSAGE("NewMarkAlphaOSI: resting contact", error < 1e-8);
      CPPUNIT_ASSERT_MESSAGE("NewMarkAlphaOSI: reaction at rest", error_force < 1e-3);
    }
}
