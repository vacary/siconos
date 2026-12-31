// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "SolidLinearTIDSTest.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <set>

#include "DruckerPragerPlasticityNSL.hpp"
#include "FEContactDetection3D.hpp"
#include "FEM-MoreauJeanGOSI.hpp"
#include "FEM-Plasticity.hpp"
#include "FENode.hpp"
#include "FemTools.hpp"
#include "FiniteElementModel.hpp"
#include "GlobalFrictionContact.hpp"
#include "Interaction.hpp"
#include "LagrangianLinearTIDS.hpp"
#include "Material.hpp"
#include "MeshUtils.hpp"
#include "MoreauJeanGOSI.hpp"
#include "NewtonEulerDS.hpp"
#include "NewtonImpactFrictionNSL.hpp"
#include "NodeEdge2DR.hpp"
#include "NodeFace3DR.hpp"
#include "NodeRigidEdge2DR.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "SolidLinearTIDS.hpp"
#include "StressLinearTIR.hpp"
#include "TimeDiscretisation.hpp"
#include "TimeStepping.hpp"
#include "VonMisesPlasticityNSL.hpp"
#include "io.hpp"

#define CPPUNIT_ASSERT_NOT_EQUAL(message, alpha, omega) \
  if ((alpha) == (omega)) CPPUNIT_FAIL(message);

// test suite registration
CPPUNIT_TEST_SUITE_REGISTRATION(SolidLinearTIDSTest);

void SolidLinearTIDSTest::setUp() {
  mesh = siconos::mechanics::fem::createMeshFromGMSH2("square_6.msh");
  auto sd = siconos::algebra::io::readDenseMatrix("S.dat");
  double tol = 1e-14;
  S = sd.sparseView(tol);
  B = siconos::algebra::io::readSparseMatrix("B.dat");
}

void SolidLinearTIDSTest::tearDown() {}

// Mass, K, C
void SolidLinearTIDSTest::testBuildSolidLinearTIDS1() {
  std::cout << "--> Test: constructor 1." << std::endl;
  std::map<int, const siconos::mechanics::fem::Material> materials = {{1, mat}};
  siconos::mechanics::fem::SolidLinearTIDS solid{mesh, materials};

  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildSolidLinearTIDS1 : ", solid.dimension() == 10, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildSolidLinearTIDS1 : ", solid.dimension() == 10, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildSolidLinearTIDS1 : ", solid.stressDimension() == 12,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      "testBuildSolidLinearTIDS1 : ", solid.FEModel()->elements().size() == 4, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildSolidLinearTIDS1 : ", solid.stress_read()(0) == 0.0,
                               true);
  // S.dat and B.dat are in Voigt notation; the solid uses the Mandel notation:
  // S_M = T^-1 S_V T^-1, B_M = T^-1 B_V, T = diag(1, 1, sqrt2) per element
  Eigen::VectorXd tinv = Eigen::VectorXd::Ones(solid.stressDimension());
  for (Eigen::Index i = 2; i < tinv.size(); i += 3) tinv(i) = M_SQRT1_2;
  siconos::algebra::SiconosSparseMatrix S_M = tinv.asDiagonal() * S * tinv.asDiagonal();
  siconos::algebra::SiconosSparseMatrix B_M = tinv.asDiagonal() * B;
  auto norm = (solid.elasticityMatrix() - S_M).norm();
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testS : ", norm < 1.0e-16, true);
  norm = (solid.BMatrix() - B_M).norm();
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testB: ", norm < 1.0e-16, true);
  std::cout << "✅ Basic constructor test ended with success." << std::endl;
}

// S = D^{-1} per element for plane strain and plane stress, and K = B^T S^{-1} B
void SolidLinearTIDSTest::testPlaneStressCompliance() {
  std::cout << "--> Test: plane strain / plane stress compliance." << std::endl;
  using siconos::mechanics::fem::AnalysisType2D;
  const double E = 210e9, nu = 0.3;
  for (auto type : {AnalysisType2D::plane_strain, AnalysisType2D::plane_stress}) {
    siconos::mechanics::fem::Material m{7800, E, nu, type, 2.0};
    std::map<int, const siconos::mechanics::fem::Material> materials = {{1, m}};
    siconos::mechanics::fem::SolidLinearTIDS solid{mesh, materials};

    Eigen::Matrix3d D = Eigen::Matrix3d::Zero();
    if (type == AnalysisType2D::plane_strain) {
      double c = E / ((1 + nu) * (1 - 2 * nu));
      D << c * (1 - nu), c * nu, 0, c * nu, c * (1 - nu), 0, 0, 0, c * (1 - 2 * nu) / 2;
    } else {
      double c = E / (1 - nu * nu);
      D << c, c * nu, 0, c * nu, c, 0, 0, 0, c * (1 - nu) / 2;
    }
    Eigen::MatrixXd S_dense(solid.elasticityMatrix());
    // Mandel notation: D_M = T D T, T = diag(1, 1, sqrt2)
    const Eigen::Vector3d T{1.0, 1.0, std::sqrt(2.0)};
    Eigen::Matrix3d Dinv = (T.asDiagonal() * D * T.asDiagonal()).inverse();
    auto nel = static_cast<Eigen::Index>(solid.FEModel()->elements().size());
    double err = 0.0;
    for (Eigen::Index e = 0; e < nel; e++)
      err = std::max(err, (S_dense.block<3, 3>(3 * e, 3 * e) - Dinv).cwiseAbs().maxCoeff());
    CPPUNIT_ASSERT_MESSAGE("S blocks = D^-1", err <= 1e-14 * Dinv.cwiseAbs().maxCoeff());
    // no coupling between elements
    double offdiag = 0.0;
    for (Eigen::Index e = 0; e < nel; e++) S_dense.block<3, 3>(3 * e, 3 * e).setZero();
    offdiag = S_dense.cwiseAbs().maxCoeff();
    CPPUNIT_ASSERT_MESSAGE("S block diagonal", offdiag == 0.0);

    // K (thickness included) = B^T S^{-1} B (B scaled by sqrt(area * thickness))
    siconos::algebra::SiconosSparseMatrix K(solid.dimension(), solid.dimension());
    solid.FEModel()->computeStiffnessMatrix(K, materials);
    Eigen::MatrixXd Bd(solid.BMatrix());
    Eigen::MatrixXd Sinv = Eigen::MatrixXd(solid.elasticityMatrix()).inverse();
    Eigen::MatrixXd K_from_BS = Bd.transpose() * Sinv * Bd;
    double errK = (Eigen::MatrixXd(K) - K_from_BS).cwiseAbs().maxCoeff();
    CPPUNIT_ASSERT_MESSAGE("K = B^T S^-1 B", errK <= 1e-12 * K_from_BS.cwiseAbs().maxCoeff());
  }
  std::cout << "✅ plane strain / plane stress compliance test ended with success."
            << std::endl;
}

// lumped mass = row sums of the consistent mass, total mass = rho * thickness * area
void SolidLinearTIDSTest::testLumpedMass() {
  std::cout << "--> Test: lumped mass." << std::endl;
  using siconos::mechanics::fem::MassType;
  const double rho = 7800, thickness = 2.0;
  siconos::mechanics::fem::Material m{
      rho, 210e9, 0.3, siconos::mechanics::fem::AnalysisType2D::plane_stress, thickness};
  std::map<int, const siconos::mechanics::fem::Material> materials = {{1, m}};
  siconos::mechanics::fem::SolidLinearTIDS solid{mesh, materials, MassType::lumped};
  auto fem = solid.FEModel();
  auto n = solid.dimension();
  siconos::algebra::SiconosSparseMatrix Mc(n, n), Ml(n, n);
  fem->computeMassMatrix(Mc, materials);
  fem->computeMassMatrix(Ml, materials, MassType::lumped);
  Eigen::MatrixXd Mcd(Mc), Mld(Ml);
  Eigen::VectorXd rowsum = Mcd.rowwise().sum();
  double scale = rowsum.cwiseAbs().maxCoeff();
  CPPUNIT_ASSERT_MESSAGE("lumped diagonal = row sums",
                         (Mld.diagonal() - rowsum).cwiseAbs().maxCoeff() <= 1e-14 * scale);
  Mld.diagonal().setZero();
  CPPUNIT_ASSERT_MESSAGE("lumped mass diagonal", Mld.cwiseAbs().maxCoeff() == 0.0);
  // the DS uses the lumped mass
  Eigen::MatrixXd Mds(solid.mass());
  CPPUNIT_ASSERT_MESSAGE("DS lumped mass",
                         (Mds.diagonal() - rowsum).cwiseAbs().maxCoeff() <= 1e-14 * scale);
  // total mass (2 dofs per node): 2 rho thickness area, area from the B scaling sum
  double area = 0.0;
  for (auto& fe : fem->elements()) {
    const auto& nd = fe->nodes();
    area += 0.5 * std::abs((nd[1]->x() - nd[0]->x()) * (nd[2]->y() - nd[0]->y()) -
                           (nd[2]->x() - nd[0]->x()) * (nd[1]->y() - nd[0]->y()));
  }
  double total = rowsum.sum();
  CPPUNIT_ASSERT_MESSAGE("total mass",
                         std::abs(total - 2 * rho * thickness * area) <= 1e-12 * total);
  std::cout << "✅ lumped mass test ended with success." << std::endl;
}

// Plane stress uniaxial tension of square_6.msh (left edge: u_x = 0, right edge: v_x = v)
// with Von Mises plasticity solved by fem::nonsmooth_formulations::Plasticity. With T3
// elements the uniform uniaxial state is exact: sigma_xx = E eps while elastic, then
// sigma_xx = sigma_y in every element, sigma_yy = sigma_xy = 0.
// Run with C stored densely and as a column block (StressLinearTIR::element): same stresses.
void SolidLinearTIDSTest::testVonMisesTension() {
  std::cout << "--> Test: Von Mises uniaxial tension." << std::endl;
  const double h = 1e-6;
  const std::vector<double> constant(20, h);
  auto dense = vonMisesTension(false, constant);
  auto block = vonMisesTension(true, constant);
  double diff = (dense - block).lpNorm<Eigen::Infinity>() / dense.lpNorm<Eigen::Infinity>();
  std::cout << "dense / column block C: max relative difference of the stresses " << diff
            << std::endl;
  CPPUNIT_ASSERT_MESSAGE("dense and column block C", diff <= 1e-14);
  // Variable time step: h changes in the elastic range, then with plastic flow. W, H and the
  // condensation of the plasticity problem depend on h.
  std::vector<double> variable(6, h);
  variable.insert(variable.end(), 8, h / 2);  // yield at the end of these steps
  variable.insert(variable.end(), 4, h);
  variable.insert(variable.end(), 3, 2 * h);
  auto uneven = vonMisesTension(true, variable);
  diff = (uneven - block).lpNorm<Eigen::Infinity>() / block.lpNorm<Eigen::Infinity>();
  std::cout << "constant / variable step: max relative difference of the final stresses "
            << diff << std::endl;
  CPPUNIT_ASSERT_MESSAGE("constant and variable steps", diff <= 1e-6);
  // rejected steps: the stress and the plastic strain are put back
  auto rejected = vonMisesTension(true, constant, true);
  diff = (rejected - block).lpNorm<Eigen::Infinity>() / block.lpNorm<Eigen::Infinity>();
  std::cout << "rejected steps: max relative difference of the final stresses " << diff
            << std::endl;
  CPPUNIT_ASSERT_MESSAGE("rejected steps", diff <= 1e-9);
}

Eigen::VectorXd SolidLinearTIDSTest::vonMisesTension(bool column_block,
                                                     const std::vector<double>& steps,
                                                     bool reject) {
  using namespace siconos::mechanics::fem;
  const double E = 210e3, nu = 0.3, rho = 7.8e-9, sigma_y = 210., v = 100.;
  // yield at eps = sigma_y / E = 1e-3
  const double t_yield = 1e-3 / v;
  std::vector<double> tk{0.};
  for (double h : steps) tk.push_back(tk.back() + h);
  const double t_end = tk.back();
  // the events manager looks two steps ahead
  for (int i = 0; i < 2; ++i) tk.push_back(tk.back() + steps.back());
  const bool constant = std::ranges::all_of(steps, [&](double h) { return h == steps[0]; });
  std::map<int, const Material> materials = {
      {1, Material(rho, E, nu, AnalysisType2D::plane_stress)}};
  auto solid = std::make_shared<SolidLinearTIDS>(mesh, materials, MassType::lumped);
  solid->applyDirichletBoundaryConditions(2, {0});
  solid->applyDirichletBoundaryConditions(3, {0}, v);
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., t_end);
  nsds->insertDynamicalSystem(solid);
  auto nslaw = std::make_shared<siconos::modeling::VonMisesPlasticityNSL>(sigma_y);
  auto nel = solid->FEModel()->elements().size();
  std::vector<siconos::algebra::SiconosMatrix> C(column_block ? 0 : nel);
  for (size_t e = 0; e < nel; e++) {
    std::shared_ptr<StressLinearTIR> relation;
    if (column_block) {
      relation = StressLinearTIR::element(*solid, e);
    } else {
      C[e] = solid->elementStressSelection(e);
      relation = std::make_shared<StressLinearTIR>(C[e]);
    }
    nsds->link(std::make_shared<siconos::modeling::Interaction>(nslaw, relation), solid);
  }
  auto osi = std::make_shared<integrators::MoreauJeanGOSI>(1.0);
  auto td = constant ? std::make_shared<siconos::simulation::TimeDiscretisation>(0., steps[0])
                     : std::make_shared<siconos::simulation::TimeDiscretisation>(tk);
  auto osnspb = std::make_shared<nonsmooth_formulations::Plasticity>();
  osnspb->numericsSolverOptions()->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  osnspb->numericsSolverOptions()->iparam[SICONOS_IPARAM_MAX_ITER] = 100000;
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);

  // The prescribed velocity jumps from 0 to v at the first step, and the yield starts at
  // t_yield: the inertia gives transients (relative error ~1e-3) that decay in 3 steps.
  auto sigma = solid->stress_read();
  size_t k = 0, k_yield = 0;  // last elastic step
  double max_err = 0.0, max_err_transient = 0.0, max_vm = 0.0;
  while (s->hasNextEvent()) {
    if (reject) {
      s->setNextTimeStep(2 * steps[k]);
      s->computeOneStep();
      s->rejectStep(steps[k]);
    }
    s->computeOneStep();
    k++;
    if (tk[k] < t_yield * (1. + 1e-10)) k_yield = k;
    double sxx_expected = std::min(E * v * tk[k], sigma_y);  // length 1
    double step_err = 0.0;
    for (size_t e = 0; e < nel; e++) {
      Eigen::Vector3d se = sigma.segment<3>(3 * e) / solid->elementStressScaling(e);
      step_err = std::max(step_err, std::abs(se(0) - sxx_expected) / sigma_y);
      step_err = std::max(step_err, std::max(std::abs(se(1)), std::abs(se(2))) / sigma_y);
      // Mandel notation: se(2) = sqrt2 sxy
      double vm =
          std::sqrt(se(0) * se(0) + se(1) * se(1) - se(0) * se(1) + 1.5 * se(2) * se(2));
      max_vm = std::max(max_vm, vm / sigma_y);
    }
    bool transient = (k <= 3) || (k > k_yield && k <= k_yield + 3);
    (transient ? max_err_transient : max_err) =
        std::max(transient ? max_err_transient : max_err, step_err);
    s->nextStep();
  }
  std::cout << "max relative error on the stresses: " << max_err
            << " (transients: " << max_err_transient << "), max VM / sigma_y: " << max_vm
            << std::endl;
  CPPUNIT_ASSERT_MESSAGE("uniaxial Von Mises tension", max_err <= 1e-6);
  CPPUNIT_ASSERT_MESSAGE("uniaxial Von Mises tension, transients", max_err_transient <= 1e-3);
  CPPUNIT_ASSERT_MESSAGE("yield condition", max_vm <= 1.0 + 1e-10);
  std::cout << "✅ Von Mises uniaxial tension test ended with success (C "
            << (column_block ? "column block" : "dense") << ")." << std::endl;
  return Eigen::VectorXd(sigma);
}

// DruckerPragerPlasticityNSL::mohrCoulombPlaneStrain: the cone ||sigma_T|| <= eta sigma_N + c'
// of the numerics (sigma_N = -(sxx + syy)/sqrt2, sigma_T = ((sxx - syy)/sqrt2, sqrt2 sxy)) is
// the Mohr-Coulomb criterion R <= -p sin(phi) + c cos(phi) of the plane
void SolidLinearTIDSTest::testDruckerPragerLaw() {
  std::cout << "--> Test: Drucker-Prager / Mohr-Coulomb law." << std::endl;
  const double c = 2e3, phi = 0.4363323129985824, psi = 0.17453292519943295;
  auto law =
      siconos::modeling::DruckerPragerPlasticityNSL::mohrCoulombPlaneStrain(c, phi, psi);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(std::sin(phi), law->eta(), 1e-15);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(std::sin(phi) - std::sin(psi), law->theta(), 1e-15);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(std::sqrt(2.0) * c * std::cos(phi), law->cohesion(), 1e-9);
  // random stresses: both criteria give the same yield function up to the factor sqrt2
  for (int k = 0; k < 100; k++) {
    double sxx = 5e3 * std::sin(1.0 + 3 * k), syy = 5e3 * std::cos(2.0 + 5 * k),
           sxy = 3e3 * std::sin(0.5 + 7 * k);
    double sN = -(sxx + syy) / std::sqrt(2.0);
    double sT = std::hypot((sxx - syy) / std::sqrt(2.0), std::sqrt(2.0) * sxy);
    double f_cone = sT - law->eta() * sN - law->cohesion();
    double p = 0.5 * (sxx + syy), R = std::hypot(0.5 * (sxx - syy), sxy);
    double f_mc = R + p * std::sin(phi) - c * std::cos(phi);
    CPPUNIT_ASSERT_DOUBLES_EQUAL(std::sqrt(2.0) * f_mc, f_cone, 1e-9 * c);
  }
  std::cout << "✅ Drucker-Prager / Mohr-Coulomb law test ended with success." << std::endl;
}

namespace {
// dense H of a relation that gives its contact matrix by columns (contactMatrixColumns)
siconos::algebra::SiconosMatrix denseContactMatrix(const siconos::modeling::LagrangianR& r,
                                                   siconos::algebra::Index rows,
                                                   siconos::algebra::Index cols) {
  const std::vector<siconos::algebra::Index>* columns = nullptr;
  auto C = r.contactMatrixColumns(columns);
  CPPUNIT_ASSERT_MESSAGE("column form of H", C && !r.hasContactMatrix());
  siconos::algebra::SiconosMatrix H = siconos::algebra::SiconosMatrix::Zero(rows, cols);
  for (std::size_t j = 0; j < columns->size(); j++) H.col((*columns)[j]) += C->col(j);
  return H;
}
}  // namespace

// NodeRigidEdge2DR between node 3 (1, 1) of square_6.msh (displaced) and an edge of a
// translated and rotated rigid body: y = (g, s) against the position of the node in the
// body frame, the normal row of H against finite differences of g (solid and body dofs),
// the tangent row against the relative velocity of the node and of the material point of
// the body at the contact point.
void SolidLinearTIDSTest::testNodeRigidEdgeRelation() {
  std::cout << "--> Test: NodeRigidEdge2DR." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector2 = siconos::algebra::SiconosVector2;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid = std::make_shared<SolidLinearTIDS>(mesh, materials);
  auto n = solid->dimension();
  for (siconos::algebra::Index i = 0; i < n; i++) (*solid->q())(i) = 1e-2 * std::sin(i + 1.);
  siconos::algebra::SiconosVector qb(3), vb(3);
  qb << 0.3, 1.2, 0.4;
  vb << 0.7, -0.3, 1.1;
  auto body = std::make_shared<siconos::modeling::LagrangianLinearTIDS>(
      qb, vb, siconos::algebra::SiconosDenseMatrix::Identity(3, 3), siconos::algebra::copy_t);
  auto node = solid->FEModel()->nodes()[2];
  const Vector2 a(-0.5, -0.1), b(1.5, 0.2);
  auto relation = std::make_shared<NodeRigidEdge2DR>(node, a, b);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 2);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
  inter->setHas2Bodies(true);
  inter->setDSSizes(n + 3);
  inter->initialize_read_access_to_ds_variables(*solid, *body);

  siconos::algebra::BlockVector q(2);
  q.setVectorPtr(0, solid->q());
  q.setVectorPtr(1, body->q());
  siconos::algebra::SiconosVector y(2);
  relation->computeh(q, y);
  relation->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix H = denseContactMatrix(*relation, 2, n + 3);

  // node in the body frame: p = R^T (P - x_b); the edge in the body frame
  auto dofs = node->global_dof_index();
  Vector2 P(node->x() + (*solid->q())(dofs[0]), node->y() + (*solid->q())(dofs[1]));
  Eigen::Matrix2d R;
  R << std::cos(qb(2)), -std::sin(qb(2)), std::sin(qb(2)), std::cos(qb(2));
  Vector2 p = R.transpose() * (P - Vector2(qb(0), qb(1)));
  Vector2 t0 = (b - a).normalized(), n0(t0.y(), -t0.x());
  double err_y = std::max(std::abs(y(0) - n0.dot(p - a)), std::abs(y(1) - t0.dot(p - a)));

  // H_N: gradient of g
  double err_hn = 0., eps = 1e-6;
  auto gap = [&](siconos::algebra::Index j, double d) {
    auto& v = j < n ? *solid->q() : *body->q();
    auto k = j < n ? j : j - n;
    v(k) += d;
    siconos::algebra::SiconosVector yy(2);
    relation->computeh(q, yy);
    v(k) -= d;
    return yy(0);
  };
  for (siconos::algebra::Index j = 0; j < n + 3; j++)
    err_hn = std::max(err_hn, std::abs((gap(j, eps) - gap(j, -eps)) / (2 * eps) - H(0, j)));

  // H_T: t . (v_P - v_b - omega k x r), r = C - x_b, with a velocity of the solid
  siconos::algebra::SiconosVector v(n + 3);
  for (siconos::algebra::Index i = 0; i < n; i++) v(i) = std::cos(3. * i);
  v.tail(3) = vb;
  relation->computeh(q, y);
  Vector2 vP(v(dofs[0]), v(dofs[1]));
  Vector2 r = relation->contactPoint() - Vector2(qb(0), qb(1));
  Vector2 vC = Vector2(vb(0), vb(1)) + vb(2) * Vector2(-r.y(), r.x());
  double err_ht = std::abs(H.row(1).dot(v) - relation->tangent().dot(vP - vC));
  double err_hn_v = std::abs(H.row(0).dot(v) - relation->nc().dot(vP - vC));
  std::cout << "errors: y " << err_y << ", H_N (finite differences) " << err_hn << ", H_N v "
            << err_hn_v << ", H_T v " << err_ht << std::endl;
  CPPUNIT_ASSERT_MESSAGE("NodeRigidEdge2DR: y", err_y < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeRigidEdge2DR: H_N", err_hn < 1e-8);
  CPPUNIT_ASSERT_MESSAGE("NodeRigidEdge2DR: H_N v", err_hn_v < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeRigidEdge2DR: H_T v", err_ht < 1e-14);
  std::cout << "✅ NodeRigidEdge2DR test ended with success." << std::endl;
}

// RigidEdgeContactDetection: a rigid rectangle (body frame [-0.5, 0.5] x [0, 0.2],
// counterclockwise) above the square_6.msh square [0, 1]^2, activation distance 0.05.
// Its bottom edge covers the top nodes 3 (1, 1) and 4 (0, 1), then only node 3 when the
// body moves right, then none when it is lifted; a rotated body changes the gap of node 3.
void SolidLinearTIDSTest::testRigidEdgeContactDetection() {
  std::cout << "--> Test: RigidEdgeContactDetection." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector2 = siconos::algebra::SiconosVector2;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid = std::make_shared<SolidLinearTIDS>(mesh, materials);
  siconos::algebra::SiconosVector qb(3), vb = siconos::algebra::SiconosVector::Zero(3);
  qb << 0.5, 1.01, 0.;
  auto body = std::make_shared<siconos::modeling::LagrangianLinearTIDS>(
      qb, vb, siconos::algebra::SiconosDenseMatrix::Identity(3, 3), siconos::algebra::copy_t);
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 1.);
  nsds->insertDynamicalSystem(solid);
  nsds->insertDynamicalSystem(body);
  auto osi = std::make_shared<integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., 1e-3);
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(2);
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 2);
  std::vector<std::shared_ptr<FENode>> nodes(solid->FEModel()->nodes().begin(),
                                             solid->FEModel()->nodes().end());
  std::vector<Vector2> rectangle = {Vector2(-0.5, 0.), Vector2(0.5, 0.), Vector2(0.5, 0.2),
                                    Vector2(-0.5, 0.2)};
  auto detection = std::make_shared<RigidEdgeContactDetection>(solid);
  detection->addObstacle(nodes, rectangle, true, body, nslaw, 0.05, 1e-12);
  auto contact_nodes = [&]() {
    std::set<std::pair<double, double>> xy;
    for (const auto& [k, c] : detection->contacts()) xy.insert({c.node->x(), c.node->y()});
    return xy;
  };
  using XY = std::set<std::pair<double, double>>;
  detection->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("two top nodes", (contact_nodes() == XY{{0., 1.}, {1., 1.}}));
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(2), nsds->getNumberOfInteractions());
  (*body->q())(0) = 1.2;  // bottom edge on [0.7, 1.7]
  detection->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("node (1, 1)", (contact_nodes() == XY{{1., 1.}}));
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(1), nsds->getNumberOfInteractions());
  // rotation about the body origin: node 3 at x - x_b = -0.2 in the bottom edge frame
  double theta = 0.05;
  (*body->q())(2) = theta;
  detection->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("node (1, 1), rotated", (contact_nodes() == XY{{1., 1.}}));
  auto relation = std::static_pointer_cast<NodeRigidEdge2DR>(
      detection->contacts().begin()->second.interaction->relation());
  siconos::algebra::BlockVector q(2);
  q.setVectorPtr(0, solid->q());
  q.setVectorPtr(1, body->q());
  siconos::algebra::SiconosVector y(2);
  relation->computeh(q, y);
  // node in the body frame: p = R^T (P - x_b), gap below the bottom edge = -p_y
  double py = -std::sin(theta) * (1. - 1.2) + std::cos(theta) * (1. - 1.01);
  std::cout << "gap of node (1, 1), rotated body: " << y(0) << " (expected " << -py << ")"
            << std::endl;
  CPPUNIT_ASSERT_MESSAGE("gap, rotated body", std::abs(y(0) + py) < 1e-15);
  (*body->q())(1) = 1.1;  // lifted: gap ~0.08 > 0.05
  detection->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("no contact", contact_nodes().empty());
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(0), nsds->getNumberOfInteractions());
  std::cout << "✅ RigidEdgeContactDetection test ended with success." << std::endl;
}

namespace {
// node of a solid at the reference position (x, y)
std::shared_ptr<siconos::mechanics::fem::FENode> nodeAt(
    siconos::mechanics::fem::FiniteElementLinearTIDS& solid, double x, double y) {
  for (const auto& nd : solid.FEModel()->nodes())
    if (std::abs(nd->x() - x) < 1e-12 && std::abs(nd->y() - y) < 1e-12) return nd;
  return nullptr;
}
}  // namespace

// NodeEdge2DR in two_squares.msh (squares [0, 1]^2 and [0, 1] x [1.01, 2.01], one solid,
// displaced): node (1, 1) of the lower square against the bottom edge (0, 1.01) -> (1, 1.01)
// of the upper one. y = (g, s) against a direct computation, the normal row of H against
// finite differences of g, the tangent row against the relative velocity of the node and of
// the point of the edge at the projection; the columns of the previous edge are cleared
// when the edge changes.
void SolidLinearTIDSTest::testNodeEdgeRelation() {
  std::cout << "--> Test: NodeEdge2DR." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector2 = siconos::algebra::SiconosVector2;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid =
      std::make_shared<SolidLinearTIDS>(createMeshFromGMSH2("two_squares.msh"), materials);
  auto n = solid->dimension();
  for (siconos::algebra::Index i = 0; i < n; i++) (*solid->q())(i) = 1e-2 * std::sin(i + 1.);
  auto P = nodeAt(*solid, 1., 1.), A = nodeAt(*solid, 0., 1.01), B = nodeAt(*solid, 1., 1.01);
  CPPUNIT_ASSERT(P && A && B);
  auto relation = std::make_shared<NodeEdge2DR>(P, A, B);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 2);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
  inter->setDSSizes(n);
  inter->initialize_read_access_to_ds_variables(*solid, *solid);

  siconos::algebra::BlockVector q(1);
  q.setVectorPtr(0, solid->q());
  siconos::algebra::SiconosVector y(2);
  relation->computeh(q, y);
  relation->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix H = denseContactMatrix(*relation, 2, n);

  const auto& u = *solid->q();
  auto pos = [&](const FENode& nd) {
    auto d = nd.global_dof_index();
    return Vector2(nd.x() + u(d[0]), nd.y() + u(d[1]));
  };
  Vector2 t = (pos(*B) - pos(*A)).normalized(), nn(t.y(), -t.x());
  double err_y = std::max(std::abs(y(0) - nn.dot(pos(*P) - pos(*A))),
                          std::abs(y(1) - t.dot(pos(*P) - pos(*A))));

  double err_hn = 0., eps = 1e-6;
  auto gap = [&](siconos::algebra::Index j, double d) {
    (*solid->q())(j) += d;
    siconos::algebra::SiconosVector yy(2);
    relation->computeh(q, yy);
    (*solid->q())(j) -= d;
    return yy(0);
  };
  for (siconos::algebra::Index j = 0; j < n; j++)
    err_hn = std::max(err_hn, std::abs((gap(j, eps) - gap(j, -eps)) / (2 * eps) - H(0, j)));

  siconos::algebra::SiconosVector v(n);
  for (siconos::algebra::Index i = 0; i < n; i++) v(i) = std::cos(3. * i);
  relation->computeh(q, y);
  auto vel = [&](const FENode& nd) {
    auto d = nd.global_dof_index();
    return Vector2(v(d[0]), v(d[1]));
  };
  double xi = relation->abscissa() / relation->length();
  Vector2 dv = vel(*P) - (1. - xi) * vel(*A) - xi * vel(*B);
  double err_ht = std::abs(H.row(1).dot(v) - relation->tangent().dot(dv));
  double err_hn_v = std::abs(H.row(0).dot(v) - relation->nc().dot(dv));

  // other edge (upper square, left side (0, 2.01) -> (0, 1.01)): no entry left at B
  auto C = nodeAt(*solid, 0., 2.01);
  relation->setEdge(C, A);
  relation->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix H2 = denseContactMatrix(*relation, 2, n);
  auto dB = B->global_dof_index();
  double stale = std::max(std::abs(H2(0, dB[0])), std::abs(H2(1, dB[1])));
  std::cout << "errors: y " << err_y << ", H_N (finite differences) " << err_hn << ", H_N v "
            << err_hn_v << ", H_T v " << err_ht << ", stale entries " << stale << std::endl;
  CPPUNIT_ASSERT_MESSAGE("NodeEdge2DR: y", err_y < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeEdge2DR: H_N", err_hn < 1e-8);
  CPPUNIT_ASSERT_MESSAGE("NodeEdge2DR: H_N v", err_hn_v < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeEdge2DR: H_T v", err_ht < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeEdge2DR: stale entries", stale == 0.);
  std::cout << "✅ NodeEdge2DR test ended with success." << std::endl;
}

// FEContactDetection on two_squares.msh: two bodies (lower: 0, upper: 1). One pass: the top
// corners of the lower square against the bottom edge of the upper one (not its vertical
// sides); two passes: also the bottom corners of the upper square; the upper square moved
// right by 0.6: only the corner (1, 1) in one pass; lifted: no contact.
void SolidLinearTIDSTest::testFEContactDetection() {
  std::cout << "--> Test: FEContactDetection." << std::endl;
  using namespace siconos::mechanics::fem;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid =
      std::make_shared<SolidLinearTIDS>(createMeshFromGMSH2("two_squares.msh"), materials);
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 1.);
  nsds->insertDynamicalSystem(solid);
  auto osi = std::make_shared<integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., 1e-3);
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(2);
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 2);

  using XY = std::set<std::pair<double, double>>;
  auto contacts = [](const FEContactDetection& d) {
    XY xy;
    for (const auto& [k, c] : d.feContacts()) xy.insert({c.node->x(), c.node->y()});
    return xy;
  };
  auto one = std::make_shared<FEContactDetection>(solid, nslaw, 0.05, 1e-12);
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(2), one->bodies().size());
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(4), one->bodies()[0].edges.size());
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(4), one->bodies()[1].nodes.size());
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(1), one->bodyOf(nodeAt(*solid, 1., 2.01)));
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(0), one->bodyOf(nodeAt(*solid, 0.5, 0.5)));
  one->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("one pass", (contacts(*one) == XY{{0., 1.}, {1., 1.}}));
  for (const auto& [k, c] : one->feContacts()) {
    auto r = std::static_pointer_cast<NodeEdge2DR>(c.interaction->relation());
    siconos::algebra::BlockVector q(1);
    q.setVectorPtr(0, solid->q());
    siconos::algebra::SiconosVector y(2);
    r->computeh(q, y);
    CPPUNIT_ASSERT_MESSAGE(
        "bottom edge of the upper square",
        std::abs(r->nc().y() + 1.) < 1e-14 && std::abs(y(0) - 0.01) < 1e-14);
  }
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(2), nsds->getNumberOfInteractions());

  // upper square moved right by 0.6
  for (const auto& nd : one->bodies()[1].nodes) (*solid->q())(nd->global_dof_index()[0]) = 0.6;
  (*solid->q())(nodeAt(*solid, 0.5, 1.51)->global_dof_index()[0]) = 0.6;
  one->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("moved right", (contacts(*one) == XY{{1., 1.}}));
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(1), nsds->getNumberOfInteractions());
  // lifted by 0.1: gap 0.11 > 0.05
  for (const auto& nd : solid->FEModel()->nodes())
    if (one->bodyOf(nd) == 1 || nd->y() > 1.2) (*solid->q())(nd->global_dof_index()[1]) = 0.1;
  one->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("lifted", contacts(*one).empty());
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(0), nsds->getNumberOfInteractions());

  // two passes, back to the reference configuration
  solid->q()->setZero();
  auto two = std::make_shared<FEContactDetection>(solid, nslaw, 0.05, 1e-12, true);
  two->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("two passes",
                         (contacts(*two) == XY{{0., 1.}, {1., 1.}, {0., 1.01}, {1., 1.01}}));
  std::cout << "✅ FEContactDetection test ended with success." << std::endl;
}

// two_squares.msh under gravity on a fixed floor at y = -0.01 (FEContactDetection with a
// rigid obstacle), MoreauJeanGOSI: the squares fall, land and come to rest. At the end the
// velocities are small, the contact gaps are closed (no penetration beyond a small
// tolerance), and the normal forces between the squares carry the weight of the upper one.
// The two contacts are at the corners (corner on corner): the edge tolerance (5% of the
// edge) keeps them while the corners bulge out under the impact.
void SolidLinearTIDSTest::testTwoBodiesAtRest() {
  std::cout << "--> Test: two bodies at rest (FEContactDetection, MoreauJeanGOSI)."
            << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector2 = siconos::algebra::SiconosVector2;
  Material soft{1000., 1e8, 0.3};
  std::map<int, const Material> materials = {{1, soft}};
  auto solid = std::make_shared<FiniteElementLinearTIDS>(
      createMeshFromGMSH2("two_squares.msh"), materials);
  siconos::algebra::SiconosVector g(2);
  g << 0., -9.81;
  solid->applyGravity(g);
  double h = 1e-3, T = 0.5, T_mean = 0.1;
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., T);
  nsds->insertDynamicalSystem(solid);
  auto osi = std::make_shared<siconos::integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., h);
  // a 2D solver: the default solver of GlobalFrictionContact is a 3D one
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(
      2, SICONOS_GLOBAL_FRICTION_2D_NSN_AC);
  osnspb->numericsSolverOptions()->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.5, 2);
  auto detection = std::make_shared<FEContactDetection>(solid, nslaw, 0.02, 0.05);
  std::vector<std::shared_ptr<FENode>> lower(detection->bodies()[0].nodes);
  std::vector<Vector2> floor = {Vector2(2., -0.01), Vector2(-1., -0.01)};
  detection->addObstacle(lower, floor, false, nullptr, nslaw, 0.02, 1e-9);
  s->insertInteractionManager(detection);
  // normal force between the squares, mean over the last T_mean
  double fn = 0.;
  int n_mean = 0;
  while (s->hasNextEvent()) {
    s->computeOneStep();
    if (s->nextTime() > T - T_mean + 1e-12) {
      for (const auto& [k, c] : detection->feContacts())
        fn += (*c.interaction->lambda(1))(0) / h;
      n_mean++;
    }
    s->nextStep();
  }
  fn /= n_mean;
  double vmax = solid->velocity()->cwiseAbs().maxCoeff();
  double gmin = std::numeric_limits<double>::infinity();
  siconos::algebra::BlockVector q(1);
  q.setVectorPtr(0, solid->q());
  for (const auto& [k, c] : detection->feContacts()) {
    auto r = std::static_pointer_cast<NodeEdge2DR>(c.interaction->relation());
    siconos::algebra::SiconosVector y(2);
    r->computeh(q, y);
    gmin = std::min(gmin, y(0));
  }
  double weight = 1000. * 1. * 9.81;  // upper square, unit thickness
  std::cout << "contacts between the squares: " << detection->feContacts().size()
            << ", with the floor: " << detection->contacts().size() << ", max |v| " << vmax
            << ", min gap " << gmin << ", mean normal force " << fn << " (weight " << weight
            << ")" << std::endl;
  CPPUNIT_ASSERT_MESSAGE("contacts between the squares", detection->feContacts().size() >= 2);
  CPPUNIT_ASSERT_MESSAGE("at rest", vmax < 1e-2);
  CPPUNIT_ASSERT_MESSAGE("no penetration", gmin > -1e-4);
  CPPUNIT_ASSERT_MESSAGE("weight of the upper square", std::abs(fn - weight) < 1e-2 * weight);
  std::cout << "✅ Two bodies at rest test ended with success." << std::endl;
}

namespace {
// node of a solid at the reference position (x, y, z)
std::shared_ptr<siconos::mechanics::fem::FENode> nodeAt3(
    siconos::mechanics::fem::FiniteElementLinearTIDS& solid, double x, double y, double z) {
  for (const auto& nd : solid.FEModel()->nodes())
    if (std::abs(nd->x() - x) < 1e-12 && std::abs(nd->y() - y) < 1e-12 &&
        std::abs(nd->z() - z) < 1e-12)
      return nd;
  return nullptr;
}
}  // namespace

// NodeFace3DR in two_cubes.msh (cubes [0, 1]^3 and [0, 1]^2 x [1.01, 2.01], one solid,
// displaced): corner (1, 1, 1) of the lower cube against a face of the bottom of the upper
// one (from FEContactDetection3D). y against a direct computation, the normal row of H
// against finite differences of g, the tangent rows against the relative velocity of the
// node and of the point of the face at the projection; the columns of the previous face are
// gone when the face changes. NodePlane3DR: gap and H of a node against an inclined plane.
void SolidLinearTIDSTest::testNodeFace3DRelation() {
  std::cout << "--> Test: NodeFace3DR." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid = std::make_shared<FiniteElementLinearTIDS>(createMeshFromGMSH2("two_cubes.msh"),
                                                         materials);
  auto n = solid->dimension();
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 3);
  FEContactDetection3D detection(solid, nslaw, 0.05);
  // two faces of the bottom of the upper cube (outward normal -z)
  std::vector<FEContactDetection3D::Face> bottom;
  for (const auto& f : detection.bodies()[1].faces)
    if (std::abs(f[0]->z() - 1.01) + std::abs(f[1]->z() - 1.01) + std::abs(f[2]->z() - 1.01) <
        1e-12)
      bottom.push_back(f);
  CPPUNIT_ASSERT(bottom.size() >= 2);
  for (siconos::algebra::Index i = 0; i < n; i++) (*solid->q())(i) = 1e-2 * std::sin(i + 1.);
  auto P = nodeAt3(*solid, 1., 1., 1.);
  CPPUNIT_ASSERT(P);
  auto relation = std::make_shared<NodeFace3DR>(P, bottom[0][0], bottom[0][1], bottom[0][2]);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
  inter->setDSSizes(n);
  inter->initialize_read_access_to_ds_variables(*solid, *solid);

  siconos::algebra::BlockVector q(1);
  q.setVectorPtr(0, solid->q());
  siconos::algebra::SiconosVector y(3);
  relation->computeh(q, y);
  relation->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix H = denseContactMatrix(*relation, 3, n);

  const auto& u = *solid->q();
  auto pos = [&](const FENode& nd) {
    auto d = nd.global_dof_index();
    return Vector3(nd.x() + u(d[0]), nd.y() + u(d[1]), nd.z() + u(d[2]));
  };
  Vector3 A = pos(*bottom[0][0]), e1 = pos(*bottom[0][1]) - A, e2 = pos(*bottom[0][2]) - A;
  Vector3 nn = e1.cross(e2).normalized(), t1 = e1.normalized(), t2 = nn.cross(t1);
  Vector3 d = pos(*P) - A;
  double err_y = std::max(
      {std::abs(y(0) - nn.dot(d)), std::abs(y(1) - t1.dot(d)), std::abs(y(2) - t2.dot(d))});
  double err_normal = std::abs(nn.z() + 1.);

  double err_hn = 0., eps = 1e-6;
  auto gap = [&](siconos::algebra::Index j, double dd) {
    (*solid->q())(j) += dd;
    siconos::algebra::SiconosVector yy(3);
    relation->computeh(q, yy);
    (*solid->q())(j) -= dd;
    return yy(0);
  };
  for (siconos::algebra::Index j = 0; j < n; j++)
    err_hn = std::max(err_hn, std::abs((gap(j, eps) - gap(j, -eps)) / (2 * eps) - H(0, j)));

  siconos::algebra::SiconosVector v(n);
  for (siconos::algebra::Index i = 0; i < n; i++) v(i) = std::cos(3. * i);
  relation->computeh(q, y);
  auto vel = [&](const FENode& nd) {
    auto dd = nd.global_dof_index();
    return Vector3(v(dd[0]), v(dd[1]), v(dd[2]));
  };
  const auto& lam = relation->barycentric();
  Vector3 dv = vel(*P) - lam(0) * vel(*bottom[0][0]) - lam(1) * vel(*bottom[0][1]) -
               lam(2) * vel(*bottom[0][2]);
  double err_hv = std::max({std::abs(H.row(0).dot(v) - relation->nc().dot(dv)),
                            std::abs(H.row(1).dot(v) - relation->tangent1().dot(dv)),
                            std::abs(H.row(2).dot(v) - relation->tangent2().dot(dv))});
  double err_bary =
      (lam(0) * A + lam(1) * (A + e1) + lam(2) * (A + e2) - relation->contactPoint()).norm();

  // other face: no entry left at the vertices of the first one that are not in the second
  relation->setFace(bottom[1][0], bottom[1][1], bottom[1][2]);
  relation->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix H2 = denseContactMatrix(*relation, 3, n);
  double stale = 0.;
  for (const auto& a : bottom[0])
    if (std::find(bottom[1].begin(), bottom[1].end(), a) == bottom[1].end())
      for (auto j : a->global_dof_index())
        stale = std::max(stale, H2.col(j).cwiseAbs().maxCoeff());

  // NodePlane3DR: plane through (0, 0, -0.1), normal (0.1, 0.2, 1)
  Vector3 O(0., 0., -0.1), np = Vector3(0.1, 0.2, 1.).normalized();
  auto plane = std::make_shared<NodePlane3DR>(P, O, np);
  auto inter_p = std::make_shared<siconos::modeling::Interaction>(nslaw, plane);
  inter_p->setDSSizes(n);
  inter_p->initialize_read_access_to_ds_variables(*solid, *solid);
  plane->computeh(q, y);
  plane->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix Hp = denseContactMatrix(*plane, 3, n);
  siconos::algebra::SiconosMatrix frame(3, 3);
  for (int r = 0; r < 3; r++)
    for (int c = 0; c < 3; c++) frame(r, c) = Hp(r, P->global_dof_index()[c]);
  double err_plane =
      std::max({std::abs(y(0) - np.dot(pos(*P) - O)), (frame.row(0).transpose() - np).norm(),
                (frame * frame.transpose() - siconos::algebra::SiconosMatrix::Identity(3, 3))
                    .cwiseAbs()
                    .maxCoeff(),
                std::abs(Hp.cwiseAbs().sum() - frame.cwiseAbs().sum())});

  std::cout << "errors: y " << err_y << ", normal " << err_normal
            << ", H_N (finite differences) " << err_hn << ", H v " << err_hv
            << ", barycentric " << err_bary << ", stale entries " << stale << ", plane "
            << err_plane << std::endl;
  CPPUNIT_ASSERT_MESSAGE("NodeFace3DR: y", err_y < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeFace3DR: outward normal of the bottom face", err_normal < 1e-2);
  CPPUNIT_ASSERT_MESSAGE("NodeFace3DR: H_N", err_hn < 1e-8);
  CPPUNIT_ASSERT_MESSAGE("NodeFace3DR: H v", err_hv < 1e-13);
  CPPUNIT_ASSERT_MESSAGE("NodeFace3DR: barycentric coordinates", err_bary < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodeFace3DR: stale entries", stale == 0.);
  CPPUNIT_ASSERT_MESSAGE("NodePlane3DR", err_plane < 1e-14);
  std::cout << "✅ NodeFace3DR test ended with success." << std::endl;
}

// NodePlane3DR with a rigid body (q_b = (x_b, theta), 6 dofs): corner (1, 1, 1) of the
// lower cube of two_cubes.msh (displaced) against an inclined plane of the body. y against
// the position of the node in the body frame (rotated body); at theta = 0 the normal row
// of H against finite differences of g (solid and body dofs; the angular velocity is the
// derivative of theta there); for a rotated body, the rows of H v against the velocity of
// the node relative to the material point of the body at the projection, omega = theta
// dot.
void SolidLinearTIDSTest::testNodeRigidPlane3DRelation() {
  std::cout << "--> Test: NodePlane3DR with a rigid body." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid = std::make_shared<FiniteElementLinearTIDS>(createMeshFromGMSH2("two_cubes.msh"),
                                                         materials);
  auto n = solid->dimension();
  for (siconos::algebra::Index i = 0; i < n; i++) (*solid->q())(i) = 1e-2 * std::sin(i + 1.);
  siconos::algebra::SiconosVector qb(6), vb(6);
  qb << 0.3, 1.2, 1.5, 0., 0., 0.;
  vb << 0.7, -0.3, 0.2, 1.1, -0.4, 0.6;
  auto body = std::make_shared<siconos::modeling::LagrangianLinearTIDS>(
      qb, vb, siconos::algebra::SiconosDenseMatrix::Identity(6, 6), siconos::algebra::copy_t);
  auto node = nodeAt3(*solid, 1., 1., 1.);
  CPPUNIT_ASSERT(node);
  const Vector3 a(0.2, -0.1, -0.4), n0 = Vector3(0.1, -0.2, -1.).normalized();
  auto relation = std::make_shared<NodePlane3DR>(node, a, n0);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 3);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
  inter->setHas2Bodies(true);
  inter->setDSSizes(n + 6);
  inter->initialize_read_access_to_ds_variables(*solid, *body);
  siconos::algebra::BlockVector q(2);
  q.setVectorPtr(0, solid->q());
  q.setVectorPtr(1, body->q());
  auto dofs = node->global_dof_index();
  auto& u = *solid->q();
  Vector3 P(node->x() + u(dofs[0]), node->y() + u(dofs[1]), node->z() + u(dofs[2]));

  // H_N against finite differences of g at theta = 0
  siconos::algebra::SiconosVector y(3);
  relation->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix H = denseContactMatrix(*relation, 3, n + 6);
  double err_hn = 0., eps = 1e-6;
  auto gap = [&](siconos::algebra::Index j, double d) {
    auto& v = j < n ? *solid->q() : *body->q();
    auto k = j < n ? j : j - n;
    v(k) += d;
    siconos::algebra::SiconosVector yy(3);
    relation->computeh(q, yy);
    v(k) -= d;
    return yy(0);
  };
  for (siconos::algebra::Index j = 0; j < n + 6; j++)
    err_hn = std::max(err_hn, std::abs((gap(j, eps) - gap(j, -eps)) / (2 * eps) - H(0, j)));

  // rotated body: y in the body frame, H v
  (*body->q()).tail(3) << 0.3, -0.5, 0.2;
  const auto& qr = *body->q();
  Vector3 theta(qr(3), qr(4), qr(5)), xb(qr(0), qr(1), qr(2));
  Eigen::Matrix3d R = Eigen::AngleAxisd(theta.norm(), theta.normalized()).toRotationMatrix();
  relation->computeh(q, y);
  relation->computeContactMatrix(q);
  H = denseContactMatrix(*relation, 3, n + 6);
  Vector3 p = R.transpose() * (P - xb);
  double err_y = std::abs(y(0) - n0.dot(p - a));
  Vector3 t1 = relation->tangent1(), t2 = relation->tangent2(), nc = relation->nc();
  double err_frame =
      std::max({(nc - R * n0).norm(), std::abs(t1.dot(nc)), std::abs(t2.dot(nc)),
                std::abs(t1.dot(t2)), std::abs(t1.norm() - 1.), std::abs(t2.norm() - 1.)});
  siconos::algebra::SiconosVector v(n + 6);
  for (siconos::algebra::Index i = 0; i < n; i++) v(i) = std::cos(3. * i);
  v.tail(6) = vb;
  Vector3 vP(v(dofs[0]), v(dofs[1]), v(dofs[2]));
  Vector3 r = relation->contactPoint() - xb;
  Vector3 vC = Vector3(vb(0), vb(1), vb(2)) + Vector3(vb(3), vb(4), vb(5)).cross(r);
  Vector3 hv = H * v;
  double err_hv = (hv - Vector3(nc.dot(vP - vC), t1.dot(vP - vC), t2.dot(vP - vC))).norm();
  // only the node and the body in H
  double others = H.cwiseAbs().sum();
  for (auto j : dofs) others -= H.col(j).cwiseAbs().sum();
  for (siconos::algebra::Index j = n; j < n + 6; j++) others -= H.col(j).cwiseAbs().sum();
  std::cout << "errors: H_N (finite differences, theta = 0) " << err_hn << ", y (rotated) "
            << err_y << ", frame " << err_frame << ", H v " << err_hv << ", other columns "
            << others << std::endl;
  CPPUNIT_ASSERT_MESSAGE("NodePlane3DR (rigid body): H_N", err_hn < 1e-8);
  CPPUNIT_ASSERT_MESSAGE("NodePlane3DR (rigid body): y", err_y < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodePlane3DR (rigid body): frame", err_frame < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("NodePlane3DR (rigid body): H v", err_hv < 1e-13);
  CPPUNIT_ASSERT_MESSAGE("NodePlane3DR (rigid body): other columns", std::abs(others) < 1e-14);
  std::cout << "✅ NodePlane3DR (rigid body) test ended with success." << std::endl;
}

// FEContactDetection3D on two_cubes.msh: two bodies (lower: 0, upper: 1) with closed,
// outward boundaries (sum of the face area vectors zero, volume from the divergence theorem
// equal to 1). One pass: the nodes of the top face of the lower cube against the bottom of
// the upper one (gap 0.01, normal -z); the upper cube moved by 0.6 along x: only the nodes
// with x >= 0.6; lifted: no contact; two passes: also the nodes of the bottom of the upper
// cube. A fixed plane z = -0.01: the nodes of the bottom of the lower cube. A plane of a
// rigid body 0.02 above the upper cube: the nodes of its top, none when the body is lifted.
void SolidLinearTIDSTest::testFEContactDetection3D() {
  std::cout << "--> Test: FEContactDetection3D." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid = std::make_shared<FiniteElementLinearTIDS>(createMeshFromGMSH2("two_cubes.msh"),
                                                         materials);
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 1.);
  nsds->insertDynamicalSystem(solid);
  auto osi = std::make_shared<siconos::integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., 1e-3);
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(
      3, SICONOS_GLOBAL_FRICTION_3D_NSN_AC);
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 3);

  auto one = std::make_shared<FEContactDetection3D>(solid, nslaw, 0.05, 1e-12);
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(2), one->bodies().size());
  for (std::size_t b = 0; b < 2; b++) {
    Vector3 sum = Vector3::Zero();
    double volume = 0.;
    for (const auto& f : one->bodies()[b].faces) {
      Vector3 A(f[0]->x(), f[0]->y(), f[0]->z()), B(f[1]->x(), f[1]->y(), f[1]->z()),
          C(f[2]->x(), f[2]->y(), f[2]->z());
      Vector3 an = (B - A).cross(C - A);
      sum += an;
      volume += A.dot(an) / 6.;
    }
    std::cout << "body " << b << ": " << one->bodies()[b].faces.size() << " faces, "
              << one->bodies()[b].nodes.size() << " boundary nodes, volume " << volume
              << std::endl;
    CPPUNIT_ASSERT_MESSAGE("closed boundary", sum.norm() < 1e-12);
    CPPUNIT_ASSERT_MESSAGE("outward faces, volume", std::abs(volume - 1.) < 1e-12);
  }
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(1), one->bodyOf(nodeAt3(*solid, 1., 1., 2.01)));
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(0), one->bodyOf(nodeAt3(*solid, 0., 0., 0.)));

  using Nodes = std::set<const FENode*>;
  auto contacts = [](const FEContactDetection3D& d) {
    Nodes s;
    for (const auto& [k, c] : d.feContacts()) s.insert(c.node.get());
    return s;
  };
  auto boundary = [&](std::size_t b, const std::function<bool(const FENode&)>& keep) {
    Nodes s;
    for (const auto& nd : one->bodies()[b].nodes)
      if (keep(*nd)) s.insert(nd.get());
    return s;
  };
  Nodes top = boundary(0, [](const FENode& nd) { return std::abs(nd.z() - 1.) < 1e-12; });
  one->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("one pass", contacts(*one) == top);
  siconos::algebra::BlockVector q(1);
  q.setVectorPtr(0, solid->q());
  for (const auto& [k, c] : one->feContacts()) {
    auto r = std::static_pointer_cast<NodeFace3DR>(c.interaction->relation());
    siconos::algebra::SiconosVector y(3);
    r->computeh(q, y);
    CPPUNIT_ASSERT_MESSAGE(
        "bottom face of the upper cube",
        std::abs(r->nc().z() + 1.) < 1e-14 && std::abs(y(0) - 0.01) < 1e-14);
  }
  CPPUNIT_ASSERT_EQUAL(top.size(), static_cast<size_t>(nsds->getNumberOfInteractions()));

  // upper cube moved by 0.6 along x
  for (const auto& nd : solid->FEModel()->nodes())
    if (one->bodyOf(nd) == 1) (*solid->q())(nd->global_dof_index()[0]) = 0.6;
  one->updateInteractions(s);
  Nodes right = boundary(0, [](const FENode& nd) {
    return std::abs(nd.z() - 1.) < 1e-12 && nd.x() > 0.6 - 1e-12;
  });
  CPPUNIT_ASSERT_MESSAGE("moved along x", contacts(*one) == right);
  // lifted by 0.1: gap 0.11 > 0.05
  for (const auto& nd : solid->FEModel()->nodes())
    if (one->bodyOf(nd) == 1) (*solid->q())(nd->global_dof_index()[2]) = 0.1;
  one->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("lifted", contacts(*one).empty());
  CPPUNIT_ASSERT_EQUAL(static_cast<size_t>(0), nsds->getNumberOfInteractions());

  // two passes, back to the reference configuration, and the floor
  solid->q()->setZero();
  auto two = std::make_shared<FEContactDetection3D>(solid, nslaw, 0.05, 1e-12, true);
  two->addPlane(two->bodies()[0].nodes, Vector3(0., 0., -0.01), Vector3::UnitZ(), nslaw, 0.05);
  two->updateInteractions(s);
  Nodes both = top;
  for (auto nd : boundary(1, [](const FENode& nd) { return std::abs(nd.z() - 1.01) < 1e-12; }))
    both.insert(nd);
  CPPUNIT_ASSERT_MESSAGE("two passes", contacts(*two) == both);
  Nodes floor,
      expected_floor = boundary(0, [](const FENode& nd) { return std::abs(nd.z()) < 1e-12; });
  for (const auto& [k, inter] : two->planeContacts())
    floor.insert(std::static_pointer_cast<NodePlane3DR>(inter->relation())->node().get());
  CPPUNIT_ASSERT_MESSAGE("floor", floor == expected_floor);

  // a plane of a rigid body (q = (x, theta)) 0.02 above the top of the upper cube: its
  // nodes; the body lifted by 0.1: none
  siconos::algebra::SiconosVector qs(6);
  qs << 0.5, 0.5, 2.03, 0., 0., 0.;
  auto slab = std::make_shared<siconos::modeling::LagrangianLinearTIDS>(
      qs, siconos::algebra::SiconosVector::Zero(6),
      siconos::algebra::SiconosDenseMatrix::Identity(6, 6), siconos::algebra::copy_t);
  nsds->insertDynamicalSystem(slab);
  Nodes upper_top =
      boundary(1, [](const FENode& nd) { return std::abs(nd.z() - 2.01) < 1e-12; });
  std::vector<std::shared_ptr<FENode>> candidates;
  for (const auto& nd : two->bodies()[1].nodes)
    if (upper_top.count(nd.get())) candidates.push_back(nd);
  auto k_slab =
      two->addPlane(candidates, Vector3::Zero(), -Vector3::UnitZ(), nslaw, 0.05, slab);
  two->updateInteractions(s);
  Nodes under_slab;
  double gap_error = 0.;
  siconos::algebra::BlockVector qq(2);
  qq.setVectorPtr(0, solid->q());
  qq.setVectorPtr(1, slab->q());
  for (const auto& [k, inter] : two->planeContacts(k_slab)) {
    auto r = std::static_pointer_cast<NodePlane3DR>(inter->relation());
    CPPUNIT_ASSERT_MESSAGE("contact with the rigid body", inter->has2Bodies());
    siconos::algebra::SiconosVector y(3);
    r->computeh(qq, y);
    gap_error = std::max(gap_error, std::abs(y(0) - 0.02));
    under_slab.insert(r->node().get());
  }
  CPPUNIT_ASSERT_MESSAGE("plane of a rigid body", under_slab == upper_top);
  CPPUNIT_ASSERT_MESSAGE("gap to the plane of a rigid body", gap_error < 1e-14);
  (*slab->q())(2) += 0.1;
  two->updateInteractions(s);
  CPPUNIT_ASSERT_MESSAGE("rigid body lifted", two->planeContacts(k_slab).empty());
  std::cout << "contacts: one pass " << top.size() << ", moved " << right.size()
            << ", two passes " << both.size() << ", floor " << floor.size() << ", rigid plane "
            << under_slab.size() << std::endl;
  std::cout << "✅ FEContactDetection3D test ended with success." << std::endl;
}

// two_cubes.msh under gravity on a fixed floor z = -0.01 (FEContactDetection3D with a
// plane), MoreauJeanGOSI and GFC3D: the cubes fall, land and come to rest. At the end the
// velocities are small, the gaps are closed (no penetration beyond a small tolerance), the
// normal forces between the cubes carry the weight of the upper one and the floor carries
// both weights.
void SolidLinearTIDSTest::testTwoCubesAtRest() {
  std::cout << "--> Test: two cubes at rest (FEContactDetection3D, MoreauJeanGOSI)."
            << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;
  Material soft{1000., 1e8, 0.3};
  std::map<int, const Material> materials = {{1, soft}};
  auto solid = std::make_shared<FiniteElementLinearTIDS>(createMeshFromGMSH2("two_cubes.msh"),
                                                         materials);
  siconos::algebra::SiconosVector g(3);
  g << 0., 0., -9.81;
  solid->applyGravity(g);
  double h = 1e-3, T = 0.5, T_mean = 0.1;
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., T);
  nsds->insertDynamicalSystem(solid);
  auto osi = std::make_shared<siconos::integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., h);
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(
      3, SICONOS_GLOBAL_FRICTION_3D_NSN_AC);
  osnspb->numericsSolverOptions()->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.5, 3);
  auto detection = std::make_shared<FEContactDetection3D>(solid, nslaw, 0.02, 0.05);
  std::vector<std::shared_ptr<FENode>> lower(detection->bodies()[0].nodes);
  detection->addPlane(lower, Vector3(0., 0., -0.01), Vector3::UnitZ(), nslaw, 0.02);
  s->insertInteractionManager(detection);
  // normal forces between the cubes and on the floor, mean over the last T_mean
  double fn = 0., ff = 0.;
  int n_mean = 0;
  while (s->hasNextEvent()) {
    s->computeOneStep();
    if (s->nextTime() > T - T_mean + 1e-12) {
      for (const auto& [k, c] : detection->feContacts())
        fn += (*c.interaction->lambda(1))(0) / h;
      for (const auto& [k, inter] : detection->planeContacts())
        ff += (*inter->lambda(1))(0) / h;
      n_mean++;
    }
    s->nextStep();
  }
  fn /= n_mean;
  ff /= n_mean;
  double vmax = solid->velocity()->cwiseAbs().maxCoeff();
  double gmin = std::numeric_limits<double>::infinity();
  siconos::algebra::BlockVector q(1);
  q.setVectorPtr(0, solid->q());
  for (const auto& [k, c] : detection->feContacts()) {
    siconos::algebra::SiconosVector y(3);
    std::static_pointer_cast<NodeFace3DR>(c.interaction->relation())->computeh(q, y);
    gmin = std::min(gmin, y(0));
  }
  double weight = 1000. * 1. * 9.81;  // one cube
  std::cout << "contacts between the cubes: " << detection->feContacts().size()
            << ", with the floor: " << detection->planeContacts().size() << ", max |v| "
            << vmax << ", min gap " << gmin << ", mean normal force between the cubes " << fn
            << " (weight " << weight << "), on the floor " << ff << " (" << 2 * weight << ")"
            << std::endl;
  CPPUNIT_ASSERT_MESSAGE("contacts between the cubes", detection->feContacts().size() >= 4);
  CPPUNIT_ASSERT_MESSAGE("at rest", vmax < 1e-2);
  CPPUNIT_ASSERT_MESSAGE("no penetration", gmin > -1e-4);
  CPPUNIT_ASSERT_MESSAGE("weight of the upper cube", std::abs(fn - weight) < 1e-2 * weight);
  CPPUNIT_ASSERT_MESSAGE("weight of the two cubes",
                         std::abs(ff - 2 * weight) < 1e-2 * 2 * weight);
  std::cout << "✅ Two cubes at rest test ended with success." << std::endl;
}

// two rigid boxes (NewtonEulerDS, FEContactDetection3D without a solid: cxd broad phase,
// convex contact points) on a fixed slab, the upper box overhanging the lower one: they
// come to rest, the contacts carry the weights (between the boxes: the upper one; on the
// slab: both); the face contacts have four points.
void SolidLinearTIDSTest::testRigidBoxesAtRest() {
  std::cout << "--> Test: rigid boxes at rest (convex contacts, MoreauJeanGOSI)." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;
  auto box = [](double a, double b, double c) {
    std::vector<Vector3> p;
    for (double x : {-a, a})
      for (double y : {-b, b})
        for (double z : {-c, c}) p.emplace_back(x, y, z);
    return p;
  };
  const double rho = 1000., g = 9.81, h = 1e-3, T = 0.5, T_mean = 0.1;
  // lower box 1 x 1 x 0.5 at 1 mm above the slab, upper box 0.5 x 0.5 x 0.5 shifted by 0.4
  auto body = [&](double a, double b, double c, const Vector3& x) {
    double m = rho * 8 * a * b * c;
    siconos::algebra::SiconosMatrix33 I = siconos::algebra::SiconosMatrix33::Zero();
    I(0, 0) = m * (b * b + c * c) / 3.;
    I(1, 1) = m * (a * a + c * c) / 3.;
    I(2, 2) = m * (a * a + b * b) / 3.;
    siconos::algebra::SiconosVector7 q;
    q << x.x(), x.y(), x.z(), 1., 0., 0., 0.;
    auto ds = std::make_shared<siconos::modeling::NewtonEulerDS>(
        q, siconos::algebra::SiconosVector6::Zero(), m, I, siconos::algebra::copy_t);
    ds->setConstantFext(Vector3(0., 0., -m * g), siconos::algebra::copy_t);
    return ds;
  };
  auto lower = body(0.5, 0.5, 0.25, Vector3(0., 0., 0.251));
  auto upper = body(0.25, 0.25, 0.25, Vector3(0.4, 0., 0.752));
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., T);
  nsds->insertDynamicalSystem(lower);
  nsds->insertDynamicalSystem(upper);
  auto osi = std::make_shared<siconos::integrators::MoreauJeanGOSI>(0.5);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., h);
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(
      3, SICONOS_GLOBAL_FRICTION_3D_NSN_AC);
  osnspb->numericsSolverOptions()->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.5, 3);
  // the law of the groups, not the one of the constructor, is that of the rigid bodies
  auto default_law =
      std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.1, 3);
  auto detection = std::make_shared<FEContactDetection3D>(default_law, 0.01);
  detection->insertNonSmoothLaw(nslaw, 0, 0);
  CPPUNIT_ASSERT_EQUAL(std::size_t(0),
                       detection->addStaticBody({box(2., 2., 0.5)}, Vector3(0., 0., -0.5)));
  detection->addRigidBody(lower, {box(0.5, 0.5, 0.25)});
  detection->addRigidBody(upper, {box(0.25, 0.25, 0.25)});
  s->insertInteractionManager(detection);
  double f_between = 0., f_slab = 0.;
  int n_mean = 0;
  std::size_t n_between = 0, n_slab = 0;
  while (s->hasNextEvent()) {
    s->computeOneStep();
    if (s->nextTime() > T - T_mean + 1e-12) {
      n_between = n_slab = 0;
      for (const auto& [k, c] : detection->rigidContacts()) {
        double rn = (*c.interaction->lambda(1))(0) / h;
        if (c.bodyB == 0) {
          f_slab += rn;
          n_slab++;
        } else {
          f_between += rn;
          n_between++;
        }
      }
      n_mean++;
    }
    s->nextStep();
  }
  f_between /= n_mean;
  f_slab /= n_mean;
  double vmax =
      std::max(lower->twist()->cwiseAbs().maxCoeff(), upper->twist()->cwiseAbs().maxCoeff());
  double w_lower = rho * 0.5, w_upper = rho * 0.125;
  std::cout << "contacts between the boxes: " << n_between << ", with the slab: " << n_slab
            << ", max |v| " << vmax << ", normal force between the boxes " << f_between
            << " (weight " << w_upper * g << "), on the slab " << f_slab << " ("
            << (w_lower + w_upper) * g << "); upper box at z " << (*upper->q())(2)
            << std::endl;
  for (const auto& [k, c] : detection->rigidContacts())
    CPPUNIT_ASSERT_MESSAGE("law of the groups", c.interaction->nonSmoothLaw() == nslaw);
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), n_between);
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), n_slab);
  CPPUNIT_ASSERT_MESSAGE("at rest", vmax < 1e-3);
  CPPUNIT_ASSERT_MESSAGE("weight of the upper box",
                         std::abs(f_between - w_upper * g) < 1e-3 * w_upper * g);
  CPPUNIT_ASSERT_MESSAGE(
      "weight of the two boxes",
      std::abs(f_slab - (w_lower + w_upper) * g) < 1e-3 * (w_lower + w_upper) * g);
  // the upper box rests on the lower one: z = 0.75 (penetration below 0.1 mm)
  CPPUNIT_ASSERT(std::abs((*upper->q())(2) - 0.75) < 1e-4);
  std::cout << "✅ Rigid boxes at rest test ended with success." << std::endl;
}

// the two finite element cubes of two_cubes.msh on a rigid box (NewtonEulerDS) lying on a
// fixed slab: node to rigid face contacts (NodePlane3DR on a NewtonEulerDS), rigid
// contacts (ContactR), node to face contacts between the cubes; at rest, the contacts
// carry the weights.
void SolidLinearTIDSTest::testCubesOnRigidBox() {
  std::cout << "--> Test: finite element cubes on a rigid box (mixed contacts)." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;
  const double rho = 1000., g = 9.81, h = 1e-3, T = 0.5, T_mean = 0.1;
  Material soft{rho, 1e8, 0.3};
  std::map<int, const Material> materials = {{1, soft}};
  auto solid = std::make_shared<FiniteElementLinearTIDS>(createMeshFromGMSH2("two_cubes.msh"),
                                                         materials);
  siconos::algebra::SiconosVector gv(3);
  gv << 0., 0., -g;
  solid->applyGravity(gv);
  // rigid box 2 x 2 x 0.5 under the cubes (top at z = -0.01), slab top at z = -0.511
  auto box = [](double a, double b, double c) {
    std::vector<Vector3> p;
    for (double x : {-a, a})
      for (double y : {-b, b})
        for (double z : {-c, c}) p.emplace_back(x, y, z);
    return p;
  };
  const double m = rho * 2. * 2. * 0.5;
  siconos::algebra::SiconosMatrix33 I = siconos::algebra::SiconosMatrix33::Zero();
  I(0, 0) = I(1, 1) = m * (1. + 0.0625) / 3.;
  I(2, 2) = m * 2. / 3.;
  siconos::algebra::SiconosVector7 q;
  q << 0.5, 0.5, -0.26, 1., 0., 0., 0.;
  auto rigid = std::make_shared<siconos::modeling::NewtonEulerDS>(
      q, siconos::algebra::SiconosVector6::Zero(), m, I, siconos::algebra::copy_t);
  rigid->setConstantFext(Vector3(0., 0., -m * g), siconos::algebra::copy_t);

  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., T);
  nsds->insertDynamicalSystem(solid);
  nsds->insertDynamicalSystem(rigid);
  auto osi = std::make_shared<siconos::integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., h);
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(
      3, SICONOS_GLOBAL_FRICTION_3D_NSN_AC);
  osnspb->numericsSolverOptions()->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.5, 3);
  auto detection = std::make_shared<FEContactDetection3D>(solid, nslaw, 0.02, 0.05);
  // laws of the groups for the contacts of the rigid bodies, nslaw between the cubes
  auto group_law =
      std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.5, 3);
  detection->insertNonSmoothLaw(group_law, 0, 0);
  detection->addStaticBody({box(2., 2., 0.25)}, Vector3(0.5, 0.5, -0.761));
  detection->addRigidBody(rigid, {box(1., 1., 0.25)});
  s->insertInteractionManager(detection);
  double f_cubes = 0., f_box = 0., f_slab = 0.;
  int n_mean = 0;
  while (s->hasNextEvent()) {
    s->computeOneStep();
    if (s->nextTime() > T - T_mean + 1e-12) {
      for (const auto& [k, c] : detection->feContacts())
        f_cubes += (*c.interaction->lambda(1))(0) / h;
      for (const auto& [k, c] : detection->nodeRigidContacts())
        f_box += (*c.interaction->lambda(1))(0) / h;
      for (const auto& [k, c] : detection->rigidContacts())
        f_slab += (*c.interaction->lambda(1))(0) / h;
      n_mean++;
    }
    s->nextStep();
  }
  f_cubes /= n_mean;
  f_box /= n_mean;
  f_slab /= n_mean;
  double vmax = std::max(solid->velocity()->cwiseAbs().maxCoeff(),
                         rigid->twist()->cwiseAbs().maxCoeff());
  double w_cube = rho * g;
  std::cout << "contacts between the cubes: " << detection->feContacts().size()
            << ", cubes on the box: " << detection->nodeRigidContacts().size()
            << ", box on the slab: " << detection->rigidContacts().size() << ", max |v| "
            << vmax << "; normal forces between the cubes " << f_cubes << " (" << w_cube
            << "), on the box " << f_box << " (" << 2 * w_cube << "), on the slab " << f_slab
            << " (" << 2 * w_cube + m * g << "); box at z " << (*rigid->q())(2) << std::endl;
  for (const auto& [k, c] : detection->nodeRigidContacts())
    CPPUNIT_ASSERT_MESSAGE("law of the groups", c.interaction->nonSmoothLaw() == group_law);
  for (const auto& [k, c] : detection->feContacts())
    CPPUNIT_ASSERT_MESSAGE("law of the solids", c.interaction->nonSmoothLaw() == nslaw);
  CPPUNIT_ASSERT(detection->nodeRigidContacts().size() >= 4);
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), detection->rigidContacts().size());
  CPPUNIT_ASSERT_MESSAGE("at rest", vmax < 1e-2);
  CPPUNIT_ASSERT_MESSAGE("weight of the upper cube",
                         std::abs(f_cubes - w_cube) < 1e-2 * w_cube);
  CPPUNIT_ASSERT_MESSAGE("weight of the cubes on the box",
                         std::abs(f_box - 2 * w_cube) < 1e-2 * 2 * w_cube);
  CPPUNIT_ASSERT_MESSAGE("weight of all on the slab", std::abs(f_slab - (2 * w_cube + m * g)) <
                                                          1e-2 * (2 * w_cube + m * g));
  std::cout << "✅ Cubes on a rigid box test ended with success." << std::endl;
}

// A rigid box 0.2 x 0.2 x 0.2 (10 kg) on the top face of the upper cube of two_cubes.msh,
// over (0.05, 0.25) x (0.35, 0.55): no node of the top face is under it, its corners stand
// on the faces of the cube (RigidPointFace3DR). Fixed floor under the cubes (plane).
void SolidLinearTIDSTest::testRigidBoxOnCubes() {
  std::cout << "--> Test: rigid box on finite element cubes (rigid vertices on faces)."
            << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;
  const double rho = 1000., g = 9.81, h = 1e-3, T = 0.5, T_mean = 0.1, m = 10.;
  Material soft{rho, 1e8, 0.3};
  std::map<int, const Material> materials = {{1, soft}};
  auto solid = std::make_shared<FiniteElementLinearTIDS>(createMeshFromGMSH2("two_cubes.msh"),
                                                         materials);
  siconos::algebra::SiconosVector gv(3);
  gv << 0., 0., -g;
  solid->applyGravity(gv);
  std::vector<Vector3> box;
  for (double x : {-0.1, 0.1})
    for (double y : {-0.1, 0.1})
      for (double z : {-0.1, 0.1}) box.emplace_back(x, y, z);
  siconos::algebra::SiconosMatrix33 I =
      siconos::algebra::SiconosMatrix33::Identity() * (m * 0.08 / 12.);
  siconos::algebra::SiconosVector7 q;
  q << 0.15, 0.45, 2.01 + 0.1 + 0.005, 1., 0., 0., 0.;
  auto rigid = std::make_shared<siconos::modeling::NewtonEulerDS>(
      q, siconos::algebra::SiconosVector6::Zero(), m, I, siconos::algebra::copy_t);
  rigid->setConstantFext(Vector3(0., 0., -m * g), siconos::algebra::copy_t);

  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., T);
  nsds->insertDynamicalSystem(solid);
  nsds->insertDynamicalSystem(rigid);
  auto osi = std::make_shared<siconos::integrators::MoreauJeanGOSI>(1.0);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(0., h);
  auto osnspb = std::make_shared<siconos::nonsmooth_formulations::GlobalFrictionContact>(
      3, SICONOS_GLOBAL_FRICTION_3D_NSN_AC);
  osnspb->numericsSolverOptions()->dparam[SICONOS_DPARAM_TOL] = 1e-10;
  auto s = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, osi, osnspb);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.5, 3);
  auto detection = std::make_shared<FEContactDetection3D>(solid, nslaw, 0.02, 0.05);
  detection->insertNonSmoothLaw(nslaw, 0, 0);
  detection->addRigidBody(rigid, {box});
  std::vector<std::shared_ptr<FENode>> bottom;
  for (const auto& nd : solid->FEModel()->nodes())
    if (std::abs(nd->z()) < 1e-12) bottom.push_back(nd);
  detection->addPlane(bottom, Vector3(0., 0., -0.01), Vector3::UnitZ(), nslaw, 0.02);
  s->insertInteractionManager(detection);
  double f_box = 0., f_cubes = 0.;
  int n_mean = 0;
  while (s->hasNextEvent()) {
    s->computeOneStep();
    if (s->nextTime() > T - T_mean + 1e-12) {
      for (const auto& [k, c] : detection->rigidVertexContacts())
        f_box += (*c.interaction->lambda(1))(0) / h;
      for (const auto& [k, c] : detection->feContacts())
        f_cubes += (*c.interaction->lambda(1))(0) / h;
      n_mean++;
    }
    s->nextStep();
  }
  f_box /= n_mean;
  f_cubes /= n_mean;
  double vmax = std::max(solid->velocity()->cwiseAbs().maxCoeff(),
                         rigid->twist()->cwiseAbs().maxCoeff());
  double w_cube = rho * g;
  std::cout << "rigid vertices on faces: " << detection->rigidVertexContacts().size()
            << ", nodes on rigid faces: " << detection->nodeRigidContacts().size()
            << ", max |v| " << vmax << "; normal forces on the box " << f_box << " (" << m * g
            << "), between the cubes " << f_cubes << " (" << w_cube + m * g << "); box at z "
            << (*rigid->q())(2) << std::endl;
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), detection->rigidVertexContacts().size());
  CPPUNIT_ASSERT_EQUAL(std::size_t(0), detection->nodeRigidContacts().size());
  CPPUNIT_ASSERT_MESSAGE("at rest", vmax < 1e-2);
  // the box on the current top face of the cube (mean height of its nodes)
  double top = 0.;
  int n_top = 0;
  for (const auto& nd : solid->FEModel()->nodes())
    if (std::abs(nd->z() - 2.01) < 1e-12) {
      top += nd->z() + (*solid->q())(nd->global_dof_index()[2]);
      n_top++;
    }
  top /= n_top;
  std::cout << "box bottom above the top face: " << (*rigid->q())(2) - 0.1 - top << std::endl;
  CPPUNIT_ASSERT_MESSAGE("box on the cube", std::abs((*rigid->q())(2) - 0.1 - top) < 1e-3);
  CPPUNIT_ASSERT_MESSAGE("weight of the box", std::abs(f_box - m * g) < 1e-2 * m * g);
  CPPUNIT_ASSERT_MESSAGE("weight of the upper cube and the box",
                         std::abs(f_cubes - (w_cube + m * g)) < 1e-2 * (w_cube + m * g));
  std::cout << "✅ Rigid box on cubes test ended with success." << std::endl;
}

// RigidPointFace3DR between a point of a rotated NewtonEulerDS and the face (0, 0, 2.01),
// (1, 0, 2.01), (0, 1, 2.01) of the upper cube of two_cubes.msh (displaced): gradient of g
// in the dofs of the solid and the position of the body (finite differences), y, and H v
// against the velocity of the rigid point relative to the material point of the face at Q
// (angular velocity in the body frame).
void SolidLinearTIDSTest::testRigidPointFace3DRelation() {
  std::cout << "--> Test: RigidPointFace3DR." << std::endl;
  using namespace siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;
  std::map<int, const Material> materials = {{1, mat}};
  auto solid = std::make_shared<FiniteElementLinearTIDS>(createMeshFromGMSH2("two_cubes.msh"),
                                                         materials);
  auto n = solid->dimension();
  for (siconos::algebra::Index i = 0; i < n; i++) (*solid->q())(i) = 1e-2 * std::sin(i + 1.);
  Eigen::Quaterniond quat(Eigen::AngleAxisd(0.6, Vector3(0.3, -0.5, 0.8).normalized()));
  siconos::algebra::SiconosVector7 qb;
  qb << 0.3, 0.4, 2.3, quat.w(), quat.x(), quat.y(), quat.z();
  siconos::algebra::SiconosVector6 vb;
  vb << 0.7, -0.3, 0.2, 1.1, -0.4, 0.6;
  auto body = std::make_shared<siconos::modeling::NewtonEulerDS>(
      qb, vb, 2., siconos::algebra::SiconosMatrix33::Identity(), siconos::algebra::copy_t);
  auto A = nodeAt3(*solid, 0., 0., 2.01), B = nodeAt3(*solid, 1., 0., 2.01),
       C = nodeAt3(*solid, 0., 1., 2.01);
  CPPUNIT_ASSERT(A && B && C);
  const Vector3 a(0.1, -0.15, -0.2);
  auto relation = std::make_shared<RigidPointFace3DR>(a, A, B, C);
  auto nslaw = std::make_shared<siconos::modeling::NewtonImpactFrictionNSL>(0., 0., 0.3, 3);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
  inter->setHas2Bodies(true);
  inter->setDSSizes(n + 6);
  inter->initialize_read_access_to_ds_variables(*solid, *body);
  siconos::algebra::BlockVector q(2);
  q.setVectorPtr(0, solid->q());
  q.setVectorPtr(1, body->q());
  siconos::algebra::SiconosVector y(3);
  relation->computeh(q, y);
  relation->computeContactMatrix(q);
  siconos::algebra::SiconosMatrix H = denseContactMatrix(*relation, 3, n + 6);

  auto& u = *solid->q();
  auto pos = [&u](const FENode& nd) {
    auto d = nd.global_dof_index();
    return Vector3(nd.x() + u(d[0]), nd.y() + u(d[1]), nd.z() + u(d[2]));
  };
  Eigen::Matrix3d R = quat.toRotationMatrix();
  Vector3 xb(qb(0), qb(1), qb(2)), P = xb + R * a, PA = pos(*A);
  Vector3 nc = (pos(*B) - PA).cross(pos(*C) - PA).normalized();
  Vector3 t1 = (pos(*B) - PA).normalized(), t2 = nc.cross(t1);
  double err_y =
      (Vector3(y(0), y(1), y(2)) - Vector3(nc.dot(P - PA), t1.dot(P - PA), t2.dot(P - PA)))
          .norm();
  // gradient of g: the dofs of the solid, the position of the body
  double err_hn = 0., eps = 1e-6;
  auto gap = [&](siconos::algebra::Index j, double d) {
    auto& v = j < n ? *solid->q() : *body->q();
    auto k = j < n ? j : j - n;
    v(k) += d;
    siconos::algebra::SiconosVector yy(3);
    relation->computeh(q, yy);
    v(k) -= d;
    return yy(0);
  };
  for (siconos::algebra::Index j = 0; j < n + 3; j++)
    err_hn = std::max(err_hn, std::abs((gap(j, eps) - gap(j, -eps)) / (2 * eps) - H(0, j)));
  // H v: velocity of the rigid point relative to the material point of the face at Q
  siconos::algebra::SiconosVector v(n + 6);
  for (siconos::algebra::Index i = 0; i < n; i++) v(i) = std::cos(3. * i);
  v.tail(6) = vb;
  auto vel = [&v](const FENode& nd) {
    auto d = nd.global_dof_index();
    return Vector3(v(d[0]), v(d[1]), v(d[2]));
  };
  relation->computeh(q, y);  // the frame at q (the last evaluation was perturbed)
  const Vector3& lam = relation->barycentric();
  Vector3 vQ = lam(0) * vel(*A) + lam(1) * vel(*B) + lam(2) * vel(*C);
  Vector3 vP = Vector3(vb(0), vb(1), vb(2)) + (R * Vector3(vb(3), vb(4), vb(5))).cross(P - xb);
  Vector3 hv = H * v;
  double err_hv = (hv - Vector3(nc.dot(vP - vQ), t1.dot(vP - vQ), t2.dot(vP - vQ))).norm();
  std::cout << "errors: y " << err_y << ", H_N (finite differences) " << err_hn << ", H v "
            << err_hv << "; gap " << relation->gap() << std::endl;
  CPPUNIT_ASSERT_MESSAGE("RigidPointFace3DR: y", err_y < 1e-14);
  CPPUNIT_ASSERT_MESSAGE("RigidPointFace3DR: H_N", err_hn < 1e-8);
  CPPUNIT_ASSERT_MESSAGE("RigidPointFace3DR: H v", err_hv < 1e-13);
  std::cout << "✅ RigidPointFace3DR test ended with success." << std::endl;
}
