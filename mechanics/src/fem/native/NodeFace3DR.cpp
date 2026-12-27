// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NodeFace3DR.hpp"

#include <Eigen/Geometry>
#include <array>
#include <iostream>

#include "BlockVector.hpp"
#include "FENode.hpp"
#include "Interaction.hpp"
#include "NewtonEulerDS.hpp"
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

namespace {
using Vector3 = siconos::algebra::SiconosVector3;

Vector3 currentPosition(const siconos::algebra::SiconosVector& u,
                        const siconos::mechanics::fem::FENode& nd) {
  auto dofs = nd.global_dof_index();
  return Vector3(nd.x() + u(dofs[0]), nd.y() + u(dofs[1]), nd.z() + u(dofs[2]));
}

/** sizes the column form of H: rows = dimension of the interaction (1 or 3) */
void sizeColumns(const siconos::modeling::Interaction& inter, std::size_t ncols,
                 std::vector<siconos::algebra::Index>& columns,
                 siconos::algebra::SiconosMatrix& values, const char* name) {
  auto rows = inter.dimension();
  if (rows != 1 && rows != 3)
    THROW_EXCEPTION(std::string(name) +
                    ": the nonsmooth law must be of size 1 (no friction) or 3");
  values = siconos::algebra::SiconosMatrix::Zero(rows, static_cast<Eigen::Index>(ncols));
  columns.assign(ncols, 0);
}

/** columns of the node nd with weight w along the rows (n, t1, t2); its dofs follow the
 *  offset first dofs of q (those of other dynamical systems) */
void setColumns(const siconos::mechanics::fem::FENode& nd, double w, std::size_t j,
                const Vector3& n, const Vector3& t1, const Vector3& t2,
                std::vector<siconos::algebra::Index>& columns,
                siconos::algebra::SiconosMatrix& values, siconos::algebra::Index offset = 0) {
  auto dofs = nd.global_dof_index();
  for (std::size_t d = 0; d < 3; d++) {
    auto col = static_cast<Eigen::Index>(j + d);
    columns[j + d] = offset + dofs[d];
    values(0, col) = w * n(static_cast<Eigen::Index>(d));
    if (values.rows() > 1) {
      values(1, col) = w * t1(static_cast<Eigen::Index>(d));
      values(2, col) = w * t2(static_cast<Eigen::Index>(d));
    }
  }
}
}  // namespace

siconos::mechanics::fem::NodeFace3DR::NodeFace3DR(NodePtr node, NodePtr a, NodePtr b,
                                                  NodePtr c)
    : LagrangianScleronomousR(), node_(node) {
  if (!node_) THROW_EXCEPTION("NodeFace3DR: null node");
  setFace(a, b, c);
}

void siconos::mechanics::fem::NodeFace3DR::setFace(NodePtr a, NodePtr b, NodePtr c) {
  if (!a || !b || !c) THROW_EXCEPTION("NodeFace3DR: null face node");
  if (a == b || b == c || a == c || a == node_ || b == node_ || c == node_)
    THROW_EXCEPTION("NodeFace3DR: the node and the three vertices of the face must differ");
  face_ = {a, b, c};
}

void siconos::mechanics::fem::NodeFace3DR::updateFrame(
    const siconos::algebra::BlockVector& q) {
  // the node in the first block of q, the face in the last (the same with one solid)
  position_ = currentPosition(*q.vector(0), *node_);
  const auto& uf = *q.vector(q.numberOfBlocks() - 1);
  Vector3 A = currentPosition(uf, *face_[0]);
  Vector3 e1 = currentPosition(uf, *face_[1]) - A, e2 = currentPosition(uf, *face_[2]) - A;
  Vector3 normal = e1.cross(e2);
  double area2 = normal.norm(), length = e1.norm();
  if (!(area2 > 0.) || !(length > 0.)) THROW_EXCEPTION("NodeFace3DR: degenerate face");
  nc_ = normal / area2;
  t1_ = e1 / length;
  t2_ = nc_.cross(t1_);
  Vector3 d = position_ - A;
  gap_ = nc_.dot(d);
  contactPoint_ = position_ - gap_ * nc_;
  // barycentric coordinates of the projection (the normal component drops out)
  double d00 = e1.dot(e1), d01 = e1.dot(e2), d11 = e2.dot(e2);
  double d20 = d.dot(e1), d21 = d.dot(e2), det = d00 * d11 - d01 * d01;
  double lb = (d11 * d20 - d01 * d21) / det, lc = (d00 * d21 - d01 * d20) / det;
  barycentric_ << 1. - lb - lc, lb, lc;
}

void siconos::mechanics::fem::NodeFace3DR::computeh(
    const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::SiconosVector> y) {
  updateFrame(q);
  y(0) = gap_;
  if (y.size() > 1) {
    Vector3 d = contactPoint_ - currentPosition(*q.vector(q.numberOfBlocks() - 1), *face_[0]);
    y(1) = t1_.dot(d);
    y(2) = t2_.dot(d);
  }
}

void siconos::mechanics::fem::NodeFace3DR::initialize(modeling::Interaction& inter) {
  sizeColumns(inter, 12, columns_, columnsValues_, "NodeFace3DR");
}

void siconos::mechanics::fem::NodeFace3DR::computeContactMatrix(
    const siconos::algebra::BlockVector& q) {
  updateFrame(q);
  if (q.numberOfBlocks() > 2) THROW_EXCEPTION("NodeFace3DR: one or two finite element solids");
  setColumns(*node_, 1., 0, nc_, t1_, t2_, columns_, columnsValues_);
  // with two solids, the dofs of the solid of the face follow those of the node
  auto offset = q.numberOfBlocks() > 1
                    ? static_cast<siconos::algebra::Index>(q.vector(0)->size())
                    : siconos::algebra::Index(0);
  for (std::size_t k = 0; k < 3; k++)
    setColumns(*face_[k], -barycentric_(static_cast<Eigen::Index>(k)), 3 * (k + 1), nc_, t1_,
               t2_, columns_, columnsValues_, offset);
}

void siconos::mechanics::fem::NodeFace3DR::display() const {
  LagrangianR::display();
  std::cout << " node position: " << position_.transpose()
            << "\n contact point: " << contactPoint_.transpose()
            << "\n normal: " << nc_.transpose() << "\n gap: " << gap_
            << ", barycentric coordinates: " << barycentric_.transpose() << "\n";
}

siconos::mechanics::fem::NodePlane3DR::NodePlane3DR(std::shared_ptr<FENode> node,
                                                    const Vector3& origin,
                                                    const Vector3& normal)
    : LagrangianScleronomousR(), node_(node), a_(origin) {
  if (!node_) THROW_EXCEPTION("NodePlane3DR: null node");
  if (!(normal.norm() > 0.)) THROW_EXCEPTION("NodePlane3DR: null normal");
  n0_ = normal.normalized();
  // t1: the unit vector of the axis the most orthogonal to n, projected
  Eigen::Index axis;
  n0_.cwiseAbs().minCoeff(&axis);
  t10_ = Vector3::Unit(axis) - n0_(axis) * n0_;
  t10_.normalize();
  t20_ = n0_.cross(t10_);
  origin_ = a_;
  nc_ = n0_;
  t1_ = t10_;
  t2_ = t20_;
}

void siconos::mechanics::fem::NodePlane3DR::updateFrame(
    const siconos::algebra::BlockVector& q) {
  position_ = currentPosition(*q.vector(0), *node_);
  Vector3 xb = Vector3::Zero();
  if (q.numberOfBlocks() > 1) {
    const auto& qb = *q.vector(1);
    if (qb.size() != 6 && qb.size() != 7)
      THROW_EXCEPTION(
          "NodePlane3DR: the rigid body must have 6 dofs (x, theta) or be a NewtonEulerDS "
          "(x, quaternion)");
    xb << qb(0), qb(1), qb(2);
    Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
    quaternionBody_ = qb.size() == 7;
    if (quaternionBody_) {
      R = Eigen::Quaterniond(qb(3), qb(4), qb(5), qb(6)).normalized().toRotationMatrix();
    } else {
      Vector3 theta(qb(3), qb(4), qb(5));
      double angle = theta.norm();
      if (angle > 0.) R = Eigen::AngleAxisd(angle, theta / angle).toRotationMatrix();
    }
    rotation_ = R;
    origin_ = xb + R * a_;
    nc_ = R * n0_;
    t1_ = R * t10_;
    t2_ = R * t20_;
  }
  Vector3 d = position_ - origin_;
  gap_ = nc_.dot(d);
  contactPoint_ = position_ - gap_ * nc_;
  leverArm_ = contactPoint_ - xb;
}

void siconos::mechanics::fem::NodePlane3DR::computeh(
    const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::SiconosVector> y) {
  updateFrame(q);
  y(0) = gap_;
  if (y.size() > 1) {
    Vector3 d = position_ - origin_;
    y(1) = t1_.dot(d);
    y(2) = t2_.dot(d);
  }
}

void siconos::mechanics::fem::NodePlane3DR::initialize(modeling::Interaction& inter) {
  sizeColumns(inter, inter.has2Bodies() ? 9 : 3, columns_, columnsValues_, "NodePlane3DR");
}

void siconos::mechanics::fem::NodePlane3DR::computeContactMatrix(
    const siconos::algebra::BlockVector& q) {
  updateFrame(q);
  auto& C = columnsValues_;
  setColumns(*node_, 1., 0, nc_, t1_, t2_, columns_, C);
  if (q.numberOfBlocks() > 1) {
    if (C.cols() != 9)
      THROW_EXCEPTION("NodePlane3DR: a rigid body in q but not in the interaction");
    auto nf = static_cast<siconos::algebra::Index>(q.vector(0)->size());
    const std::array<Vector3, 3> frame = {nc_, t1_, t2_};
    for (Eigen::Index row = 0; row < C.rows(); row++) {
      const Vector3& w = frame[static_cast<std::size_t>(row)];
      // angular velocity: d theta / dt (small rotations), or in the body frame
      Vector3 rw = leverArm_.cross(w);
      if (quaternionBody_) rw = rotation_.transpose() * rw;
      for (Eigen::Index k = 0; k < 3; k++) {
        C(row, 3 + k) = -w(k);
        C(row, 6 + k) = -rw(k);
      }
    }
    for (siconos::algebra::Index k = 0; k < 6; k++) columns_[3 + k] = nf + k;
  }
}

namespace {
/** LagrangianR links the variables of the Lagrangian systems only: those of a
 *  NewtonEulerDS ds2 (q, twist, acceleration, p) follow those of the solid */
void insertNewtonEulerVars(
    std::vector<std::shared_ptr<siconos::algebra::BlockVector>>& ds_vars,
    siconos::modeling::DynamicalSystem& ds1, siconos::modeling::DynamicalSystem& ds2) {
  auto* body = dynamic_cast<siconos::modeling::NewtonEulerDS*>(&ds2);
  if (&ds1 == &ds2 || !body) return;
  using V = siconos::modeling::LagrangianR::ds_var;
  using siconos::tools::enum_to_index;
  ds_vars[enum_to_index(V::q0)]->insertPtr(body->q());
  ds_vars[enum_to_index(V::q1)]->insertPtr(body->twist());
  if (ds_vars[enum_to_index(V::q2)] && body->acceleration())
    ds_vars[enum_to_index(V::q2)]->insertPtr(body->acceleration());
  for (unsigned int k = 0; k < 3; k++) {
    if (!body->p(k)) continue;
    auto& p = ds_vars[enum_to_index(V::p0) + k];
    if (!p) p = std::make_shared<siconos::algebra::BlockVector>();
    p->insertPtr(body->p(k));
  }
}

/** pose (x, R) of a NewtonEulerDS from its q block (size 7) */
void newtonEulerPose(const siconos::algebra::SiconosVector& qb, Vector3& x, Eigen::Matrix3d& R,
                     const char* name) {
  if (qb.size() != 7)
    THROW_EXCEPTION(std::string(name) + ": the rigid body must be a NewtonEulerDS");
  x << qb(0), qb(1), qb(2);
  R = Eigen::Quaterniond(qb(3), qb(4), qb(5), qb(6)).normalized().toRotationMatrix();
}
}  // namespace

void siconos::mechanics::fem::NodePlane3DR::allocate_read_dynamical_systems_var_vectors(
    std::vector<std::shared_ptr<siconos::algebra::BlockVector>>& ds_vars,
    modeling::DynamicalSystem& ds1, modeling::DynamicalSystem& ds2) const {
  LagrangianR::allocate_read_dynamical_systems_var_vectors(ds_vars, ds1, ds2);
  insertNewtonEulerVars(ds_vars, ds1, ds2);
}

siconos::mechanics::fem::RigidPointFace3DR::RigidPointFace3DR(const Vector3& point, NodePtr a,
                                                              NodePtr b, NodePtr c)
    : LagrangianScleronomousR(), a_(point) {
  setFace(a, b, c);
  position_ = a_;
}

void siconos::mechanics::fem::RigidPointFace3DR::setFace(NodePtr a, NodePtr b, NodePtr c) {
  if (!a || !b || !c) THROW_EXCEPTION("RigidPointFace3DR: null face node");
  if (a == b || b == c || a == c)
    THROW_EXCEPTION("RigidPointFace3DR: the three vertices of the face must differ");
  face_ = {a, b, c};
}

void siconos::mechanics::fem::RigidPointFace3DR::updateFrame(
    const siconos::algebra::BlockVector& q) {
  // the face in the first block of q (the solid), the body in the second
  Vector3 xb = Vector3::Zero();
  position_ = a_;
  if (q.numberOfBlocks() > 1) {
    newtonEulerPose(*q.vector(1), xb, rotation_, "RigidPointFace3DR");
    position_ = xb + rotation_ * a_;
  }
  leverArm_ = position_ - xb;
  const auto& uf = *q.vector(0);
  Vector3 A = currentPosition(uf, *face_[0]);
  Vector3 e1 = currentPosition(uf, *face_[1]) - A, e2 = currentPosition(uf, *face_[2]) - A;
  Vector3 normal = e1.cross(e2);
  double area2 = normal.norm(), length = e1.norm();
  if (!(area2 > 0.) || !(length > 0.)) THROW_EXCEPTION("RigidPointFace3DR: degenerate face");
  nc_ = normal / area2;
  t1_ = e1 / length;
  t2_ = nc_.cross(t1_);
  Vector3 d = position_ - A;
  gap_ = nc_.dot(d);
  contactPoint_ = position_ - gap_ * nc_;
  double d00 = e1.dot(e1), d01 = e1.dot(e2), d11 = e2.dot(e2);
  double d20 = d.dot(e1), d21 = d.dot(e2), det = d00 * d11 - d01 * d01;
  double lb = (d11 * d20 - d01 * d21) / det, lc = (d00 * d21 - d01 * d20) / det;
  barycentric_ << 1. - lb - lc, lb, lc;
}

void siconos::mechanics::fem::RigidPointFace3DR::computeh(
    const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::SiconosVector> y) {
  updateFrame(q);
  y(0) = gap_;
  if (y.size() > 1) {
    Vector3 d = position_ - currentPosition(*q.vector(0), *face_[0]);
    y(1) = t1_.dot(d);
    y(2) = t2_.dot(d);
  }
}

void siconos::mechanics::fem::RigidPointFace3DR::initialize(modeling::Interaction& inter) {
  sizeColumns(inter, inter.has2Bodies() ? 15 : 9, columns_, columnsValues_,
              "RigidPointFace3DR");
}

void siconos::mechanics::fem::RigidPointFace3DR::computeContactMatrix(
    const siconos::algebra::BlockVector& q) {
  updateFrame(q);
  auto& C = columnsValues_;
  for (std::size_t k = 0; k < 3; k++)
    setColumns(*face_[k], -barycentric_(static_cast<Eigen::Index>(k)), 3 * k, nc_, t1_, t2_,
               columns_, C);
  if (q.numberOfBlocks() > 1) {
    if (C.cols() != 15)
      THROW_EXCEPTION("RigidPointFace3DR: a rigid body in q but not in the interaction");
    auto nf = static_cast<siconos::algebra::Index>(q.vector(0)->size());
    const std::array<Vector3, 3> frame = {nc_, t1_, t2_};
    for (Eigen::Index row = 0; row < C.rows(); row++) {
      const Vector3& w = frame[static_cast<std::size_t>(row)];
      // angular velocity in the body frame
      Vector3 rw = rotation_.transpose() * leverArm_.cross(w);
      for (Eigen::Index k = 0; k < 3; k++) {
        C(row, 9 + k) = w(k);
        C(row, 12 + k) = rw(k);
      }
    }
    for (siconos::algebra::Index k = 0; k < 6; k++) columns_[9 + k] = nf + k;
  }
}

void siconos::mechanics::fem::RigidPointFace3DR::allocate_read_dynamical_systems_var_vectors(
    std::vector<std::shared_ptr<siconos::algebra::BlockVector>>& ds_vars,
    modeling::DynamicalSystem& ds1, modeling::DynamicalSystem& ds2) const {
  LagrangianR::allocate_read_dynamical_systems_var_vectors(ds_vars, ds1, ds2);
  insertNewtonEulerVars(ds_vars, ds1, ds2);
}

void siconos::mechanics::fem::RigidPointFace3DR::display() const {
  LagrangianR::display();
  std::cout << " point position: " << position_.transpose()
            << "\n contact point: " << contactPoint_.transpose()
            << "\n normal: " << nc_.transpose() << "\n gap: " << gap_
            << ", barycentric coordinates: " << barycentric_.transpose() << "\n";
}

void siconos::mechanics::fem::NodePlane3DR::display() const {
  LagrangianR::display();
  std::cout << " node position: " << position_.transpose()
            << "\n contact point: " << contactPoint_.transpose()
            << "\n normal: " << nc_.transpose() << "\n gap: " << gap_ << "\n";
}
