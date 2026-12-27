// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file NodeFace3DR.hpp
 */
#ifndef NodeFace3DR_H
#define NodeFace3DR_H

#include <array>
#include <vector>

#include "LagrangianScleronomousR.hpp"

namespace siconos::mechanics::fem {

class FENode;

/** Unilateral contact (with or without friction) between a node of a 3D finite element
 *  body and a triangular boundary face of another body of the same finite element solid
 *  (node to face contact between deformable bodies, e.g. the blocks of a 3D wall meshed in
 *  one mesh, one connected component per block).
 *
 *  Dynamical systems: one finite element solid (displacements u), or two, the solid of the
 *  node and then the solid of the face (two blocks of q, each with its own dofs, e.g. two
 *  blocks of a wall with different materials). The slave node is at P = X_P + u_P, the
 *  vertices of the master face at A, B, C (same convention). The face is
 *  oriented so that its outward normal (outside the master body) is
 *  \f[ n = \frac{(B - A) \times (C - A)}{\|(B - A) \times (C - A)\|}, \f]
 *  with the tangent frame t_1 = (B - A)/\|B - A\|, t_2 = n \times t_1.
 *
 *  Output (size 1 for NewtonImpactNSL, 3 for NewtonImpactFrictionNSL):
 *  \f[ y_0 = g = n \cdot (P - A), \quad y_1 = t_1 \cdot (P - A), \quad
 *      y_2 = t_2 \cdot (P - A), \f]
 *  the signed distance of the node to the plane of the face (positive outside the master
 *  body) and the coordinates of its projection Q = P - g n in the frame of the face. y_1 and
 *  y_2 are informative only (the friction law works on velocities).
 *
 *  Jacobian, with (lambda_A, lambda_B, lambda_C) the barycentric coordinates of Q in the
 *  triangle (inside the face when all are nonnegative):
 *  \f[ H_N = n^T \text{ at } P, \ -\lambda_A n^T \text{ at } A, \ -\lambda_B n^T \text{ at }
 *  B, \ -\lambda_C n^T \text{ at } C, \f]
 *  and H_{T_1}, H_{T_2} the same with t_1, t_2. H_N is the exact gradient of g (the
 *  variation of n with A, B and C gives the barycentric weights, as in NodeEdge2DR); H_T v
 *  is the relative tangential velocity of the node with respect to the material point of
 *  the face at Q (linear interpolation on the face).
 *
 *  H is stored by its 12 nonzero columns only (with two solids, the columns of A, B, C
 *  follow the dofs of the solid of the node) (contactMatrixColumns, no dense H over all
 *  the dofs of the solid): supported by the global formulations (MoreauJeanGOSI,
 *  GlobalFrictionContact). The frame is computed from the positions at each evaluation. The
 *  face is chosen by the user or by FEContactDetection3D.
 */
class NodeFace3DR : public modeling::LagrangianScleronomousR {
 public:
  using Vector3 = siconos::algebra::SiconosVector3;
  using NodePtr = std::shared_ptr<FENode>;

 protected:
  /** slave node, vertices of the master face */
  NodePtr node_{nullptr};
  std::array<NodePtr, 3> face_ = {nullptr, nullptr, nullptr};

  /** frame at the last evaluation */
  Vector3 position_ = Vector3::Zero();      // P
  Vector3 contactPoint_ = Vector3::Zero();  // Q
  Vector3 nc_ = -Vector3::UnitZ();          // n
  Vector3 t1_ = Vector3::UnitX(), t2_ = Vector3::UnitY();
  double gap_{0.};
  Vector3 barycentric_ = Vector3::Constant(1. / 3.);

  /** H by its nonzero columns (LagrangianR::contactMatrixColumns): the dofs of P, A, B, C */
  std::vector<siconos::algebra::Index> columns_ = {};
  siconos::algebra::SiconosMatrix columnsValues_{};

  /** frame of the face and projection of the node for the positions q */
  void updateFrame(const siconos::algebra::BlockVector& q);

 public:
  /** constructor
   *  @param node slave node
   *  @param a, b, c vertices of the master face, (b - a) x (c - a) along the outward normal
   *   of the master body
   */
  NodeFace3DR(NodePtr node, NodePtr a, NodePtr b, NodePtr c);

  virtual ~NodeFace3DR() noexcept = default;

  /** change the master face (same conventions as the constructor) */
  void setFace(NodePtr a, NodePtr b, NodePtr c);

  void computeh(const siconos::algebra::BlockVector& q,
                Eigen::Ref<siconos::algebra::SiconosVector> y) override;

  /** sizes the column form of H (no dense H) */
  void initialize(modeling::Interaction& inter) override;

  void computeContactMatrix(const siconos::algebra::BlockVector& q) override;

  /** H by its nonzero columns: the dofs of P, A, B and C */
  const siconos::algebra::SiconosMatrix* contactMatrixColumns(
      const std::vector<siconos::algebra::Index>*& columns) const override {
    columns = &columns_;
    return &columnsValues_;
  }

  inline NodePtr node() const { return node_; }
  inline const std::array<NodePtr, 3>& face() const { return face_; }
  /** node position P at the last evaluation */
  inline const Vector3& position() const { return position_; }
  /** projection Q of the node on the plane of the face at the last evaluation */
  inline const Vector3& contactPoint() const { return contactPoint_; }
  /** outward normal n of the master face at the last evaluation */
  inline const Vector3& nc() const { return nc_; }
  /** tangents t_1, t_2 of the face at the last evaluation */
  inline const Vector3& tangent1() const { return t1_; }
  inline const Vector3& tangent2() const { return t2_; }
  /** signed distance g at the last evaluation */
  inline double gap() const { return gap_; }
  /** barycentric coordinates of Q in (A, B, C) at the last evaluation */
  inline const Vector3& barycentric() const { return barycentric_; }

  void display() const override;
};

/** Unilateral contact (with or without friction) between a node of a 3D finite element
 *  solid and a plane, fixed or attached to a rigid body.
 *
 *  Dynamical systems: the finite element solid (the node at P = X + u_node) and,
 *  optionally, a rigid body: either q_b = (x_b, theta), x_b its reference point and theta
 *  a rotation vector (a LagrangianDS of size 6, e.g. a LagrangianLinearTIDS), or a
 *  NewtonEulerDS (q_b = (x_b, quaternion), the angular velocity omega in the body frame:
 *  the face of a convex piece of a rigid body, FEContactDetection3D). The plane is
 *  given by a point a and a unit normal n_0 towards the solid, in the body frame (in the
 *  world frame without a body); with R = exp([theta]x) the rotation of the body,
 *  \f$ A = x_b + R a \f$, \f$ n = R n_0 \f$, and (t_1, t_2, n) = R (t_{1,0}, t_{2,0}, n_0)
 *  an orthonormal frame.
 *
 *  Output (size 1 or 3): g = n . (P - A), then t_1 . (P - A), t_2 . (P - A) (informative).
 *  H (rows n, t_1, t_2), stored by its nonzero columns (contactMatrixColumns): the 3 dofs
 *  of the node, then the 6 dofs of the body if any,
 *  \f[ H_N = [\, n^T \;|\; -n^T,\ -(r \times n)^T \,], \quad
 *      H_{T_k} = [\, t_k^T \;|\; -t_k^T,\ -(r \times t_k)^T \,], \f]
 *  with r = C - x_b the lever arm of the projection C = P - g n of the node on the plane.
 *  H v is the velocity of the node relative to the material point of the body at C if the
 *  angular velocity of the body is the time derivative of theta, which holds for small
 *  rotations (e.g. a loading slab whose rotation is held by stiff springs); H_N is then the
 *  exact gradient of g (P - C is along n). With a NewtonEulerDS, the columns of omega are
 *  \f$ -(R^T (r \times w))^T \f$ (w = n, t_1, t_2): H v is then the exact relative
 *  velocity.
 */
class NodePlane3DR : public modeling::LagrangianScleronomousR {
 public:
  using Vector3 = siconos::algebra::SiconosVector3;

 protected:
  std::shared_ptr<FENode> node_{nullptr};
  /** plane in the body frame (world frame without a body) */
  Vector3 a_ = Vector3::Zero();
  Vector3 n0_ = Vector3::UnitZ(), t10_ = Vector3::UnitX(), t20_ = Vector3::UnitY();
  /** world frame at the last evaluation */
  Vector3 origin_ = Vector3::Zero(), position_ = Vector3::Zero(),
          contactPoint_ = Vector3::Zero(), leverArm_ = Vector3::Zero();
  Vector3 nc_ = Vector3::UnitZ(), t1_ = Vector3::UnitX(), t2_ = Vector3::UnitY();
  double gap_{0.};
  std::vector<siconos::algebra::Index> columns_ = {};
  siconos::algebra::SiconosMatrix columnsValues_{};
  /** rotation of the body at the last evaluation; true for a NewtonEulerDS body */
  Eigen::Matrix3d rotation_ = Eigen::Matrix3d::Identity();
  bool quaternionBody_{false};

  /** world frame of the plane and projection of the node for the positions q */
  void updateFrame(const siconos::algebra::BlockVector& q);

 public:
  /** constructor
   *  @param node node of the solid
   *  @param origin a point of the plane (body frame, world frame for a fixed plane)
   *  @param normal normal of the plane, towards the solid (normalized here)
   */
  NodePlane3DR(std::shared_ptr<FENode> node, const Vector3& origin, const Vector3& normal);

  virtual ~NodePlane3DR() noexcept = default;

  void computeh(const siconos::algebra::BlockVector& q,
                Eigen::Ref<siconos::algebra::SiconosVector> y) override;

  /** sizes the column form of H: 3 columns, 9 with a rigid body */
  void initialize(modeling::Interaction& inter) override;

  void computeContactMatrix(const siconos::algebra::BlockVector& q) override;

  const siconos::algebra::SiconosMatrix* contactMatrixColumns(
      const std::vector<siconos::algebra::Index>*& columns) const override {
    columns = &columns_;
    return &columnsValues_;
  }

  /** the variables of the solid and of the body, a NewtonEulerDS included (q, twist,
   *  p: LagrangianR links the Lagrangian systems only) */
  void allocate_read_dynamical_systems_var_vectors(
      std::vector<std::shared_ptr<siconos::algebra::BlockVector>>& ds_vars,
      modeling::DynamicalSystem& ds1, modeling::DynamicalSystem& ds2) const override;

  inline std::shared_ptr<FENode> node() const { return node_; }
  /** normal of the plane (world frame) at the last evaluation */
  inline const Vector3& nc() const { return nc_; }
  /** tangents of the plane (world frame) at the last evaluation */
  inline const Vector3& tangent1() const { return t1_; }
  inline const Vector3& tangent2() const { return t2_; }
  /** the point A of the plane (world frame) at the last evaluation */
  inline const Vector3& origin() const { return origin_; }
  /** node position P at the last evaluation */
  inline const Vector3& position() const { return position_; }
  /** projection C of the node on the plane at the last evaluation */
  inline const Vector3& contactPoint() const { return contactPoint_; }
  /** signed distance g at the last evaluation */
  inline double gap() const { return gap_; }

  void display() const override;
};

/** Unilateral contact (with or without friction) between a point of a rigid body (a vertex
 *  of one of its convex pieces) and a triangular boundary face of a 3D finite element body
 *  (the rigid point is the slave, the deformable face the master: the corner of a rigid
 *  block on the face of a deformable one, where no node of the face is under the block).
 *
 *  Dynamical systems: the finite element solid of the face (displacements u) and,
 *  optionally, the rigid body, a NewtonEulerDS (q_b = (x_b, quaternion), the angular
 *  velocity omega in the body frame); without a body, the point is fixed. The point is
 *  given in the body frame (world frame without a body): \f$ P = x_b + R a \f$. The face
 *  (A, B, C), its frame (n, t_1, t_2), the output and the barycentric coordinates
 *  (lambda_A, lambda_B, lambda_C) of the projection Q = P - g n are those of NodeFace3DR:
 *  \f[ y_0 = g = n \cdot (P - A), \quad y_1 = t_1 \cdot (P - A), \quad
 *      y_2 = t_2 \cdot (P - A). \f]
 *  H (rows w = n, t_1, t_2), stored by its nonzero columns (contactMatrixColumns): the 9
 *  dofs of A, B, C, then the 6 dofs of the body if any,
 *  \f[ H_w = [\, -\lambda_A w^T, -\lambda_B w^T, -\lambda_C w^T \;|\; w^T,\
 *      (R^T (r \times w))^T \,], \f]
 *  with r = P - x_b: H v is the velocity of the rigid point relative to the material point
 *  of the face at Q, and H_N the exact gradient of g. The face is chosen by
 *  FEContactDetection3D.
 */
class RigidPointFace3DR : public modeling::LagrangianScleronomousR {
 public:
  using Vector3 = siconos::algebra::SiconosVector3;
  using NodePtr = std::shared_ptr<FENode>;

 protected:
  /** the point in the body frame (world frame without a body) */
  Vector3 a_ = Vector3::Zero();
  std::array<NodePtr, 3> face_ = {nullptr, nullptr, nullptr};
  /** frame at the last evaluation */
  Vector3 position_ = Vector3::Zero(), contactPoint_ = Vector3::Zero(),
          leverArm_ = Vector3::Zero();
  Vector3 nc_ = Vector3::UnitZ(), t1_ = Vector3::UnitX(), t2_ = Vector3::UnitY();
  double gap_{0.};
  Vector3 barycentric_ = Vector3::Constant(1. / 3.);
  Eigen::Matrix3d rotation_ = Eigen::Matrix3d::Identity();
  std::vector<siconos::algebra::Index> columns_ = {};
  siconos::algebra::SiconosMatrix columnsValues_{};

  void updateFrame(const siconos::algebra::BlockVector& q);

 public:
  /** constructor
   *  @param point the point, in the body frame (world frame for a fixed point)
   *  @param a, b, c vertices of the face, (b - a) x (c - a) along the outward normal of
   *   the finite element body
   */
  RigidPointFace3DR(const Vector3& point, NodePtr a, NodePtr b, NodePtr c);

  virtual ~RigidPointFace3DR() noexcept = default;

  /** change the face (same conventions as the constructor) */
  void setFace(NodePtr a, NodePtr b, NodePtr c);

  void computeh(const siconos::algebra::BlockVector& q,
                Eigen::Ref<siconos::algebra::SiconosVector> y) override;

  /** sizes the column form of H: 9 columns, 15 with a rigid body */
  void initialize(modeling::Interaction& inter) override;

  void computeContactMatrix(const siconos::algebra::BlockVector& q) override;

  const siconos::algebra::SiconosMatrix* contactMatrixColumns(
      const std::vector<siconos::algebra::Index>*& columns) const override {
    columns = &columns_;
    return &columnsValues_;
  }

  /** the variables of the solid and of the body (NewtonEulerDS, see NodePlane3DR) */
  void allocate_read_dynamical_systems_var_vectors(
      std::vector<std::shared_ptr<siconos::algebra::BlockVector>>& ds_vars,
      modeling::DynamicalSystem& ds1, modeling::DynamicalSystem& ds2) const override;

  /** the point in the body frame (world frame for a fixed point) */
  inline const Vector3& point() const { return a_; }
  inline const std::array<NodePtr, 3>& face() const { return face_; }
  /** position P of the point at the last evaluation */
  inline const Vector3& position() const { return position_; }
  /** projection Q of the point on the plane of the face at the last evaluation */
  inline const Vector3& contactPoint() const { return contactPoint_; }
  /** outward normal n of the face at the last evaluation */
  inline const Vector3& nc() const { return nc_; }
  inline const Vector3& tangent1() const { return t1_; }
  inline const Vector3& tangent2() const { return t2_; }
  inline double gap() const { return gap_; }
  inline const Vector3& barycentric() const { return barycentric_; }

  void display() const override;
};
}  // namespace siconos::mechanics::fem
#endif  // NodeFace3DR_H
