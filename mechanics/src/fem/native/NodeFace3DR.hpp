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
 *  Dynamical system: one finite element solid (displacements u). The slave node is at
 *  P = X_P + u_P, the vertices of the master face at A, B, C (same convention). The face is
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
 *  H is stored by its 12 nonzero columns only (contactMatrixColumns, no dense H over all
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
 *  solid and a fixed plane (point O, unit normal n towards the solid).
 *
 *  Output (size 1 or 3): g = n . (P - O), then t_1 . (P - O), t_2 . (P - O) (informative),
 *  with (t_1, t_2, n) an orthonormal frame. H = n^T, t_1^T, t_2^T at the node, stored by its
 *  3 columns (contactMatrixColumns).
 */
class NodePlane3DR : public modeling::LagrangianScleronomousR {
 public:
  using Vector3 = siconos::algebra::SiconosVector3;

 protected:
  std::shared_ptr<FENode> node_{nullptr};
  Vector3 origin_ = Vector3::Zero();
  Vector3 nc_ = Vector3::UnitZ(), t1_ = Vector3::UnitX(), t2_ = Vector3::UnitY();
  std::vector<siconos::algebra::Index> columns_ = {};
  siconos::algebra::SiconosMatrix columnsValues_{};

 public:
  /** constructor
   *  @param node node of the solid
   *  @param origin a point of the plane
   *  @param normal normal of the plane, towards the solid (normalized here)
   */
  NodePlane3DR(std::shared_ptr<FENode> node, const Vector3& origin, const Vector3& normal);

  virtual ~NodePlane3DR() noexcept = default;

  void computeh(const siconos::algebra::BlockVector& q,
                Eigen::Ref<siconos::algebra::SiconosVector> y) override;

  void initialize(modeling::Interaction& inter) override;

  void computeContactMatrix(const siconos::algebra::BlockVector& q) override;

  const siconos::algebra::SiconosMatrix* contactMatrixColumns(
      const std::vector<siconos::algebra::Index>*& columns) const override {
    columns = &columns_;
    return &columnsValues_;
  }

  inline std::shared_ptr<FENode> node() const { return node_; }
  inline const Vector3& nc() const { return nc_; }
  inline const Vector3& origin() const { return origin_; }
};
}  // namespace siconos::mechanics::fem
#endif  // NodeFace3DR_H
