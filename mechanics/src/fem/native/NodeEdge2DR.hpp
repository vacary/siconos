// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file NodeEdge2DR.hpp
 */
#ifndef NodeEdge2DR_H
#define NodeEdge2DR_H

#include <vector>

#include "LagrangianScleronomousR.hpp"

namespace siconos::mechanics::fem {

class FENode;

/** Unilateral contact (with or without friction) between a node of a 2D finite element
 *  body and a boundary edge of another body of the same finite element solid (node to
 *  segment contact between deformable bodies, e.g. the bricks of a wall meshed in one
 *  mesh, one connected component per brick).
 *
 *  Dynamical system: one finite element solid (displacements u). The slave node is at
 *  P = X_P + u_P, the ends of the master edge at A = X_A + u_A and B = X_B + u_B. The
 *  edges of a body are oriented counterclockwise along its boundary, so its outward
 *  normal is on the right of A -> B:
 *  \f[ t = (B - A)/L, \quad L = \|B - A\|, \quad n = (t_y, -t_x). \f]
 *
 *  Output (size 1 for NewtonImpactNSL, 2 for NewtonImpactFrictionNSL):
 *  \f[ y_0 = g = n \cdot (P - A), \quad y_1 = s = t \cdot (P - A), \f]
 *  the signed distance of the node to the line of the edge (positive outside the master
 *  body) and the abscissa of its projection C = A + s t (0 <= s <= L inside the edge).
 *  y_1 is informative only (the friction law works on velocities).
 *
 *  Jacobian, with xi = s / L:
 *  \f[ H_N = n^T \text{ at } P, \ -(1 - \xi) n^T \text{ at } A, \ -\xi n^T \text{ at } B,
 *  \f]
 *  and H_T the same with t. H_N is the exact gradient of g (the variation of n with A and
 *  B gives the terms in xi); H_T v is the relative tangential velocity of the node with
 *  respect to the material point of the edge at C (linear interpolation of the edge).
 *
 *  H is stored by its 6 nonzero columns only (contactMatrixColumns, no dense H over all the
 *  dofs of the solid): supported by the global formulations (MoreauJeanGOSI,
 *  GlobalFrictionContact). The frame is computed from the positions at each evaluation. The
 * edge is chosen by the user or by FEContactDetection (see FemTools.hpp).
 */
class NodeEdge2DR : public modeling::LagrangianScleronomousR {
 public:
  using Vector2 = siconos::algebra::SiconosVector2;

 protected:
  /** slave node, ends of the master edge */
  std::shared_ptr<FENode> node_{nullptr}, a_{nullptr}, b_{nullptr};

  /** frame at the last evaluation */
  Vector2 position_ = Vector2::Zero();      // P
  Vector2 contactPoint_ = Vector2::Zero();  // C
  Vector2 nc_ = -Vector2::UnitY();          // n
  Vector2 tangent_ = Vector2::UnitX();      // t
  double gap_{0.}, abscissa_{0.}, length_{1.};

  /** H by its nonzero columns (LagrangianR::contactMatrixColumns): the dofs of P, A, B */
  std::vector<siconos::algebra::Index> columns_ = {};
  siconos::algebra::SiconosMatrix columnsValues_{};

  /** frame of the edge and projection of the node for the positions q */
  void updateFrame(const siconos::algebra::BlockVector& q);

 public:
  /** constructor
   *  @param node slave node
   *  @param a first end of the master edge
   *  @param b second end, the outward normal of the master body is on the right of a -> b
   */
  NodeEdge2DR(std::shared_ptr<FENode> node, std::shared_ptr<FENode> a,
              std::shared_ptr<FENode> b);

  virtual ~NodeEdge2DR() noexcept = default;

  /** change the master edge (same conventions as the constructor) */
  void setEdge(std::shared_ptr<FENode> a, std::shared_ptr<FENode> b);

  void computeh(const siconos::algebra::BlockVector& q,
                Eigen::Ref<siconos::algebra::SiconosVector> y) override;

  /** sizes the column form of H (no dense H) */
  void initialize(modeling::Interaction& inter) override;

  void computeContactMatrix(const siconos::algebra::BlockVector& q) override;

  /** H by its nonzero columns: the dofs of P, A and B */
  const siconos::algebra::SiconosMatrix* contactMatrixColumns(
      const std::vector<siconos::algebra::Index>*& columns) const override {
    columns = &columns_;
    return &columnsValues_;
  }

  inline std::shared_ptr<FENode> node() const { return node_; }
  inline std::shared_ptr<FENode> edgeStart() const { return a_; }
  inline std::shared_ptr<FENode> edgeEnd() const { return b_; }
  /** node position P at the last evaluation */
  inline const Vector2& position() const { return position_; }
  /** projection C of the node on the edge line at the last evaluation */
  inline const Vector2& contactPoint() const { return contactPoint_; }
  /** outward normal n of the master edge at the last evaluation */
  inline const Vector2& nc() const { return nc_; }
  /** tangent t of the edge at the last evaluation */
  inline const Vector2& tangent() const { return tangent_; }
  /** signed distance g at the last evaluation */
  inline double gap() const { return gap_; }
  /** abscissa s of C along the edge at the last evaluation */
  inline double abscissa() const { return abscissa_; }
  /** edge length L at the last evaluation */
  inline double length() const { return length_; }

  void display() const override;
};
}  // namespace siconos::mechanics::fem
#endif  // NodeEdge2DR_H
