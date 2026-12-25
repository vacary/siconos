// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NodeEdge2DR.hpp"

#include <iostream>

#include "BlockVector.hpp"
#include "FENode.hpp"
#include "SiconosException.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

siconos::mechanics::fem::NodeEdge2DR::NodeEdge2DR(std::shared_ptr<FENode> node,
                                                  std::shared_ptr<FENode> a,
                                                  std::shared_ptr<FENode> b)
    : LagrangianScleronomousR(), node_(node) {
  if (!node_) THROW_EXCEPTION("NodeEdge2DR: null node");
  setEdge(a, b);
}

void siconos::mechanics::fem::NodeEdge2DR::setEdge(std::shared_ptr<FENode> a,
                                                   std::shared_ptr<FENode> b) {
  if (!a || !b) THROW_EXCEPTION("NodeEdge2DR: null edge node");
  if (a == b || a == node_ || b == node_)
    THROW_EXCEPTION("NodeEdge2DR: the node and the two ends of the edge must differ");
  a_ = a;
  b_ = b;
}

void siconos::mechanics::fem::NodeEdge2DR::updateFrame(
    const siconos::algebra::BlockVector& q) {
  const auto& u = *q.vector(0);
  auto position = [&u](const FENode& nd) {
    auto dofs = nd.global_dof_index();
    return Vector2(nd.x() + u(dofs[0]), nd.y() + u(dofs[1]));
  };
  position_ = position(*node_);
  Vector2 A = position(*a_);
  Vector2 ab = position(*b_) - A;
  length_ = ab.norm();
  if (!(length_ > 0.)) THROW_EXCEPTION("NodeEdge2DR: edge of zero length");
  tangent_ = ab / length_;
  nc_ << tangent_.y(), -tangent_.x();
  Vector2 d = position_ - A;
  gap_ = nc_.dot(d);
  abscissa_ = tangent_.dot(d);
  contactPoint_ = A + abscissa_ * tangent_;
}

void siconos::mechanics::fem::NodeEdge2DR::computeh(
    const siconos::algebra::BlockVector& q, Eigen::Ref<siconos::algebra::SiconosVector> y) {
  updateFrame(q);
  y(0) = gap_;
  if (y.size() > 1) y(1) = abscissa_;
}

void siconos::mechanics::fem::NodeEdge2DR::computeContactMatrix(
    const siconos::algebra::BlockVector& q) {
  updateFrame(q);
  auto& H = *contactMatrix_view_;
  const double xi = abscissa_ / length_;
  const bool friction = H.rows() > 1;
  // the three nodes are distinct: each entry is written once
  auto set = [&](const FENode& nd, double w) {
    auto dofs = nd.global_dof_index();
    H(0, dofs[0]) = w * nc_.x();
    H(0, dofs[1]) = w * nc_.y();
    if (friction) {
      H(1, dofs[0]) = w * tangent_.x();
      H(1, dofs[1]) = w * tangent_.y();
    }
  };
  for (const auto& nd : written_)  // columns of a previous edge
    if (nd) set(*nd, 0.);
  set(*node_, 1.);
  set(*a_, -(1. - xi));
  set(*b_, -xi);
  written_ = {node_, a_, b_};
}

void siconos::mechanics::fem::NodeEdge2DR::display() const {
  LagrangianR::display();
  std::cout << " node position: " << position_.transpose()
            << "\n contact point: " << contactPoint_.transpose()
            << "\n normal: " << nc_.transpose() << "\n tangent: " << tangent_.transpose()
            << "\n gap: " << gap_ << ", abscissa: " << abscissa_ << " / " << length_ << "\n";
}
