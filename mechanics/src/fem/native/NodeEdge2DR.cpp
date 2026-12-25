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
#include "Interaction.hpp"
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

void siconos::mechanics::fem::NodeEdge2DR::initialize(modeling::Interaction& inter) {
  columnsValues_ = siconos::algebra::SiconosMatrix::Zero(inter.dimension(), 6);
  columns_.assign(6, 0);
}

void siconos::mechanics::fem::NodeEdge2DR::computeContactMatrix(
    const siconos::algebra::BlockVector& q) {
  updateFrame(q);
  const double xi = abscissa_ / length_;
  const bool friction = columnsValues_.rows() > 1;
  auto set = [&](const FENode& nd, double w, std::size_t j) {
    auto dofs = nd.global_dof_index();
    columns_[j] = dofs[0];
    columns_[j + 1] = dofs[1];
    const auto k = static_cast<siconos::algebra::Index>(j);
    columnsValues_(0, k) = w * nc_.x();
    columnsValues_(0, k + 1) = w * nc_.y();
    if (friction) {
      columnsValues_(1, k) = w * tangent_.x();
      columnsValues_(1, k + 1) = w * tangent_.y();
    }
  };
  set(*node_, 1., 0);
  set(*a_, -(1. - xi), 2);
  set(*b_, -xi, 4);
}

void siconos::mechanics::fem::NodeEdge2DR::display() const {
  LagrangianR::display();
  std::cout << " node position: " << position_.transpose()
            << "\n contact point: " << contactPoint_.transpose()
            << "\n normal: " << nc_.transpose() << "\n tangent: " << tangent_.transpose()
            << "\n gap: " << gap_ << ", abscissa: " << abscissa_ << " / " << length_ << "\n";
}
