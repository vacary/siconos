// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file VertexPlaneR.hpp
  \brief Contact between a vertex of a rigid body and a fixed plane
*/
#ifndef VertexPlaneR_hpp
#define VertexPlaneR_hpp

#include "ContactR.hpp"
#include "ContactVelocityAngularVelocityR.hpp"
#include "RotationQuaternion.hpp"
#include "SiconosVector.hpp"

namespace siconos::collision {

/** \brief Contact between a vertex of a rigid body and a fixed plane
 *
 *  With p the vertex in the frame of the body, A a point of the plane and n its unit normal,
 *  \f[ g(q) = n \cdot (x_G + R(q)\, p - A) \f]
 *  The gap is a smooth function of the position, without approximation: the contact point is
 *  the vertex, and not a point given by a detection at the beginning of the step. The velocity
 *  \f$ \dot g \f$ is the normal velocity of the contact.
 *
 *  Base: ContactR (friction, size 3) or ContactVelocityAngularVelocityR (rolling friction,
 *  size 5, and spinning friction, size 6).
 *
 *  See docs/devel/TERRAIN_CONTACT.md.
 */
template <class Base>
class VertexPlaneRelation : public Base {
  siconos::algebra::SiconosVector3 origin_;

 public:
  /** constructor
   *  \param vertex the vertex, in the frame of the body
   *  \param origin a point of the plane
   *  \param normal unit normal of the plane, towards the free side */
  VertexPlaneRelation(const siconos::algebra::SiconosVector3& vertex,
                      const siconos::algebra::SiconosVector3& origin,
                      const siconos::algebra::SiconosVector3& normal)
      : origin_{origin} {
    this->relPc1_ = vertex;
    this->relPc2_ = origin;
    this->relNc_ = normal;
    this->nc_ = normal;
  }

  virtual ~VertexPlaneRelation() noexcept = default;

  void computeh(const Eigen::Ref<const siconos::algebra::SiconosVector7>& q1,
                const std::optional<Eigen::Ref<const siconos::algebra::SiconosVector7>>&,
                Eigen::Ref<siconos::algebra::SiconosVector> y) override {
    siconos::algebra::SiconosMatrix33 R;
    siconos::geometry::computeRotationMatrix(q1, R);
    this->contactPoint1_ = q1.template head<3>() + R * this->relPc1_;
    const double gap = this->relNc_.dot(this->contactPoint1_ - origin_);
    this->contactPoint2_ = this->contactPoint1_ - gap * this->relNc_;
    this->nc_ = this->relNc_;
    y.setZero();
    y(0) = gap;
  }
};

using VertexPlaneR = VertexPlaneRelation<ContactR>;
using VertexPlaneVelocityAngularVelocityR =
    VertexPlaneRelation<ContactVelocityAngularVelocityR>;

}  // namespace siconos::collision
#endif
