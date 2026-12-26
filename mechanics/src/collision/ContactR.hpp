// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef ContactR_hpp
#define ContactR_hpp

#include "NewtonEulerVelocityR.hpp"
#include "SiconosVector.hpp"

namespace siconos::algebra {
class BlockVector;
}

namespace siconos::collision {
class BodyShapeRecord;

class ContactR : public siconos::modeling::NewtonEulerVelocityR {
 private:
  ACCEPT_SERIALIZATION(ContactR);

 public:
  /** destructor */
  virtual ~ContactR() noexcept = default;

  /* For users that may require extra information about contacts. */
  std::shared_ptr<siconos::collision::BodyShapeRecord> bodyShapeRecordA{nullptr};
  std::shared_ptr<siconos::collision::BodyShapeRecord> bodyShapeRecordB{nullptr};

  /**
     to compute the output y = h(q) of the Relation

      \param[in] q1 generalized coordinates vector of the fist dynamical system involved
      in the relation
      \param[in] q2 generalized coordinates vector of the second dynamical system
      involved in the relation
      \param[in,out] y the resulting vector
  */
  virtual void computeh(
      const Eigen::Ref<const siconos::algebra::SiconosVector7>& q1,
      const std::optional<Eigen::Ref<const siconos::algebra::SiconosVector7>>& q2,
      Eigen::Ref<siconos::algebra::SiconosVector> y) override;

  /** Update this contact point information.
   *
   *  \param pos1 Position on ds1 in ds1 frame.
   *  \param pos2 Position on ds2 in ds2 frame (or world frame if ds2=null).
   *  \param normal Normal in ds2 frame (or world frame if ds2=null).
   */
  virtual void updateContactPoints(const siconos::algebra::SiconosVector3& pos1,
                                   const siconos::algebra::SiconosVector3& pos2,
                                   const siconos::algebra::SiconosVector3& normal);

  /** Set the contact points and the normal in the world frame (before the interaction
   *  is initialized, e.g. by a contact detection, together with updateContactPoints: the
   *  relation then evaluates its contact frame and H at once; h(q) updates them from the
   *  relative points afterwards).
   *  \param pc1 point on body 1, \param pc2 point on body 2, \param nc unit normal from
   *  body 2 towards body 1 */
  void setAbsoluteContactPoints(const siconos::algebra::SiconosVector3& pc1,
                                const siconos::algebra::SiconosVector3& pc2,
                                const siconos::algebra::SiconosVector3& nc) {
    contactPoint1_ = pc1;
    contactPoint2_ = pc2;
    nc_ = nc;
  }

  virtual void preDelete() {}

  void display() const override;
  virtual void accept(modeling::relations::Visitor& tourist) const override {
    tourist.visit(*this);
  }
};
}  // namespace siconos::collision
#endif
