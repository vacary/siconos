// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file SecondOrder.hpp
  SecondOrderDS class - Second Order Non Linear Dynamical Systems.
*/

#ifndef SECONDORDERDS_H
#define SECONDORDERDS_H

#include <memory>

#include "DynamicalSystem.hpp"

namespace siconos::modeling {

class BoundaryCondition;

/**

    Second Order non linear dynamical systems -  \f$ M(q) \dot v = F_{total}(v, q, t) + p \f$

    This class defines and computes a generic ndof-dimensional
    second order Non Linear Dynamical System of the form :

    \f[
     M(q) \dot v  = F_{total}(v, q, t)  + p \\
     \dot q = G(q,v)
    \f]

    where

    - \f$ q \in R^{ndof} \f$ is the set of the coordinates,
    - \f$ \dot q =v \in R^{ndof} \f$ the velocity,
    - \f$ \ddot q = \dot v \in R^{ndof} \f$ the acceleration, i. e. the second
    time derivative of the generalized coordinates.
    - \f$ p \in R^{ndof} \f$ the reaction forces due to the Non Smooth Interaction.
    - \f$ M(q) \in R^{ndof \times ndof} \f$ is the inertia term (access : mass() method).
    - \f$ F_{total}( \dot q , q , t) \in R^{ndof} \f$ are the forces (access totalForces()
    method).
    - \f$ z \in R^{zSize} \f$ is a vector of arbitrary algebraic variables, some
    sort of discrete state.

    q[i] is the derivative number i of q.
    Thus: q[0]= \f$ q \f$, global coordinates, q[1]= \f$ \dot q \f$, velocity,
    q[2]= \f$ \ddot q \f$, acceleration.

    The following operators (and their jacobians) can be plugged, in the usual way
    (see User Guide, 'User-defined plugins')

    - \f$ M(q) \f$ (computeMass(...))
    - \f$ F_{total}(v , q , t) \f$ (computeTotalForces(...))

    If required (e.g. for Event-Driven like simulation), formulation as a
    first-order system is also available, and writes:

    - \f$ n= 2 ndof \f$
    - \f$ x = \left[\begin{array}{c}q \\ \dot q\end{array}\right] \f$
    - rhs given by:

    \f[
      \dot x = \left[\begin{array}{c}
      \dot q\\
      \ddot q = M^{-1}(q)\left[F_{total}(v, q , t) + p \right]\\
      \end{array}\right]

    \f]

    - jacobian of the rhs, with respect to x

    \f[
       \nabla_{x}rhs(x,t) = \left[\begin{array}{cc}
       0  & I \\
       \nabla_{q}(M^{-1}(q)F_{total}l}(v, q , t)) &  \nabla_{\dot q}(M^{-1}(q)F_{total}(v, q ,
       t)) \\ \end{array}\right]

    \f]
    with the input due to the non smooth law:

    \f[
      \left[\begin{array}{c}
      0 \\
      p \end{array}\right]

    \f]

    In that case, use the following methods:
    - initRhs() to allocate/initialize memory for these new operators,
    - rhs() to get the rhs vector
    - computeRhs(), computeJacobianRhsOver_x() ..., to update the content of rhs, its
    jacobians ...

*/
class SecondOrderDS : public DynamicalSystem {
 protected:
  ACCEPT_SERIALIZATION(SecondOrderDS);

  // -- MEMBERS --

  /** number of degrees of freedom of the system */
  siconos::algebra::Index ndof_{0};

  /** "Reaction", generalized forces or impulses due to the non smooth law
   * The index corresponds to the kinematic
   * level of the corresponding constraints. It mainly depends on what the
   * simulation part want to store, but some rules have to be followed. For
   * instance :
   *  - for the constraints at the acceleration level, p_[2] stores the reaction
   * forces,
   *  - for the constraints at the veocity level,  p_[1] stores the (discrete)
   * reaction impulse
   *  - for the constraints at the position level, p_[0] stores the multiplier
   * for a constraint in position
   */
  siconos::algebra::blocks::SharedVector p_ = {nullptr, nullptr, nullptr};

  bool hasLUMass_{false};

  /** Boundary condition applied to a dynamical system*/
  std::shared_ptr<siconos::modeling::BoundaryCondition> boundaryConditions_{nullptr};

  /** Reaction to an applied boundary condition, see reactionToBoundaryConditions() */
  std::shared_ptr<siconos::algebra::SiconosVector> reactionToBoundaryConditions_{nullptr};

  // Rule of five
  SecondOrderDS() = default;
  SecondOrderDS(const SecondOrderDS&) = delete;
  SecondOrderDS& operator=(const SecondOrderDS&) = delete;
  SecondOrderDS(SecondOrderDS&&) = delete;
  SecondOrderDS& operator=(SecondOrderDS&&) = delete;

  /** minimal constructor, from state dimension
   *  result in \f$ \dot x = r \f$
   *
   *  \param dimension dimension of corresponding first order system
   *  \param ndof number of degrees of freedom
   */
  SecondOrderDS(siconos::algebra::Index dimension, siconos::algebra::Index ndof)
      : DynamicalSystem(dimension), ndof_(ndof) {};

 public:
  /** destructor */
  virtual ~SecondOrderDS() noexcept = default;

  /** \return a read-only view onto the nonsmooth force or impulse
   *
   *  \param level required level for p, default = 2
   */
  inline auto p_read(unsigned int level = 2) const {
    return siconos::algebra::ConstMapVectorType(p_[level]->data(), p_[level]->size());
  }

  /** \return nonsmooth force or impulse (pointer link)
   *
   *  \param level unsigned int, required level for p, default = 2
   */
  std::shared_ptr<siconos::algebra::SiconosVector> p(unsigned int level = 2) const {
    return p_[level];
  }

  /** \return nonsmooth force or impulse (only for pybind11/python bindings)
   *
   *  \param level unsigned int, required level for p, default = 2
   */
  siconos::algebra::SiconosVector& p_python(unsigned int level = 2) const {
    return *(p_[level]);
  }

  /** \return the number of degrees of freedom of the system */
  inline siconos::algebra::Index dimension() const override { return ndof_; }

  /** Fake function to access the dimension used to allocate iteration matrix
   *  in the integrators
   * Usually equal to ndof but might be larger (see fem).
   * \return number of degrees of freedom of the system
   */
  inline virtual siconos::algebra::Index real_size() const override { return ndof_; }

  /** \return a read-only view on the generalized coordinates of the system */
  virtual const siconos::algebra::ConstMapVectorType q_read() const = 0;

  /** \return the generalized coordinates of the system (pointer link) */
  virtual std::shared_ptr<siconos::algebra::SiconosVector> q() const = 0;

  // FP: override SecondOrderDS. Used only in visitors of MechanicsIO. To be reviewed ...
  virtual const siconos::algebra::ConstMapVectorType velocity_read() const = 0;

  /** \return the velocity (pointer link): \f$ \dot q \f$ or the twist (NewtonEulerDS) */
  virtual std::shared_ptr<siconos::algebra::SiconosVector> velocity() const = 0;

  /** \return the velocities stored in memory (the twists for a NewtonEulerDS) */
  virtual const siconos::algebra::SiconosMemory& velocityMemory() = 0;

  /** \return a read-only view on acceleration vector */
  virtual const siconos::algebra::ConstMapVectorType acceleration_read() const = 0;

  /** \return the acceleration vector (pointer link) */
  virtual std::shared_ptr<siconos::algebra::SiconosVector> acceleration() const = 0;

  /** get all the values of the state vector q stored in memory.
   *  note: not const due to SchatzmanPaoliOSI::initializeWorkVectorsForDS
   *
   *  \return a memory
   */
  virtual const siconos::algebra::SiconosMemory& qMemory() = 0;

  /** get forces in memory buff
   *
   *  \return pointer on a SiconosMemory
   */
  virtual const siconos::algebra::SiconosMemory& forcesMemory() = 0;

  /** initialize the SiconosMemory objects with a positive size.
   *
   *  \param size the size of the SiconosMemory. must be >= 0
   */
  void initMemory(siconos::algebra::blocks::size_type size) override = 0;

  /** set Boundary Conditions
   *
   *  \param newbd BoundaryConditions
   */
  virtual void setBoundaryConditions(
      std::shared_ptr<siconos::modeling::BoundaryCondition> newbd);

  /** get Boundary Conditions
   *
   *  \return std::shared_ptr<siconos::modeling::BoundaryCondition> pointer on a
   * BoundaryConditions
   */
  inline std::shared_ptr<siconos::modeling::BoundaryCondition> boundaryConditions() const {
    return boundaryConditions_;
  };

  /** set Reaction to Boundary Conditions
   *
   *  \param newrbd BoundaryConditions pointer
   */
  inline void setReactionToBoundaryConditions(
      std::shared_ptr<siconos::algebra::SiconosVector> newrbd) {
    reactionToBoundaryConditions_ = newrbd;
  };

  /** get the reaction to the boundary conditions, one value per prescribed velocity j.
   *
   *  It is the impulse exerted by the system on its supports over the last time step
   *  (computed by MoreauJeanOSI; divide by the time step to get a mean force):
   *  \f$ p_j + h F_{\theta,j} - (M (v_{k+1} - v_k))_j \f$
   *  with F the sum of the internal and external forces and p the impulse of the contacts.
   *  The impulse of the supports on the system is the opposite. For a body at rest held
   *  against its weight, the value is h times the weight. Zero before the first step.
   *
   *  \return pointer on the vector of the reactions
   */
  inline std::shared_ptr<siconos::algebra::SiconosVector> reactionToBoundaryConditions() {
    return reactionToBoundaryConditions_;
  };

  /** get the reaction to the boundary conditions, see reactionToBoundaryConditions()
   *
   *  \return the vector of the reactions
   */
  inline siconos::algebra::SiconosVector& reactionToBoundaryConditions_python() {
    return *reactionToBoundaryConditions_;
  };

  /** \name Operators of the one-step integrators
   *
   *  An integrator holds the coefficients of its scheme and the dynamical system its
   *  operators and their storage (dense, sparse, diagonal, 6x6 ...): the integrator needs
   *  neither the type of the system nor the type of its matrices.
   *
   *  With \f$ F_{total}(v,q,t) \f$ the forces, \f$ C = -\nabla_v F_{total} \f$ and
   *  \f$ K = -\nabla_q F_{total} \f$ (\f$ -\nabla_q F_{total}\, T(q) \f$ for a NewtonEulerDS).
   *  The vectors v and out have the size real_size(), out is always incremented. See
   *  docs/devel/TIME_STEPPING_SCHEMES.md#ds-operators.
   *
   *  @{
   */

  /** \return true if M, C and K are diagonal: the iteration matrix is then inverted
   *  term by term */
  virtual bool hasDiagonalOperators() const { return false; }

  /** \return true if the sparse overload of assembleIterationMatrix is implemented */
  virtual bool hasSparseIterationMatrix() const { return false; }

  /** update the mass matrix for the current q (nothing if it is constant) */
  virtual void updateMass() {}

  /** out += M v, with the last computed mass (identity if no mass is set)
   *  \param v vector
   *  \param[in,out] out result */
  virtual void addMassTimes(const Eigen::Ref<const siconos::algebra::SiconosVector>& v,
                            Eigen::Ref<siconos::algebra::SiconosVector> out) const = 0;

  /** out += coef C v, linear systems only (isLinear())
   *  \param v vector
   *  \param coef coefficient
   *  \param[in,out] out result */
  virtual void addDampingTimes(const Eigen::Ref<const siconos::algebra::SiconosVector>& v,
                               double coef,
                               Eigen::Ref<siconos::algebra::SiconosVector> out) const;

  /** out += coef K q, linear systems only (isLinear())
   *  \param q vector
   *  \param coef coefficient
   *  \param[in,out] out result */
  virtual void addStiffnessTimes(const Eigen::Ref<const siconos::algebra::SiconosVector>& q,
                                 double coef,
                                 Eigen::Ref<siconos::algebra::SiconosVector> out) const;

  /** out += coef F_ext(t), linear systems only (isLinear())
   *  \param time time
   *  \param coef coefficient
   *  \param[in,out] out result */
  virtual void addExternalForces(double time, double coef,
                                 Eigen::Ref<siconos::algebra::SiconosVector> out);

  /** \return true if the system has forces (F_total has been computed once and is stored in
   *  forcesMemory()) */
  virtual bool hasForces() const = 0;

  /** compute \f$ F_{total}(v,q,t) \f$, saved in the system
   *  \param v velocity
   *  \param q position
   *  \param time time */
  virtual void computeForces(const Eigen::Ref<const siconos::algebra::SiconosVector>& v,
                             const Eigen::Ref<const siconos::algebra::SiconosVector>& q,
                             double time) = 0;

  /** out += coef F_total, the last computed forces (computeForces())
   *  \param coef coefficient
   *  \param[in,out] out result */
  virtual void addForces(double coef,
                         Eigen::Ref<siconos::algebra::SiconosVector> out) const = 0;

  /** position reached from the beginning of the step \f$ q_k \f$ (qMemory()) with the
   *  increment \f$ a v + b v_k \f$: \f$ q = q_k + a v + b v_k \f$, or the composition of
   *  \f$ q_k \f$ with the exponential of the increment (NewtonEulerDS)
   *  \param a coefficient of v
   *  \param v velocity
   *  \param b coefficient of the velocity at the beginning of the step
   *  \param[out] q position (of the size of q()) */
  virtual void computePosition(double a,
                               const Eigen::Ref<const siconos::algebra::SiconosVector>& v,
                               double b, siconos::algebra::SiconosVector& q) = 0;

  /** \f$ W = c_M M + c_C C + c_K K \f$ for the current state (dense)
   *  \param time time
   *  \param cM coefficient of M
   *  \param cC coefficient of C
   *  \param cK coefficient of K
   *  \param[out] W matrix real_size() x real_size(), overwritten */
  virtual void assembleIterationMatrix(double time, double cM, double cC, double cK,
                                       siconos::algebra::SiconosDenseMatrix& W) = 0;

  /** same matrix, sparse: only if hasSparseIterationMatrix()
   *  \param time time
   *  \param cM coefficient of M
   *  \param cC coefficient of C
   *  \param cK coefficient of K
   *  \param[out] W compressed matrix, overwritten */
  virtual void assembleIterationMatrix(double time, double cM, double cC, double cK,
                                       siconos::algebra::SiconosSparseMatrix& W);
  /** @} */

  /**
      Allocate memory and lu-factorize the mass of the system.
      Useful for some integrators with system inversion involving the mass
  */
  virtual void init_lu_mass() = 0;

  /** \f$ x = M(q)^{-1} x \f$, with the mass at the current position (identity if no mass is
   *  set). Default: exception.
   *
   *  \param[in,out] x a vector of size dimension()
   */
  virtual void solveMass(Eigen::Ref<siconos::algebra::SiconosVector> x);

  bool hasLUMass() const { return hasLUMass_; }
};
}  // namespace siconos::modeling

#endif  // LAGRANGIANDS_H
