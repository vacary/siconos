// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file HybridTimeStepping.hpp
 *  \brief Time-stepping simulation with a Runge-Kutta method in the smooth parts of the motion
 */
#ifndef HybridTimeStepping_H
#define HybridTimeStepping_H

#include <functional>
#include <limits>
#include <memory>
#include <vector>

#include "HybridFriction.hpp"
#include "RungeKutta.hpp"
#include "TimeStepping.hpp"

namespace siconos::modeling {
class Interaction;
class NewtonEulerDS;
class SecondOrderDS;
}  // namespace siconos::modeling

namespace siconos::integrators {
class MoreauJeanOSI;
}

namespace siconos::simulation {

/** Parameters of the critical intervals, the short intervals which contain the impacts */
struct CriticalIntervalOptions {
  /** a characteristic time tau of the problem. No default value: with it, the length of the
   *  intervals does not depend on the unit of time */
  double characteristic_time{std::numeric_limits<double>::quiet_NaN()};
  /** true: length in h^{p+1}, the local order of the method (Acary, 2012). false: h^p, enough
   *  for the global order p, since the number of impacts does not grow as 1/h */
  bool local_order{true};
  /** smallest length. 0: from the final time and the round-off errors */
  double minimal_length{0.};
  /** largest number of critical intervals in one smooth step: exception beyond. An
   *  accumulation of impacts needs about log(h) / log(e) of them */
  unsigned int max_per_step{1000};
};

/** Formulas of the hybrid scheme, without simulation */
namespace hybrid {

/** Length of the critical intervals: \f$ \tau (h/\tau)^r \f$, with r = p + 1 or p, between a
 *  smallest length and h.
 *
 *  \param h length of the smooth steps
 *  \param order order p of the Runge-Kutta method
 *  \param options parameters
 *  \param smallest smallest length
 *  \return the length
 */
double criticalLength(double h, int order, const CriticalIntervalOptions& options,
                      double smallest);

/** Values of an event function at both ends of an interval which contains its zero */
struct Bracket {
  double lower; /**< f(lower) >= 0 */
  double upper; /**< f(upper) < 0 */
  double f_lower;
  double f_upper;
};

/** Reduce an interval which contains a zero with the ITP method (I.F.D. Oliveira, R.H.C.
 *  Takahashi, ACM Trans. Math. Softw. 47, 2020): never more than one evaluation more than the
 *  bisection, and much less for a smooth function.
 *
 *  \param f the function
 *  \param bracket the interval, with f(lower) > 0 and f(upper) < 0
 *  \param width largest width of the result
 *  \return the reduced interval
 */
Bracket reduceBracket(const std::function<double(double)>& f, Bracket bracket, double width);

/** Multipliers of contacts which are all closed: solution of minimal norm of
 *  \f$ W \lambda + b = 0 \f$ (least squares if the contacts are redundant and W singular).
 *
 *  \param W matrix \f$ G M^{-1} G^\top \f$
 *  \param b accelerations of the contacts without reaction
 *  \return lambda, of any sign
 */
siconos::algebra::SiconosVector solveClosed(const siconos::algebra::SiconosDenseMatrix& W,
                                            const siconos::algebra::SiconosVector& b);

/** Complementarity problem \f$ 0 \le W \lambda + b \perp \lambda \ge 0 \f$. W is scaled, and
 *  1e-12 is added to its diagonal: the solution is then unique, redundant contacts included.
 *
 *  \param W symmetric positive matrix, may be singular
 *  \param b vector
 *  \return lambda
 */
siconos::algebra::SiconosVector solveComplementarity(
    const siconos::algebra::SiconosDenseMatrix& W, const siconos::algebra::SiconosVector& b);

}  // namespace hybrid

/** Parameters of the choice of the step from the error estimate of an embedded Runge-Kutta
 *  pair. The three first have no default value: they depend on the problem. */
struct RungeKuttaStepOptions {
  /** smallest step */
  double h_min{std::numeric_limits<double>::quiet_NaN()};
  /** largest step: a short event in the forces must not be jumped over */
  double h_max{std::numeric_limits<double>::quiet_NaN()};
  /** absolute tolerance on the positions, for the error of *one step* */
  double position_tolerance{std::numeric_limits<double>::quiet_NaN()};
  /** absolute tolerance on the velocities. Infinity: no criterion on the velocities */
  double velocity_tolerance{std::numeric_limits<double>::infinity()};
  /** relative tolerance, on the positions and on the velocities */
  double relative_tolerance{0.};
  /** safety factor on the length given by the estimate */
  double safety_factor{0.9};
  /** smallest ratio between a step and the previous one */
  double decrease_factor{0.2};
  /** largest ratio between a step and the previous one */
  double increase_factor{5.};
  /** step h_min still rejected: exception (true), or step accepted and counted in
   *  HybridStatistics::forced (false) */
  bool stop_at_h_min{true};
};

/** Steps of the scheme of Moreau while bodies are in contact, when the contacts are found by a
 *  detection (InteractionManager::providesGaps()). The error of a step on the positions is
 *  estimated by h |dv|, with dv the change of the velocities in the step, or by the
 * penetration created in the step if it is larger:
 *  - an impact changes the velocities whatever h is: the step which contains it is reduced to
 *    tolerance / |dv|;
 *  - in a lasting contact dv is proportional to h: the step grows up to about
 *    sqrt(tolerance / acceleration).
 *  The two first have no default value: they depend on the problem. */
struct ContactStepOptions {
  /** smallest step, accepted whatever its estimate is: the length of the steps which contain
   *  the impacts if it is larger than tolerance / |dv| */
  double h_min{std::numeric_limits<double>::quiet_NaN()};
  /** largest step */
  double h_max{std::numeric_limits<double>::quiet_NaN()};
  /** largest h |dv| and largest penetration created in a step, a length (an angular velocity
   *  counts as a velocity at a distance 1). A contact whose gap is smaller is closed. Zero:
   * all the steps have the length h_min */
  double tolerance{0.};
};

/** Counters of HybridTimeStepping */
struct HybridStatistics {
  /** steps of the Runge-Kutta method, the rejected ones included */
  unsigned int runge_kutta_steps{0};
  /** evaluations of the accelerations of the whole model */
  unsigned int evaluations{0};
  /** steps of the Runge-Kutta method used to locate the impacts, included in the first counter
   */
  unsigned int location_steps{0};
  /** critical intervals, integrated with the scheme of Moreau */
  unsigned int critical_intervals{0};
  /** longest critical interval */
  double longest_critical_interval{0.};
  /** with a detection: steps of the scheme of Moreau, the rejected ones excluded */
  unsigned int contact_steps{0};
  /** with a detection: steps of the scheme of Moreau which were rejected */
  unsigned int rejected_contact_steps{0};
  /** with a detection: one-step problems solved with an error larger than the tolerance of
   *  their solver, in the accepted steps */
  unsigned int unsolved{0};
  /** steps rejected by the error estimate */
  unsigned int rejected{0};
  /** steps accepted with h_min although the estimate is larger than the tolerance */
  unsigned int forced{0};
  /** shortest and longest steps accepted by the error estimate, before they are cut by an
   *  impact (the last one, cut at the final time, excluded) */
  double smallest_step{std::numeric_limits<double>::infinity()};
  double largest_step{0.};
};

/** \brief Time-stepping with a Runge-Kutta method of order p in the smooth parts of the motion
 *
 *  Goal: the hybrid scheme of V. Acary, Higher order event capturing time-stepping schemes for
 *  nonsmooth multibody systems with unilateral constraints and impacts, APNUM 2012, section 5.
 *  An event is enclosed in a short interval, integrated with the scheme of Moreau, and the
 *  rest of the step with a Runge-Kutta method.
 *
 *  The smooth parts are integrated with an explicit Runge-Kutta method for
 *  \f[ M(q) \dot v = F(t, q, v) + G^\top \lambda, \quad \dot q = v, \quad
 *  G \dot v + \dot G v = 0 \f]
 *  where G is the contact matrix of the *closed* contacts, computed for all the systems
 *  together, since the forces may couple them. At the end of each of these steps, q and v are
 *  projected on the constraints of the closed contacts. When an open contact closes or a
 *  closed one opens (lambda < 0) between t and t + h, this step is replaced by up to three
 *  steps, *all visible by the user*:
 *  - from t to t1, just before the event (Runge-Kutta);
 *  - the *critical interval* from t1 to t2 = t1 + hb, with the scheme of Moreau (MoreauJeanOSI
 *    and the one-step problem). hb is hybrid::criticalLength(), of the order of h^{p+1};
 *  - from t2 to t + h (Runge-Kutta), where another event may be found.
 *
 *  The contacts which are closed after a critical interval are those with a small gap, a small
 *  velocity u, and a positive multiplier in the complementarity problem on the accelerations.
 *  With a the acceleration which closes the contact, u is small if the next bounce, of height
 *  u^2 / 2a, is not larger than a tau hb (and position_tolerance, if given): the end of an
 *  accumulation of impacts is thus replaced by one closing.
 *
 *  The regular instants are still reached. As for any simulation with variable steps, loop
 * with hasNextEvent() and read nextTime(). lambda(1) is the impulse of the step just computed:
 *  in a smooth step, the integral of the reaction of the closed contacts.
 *
 *  With contacts, setCriticalIntervalOptions() is required.
 *
 *  Friction in 2D (NewtonImpactFrictionNSL of size 2, e_t = 0, Lagrangian systems): a closed
 *  contact sticks or slides, in a direction which is constant during a step. The end of the
 *  sliding, and the limit of the friction cone for a sticking contact, are events, as the
 *  impacts. The one-step problem is then a FrictionContact, with an accurate solver: an error
 * in a critical interval remains after it. See docs/devel/HYBRID_TIME_STEPPING_FRICTION.md.
 *
 *  Same use as TimeStepping: computeOneStep() then nextStep(). setNextTimeStep() and
 *  rejectStep() can be used.
 *
 *  Two constructors: with a time discretisation, or with RungeKuttaStepOptions and an embedded
 *  pair (runge_kutta::dormandPrince54(), runge_kutta::fehlberg45()). In the second case, the
 *  step is chosen from the error estimate of the pair: computeOneStep() computes the step
 * again with a smaller h until the estimate is smaller than the tolerances, and timeStep() is
 * the accepted length. The tolerances apply to the error of one step, not to the error at the
 *  final time, which is the accumulation of all of them.
 *
 *  Systems: LagrangianDS (LagrangianLinearTIDS and LagrangianLinearDiagonalDS included) and
 *  NewtonEulerDS. For the second ones, \f$ \dot q = T(q) v \f$ is integrated with the same
 *  Runge-Kutta method, and the quaternion is normalized at each stage and at the end of the
 *  step. The correction of the projection is a displacement d, applied as q + T(q) d.
 *
 *  Exceptions: other systems, boundary conditions, additional terms of the integrator
 *  (control), integrator other than MoreauJeanOSI, friction in 3D or with a NewtonEulerDS
 *  (without detection).
 *
 *  Contact detection, with an InteractionManager which gives the gaps (providesGaps(), for
 *  example TerrainCollisionManager): another algorithm, for all the nonsmooth laws accepted by
 *  the one-step problem, friction in 3D and rolling friction included:
 *  - flight: Runge-Kutta method without interaction, up to the first gap which closes;
 *  - contact: steps of the scheme of Moreau, with a length given by ContactStepOptions, until
 *    a step without reaction.
 *  The contacts are never constraints of the Runge-Kutta method: the order p is the one of the
 *  flights only. setContactStepOptions() is required, and setCriticalIntervalOptions() is not
 *  used. isCriticalInterval() is true for the steps with contacts.
 *
 *  The method is explicit: h must be small enough for the stability with stiff forces.
 *
 *  See docs/devel/HYBRID_TIME_STEPPING.md.
 */
class HybridTimeStepping : public TimeStepping {
 protected:
  ACCEPT_SERIALIZATION(HybridTimeStepping);

  runge_kutta::ButcherTable table_;
  HybridStatistics statistics_;

  /** choice of the step from the error estimate */
  bool adaptive_{false};
  RungeKuttaStepOptions options_;

  /** length asked for the next step (adaptive_ only) */
  double next_step_{0.};

  CriticalIntervalOptions critical_options_;

  /** with a detection */
  ContactStepOptions contact_options_;
  bool detection_{false};
  /** length of the next step with contacts */
  double contact_step_{0.};

  /** the unilateral contacts */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> contacts_{};

  /** place of the columns of the contact matrix of a contact, for one of its systems */
  struct Columns {
    siconos::algebra::Index local;  /**< first column in the matrix of the relation */
    siconos::algebra::Index global; /**< first component in v_ */
    siconos::algebra::Index size;
  };
  /** for each contact, its one or two systems */
  std::vector<std::vector<Columns>> columns_{};

  /** closed contacts during the present step, and after it. The second ones become the first
   *  ones at the next step, unless this one is rejected. */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> closed_now_{}, closed_next_{};

  /** closed_now_, by their rank in contacts_ */
  std::vector<siconos::algebra::Index> closed_{};

  /** with friction: two components for each contact, normal then tangential; otherwise one */
  bool friction_{false};
  siconos::algebra::Index dimension_{1};
  /** friction coefficients of contacts_ */
  std::vector<double> mu_{};
  /** with friction, states of the closed contacts: for closed_, closed_now_ and closed_next_
   */
  std::vector<hybrid::ContactState> states_{}, states_now_{}, states_next_{};

  /** Matrices of a set of contacts */
  struct ContactMatrices {
    siconos::algebra::SiconosDenseMatrix G{};   /**< dimension_ rows for each contact */
    siconos::algebra::SiconosDenseMatrix MiG{}; /**< \f$ M^{-1} G^\top \f$ */
    siconos::algebra::SiconosDenseMatrix W{};   /**< \f$ G M^{-1} G^\top \f$ */
  };

  /** multipliers of the closed contacts at the stages of the last Runge-Kutta step, and their
   *  reactionMargin() */
  std::vector<siconos::algebra::SiconosVector> stage_lambdas_{};
  std::vector<double> stage_margins_{};
  /** smallest sliding velocity of the contacts which slide with friction, in their direction,
   * at the stages: < 0 if one of them must stop. Infinity without sliding. */
  std::vector<double> stage_slips_{};

  /** duration used to differentiate the contact matrices */
  double difference_{0.};

  /** the integrator, for the critical intervals */
  std::shared_ptr<siconos::integrators::MoreauJeanOSI> moreau_{nullptr};

  /** the step just computed ends before an impact: the next one is a critical interval */
  bool critical_is_next_{false};
  double critical_length_{0.};
  /** the contact which closes in the next critical interval, null if the event is an opening.
   *  In a very short interval, its displacement may be smaller than the round-off errors: its
   *  gap does not show that it closes. */
  std::shared_ptr<siconos::modeling::Interaction> closing_{nullptr};

  /** the last computed step is a critical interval */
  bool is_critical_{false};

  /** critical intervals since the last complete smooth step */
  unsigned int intervals_in_step_{0};

  /** Regular instants, grid_origin_ + grid_count_ grid_step_, used once a step has been cut by
   *  an impact (constant step only) */
  bool grid_is_cut_{false};
  double grid_origin_{0.};
  unsigned int grid_count_{0};
  double grid_step_{0.};

  /** a system, and its place in q_ and v_, which may have different sizes */
  struct System {
    std::shared_ptr<siconos::modeling::SecondOrderDS> ds;
    siconos::modeling::NewtonEulerDS* solid; /**< the same one, null if it is Lagrangian */
    siconos::algebra::Index q, q_size;       /**< first position, number of positions */
    siconos::algebra::Index v, v_size;
  };
  std::vector<System> systems_{};

  /** derivative of q_ and normalization of the quaternions, empty without NewtonEulerDS */
  runge_kutta::Coordinates coordinates_{};

  /** positions and velocities of all the systems */
  siconos::algebra::SiconosVector q_{}, v_{};

  /** estimate of their error in the last step */
  siconos::algebra::SiconosVector q_error_{}, v_error_{};

  runge_kutta::Workspace work_{};

  /** check the model, and update systems_ and the sizes of q_ and v_ */
  void updateSystems();

  /** copy q and v to the systems */
  void setState(const siconos::algebra::SiconosVector& q,
                const siconos::algebra::SiconosVector& v);

  /** \return the derivative of the positions: v, or T(q) v for the NewtonEulerDS */
  siconos::algebra::SiconosVector positionRate(const siconos::algebra::SiconosVector& q,
                                               const siconos::algebra::SiconosVector& v) const;

  /** \return the positions q after a small displacement: q + d, or q + T(q) d with a
   *  normalization of the quaternion for the NewtonEulerDS
   *  \param q positions
   *  \param d displacement, of the size of v_ */
  siconos::algebra::SiconosVector displaced(const siconos::algebra::SiconosVector& q,
                                            const siconos::algebra::SiconosVector& d) const;

  /** compute the contact matrix and the velocity y(1) of a contact, for the present state. The
   *  relations of the NewtonEulerDS do not update their matrix in computeOutput().
   *  \param t time
   *  \param inter the contact */
  static void updateContact(double t, siconos::modeling::Interaction& inter);

  /** a = M(q)^{-1} F(t, q, v), without the contacts. The state of the systems is modified. */
  void computeFreeAcceleration(double t, const siconos::algebra::SiconosVector& q,
                               const siconos::algebra::SiconosVector& v,
                               Eigen::Ref<siconos::algebra::SiconosVector> a);

  /** matrices of some contacts, for the present state of the systems
   *  \param t time
   *  \param set ranks of the contacts in contacts_ */
  ContactMatrices contactMatrices(double t, const std::vector<siconos::algebra::Index>& set);

  /** \return \f$ \dot G v \f$ for some contacts: from the function of the relation if it is
   *  given, otherwise by a difference of G along v (order 4)
   *  \param t time
   *  \param set ranks of the contacts
   *  \param q positions
   *  \param v velocities */
  siconos::algebra::SiconosVector contactMatrixDotV(
      double t, const std::vector<siconos::algebra::Index>& set,
      const siconos::algebra::SiconosVector& q, const siconos::algebra::SiconosVector& v);

  /** \return a number > 0 if the closed contacts stay closed, < 0 if one must open: smallest
   *  multiplier, divided by a scale of the accelerations. With redundant contacts, the
   *  multipliers are not unique: < 0 only if no positive ones exist.
   *  \param W matrix of the closed contacts
   *  \param b accelerations without reaction
   *  \param lambda their multipliers
   *  \param scale scale of the accelerations */
  static double reactionMargin(const siconos::algebra::SiconosDenseMatrix& W,
                               const siconos::algebra::SiconosVector& b,
                               const siconos::algebra::SiconosVector& lambda, double scale);

  /** data of the formulas with friction for a set of contacts
   *  \param W matrix of the contacts
   *  \param b accelerations without reaction
   *  \param set ranks of the contacts
   *  \param scale scale of the accelerations */
  hybrid::FrictionProblem frictionProblem(const siconos::algebra::SiconosDenseMatrix& W,
                                          const siconos::algebra::SiconosVector& b,
                                          const std::vector<siconos::algebra::Index>& set,
                                          double scale) const;

  /** Put the closed contacts exactly on their constraints: projection of q_ then v_, in the
   *  metric of the mass. With friction, the positions are projected along the normals only,
   * and the impulses on the sliding contacts are in the direction of the friction.
   *  \param t time
   *  \return the impulses which change v_ */
  siconos::algebra::SiconosVector project(double t);

  /** Choose the contacts which are closed after a critical interval, from q_ and v_
   *  \param t end of the interval
   *  \param h its length
   *  \param speeds absolute velocities of the contacts before the interval */
  void chooseClosedContacts(double t, double h, const siconos::algebra::SiconosVector& speeds);

  /** acceleration with the closed contacts as bilateral constraints:
   *  \f$ M a = F + G^\top \lambda,\ G a + \dot G v = 0 \f$. Adds one element to
   *  stage_lambdas_ and stage_margins_. The state of the systems is modified. */
  void computeAcceleration(double t, const siconos::algebra::SiconosVector& q,
                           const siconos::algebra::SiconosVector& v,
                           Eigen::Ref<siconos::algebra::SiconosVector> a);

  /** q_ and v_ = state at the beginning of the step */
  void loadInitialState();

  /** compute q_ and v_ after a duration, from the beginning of the current step
   *  \param h the duration
   *  \param first_stage_known see runge_kutta::explicitStep() */
  void computeRungeKuttaStep(double h, bool first_stage_known);

  /** choose the end of the step to compute: a regular instant, or next_step_ */
  void chooseStepEnd();

  /** \return the smallest length of a step that the events manager accepts */
  double smallestStep() const;

  /** \return the gaps of contacts_, or those of the detection, for given positions. The state
   *  is modified.
   *  \param t time
   *  \param q positions
   *  \param v velocities */
  siconos::algebra::SiconosVector gaps(double t, const siconos::algebra::SiconosVector& q,
                                       const siconos::algebra::SiconosVector& v);

  /** Look for the first event in the Runge-Kutta step just computed: gap of an open contact
   *  or multiplier of a closed one which becomes negative. If there is one, q_ and v_ are the
   *  state just before it.
   *
   *  \param[in,out] h length of the step, reduced if there is an event. Zero: event at the
   *  beginning
   *  \param critical_length length of the critical interval
   *  \return true if there is an event
   */
  bool locateEvent(double& h, double critical_length);

  /** one step of the scheme of Moreau
   *  \param h its length */
  void computeCriticalInterval(double h);

  /** compute the next step, with a detection */
  void advanceWithDetection();

  /** \return the largest velocity of the contacts which close, for the state q_ and v_ just
   *  before an impact. The state of the systems is modified.
   *  \param s a short duration */
  double closingSpeed(double s);

  /** create the interactions for a step, or remove them
   *  \param h its length, 0: flight, without interaction */
  void prepareContacts(double h);

  /** Step of the scheme of Moreau with the interactions of the detection, computed again with
   *  a smaller length until it is accepted
   *  \param control false: the length is not changed */
  void computeContactStep(bool control);

  /** \return the length of a step with contacts for a change of the velocities
   *  \param speed change of the velocities */
  double contactStepFor(double speed) const;

  /** lambda(1) += impulses of a closed contact
   *  \param inter the contact
   *  \param impulses impulses of all the closed contacts
   *  \param rank its rank in closed_ */
  void addImpulse(siconos::modeling::Interaction& inter,
                  const siconos::algebra::SiconosVector& impulses,
                  siconos::algebra::Index rank) const;

  /** copy q_ and v_ to the systems, with the forces saved in the memories by nextStep() */
  void finishState();

  /** end of a smooth step: projection, state, forces and outputs of the relations */
  void finishSmoothStep();

  /** \return the estimate of the error of the last step divided by the tolerances */
  double scaledError();

  /** compute the current step again with a smaller h until it is accepted, and choose the next
   *  length. The rejected steps modify neither the memories nor the events already processed.
   */
  void computeAdaptiveStep();

  HybridTimeStepping() = default;

 public:
  /** constructor
   *
   *  \param nsds the model
   *  \param td time discretisation
   *  \param table the explicit Runge-Kutta method, for example runge_kutta::classicalRK4()
   *  \param osi integrator of the critical intervals, a MoreauJeanOSI. It also initializes the
   *  systems, so it is required without contact.
   *  \param osnspb the one-step problem of the critical intervals
   */
  HybridTimeStepping(
      std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> nsds,
      std::shared_ptr<TimeDiscretisation> td, const runge_kutta::ButcherTable& table,
      std::shared_ptr<siconos::integrators::OneStepIntegrator> osi,
      std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem> osnspb = nullptr);

  /** constructor, with the choice of the step
   *
   *  \param nsds the model, which gives the initial and final times
   *  \param h0 first step, between h_min and h_max
   *  \param options parameters: h_min, h_max and position_tolerance are required
   *  \param table a Runge-Kutta method with an embedded one
   *  \param osi see the other constructor
   *  \param osnspb see the other constructor
   */
  HybridTimeStepping(
      std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> nsds, double h0,
      const RungeKuttaStepOptions& options, const runge_kutta::ButcherTable& table,
      std::shared_ptr<siconos::integrators::OneStepIntegrator> osi,
      std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem> osnspb = nullptr);

  virtual ~HybridTimeStepping() noexcept = default;

  /** compute the next step */
  void advanceToEvent() override;

  /** Length of the next step, see TimeStepping::setNextTimeStep(). With the choice of the
   * step, it is cut to h_min and h_max, and may be reduced by the estimate.
   *
   *  \param h the length
   */
  void setNextTimeStep(double h) override;

  /** \return the coefficients of the Runge-Kutta method */
  const runge_kutta::ButcherTable& table() const { return table_; }

  /** Parameters of the critical intervals. Required if the model has contacts.
   *
   *  \param options the parameters, characteristic_time must be given
   */
  void setCriticalIntervalOptions(const CriticalIntervalOptions& options);

  /** \return the parameters of the critical intervals */
  const CriticalIntervalOptions& criticalIntervalOptions() const { return critical_options_; }

  /** Steps with contacts when they are found by a detection. Required in this case.
   *
   *  \param options the parameters, h_min and h_max must be given
   */
  void setContactStepOptions(const ContactStepOptions& options);

  /** \return the parameters of the steps with contacts */
  const ContactStepOptions& contactStepOptions() const { return contact_options_; }

  /** \return true if the last computed step is a critical interval, or a step with contacts */
  bool isCriticalInterval() const { return is_critical_; }

  /** \return the contacts which are closed at the end of the last computed step */
  const std::vector<std::shared_ptr<siconos::modeling::Interaction>>& closedContacts() const {
    return closed_next_;
  }

  /** \return for each one of closedContacts(), 0 if it sticks (or has no friction), or the
   * sign of its sliding velocity (+1 or -1) */
  std::vector<int> slidingDirections() const;

  /** \return the parameters of the choice of the step */
  const RungeKuttaStepOptions& stepOptions() const { return options_; }

  /** \return the number of steps and of evaluations */
  const HybridStatistics& statistics() const { return statistics_; }
};

}  // namespace siconos::simulation
#endif  // HybridTimeStepping_H
