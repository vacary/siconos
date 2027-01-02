// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file AdaptiveTimeStepping.hpp
 *  \brief Time-stepping simulation which chooses the length of its steps
 */
#ifndef AdaptiveTimeStepping_H
#define AdaptiveTimeStepping_H

#include <functional>
#include <limits>
#include <memory>
#include <vector>

#include "NonSmoothDynamicalSystem.hpp"
#include "SiconosVector.hpp"
#include "TimeStepping.hpp"

namespace siconos::simulation {

/** Formulas of the choice of the step, without simulation */
namespace step_control {

/** Violation of the unilateral constraint \f$ 0 \le y \perp p \ge 0 \f$ due to one step.
 *
 *  The largest of
 *  - the increase of the penetration, \f$ \max(0, -y_{k+1}) - \max(0, -y_k) \f$: impact too
 *    late. A penetration which was already there cannot be reduced by a shorter step;
 *  - if the contact closes in the step, the gap \f$ \max(0, y_k) \f$: impact too early
 *    (\f$ y\,p = 0 \f$ violated);
 *  - if the contact closes in the step, the distance \f$ h \max(0, -U_k) \f$ travelled during
 *    it. The instant of the impact is known up to h only: with a large step, the two first
 *    measures may be small by chance and the impact wrong by h.
 *
 *  A contact already closed at the previous step does not count as closing.
 *
 *  \param y_k gap at the beginning of the step
 *  \param y_kp1 gap at the end of the step
 *  \param travel \f$ h \max(0, -U_k) \f$, with the normal velocity at the beginning of the
 * step
 *  \param was_closed true if the impulse of the previous step is not zero
 *  \param is_closed true if the impulse of this step is not zero
 *  \return the violation, a length; NaN if a value is NaN
 */
double violation(double y_k, double y_kp1, double travel, bool was_closed, bool is_closed);

/** Scaled difference between the results of one step h and of two steps h/2, or two vectors in
 *  general: \f$ \max_i |a_i - b_i| / (atol + rtol \max(|a_i|, |b_i|)) \f$.
 *
 *  A maximum and not a mean: a single component must be able to reject the step.
 *
 *  \param a first vector
 *  \param b second vector
 *  \param atol absolute tolerance
 *  \param rtol relative tolerance
 *  \return the scaled difference; NaN if a value is NaN
 */
double scaledDifference(const Eigen::Ref<const siconos::algebra::SiconosVector>& a,
                        const Eigen::Ref<const siconos::algebra::SiconosVector>& b,
                        double atol, double rtol);

/** \return the angle (rad, in [0, pi]) of the rotation between two orientations
 *  \param a unit quaternion (scalar part first)
 *  \param b unit quaternion. b and -b are the same orientation */
double rotationAngle(const Eigen::Ref<const Eigen::Vector4d>& a,
                     const Eigen::Ref<const Eigen::Vector4d>& b);

/** Factor between a step and the next one:
 *  \f$ \min(f_{max}, \max(f_{min}, s\, error^{-1/(p+1)})) \f$.
 *
 *  \param error estimated error divided by the tolerance
 *  \param order order p of the scheme (local error in \f$ h^{p+1} \f$)
 *  \param safety safety factor s
 *  \param f_min smallest factor (also the result if error is NaN)
 *  \param f_max largest factor
 *  \return the factor
 */
double stepFactor(double error, int order, double safety, double f_min, double f_max);

/** Length of the next step near the final time: the last two steps have the same length,
 * rather than a very short last step.
 *
 *  \param h length wanted
 *  \param remaining time until the end
 *  \return h, or half of the remaining time if it is between h and 2h
 */
double fitToEnd(double h, double remaining);

/** \return true if h is the smallest step, with a margin: the length of a step is the
 *  difference of two instants, with a round-off error which is not small compared to a very
 *  short step
 *  \param h length of a step
 *  \param h_min smallest step */
inline bool isSmallest(double h, double h_min) { return h <= h_min * (1. + 1e-3); }

}  // namespace step_control

/** Parameters of AdaptiveTimeStepping. The three first have no default value: they are
 *  lengths and durations which depend on the problem. */
struct AdaptiveStepOptions {
  /** smallest step */
  double h_min{std::numeric_limits<double>::quiet_NaN()};
  /** largest step. Needed: without it, h would grow in a free flight and jump over impacts */
  double h_max{std::numeric_limits<double>::quiet_NaN()};
  /** largest accepted violation of the constraints in a step (a length), see
   *  step_control::violation(). Infinity: criterion not used */
  double violation_tolerance{std::numeric_limits<double>::quiet_NaN()};
  /** a rejected step is computed again with h times this factor */
  double decrease_factor{0.5};
  /** h is multiplied by this factor... */
  double increase_factor{2.};
  /** ... after this number of consecutive steps accepted at the first attempt */
  unsigned int steps_before_increase{2};
  /** step h_min still rejected: exception (true), or step accepted and counted in
   *  AdaptiveStepStatistics::forced (false) */
  bool stop_at_h_min{true};

  /** Control of the error in the smooth parts of the motion (free flights, lasting contacts):
   *  each step h is compared with two steps h/2, on the positions. Three computed steps
   *  instead of one for each attempt. The two steps h/2 are kept. */
  bool halving{false};
  /** halving: absolute tolerance on the positions, or on x for the first order systems.
   *  Required with halving */
  double position_tolerance{std::numeric_limits<double>::quiet_NaN()};
  /** halving: relative tolerance on the positions */
  double relative_tolerance{0.};
  /** halving: tolerance on the rotations (rad). Required with halving if the model has a
   *  NewtonEulerDS */
  double rotation_tolerance{std::numeric_limits<double>::quiet_NaN()};
  /** halving: use the comparison (with order 0) also for the steps in which a contact closes.
   *  By default, only the violation controls them */
  bool halving_at_impacts{false};
  /** halving: safety factor on the length given by the estimate */
  double safety_factor{0.9};
};

/** Course of an adaptive simulation */
struct AdaptiveStepStatistics {
  /** accepted steps, the forced ones included */
  unsigned int accepted{0};
  /** rejections: Newton loop or one-step problem not solved */
  unsigned int rejected_solver{0};
  /** rejections: violation of the constraints */
  unsigned int rejected_violation{0};
  /** rejections: comparison with two steps h/2 (option halving) */
  unsigned int rejected_error{0};
  /** rejections: criterion of the user */
  unsigned int rejected_user{0};
  /** steps accepted with h_min although a criterion is not satisfied */
  unsigned int forced{0};
  /** steps computed, the rejected ones and the steps h/2 included: measure of the cost */
  unsigned int computed{0};
  /** shortest and longest accepted steps (length h with halving, not h/2; the last one, cut at
   * the final time, excluded) */
  double smallest_step{std::numeric_limits<double>::infinity()};
  double largest_step{0.};
  /** largest violation in the accepted steps */
  double largest_violation{0.};

  /** \return the total number of rejections */
  unsigned int rejected() const {
    return rejected_solver + rejected_violation + rejected_error + rejected_user;
  }
};

/** \brief Event-capturing time-stepping which chooses the length of its steps
 *
 *  Same use as TimeStepping: computeOneStep() then nextStep(). computeOneStep() computes the
 *  step again with a smaller h until these criteria hold:
 *  - the Newton loop converges and the one-step problem is solved;
 *  - the violation of the unilateral constraints due to the step, step_control::violation(),
 * is smaller than a tolerance for each contact;
 *  - with the option AdaptiveStepOptions::halving, the difference between the positions after
 *    one step h and after two steps h/2 is smaller than a tolerance, except by default if a
 *    contact closes in the step;
 *  - the criterion of the user, if any (setStepCriterion()).
 *
 *  The schemes are of order 0 at an impact: the violation is the measure used there, not an
 *  estimate based on the order of the scheme. Without the option halving, the error in the
 *  smooth parts of the motion is *not* controlled: only h_max bounds it.
 *
 *  h grows again after a few accepted steps, or according to the estimate with halving. With
 *  halving, the accepted trajectory is the one of the two steps h/2: after computeOneStep(),
 *  startingTime(), timeStep(), the memories and the multipliers are those of the second one,
 *  and acceptedTimeStep() is h. The contacts are detected once, at the beginning of h. The
 last step ends at the final time of the
 *  model.
 *
 *  The gaps are the first component of y[0] of the interactions with a Newton impact law
 *  (with or without friction, cohesion included). The integrators are those of
 *  TimeStepping::rejectStep().
 *
 *  See docs/devel/TIME_STEPPING_SCHEMES.md (reject a step, adaptive step).
 */
class AdaptiveTimeStepping : public TimeStepping {
 protected:
  ACCEPT_SERIALIZATION(AdaptiveTimeStepping);

  AdaptiveStepOptions options_;
  AdaptiveStepStatistics statistics_;

  /** length asked for the next step */
  double next_step_{0.};

  /** steps accepted at the first attempt since the last change of h */
  unsigned int successes_{0};

  std::function<double(const TimeStepping&)> user_criterion_{nullptr};

  /** contacts of the previous step with a nonzero impulse */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> closed_contacts_{};

  /** length of the last accepted step */
  double accepted_step_{0.};

  /** result of an attempt */
  struct Trial {
    /** counter of the criterion which is not satisfied, nullptr if the step is accepted */
    unsigned int* rejection{nullptr};
    double violation{0.};
    /** next length / this length, from the estimate */
    double factor{1.};
  };

  /** compute the current step and check the solver and the violation. The first criterion not
   *  satisfied is kept in trial. */
  void computeAndCheck(Trial& trial);

  /** Compute the step h, come back, and compute two steps h/2. If it is rejected, the
   * simulation is back at the beginning, or in the first step h/2.
   *
   *  \param h length of the step
   *  \param complete compute the two steps h/2 even if a criterion is not satisfied
   *  \param start receives the memories at the beginning of the step
   *  \return the result
   */
  Trial computeWithHalving(
      double h, bool complete,
      std::shared_ptr<const siconos::modeling::NonSmoothDynamicalSystem::Memories>& start);

  /** \return the positions (x for the first order systems) of each dynamical system */
  std::vector<siconos::algebra::SiconosVector> positions() const;

  /** \return the difference between the current positions and others, divided by the
   *  tolerances
   *  \param other result of positions() */
  double difference(const std::vector<siconos::algebra::SiconosVector>& other) const;

  /** \return the order p of the integrators in the smooth parts, for the estimate: the
   *  difference of the positions over one step is in h^(p+1). This is also true with a mass
   *  M(q), although the error at a given time is then of order 1 (see the note) */
  int smoothOrder() const;

  /** \return true if a contact closes in the computed step */
  bool contactCloses() const;

  /** \return the largest violation of the constraints in the computed step */
  double computeViolation() const;

  /** update closed_contacts_, at the beginning of a step */
  void saveClosedContacts();

  AdaptiveTimeStepping() = default;

 public:
  /** constructor
   *
   *  \param nsds the model, which gives the initial and final times
   *  \param h0 first step, between h_min and h_max
   *  \param options parameters: h_min, h_max and violation_tolerance are required
   *  \param osi the integrator (may be inserted later)
   *  \param osnspb the one-step problem, at the velocity level (may be inserted later)
   */
  AdaptiveTimeStepping(
      std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> nsds, double h0,
      const AdaptiveStepOptions& options,
      std::shared_ptr<siconos::integrators::OneStepIntegrator> osi = nullptr,
      std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem> osnspb = nullptr);

  virtual ~AdaptiveTimeStepping() noexcept = default;

  /** compute the next step, as many times as needed. acceptedTimeStep() then gives its length
   */
  void advanceToEvent() override;

  /** Ask for the length of the next step (cut to h_min, h_max). It may be reduced again by the
   *  criteria, and grows afterwards.
   *
   *  \param h the length
   */
  void setNextTimeStep(double h) override;

  /** Additional criterion, called after each computed step which satisfies the others (after
   *  the second step h/2 with the option halving).
   *
   *  \param criterion function of the simulation, the step is rejected if it returns more
   *  than 1 (or NaN). It must not modify the model.
   */
  void setStepCriterion(std::function<double(const TimeStepping&)> criterion) {
    user_criterion_ = std::move(criterion);
  }

  /** \return the length of the last accepted step: timeStep(), or the sum of the two steps h/2
   *  with the option halving */
  double acceptedTimeStep() const { return accepted_step_; }

  /** \return the parameters */
  const AdaptiveStepOptions& stepOptions() const { return options_; }

  /** \return the number of accepted and rejected steps... */
  const AdaptiveStepStatistics& statistics() const { return statistics_; }
};

}  // namespace siconos::simulation
#endif  // AdaptiveTimeStepping_H
