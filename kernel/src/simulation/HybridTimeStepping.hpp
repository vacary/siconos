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

#include <limits>
#include <memory>
#include <vector>

#include "RungeKutta.hpp"
#include "TimeStepping.hpp"

namespace siconos::modeling {
class LagrangianDS;
}

namespace siconos::simulation {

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

/** Counters of HybridTimeStepping */
struct HybridStatistics {
  /** steps of the Runge-Kutta method, the rejected ones included */
  unsigned int runge_kutta_steps{0};
  /** evaluations of the accelerations of the whole model */
  unsigned int evaluations{0};
  /** steps rejected by the error estimate */
  unsigned int rejected{0};
  /** steps accepted with h_min although the estimate is larger than the tolerance */
  unsigned int forced{0};
  /** shortest and longest accepted steps (the last one, cut at the final time, excluded) */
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
 *  **Present state (stage H0): smooth motion only.** Each step is one step of an explicit
 *  Runge-Kutta method for
 *  \f[ M(q) \dot v = F(t, q, v), \quad \dot q = v \f]
 *  computed for all the systems together, since the forces may couple them. Contacts are not
 *  implemented: a model with interactions throws an exception.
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
 *  Exceptions: systems other than LagrangianDS (LagrangianLinearTIDS and
 *  LagrangianLinearDiagonalDS included), boundary conditions, additional terms of the
 *  integrator (control), integrator other than MoreauJeanOSI.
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

  /** the systems, in the order of the vectors q_ and v_ */
  std::vector<std::shared_ptr<siconos::modeling::LagrangianDS>> systems_{};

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

  /** a = M(q)^{-1} F(t, q, v). The state of the systems is modified. */
  void computeAcceleration(double t, const siconos::algebra::SiconosVector& q,
                           const siconos::algebra::SiconosVector& v,
                           Eigen::Ref<siconos::algebra::SiconosVector> a);

  /** q_ and v_ = state at the beginning of the step */
  void loadInitialState();

  /** compute q_ and v_ at the end of the current step
   *  \param first_stage_known see runge_kutta::explicitStep() */
  void computeRungeKuttaStep(bool first_stage_known);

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

  /** \return the parameters of the choice of the step */
  const RungeKuttaStepOptions& stepOptions() const { return options_; }

  /** \return the number of steps and of evaluations */
  const HybridStatistics& statistics() const { return statistics_; }
};

}  // namespace siconos::simulation
#endif  // HybridTimeStepping_H
