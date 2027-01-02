// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>

#include "AdaptiveTimeStepping.hpp"
#include "Event.hpp"
#include "EventDriven.hpp"
#include "EventsManager.hpp"
#include "HybridTimeStepping.hpp"
#include "InteractionManager.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "OneStepIntegrator.hpp"
#include "OneStepNSProblem.hpp"
#include "SimulationGraphs.hpp"
#include "SimulationTypes.hpp"
#include "TimeDiscretisation.hpp"
#include "TimeStepping.hpp"
#include "TimeSteppingDirectProjection.hpp"

namespace py = pybind11;

// PYBIND11_DECLARE_HOLDER_TYPE(T, std::shared_ptr<T>);

PYBIND11_MODULE(simulation, m) {
  m.doc() = "Siconos simulation module";

  py::class_<siconos::simulation::InteractionManager, py::smart_holder>(m,
                                                                        "InteractionManager")
      .def("updateInteractions", &siconos::simulation::InteractionManager::updateInteractions)
      .def("insertNonSmoothLaw", &siconos::simulation::InteractionManager::insertNonSmoothLaw)
      .def("nonSmoothLaw", &siconos::simulation::InteractionManager::nonSmoothLaw);

  py::class_<siconos::simulation::TimeDiscretisation, py::smart_holder>(m,
                                                                        "TimeDiscretisation")
      .def(py::init<double, double>());

  // --- events (event-driven simulations, control toolbox) ---
  py::enum_<siconos::simulation::EventType>(m, "EventType", "type of an event")
      .value("TD", siconos::simulation::EventType::TD, "time discretisation event")
      .value("NS", siconos::simulation::EventType::NS,
             "nonsmooth event (impact, contact change)")
      .value("Sensor", siconos::simulation::EventType::Sensor)
      .value("Observer", siconos::simulation::EventType::Observer)
      .value("Actuator", siconos::simulation::EventType::Actuator)
      .value("UserDefined1", siconos::simulation::EventType::UserDefined1)
      .value("UserDefined2", siconos::simulation::EventType::UserDefined2);

  py::class_<siconos::simulation::Event, py::smart_holder>(m, "Event")
      .def("getType", &siconos::simulation::Event::getType, "type of the event (EventType)")
      .def("getDoubleTimeOfEvent", &siconos::simulation::Event::getDoubleTimeOfEvent,
           "time of the event")
      .def("display", &siconos::simulation::Event::display);

  py::class_<siconos::simulation::EventsManager, py::smart_holder>(m, "EventsManager")
      .def("currentEvent", &siconos::simulation::EventsManager::currentEvent,
           "the event at the starting time of the current integration")
      .def("nextEvent", &siconos::simulation::EventsManager::nextEvent,
           "the next event (its type tells whether the next step ends with an impact)")
      .def("hasNextEvent", &siconos::simulation::EventsManager::hasNextEvent)
      .def("startingTime", &siconos::simulation::EventsManager::startingTime)
      .def("nextTime", &siconos::simulation::EventsManager::nextTime)
      .def("display", &siconos::simulation::EventsManager::display);

  py::class_<siconos::simulation::Simulation, py::smart_holder>(m, "Simulation")
      .def("hasNextEvent", &siconos::simulation::Simulation::hasNextEvent)
      .def("advanceToEvent", &siconos::simulation::Simulation::advanceToEvent,
           "integrate up to the next event (time step end or detected nonsmooth event)")
      .def("processEvents", &siconos::simulation::Simulation::processEvents,
           "process the events at the current time (impacts, contact changes) and go on")
      .def("eventsManager", &siconos::simulation::Simulation::eventsManager)
      .def("timeStep", &siconos::simulation::Simulation::timeStep,
           "nextTime() - startingTime()")
      .def("nextTime", &siconos::simulation::Simulation::nextTime)
      .def("insertNonSmoothProblem", &siconos::simulation::Simulation::insertNonSmoothProblem,
           py::arg("osns"), py::arg("Id") = 0, "Insert a non-smooth problem into the system")
      .def("insertInteractionManager",
           &siconos::simulation::Simulation::insertInteractionManager, py::arg("manager"),
           "Set an object to automatically manage interactions during the simulation")
      .def("startingTime", &siconos::simulation::Simulation::startingTime,
           "get current time (ie starting point for current integration, time of currentEvent "
           "of eventsManager.)")
      .def("oneStepNSProblem", &siconos::simulation::Simulation::oneStepNSProblem,
           "get the OneStepNSProblem with the given id")
      .def("clearNSDSChangeLog", &siconos::simulation::Simulation::clearNSDSChangeLog,
           "clear the change log of the non-smooth dynamical system")
      .def(
          "initializeOSIAssociations",
          &siconos::simulation::Simulation::initializeOSIAssociations,
          "update the graphs of the simulation from the model, set the integrators of the DSs")
      .def("initializeIndexSets", &siconos::simulation::Simulation::initializeIndexSets,
           "initialize integrators index sets")
      .def("applyNSDSChangelogForDS",
           &siconos::simulation::Simulation::applyNSDSChangelogForDS,
           "update the graphs of the simulation from the model, initialize the new DSs")
      .def("computeInitialStateOfTheStep",
           &siconos::simulation::Simulation::computeInitialStateOfTheStep)
      .def("updateWorldFromDS", &siconos::simulation::Simulation::updateWorldFromDS)
      .def("updateInteractions", &siconos::simulation::Simulation::updateInteractions,
           "Call the interaction manager")
      .def("initializeNSDSChangelog",
           &siconos::simulation::Simulation::initializeNSDSChangelog,
           "update the graphs of the simulation from the model, initialize the new "
           "interactions")
      .def("updateOutput", &siconos::simulation::Simulation::updateOutput,
           py::arg("level") = 0)
      .def("updateAndSwapAllOutput", &siconos::simulation::Simulation::updateAndSwapAllOutput)
      .def("updateWorldFromDS", &siconos::simulation::Simulation::updateWorldFromDS)
      .def("updateIndexSets", &siconos::simulation::Simulation::updateIndexSets,
           " update all index sets of the topology, using current states of the"
           "Interactions")
      .def("initializeOneStepNSProblem",
           &siconos::simulation::Simulation::initializeOneStepNSProblem)
      .def("computeOneStepNSProblem",
           &siconos::simulation::Simulation::computeOneStepNSProblem, py::arg("osnspb_number"))
      .def("firstInitialize", &siconos::simulation::Simulation::firstInitialize)
      .def("updateDSPlugins", &siconos::simulation::Simulation::updateDSPlugins)
      .def("computeResidu", &siconos::simulation::Simulation::computeResidu,
           "Compute the residu for all integrators")
      .def("updateAllInput", &siconos::simulation::Simulation::updateAllInput)
      .def("updateState", &siconos::simulation::Simulation::updateState, py::arg("level") = 0)
      .def("computeIteration", &siconos::simulation::Simulation::computeIteration)
      .def("y_output", &siconos::simulation::Simulation::y_output,
           py::return_value_policy::move)
      .def("lambda_input", &siconos::simulation::Simulation::lambda_input,
           py::return_value_policy::move)
      .def("indexSet", &siconos::simulation::Simulation::indexSet)
      .def("indexSetsSize", &siconos::simulation::Simulation::indexSetsSize,
           "number of index sets, the one of all the interactions included (1 before the "
           "first initialization)")
      .def(
          "numberOfInvolvedDS",
          [](const siconos::simulation::Simulation& self, std::size_t level) {
            return self.topology().numberOfInvolvedDS(level);
          },
          py::arg("level"), "number of dynamical systems involved in an index set")
      .def("setSymmetric", &siconos::simulation::Simulation::setSymmetric, py::arg("val"),
           "symmetry in the computation of the interaction blocks, before the first "
           "initialization")
      .def_property_readonly("numberOfOSNSProblems",
                             &siconos::simulation::Simulation::numberOfOSNSProblems);

  py::class_<siconos::simulation::TimeStepping, siconos::simulation::Simulation,
             py::smart_holder>(m, "TimeStepping")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>,
                    std::shared_ptr<siconos::integrators::OneStepIntegrator>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>>())
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>, int>(),
           py::arg("nsds"), py::arg("td"), py::arg("nb") = 0)
      .def("computeOneStep", &siconos::simulation::TimeStepping::computeOneStep)
      .def("nextStep", &siconos::simulation::TimeStepping::nextStep)
      .def("setNextTimeStep", &siconos::simulation::TimeStepping::setNextTimeStep,
           py::arg("h"),
           "length of the next step and of the following ones, before computeOneStep()")
      .def(
          "rejectStep", &siconos::simulation::TimeStepping::rejectStep, py::arg("h"),
          "put back the state at the beginning of the computed step, to compute it again with "
          "the length h")
      .def("stepSucceeded", &siconos::simulation::TimeStepping::stepSucceeded,
           "true if the Newton loop converged and the one-step problem is solved")
      .def("insertIntegrator", &siconos::simulation::TimeStepping::insertIntegrator)
      .def("setNewtonOptions", &siconos::simulation::TimeStepping::setNewtonOptions,
           py::arg("newton_options"))
      .def("setNewtonMaxIteration", &siconos::simulation::TimeStepping::setNewtonMaxIteration,
           py::arg("newton_max_iter"))
      .def("setNewtonTolerance", &siconos::simulation::TimeStepping::setNewtonTolerance,
           py::arg("newton_tol"))
      .def("setNewtonWarningOnNonConvergence",
           &siconos::simulation::TimeStepping::setNewtonWarningOnNonConvergence,
           py::arg("newton_warning"))
      .def("setWarningNonsmoothSolver",
           &siconos::simulation::TimeStepping::setWarningNonsmoothSolver,
           py::arg("nonsmooth_warning"))
      .def("setSkipLastUpdateOutput",
           &siconos::simulation::TimeStepping::setSkipLastUpdateOutput,
           py::arg("skip_last_update_output"))
      .def("setSkipLastUpdateInput",
           &siconos::simulation::TimeStepping::setSkipLastUpdateInput,
           py::arg("skip_last_update_input"))
      .def("setSkipResetLambdas", &siconos::simulation::TimeStepping::setSkipResetLambdas,
           py::arg("skip_reset_lambdas"))
      .def_property_readonly("skipResetLambdas",
                             &siconos::simulation::TimeStepping::skipResetLambdas)
      .def("setDisplayNewtonConvergence",
           &siconos::simulation::TimeStepping::setDisplayNewtonConvergence,
           py::arg("display_newton_convergence"))
      .def("resetLambdas", &siconos::simulation::TimeStepping::resetLambdas)
      .def_property_readonly("newtonTolerance",
                             &siconos::simulation::TimeStepping::newtonTolerance)
      .def_property_readonly("newtonMaxIteration",
                             &siconos::simulation::TimeStepping::newtonMaxIteration)
      .def_property_readonly("newtonOptions",
                             &siconos::simulation::TimeStepping::newtonOptions)
      .def("newtonCheckConvergence",
           &siconos::simulation::TimeStepping::newtonCheckConvergence)
      .def("displayNewtonConvergence",
           &siconos::simulation::TimeStepping::displayNewtonConvergence)
      .def("displayNewtonConvergenceInTheLoop",
           &siconos::simulation::TimeStepping::displayNewtonConvergenceInTheLoop)
      .def("displayNewtonConvergenceAtTheEnd",
           &siconos::simulation::TimeStepping::displayNewtonConvergenceAtTheEnd)
      .def("computeFreeState", &siconos::simulation::TimeStepping::computeFreeState)
      .def("DefaultCheckSolverOutput",
           &siconos::simulation::TimeStepping::DefaultCheckSolverOutput)
      .def("skipLastUpdateInput", &siconos::simulation::TimeStepping::skipLastUpdateInput)
      .def("skipLastUpdateOutput", &siconos::simulation::TimeStepping::skipLastUpdateOutput)
      .def("prepareNewtonIteration",
           &siconos::simulation::TimeStepping::prepareNewtonIteration);

  py::enum_<siconos::simulation::ProjectionUpdate>(
      m, "ProjectionUpdate",
      "update rule of the positions in the projection loop of the projected Moreau-Jean "
      "schemes (see docs/devel/TIME_STEPPING_SCHEMES.md#projection)")
      .value("incremental", siconos::simulation::ProjectionUpdate::incremental,
             "q_{j+1} = q_j + G(q_j)^T lambda_j, rhs g(q_j) (default, historical)")
      .value("from_origin", siconos::simulation::ProjectionUpdate::from_origin,
             "q_{j+1} = a + G(q_j)^T mu_j, rhs g(q_j) + G(q_j)(a - q_j): exact projection "
             "of a (Lagrangian systems only)");

  // --- adaptive time step ---
  using siconos::simulation::AdaptiveStepOptions;
  using siconos::simulation::AdaptiveStepStatistics;
  using siconos::simulation::AdaptiveTimeStepping;
  py::class_<AdaptiveStepOptions>(m, "AdaptiveStepOptions",
                                  "parameters of AdaptiveTimeStepping")
      .def(py::init([](double h_min, double h_max, double violation_tolerance) {
             AdaptiveStepOptions options;
             options.h_min = h_min;
             options.h_max = h_max;
             options.violation_tolerance = violation_tolerance;
             return options;
           }),
           py::arg("h_min"), py::arg("h_max"), py::arg("violation_tolerance"))
      .def_readwrite("h_min", &AdaptiveStepOptions::h_min)
      .def_readwrite("h_max", &AdaptiveStepOptions::h_max)
      .def_readwrite("violation_tolerance", &AdaptiveStepOptions::violation_tolerance,
                     "largest violation of the constraints in a step (a length)")
      .def_readwrite("decrease_factor", &AdaptiveStepOptions::decrease_factor)
      .def_readwrite("increase_factor", &AdaptiveStepOptions::increase_factor)
      .def_readwrite("steps_before_increase", &AdaptiveStepOptions::steps_before_increase)
      .def_readwrite("stop_at_h_min", &AdaptiveStepOptions::stop_at_h_min,
                     "exception (True) or step accepted (False) when h_min is rejected")
      .def_readwrite("halving", &AdaptiveStepOptions::halving,
                     "compare each step h with two steps h/2, to control the error in the "
                     "smooth parts; position_tolerance is then required")
      .def_readwrite("position_tolerance", &AdaptiveStepOptions::position_tolerance)
      .def_readwrite("relative_tolerance", &AdaptiveStepOptions::relative_tolerance)
      .def_readwrite("rotation_tolerance", &AdaptiveStepOptions::rotation_tolerance,
                     "tolerance on the rotations (rad), required for the NewtonEulerDS")
      .def_readwrite("halving_at_impacts", &AdaptiveStepOptions::halving_at_impacts)
      .def_readwrite("safety_factor", &AdaptiveStepOptions::safety_factor);

  py::class_<AdaptiveStepStatistics>(m, "AdaptiveStepStatistics")
      .def_readonly("accepted", &AdaptiveStepStatistics::accepted)
      .def_property_readonly("rejected", &AdaptiveStepStatistics::rejected)
      .def_readonly("rejected_solver", &AdaptiveStepStatistics::rejected_solver)
      .def_readonly("rejected_violation", &AdaptiveStepStatistics::rejected_violation)
      .def_readonly("rejected_error", &AdaptiveStepStatistics::rejected_error)
      .def_readonly("computed", &AdaptiveStepStatistics::computed)
      .def_readonly("rejected_user", &AdaptiveStepStatistics::rejected_user)
      .def_readonly("forced", &AdaptiveStepStatistics::forced)
      .def_readonly("smallest_step", &AdaptiveStepStatistics::smallest_step)
      .def_readonly("largest_step", &AdaptiveStepStatistics::largest_step)
      .def_readonly("largest_violation", &AdaptiveStepStatistics::largest_violation);

  py::class_<AdaptiveTimeStepping, siconos::simulation::TimeStepping, py::smart_holder>(
      m, "AdaptiveTimeStepping",
      "time-stepping which chooses its steps, from the violation of the constraints and the "
      "failures of the solvers")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>, double,
                    const AdaptiveStepOptions&,
                    std::shared_ptr<siconos::integrators::OneStepIntegrator>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>>(),
           py::arg("nsds"), py::arg("h0"), py::arg("options"), py::arg("osi") = nullptr,
           py::arg("osnspb") = nullptr)
      .def("setStepCriterion", &AdaptiveTimeStepping::setStepCriterion, py::arg("criterion"),
           "function of the simulation: the step is rejected if it returns more than 1")
      .def("acceptedTimeStep", &AdaptiveTimeStepping::acceptedTimeStep,
           "length of the last accepted step (the sum of the two steps h/2 with halving)")
      .def_property_readonly("statistics", &AdaptiveTimeStepping::statistics,
                             py::return_value_policy::copy);

  // --- Runge-Kutta method in the smooth parts ---
  using siconos::simulation::HybridStatistics;
  using siconos::simulation::HybridTimeStepping;
  using siconos::simulation::runge_kutta::ButcherTable;
  py::class_<ButcherTable>(m, "ButcherTable", "coefficients of a Runge-Kutta method")
      .def(py::init([](const siconos::algebra::SiconosDenseMatrix& a,
                       const siconos::algebra::SiconosVector& b,
                       const siconos::algebra::SiconosVector& c, int order,
                       const siconos::algebra::SiconosVector& b_embedded, int embedded_order) {
             return ButcherTable{a, b, c, order, b_embedded, embedded_order};
           }),
           py::arg("a"), py::arg("b"), py::arg("c"), py::arg("order"),
           py::arg("b_embedded") = siconos::algebra::SiconosVector(),
           py::arg("embedded_order") = 0)
      .def_readonly("a", &ButcherTable::a)
      .def_readonly("b", &ButcherTable::b)
      .def_readonly("c", &ButcherTable::c)
      .def_readonly("order", &ButcherTable::order)
      .def_readonly("b_embedded", &ButcherTable::b_embedded)
      .def_readonly("embedded_order", &ButcherTable::embedded_order);
  m.def("explicitMidpoint", &siconos::simulation::runge_kutta::explicitMidpoint,
        "explicit midpoint method, order 2");
  m.def("classicalRK4", &siconos::simulation::runge_kutta::classicalRK4,
        "classical Runge-Kutta method, order 4");
  m.def("fehlberg45", &siconos::simulation::runge_kutta::fehlberg45,
        "pair of Fehlberg: order 4, error estimate with the method of order 5");
  m.def("dormandPrince54", &siconos::simulation::runge_kutta::dormandPrince54,
        "pair of Dormand and Prince: order 5, error estimate with the method of order 4");

  using siconos::simulation::CriticalIntervalOptions;
  py::class_<CriticalIntervalOptions>(
      m, "CriticalIntervalOptions",
      "short intervals of HybridTimeStepping which contain the "
      "impacts, integrated with the scheme of Moreau")
      .def(py::init([](double characteristic_time, bool local_order, double minimal_length,
                       unsigned int max_per_step) {
             return CriticalIntervalOptions{characteristic_time, local_order, minimal_length,
                                            max_per_step};
           }),
           py::arg("characteristic_time"), py::arg("local_order") = true,
           py::arg("minimal_length") = 0.0, py::arg("max_per_step") = 1000)
      .def_readwrite("characteristic_time", &CriticalIntervalOptions::characteristic_time)
      .def_readwrite("local_order", &CriticalIntervalOptions::local_order,
                     "length in h^(p+1) (True) or h^p (False)")
      .def_readwrite("minimal_length", &CriticalIntervalOptions::minimal_length)
      .def_readwrite("max_per_step", &CriticalIntervalOptions::max_per_step,
                     "largest number of critical intervals in one smooth step");

  using siconos::simulation::ContactStepOptions;
  py::class_<ContactStepOptions>(
      m, "ContactStepOptions",
      "steps of the scheme of Moreau in HybridTimeStepping while bodies are in contact, with "
      "a "
      "contact detection. The change of the velocities times the step is smaller than "
      "tolerance (a length), unless the step is h_min")
      .def(py::init([](double h_min, double h_max, double tolerance) {
             return ContactStepOptions{h_min, h_max, tolerance};
           }),
           py::arg("h_min"), py::arg("h_max"), py::arg("tolerance") = 0.0)
      .def_readwrite("h_min", &ContactStepOptions::h_min)
      .def_readwrite("h_max", &ContactStepOptions::h_max)
      .def_readwrite("tolerance", &ContactStepOptions::tolerance);

  using siconos::simulation::RungeKuttaStepOptions;
  py::class_<RungeKuttaStepOptions>(m, "RungeKuttaStepOptions",
                                    "choice of the step of HybridTimeStepping, from the error "
                                    "estimate of an embedded Runge-Kutta pair")
      .def(py::init([](double h_min, double h_max, double position_tolerance) {
             RungeKuttaStepOptions options;
             options.h_min = h_min;
             options.h_max = h_max;
             options.position_tolerance = position_tolerance;
             return options;
           }),
           py::arg("h_min"), py::arg("h_max"), py::arg("position_tolerance"))
      .def_readwrite("h_min", &RungeKuttaStepOptions::h_min)
      .def_readwrite("h_max", &RungeKuttaStepOptions::h_max)
      .def_readwrite("position_tolerance", &RungeKuttaStepOptions::position_tolerance,
                     "absolute tolerance on the positions, for the error of one step")
      .def_readwrite("velocity_tolerance", &RungeKuttaStepOptions::velocity_tolerance,
                     "absolute tolerance on the velocities (default: not used)")
      .def_readwrite("relative_tolerance", &RungeKuttaStepOptions::relative_tolerance)
      .def_readwrite("safety_factor", &RungeKuttaStepOptions::safety_factor)
      .def_readwrite("decrease_factor", &RungeKuttaStepOptions::decrease_factor)
      .def_readwrite("increase_factor", &RungeKuttaStepOptions::increase_factor)
      .def_readwrite("stop_at_h_min", &RungeKuttaStepOptions::stop_at_h_min,
                     "exception (True) or step accepted (False) when h_min is rejected");

  py::class_<HybridStatistics>(m, "HybridStatistics")
      .def_readonly("runge_kutta_steps", &HybridStatistics::runge_kutta_steps)
      .def_readonly("evaluations", &HybridStatistics::evaluations)
      .def_readonly("location_steps", &HybridStatistics::location_steps)
      .def_readonly("critical_intervals", &HybridStatistics::critical_intervals)
      .def_readonly("longest_critical_interval", &HybridStatistics::longest_critical_interval)
      .def_readonly("contact_steps", &HybridStatistics::contact_steps)
      .def_readonly("rejected_contact_steps", &HybridStatistics::rejected_contact_steps)
      .def_readonly("unsolved", &HybridStatistics::unsolved)
      .def_readonly("rejected", &HybridStatistics::rejected)
      .def_readonly("forced", &HybridStatistics::forced)
      .def_readonly("smallest_step", &HybridStatistics::smallest_step)
      .def_readonly("largest_step", &HybridStatistics::largest_step);

  py::class_<HybridTimeStepping, siconos::simulation::TimeStepping, py::smart_holder>(
      m, "HybridTimeStepping",
      "time-stepping with an explicit Runge-Kutta method in the smooth parts of the motion. "
      "The impacts are enclosed in short intervals, integrated with the scheme of Moreau. The "
      "contacts which stay closed are constraints of the smooth parts")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>,
                    const ButcherTable&,
                    std::shared_ptr<siconos::integrators::OneStepIntegrator>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>>(),
           py::arg("nsds"), py::arg("td"), py::arg("table"), py::arg("osi"),
           py::arg("osnspb") = nullptr, "constant step, or steps of the time discretisation")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>, double,
                    const RungeKuttaStepOptions&, const ButcherTable&,
                    std::shared_ptr<siconos::integrators::OneStepIntegrator>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>>(),
           py::arg("nsds"), py::arg("h0"), py::arg("options"), py::arg("table"),
           py::arg("osi"), py::arg("osnspb") = nullptr,
           "step chosen from the error estimate of an embedded pair")
      .def("setCriticalIntervalOptions", &HybridTimeStepping::setCriticalIntervalOptions,
           py::arg("options"), "required if the model has contacts")
      .def("setContactStepOptions", &HybridTimeStepping::setContactStepOptions,
           py::arg("options"), "required with a contact detection")
      .def("isCriticalInterval", &HybridTimeStepping::isCriticalInterval,
           "true if the last computed step is a critical interval")
      .def("closedContacts", &HybridTimeStepping::closedContacts,
           "the interactions which are closed at the end of the last computed step")
      .def(
          "slidingDirections", &HybridTimeStepping::slidingDirections,
          "for each one of closedContacts(), 0 if it sticks or has no friction, otherwise the "
          "sign of its sliding velocity")
      .def_property_readonly("table", &HybridTimeStepping::table,
                             py::return_value_policy::copy)
      .def_property_readonly("statistics", &HybridTimeStepping::statistics,
                             py::return_value_policy::copy);

  py::class_<siconos::simulation::TimeSteppingDirectProjection,
             siconos::simulation::TimeStepping, py::smart_holder>(
      m, "TimeSteppingDirectProjection")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>,
                    std::shared_ptr<siconos::integrators::OneStepIntegrator>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>,
                    std::shared_ptr<siconos::nonsmooth_formulations::OneStepNSProblem>,
                    unsigned int>(),
           py::arg("nsds"), py::arg("td"), py::arg("osi"), py::arg("osnspb_velo"),
           py::arg("osnspb_pos"), py::arg("level") = 1)
      .def("advanceToEvent",
           &siconos::simulation::TimeSteppingDirectProjection::advanceToEvent)
      .def("nextStep", &siconos::simulation::TimeSteppingDirectProjection::nextStep)
      .def("computeCriteria",
           &siconos::simulation::TimeSteppingDirectProjection::computeCriteria)
      .def("setProjectionMaxIteration",
           &siconos::simulation::TimeSteppingDirectProjection::setProjectionMaxIteration,
           py::arg("v"))
      .def("setConstraintTolUnilateral",
           &siconos::simulation::TimeSteppingDirectProjection::setConstraintTolUnilateral,
           py::arg("v"))
      .def("setConstraintTol",
           &siconos::simulation::TimeSteppingDirectProjection::setConstraintTol, py::arg("v"))
      .def("setProjectionUpdate",
           &siconos::simulation::TimeSteppingDirectProjection::setProjectionUpdate,
           py::arg("v"))
      .def("projectionUpdate",
           &siconos::simulation::TimeSteppingDirectProjection::projectionUpdate)
      .def("setProjectionTolq",
           &siconos::simulation::TimeSteppingDirectProjection::setProjectionTolq, py::arg("v"))
      .def("projectionTolq",
           &siconos::simulation::TimeSteppingDirectProjection::projectionTolq);

  // --- event-driven simulation (docs/devel/EVENT_DRIVEN_INTEGRATORS.md) ---
  py::class_<siconos::simulation::EventDriven, siconos::simulation::Simulation,
             py::smart_holder>(m, "EventDriven",
                               "event-driven simulation: integrate the smooth dynamics up to "
                               "the next event (CvodeOSI), solve the impact and acceleration "
                               "problems (OSNSP of ids constants.SICONOS_OSNSP_ED_IMPACT and "
                               "SICONOS_OSNSP_ED_SMOOTH_ACC) at the events")
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>>(),
           py::arg("nsds"), py::arg("td"))
      .def(py::init<std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem>,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation>, std::size_t>(),
           py::arg("nsds"), py::arg("td"), py::arg("nb"))
      .def("insertIntegrator", &siconos::simulation::EventDriven::insertIntegrator,
           py::arg("osi"))
      .def("setToleranceED", &siconos::simulation::EventDriven::setToleranceED, py::arg("tol"),
           "tolerance of the index sets, event location and Newton steps (absolute)")
      .def("toleranceED", &siconos::simulation::EventDriven::toleranceED)
      .def("setNewtonMaxIteration", &siconos::simulation::EventDriven::setNewtonMaxIteration,
           py::arg("max_iter"))
      .def("newtonMaxIteration", &siconos::simulation::EventDriven::newtonMaxIteration)
      .def("setNewtonTolerance", &siconos::simulation::EventDriven::setNewtonTolerance,
           py::arg("tol"))
      .def("newtonTolerance", &siconos::simulation::EventDriven::newtonTolerance)
      .def("setLocalizeEventsMaxIteration",
           &siconos::simulation::EventDriven::setLocalizeEventsMaxIteration,
           py::arg("max_iter"))
      .def("istate", &siconos::simulation::EventDriven::istate)
      .def("setIstate", &siconos::simulation::EventDriven::setIstate, py::arg("istate"));

  auto igpy =
      py::class_<siconos::graphs::InteractionsGraph, py::smart_holder>(m, "InteractionsGraph");

  py::module_ constants = m.def_submodule("constants", "Constants for simulation module");
  constants.attr("SICONOS_OSNSP_TS_VELOCITY") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_TS_VELOCITY);
  constants.attr("SICONOS_OSNSP_TS_POS") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_TS_POS);
  constants.attr("SICONOS_OSNSP_ED_SMOOTH_ACC") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_ACC);
  constants.attr("SICONOS_OSNSP_ED_IMPACT") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_ED_IMPACT);
  constants.attr("SICONOS_OSNSP_ED_SMOOTH_POS") =
      static_cast<int>(siconos::simulation::SICONOS_OSNSP_ED_SMOOTH_POS);

  py::enum_<siconos::simulation::TimeSteppingType>(m, "TimeSteppingType",
                                                   "define the type of time stepping scheme")
      .value("LINEAR", siconos::simulation::TimeSteppingType::LINEAR,
             "force a single iteration of the Newton Solver")
      .value("LINEAR_IMPLICIT", siconos::simulation::TimeSteppingType::LINEAR_IMPLICIT,
             "force a single iteration of the Newton Solver")
      .value("NONLINEAR", siconos::simulation::TimeSteppingType::NONLINEAR,
             "performs the newton iterations up to convergence")
      .value("NONLINEAR_FULL", siconos::simulation::TimeSteppingType::NONLINEAR_FULL,
             "performs the newton iterations up to convergence")
      .export_values();
}
