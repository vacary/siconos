// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "PIDTest.hpp"

#include <algorithm>
#include <cmath>

#include "ControlCvodeSimulation.hpp"
#include "ControlManager.hpp"
#include "ControlZOHAdditionalTerms.hpp"
#include "ControlZOHSimulation.hpp"
#include "Event.hpp"
#include "EventsManager.hpp"
#include "FirstOrderLinearDS.hpp"
#include "LinearSensor.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "PID.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"
#include "StorageTools.hpp"
#include "TimeDiscretisation.hpp"
#include "TimeStepping.hpp"
#include "ZeroOrderHoldOSI.hpp"
#include "io.hpp"

#define CPPUNIT_ASSERT_NOT_EQUAL(message, alpha, omega) \
  if ((alpha) == (omega)) CPPUNIT_FAIL(message);

// test suite registration
CPPUNIT_TEST_SUITE_REGISTRATION(PIDTest);

void PIDTest::setUp() {
  _A = std::make_shared<siconos::algebra::SiconosMatrix>(_n, _n);
  _A->setZero();
  (*_A)(0, 1) = 1.0;
  _x0 = std::make_shared<siconos::algebra::SiconosVector>(_n);
  _x0->setZero();
  (*_x0)(0) = 10.0;
  (*_x0)(1) = 0.0;
  _xFinal = 0.0;

  _K = std::make_shared<siconos::algebra::SiconosVector>(3);
  (*_K)(0) = .25;
  (*_K)(1) = .125;
  (*_K)(2) = 2.0;
}

void PIDTest::init() {
  _DS =
      std::make_shared<siconos::modeling::FirstOrderLinearDS>(*_x0, siconos::algebra::alias_t);
  _DS->setConstantA(*_A, siconos::algebra::alias_t);
  auto C = std::make_shared<siconos::algebra::SiconosMatrix>(1, 2);
  C->setZero();
  (*C)(0, 0) = 1;
  _sensor = std::make_shared<siconos::control::LinearSensor>(_DS, C);
  auto B = std::make_shared<siconos::algebra::SiconosMatrix>(2, 1);
  B->setZero();
  (*B)(1, 0) = 1;
  _PIDcontroller = std::make_shared<siconos::control::PID>(_sensor, B);
  _PIDcontroller->setRef(_xFinal);
  _PIDcontroller->setK(_K);
  _PIDcontroller->setDeltaT(_h);
}

void PIDTest::tearDown() {}

void PIDTest::testPIDZOH() {
  init();
  auto simZOH = std::make_shared<siconos::control::ControlZOHSimulation>(_t0, _T, _h);
  simZOH->addDynamicalSystem(_DS);
  simZOH->addSensor(_sensor, _h);
  simZOH->addActuator(_PIDcontroller, _h);
  simZOH->initialize();
  simZOH->run();
  auto data = simZOH->data();
  siconos::algebra::io::write("PIDZOH.dat", *data, siconos::algebra::io::ASCII_OUT,
                              siconos::algebra::io::WriteType::nodim);
  // Reference Matrix
  auto dataRef = siconos::algebra::io::readDenseMatrix("PID.ref");

  // std::cout << diff << std::endl;
  auto diff = *data - dataRef;
  auto error = siconos::algebra::normInf(diff);
  std::cout << "------- Integration done, error = " << error << " -------\n";
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testPIDZOH : ", error < _tol, true);
}

void PIDTest::testPIDCvode() {
  init();
  auto simCvode = std::make_shared<siconos::control::ControlCvodeSimulation>(_t0, _T, _h);
  simCvode->addDynamicalSystem(_DS);
  simCvode->addSensor(_sensor, _h);
  simCvode->addActuator(_PIDcontroller, _h);
  simCvode->initialize();
  simCvode->run();
  auto& data = *simCvode->data();
  siconos::algebra::io::write("PIDCvode.dat", data, siconos::algebra::io::ASCII_OUT,
                              siconos::algebra::io::WriteType::nodim);
  // Reference Matrix
  auto dataRef = siconos::algebra::io::readDenseMatrix("PID.ref");
  auto diff = data - dataRef;
  std::cout << "------- Integration done, error = " << siconos::algebra::normInf(diff)
            << " -------" << std::endl;
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testPIDCvode : ", siconos::algebra::normInf(diff) < _tol,
                               true);
}

void PIDTest::testPIDZOHControlInitializedLast() {
  init();
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(_t0, _T);
  nsds->insertDynamicalSystem(_DS);
  auto td = std::make_shared<siconos::simulation::TimeDiscretisation>(_t0, _h);
  auto osi = std::make_shared<siconos::integrators::ZeroOrderHoldOSI>();
  osi->setExtraAdditionalTerms(
      std::make_shared<siconos::control::ControlZOHAdditionalTerms>());
  auto sim = std::make_shared<siconos::simulation::TimeStepping>(nsds, td, 0);
  sim->insertIntegrator(osi);
  siconos::control::ControlManager control{sim};
  control.addSensorPtr(_sensor,
                       std::make_shared<siconos::simulation::TimeDiscretisation>(_t0, _h));
  control.addActuatorPtr(_PIDcontroller,
                         std::make_shared<siconos::simulation::TimeDiscretisation>(_t0, _h));
  // the input matrix of the actuator is not known yet
  sim->initialize();
  control.initialize(*nsds);

  auto& events = *sim->eventsManager();
  while (sim->hasNextEvent()) {
    if (events.nextEvent()->getType() == siconos::simulation::EventType::TD)
      sim->computeOneStep();
    sim->nextStep();
  }
  auto dataRef = siconos::algebra::io::readDenseMatrix("PID.ref");
  const auto last = dataRef.rows() - 1;
  const auto& x = *_DS->x();
  const auto error =
      std::max(std::abs(x(0) - dataRef(last, 1)), std::abs(x(1) - dataRef(last, 2)));
  std::cout << "------- Integration done, error = " << error << " -------\n";
  CPPUNIT_ASSERT_MESSAGE("testPIDZOHControlInitializedLast", error < _tol);
}
