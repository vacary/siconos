// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "LagrangianRheonomousRTest.hpp"

#include <memory>
#include <vector>

#include "BlockVector.hpp"
#include "EqualityConditionNSL.hpp"
#include "Interaction.hpp"
#include "LagrangianDS.hpp"
#include "NewtonImpactNSL.hpp"
#include "SiconosVector.hpp"
#include "StorageTools.hpp"

#define CPPUNIT_ASSERT_NOT_EQUAL(message, alpha, omega) \
  if ((alpha) == (omega)) CPPUNIT_FAIL(message);

// test suite registration
CPPUNIT_TEST_SUITE_REGISTRATION(LagrangianRheonomousRTest);

void LagrangianRheonomousRTest::setUp() {}

void LagrangianRheonomousRTest::tearDown() {}

// Complete test of LagrangianRheonomousR: see CamFollower example.

//  constructor:
void LagrangianRheonomousRTest::testBuildLagrangianRheonomousR0() {
  auto rel = std::make_shared<siconos::modeling::LagrangianRheonomousR>();
  CPPUNIT_ASSERT_EQUAL_MESSAGE("testBuildLagrangianRheonomousR3a : ",
                               rel->getType() == siconos::modeling::RelationType::Lagrangian,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      "testBuildLagrangianRheonomousR3b : ",
      rel->getSubType() == siconos::modeling::RelationSubType::RheonomousR, true);

  auto hfunc = [](const siconos::algebra::BlockVector& pos, double time,
                  Eigen::Ref<siconos::algebra::MapVectorType> result) { result.setZero(); };

  auto jachq = [](const siconos::algebra::BlockVector& pos, double time,
                  Eigen::Ref<siconos::algebra::MapType> result) { result.setZero(); };

  auto dhdt = [](const siconos::algebra::BlockVector& pos, double time,
                 Eigen::Ref<siconos::algebra::MapVectorType> result) { result.setZero(); };

  rel->setComputehFunction(hfunc);

  rel->setComputeContactMatrixFunction(jachq);

  rel->setComputedhdtFunction(dhdt);

  // For a complete test/example with initialize(inter), compute call and so on
  // see CamFollower-Rheonomous
  std::cout << " data Constructor LagrangianRheonomousR ok" << std::endl;
}

void LagrangianRheonomousRTest::testOutputWithoutdhdt() {
  // without function for dh/dt, y[1] = H v: dh/dt must be zero, not the content of the memory
  using siconos::algebra::SiconosVector;
  const siconos::algebra::Index size = 8;
  const SiconosVector v0 = SiconosVector::LinSpaced(size, 1.0, 2.0);
  auto ds = std::make_shared<siconos::modeling::LagrangianDS>(SiconosVector::Zero(size), v0,
                                                              siconos::algebra::copy_t);
  auto rel = std::make_shared<siconos::modeling::LagrangianRheonomousR>();
  rel->setComputehFunction(
      [](const siconos::algebra::BlockVector&, double,
         Eigen::Ref<siconos::algebra::MapVectorType> result) { result.setZero(); });
  rel->setComputeContactMatrixFunction(
      [](const siconos::algebra::BlockVector&, double,
         Eigen::Ref<siconos::algebra::MapType> result) { result.setIdentity(); });
  auto inter = std::make_shared<siconos::modeling::Interaction>(
      std::make_shared<siconos::modeling::EqualityConditionNSL>(size), rel);
  siconos::modeling::NonSmoothDynamicalSystem nsds(0., 1.);
  nsds.insertDynamicalSystem(ds);
  nsds.link(inter, ds);
  inter->initializeMemory(1);
  {  // fill the memory that the relation is likely to get
    std::vector<std::unique_ptr<SiconosVector>> blocks;
    for (int i = 0; i < 100; ++i)
      blocks.push_back(std::make_unique<SiconosVector>(SiconosVector::Constant(size, 1e3)));
  }
  inter->computeOutput(0., 1);
  CPPUNIT_ASSERT_DOUBLES_EQUAL(0., (*inter->y(1) - v0).norm(), 1e-14);
}
