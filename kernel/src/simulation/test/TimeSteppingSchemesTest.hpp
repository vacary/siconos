// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef TimeSteppingSchemesTest_hpp
#define TimeSteppingSchemesTest_hpp

#include <cppunit/extensions/HelperMacros.h>

/** Integration (non-regression) tests of the time-stepping schemes.

    Each test builds a small nonsmooth mechanical (or electrical) system, integrates it over
    a short time with one scheme, and compares 10 samples of the trajectory (time, state,
    gaps and multipliers) with a reference file `<test name>.ref` of this directory.

    The systems cover: linear and nonlinear Lagrangian systems, Newton-Euler bodies, single
    and multiple contacts, simultaneous impacts, resting contacts, Coulomb friction (sliding
    and sticking), bilateral constraints, a free rigid body and a first-order system.

    To create or update the reference files after an intended change of the results, run the
    test with the environment variable SICONOS_REGENERATE_TEST_REFS set: the references are
    then written into the source directory (and the test passes).
*/
class TimeSteppingSchemesTest : public CppUnit::TestFixture {
  CPPUNIT_TEST_SUITE(TimeSteppingSchemesTest);

  // Column of beads (linear Lagrangian, 4 unilateral contacts, multiple impacts)
  CPPUNIT_TEST(beadsMoreauJean);
  CPPUNIT_TEST(beadsReplacedModelMoreauJean);
  CPPUNIT_TEST(indexSetsOfTheSimulation);
  CPPUNIT_TEST(beadsTwoSimulationsOfTheSameModel);
  CPPUNIT_TEST(beadsCombinedProjection);
  CPPUNIT_TEST(beadsDirectProjection);
  CPPUNIT_TEST(beadsD1MinusAccelerationLevel);
  CPPUNIT_TEST(beadsD1MinusVelocityLevel);
  CPPUNIT_TEST(beadsSchatzmanPaoli);

  // Linear oscillators against obstacles (diagonal Lagrangian system)
  CPPUNIT_TEST(oscillatorsMoreauJeanBilbao);

  // Disk with Coulomb friction in 2D (sliding then rolling)
  CPPUNIT_TEST(disk2DFrictionMoreauJean);

  // Sphere with Coulomb friction in 3D (local and global formulations)
  CPPUNIT_TEST(sphere3DFrictionMoreauJean);
  CPPUNIT_TEST(sphere3DFrictionMoreauJeanGOSI);
  CPPUNIT_TEST(sphereSpinningFriction);

  // Rocking block (nonlinear relations, 2 contacts)
  CPPUNIT_TEST(rockingBlockMoreauJean);
  CPPUNIT_TEST(rockingBlockCombinedProjection);
  CPPUNIT_TEST(rockingBlockCombinedProjectionFromOrigin);
  CPPUNIT_TEST(rockingBlockDirectProjection);
  CPPUNIT_TEST(rockingBlockD1Minus);

  // Double pendulum (nonlinear Lagrangian system, nonlinear relations, 2 contacts)
  CPPUNIT_TEST(doublePendulumMoreauJean);
  CPPUNIT_TEST(doublePendulumD1Minus);

  // Pendulum in Cartesian coordinates (bilateral constraint + unilateral contact)
  CPPUNIT_TEST(bilateralPendulumMoreauJean);
  CPPUNIT_TEST(bilateralPendulumCombinedProjection);

  // Newton-Euler cube landing on a plane (8 corners)
  CPPUNIT_TEST(cubeFrictionMoreauJean);
  CPPUNIT_TEST(cubeFrictionMoreauJeanGOSI);
  CPPUNIT_TEST(cubeFrictionMoreauJeanGOSIRestitutionTerm);
  CPPUNIT_TEST(cubeMoreauJean);
  CPPUNIT_TEST(cubeDirectProjection);
  CPPUNIT_TEST(cubeCombinedProjection);

  // Free Newton-Euler body (gyroscopic effects, intermediate axis)
  CPPUNIT_TEST(freeRigidBodyMoreauJean);

  // First-order system: RLC circuit with a diode
  CPPUNIT_TEST(circuitRLCDEulerMoreau);
  CPPUNIT_TEST(circuitRLCDEulerMoreauResiduals);
  // First-order system with a nonlinear (Type2R) relation and a relay law
  CPPUNIT_TEST(stepSystemEulerMoreauType2R);

  // Variants added for the coverage of the time-stepping code
  CPPUNIT_TEST(beadsManagedMoreauJean);
  CPPUNIT_TEST(beadsMoreauJeanSparseBlockStorage);
  CPPUNIT_TEST(sphere3DFrictionMoreauJeanReducedDirect);
  CPPUNIT_TEST(springChainClampedMoreauJean);
  CPPUNIT_TEST(springChainMoreauJean);
  CPPUNIT_TEST(frictionOscillatorMoreauJean);
  CPPUNIT_TEST(frictionOscillatorMoreauJeanGOSI);
  CPPUNIT_TEST(frictionOscillatorSparseMoreauJean);
  CPPUNIT_TEST(frictionOscillatorSparseMoreauJeanGOSI);
  CPPUNIT_TEST(sphere3DFrictionMoreauJeanGOSIGlobalReduced);
  CPPUNIT_TEST(bilateralPendulumDirectProjection);
  CPPUNIT_TEST(doublePendulumMoreauJeanNonlinearFull);
  CPPUNIT_TEST(stackMoreauJean);
  CPPUNIT_TEST(stackDirectProjection);
  CPPUNIT_TEST(stackMoreauJeanSymmetricGraph);
  CPPUNIT_TEST(springChainSchatzmanPaoli);
  // variable time step
  CPPUNIT_TEST(variableStepSecondOrder);
  CPPUNIT_TEST(variableStepEulerMoreau);
  CPPUNIT_TEST(variableStepSchatzmanPaoliThrows);
  CPPUNIT_TEST(variableStepNewMarkAlpha);
  CPPUNIT_TEST(variableStepBouncingBall);
  CPPUNIT_TEST(noOneStepProblem);
  CPPUNIT_TEST(rejectedStep);
  CPPUNIT_TEST(rejectedStepErrors);
  CPPUNIT_TEST(adaptiveStepConstant);
  CPPUNIT_TEST(adaptiveStepBouncingBall);
  CPPUNIT_TEST(adaptiveStepFailures);
  CPPUNIT_TEST(adaptiveStepHalvingRejection);
  CPPUNIT_TEST(adaptiveStepHalving);
  CPPUNIT_TEST(hybridSmoothOrder);
  CPPUNIT_TEST(hybridAdaptiveStep);
  CPPUNIT_TEST(hybridFormulas);
  CPPUNIT_TEST(hybridImpacts);
  CPPUNIT_TEST(hybridImpactsNonlinear);
  CPPUNIT_TEST(hybridClosedContacts);
  CPPUNIT_TEST(hybridSolids);
  CPPUNIT_TEST(hybridFriction);
  CPPUNIT_TEST(hybridErrors);
  // comparison with a dense linear system, or with an analytical solution
  CPPUNIT_TEST(diagonalSystemsMoreauJean);
  CPPUNIT_TEST(impactsNewMarkAlpha);
  CPPUNIT_TEST(restingContactNewMarkAlpha);

  // Same trajectory from different descriptions of a system
  CPPUNIT_TEST(diagonalSystemMoreauJean);
  CPPUNIT_TEST(clampedNonlinearSystemMoreauJean);
  CPPUNIT_TEST(movingBoundaryMoreauJean);
  CPPUNIT_TEST(nonlinearSystemMoreauJeanGOSI);
  CPPUNIT_TEST(gyroscopicBodyMoreauJeanGOSI);
  CPPUNIT_TEST(compliantContactMoreauJean);

  CPPUNIT_TEST_SUITE_END();

 public:
  void beadsMoreauJean();
  void beadsReplacedModelMoreauJean();
  void indexSetsOfTheSimulation();
  void beadsTwoSimulationsOfTheSameModel();
  void beadsCombinedProjection();
  void beadsDirectProjection();
  void beadsD1MinusAccelerationLevel();
  void beadsD1MinusVelocityLevel();
  void beadsSchatzmanPaoli();
  void oscillatorsMoreauJeanBilbao();
  void disk2DFrictionMoreauJean();
  void sphere3DFrictionMoreauJean();
  void sphere3DFrictionMoreauJeanGOSI();
  void sphereSpinningFriction();
  void rockingBlockMoreauJean();
  void rockingBlockCombinedProjection();
  void rockingBlockCombinedProjectionFromOrigin();
  void rockingBlockDirectProjection();
  void rockingBlockD1Minus();
  void doublePendulumMoreauJean();
  void doublePendulumD1Minus();
  void bilateralPendulumMoreauJean();
  void bilateralPendulumCombinedProjection();
  void cubeFrictionMoreauJean();
  void cubeFrictionMoreauJeanGOSI();
  void cubeFrictionMoreauJeanGOSIRestitutionTerm();
  void cubeMoreauJean();
  void cubeDirectProjection();
  void cubeCombinedProjection();
  void freeRigidBodyMoreauJean();
  void circuitRLCDEulerMoreau();
  void circuitRLCDEulerMoreauResiduals();
  void stepSystemEulerMoreauType2R();

 private:
  void circuitRLCD(bool residuals);

 public:
  void beadsManagedMoreauJean();
  void beadsMoreauJeanSparseBlockStorage();
  void sphere3DFrictionMoreauJeanReducedDirect();
  void springChainClampedMoreauJean();
  void springChainMoreauJean();
  void frictionOscillatorMoreauJean();
  void frictionOscillatorMoreauJeanGOSI();
  void frictionOscillatorSparseMoreauJean();
  void frictionOscillatorSparseMoreauJeanGOSI();
  void sphere3DFrictionMoreauJeanGOSIGlobalReduced();
  void bilateralPendulumDirectProjection();
  void doublePendulumMoreauJeanNonlinearFull();
  void stackMoreauJean();
  void stackDirectProjection();
  void stackMoreauJeanSymmetricGraph();
  void springChainSchatzmanPaoli();
  void diagonalSystemMoreauJean();
  void clampedNonlinearSystemMoreauJean();
  void movingBoundaryMoreauJean();
  void nonlinearSystemMoreauJeanGOSI();
  void gyroscopicBodyMoreauJeanGOSI();
  void compliantContactMoreauJean();
  void variableStepSecondOrder();
  void variableStepEulerMoreau();
  void variableStepSchatzmanPaoliThrows();
  void variableStepNewMarkAlpha();
  void variableStepBouncingBall();
  void noOneStepProblem();
  void rejectedStep();
  void rejectedStepErrors();
  void adaptiveStepConstant();
  void adaptiveStepBouncingBall();
  void adaptiveStepFailures();
  void adaptiveStepHalvingRejection();
  void adaptiveStepHalving();
  void hybridSmoothOrder();
  void hybridAdaptiveStep();
  void hybridFormulas();
  void hybridImpacts();
  void hybridImpactsNonlinear();
  void hybridClosedContacts();
  void hybridSolids();
  void hybridFriction();
  void hybridErrors();
  void diagonalSystemsMoreauJean();
  void impactsNewMarkAlpha();
  void restingContactNewMarkAlpha();
};

#endif
