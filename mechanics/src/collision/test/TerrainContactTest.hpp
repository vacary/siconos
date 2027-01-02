// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef __TerrainContactTest__
#define __TerrainContactTest__

#include <cppunit/TestCase.h>
#include <cppunit/extensions/HelperMacros.h>

class TerrainContactTest : public CppUnit::TestFixture {
 private:
  CPPUNIT_TEST_SUITE(TerrainContactTest);
  CPPUNIT_TEST(testSearch);
  CPPUNIT_TEST(testConstraints);
  CPPUNIT_TEST(testRelation);
  CPPUNIT_TEST(testSliding);
  CPPUNIT_TEST(testValley);
  CPPUNIT_TEST(testFlight);
  CPPUNIT_TEST(testHybrid);
  CPPUNIT_TEST(testErrors);
  CPPUNIT_TEST_SUITE_END();

  void testSearch();
  void testConstraints();
  void testRelation();
  void testSliding();
  void testValley();
  void testFlight();
  void testHybrid();
  void testErrors();

 public:
  void setUp() {}
  void tearDown() {}
};

#endif
