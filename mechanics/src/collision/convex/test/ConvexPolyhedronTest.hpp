// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#ifndef __ConvexPolyhedronTest__
#define __ConvexPolyhedronTest__

#include <cppunit/TestCase.h>
#include <cppunit/extensions/HelperMacros.h>

class ConvexPolyhedronTest : public CppUnit::TestFixture {
 private:
  CPPUNIT_TEST_SUITE(ConvexPolyhedronTest);
  CPPUNIT_TEST(testHull);
  CPPUNIT_TEST(testFaceContact);
  CPPUNIT_TEST(testVertexContact);
  CPPUNIT_TEST(testEdgeContact);
  CPPUNIT_TEST(testSeparatedAndReduced);
  CPPUNIT_TEST_SUITE_END();

  void testHull();
  void testFaceContact();
  void testVertexContact();
  void testEdgeContact();
  void testSeparatedAndReduced();

 public:
  void setUp() {}
  void tearDown() {}
};

#endif
