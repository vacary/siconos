// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "ConvexPolyhedronTest.hpp"

#include <cmath>
#include <iostream>
#include <set>

#include "ConvexPolyhedron.hpp"

using namespace siconos::collision::convex;

CPPUNIT_TEST_SUITE_REGISTRATION(ConvexPolyhedronTest);

namespace {
/** box [-a, a] x [-b, b] x [-c, c], with a point inside and a point on an edge */
std::vector<Vector3> box(double a, double b, double c) {
  std::vector<Vector3> p;
  for (double x : {-a, a})
    for (double y : {-b, b})
      for (double z : {-c, c}) p.emplace_back(x, y, z);
  p.emplace_back(0., 0., 0.);  // inside: a vertex of no face
  p.emplace_back(0., -b, -c);  // on an edge: not a vertex of a face
  return p;
}
Eigen::Matrix3d rotation(double angle, const Vector3& axis) {
  return Eigen::AngleAxisd(angle, axis.normalized()).toRotationMatrix();
}
}  // namespace

// hull of a box: 6 quadrilateral faces, outward, counterclockwise; 12 edges
void ConvexPolyhedronTest::testHull() {
  std::cout << "--> Test: convex hull of a box." << std::endl;
  auto h = convexHull(box(1., 2., 3.));
  CPPUNIT_ASSERT_EQUAL(std::size_t(6), h.faces.size());
  CPPUNIT_ASSERT_EQUAL(std::size_t(12), h.edges.size());
  for (const auto& f : h.faces) {
    CPPUNIT_ASSERT_EQUAL(std::size_t(4), f.vertices.size());
    // outward: the center below the plane; counterclockwise: (v1 - v0) x (v2 - v0) along n
    CPPUNIT_ASSERT(f.normal.dot(h.center) - f.offset < 0.);
    const auto& v = h.vertices;
    Vector3 n =
        (v[f.vertices[1]] - v[f.vertices[0]]).cross(v[f.vertices[2]] - v[f.vertices[0]]);
    CPPUNIT_ASSERT(n.dot(f.normal) > 0.);
    for (auto k : f.vertices) CPPUNIT_ASSERT(std::abs(f.normal.dot(v[k]) - f.offset) < 1e-12);
  }
  // moved: same faces, planes moved
  auto R = rotation(0.3, Vector3(1., 2., 3.));
  auto m = transformed(h, Vector3(1., -1., 2.), R);
  for (std::size_t f = 0; f < m.faces.size(); f++) {
    CPPUNIT_ASSERT((m.faces[f].normal - R * h.faces[f].normal).norm() < 1e-12);
    for (auto k : m.faces[f].vertices)
      CPPUNIT_ASSERT(std::abs(m.faces[f].normal.dot(m.vertices[k]) - m.faces[f].offset) <
                     1e-12);
  }
  std::cout << "✅ convex hull test ended with success." << std::endl;
}

// a small box resting on a large one with a gap 1e-3, shifted so that it overhangs: a
// face contact, the four corners of the overlap (two corners of A, two clipped points)
void ConvexPolyhedronTest::testFaceContact() {
  std::cout << "--> Test: face contact between two boxes." << std::endl;
  auto lower = convexHull(box(1., 1., 0.5));
  auto upper = transformed(convexHull(box(0.5, 0.5, 0.5)), Vector3(0.8, 0., 1.001),
                           Eigen::Matrix3d::Identity());
  ContactOptions o;
  o.activation_distance = 0.01;
  auto c = contacts(upper, lower, o);  // A: upper, B: lower
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), c.size());
  std::set<std::pair<double, double>> corners;
  for (const auto& k : c) {
    CPPUNIT_ASSERT((k.normal - Vector3::UnitZ()).norm() < 1e-12);  // from B (lower) to A
    CPPUNIT_ASSERT(std::abs(k.gap - 1e-3) < 1e-12);
    CPPUNIT_ASSERT(std::abs(k.pointB.z() - 0.5) < 1e-12);
    CPPUNIT_ASSERT(std::abs(k.pointA.z() - 0.501) < 1e-12);
    CPPUNIT_ASSERT((k.pointA - k.pointB - k.gap * k.normal).norm() < 1e-12);
    corners.insert({std::round(k.pointB.x() * 10) / 10, std::round(k.pointB.y() * 10) / 10});
  }
  // overlap of [0.3, 1.3] and [-1, 1] in x, [-0.5, 0.5] in y
  std::set<std::pair<double, double>> expected = {
      {0.3, -0.5}, {0.3, 0.5}, {1., -0.5}, {1., 0.5}};
  CPPUNIT_ASSERT(corners == expected);
  // A and B swapped: the same points, the normal reversed
  auto d = contacts(lower, upper, o);
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), d.size());
  for (const auto& k : d) CPPUNIT_ASSERT((k.normal + Vector3::UnitZ()).norm() < 1e-12);
  // the features are stable: the same contacts for a slightly moved box
  auto upper2 = transformed(convexHull(box(0.5, 0.5, 0.5)), Vector3(0.801, 0.001, 1.0012),
                            Eigen::Matrix3d::Identity());
  auto c2 = contacts(upper2, lower, o);
  std::set<std::array<std::size_t, 4>> f1, f2;
  for (const auto& k : c) f1.insert(k.feature);
  for (const auto& k : c2) f2.insert(k.feature);
  CPPUNIT_ASSERT(f1 == f2);
  // overlapping (penetration 1e-3): the same contacts, negative gap
  auto upper3 = transformed(convexHull(box(0.5, 0.5, 0.5)), Vector3(0.8, 0., 0.999),
                            Eigen::Matrix3d::Identity());
  auto c3 = contacts(upper3, lower, o);
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), c3.size());
  for (const auto& k : c3) CPPUNIT_ASSERT(std::abs(k.gap + 1e-3) < 1e-12);
  std::cout << "✅ face contact test ended with success." << std::endl;
}

// a cube standing on one vertex above a slab: one contact, the vertex
void ConvexPolyhedronTest::testVertexContact() {
  std::cout << "--> Test: vertex contact." << std::endl;
  auto slab = convexHull(box(2., 2., 0.5));
  // rotation taking the diagonal (1, 1, 1) to -z: the vertex (-1, -1, -1)... to the bottom
  Vector3 diag = Vector3(1., 1., 1.).normalized();
  Eigen::Matrix3d R =
      Eigen::Quaterniond::FromTwoVectors(diag, Vector3::UnitZ()).toRotationMatrix();
  double half = std::sqrt(3.) * 0.25;  // half diagonal of the cube of side 0.5
  auto cube =
      transformed(convexHull(box(0.25, 0.25, 0.25)), Vector3(0.1, 0.2, 0.5 + half + 2e-3), R);
  ContactOptions o;
  o.activation_distance = 0.01;
  auto c = contacts(cube, slab, o);
  CPPUNIT_ASSERT_EQUAL(std::size_t(1), c.size());
  CPPUNIT_ASSERT(std::abs(c[0].gap - 2e-3) < 1e-10);
  CPPUNIT_ASSERT((c[0].pointA - Vector3(0.1, 0.2, 0.502)).norm() < 1e-10);
  CPPUNIT_ASSERT((c[0].normal - Vector3::UnitZ()).norm() < 1e-12);
  std::cout << "✅ vertex contact test ended with success." << std::endl;
}

// two long bars crossed at right angles, each rotated by 45 degrees about its axis: an
// edge-edge contact, one point, normal z
void ConvexPolyhedronTest::testEdgeContact() {
  std::cout << "--> Test: edge-edge contact." << std::endl;
  auto bar = convexHull(box(2., 0.1, 0.1));
  double r = 0.1 * std::sqrt(2.);  // half diagonal of the section
  auto lower = transformed(bar, Vector3::Zero(), rotation(M_PI / 4, Vector3::UnitX()));
  auto upper =
      transformed(bar, Vector3(0.3, -0.2, 2 * r + 1e-3),
                  rotation(M_PI / 2, Vector3::UnitZ()) * rotation(M_PI / 4, Vector3::UnitX()));
  ContactOptions o;
  o.activation_distance = 0.01;
  CPPUNIT_ASSERT(std::abs(separation(upper, lower) - 1e-3) < 1e-10);
  auto c = contacts(upper, lower, o);
  CPPUNIT_ASSERT_EQUAL(std::size_t(1), c.size());
  CPPUNIT_ASSERT_EQUAL(std::size_t(2), c[0].feature[0]);
  CPPUNIT_ASSERT(std::abs(c[0].gap - 1e-3) < 1e-10);
  CPPUNIT_ASSERT((c[0].normal - Vector3::UnitZ()).norm() < 1e-10);
  CPPUNIT_ASSERT((c[0].pointB - Vector3(0.3, 0., r)).norm() < 1e-10);
  CPPUNIT_ASSERT((c[0].pointA - Vector3(0.3, 0., r + 1e-3)).norm() < 1e-10);
  std::cout << "✅ edge-edge contact test ended with success." << std::endl;
}

// boxes apart (no contact beyond the activation distance); a face contact of many
// points reduced to four
void ConvexPolyhedronTest::testSeparatedAndReduced() {
  std::cout << "--> Test: separated boxes, reduced contact." << std::endl;
  auto lower = convexHull(box(1., 1., 0.5));
  auto upper = transformed(convexHull(box(0.5, 0.5, 0.5)), Vector3(0., 0., 1.05),
                           Eigen::Matrix3d::Identity());
  ContactOptions o;
  o.activation_distance = 0.01;
  CPPUNIT_ASSERT(std::abs(separation(upper, lower) - 0.05) < 1e-12);
  CPPUNIT_ASSERT(contacts(upper, lower, o).empty());
  // an octagonal prism on the slab, rotated about z: 8 points, reduced to 4
  std::vector<Vector3> prism;
  for (int k = 0; k < 8; k++)
    for (double z : {-0.2, 0.2})
      prism.emplace_back(0.5 * std::cos(k * M_PI / 4), 0.5 * std::sin(k * M_PI / 4), z);
  auto p =
      transformed(convexHull(prism), Vector3(0., 0., 0.7), rotation(0.1, Vector3::UnitZ()));
  auto all = contacts(p, lower, o);
  CPPUNIT_ASSERT_EQUAL(std::size_t(8), all.size());
  o.max_points = 4;
  auto four = contacts(p, lower, o);
  CPPUNIT_ASSERT_EQUAL(std::size_t(4), four.size());
  // the four kept points span a large part of the octagon: area above half of it
  // (area of the octagon of circumradius 0.5: 2 sqrt(2) 0.25)
  Vector3 m = Vector3::Zero();
  for (const auto& k : four) m += k.pointB;
  m /= 4.;
  double area = 0.;
  std::vector<std::pair<double, Vector3>> ring;
  for (const auto& k : four) {
    Vector3 d = k.pointB - m;
    ring.emplace_back(std::atan2(d.y(), d.x()), d);
  }
  std::sort(ring.begin(), ring.end(),
            [](const auto& a, const auto& b) { return a.first < b.first; });
  for (std::size_t i = 0; i < 4; i++)
    area += 0.5 * ring[i].second.cross(ring[(i + 1) % 4].second).z();
  CPPUNIT_ASSERT(area > 0.5 * 2. * std::sqrt(2.) * 0.25);
  std::cout << "✅ separated and reduced test ended with success." << std::endl;
}
