// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file ConvexPolyhedron.hpp
 *  \brief Convex polyhedra (hull of a set of points) and the contact points between two
 *  of them: separating axis test (SAT) and clipping of the faces in contact.
 */
#ifndef ConvexPolyhedron_hpp
#define ConvexPolyhedron_hpp

#include <Eigen/Geometry>
#include <array>
#include <cstddef>
#include <vector>

#include "SiconosVector.hpp"

namespace siconos::collision::convex {

using Vector3 = siconos::algebra::SiconosVector3;

/** A convex polyhedron: its vertices, its faces (convex polygons, vertices counterclockwise
 *  seen from outside, outward unit normal n and offset d of the plane n . x = d) and its
 *  edges (each once). Built by convexHull, moved by transformed. */
struct Polyhedron {
  struct Face {
    std::vector<std::size_t> vertices = {};
    Vector3 normal = Vector3::UnitZ();
    double offset{0.};
  };
  std::vector<Vector3> vertices = {};
  std::vector<Face> faces = {};
  std::vector<std::array<std::size_t, 2>> edges = {};
  /** mean of the vertices (a point inside) */
  Vector3 center = Vector3::Zero();
};

/** @brief convex hull of a set of points (brute force over the triples of points: meant
 *  for the pieces of rigid bodies, a few tens of vertices).
 *
 *  The faces are the planes through three points with all the points on one side (within
 *  tolerance x the size of the set); the points of a face plane give its polygon (their 2D
 *  hull, without the points inside its edges). The vertices are the input points without
 *  the duplicates; a point inside the hull stays a vertex of no face.
 *  @param points the points (at least four, not coplanar)
 *  @param tolerance relative to the size of the set of points
 */
Polyhedron convexHull(const std::vector<Vector3>& points, double tolerance = 1e-9);

/** the polyhedron moved by the rotation R then the translation x: x + R v */
Polyhedron transformed(const Polyhedron& p, const Vector3& x, const Eigen::Matrix3d& R);

/** options of the contact points between two polyhedra */
struct ContactOptions {
  /** a pair farther apart than this distance has no contact; a clipped point is a contact
   *  if its distance to the reference face is below it */
  double activation_distance{0.};
  /** an edge-edge axis is chosen instead of the best face axis only if its separation is
   *  larger by more than this (absolute) distance: faces in contact give face contacts */
  double edge_bias{1e-6};
  /** maximum number of contact points of a face contact (0: all the clipped points);
   *  otherwise: the deepest point, then the farthest from it, then the points that
   *  enlarge most the area of their polygon */
  std::size_t max_points{0};
};

/** a contact point between polyhedra A and B */
struct Contact {
  /** points on A and on B (world frame), B + gap n = A */
  Vector3 pointA = Vector3::Zero(), pointB = Vector3::Zero();
  /** unit normal, from B towards A */
  Vector3 normal = Vector3::UnitZ();
  /** signed distance, negative for a penetration */
  double gap{0.};
  /** identity of the contact from the features of A and B that make it, stable while
   *  the same features are in contact: {kind, reference face or edge of A, feature of B
   *  or edge of B, extra}; kind: 0 reference face of B (vertex or clipped edge of A),
   *  1 reference face of A, 2 edge-edge */
  std::array<std::size_t, 4> feature = {0, 0, 0, 0};
};

/** separation of A and B along the best separating axis (face normals of A and B, cross
 *  products of their edges): positive when they are apart (a lower bound of their
 *  distance, exact for a vertex-face or an edge-edge closest pair), negative when they
 *  overlap (minus the penetration along the axis of least overlap) */
double separation(const Polyhedron& A, const Polyhedron& B);

/** @brief contact points between A and B (world frame) when their separation is below
 *  the activation distance.
 *
 *  The axis of least overlap (or largest separation) chooses the contact:
 *  - a face of A or B (the reference face, normal n_r): the face of the other polyhedron
 *    most opposed to it (the incident face) is clipped by the side planes of the
 *    reference face; the clipped points within the activation distance of the reference
 *    plane are the contacts (on the incident polyhedron: the point; on the reference one:
 *    its projection on the reference plane);
 *  - an edge of A and an edge of B, when their axis separates more than the best face
 *    axis by options.edge_bias: one contact, the closest points of the two edges.
 */
std::vector<Contact> contacts(const Polyhedron& A, const Polyhedron& B,
                              const ContactOptions& options);

}  // namespace siconos::collision::convex

#endif  // ConvexPolyhedron_hpp
