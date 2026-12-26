// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file FEContactDetection3D.hpp
 */
#ifndef FEContactDetection3D_H
#define FEContactDetection3D_H

#include <array>
#include <map>
#include <memory>
#include <vector>

#include "InteractionManager.hpp"
#include "SiconosVector.hpp"

namespace siconos::modeling {
class Interaction;
class LagrangianDS;
class NonSmoothLaw;
}  // namespace siconos::modeling

namespace siconos::mechanics::fem {

class FENode;
class FiniteElementLinearTIDS;

/** @brief Contact detection between the deformable bodies of one or several 3D finite
 *  element solids (node to face, NodeFace3DR) and between the solids and planes, fixed or
 *  attached to rigid bodies (NodePlane3DR).
 *
 *  The bodies are the connected components of the linear tetrahedra (TH4) of the meshes
 *  (e.g. the blocks of a wall in one gmsh file, one volume per block, no shared vertices;
 *  or one solid per block, each with its material: addSolid). The bodies of all the solids
 *  are numbered together by the reference position of their centroid: by z, then y, then x
 *  (bottom to top). The boundary of each body is made of the triangular faces that belong
 *  to one tetrahedron only, oriented outward ((b - a) x (c - a) points outside, see
 *  NodeFace3DR). The bodies must be convex.
 *
 *  At each step (positions at the beginning of the step), for each pair of bodies
 *  (slave i, master j) whose bounding boxes, enlarged by the activation distance, overlap
 *  (found by sorting the boxes along x; one pass, the default: i < j only, the nodes of the
 *  lower body against the faces of the upper one; two passes: also i > j):
 *  - for each boundary node P of i in the enlarged box of j, and each face f of j whose
 *    bounding box, enlarged by the activation distance and the edge tolerance, contains P
 *    (the faces of j are first restricted to those whose enlarged box meets the box of i,
 *    i.e. to the faces near the joint between the two bodies):
 *    g_f = n_f . (P - A_f), Q the projection of P on the plane of f; only the faces where
 *    the distance from Q to each edge of f, positive inside, is at least -edge_tolerance,
 *    and with n_f . n_P < 0, are considered (n_P the outward normal of i at P, mean of the
 *    normals of its boundary faces weighted by their areas);
 *  - a node already in contact with j keeps its face while it is considered;
 *  - otherwise, among the considered faces with g_f >= max g - activation distance, the
 *    face with the smallest n_f . n_P (normals the most opposed);
 *  - the node is a contact if g_f < activation distance.
 *  A contact gets an Interaction (NodeFace3DR; the nonsmooth law of the pair of solids,
 *  setNonSmoothLaw, by default that of the constructor) on the solid of the two bodies, or
 *  on the solid of the node and the solid of the face (in this order) if they differ; its face
 * is updated when it changes, and it is unlinked when the node is no longer a contact. A node
 * may be in contact with several bodies.
 *
 *  For each plane, a candidate node is a contact (NodePlane3DR) if its distance to the
 *  plane is below the activation distance of the plane. The plane is unbounded: a plane of
 *  a rigid body stands for a face larger than the region of the candidate nodes.
 *
 *  The activation distance must be larger than the largest gap that can close within a
 *  step (|relative normal velocity| h). The edge tolerance keeps the nodes on the edges and
 *  at the corners of a body facing a face that ends there (blocks with aligned sides).
 */
class FEContactDetection3D : public siconos::simulation::InteractionManager {
 public:
  using NodePtr = std::shared_ptr<FENode>;
  using Vector3 = siconos::algebra::SiconosVector3;
  using Face = std::array<NodePtr, 3>;

  /** a body: connected component of the mesh */
  struct Body {
    /** index of its solid (order of the constructor and addSolid) */
    std::size_t solid{0};
    /** boundary nodes */
    std::vector<NodePtr> nodes = {};
    /** boundary faces, outward */
    std::vector<Face> faces = {};
    /** for each boundary node, its boundary faces */
    std::vector<std::vector<std::size_t>> node_faces = {};
  };

  /** a detected node to face contact */
  struct NodeFaceContact {
    NodePtr node{nullptr};
    std::shared_ptr<siconos::modeling::Interaction> interaction{nullptr};
    std::size_t slave{0}, master{0}, face{0};
  };

  /** a plane (fixed or attached to a rigid body) and its contacts */
  struct Plane {
    std::vector<NodePtr> candidates = {};
    Vector3 origin = Vector3::Zero(), normal = Vector3::UnitZ();
    std::shared_ptr<siconos::modeling::LagrangianDS> body{nullptr};
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw{nullptr};
    double activation_distance{0.};
    /** contacts, by node (first dof index of the node) */
    std::map<std::size_t, std::shared_ptr<siconos::modeling::Interaction>> contacts = {};
  };

 protected:
  std::vector<std::shared_ptr<FiniteElementLinearTIDS>> solids_ = {};
  /** first index of the dofs of each solid in the node keys (sum of the dimensions of the
   *  solids before it) */
  std::vector<std::size_t> dof_offset_ = {};
  std::vector<Body> bodies_ = {};
  std::vector<Plane> planes_ = {};
  std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw_{nullptr};
  double activation_distance_{0.};
  double edge_tolerance_{0.};
  bool two_pass_{false};
  /** nonsmooth laws of pairs of solids (i <= j), instead of nslaw_ */
  std::map<std::pair<std::size_t, std::size_t>,
           std::shared_ptr<siconos::modeling::NonSmoothLaw>>
      pair_nslaws_ = {};
  /** contacts, by (key of the node, master body) */
  std::map<std::pair<std::size_t, std::size_t>, NodeFaceContact> fe_contacts_ = {};
  /** body of each node */
  std::map<const FENode*, std::size_t> body_of_ = {};
  /** solid of each node */
  std::map<const FENode*, std::size_t> solid_of_ = {};

  /** the bodies of all the solids, their boundaries */
  void buildBodies();

 public:
  /** @brief constructor
   *  @param fesolid finite element solid (one connected component of TH4 per body)
   *  @param nslaw nonsmooth law of the contacts between bodies (NewtonImpactNSL: size 1,
   *   NewtonImpactFrictionNSL of size 3)
   *  @param activation_distance a contact is created when the gap is below this distance
   *  @param edge_tolerance extension of the faces beyond their edges for the projection test
   *  @param two_pass true: each pair of bodies in both directions
   */
  FEContactDetection3D(std::shared_ptr<FiniteElementLinearTIDS> fesolid,
                       std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw,
                       double activation_distance, double edge_tolerance = 0.,
                       bool two_pass = false);

  virtual ~FEContactDetection3D() noexcept = default;

  /** @brief add a solid (before the first detection): its bodies are numbered with those
   *  of the other solids, bottom to top
   *  @return index of the solid (0 for the solid of the constructor)
   */
  std::size_t addSolid(std::shared_ptr<FiniteElementLinearTIDS> fesolid);

  /** the solids, in the order of the constructor and addSolid */
  inline const std::vector<std::shared_ptr<FiniteElementLinearTIDS>>& solids() const {
    return solids_;
  }

  /** @brief nonsmooth law of the contacts between the bodies of solids i and j (i = j: the
   *  bodies of solid i); by default, the law of the constructor */
  void setNonSmoothLaw(std::size_t i, std::size_t j,
                       std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw);

  /** nonsmooth law of the contacts between the bodies of solids i and j */
  std::shared_ptr<siconos::modeling::NonSmoothLaw> nonSmoothLaw(std::size_t i,
                                                                std::size_t j) const;

  /** index of the solid of a node (std::size_t(-1) if the node is in none) */
  std::size_t solidOf(const NodePtr& node) const;

  /** key of a node in feContacts and planeContacts: its first dof index in its solid, plus
   *  the sum of the dimensions of the solids before it (its first dof index with one solid)
   */
  std::size_t nodeKey(const NodePtr& node) const;

  /** @brief add a plane, fixed or attached to a rigid body
   *  @param candidates nodes of the solids that may come into contact with it
   *  @param origin a point of the plane (body frame, world frame for a fixed plane)
   *  @param normal normal of the plane, towards the solid (body frame, world frame for a
   *  fixed plane)
   *  @param nslaw nonsmooth law of the contacts (size 1 or 3)
   *  @param activation_distance a contact is created when the gap is below this distance
   *  @param body rigid body carrying the plane, q = (x, theta) of size 6 (see NodePlane3DR);
   *  nullptr for a fixed plane
   *  @return index of the plane
   */
  std::size_t addPlane(const std::vector<NodePtr>& candidates, const Vector3& origin,
                       const Vector3& normal,
                       std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw,
                       double activation_distance,
                       std::shared_ptr<siconos::modeling::LagrangianDS> body = nullptr);

  /** the bodies, numbered bottom to top */
  inline const std::vector<Body>& bodies() const { return bodies_; }

  /** index of the body of a node (std::size_t(-1) if the node is in no TH4 element) */
  std::size_t bodyOf(const NodePtr& node) const;

  /** current contacts between bodies, by (key of the node, see nodeKey, master body) */
  inline const std::map<std::pair<std::size_t, std::size_t>, NodeFaceContact>& feContacts()
      const {
    return fe_contacts_;
  }

  /** current contacts with a plane, by node (key of the node, see nodeKey) */
  inline const std::map<std::size_t, std::shared_ptr<siconos::modeling::Interaction>>&
  planeContacts(std::size_t plane = 0) const {
    return planes_.at(plane).contacts;
  }

  /** Called by Simulation after updating positions prior to starting
   * the Newton loop: fixed planes, then contacts between bodies. */
  void updateInteractions(
      std::shared_ptr<siconos::simulation::Simulation> simulation) override;
};
}  // namespace siconos::mechanics::fem
#endif  // FEContactDetection3D_H
