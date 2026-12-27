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
#include <set>
#include <vector>

#include "ConvexPolyhedron.hpp"
#include "InteractionManager.hpp"
#include "SiconosVector.hpp"

namespace siconos::modeling {
class Interaction;
class LagrangianDS;
class NewtonEulerDS;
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
 *  Rigid bodies (addRigidBody: NewtonEulerDS, e.g. RigidBodyDS; addStaticBody: fixed),
 *  made of convex pieces, are in contact with each other (ContactR, as with Bullet): the
 *  pairs of pieces are found by the broad phase of cxd (sweep and prune on their boxes,
 *  enlarged by the activation distance), filtered by a GJK test of cxd (the pieces within
 *  about the activation distance); the contact points of a pair are given by
 *  siconos::collision::convex::contacts (separating axis, clipping of the faces in
 *  contact, rigidContactOptions); a contact keeps its Interaction while the same features
 *  of the two pieces make it. The law of a contact between rigid bodies is the law of
 *  their collision groups (insertNonSmoothLaw); without one, they do not touch.
 *
 *  Between a finite element body and a rigid piece whose enlarged boxes overlap (cxd
 *  broad phase; the law of the group of the solid, setSolidGroup, and of the rigid body):
 *  - a boundary node is a contact (NodePlane3DR, the plane of a face of the piece) if the
 *    largest signed distance of the node to the planes of the faces of the piece is below
 *    the activation distance; that face is the contact face;
 *  - a vertex of the piece is a contact (RigidPointFace3DR, setRigidVertexContacts) with a
 *    boundary face of the body chosen as for a node against a face of another body: its
 *    projection inside the face (edge tolerance), the normal of the face opposed to the
 *    normal of the piece at the vertex (mean of the normals of its faces), among the faces
 *    with g >= max g - activation distance the one with the most opposed normal, a vertex
 *    in contact keeping its face while it is considered, g below the activation
 *    distance.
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

  /** a rigid body made of convex pieces, dynamic (a NewtonEulerDS) or fixed */
  struct RigidBody {
    /** nullptr for a fixed body */
    std::shared_ptr<siconos::modeling::NewtonEulerDS> ds{nullptr};
    /** convex pieces, in the frame of the body */
    std::vector<siconos::collision::convex::Polyhedron> pieces = {};
    /** pose of a fixed body: position, rotation */
    Vector3 position = Vector3::Zero();
    Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();
    /** collision group (laws: insertNonSmoothLaw) */
    unsigned long int group{0};
    /** false: no contact with the nodes of the finite element bodies (e.g. a ground box
     *  that is also a plane of addPlane) */
    bool fe_contacts{true};
  };
  /** a contact between a node of a finite element body and a face of a rigid piece
   *  (NodePlane3DR, the plane of the face in the frame of the body) */
  struct NodeRigidContact {
    std::shared_ptr<siconos::modeling::Interaction> interaction{nullptr};
    NodePtr node{nullptr};
    std::size_t solid{0}, body{0}, piece{0}, face{0};
  };
  /** a contact between a vertex of a rigid piece and a boundary face of a finite element
   *  body (RigidPointFace3DR) */
  struct RigidVertexContact {
    std::shared_ptr<siconos::modeling::Interaction> interaction{nullptr};
    std::size_t body{0}, piece{0}, vertex{0};
    /** the finite element body and its face */
    std::size_t fe_body{0}, face{0};
  };
  /** a contact point between two rigid bodies */
  struct RigidContact {
    std::shared_ptr<siconos::modeling::Interaction> interaction{nullptr};
    /** the bodies (A: body 1 of the relation, dynamic) and their pieces */
    std::size_t bodyA{0}, pieceA{0}, bodyB{0}, pieceB{0};
    /** the last contact point found (world frame) */
    siconos::collision::convex::Contact contact = {};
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
  /** rigid bodies and their contacts, by (body A, piece A, body B, piece B, feature) */
  std::vector<RigidBody> rigids_ = {};
  std::map<std::array<std::size_t, 8>, RigidContact> rigid_contacts_ = {};
  siconos::collision::convex::ContactOptions rigid_options_ = {};
  /** collision group of each solid (laws with the rigid bodies) */
  std::vector<unsigned long int> solid_groups_ = {};
  /** contacts between nodes and rigid faces, by (node key, body, piece, face) */
  std::map<std::array<std::size_t, 4>, NodeRigidContact> node_rigid_contacts_ = {};
  /** contacts between rigid vertices and finite element faces, by (body, piece, vertex,
   *  finite element body) */
  std::map<std::array<std::size_t, 4>, RigidVertexContact> rigid_vertex_contacts_ = {};
  bool rigid_vertex_contacts_on_{true};

  /** the rigid bodies at the current positions (defined in the .cpp) */
  struct RigidPoses;
  /** contacts between the rigid bodies */
  void updateRigidContacts(std::shared_ptr<siconos::simulation::Simulation> simulation,
                           const RigidPoses& poses);
  /** contacts between the boundary nodes of the finite element bodies and the faces of
   *  the rigid pieces, and between the vertices of the rigid pieces and the boundary faces
   *  of the finite element bodies */
  void updateNodeRigidContacts(std::shared_ptr<siconos::simulation::Simulation> simulation,
                               const RigidPoses& poses,
                               const std::vector<siconos::algebra::ConstMapVectorType>& u);

  /** contacts between the vertices of the rigid piece k (index in poses) and the faces of
   *  the finite element body i */
  void updateVertexContacts(std::shared_ptr<siconos::simulation::Simulation> simulation,
                            const RigidPoses& poses,
                            const std::vector<siconos::algebra::ConstMapVectorType>& u,
                            std::size_t k, std::size_t i,
                            std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw,
                            std::set<std::array<std::size_t, 4>>& seen);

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

  /** @brief constructor without a solid (rigid bodies, solids added by addSolid)
   *  @param nslaw nonsmooth law of the contacts between the bodies of the solids
   *  @param activation_distance a contact is created when the gap is below this distance
   *  @param edge_tolerance extension of the faces beyond their edges (node to face)
   *  @param two_pass true: each pair of bodies of the solids in both directions
   */
  FEContactDetection3D(std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw,
                       double activation_distance, double edge_tolerance = 0.,
                       bool two_pass = false);

  virtual ~FEContactDetection3D() noexcept = default;

  /** @brief add a rigid body made of convex pieces
   *  @param ds the body (q = (x, quaternion)): its pieces move with it
   *  @param pieces the points of each convex piece in the frame of the body (their convex
   *  hulls are the pieces)
   *  @param group collision group
   *  @return index of the rigid body
   */
  std::size_t addRigidBody(std::shared_ptr<siconos::modeling::NewtonEulerDS> ds,
                           const std::vector<std::vector<Vector3>>& pieces,
                           unsigned long int group = 0);

  /** @brief add a fixed body made of convex pieces
   *  @param pieces the points of each convex piece in the frame of the body
   *  @param position, orientation pose of the body (quaternion (w, x, y, z))
   *  @param group collision group
   *  @return index of the rigid body
   */
  std::size_t addStaticBody(
      const std::vector<std::vector<Vector3>>& pieces, const Vector3& position,
      const Eigen::Quaterniond& orientation = Eigen::Quaterniond::Identity(),
      unsigned long int group = 0, bool fe_contacts = true);

  /** @brief collision group of a solid (default 0): the law of the contacts between its
   *  nodes and the rigid bodies is that of the groups (insertNonSmoothLaw), none: no
   *  contact */
  void setSolidGroup(std::size_t solid, unsigned long int group);

  /** current contacts between the nodes of the solids and the faces of rigid bodies */
  inline const std::map<std::array<std::size_t, 4>, NodeRigidContact>& nodeRigidContacts()
      const {
    return node_rigid_contacts_;
  }

  /** current contacts between the vertices of rigid pieces and the faces of the finite
   *  element bodies */
  inline const std::map<std::array<std::size_t, 4>, RigidVertexContact>& rigidVertexContacts()
      const {
    return rigid_vertex_contacts_;
  }

  /** contacts between the vertices of the rigid pieces and the faces of the finite element
   *  bodies (default true; false: only the nodes of the finite element bodies on the rigid
   *  faces) */
  inline void setRigidVertexContacts(bool on) { rigid_vertex_contacts_on_ = on; }

  /** the rigid bodies */
  inline const std::vector<RigidBody>& rigidBodies() const { return rigids_; }

  /** current contacts between rigid bodies */
  inline const std::map<std::array<std::size_t, 8>, RigidContact>& rigidContacts() const {
    return rigid_contacts_;
  }

  /** the options of the contact points between rigid pieces (the activation distance is
   *  that of the constructor) */
  inline siconos::collision::convex::ContactOptions& rigidContactOptions() {
    return rigid_options_;
  }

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

  /** nonsmooth law of the contacts between the bodies of solids i and j. The law of two
   *  collision groups (rigid bodies) is InteractionManager::nonSmoothLaw(group1, group2) */
  std::shared_ptr<siconos::modeling::NonSmoothLaw> solidNonSmoothLaw(std::size_t i,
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
