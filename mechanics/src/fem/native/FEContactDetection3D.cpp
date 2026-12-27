// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "FEContactDetection3D.hpp"

#include <algorithm>
#include <functional>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <tuple>

#include "FENode.hpp"
#include "FiniteElement.hpp"
// cxd (externals/cxd): broad phase, first narrow phase of the rigid pieces; the adapter
// (std::array, std::vector) must come before the algorithms
// clang-format off
#include "cxd_std.hpp"
#include "cxd.hpp"
#include "cxd_broad_sweep.hpp"
// clang-format on
#include "ContactR.hpp"
#include "FiniteElementLinearTIDS.hpp"
#include "FiniteElementModel.hpp"
#include "Interaction.hpp"
#include "LagrangianDS.hpp"
#include "NewtonEulerDS.hpp"
#include "NodeFace3DR.hpp"
#include "NonSmoothLaw.hpp"
#include "SiconosException.hpp"
#include "Simulation.hpp"

siconos::mechanics::fem::FEContactDetection3D::FEContactDetection3D(
    std::shared_ptr<FiniteElementLinearTIDS> fesolid,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw, double activation_distance,
    double edge_tolerance, bool two_pass)
    : nslaw_(nslaw),
      activation_distance_(activation_distance),
      edge_tolerance_(edge_tolerance),
      two_pass_(two_pass) {
  if (!fesolid) THROW_EXCEPTION("FEContactDetection3D: null solid");
  if (!nslaw_) THROW_EXCEPTION("FEContactDetection3D: null nonsmooth law");
  rigid_options_.activation_distance = activation_distance_;
  solids_.push_back(fesolid);
  buildBodies();
}

siconos::mechanics::fem::FEContactDetection3D::FEContactDetection3D(
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw, double activation_distance,
    double edge_tolerance, bool two_pass)
    : nslaw_(nslaw),
      activation_distance_(activation_distance),
      edge_tolerance_(edge_tolerance),
      two_pass_(two_pass) {
  if (!nslaw_) THROW_EXCEPTION("FEContactDetection3D: null nonsmooth law");
  rigid_options_.activation_distance = activation_distance_;
}

namespace {
std::vector<siconos::collision::convex::Polyhedron> hulls(
    const std::vector<std::vector<siconos::algebra::SiconosVector3>>& pieces) {
  if (pieces.empty()) THROW_EXCEPTION("FEContactDetection3D: a rigid body without piece");
  std::vector<siconos::collision::convex::Polyhedron> result;
  for (const auto& points : pieces)
    result.push_back(siconos::collision::convex::convexHull(points));
  return result;
}
}  // namespace

std::size_t siconos::mechanics::fem::FEContactDetection3D::addRigidBody(
    std::shared_ptr<siconos::modeling::NewtonEulerDS> ds,
    const std::vector<std::vector<Vector3>>& pieces, unsigned long int group) {
  if (!ds) THROW_EXCEPTION("FEContactDetection3D::addRigidBody: null body");
  RigidBody b;
  b.ds = ds;
  b.pieces = hulls(pieces);
  b.group = group;
  rigids_.push_back(std::move(b));
  return rigids_.size() - 1;
}

std::size_t siconos::mechanics::fem::FEContactDetection3D::addStaticBody(
    const std::vector<std::vector<Vector3>>& pieces, const Vector3& position,
    const Eigen::Quaterniond& orientation, unsigned long int group, bool fe_contacts) {
  RigidBody b;
  b.pieces = hulls(pieces);
  b.position = position;
  b.rotation = orientation.normalized().toRotationMatrix();
  b.group = group;
  b.fe_contacts = fe_contacts;
  rigids_.push_back(std::move(b));
  return rigids_.size() - 1;
}

void siconos::mechanics::fem::FEContactDetection3D::setSolidGroup(std::size_t solid,
                                                                  unsigned long int group) {
  if (solid >= solids_.size())
    THROW_EXCEPTION("FEContactDetection3D::setSolidGroup: no such solid");
  if (solid_groups_.size() < solids_.size()) solid_groups_.resize(solids_.size(), 0);
  solid_groups_[solid] = group;
}

struct siconos::mechanics::fem::FEContactDetection3D::RigidPoses {
  using Point = std::array<double, 3>;
  /** pose of each rigid body */
  std::vector<Vector3> x = {};
  std::vector<Eigen::Matrix3d> R = {};
  /** the pieces in the world frame, (body, piece) of each, their vertices (cxd) */
  std::vector<siconos::collision::convex::Polyhedron> world = {};
  std::vector<std::pair<std::size_t, std::size_t>> owner = {};
  std::vector<std::vector<Point>> shapes = {};
  /** outward normal of each piece at each vertex: the mean of the normals of its faces */
  std::vector<std::vector<Vector3>> vertex_normals = {};

  explicit RigidPoses(const std::vector<RigidBody>& rigids)
      : x(rigids.size()), R(rigids.size()) {
    for (std::size_t b = 0; b < rigids.size(); b++) {
      const auto& body = rigids[b];
      if (body.ds) {
        const auto& q = *body.ds->q();
        x[b] = Vector3(q(0), q(1), q(2));
        R[b] = Eigen::Quaterniond(q(3), q(4), q(5), q(6)).normalized().toRotationMatrix();
      } else {
        x[b] = body.position;
        R[b] = body.rotation;
      }
      for (std::size_t k = 0; k < body.pieces.size(); k++) {
        world.push_back(siconos::collision::convex::transformed(body.pieces[k], x[b], R[b]));
        owner.emplace_back(b, k);
        std::vector<Point> points;
        for (const auto& v : world.back().vertices) points.push_back({v.x(), v.y(), v.z()});
        shapes.push_back(std::move(points));
        const auto& W = world.back();
        std::vector<Vector3> normals(W.vertices.size(), Vector3::Zero());
        for (const auto& f : W.faces)
          for (auto v : f.vertices) normals[v] += f.normal;
        for (auto& n : normals) n.normalize();
        vertex_normals.push_back(std::move(normals));
      }
    }
  }
};

void siconos::mechanics::fem::FEContactDetection3D::updateRigidContacts(
    std::shared_ptr<siconos::simulation::Simulation> simulation, const RigidPoses& poses) {
  namespace cv = siconos::collision::convex;
  using Point = RigidPoses::Point;
  const auto& x = poses.x;
  const auto& R = poses.R;
  const auto& world = poses.world;
  const auto& owner = poses.owner;
  const auto& shapes = poses.shapes;

  std::set<std::array<std::size_t, 8>> seen;
  if (shapes.size() > 1) {
    // broad phase: the boxes enlarged by half the activation distance overlap
    auto pairs = cxd::broad_phase_sweep<3>(shapes, 0.5 * activation_distance_);
    std::sort(pairs.begin(), pairs.end());
    const double d = activation_distance_;
    for (auto [i, j] : pairs) {
      auto [bi, ki] = owner[i];
      auto [bj, kj] = owner[j];
      if (bi == bj) continue;
      if (!rigids_[bi].ds && !rigids_[bj].ds) continue;
      auto nslaw = nonSmoothLaw(rigids_[bi].group, rigids_[bj].group);
      if (!nslaw) continue;
      // A: the dynamic body (body 1 of the relation), the lower index if both are
      if (!rigids_[bi].ds) {
        std::swap(i, j);
        std::swap(bi, bj);
        std::swap(ki, kj);
      }
      // first narrow phase (cxd GJK): A against B enlarged by the cube [-d, d]^3
      std::vector<Point> enlarged;
      enlarged.reserve(8 * shapes[j].size());
      for (const auto& p : shapes[j])
        for (double sx : {-d, d})
          for (double sy : {-d, d})
            for (double sz : {-d, d}) enlarged.push_back({p[0] + sx, p[1] + sy, p[2] + sz});
      Vector3 c = world[j].center - world[i].center;
      Point init = c.norm() > 0. ? Point{c.x(), c.y(), c.z()} : Point{0., 0., 1.};
      if (!std::get<0>(cxd::gjk_inter<3>(shapes[i], enlarged, init))) continue;

      // contact points: separating axis, clipping
      for (const auto& contact : cv::contacts(world[i], world[j], rigid_options_)) {
        std::array<std::size_t, 8> key = {bi,
                                          ki,
                                          bj,
                                          kj,
                                          contact.feature[0],
                                          contact.feature[1],
                                          contact.feature[2],
                                          contact.feature[3]};
        seen.insert(key);
        auto it = rigid_contacts_.find(key);
        std::shared_ptr<siconos::collision::ContactR> relation;
        if (it == rigid_contacts_.end())
          relation = std::make_shared<siconos::collision::ContactR>();
        else
          relation = std::static_pointer_cast<siconos::collision::ContactR>(
              it->second.interaction->relation());
        // points in the frames of the bodies, normal in the frame of B (world if fixed)
        Vector3 pa = R[bi].transpose() * (contact.pointA - x[bi]);
        Vector3 pb = contact.pointB, n = contact.normal;
        if (rigids_[bj].ds) {
          pb = R[bj].transpose() * (contact.pointB - x[bj]);
          n = R[bj].transpose() * contact.normal;
        }
        relation->updateContactPoints(pa, pb, n);
        relation->setAbsoluteContactPoints(contact.pointA, contact.pointB, contact.normal);
        if (it == rigid_contacts_.end()) {
          auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
          if (rigids_[bj].ds)
            simulation->link(inter, rigids_[bi].ds, rigids_[bj].ds);
          else
            simulation->link(inter, rigids_[bi].ds);
          rigid_contacts_[key] = {inter, bi, ki, bj, kj, contact};
        } else {
          it->second.contact = contact;
        }
      }
    }
  }
  for (auto it = rigid_contacts_.begin(); it != rigid_contacts_.end();) {
    if (seen.count(it->first)) {
      ++it;
    } else {
      simulation->unlink(it->second.interaction);
      it = rigid_contacts_.erase(it);
    }
  }
}

std::size_t siconos::mechanics::fem::FEContactDetection3D::addSolid(
    std::shared_ptr<FiniteElementLinearTIDS> fesolid) {
  if (!fesolid) THROW_EXCEPTION("FEContactDetection3D::addSolid: null solid");
  if (!fe_contacts_.empty())
    THROW_EXCEPTION("FEContactDetection3D::addSolid: contacts already detected");
  for (const auto& p : planes_)
    if (!p.contacts.empty())
      THROW_EXCEPTION("FEContactDetection3D::addSolid: contacts already detected");
  for (const auto& s : solids_)
    if (s == fesolid) THROW_EXCEPTION("FEContactDetection3D::addSolid: solid already added");
  solids_.push_back(fesolid);
  buildBodies();
  return solids_.size() - 1;
}

void siconos::mechanics::fem::FEContactDetection3D::setNonSmoothLaw(
    std::size_t i, std::size_t j, std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw) {
  if (!nslaw) THROW_EXCEPTION("FEContactDetection3D::setNonSmoothLaw: null nonsmooth law");
  if (i >= solids_.size() || j >= solids_.size())
    THROW_EXCEPTION("FEContactDetection3D::setNonSmoothLaw: no such solid");
  pair_nslaws_[{std::min(i, j), std::max(i, j)}] = nslaw;
}

std::shared_ptr<siconos::modeling::NonSmoothLaw>
siconos::mechanics::fem::FEContactDetection3D::solidNonSmoothLaw(std::size_t i,
                                                                 std::size_t j) const {
  auto it = pair_nslaws_.find({std::min(i, j), std::max(i, j)});
  return it == pair_nslaws_.end() ? nslaw_ : it->second;
}

void siconos::mechanics::fem::FEContactDetection3D::buildBodies() {
  // the nodes of all the solids
  std::vector<NodePtr> nodes;
  std::vector<std::size_t> solid_of_node;
  dof_offset_.assign(solids_.size(), 0);
  solid_of_.clear();
  body_of_.clear();
  bodies_.clear();
  std::size_t offset = 0;
  for (std::size_t s = 0; s < solids_.size(); s++) {
    dof_offset_[s] = offset;
    offset += solids_[s]->dimension();
    for (const auto& nd : solids_[s]->FEModel()->nodes()) {
      if (!solid_of_.emplace(nd.get(), s).second)
        THROW_EXCEPTION("FEContactDetection3D: a node shared by two solids");
      nodes.push_back(nd);
      solid_of_node.push_back(s);
    }
  }
  std::map<const FENode*, std::size_t> index;
  for (std::size_t k = 0; k < nodes.size(); k++) index[nodes[k].get()] = k;
  auto X = [&nodes](std::size_t k) {
    return Vector3(nodes[k]->x(), nodes[k]->y(), nodes[k]->z());
  };

  // connected components of the tetrahedra (union-find on the nodes)
  std::vector<std::size_t> parent(nodes.size());
  std::iota(parent.begin(), parent.end(), 0);
  std::function<std::size_t(std::size_t)> root = [&](std::size_t k) {
    while (parent[k] != k) k = parent[k] = parent[parent[k]];
    return k;
  };
  // outward faces of the tetrahedra, counted without orientation
  std::map<std::array<std::size_t, 3>, int> count;
  std::vector<std::array<std::size_t, 3>> oriented;
  for (std::size_t s = 0; s < solids_.size(); s++) {
    std::size_t before = oriented.size();
    for (const auto& e : solids_[s]->FEModel()->elements()) {
      if (e->type() != FiniteElementType::TH4) continue;
      std::array<std::size_t, 4> v;
      std::size_t m = 0;
      for (const auto& nd : e->nodes()) v[m++] = index.at(nd.get());
      for (std::size_t k = 1; k < 4; k++) parent[root(v[k])] = root(v[0]);
      for (std::size_t opp = 0; opp < 4; opp++) {
        std::array<std::size_t, 3> f;
        std::size_t l = 0;
        for (std::size_t k = 0; k < 4; k++)
          if (k != opp) f[l++] = v[k];
        Vector3 normal = (X(f[1]) - X(f[0])).cross(X(f[2]) - X(f[0]));
        if (normal.dot(X(v[opp]) - X(f[0])) > 0.) std::swap(f[1], f[2]);
        oriented.push_back(f);
        auto key = f;
        std::sort(key.begin(), key.end());
        count[key]++;
      }
    }
    if (oriented.size() == before)
      THROW_EXCEPTION("FEContactDetection3D: no linear tetrahedron (TH4) in the mesh");
  }

  // bodies: components, sorted by the z, then y, then x, of their centroid (reference)
  std::map<std::size_t, std::vector<std::size_t>> components;
  for (const auto& f : oriented) components[root(f[0])];
  for (std::size_t k = 0; k < nodes.size(); k++)
    if (components.count(root(k))) components[root(k)].push_back(k);
  std::vector<std::pair<std::array<double, 3>, std::size_t>> order;
  for (const auto& [r, members] : components) {
    Vector3 c = Vector3::Zero();
    for (auto k : members) c += X(k);
    c /= static_cast<double>(members.size());
    order.push_back({{c.z(), c.y(), c.x()}, r});
  }
  std::sort(order.begin(), order.end());
  std::map<std::size_t, std::size_t> body_of_root;
  for (std::size_t i = 0; i < order.size(); i++) body_of_root[order[i].second] = i;
  bodies_.resize(order.size());
  for (const auto& [r, members] : components) {
    bodies_[body_of_root.at(r)].solid = solid_of_node[r];
    for (auto k : members) body_of_[nodes[k].get()] = body_of_root.at(r);
  }

  // boundary faces and nodes
  for (const auto& f : oriented) {
    auto key = f;
    std::sort(key.begin(), key.end());
    if (count.at(key) != 1) continue;
    bodies_[body_of_root.at(root(f[0]))].faces.push_back(
        {nodes[f[0]], nodes[f[1]], nodes[f[2]]});
  }
  for (auto& body : bodies_) {
    std::map<const FENode*, std::size_t> local;
    for (std::size_t f = 0; f < body.faces.size(); f++)
      for (const auto& nd : body.faces[f]) {
        auto [it, inserted] = local.try_emplace(nd.get(), body.nodes.size());
        if (inserted) {
          body.nodes.push_back(nd);
          body.node_faces.emplace_back();
        }
        body.node_faces[it->second].push_back(f);
      }
    // closed boundary: each edge in two faces, in opposite directions
    std::map<std::pair<const FENode*, const FENode*>, int> edges;
    for (const auto& face : body.faces)
      for (std::size_t k = 0; k < 3; k++) edges[{face[k].get(), face[(k + 1) % 3].get()}]++;
    for (const auto& [e, c] : edges)
      if (c != 1 || !edges.count({e.second, e.first}))
        THROW_EXCEPTION("FEContactDetection3D: the boundary of a body is not closed");
  }
  std::cout << "FEContactDetection3D: " << bodies_.size() << " bodies";
  if (solids_.size() > 1) std::cout << " in " << solids_.size() << " solids";
  std::cout << std::endl;
}

std::size_t siconos::mechanics::fem::FEContactDetection3D::addPlane(
    const std::vector<NodePtr>& candidates, const Vector3& origin, const Vector3& normal,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw, double activation_distance,
    std::shared_ptr<siconos::modeling::LagrangianDS> body) {
  if (!nslaw) THROW_EXCEPTION("FEContactDetection3D::addPlane: null nonsmooth law");
  if (!(normal.norm() > 0.)) THROW_EXCEPTION("FEContactDetection3D::addPlane: null normal");
  Plane p;
  p.candidates = candidates;
  p.origin = origin;
  p.normal = normal.normalized();
  p.body = body;
  p.nslaw = nslaw;
  p.activation_distance = activation_distance;
  planes_.push_back(std::move(p));
  return planes_.size() - 1;
}

std::size_t siconos::mechanics::fem::FEContactDetection3D::bodyOf(const NodePtr& node) const {
  auto it = body_of_.find(node.get());
  return it == body_of_.end() ? std::numeric_limits<std::size_t>::max() : it->second;
}

std::size_t siconos::mechanics::fem::FEContactDetection3D::solidOf(const NodePtr& node) const {
  auto it = solid_of_.find(node.get());
  return it == solid_of_.end() ? std::numeric_limits<std::size_t>::max() : it->second;
}

std::size_t siconos::mechanics::fem::FEContactDetection3D::nodeKey(const NodePtr& node) const {
  auto it = solid_of_.find(node.get());
  if (it == solid_of_.end())
    THROW_EXCEPTION("FEContactDetection3D: a node of none of the solids");
  return dof_offset_[it->second] + static_cast<std::size_t>(node->global_dof_index()[0]);
}

void siconos::mechanics::fem::FEContactDetection3D::updateVertexContacts(
    std::shared_ptr<siconos::simulation::Simulation> simulation, const RigidPoses& poses,
    const std::vector<siconos::algebra::ConstMapVectorType>& u, std::size_t k, std::size_t i,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw,
    std::set<std::array<std::size_t, 4>>& seen) {
  const auto [rb, piece] = poses.owner[k];
  const auto& rigid = rigids_[rb];
  const auto& W = poses.world[k];
  const auto& body = bodies_[i];
  const auto s = body.solid;
  const auto& us = u[s];
  auto position = [&us](const FENode& nd) {
    auto dofs = nd.global_dof_index();
    return Vector3(nd.x() + us(dofs[0]), nd.y() + us(dofs[1]), nd.z() + us(dofs[2]));
  };
  // box of the piece, enlarged
  const double margin = activation_distance_ + edge_tolerance_;
  Vector3 lo = Vector3::Constant(std::numeric_limits<double>::infinity()), hi = -lo;
  for (const auto& v : W.vertices) {
    lo = lo.cwiseMin(v);
    hi = hi.cwiseMax(v);
  }
  lo.array() -= margin;
  hi.array() += margin;
  // faces of the body near the piece, their frames
  struct FaceFrame {
    std::size_t index;
    std::array<Vector3, 3> vertex;
    Vector3 n, area_normal;
    std::array<double, 3> height;
  };
  std::vector<FaceFrame> near;
  for (std::size_t f = 0; f < body.faces.size(); f++) {
    FaceFrame fr;
    fr.index = f;
    for (std::size_t m = 0; m < 3; m++) fr.vertex[m] = position(*body.faces[f][m]);
    Vector3 flo = fr.vertex[0].cwiseMin(fr.vertex[1]).cwiseMin(fr.vertex[2]);
    Vector3 fhi = fr.vertex[0].cwiseMax(fr.vertex[1]).cwiseMax(fr.vertex[2]);
    if ((flo.array() > hi.array()).any() || (fhi.array() < lo.array()).any()) continue;
    fr.area_normal = (fr.vertex[1] - fr.vertex[0]).cross(fr.vertex[2] - fr.vertex[0]);
    double area2 = fr.area_normal.norm();
    if (!(area2 > 0.)) continue;
    fr.n = fr.area_normal / area2;
    for (std::size_t m = 0; m < 3; m++)
      fr.height[m] = area2 / (fr.vertex[(m + 2) % 3] - fr.vertex[(m + 1) % 3]).norm();
    near.push_back(fr);
  }
  if (near.empty()) return;

  for (std::size_t v = 0; v < W.vertices.size(); v++) {
    const Vector3& P = W.vertices[v];
    const Vector3& nP = poses.vertex_normals[k][v];
    std::array<std::size_t, 4> key = {rb, piece, v, i};
    auto it = rigid_vertex_contacts_.find(key);
    std::vector<std::tuple<std::size_t, double, double>> considered;  // face, g, n_f.n_P
    double g_max = -std::numeric_limits<double>::infinity(), g_best = 0.;
    bool kept = false;
    std::size_t best = 0;
    for (const auto& fr : near) {
      double c = fr.n.dot(nP);
      if (!(c < 0.)) continue;
      double g = fr.n.dot(P - fr.vertex[0]);
      if (!(g < margin)) continue;
      Vector3 Q = P - g * fr.n;
      bool inside = true;
      for (std::size_t m = 0; m < 3 && inside; m++) {
        const Vector3& a = fr.vertex[(m + 1) % 3];
        const Vector3& b = fr.vertex[(m + 2) % 3];
        double lambda =
            (b - a).cross(Q - a).dot(fr.area_normal) / fr.area_normal.squaredNorm();
        inside = lambda * fr.height[m] >= -edge_tolerance_;
      }
      if (!inside) continue;
      if (it != rigid_vertex_contacts_.end() && it->second.face == fr.index) {
        kept = true;
        best = fr.index;
        g_best = g;
        break;
      }
      considered.emplace_back(fr.index, g, c);
      g_max = std::max(g_max, g);
    }
    if (!kept && !considered.empty()) {
      double c_best = std::numeric_limits<double>::infinity();
      for (const auto& [f, g, c] : considered)
        if (g >= g_max - activation_distance_ && c < c_best) {
          c_best = c;
          best = f;
          g_best = g;
        }
    }
    if (!(kept || !considered.empty()) || !(g_best < activation_distance_)) continue;
    seen.insert(key);
    const auto& face = body.faces[best];
    if (it == rigid_vertex_contacts_.end()) {
      // the point in the frame of the body, in the world frame if fixed
      Vector3 a = rigid.ds ? rigid.pieces[piece].vertices[v] : P;
      auto relation = std::make_shared<RigidPointFace3DR>(a, face[0], face[1], face[2]);
      auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
      if (rigid.ds)
        simulation->link(inter, solids_[s], rigid.ds);
      else
        simulation->link(inter, solids_[s]);
      rigid_vertex_contacts_[key] = {inter, rb, piece, v, i, best};
    } else if (it->second.face != best) {
      std::static_pointer_cast<RigidPointFace3DR>(it->second.interaction->relation())
          ->setFace(face[0], face[1], face[2]);
      it->second.face = best;
    }
  }
}

void siconos::mechanics::fem::FEContactDetection3D::updateNodeRigidContacts(
    std::shared_ptr<siconos::simulation::Simulation> simulation, const RigidPoses& poses,
    const std::vector<siconos::algebra::ConstMapVectorType>& u) {
  using Point = RigidPoses::Point;
  if (solid_groups_.size() < solids_.size()) solid_groups_.resize(solids_.size(), 0);
  auto position = [&u](const FENode& nd, std::size_t s) {
    auto dofs = nd.global_dof_index();
    const auto& us = u[s];
    return Vector3(nd.x() + us(dofs[0]), nd.y() + us(dofs[1]), nd.z() + us(dofs[2]));
  };
  // broad phase (cxd): the rigid pieces, then the boundary nodes of each body
  const std::size_t np = poses.shapes.size();
  std::vector<std::vector<Point>> shapes = poses.shapes;
  std::vector<std::vector<Vector3>> nodes_at(bodies_.size());
  for (std::size_t i = 0; i < bodies_.size(); i++) {
    std::vector<Point> points;
    for (const auto& nd : bodies_[i].nodes) {
      nodes_at[i].push_back(position(*nd, bodies_[i].solid));
      const auto& P = nodes_at[i].back();
      points.push_back({P.x(), P.y(), P.z()});
    }
    shapes.push_back(std::move(points));
  }
  auto pairs = cxd::broad_phase_sweep<3>(shapes, 0.5 * activation_distance_);
  std::sort(pairs.begin(), pairs.end());

  std::set<std::array<std::size_t, 4>> seen, seen_vertices;
  for (auto [a, b] : pairs) {
    if (a >= np || b < np) continue;  // a piece and a body
    const auto k = a, i = b - np;
    const auto [rb, piece] = poses.owner[k];
    const auto& rigid = rigids_[rb];
    if (!rigid.fe_contacts) continue;
    const auto s = bodies_[i].solid;
    auto nslaw = nonSmoothLaw(solid_groups_[s], rigid.group);
    if (!nslaw) continue;
    const auto& W = poses.world[k];
    for (std::size_t m = 0; m < bodies_[i].nodes.size(); m++) {
      const auto& P = nodes_at[i][m];
      // the face of largest signed distance: the contact plane
      double g = -std::numeric_limits<double>::infinity();
      std::size_t face = 0;
      for (std::size_t f = 0; f < W.faces.size(); f++) {
        double d = W.faces[f].normal.dot(P) - W.faces[f].offset;
        if (d > g) {
          g = d;
          face = f;
        }
      }
      if (!(g < activation_distance_)) continue;
      const auto& node = bodies_[i].nodes[m];
      std::array<std::size_t, 4> key = {nodeKey(node), rb, piece, face};
      seen.insert(key);
      if (node_rigid_contacts_.count(key)) continue;
      // the plane of the face: in the frame of the body, in the world frame if fixed
      const auto& F = rigid.ds ? rigid.pieces[piece] : W;
      auto relation = std::make_shared<NodePlane3DR>(
          node, F.vertices[F.faces[face].vertices[0]], F.faces[face].normal);
      auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw, relation);
      if (rigid.ds)
        simulation->link(inter, solids_[s], rigid.ds);
      else
        simulation->link(inter, solids_[s]);
      node_rigid_contacts_[key] = {inter, node, s, rb, piece, face};
    }
    if (rigid_vertex_contacts_on_)
      updateVertexContacts(simulation, poses, u, k, i, nslaw, seen_vertices);
  }
  for (auto it = rigid_vertex_contacts_.begin(); it != rigid_vertex_contacts_.end();) {
    if (seen_vertices.count(it->first)) {
      ++it;
    } else {
      simulation->unlink(it->second.interaction);
      it = rigid_vertex_contacts_.erase(it);
    }
  }
  for (auto it = node_rigid_contacts_.begin(); it != node_rigid_contacts_.end();) {
    if (seen.count(it->first)) {
      ++it;
    } else {
      simulation->unlink(it->second.interaction);
      it = node_rigid_contacts_.erase(it);
    }
  }
}

void siconos::mechanics::fem::FEContactDetection3D::updateInteractions(
    std::shared_ptr<siconos::simulation::Simulation> simulation) {
  std::vector<siconos::algebra::ConstMapVectorType> u;
  u.reserve(solids_.size());
  for (const auto& solid : solids_) u.push_back(solid->q_read());
  if (!rigids_.empty()) {
    RigidPoses poses(rigids_);
    updateRigidContacts(simulation, poses);
    if (!solids_.empty()) updateNodeRigidContacts(simulation, poses, u);
  }
  // current position of a node of solid s
  auto position = [&u](const FENode& nd, std::size_t s) {
    auto dofs = nd.global_dof_index();
    const auto& us = u[s];
    return Vector3(nd.x() + us(dofs[0]), nd.y() + us(dofs[1]), nd.z() + us(dofs[2]));
  };

  // planes, fixed or attached to a rigid body
  for (auto& p : planes_) {
    Vector3 origin = p.origin, normal = p.normal;
    if (p.body) {
      const auto& qb = *p.body->q();
      if (qb.size() != 6)
        THROW_EXCEPTION("FEContactDetection3D: the rigid body of a plane must have 6 dofs");
      Vector3 theta(qb(3), qb(4), qb(5));
      double angle = theta.norm();
      Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
      if (angle > 0.) R = Eigen::AngleAxisd(angle, theta / angle).toRotationMatrix();
      origin = Vector3(qb(0), qb(1), qb(2)) + R * p.origin;
      normal = R * p.normal;
    }
    for (const auto& node : p.candidates) {
      auto key = nodeKey(node);
      auto s = solid_of_.at(node.get());
      auto it = p.contacts.find(key);
      bool contact = normal.dot(position(*node, s) - origin) < p.activation_distance;
      if (contact && it == p.contacts.end()) {
        auto relation = std::make_shared<NodePlane3DR>(node, p.origin, p.normal);
        auto inter = std::make_shared<siconos::modeling::Interaction>(p.nslaw, relation);
        if (p.body)
          simulation->link(inter, solids_[s], p.body);
        else
          simulation->link(inter, solids_[s]);
        p.contacts[key] = inter;
      } else if (!contact && it != p.contacts.end()) {
        simulation->unlink(it->second);
        p.contacts.erase(it);
      }
    }
  }

  // current geometry of the bodies: boxes, frames of the faces
  struct FaceFrame {
    Vector3 A, n, lo, hi;
    std::array<Vector3, 3> vertex;
    std::array<double, 3> height;  // distance of each vertex to its opposite edge
    Vector3 area_normal;           // (B - A) x (C - A)
  };
  auto nb = bodies_.size();
  std::vector<std::pair<Vector3, Vector3>> box(nb);
  std::vector<std::vector<FaceFrame>> frames(nb);
  const double margin = activation_distance_ + edge_tolerance_;
  for (std::size_t i = 0; i < nb; i++) {
    Vector3 lo = Vector3::Constant(std::numeric_limits<double>::infinity()), hi = -lo;
    const auto s = bodies_[i].solid;
    for (const auto& nd : bodies_[i].nodes) {
      Vector3 P = position(*nd, s);
      lo = lo.cwiseMin(P);
      hi = hi.cwiseMax(P);
    }
    box[i] = {lo, hi};
    frames[i].reserve(bodies_[i].faces.size());
    for (const auto& face : bodies_[i].faces) {
      FaceFrame fr;
      for (std::size_t k = 0; k < 3; k++) fr.vertex[k] = position(*face[k], s);
      fr.A = fr.vertex[0];
      fr.area_normal = (fr.vertex[1] - fr.A).cross(fr.vertex[2] - fr.A);
      double area2 = fr.area_normal.norm();
      fr.n = fr.area_normal / area2;
      for (std::size_t k = 0; k < 3; k++)
        fr.height[k] = area2 / (fr.vertex[(k + 2) % 3] - fr.vertex[(k + 1) % 3]).norm();
      fr.lo = fr.vertex[0].cwiseMin(fr.vertex[1]).cwiseMin(fr.vertex[2]) -
              Vector3::Constant(margin);
      fr.hi = fr.vertex[0].cwiseMax(fr.vertex[1]).cwiseMax(fr.vertex[2]) +
              Vector3::Constant(margin);
      frames[i].push_back(fr);
    }
  }
  auto overlap = [&](std::size_t i, std::size_t j, double m) {
    return (box[i].first.array() <= box[j].second.array() + m).all() &&
           (box[j].first.array() <= box[i].second.array() + m).all();
  };

  // pairs of bodies whose enlarged boxes overlap: sort and sweep along x
  std::vector<std::size_t> by_x(nb);
  std::iota(by_x.begin(), by_x.end(), 0);
  std::sort(by_x.begin(), by_x.end(), [&box](std::size_t a, std::size_t b) {
    return box[a].first.x() < box[b].first.x();
  });
  std::vector<std::pair<std::size_t, std::size_t>> pairs;  // (slave, master)
  for (std::size_t a = 0; a < nb; a++) {
    const auto i = by_x[a];
    for (std::size_t b = a + 1; b < nb; b++) {
      const auto j = by_x[b];
      if (box[j].first.x() > box[i].second.x() + activation_distance_) break;
      if (!overlap(i, j, activation_distance_)) continue;
      pairs.emplace_back(std::min(i, j), std::max(i, j));
      if (two_pass_) pairs.emplace_back(std::max(i, j), std::min(i, j));
    }
  }
  std::sort(pairs.begin(), pairs.end());

  std::set<std::pair<std::size_t, std::size_t>> seen;
  std::vector<std::size_t> near_faces;
  for (const auto& [i, j] : pairs) {
    {
      const auto& slave = bodies_[i];
      const auto& master = bodies_[j];
      // faces of j near i: enlarged box meeting the box of i
      near_faces.clear();
      for (std::size_t f = 0; f < frames[j].size(); f++)
        if ((frames[j][f].lo.array() <= box[i].second.array()).all() &&
            (frames[j][f].hi.array() >= box[i].first.array()).all())
          near_faces.push_back(f);
      if (near_faces.empty()) continue;
      for (std::size_t k = 0; k < slave.nodes.size(); k++) {
        const auto& node = slave.nodes[k];
        Vector3 P = position(*node, slave.solid);
        if (((P.array() < box[j].first.array() - activation_distance_) ||
             (P.array() > box[j].second.array() + activation_distance_))
                .any())
          continue;
        // outward normal of the slave body at the node (area weighted)
        Vector3 nP = Vector3::Zero();
        for (auto f : slave.node_faces[k]) nP += frames[i][f].area_normal;
        nP.normalize();

        auto key = std::make_pair(
            dof_offset_[slave.solid] + static_cast<std::size_t>(node->global_dof_index()[0]),
            j);
        auto it = fe_contacts_.find(key);
        std::vector<std::tuple<std::size_t, double, double>> considered;  // face, g, n_f.n_P
        double g_max = -std::numeric_limits<double>::infinity();
        bool kept = false;
        std::size_t best = 0;
        double g_best = 0.;
        for (auto f : near_faces) {
          const auto& fr = frames[j][f];
          if (((P.array() < fr.lo.array()) || (P.array() > fr.hi.array())).any()) continue;
          double c = fr.n.dot(nP);
          if (!(c < 0.)) continue;
          Vector3 d = P - fr.A;
          double g = fr.n.dot(d);
          // distances of the projection to the edges (positive inside): lambda_k h_k
          Vector3 Q = P - g * fr.n;
          bool inside = true;
          for (std::size_t m = 0; m < 3 && inside; m++) {
            const Vector3& a = fr.vertex[(m + 1) % 3];
            const Vector3& b = fr.vertex[(m + 2) % 3];
            double lambda =
                (b - a).cross(Q - a).dot(fr.area_normal) / fr.area_normal.squaredNorm();
            inside = lambda * fr.height[m] >= -edge_tolerance_;
          }
          if (!inside) continue;
          if (it != fe_contacts_.end() && it->second.face == f) {
            kept = true;
            best = f;
            g_best = g;
            break;
          }
          considered.emplace_back(f, g, c);
          g_max = std::max(g_max, g);
        }
        if (!kept && !considered.empty()) {
          double c_best = std::numeric_limits<double>::infinity();
          for (const auto& [f, g, c] : considered)
            if (g >= g_max - activation_distance_ && c < c_best) {
              c_best = c;
              best = f;
              g_best = g;
            }
        }
        bool contact = (kept || !considered.empty()) && g_best < activation_distance_;
        if (!contact) continue;
        seen.insert(key);
        const auto& face = master.faces[best];
        if (it == fe_contacts_.end()) {
          auto relation = std::make_shared<NodeFace3DR>(node, face[0], face[1], face[2]);
          auto inter = std::make_shared<siconos::modeling::Interaction>(
              solidNonSmoothLaw(slave.solid, master.solid), relation);
          if (slave.solid == master.solid)
            simulation->link(inter, solids_[slave.solid]);
          else  // the node in the first block of q, the face in the second
            simulation->link(inter, solids_[slave.solid], solids_[master.solid]);
          fe_contacts_[key] = {node, inter, i, j, best};
        } else if (it->second.face != best) {
          std::static_pointer_cast<NodeFace3DR>(it->second.interaction->relation())
              ->setFace(face[0], face[1], face[2]);
          it->second.face = best;
        }
      }
    }
  }
  // contacts not seen any more (no longer a contact, or bodies apart)
  for (auto it = fe_contacts_.begin(); it != fe_contacts_.end();) {
    if (seen.count(it->first)) {
      ++it;
    } else {
      simulation->unlink(it->second.interaction);
      it = fe_contacts_.erase(it);
    }
  }
}
