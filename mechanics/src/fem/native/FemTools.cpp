// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "FemTools.hpp"

#include <FiniteElementModel.hpp>
#include <Material.hpp>
#include <MeshUtils.hpp>
#include <NodeEdge2DR.hpp>
#include <NodeFem1d2DR.hpp>
#include <NodeFem2d2DR.hpp>
#include <NodeRigidEdge2DR.hpp>
#include <SiconosKernel.hpp>
#include <SiconosVector.hpp>
#include <Simulation.hpp>
#include <TimeStepping.hpp>
#include <Tools.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>

std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS>
siconos::mechanics::fem::build_dynamicalsystem_from_gmsh(
    std::string gmsh_filename, Tags& tags, const Material& material,
    const siconos::algebra::SiconosVector& nodal_forces,
    const std::vector<int>& bc_dof_index) {
  // Read mesh from input file
  auto mesh = siconos::mechanics::fem::createMeshFromGMSH2(gmsh_filename);

  std::filesystem::path fname(gmsh_filename);
  auto basename = fname.stem();
  siconos::mechanics::fem::writeMeshforPython(*mesh, basename);

  std::map<int, const siconos::mechanics::fem::Material> materials = {
      {tags[MeshTags::bulk_material], material}};

  auto start = std::chrono::system_clock::now();
  auto FEsolid =
      std::make_shared<siconos::mechanics::fem::FiniteElementLinearTIDS>(mesh, materials);
  auto end = std::chrono::system_clock::now();
  auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
  std::cout << "FiniteElementLinearTIDS - Assembly time: " << elapsed << " ms\n";

  //  Applied forces
  if (tags.find(MeshTags::applied_forces) != tags.end())
    FEsolid->applyNodalForces(tags[MeshTags::applied_forces], nodal_forces);

  // Boundary Conditions  */
  /* This part should be hidden in a new BC function for a node number
   * and a dof index. */
  if (tags.find(MeshTags::boundary_conditions) != tags.end()) {
    FEsolid->applyDirichletBoundaryConditions(tags[MeshTags::boundary_conditions],
                                              bc_dof_index);
    //    FEsolid->boundaryConditions()->display();
  }
  return FEsolid;  // RVO
}

siconos::mechanics::fem::ContactDetection::ContactDetection(
    double initial_gap, const siconos::algebra::SiconosVector& normal,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw,
    std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid,
    const siconos::mechanics::fem::ContactConditionFunction& func,
    const std::optional<int>& contact_condition_tag)
    : InteractionManager(),
      initial_gap_{initial_gap},
      normal_{normal},
      nslaw_{nslaw},
      fesolid_(fesolid),
      contact_condition_{func} {
  femodel_ = fesolid_->FEModel();

  auto nslaw_with_friction =
      std::dynamic_pointer_cast<siconos::modeling::NewtonImpactFrictionNSL>(nslaw);
  if (nslaw_with_friction) contact_frame_dimension_ = 2;

  // Set the list of nodes potentially concerned by a contact
  if (contact_condition_tag)
    contacting_node_zone_ = femodel_->contactingNodes(*contact_condition_tag);
  else  // all nodes
  {
    contacting_node_zone_.assign(femodel_->nodes().begin(), femodel_->nodes().end());
  }

  if (contact_frame_dimension_ == 2)  // create tangent vertor
  {
    tangent_.resize(2);
    tangent_(0) = -normal_(1);
    tangent_(1) = normal_(0);
  }
}

std::shared_ptr<siconos::mechanics::fem::ContactDetection::ContactingNode>
siconos::mechanics::fem::ContactDetection::find_contacting_node(size_t node_index) {
  auto it = std::find_if(contacting_nodes_.begin(), contacting_nodes_.end(),
                         [node_index](std::shared_ptr<ContactingNode> node) {
                           return node_index == node->node_index;
                         });
  if (it != contacting_nodes_.end())
    return *it;
  else
    return nullptr;
}

void siconos::mechanics::fem::ContactDetection::updateInteractions(
    std::shared_ptr<siconos::simulation::Simulation> simulation) {
  // std::cout<< "\nCall to updateInteractions in ContactDetection" <<
  // std::endl;

  auto displacement = fesolid_->q_read();
  auto solid = simulation->nonSmoothDynamicalSystem();

  // Update the list of contacting node by brute contact detection
  // contacting_nodes_.clear();
  for (auto node : contacting_node_zone_) {
    if (contact_condition_(*node)) {
      auto dof_index = node->global_dof_index()[0];
      if (!find_contacting_node(dof_index)) {
        auto cn = std::make_shared<ContactingNode>(node, node->global_dof_index()[0]);
        contacting_nodes_.insert(cn);
      }
    } else {  // No contact -> remove not if present in the vector of contacting nodes
      auto cn = find_contacting_node(node->global_dof_index()[0]);
      if (cn) {
        if (cn->inter_) simulation->unlink(cn->inter_);
        contacting_nodes_.erase(cn);
      }
    }
  }

  // update/create Interaction for contacting points
  for (auto cn : contacting_nodes_) {
    auto node = cn->node_;
    auto node_idx = node->global_dof_index()[0];
    // contact point: projection of the node on the plane n . x = -initial_gap
    siconos::algebra::SiconosVector2 position, normal;
    position << node->x() + displacement(node_idx),
        node->y() + displacement(node->global_dof_index()[1]);
    normal << normal_(0), normal_(1);
    siconos::algebra::SiconosVector2 pc2 =
        position - (normal.dot(position) + initial_gap_) * normal;
    if (cn->inter_)  // update interaction->relation
    {
      // std::cout << "update interaction" << std::endl;

      if (contact_frame_dimension_ == 2) {
        auto r = std::dynamic_pointer_cast<siconos::mechanics::fem::NodeFem2d2DR>(
            cn->inter_->relation());
        assert(r);
        r->updateContactPoint(pc2, normal_, tangent_);
      } else {
        auto r = std::dynamic_pointer_cast<siconos::mechanics::fem::NodeFem1d2DR>(
            cn->inter_->relation());
        assert(r);
        r->updateContactPoint(pc2, normal_);
      }

    } else  // create an interaction and link
    {
      // std::cout << "create interaction" << std::endl;
      std::shared_ptr<siconos::modeling::Relation> relation;
      if (contact_frame_dimension_ == 2) {
        relation = std::make_shared<siconos::mechanics::fem::NodeFem2d2DR>(cn->node_, pc2,
                                                                           normal_, tangent_);
      } else {
        relation =
            std::make_shared<siconos::mechanics::fem::NodeFem1d2DR>(cn->node_, pc2, normal_);
      }
      auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw_, relation);
      cn->inter_ = inter;
      // link the interaction and the dynamical system
      solid->link(inter, fesolid_);
    }
  }
}

siconos::mechanics::fem::RigidEdgeContactDetection::RigidEdgeContactDetection(
    std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid)
    : InteractionManager(), fesolid_(fesolid) {
  if (!fesolid_) THROW_EXCEPTION("RigidEdgeContactDetection: null solid");
}

std::size_t siconos::mechanics::fem::RigidEdgeContactDetection::addObstacle(
    const std::vector<std::shared_ptr<siconos::mechanics::fem::FENode>>& candidates,
    const std::vector<Vector2>& polygon, bool closed,
    std::shared_ptr<siconos::modeling::LagrangianDS> body,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw, double activation_distance,
    double edge_tolerance) {
  if (!nslaw) THROW_EXCEPTION("RigidEdgeContactDetection: null nonsmooth law");
  if (body && body->dimension() != 3)
    THROW_EXCEPTION(
        "RigidEdgeContactDetection: the rigid body must have 3 dofs (x, y, theta)");
  auto nv = polygon.size();
  if (nv < 2 || (closed && nv < 3))
    THROW_EXCEPTION("RigidEdgeContactDetection: not enough vertices");
  Obstacle o;
  o.candidates = candidates;
  o.body = body;
  o.nslaw = nslaw;
  o.activation_distance = activation_distance;
  o.edge_tolerance = edge_tolerance;
  for (std::size_t i = 0; i + 1 < nv; i++) o.edges.emplace_back(polygon[i], polygon[i + 1]);
  if (closed) o.edges.emplace_back(polygon[nv - 1], polygon[0]);
  obstacles_.push_back(std::move(o));
  return obstacles_.size() - 1;
}

std::pair<double, double> siconos::mechanics::fem::RigidEdgeContactDetection::edgeCoordinates(
    const Vector2& P, const Vector2& a, const Vector2& b,
    const siconos::algebra::SiconosVector& qb) {
  Vector2 t = (b - a).normalized();
  Vector2 n(t.y(), -t.x());
  Vector2 A = a;
  if (qb.size() == 3) {
    double c = std::cos(qb(2)), s = std::sin(qb(2));
    Eigen::Matrix2d R;
    R << c, -s, s, c;
    A = Vector2(qb(0), qb(1)) + R * a;
    t = R * t;
    n = R * n;
  }
  Vector2 d = P - A;
  return {n.dot(d), t.dot(d)};
}

void siconos::mechanics::fem::RigidEdgeContactDetection::updateInteractions(
    std::shared_ptr<siconos::simulation::Simulation> simulation) {
  auto u = fesolid_->q_read();
  for (auto& o : obstacles_) {
    siconos::algebra::SiconosVector qb =
        o.body ? siconos::algebra::SiconosVector(o.body->q_read())
               : siconos::algebra::SiconosVector(0);
    for (const auto& node : o.candidates) {
      auto dofs = node->global_dof_index();
      Vector2 P(node->x() + u(dofs[0]), node->y() + u(dofs[1]));
      // the edges on which the projection of the node falls (with the tolerance)
      auto key = static_cast<std::size_t>(dofs[0]);
      auto it = o.contacts.find(key);
      std::size_t best = 0;
      bool contact = false;
      double g_best = -std::numeric_limits<double>::infinity();
      for (std::size_t i = 0; i < o.edges.size(); i++) {
        auto [g, s] = edgeCoordinates(P, o.edges[i].first, o.edges[i].second, qb);
        double length = (o.edges[i].second - o.edges[i].first).norm();
        if (s < -o.edge_tolerance || s > length + o.edge_tolerance) continue;
        // a contact keeps its edge while its projection stays on it: at a vertex the two
        // edges have nearly the same gap, and a switch decided by round-off would rotate
        // the contact frame under the (warm-started) reaction
        if (it != o.contacts.end() && it->second.edge == i) {
          best = i;
          g_best = g;
          contact = g < o.activation_distance;
          break;
        }
        if (g > g_best) {  // otherwise: largest signed distance (convex polygon)
          g_best = g;
          best = i;
          contact = g < o.activation_distance;
        }
      }

      if (contact) {
        if (it == o.contacts.end()) {
          auto relation = std::make_shared<siconos::mechanics::fem::NodeRigidEdge2DR>(
              node, o.edges[best].first, o.edges[best].second);
          auto inter = std::make_shared<siconos::modeling::Interaction>(o.nslaw, relation);
          simulation->link(inter, fesolid_, o.body);
          o.contacts[key] = {node, inter, best};
        } else if (it->second.edge != best) {
          auto relation = std::static_pointer_cast<siconos::mechanics::fem::NodeRigidEdge2DR>(
              it->second.interaction->relation());
          relation->setEdge(o.edges[best].first, o.edges[best].second);
          it->second.edge = best;
        }
      } else if (it != o.contacts.end()) {
        simulation->unlink(it->second.interaction);
        o.contacts.erase(it);
      }
    }
  }
}

siconos::mechanics::fem::FEContactDetection::FEContactDetection(
    std::shared_ptr<siconos::mechanics::fem::FiniteElementLinearTIDS> fesolid,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> nslaw, double activation_distance,
    double edge_tolerance, bool two_pass)
    : RigidEdgeContactDetection(fesolid),
      nslaw_(nslaw),
      activation_distance_(activation_distance),
      edge_tolerance_(edge_tolerance),
      two_pass_(two_pass) {
  if (!nslaw_) THROW_EXCEPTION("FEContactDetection: null nonsmooth law");
  auto femodel = fesolid_->FEModel();
  auto nodes = femodel->nodes();
  std::map<const FENode*, std::size_t> index;
  for (std::size_t k = 0; k < nodes.size(); k++) index[nodes[k].get()] = k;

  // connected components of the linear 2D elements (union-find on the nodes)
  std::vector<std::size_t> parent(nodes.size());
  std::iota(parent.begin(), parent.end(), 0);
  std::function<std::size_t(std::size_t)> root = [&](std::size_t k) {
    while (parent[k] != k) k = parent[k] = parent[parent[k]];
    return k;
  };
  // oriented element edges, counted without orientation
  std::map<std::pair<std::size_t, std::size_t>, int> count;
  std::vector<std::pair<std::size_t, std::size_t>> oriented;
  for (const auto& e : femodel->elements()) {
    if (e->type() != FiniteElementType::T3 && e->type() != FiniteElementType::Q4) continue;
    std::vector<std::size_t> v;
    for (const auto& nd : e->nodes()) v.push_back(index.at(nd.get()));
    // signed area: counterclockwise order
    double area = 0.;
    for (std::size_t i = 0; i < v.size(); i++) {
      const auto& p = *nodes[v[i]];
      const auto& q = *nodes[v[(i + 1) % v.size()]];
      area += p.x() * q.y() - q.x() * p.y();
    }
    if (area < 0.) std::reverse(v.begin(), v.end());
    for (std::size_t i = 0; i < v.size(); i++) {
      std::size_t a = v[i], b = v[(i + 1) % v.size()];
      parent[root(a)] = root(b);
      oriented.emplace_back(a, b);
      count[{std::min(a, b), std::max(a, b)}]++;
    }
  }
  if (oriented.empty())
    THROW_EXCEPTION("FEContactDetection: no linear 2D element (T3, Q4) in the mesh");

  // bodies: components, sorted by the y, then x, of their centroid (reference)
  std::map<std::size_t, std::vector<std::size_t>> components;
  for (const auto& [a, b] : oriented) components[root(a)];
  for (std::size_t k = 0; k < nodes.size(); k++)
    if (components.count(root(k))) components[root(k)].push_back(k);
  std::vector<std::pair<std::pair<double, double>, std::size_t>> order;
  for (const auto& [r, members] : components) {
    double x = 0., y = 0.;
    for (auto k : members) {
      x += nodes[k]->x();
      y += nodes[k]->y();
    }
    const double count = static_cast<double>(members.size());
    order.push_back({{y / count, x / count}, r});
  }
  std::sort(order.begin(), order.end());
  std::map<std::size_t, std::size_t> body_of_root;
  for (std::size_t i = 0; i < order.size(); i++) body_of_root[order[i].second] = i;
  bodies_.resize(order.size());
  for (const auto& [r, members] : components)
    for (auto k : members) body_of_[nodes[k].get()] = body_of_root.at(r);

  // boundary edges and nodes
  for (const auto& [a, b] : oriented) {
    if (count.at({std::min(a, b), std::max(a, b)}) != 1) continue;
    auto& body = bodies_[body_of_root.at(root(a))];
    body.edges.emplace_back(nodes[a], nodes[b]);
  }
  for (std::size_t i = 0; i < bodies_.size(); i++) {
    auto& body = bodies_[i];
    std::map<const FENode*, std::pair<std::size_t, std::size_t>> in_out;
    const auto none = std::numeric_limits<std::size_t>::max();
    for (std::size_t e = 0; e < body.edges.size(); e++) {
      in_out.try_emplace(body.edges[e].first.get(), none, none).first->second.second = e;
      in_out.try_emplace(body.edges[e].second.get(), none, none).first->second.first = e;
    }
    for (const auto& [nd, io] : in_out) {
      if (io.first == none || io.second == none)
        THROW_EXCEPTION("FEContactDetection: the boundary of a body is not closed");
      body.nodes.push_back(nodes[index.at(nd)]);
      body.node_edges.push_back(io);
    }
  }
  std::cout << "FEContactDetection: " << bodies_.size() << " bodies" << std::endl;
}

std::size_t siconos::mechanics::fem::FEContactDetection::bodyOf(const NodePtr& node) const {
  auto it = body_of_.find(node.get());
  return it == body_of_.end() ? std::numeric_limits<std::size_t>::max() : it->second;
}

void siconos::mechanics::fem::FEContactDetection::updateInteractions(
    std::shared_ptr<siconos::simulation::Simulation> simulation) {
  RigidEdgeContactDetection::updateInteractions(simulation);

  auto u = fesolid_->q_read();
  auto position = [&u](const FENode& nd) {
    auto dofs = nd.global_dof_index();
    return Vector2(nd.x() + u(dofs[0]), nd.y() + u(dofs[1]));
  };
  auto frame = [&](const std::pair<NodePtr, NodePtr>& e) {
    Vector2 A = position(*e.first), ab = position(*e.second) - A;
    double length = ab.norm();
    Vector2 t = ab / length, n(t.y(), -t.x());
    return std::make_tuple(A, t, n, length);
  };
  auto nb = bodies_.size();

  // current bounding boxes
  std::vector<std::pair<Vector2, Vector2>> box(nb);
  for (std::size_t i = 0; i < nb; i++) {
    Vector2 lo = Vector2::Constant(std::numeric_limits<double>::infinity()), hi = -lo;
    for (const auto& nd : bodies_[i].nodes) {
      Vector2 P = position(*nd);
      lo = lo.cwiseMin(P);
      hi = hi.cwiseMax(P);
    }
    box[i] = {lo, hi};
  }
  auto overlap = [&](std::size_t i, std::size_t j, double margin) {
    return (box[i].first.array() <= box[j].second.array() + margin).all() &&
           (box[j].first.array() <= box[i].second.array() + margin).all();
  };

  std::set<std::pair<std::size_t, std::size_t>> seen;
  for (std::size_t i = 0; i < nb; i++) {
    const auto& slave = bodies_[i];
    for (std::size_t j = 0; j < nb; j++) {
      if (j == i || (!two_pass_ && j < i)) continue;
      if (!overlap(i, j, activation_distance_)) continue;
      const auto& master = bodies_[j];
      std::vector<std::tuple<Vector2, Vector2, Vector2, double>> frames;
      for (const auto& e : master.edges) frames.push_back(frame(e));
      for (std::size_t k = 0; k < slave.nodes.size(); k++) {
        const auto& node = slave.nodes[k];
        Vector2 P = position(*node);
        if (((P.array() < box[j].first.array() - activation_distance_) ||
             (P.array() > box[j].second.array() + activation_distance_))
                .any())
          continue;
        // outward normal of the slave body at the node
        auto [ein, eout] = slave.node_edges[k];
        Vector2 nP =
            std::get<2>(frame(slave.edges[ein])) + std::get<2>(frame(slave.edges[eout]));
        nP.normalize();

        auto key = std::make_pair(static_cast<std::size_t>(node->global_dof_index()[0]), j);
        auto it = fe_contacts_.find(key);
        // considered edges
        std::vector<std::tuple<std::size_t, double, double>> considered;  // edge, g, n_e . n_P
        double g_max = -std::numeric_limits<double>::infinity();
        bool kept = false;
        std::size_t best = 0;
        double g_best = 0.;
        for (std::size_t e = 0; e < frames.size(); e++) {
          const auto& [A, t, n, length] = frames[e];
          Vector2 d = P - A;
          double g = n.dot(d), s = t.dot(d), c = n.dot(nP);
          if (s < -edge_tolerance_ || s > length + edge_tolerance_ || !(c < 0.)) continue;
          if (it != fe_contacts_.end() && it->second.edge == e) {
            kept = true;
            best = e;
            g_best = g;
            break;
          }
          considered.emplace_back(e, g, c);
          g_max = std::max(g_max, g);
        }
        if (!kept && !considered.empty()) {
          double c_best = std::numeric_limits<double>::infinity();
          for (const auto& [e, g, c] : considered)
            if (g >= g_max - activation_distance_ && c < c_best) {
              c_best = c;
              best = e;
              g_best = g;
            }
        }
        bool contact = (kept || !considered.empty()) && g_best < activation_distance_;

        if (contact) {
          seen.insert(key);
          if (it == fe_contacts_.end()) {
            auto relation = std::make_shared<siconos::mechanics::fem::NodeEdge2DR>(
                node, master.edges[best].first, master.edges[best].second);
            auto inter = std::make_shared<siconos::modeling::Interaction>(nslaw_, relation);
            simulation->link(inter, fesolid_);
            fe_contacts_[key] = {node, inter, i, j, best};
          } else if (it->second.edge != best) {
            auto relation = std::static_pointer_cast<siconos::mechanics::fem::NodeEdge2DR>(
                it->second.interaction->relation());
            relation->setEdge(master.edges[best].first, master.edges[best].second);
            it->second.edge = best;
          }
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
