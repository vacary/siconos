// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "TerrainCollisionManager.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "BodyShapeRecord.hpp"
#include "Interaction.hpp"
#include "NewtonImpactFrictionNSL.hpp"
#include "NewtonImpactRollingFrictionNSL.hpp"
#include "NonSmoothDynamicalSystem.hpp"
#include "RigidBodyDS.hpp"
#include "RotationQuaternion.hpp"
#include "SiconosException.hpp"
#include "SiconosShape.hpp"
#include "Simulation.hpp"
#include "VertexPlaneR.hpp"

using siconos::algebra::SiconosMatrix33;
using siconos::algebra::SiconosVector;
using siconos::algebra::SiconosVector3;
using siconos::algebra::SiconosVector7;

namespace {

/** two triangles are in the same plane if the cosine of their angle is larger than this */
constexpr double same_plane = 1. - 1e-14;

/** change of frame of a pose (position, quaternion) */
struct Pose {
  SiconosMatrix33 R = SiconosMatrix33::Identity();
  SiconosVector3 x = SiconosVector3::Zero();
  Pose() = default;
  explicit Pose(const Eigen::Ref<const SiconosVector>& q) : x{q.head<3>()} {
    if (q.size() != 7) THROW_EXCEPTION("TerrainCollisionManager: position of size 7 needed.");
    siconos::geometry::computeRotationMatrix(SiconosVector7(q), R);
  }
  SiconosVector3 operator()(const SiconosVector3& p) const { return x + R * p; }
};

/** signed area of the horizontal projection of a triangle, times 2 */
double area(const SiconosVector3& a, const SiconosVector3& b, const SiconosVector3& c) {
  return (b(0) - a(0)) * (c(1) - a(1)) - (b(1) - a(1)) * (c(0) - a(0));
}

/** smallest barycentric coordinate of p in the horizontal projection of a triangle */
double inside(const siconos::collision::TerrainSurface::Triangle& t, const SiconosVector3& p) {
  return std::min({area(t.b, t.c, p), area(t.c, t.a, p), area(t.a, t.b, p)}) /
         area(t.a, t.b, t.c);
}

/** squared horizontal distance between p and the segment ab */
double segmentDistance2(const SiconosVector3& a, const SiconosVector3& b,
                        const SiconosVector3& p) {
  const Eigen::Vector2d u = (b - a).head<2>(), w = (p - a).head<2>();
  const double s = std::clamp(w.dot(u) / u.squaredNorm(), 0., 1.);
  return (w - s * u).squaredNorm();
}

}  // namespace

void siconos::collision::TerrainSurface::add(const SiconosVector3& a, const SiconosVector3& b,
                                             const SiconosVector3& c, std::size_t zone) {
  SiconosVector3 n = (b - a).cross(c - a);
  const double size = n.norm(), edge2 = std::max({(b - a).squaredNorm(), (c - a).squaredNorm(),
                                                  (c - b).squaredNorm()});
  if (!std::isfinite(size))
    THROW_EXCEPTION("TerrainSurface: the vertices are not finite numbers.");
  if (size <= 1e-12 * edge2) return;  // no area
  n /= size;
  steepest_ = std::min(steepest_, std::abs(n(2)));
  if (std::abs(n(2)) < 1e-6)
    THROW_EXCEPTION(
        "TerrainSurface: vertical triangle, the terrain must be a surface z(x, y).");
  if (n(2) > 0.)
    triangles_.push_back({a, b, c, n, zone});
  else
    triangles_.push_back({a, c, b, -n, zone});
}

void siconos::collision::TerrainSurface::build() {
  nx_ = ny_ = 0;
  first_.clear();
  cells_.clear();
  if (triangles_.empty()) return;
  double x1, y1, total = 0.;
  x0_ = y0_ = std::numeric_limits<double>::infinity();
  x1 = y1 = -x0_;
  for (const auto& t : triangles_) {
    for (const auto* p : {&t.a, &t.b, &t.c}) {
      x0_ = std::min(x0_, (*p)(0));
      x1 = std::max(x1, (*p)(0));
      y0_ = std::min(y0_, (*p)(1));
      y1 = std::max(y1, (*p)(1));
    }
    total += 0.5 * area(t.a, t.b, t.c);
  }
  // about one triangle for each cell, and never many more cells than triangles
  const double count = static_cast<double>(triangles_.size());
  cell_ =
      std::max(std::sqrt(total / count), std::sqrt((x1 - x0_) * (y1 - y0_) / (8. * count)));
  nx_ = static_cast<long>((x1 - x0_) / cell_) + 1;
  ny_ = static_cast<long>((y1 - y0_) / cell_) + 1;
  auto each_cell = [&](const Triangle& t, auto&& f) {
    const double left = std::min({t.a(0), t.b(0), t.c(0)}),
                 right = std::max({t.a(0), t.b(0), t.c(0)}),
                 low = std::min({t.a(1), t.b(1), t.c(1)}),
                 high = std::max({t.a(1), t.b(1), t.c(1)});
    for (long j = static_cast<long>((low - y0_) / cell_);
         j <= static_cast<long>((high - y0_) / cell_); ++j)
      for (long i = static_cast<long>((left - x0_) / cell_);
           i <= static_cast<long>((right - x0_) / cell_); ++i)
        f(static_cast<std::size_t>(j * nx_ + i));
  };
  first_.assign(static_cast<std::size_t>(nx_ * ny_) + 1, 0);
  for (const auto& t : triangles_) each_cell(t, [&](std::size_t c) { ++first_[c + 1]; });
  for (std::size_t c = 1; c < first_.size(); ++c) first_[c] += first_[c - 1];
  cells_.resize(first_.back());
  auto next = first_;
  for (std::size_t k = 0; k < triangles_.size(); ++k)
    each_cell(triangles_[k], [&](std::size_t c) { cells_[next[c]++] = k; });
}

std::size_t siconos::collision::TerrainSurface::under(const SiconosVector3& p) const {
  const double x = (p(0) - x0_) / cell_, y = (p(1) - y0_) / cell_;
  // written so that a NaN is outside
  if (!(x >= 0. && y >= 0. && x < static_cast<double>(nx_) && y < static_cast<double>(ny_)))
    return none;
  const auto c = static_cast<std::size_t>(static_cast<long>(y) * nx_ + static_cast<long>(x));
  // a point on an edge is in one of the two triangles, in spite of the round-off errors
  std::size_t best = none;
  double most = -1e-9;
  for (std::size_t k = first_[c]; k < first_[c + 1]; ++k) {
    const double value = inside(triangles_[cells_[k]], p);
    if (value >= 0.) return cells_[k];
    if (value > most) {
      most = value;
      best = cells_[k];
    }
  }
  return best;
}

void siconos::collision::TerrainSurface::constraints(const SiconosVector3& p, double radius,
                                                     std::vector<std::size_t>& result) const {
  result.clear();
  const std::size_t below = under(p);
  if (below == none) return;
  result.push_back(below);
  const auto& t = triangles_[below];
  const double radius2 = radius * radius;
  // the whole disk is in the triangle
  if (std::min({segmentDistance2(t.a, t.b, p), segmentDistance2(t.b, t.c, p),
                segmentDistance2(t.c, t.a, p)}) > radius2)
    return;

  // height of a plane on the vertical of p, from p
  auto depth = [&](std::size_t k) { return distance(k, p) / triangles_[k].normal(2); };
  const double surface = depth(below);
  auto index = [](double x, long n) {
    return std::clamp(static_cast<long>(std::floor(x)), 0L, n - 1);
  };
  const long i0 = index((p(0) - radius - x0_) / cell_, nx_),
             i1 = index((p(0) + radius - x0_) / cell_, nx_),
             j0 = index((p(1) - radius - y0_) / cell_, ny_),
             j1 = index((p(1) + radius - y0_) / cell_, ny_);
  for (long j = j0; j <= j1; ++j)
    for (long i = i0; i <= i1; ++i) {
      const auto c = static_cast<std::size_t>(j * nx_ + i);
      for (std::size_t m = first_[c]; m < first_[c + 1]; ++m) {
        const std::size_t k = cells_[m];
        const auto& other = triangles_[k];
        // plane above the surface: other side of a ridge
        if (k == below || depth(k) < surface) continue;
        if (std::min({segmentDistance2(other.a, other.b, p),
                      segmentDistance2(other.b, other.c, p),
                      segmentDistance2(other.c, other.a, p)}) > radius2)
          continue;
        // one triangle for each plane, and a triangle may be in several cells
        if (std::none_of(result.begin(), result.end(), [&](std::size_t r) {
              return r == k || triangles_[r].normal.dot(other.normal) > same_plane;
            }))
          result.push_back(k);
      }
    }
}

std::shared_ptr<siconos::collision::StaticBody>
siconos::collision::TerrainCollisionManager::addStaticBody(
    std::shared_ptr<const SiconosContactorSet> cs,
    const std::optional<Eigen::Ref<const SiconosVector>>& position, int number) {
  if (!cs) THROW_EXCEPTION("TerrainCollisionManager::addStaticBody: no contactor.");
  for (const auto& contactor : *cs)
    if (!std::dynamic_pointer_cast<SiconosMesh>(contactor->shape()))
      THROW_EXCEPTION(
          "TerrainCollisionManager::addStaticBody: the static bodies must be meshes "
          "(SiconosMesh).");
  auto body = std::make_shared<StaticBody>();
  body->setContactors(cs);
  body->number = number;
  body->base = std::make_shared<SiconosVector>(
      position ? SiconosVector(*position) : SiconosVector(SiconosVector::Unit(7, 3)));
  statics_.push_back(body);
  outdated_ = true;
  return body;
}

void siconos::collision::TerrainCollisionManager::removeStaticBody(
    const std::shared_ptr<StaticBody>& body) {
  statics_.erase(std::remove(statics_.begin(), statics_.end(), body), statics_.end());
  outdated_ = true;
}

void siconos::collision::TerrainCollisionManager::removeBody(
    const std::shared_ptr<siconos::modeling::SecondOrderDS>& body) {
  // updateBodies() forgets the bodies which are not in the model any more
}

void siconos::collision::TerrainCollisionManager::setMargin(double margin) {
  if (!(margin >= 0.) || !std::isfinite(margin))
    THROW_EXCEPTION("TerrainCollisionManager::setMargin: the margin must be >= 0.");
  margin_ = margin;
}

const siconos::collision::TerrainSurface&
siconos::collision::TerrainCollisionManager::surface() {
  buildSurface();
  return surface_;
}

std::size_t siconos::collision::TerrainCollisionManager::numberOfContacts() const {
  std::size_t n = 0;
  for (const auto& body : bodies_) n += body.contacts.size();
  return n;
}

void siconos::collision::TerrainCollisionManager::buildSurface() {
  if (!outdated_) return;
  surface_ = {};
  zones_.clear();
  for (const auto& body : statics_) {
    const Pose base(*body->base);
    for (const auto& contactor : *body->contactors()) {
      const Pose offset(contactor->offset());
      auto mesh = std::static_pointer_cast<SiconosMesh>(contactor->shape());
      const auto& vertices = *mesh->vertices();
      const auto& indexes = *mesh->indexes();
      if (vertices.rows() != 3 || indexes.size() % 3 != 0)
        THROW_EXCEPTION(
            "TerrainCollisionManager: a mesh needs 3 coordinates for each vertex (one column "
            "for each vertex) and 3 indexes for each triangle.");
      auto vertex = [&](unsigned int i) -> SiconosVector3 {
        if (i >= static_cast<unsigned int>(vertices.cols()))
          THROW_EXCEPTION("TerrainCollisionManager: a mesh has an index without vertex.");
        return base(offset(vertices.col(i)));
      };
      for (std::size_t k = 0; k < indexes.size(); k += 3)
        surface_.add(vertex(indexes[k]), vertex(indexes[k + 1]), vertex(indexes[k + 2]),
                     zones_.size());
      zones_.push_back(
          {body, contactor,
           std::make_shared<BodyShapeRecord>(body->base, nullptr, mesh, contactor, body)});
    }
  }
  surface_.build();
  outdated_ = false;
}

siconos::collision::TerrainCollisionManager::Body
siconos::collision::TerrainCollisionManager::makeBody(std::shared_ptr<RigidBodyDS> ds) const {
  Body body{ds};
  if (!ds->contactors()) return body;
  if (ds->useContactorInertia() && !ds->contactors()->empty())
    THROW_EXCEPTION(
        "TerrainCollisionManager: the inertia is not computed from the contactors, give it to "
        "the RigidBodyDS and call setUseContactorInertia(false).");
  for (const auto& contactor : *ds->contactors()) {
    auto hull = std::dynamic_pointer_cast<SiconosConvexHull>(contactor->shape());
    if (!hull || !hull->vertices() || hull->vertices()->cols() != 3)
      THROW_EXCEPTION(
          "TerrainCollisionManager: the contactors of the bodies must be SiconosConvexHull, "
          "with one row for each vertex.");
    const Pose offset(contactor->offset());
    for (Eigen::Index i = 0; i < hull->vertices()->rows(); ++i) {
      const SiconosVector3 p = offset(hull->vertices()->row(i).transpose());
      body.radius = std::max(body.radius, p.norm());
      body.vertices.push_back({p, body.records.size()});
    }
    body.records.push_back(
        std::make_shared<BodyShapeRecord>(ds->q(), ds, hull, contactor, nullptr));
  }
  return body;
}

void siconos::collision::TerrainCollisionManager::updateBodies(
    const siconos::modeling::NonSmoothDynamicalSystem& nsds) {
  auto& graph = *nsds.dynamicalSystems();
  std::size_t n = 0;
  bool same = true;
  for (auto& vi : graph) {
    if (n >= bodies_.size() || bodies_[n].ds != graph.bundle(vi)) {
      same = false;
      break;
    }
    ++n;
  }
  if (same && n == bodies_.size()) return;
  std::vector<Body> updated;
  for (auto& vi : graph) {
    auto ds = std::dynamic_pointer_cast<RigidBodyDS>(graph.bundle(vi));
    if (!ds)
      THROW_EXCEPTION("TerrainCollisionManager: the dynamical systems must be RigidBodyDS.");
    const auto known = std::find_if(bodies_.begin(), bodies_.end(),
                                    [&](const Body& body) { return body.ds == ds; });
    if (known == bodies_.end())
      updated.push_back(makeBody(ds));
    else
      updated.push_back(std::move(*known));
  }
  bodies_ = std::move(updated);
}

std::shared_ptr<siconos::modeling::NonSmoothLaw>
siconos::collision::TerrainCollisionManager::law(const Body& body, std::size_t vertex,
                                                 std::size_t triangle) {
  const auto& a = body.records[body.vertices[vertex].contactor]->contactor;
  const auto& b = zones_[surface_.triangles()[triangle].zone].contactor;
  return nonSmoothLaw(static_cast<unsigned long int>(a->collision_group()),
                      static_cast<unsigned long int>(b->collision_group()));
}

std::shared_ptr<siconos::modeling::Interaction>
siconos::collision::TerrainCollisionManager::makeInteraction(
    const Body& body, std::size_t vertex, std::size_t triangle,
    std::shared_ptr<siconos::modeling::NonSmoothLaw> law) const {
  const auto& t = surface_.triangles()[triangle];
  const auto& p = body.vertices[vertex];
  auto make = [&](auto relation) {
    relation->bodyShapeRecordA = body.records[p.contactor];
    relation->bodyShapeRecordB = zones_[t.zone].record;
    return std::make_shared<siconos::modeling::Interaction>(law, relation);
  };
  if (std::dynamic_pointer_cast<siconos::modeling::NewtonImpactFrictionNSL>(law) &&
      law->size() == 3)
    return make(std::make_shared<VertexPlaneR>(p.position, t.a, t.normal));
  if (std::dynamic_pointer_cast<siconos::modeling::NewtonImpactRollingFrictionNSL>(law) &&
      (law->size() == 5 || law->size() == 6))
    return make(
        std::make_shared<VertexPlaneVelocityAngularVelocityR>(p.position, t.a, t.normal));
  THROW_EXCEPTION(
      "TerrainCollisionManager: the law must be a NewtonImpactFrictionNSL of size 3 or a "
      "NewtonImpactRollingFrictionNSL of size 5 or 6.");
}

void siconos::collision::TerrainCollisionManager::updateInteractions(
    std::shared_ptr<siconos::simulation::Simulation> simulation) {
  buildSurface();
  auto nsds = simulation->nonSmoothDynamicalSystem();
  updateBodies(*nsds);
  const double h = std::isnan(horizon_) ? simulation->timeStep() : horizon_;

  std::vector<std::size_t> planes;
  for (auto& body : bodies_) {
    std::vector<VertexContact> contacts;
    if (h > 0.) {
      const Pose pose(body.ds->q_read());
      const auto& v = body.ds->twist_read();
      siconos::algebra::SiconosVector6 force = siconos::algebra::SiconosVector6::Zero();
      body.ds->addForces(1., force);
      // largest displacement of a vertex. Factor 2: an impact may increase its velocity
      const double distance =
          margin_ + 2. * h *
                        (v.head<3>().norm() + body.radius * v.tail<3>().norm() +
                         h * force.head<3>().norm() / body.ds->scalarMass());
      for (std::size_t i = 0; i < body.vertices.size(); ++i) {
        const SiconosVector3 p = pose(body.vertices[i].position);
        const std::size_t below = surface_.under(p);
        // The plane of any constraint is below the surface on the vertical of p: with a height
        // z above the surface, its distance is at least z times the vertical component of its
        // normal
        if (below == TerrainSurface::none || surface_.distance(below, p) /
                                                     surface_.triangles()[below].normal(2) *
                                                     surface_.steepest() >
                                                 distance)
          continue;
        surface_.constraints(p, distance, planes);
        for (std::size_t k : planes) {
          if (surface_.distance(k, p) > distance) continue;
          const auto contact_law = law(body, i, k);
          if (!contact_law) continue;
          const auto& normal = surface_.triangles()[k].normal;
          // the same vertex on the same plane: the same contact
          const auto known = std::find_if(
              body.contacts.begin(), body.contacts.end(), [&](const VertexContact& contact) {
                return contact.interaction && contact.vertex == i &&
                       contact.interaction->nonSmoothLaw() == contact_law &&
                       (contact.triangle == k ||
                        surface_.triangles()[contact.triangle].normal.dot(normal) >
                            same_plane);
              });
          if (known != body.contacts.end()) {
            contacts.push_back(*known);
            known->interaction = nullptr;
          } else {
            contacts.push_back({makeInteraction(body, i, k, contact_law), i, k});
            simulation->link(contacts.back().interaction, body.ds);
          }
        }
      }
    }
    for (auto& contact : body.contacts)
      if (contact.interaction) simulation->unlink(contact.interaction);
    body.contacts = std::move(contacts);
  }
}

void siconos::collision::TerrainCollisionManager::computeGaps(
    const siconos::modeling::NonSmoothDynamicalSystem& nsds, SiconosVector& gaps) {
  buildSurface();
  updateBodies(nsds);
  std::size_t n = 0;
  for (const auto& body : bodies_) n += body.vertices.size();
  gaps.resize(static_cast<Eigen::Index>(n));
  Eigen::Index row = 0;
  for (const auto& body : bodies_) {
    const Pose pose(body.ds->q_read());
    for (std::size_t i = 0; i < body.vertices.size(); ++i) {
      const SiconosVector3 p = pose(body.vertices[i].position);
      if (!p.allFinite()) {
        gaps(row++) = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      const std::size_t k = surface_.under(p);
      gaps(row++) = k != TerrainSurface::none && law(body, i, k)
                        ? surface_.distance(k, p)
                        : std::numeric_limits<double>::infinity();
    }
  }
}
