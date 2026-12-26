// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "ConvexPolyhedron.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <set>

#include "SiconosException.hpp"

namespace siconos::collision::convex {

namespace {

constexpr double inf = std::numeric_limits<double>::infinity();

/** 2D convex hull (monotone chain), counterclockwise, without collinear points */
std::vector<std::size_t> hull2D(const std::vector<std::array<double, 2>>& p,
                                const std::vector<std::size_t>& index, double tol) {
  std::vector<std::size_t> order(index.size());
  for (std::size_t k = 0; k < order.size(); k++) order[k] = k;
  std::sort(order.begin(), order.end(), [&p](std::size_t a, std::size_t b) {
    return p[a][0] < p[b][0] || (p[a][0] == p[b][0] && p[a][1] < p[b][1]);
  });
  auto cross = [&p](std::size_t o, std::size_t a, std::size_t b) {
    return (p[a][0] - p[o][0]) * (p[b][1] - p[o][1]) -
           (p[a][1] - p[o][1]) * (p[b][0] - p[o][0]);
  };
  std::vector<std::size_t> h(2 * order.size());
  std::size_t k = 0;
  for (auto i : order) {
    while (k >= 2 && cross(h[k - 2], h[k - 1], i) <= tol) k--;
    h[k++] = i;
  }
  for (std::size_t j = order.size() - 1, t = k + 1; j-- > 0;) {
    auto i = order[j];
    while (k >= t && cross(h[k - 2], h[k - 1], i) <= tol) k--;
    h[k++] = i;
  }
  h.resize(k > 0 ? k - 1 : 0);
  std::vector<std::size_t> result;
  for (auto i : h) result.push_back(index[i]);
  return result;
}

/** a deterministic mix of two codes (identities of the clipped points) */
std::uint64_t mix(std::uint64_t a, std::uint64_t b, std::uint64_t c) {
  std::uint64_t h = 1469598103934665603ULL;
  for (auto v : {a, b, c}) {
    h ^= v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
    h *= 1099511628211ULL;
  }
  return h | (1ULL << 63);  // not a vertex code (vertex codes are small)
}

/** closest points of the segments [p0, p1] and [q0, q1] */
std::pair<Vector3, Vector3> closestPoints(const Vector3& p0, const Vector3& p1,
                                          const Vector3& q0, const Vector3& q1) {
  Vector3 d1 = p1 - p0, d2 = q1 - q0, r = p0 - q0;
  double a = d1.squaredNorm(), e = d2.squaredNorm(), f = d2.dot(r);
  double s = 0., t = 0.;
  double c = d1.dot(r), b = d1.dot(d2), denom = a * e - b * b;
  if (denom > 1e-14 * a * e) s = std::clamp((b * f - c * e) / denom, 0., 1.);
  t = (b * s + f) / e;
  if (t < 0.) {
    t = 0.;
    s = std::clamp(-c / a, 0., 1.);
  } else if (t > 1.) {
    t = 1.;
    s = std::clamp((b - c) / a, 0., 1.);
  }
  return {p0 + s * d1, q0 + t * d2};
}

struct ClipPoint {
  Vector3 p;
  std::uint64_t code;  // vertex index + 1, or a mix of the codes of a clipped edge
};

}  // namespace

Polyhedron convexHull(const std::vector<Vector3>& points, double tolerance) {
  if (points.size() < 4) THROW_EXCEPTION("convexHull: at least four points");
  Vector3 lo = points[0], hi = points[0];
  for (const auto& p : points) {
    lo = lo.cwiseMin(p);
    hi = hi.cwiseMax(p);
  }
  const double size = (hi - lo).norm();
  if (!(size > 0.)) THROW_EXCEPTION("convexHull: all the points are equal");
  const double tol = tolerance * size;

  Polyhedron h;
  for (const auto& p : points) {
    bool duplicate = false;
    for (const auto& v : h.vertices)
      if ((p - v).norm() <= tol) duplicate = true;
    if (!duplicate) h.vertices.push_back(p);
  }
  const auto& V = h.vertices;
  const std::size_t n = V.size();
  for (const auto& v : V) h.center += v;
  h.center /= static_cast<double>(n);

  // planes with all the points on one side
  std::vector<std::pair<Vector3, double>> planes;
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = i + 1; j < n; j++)
      for (std::size_t k = j + 1; k < n; k++) {
        Vector3 normal = (V[j] - V[i]).cross(V[k] - V[i]);
        double norm = normal.norm();
        if (norm <= tol * size) continue;
        normal /= norm;
        double d = normal.dot(V[i]), lo_d = inf, hi_d = -inf;
        for (const auto& v : V) {
          lo_d = std::min(lo_d, normal.dot(v) - d);
          hi_d = std::max(hi_d, normal.dot(v) - d);
        }
        if (hi_d <= tol) {
        } else if (lo_d >= -tol) {
          normal = -normal;
          d = -d;
        } else
          continue;
        bool known = false;
        for (const auto& [m, e] : planes)
          if ((m - normal).norm() < 1e-6 && std::abs(e - d) <= tol) known = true;
        if (!known) planes.emplace_back(normal, d);
      }
  if (planes.size() < 4) THROW_EXCEPTION("convexHull: the points are coplanar");

  // the polygon of each face: the 2D hull of the points of its plane
  for (const auto& [normal, d] : planes) {
    std::vector<std::size_t> on;
    for (std::size_t i = 0; i < n; i++)
      if (std::abs(normal.dot(V[i]) - d) <= tol) on.push_back(i);
    Vector3 u = normal.unitOrthogonal(), w = normal.cross(u);
    std::vector<std::array<double, 2>> p2;
    for (auto i : on) p2.push_back({u.dot(V[i]), w.dot(V[i])});
    auto polygon = hull2D(p2, on, tol * size);
    if (polygon.size() < 3) continue;
    h.faces.push_back({polygon, normal, d});
  }
  std::set<std::array<std::size_t, 2>> edges;
  for (const auto& f : h.faces)
    for (std::size_t k = 0; k < f.vertices.size(); k++) {
      auto a = f.vertices[k], b = f.vertices[(k + 1) % f.vertices.size()];
      edges.insert({std::min(a, b), std::max(a, b)});
    }
  h.edges.assign(edges.begin(), edges.end());
  return h;
}

Polyhedron transformed(const Polyhedron& p, const Vector3& x, const Eigen::Matrix3d& R) {
  Polyhedron q = p;
  for (auto& v : q.vertices) v = x + R * v;
  for (auto& f : q.faces) {
    f.normal = R * f.normal;
    f.offset = f.normal.dot(q.vertices[f.vertices[0]]);
  }
  q.center = x + R * p.center;
  return q;
}

namespace {

/** the best face axis of reference (faces of R) against the other polyhedron I:
 *  separation and face index */
std::pair<double, std::size_t> bestFace(const Polyhedron& R, const Polyhedron& I) {
  double best = -inf;
  std::size_t index = 0;
  for (std::size_t f = 0; f < R.faces.size(); f++) {
    const auto& face = R.faces[f];
    double s = inf;
    for (const auto& v : I.vertices) s = std::min(s, face.normal.dot(v) - face.offset);
    if (s > best) {
      best = s;
      index = f;
    }
  }
  return {best, index};
}

/** the best edge-edge axis (from B towards A), among the pairs of edges that support A
 *  and B along their axis: separation, edges of A and B, axis */
struct EdgeAxis {
  double separation{-inf};
  std::size_t ea{0}, eb{0};
  Vector3 axis = Vector3::Zero();
};

EdgeAxis bestEdges(const Polyhedron& A, const Polyhedron& B, double tol) {
  EdgeAxis best;
  for (std::size_t i = 0; i < A.edges.size(); i++) {
    const Vector3& a0 = A.vertices[A.edges[i][0]];
    const Vector3& a1 = A.vertices[A.edges[i][1]];
    Vector3 da = a1 - a0;
    for (std::size_t j = 0; j < B.edges.size(); j++) {
      const Vector3& b0 = B.vertices[B.edges[j][0]];
      const Vector3& b1 = B.vertices[B.edges[j][1]];
      Vector3 db = b1 - b0;
      Vector3 m = da.cross(db);
      double norm = m.norm();
      if (norm <= 1e-6 * da.norm() * db.norm()) continue;  // parallel edges
      m /= norm;
      if (m.dot(A.center - B.center) < 0.) m = -m;
      // the edges must support A (minimum along m) and B (maximum along m)
      double minA = m.dot(a0), maxB = m.dot(b0);
      if (std::abs(m.dot(a1) - minA) > tol || std::abs(m.dot(b1) - maxB) > tol) continue;
      bool support = true;
      for (const auto& v : A.vertices)
        if (m.dot(v) < minA - tol) {
          support = false;
          break;
        }
      if (!support) continue;
      for (const auto& v : B.vertices)
        if (m.dot(v) > maxB + tol) {
          support = false;
          break;
        }
      if (!support) continue;
      double s = minA - maxB;
      if (s > best.separation) best = {s, i, j, m};
    }
  }
  return best;
}

double sizeOf(const Polyhedron& A, const Polyhedron& B) {
  Vector3 lo = A.vertices[0], hi = A.vertices[0];
  for (const auto* P : {&A, &B})
    for (const auto& v : P->vertices) {
      lo = lo.cwiseMin(v);
      hi = hi.cwiseMax(v);
    }
  return (hi - lo).norm();
}

/** keep at most max_points of the contacts: the deepest, the farthest from it, then the
 *  points that enlarge most the area of the polygon of the chosen points */
void reduce(std::vector<Contact>& c, std::size_t max_points) {
  if (max_points == 0 || c.size() <= max_points) return;
  std::vector<std::size_t> chosen;
  std::vector<bool> used(c.size(), false);
  auto pick = [&](std::size_t k) {
    chosen.push_back(k);
    used[k] = true;
  };
  std::size_t k0 = 0;
  for (std::size_t k = 1; k < c.size(); k++)
    if (c[k].gap < c[k0].gap) k0 = k;
  pick(k0);
  const Vector3 n = c[k0].normal;
  auto area = [&](const std::vector<std::size_t>& pts) {
    // area of the polygon of the points, ordered by angle around their mean (projected)
    Vector3 m = Vector3::Zero();
    for (auto k : pts) m += c[k].pointB;
    m /= static_cast<double>(pts.size());
    Vector3 u = n.unitOrthogonal(), w = n.cross(u);
    std::vector<std::pair<double, Vector3>> ring;
    for (auto k : pts) {
      Vector3 d = c[k].pointB - m;
      ring.emplace_back(std::atan2(w.dot(d), u.dot(d)), d);
    }
    std::sort(ring.begin(), ring.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    double s = 0.;
    for (std::size_t i = 0; i < ring.size(); i++)
      s += n.dot(ring[i].second.cross(ring[(i + 1) % ring.size()].second));
    return std::abs(0.5 * s);
  };
  while (chosen.size() < max_points) {
    double best = -1.;
    std::size_t kb = 0;
    for (std::size_t k = 0; k < c.size(); k++) {
      if (used[k]) continue;
      double score;
      if (chosen.size() == 1)
        score = (c[k].pointB - c[k0].pointB).norm();
      else {
        auto trial = chosen;
        trial.push_back(k);
        score = area(trial);
      }
      if (score > best) {
        best = score;
        kb = k;
      }
    }
    pick(kb);
  }
  std::vector<Contact> kept;
  for (auto k : chosen) kept.push_back(c[k]);
  c = std::move(kept);
}

}  // namespace

double separation(const Polyhedron& A, const Polyhedron& B) {
  double tol = 1e-9 * sizeOf(A, B);
  return std::max(
      {bestFace(A, B).first, bestFace(B, A).first, bestEdges(A, B, tol).separation});
}

std::vector<Contact> contacts(const Polyhedron& A, const Polyhedron& B,
                              const ContactOptions& options) {
  std::vector<Contact> result;
  const double size = sizeOf(A, B);
  const double tol = 1e-9 * size;
  auto [sA, fA] = bestFace(A, B);
  auto [sB, fB] = bestFace(B, A);
  double sFace = std::max(sA, sB);
  if (sFace > options.activation_distance) return result;
  EdgeAxis edge = bestEdges(A, B, tol);
  if (edge.separation > options.activation_distance) return result;

  if (edge.separation > sFace + options.edge_bias) {
    // edge-edge: the closest points of the two edges
    const auto& ea = A.edges[edge.ea];
    const auto& eb = B.edges[edge.eb];
    auto [pa, pb] = closestPoints(A.vertices[ea[0]], A.vertices[ea[1]], B.vertices[eb[0]],
                                  B.vertices[eb[1]]);
    Contact c;
    c.pointA = pa;
    c.pointB = pb;
    c.normal = edge.axis;
    c.gap = edge.axis.dot(pa - pb);
    c.feature = {2, edge.ea, edge.eb, 0};
    result.push_back(c);
    return result;
  }

  // face contact: reference face of B (kind 0) or of A (kind 1, a tie goes to B)
  const bool refB = sB >= sA - tol;
  const Polyhedron& R = refB ? B : A;
  const Polyhedron& I = refB ? A : B;
  const auto& ref = R.faces[refB ? fB : fA];
  // incident face: the face of I most opposed to the reference normal
  std::size_t fi = 0;
  double most = inf;
  for (std::size_t f = 0; f < I.faces.size(); f++) {
    double c = I.faces[f].normal.dot(ref.normal);
    if (c < most) {
      most = c;
      fi = f;
    }
  }
  std::vector<ClipPoint> polygon;
  for (auto v : I.faces[fi].vertices) polygon.push_back({I.vertices[v], v + 1});
  // clip by the side planes of the reference face: s . p <= s . r_k, s = e_k x n_r
  const auto& rv = ref.vertices;
  for (std::size_t k = 0; k < rv.size() && !polygon.empty(); k++) {
    const Vector3& r0 = R.vertices[rv[k]];
    const Vector3& r1 = R.vertices[rv[(k + 1) % rv.size()]];
    Vector3 s = (r1 - r0).cross(ref.normal);
    double norm = s.norm();
    if (!(norm > 0.)) continue;
    s /= norm;
    const double c = s.dot(r0);
    std::vector<ClipPoint> out;
    for (std::size_t i = 0; i < polygon.size(); i++) {
      const auto& p = polygon[i];
      const auto& q = polygon[(i + 1) % polygon.size()];
      double dp = s.dot(p.p) - c, dq = s.dot(q.p) - c;
      if (dp <= tol) out.push_back(p);
      if ((dp < -tol && dq > tol) || (dp > tol && dq < -tol)) {
        double t = dp / (dp - dq);
        out.push_back({p.p + t * (q.p - p.p),
                       mix(std::min(p.code, q.code), std::max(p.code, q.code), k)});
      }
    }
    polygon = std::move(out);
  }
  for (const auto& p : polygon) {
    double d = ref.normal.dot(p.p) - ref.offset;
    if (d >= options.activation_distance) continue;
    Vector3 onRef = p.p - d * ref.normal;
    Contact c;
    if (refB) {
      c.pointA = p.p;
      c.pointB = onRef;
      c.normal = ref.normal;
    } else {
      c.pointA = onRef;
      c.pointB = p.p;
      c.normal = -ref.normal;
    }
    c.gap = d;
    c.feature = {refB ? 0u : 1u, refB ? fB : fA, static_cast<std::size_t>(p.code), fi};
    result.push_back(c);
  }
  reduce(result, options.max_points);
  return result;
}

}  // namespace siconos::collision::convex
