// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file TerrainCollisionManager.hpp
  \brief Contacts between the vertices of convex rigid bodies and a triangulated terrain
*/
#ifndef TerrainCollisionManager_hpp
#define TerrainCollisionManager_hpp

#include <limits>
#include <memory>
#include <optional>
#include <vector>

#include "SiconosCollisionManager.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"

namespace siconos::modeling {
class Interaction;
}

namespace siconos::collision {

class BodyShapeRecord;
class RigidBodyDS;
class SiconosShape;

/** \brief Triangulated surface \f$ z = s(x, y) \f$, with a search of the triangle under a
 * point
 *
 *  The triangles must not be vertical and must not overlap in the horizontal plane (no
 *  overhang): under a point there is then one triangle, or none outside the surface. The
 *  triangles are stored in the cells of a horizontal grid: the cost of a search does not
 *  depend on their number.
 */
class TerrainSurface {
 public:
  struct Triangle {
    siconos::algebra::SiconosVector3 a, b, c; /**< the vertices */
    siconos::algebra::SiconosVector3 normal;  /**< unit normal, upwards */
    std::size_t zone;                         /**< index given to add() */
  };
  static constexpr std::size_t none = static_cast<std::size_t>(-1);

  /** Add a triangle. Exception if it is vertical; a triangle without area is ignored.
   *  \param a, b, c the vertices, in any order
   *  \param zone any index */
  void add(const siconos::algebra::SiconosVector3& a,
           const siconos::algebra::SiconosVector3& b,
           const siconos::algebra::SiconosVector3& c, std::size_t zone);

  /** build the grid, after the last call of add() */
  void build();

  const std::vector<Triangle>& triangles() const { return triangles_; }

  /** \return signed distance between a point and the plane of a triangle */
  double distance(std::size_t triangle, const siconos::algebra::SiconosVector3& p) const {
    const auto& t = triangles_[triangle];
    return t.normal.dot(p - t.a);
  }

  /** \return the vertical component of the normal of the steepest triangle */
  double steepest() const { return steepest_; }

  /** \return the triangle on the vertical of a point, or none outside the surface */
  std::size_t under(const siconos::algebra::SiconosVector3& p) const;

  /** The planes which limit the motion of a point over a small distance. The first one is that
   *  of the triangle on its vertical. The others are triangles closer than the distance, whose
   *  plane is below the surface at this point: the other side of a valley. The other side of a
   *  ridge has its plane above the surface: it is not a constraint. One triangle for each
   *  plane.
   *  \param p the point
   *  \param radius the distance
   *  \param[out] result the triangles, empty outside the surface */
  void constraints(const siconos::algebra::SiconosVector3& p, double radius,
                   std::vector<std::size_t>& result) const;

 private:
  std::vector<Triangle> triangles_{};
  double steepest_{1.};
  double x0_{0.}, y0_{0.}, cell_{1.};
  long nx_{0}, ny_{0};
  /** triangles of the cell c: cells_[first_[c]] to cells_[first_[c + 1]] (excluded) */
  std::vector<std::size_t> first_{}, cells_{};
};

/** \brief Contacts between the vertices of convex rigid bodies and a fixed terrain
 *
 *  Static bodies: SiconosMesh, which form together one surface (TerrainSurface), for example
 *  the zones of a digital elevation model, each with its collision group. Dynamic bodies:
 *  RigidBodyDS with SiconosConvexHull contactors. The nonsmooth law is given by the groups,
 *  with insertNonSmoothLaw(); without law, there is no contact.
 *
 *  One interaction (VertexPlaneRelation) for each vertex close to the terrain and for each
 *  plane which limits its motion, see TerrainSurface::constraints(). An interaction is kept as
 *  long as its vertex and its plane are the same ones.
 *
 *  "Close": a distance that the vertex may travel in the step, from the velocity of the body
 *  (and its weight), plus margin(). There is no other parameter.
 *
 *  Not detected: an edge or a face of a body against a ridge or a peak of the terrain between
 *  the vertices of the body, and the contacts between the bodies. To be used with bodies whose
 *  vertices are close compared to the size of the triangles.
 *
 *  computeGaps() gives the distances without any interaction: HybridTimeStepping uses it
 *  during the flights.
 *
 *  See docs/devel/TERRAIN_CONTACT.md.
 */
class TerrainCollisionManager : public SiconosCollisionManager {
 public:
  /** a contact between a vertex of a body and the plane of a triangle */
  struct VertexContact {
    std::shared_ptr<siconos::modeling::Interaction> interaction;
    std::size_t vertex;
    std::size_t triangle;
  };

  TerrainCollisionManager() = default;
  virtual ~TerrainCollisionManager() noexcept = default;

  std::shared_ptr<StaticBody> addStaticBody(
      std::shared_ptr<const SiconosContactorSet> cs,
      const std::optional<Eigen::Ref<const siconos::algebra::SiconosVector>>& position =
          std::nullopt,
      int number = 0) override;

  void removeStaticBody(const std::shared_ptr<StaticBody>& body) override;

  void removeBody(const std::shared_ptr<siconos::modeling::SecondOrderDS>& body) override;

  void updateInteractions(
      std::shared_ptr<siconos::simulation::Simulation> simulation) override;

  bool providesGaps() const override { return true; }

  void setHorizon(double duration) override { horizon_ = duration; }

  void computeGaps(const siconos::modeling::NonSmoothDynamicalSystem& nsds,
                   siconos::algebra::SiconosVector& gaps) override;

  /** distance added to the one that a vertex may travel in a step (default 0) */
  void setMargin(double margin);
  double margin() const { return margin_; }

  /** \return the terrain */
  const TerrainSurface& surface();

  /** \return the number of contacts prepared by the last detection */
  std::size_t numberOfContacts() const;

 private:
  struct Zone {
    std::shared_ptr<StaticBody> body;
    std::shared_ptr<SiconosContactor> contactor;
    std::shared_ptr<BodyShapeRecord> record;
  };
  struct Vertex {
    siconos::algebra::SiconosVector3 position; /**< in the frame of the body */
    std::size_t contactor;
  };
  struct Body {
    std::shared_ptr<RigidBodyDS> ds;
    std::vector<Vertex> vertices{};
    std::vector<std::shared_ptr<BodyShapeRecord>> records{}; /**< by contactor */
    double radius{0.};
    std::vector<VertexContact> contacts{};
  };

  std::vector<std::shared_ptr<StaticBody>> statics_{};
  std::vector<Zone> zones_{};
  TerrainSurface surface_{};
  bool outdated_{true};
  /** in the order of the systems of the model */
  std::vector<Body> bodies_{};
  double margin_{0.};
  double horizon_{std::numeric_limits<double>::quiet_NaN()};

  void buildSurface();
  Body makeBody(std::shared_ptr<RigidBodyDS> ds) const;
  /** the bodies of the model; those which have been removed are forgotten */
  void updateBodies(const siconos::modeling::NonSmoothDynamicalSystem& nsds);
  std::shared_ptr<siconos::modeling::NonSmoothLaw> law(const Body& body, std::size_t vertex,
                                                       std::size_t triangle);
  std::shared_ptr<siconos::modeling::Interaction> makeInteraction(
      const Body& body, std::size_t vertex, std::size_t triangle,
      std::shared_ptr<siconos::modeling::NonSmoothLaw> law) const;
};

}  // namespace siconos::collision
#endif
