// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file ModelGraph.hpp
 * \brief Graph of the dynamical systems and interactions of a NonSmoothDynamicalSystem
 */

#ifndef ModelGraph_H
#define ModelGraph_H

#include <memory>
#include <string>

#include "FunctionTypes.hpp"
#include "SiconosGraph.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosProperties.hpp"
#include "SiconosSerialization.hpp"
#include "SiconosVector.hpp"

namespace siconos::modeling {
class DynamicalSystem;
class Interaction;
}  // namespace siconos::modeling

namespace siconos::graphs {

/** \struct LinkProperties properties of an edge of the ModelGraph: how an interaction is
 * linked to its dynamical systems. source and target are the same if there is only one. */
struct LinkProperties {
  std::shared_ptr<siconos::modeling::DynamicalSystem> source{nullptr};
  siconos::algebra::Index source_pos{0}; /**< position of source in the relation */
  std::shared_ptr<siconos::modeling::DynamicalSystem> target{nullptr};
  siconos::algebra::Index target_pos{0}; /**< position of target in the relation */
  bool forControl{false}; /**< true if the relation is used to add a control input to a DS */

  ACCEPT_SERIALIZATION(LinkProperties);
};

/** \struct ModelVertexProperties nothing for all the dynamical systems, see the optional
 *  properties of ModelGraph */
struct ModelVertexProperties {
  ACCEPT_SERIALIZATION(ModelVertexProperties);
};

/** \struct ModelGraphProperties no global property */
struct ModelGraphProperties {
  ACCEPT_SERIALIZATION(ModelGraphProperties);
};

class _ModelGraph
    : public SiconosGraph<std::shared_ptr<siconos::modeling::DynamicalSystem>,
                          std::shared_ptr<siconos::modeling::Interaction>,
                          ModelVertexProperties, LinkProperties, ModelGraphProperties> {
  ACCEPT_SERIALIZATION(_ModelGraph);
};

/** Graph of the model: the vertices are the dynamical systems, the edges the interactions.
 *
 *  It contains data of the model only. The integrators, the iteration matrices, the work
 *  vectors and the index sets are in the graphs of each simulation (DynamicalSystemsGraph and
 *  InteractionsGraph, SimulationGraphs.hpp), which have other types and other descriptors: a
 *  vertex of one graph means nothing in another, go through the DynamicalSystem.
 */
struct ModelGraph : public _ModelGraph {
  /** optional properties : memory is allocated only on first access */
  INSTALL_GRAPH_PROPERTIES(
      Model, ((siconos::graphs::VertexSP, siconos::algebra::SiconosMatrix,
               B))  // For Controlled System
      ((siconos::graphs::VertexSP, siconos::algebra::SiconosMatrix, L))  // For Observer
      ((Vertex, siconos::modeling::func_prototypes::FunctionS_M,
        pluginB))  // For Controlled System
      ((Vertex, siconos::modeling::func_prototypes::FunctionS_M,
        pluginL))                                                              // For Observer
      ((siconos::graphs::VertexSP, siconos::algebra::SiconosVector, eVector))  // For Observer
      ((siconos::graphs::VertexSP, siconos::algebra::SiconosVector,
        u))  // For Controlled System
      ((Vertex, siconos::modeling::func_prototypes::FunctionBVSV_BV,
        pluginU))  // For Controlled System (nonlinear w.r.t u)
      ((Vertex, siconos::modeling::func_prototypes::FunctionBVSV_M,
        pluginJacgx))  // For Controlled System (nonlinear w.r.t u); compute nabla_x g(x, u)
      ((Vertex, std::string, name))        // a name for a dynamical system
      ((Vertex, unsigned int, groupId)));  // For group manipulations (example assign
                                           // a material id for contact law
                                           // determination

  ACCEPT_SERIALIZATION(ModelGraph);

  // to be installed with INSTALL_GRAPH_PROPERTIES
  void eraseProperties(_ModelGraph::VDescriptor vd) {
    B._store->erase(vd);
    L._store->erase(vd);
    pluginB._store->erase(vd);
    pluginL._store->erase(vd);
    eVector._store->erase(vd);
    u._store->erase(vd);
    pluginU._store->erase(vd);
    pluginJacgx._store->erase(vd);
    name._store->erase(vd);
    groupId._store->erase(vd);
  }
};

}  // namespace siconos::graphs
#endif
