// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file Topology.hpp
  \brief Graphs of a simulation: dynamical systems, interactions, index sets
*/
#ifndef TOPOLOGY_H
#define TOPOLOGY_H

#include <cstddef>
#include <memory>
#include <vector>

#include "SiconosSerialization.hpp"
#include "SimulationGraphs.hpp"

namespace siconos::modeling {
class NonSmoothDynamicalSystem;
}

namespace siconos::simulation {

/**
   Topology of a simulation: the graphs used by the simulation, its integrators and its
   one-step problems (Simulation::topology()).

   - dSG(0): the dynamical systems (vertices) and the interactions (edges);
   - indexSet(0), called I0: all the interactions (vertices), line graph of dSG(0). Its edges
     are built on demand, see buildInteractionEdges();
   - indexSet(i), i > 0: the active interactions, see Simulation::updateIndexSet().

   All of them belong to the simulation, with their properties: integrators, iteration
   matrices, work vectors, blocks. The model (NonSmoothDynamicalSystem) has its own graph,
   without any of these data: two simulations of the same model share nothing but the
   dynamical systems and the interactions themselves.

   dSG(0) and I0 are copies of the graph of the model, updated by sync(). Between a change of
   the model (link, removal...) and the next sync(), they are out of date: code that runs in
   between (InteractionManager, user code) must read the model. Vertex and edge descriptors
   are not shared between graphs: go through the object, graph.descriptor(object).

   The pointers returned by dSG(0) and indexSet(0) remain valid as long as the topology.

   See docs/devel/KERNEL_MODEL_SIMULATION_SPLIT.md.
*/
class Topology {
 public:
  using InteractionsGraphPtr = std::shared_ptr<siconos::graphs::InteractionsGraph>;
  using size_type = std::vector<InteractionsGraphPtr>::size_type;

 private:
  ACCEPT_SERIALIZATION(Topology);

  /** the simulated model */
  std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> _model{nullptr};

  /** revision of the model (NonSmoothDynamicalSystem::revision()) of the graphs */
  size_t _revision{0};

  /** dynamical systems (vertices) and interactions (edges) */
  std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> _dsGraph;

  /** index sets, _indexSets[0] = I0 always exists */
  std::vector<InteractionsGraphPtr> _indexSets;

  /** true when the edges of I0 are built (see buildInteractionEdges) */
  bool _hasInteractionEdges{false};

  /** objects inserted by sync() and not yet initialized by the simulation */
  std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>> _newDynamicalSystems;
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> _newInteractions;

  /** true if sync() inserted an interaction or removed a dynamical system */
  bool _indexSetsOutdated{false};

  /** true if the index sets have changed since their last update */
  bool _hasChanged{true};

  /** symmetry in the blocks computation */
  bool _symmetric{false};

  /** insert a dynamical system, to be initialized */
  void insertDynamicalSystem(std::shared_ptr<siconos::modeling::DynamicalSystem> ds);

  /** insert an interaction with the link of the model, to be initialized. It is first removed
   *  from all the levels if present. */
  void insertInteraction(std::shared_ptr<siconos::modeling::Interaction> inter);

  /** remove a dynamical system, and its interactions from all the levels */
  void removeDynamicalSystem(std::shared_ptr<siconos::modeling::DynamicalSystem> ds);

  /** remove an interaction from dSG(0) and I0 */
  void removeInteraction(std::shared_ptr<siconos::modeling::Interaction> inter);

  /** remove an interaction from the index sets of level > 0 */
  void deactivate(std::shared_ptr<siconos::modeling::Interaction> inter);

  /** empty all the graphs */
  void clearGraphs();

  /** apply the changes of the log of the model from _revision */
  void replayChanges();

  /** compare the graphs with the model, when its log does not go back to _revision */
  void compareWithModel();

 public:
  /** no model (default constructor of Simulation) */
  Topology();

  /** build the graphs of a model
   *
   *  \param model the simulated nonsmooth dynamical system
   */
  explicit Topology(std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> model);

  Topology(const Topology&) = delete;
  Topology& operator=(const Topology&) = delete;

  /** replace the model. The index sets of level > 0 are removed, all the dynamical systems
   *  and interactions are to be initialized again; the symmetry option is kept, as well as
   *  the integrators of the dynamical systems if the model is the same.
   *
   *  \param model the new nonsmooth dynamical system
   */
  void setModel(std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> model);

  // === synchronization with the model ===

  /** apply to the graphs the changes of the model since the last call (nothing if there are
   *  none). The order of the insertions in the model is kept in dSG(0) and I0: it is the
   *  order of the contacts in the one-step problems.
   *
   *  The new dynamical systems and interactions are recorded, to be initialized by the
   *  simulation (takeNewDynamicalSystems(), takeNewInteractions()). Any insertion or removal
   *  sets hasChanged().
   *
   *  An interaction removed from the model is removed from I0 at once, and from the sets of
   *  level > 0 by their next update (Simulation::updateIndexSet()), which must see it to set
   *  hasChanged(). It is removed from all the levels at once if its dynamical system is
   *  removed, or if it is linked again.
   */
  void sync();

  /** \return the revision of the model taken into account by the last sync() */
  size_t revision() const { return _revision; }

  /** \return the dynamical systems inserted by sync() since the last call of this function and
   *  still in the graph */
  std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>> takeNewDynamicalSystems();

  /** \return the interactions inserted by sync() since the last call of this function and
   *  still in the graph */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> takeNewInteractions();

  /** \return true if sync() has inserted an interaction or removed a dynamical system since
   *  the last call of this function: the index sets of level > 0 must be updated */
  bool takeIndexSetsOutdated();

  // === graphs of level 0 ===

  /** \return the graph of the dynamical systems
   *  \param num level, 0 only
   */
  std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> dSG(size_t num) const;

  /** \return the graph of all the interactions */
  InteractionsGraphPtr indexSet0() const { return _indexSets[0]; }

  /** set the integrator of a dynamical system, exception if it is not in the graph
   *
   *  \param ds the dynamical system
   *  \param osi the integrator
   */
  void setOSI(std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
              std::shared_ptr<siconos::integrators::OneStepIntegrator> osi);

  /** edges of the graphs of interactions
   *
   *  An edge (labelled by the dynamical system) joins two interactions that share a dynamical
   *  system. These edges carry the extra-diagonal blocks of the reduced (Delassus) assembly
   *  (LinearOSNSAssemblyType::REDUCED_BLOCK, OSNSMatrix::fillM) and are used by the
   *  projection schemes. For n interactions on the same dynamical system (the elements of a
   *  finite element solid) there are n(n - 1)/2 of them, in I0 and again in the other index
   *  sets, quadratic in memory and in time.
   *
   *  They are therefore built on demand: Simulation::initialize() calls
   *  buildInteractionEdges() if one of its one-step problems needs them
   *  (OneStepNSProblem::needsInteractionEdges()), after which sync() maintains them.
   *
   *  \return true if the edges between the interactions are built
   */
  bool hasInteractionEdges() const { return _hasInteractionEdges; }

  /** build the edges of I0 (nothing if they are already built), in the order sync() would have
   * built them. The index sets of level > 0 must be empty: their edges are copied from I0 when
   * interactions are inserted in them. */
  void buildInteractionEdges();

  // === index sets ===

  /** \return the index set of level num, exception if it does not exist
   *  \param num 0 for all the interactions
   */
  InteractionsGraphPtr indexSet(size_type num) const;

  /** \return the number of index sets, I0 included */
  size_type indexSetsSize() const { return _indexSets.size(); }

  /** \return the number of index sets, I0 included */
  size_type numberOfIndexSet() const { return indexSetsSize(); }

  /** \return the number of interactions in the index set of level num
   *  \param num level
   */
  size_t indexSetSize(size_type num) const;

  /** set the number of index sets. The new ones must be created by resetIndexSetPtr().
   *
   *  \param newSize number of index sets, I0 included (at least 1)
   */
  void indexSetsResize(size_type newSize);

  /** replace an index set by an empty one
   *
   *  \param num level, > 0
   */
  void resetIndexSetPtr(size_type num);

  /** number the vertices and the edges of all the graphs and set the symmetry option of the
   *  index sets of level > 0 */
  void setProperties();

  /** \return the number of dynamical systems involved in an index set
   *  \param num level of the index set
   */
  size_t numberOfInvolvedDS(size_type num) const;

  /** \return the number of dynamical systems involved in a set of interactions
   *  \param indexSet the set of interactions
   */
  static size_t numberOfInvolvedDS(siconos::graphs::InteractionsGraph& indexSet);

  // === flags ===

  /** \param val true to tell the one-step problems that the index sets have changed */
  void setHasChanged(bool val) { _hasChanged = val; }

  /** \return true if the index sets have changed since their last update */
  bool hasChanged() const { return _hasChanged; }

  /** symmetry in the blocks computation, taken into account at the next
   *  Simulation::initialize() (called at each step)
   *
   *  \param val a bool
   */
  void setSymmetric(bool val) { _symmetric = val; }

  /** \return true if the blocks are computed with the symmetry option */
  bool symmetric() const { return _symmetric; }
};

}  // namespace siconos::simulation
#endif  // TOPOLOGY_H
