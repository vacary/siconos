// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file Topology.hpp
  \brief Graphs of a simulation: index sets of the interactions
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

   - The graph of the dynamical systems and the index set I0 (all the interactions) are those
     of the model (NonSmoothDynamicalSystem::dynamicalSystems() and interactions()): this
     class only gives access to them.
   - The index sets of level > 0 (the active interactions, see Simulation::updateIndexSet()),
     the flag hasChanged and the symmetry option belong to the simulation: two simulations of
     the same model have their own.

   The integrators assigned to the dynamical systems, the iteration matrices and the work
   vectors are still properties of the graphs of the model. An interaction removed from the
   model stays in the index sets of level > 0 until the next update of these sets.

   See docs/devel/KERNEL_MODEL_SIMULATION_SPLIT.md.
*/
class Topology {
 public:
  using InteractionsGraphPtr = std::shared_ptr<siconos::graphs::InteractionsGraph>;
  using size_type = std::vector<InteractionsGraphPtr>::size_type;

 private:
  ACCEPT_SERIALIZATION(Topology);

  /** the model, which owns the graph of the dynamical systems and I0 */
  std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> _model{nullptr};

  /** index sets of level > 0: _activeSets[i] is the index set of level i + 1 */
  std::vector<InteractionsGraphPtr> _activeSets;

  /** true if the index sets have changed since their last update */
  bool _hasChanged{true};

  /** symmetry in the blocks computation */
  bool _symmetric{false};

  /** \return the model, exception if there is none */
  siconos::modeling::NonSmoothDynamicalSystem& model() const;

 public:
  /** no model (default constructor of Simulation) */
  Topology() = default;

  /** \param model the simulated nonsmooth dynamical system */
  explicit Topology(std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> model);

  /** replace the model: the index sets of level > 0 are removed, the symmetry option is kept
   *
   *  \param model the new nonsmooth dynamical system
   */
  void setModel(std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> model);

  // === graphs of the model ===

  /** \return the graph of the dynamical systems
   *  \param num level, 0 only
   */
  std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> dSG(size_t num) const;

  /** \return the graph of all the interactions of the model */
  InteractionsGraphPtr indexSet0() const;

  /** set the integrator of a dynamical system
   *
   *  \param ds the dynamical system
   *  \param osi the integrator
   */
  void setOSI(std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
              std::shared_ptr<siconos::integrators::OneStepIntegrator> osi);

  /** \return true if the edges of I0 are built, see
   *  NonSmoothDynamicalSystem::hasInteractionEdges() */
  bool hasInteractionEdges() const;

  /** build the edges of I0 (NonSmoothDynamicalSystem::buildInteractionEdges()). The index sets
   * of level > 0 must be empty: their edges are copied from I0 when interactions are inserted
   * in them. */
  void buildInteractionEdges();

  // === index sets ===

  /** \return the index set of level num, exception if it does not exist
   *  \param num 0 for all the interactions of the model
   */
  InteractionsGraphPtr indexSet(size_type num) const;

  /** \return the number of index sets, I0 included */
  size_type indexSetsSize() const { return _activeSets.size() + 1; }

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
