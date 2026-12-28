// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "Topology.hpp"

#include <map>
#include <utility>

#include "NonSmoothDynamicalSystem.hpp"
#include "SiconosException.hpp"

siconos::simulation::Topology::Topology(
    std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> model)
    : _model{std::move(model)} {}

siconos::modeling::NonSmoothDynamicalSystem& siconos::simulation::Topology::model() const {
  if (!_model) THROW_EXCEPTION("Topology: the simulation has no model.");
  return *_model;
}

void siconos::simulation::Topology::setModel(
    std::shared_ptr<siconos::modeling::NonSmoothDynamicalSystem> model) {
  _model = std::move(model);
  _activeSets.clear();
  _hasChanged = true;
}

std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> siconos::simulation::Topology::dSG(
    size_t num) const {
  if (num > 0) THROW_EXCEPTION("Topology::dSG: only the level 0 exists.");
  return model().dynamicalSystems();
}

siconos::simulation::Topology::InteractionsGraphPtr siconos::simulation::Topology::indexSet0()
    const {
  return model().interactions();
}

void siconos::simulation::Topology::setOSI(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
    std::shared_ptr<siconos::integrators::OneStepIntegrator> osi) {
  auto& dsg = *model().dynamicalSystems();
  dsg.properties(dsg.descriptor(ds)).osi_ = osi;
}

bool siconos::simulation::Topology::hasInteractionEdges() const {
  return model().hasInteractionEdges();
}

void siconos::simulation::Topology::buildInteractionEdges() {
  if (hasInteractionEdges()) return;
  for (const auto& set : _activeSets)
    if (set && set->size() > 0)
      THROW_EXCEPTION(
          "Topology::buildInteractionEdges: the index sets of level > 0 must be "
          "empty");
  model().buildInteractionEdges();
}

siconos::simulation::Topology::InteractionsGraphPtr siconos::simulation::Topology::indexSet(
    size_type num) const {
  if (num == 0) return indexSet0();
  if (num > _activeSets.size()) THROW_EXCEPTION("Topology::indexSet: indexSet does not exist");
  return _activeSets[num - 1];
}

size_t siconos::simulation::Topology::indexSetSize(size_type num) const {
  return indexSet(num)->size();
}

void siconos::simulation::Topology::indexSetsResize(size_type newSize) {
  if (newSize < 1) THROW_EXCEPTION("Topology::indexSetsResize: I0 cannot be removed.");
  _activeSets.resize(newSize - 1);
}

void siconos::simulation::Topology::resetIndexSetPtr(size_type num) {
  if (num < 1 || num > _activeSets.size())
    THROW_EXCEPTION(
        "Topology::resetIndexSetPtr: no index set of the simulation at this level");
  auto set = std::make_shared<siconos::graphs::InteractionsGraph>();
  set->properties().symmetric = _symmetric;
  set->update_vertices_indices();
  set->update_edges_indices();
  _activeSets[num - 1] = std::move(set);
}

void siconos::simulation::Topology::setProperties() {
  model().updateGraphIndices();
  for (auto& set : _activeSets) {
    set->properties().symmetric = _symmetric;
    set->update_vertices_indices();
    set->update_edges_indices();
  }
}

size_t siconos::simulation::Topology::numberOfInvolvedDS(size_type num) const {
  return numberOfInvolvedDS(*indexSet(num));
}

size_t siconos::simulation::Topology::numberOfInvolvedDS(
    siconos::graphs::InteractionsGraph& indexSet) {
  /* on an adjoint graph a dynamical system may be on several edges */
  std::map<std::shared_ptr<siconos::modeling::DynamicalSystem>, bool> flag;

  size_t return_value = 0;

  siconos::graphs::InteractionsGraph::VIterator vi, viend;
  for (std::tie(vi, viend) = indexSet.vertices(); vi != viend; ++vi) {
    if (indexSet.properties(*vi).source) {
      if (flag.find(indexSet.properties(*vi).source) == flag.end()) {
        flag[indexSet.properties(*vi).source] = true;
        return_value++;
      }
    }
    if (indexSet.properties(*vi).target) {
      if (flag.find(indexSet.properties(*vi).target) == flag.end()) {
        flag[indexSet.properties(*vi).target] = true;
        return_value++;
      }
    }
  }

  siconos::graphs::InteractionsGraph::EIterator ei, eiend;

  for (std::tie(ei, eiend) = indexSet.edges(); ei != eiend; ++ei) {
    if (flag.find(indexSet.bundle(*ei)) == flag.end()) {
      flag[indexSet.bundle(*ei)] = true;
      return_value++;
    }
  }

  return return_value;
}
