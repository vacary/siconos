// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "Topology.hpp"

#include <map>
#include <unordered_set>
#include <utility>

#include "NonSmoothDynamicalSystem.hpp"
#include "SiconosException.hpp"

using siconos::graphs::DynamicalSystemsGraph;
using siconos::graphs::InteractionsGraph;
using siconos::modeling::DynamicalSystem;
using siconos::modeling::Interaction;
using siconos::modeling::NonSmoothDynamicalSystem;

namespace {

/** remove an interaction from a graph of interactions, with its optional properties (stored
 *  by descriptor, which may be reused) */
void eraseInteraction(InteractionsGraph& graph, const std::shared_ptr<Interaction>& inter) {
  const auto vd = graph.descriptor(inter);
  InteractionsGraph::OEIterator oei, oeiend;
  for (std::tie(oei, oeiend) = graph.out_edges(vd); oei != oeiend; ++oei)
    graph.eraseProperties(*oei);
  graph.eraseProperties(vd);
  graph.remove_vertex(inter);
}

/** objects of a list that are still in the graph, once each, in the order of the list */
template <typename Graph, typename T>
std::vector<std::shared_ptr<T>> takeVertices(const Graph& graph,
                                             std::vector<std::shared_ptr<T>>& list) {
  std::vector<std::shared_ptr<T>> result;
  std::unordered_set<const T*> seen;
  for (auto& object : list)
    if (graph.is_vertex(object) && seen.insert(object.get()).second) result.push_back(object);
  list.clear();
  return result;
}

template <typename Graph>
std::vector<typename Graph::vertex_t> vertexList(const Graph& graph) {
  std::vector<typename Graph::vertex_t> result;
  result.reserve(graph.size());
  typename Graph::VIterator vi, viend;
  for (std::tie(vi, viend) = graph.vertices(); vi != viend; ++vi)
    result.push_back(graph.bundle(*vi));
  return result;
}

}  // namespace

siconos::simulation::Topology::Topology()
    : _dsGraph{std::make_shared<DynamicalSystemsGraph>()},
      _indexSets{std::make_shared<InteractionsGraph>()} {}

siconos::simulation::Topology::Topology(std::shared_ptr<NonSmoothDynamicalSystem> model)
    : Topology() {
  setModel(std::move(model));
}

void siconos::simulation::Topology::setModel(std::shared_ptr<NonSmoothDynamicalSystem> model) {
  _indexSets.resize(1);
  if (model != _model) {
    clearGraphs();
    _model = std::move(model);
    _revision = 0;
  }
  sync();
  _newDynamicalSystems = vertexList(*_dsGraph);
  _newInteractions = vertexList(*_indexSets[0]);
  _indexSetsOutdated = true;
  _hasChanged = true;
}

// === synchronization with the model ===

void siconos::simulation::Topology::sync() {
  if (!_model || _revision == _model->revision()) return;
  if (_revision < _model->changeLogStart())
    compareWithModel();
  else
    replayChanges();
  _revision = _model->revision();

  _dsGraph->update_vertices_indices();
  _dsGraph->update_edges_indices();
  _indexSets[0]->update_vertices_indices();
  _indexSets[0]->update_edges_indices();
}

void siconos::simulation::Topology::replayChanges() {
  using ChangeType = NonSmoothDynamicalSystem::ChangeType;
  const auto& log = _model->changeLog();
  const auto start = _model->changeLogStart();
  for (auto k = _revision - start; k < log.size(); ++k) {
    const auto& change = log[k];
    switch (change.typeOfChange) {
      case ChangeType::addDynamicalSystem:
        // nothing if it has been removed since
        if (_model->hasDynamicalSystem(change.ds)) insertDynamicalSystem(change.ds);
        break;
      case ChangeType::rmDynamicalSystem:
        if (_dsGraph->is_vertex(change.ds)) removeDynamicalSystem(change.ds);
        break;
      case ChangeType::addInteraction:
        if (_model->hasInteraction(change.i) &&
            _model->linkRevision(change.i) == start + k + 1)
          insertInteraction(change.i);
        else if (_indexSets[0]->is_vertex(change.i))
          // removed or linked again since: only its last link matters, but the former one,
          // replaced by this change, must not remain
          removeInteraction(change.i);
        break;
      case ChangeType::rmInteraction:
        if (_indexSets[0]->is_vertex(change.i)) removeInteraction(change.i);
        break;
      case ChangeType::setControlProperty:
        if (_model->hasInteraction(change.i) && _indexSets[0]->is_vertex(change.i)) {
          auto& I0 = *_indexSets[0];
          auto& p = I0.properties(I0.descriptor(change.i));
          p.forControl = _model->linkProperties(change.i).forControl;
          DynamicalSystemsGraph::OEIterator oei, oeiend;
          for (std::tie(oei, oeiend) = _dsGraph->out_edges(_dsGraph->descriptor(p.target));
               oei != oeiend; ++oei)
            if (_dsGraph->bundle(*oei) == change.i)
              _dsGraph->properties(*oei).forControl = p.forControl;
        }
        break;
      case ChangeType::clearTopology:
        clearGraphs();
        break;
    }
  }
}

void siconos::simulation::Topology::compareWithModel() {
  // removed or linked again since the last sync
  for (auto& inter : vertexList(*_indexSets[0]))
    if (!_model->hasInteraction(inter) || _model->linkRevision(inter) > _revision) {
      removeInteraction(inter);
      deactivate(inter);
      _indexSetsOutdated = true;
    }
  for (auto& ds : vertexList(*_dsGraph))
    if (!_model->hasDynamicalSystem(ds)) removeDynamicalSystem(ds);
  // new
  for (auto& ds : _model->dynamicalSystemsVector()) insertDynamicalSystem(ds);
  for (auto& inter : _model->interactions()) {
    if (!_indexSets[0]->is_vertex(inter)) {
      insertInteraction(inter);
    } else {
      // the changes of the control property are not in the log any more
      auto& I0 = *_indexSets[0];
      I0.properties(I0.descriptor(inter)).forControl =
          _model->linkProperties(inter).forControl;
    }
  }
  DynamicalSystemsGraph::EIterator ei, eiend;
  for (std::tie(ei, eiend) = _dsGraph->edges(); ei != eiend; ++ei)
    _dsGraph->properties(*ei).forControl =
        _model->linkProperties(_dsGraph->bundle(*ei)).forControl;
}

void siconos::simulation::Topology::insertDynamicalSystem(
    std::shared_ptr<DynamicalSystem> ds) {
  if (_dsGraph->is_vertex(ds)) return;
  _dsGraph->add_vertex(ds);
  _newDynamicalSystems.push_back(ds);
  _hasChanged = true;
}

void siconos::simulation::Topology::insertInteraction(std::shared_ptr<Interaction> inter) {
  auto& I0 = *_indexSets[0];
  if (I0.is_vertex(inter)) removeInteraction(inter);
  // its properties in the other levels are those of the previous link
  deactivate(inter);

  const auto& link = _model->linkProperties(inter);
  const auto v1 = _dsGraph->descriptor(link.source);
  const auto v2 = _dsGraph->descriptor(link.target);
  DynamicalSystemsGraph::EDescriptor ed;
  InteractionsGraph::VDescriptor vd;
  if (_hasInteractionEdges) {
    // edge of the graph of the ds, vertex of I0 and its edges to the interactions sharing a ds
    std::tie(ed, vd) = _dsGraph->add_edge(v1, v2, inter, I0);
  } else {
    ed = _dsGraph->add_edge(v1, v2, inter);
    vd = I0.add_vertex(inter);
  }
  _dsGraph->properties(ed).forControl = link.forControl;

  // the ds are in the properties of the vertex: no self branch in I0
  // note : boost graph SEGFAULT on self branch removal
  // see https://svn.boost.org/trac/boost/ticket/4622
  auto& p = I0.properties(vd);
  p.source = link.source;
  p.source_pos = link.source_pos;
  p.target = link.target;
  p.target_pos = link.target_pos;
  p.forControl = link.forControl;

  assert(_dsGraph->edges_number() == I0.size());
  _newInteractions.push_back(inter);
  _indexSetsOutdated = true;
  _hasChanged = true;
}

void siconos::simulation::Topology::removeInteraction(std::shared_ptr<Interaction> inter) {
  auto& I0 = *_indexSets[0];
  const auto source = I0.properties(I0.descriptor(inter)).source;
  const auto target = I0.properties(I0.descriptor(inter)).target;
  eraseInteraction(I0, inter);
  auto is_inter = [&](const DynamicalSystemsGraph::EDescriptor& ed) {
    return _dsGraph->bundle(ed) == inter;
  };
  _dsGraph->remove_out_edge_if(_dsGraph->descriptor(source), is_inter);
  if (source != target) _dsGraph->remove_out_edge_if(_dsGraph->descriptor(target), is_inter);
  assert(_dsGraph->edges_number() == I0.size());
  _hasChanged = true;
}

void siconos::simulation::Topology::deactivate(std::shared_ptr<Interaction> inter) {
  for (size_type i = 1; i < _indexSets.size(); ++i)
    if (_indexSets[i] && _indexSets[i]->is_vertex(inter)) {
      eraseInteraction(*_indexSets[i], inter);
      _indexSets[i]->update_vertices_indices();
      _indexSets[i]->update_edges_indices();
    }
}

void siconos::simulation::Topology::removeDynamicalSystem(
    std::shared_ptr<DynamicalSystem> ds) {
  const auto vd = _dsGraph->descriptor(ds);
  std::vector<std::shared_ptr<Interaction>> linked;
  DynamicalSystemsGraph::OEIterator oei, oeiend;
  for (std::tie(oei, oeiend) = _dsGraph->out_edges(vd); oei != oeiend; ++oei)
    // an interaction with one ds is a self loop, seen twice
    if (linked.empty() || linked.back() != _dsGraph->bundle(*oei))
      linked.push_back(_dsGraph->bundle(*oei));
  for (auto& inter : linked) {
    if (!_indexSets[0]->is_vertex(inter)) continue;
    removeInteraction(inter);
    deactivate(inter);
  }
  _dsGraph->eraseProperties(vd);
  _dsGraph->remove_vertex(ds);
  _indexSetsOutdated = true;
  _hasChanged = true;
}

void siconos::simulation::Topology::clearGraphs() {
  // one by one: the graphs remain valid for those who have a pointer to them
  for (auto& ds : vertexList(*_dsGraph)) removeDynamicalSystem(ds);
  assert(_indexSets[0]->size() == 0);
}

std::vector<std::shared_ptr<DynamicalSystem>>
siconos::simulation::Topology::takeNewDynamicalSystems() {
  return takeVertices(*_dsGraph, _newDynamicalSystems);
}

std::vector<std::shared_ptr<Interaction>>
siconos::simulation::Topology::takeNewInteractions() {
  return takeVertices(*_indexSets[0], _newInteractions);
}

bool siconos::simulation::Topology::takeIndexSetsOutdated() {
  return std::exchange(_indexSetsOutdated, false);
}

// === graphs of level 0 ===

std::shared_ptr<DynamicalSystemsGraph> siconos::simulation::Topology::dSG(size_t num) const {
  if (num > 0) THROW_EXCEPTION("Topology::dSG: only the level 0 exists.");
  return _dsGraph;
}

void siconos::simulation::Topology::setOSI(
    std::shared_ptr<DynamicalSystem> ds,
    std::shared_ptr<siconos::integrators::OneStepIntegrator> osi) {
  if (!_dsGraph->is_vertex(ds))
    THROW_EXCEPTION(
        "Topology::setOSI: the dynamical system is not in the simulated "
        "NonSmoothDynamicalSystem (see insertDynamicalSystem).");
  _dsGraph->properties(_dsGraph->descriptor(ds)).osi_ = osi;
}

void siconos::simulation::Topology::buildInteractionEdges() {
  if (_hasInteractionEdges) return;
  for (size_type i = 1; i < _indexSets.size(); ++i)
    if (_indexSets[i] && _indexSets[i]->size() > 0)
      THROW_EXCEPTION(
          "Topology::buildInteractionEdges: the index sets of level > 0 must be "
          "empty");

  auto& DSG = *_dsGraph;
  auto& I0 = *_indexSets[0];
  // same edges, in the same order, as insertInteraction() with the edges: the interactions are
  // taken in their insertion order (vertices of I0) and each one is joined to the interactions
  // inserted before it that share one of its dynamical systems, one edge per shared ds
  std::unordered_set<const Interaction*> inserted;
  std::unordered_set<const Interaction*> joined;
  InteractionsGraph::VIterator vi, viend;
  for (std::tie(vi, viend) = I0.vertices(); vi != viend; ++vi) {
    auto inter = I0.bundle(*vi);
    auto& p = I0.properties(*vi);
    auto v1 = DSG.descriptor(p.source);
    auto v2 = DSG.descriptor(p.target);
    for (auto vdx : {v1, v2}) {
      joined.clear();
      DynamicalSystemsGraph::OEIterator oei, oeiend;
      for (std::tie(oei, oeiend) = DSG.out_edges(vdx); oei != oeiend; ++oei) {
        auto other = DSG.bundle(*oei);
        if (other == inter || !inserted.count(other.get()) || joined.count(other.get()))
          continue;
        joined.insert(other.get());
        I0.add_edge(*vi, I0.descriptor(other), DSG.bundle(vdx));
      }
      if (v1 == v2) break;
    }
    inserted.insert(inter.get());
  }
  _hasInteractionEdges = true;
}

// === index sets ===

siconos::simulation::Topology::InteractionsGraphPtr siconos::simulation::Topology::indexSet(
    size_type num) const {
  if (num >= _indexSets.size()) THROW_EXCEPTION("Topology::indexSet: indexSet does not exist");
  return _indexSets[num];
}

size_t siconos::simulation::Topology::indexSetSize(size_type num) const {
  return indexSet(num)->size();
}

void siconos::simulation::Topology::indexSetsResize(size_type newSize) {
  if (newSize < 1) THROW_EXCEPTION("Topology::indexSetsResize: I0 cannot be removed.");
  _indexSets.resize(newSize);
}

void siconos::simulation::Topology::resetIndexSetPtr(size_type num) {
  if (num < 1 || num >= _indexSets.size())
    THROW_EXCEPTION("Topology::resetIndexSetPtr: no index set of level > 0 at this level");
  auto set = std::make_shared<InteractionsGraph>();
  set->properties().symmetric = _symmetric;
  set->update_vertices_indices();
  set->update_edges_indices();
  _indexSets[num] = std::move(set);
}

void siconos::simulation::Topology::setProperties() {
  _dsGraph->update_vertices_indices();
  _dsGraph->update_edges_indices();
  for (size_type i = 0; i < _indexSets.size(); ++i) {
    if (i > 0) _indexSets[i]->properties().symmetric = _symmetric;
    _indexSets[i]->update_vertices_indices();
    _indexSets[i]->update_edges_indices();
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
