// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NonSmoothDynamicalSystem.hpp"

#include <unordered_set>

#include "DynamicalSystem.hpp"
#include "Interaction.hpp"
#include "NonSmoothLaw.hpp"
#include "Relation.hpp"  // IWYU pragma: keep
#include "SiconosException.hpp"
#include "SimulationGraphs.hpp"
#include "Tools.hpp"  // for enum_to_string

// #define DEBUG_NOCOLOR
// #define DEBUG_MESSAGES
// #define DEBUG_STDOUT
#include "siconos_debug.h"

//  constructor
siconos::modeling::NonSmoothDynamicalSystem::NonSmoothDynamicalSystem(double t0, double T)
    : _t0(t0), _T(T) {
  // === empty graphs ===
  _dsGraph = std::make_shared<siconos::graphs::DynamicalSystemsGraph>();
  _interactionsGraph = std::make_shared<siconos::graphs::InteractionsGraph>();
  _interactionsGraph->update_vertices_indices();
  _interactionsGraph->update_edges_indices();
  // we push a first element in the list to avoid acces to null when
  // we call --_changeLog.end();
  _changeLog.push_back(Change(ChangeType::clearTopology));
  DEBUG_EXPR(std::prev(_changeLog.end())->display());

  // see Simulation::initialize() for an explanation of why we
  // implement this changelog
};

siconos::modeling::NonSmoothDynamicalSystem::~NonSmoothDynamicalSystem() noexcept { clear(); }

// changelog
void siconos::modeling::NonSmoothDynamicalSystem::Change::display() const {
  std::cout << "Changes display   " << this << std::endl;
  auto changeval = siconos::tools::enum_to_string(typeOfChange);
  if (typeOfChange == ChangeType::addDynamicalSystem) {
    std::cout << "typeOfChange : " << changeval << " : addDynamicalSystem\n";
  } else if (typeOfChange == ChangeType::rmDynamicalSystem) {
    std::cout << "typeOfChange : " << changeval << " : rmDynamicalSystem\n";
  } else if (typeOfChange == ChangeType::addInteraction) {
    std::cout << "typeOfChange : " << changeval << " : addInteraction\n";
  } else if (typeOfChange == ChangeType::rmInteraction) {
    std::cout << "typeOfChange : " << changeval << " : rmInteraction\n";
  } else if (typeOfChange == ChangeType::clearTopology) {
    std::cout << "typeOfChange : " << changeval << " : clearTopology\n";
  }
}

void siconos::modeling::NonSmoothDynamicalSystem::clearChangeLogTo(
    const std::list<Change>::const_iterator& it) {
  /* Given an interator into the changelog list, clear everything that
   * comes before it. User must be careful calling this if he has two
   * simulations, but in the one-simulation case (currently 100% of
   * cases), calling this will prevent changelog from building up
   * forever. Important especially for simulations using an
   * InteractionManager, e.g. mechanics_run.py. */
  _changeLog.erase(_changeLog.begin(), it);
}

// === DynamicalSystems management ===

void siconos::modeling::NonSmoothDynamicalSystem::display() const {
  std::cout << " ===== Non Smooth Dynamical System display =====\n ";
  std::cout << "---> isBVP = " << _BVP << std::endl;
  _interactionsGraph->display();
  std::cout << "---> last change :\n";
  std::prev(_changeLog.end())->display();
  std::cout << "===================================================\n";
}

// === graphs ===

void siconos::modeling::NonSmoothDynamicalSystem::_insertInteraction(
    std::shared_ptr<siconos::modeling::Interaction> inter,
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds1,
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds2) {
  // This function must
  // - insert the interaction and the ds into the graphs
  // - update graph properties related to modeling (ds_vars ...)
  //
  // Expected result : all interaction methods can be safely called after a call
  // to this function (whatever the simulation is, if it exists or not).

  auto ds2_ = ds2;
  // _DSG is the hyper forest : (vertices : dynamical systems, edges :
  // Interactions)
  //
  // _interactionsGraph is the hyper graph : (vertices : Interactions, edges :
  // dynamical systems)
  assert(_dsGraph->edges_number() == _interactionsGraph->size());

  // _interactionsGraph = L(_DSG),  L is the line graph transformation
  // vector of the Interaction
  siconos::graphs::DynamicalSystemsGraph::VDescriptor dsgv1, dsgv2;
  dsgv1 = _dsGraph->add_vertex(ds1);

  if (ds2) {
    dsgv2 = _dsGraph->add_vertex(ds2);
  } else {
    dsgv2 = dsgv1;
    ds2_ = ds1;
  }

  // this may be a multi edges graph
  assert(!_dsGraph->is_edge(dsgv1, dsgv2, inter));
  assert(!_interactionsGraph->is_vertex(inter));
  siconos::graphs::InteractionsGraph::VDescriptor ig_new_ve;
  siconos::graphs::DynamicalSystemsGraph::EDescriptor new_ed;
  if (_hasInteractionEdges) {
    // edge of _dsGraph, vertex of _interactionsGraph and its edges to the interactions sharing
    // a ds
    std::tie(new_ed, ig_new_ve) = _dsGraph->add_edge(dsgv1, dsgv2, inter, *_interactionsGraph);
  } else {
    // edges of _interactionsGraph built on demand (buildInteractionEdges)
    new_ed = _dsGraph->add_edge(dsgv1, dsgv2, inter);
    ig_new_ve = _interactionsGraph->add_vertex(inter);
  }

  inter->initialize_read_access_to_ds_variables(*ds1, *ds2_);

  // add self branches in vertex properties
  // note : boost graph SEGFAULT on self branch removal
  // see https://svn.boost.org/trac/boost/ticket/4622
  _interactionsGraph->properties(ig_new_ve).source = ds1;
  _interactionsGraph->properties(ig_new_ve).source_pos = 0;

  if (!ds2)  // self loop in ds graph, source=target in interaction graph
  {
    _interactionsGraph->properties(ig_new_ve).target = ds1;
    _interactionsGraph->properties(ig_new_ve).target_pos = 0;
  } else {
    _interactionsGraph->properties(ig_new_ve).target = ds2;
    _interactionsGraph->properties(ig_new_ve).target_pos = ds1->dimension();
  }

  assert(_interactionsGraph->bundle(ig_new_ve) == inter);
  assert(_interactionsGraph->is_vertex(inter));
  assert(_dsGraph->is_edge(dsgv1, dsgv2, inter));
  assert(_dsGraph->edges_number() == _interactionsGraph->size());
}

namespace {

/* an edge is removed from the graph of the dynamical systems if the corresponding vertex is
   removed from the adjoint graph (interactions)
*/
struct VertexIsRemoved {
  VertexIsRemoved(std::shared_ptr<siconos::modeling::Interaction> I,
                  std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> sg,
                  std::shared_ptr<siconos::graphs::InteractionsGraph> asg)
      : _I(I), __DSG(sg), __IG(asg) {};
  bool operator()(siconos::graphs::DynamicalSystemsGraph::EDescriptor ed) {
    if (__IG->is_vertex(__DSG->bundle(ed))) {
      auto ivd = __IG->descriptor(__DSG->bundle(ed));

      if (__IG->bundle(ivd) == _I) {
        __IG->remove_vertex(__DSG->bundle(ed));

        assert(__IG->size() == __DSG->edges_number() - 1);

        return true;
      } else {
        return false;
      }
    } else {
      return true;
    }
  }
  std::shared_ptr<siconos::modeling::Interaction> _I{nullptr};
  std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> __DSG{nullptr};
  std::shared_ptr<siconos::graphs::InteractionsGraph> __IG{nullptr};
};

/* an edge is removed from the graph of the dynamical systems if the corresponding vertex is
   removed from the adjoint graph (interactions)
*/
struct VertexIsRemovedDS {
  VertexIsRemovedDS(std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
                    std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> sg,
                    std::shared_ptr<siconos::graphs::InteractionsGraph> asg)
      : _ds(ds), __DSG(sg), __IG(asg) {};
  bool operator()(siconos::graphs::DynamicalSystemsGraph::EDescriptor ed) {
    if (__IG->is_vertex(__DSG->bundle(ed))) {
      auto ivd = __IG->descriptor(__DSG->bundle(ed));

      if (__IG->properties(ivd).source == _ds || __IG->properties(ivd).target == _ds) {
        __IG->remove_vertex(__DSG->bundle(ed));

        assert(__IG->size() == __DSG->edges_number() - 1);

        return true;
      } else {
        return false;
      }
    } else {
      return true;
    }
  }
  std::shared_ptr<siconos::modeling::DynamicalSystem> _ds{nullptr};
  std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> __DSG{nullptr};
  std::shared_ptr<siconos::graphs::InteractionsGraph> __IG{nullptr};
};

}  // namespace

/* remove an interaction : remove edges (Interaction) from _DSG if
   corresponding vertices are removed from _interactionsGraph */
void siconos::modeling::NonSmoothDynamicalSystem::_removeInteractionFromGraphs(
    std::shared_ptr<siconos::modeling::Interaction> inter) {
  std::shared_ptr<siconos::modeling::DynamicalSystem> ds1 =
      _interactionsGraph->properties(_interactionsGraph->descriptor(inter)).source;
  std::shared_ptr<siconos::modeling::DynamicalSystem> ds2 =
      _interactionsGraph->properties(_interactionsGraph->descriptor(inter)).target;
  _dsGraph->remove_out_edge_if(_dsGraph->descriptor(ds1),
                               VertexIsRemoved(inter, _dsGraph, _interactionsGraph));
  if (ds1 != ds2)
    _dsGraph->remove_out_edge_if(_dsGraph->descriptor(ds2),
                                 VertexIsRemoved(inter, _dsGraph, _interactionsGraph));
}

/* remove a dynamical system : remove edges (DynamicalSystem) from _interactionsGraph if
   corresponding vertices are removed from _DSG */
void siconos::modeling::NonSmoothDynamicalSystem::_removeDynamicalSystemFromGraphs(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds) {
  _dsGraph->remove_edge_if(_dsGraph->descriptor(ds),
                           VertexIsRemovedDS(ds, _dsGraph, _interactionsGraph));

  // note: remove_vertex also calls clear_vertex and removes all in/out edges
  _dsGraph->remove_vertex(ds);
}

void siconos::modeling::NonSmoothDynamicalSystem::buildInteractionEdges() {
  if (_hasInteractionEdges) return;

  auto& DSG = *_dsGraph;
  auto& IG = *_interactionsGraph;
  // same edges, in the same order, as link() with the edges: the interactions are taken in
  // their insertion order (vertices of _interactionsGraph) and each one is joined to the
  // interactions inserted before it that share one of its dynamical systems, one edge per
  // shared ds
  std::unordered_set<const siconos::modeling::Interaction*> inserted;
  std::unordered_set<const siconos::modeling::Interaction*> joined;
  siconos::graphs::InteractionsGraph::VIterator vi, viend;
  for (std::tie(vi, viend) = IG.vertices(); vi != viend; ++vi) {
    auto inter = IG.bundle(*vi);
    auto& p = IG.properties(*vi);
    auto v1 = DSG.descriptor(p.source);
    auto v2 = DSG.descriptor(p.target);
    for (auto vdx : {v1, v2}) {
      joined.clear();
      siconos::graphs::DynamicalSystemsGraph::OEIterator oei, oeiend;
      for (std::tie(oei, oeiend) = DSG.out_edges(vdx); oei != oeiend; ++oei) {
        auto other = DSG.bundle(*oei);
        if (other == inter || !inserted.count(other.get()) || joined.count(other.get()))
          continue;
        joined.insert(other.get());
        IG.add_edge(*vi, IG.descriptor(other), DSG.bundle(vdx));
      }
      if (v1 == v2) break;
    }
    inserted.insert(inter.get());
  }
  _hasInteractionEdges = true;
}

void siconos::modeling::NonSmoothDynamicalSystem::updateGraphIndices() {
  _interactionsGraph->update_vertices_indices();
  _interactionsGraph->update_edges_indices();

  _dsGraph->update_vertices_indices();
  _dsGraph->update_edges_indices();
}

bool siconos::modeling::NonSmoothDynamicalSystem::hasInteraction(
    std::shared_ptr<siconos::modeling::Interaction> inter) const {
  return _interactionsGraph->is_vertex(inter);
}

bool siconos::modeling::NonSmoothDynamicalSystem::hasDynamicalSystem(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const {
  return _dsGraph->is_vertex(ds);
}

// === insertion, removal, links ===

void siconos::modeling::NonSmoothDynamicalSystem::insertDynamicalSystem(
    std::shared_ptr<DynamicalSystem> ds) {
  // some checks here ...
  if (!ds) {
    THROW_EXCEPTION(
        "siconos::modeling::NonSmoothDynamicalSystem::insertDynamicalSystem :: DS is nul");
  }

  // Do not insert the same ds several times : results in errors in initialisation process.
  if (!hasDynamicalSystem(ds)) {
    _dsGraph->add_vertex(ds);
    _changeLog.push_back(Change(ChangeType::addDynamicalSystem, ds));
    _mIsLinear = ((ds)->isLinear() && _mIsLinear);
  }
}

void siconos::modeling::NonSmoothDynamicalSystem::removeDynamicalSystem(
    std::shared_ptr<DynamicalSystem> ds) {
  assert(_dsGraph->edges_number() == _interactionsGraph->size() && "1");
  _removeDynamicalSystemFromGraphs(ds);
  assert(_dsGraph->edges_number() == _interactionsGraph->size() && "2");
  _changeLog.push_back(Change(ChangeType::rmDynamicalSystem, ds));
}

void siconos::modeling::NonSmoothDynamicalSystem::removeInteraction(
    std::shared_ptr<Interaction> inter) {
  assert(_dsGraph->edges_number() == _interactionsGraph->size());
  _removeInteractionFromGraphs(inter);
  assert(_dsGraph->edges_number() == _interactionsGraph->size());
  _changeLog.push_back(Change(ChangeType::rmInteraction, inter));
}

void siconos::modeling::NonSmoothDynamicalSystem::link(std::shared_ptr<Interaction> inter,
                                                       std::shared_ptr<DynamicalSystem> ds1,
                                                       std::shared_ptr<DynamicalSystem> ds2) {
  _mIsLinear = (inter->relation()->isLinear() && _mIsLinear);

  // If the interaction is already in the graph remove it
  if (hasInteraction(inter)) _removeInteractionFromGraphs(inter);

  // Compute interaction dimension (sum of involved dynamical systems sizes)
  siconos::algebra::Index sumOfDSSizes = ds1->dimension();
  if (ds2) {
    sumOfDSSizes += ds2->dimension();
    inter->setHas2Bodies(true);
  }
  inter->setDSSizes(sumOfDSSizes);

  _insertInteraction(inter, ds1, ds2);
  _changeLog.push_back(Change(ChangeType::addInteraction, inter));
};

void siconos::modeling::NonSmoothDynamicalSystem::clear() {
  _interactionsGraph.reset();
  _dsGraph.reset();
  _changeLog.push_back(Change(ChangeType::clearTopology));
}

void siconos::modeling::NonSmoothDynamicalSystem::resetNonSmoothPart(
    siconos::algebra::blocks::size_type level) {
  for (auto& vi : *dynamicalSystems()) {
    dynamicalSystems()->bundle(vi)->resetNonSmoothPart(level);
  }
}

void siconos::modeling::NonSmoothDynamicalSystem::swapInMemory() {
  // could be better to call bind method
  for (auto& vi : *dynamicalSystems()) {
    dynamicalSystems()->bundle(vi)->swapInMemory();
  }
}
void siconos::modeling::NonSmoothDynamicalSystem::pushInteractionsInMemory() {
  // Save Interactions state into Memory.

  if (_interactionsGraph->size() > 0) {
    // Temp FP : saveInOldVar was called for each osns and each osns call
    // swapInOldVar for all interactions in the nsds.
    // ==> let's do it only once, by the simu.

    siconos::graphs::InteractionsGraph::VIterator ui, uiend;
    auto indexSet0 = _interactionsGraph;
    for (std::tie(ui, uiend) = indexSet0->vertices(); ui != uiend; ++ui) {
      indexSet0->bundle(*ui)->swapInMemory();
    }
  }
}
void siconos::modeling::NonSmoothDynamicalSystem::updateDSPlugins(double time) {
  // could be better to call bind method
  for (auto& vi : *dynamicalSystems()) {
    dynamicalSystems()->bundle(vi)->updatePlugins(time);
  }
}
void siconos::modeling::NonSmoothDynamicalSystem::updateInput(
    double time, siconos::algebra::blocks::size_type level) {
  DEBUG_BEGIN("Nonsmoothdynamicalsystem::updateInput(...)\n");
  DEBUG_PRINTF("with level = %i\n", level);

  // To compute input(level) (ie with lambda[level]) for all Interactions.
  //  assert(level>=0);

  // Set dynamical systems non-smooth part to zero.
  resetNonSmoothPart(level);

  // We compute input using lambda(level).
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  std::shared_ptr<siconos::modeling::Interaction> inter;
  auto indexSet0 = _interactionsGraph;
  for (std::tie(ui, uiend) = indexSet0->vertices(); ui != uiend; ++ui) {
    inter = indexSet0->bundle(*ui);
    assert(inter->lowerLevelForInput() <= level);
    assert(inter->upperLevelForInput() >= level);
    inter->computeInput(time, level);
  }

  DEBUG_END("Nonsmoothdynamicalsystem::updateInput(...)\n");
}

void siconos::modeling::NonSmoothDynamicalSystem::updateOutput(
    double time, siconos::algebra::blocks::size_type level) {
  // To compute output(level) (ie with y[level]) for all Interactions.
  //  assert(level>=0);

  DEBUG_BEGIN("siconos::modeling::NonSmoothDynamicalSystem::updateOutput(...)\n");
  DEBUG_PRINTF("with level = %i\n", level);
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  std::shared_ptr<siconos::modeling::Interaction> inter;
  auto indexSet0 = _interactionsGraph;
  for (std::tie(ui, uiend) = indexSet0->vertices(); ui != uiend; ++ui) {
    inter = indexSet0->bundle(*ui);
    assert(inter->lowerLevelForOutput() <= level);
    assert(inter->upperLevelForOutput() >= level);
    inter->computeOutput(time, level);
  }
  DEBUG_END(
      "siconos::modeling::NonSmoothDynamicalSystem::updateOutput(siconos::algebra::blocks::"
      "size_type "
      "level)\n");
}

void siconos::modeling::NonSmoothDynamicalSystem::updateOutput(
    double time, siconos::algebra::blocks::size_type level_min,
    siconos::algebra::blocks::size_type level_max) {
  // To compute output(level) (ie with y[level]) for all Interactions in I0
  // and for a range of levels in a single pass through I0.
  //  assert(level>=0);

  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  std::shared_ptr<siconos::modeling::Interaction> inter;
  auto indexSet0 = _interactionsGraph;
  for (std::tie(ui, uiend) = indexSet0->vertices(); ui != uiend; ++ui) {
    inter = indexSet0->bundle(*ui);
    assert(inter->lowerLevelForOutput() <= level_max);
    assert(inter->upperLevelForOutput() >= level_min);
    for (siconos::algebra::blocks::size_type level = level_min; level <= level_max; ++level)
      inter->computeOutput(time, level);
  }
}

void siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(double time) {
  DEBUG_BEGIN(
      "siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(double "
      "time)\n");
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  std::shared_ptr<siconos::modeling::Interaction> inter;
  auto indexSet0 = _interactionsGraph;
  for (std::tie(ui, uiend) = indexSet0->vertices(); ui != uiend; ++ui) {
    inter = indexSet0->bundle(*ui);
    inter->relation()->computeJach(time, *inter);
    inter->relation()->computeJacg(time, *inter);
  }
  DEBUG_END(
      "siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(double "
      "time)\n");
}

void siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(
    double time, siconos::graphs::InteractionsGraph& indexSet) {
  DEBUG_BEGIN(
      "siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(double "
      "time)\n");
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  std::shared_ptr<siconos::modeling::Interaction> inter;
  for (std::tie(ui, uiend) = indexSet.vertices(); ui != uiend; ++ui) {
    inter = indexSet.bundle(*ui);
    inter->relation()->computeJach(time, *inter);
    inter->relation()->computeJacg(time, *inter);
  }
  DEBUG_END(
      "siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(double "
      "time)\n");
}

void siconos::modeling::NonSmoothDynamicalSystem::visitDynamicalSystems(
    siconos::modeling::dynamical_systems::Visitor& visitor) {
  auto& dsg = *dynamicalSystems();
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsiend;
  std::tie(dsi, dsiend) = dsg.vertices();
  for (; dsi != dsiend; ++dsi) {
    dsg.bundle(*dsi)->accept(visitor);
  }
}

size_t siconos::modeling::NonSmoothDynamicalSystem::getNumberOfDS() const {
  return _dsGraph->size();
}

const std::shared_ptr<siconos::graphs::DynamicalSystemsGraph>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystems() const {
  return _dsGraph;
}

siconos::graphs::InteractionsGraph::size_type
siconos::modeling::NonSmoothDynamicalSystem::getNumberOfInteractions() const {
  return _interactionsGraph->size();
};

const std::shared_ptr<siconos::graphs::InteractionsGraph>
siconos::modeling::NonSmoothDynamicalSystem::interactions() const {
  return _interactionsGraph;
};

std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystemsVector() const {
  std::vector<std::shared_ptr<DynamicalSystem>> dynamicalSystemsVector;
  auto& dsg = *dynamicalSystems();
  siconos::graphs::DynamicalSystemsGraph::VIterator dsi, dsiend;
  std::tie(dsi, dsiend) = dsg.vertices();
  for (; dsi != dsiend; ++dsi) {
    dynamicalSystemsVector.push_back(dsg.bundle(*dsi));
  }

  return dynamicalSystemsVector;
}
std::vector<std::shared_ptr<siconos::modeling::Interaction>>
siconos::modeling::NonSmoothDynamicalSystem::InteractionsVector() const {
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> interactionsVector;
  auto indexSet0 = _interactionsGraph;
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  for (std::tie(ui, uiend) = indexSet0->vertices(); ui != uiend; ++ui) {
    interactionsVector.push_back(indexSet0->bundle(*ui));
  }

  return interactionsVector;
}

// === names, searches ===

void siconos::modeling::NonSmoothDynamicalSystem::setName(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds, const std::string& name) {
  auto dsgv = _dsGraph->descriptor(ds);
  _dsGraph->name.insert(dsgv, name);
}

std::string siconos::modeling::NonSmoothDynamicalSystem::name(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds) {
  auto dsgv = _dsGraph->descriptor(ds);
  return _dsGraph->name.hasKey(dsgv) ? _dsGraph->name.at(dsgv) : std::string{};
}

void siconos::modeling::NonSmoothDynamicalSystem::setName(
    std::shared_ptr<siconos::modeling::Interaction> inter, const std::string& name) {
  auto igv = _interactionsGraph->descriptor(inter);
  _interactionsGraph->name.insert(igv, name);
}

std::string siconos::modeling::NonSmoothDynamicalSystem::name(
    std::shared_ptr<siconos::modeling::Interaction> inter) {
  auto igv = _interactionsGraph->descriptor(inter);
  return _interactionsGraph->name.hasKey(igv) ? _interactionsGraph->name.at(igv)
                                              : std::string{};
}

void siconos::modeling::NonSmoothDynamicalSystem::setControlProperty(
    std::shared_ptr<siconos::modeling::Interaction> inter, const bool isControlInteraction) {
  auto ivd = _interactionsGraph->descriptor(inter);
  auto dvd = _dsGraph->descriptor(_interactionsGraph->properties(ivd).target);
  std::shared_ptr<siconos::modeling::Interaction> interG;
  siconos::graphs::DynamicalSystemsGraph::OEIterator oei, oeiend;
  for (std::tie(oei, oeiend) = _dsGraph->out_edges(dvd); oei != oeiend; ++oei) {
    interG = _dsGraph->bundle(*oei);
    if (inter == interG) {
      _dsGraph->properties(*oei).forControl = isControlInteraction;
      break;
    }
  }
  _interactionsGraph->properties(ivd).forControl = isControlInteraction;
}

siconos::algebra::Index siconos::modeling::NonSmoothDynamicalSystem::numberOfConstraints()
    const {
  siconos::algebra::Index size = 0;
  if (!_interactionsGraph) return size;
  siconos::graphs::InteractionsGraph::VIterator vi, viend;
  for (std::tie(vi, viend) = _interactionsGraph->vertices(); vi != viend; ++vi)
    size += _interactionsGraph->bundle(*vi)->nonSmoothLaw()->size();
  return size;
}

std::shared_ptr<siconos::modeling::DynamicalSystem>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystem(size_t requiredNumber) const {
  siconos::graphs::DynamicalSystemsGraph::VIterator vi, vdend;
  std::shared_ptr<siconos::modeling::DynamicalSystem> ds;
  size_t currentNumber;
  for (std::tie(vi, vdend) = _dsGraph->vertices(); vi != vdend; ++vi) {
    ds = _dsGraph->bundle(*vi);
    currentNumber = ds->number();
    if (currentNumber == requiredNumber) return ds;
  }

  THROW_EXCEPTION(
      "siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystem(n) ds not found.");

  return ds;
}

void siconos::modeling::NonSmoothDynamicalSystem::displayDynamicalSystems() const {
  siconos::graphs::DynamicalSystemsGraph::VIterator vi, vdend;
  std::shared_ptr<siconos::modeling::DynamicalSystem> ds;
  size_t currentNumber;
  for (std::tie(vi, vdend) = _dsGraph->vertices(); vi != vdend; ++vi) {
    ds = _dsGraph->bundle(*vi);
    currentNumber = ds->number();
    std::cout << "Dynamical system number : " << currentNumber << std::endl;
    ds->display();
  }
}

std::shared_ptr<siconos::modeling::DynamicalSystem>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystem(const std::string& name) const {
  siconos::graphs::DynamicalSystemsGraph::VIterator vi, vdend;
  for (std::tie(vi, vdend) = _dsGraph->vertices(); vi != vdend; ++vi) {
    if (_dsGraph->name.hasKey(*vi) && name == _dsGraph->name.at(*vi))
      return _dsGraph->bundle(*vi);
  }

  THROW_EXCEPTION(
      "siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystem(name) ds not found.");

  return std::shared_ptr<siconos::modeling::DynamicalSystem>();
}

std::shared_ptr<siconos::modeling::Interaction>
siconos::modeling::NonSmoothDynamicalSystem::interaction(size_t requiredNumber) const {
  siconos::graphs::InteractionsGraph::VIterator vi, vdend;
  std::shared_ptr<siconos::modeling::Interaction> inter;
  size_t currentNumber;
  for (std::tie(vi, vdend) = _interactionsGraph->vertices(); vi != vdend; ++vi) {
    inter = _interactionsGraph->bundle(*vi);
    currentNumber = inter->number();
    if (currentNumber == requiredNumber) return inter;
  }

  return inter;
}

std::shared_ptr<siconos::modeling::Interaction>
siconos::modeling::NonSmoothDynamicalSystem::interaction(const std::string& name) const {
  siconos::graphs::DynamicalSystemsGraph::VIterator vi, vdend;
  for (std::tie(vi, vdend) = _interactionsGraph->vertices(); vi != vdend; ++vi) {
    if (_interactionsGraph->name.hasKey(*vi) && name == _interactionsGraph->name.at(*vi))
      return _interactionsGraph->bundle(*vi);
  }

  return std::shared_ptr<siconos::modeling::Interaction>();
}

std::vector<std::shared_ptr<siconos::modeling::Interaction>>
siconos::modeling::NonSmoothDynamicalSystem::interactionsForDS(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const {
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  std::shared_ptr<siconos::modeling::Interaction> inter;
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> result;
  if (!ds) return result;
  for (std::tie(ui, uiend) = _interactionsGraph->vertices(); ui != uiend; ++ui) {
    inter = _interactionsGraph->bundle(*ui);
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds1 =
        _interactionsGraph->properties(_interactionsGraph->descriptor(inter)).source;
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds2 =
        _interactionsGraph->properties(_interactionsGraph->descriptor(inter)).target;
    if (ds == ds1 || ds == ds2) result.push_back(inter);
  }
  return result;
}

std::vector<std::shared_ptr<siconos::modeling::Interaction>>
siconos::modeling::NonSmoothDynamicalSystem::interactionsForPairOfDS(
    std::shared_ptr<siconos::modeling::DynamicalSystem> dsA,
    std::shared_ptr<siconos::modeling::DynamicalSystem> dsB) const {
  siconos::graphs::InteractionsGraph::VIterator ui, uiend;
  std::shared_ptr<siconos::modeling::Interaction> inter;
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> result;
  if (!dsA && !dsB) return result;
  for (std::tie(ui, uiend) = _interactionsGraph->vertices(); ui != uiend; ++ui) {
    inter = _interactionsGraph->bundle(*ui);
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds1 =
        _interactionsGraph->properties(_interactionsGraph->descriptor(inter)).source;
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds2 =
        _interactionsGraph->properties(_interactionsGraph->descriptor(inter)).target;
    int found = 0;
    if (dsA == ds1)
      found = 1;
    else if (dsA == ds2)
      found = 2;
    if (found == 2 && dsB != ds1)
      found = 0;
    else if (found == 1 && dsB == ds2)
      found = 0;
    if (found) result.push_back(inter);
  }
  return result;
}

std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystemsForInteraction(
    std::shared_ptr<siconos::modeling::Interaction> inter) const {
  std::shared_ptr<siconos::modeling::DynamicalSystem> ds1 =
      _interactionsGraph->properties(_interactionsGraph->descriptor(inter)).source;
  std::shared_ptr<siconos::modeling::DynamicalSystem> ds2 =
      _interactionsGraph->properties(_interactionsGraph->descriptor(inter)).target;
  std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>> result;
  if (ds1) result.push_back(ds1);
  if (ds2 && ds1 != ds2) result.push_back(ds2);
  return result;
}
