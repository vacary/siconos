// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NonSmoothDynamicalSystem.hpp"

#include <utility>

#include "DynamicalSystem.hpp"
#include "Interaction.hpp"
#include "NonSmoothLaw.hpp"
#include "Relation.hpp"  // IWYU pragma: keep
#include "SiconosException.hpp"
#include "Tools.hpp"  // for enum_to_string

// #define DEBUG_NOCOLOR
// #define DEBUG_MESSAGES
// #define DEBUG_STDOUT
#include "siconos_debug.h"

namespace {

/** apply a function to all the interactions of the model, in the order of their insertion
 *  (order of the edges of the graph) */
template <typename Function>
void forEachInteraction(const siconos::graphs::ModelGraph& graph, Function&& function) {
  siconos::graphs::ModelGraph::EIterator ei, eiend;
  for (std::tie(ei, eiend) = graph.edges(); ei != eiend; ++ei) function(graph.bundle(*ei));
}

}  // namespace

//  constructor
siconos::modeling::NonSmoothDynamicalSystem::NonSmoothDynamicalSystem(double t0, double T)
    : _t0(t0), _T(T) {
  _dsGraph = std::make_shared<siconos::graphs::ModelGraph>();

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

void siconos::modeling::NonSmoothDynamicalSystem::clearChangeLogTo(size_t revision) {
  /* Important especially for simulations using an InteractionManager, e.g. mechanics_run.py:
   * the changelog would build up forever. */
  while (!_changeLog.empty() && _changeLogStart < revision) {
    _changeLog.pop_front();
    ++_changeLogStart;
  }
}

// === DynamicalSystems management ===

void siconos::modeling::NonSmoothDynamicalSystem::display() const {
  std::cout << " ===== Non Smooth Dynamical System display =====\n ";
  std::cout << "---> isBVP = " << _BVP << std::endl;
  _dsGraph->update_vertices_indices();
  _dsGraph->update_edges_indices();
  _dsGraph->display();
  if (!_changeLog.empty()) {
    std::cout << "---> last change :\n";
    _changeLog.back().display();
  }
  std::cout << "===================================================\n";
}

// === graph ===

const siconos::modeling::NonSmoothDynamicalSystem::Link&
siconos::modeling::NonSmoothDynamicalSystem::_link(
    const std::shared_ptr<Interaction>& inter) const {
  auto it = _links.find(inter.get());
  if (it == _links.end())
    THROW_EXCEPTION("NonSmoothDynamicalSystem: the interaction is not in the model.");
  return it->second;
}

const siconos::graphs::LinkProperties&
siconos::modeling::NonSmoothDynamicalSystem::linkProperties(
    std::shared_ptr<Interaction> inter) const {
  return _dsGraph->properties(_link(inter).edge);
}

size_t siconos::modeling::NonSmoothDynamicalSystem::linkRevision(
    std::shared_ptr<Interaction> inter) const {
  return _link(inter).revision;
}

void siconos::modeling::NonSmoothDynamicalSystem::_removeInteractionFromGraph(
    std::shared_ptr<Interaction> inter) {
  const auto source = linkProperties(inter).source;
  const auto target = linkProperties(inter).target;
  auto is_inter = [&](const siconos::graphs::ModelGraph::EDescriptor& ed) {
    return _dsGraph->bundle(ed) == inter;
  };
  _dsGraph->remove_out_edge_if(_dsGraph->descriptor(source), is_inter);
  if (source != target) _dsGraph->remove_out_edge_if(_dsGraph->descriptor(target), is_inter);
  _links.erase(inter.get());
  assert(_dsGraph->edges_number() == _links.size());
}

bool siconos::modeling::NonSmoothDynamicalSystem::hasInteraction(
    std::shared_ptr<siconos::modeling::Interaction> inter) const {
  return _links.count(inter.get()) > 0;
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
  if (!hasDynamicalSystem(ds))
    THROW_EXCEPTION(
        "NonSmoothDynamicalSystem::removeDynamicalSystem: the dynamical system is not in the "
        "model.");
  for (auto& inter : interactionsForDS(ds)) _removeInteractionFromGraph(inter);
  // the properties are stored by descriptor, which may be reused
  _dsGraph->eraseProperties(_dsGraph->descriptor(ds));
  _dsGraph->remove_vertex(ds);
  _changeLog.push_back(Change(ChangeType::rmDynamicalSystem, ds));
}

void siconos::modeling::NonSmoothDynamicalSystem::removeInteraction(
    std::shared_ptr<Interaction> inter) {
  _removeInteractionFromGraph(inter);
  _changeLog.push_back(Change(ChangeType::rmInteraction, inter));
}

void siconos::modeling::NonSmoothDynamicalSystem::link(std::shared_ptr<Interaction> inter,
                                                       std::shared_ptr<DynamicalSystem> ds1,
                                                       std::shared_ptr<DynamicalSystem> ds2) {
  _mIsLinear = (inter->relation()->isLinear() && _mIsLinear);

  // If the interaction is already in the graph remove it
  if (hasInteraction(inter)) _removeInteractionFromGraph(inter);

  if (!hasDynamicalSystem(ds1)) insertDynamicalSystem(ds1);
  if (ds2 && !hasDynamicalSystem(ds2)) insertDynamicalSystem(ds2);

  // Compute interaction dimension (sum of involved dynamical systems sizes)
  siconos::algebra::Index sumOfDSSizes = ds1->dimension();
  if (ds2) {
    sumOfDSSizes += ds2->dimension();
    inter->setHas2Bodies(true);
  }
  inter->setDSSizes(sumOfDSSizes);

  // Expected result : all interaction methods can be safely called after a call
  // to this function (whatever the simulation is, if it exists or not).
  const auto edge = _dsGraph->add_edge(_dsGraph->descriptor(ds1),
                                       _dsGraph->descriptor(ds2 ? ds2 : ds1), inter);
  auto& p = _dsGraph->properties(edge);
  p.source = ds1;
  p.source_pos = 0;
  p.target = ds2 ? ds2 : ds1;  // self loop if there is only one ds
  p.target_pos = ds2 ? ds1->dimension() : 0;
  inter->initialize_read_access_to_ds_variables(*p.source, *p.target);

  _changeLog.push_back(Change(ChangeType::addInteraction, inter));
  _links[inter.get()] = Link{edge, revision()};
  assert(_dsGraph->edges_number() == _links.size());
};

void siconos::modeling::NonSmoothDynamicalSystem::clear() {
  _links.clear();
  _dsGraph = std::make_shared<siconos::graphs::ModelGraph>();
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
  // Temp FP : saveInOldVar was called for each osns and each osns call
  // swapInOldVar for all interactions in the nsds.
  // ==> let's do it only once, by the simu.
  forEachInteraction(*_dsGraph, [](auto& inter) { inter->swapInMemory(); });
}

struct siconos::modeling::NonSmoothDynamicalSystem::Memories {
  std::vector<std::vector<siconos::algebra::SiconosMemory>> systems;
  std::vector<siconos::modeling::Interaction::Memories> interactions;
};

std::shared_ptr<const siconos::modeling::NonSmoothDynamicalSystem::Memories>
siconos::modeling::NonSmoothDynamicalSystem::copyMemories() const {
  auto copy = std::make_shared<Memories>();
  for (auto& vi : *dynamicalSystems())
    copy->systems.push_back(dynamicalSystems()->bundle(vi)->copyMemories());
  forEachInteraction(*_dsGraph, [&copy](auto& inter) {
    copy->interactions.push_back(inter->copyMemories());
  });
  return copy;
}

void siconos::modeling::NonSmoothDynamicalSystem::restoreMemories(const Memories& copy) {
  std::size_t i = 0, j = 0;
  for (auto& vi : *dynamicalSystems())
    dynamicalSystems()->bundle(vi)->restoreMemories(copy.systems.at(i++));
  forEachInteraction(*_dsGraph,
                     [&](auto& inter) { inter->restoreMemories(copy.interactions.at(j++)); });
}

void siconos::modeling::NonSmoothDynamicalSystem::rollbackState() {
  for (auto& vi : *dynamicalSystems()) dynamicalSystems()->bundle(vi)->rollbackState();
  forEachInteraction(*_dsGraph, [](auto& inter) { inter->rollbackState(); });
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
  forEachInteraction(*_dsGraph, [&](auto& inter) {
    assert(inter->lowerLevelForInput() <= level);
    assert(inter->upperLevelForInput() >= level);
    inter->computeInput(time, level);
  });

  DEBUG_END("Nonsmoothdynamicalsystem::updateInput(...)\n");
}

void siconos::modeling::NonSmoothDynamicalSystem::updateOutput(
    double time, siconos::algebra::blocks::size_type level) {
  // To compute output(level) (ie with y[level]) for all Interactions.
  //  assert(level>=0);

  DEBUG_BEGIN("siconos::modeling::NonSmoothDynamicalSystem::updateOutput(...)\n");
  DEBUG_PRINTF("with level = %i\n", level);
  forEachInteraction(*_dsGraph, [&](auto& inter) {
    assert(inter->lowerLevelForOutput() <= level);
    assert(inter->upperLevelForOutput() >= level);
    inter->computeOutput(time, level);
  });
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

  forEachInteraction(*_dsGraph, [&](auto& inter) {
    assert(inter->lowerLevelForOutput() <= level_max);
    assert(inter->upperLevelForOutput() >= level_min);
    for (siconos::algebra::blocks::size_type level = level_min; level <= level_max; ++level)
      inter->computeOutput(time, level);
  });
}

void siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(double time) {
  DEBUG_BEGIN(
      "siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(double "
      "time)\n");
  forEachInteraction(*_dsGraph, [&](auto& inter) {
    inter->relation()->computeJach(time, *inter);
    inter->relation()->computeJacg(time, *inter);
  });
  DEBUG_END(
      "siconos::modeling::NonSmoothDynamicalSystem::computeInteractionJacobians(double "
      "time)\n");
}

void siconos::modeling::NonSmoothDynamicalSystem::visitDynamicalSystems(
    siconos::modeling::dynamical_systems::Visitor& visitor) {
  auto& dsg = *dynamicalSystems();
  siconos::graphs::ModelGraph::VIterator dsi, dsiend;
  std::tie(dsi, dsiend) = dsg.vertices();
  for (; dsi != dsiend; ++dsi) {
    dsg.bundle(*dsi)->accept(visitor);
  }
}

size_t siconos::modeling::NonSmoothDynamicalSystem::getNumberOfDS() const {
  return _dsGraph->size();
}

const std::shared_ptr<siconos::graphs::ModelGraph>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystems() const {
  return _dsGraph;
}

size_t siconos::modeling::NonSmoothDynamicalSystem::getNumberOfInteractions() const {
  return _links.size();
};

std::vector<std::shared_ptr<siconos::modeling::Interaction>>
siconos::modeling::NonSmoothDynamicalSystem::interactions() const {
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> result;
  result.reserve(_links.size());
  forEachInteraction(*_dsGraph, [&](auto& inter) { result.push_back(inter); });
  return result;
};

std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystemsVector() const {
  std::vector<std::shared_ptr<DynamicalSystem>> dynamicalSystemsVector;
  auto& dsg = *dynamicalSystems();
  siconos::graphs::ModelGraph::VIterator dsi, dsiend;
  std::tie(dsi, dsiend) = dsg.vertices();
  for (; dsi != dsiend; ++dsi) {
    dynamicalSystemsVector.push_back(dsg.bundle(*dsi));
  }

  return dynamicalSystemsVector;
}

// === names, searches ===

void siconos::modeling::NonSmoothDynamicalSystem::setName(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds, const std::string& name) {
  auto dsgv = _dsGraph->descriptor(ds);
  _dsGraph->name.insert(dsgv, name);
}

std::string siconos::modeling::NonSmoothDynamicalSystem::name(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const {
  auto dsgv = _dsGraph->descriptor(ds);
  return _dsGraph->name.hasKey(dsgv) ? _dsGraph->name.at(dsgv) : std::string{};
}

void siconos::modeling::NonSmoothDynamicalSystem::setName(
    std::shared_ptr<siconos::modeling::Interaction> inter, const std::string& name) {
  _link(inter);  // exception if it is not in the model
  _links[inter.get()].name = name;
}

std::string siconos::modeling::NonSmoothDynamicalSystem::name(
    std::shared_ptr<siconos::modeling::Interaction> inter) const {
  return _link(inter).name;
}

void siconos::modeling::NonSmoothDynamicalSystem::setControlProperty(
    std::shared_ptr<siconos::modeling::Interaction> inter, const bool isControlInteraction) {
  _dsGraph->properties(_link(inter).edge).forControl = isControlInteraction;
  _changeLog.push_back(Change(ChangeType::setControlProperty, inter));
}

siconos::algebra::Index siconos::modeling::NonSmoothDynamicalSystem::numberOfConstraints()
    const {
  siconos::algebra::Index size = 0;
  forEachInteraction(*_dsGraph, [&](auto& inter) { size += inter->nonSmoothLaw()->size(); });
  return size;
}

std::shared_ptr<siconos::modeling::DynamicalSystem>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystem(size_t requiredNumber) const {
  siconos::graphs::ModelGraph::VIterator vi, vdend;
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
  siconos::graphs::ModelGraph::VIterator vi, vdend;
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
  siconos::graphs::ModelGraph::VIterator vi, vdend;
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
  siconos::graphs::ModelGraph::EIterator ei, eiend;
  for (std::tie(ei, eiend) = _dsGraph->edges(); ei != eiend; ++ei)
    if (_dsGraph->bundle(*ei)->number() == requiredNumber) return _dsGraph->bundle(*ei);
  return nullptr;
}

std::shared_ptr<siconos::modeling::Interaction>
siconos::modeling::NonSmoothDynamicalSystem::interaction(const std::string& name) const {
  // an interaction without name is never found
  if (name.empty()) return nullptr;
  siconos::graphs::ModelGraph::EIterator ei, eiend;
  for (std::tie(ei, eiend) = _dsGraph->edges(); ei != eiend; ++ei)
    if (_links.at(_dsGraph->bundle(*ei).get()).name == name) return _dsGraph->bundle(*ei);
  return nullptr;
}

std::vector<std::shared_ptr<siconos::modeling::Interaction>>
siconos::modeling::NonSmoothDynamicalSystem::interactionsForDS(
    std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const {
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> result;
  if (!ds || !hasDynamicalSystem(ds)) return result;
  siconos::graphs::ModelGraph::OEIterator oei, oeiend;
  for (std::tie(oei, oeiend) = _dsGraph->out_edges(_dsGraph->descriptor(ds)); oei != oeiend;
       ++oei)
    // an interaction with one ds is a self loop, seen twice
    if (result.empty() || result.back() != _dsGraph->bundle(*oei))
      result.push_back(_dsGraph->bundle(*oei));
  return result;
}

std::vector<std::shared_ptr<siconos::modeling::Interaction>>
siconos::modeling::NonSmoothDynamicalSystem::interactionsForPairOfDS(
    std::shared_ptr<siconos::modeling::DynamicalSystem> dsA,
    std::shared_ptr<siconos::modeling::DynamicalSystem> dsB) const {
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> result;
  if (!dsA && !dsB) return result;
  forEachInteraction(*_dsGraph, [&](auto& inter) {
    const auto& ds1 = linkProperties(inter).source;
    const auto& ds2 = linkProperties(inter).target;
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
  });
  return result;
}

std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>>
siconos::modeling::NonSmoothDynamicalSystem::dynamicalSystemsForInteraction(
    std::shared_ptr<siconos::modeling::Interaction> inter) const {
  const auto& link = linkProperties(inter);
  std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>> result{link.source};
  if (link.target != link.source) result.push_back(link.target);
  return result;
}
