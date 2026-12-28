// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "NonSmoothDynamicalSystemTest.hpp"

#include <array>
#include <map>
#include <random>
#include <vector>

#include "Interaction.hpp"
#include "LagrangianLinearTIR.hpp"
#include "NewtonImpactNSL.hpp"
#include "SiconosMatrix.hpp"
#include "SiconosVector.hpp"
#include "StorageTools.hpp"
#include "Topology.hpp"

#define CPPUNIT_ASSERT_NOT_EQUAL(message, alpha, omega) \
  if ((alpha) == (omega)) CPPUNIT_FAIL(message);

// test suite registration
CPPUNIT_TEST_SUITE_REGISTRATION(NonSmoothDynamicalSystemTest);

void NonSmoothDynamicalSystemTest::setUp() {}

void NonSmoothDynamicalSystemTest::tearDown() {}

// insertDynamicalSystem
void NonSmoothDynamicalSystemTest::testinsertDynamicalSystem() {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(1., 10.);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(" test ndsn build: ", nsds->currentTime() == 1., true);

  siconos::algebra::SiconosVector3 q0, v0;

  auto ds =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);
  ds->setNumber(23);

  try {
    std::shared_ptr<siconos::modeling::DynamicalSystem> dsnull;
    nsds->insertDynamicalSystem(dsnull);
  } catch (const siconos::exception& e) {
    /*  Pass */
    std::cout << "testinsertDynamicalSystemNull: success!" << std::endl;
  } catch (const std::exception& e) {
    std::cout << "testinsertDynamicalSystemNull:" << e.what() << std::endl;
    CPPUNIT_FAIL("testinsertDynamicalSystemNull: unexpected exception ");
  }

  nsds->insertDynamicalSystem(ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testinsertDynamicalSystemA: ", nsds->getNumberOfDS() == 1,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertDynamicalSystemB: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertDynamicalSystemC: ", nsds->dynamicalSystem(23)->number() == 23, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertDynamicalSystemD: ", nsds->hasDynamicalSystem(ds) == true, true);

  // Try again : must be ignored
  nsds->insertDynamicalSystem(ds);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testinsertDynamicalSystemE: ", nsds->getNumberOfDS() == 1,
                               true);

  std::cout << "------- test insertDynamicalSystem ok -------" << std::endl;
}

// insertInteraction
void NonSmoothDynamicalSystemTest::testinsertInteraction() {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 10.);
  siconos::algebra::SiconosVector3 q0, v0;

  auto ds =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);
  ds->setNumber(23);

  nsds->insertDynamicalSystem(ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testinsertInteractionA: ", nsds->getNumberOfDS() == 1, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertInteractionB: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertInteractionC: ", nsds->dynamicalSystem(23)->number() == 23, true);

  siconos::algebra::SiconosMatrix Cmat{1, 3};
  Cmat.setConstant(1);
  auto r = std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat);
  auto nsl = std::make_shared<siconos::modeling::NewtonImpactNSL>(0.0);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nsl, r);

  nsds->link(inter, ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testinsertInteractionD: ", nsds->getNumberOfInteractions() == 1, true);

  std::cout << "------- test insertInteraction ok -------" << std::endl;
}

void NonSmoothDynamicalSystemTest::testremoveDynamicalSystem() {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 10.);
  siconos::algebra::SiconosVector3 q0, v0;

  auto ds1 =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);

  ds1->setNumber(23);
  auto ds2 =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);

  ds2->setNumber(32);

  nsds->insertDynamicalSystem(ds1);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveDynamicalSystemA: ", nsds->getNumberOfDS() == 1,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemB: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemC: ", nsds->dynamicalSystem(23)->number() == 23, true);

  siconos::algebra::SiconosMatrix Cmat{1, 3};
  Cmat.setConstant(1);
  siconos::algebra::SiconosMatrix Cmat2{1, 6};
  Cmat2.setConstant(1);
  auto r1 = std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat);
  auto r2 = std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat2);
  auto nsl = std::make_shared<siconos::modeling::NewtonImpactNSL>(0.0);
  auto inter1 = std::make_shared<siconos::modeling::Interaction>(nsl, r1);
  auto inter2 = std::make_shared<siconos::modeling::Interaction>(nsl, r1);
  auto inter3 = std::make_shared<siconos::modeling::Interaction>(nsl, r2);
  nsds->link(inter1, ds1);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemD: ", nsds->getNumberOfInteractions() == 1, true);

  nsds->removeDynamicalSystem(ds1);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveDynamicalSystemE: ", nsds->getNumberOfDS() == 0,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemF: ", nsds->getNumberOfInteractions() == 0, true);

  nsds->insertDynamicalSystem(ds1);
  nsds->insertDynamicalSystem(ds2);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveDynamicalSystemG: ", nsds->getNumberOfDS() == 2,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemH: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemI: ", nsds->dynamicalSystem(23)->number() == 23, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemI: ", nsds->dynamicalSystem(32)->number() == 32, true);

  nsds->link(inter1, ds1);
  nsds->link(inter2, ds2);
  nsds->link(inter3, ds1, ds2);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemJ: ", nsds->getNumberOfInteractions() == 3, true);

  nsds->removeDynamicalSystem(ds1);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveDynamicalSystemK: ", nsds->getNumberOfDS() == 1,
                               true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveDynamicalSystemL: ", nsds->getNumberOfInteractions() == 1, true);

  std::cout << "------- test removeDynamicalSystem ok -------" << std::endl;
}

void NonSmoothDynamicalSystemTest::testremoveInteraction() {
  auto nsds = std::make_shared<siconos::modeling::NonSmoothDynamicalSystem>(0., 10.);
  siconos::algebra::SiconosVector3 q0, v0;

  auto ds =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);
  ds->setNumber(23);

  nsds->insertDynamicalSystem(ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(" testremoveInteractionA: ", nsds->getNumberOfDS() == 1, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveInteractionB: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveInteractionC: ", nsds->dynamicalSystem(23)->number() == 23, true);
  siconos::algebra::SiconosMatrix Cmat{1, 3};
  Cmat.setConstant(1);

  auto r = std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat);
  auto nsl = std::make_shared<siconos::modeling::NewtonImpactNSL>(0.0);
  auto inter = std::make_shared<siconos::modeling::Interaction>(nsl, r);

  nsds->link(inter, ds);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveInteractionD: ", nsds->getNumberOfInteractions() == 1, true);

  // the numbers of constraints and of involved ds follow the links and the removals
  using siconos::algebra::Index;
  auto inter2 = std::make_shared<siconos::modeling::Interaction>(
      nsl, std::make_shared<siconos::modeling::LagrangianLinearTIR>(Cmat));
  nsds->link(inter2, ds);
  nsds->setName(inter2, "second");
  CPPUNIT_ASSERT(nsds->name(inter).empty() && nsds->name(ds).empty());
  nsds->setName(ds, "the_ds");
  CPPUNIT_ASSERT(nsds->name(ds) == "the_ds");
  CPPUNIT_ASSERT(nsds->hasInteraction(inter2) && nsds->interaction("second") == inter2);
  CPPUNIT_ASSERT(!nsds->interaction("unknown"));
  CPPUNIT_ASSERT(nsds->dynamicalSystem("the_ds") == ds);
  CPPUNIT_ASSERT_THROW(nsds->dynamicalSystem("unknown"), siconos::exception);
  CPPUNIT_ASSERT(nsds->dynamicalSystemsForInteraction(inter2).size() == 1);
  nsds->link(inter, ds);  // already linked: replaced
  CPPUNIT_ASSERT_EQUAL(Index(2), nsds->numberOfConstraints());
  CPPUNIT_ASSERT_EQUAL(size_t(1), siconos::simulation::Topology(nsds).numberOfInvolvedDS(0));
  nsds->removeInteraction(inter2);
  CPPUNIT_ASSERT_EQUAL(Index(1), nsds->numberOfConstraints());

  nsds->removeInteraction(inter);

  CPPUNIT_ASSERT_EQUAL_MESSAGE(
      " testremoveInteractionE: ", nsds->getNumberOfInteractions() == 0, true);
  CPPUNIT_ASSERT_EQUAL(Index(0), nsds->numberOfConstraints());
  CPPUNIT_ASSERT_EQUAL(size_t(0), siconos::simulation::Topology(nsds).numberOfInvolvedDS(0));

  std::cout << "------- test removeInteraction ok -------" << std::endl;
}

namespace {

using siconos::modeling::DynamicalSystem;
using siconos::modeling::Interaction;
using siconos::modeling::NonSmoothDynamicalSystem;
using siconos::simulation::Topology;

std::shared_ptr<DynamicalSystem> newDS(size_t number) {
  siconos::algebra::SiconosVector3 q0, v0;
  q0.setZero();
  v0.setZero();
  auto ds =
      std::make_shared<siconos::modeling::LagrangianDS>(q0, v0, siconos::algebra::alias_t);
  ds->setNumber(number);
  return ds;
}

std::shared_ptr<Interaction> newInteraction(int number_of_ds) {
  siconos::algebra::SiconosMatrix C{1, 3 * number_of_ds};
  C.setConstant(1.);
  return std::make_shared<Interaction>(
      std::make_shared<siconos::modeling::NewtonImpactNSL>(0.0),
      std::make_shared<siconos::modeling::LagrangianLinearTIR>(C));
}

// edges of I0: (source rank, target rank, ds number) in the order of the graph
std::vector<std::array<int, 3>> edgesOfI0(const Topology& topo) {
  auto& IG = *topo.indexSet(0);
  std::map<const Interaction*, int> rank;
  siconos::graphs::InteractionsGraph::VIterator vi, viend;
  for (std::tie(vi, viend) = IG.vertices(); vi != viend; ++vi) {
    const auto r = static_cast<int>(rank.size());
    rank[IG.bundle(*vi).get()] = r;
  }
  std::vector<std::array<int, 3>> list;
  for (std::tie(vi, viend) = IG.vertices(); vi != viend; ++vi) {
    siconos::graphs::InteractionsGraph::OEIterator oei, oeiend;
    for (std::tie(oei, oeiend) = IG.out_edges(*vi); oei != oeiend; ++oei)
      list.push_back({rank[IG.bundle(*vi).get()], rank[IG.bundle(IG.target(*oei)).get()],
                      static_cast<int>(IG.bundle(*oei)->number())});
  }
  return list;
}

// objects of a graph, in its order
template <typename Graph>
std::vector<typename Graph::vertex_t> objects(const Graph& graph) {
  std::vector<typename Graph::vertex_t> list;
  typename Graph::VIterator vi, viend;
  for (std::tie(vi, viend) = graph.vertices(); vi != viend; ++vi)
    list.push_back(graph.bundle(*vi));
  return list;
}

// the graphs are those of the model, with the interactions in the same order
void checkTopology(const Topology& topo, const NonSmoothDynamicalSystem& nsds,
                   bool same_ds_order = true) {
  auto& I0 = *topo.indexSet(0);
  auto& DSG = *topo.dSG(0);
  CPPUNIT_ASSERT_EQUAL(nsds.revision(), topo.revision());
  CPPUNIT_ASSERT(objects(I0) == nsds.interactions());
  CPPUNIT_ASSERT_EQUAL(nsds.getNumberOfDS(), size_t(DSG.size()));
  CPPUNIT_ASSERT_EQUAL(nsds.getNumberOfInteractions(), size_t(DSG.edges_number()));
  if (same_ds_order) CPPUNIT_ASSERT(objects(DSG) == nsds.dynamicalSystemsVector());
  for (auto& ds : nsds.dynamicalSystemsVector()) CPPUNIT_ASSERT(DSG.is_vertex(ds));
  for (auto& inter : nsds.interactions()) {
    const auto& p = I0.properties(I0.descriptor(inter));
    const auto& link = nsds.linkProperties(inter);
    CPPUNIT_ASSERT(p.source == link.source && p.target == link.target);
    CPPUNIT_ASSERT(p.source_pos == link.source_pos && p.target_pos == link.target_pos);
    CPPUNIT_ASSERT(p.forControl == link.forControl);
    CPPUNIT_ASSERT(DSG.is_edge(DSG.descriptor(p.source), DSG.descriptor(p.target), inter));
  }
}

}  // namespace

// edges of the interaction graph built on demand (Topology::buildInteractionEdges): same
// edges, in the same order, as when sync() builds them
void NonSmoothDynamicalSystemTest::testInteractionEdges() {
  auto nsds = std::make_shared<NonSmoothDynamicalSystem>(0., 10.);
  std::vector<std::shared_ptr<DynamicalSystem>> ds;
  for (size_t i = 0; i < 3; i++) {
    ds.push_back(newDS(i));
    nsds->insertDynamicalSystem(ds.back());
  }
  Topology eager(nsds), lazy(nsds);
  eager.buildInteractionEdges();
  // single-ds interactions, pairs of interactions sharing one or two ds
  nsds->link(newInteraction(1), ds[0]);
  nsds->link(newInteraction(2), ds[0], ds[1]);
  nsds->link(newInteraction(2), ds[1], ds[2]);
  eager.sync();
  nsds->link(newInteraction(2), ds[0], ds[1]);
  nsds->link(newInteraction(1), ds[2]);
  nsds->link(newInteraction(1), ds[1]);
  eager.sync();
  lazy.sync();

  CPPUNIT_ASSERT_MESSAGE("no edges before buildInteractionEdges",
                         !lazy.hasInteractionEdges() && lazy.indexSet(0)->edges_number() == 0);
  lazy.buildInteractionEdges();
  // one edge per shared ds: (0,1), (0,3) on ds0, (1,3) on ds0 and ds1, (1,2), (1,5), (2,3),
  // (2,5), (3,5) on ds1, (2,4) on ds2: 10 edges
  CPPUNIT_ASSERT_EQUAL_MESSAGE("number of edges", (size_t)10,
                               (size_t)eager.indexSet(0)->edges_number());
  CPPUNIT_ASSERT_EQUAL_MESSAGE("same number of edges", eager.indexSet(0)->edges_number(),
                               lazy.indexSet(0)->edges_number());
  CPPUNIT_ASSERT_MESSAGE("same edges in the same order", edgesOfI0(eager) == edgesOfI0(lazy));
}

// graphs of a simulation updated from the log of the model
void NonSmoothDynamicalSystemTest::testTopologySync() {
  auto nsds = std::make_shared<NonSmoothDynamicalSystem>(0., 10.);
  auto ds1 = newDS(1), ds2 = newDS(2), ds3 = newDS(3);
  auto i1 = newInteraction(1), i2 = newInteraction(2), i3 = newInteraction(1);
  nsds->insertDynamicalSystem(ds1);
  nsds->insertDynamicalSystem(ds2);
  nsds->link(i1, ds1);
  nsds->link(i2, ds1, ds2);

  Topology topo(nsds);
  checkTopology(topo, *nsds);
  CPPUNIT_ASSERT_EQUAL(size_t(2), topo.takeNewDynamicalSystems().size());
  CPPUNIT_ASSERT_EQUAL(size_t(2), topo.takeNewInteractions().size());
  CPPUNIT_ASSERT(topo.takeIndexSetsOutdated());
  CPPUNIT_ASSERT(topo.takeNewInteractions().empty() && !topo.takeIndexSetsOutdated());

  // nothing to do
  topo.setHasChanged(false);
  topo.sync();
  CPPUNIT_ASSERT(!topo.hasChanged());

  // the graph of the simulation is out of date until sync(), its pointers remain valid
  auto I0 = topo.indexSet(0);
  auto DSG = topo.dSG(0);
  nsds->removeInteraction(i1);
  CPPUNIT_ASSERT(I0->is_vertex(i1) && !nsds->hasInteraction(i1));
  topo.indexSetsResize(2);
  topo.resetIndexSetPtr(1);
  auto I1 = topo.indexSet(1);
  I1->copy_vertex(i1, *I0);
  I1->copy_vertex(i2, *I0);
  topo.sync();
  checkTopology(topo, *nsds);
  CPPUNIT_ASSERT(topo.hasChanged() && !topo.takeIndexSetsOutdated());
  CPPUNIT_ASSERT_MESSAGE("left to updateIndexSet", I1->is_vertex(i1));
  // linked again: its former properties must not remain in I1
  nsds->link(i1, ds2);
  topo.sync();
  checkTopology(topo, *nsds);
  CPPUNIT_ASSERT(!I1->is_vertex(i1) && I1->is_vertex(i2) && topo.takeIndexSetsOutdated());
  CPPUNIT_ASSERT_EQUAL(size_t(1), topo.takeNewInteractions().size());

  // added and removed between two sync, relinked, ds inserted by link()
  nsds->link(i3, ds3);
  nsds->removeInteraction(i3);
  nsds->link(i2, ds2, ds1);
  topo.sync();
  checkTopology(topo, *nsds);
  CPPUNIT_ASSERT(topo.takeNewDynamicalSystems() ==
                 std::vector<std::shared_ptr<DynamicalSystem>>{ds3});
  CPPUNIT_ASSERT(topo.takeNewInteractions() == std::vector<std::shared_ptr<Interaction>>{i2});

  // property set after the insertion
  nsds->setControlProperty(i2, true);
  topo.sync();
  checkTopology(topo, *nsds);
  CPPUNIT_ASSERT(I0->properties(I0->descriptor(i2)).forControl);

  // a ds is removed from all the levels with its interactions
  I1->copy_vertex(i2, *I0);
  nsds->removeDynamicalSystem(ds1);
  topo.sync();
  checkTopology(topo, *nsds);
  CPPUNIT_ASSERT(!I1->is_vertex(i2) && topo.takeIndexSetsOutdated());

  // log cleared: a new simulation and one which is late
  Topology late(nsds);
  late.takeNewInteractions();
  nsds->link(i3, ds3, ds2);
  nsds->removeInteraction(i1);
  nsds->setControlProperty(i3, true);
  nsds->clearChangeLogTo(nsds->revision());
  CPPUNIT_ASSERT(nsds->changeLog().empty());
  checkTopology(Topology(nsds), *nsds);
  late.sync();
  checkTopology(late, *nsds);
  CPPUNIT_ASSERT(late.takeNewInteractions() == std::vector<std::shared_ptr<Interaction>>{i3});

  CPPUNIT_ASSERT_THROW(topo.setOSI(newDS(4), nullptr), siconos::exception);
  CPPUNIT_ASSERT_THROW(nsds->removeInteraction(i1), siconos::exception);

  // clear, replacement of the model
  nsds->clear();
  topo.sync();
  checkTopology(topo, *nsds);
  auto other = std::make_shared<NonSmoothDynamicalSystem>(0., 10.);
  other->link(i1, ds1);
  topo.setModel(other);
  checkTopology(topo, *other);
  CPPUNIT_ASSERT(topo.indexSet(0) == I0 && topo.dSG(0) == DSG);
}

// random changes of the model, with simulations updated at different times
void NonSmoothDynamicalSystemTest::testTopologyRandomChanges() {
  std::mt19937 gen(12345);
  auto pick = [&](size_t n) { return static_cast<size_t>(gen() % n); };
  auto nsds = std::make_shared<NonSmoothDynamicalSystem>(0., 10.);
  std::vector<std::shared_ptr<DynamicalSystem>> ds;
  std::vector<std::shared_ptr<Interaction>> one, two;
  for (size_t i = 0; i < 6; ++i) ds.push_back(newDS(i));
  for (size_t i = 0; i < 8; ++i) {
    one.push_back(newInteraction(1));
    two.push_back(newInteraction(2));
  }
  Topology often(nsds), rare(nsds), late(nsds);
  often.buildInteractionEdges();
  rare.buildInteractionEdges();
  late.buildInteractionEdges();
  for (int k = 1; k <= 4000; ++k) {
    const auto action = pick(100);
    if (action < 15) {
      nsds->insertDynamicalSystem(ds[pick(ds.size())]);
    } else if (action < 20) {
      auto d = ds[pick(ds.size())];
      if (nsds->hasDynamicalSystem(d)) nsds->removeDynamicalSystem(d);
    } else if (action < 40) {
      nsds->link(one[pick(one.size())], ds[pick(ds.size())]);
    } else if (action < 65) {
      const auto a = pick(ds.size());
      nsds->link(two[pick(two.size())], ds[a], ds[(a + 1 + pick(ds.size() - 1)) % ds.size()]);
    } else if (action < 99) {
      auto i = (action % 2) ? one[pick(one.size())] : two[pick(two.size())];
      if (nsds->hasInteraction(i)) nsds->removeInteraction(i);
    } else if (pick(5) == 0) {
      nsds->clear();
    }
    auto check = [&](Topology& topo, bool same_ds_order) {
      topo.sync();
      checkTopology(topo, *nsds, same_ds_order);
      Topology fresh(nsds);
      fresh.buildInteractionEdges();
      checkTopology(fresh, *nsds);
      CPPUNIT_ASSERT(edgesOfI0(topo) == edgesOfI0(fresh));
    };
    if (pick(3) == 0) check(often, true);
    if (k % 37 == 0) {
      check(often, true);
      check(rare, true);
      // `late` does not know the changes removed from the log
      nsds->clearChangeLogTo(nsds->revision());
    }
    if (k % 101 == 0) check(late, false);
  }
}
