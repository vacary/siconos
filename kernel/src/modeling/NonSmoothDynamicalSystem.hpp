// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file NonSmoothDynamicalSystem.hpp
 * Description of the nonsmooth dynamical system (i.e. set of DynamicalSystems and
 * Interactions)
 */
#ifndef NSDS_H
#define NSDS_H

#include <list>
#include <memory>
#include <string>
#include <vector>

#include "DynamicalSystemVisitor.hpp"
#include "SiconosSerialization.hpp"
#include "SimulationGraphs.hpp"

namespace siconos::graphs {

struct DynamicalSystemsGraph;
struct InteractionsGraph;
}  // namespace siconos::graphs

namespace siconos::modeling {

class DynamicalSystem;
class Interaction;

/**
    the NonSmoothDynamicalSystem consists in Dynamical Systems and Interactions
    structured into a graph.
    In the DynamicalSystem graph, DynamicalSystem objects are nodes and Interaction objects
    are edges.

    To add a DynamicalSystem, use insertDynamicalSystem method.
    To add a new Interaction, use link method.

    A dual graph is also contructed, where Interactions are vertices and DynamicalSystems
    are edges.

*/
class NonSmoothDynamicalSystem {
 public:
  enum class ChangeType {
    addDynamicalSystem,
    rmDynamicalSystem,
    addInteraction,
    rmInteraction,
    clearTopology
  };

  class Change {
   private:
    ACCEPT_SERIALIZATION(NonSmoothDynamicalSystem::Change);
    Change() = default;
    // Rule of five
    Change(const Change&) = delete;
    Change& operator=(Change&&) = delete;
    Change& operator=(const Change&) = delete;

   public:
    ChangeType typeOfChange;
    std::shared_ptr<DynamicalSystem> ds{nullptr};
    std::shared_ptr<Interaction> i{nullptr};

    Change(Change&&) = default;  // Required for push_back ...
    Change(ChangeType t, std::shared_ptr<DynamicalSystem> dsnew)
        : typeOfChange(t), ds(dsnew) {};
    Change(ChangeType t, std::shared_ptr<Interaction> inew) : typeOfChange(t), i(inew) {};
    Change(ChangeType t) : typeOfChange(t) {};
    void display() const;
  };

 private:
  ACCEPT_SERIALIZATION(NonSmoothDynamicalSystem);

  /** initial time of the simulation */
  double _t0 = 0.;

  /** current time of the simulation
      Warning FP : it corresponds to the time
      at the end of the integration step.
      It means that _t corresponds to tkp1 of the
      simulation or nextTime().
   */
  double _t = _t0;

  /** final time of the simulation */
  double _T = 0.;

  /** information concerning the Model */
  std::string _title{"none"};
  std::string _author = "none";
  std::string _description = "none";
  std::string _date = "unknown";

  /** TRUE if the NonSmoothDynamicalSystem is a boundary value problem*/
  bool _BVP = false;

  /** log list of the modifications of the nsds */
  std::list<Change> _changeLog = {};

  /** graph of the model: the vertices are the dynamical systems, the edges the interactions */
  std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> _dsGraph{nullptr};

  /** all the interactions of the model (vertices), line graph of _dsGraph. It is the index set
      I0 of the simulations. */
  std::shared_ptr<siconos::graphs::InteractionsGraph> _interactionsGraph{nullptr};

  /** true when the edges of _interactionsGraph are built (see buildInteractionEdges) */
  bool _hasInteractionEdges{false};

  /** False is one of the interaction is non-linear.
   */
  bool _mIsLinear = true;

  /** insert an interaction in the graphs and connect it to the variables of its ds */
  void _insertInteraction(std::shared_ptr<Interaction> inter,
                          std::shared_ptr<DynamicalSystem> ds1,
                          std::shared_ptr<DynamicalSystem> ds2);

  /** remove an interaction from the graphs */
  void _removeInteractionFromGraphs(std::shared_ptr<Interaction> inter);

  /** remove a dynamical system and its interactions from the graphs */
  void _removeDynamicalSystemFromGraphs(std::shared_ptr<DynamicalSystem> ds);

  // Rule of five
  NonSmoothDynamicalSystem() = delete;
  NonSmoothDynamicalSystem(const NonSmoothDynamicalSystem&) = delete;
  NonSmoothDynamicalSystem(NonSmoothDynamicalSystem&&) = delete;
  NonSmoothDynamicalSystem& operator=(const NonSmoothDynamicalSystem&) = delete;
  NonSmoothDynamicalSystem& operator=(NonSmoothDynamicalSystem&&) = delete;

 public:
  /** NSDS constructor.
   *
   *  \param t0 initial time
   *  \param T final time
   */
  NonSmoothDynamicalSystem(double t0, double T);

  /** destructor
   */
  ~NonSmoothDynamicalSystem() noexcept;

  // --- GETTERS/SETTERS ---
  /** \return the current time value
   */
  inline double currentTime() const { return _t; }

  /** set the current time
   *
   *  \param newValue the new time
   */
  inline void setCurrentTime(double newValue) { _t = newValue; }

  /** \return initial time
   */
  inline double t0() const { return _t0; }

  /** set initial time of the time discretisation
   *
   *  \param newT0
   */
  inline void sett0(double newT0) { _t0 = newT0; };

  /** \return final time
   */
  inline double finalT() const { return _T; }

  /** set final time
   *
   *  \param newValue the new final time for the Simulatiom
   */
  void setT(double newValue) { _T = newValue; };

  /** get the title of the simulation
   *
   *  \return std::string : the title
   */
  inline const std::string title() const { return _title; }

  /** set the title of the simulation
   *
   *  \param s : the title
   */
  inline void setTitle(const std::string& s) { _title = s; }

  /** get the author of the simulation
   *
   *  \return std::string : the author
   */
  inline const std::string author() const { return _author; }

  /** set the author of the simulation
   *
   *  \param s std::string : the author
   */
  inline void setAuthor(const std::string& s) { _author = s; }

  /** allows to get the description of the simulation
   *
   *  \return std::string : the description
   */
  inline const std::string description() const { return _description; }

  /** set the author of the simulation
   *
   *  \param s std::string : the author
   */
  inline void setDescription(const std::string& s) { _description = s; }

  /** allows to get the date of the simulation
   *
   *  \return std::string : the date
   */
  inline const std::string date() const { return _date; }

  /** set the date of the simulation
   *
   *  \param s std::string : the date
   */
  inline void setDate(const std::string& s) { _date = s; }

  /** get problem type (true if BVP)
   *
   *  \return a bool
   */
  inline bool isBVP() const { return _BVP; }

  /** get problem type (true if IVP)
   *
   *  \return a bool
   */
  inline bool isIVP() const { return !_BVP; }

  /** set the NonSmoothDynamicalSystem to BVP, else it is IVP
   *
   *  \param newBvp true if BVP, false otherwise
   */
  inline void setBVP(const bool& newBvp) { _BVP = newBvp; }

  /** get a reference to the changelog for an NSDS.
   *
   *  \return a reference to the changelog.
   */
  inline const std::list<Change>& changeLog() { return _changeLog; };

  /** clear the changelog up to a given position.
   *
   *  \param it  This iterator must point to somewhere in the changelog
   *             for this NSDS.
   */
  void clearChangeLogTo(const std::list<Change>::const_iterator& it);

  // === DynamicalSystems management ===

  /** \return the number of Dynamical Systems present in the NSDS
   */
  size_t getNumberOfDS() const;

  /** get all the dynamical systems declared in the NonSmoothDynamicalSystem.
   *
   *  \return a std::shared_ptr<DynamicalSystemsGraph>
   */
  const std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> dynamicalSystems() const;

  /** get all the dynamical systems declared in the NonSmoothDynamicalSystem.
   *  into a std::vector<std::shared_ptr<DynamicalSystem>>
   *  Useful for iterates on DynamicalSystems in Python for instance
   *
   *  \return std::vector<std::shared_ptr<DynamicalSystem>>
   */
  std::vector<std::shared_ptr<DynamicalSystem>> dynamicalSystemsVector() const;

  /** add a dynamical system into the DS graph (as a vertex)
   *
   *  \param ds a pointer to the system to add
   */
  void insertDynamicalSystem(std::shared_ptr<DynamicalSystem> ds);

  /** get Dynamical system number I
   *
   *  \param nb the identifier of the DynamicalSystem to get
   *  \return a pointer on DynamicalSystem
   */
  std::shared_ptr<siconos::modeling::DynamicalSystem> dynamicalSystem(size_t nb) const;

  /** get a dynamical system from its name, exception if it is not found
   *  \warning O(n) complexity
   *
   *  \param name the name of the dynamical system, see setName()
   *  \return a pointer on DynamicalSystem
   */
  std::shared_ptr<siconos::modeling::DynamicalSystem> dynamicalSystem(
      const std::string& name) const;

  /** \return true if ds is in the model
   *  \param ds the dynamical system to test
   */
  bool hasDynamicalSystem(std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const;

  /** list and display all dynamical systems */
  void displayDynamicalSystems() const;

  /** remove a dynamical system
   *
   *  \param ds a pointer to the dynamical system to remove
   */
  void removeDynamicalSystem(std::shared_ptr<siconos::modeling::DynamicalSystem> ds);

  // === Interactions management ===

  /** \return the number of Interactions present in the NSDS.
   *
   */
  siconos::graphs::InteractionsGraph::size_type getNumberOfInteractions() const;

  /** return the graph of  Interactions present in the NSDS.
   *
   *  \return std::shared_ptr<InteractionsGraph>
   */
  const std::shared_ptr<siconos::graphs::InteractionsGraph> interactions() const;

  /** remove an interaction to the system
   *
   *  \param inter a pointer to the interaction to remove
   *
   */
  void removeInteraction(std::shared_ptr<siconos::modeling::Interaction> inter);

  /** get Interaction number I
   *
   *  \param nb the identifier of the Interaction to get
   *  \return a pointer to an Interaction
   */
  std::shared_ptr<siconos::modeling::Interaction> interaction(size_t nb) const;

  /** get an interaction from its name
   *  \warning O(n) complexity
   *
   *  \param name the name of the interaction, see setName()
   *  \return a pointer to an Interaction, null if it is not found
   */
  std::shared_ptr<siconos::modeling::Interaction> interaction(const std::string& name) const;

  /** \return true if inter is in the model
   *  \param inter the interaction to test
   */
  bool hasInteraction(std::shared_ptr<siconos::modeling::Interaction> inter) const;

  /** \return the interactions of a dynamical system
   *  \param ds the dynamical system
   */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> interactionsForDS(
      std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const;

  /** \return the interactions between two dynamical systems
   *  \param ds1 first dynamical system
   *  \param ds2 second dynamical system (optional)
   */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> interactionsForPairOfDS(
      std::shared_ptr<siconos::modeling::DynamicalSystem> ds1,
      std::shared_ptr<siconos::modeling::DynamicalSystem> ds2 =
          std::shared_ptr<siconos::modeling::DynamicalSystem>()) const;

  /** \return the dynamical systems (one or two) linked by an interaction
   *  \param inter the interaction
   */
  std::vector<std::shared_ptr<siconos::modeling::DynamicalSystem>>
  dynamicalSystemsForInteraction(std::shared_ptr<siconos::modeling::Interaction> inter) const;

  /** \return the number of scalar constraints of the interactions of the model: sum of the
   *  sizes of their nonsmooth laws. Computed at each call. */
  siconos::algebra::Index numberOfConstraints() const;

  /** get all the interactions declared in the NonSmoothDynamicalSystem.
   *  into a std::vector<std::shared_ptr<Interaction>>
   *  Useful for iterates on Interaction in Python for instance
   *
   *  \return std::vector<std::shared_ptr<Interaction>>
   */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> InteractionsVector() const;

  /** link an interaction to two dynamical systems
   *
   *  \param inter the interaction
   *  \param ds1 a DynamicalSystem
   *  \param ds2 a DynamicalSystem (optional)
   */
  void link(std::shared_ptr<siconos::modeling::Interaction> inter,
            std::shared_ptr<siconos::modeling::DynamicalSystem> ds1,
            std::shared_ptr<siconos::modeling::DynamicalSystem> ds2 =
                std::shared_ptr<siconos::modeling::DynamicalSystem>());

  /** set the name for this Dynamical System
   *
   *  \param ds a pointer to the system
   *  \param name the name of the DynamicalSystem
   */
  void setName(std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
               const std::string& name);

  /** get the name for this Dynamical System
   *
   *  \param ds a pointer to the system
   *  \return name the name of the DynamicalSystem, or empty string if not found.
   */
  std::string name(std::shared_ptr<siconos::modeling::DynamicalSystem> ds);

  /** set the name for this Interaction
   *
   *  \param interaction a pointer to the Interaction
   *  \param name the name of the Interaction
   */
  void setName(std::shared_ptr<siconos::modeling::Interaction> interaction,
               const std::string& name);

  /** get the name for this Interaction
   *
   *  \param inter a pointer to the Interaction
   *  \return name the name of the Interaction, or empty string if not found.
   */
  std::string name(std::shared_ptr<siconos::modeling::Interaction> inter);

  /** specify id the given Interaction is for controlling the DS
   *
   *  \param inter the Interaction
   *  \param isControlInteraction true if the Interaction is used for
   *  control purposes
   **/
  void setControlProperty(std::shared_ptr<siconos::modeling::Interaction> inter,
                          const bool isControlInteraction);

  // === edges between the interactions ===

  /** edges of the graph of the interactions
   *
   *  interactions() is the line graph of dynamicalSystems(): an edge (labelled by the
   *  dynamical system) between two interactions that share a dynamical system. These edges
   *  carry the extra-diagonal blocks of the reduced (Delassus) assembly
   *  (LinearOSNSAssemblyType::REDUCED_BLOCK, OSNSMatrix::fillM) and are used by the
   *  projection schemes. For n interactions on the same dynamical system (the elements of a
   *  finite element solid) there are n(n - 1)/2 of them, in this graph and again in the index
   *  sets of the simulation, quadratic in memory and in time.
   *
   *  They are therefore built on demand: link() inserts only the vertex while
   *  hasInteractionEdges() is false; Simulation::initialize() calls buildInteractionEdges()
   *  if one of its one-step problems needs them (OneStepNSProblem::needsInteractionEdges()),
   *  after which link() maintains them. The edges are built in the order link() would have
   *  built them.
   *
   *  \return true if the edges between the interactions are built
   */
  bool hasInteractionEdges() const { return _hasInteractionEdges; }

  /** build the edges between the interactions (nothing if they are already built). A
   * simulation calls Topology::buildInteractionEdges(), which checks its index sets first. */
  void buildInteractionEdges();

  /** number the vertices and the edges of the graphs */
  void updateGraphIndices();

  /** display the data of the Non Smooth Dynamical System
   */
  void display() const;

  /** return false is one of the interations is not linear.  else
   *  return true.
   *
   *  \return a bool
   */
  inline bool isLinear() const { return _mIsLinear; };

  void clear();

  /** Set all DS non-smooth part to zero for a given level.
   *
   *  \param level the level to will be zeroed
   */
  void resetNonSmoothPart(siconos::algebra::blocks::size_type level);

  /** save DynamicalSystems and Interactions states in Memories
   */
  void swapInMemory();

  /** save interaction states in memories. Applied to all interactions
      of the connected topology
  */
  void pushInteractionsInMemory();

  /** update the plugins of the DS
   *
   *  \param time to be used for plugins
   */
  void updateDSPlugins(double time);

  /** compute r thanks to lambda[level] for all Interactions
   *
   *  \param time
   *  \param level lambda level
   */
  void updateInput(double time, siconos::algebra::blocks::size_type level);

  /** compute output for all the interactions for a given level
   *
   *  \param time
   *  \param level y order to be computed
   */
  void updateOutput(double time, siconos::algebra::blocks::size_type level = 0);

  /** compute output for all the interactions and for a level range
   *
   *  \param time
   *  \param level_min y min order to be computed
   *  \param level_max y max order to be computed
   */
  void updateOutput(double time, siconos::algebra::blocks::size_type level_min,
                    siconos::algebra::blocks::size_type level_max);

  /** compute Jacobians for all the interactions (in indexSet0)
   *
   *  \param time
   */
  void computeInteractionJacobians(double time);

  /** compute Jacobians for all the interactions of a given index set
   *
   *  \param time
   *  \param indexSet InteractionsGraph of interest
   */
  void computeInteractionJacobians(double time, siconos::graphs::InteractionsGraph& indexSet);

  /** visit all dynamical systems in this system
   *
   *  \param the visitor
   */
  void visitDynamicalSystems(siconos::modeling::dynamical_systems::Visitor& visitor);
};

}  // namespace siconos::modeling
#endif
