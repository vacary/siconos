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

#include <cstddef>
#include <deque>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "DynamicalSystemVisitor.hpp"
#include "ModelGraph.hpp"
#include "SiconosSerialization.hpp"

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

    This graph contains the data of the model only: links, names, control data. Each
    simulation has its own graphs (siconos::simulation::Topology), with the index sets, the
    integrators and the work data. It updates them with the log of the changes of the model
    (changeLog()).

    See docs/devel/KERNEL_MODEL_SIMULATION_SPLIT.md.

*/
class NonSmoothDynamicalSystem {
 public:
  enum class ChangeType {
    addDynamicalSystem,
    rmDynamicalSystem,
    addInteraction,
    rmInteraction,
    setControlProperty,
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

  /** last modifications of the nsds, see changeLog() */
  std::deque<Change> _changeLog = {};

  /** revision before the first change of _changeLog */
  size_t _changeLogStart{0};

  /** graph of the model: the vertices are the dynamical systems, the edges the interactions */
  std::shared_ptr<siconos::graphs::ModelGraph> _dsGraph{nullptr};

  /** data of an interaction of the model */
  struct Link {
    siconos::graphs::ModelGraph::EDescriptor edge; /**< its edge in _dsGraph */
    size_t revision{0}; /**< revision of the model when it was linked */
    std::string name{}; /**< see setName() */
  };

  /** the interactions of the model */
  std::unordered_map<const Interaction*, Link> _links;

  /** False is one of the interaction is non-linear.
   */
  bool _mIsLinear = true;

  /** \return the data of an interaction, exception if it is not in the model */
  const Link& _link(const std::shared_ptr<Interaction>& inter) const;

  /** remove an interaction from the graph */
  void _removeInteractionFromGraph(std::shared_ptr<Interaction> inter);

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

  // === log of the changes ===

  /** number of changes (insertions, removals, links...) made in the model since its
   *  construction. A simulation keeps the revision it has taken into account
   *  (siconos::simulation::Topology::sync()).
   *
   *  \return the revision of the model
   */
  size_t revision() const { return _changeLogStart + _changeLog.size(); }

  /** last changes of the model: changeLog()[k] led to the revision changeLogStart() + k + 1
   *
   *  \return a reference to the changelog.
   */
  const std::deque<Change>& changeLog() const { return _changeLog; };

  /** \return the revision of the model before the first change of changeLog(): 0 if the log
   * has never been cleared */
  size_t changeLogStart() const { return _changeLogStart; }

  /** forget the oldest changes, to prevent the log from growing forever. A simulation that has
   *  not taken them into account compares its graphs with the model instead.
   *
   *  \param revision the changes up to this revision are removed from the log
   */
  void clearChangeLogTo(size_t revision);

  // === DynamicalSystems management ===

  /** \return the number of Dynamical Systems present in the NSDS
   */
  size_t getNumberOfDS() const;

  /** get the graph of the model: the vertices are the dynamical systems, the edges the
   *  interactions.
   *  \warning the integrators, the iteration matrices and the work vectors are in the graph of
   *  the simulation: simulation->topology().dSG(0)
   *
   *  \return a std::shared_ptr<ModelGraph>
   */
  const std::shared_ptr<siconos::graphs::ModelGraph> dynamicalSystems() const;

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
  size_t getNumberOfInteractions() const;

  /** get the interactions of the model, in the order of their insertion. The graph of all the
   *  interactions (index set I0) belongs to the simulation: simulation->indexSet(0).
   *
   *  \return a vector of interactions
   */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> interactions() const;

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

  /** \return interactions() */
  std::vector<std::shared_ptr<siconos::modeling::Interaction>> InteractionsVector() const {
    return interactions();
  }

  /** link of an interaction with its dynamical systems; source and target are the same if
   *  there is only one dynamical system.
   *
   *  \param inter the interaction, exception if it is not in the model
   *  \return the properties of the edge of dynamicalSystems()
   */
  const siconos::graphs::LinkProperties& linkProperties(
      std::shared_ptr<siconos::modeling::Interaction> inter) const;

  /** \return the revision of the model (see revision()) when the interaction was linked
   *  \param inter the interaction, exception if it is not in the model
   */
  size_t linkRevision(std::shared_ptr<siconos::modeling::Interaction> inter) const;

  /** link an interaction to two dynamical systems, which are inserted in the model if they
   *  are not there yet. If the interaction is already in the model, its former link, its name
   *  and its control property are removed.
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
  std::string name(std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const;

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
  std::string name(std::shared_ptr<siconos::modeling::Interaction> inter) const;

  /** specify id the given Interaction is for controlling the DS
   *
   *  \param inter the Interaction
   *  \param isControlInteraction true if the Interaction is used for
   *  control purposes
   **/
  void setControlProperty(std::shared_ptr<siconos::modeling::Interaction> inter,
                          const bool isControlInteraction);

  /** display the data of the Non Smooth Dynamical System
   */
  void display() const;

  /** return false is one of the interations is not linear.  else
   *  return true.
   *
   *  \return a bool
   */
  inline bool isLinear() const { return _mIsLinear; };

  /** remove all the dynamical systems and interactions */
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

  /** put back the state of the dynamical systems and of the interactions, from their
   *  memories (see TimeStepping::rejectStep())
   */
  void rollbackState();

  /** Copy of the memories of the model, for a fixed set of dynamical systems and interactions
   */
  struct Memories;

  /** \return a copy of the memories: the state at the beginning of the current step */
  std::shared_ptr<const Memories> copyMemories() const;

  /** Put back the memories. rollbackState() then puts back the state.
   *
   *  \param copy result of copyMemories(). The dynamical systems and the interactions must
   *  not have been changed since.
   */
  void restoreMemories(const Memories& copy);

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

  /** compute Jacobians for all the interactions
   *
   *  \param time
   */
  void computeInteractionJacobians(double time);

  /** visit all dynamical systems in this system
   *
   *  \param the visitor
   */
  void visitDynamicalSystems(siconos::modeling::dynamical_systems::Visitor& visitor);
};

}  // namespace siconos::modeling
#endif
