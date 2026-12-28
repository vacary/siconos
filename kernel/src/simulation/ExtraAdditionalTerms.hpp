// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*! \file ExtraAdditionalTerms.hpp
 * \brief base class for struct of functions adding optional integration terms
 */

#ifndef ExtraAdditionalTerms_hpp
#define ExtraAdditionalTerms_hpp

#include "SimulationGraphs.hpp"

namespace siconos::modeling {
class NonSmoothDynamicalSystem;
}

namespace siconos::simulation {
class TimeDiscretisation;
}

namespace siconos::integrators {

/** Pure virtual class useful to define extra terms in the one-step integrators.
 *
 *  Two graphs of dynamical systems are involved:
 *  - the graph of the simulation, argument DSG0 of the functions, for the work data (Ad, Bd,
 *    Ld, tmpXdot, jacgx);
 *  - the graph of the model, nsds.dynamicalSystems(), for the control data (B, L, u, eVector
 *    and the plugins), set by the actuators and the observers. init() must keep it in
 *    _modelGraph if they are used.
 *
 *  Their vertices are different: use modelVertex().
 */
struct ExtraAdditionalTerms {
 private:
  ACCEPT_SERIALIZATION(ExtraAdditionalTerms);

 protected:
  /** graph of the model (control data) */
  std::shared_ptr<siconos::graphs::DynamicalSystemsGraph> _modelGraph{nullptr};

  /** \return the vertex of a dynamical system in the graph of the model
   *  \param DSG0 the graph of the simulation
   *  \param dsgVD its vertex in DSG0
   */
  siconos::graphs::DynamicalSystemsGraph::VDescriptor modelVertex(
      const siconos::graphs::DynamicalSystemsGraph& DSG0,
      const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD) const {
    return _modelGraph->descriptor(DSG0.bundle(dsgVD));
  }

 public:
  /** initialize elements in the graph for the computations
   *
   *  \param DSG0 the graph of DynamicalSystems of the simulation
   *  \param nsds the current nonsmooth dynamical system
   *  \param td the current time discretisation
   */
  virtual void init(siconos::graphs::DynamicalSystemsGraph& DSG0,
                    const siconos::modeling::NonSmoothDynamicalSystem& nsds,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation> td) = 0;

  /** add smooth term to xfree (like the control input, the error correction for an observer)
   *
   *  \param DSG0 the graph of DynamicalSystems of the simulation
   *  \param dsgVD a DynamicalSystem in the DS graph
   *  \param h the current timestep
   *  \param xfree the free state to modify
   */
  virtual void addSmoothTerms(siconos::graphs::DynamicalSystemsGraph& DSG0,
                              const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD,
                              const double h, siconos::algebra::SiconosVector& xfree) = 0;

  /** add contribution to JacRhs for instance if \f$\dot{x} = f(x) + g(x)u\f$
   *
   *  \param DSG0 the graph of DynamicalSystems of the simulation
   *  \param dsgVD a DynamicalSystem in the DS graph
   *  \param h the current timestep
   *  \param jacRhs the jacobian to modify
   */
  virtual void addJacobianRhsContribution(
      siconos::graphs::DynamicalSystemsGraph& DSG0,
      const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double h,
      siconos::algebra::SiconosVector& jacRhs) = 0;

  /** Desctructor */
  virtual ~ExtraAdditionalTerms() noexcept = default;
};
}  // namespace siconos::integrators
#endif
