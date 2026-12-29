// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file ControlZOHAdditionalTerms.hpp
 * \brief Functions to add control terms during the integration steps
 */

#include <memory>
#include <unordered_map>

#include "ExtraAdditionalTerms.hpp"

namespace siconos::simulation {
class MatrixIntegrator;
}  // namespace siconos::simulation

namespace siconos::control {

/** Control input u of the actuators and correction e of the observers, for ZeroOrderHoldOSI:
 *  x_free += Bd u + Ld e, with Bd and Ld the exact integrals of e^{A(h-s)}B and e^{A(h-s)}L
 * over the time step. */
struct ControlZOHAdditionalTerms : siconos::integrators::ExtraAdditionalTerms {
 private:
  ACCEPT_SERIALIZATION(ControlZOHAdditionalTerms);

  /** discretized input matrices of a dynamical system, null if it has no such input */
  struct InputOperators {
    std::shared_ptr<siconos::simulation::MatrixIntegrator> Bd{nullptr}; /**< factor of u */
    std::shared_ptr<siconos::simulation::MatrixIntegrator> Ld{nullptr}; /**< factor of e */
  };

  /** input matrices of the dynamical systems, built by init() */
  std::unordered_map<const siconos::modeling::DynamicalSystem*, InputOperators> _operators;

 public:
  /** initialize elements in the graph for the computations
   * \param DSG0 the graph of DynamicalSystems
   * \param nsds current nonsmooth dynamical system
   * \param td current time discretisation
   */
  virtual void init(siconos::graphs::DynamicalSystemsGraph& DSG0,
                    const siconos::modeling::NonSmoothDynamicalSystem& nsds,
                    std::shared_ptr<siconos::simulation::TimeDiscretisation> td);

  /** add smooth term to xfree (like the control input, the error correction for an observer)
   * \param DSG0 the graph of DynamicalSystems
   * \param dsgVD a DynamicalSystem in the DS graph
   * \param h the current timestep
   * \param xfree the free state to modify
   */
  virtual void addSmoothTerms(siconos::graphs::DynamicalSystemsGraph& DSG0,
                              const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD,
                              const double h, siconos::algebra::SiconosVector& xfree);

  /** add contribution to JacRhs for instance if \f$\dot{x} = f(x) + g(x)u\f$
   * \param DSG0 the graph of DynamicalSystems
   * \param dsgVD a DynamicalSystem in the DS graph
   * \param h the current timestep
   * \param jacRhs the jacobian to modify
   */
  virtual void addJacobianRhsContribution(
      siconos::graphs::DynamicalSystemsGraph& DSG0,
      const siconos::graphs::DynamicalSystemsGraph::VDescriptor& dsgVD, const double h,
      siconos::algebra::SiconosVector& jacRhs);
};
}  // namespace siconos::control
