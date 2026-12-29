// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file ZeroOrderHoldOSI.hpp
  Time-Integrator for linear dynamical systems using the Zero-Order Hold (ZOH)
  method
  */

#ifndef ZEROORDERHOLD_H
#define ZEROORDERHOLD_H

#include <memory>
#include <unordered_map>

#include "OneStepIntegrator.hpp"

namespace siconos::simulation {
class MatrixIntegrator;
}  // namespace siconos::simulation

namespace siconos::integrators {
/**
   ZeroOrderHoldOSI Time-Integrator for Dynamical Systems

   See User's guide for details.

   ZeroOrderHoldOSI class is used to define some time-integrators methods for a
   list of dynamical systems.
   A ZeroOrderHoldOSI instance is defined by the value of theta and the list of
   concerned dynamical systems.  Each DynamicalSystem is associated to

   - computeFreeState(): computes xfree of dynamical systems
   state without taking the non-smooth part into account

   - updateState(): update the state x of the dynamical systems

*/
class ZeroOrderHoldOSI : public OneStepIntegrator {
 protected:
  ACCEPT_SERIALIZATION(ZeroOrderHoldOSI);

  static constexpr unsigned int ZOHSTEPSINMEMORY = 1;

  /** nslaw effects */
  struct _NSLEffectOnFreeOutput;

  /** Unused for now */
  bool _useGammaForRelation{false};

  /** matrices of the exact discretization of a dynamical system over a time step */
  struct DiscreteOperators {
    /** \f$ \Phi = e^{Ah} \f$ */
    std::shared_ptr<siconos::simulation::MatrixIntegrator> Ad{nullptr};
    /** integral of \f$ e^{A(h-s)} \f$, factor of b: null if the system has no b */
    std::shared_ptr<siconos::simulation::MatrixIntegrator> AdInt{nullptr};
    /** integral of \f$ e^{A(h-s)}B \f$, B Jacobian of the input of the control interaction
     *  (NonSmoothDynamicalSystem::setControlProperty()): null if there is none */
    std::shared_ptr<siconos::simulation::MatrixIntegrator> Bd{nullptr};
  };

  /** the discrete operators of the dynamical systems, built by initializeWorkVectorsForDS() */
  std::unordered_map<const siconos::modeling::DynamicalSystem*, DiscreteOperators> _operators;

  /** \return the discrete operators of ds, exception if it is not initialized
   *  \param ds the dynamical system
   */
  const DiscreteOperators& _operatorsOf(const siconos::modeling::DynamicalSystem& ds) const;

 public:
  enum ZeroOrderHoldOSI_ds_workVector_id {
    RESIDU_FREE,
    FREE,
    DELTA_X_FOR_RELATION,
    WORK_LENGTH
  };

  enum ZeroOrderHoldOSI_interaction_workVector_id {
    OSNSP_RHS,
    H_ALPHA,
    WORK_INTERACTION_LENGTH
  };

  enum ZeroOrderHoldOSI_interaction_workBlockVector_id { xfree, DELTA_X, BLOCK_WORK_LENGTH };

  /** basic constructor
   */
  ZeroOrderHoldOSI();

  /** destructor
   */
  virtual ~ZeroOrderHoldOSI() noexcept = default;

  /** get \f$ \Phi \f$ corresponding to DynamicalSystem ds
   *
   *  \param ds the DynamicalSystem
   *  \return pointer to a SiconosMatrix
   */
  const siconos::algebra::SiconosMatrix& Ad(
      std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const;

  /** get \f$ B_d \f$ corresponding to DynamicalSystem ds: discretized input matrix of its
   *  control interaction, exception if it has none. The input matrix of an actuator is in the
   *  extra additional terms (siconos::control::ControlZOHAdditionalTerms).
   *
   *  \param ds the DynamicalSystem
   *  \return pointer to a SiconosMatrix
   */
  const siconos::algebra::SiconosMatrix& Bd(
      std::shared_ptr<siconos::modeling::DynamicalSystem> ds) const;

  // --- OTHER FUNCTIONS ---

  /*initialization of the ZeroOrderHoldOSI integrator */
  // void initialize(Model& m);

  /** initialization of the work vectors and matrices (properties) related to
   *  one dynamical system on the graph and needed by the osi
   *
   *  \param t time of initialization
   *  \param ds the dynamical system
   */
  void initializeWorkVectorsForDS(
      double t, std::shared_ptr<siconos::modeling::DynamicalSystem> ds) override;

  /** initialization of the work vectors and matrices (properties) related to
   *  one interaction on the graph and needed by the osi
   *
   *  \param inter the interaction
   *  \param interProp the properties on the graph
   *  \param DSG the dynamical systems graph
   */
  void initializeWorkVectorsForInteraction(
      siconos::modeling::Interaction& inter, siconos::graphs::InteractionProperties& interProp,
      siconos::graphs::DynamicalSystemsGraph& DSG) override;

  /** get the number of index sets required for the simulation
   *
   *  \return unsigned int
   */
  unsigned int numberOfIndexSets() const override { return 1; };
  /** return the maximum of all norms for the "ZeroOrderHoldOSI-discretized"
      residus of DS

      \return a double
    */
  double computeResidu() override;

  /** Perform the integration of the dynamical systems linked to this integrator
   *  without taking into account the nonsmooth input (_r or _p)
   */
  void computeFreeState() override;

  /** Compute the Output (y) which corresponds to the free state (state without
      taking into account the nonsmooth input) plus the possible contribution of
      the nslaw

      \param vertex_inter of the interaction graph
      \param osnsp a pointer to the siconos::nonsmooth_formulations::OneStepNSProblem
   */
  void computeFreeOutput(siconos::graphs::InteractionsGraph::VDescriptor& vertex_inter,
                         siconos::nonsmooth_formulations::OneStepNSProblem* osnsp) override;

  /** see OneStepIntegrator::applyInverseIterationMatrix
   *  throws: no iteration matrix, the input is integrated exactly (Bd)
   */
  void applyInverseIterationMatrix(
      std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
      siconos::algebra::SiconosMatrix& X,
      const siconos::nonsmooth_formulations::OneStepNSProblem& osnsp) override;

  /** see OneStepIntegrator::discretizeInputBlock
   *  control relations: the exact integral Bd of the input, coefficient 1
   */
  double discretizeInputBlock(
      siconos::modeling::Interaction& inter, siconos::graphs::InteractionProperties& interProp,
      std::shared_ptr<siconos::modeling::DynamicalSystem> ds,
      siconos::algebra::SiconosMatrix& B,
      const siconos::nonsmooth_formulations::OneStepNSProblem& osnsp) override;

  /** return the workVector corresponding to the right hand side of the OneStepNonsmooth
   * problem
   */
  siconos::algebra::SiconosVector& osnsp_rhs(
      siconos::graphs::InteractionsGraph::VDescriptor& vertex_inter,
      siconos::graphs::InteractionsGraph& indexSet) override {
    return *(*indexSet.properties(vertex_inter).workVectors)[ZeroOrderHoldOSI::OSNSP_RHS];
  };

  /** Apply the rule to one Interaction to known if is it should be included
   *  in the IndexSet of level i
   *
   *  \param inter a pointer to the Interaction to be added
   *  \param i the level of the IndexSet
   *  \return true if y<=0
   */
  bool addInteractionInIndexSet(std::shared_ptr<siconos::modeling::Interaction> inter,
                                siconos::graphs::InteractionsGraph::size_type i) override;

  /** Apply the rule to one Interaction to known if is it should be removed
   *  in the IndexSet of level i
   *
   *  \param inter a pointer to the Interaction to be removed
   *  \param i the level of the IndexSet
   *  \return true if y>0
   */
  bool removeInteractionFromIndexSet(std::shared_ptr<siconos::modeling::Interaction> inter,
                                     siconos::graphs::InteractionsGraph::size_type i) override;

  /** Unused
   *
   *  \param time current time
   */
  void prepareNewtonIteration(double time) override;

  /** integrate the system, between tinit and tend (->iout=true), with possible
   *  stop at tout (->iout=false)
   *
   *  \param tinit initial time
   *  \param tend end time
   *  \param tout real end time
   *  \param notUsed useless flag (for ZeroOrderHoldOSI, used in CvodeOSI)
   */
  void integrate(double& tinit, double& tend, double& tout, int& notUsed) override;

  /** updates the state of the Dynamical Systems
   *
   *  \param level  level of interest for the dynamics: not used at this moment
   */
  void updateState(const unsigned int level) override;

  /** compute the current iteration
   *
   */
  void computeIteration() override { updateState(0); };

  /** Displays the data of the ZeroOrderHoldOSI's integrator
   */
  void display() const override;
};
}  // namespace siconos::integrators
#endif  // ZEROORDERHOLD_H
