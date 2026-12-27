// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/*!\file nonsmooth_newton_options.h
 * \brief Indices of the options shared by the nonsmooth Newton (NSN) solvers
 *
 * The NSN solvers of the friction (fc3d, gfc3d, gfc2d: SICONOS_FRICTION_3D_NSN_*,
 * SICONOS_FRICTION_2D_NSN_*), plasticity (PLASTICITY_NSN_*) and mixed (SICONOS_MIXED_NSN_*)
 * problems keep a parameter of the same meaning at the same index: the family names are
 * aliases of these. Only the indices are shared; the values of each parameter keep the
 * enums of each family (e.g. SICONOS_FC3D_NSN_LINEAR_SOLVER, PLASTICITY_NSN_LINEAR_SOLVER).
 * The other indices of an NSN solver are its own (fc3d warm start and regularization,
 * plasticity continuation and globalization...). See docs/devel/NUMERICS_FRAMEWORK.md
 * ("Indices of iparam and dparam").
 *
 * Since 2026-12-27; before, the Newton factorization was iparam 23 in plasticity and mixed,
 * the LM fallback iparam 28 in gfc2d, plasticity and mixed, the LM coefficient dparam 28 in
 * plasticity and mixed, and the gfc2d formulation iparam 23.
 */

#ifndef NONSMOOTH_NEWTON_OPTIONS_H
#define NONSMOOTH_NEWTON_OPTIONS_H

/** iparam indices shared by the NSN solvers */
enum SICONOS_NSN_IPARAM {
  /** strategy of the parameter rho of the reformulation */
  SICONOS_NSN_IPARAM_RHO_STRATEGY = 9,
  /** formulation of the nonsmooth equation (Alart-Curnier, Jean-Moreau, ...) */
  SICONOS_NSN_IPARAM_FORMULATION = 10,
  /** line search */
  SICONOS_NSN_IPARAM_LINESEARCH = 11,
  /** largest number of steps of the line search */
  SICONOS_NSN_IPARAM_LINESEARCH_MAX_ITER = 12,
  /** sparse linear solver of the Newton matrices */
  SICONOS_NSN_IPARAM_LINEAR_SOLVER = 13,
  /** hybrid strategy (NSN combined with another solver; fc3d and plasticity NSN). The
      global solvers SICONOS_GLOBAL_FRICTION_3D_NSN_AC and SICONOS_GLOBAL_FRICTION_2D_NSN_AC
      have no hybrid strategy and read this index as their error evaluation frequency
      (SICONOS_FRICTION_3D_IPARAM_ERROR_EVALUATION_FREQUENCY, the NSGS index) */
  SICONOS_NSN_IPARAM_HYBRID_STRATEGY = 14,
  /** largest number of loops of the hybrid strategy */
  SICONOS_NSN_IPARAM_HYBRID_MAX_LOOP = 15,
  /** largest number of iterations of the hybrid strategy */
  SICONOS_NSN_IPARAM_HYBRID_MAX_ITER = 16,
  /** > 0 when the work memory is allocated */
  SICONOS_NSN_IPARAM_MEMORY_ALLOCATED = 17,
  /** MPI communicator */
  SICONOS_NSN_IPARAM_MPI_COM = 18,
  /** factorization of the Newton matrix kept or not across the iterations */
  SICONOS_NSN_IPARAM_NEWTON_FACTORIZATION = 19,
  /** Levenberg-Marquardt fallback when the Newton iteration stalls
      (nonsmooth_newton_levenberg_marquardt.h) */
  SICONOS_NSN_IPARAM_LM_FALLBACK = 23
};

/** dparam indices shared by the NSN solvers */
enum SICONOS_NSN_DPARAM {
  /** value of rho (constant strategy) */
  SICONOS_NSN_DPARAM_RHO = 3,
  /** regularization of the Newton matrix */
  SICONOS_NSN_DPARAM_REGULARIZATION = 4,
  /** coefficient of the Levenberg-Marquardt term */
  SICONOS_NSN_DPARAM_LM_COEF = 6
};

#endif
