// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <math.h>  // for fmax, sqrt

#include "FrictionContact_options.h"        // for SICONOS_FRICTION_3D_IPARA...
#include "NumericsFwd.h"                    // for SolverOptions, RollingFri...
#include "RollingFrictionContactProblem.h"  // for RollingFrictionContactPro...
#include "SolverOptions.h"                  // for SolverOptions
#include "numerics_errors.h"
#include "numerics_verbose.h"
#include "rolling_fc_Solvers.h"  // for rolling_friction_3d_set_internal...

int rolling_friction_2d_set_internalsolver_tolerance(RollingFrictionContactProblem* problem,
                                                     SolverOptions* options,
                                                     SolverOptions* internalsolver_options,
                                                     double error) {
  int* iparam = options->iparam;
  if (iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] ==
      SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE) {
    internalsolver_options->dparam[SICONOS_DPARAM_TOL] =
        fmax(error / options->dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO],
             options->dparam[SICONOS_DPARAM_TOL] / problem->numberOfContacts);
    numerics_printf_verbose(2,
                            "fc3d_FixedPoint_set_internalsolver_tolerance - Internal solver "
                            "tolerance is set to %e\n",
                            internalsolver_options->dparam[SICONOS_DPARAM_TOL]);
  } else if (iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] ==
             SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE_N_CONTACT) {
    internalsolver_options->dparam[SICONOS_DPARAM_TOL] =
        error / (options->dparam[SICONOS_FRICTION_3D_DPARAM_INTERNAL_ERROR_RATIO] *
                 problem->numberOfContacts);
    numerics_printf_verbose(2,
                            "fc3d_FixedPoint_set_internalsolver_tolerance - Internal solver "
                            "tolerance is set to %e",
                            internalsolver_options->dparam[SICONOS_DPARAM_TOL]);
  } else if (iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] ==
             SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_TOL_SQRT_N_CONTACT) {
    /* every local error below tol / sqrt(n_c): sqrt(sum_i e_i^2) <= tol for uncoupled blocks
       (as fc3d_set_internalsolver_tolerance) */
    internalsolver_options->dparam[SICONOS_DPARAM_TOL] =
        options->dparam[SICONOS_DPARAM_TOL] /
        sqrt((double)(problem->numberOfContacts > 0 ? problem->numberOfContacts : 1));
    numerics_printf_verbose(
        2,
        "rolling_friction_2d_set_internalsolver_tolerance - Internal solver "
        "tolerance is set to tol / sqrt(n_c) = %e",
        internalsolver_options->dparam[SICONOS_DPARAM_TOL]);
  } else if (iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] ==
             SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_GIVEN_VALUE) {
    // We use the user value for the error of the local solver
    numerics_printf_verbose(2,
                            "fc3d_FixedPoint_set_internalsolver_tolerance - Internal solver "
                            "tolerance is set to %e",
                            internalsolver_options->dparam[SICONOS_DPARAM_TOL]);
  } else {
    return numerics_error("rolling_friction_3d__set_internalsolver_tolerance",
                          "Unknown strategy for driving the tolerance");
  }
  return 0;
}
