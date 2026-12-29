// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <stdlib.h>  // for malloc

#include "FrictionContact_options.h"         // for SICONOS_FRICTION_3D_IPARAM_...
#include "NonSmoothGaussSeidel_options.h"    // for SICONOS_FRICTION_3D_INTERNAL_...
#include "NumericsFwd.h"                     // for SolverOptions
#include "RollingFrictionContact_options.h"  // for SICONOS_ROLLING_FRICTION_3D_...
#include "SolverOptions.h"                   // for SolverOptions, solver_option...
#include "frictionContact_test_utils.h"      // for build_test_collection
#include "numerics_verbose.h"
#include "test_utils.h"  // for TestCase

TestCase* build_test_collection(int n_data, const char** data_collection,
                                int* number_of_tests) {
  int n_solvers = 15;
  *number_of_tests = n_data * n_solvers + 1;
  TestCase* collection = (TestCase*)calloc((size_t)(*number_of_tests), sizeof(TestCase));

  int current = 0;
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
    solver_options_update_internal(
        collection[current].options, 0,
        SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration);
    current++;
  }

  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
    solver_options_update_internal(collection[current].options, 0,
                                   SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnCone);
    current++;
  }
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_ADMM);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
    /* 20000 iterations by default; 1000 keeps the run short (expected failures in
       rfc3d_test_collection.c.in) */
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
    current++;
  }
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
    solver_options_update_internal(
        collection[current].options, 0,
        SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration);
    collection[current].options->iparam[SICONOS_FRICTION_3D_NSGS_FREEZING_CONTACT] = 10;
    /* freezing is ignored with an acceleration (default AUTO since 2026-12-29) */
    collection[current].options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] =
        SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE;
    current++;
  }

  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
    solver_options_update_internal(
        collection[current].options, 0,
        SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration);
    collection[current].options->internalSolvers[0]->iparam[SICONOS_IPARAM_MAX_ITER] = 100;
    collection[current]
        .options->iparam[SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_IPARAM_USE_TRIVIAL_SOLUTION] =
        SICONOS_FRICTION_3D_NSGS_LOCALSOLVER_USE_TRIVIAL_SOLUTION_TRUE;
    current++;
  }
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 6000;
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-05;
    current++;
  }

  /* default local solver, local tolerance driven by NSGS (ADAPTIVE): loose local solves,
     scheduled full-error checks (docs/devel/NATURAL_MAP_ERROR.md section 7) */
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 6000;
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-05;
    collection[current].options->iparam[SICONOS_FRICTION_3D_IPARAM_INTERNAL_ERROR_STRATEGY] =
        SICONOS_FRICTION_3D_INTERNAL_ERROR_STRATEGY_ADAPTIVE;
    current++;
  }

  /* shuffled sweeps, a new order at each sweep (the order was never allocated before
     2026-12-28: SHUFFLE_TRUE dereferenced NULL) */
  for (int d = 0; d < n_data; d++) {
    collection[current].filename = data_collection[d];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
    solver_options_update_internal(
        collection[current].options, 0,
        SICONOS_ROLLING_FRICTION_3D_ONECONTACT_ProjectionOnConeWithLocalIteration);
    collection[current].options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE] =
        SICONOS_FRICTION_3D_NSGS_SHUFFLE_TRUE_EACH_LOOP;
    collection[current].options->iparam[SICONOS_FRICTION_3D_NSGS_SHUFFLE_SEED] = 1;
    current++;
  }

  /* local nonsmooth Newton: full steps (default) and damped steps (Goldstein-Price line
     search, since 2026-12-28) */
  for (int ls = 0; ls < 2; ls++)
    for (int d = 0; d < n_data; d++) {
      collection[current].filename = data_collection[d];
      collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
      collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
      collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
      solver_options_update_internal(collection[current].options, 0,
                                     SICONOS_ROLLING_FRICTION_3D_ONECONTACT_NSN);
      if (ls)
        collection[current]
            .options->internalSolvers[0]
            ->iparam[SICONOS_FRICTION_3D_NSN_LINESEARCH] =
            SICONOS_FRICTION_3D_NSN_LINESEARCH_GOLDSTEINPRICE;
      current++;
    }

  /* sweeps without acceleration and with Anderson, tight tolerance (Nesterov, the default
     AUTO since 2026-12-29, is the 1e-5 entry above) */
  for (int acc = 0; acc < 2; acc++)
    for (int d = 0; d < n_data; d++) {
      collection[current].filename = data_collection[d];
      collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_NSGS);
      collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 6000;
      collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-05;
      collection[current].options->iparam[SICONOS_FRICTION_3D_NSGS_IPARAM_ACCELERATION] =
          acc ? SICONOS_FRICTION_3D_NSGS_ACCELERATION_ANDERSON
              : SICONOS_FRICTION_3D_NSGS_ACCELERATION_NONE;
      current++;
    }

  /* ADMM on [M; I] (FORCED_ASYMMETRY: the triplet made the latest storage of the matrix since
     2026-12-28) and on the symmetrized M (SYMMETRIZE, error on the user's M) */
  for (int sym = 0; sym < 2; sym++) { /* second data file only (rockfall_21_26008) */
    collection[current].filename = data_collection[n_data > 1 ? 1 : 0];
    collection[current].options = solver_options_create(SICONOS_ROLLING_FRICTION_3D_ADMM);
    collection[current].options->dparam[SICONOS_DPARAM_TOL] = 1e-03;
    collection[current].options->iparam[SICONOS_IPARAM_MAX_ITER] = 1000;
    collection[current].options->iparam[SICONOS_FRICTION_3D_ADMM_IPARAM_SYMMETRY] =
        sym ? SICONOS_FRICTION_3D_ADMM_SYMMETRIZE : SICONOS_FRICTION_3D_ADMM_FORCED_ASYMMETRY;
    /* expected failures: rfc3d_test_collection.c.in */
    current++;
  }

  if ((current - 1) > *number_of_tests) {
    numerics_warning("build_test_collection", "allocation is too small\n");
  }

  *number_of_tests = current;
  return collection;
}
