// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* SolverState in SolverOptions (solver_state_get, solver_state_set, solver_state_free): the
 * state is returned to its owner for the same sizes; another solver id or other sizes
 * release it (its own free function) and give NULL; a new state releases the previous one;
 * solver_options_copy does not share it; solver_options_delete releases it.
 * solverParameters (solver_options_set_parameters) and the callback are owned by each options:
 * the copy has its own (deep copy, or no parameters without a copy function). */

#include <stdio.h>   // for printf
#include <stdlib.h>  // for malloc, free

#include "SolverOptions.h"
#include "lcp_cst.h"  // for SICONOS_LCP_LEMKE

typedef struct {
  SolverState header;
  double* work;
} TestState;

static int freed = 0;

static void test_state_free(SolverState* state) {
  TestState* s = (TestState*)state;
  free(s->work);
  free(s);
  freed++;
}

static int params_freed = 0;

static void* test_params_copy(const void* p) {
  double* q = (double*)malloc(2 * sizeof(double));
  q[0] = ((const double*)p)[0];
  q[1] = ((const double*)p)[1];
  return q;
}

static void test_params_free(void* p) {
  free(p);
  params_freed++;
}

static TestState* test_state_new(void) {
  TestState* s = (TestState*)calloc(1, sizeof(TestState));
  s->work = (double*)malloc(10 * sizeof(double));
  return s;
}

#define CHECK(cond)                                                          \
  do {                                                                       \
    if (!(cond)) {                                                           \
      printf("test_solver_state: failed at line %d: %s\n", __LINE__, #cond); \
      return 1;                                                              \
    }                                                                        \
  } while (0)

int main(void) {
  const int id = 1, other_id = 2;
  SolverOptions* options = solver_options_create(SICONOS_LCP_LEMKE);
  CHECK(options && options->solverState == NULL);
  CHECK(solver_state_get(options, id, 3, 4, 5) == NULL);

  TestState* a = test_state_new();
  solver_state_set(options, &a->header, id, 3, 4, 5, test_state_free);
  CHECK(options->solverState == &a->header);
  CHECK(solver_state_get(options, id, 3, 4, 5) == &a->header);
  CHECK(freed == 0);

  /* other sizes: released */
  CHECK(solver_state_get(options, id, 3, 4, 6) == NULL);
  CHECK(freed == 1 && options->solverState == NULL);

  /* another owner: released */
  a = test_state_new();
  solver_state_set(options, &a->header, id, 3, 4, 5, test_state_free);
  CHECK(solver_state_get(options, other_id, 3, 4, 5) == NULL);
  CHECK(freed == 2 && options->solverState == NULL);

  /* a new state releases the previous one; setting the same state again does not */
  a = test_state_new();
  solver_state_set(options, &a->header, id, 3, 4, 5, test_state_free);
  TestState* b = test_state_new();
  solver_state_set(options, &b->header, id, 7, 8, 9, test_state_free);
  CHECK(freed == 3);
  solver_state_set(options, &b->header, id, 7, 8, 9, test_state_free);
  CHECK(freed == 3 && solver_state_get(options, id, 7, 8, 9) == &b->header);

  /* the copy shares neither the state nor solverData (both options free them) */
  options->solverData = malloc(8);
  SolverOptions* copy = solver_options_copy(options);
  CHECK(copy->solverState == NULL);
  CHECK(copy->solverData == NULL);
  solver_options_delete(copy);
  CHECK(freed == 3);

  /* parameters with a copy function: deep copy, each options frees its own */
  double* params = (double*)malloc(2 * sizeof(double));
  params[0] = 1.5;
  params[1] = -2.;
  solver_options_set_parameters(options, params, test_params_copy, test_params_free);
  options->callback = (Callback*)calloc(1, sizeof(Callback));
  options->callback->env = &freed;
  copy = solver_options_copy(options);
  CHECK(copy->solverParameters && copy->solverParameters != options->solverParameters);
  CHECK(((double*)copy->solverParameters)[0] == 1.5);
  CHECK(((double*)copy->solverParameters)[1] == -2.);
  CHECK(copy->callback && copy->callback != options->callback);
  CHECK(copy->callback->env == &freed);
  solver_options_delete(copy);
  CHECK(params_freed == 1 && options->solverParameters == params);

  /* new parameters release the previous ones; without a copy function, none in the copy */
  solver_options_set_parameters(options, malloc(8), NULL, test_params_free);
  CHECK(params_freed == 2 && options->solverParametersCopy == NULL);
  copy = solver_options_copy(options);
  CHECK(copy->solverParameters == NULL);
  solver_options_delete(copy);
  CHECK(params_freed == 2);

  /* delete releases the state and the parameters */
  solver_options_delete(options);
  CHECK(freed == 4 && params_freed == 3);

  printf("test_solver_state: ok\n");
  return 0;
}
