// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* SolverState in SolverOptions (solver_state_get, solver_state_set, solver_state_free): the
 * state is returned to its owner for the same sizes; another solver id or other sizes
 * release it (its own free function) and give NULL; a new state releases the previous one;
 * solver_options_copy does not share it; solver_options_delete releases it. */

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

  /* delete releases it */
  solver_options_delete(options);
  CHECK(freed == 4);

  printf("test_solver_state: ok\n");
  return 0;
}
