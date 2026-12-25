// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/* GFC3D solvers called several times with the same SolverOptions, as in a time stepping
 * (the kernel keeps one SolverOptions for all the steps). For each solver, each problem is
 * first solved with fresh options (reference); then one options object solves, in this
 * order, problem A, A again, B (another size), A, each time from a zero initial guess. Each
 * of these solves must give the info of the reference and a solution close to it (the
 * solvers may keep a warm start between calls, so up to the tolerance: reactions within
 * 1e-4 (relative to the largest reaction), error below 10 max(tol, reference error)). The
 * problems are solved with M and H as read (dense) and converted to sparse storage (the
 * storage of the kernel for finite element models).
 *
 * Each solver runs in a child process (POSIX), so that a crash (e.g. the state of a
 * previous call read as its own by a solver: 2026-12-25, GFC3D_NSN_AC_WR took the scratch
 * left in options->dWork by gfc3d_compute_error for its own buffer, GFC3D_IPM_FP skipped
 * its initialization and read its solver data from the projection error block) is
 * reported for this solver and the others still run. */

#include <math.h>    // for fabs, fmax
#include <stdio.h>   // for printf
#include <stdlib.h>  // for calloc, free
#include <string.h>  // for memcpy

#include "FrictionContact_options.h"
#include "GlobalFrictionContactProblem.h"  // for globalFrictionContact_new_from_filename
#include "NonSmoothDrivers.h"              // for gfc3d_driver
#include "NumericsMatrix.h"                // for NM_copy_to_sparse
#include "NumericsVector.h"                // for NV_calloc
#include "SiconosConfig.h"                 // for HAVE_... (unistd, fork)
#include "SolverOptions.h"                 // for solver_options_create

#if !defined(_WIN32)
#include <sys/wait.h>  // for waitpid
#include <unistd.h>    // for fork
#define REUSE_TEST_FORK 1
#endif

typedef struct {
  int info;
  double error;
  int n, m;
  double* r;
  double* v;
} Run;

static void run_free(Run* run) {
  free(run->r);
  free(run->v);
  run->r = run->v = NULL;
}

static Run solve(GlobalFrictionContactProblem* problem, SolverOptions* options) {
  Run run;
  run.n = problem->M->size0;
  run.m = problem->H->size1;
  run.r = NV_calloc(run.m);
  run.v = NV_calloc(run.n);
  double* u = NV_calloc(run.m);
  run.info = gfc3d_driver(problem, run.r, u, run.v, options);
  run.error = options->dparam[SICONOS_DPARAM_RESIDU];
  free(u);
  return run;
}

static double max_abs(int n, const double* x) {
  double s = 0.0;
  for (int i = 0; i < n; i++) s = fmax(s, fabs(x[i]));
  return s;
}

/* a NaN is a difference */
static double max_abs_diff(int n, const double* x, const double* y) {
  double s = 0.0;
  for (int i = 0; i < n; i++) {
    if (isnan(x[i]) || isnan(y[i])) return INFINITY;
    s = fmax(s, fabs(x[i] - y[i]));
  }
  return s;
}

static int same_run(const Run* ref, const Run* run, double tol, const char* label) {
  double scale = fmax(max_abs(ref->m, ref->r), 1e-12);
  double dr = max_abs_diff(ref->m, ref->r, run->r) / scale;
  int ok = run->info == ref->info && dr <= 1e-4 && !isnan(run->error) &&
           run->error <= 10. * fmax(tol, ref->error);
  if (!ok)
    printf("      %s: info %d (reference %d), error %.3e (reference %.3e), reactions %.3e\n",
           label, run->info, ref->info, run->error, ref->error, dr);
  return ok;
}

/* copy of a problem with M and H in sparse storage */
static GlobalFrictionContactProblem* sparse_copy(GlobalFrictionContactProblem* p) {
  GlobalFrictionContactProblem* s = globalFrictionContactProblem_new();
  s->dimension = p->dimension;
  s->numberOfContacts = p->numberOfContacts;
  s->M = NM_copy_to_sparse(p->M, 0.0);
  s->H = NM_copy_to_sparse(p->H, 0.0);
  int n = p->M->size0, m = p->H->size1;
  s->q = NV_calloc(n);
  memcpy(s->q, p->q, (size_t)n * sizeof(double));
  s->b = NV_calloc(m);
  memcpy(s->b, p->b, (size_t)m * sizeof(double));
  s->mu = NV_calloc(p->numberOfContacts);
  memcpy(s->mu, p->mu, (size_t)p->numberOfContacts * sizeof(double));
  return s;
}

/* 0: pass, 1: the solves with reused options differ from the references, 2: skipped (a
 * reference solve fails) */
static int check_solver(int solver_id, GlobalFrictionContactProblem* A,
                        GlobalFrictionContactProblem* B) {
  SolverOptions* fresh = solver_options_create(solver_id);
  double tol = fresh->dparam[SICONOS_DPARAM_TOL];
  Run refA = solve(A, fresh);
  solver_options_delete(fresh);
  fresh = solver_options_create(solver_id);
  Run refB = solve(B, fresh);
  solver_options_delete(fresh);
  if (refA.info != 0 || refB.info != 0) {
    printf("      references: info %d (A), %d (B): skipped\n", refA.info, refB.info);
    run_free(&refA);
    run_free(&refB);
    return 2;
  }

  SolverOptions* options = solver_options_create(solver_id);
  GlobalFrictionContactProblem* sequence[4] = {A, A, B, A};
  const Run* refs[4] = {&refA, &refA, &refB, &refA};
  const char* labels[4] = {"A (1st)", "A (2nd)", "B", "A (3rd)"};
  int ok = 1;
  for (int k = 0; k < 4; k++) {
    Run run = solve(sequence[k], options);
    ok = same_run(refs[k], &run, tol, labels[k]) && ok;
    run_free(&run);
  }
  solver_options_delete(options);
  run_free(&refA);
  run_free(&refB);
  return ok ? 0 : 1;
}

int main(void) {
  const char* fileA = "./data/GFC3D_TwoRods1.dat";
  const char* fileB = "./data/GFC3D_Example1.dat";
  const int solvers[] = {
      SICONOS_GLOBAL_FRICTION_3D_NSGS_WR, SICONOS_GLOBAL_FRICTION_3D_PROX_WR,
      SICONOS_GLOBAL_FRICTION_3D_NSGS,    SICONOS_GLOBAL_FRICTION_3D_NSN_AC_WR,
      SICONOS_GLOBAL_FRICTION_3D_NSN_AC,  SICONOS_GLOBAL_FRICTION_3D_VI_FPP,
      SICONOS_GLOBAL_FRICTION_3D_VI_EG,   SICONOS_GLOBAL_FRICTION_3D_ADMM,
      SICONOS_GLOBAL_FRICTION_3D_ADMM_WR, SICONOS_GLOBAL_FRICTION_3D_IPM_FP,
      SICONOS_GLOBAL_FRICTION_3D_IPM_SNM, SICONOS_GLOBAL_FRICTION_3D_IPM_SNM_WR,
      SICONOS_GLOBAL_FRICTION_3D_IPM_ANM, SICONOS_GLOBAL_FRICTION_3D_APGD_WR,
      SICONOS_GLOBAL_FRICTION_3D_APGD};
  const int nsolvers = (int)(sizeof(solvers) / sizeof(solvers[0]));

  GlobalFrictionContactProblem* dense[2] = {globalFrictionContact_new_from_filename(fileA),
                                            globalFrictionContact_new_from_filename(fileB)};
  if (!dense[0] || !dense[1]) {
    printf("cannot read the problems\n");
    return 1;
  }
  GlobalFrictionContactProblem* sparse[2] = {sparse_copy(dense[0]), sparse_copy(dense[1])};
  printf("A: %s (%d contacts, %d dofs), B: %s (%d contacts, %d dofs)\n", fileA,
         dense[0]->numberOfContacts, dense[0]->M->size0, fileB, dense[1]->numberOfContacts,
         dense[1]->M->size0);

  int failures = 0, passed = 0, skipped = 0;
  for (int storage = 0; storage < 2; storage++) {
    GlobalFrictionContactProblem** p = storage == 0 ? dense : sparse;
    for (int s = 0; s < nsolvers; s++) {
      fflush(stdout);
      int status, crashed = 0;
#ifdef REUSE_TEST_FORK
      pid_t pid = fork();
      if (pid == 0) {
        _exit(check_solver(solvers[s], p[0], p[1]));
      }
      int wstatus = 0;
      waitpid(pid, &wstatus, 0);
      if (WIFEXITED(wstatus))
        status = WEXITSTATUS(wstatus);
      else {
        crashed = WIFSIGNALED(wstatus) ? WTERMSIG(wstatus) : -1;
        status = 1;
      }
#else
      status = check_solver(solvers[s], p[0], p[1]);
#endif
      printf("RESULT %-24s %-6s ", solver_options_id_to_name(solvers[s]),
             storage == 0 ? "dense" : "sparse");
      if (status == 0) {
        printf("passed\n");
        passed++;
      } else if (status == 2) {
        printf("skipped (a reference solve fails)\n");
        skipped++;
      } else {
        if (crashed)
          printf("FAILED (crashed, signal %d)\n", crashed);
        else
          printf("FAILED\n");
        failures++;
      }
    }
  }
  printf("%d passed, %d failed, %d skipped\n", passed, failures, skipped);
  for (int k = 0; k < 2; k++) {
    globalFrictionContactProblem_free(dense[k]);
    globalFrictionContactProblem_free(sparse[k]);
  }
  return failures ? 1 : 0;
}
