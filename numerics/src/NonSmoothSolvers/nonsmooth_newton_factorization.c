// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include "nonsmooth_newton_factorization.h"

#include <stdlib.h>  // for malloc, free
#include <string.h>  // for memcmp, memcpy, memset

#include "NumericsMatrix.h"        // for NM_create, NM_csc, NM_LU_factorize, ...
#include "NumericsSparseMatrix.h"  // for NSM_linearSolverParams, NSM_KLU, NSM_CSC
#include "numerics_verbose.h"      // for numerics_printf_verbose

void nonsmooth_newton_factorization_free(NonsmoothNewtonFactorization* fz) {
  if (fz->F) NM_free(fz->F);
  free(fz->pattern);
  memset(fz, 0, sizeof(*fz));
}

NumericsMatrix* nonsmooth_newton_factorize(NonsmoothNewtonFactorization* fz,
                                           NumericsMatrix* A) {
  CSparseMatrix* C = NM_csc(A);
  if (!C) return NULL;
  const size_t ncol = (size_t)C->n;
  const size_t nnz = (size_t)C->p[ncol];
  const size_t size = ncol + 1 + nnz;
  if (fz->F && fz->pattern_size == size &&
      !memcmp(fz->pattern, C->p, (ncol + 1) * sizeof(CS_INT)) &&
      !memcmp(fz->pattern + ncol + 1, C->i, nnz * sizeof(CS_INT))) {
    memcpy(NM_csc(fz->F)->x, C->x, nnz * sizeof(double));
    /* new values in the compressed columns: the storages derived from them (triplet of
       MUMPS) are built again */
    NSM_inc_version(numericsSparseMatrix(fz->F), NSM_CSC);
    if (!NM_LU_refactorize(fz->F)) {
      fz->refactorizations++;
      return fz->F;
    }
  }
  /* new pattern (or failed refactorization): copy of A, new factorization */
  if (fz->F) NM_free(fz->F);
  fz->F = NM_create(NM_SPARSE, A->size0, A->size1);
  NM_csc_alloc(fz->F, (CS_INT)nnz);
  CSparseMatrix* Cf = NM_csc(fz->F);
  memcpy(Cf->p, C->p, (ncol + 1) * sizeof(CS_INT));
  memcpy(Cf->i, C->i, nnz * sizeof(CS_INT));
  memcpy(Cf->x, C->x, nnz * sizeof(double));
  numericsSparseMatrix(fz->F)->origin = NSM_CSC;
  NSM_linear_solver_params* p = NSM_linearSolverParams(fz->F);
  /* KLU (refactorization of the fixed pattern), unless the user chose the default solver */
  if (p && !NSM_default_linear_solver_is_explicit() && NSM_linear_solver_is_available(NSM_KLU))
    p->solver = NSM_KLU;
  fz->factorizations++;
  if (NM_LU_factorize(fz->F)) return NULL;
  if (fz->pattern_size != size) {
    free(fz->pattern);
    fz->pattern = (CS_INT*)malloc(size * sizeof(CS_INT));
    fz->pattern_size = fz->pattern ? size : 0;
  }
  if (fz->pattern) {
    memcpy(fz->pattern, C->p, (ncol + 1) * sizeof(CS_INT));
    memcpy(fz->pattern + ncol + 1, C->i, nnz * sizeof(CS_INT));
  }
  return fz->F;
}

void nonsmooth_newton_set_linear_solver(NumericsMatrix* A, int option) {
  if (option <= 0 || !A || A->storageType != NM_SPARSE) return;
  const NSM_linear_solver solver = (NSM_linear_solver)(option - 1);
  if (!NSM_linear_solver_is_available(solver)) {
    numerics_printf_verbose(1,
                            "nonsmooth_newton_set_linear_solver: solver %s (option %d) not "
                            "available in this build, default solver kept",
                            NSM_linear_solver_name(solver), option);
    return;
  }
  NSM_linear_solver_params* p = NSM_linearSolverParams(A);
  if (p->solver == solver) return;
  /* factors of the former solver */
  if (p->linear_solver_data && p->solver_free_hook) p->solver_free_hook(p);
  p->linear_solver_data = NULL;
  p->solver_free_hook = NULL;
  NM_set_LU_factorized(A, false);
  p->solver = solver;
}
