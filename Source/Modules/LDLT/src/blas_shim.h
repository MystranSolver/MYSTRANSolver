/* SPDX-License-Identifier: MIT
   Copyright (c) 2026 Bob. See LICENSE for the full text. */

#ifndef LDLT_BLAS_SHIM_H
#define LDLT_BLAS_SHIM_H

#include "internal.h"

/* Integer type of BLAS/LAPACK arguments. Independent of ldlt_offset: dense
   dimensions stay narrow even when sparse offsets are 64-bit. */
typedef int ldlt_blas_int;

extern void dpotrf_(char *uplo, ldlt_blas_int *n, double *a, ldlt_blas_int *lda, ldlt_blas_int *info);

#if LDLT_USE_SYSTEM_BLAS
#  if defined(LDLT_BLAS_ACCELERATE)
#    include <vecLib/cblas.h>
#  else
#    include <cblas.h>
#  endif
#  if defined(OPENBLAS_USE64BITINT)
#    error "LDLT requires a CBLAS with 32-bit integer arguments; this cblas.h is from an ILP64 OpenBLAS."
#  endif
#else

typedef enum { CblasRowMajor=101, CblasColMajor=102 } CBLAS_ORDER;
typedef enum { CblasNoTrans=111, CblasTrans=112, CblasConjTrans=113 } CBLAS_TRANSPOSE;
typedef enum { CblasUpper=121, CblasLower=122 } CBLAS_UPLO;
typedef enum { CblasNonUnit=131, CblasUnit=132 } CBLAS_DIAG;
typedef enum { CblasLeft=141, CblasRight=142 } CBLAS_SIDE;

void cblas_dgemm(CBLAS_ORDER, CBLAS_TRANSPOSE, CBLAS_TRANSPOSE,
                 ldlt_blas_int M, ldlt_blas_int N, ldlt_blas_int K, double alpha,
                 const double *A, ldlt_blas_int lda, const double *B, ldlt_blas_int ldb,
                 double beta, double *C, ldlt_blas_int ldc);
void cblas_dsyrk(CBLAS_ORDER, CBLAS_UPLO, CBLAS_TRANSPOSE,
                 ldlt_blas_int N, ldlt_blas_int K, double alpha,
                 const double *A, ldlt_blas_int lda, double beta, double *C, ldlt_blas_int ldc);
void cblas_dtrsm(CBLAS_ORDER, CBLAS_SIDE, CBLAS_UPLO, CBLAS_TRANSPOSE, CBLAS_DIAG,
                 ldlt_blas_int M, ldlt_blas_int N, double alpha,
                 const double *A, ldlt_blas_int lda, double *B, ldlt_blas_int ldb);
void cblas_dgemv(CBLAS_ORDER, CBLAS_TRANSPOSE, ldlt_blas_int M, ldlt_blas_int N, double alpha,
                 const double *A, ldlt_blas_int lda, const double *X, ldlt_blas_int incX,
                 double beta, double *Y, ldlt_blas_int incY);
void cblas_dtrsv(CBLAS_ORDER, CBLAS_UPLO, CBLAS_TRANSPOSE, CBLAS_DIAG,
                 ldlt_blas_int N, const double *A, ldlt_blas_int lda, double *X, ldlt_blas_int incX);
void cblas_dscal(ldlt_blas_int N, double alpha, double *X, ldlt_blas_int incX);
void cblas_daxpy(ldlt_blas_int N, double alpha, const double *X, ldlt_blas_int incX, double *Y, ldlt_blas_int incY);

#endif /* LDLT_USE_SYSTEM_BLAS */

#endif
