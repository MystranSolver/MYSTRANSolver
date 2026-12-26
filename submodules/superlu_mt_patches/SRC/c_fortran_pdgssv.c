/*
 * -- SuperLU MT routine (version 3.0) --
 * Univ. of California Berkeley, Xerox Palo Alto Research Center,
 * and Lawrence Berkeley National Lab.
 * Modified from c_fortran_dgssv.c to use SuperLU_MT
 *
 */

#include <slu_mt_ddefs.h>
#include <limits.h>
#include <stdint.h>

#ifdef MYSTRAN_ILP64
typedef int64_t mys_sparse_index;
#else
typedef int mys_sparse_index;
#endif
_Static_assert(sizeof(int_t) == sizeof(mys_sparse_index), "SuperLU_MT index width must match MYSTRAN");

typedef struct
{
  SuperMatrix L;
  SuperMatrix U;
  int_t *perm_c;
  int_t *perm_r;
} factors_t;

static int c_side_slu_nthr;

static void free_factors(factors_t *factors)
{
  if (!factors) return;
  if (factors->L.Store) Destroy_SuperNode_SCP(&factors->L);
  if (factors->U.Store) Destroy_CompCol_NCP(&factors->U);
  SUPERLU_FREE(factors->perm_r);
  SUPERLU_FREE(factors->perm_c);
  SUPERLU_FREE(factors);
}

#if (MACH == OPENMP)
#include <omp.h>
static int sys_nproc(void) { return omp_get_max_threads(); }
#else
static int sys_nproc(void) { return 1; }
#endif

void slu_set_nthr_(const int *nthr)
{
  c_side_slu_nthr = *nthr > 0 ? *nthr : sys_nproc();
  printf("    SuperLU_MT will use %d threads.\n", c_side_slu_nthr);
}

void mys_superlu_dgssv(const int *iopt, const int *n, const mys_sparse_index *nnz,
                      const int *nrhs, double *values, const int *rowind,
                      const mys_sparse_index *colptr, double *b, const int *ldb,
                      void **f_factors, int *info)
{
  const int_t nprocs = c_side_slu_nthr > 0 ? c_side_slu_nthr : sys_nproc();
  const int_t panel_size = sp_ienv(1), relax = sp_ienv(2);
  Gstat_t stat;

  *info = 0;
  if (*iopt == 1)
  {
    SuperMatrix A, AC;
    superlumt_options_t options;
    int_t factor_info, permc_spec;
    int_t *rowind0, *colptr0;
    factors_t *factors;

    if (*f_factors || *n <= 0 || *n >= INT_MAX - 1 || *nnz < 0 ||
        (uint64_t)*nnz > PTRDIFF_MAX / sizeof(int_t) ||
        colptr[0] != 1 || colptr[*n] < 1 || colptr[*n] - 1 != *nnz)
    {
      fprintf(stderr, "Invalid SuperLU_MT factorization input: n=%d, nnz=%lld\n", *n, (long long)*nnz);
      *info = -1;
      return;
    }

    for (int i = 0; i < *n; ++i)
    {
      if (colptr[i+1] < colptr[i] || colptr[i+1] - colptr[i] > *n ||
          colptr[i+1] > colptr[*n])
      {
        fprintf(stderr, "Invalid SuperLU_MT offset in column %d\n", i + 1);
        *info = -1;
        return;
      }
    }

    rowind0 = intMalloc(*nnz ? *nnz : 1);
    for (int_t i = 0; i < *nnz; ++i)
    {
      if (rowind[i] < 1 || rowind[i] > *n)
      {
        fprintf(stderr, "Invalid SuperLU_MT row index at entry %lld\n", (long long)i + 1);
        SUPERLU_FREE(rowind0);
        *info = -1;
        return;
      }
      rowind0[i] = rowind[i] - 1;
    }
    colptr0 = intMalloc((int_t)*n + 1);
    for (int i = 0; i <= *n; ++i) colptr0[i] = colptr[i] - 1;

    factors = SUPERLU_MALLOC(sizeof(*factors));
    if (!factors) SUPERLU_ABORT("Malloc fails for SuperLU_MT factors handle.");
    *factors = (factors_t){0};
    factors->perm_r = intMalloc(*n);
    factors->perm_c = intMalloc(*n);

    dCreate_CompCol_Matrix(&A, *n, *n, *nnz, values, rowind0, colptr0, SLU_NC, SLU_D, SLU_GE);
    StatAlloc(*n, nprocs, panel_size, relax, &stat);
    StatInit(*n, nprocs, &stat);

#ifdef HAVE_METIS
    printf("USING METIS ORDERING\r\n");
    permc_spec = 6; /* METIS on A'*A */
#else
    permc_spec = COLAMD;
#endif
    get_perm_c(permc_spec, &A, factors->perm_c);
    pdgstrf_init(nprocs, EQUILIBRATE, NOTRANS, NO, panel_size, relax, 1.0, NO, 0.0,
                 factors->perm_c, factors->perm_r, NULL, 0, &A, &AC, &options, &stat);
    pdgstrf(&options, &AC, factors->perm_r, &factors->L, &factors->U, &stat, &factor_info);

    if (factor_info) fprintf(stderr, "pdgstrf() error returns INFO=%lld\n", (long long)factor_info);

    if (factor_info >= 0 && factor_info <= *n && factors->L.Store && factors->U.Store)
    {
      superlu_memusage_t mem_usage;
      if (factor_info == 0)
      {
        const SCPformat *Lstore = factors->L.Store;
        const NCPformat *Ustore = factors->U.Store;
        printf("No of nonzeros in factor L = %lld\n", (long long)Lstore->nnz);
        printf("No of nonzeros in factor U = %lld\n", (long long)Ustore->nnz);
        printf("No of nonzeros in L+U = %lld\n", (long long)Lstore->nnz + Ustore->nnz);
      }
      superlu_dQuerySpace(nprocs, &factors->L, &factors->U, panel_size, &mem_usage);
      printf("L\\U MB %.3f\ttotal MB needed %.3f\n",
             mem_usage.for_lu / 1e6, mem_usage.total_needed / 1e6);
      *f_factors = factors;
      *info = (int)factor_info;
    }
    else
    {
      if (factor_info == 0) fprintf(stderr, "SuperLU_MT returned no factors\n");
      free_factors(factors);
      *info = -1;
    }

    pxgstrf_finalize(&options, &AC);
    Destroy_SuperMatrix_Store(&A);
    SUPERLU_FREE(rowind0);
    SUPERLU_FREE(colptr0);
    StatFree(&stat);
  }
  else if (*iopt == 2)
  {
    SuperMatrix B;
    int_t solve_info;
    factors_t *factors = *f_factors;
    if (!factors || factors->L.nrow != *n || *nrhs <= 0 || *ldb < *n ||
        (uint64_t)*ldb * *nrhs > PTRDIFF_MAX / sizeof(double)
#ifndef MYSTRAN_ILP64
        || (int64_t)*n * *nrhs > INT_MAX
#endif
       )
    {
      fprintf(stderr, "Invalid SuperLU_MT triangular solve input\n");
      *info = -1;
      return;
    }

    StatAlloc(*n, nprocs, panel_size, relax, &stat);
    StatInit(*n, nprocs, &stat);
    dCreate_Dense_Matrix(&B, *n, *nrhs, b, *ldb, SLU_DN, SLU_D, SLU_GE);
    dgstrs(NOTRANS, &factors->L, &factors->U, factors->perm_r, factors->perm_c, &B, &stat, &solve_info);
    *info = (int)solve_info; /* dgstrs reports only zero or a negative argument number. */
    Destroy_SuperMatrix_Store(&B);
    StatFree(&stat);
  }
  else if (*iopt == 3)
  {
    free_factors(*f_factors);
    *f_factors = NULL;
  }
  else
  {
    fprintf(stderr, "Invalid SuperLU_MT operation %d\n", *iopt);
    *info = -1;
  }
}
