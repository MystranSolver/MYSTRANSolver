/*
##################################################################################################################################
Begin MIT license text.
_______________________________________________________________________________________________________

Copyright 2022 Dr William R Case, Jr (mystransolver@gmail.com)

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
associated documentation files (the "Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to
the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial
portions of the Software and documentation.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
_______________________________________________________________________________________________________

End MIT license text.
*/
#include "ldlt_bridge.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef MYSTRAN_HAVE_LDLT
#include "ldlt/ldlt.h"
#if LDLT_HAVE_METIS
#include <metis.h>
#endif
#if LDLT_HAVE_OPENBLAS
extern int openblas_get_num_procs(void);
#endif

typedef struct
{
    ldlt_symbolic *symbolic;
    int32_t n;
    ldlt_offset nnz, *ap;
    int32_t *ai;
    int refs;
} mys_analysis;

typedef struct
{
    ldlt_numeric *numeric;
    mys_analysis *analysis;
} mys_factor;

static mys_analysis *cache;

static void release_analysis(mys_analysis *a)
{
    if (a && --a->refs == 0)
    {
        ldlt_free_symbolic(a->symbolic);
        free(a->ap);
        free(a->ai);
        free(a);
    }
}

void mys_ldlt_clear_cache(void)
{
    release_analysis(cache);
    cache = NULL;
}

void mys_ldlt_free(void **handle)
{
    if (handle && *handle)
    {
        mys_factor *f = *handle;
        ldlt_free_numeric(f->numeric);
        release_analysis(f->analysis);
        free(f);
        *handle = NULL;
    }
}

static int validate_matrix(int32_t n, ldlt_offset nnz, const ldlt_offset *ap,
                           const int32_t *ai, const double *ax)
{
    if (n < 1 || nnz < 1 || nnz == LDLT_OFFSET_MAX || !ap || !ai || !ax ||
        (uint64_t)nnz > SIZE_MAX / sizeof(*ax) ||
        (uint64_t)n + 1 > SIZE_MAX / sizeof(*ap))
        return MYS_LDLT_INPUT;
    if (ap[0] != 1 || ap[n] != nnz + 1)
        return MYS_LDLT_INPUT;
    for (int32_t i = 0; i < n; ++i)
    {
        if (ap[i] > ap[i + 1] || ap[i + 1] > nnz + 1 || ap[i + 1] - ap[i] > n)
            return MYS_LDLT_INPUT;
    }
    for (int32_t i = 0; i < n; ++i)
    {
        int32_t last = 0;
        for (ldlt_offset k = ap[i] - 1; k < ap[i + 1] - 1; ++k)
        {
            if (ai[k] <= last || ai[k] > n)
                return MYS_LDLT_INPUT;
            if (!isfinite(ax[k]))
                return MYS_LDLT_NUMERIC;
            last = ai[k];
        }
    }
    return MYS_LDLT_OK;
}

static int symmetric_pattern(int32_t n, const ldlt_offset *ap, const int32_t *ai,
                             const double *ax)
{
    ldlt_offset *next = malloc((size_t)n * sizeof(*next));
    if (!next)
        return MYS_LDLT_NOMEM;
    for (int32_t i = 0; i < n; ++i)
        next[i] = ap[i] - 1;
    int status = MYS_LDLT_OK;
    for (int32_t i = 0; i < n && status == MYS_LDLT_OK; ++i)
    {
        for (ldlt_offset k = ap[i] - 1; k < ap[i + 1] - 1; ++k)
        {
            int32_t j = ai[k] - 1;
            ldlt_offset q = next[j];
            if (q >= ap[j + 1] - 1 || ai[q] != i + 1)
            {
                status = MYS_LDLT_UNSYMMETRIC;
                break;
            }
            double scale = fmax(fabs(ax[k]), fabs(ax[q]));
            if (fabs(ax[k] - ax[q]) > 64.0 * DBL_EPSILON * scale)
            {
                status = MYS_LDLT_UNSYMMETRIC;
                break;
            }
            ++next[j];
        }
    }
    free(next);
    return status;
}

#if LDLT_HAVE_METIS
static int group_order(int32_t n, const ldlt_offset *ap, const int32_t *ai,
                       const int32_t *map, int32_t **out)
{
    int32_t ng = 0;
    for (int32_t j = 0; j < n; ++j)
    {
        if (map[j] < 0 || map[j] >= n)
            return MYS_LDLT_INPUT;
        if (map[j] >= ng)
            ng = map[j] + 1;
    }
    idx_t *weight = calloc((size_t)ng, sizeof(*weight));
    size_t *start = calloc((size_t)ng + 1, sizeof(*start));
    int32_t *members = malloc((size_t)n * sizeof(*members));
    size_t *next = malloc((size_t)ng * sizeof(*next));
    int32_t *mark = malloc((size_t)ng * sizeof(*mark));
    idx_t *xadj = malloc(((size_t)ng + 1) * sizeof(*xadj));
    idx_t *perm = malloc((size_t)ng * sizeof(*perm));
    idx_t *iperm = malloc((size_t)ng * sizeof(*iperm));
    idx_t *adj = NULL;
    int32_t *p = NULL;
    int status = MYS_LDLT_NOMEM;
    if (!weight || !start || !members || !next || !mark || !xadj || !perm || !iperm)
        goto done;

    for (int32_t j = 0; j < n; ++j)
    {
        ++weight[map[j]];
        ++start[map[j] + 1];
    }
    for (int32_t g = 0; g < ng; ++g)
    {
        if (!weight[g])
        {
            status = MYS_LDLT_INPUT;
            goto done;
        }
        start[g + 1] += start[g];
        next[g] = start[g];
    }
    for (int32_t j = 0; j < n; ++j)
        members[next[map[j]]++] = j;
    /* Count unique neighbors directly from the validated symmetric CRS. */
    for (int32_t g = 0; g < ng; ++g)
        mark[g] = -1;
    idx_t w = 0;
    for (int32_t g = 0; g < ng; ++g)
    {
        xadj[g] = w;
        for (size_t m = start[g]; m < start[g + 1]; ++m)
        {
            int32_t j = members[m];
            for (ldlt_offset k = ap[j] - 1; k < ap[j + 1] - 1; ++k)
            {
                int32_t h = map[ai[k] - 1];
                if (h == g || mark[h] == g)
                    continue;
                mark[h] = g;
                if (w == IDX_MAX)
                {
                    status = MYS_LDLT_ORDERING;
                    goto done;
                }
                ++w;
            }
        }
    }
    xadj[ng] = w;
    if ((uint64_t)w > SIZE_MAX / sizeof(*adj))
        goto done;
    adj = malloc((size_t)(w > 0 ? w : 1) * sizeof(*adj));
    if (!adj)
        goto done;

    /* Insert both directions in upper-triangle encounter order so METIS sees
       the same neighbor order as before, without a duplicate edge list. */
    for (int32_t g = 0; g < ng; ++g)
    {
        mark[g] = -1;
        next[g] = (size_t)xadj[g];
    }
    for (int32_t g = 0; g < ng; ++g)
    {
        for (size_t e = (size_t)xadj[g]; e < next[g]; ++e)
            mark[adj[e]] = g;
        for (size_t m = start[g]; m < start[g + 1]; ++m)
        {
            int32_t j = members[m];
            for (ldlt_offset k = ap[j] - 1; k < ap[j + 1] - 1; ++k)
            {
                int32_t i = ai[k] - 1;
                if (i < j)
                    continue;
                int32_t h = map[i];
                if (h == g || mark[h] == g)
                    continue;
                mark[h] = g;
                adj[next[g]++] = h;
                adj[next[h]++] = g;
            }
        }
    }
    free(next);
    next = NULL;
    free(mark);
    mark = NULL;
    idx_t nv = ng;
    if (ng == 1)
        perm[0] = 0;
    else if (METIS_NodeND(&nv, xadj, adj, weight, NULL, perm, iperm) != METIS_OK)
    {
        status = MYS_LDLT_ORDERING;
        goto done;
    }
    p = malloc((size_t)n * sizeof(*p));
    if (!p)
        goto done;
    size_t k = 0;
    for (int32_t g = 0; g < ng; ++g)
        for (size_t m = start[perm[g]]; m < start[perm[g] + 1]; ++m)
            p[k++] = members[m];
    *out = p;
    status = MYS_LDLT_OK;
done:
    free(weight);
    free(start);
    free(members);
    free(next);
    free(mark);
    free(xadj);
    free(perm);
    free(iperm);
    free(adj);
    return status;
}
#endif

static double entry(int32_t row, int32_t col, const ldlt_offset *ap,
                    const int32_t *ai, const double *ax)
{
    ldlt_offset lo = ap[row] - 1, hi = ap[row + 1] - 1;
    while (lo < hi)
    {
        ldlt_offset mid = lo + (hi - lo) / 2;
        if (ai[mid] < col + 1)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo < ap[row + 1] - 1 && ai[lo] == col + 1 ? ax[lo] : 0.0;
}

static int check_pivots(mys_factor *f, const ldlt_offset *ap, const int32_t *ai,
                        const double *ax, double maxratio, mys_ldlt_info *out)
{
    ldlt_factor_info info;
    ldlt_get_info(f->numeric, &info);
    out->negative = info.n_negative;
    out->held = info.n_zero;
    out->pairs = info.n_2x2;
    out->delayed = info.n_delayed;
    out->lnz = info.lnz;
    out->max_ratio = info.max_ratio;
    out->row = info.max_ratio_row + 1;
    int32_t n = f->analysis->n;
    double *d = malloc((size_t)n * sizeof(*d)), *e = malloc((size_t)n * sizeof(*e));
    int32_t *partner = malloc((size_t)n * sizeof(*partner));
    if (!d || !e || !partner)
    {
        free(d);
        free(e);
        free(partner);
        return MYS_LDLT_NOMEM;
    }
    ldlt_get_d(f->numeric, d, e, partner);
    int status = MYS_LDLT_OK;
    for (int32_t i = 0; i < n; ++i)
    {
        int32_t j = partner[i];
        if (!isfinite(d[i]) || !isfinite(e[i]) || j < -1 || j >= n || j == i)
        {
            out->row = i + 1;
            status = MYS_LDLT_NUMERIC;
            break;
        }
        if (j < 0)
        {
            if (d[i] == 0.0)
            {
                out->row = i + 1;
                status = MYS_LDLT_HELD;
                break;
            }
        }
        else if (j > i)
        {
            if (partner[j] != i || !isfinite(d[j]) || e[i] != e[j])
            {
                out->row = i + 1;
                status = MYS_LDLT_NUMERIC;
                break;
            }
            long double scale = fmaxl(fabsl(d[i]), fmaxl(fabsl(d[j]), fabsl(e[i])));
            if (scale == 0.0L)
            {
                out->row = i + 1;
                status = MYS_LDLT_HELD;
                break;
            }
            long double a = d[i] / scale, b = e[i] / scale, c = d[j] / scale;
            long double det = fabsl(a * c - b * b);
            long double norm = fmaxl(fabsl(a) + fabsl(b), fabsl(c) + fabsl(b));
            long double off = fabsl(entry(i, j, ap, ai, ax));
            long double orig = fmaxl(fabsl(entry(i, i, ap, ai, ax)) + off,
                                     fabsl(entry(j, j, ap, ai, ax)) + off);
            long double ratio = det > 0.0L ? fmaxl(norm, orig / scale) * norm / det : INFINITY;
            if (ratio > out->max_ratio)
            {
                out->max_ratio = (double)ratio;
                out->row = i + 1;
            }
        }
    }
    free(d);
    free(e);
    free(partner);
    if (status != MYS_LDLT_OK)
        return status;
    if (info.n_zero > 0)
        return MYS_LDLT_HELD;
    if (!isfinite(out->max_ratio) || out->max_ratio > maxratio)
        return MYS_LDLT_RATIO;
    return MYS_LDLT_OK;
}

int mys_ldlt_factor(int32_t n, ldlt_offset nnz, const ldlt_offset *ap, const int32_t *ai,
                    const double *ax, int32_t nmap, const int32_t *map,
                    int32_t nthreads, double maxratio, void **handle, mys_ldlt_info *info)
{
    if (!handle || !info)
        return MYS_LDLT_INPUT;
    *handle = NULL;
    memset(info, 0, sizeof(*info));
    if (nthreads < 0 || !isfinite(maxratio) || maxratio <= 0 ||
        (nmap != 0 && (nmap != n || !map)))
        return MYS_LDLT_INPUT;
    int status = validate_matrix(n, nnz, ap, ai, ax);
    if (status != MYS_LDLT_OK)
        return status;
    status = symmetric_pattern(n, ap, ai, ax);
    if (status != MYS_LDLT_OK)
        return status;

    ldlt_offset nl = 0;
    for (int32_t j = 0; j < n; ++j)
        for (ldlt_offset k = ap[j] - 1; k < ap[j + 1] - 1; ++k)
            if (ai[k] >= j + 1)
                ++nl;
    ldlt_offset *lp = malloc(((size_t)n + 1) * sizeof(*lp));
    int32_t *li = malloc((size_t)nl * sizeof(*li)), *perm = NULL;
    double *lx = NULL;
    mys_factor *f = calloc(1, sizeof(*f));
    status = MYS_LDLT_NOMEM;
    if (!lp || !li || !f)
        goto fail;
    nl = 0;
    for (int32_t j = 0; j < n; ++j)
    {
        lp[j] = nl;
        for (ldlt_offset k = ap[j] - 1; k < ap[j + 1] - 1; ++k)
            if (ai[k] >= j + 1)
                li[nl++] = ai[k] - 1;
    }
    lp[n] = nl;
    ldlt_options options;
    ldlt_options_default(&options);
    options.pivot = LDLT_PIVOT_THRESHOLD;
    options.nthreads = nthreads;
    if (options.nthreads == 0)
    {
#if LDLT_HAVE_OPENBLAS
        options.nthreads = openblas_get_num_procs();
#else
        options.nthreads = 1;
#endif
    }
    if (options.nthreads < 1)
        options.nthreads = 1;
    info->threads = options.nthreads;
    if (cache && cache->n == n && cache->nnz == nl &&
        memcmp(cache->ap, lp, ((size_t)n + 1) * sizeof(*lp)) == 0 &&
        memcmp(cache->ai, li, (size_t)nl * sizeof(*li)) == 0)
    {
        f->analysis = cache;
        ++cache->refs;
        info->reused = 1;
        free(lp); lp = NULL;
        free(li); li = NULL;
    }
    else
    {
        f->analysis = calloc(1, sizeof(*f->analysis));
        if (!f->analysis)
            goto fail;
        f->analysis->refs = 1;
        f->analysis->n = n;
        f->analysis->nnz = nl;
#if LDLT_HAVE_METIS
        if (nmap == n)
        {
            status = group_order(n, ap, ai, map, &perm);
            if (status != MYS_LDLT_OK)
                goto fail;
            options.ordering = LDLT_ORDER_USER;
            options.user_perm = perm;
            info->grouped = 1;
        }
#endif
        ldlt_status st = ldlt_analyze(n, lp, li, &options, &f->analysis->symbolic);
        free(perm); perm = NULL;
        info->library_status = st;
        if (st != LDLT_OK)
        {
            status = MYS_LDLT_ANALYSIS;
            goto fail;
        }
        f->analysis->ap = lp;
        f->analysis->ai = li;
        lp = NULL;
        li = NULL;
        mys_ldlt_clear_cache();
        cache = f->analysis;
        ++cache->refs;
    }
    options.user_perm = NULL;
    lx = malloc((size_t)nl * sizeof(*lx));
    if (!lx)
    {
        status = MYS_LDLT_NOMEM;
        goto fail;
    }
    ldlt_offset p = 0;
    for (int32_t j = 0; j < n; ++j)
    {
        ldlt_offset first = ap[j + 1] - 1 - (f->analysis->ap[j + 1] - f->analysis->ap[j]);
        for (ldlt_offset k = first; k < ap[j + 1] - 1; ++k)
            lx[p++] = ax[k];
    }
    ldlt_status st = ldlt_factorize(f->analysis->symbolic, f->analysis->ap,
                                    f->analysis->ai, lx, &options, &f->numeric);
    info->library_status = st;
    if (st != LDLT_OK)
    {
        status = MYS_LDLT_FACTOR;
        goto fail;
    }
    status = check_pivots(f, ap, ai, ax, maxratio, info);
    if (status != MYS_LDLT_OK)
        goto fail;
    *handle = f;
    free(lx);
    return MYS_LDLT_OK;
fail:
    if (f)
    {
        ldlt_free_numeric(f->numeric);
        release_analysis(f->analysis);
        free(f);
    }
    free(lp);
    free(li);
    free(lx);
    free(perm);
    return status;
}

static int residual(int32_t n, const ldlt_offset *ap, const int32_t *ai, const double *ax,
                    const double *b, const double *x, double *r, double *backward_error)
{
    long double rn = 0, an = 0, xn = 0, bn = 0, componentwise = 0;
    for (int32_t i = 0; i < n; ++i)
    {
        if (!isfinite(x[i]))
            return MYS_LDLT_NUMERIC;
        xn = fmaxl(xn, fabsl(x[i]));
        bn = fmaxl(bn, fabsl(b[i]));
    }
    for (int32_t i = 0; i < n; ++i)
    {
        long double sum = 0, rownorm = 0, denom = fabsl(b[i]);
        for (ldlt_offset k = ap[i] - 1; k < ap[i + 1] - 1; ++k)
        {
            long double term = (long double)ax[k] * x[ai[k] - 1];
            sum += term;
            denom += fabsl(term);
            rownorm += fabsl(ax[k]);
        }
        long double ri = (long double)b[i] - sum;
        r[i] = (double)ri;
        if (!isfinite(r[i]))
            return MYS_LDLT_NUMERIC;
        rn = fmaxl(rn, fabsl(ri));
        an = fmaxl(an, rownorm);
        if (denom > 0)
            componentwise = fmaxl(componentwise, fabsl(ri) / denom);
    }
    long double denom = an * xn + bn;
    long double normwise = denom > 0 ? rn / denom : rn;
    *backward_error = (double)fmaxl(normwise, componentwise);
    return normwise <= 1e-10L && componentwise <= 1e-8L ? MYS_LDLT_OK : MYS_LDLT_RESIDUAL;
}

int mys_ldlt_solve(void *handle, const ldlt_offset *ap, const int32_t *ai,
                   const double *ax, double *b, double *backward_error)
{
    if (!backward_error)
        return MYS_LDLT_INPUT;
    *backward_error = INFINITY;
    if (!handle || !ap || !ai || !ax || !b)
        return MYS_LDLT_INPUT;
    mys_factor *f = handle;
    int32_t n = f->analysis->n;
    for (int32_t i = 0; i < n; ++i)
        if (!isfinite(b[i]))
            return MYS_LDLT_NUMERIC;
    double *x = malloc((size_t)n * sizeof(*x)), *r = malloc((size_t)n * sizeof(*r));
    if (!x || !r)
    {
        free(x);
        free(r);
        return MYS_LDLT_NOMEM;
    }
    memcpy(x, b, (size_t)n * sizeof(*x));
    int status = MYS_LDLT_SOLVE;
    if (ldlt_solve(f->numeric, 1, x, n) != LDLT_OK)
        goto done;
    for (int iteration = 0; iteration <= 2; ++iteration)
    {
        status = residual(n, ap, ai, ax, b, x, r, backward_error);
        if (status != MYS_LDLT_RESIDUAL || iteration == 2)
            break;
        if (ldlt_solve(f->numeric, 1, r, n) != LDLT_OK)
        {
            status = MYS_LDLT_SOLVE;
            break;
        }
        for (int32_t i = 0; i < n; ++i)
            x[i] += r[i];
    }
    if (status == MYS_LDLT_OK)
        memcpy(b, x, (size_t)n * sizeof(*x));
done:
    free(x);
    free(r);
    return status;
}

#else

int mys_ldlt_factor(int32_t n, ldlt_offset nnz, const ldlt_offset *ap, const int32_t *ai,
                    const double *ax, int32_t nmap, const int32_t *map,
                    int32_t nthreads, double maxratio, void **handle, mys_ldlt_info *info)
{
    (void)n;
    (void)nnz;
    (void)ap;
    (void)ai;
    (void)ax;
    (void)nmap;
    (void)map;
    (void)nthreads;
    (void)maxratio;
    *handle = NULL;
    memset(info, 0, sizeof(*info));
    return MYS_LDLT_UNAVAILABLE;
}

int mys_ldlt_solve(void *handle, const ldlt_offset *ap, const int32_t *ai,
                   const double *ax, double *b, double *backward_error)
{
    (void)handle;
    (void)ap;
    (void)ai;
    (void)ax;
    (void)b;
    *backward_error = INFINITY;
    return MYS_LDLT_UNAVAILABLE;
}

void mys_ldlt_free(void **handle) { *handle = NULL; }
void mys_ldlt_clear_cache(void) {}

#endif
