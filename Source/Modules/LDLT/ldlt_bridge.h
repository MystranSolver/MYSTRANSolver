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
#ifndef MYSTRAN_LDLT_BRIDGE_H
#define MYSTRAN_LDLT_BRIDGE_H

#include <stdint.h>
#include "include/ldlt/offset.h"

enum
{
    MYS_LDLT_OK = 0,
    MYS_LDLT_UNAVAILABLE,
    MYS_LDLT_INPUT,
    MYS_LDLT_UNSYMMETRIC,
    MYS_LDLT_NOMEM,
    MYS_LDLT_ORDERING,
    MYS_LDLT_ANALYSIS,
    MYS_LDLT_FACTOR,
    MYS_LDLT_HELD,
    MYS_LDLT_RATIO,
    MYS_LDLT_NUMERIC,
    MYS_LDLT_SOLVE,
    MYS_LDLT_RESIDUAL
};

typedef struct
{
    int32_t row, negative, held, pairs, delayed, reused, grouped, threads, library_status;
    int64_t lnz;
    double max_ratio;
} mys_ldlt_info;

int mys_ldlt_factor(int32_t n, ldlt_offset nnz, const ldlt_offset *ap, const int32_t *ai,
                    const double *ax, int32_t nmap, const int32_t *map,
                    int32_t nthreads, double maxratio, void **handle, mys_ldlt_info *info);
int mys_ldlt_solve(void *handle, const ldlt_offset *ap, const int32_t *ai,
                   const double *ax, double *b, double *backward_error);
void mys_ldlt_free(void **handle);
void mys_ldlt_clear_cache(void);

#endif
