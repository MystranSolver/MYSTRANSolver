/* SPDX-License-Identifier: MIT */
#ifndef LDLT_OFFSET_H
#define LDLT_OFFSET_H

#include <stdint.h>

#ifdef MYSTRAN_ILP64
typedef int64_t ldlt_offset;
#define LDLT_OFFSET_MAX INT64_MAX
#else
typedef int32_t ldlt_offset;
#define LDLT_OFFSET_MAX INT32_MAX
#endif

#endif
