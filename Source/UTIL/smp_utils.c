/*
##################################################################################################################################
Begin MIT license text.
_______________________________________________________________________________________________________

Copyright 2022 Dr William R Case, Jr (mystransolver@gmail.com)

Permission is hereby granted, free of charge, to any person obtaining a copy of the Software and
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
#if defined(__linux__) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif

#include <limits.h>
#include <stdlib.h>

#if defined(_WIN32)
#ifndef _WIN32_WINNT
#define _WIN32_WINNT 0x0601
#endif
#include <windows.h>
#include <stddef.h>
#elif defined(__APPLE__) || defined(__FreeBSD__)
#include <sys/types.h>
#include <sys/sysctl.h>
#elif defined(__linux__)
#include <ctype.h>
#include <errno.h>
#include <stdint.h>
#include <stdio.h>

static int parse_cpu_id(const char **text, int *cpu)
{
    char *end;
    if (!isdigit((unsigned char)**text))
        return 0;
    errno = 0;
    long value = strtol(*text, &end, 10);
    if (errno || value < 0 || value > INT_MAX)
        return 0;
    *cpu = (int)value;
    *text = end;
    return 1;
}

static int linux_physical_core_count(void)
{
    FILE *online = fopen("/sys/devices/system/cpu/online", "r");
    char *line = NULL;
    size_t length = 0, ncores = 0;
    int *cores = NULL;
    int result = 0;
    if (!online)
        return 0;
    if (getline(&line, &length, online) <= 0)
        goto cleanup;

    const char *next = line;
    for (;;)
    {
        int first, last;
        if (!parse_cpu_id(&next, &first))
            goto cleanup;
        last = first;
        if (*next == '-')
        {
            ++next;
            if (!parse_cpu_id(&next, &last) || last < first)
                goto cleanup;
        }

        for (int cpu = first;; ++cpu)
        {
            char path[128], siblings[64];
            snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list", cpu);
            FILE *topology = fopen(path, "r");
            if (!topology)
                goto cleanup;
            int ok = fgets(siblings, sizeof(siblings), topology) != NULL;
            fclose(topology);
            if (!ok)
                goto cleanup;

            /* The first sibling identifies a core even when that sibling is offline. */
            const char *sibling = siblings;
            int core;
            if (!parse_cpu_id(&sibling, &core))
                goto cleanup;
            if (*sibling != ',' && *sibling != '-' && *sibling != '\n' && *sibling != '\0')
                goto cleanup;
            size_t i;
            for (i = 0; i < ncores && cores[i] != core; ++i)
                ;
            if (i == ncores)
            {
                if (ncores == INT_MAX || ncores >= SIZE_MAX / sizeof(*cores))
                    goto cleanup;
                int *grown = realloc(cores, (ncores + 1) * sizeof(*cores));
                if (!grown)
                    goto cleanup;
                cores = grown;
                cores[ncores++] = core;
            }
            if (cpu == last)
                break;
        }

        if (*next != ',')
            break;
        ++next;
    }
    if (*next == '\n')
        ++next;
    if (*next == '\0')
        result = (int)ncores;

cleanup:
    free(cores);
    free(line);
    fclose(online);
    return result;
}
#endif

#if defined(_STATIC_OPENBLAS)
#include <cblas.h>
#elif defined(_STATIC_MKL)
#include <mkl.h>
#elif defined(_STATIC_BLIS)
#include <blis.h>
#endif

int mystran_physical_core_count(void)
{
#if defined(_WIN32)
    DWORD length = 0;
    if (GetLogicalProcessorInformationEx(RelationProcessorCore, NULL, &length) ||
        GetLastError() != ERROR_INSUFFICIENT_BUFFER || length == 0)
        return 0;
    unsigned char *buffer = malloc(length);
    if (!buffer)
        return 0;
    int count = 0;
    if (GetLogicalProcessorInformationEx(RelationProcessorCore,
                                        (PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX)buffer, &length))
    {
        size_t offset = 0;
        while (offset < length)
        {
            SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX *entry =
                (SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX *)(buffer + offset);
            size_t header = offsetof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX, Processor);
            if (length - offset < header || entry->Size < header || entry->Size > length - offset)
            {
                count = 0;
                break;
            }
            if (entry->Relationship == RelationProcessorCore)
            {
                if (count == INT_MAX)
                {
                    count = 0;
                    break;
                }
                ++count;
            }
            offset += entry->Size;
        }
    }
    free(buffer);
    return count;
#elif defined(__APPLE__) || defined(__FreeBSD__)
    int count = 0;
    size_t length = sizeof(count);
#if defined(__APPLE__)
    const char *name = "hw.physicalcpu";
#else
    const char *name = "kern.smp.cores";
#endif
    if (sysctlbyname(name, &count, &length, NULL, 0) != 0 || length != sizeof(count) || count < 1)
        return 0;
    return count;
#elif defined(__linux__)
    return linux_physical_core_count();
#else
    return 0;
#endif
}

int mystran_set_blas_threads(int nthreads)
{
    if (nthreads < 1)
        return -1;
#if defined(_STATIC_OPENBLAS)
    openblas_set_num_threads(nthreads);
#elif defined(_STATIC_MKL)
    mkl_set_num_threads(nthreads);
#elif defined(_STATIC_BLIS)
    bli_thread_set_num_threads(nthreads);
#elif defined(_STATIC_BLAS) || defined(_STATIC_REFBLAS)
    /* Reference BLAS is serial; there is no runtime state to change. */
    (void)nthreads;
#else
    /* ATLAS and unidentified providers have no supported runtime setter. */
    return 1;
#endif
    return 0;
}
