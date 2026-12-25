/* SPDX-License-Identifier: MIT */

#include <stdint.h>

#if defined(_WIN32)
#include <windows.h>
#include <psapi.h>
#elif defined(__linux__) || defined(__APPLE__) || defined(__FreeBSD__)
#include <sys/resource.h>
#endif

int64_t mystran_peak_memory_bytes(void)
{
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS counters;
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters)) ||
        counters.PeakWorkingSetSize > INT64_MAX)
        return -1;
    return (int64_t)counters.PeakWorkingSetSize;
#elif defined(__linux__) || defined(__APPLE__) || defined(__FreeBSD__)
    struct rusage usage;
    if (getrusage(RUSAGE_SELF, &usage) != 0 || usage.ru_maxrss < 0)
        return -1;
#if defined(__APPLE__)
    return (int64_t)usage.ru_maxrss;
#else
    if (usage.ru_maxrss > INT64_MAX / 1024)
        return -1;
    return (int64_t)usage.ru_maxrss * 1024;
#endif
#else
    return -1;
#endif
}
