#pragma once

#ifdef __linux__
#include <pthread.h>
#include <sched.h>
#elif defined(_WIN32)
#include <windows.h>
#endif

namespace hardcores
{
    inline void bind_to_core(int core_id)
    {
#ifdef __linux__
        cpu_set_t cpuset;
        CPU_ZERO(&cpuset);
        CPU_SET(core_id, &cpuset);
        pthread_setaffinity_np(pthread_self(), sizeof(cpu_set_t), &cpuset);
#elif defined(_WIN32)
        SetThreadAffinityMask(GetCurrentThread(), 1LL << core_id);
#endif
    }

    template <typename T>
    inline void doNotOptimizeAway(const T &value)
    {
#if defined(__GNUC__) || defined(__clang__)
        // __asm__ вместо asm: форма с подчёркиваниями работает и в -std=c++20
        // без GNU-расширений (-pedantic не ругается).
        __asm__ __volatile__("" : : "g"(value) : "memory");
#else
        // Для MSVC — заставляем компилятор думать, что мы модифицируем память
        const volatile T *dummy = &value;
        (void)dummy;
#endif
    }
} // namespace hardcores