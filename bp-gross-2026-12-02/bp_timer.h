/*
 * bp_timer.h - one tick counter for the decoder and the test program.
 *
 *   Laptop (-DBP_HOST): nanoseconds from clock_gettime.
 *   MicroBlaze V:       the RISC-V "time" counter, which counts processor
 *                       clock cycles. Only the low 32 bits are read, so take
 *                       differences as uint32_t (wrap-around is then harmless)
 *                       and keep each interval under 2^32 cycles (~53 s at
 *                       80 MHz).
 *
 * The "memory" clobber stops the compiler moving loads and stores across a
 * timer read at -O2, so the code between two reads is really what is timed.
 */
#ifndef BP_TIMER_H
#define BP_TIMER_H

#include <stdint.h>

#ifdef BP_HOST
#include <time.h>
#define BP_TICK_NAME "ns"
static inline uint32_t bp_ticks(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint32_t)((uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec);
}
#elif defined(__riscv)
#define BP_TICK_NAME "cycles"
static inline uint32_t bp_ticks(void)
{
    unsigned long v;
    __asm__ __volatile__("rdtime %0" : "=r"(v) : : "memory");
    return (uint32_t)v;
}
#else
#error "No tick counter for this processor. Build with -DBP_HOST on a laptop."
#endif

#endif /* BP_TIMER_H */
