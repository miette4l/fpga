/*
 * main_shots.c - decode every fixed shot in pcm_data.h, check the results
 * against the expected checksum, and report cycles per decode.
 *
 * Use this instead of main.c (not as well: both define main()).
 *
 *   Laptop:
 *       gcc -O2 -DBP_HOST -o bp_shots main_shots.c bp.c && ./bp_shots
 *       gcc -O2 -DBP_HOST -DBP_PROFILE -o bp_shots_prof main_shots.c bp.c
 *
 *   MicroBlaze V (Vitis app): add bp.c, bp.h, bp_timer.h, main_shots.c and
 *   pcm_data.h to src. Build once as is (headline numbers), then once with
 *   BP_PROFILE defined for the breakdown by phase: either -DBP_PROFILE for
 *   the whole app, or uncomment the #define BP_PROFILE line in bp.h (bp.c
 *   and main_shots.c both need it). Both builds must print "checksum ... PASS".
 *
 * Options (define on the command line or here):
 *   BP_PROFILE        time each phase of every iteration
 *   BP_PRINT_SHOTS=0  skip the per-shot lines (they are slow over JTAG UART)
 *   BP_CNU_REPEATS    repeats of the isolated CNU benchmark (default 20)
 */
#include <stdint.h>
#include <string.h>

#include "bp.h"
#include "bp_timer.h"
#include "pcm_data.h"

#ifndef BP_PRINT_SHOTS
#define BP_PRINT_SHOTS 1
#endif
#ifndef BP_CNU_REPEATS
#define BP_CNU_REPEATS 20
#endif

#ifdef BP_HOST
#include <stdio.h>
#define PRINT printf
#define NL "\n"
#define PLATFORM_NAME "laptop build"
#else
#include "xil_printf.h"
#define PRINT xil_printf
#define NL "\r\n"
#define PLATFORM_NAME "MicroBlaze V bare-metal build"
#endif

#ifdef BP_PROFILE
#define PROFILE_NAME "profiled"
#else
#define PROFILE_NAME "not profiled"
#endif

/* ---- checksum: same per-decode function as main.c --------------------- */

static uint32_t fnv1a_byte(uint32_t h, uint32_t byte)
{
    return (h ^ (byte & 0xFFu)) * 16777619u;
}

static uint32_t result_checksum(const bp_result_t *res)
{
    uint32_t h = 2166136261u;
    int b, k;

    h = fnv1a_byte(h, (uint32_t)res->converged);
    h = fnv1a_byte(h, (uint32_t)res->iterations);
    h = fnv1a_byte(h, (uint32_t)res->iterations >> 8);
    for (b = 0; b < PCM_NUM_BITS; ++b) {
        uint32_t bits;
        memcpy(&bits, &bp_llrs[b], sizeof bits);
        if (bp_llrs[b] != bp_llrs[b]) {
            bits = 0x7FC00000u;
        }
        for (k = 0; k < 4; ++k) {
            h = fnv1a_byte(h, bits >> (8 * k));
        }
        h = fnv1a_byte(h, bp_error[b]);
    }
    return h;
}

static uint32_t fold(uint32_t total, uint32_t h)
{
    int k;
    for (k = 0; k < 4; ++k) {
        total = fnv1a_byte(total, h >> (8 * k));
    }
    return total;
}

/* ---- printing helpers (xil_printf has no %f and no 64-bit %u) --------- */

/* Print num/den with one decimal place. */
static void print_ratio1(uint64_t num, uint64_t den)
{
    uint64_t tenths;
    if (den == 0) {
        PRINT("-");
        return;
    }
    tenths = (num * 10u + den / 2u) / den;
    PRINT("%u.%u", (unsigned)(tenths / 10u), (unsigned)(tenths % 10u));
}

static void print_p(uint32_t ppm)
{
    PRINT("%u.%04u", (unsigned)(ppm / 1000000u), (unsigned)((ppm % 1000000u) / 100u));
}

/* ---- timer overhead ----------------------------------------------------- */

/* Smallest gap between two back-to-back reads: the cost of one measurement. */
static uint32_t timer_overhead(void)
{
    uint32_t best = 0xFFFFFFFFu;
    int i;
    for (i = 0; i < 100; ++i) {
        uint32_t a = bp_ticks();
        uint32_t b = bp_ticks();
        if ((uint32_t)(b - a) < best) {
            best = (uint32_t)(b - a);
        }
    }
    return best;
}

#ifdef BP_PROFILE
static uint64_t minus_overhead(uint64_t ticks, uint64_t n_intervals, uint32_t ovh)
{
    uint64_t sub = n_intervals * (uint64_t)ovh;
    return (ticks > sub) ? ticks - sub : 0;
}
#endif

/* ---- working buffers ------------------------------------------------------ */

static uint8_t syndrome[PCM_NUM_CHECKS];
static float   channel[PCM_NUM_BITS];

/* For the isolated CNU benchmark: every check's extrinsic inputs laid out
 * contiguously, as a hardware CNU would receive them on its input bus. */
static float cnu_in[PCM_NUM_EDGES];
static float cnu_out[PCM_NUM_EDGES];

static void unpack_syndrome(int shot)
{
    const uint8_t *p = &pcm_shot_syndrome[shot * PCM_SYNDROME_BYTES];
    int c;
    for (c = 0; c < PCM_NUM_CHECKS; ++c) {
        syndrome[c] = (uint8_t)((p[c >> 3] >> (c & 7)) & 1u);
    }
}

typedef struct {
    uint32_t shots, converged;
    uint64_t iters, ticks;
    uint32_t tmin, tmax;
    uint32_t imax;
} group_stats_t;

static group_stats_t gs[PCM_NUM_GROUPS];

int main(void)
{
    uint32_t total = 2166136261u;
    uint32_t ovh;
    int shot, g, b;

    PRINT(NL "BP decoder, fixed shots (" PLATFORM_NAME ", " PROFILE_NAME ")" NL);
    PRINT("code: %s" NL, PCM_NAME);
    PRINT("size: %d checks, %d bits, %d edges, max %d iterations, %d shots" NL,
          PCM_NUM_CHECKS, PCM_NUM_BITS, PCM_NUM_EDGES, PCM_MAX_ITER, PCM_NUM_SHOTS);

    ovh = timer_overhead();
    PRINT("timer overhead: %u " BP_TICK_NAME " per read pair (subtracted below)" NL,
          (unsigned)ovh);

    for (g = 0; g < PCM_NUM_GROUPS; ++g) {
        gs[g].tmin = 0xFFFFFFFFu;
    }

#if BP_PRINT_SHOTS
    PRINT("shot,p_ppm,converged,iterations," BP_TICK_NAME ",checksum" NL);
#endif

#ifdef BP_PROFILE
    bp_prof_t pg[PCM_NUM_GROUPS];
    memset(pg, 0, sizeof pg);
#endif

    for (shot = 0; shot < PCM_NUM_SHOTS; ++shot) {
        bp_result_t res;
        uint32_t t0, t1, dt, h;

        g = pcm_shot_group[shot];
        unpack_syndrome(shot);
        for (b = 0; b < PCM_NUM_BITS; ++b) {
            channel[b] = pcm_group_llr[g];
        }

#ifdef BP_PROFILE
        bp_prof_reset();
#endif
        t0 = bp_ticks();
        res = bp_decode(syndrome, channel, PCM_MAX_ITER);
        t1 = bp_ticks();
        dt = (uint32_t)(t1 - t0);
        dt = (dt > ovh) ? dt - ovh : 0;

#ifdef BP_PROFILE
        pg[g].setup += bp_prof.setup;
        pg[g].sweep += bp_prof.sweep;
        pg[g].hard  += bp_prof.hard;
        pg[g].term  += bp_prof.term;
        pg[g].iters += bp_prof.iters;
        pg[g].decodes += bp_prof.decodes;
#endif

        h = result_checksum(&res);
        total = fold(total, h);

        gs[g].shots++;
        gs[g].converged += (uint32_t)res.converged;
        gs[g].iters += (uint64_t)res.iterations;
        gs[g].ticks += dt;
        if (dt < gs[g].tmin) gs[g].tmin = dt;
        if (dt > gs[g].tmax) gs[g].tmax = dt;
        if ((uint32_t)res.iterations > gs[g].imax) gs[g].imax = (uint32_t)res.iterations;

#if BP_PRINT_SHOTS
        PRINT("%d,%u,%d,%d,%u,0x%08x" NL, shot, (unsigned)pcm_group_p_ppm[g],
              res.converged, res.iterations, (unsigned)dt, (unsigned)h);
#endif
    }

    /* ---- correctness ------------------------------------------------------ */
    PRINT(NL "checksum over all shots: 0x%08x, expected 0x%08x: %s" NL,
          (unsigned)total, (unsigned)PCM_EXPECTED_CHECKSUM,
          (total == PCM_EXPECTED_CHECKSUM) ? "PASS" : "FAIL");

    /* ---- per-group summary -------------------------------------------------- */
    PRINT(NL "per error rate (" BP_TICK_NAME "):" NL);
    PRINT("p       shots conv  mean_iter max_iter  mean/decode  min/decode  max/decode  per_iteration" NL);
    for (g = 0; g < PCM_NUM_GROUPS; ++g) {
        print_p(pcm_group_p_ppm[g]);
        PRINT("  %5u %4u  ", (unsigned)gs[g].shots, (unsigned)gs[g].converged);
        print_ratio1(gs[g].iters, gs[g].shots);
        PRINT("  %8u  ", (unsigned)gs[g].imax);
        print_ratio1(gs[g].ticks, gs[g].shots);
        PRINT("  %10u  %10u  ", (unsigned)gs[g].tmin, (unsigned)gs[g].tmax);
        print_ratio1(gs[g].ticks, gs[g].iters);
        PRINT(NL);
    }

#ifdef BP_PROFILE
    /* ---- breakdown by phase --------------------------------------------------- */
    PRINT(NL "breakdown by phase, per iteration (" BP_TICK_NAME ", timer cost removed):" NL);
    PRINT("p       setup/decode  sweep/iter  sweep/check  hard/iter  term/iter  sweep_share%%" NL);
    for (g = 0; g < PCM_NUM_GROUPS; ++g) {
        const uint64_t it = pg[g].iters, dc = pg[g].decodes;
        const uint64_t setup = minus_overhead(pg[g].setup, dc, ovh);
        const uint64_t sweep = minus_overhead(pg[g].sweep, it, ovh);
        const uint64_t hard  = minus_overhead(pg[g].hard,  it, ovh);
        const uint64_t term  = minus_overhead(pg[g].term,  it, ovh);
        print_p(pcm_group_p_ppm[g]);
        PRINT("  ");
        print_ratio1(setup, dc);
        PRINT("        ");
        print_ratio1(sweep, it);
        PRINT("      ");
        print_ratio1(sweep, it * PCM_NUM_CHECKS);
        PRINT("        ");
        print_ratio1(hard, it);
        PRINT("      ");
        print_ratio1(term, it);
        PRINT("      ");
        print_ratio1(sweep * 100u, setup + sweep + hard + term);
        PRINT(NL);
    }
#endif

    /* ---- isolated CNU, for comparison with bp_check_node_pipe.v -------------- */
    {
        uint64_t best = 0xFFFFFFFFFFFFFFFFull;
        int r, c;

        /* Inputs: each check's extrinsic values from the last decode's
         * beliefs, so the data (and its branches) look like real decoding. */
        for (c = 0; c < PCM_NUM_CHECKS; ++c) {
            int e;
            for (e = pcm_csr_ptr[c]; e < pcm_csr_ptr[c + 1]; ++e) {
                cnu_in[e] = bp_llrs[pcm_csr_idx[e]];
            }
        }
        for (r = 0; r < BP_CNU_REPEATS; ++r) {
            uint32_t t0 = bp_ticks();
            for (c = 0; c < PCM_NUM_CHECKS; ++c) {
                const int s = pcm_csr_ptr[c];
                bp_cnu_kernel(&cnu_in[s], pcm_csr_ptr[c + 1] - s,
                              (pcm_shot_syndrome[c >> 3] >> (c & 7)) & 1u ? -1.0f : 1.0f,
                              &cnu_out[s]);
            }
            {
                uint32_t dt = (uint32_t)(bp_ticks() - t0);
                dt = (dt > ovh) ? dt - ovh : 0;
                if (dt < best) best = dt;
            }
        }
        PRINT(NL "isolated min-sum CNU (no gather, no store-back), best of %d:" NL,
              BP_CNU_REPEATS);
        PRINT("  all %d checks: %u " BP_TICK_NAME ", per check: ", PCM_NUM_CHECKS,
              (unsigned)best);
        print_ratio1(best, PCM_NUM_CHECKS);
        PRINT(NL);
        PRINT("  Verilog CNU (bp_check_node_pipe.v): 3-cycle latency, 1 check/cycle," NL);
        PRINT("  so %d checks take about %d cycles at the PL clock" NL,
              PCM_NUM_CHECKS, PCM_NUM_CHECKS + 2);
        /* keep the outputs alive so the benchmark is not optimised away */
        {
            uint32_t x = 0, bits;
            for (c = 0; c < PCM_NUM_EDGES; ++c) {
                memcpy(&bits, &cnu_out[c], sizeof bits);
                x ^= bits;
            }
            PRINT("  (output xor 0x%08x)" NL, (unsigned)x);
        }
    }

    PRINT("done" NL);
    return 0;
}
