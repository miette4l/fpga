/*
 * bp.h - min-sum belief propagation decoder, plain C, no heap.
 *
 * C port of bp_cpp (BP_Decoder in src/bp.cpp). The arithmetic and the order
 * of every floating-point operation are kept the same as the C++ version so
 * that both produce the same numbers.
 *
 * The parity check matrix is not passed in at run time. It is compiled in
 * from pcm_data.h, which make_header.py generates from H_matrix.txt.
 */
#ifndef BP_H
#define BP_H
 
#include <stdint.h>
#include "pcm_data.h"

/* Uncomment for the profiled build (or pass -DBP_PROFILE to every file). */
/* #define BP_PROFILE */
 
/* Scaling factor applied to check-to-bit messages. 1.0f = plain min-sum,
 * which is what the C++ version uses. */
#ifndef BP_ALPHA
#define BP_ALPHA 1.0f
#endif
 
typedef struct {
    int converged;   /* 1 if the estimated error reproduces the syndrome */
    int iterations;  /* iterations actually run                          */
} bp_result_t;
 
/*
 * Run BP for one syndrome.
 *
 *   syndrome        PCM_NUM_CHECKS entries, each 0 or 1
 *   channel_llr     PCM_NUM_BITS entries, log((1-p)/p) for each bit
 *                   (pcm_channel_llr from pcm_data.h is the usual argument)
 *   max_iterations  iteration limit
 *
 * Results are left in bp_llrs[] and bp_error[] until the next call.
 */
bp_result_t bp_decode(const uint8_t *syndrome,
                      const float *channel_llr,
                      int max_iterations);
 
/* Outputs of the most recent bp_decode() call. */
extern float   bp_llrs[PCM_NUM_BITS];   /* posterior LLR per bit  (final_llrs) */
extern uint8_t bp_error[PCM_NUM_BITS];  /* hard decision per bit  (e_BP)       */

/*
 * Min-sum check node update on its own, for timing against the Verilog CNU.
 * Same arithmetic as step 2 of the check sweep, but the inputs t[] are
 * already extrinsic values in a contiguous array: no gathering of bit
 * beliefs, no message store, no fold-back. That matches what
 * bp_check_node_pipe.v does (inputs on a bus, messages out on a bus).
 *   t[deg]      bit-to-check values
 *   syn_factor  +1.0f if the syndrome bit is 0, -1.0f if it is 1
 *   out[deg]    check-to-bit messages
 */
void bp_cnu_kernel(const float *t, int deg, float syn_factor, float *out);

#ifdef BP_PROFILE
/*
 * Ticks spent in each phase, added up over every bp_decode() call since the
 * last bp_prof_reset(). Each phase is bracketed by two bp_ticks() reads, so
 * subtract (reads - 1) x the timer's own cost when interpreting them; the
 * test program does this. "sweep" is one pass over all checks: for each
 * check, subtract old message (step 1), min-sum update (step 2), store and
 * fold into the bit beliefs (step 3).
 */
typedef struct {
    uint64_t setup;   /* copying priors, clearing messages */
    uint64_t sweep;   /* check sweep, all checks           */
    uint64_t hard;    /* hard decision                     */
    uint64_t term;    /* syndrome / convergence check      */
    uint32_t iters;   /* sweeps run                        */
    uint32_t decodes; /* bp_decode() calls                 */
} bp_prof_t;

extern bp_prof_t bp_prof;
void bp_prof_reset(void);
#endif

#endif /* BP_H */