# Gross code BP on MicroBlaze V: fixed shots with cycle counts (2 Dec 2026)

## Files

| File | What it is |
|---|---|
| `make_gross_shots.py` | Builds H_X of the [[144,12,12]] Gross code, draws fixed shots, decodes them with a float32 copy of `bp.c` (giving the expected checksum) and with `ldpc`, then writes `pcm_data.h`, `H_matrix.txt` and `shots.csv`. Needs `numpy` and `ldpc`, plus `make_header.py` in the same folder. |
| `pcm_data.h` | Generated: 72 checks × 144 bits, 432 edges, 300 shots (100 each at p = 0.01, 0.03, 0.05), max 50 iterations, seed 20261202. Expected checksum `0x6f826d82`. |
| `bp.c`, `bp.h` | Your serial checkwise decoder, unchanged in arithmetic. Added: optional `BP_PROFILE` phase timing, and `bp_cnu_kernel()`, the check node update on its own. |
| `bp_timer.h` | One tick counter: `rdtime` (cycles) on MicroBlaze V, ns on the laptop. |
| `main_shots.c` | Runs every shot, checks the checksum, prints per-shot cycles and per-p summaries, a phase breakdown (if profiled) and the isolated CNU benchmark. Replaces `main.c` in the Vitis app. |

## Laptop

```
python3 make_gross_shots.py                       # optional: regenerates pcm_data.h
gcc -O2 -DBP_HOST -o bp_shots main_shots.c bp.c && ./bp_shots
gcc -O2 -DBP_HOST -DBP_PROFILE -o bp_shots_prof main_shots.c bp.c && ./bp_shots_prof
```
Both must print `checksum over all shots: 0x6f826d82 ... PASS`.

## Board (Run 5, `mbv_application`)

1. Program the PL with the Run 5 bitstream (Hardware Manager or XSDB `fpga`).
2. Vitis: platform from the Run 5 `.xsa`; app with `bp.c bp.h bp_timer.h main_shots.c pcm_data.h` (not `main.c`).
3. Build at `-O2`; check the build log shows `-march=rv32imafc` (or another with `f`).
4. Run 1, headline numbers: build as is.
5. Run 2, breakdown: add `-DBP_PROFILE` (or uncomment the line at the top of `main_shots.c`), rebuild, rerun.
6. Both runs must print `PASS`. Save the full output.
7. To speed up the JTAG UART output, add `-DBP_PRINT_SHOTS=0` to skip the 300 per-shot lines.

## What it reports

- Per shot: converged, iterations, cycles (timer cost removed).
- Per p: convergence, mean/max iterations, mean/min/max cycles per decode, cycles per iteration.
- Profiled build: setup per decode, and per iteration the check sweep (all 72 checks, steps 1–3), hard decision and convergence check, plus the sweep's share of the total. The sweep per check is the like-for-like for one check's full update.
- Isolated CNU: `bp_cnu_kernel()` over all 72 checks, best of 20, inputs already contiguous and nothing written back. That is the software equivalent of `bp_check_node_pipe.v`, which takes about 74 cycles for all 72 checks (3-cycle latency, one check per clock).

Caveats for the CNU comparison: software uses 32-bit float, the Verilog uses 8-bit fixed point. And the Verilog figure is at whatever clock the PL design meets, not necessarily 80 MHz.

## Laptop results (reference, same shots)

Float32 reference = C on the laptop, bit for bit (checksum match).

| p | converged (ours) | converged (`ldpc` min-sum, serial) | mean iterations | error found = actual error |
|---|---|---|---|---|
| 0.01 | 100/100 | 100/100 | 1.1 | 100 |
| 0.03 | 99/100 | 95/100 | 2.9 | 98 |
| 0.05 | 94/100 | 41/100 | 7.7 | 91 |

Every converged shot reproduces its syndrome. `ldpc`'s schedules are not the same algorithm as ours: its "serial" is bit-wise, not check-wise layered. At p = 0.05, `ldpc` converged on 38 (parallel), 41 (serial) and 37 (serial_relative) shots out of 100, against 94 for the layered decoder. That gap is large enough to double-check, e.g. against `bp_cpp` and with an `ldpc` scaling factor below 1, before relying on it.

On the laptop, about 84–96% of decode time is in the check sweep, and the isolated CNU is about 13–15 ns per check. Board cycles will be the real numbers.
