#!/usr/bin/env python3
"""Build the [[144,12,12]] Gross code test set for the bare-metal BP decoder.

Writes pcm_data.h with:
  - H_X of the Gross code (72 checks x 144 bits, every check degree 6),
  - a fixed set of shots: random Z errors at a few physical error rates,
    with their syndromes packed 8 checks per byte,
  - one channel LLR per error-rate group,
  - the checksum the decoder must reproduce over all shots, computed here by
    a float32 copy of bp.c (same operations, same order).

It also decodes every shot with ldpc's BpDecoder as an independent check of
the decoding outcome, and writes H_matrix.txt and shots.csv for reference.

    pip install numpy ldpc
    python3 make_gross_shots.py                       # defaults below
    python3 make_gross_shots.py --p 0.01 0.03 0.05 --shots 100 --max-iter 50

Noise model: code capacity. Each of the 144 qubits gets a Z error with
probability p, independently; the syndrome is H_X e mod 2.
"""
import argparse
import struct
import sys

import numpy as np

from make_header import build_sparse, c_array, fmt_float, llr_from_p

# ---------------------------------------------------------------------------
# Code
# ---------------------------------------------------------------------------

def gross_code_hx():
    """H_X = [A | B] for the bivariate bicycle code with l=12, m=6,
    A = x^3 + y + y^2, B = y^3 + x + x^2 (Bravyi et al., Nature 2024)."""
    l, m = 12, 6
    S = lambda n: np.roll(np.eye(n, dtype=np.uint8), 1, axis=1)
    x = np.kron(S(l), np.eye(m, dtype=np.uint8))
    y = np.kron(np.eye(l, dtype=np.uint8), S(m))
    mp = lambda M, k: np.linalg.matrix_power(M.astype(np.int64), k) % 2
    A = (mp(x, 3) + mp(y, 1) + mp(y, 2)) % 2
    B = (mp(y, 3) + mp(x, 1) + mp(x, 2)) % 2
    return np.hstack([A, B]).astype(np.uint8)


def gf2_rank(M):
    M = M.copy() % 2
    r = 0
    rows, cols = M.shape
    for c in range(cols):
        piv = [i for i in range(r, rows) if M[i, c]]
        if not piv:
            continue
        M[[r, piv[0]]] = M[[piv[0], r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        r += 1
    return r


# ---------------------------------------------------------------------------
# float32 copy of bp.c (serial checkwise min-sum), used for the checksum
# ---------------------------------------------------------------------------
F = np.float32


def bp_reference(csr_ptr, csr_idx, syndrome, llr0, max_iter, alpha=F(1.0)):
    n_checks = len(csr_ptr) - 1
    llrs = [F(v) for v in llr0]
    msgs = [F(0.0)] * len(csr_idx)
    for it in range(max_iter):
        for c in range(n_checks):
            s, e = csr_ptr[c], csr_ptr[c + 1]
            if e == s:
                continue
            if e - s == 1:
                b = csr_idx[s]
                t = F(llrs[b] - msgs[s])
                msgs[s] = F(0.0)
                llrs[b] = t
                continue
            sf = F(1.0) if syndrome[c] == 0 else F(-1.0)
            m1 = m2 = F(np.inf)
            arg = -1
            neg = 0
            for k in range(s, e):
                t = F(llrs[csr_idx[k]] - msgs[k])
                a = F(abs(t))
                if t < 0:
                    neg += 1
                if a < m1:
                    m2, m1, arg = m1, a, k
                elif a < m2:
                    m2 = a
            tot = F(-1.0) if (neg & 1) else F(1.0)
            for k in range(s, e):
                b = csr_idx[k]
                t = F(llrs[b] - msgs[k])
                bs = F(1.0) if t >= 0 else F(-1.0)
                se = F(tot * bs)
                mn = m2 if k == arg else m1
                nm = F(F(F(sf * alpha) * se) * mn)
                msgs[k] = nm
                llrs[b] = F(t + nm)
        err = [1 if v <= 0 else 0 for v in llrs]
        ok = True
        for c in range(n_checks):
            par = 0
            for k in range(csr_ptr[c], csr_ptr[c + 1]):
                par ^= err[csr_idx[k]]
            if par != syndrome[c]:
                ok = False
                break
        if ok:
            return 1, it + 1, llrs, err
    return 0, max_iter, llrs, err


def fnv(h, byte):
    return ((h ^ (byte & 0xFF)) * 16777619) & 0xFFFFFFFF


def shot_checksum(conv, iters, llrs, err):
    """Same as result_checksum() in main.c."""
    h = 2166136261
    h = fnv(h, conv)
    h = fnv(h, iters)
    h = fnv(h, iters >> 8)
    for v, e in zip(llrs, err):
        bits = struct.unpack("<I", struct.pack("<f", float(v)))[0]
        if v != v:
            bits = 0x7FC00000
        for k in range(4):
            h = fnv(h, bits >> (8 * k))
        h = fnv(h, e)
    return h


def fold(total, h):
    """Combine per-shot checksums the way main_shots.c does."""
    for k in range(4):
        total = fnv(total, h >> (8 * k))
    return total


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--p", type=float, nargs="+", default=[0.01, 0.03, 0.05])
    ap.add_argument("--shots", type=int, default=100, help="shots per error rate")
    ap.add_argument("--max-iter", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261202)
    ap.add_argument("-o", "--output", default="pcm_data.h")
    ap.add_argument("--no-ldpc", action="store_true", help="skip the ldpc comparison")
    args = ap.parse_args()

    H = gross_code_hx()
    n_checks, n_bits = H.shape
    assert (n_checks, n_bits) == (72, 144)
    assert set(H.sum(axis=1)) == {6} and set(H.sum(axis=0)) == {3}
    print("Gross code H_X: %d x %d, rank %d, row weight 6, column weight 3"
          % (n_checks, n_bits, gf2_rank(H)))
    np.savetxt("H_matrix.txt", H, fmt="%d")

    csr_ptr, csr_idx, _, _ = build_sparse(H.tolist())
    n_edges = len(csr_idx)

    rng = np.random.default_rng(args.seed)
    groups = []                       # (p, llr)
    shots = []                        # (group, error, syndrome)
    for g, p in enumerate(args.p):
        groups.append((p, llr_from_p(p)))
        for _ in range(args.shots):
            e = (rng.random(n_bits) < p).astype(np.uint8)
            s = (H.astype(np.int64) @ e % 2).astype(np.uint8)
            shots.append((g, e, s))
    n_shots = len(shots)

    # ---- reference decode (float32 copy of bp.c) --------------------------
    print("decoding %d shots with the float32 reference of bp.c ..." % n_shots)
    total = 2166136261
    ref = []
    for i, (g, e, s) in enumerate(shots):
        conv, iters, llrs, err = bp_reference(csr_ptr, csr_idx, s.tolist(),
                                              [groups[g][1]] * n_bits, args.max_iter)
        h = shot_checksum(conv, iters, llrs, err)
        total = fold(total, h)
        ref.append((conv, iters, np.array(err, dtype=np.uint8), h))

    # ---- independent check with ldpc --------------------------------------
    rows = []
    if not args.no_ldpc:
        from ldpc import BpDecoder
        decs = [BpDecoder(H, error_rate=p, max_iter=args.max_iter,
                          bp_method="minimum_sum", ms_scaling_factor=1.0,
                          schedule="serial") for p, _ in groups]
    print()
    print("  p      shots  conv(C)  conv(ldpc)  same outcome  same error  "
          "mean iters(C)  logical-ok proxy(C)")
    for g, (p, _) in enumerate(groups):
        idx = [i for i in range(n_shots) if shots[i][0] == g]
        convC = sum(ref[i][0] for i in idx)
        itC = np.mean([ref[i][1] for i in idx])
        # "error found = actual error" is a strict proxy for logical success
        exact = sum(1 for i in idx if ref[i][0] and np.array_equal(ref[i][2], shots[i][1]))
        if not args.no_ldpc:
            convL = sameO = sameE = 0
            for i in idx:
                est = decs[g].decode(shots[i][2])
                cl = int(decs[g].converge)
                convL += cl
                sameO += (cl == ref[i][0])
                sameE += int(np.array_equal(est, ref[i][2]))
                rows.append((i, cl, int(decs[g].iter), est))
            print("  %-6g %5d  %7d  %10d  %12d  %10d  %13.2f  %d"
                  % (p, len(idx), convC, convL, sameO, sameE, itC, exact))
        else:
            print("  %-6g %5d  %7d  %10s  %12s  %10s  %13.2f  %d"
                  % (p, len(idx), convC, "-", "-", "-", itC, exact))

    # ---- write shots.csv ----------------------------------------------------
    with open("shots.csv", "w") as fh:
        fh.write("shot,p,error_weight,syndrome_weight,converged,iterations,"
                 "error_found_equals_actual,checksum\n")
        for i, (g, e, s) in enumerate(shots):
            conv, iters, err, h = ref[i]
            fh.write("%d,%g,%d,%d,%d,%d,%d,0x%08x\n"
                     % (i, groups[g][0], e.sum(), s.sum(), conv, iters,
                        int(conv and np.array_equal(err, e)), h))

    # ---- write the header -----------------------------------------------------
    n_bytes = (n_checks + 7) // 8
    packed = []
    for g, e, s in shots:
        b = [0] * n_bytes
        for c in range(n_checks):
            if s[c]:
                b[c // 8] |= 1 << (c % 8)
        packed.extend(b)

    first_s = shots[0][2].tolist()
    lines = [
        "/*",
        " * pcm_data.h - generated by make_gross_shots.py. Do not edit by hand.",
        " *",
        " *   code    : [[144,12,12]] Gross code, H_X (l=12, m=6,",
        " *             A = x^3 + y + y^2, B = y^3 + x + x^2)",
        " *   size    : %d checks x %d bits, %d edges, every check degree 6" % (n_checks, n_bits, n_edges),
        " *   shots   : %d per p, p = %s, code-capacity Z noise, seed %d"
        % (args.shots, ", ".join("%g" % p for p, _ in groups), args.seed),
        " *   max iter: %d" % args.max_iter,
        " */",
        "#ifndef PCM_DATA_H",
        "#define PCM_DATA_H",
        "",
        "#include <stdint.h>",
        "",
        '#define PCM_NAME        "gross [[144,12,12]] H_X"',
        "#define PCM_NUM_CHECKS  %d" % n_checks,
        "#define PCM_NUM_BITS    %d" % n_bits,
        "#define PCM_NUM_EDGES   %d" % n_edges,
        "#define PCM_MAX_ITER    %d" % args.max_iter,
        "",
        "typedef uint16_t pcm_idx_t;",
        "",
        c_array("pcm_idx_t", "pcm_csr_ptr", csr_ptr, str, 16),
        c_array("pcm_idx_t", "pcm_csr_idx", csr_idx, str, 16),
        "",
        "/* ---- fixed shots ---------------------------------------------------- */",
        "#define PCM_NUM_GROUPS       %d" % len(groups),
        "#define PCM_NUM_SHOTS        %d" % n_shots,
        "#define PCM_SYNDROME_BYTES   %d   /* check c is bit (c %% 8) of byte c / 8 */" % n_bytes,
        "",
        "/* Error rate per group, in parts per million (for printing only). */",
        c_array("uint32_t", "pcm_group_p_ppm", [int(round(p * 1e6)) for p, _ in groups], str, 8),
        "/* Channel LLR per group, log((1-p)/p), the same for every bit. */",
        c_array("float", "pcm_group_llr", [l for _, l in groups], fmt_float, 6),
        "/* Group of each shot. */",
        c_array("uint8_t", "pcm_shot_group", [g for g, _, _ in shots], str, 32),
        "/* Packed syndromes, PCM_SYNDROME_BYTES per shot. */",
        c_array("uint8_t", "pcm_shot_syndrome", packed, lambda v: "0x%02x" % v, 18),
        "",
        "/* Checksum over all shots from the float32 reference of bp.c in",
        " * make_gross_shots.py. The laptop and the board must both print this. */",
        "#define PCM_EXPECTED_CHECKSUM 0x%08xu" % total,
        "",
        "/* Single-shot inputs (shot 0) so the original main.c still builds. */",
        c_array("float", "pcm_channel_llr", [groups[shots[0][0]][1]] * n_bits, fmt_float, 6),
        c_array("uint8_t", "pcm_syndrome", first_s, str, 36),
        "",
        "#endif /* PCM_DATA_H */",
    ]
    with open(args.output, "w") as fh:
        fh.write("\n".join(lines) + "\n")

    const_b = 2 * (n_checks + 1 + n_edges) + n_shots * (n_bytes + 1) + 8 * len(groups) + 4 * n_bits + n_checks
    ram_b = 4 * n_edges + 4 * n_bits + n_bits + 4 * n_bits
    print()
    print("wrote %s, H_matrix.txt, shots.csv" % args.output)
    print("  expected checksum over all shots: 0x%08x" % total)
    print("  decoder data: about %.1f KB tables + %.1f KB working arrays"
          % (const_b / 1024, ram_b / 1024))


if __name__ == "__main__":
    main()
