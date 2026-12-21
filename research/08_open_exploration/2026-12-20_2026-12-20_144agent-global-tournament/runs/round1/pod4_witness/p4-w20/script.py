#!/usr/bin/env python3
"""
p4-w20 (Pod 4) -- Exact additive energy, Fourier L4, and Gowers U3 diagnostics
on record independent sets of C7^{boxtimes d}.

Run from any directory:
    CUDA_VISIBLE_DEVICES= PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > captured_output.txt

All exact quantities (zero-conflict verification, pair-sum counts, additive energy
E_add = sum_s r(s)^2, parallelepiped count P, trivial decomposition of P) use
Python/numpy integer arithmetic.  Floating point is used only for FFT diagnostics
(whose exact identities are also checked against integer E_add), rates, roots,
and ratios, and is labelled as such in the output.

Definitions (G = Z_7^d, N = 7^d, I subset G, x = 1_I):
  r(s) = #{(a,b) in I^2 : a + b = s}                      (exact integer counts)
  E_add = sum_{s in G} r(s)^2 = #{(a,b,c,d) in I^4: a+b=c+d}
  hat x(k) = sum_{v in I} omega^{k.v}                     (unnormalized DFT)
  EXACT identity: sum_k |hat x(k)|^4 = N * E_add.
  P = #{(a,h1,h2,h3) in G^4 : all 8 cube vertices a + eps.h are in I}
  Standard Gowers normalization:
      ||x||_{U3}^8 = P / N^4 = E_{a,h1,h2,h3} prod_{eps in {0,1}^3} x(a+eps.h)
      U3_standard = (P / N^4)^(1/8)
  Exact integer decomposition used to count P:
      P = sum_{c in G} E_add(S_c),  S_c = {t : c+t in I and c-t in I}
      (S_c is the difference fiber of ordered pairs with sum 2c; |S_c| = r(2c)).
      Also P = sum_{h in G} E_add(w_h) with w_h(a)=x(a)x(a+h)  (verified on d=1,2).
  NOTE: sum_k |hat x(k)|^8 is NOT ||x||_{U3}^8; it is a different Fourier L8 moment.
        The prompt's "Fourier form" is therefore reported separately as
        fourier_L8_normalized and compared with U3_standard.
"""
import hashlib
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT_DIR = os.path.join(HERE, "inputs")

RECORD_FILES = [
    ("d4_108", "seed_d4_108.txt", 4),
    ("d5_367", "seed_d5_367.txt", 5),
    ("d6_1109", "seed_d6_1109.txt", 6),
    ("d7_3686", "seed_d7_3686.txt", 7),
    ("d7_3670", "d7_WIT_STRIKE3_3670_coords.txt", 7),
    ("d8_12143", "d8_stage21_12143.txt", 8),
]
# records for which the exact parallelepiped/U3 count is computed in this script
U3_RECORDS = {"d4_108", "d5_367", "d6_1109", "d7_3686"}

# ---------------------------------------------------------------------------
# SWAR helpers: coordinatewise addition mod 7 on (Z/7)^d, d <= 8.
# A group element is packed into a uint32 with 4 bits per coordinate.
# For a,b with nibbles in 0..6, x=a+b has nibbles 0..12; the mask trick
# subtracts 7 exactly in the lanes where x >= 7.
# ---------------------------------------------------------------------------
_C1 = np.uint32(0x11111111)
_C8 = np.uint32(0x88888888)
_C7 = np.uint32(7)


def add7(a, b):
    x = (a + b).astype(np.uint32, copy=False)
    t = ((x + _C1) & _C8) >> np.uint32(3)
    return (x - t * _C7).astype(np.uint32, copy=False)


def swar_from_coords(P, d):
    out = np.zeros(len(P), dtype=np.uint32)
    for j in range(d):
        out |= (P[:, j].astype(np.uint32) << np.uint32(4 * j))
    return out


def make_swar_tables():
    idx = np.arange(65536, dtype=np.int64)
    lut_dense = np.zeros(65536, dtype=np.int64)
    lut_neg = np.zeros(65536, dtype=np.int64)
    lut_mul4 = np.zeros(65536, dtype=np.int64)
    pw = [1, 7, 49, 343]
    for j in range(4):
        nib = (idx >> (4 * j)) & 15
        lut_dense += nib * pw[j]
        lut_neg |= ((7 - nib) % 7) << (4 * j)
        lut_mul4 |= ((4 * nib) % 7) << (4 * j)
    return lut_dense, lut_neg.astype(np.uint32), lut_mul4.astype(np.uint32)


_LUT_DENSE, _LUT_NEG, _LUT_MUL4 = make_swar_tables()


def swar_to_dense(S, d):
    lo = (S & np.uint32(0xFFFF)).astype(np.int64)
    out = _LUT_DENSE[lo]
    if d > 4:
        hi = (S >> np.uint32(16)).astype(np.int64)
        out = out + _LUT_DENSE[hi] * (7 ** 4)
    return out


def transform_swar(S, table):
    lo = (S & np.uint32(0xFFFF)).astype(np.int64)
    hi = (S >> np.uint32(16)).astype(np.int64)
    return (table[lo] | (table[hi] << np.uint32(16))).astype(np.uint32)


# ---------------------------------------------------------------------------
# Exact independent-set verifier (Python big-int bitmasks; standalone).
# ---------------------------------------------------------------------------
def verify_independent(P, d):
    M = int(P.shape[0])
    assert P.shape[1] == d
    uniq = int(len(np.unique(P, axis=0)))
    duplicates = M - uniq
    inrange = int(np.sum((P < 0) | (P >= 7)))
    bad = 0
    if inrange == 0 and M > 0:
        masks = [[0] * 7 for _ in range(d)]
        for i in range(M):
            for j in range(d):
                masks[j][int(P[i, j])] |= (1 << i)
        full = (1 << M) - 1
        for i in range(M):
            inter = full
            for j in range(d):
                a = int(P[i, j])
                inter &= (masks[j][(a - 1) % 7] | masks[j][a] | masks[j][(a + 1) % 7])
            inter &= ~(1 << i)
            bad += inter.bit_count()
    return {
        "M_parsed": M,
        "d": d,
        "unique_vertices": uniq,
        "duplicates": int(duplicates),
        "out_of_range": inrange,
        "conflicting_ordered_pairs": int(bad),
        "conflicting_unordered_pairs": int(bad // 2),
        "pass": bool(bad == 0 and duplicates == 0 and inrange == 0),
        "rate_M_pow_1_over_d": float(M ** (1.0 / d)),
    }


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_coords(path, d):
    rows = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([int(x) for x in line.split()])
    P = np.array(rows, dtype=np.int64)
    if P.size == 0:
        P = P.reshape(0, d)
    assert P.shape[1] == d, (path, P.shape, d)
    return P


# ---------------------------------------------------------------------------
# Exact additive energy via pair-sum histogram (integer bincount on uint32 sums)
# ---------------------------------------------------------------------------
def additive_energy(P, d, progress=False):
    M = len(P)
    N = 7 ** d
    C = swar_from_coords(P, d)
    counts = np.zeros(N, dtype=np.int64)
    chunk = max(1, min(M, 3_000_000 // max(1, M)))
    t0 = time.time()
    for i in range(0, M, chunk):
        A = C[i:i + chunk]
        S = add7(A[:, None], C[None, :])
        dense = swar_to_dense(S.reshape(-1), d)
        counts += np.bincount(dense, minlength=N)
        if progress:
            print("  E_add rows %d/%d (%.1fs)" % (min(M, i + chunk), M, time.time() - t0), file=sys.stderr, flush=True)
    E = int(sum(int(c) * int(c) for c in counts))
    return E, counts


def fall(n, k):
    p = 1
    for i in range(k):
        p *= n - i
    return p


def random_E_add_exact(d, M):
    """Exact E[E_add] for a uniformly random M-subset of G=(Z/7)^d.

    Derived by conditioning on a fixed sum s: the involution a <-> s-a has one
    fixed point and K=(N-1)/2 two-cycles.  For X = number of complete pairs in I
    and Y = 1_{s/2 in I}: r(s)=2X+Y,
      E[r(s)^2] = 4 E[X^2] + 4 E[XY] + E[Y]
                = 4[K (M)_2/(N)_2 + K(K-1)(M)_4/(N)_4]
                  + 4K (M)_3/(N)_3 + M/N,
    and E[E_add] = N * E[r(s)^2].
    """
    N = 7 ** d
    K = (N - 1) // 2
    val = N * (
        Fraction(4 * K * fall(M, 2), fall(N, 2))
        + Fraction(4 * K * (K - 1) * fall(M, 4), fall(N, 4))
        + Fraction(4 * K * fall(M, 3), fall(N, 3))
        + Fraction(M, N)
    )
    return val


def random_subset_coords(d, M, seed):
    rng = np.random.default_rng(seed)
    idx = rng.choice(7 ** d, size=M, replace=False)
    idx = np.sort(idx)
    coords = np.zeros((M, d), dtype=np.int64)
    rem = idx.copy()
    for j in range(d - 1, -1, -1):
        coords[:, j] = rem % 7
        rem //= 7
    return coords


# ---------------------------------------------------------------------------
# Exact Fourier diagnostics (true group FFT on (Z/7)^d; floats only)
# ---------------------------------------------------------------------------
def fourier_stats(P, d, E_add):
    M = len(P)
    N = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for row in P:
        x[tuple(int(v) for v in row)] = 1.0
    F = np.fft.fftn(x)
    m2 = np.abs(F) ** 2
    S2 = float(np.sum(m2))
    S4 = float(np.sum(m2 * m2))
    S8 = float(np.sum((m2 * m2) ** 2))
    return {
        "fourier_l2_unnormalized_sum_float": S2,
        "fourier_l4_unnormalized_sum_float": S4,
        "fourier_l8_unnormalized_sum_float": S8,
        "exact_identity_l2_N_times_M": int(N * M),
        "exact_identity_l4_N_times_E_add": int(N * E_add),
        "rel_err_l2": float(abs(S2 - N * M) / (N * M)),
        "rel_err_l4": float(abs(S4 - N * E_add) / (N * E_add)),
        "l2_identity_pass": bool(abs(S2 - N * M) <= 1e-9 * N * M),
        "l4_identity_pass": bool(abs(S4 - N * E_add) <= 1e-9 * N * E_add),
        "parseval_l4_normalized_by_N": float(E_add / N ** 3),
        "parseval_l4_normalized_by_M": float(N * E_add / M ** 4),
        "parseval_l2_normalized_by_M": float(N / M),
        # NOTE: this is a Fourier L8 moment, NOT the Gowers U3 norm
        "fourier_L8_normalized": float((S8 / N ** 8) ** (1.0 / 8.0)),
    }


# ---------------------------------------------------------------------------
# Exact parallelepiped count P = sum_c E_add(S_c) (integer arithmetic)
# ---------------------------------------------------------------------------
def build_pairdata(P, d):
    M = len(P)
    C = swar_from_coords(P, d)
    negC = transform_swar(C, _LUT_NEG)
    sum_dense = np.empty(M * M, dtype=np.int32)
    diff_swar = np.empty(M * M, dtype=np.uint32)
    pos = 0
    chunk = max(1, min(M, 500_000 // max(1, M)))
    for i in range(0, M, chunk):
        A = C[i:i + chunk]
        Ssw = add7(A[:, None], C[None, :])
        Dsw = add7(A[:, None], negC[None, :])
        Dsw = transform_swar(Dsw.reshape(-1), _LUT_MUL4).reshape(Dsw.shape)
        Sd = swar_to_dense(Ssw.reshape(-1), d)
        n = Sd.size
        sum_dense[pos:pos + n] = Sd.astype(np.int32)
        diff_swar[pos:pos + n] = Dsw.reshape(-1)
        pos += n
    assert pos == M * M
    return sum_dense, diff_swar


def _fiber_energy(A, d, N):
    """Exact E_add(A as subset of G) where A holds SWAR codes of a set/fiber.

    For s >= 24 the symmetric off-diagonal pairs i<j are enumerated once
    (contributing weight 2 to the ordered-pair sum count q(u)) and diagonals
    i=i once (weight 1), so the pair work is halved.  All arithmetic stays
    integer int64.  For s < 24 the straightforward ordered-pair count is used.
    """
    s = len(A)
    if s == 1:
        return 1
    if s == 2:
        return 6
    if s == 3:
        return 19
    if s < 24:
        S = add7(A[:, None], A[None, :])
        codes = swar_to_dense(S.reshape(-1), d)
        if codes.size > max(20000, N // 8):
            counts = np.bincount(codes, minlength=N)
            return int(np.sum(counts * counts))
        codes.sort()
        br = np.flatnonzero(codes[1:] != codes[:-1]) + 1
        starts = np.empty(br.size + 1, dtype=np.int64)
        starts[0] = 0
        starts[1:] = br
        ends = np.empty(br.size + 1, dtype=np.int64)
        ends[:-1] = br
        ends[-1] = codes.size
        cnt = ends - starts
        return int(np.sum(cnt * cnt))

    # unordered off-diagonal pairs (weight 2 in q) and diagonals (weight 1)
    rows, cols = np.triu_indices(s, 1)
    off_codes = swar_to_dense(add7(A[rows], A[cols]), d)
    diag_codes = swar_to_dense(add7(A, A), d)
    total_ordered = s * s
    if total_ordered > max(20000, N // 8):
        counts = 2 * np.bincount(off_codes, minlength=N)
        counts += np.bincount(diag_codes, minlength=N)
        return int(np.sum(counts * counts))
    uniq, c_off = np.unique(off_codes, return_counts=True)
    # baseline: each off-diagonal sum has ordered-pair count 2*c_off;
    # all s diagonal sums are distinct (a -> 2a is injective since 2 is a unit).
    E = int(4 * np.sum(c_off.astype(np.int64) ** 2)) + s
    pos = np.searchsorted(uniq, diag_codes)
    inside = pos < uniq.size
    if np.any(inside):
        p = pos[inside]
        hit = uniq[p] == diag_codes[inside]
        if np.any(hit):
            E += int(4 * np.sum(c_off[p[hit]].astype(np.int64)))
    return int(E)


def compute_parallelepiped_count(P, d, progress=False):
    t0 = time.time()
    N = 7 ** d
    sum_dense, diff_swar = build_pairdata(P, d)
    counts = np.bincount(sum_dense, minlength=N).astype(np.int64)
    E_check = int(sum(int(c) * int(c) for c in counts))
    order = np.argsort(sum_dense, kind="stable")
    sorted_diffs = diff_swar[order]
    del order, sum_dense, diff_swar
    sums_nz = np.nonzero(counts)[0]
    sizes = counts[sums_nz]
    cum = np.cumsum(sizes)
    starts = cum - sizes
    Pcount = 0
    trivial = 0
    t1 = time.time()
    for k in range(len(sums_nz)):
        s = int(sizes[k])
        a = int(starts[k])
        A = sorted_diffs[a:a + s]
        if s == 1:
            e = 1
        elif s == 2:
            e = 6
        elif s == 3:
            e = 19
        else:
            e = _fiber_energy(A, d, N)
        Pcount += e
        trivial += 2 * s * s - s
        if progress and (k + 1) % 100000 == 0:
            print("  P fibers %d/%d (%.1fs) P=%d" % (k + 1, len(sums_nz), time.time() - t1, Pcount), file=sys.stderr, flush=True)
    return {
        "P": int(Pcount),
        "E_add_recomputed_from_pairdata": int(E_check),
        "trivial_diagonal_cube_count": int(trivial),
        "nontrivial_excess": int(Pcount - trivial),
        "pair_sum_fibers_nonzero": int(len(sums_nz)),
        "max_pair_sum_fiber": int(sizes.max()) if len(sizes) else 0,
        "seconds": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Small brute-force / Fourier-side validations of the U3 normalization
# ---------------------------------------------------------------------------
def brute_P(P, d):
    x = np.zeros((7,) * d, dtype=np.int8)
    for row in P:
        x[tuple(int(v) for v in row)] = 1
    total = 0
    for h1 in itertools.product(range(7), repeat=d):
        for h2 in itertools.product(range(7), repeat=d):
            for h3 in itertools.product(range(7), repeat=d):
                prod = np.ones_like(x)
                for s1 in (0, 1):
                    for s2 in (0, 1):
                        for s3 in (0, 1):
                            sh = tuple((s1 * h1[j] + s2 * h2[j] + s3 * h3[j]) % 7 for j in range(d))
                            prod &= np.roll(x, shift=tuple(-v for v in sh), axis=tuple(range(d)))
                total += int(prod.sum())
    return total


def eadd_small(pts, d):
    counts = {}
    for a in pts:
        for b in pts:
            s = tuple((a[j] + b[j]) % 7 for j in range(d))
            counts[s] = counts.get(s, 0) + 1
    return int(sum(v * v for v in counts.values()))


def fourier_side_P_small(pts, d):
    """Exact integer check of P = sum_h E_add(w_h), w_h(a)=x(a)x(a+h)."""
    S = set(pts)
    tot = 0
    for h in itertools.product(range(7), repeat=d):
        wh = []
        for a in pts:
            b = tuple((a[j] + h[j]) % 7 for j in range(d))
            if b in S:
                wh.append(a)
        tot += eadd_small(wh, d)
    return int(tot)


def u3_validations():
    out = {}
    # d=1 calibration set {0,2,4} (maximum independent triple in C7)
    pts1 = [(0,), (2,), (4,)]
    P1 = np.array(pts1, dtype=np.int64)
    pp1 = compute_parallelepiped_count(P1, 1)
    out["d1_C7_set_0_2_4"] = {
        "points": [0, 2, 4],
        "E_add": 19,
        "E_add_over_M_cubed": 19.0 / 27.0,
        "P_fiber": pp1["P"],
        "P_brute": brute_P(P1, 1),
        "P_fourier_side_sum_h_Eadd_wh": fourier_side_P_small(pts1, 1),
        "U3_standard": float((pp1["P"] / 7 ** 4) ** (1.0 / 8.0)),
        "match_brute": pp1["P"] == brute_P(P1, 1),
        "match_fourier_side": pp1["P"] == fourier_side_P_small(pts1, 1),
        "prior_repo_stage22_u3_raw": 0.5851473229548302,
    }
    # d=2 pseudorandom 8-set (validation of fiber algorithm and Fourier-side identity)
    rng = np.random.default_rng(1)
    idx = np.sort(rng.choice(49, size=8, replace=False))
    pts2 = [tuple(int(v) for v in (t // 7, t % 7)) for t in idx]
    P2 = np.array(pts2, dtype=np.int64)
    pp2 = compute_parallelepiped_count(P2, 2)
    b2 = brute_P(P2, 2)
    out["d2_random8_seed1"] = {
        "points": [list(p) for p in pts2],
        "P_fiber": pp2["P"],
        "P_brute": int(b2),
        "P_fourier_side_sum_h_Eadd_wh": fourier_side_P_small(pts2, 2),
        "match_brute": pp2["P"] == int(b2),
        "match_fourier_side": pp2["P"] == fourier_side_P_small(pts2, 2),
    }
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    result = {
        "agent": "p4-w20",
        "pod": "pod4_witness",
        "subteam": "additive_energy_and_gowers_u3",
        "status": "computer-assisted (exact arithmetic)",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "note": "CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1; CPU only",
        },
        "definitions": {
            "group": "G = (Z/7)^d, N = 7^d; I subset G is an independent set of C7^{boxtimes d}",
            "r_s": "#{(a,b) in I^2 : a+b = s mod 7} (coordinatewise mod 7)",
            "E_add": "sum_{s in G} r(s)^2 = #{(a,b,c,d) in I^4 : a+b = c+d}",
            "hat_x": "unnormalized Fourier transform hat x(k)=sum_{v in I} omega^{k.v}",
            "fourier_L4_identity": "sum_k |hat x(k)|^4 = N * E_add (exact algebraic identity; float FFT checked)",
            "P": "#{(a,h1,h2,h3) in G^4 : all 8 vertices a + eps_1 h1 + eps_2 h2 + eps_3 h3 are in I}",
            "U3_standard": "||x||_{U3} = (P / N^4)^(1/8) = (E_{a,h1,h2,h3} prod_{eps in {0,1}^3} x(a+eps.h))^(1/8)",
            "Lambda3_prompt_suggested": "N^{-2} P (prompt's suggestion); (N^{-2}P)^(1/8) = N^{1/4} * U3_standard",
            "important_correction": "sum_k |hat x(k)|^8 is NOT ||x||_{U3}^8. The Gowers U3 norm satisfies ||x||_{U3}^8 = P/N^4 = N^{-1} sum_h ||x T_h x||_{U2}^4, not N^{-1} sum_k |hat x(k)|^8. Both Fourier L8 moment and U3 are reported separately.",
        },
        "inputs": {},
        "records": {},
        "contrasts": {},
        "u3_validations": None,
        "map_comparison": {},
        "conclusions": {},
    }

    # ---- validations / calibration ----
    result["u3_validations"] = u3_validations()

    # ---- record codes ----
    loaded = {}
    for name, fname, d in RECORD_FILES:
        path = os.path.join(INPUT_DIR, fname)
        P = load_coords(path, d)
        loaded[name] = (P, d)
        v = verify_independent(P, d)
        v["file"] = "inputs/" + fname
        v["sha256"] = sha256_file(path)
        result["inputs"][name] = v
        print("verified %s: M=%d d=%d unique=%d conflicts=%d pass=%s" % (
            name, v["M_parsed"], d, v["unique_vertices"], v["conflicting_ordered_pairs"], v["pass"]),
            file=sys.stderr, flush=True)
        assert v["pass"], (name, v)

    for name, fname, d in RECORD_FILES:
        P, d = loaded[name]
        M = len(P)
        N = 7 ** d
        t0 = time.time()
        E, counts = additive_energy(P, d)
        Er = random_E_add_exact(d, M)
        entry = {
            "M": M,
            "d": d,
            "N": N,
            "density_M_over_N": M / N,
            "rate_M_pow_1_over_d": float(M ** (1.0 / d)),
            "E_add_exact": int(E),
            "E_add_over_M_cubed": float(E / M ** 3),
            "E_add_over_M_to_4": float(E / M ** 4),
            "E_add_over_N": float(E / N),
            "E_add_random_exact_formula": float(Er),
            "E_add_random_exact_fraction_num_den": [int(Er.numerator), int(Er.denominator)],
            "E_add_over_E_add_random": float(Fraction(E) / Er),
            "E_add_seconds": round(time.time() - t0, 3),
        }
        print("%s E_add=%d ratio_to_random=%.6g" % (name, E, float(Fraction(E) / Er)), file=sys.stderr, flush=True)

        # Monte-Carlo sanity check of E_add baseline for d=4,5,6 (20 fixed-seed sets)
        if name in ("d4_108", "d5_367", "d6_1109"):
            vals = []
            for s in range(20261220, 20261240):
                R = random_subset_coords(d, M, s)
                er, _ = additive_energy(R, d)
                vals.append(int(er))
            entry["MC20_random_sets"] = {
                "seeds": [20261220, 20261239],
                "values": vals,
                "mean": float(np.mean(vals)),
                "min": int(min(vals)),
                "max": int(max(vals)),
                "exact_expected": float(Er),
                "rel_err_mean_vs_exact": float(abs(np.mean(vals) - float(Er)) / float(Er)),
            }

        entry["fourier"] = fourier_stats(P, d, E)

        if name in U3_RECORDS:
            pr = compute_parallelepiped_count(P, d, progress=True)
            Pcnt = pr["P"]
            assert pr["E_add_recomputed_from_pairdata"] == E
            L3std = Pcnt / N ** 4
            L3prompt = Pcnt / N ** 2
            entry["u3"] = {
                "P_parallelepiped_count_exact": int(Pcnt),
                "trivial_diagonal_cube_count": int(pr["trivial_diagonal_cube_count"]),
                "nontrivial_excess": int(pr["nontrivial_excess"]),
                "pair_sum_fibers_nonzero": int(pr["pair_sum_fibers_nonzero"]),
                "max_pair_sum_fiber": int(pr["max_pair_sum_fiber"]),
                "Lambda3_standard_P_over_N4_float": float(L3std),
                "U3_standard": float(L3std ** (1.0 / 8.0)),
                "U3_standard_over_density": float((L3std ** (1.0 / 8.0)) / (M / N)),
                "Lambda3_prompt_Nminus2P_float": float(L3prompt),
                "U3_prompt_Nminus2P_root": float(L3prompt ** (1.0 / 8.0)),
                "P_compute_seconds": pr["seconds"],
            }
        else:
            entry["u3"] = {
                "status": "not_computed",
                "reason": (
                    "optional record; exact fiber method cost scales with E_add "
                    "(d=7 3670 has E_add=3338803234 ~1.8x the d=7 3686 run; "
                    "d=8 12143 has E_add=38051304563, not run within this worker episode)"
                ),
            }
        result["records"][name] = entry

    # ---- contrast 1: rank-deficient F7-linear subgroup code d=5, M=343 ----
    lin_path = os.path.join(INPUT_DIR, "linear_d5_343.txt")
    Lin = load_coords(lin_path, 5)
    vlin = verify_independent(Lin, 5)
    vlin["file"] = "inputs/linear_d5_343.txt"
    vlin["sha256"] = sha256_file(lin_path)
    Elim, _ = additive_energy(Lin, 5)
    Erlin = random_E_add_exact(5, 343)
    prlin = compute_parallelepiped_count(Lin, 5, progress=False)
    Plin = prlin["P"]
    Nlin = 7 ** 5
    result["contrasts"]["linear_F7_subgroup_d5_343"] = {
        "construction": "systematic generator G=[I_3 | A], A=[[1,3],[2,5],[4,4]] mod 7 (see linear_d5_343_generator.json)",
        "verification": vlin,
        "M": 343,
        "d": 5,
        "N": Nlin,
        "density": 343 / Nlin,
        "E_add_exact": int(Elim),
        "E_add_equals_M_cubed": bool(Elim == 343 ** 3),
        "E_add_over_M_cubed": float(Elim / 343 ** 3),
        "E_add_random_exact": float(Erlin),
        "E_add_over_E_add_random": float(Fraction(Elim) / Erlin),
        "fourier": fourier_stats(Lin, 5, Elim),
        "P_parallelepiped_count_exact": int(Plin),
        "P_equals_M_to_4": bool(Plin == 343 ** 4),
        "trivial_diagonal_cube_count": int(prlin["trivial_diagonal_cube_count"]),
        "nontrivial_excess": int(prlin["nontrivial_excess"]),
        "U3_standard": float((Plin / Nlin ** 4) ** (1.0 / 8.0)),
        "U3_exact_analytic": "rho^{1/2} = 1/7 = 0.14285714285714285 (since M=7^3, N=7^5, P=M^4)",
        "U3_over_density": float(((Plin / Nlin ** 4) ** (1.0 / 8.0)) / (343 / Nlin)),
    }

    # ---- contrast 2: uniform random 367-subset of Z_7^5 (fixed seed) ----
    R = random_subset_coords(5, 367, 20261220)
    vrand = verify_independent(R, 5)  # expected to fail independence (contrast only)
    Erand, _ = additive_energy(R, 5)
    Errand = random_E_add_exact(5, 367)
    prrand = compute_parallelepiped_count(R, 5, progress=False)
    Prand = prrand["P"]
    result["contrasts"]["random_subset_d5_367_seed20261220"] = {
        "construction": "numpy.random.default_rng(20261220).choice(7**5, size=367, replace=False), decoded base-7 big-endian",
        "independence_check": vrand,
        "is_independent": bool(vrand["pass"]),
        "M": 367,
        "d": 5,
        "N": 7 ** 5,
        "density": 367 / 7 ** 5,
        "E_add_exact": int(Erand),
        "E_add_over_M_cubed": float(Erand / 367 ** 3),
        "E_add_random_exact": float(Errand),
        "E_add_over_E_add_random": float(Fraction(Erand) / Errand),
        "fourier": fourier_stats(R, 5, Erand),
        "P_parallelepiped_count_exact": int(Prand),
        "trivial_diagonal_cube_count": int(prrand["trivial_diagonal_cube_count"]),
        "nontrivial_excess": int(prrand["nontrivial_excess"]),
        "U3_standard": float((Prand / 7 ** 20) ** (1.0 / 8.0)),
        "U3_over_density": float(((Prand / 7 ** 20) ** (1.0 / 8.0)) / (367 / 7 ** 5)),
    }

    # ---- map comparison summary ----
    ent = result["records"]
    result["map_comparison"] = {
        "E_add_over_M_cubed_map_values_d1_d2_d3": [0.704, 0.494, 0.246],
        "E_add_over_M_cubed_our_d1_calibration": 19.0 / 27.0,
        "comment_E_add": "Map Bucket 12 values 0.704->0.494->0.246 correspond to d=1,2,3 optimal independent sets (d=1 is exactly 19/27=0.703704). Our record codes d=4..7 have different values: " + ", ".join("%s=%.6f" % (k, ent[k]["E_add_over_M_cubed"]) for k in ent),
        "U3_map_values_0.407_0.161_0.0273": "NOT reproduced by U3_standard. Our exact standard values: d1 calibrated=0.585147 (matches repo stage22 wd_d1_gowers_and_corners u3_raw=0.585147), and record d4=%.6f, d5=%.6f, d6=%.6f, d7=%.6f." % (
            ent["d4_108"]["u3"]["U3_standard"], ent["d5_367"]["u3"]["U3_standard"], ent["d6_1109"]["u3"]["U3_standard"], ent["d7_3686"]["u3"]["U3_standard"]),
        "fourier_L8_hat_normalized_map_check": "sum_k |hat x(k)|^8 is a separate Fourier L8 moment: d4=%.6f,d5=%.6f,d6=%.6f,d7=%.6f (NOT U3)." % (
            ent["d4_108"]["fourier"]["fourier_L8_normalized"], ent["d5_367"]["fourier"]["fourier_L8_normalized"], ent["d6_1109"]["fourier"]["fourier_L8_normalized"], ent["d7_3686"]["fourier"]["fourier_L8_normalized"]),
        "E_add_random_ratio_13.69x_map_claim": "Our exact random-subset baseline gives d7 3686 ratio=%.4f, d7 3670 ratio=%.4f. Neither equals 13.69 exactly; the closest is d7 3670 at 13.52x (1.3%% difference). No 13.69x value is reproduced for the staged d7 records." % (
            ent["d7_3686"]["E_add_over_E_add_random"], ent["d7_3670"]["E_add_over_E_add_random"]),
    }

    result["conclusions"] = {
        "verified_all_inputs": bool(all(result["inputs"][k]["pass"] for k in result["inputs"])),
        "exact_E_add_computed_for": list(ent.keys()),
        "exact_U3_P_computed_for": sorted(U3_RECORDS),
        "E_add_over_random_by_code": {k: ent[k]["E_add_over_E_add_random"] for k in ent},
        "U3_standard_by_code": {k: ent[k]["u3"].get("U3_standard") for k in ent},
        "universality_verdict": (
            "Additive energy ratios and normalized U3/L4 are NOT universal structural constants: "
            "E_add/E_add_rand varies from 0.999 (uniform random d5) to 38.47 (rank-deficient linear d5 343 code), "
            "record codes d4..d7 range ~3.2..13.5; E_add/M^3 ranges from ~0.027 (random d5) to 1.0 (linear subgroup) "
            "and decreases with d for record codes; U3_standard/rho ranges 2.33 (random) to 7.0 (linear) with records ~2.8..3.9."
        ),
    }
    result["runtime_seconds"] = round(time.time() - t_start, 2)
    print(json.dumps(result, indent=2, sort_keys=False))


if __name__ == "__main__":
    main()
