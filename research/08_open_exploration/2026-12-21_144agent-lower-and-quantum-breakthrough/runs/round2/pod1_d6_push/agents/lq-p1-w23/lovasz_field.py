#!/usr/bin/env python3
"""Lovasz potential field reconstruction for C_7^{boxtimes d} independent sets.

Definition (reconstructed from Stage-26 Cycle-1 blackboard and the archived
probe_field.py, see README provenance section):

    c1  = 1 / (2 cos(pi/7))                      (root of t^3 - 2t^2 - t + 1)
    K_1 = kernel on Z_7 supported on {-1,0,1} with K_1(0)=1, K_1(+-1)=c1
    Phi_I(x) = (1_I * K_1^{tensor d})(x)
             = sum_{y in I, x-y in {-1,0,1}^d} c1^{wt_H(x-y)}.

Here wt_H(z) = #{j : z_j != 0} for z in {-1,0,1}^d.  Because c1^3 = 2c1^2+c1-1,
Phi_I(x) is evaluated *exactly* as an integer triple (a,b,c) meaning
a + b*c1 + c*c1^2.  A bare occupancy field

    N_I(x) = (1_I * 1_{-1,0,1}^{tensor d})(x) = #{y in I : x-y in {-1,0,1}^d}

is also provided (the prompt's "K_1 indicator" reading without weights).

Key facts used by the search:
  * I independent  <=>  Phi_I(y) = 1 for all y in I (and N_I(y)=1).
  * x is directly insertable into I  <=>  N_I(x)=0  <=>  Phi_I(x)=0 (exactly).
  * x conflicts only with y in I  <=>  N_I(x)=1 and y is the unique point in
    the box x - {-1,0,1}^d.
"""
from __future__ import annotations

import math
from fractions import Fraction
from pathlib import Path

import numpy as np

DEFAULT_C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
assert abs(DEFAULT_C1 - 0.5549581320873712) < 1e-15

# Powers c1^k = triple[k][0] + triple[k][1]*c1 + triple[k][2]*c1^2, using
# c1^3 = -1 + c1 + 2 c1^2.
POW_TRIPLES = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
for _k in range(3, 17):
    a, b, c = POW_TRIPLES[-1]
    # multiply (a + b t + c t^2) by t, reduce t^3 = -1 + t + 2 t^2
    # = -c + (a + c) t + (b + 2c) t^2
    POW_TRIPLES.append((-c, a + c, b + 2 * c))


def load_points(path):
    """Parse a seed/witness text file: one point per non-blank, non-# line."""
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(t) for t in s.split()])
    arr = np.asarray(pts, dtype=np.int32)
    assert arr.ndim == 2
    assert arr.min() >= 0 and arr.max() <= 6
    return arr


def offsets_and_weights(d):
    """All 3^d offsets in {-1,0,1}^d, their Hamming weights, and kernel values."""
    grids = np.meshgrid(*([np.array([-1, 0, 1])] * d), indexing="ij")
    offs = np.stack([g.ravel() for g in grids], axis=1).astype(np.int32)
    wt = (offs != 0).sum(axis=1).astype(np.int32)
    powers = np.array([DEFAULT_C1 ** k for k in range(d + 1)])
    w = powers[wt]
    return offs, wt, w


def bare_occupancy(points, d):
    """Exact integer N_I(x) = #{y in I : x-y in {-1,0,1}^d}, flat length 7^d."""
    N = 7 ** d
    pts = np.asarray(points, dtype=np.int64)
    offs, wt, _ = offsets_and_weights(d)
    # flat index of (y + off) mod 7
    idx = (pts[:, None, :] + offs[None, :, :]) % 7
    flat = np.zeros(idx.shape[:2], dtype=np.int64)
    for j in range(d):
        flat = flat * 7 + idx[:, :, j]
    flat = flat.ravel()
    return np.bincount(flat, minlength=N).astype(np.int32)


def shell_counts(points, d):
    """Integer counts c_k(x) of y in I with x-y in {-1,0,1}^d of Hamming weight k.

    Returns array shape (d+1, 7^d) int32 and the offset table.
    """
    N = 7 ** d
    pts = np.asarray(points, dtype=np.int64)
    offs, wt, _ = offsets_and_weights(d)
    idx = (pts[:, None, :] + offs[None, :, :]) % 7
    flat = np.zeros(idx.shape[:2], dtype=np.int64)
    for j in range(d):
        flat = flat * 7 + idx[:, :, j]
    flat = flat.ravel()
    wflat = np.tile(wt, len(pts))
    counts = np.zeros((d + 1, N), dtype=np.int32)
    for k in range(d + 1):
        sel = flat[wflat == k]
        if len(sel):
            counts[k] = np.bincount(sel, minlength=N).astype(np.int32)
    return counts, offs, wt


def exact_triples(points, d):
    """Exact algebraic-integer triples (a,b,c) for Phi_I at all 7^d sites."""
    counts, offs, wt = shell_counts(points, d)
    N = 7 ** d
    trip = np.zeros((N, 3), dtype=np.int64)
    for k in range(d + 1):
        ta, tb, tc = POW_TRIPLES[k]
        trip[:, 0] += ta * counts[k]
        trip[:, 1] += tb * counts[k]
        trip[:, 2] += tc * counts[k]
    return trip, counts


# --- exact real comparison of a + b*c1 + c*c1^2 against a rational threshold ---
def _poly_c1(t):
    # t^3 - 2 t^2 - t + 1, exact on Fraction
    return t * t * t - 2 * t * t - t + 1


def c1_interval(prec_bits=120):
    """Rational interval [lo,hi] containing the root c1 in (0,1)."""
    lo, hi = Fraction(0), Fraction(1)
    assert _poly_c1(lo) > 0 > _poly_c1(hi)  # strictly decreasing on [0,1]
    for _ in range(prec_bits):
        mid = (lo + hi) / 2
        if _poly_c1(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def compare_triple_to_rational(triple, num, den, interval):
    """Exact sign of (a + b*c1 + c*c1^2) - num/den via rational interval arith.

    Returns -1 if Phi < num/den, 0 if equal (cannot happen for irrational c1
    unless rational), +1 if Phi > num/den.  Refines the interval if needed.
    """
    a, b, c = (int(x) for x in triple)
    thr = Fraction(num, den)
    lo, hi = interval
    for _ in range(8):
        # c1 in [lo,hi] subset (0,1); evaluate each term with sign-aware bounds
        # linear b*c1: b>=0 -> [b*lo, b*hi], else [b*hi, b*lo]
        def mul(x):
            return (x * lo, x * hi) if x >= 0 else (x * hi, x * lo)
        b_lo, b_hi = mul(b)
        # c*c1^2: c1^2 in [lo^2, hi^2]
        c_lo, c_hi = mul(c)
        lo2, hi2 = lo * lo, hi * hi
        if c >= 0:
            cc_lo, cc_hi = c * lo2, c * hi2
        else:
            cc_lo, cc_hi = c * hi2, c * lo2
        v_lo = a + b_lo + cc_lo - thr
        v_hi = a + b_hi + cc_hi - thr
        if v_lo > 0:
            return 1
        if v_hi < 0:
            return -1
        if v_lo == 0 and v_hi == 0:
            return 0
        # refine
        lo, hi = c1_interval(120 + 60 * (_ + 1))
    raise RuntimeError("could not decide comparison")


def evaluate_triples(triples, c1=DEFAULT_C1):
    triples = np.asarray(triples, dtype=np.int64)
    return triples[:, 0] + triples[:, 1] * c1 + triples[:, 2] * c1 * c1


def direct_field(points, d):
    """Direct convolution field Phi_I (float64) and exact shell counts."""
    counts, offs, wt = shell_counts(points, d)
    powers = np.array([DEFAULT_C1 ** k for k in range(d + 1)])
    out = (counts * powers[:, None]).sum(axis=0).astype(np.float64)
    return out, counts


def fft_field(points, d):
    """Independent Fourier-space evaluation: ifftn(fftn(1_I) * khat^{tensor d})."""
    shape = (7,) * d
    ind = np.zeros(shape, dtype=np.float64)
    pts = np.asarray(points, dtype=np.int64)
    ind[tuple(pts.T)] = 1.0
    kernel = np.zeros(7, dtype=np.float64)
    kernel[0] = 1.0
    kernel[1] = DEFAULT_C1
    kernel[6] = DEFAULT_C1
    khat = np.fft.fft(kernel)
    full = khat
    for _ in range(d - 1):
        full = np.multiply.outer(full, khat)
    g = np.fft.ifftn(np.fft.fftn(ind) * full)
    return np.real(g).ravel()


def is_independent_exact(points, d):
    """Two independent exact checks of pairwise non-confusability in Z_7^d."""
    pts = [tuple(int(x) for x in p) for p in points]
    assert len(set(pts)) == len(pts), "duplicate points"
    for p in pts:
        assert len(p) == d and all(0 <= x <= 6 for x in p)
    # method 1: big-integer bitmask of all forbidden shifts (integer arithmetic)
    # bits indexed by base-7 flattening; a set is independent iff the union of
    # shifted masks has popcount == len(points)*3^d?  Simpler: check every pair
    # with bitmask of the 3^d difference box.
    box = set()
    for off in range(3 ** d):
        z = []
        x = off
        for _ in range(d):
            z.append(x % 3 - 1)
            x //= 3
        box.add(tuple(z))
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            diff = tuple((pts[i][k] - pts[j][k]) % 7 for k in range(d))
            # cyclic distance <= 1 in every coord iff diff[k] in {0,1,6}
            conflict = all(diff[k] in (0, 1, 6) for k in range(d))
            if conflict:
                return False
    return True


def field_stats(points, d, with_exact_thresholds=True, verbose=False):
    N = 7 ** d
    phi_direct, counts = direct_field(points, d)
    phi_fft = fft_field(points, d)
    diff = float(np.max(np.abs(phi_direct - phi_fft)))
    bare = counts.sum(axis=0)
    trip, _ = exact_triples(points, d)
    phi_exact = evaluate_triples(trip)
    diff_exact = float(np.max(np.abs(phi_direct - phi_exact)))
    mean = float(phi_direct.mean())
    var = float(phi_direct.var())
    stats = {
        "d": d,
        "M": int(len(points)),
        "N_sites": int(N),
        "mean_phi": mean,
        "var_phi": var,
        "std_phi": float(math.sqrt(var)),
        "min_phi": float(phi_direct.min()),
        "max_phi": float(phi_direct.max()),
        "fft_vs_direct_max_abs_diff": diff,
        "exact_vs_direct_max_abs_diff": diff_exact,
        "phi_zero_sites": int(np.sum(bare == 0)),
        "phi_le_0p7_count": int(np.sum(phi_direct < 0.7)),
        "phi_lt_0p7_count_exact": None,
        "phi_eq_one_sites": int(np.sum(np.abs(phi_exact - 1.0) < 1e-12)),
        "bare_occupancy_zero_sites": int(np.sum(bare == 0)),
        "bare_occupancy_histogram": {str(k): int(v) for k, v in
                                     zip(*np.unique(bare, return_counts=True))},
        "bare_le_1_sites": int(np.sum(bare <= 1)),
    }
    if with_exact_thresholds:
        interval = c1_interval(120)
        # exact classification of Phi < 7/10 using integer triples + rational
        # interval bounds; also confirm float count agrees.
        uniq = np.unique(trip, axis=0)
        verdict = {}
        key = lambda t: (int(t[0]), int(t[1]), int(t[2]))
        for t in uniq:
            verdict[key(t)] = compare_triple_to_rational(t, 7, 10, interval)
        codes = np.array([verdict[(int(a), int(b), int(c))] for a, b, c in trip])
        stats["phi_lt_0p7_count_exact"] = int(np.sum(codes < 0))
        stats["phi_eq_0p7_count_exact"] = int(np.sum(codes == 0))
        stats["exact_threshold_7_10_float_agreement"] = bool(
            stats["phi_lt_0p7_count_exact"] == stats["phi_le_0p7_count"])
        # exact zero test: triple all zero
        stats["phi_zero_exact"] = int(np.sum(np.all(trip == 0, axis=1)))
    if verbose:
        print(stats)
    return stats, phi_direct, counts, trip


if __name__ == "__main__":
    import sys
    path = sys.argv[1]
    pts = load_points(path)
    d = pts.shape[1]
    stats, *_ = field_stats(pts, d, verbose=True)
    print("independent_exact:", is_independent_exact(pts, d))
