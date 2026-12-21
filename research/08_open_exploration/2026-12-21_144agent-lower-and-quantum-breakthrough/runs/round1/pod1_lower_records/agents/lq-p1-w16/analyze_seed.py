"""Reconstruct the d=8 Lovasz field on Z_7^8 for the M=12143 seed and report exact stats.

Conventions
-----------
The conflict graph is C_7^{boxtimes 8}: x ~ y iff x != y and for every coordinate
the cyclic distance min(|x_j-y_j|, 7-|x_j-y_j|) <= 1, i.e. x-y in Q^8 with
Q = {-1,0,1} (mod 7).  A 0-conflict set I is an independent set.

Field variants reconstructed (all use the same support Q^8):
  * COUNT field  Phi_count_I(x) = (1_I * 1_{Q^8})(x) = #{y in I : x-y in Q^8}.
    For finite 0-1 data this is the exact number of conflicts of x with I
    (including x itself when x in I).
  * LOVASZ kernel field  K_1(0)=1, K_1(+-1)=c1, c1 = 1/(2 cos(pi/7)) = 0.554958...,
    so hat(K_1)(+-3) = 1 - 2 c1 cos(3*2pi/7) ... = 1 - 2 c1 cos(pi/7) = 0 and
    sum_t K_1(t) = 1 + 2 c1 = 7/theta(C7) = 1 + sec(pi/7) = 2.109916... .
    Phi_lov_I(x) = (1_I * K_1^{otimes 8})(x) = sum_{y in I, x-y in Q^8} c1^{h(x-y)},
    h = number of nonzero coordinates of x-y.
  * Scaled indicator field  Phi_ind_I(x) = c1^8 * Phi_count_I(x)
    (the literal reading K_1 = c1 * 1_Q; reported for completeness).
  * Binary indicator field = Phi_count_I.

Everything is computed exactly with integer sparse accumulation AND cross-checked
against a float FFT convolution.  Output is JSON on stdout (also saved to
output.txt by the caller).
"""
import json
import math
import hashlib
import time
import sys

import numpy as np
from scipy import fft as spfft

D = 8
N = 7
SIZE = N ** D
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


POW_DESC = (N ** np.arange(D - 1, -1, -1, dtype=np.int64))


def enc(points):
    """Mixed-radix encode points (M,D) -> flat C-order index of grid (7,)*D."""
    return (np.asarray(points, dtype=np.int64) * POW_DESC).sum(axis=1)


def dec(idx, d=D):
    """Inverse of enc (big-endian digit order, matching C-order flattening)."""
    idx = np.asarray(idx, dtype=np.int64).copy()
    out = np.zeros((idx.shape[0], d), dtype=np.int64)
    for j in range(d - 1, -1, -1):
        out[:, j] = idx % N
        idx //= N
    return out


def load_seed(path):
    pts = []
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.split()]
            if len(vals) != D:
                raise ValueError("bad line: %r" % s)
            pts.append(vals)
    return np.array(pts, dtype=np.int64)


def verify_method_convolution(points):
    """Exact method A: sparse integer accumulation of conflict counts C(x)."""
    offs = np.array(np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int64)] * D),
                                indexing="ij")).reshape(D, -1).T  # (3^D, D) in {-1,0,1}
    assert offs.shape == (3 ** D, D)
    pw = POW_DESC
    counts = np.zeros(SIZE, dtype=np.int64)
    B = 256
    for s in range(0, len(points), B):
        chunk = points[s:s + B]
        nb = (chunk[:, None, :] + offs[None, :, :]) % N  # (b, 3^D, D)
        idx = (nb * pw[None, None, :]).sum(axis=2).ravel()
        counts += np.bincount(idx, minlength=SIZE).astype(np.int64)
    return counts, offs


def verify_method_fft(points):
    """Exact method B: FFT convolution with kernel 1_{Q^D}."""
    A = np.zeros((N,) * D, dtype=np.float64)
    A[tuple(points.T)] = 1.0
    K = np.zeros((N,) * D, dtype=np.float64)
    qi = np.array([N - 1, 0, 1], dtype=np.int64)
    idx = np.ix_(*([qi] * D))
    K[idx] = 1.0
    F = spfft.rfftn(A) * spfft.rfftn(K)
    conv = spfft.irfftn(F, s=(N,) * D)
    rounded = np.rint(conv).astype(np.int64).ravel()
    err = float(np.max(np.abs(conv - rounded.reshape((N,) * D))))
    return rounded, err


def verify_method_direct(points, max_report=1):
    """Exact method C: direct pairwise cyclic-Coordinate Chebyshev conflict test."""
    M = len(points)
    conflicts = 0
    examples = []
    B = 128
    for s in range(0, M, B):
        chunk = points[s:s + B]              # (b,D)
        diff = np.abs(chunk[:, None, :] - points[None, :, :])  # (b,M,D)
        diff = np.minimum(diff, N - diff)
        bad = (diff <= 1).all(axis=2)        # (b,M)
        # ignore self-pairs
        rows = np.arange(len(chunk))
        bad[rows, s + rows] = False
        c = int(bad.sum())
        if c:
            conflicts += c
            if len(examples) < max_report:
                ii, jj = np.nonzero(bad)
                for a, b in zip(ii[:max_report - len(examples)], jj[:max_report - len(examples)]):
                    examples.append([int(s + a), int(b)])
    return conflicts, examples


def weighted_field(counts_by_hamming, c1=C1):
    """Convert histogram of Hamming weights of Q^D-neighbours into fields."""
    # counts_by_hamming: array (D+1,) total number of (x,y) pairs with h nonzero coords
    # We instead compute per-x weighted field via convolution with product kernel.
    pass


def lovasz_field_fft(points, c1=C1):
    """Phi_lov(x) = sum_{y in I} prod_j k(x_j-y_j), k(0)=1, k(+-1)=c1, else 0."""
    k1d = np.zeros(N, dtype=np.float64)
    k1d[0] = 1.0
    k1d[1] = c1
    k1d[N - 1] = c1
    K = k1d
    for _ in range(D - 1):
        K = np.multiply.outer(K, k1d)
    A = np.zeros((N,) * D, dtype=np.float64)
    A[tuple(points.T)] = 1.0
    F = spfft.rfftn(A) * spfft.rfftn(K)
    return spfft.irfftn(F, s=(N,) * D)


def quantiles(arr, qs=(0.0, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.999, 1.0)):
    return {str(q): float(np.quantile(arr, q)) for q in qs}


def main():
    t0 = time.time()
    seed_path = sys.argv[1]
    pts = load_seed(seed_path)
    M = len(pts)
    with open(seed_path, "rb") as _f:
        sha = hashlib.sha256(_f.read()).hexdigest()
    print("loaded M =", M, "sha256 =", sha, "c1 =", repr(C1), file=sys.stderr)

    # distinctness / range
    assert pts.min() >= 0 and pts.max() <= N - 1
    codes = enc(pts)
    assert len(np.unique(codes)) == M

    counts, offs = verify_method_convolution(pts)
    print("sparse convolution done %.2fs" % (time.time() - t0), file=sys.stderr)

    counts_fft, fft_err = verify_method_fft(pts)
    assert fft_err < 1e-6, fft_err
    equal = bool(np.array_equal(counts, counts_fft))
    assert equal, "FFT and sparse counts differ"

    # Exact independence checks
    c_at_pts = counts[codes]
    methodA_conflicts = int((c_at_pts - 1).sum())  # each point must see exactly itself
    max_c_at_pts = int(c_at_pts.max())
    min_c_at_pts = int(c_at_pts.min())
    fft_conflicts, fft_examples = verify_method_direct(pts)
    print("verification: methodA_conflicts=%d fft_conflicts=%d" % (methodA_conflicts, fft_conflicts), file=sys.stderr)
    assert methodA_conflicts == 0 and fft_conflicts == 0

    # Lovasz weighted field
    phi_lov = lovasz_field_fft(pts)
    # direct sparse sanity for a few coordinates: at each seed point phi_lov == 1
    phi_lov_at_pts = phi_lov[tuple(pts.T)]
    max_dev_pts = float(np.max(np.abs(phi_lov_at_pts - 1.0)))

    hist = np.bincount(counts.ravel(), minlength=int(counts.max()) + 1)
    insertable_mask = counts == 0
    insertable = int(insertable_mask.sum())

    # deep void under Lovasz field (Phi < 0.7) and under scaled indicator
    void_lov_mask = phi_lov < 0.7
    void_lov = int(void_lov_mask.sum())
    void_lov_0 = int((phi_lov <= 1e-12).sum())
    void_lov_ge0 = int((phi_lov > 1e-12).sum())
    # literal scaled indicator c1^8 * counts
    c18 = C1 ** D
    void_scaled_mask = (c18 * counts) < 0.7
    void_scaled = int(void_scaled_mask.sum())

    out = {
        "d": D,
        "seed": seed_path,
        "M": M,
        "seed_sha256": sha,
        "c1": C1,
        "c1_pow_8": c18,
        "sum_k1": 1.0 + 2.0 * C1,
        "theta_C7": 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7)),
        "theta_pow_8": (7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))) ** D,
        "grid_size": SIZE,
        "kernel_support_size": 3 ** D,
        "verification": {
            "distinct": True,
            "range_ok": True,
            "methodA_sparse_counts_conflicts": methodA_conflicts,
            "methodC_direct_chebyshev_conflicts": fft_conflicts,
            "fft_vs_sparse_equal": equal,
            "fft_rounding_max_abs_err": fft_err,
            "min_count_at_seed_points": min_c_at_pts,
            "max_count_at_seed_points": max_c_at_pts,
            "max_phi_lov_dev_at_seed_points": max_dev_pts,
        },
        "phi_count": {
            "min": int(counts.min()),
            "max": int(counts.max()),
            "mean": float(counts.mean()),
            "std": float(counts.std()),
            "sum": int(counts.sum()),
            "sum_check_M_3pow8": M * (3 ** D),
            "quantiles": quantiles(counts),
            "histogram": {int(k): int(v) for k, v in enumerate(hist) if v > 0},
        },
        "phi_lov": {
            "min": float(phi_lov.min()),
            "max": float(phi_lov.max()),
            "mean": float(phi_lov.mean()),
            "std": float(phi_lov.std()),
            "quantiles": quantiles(phi_lov),
            "count_lt_0p7": void_lov,
            "count_eq_0": void_lov_0,
            "count_gt_0": void_lov_ge0,
        },
        "phi_scaled_indicator": {
            "count_lt_0p7": void_scaled,
            "mapping": "c1^8 * Phi_count",
        },
        "insertable": {
            "definition": "Phi_count(x)=0 (no conflicting seed point)",
            "count": insertable,
            "fraction": insertable / SIZE,
        },
        "timing_sec": time.time() - t0,
    }
    print(json.dumps(out, indent=2))

    # Also save void coordinates for later use
    np.save("void_lov_mask.npy", void_lov_mask)
    np.save("void_zero_mask.npy", insertable_mask)
    np.save("phi_lov.npy", phi_lov.astype(np.float64))
    np.save("counts.npy", counts.astype(np.int16))


if __name__ == "__main__":
    main()
