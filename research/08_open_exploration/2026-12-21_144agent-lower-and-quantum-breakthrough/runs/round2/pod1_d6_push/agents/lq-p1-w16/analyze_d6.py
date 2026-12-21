"""Round-2: exact d=6 conflict/field analysis of START_d6_M1120.json on Z_7^6.

Method A: exact integer sparse convolution Phi_count(x) = #{y in I : x-y in Q^6}.
Method B: direct pairwise cyclic-coordinate Chebyshev conflict test.
Also computes the c1-weighted Lovasz field Phi_lov (K_1(0)=1, K_1(+-1)=c1).
Saves counts.npy (exact int16 Phi_count, flat C-order) and output JSON to stdout.
"""
import json
import math
import hashlib
import time
import sys
import numpy as np
from scipy import fft as spfft

D = 6
N = 7
SIZE = N ** D
POW_DESC = (N ** np.arange(D - 1, -1, -1, dtype=np.int64))
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def enc(points):
    return (np.asarray(points, dtype=np.int64) * POW_DESC).sum(axis=1)


def dec(idx):
    idx = np.asarray(idx, dtype=np.int64).copy()
    out = np.zeros((idx.shape[0], D), dtype=np.int64)
    for j in range(D - 1, -1, -1):
        out[:, j] = idx % N
        idx //= N
    return out


def load_points(path):
    with open(path) as f:
        obj = json.load(f)
    if isinstance(obj, dict) and "points" in obj:
        return np.array(obj["points"], dtype=np.int64), obj
    raise ValueError("unexpected input format")


def offsets():
    return np.array(np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int64)] * D),
                                indexing="ij")).reshape(D, -1).T


def sparse_counts(points, offs, B=512):
    counts = np.zeros(SIZE, dtype=np.int64)
    for s in range(0, len(points), B):
        chunk = points[s:s + B]
        nb = (chunk[:, None, :] + offs[None, :, :]) % N
        idx = (nb * POW_DESC[None, None, :]).sum(axis=2).ravel()
        counts += np.bincount(idx, minlength=SIZE).astype(np.int64)
    return counts


def direct_conflicts(points):
    M = len(points)
    conflicts = 0
    first = None
    for s in range(0, M, 256):
        chunk = points[s:s + 256]
        diff = np.abs(chunk[:, None, :] - points[None, :, :])
        diff = np.minimum(diff, N - diff)
        bad = (diff <= 1).all(axis=2)
        rows = np.arange(len(chunk))
        bad[rows, s + rows] = False
        c = int(bad.sum())
        conflicts += c
        if c and first is None:
            ii, jj = np.nonzero(bad)
            first = [int(s + ii[0]), int(jj[0])]
    return conflicts, first


def lovasz_field(points, c1=C1):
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


def quantiles(a, qs=(0.0, 0.001, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.999, 1.0)):
    return {str(q): float(np.quantile(a, q)) for q in qs}


def main():
    t0 = time.time()
    path = sys.argv[1]
    frames = sys.argv[2] if len(sys.argv) > 2 else "output_frames.npy"
    pts, obj = load_points(path)
    M = len(pts)
    with open(path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    assert pts.shape[1] == D
    assert pts.min() >= 0 and pts.max() <= N - 1
    codes = enc(pts)
    assert len(np.unique(codes)) == M, "duplicate points"

    offs = offsets()
    counts = sparse_counts(pts, offs)
    print("sparse done %.2fs" % (time.time() - t0), file=sys.stderr)

    # FFT cross-check
    A = np.zeros((N,) * D, dtype=np.float64)
    A[tuple(pts.T)] = 1.0
    K = np.zeros((N,) * D, dtype=np.float64)
    qi = np.array([N - 1, 0, 1], dtype=np.int64)
    K[np.ix_(*([qi] * D))] = 1.0
    conv = spfft.irfftn(spfft.rfftn(A) * spfft.rfftn(K), s=(N,) * D)
    rounds = np.rint(conv).astype(np.int64).ravel()
    fft_err = float(np.max(np.abs(conv.ravel() - rounds)))
    assert np.array_equal(rounds, counts), "FFT and sparse counts differ"

    at = counts[codes]
    conflictsA = int((at - 1).sum())
    confB, firstB = direct_conflicts(pts)
    assert conflictsA == 0 and confB == 0, (conflictsA, confB)

    phi_lov = lovasz_field(pts)
    dev_pts = float(np.max(np.abs(phi_lov[tuple(pts.T)] - 1.0)))

    hist = np.bincount(counts, minlength=int(counts.max()) + 1)
    out = {
        "d": D,
        "input": path,
        "M": int(M),
        "input_sha256": sha,
        "witness_id": obj.get("witness_id") if isinstance(obj, dict) else None,
        "c1": C1,
        "theta_C7": 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7)),
        "theta_pow_6": (7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))) ** D,
        "grid_size": SIZE,
        "verification": {
            "distinct": True,
            "range_ok": True,
            "methodA_sparse_counts_conflicts": conflictsA,
            "methodB_direct_chebyshev_conflicts": confB,
            "first_conflicting_pair": firstB,
            "fft_vs_sparse_equal": True,
            "fft_rounding_max_abs_err": fft_err,
            "min_count_at_points": int(at.min()),
            "max_count_at_points": int(at.max()),
            "max_phi_lov_dev_at_points": dev_pts,
        },
        "phi_count": {
            "min": int(counts.min()),
            "max": int(counts.max()),
            "mean": float(counts.mean()),
            "std": float(counts.std()),
            "sum": int(counts.sum()),
            "expected_sum_M_3pow6": int(M * (3 ** D)),
            "quantiles": quantiles(counts),
            "histogram": {int(k): int(v) for k, v in enumerate(hist) if v > 0},
            "num_count_eq_0": int((counts == 0).sum()),
            "num_count_eq_1": int((counts == 1).sum()),
            "num_count_eq_2": int((counts == 2).sum()),
            "num_count_eq_3": int((counts == 3).sum()),
            "num_count_eq_4": int((counts == 4).sum()),
            "num_count_le_5": int((counts <= 5).sum()),
            "num_count_le_8": int((counts <= 8).sum()),
        },
        "phi_lov": {
            "min": float(phi_lov.min()),
            "max": float(phi_lov.max()),
            "mean": float(phi_lov.mean()),
            "std": float(phi_lov.std()),
            "quantiles": quantiles(phi_lov),
            "count_lt_0p7": int((phi_lov < 0.7).sum()),
            "count_eq_0": int((phi_lov <= 1e-12).sum()),
            "mean_times_theta_pow_6": float(phi_lov.mean()) * ((7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))) ** D),
        },
        "timing_sec": time.time() - t0,
    }
    np.save("counts.npy", counts.astype(np.int16))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
