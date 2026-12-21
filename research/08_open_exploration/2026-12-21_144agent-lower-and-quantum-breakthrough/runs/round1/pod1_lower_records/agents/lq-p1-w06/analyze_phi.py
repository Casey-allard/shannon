#!/usr/bin/env python3
"""Exact analysis of the d=6 Lovasz-field Phi_I = 1_I * K_1^{tensor 6} on Z_7^6.

Read-only input: seeds/d6_M1118.txt (repo-relative path resolved from this file).
Writes only inside this agent directory (output_phi_analysis.json and npz cache).

Definition:
  K_1 is the indicator of {-1,0,1} (mod 7) on Z_7.
  Phi_I(x) = (1_I * K_1^{tensor 6})(x)
           = #{ y in I : x - y in {-1,0,1}^6 (cyclic) }
           = |I cap (x + {-1,0,1}^6)|.
  Phi_I(x) = 0  <=>  x is insertable into I (I union {x} stays 0-conflict).

Two independent computations:
  (A) direct shifted-copy counting: for every y in I and offset s in {-1,0,1}^6,
      add 1 at (y+s) mod 7.
  (B) FFT: DFT of 1_I multiplied by the tensor-product eigenvalue array of K_1.
"""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
SEED = os.path.normpath(
    os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d6_M1118.txt")
)
OUT = os.path.join(HERE, "output_phi_analysis.json")
NPZ = os.path.join(HERE, "phi_d6_seed.npz")
POW7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
N = 7 ** D


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            assert len(parts) == D, line
            v = tuple(int(p) for p in parts)
            assert all(0 <= c <= 6 for c in v), line
            pts.append(v)
    return pts


def flat_of(coords):
    """coords (...,6) int -> flat index (base 7, first coord most significant)."""
    return (coords.astype(np.int64) @ POW7)


def main():
    t0 = time.time()
    pts = load_seed(SEED)
    M = len(pts)
    print("seed:", SEED)
    print("M =", M)
    pts_arr = np.array(pts, dtype=np.int64)
    seed_flat = flat_of(pts_arr)
    assert len(np.unique(seed_flat)) == M, "duplicate seed points"

    # All grid coordinates in flat index order: flat = sum c_i 7^(5-i)
    grid = np.indices((7,) * D, dtype=np.int8)
    coords = np.moveaxis(grid, 0, -1).reshape(N, D).astype(np.int8)
    assert flat_of(coords[:50]).tolist() == list(range(50))

    # offsets {-1,0,1}^6 represented mod 7; first coordinate most significant
    vals = np.array([6, 0, 1], dtype=np.int64)  # -1,0,1 mod 7
    meshes = np.meshgrid(*([vals] * D), indexing="ij")
    offs = np.stack([m.ravel() for m in meshes], axis=1)  # (729,6)
    n_off = offs.shape[0]
    assert n_off == 3 ** D

    # ---------- (A) direct shifted-copy counting ----------
    tA = time.time()
    ys = pts_arr.astype(np.int64)  # (M,6)
    idx_all = ((ys[:, None, :] + offs[None, :, :]) % 7) @ POW7  # (M,729)
    phiA = np.bincount(idx_all.ravel(), minlength=N).astype(np.int64)
    print("direct count time %.2fs, total=%d (expect %d)" % (time.time() - tA, int(phiA.sum()), M * n_off))
    assert int(phiA.sum()) == M * n_off

    # ---------- (B) FFT ----------
    tB = time.time()
    arr = np.zeros((7,) * D, dtype=np.float64)
    arr.reshape(-1)[seed_flat] = 1.0
    k1 = np.zeros(7, dtype=np.float64)
    k1[[0, 1, 6]] = 1.0
    lam = np.real(np.fft.fft(k1))  # 1 + 2 cos(2 pi k/7), real
    F = np.fft.fftn(arr)
    for ax in range(D):
        shape = [1] * D
        shape[ax] = 7
        F = F * lam.reshape(shape)
    phiB_real = np.real(np.fft.ifftn(F)).reshape(-1)
    phiB = np.rint(phiB_real).astype(np.int64)
    max_fft_resid = float(np.max(np.abs(phiB_real - phiB)))
    print("fft time %.2fs, max rounding residual=%.3e" % (time.time() - tB, max_fft_resid))
    diffAB = np.abs(phiA - phiB)
    max_diff = int(diffAB.max())
    n_diff = int(np.count_nonzero(diffAB))
    print("A vs B: max_diff=%d n_diff=%d" % (max_diff, n_diff))
    assert max_diff == 0, "direct and FFT Phi disagree"
    assert max_fft_resid < 1e-6

    phi = phiA.reshape((7,) * D)

    # ---------- independent exactness checks ----------
    # On an independent set, every y in I has Phi(y) = 1 (only itself).
    seed_phi_vals = phi.reshape(-1)[seed_flat]
    seed_phi_unique = sorted(set(int(v) for v in seed_phi_vals))
    print("Phi values on seed points:", seed_phi_unique)
    independent = bool(np.all(seed_phi_vals == 1))
    # direct pairwise check over conflict offsets (excluding 0)
    seed_set = set(int(i) for i in seed_flat)
    offs_nz = offs[np.any(offs != 0, axis=1)]
    assert offs_nz.shape[0] == 3 ** D - 1
    conflicts = 0
    for y in pts_arr:
        for s in offs_nz:
            z = ((y + s) % 7)
            zf = int(z @ POW7)
            if zf in seed_set:
                conflicts += 1
    print("pairwise ordered conflict hits:", conflicts, "independent=", independent)
    assert conflicts == 0 and independent

    # ---------- distribution ----------
    vals_u, counts_u = np.unique(phiA, return_counts=True)
    hist = {int(v): int(c) for v, c in zip(vals_u, counts_u)}
    total = int(phiA.sum())
    sum_sq = int(np.sum(phiA.astype(np.int64) ** 2))
    mean = Fraction(total, N)
    var = Fraction(sum_sq, N) - mean * mean
    print("min=%d max=%d mean=%s=%.6f var=%s=%.6f std=%.6f"
          % (int(vals_u[0]), int(vals_u[-1]), mean, float(mean), var, float(var), float(var) ** 0.5))
    print("distribution (value: count):")
    print(hist)

    # exact order statistics / percentiles from cumulative counts
    cum = np.cumsum(counts_u)
    pcts = [0, 1, 5, 10, 25, 50, 75, 90, 95, 99, 100]
    # nearest-rank quantile: smallest v with 100*cum(v) >= p*N
    quant = {}
    for p in pcts:
        if p == 0:
            q = int(vals_u[0])
        else:
            j = int(np.searchsorted(cum, np.ceil(p * N / 100.0)))
            j = min(j, len(vals_u) - 1)
            q = int(vals_u[j])
        quant[str(p)] = q
    # numpy linear-interpolated quantiles as a cross-check
    nq = {str(p): float(np.percentile(phiA, p)) for p in pcts}
    print("nearest-rank quantiles:", quant)
    print("numpy linear quantiles:", nq)

    # ---------- insertable points / deep voids ----------
    c1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    c1_6 = c1 ** D
    # interpretations of "Phi < 0.7"
    thr_raw = 0.7
    max_raw = int(np.floor(thr_raw - 1e-15))
    # normalized field variants
    scaled_by_c1 = c1 * phiA.astype(np.float64)
    scaled_by_c1_6 = c1_6 * phiA.astype(np.float64)
    n_scaled_c1_lt = int(np.count_nonzero(scaled_by_c1 < 0.7))
    n_scaled_c1_6_lt = int(np.count_nonzero(scaled_by_c1_6 < 0.7))
    # exact integer threshold: v such that c1*v < 0.7 -> v <= floor(0.7/c1) computed by stable comparison
    # c1 is irrational; use 60-digit decimal check below via float margin.
    print("c1=%.15f c1^6=%.15f" % (c1, c1_6))
    print("raw Phi<0.7 means Phi<=%d: count=%d" % (max_raw, int(np.count_nonzero(phiA <= max_raw))))
    print("c1*Phi<0.7 count=%d ; c1^6*Phi<0.7 count=%d" % (n_scaled_c1_lt, n_scaled_c1_6_lt))

    zeros_idx = np.flatnonzero(phiA == 0)
    zeros_coords = coords[zeros_idx].astype(int)
    print("insertable points (Phi=0):", len(zeros_idx))

    # values >=1 "almost insertable" (Phi=1) count
    ones_idx = np.flatnonzero(phiA == 1)
    print("Phi=1 points:", len(ones_idx), " (note: seed points are a subset of these)")

    # value sets by threshold
    def idx_leq(vmax):
        return np.flatnonzero(phiA <= vmax)

    deep_interpretations = {
        "raw_Phi_lt_0.7": int(np.count_nonzero(phiA <= max_raw)),
        "c1_times_Phi_lt_0.7": n_scaled_c1_lt,
        "c1_pow6_times_Phi_lt_0.7": n_scaled_c1_6_lt,
        "Phi_eq_0_insertable": int(len(zeros_idx)),
        "Phi_eq_1": int(len(ones_idx)),
    }

    # ---------- save arrays ----------
    np.savez_compressed(
        NPZ,
        phi=phiA.astype(np.int16),
        seed_flat=seed_flat.astype(np.int32),
        zeros_idx=zeros_idx.astype(np.int32),
        zeros_coords=zeros_coords.astype(np.int8),
    )

    out = {
        "seed_file": "seeds/d6_M1118.txt",
        "d": D,
        "M": M,
        "N_grid": N,
        "definition": "Phi_I(x) = (1_I * K_1^{tensor 6})(x) = |I cap (x + {-1,0,1}^6)| on Z_7^6",
        "c1": c1,
        "c1_pow6": c1_6,
        "independent_verified": independent,
        "pairwise_conflicts_ordered": conflicts,
        "seed_phi_values_unique": seed_phi_unique,
        "direct_count_sum": total,
        "direct_vs_fft_max_abs_diff": max_diff,
        "direct_vs_fft_n_diff": n_diff,
        "fft_max_rounding_residual": max_fft_resid,
        "min": int(vals_u[0]),
        "max": int(vals_u[-1]),
        "mean_exact": str(mean),
        "mean": float(mean),
        "variance_exact": str(var),
        "variance_population": float(var),
        "std_population": float(var) ** 0.5,
        "sum_sq": sum_sq,
        "histogram": hist,
        "quantiles_nearest_rank": quant,
        "quantiles_numpy_linear": nq,
        "insertable_Phi0_count": int(len(zeros_idx)),
        "deep_void_interpretations": deep_interpretations,
        "notes": "exp143/exp144 do not exist anywhere in this checkout (filename and text search); Phi reconstructed from definition. Phi is integer-valued so raw Phi<0.7 is exactly Phi=0.",
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("wrote", OUT, "and", NPZ, "in %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
