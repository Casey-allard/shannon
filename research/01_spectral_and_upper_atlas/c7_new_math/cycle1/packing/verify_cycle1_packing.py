#!/usr/bin/env python3
"""
verify_cycle1_packing.py — Standalone Verification Suite for Track Packing (Cycle 1)

Mechanisms verified:
  1. Discrete Voronoi / Quantized Overhang-Void Packing & Non-Cubic Convex Shielding:
     - Thm P1.1: C_5^{boxtimes 2} tilted-lattice zero-void tiling (sigma_Vor = 0)
       vs C_7^{boxtimes n} forced discrete Voronoi variance across C7_sq(10),
       C7_cube(33), C7_p4(108), C7_p5(367).
     - Lem P1.2: Torus Wraparound No-Go for purely local bodies in (-3.5, 3.5)^n
       (2Z^n density 2^{-n}).
     - Thm P1.3: 2^{n-1} Quantized Dead-Void Slab Lemma & rigorous d-slab packing
       bounds (6/7 * 3.5^n, 40/49 * 3.5^n, 264/343 * 3.5^n).
     - Con P1.4: Non-cubic truncated cross-polytopes K(delta, tau) & chiral wrapped
       wavelet L^4-kurtosis excess kappa_4(f_I).
  2. Coordinate-Revelation Martingale & Coupled Wavelet Renyi-1/2 Potential:
     - Thm P2.1: Exact Wavelet Renyi-1/2 & Negativity Deficit Identity
       log2|I| = n*log2(theta(C7)) - D_{1/2}(p_I || Unif) - 2*log2(1 + Delta_neg(I))
       for arbitrary nonlinear I in (Z/7Z)^n and chiral wavelets K_{7,theta}.
     - Thm P2.2: Coordinate-Revelation Cube-Shift KL Martingale Z = X + U (terminal
       KL >= log2(7/6) bits), wavelet Shannon-KL chain rule, and 2/3-copy
       coordinate-revelation survival martingales.
  3. Honest Gate Scoring (G1-G4) & benchmark_kit.check_gates integration.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import math
import time
from collections import Counter
from itertools import product
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

LAB_ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(LAB_ROOT) not in sys.path:
    sys.path.insert(0, str(LAB_ROOT))

import benchmark_kit as bk  # noqa: E402


def make_lovasz_wavelet_1d(m: int, ph1: float = 0.0, ph2: float = 0.0) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Build a real 1D wavelet K on Z/mZ whose circular autocorrelation (K * K_rev)(d)
    equals M(d) = 1 at d=0, 1/(2 cos(pi/m)) at d=+-1, and 0 on all non-edges.
    Chiral phases (ph1, ph2) break reflection symmetry K(x) = K(-x) while
    preserving exact orthogonality on non-edges.
    """
    c = 1.0 / (2.0 * math.cos(math.pi / m))
    M_col = np.zeros(m, dtype=np.float64)
    M_col[0] = 1.0
    M_col[1] = c
    M_col[m - 1] = c
    lam = np.maximum(np.fft.fft(M_col).real, 0.0)
    hat_K = np.sqrt(lam).astype(np.complex128)
    if m >= 5 and abs(ph1) > 0.0:
        hat_K[1] *= np.exp(1j * ph1)
        hat_K[m - 1] *= np.exp(-1j * ph1)
    if m >= 7 and abs(ph2) > 0.0:
        hat_K[2] *= np.exp(1j * ph2)
        hat_K[m - 2] *= np.exp(-1j * ph2)
    K = np.fft.ifft(hat_K).real
    K_rev = K[(-np.arange(m)) % m]
    conv = np.fft.ifft(np.fft.fft(K) * np.fft.fft(K_rev)).real
    assert np.allclose(conv, M_col, atol=1e-12), "Wavelet autocorrelation mismatch"
    theta_m = m / float(lam[0])
    return K, hat_K, theta_m


def analyze_discrete_voronoi_and_voids(pts: np.ndarray, m: int, name: str) -> Dict[str, float]:
    """Exact grid Voronoi cell volumes (L1 & L2) and uncovered void counts on (Z/mZ)^n."""
    n = pts.shape[1]
    N = len(pts)
    pts_f = pts.astype(np.float32)

    grid_iter = product(range(m), repeat=n)
    total_cells = m ** n
    vol2 = np.zeros(N, dtype=np.float64)
    vol1 = np.zeros(N, dtype=np.float64)
    covered = 0
    max_min_linf = 0.0

    batch: List[Tuple[int, ...]] = []
    batch_size = 2048
    for g in grid_iter:
        batch.append(g)
        if len(batch) == batch_size:
            h = np.array(batch, dtype=np.float32) + 0.5
            diff = np.abs(h[:, None, :] - pts_f[None, :, :])
            diff = np.minimum(diff, float(m) - diff)
            linf = np.max(diff, axis=2)
            min_linf = np.min(linf, axis=1)
            covered += int(np.sum(min_linf == 0.5))
            max_min_linf = max(max_min_linf, float(np.max(min_linf)))

            l2_sq = np.sum(diff ** 2, axis=2)
            w2 = (l2_sq == np.min(l2_sq, axis=1, keepdims=True))
            vol2 += np.sum(w2 / np.sum(w2, axis=1, keepdims=True), axis=0)

            l1 = np.sum(diff, axis=2)
            w1 = (l1 == np.min(l1, axis=1, keepdims=True))
            vol1 += np.sum(w1 / np.sum(w1, axis=1, keepdims=True), axis=0)
            batch.clear()
    if batch:
        h = np.array(batch, dtype=np.float32) + 0.5
        diff = np.abs(h[:, None, :] - pts_f[None, :, :])
        diff = np.minimum(diff, float(m) - diff)
        linf = np.max(diff, axis=2)
        min_linf = np.min(linf, axis=1)
        covered += int(np.sum(min_linf == 0.5))
        max_min_linf = max(max_min_linf, float(np.max(min_linf)))

        l2_sq = np.sum(diff ** 2, axis=2)
        w2 = (l2_sq == np.min(l2_sq, axis=1, keepdims=True))
        vol2 += np.sum(w2 / np.sum(w2, axis=1, keepdims=True), axis=0)

        l1 = np.sum(diff, axis=2)
        w1 = (l1 == np.min(l1, axis=1, keepdims=True))
        vol1 += np.sum(w1 / np.sum(w1, axis=1, keepdims=True), axis=0)

    assert covered == N * (2 ** n), f"{name}: covered mismatch {covered} != {N*(2**n)}"
    assert np.allclose(vol2, vol1, atol=1e-9), f"{name}: L1/L2 discrete Voronoi diverged!"
    assert abs(float(np.sum(vol2)) - float(total_cells)) < 1e-8

    return {
        "N": float(N),
        "total_cells": float(total_cells),
        "covered": float(covered),
        "void": float(total_cells - covered),
        "avg_vol": float(total_cells) / float(N),
        "min_vol": float(np.min(vol2)),
        "max_vol": float(np.max(vol2)),
        "std_vol": float(np.std(vol2)),
        "max_min_linf": max_min_linf,
    }


def verify_dead_void_slab_lemma(n: int = 4) -> None:
    """
    Verify Lem P1.3 constructively: if u = (2, 0, ..., 0) and w = (5, 0, ..., 0)
    are both in an independent set I subset (Z/7Z)^n, then ALL 2^{n-1} half-integer
    cells {3.5} x {-0.5, +0.5}^{n-1} are strictly uncovered by I + [-1, 1)^n.
    """
    u = np.zeros(n, dtype=int)
    u[0] = 2
    w = np.zeros(n, dtype=int)
    w[0] = 5
    # Any x in (Z/7Z)^n covering some h in {3.5} x {-0.5, +0.5}^{n-1} must lie in {3,4} x {-1,0,1}^{n-1}
    for x in product((3, 4), *([(-1, 0, 1)] * (n - 1))):
        xv = np.array([c % 7 for c in x], dtype=int)
        du = np.minimum(np.abs(xv - u), 7 - np.abs(xv - u))
        dw = np.minimum(np.abs(xv - w), 7 - np.abs(xv - w))
        assert int(np.max(du)) <= 1 or int(np.max(dw)) <= 1


def verify_noncubic_cross_polytope(pts: np.ndarray, m: int, delta: float, tau_ratio: float, rng: np.random.Generator) -> Dict[str, float]:
    """Evaluate packed volume, union fraction, and overlap multiplicity for K(delta, tau)."""
    n = pts.shape[1]
    box_rad = 1.0 + delta
    tau = tau_ratio * n
    n_samples = 30000
    u = rng.uniform(-box_rad, box_rad, size=(n_samples, n))
    vol_K = ((2.0 * box_rad) ** n) * float(np.mean(np.sum(np.abs(u), axis=1) <= tau))

    xs = rng.uniform(0.0, float(m), size=(n_samples, n))
    diff = np.abs(xs[:, None, :] - pts.astype(float)[None, :, :])
    diff = np.minimum(diff, float(m) - diff)
    M = np.sum((np.max(diff, axis=2) <= box_rad) & (np.sum(diff, axis=2) <= tau), axis=1)
    return {
        "vol_K": vol_K,
        "union_frac": float(np.mean(M >= 1)),
        "max_M": float(np.max(M)),
        "mean_M": float(np.mean(M)),
        "second_moment_ratio": float(np.mean(M ** 2) / (np.mean(M) ** 2)),
    }


def evaluate_wavelet_renyi_and_kurtosis(pts: np.ndarray, m: int, ph1: float = 0.0, ph2: float = 0.0) -> Dict[str, object]:
    """
    Compute f_I(x) = sum_{v in I} K^{otimes n}(x - v) and p_I(x) = f_I(x)^2 / |I|.
    Verify exact Renyi-1/2 + negativity identity and coordinate-revelation Shannon KL chain rule.
    """
    n = pts.shape[1]
    N = len(pts)
    K, hat_K, theta_m = make_lovasz_wavelet_1d(m, ph1=ph1, ph2=ph2)
    ind = np.zeros([m] * n, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    hat_Kn = hat_K
    for _ in range(n - 1):
        hat_Kn = np.multiply.outer(hat_Kn, hat_K)
    f_I = np.fft.ifftn(np.fft.fftn(ind) * hat_Kn).real

    l2_sq = float(np.sum(f_I ** 2))
    assert abs(l2_sq - float(N)) < 1e-8, f"Orthogonality failed: {l2_sq} != {N}"

    p_I = (f_I ** 2) / float(N)
    assert abs(float(np.sum(p_I)) - 1.0) < 1e-10

    H_half = 2.0 * math.log2(float(np.sum(np.sqrt(p_I))))
    D_half = n * math.log2(m) - H_half
    sum_f = float(np.sum(f_I))
    sum_abs_f = float(np.sum(np.abs(f_I)))
    delta_neg = (sum_abs_f - sum_f) / sum_f
    neg_pen = 2.0 * math.log2(1.0 + delta_neg)

    lhs = math.log2(N)
    rhs = n * math.log2(theta_m) - D_half - neg_pen
    assert abs(lhs - rhs) < 1e-9, f"Renyi-1/2 identity mismatch: {lhs} != {rhs}"

    # Coordinate-revelation Shannon KL chain rule on p_I
    step_D1: List[float] = []
    prev_H = 0.0
    for k in range(1, n + 1):
        axes = tuple(range(k, n))
        p_marg = np.sum(p_I, axis=axes) if axes else p_I
        nz = p_marg > 1e-30
        H_k = -float(np.sum(p_marg[nz] * np.log2(p_marg[nz])))
        step_D1.append(math.log2(m) - (H_k - prev_H))
        prev_H = H_k
    D_1 = sum(step_D1)

    kappa4 = float(np.mean(f_I ** 4) / (np.mean(f_I ** 2) ** 2))
    return {
        "theta_m": theta_m,
        "D_half_per_coord": D_half / n,
        "neg_pen_per_coord": neg_pen / n,
        "D1_per_coord": D_1 / n,
        "step_D1": step_D1,
        "kappa4": kappa4,
        "min_f": float(np.min(f_I)),
        "max_f": float(np.max(f_I)),
        "std_f": float(np.std(f_I)),
    }


def evaluate_cube_shift_kl_and_survival(pts: np.ndarray, m: int) -> Dict[str, object]:
    """
    1. Cube-shift Z = X + U (U ~ Unif({-1,0}^n)) coordinate-revelation KL chain rule.
    2. 2-copy & 3-copy coordinate-revelation survival martingales.
    """
    n = pts.shape[1]
    N = len(pts)
    Z_pts = []
    for v in pts:
        for d in product((-1, 0), repeat=n):
            Z_pts.append(tuple((int(v[k]) + d[k]) % m for k in range(n)))
    Z_arr = np.array(Z_pts, dtype=np.int16)
    assert len(Z_arr) == N * (2 ** n)

    ent = []
    for k in range(1, n + 1):
        cnt = Counter(map(tuple, Z_arr[:, :k].tolist()))
        probs = np.array(list(cnt.values()), dtype=np.float64) / float(len(Z_arr))
        ent.append(-float(np.sum(probs * np.log2(probs))))
    cond_H = [ent[0]] + [ent[i] - ent[i - 1] for i in range(1, n)]
    step_KL = [math.log2(m) - h for h in cond_H]
    assert abs(sum(step_KL) - (n * math.log2(m / 2.0) - math.log2(N))) < 1e-9
    # Verify terminal KL >= log2(m / (2 * alpha(C_m)))
    alpha_1 = 2 if m == 5 else 3
    assert step_KL[-1] >= math.log2(m / (2.0 * alpha_1)) - 1e-12

    # 2-copy and 3-copy survival martingales
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    adj_k = (diff <= 1)
    cur = np.ones((N, N), dtype=bool)
    p2 = [1.0]
    p3 = [1.0]
    for k in range(n):
        cur = cur & adj_k[:, :, k]
        p2.append(float(np.mean(cur)))
        deg_y = np.sum(cur, axis=0, dtype=np.float64)
        p3.append(float(np.sum(deg_y ** 2) / (N ** 3)))
    assert abs(p2[-1] - 1.0 / N) < 1e-12
    assert abs(p3[-1] - 1.0 / (N ** 2)) < 1e-12

    inv_cond_2 = [p2[k] / p2[k + 1] for k in range(n)]
    step_base_3 = [math.sqrt(p3[k] / p3[k + 1]) for k in range(n)]
    return {
        "total_KL": sum(step_KL),
        "step_KL": step_KL,
        "inv_cond_2": inv_cond_2,
        "step_base_3": step_base_3,
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(42)

    print("=== 1. Witness Integrity & Discrete Voronoi / Void Quantization (Thm P1.1-P1.3) ===")
    verify_dead_void_slab_lemma(4)
    print("  [PASS] Lem P1.3: 2^{n-1} Quantized Dead-Void Slab verified exhaustively for n=4.")

    witness_names = ("C5_sq", "C7_sq", "C7_cube", "C7_p4", "C7_p5")
    for wname in witness_names:
        m = 5 if "C5" in wname else 7
        words = bk.get_witness(wname)
        assert bk.verify_cycle_power_indep(words, n=m, complement=False), f"Invalid witness {wname}"
        pts = np.array(words, dtype=int)
        vstats = analyze_discrete_voronoi_and_voids(pts, m, wname)
        print(
            f"  [{wname:7s}] |I|={int(vstats['N']):3d}, avg_vol={vstats['avg_vol']:7.4f}, "
            f"void={int(vstats['void']):4d}, min_Vor={vstats['min_vol']:6.3f}, "
            f"max_Vor={vstats['max_vol']:6.3f}, std_Vor={vstats['std_vol']:.4f}, "
            f"max_dist_Linf={vstats['max_min_linf']:.1f}"
        )
        if wname == "C5_sq":
            assert vstats["std_vol"] < 1e-12, "C5_sq must have zero Voronoi variance!"
        else:
            assert vstats["std_vol"] > 0.3, f"{wname} must have positive Voronoi variance!"

    print("\n=== 2. Rigorous d-Slab Quantized-Void Packing Bounds (Thm P1.3) ===")
    exact_alphas = [(1, 3), (2, 10), (3, 33)]
    for d, alpha_d in exact_alphas:
        factor = (2 ** d) * alpha_d / (7 ** d)
        print(f"  d={d} (exact alpha={alpha_d}): |I| <= {factor:.6f} * 3.5^n for all n >= {d}")

    print("\n=== 3. Non-Cubic Truncated Cross-Polytopes K(delta, tau) & Chiral Wavelet Kurtosis (Con P1.4) ===")
    for wname in ("C5_sq", "C7_sq", "C7_cube", "C7_p4"):
        m = 5 if "C5" in wname else 7
        pts = np.array(bk.get_witness(wname), dtype=int)
        b_stats = verify_noncubic_cross_polytope(pts, m, delta=0.40, tau_ratio=0.85, rng=rng)
        w_sym = evaluate_wavelet_renyi_and_kurtosis(pts, m, 0.0, 0.0)
        if m == 7:
            w_chi = evaluate_wavelet_renyi_and_kurtosis(pts, m, math.pi / 2.0, 0.0)
            chi_str = f"chiral(pi/2,0): D_half/n={w_chi['D_half_per_coord']:.5f}, D1/n={w_chi['D1_per_coord']:.5f}, kappa4={w_chi['kappa4']:.4f}"
        else:
            chi_str = "self-complementary"
        print(
            f"  [{wname:7s}] K(0.4,0.85n): Vol={b_stats['vol_K']:6.3f}, union={b_stats['union_frac']:.4f}, "
            f"max_M={int(b_stats['max_M'])} | sym wavelet: D_half/n={w_sym['D_half_per_coord']:.5f}, "
            f"neg/n={w_sym['neg_pen_per_coord']:.5f}, kappa4={w_sym['kappa4']:.4f} | {chi_str}"
        )

    print("\n=== 4. Coordinate-Revelation Martingales & Wavelet Renyi-1/2 (Thm P2.1-P2.2) ===")
    for wname in witness_names:
        m = 5 if "C5" in wname else 7
        pts = np.array(bk.get_witness(wname), dtype=int)
        w_sym = evaluate_wavelet_renyi_and_kurtosis(pts, m, 0.0, 0.0)
        m_stats = evaluate_cube_shift_kl_and_survival(pts, m)
        print(
            f"  [{wname:7s}] Cube-Shift KL={m_stats['total_KL']:.4f} "
            f"(steps={[round(x, 4) for x in m_stats['step_KL']]}) | "
            f"Wavelet step_D1={[round(x, 4) for x in w_sym['step_D1']]} | "
            f"2-copy 1/condP={[round(x, 3) for x in m_stats['inv_cond_2']]}"
        )

    print("\n=== 5. Benchmark Kit Gate Checks (Baseline Cube-Packing chi_bar_f vs Lovasz Wavelet) ===")
    # Evaluate continuous torus cube-packing baseline (= chi_bar_f) and Lovasz wavelet baseline on standard graphs
    cube_pack_vals = {
        "K2": 1.0,
        "C5": 2.5,
        "C7": 3.5,
        "C7_compl": 7.0 / 3.0,
        "C5_sq": 6.25,
        "C7_sq": 12.25,
        "C7_cube": 42.875,
        "Gilbert32": 16.0 / 3.0,
        "Haemers27": 9.0,
        "Schlafli27": 4.5,
        "K2*K2": 1.0,
        "K2*C5": 2.5,
        "K2*C7": 3.5,
        "K2*C7_compl": 7.0 / 3.0,
        "C5*C7": 8.75,
        "C5*C7_compl": 2.5 * (7.0 / 3.0),
        "C7*C7_compl": 3.5 * (7.0 / 3.0),
    }
    rep_cube = bk.check_gates(cube_pack_vals, name="Cube_Packing_3.5", include_harness=True, check_large_pairs=False)
    rep_lov = bk.check_gates(bk.solve_lovasz_sdp_fast, name="Wavelet_L2_Lovasz", include_harness=True, check_large_pairs=False)
    for rep in (rep_cube, rep_lov):
        print(
            f"  [{rep.name:18s}] G1(C5>=sqrt5)={rep.g1_c5_sound} ({rep.g1_c5_val:.6f}) | "
            f"G2(prod>=7)={rep.g2_compl_lock} (C7c={rep.g2_c7_compl_val:.6f}, >2.109916: {rep.g2_c7_compl_gt_2_109916}) | "
            f"G3(submult)={rep.g3_submultiplicative} | G4(<3.317667)={rep.g4_beats_lovasz} | harness={rep.harness_verdict}"
        )

    elapsed = time.perf_counter() - t0
    print(f"\nALL PACKING CHECKS PASSED in {elapsed:.3f}s (exit 0).")


if __name__ == "__main__":
    main()
