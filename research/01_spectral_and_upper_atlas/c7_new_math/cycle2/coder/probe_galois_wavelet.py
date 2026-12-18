#!/usr/bin/env python3
"""
probe_galois_wavelet.py — Cycle 2 Fast Probe #1 (`@lab-coder` -> `@inventor-algebra`, `@inventor-packing`)

For C5_sq(5) (Q(sqrt(5))) vs C7_sq(10), C7_cube(33), C7_p4(108), C7_p5(367) (Q(cos(pi/7))):
  1. Computes Lovasz's wavelet f_I = K_m^{otimes n} * 1_I AND its exact Galois conjugates
     f_I^{(sigma_2)}, f_I^{(sigma_3)} (replacing cos(pi/7) -> cos(3pi/7), cos(5pi/7) in K_7;
     cos(pi/5) -> cos(3pi/5) in K_5).
  2. Computes the exact algebraic-integer autocorrelation field
     g_I = M_m^{otimes n} * 1_I in O_K (K = Q(cos(pi/7))) and its Galois conjugates
     g_I^{(sigma_2)}, g_I^{(sigma_3)}, verifying exact rational-integer field norm
     N_{K/Q}(g_I(x)) in Z at every x in (Z/7Z)^n!
  3. Measures L1, L2, Linf norms, Renyi-1/2 divergence D_{1/2}/n, negativity Delta_neg/n,
     and how large f_I^{(sigma_2)}, f_I^{(sigma_3)} and g_I^{(sigma_2)} grow when f_I stays flat.
  4. Runs an exhaustive census across ALL 1,016 Aut(C7^3)-orbits of C7^3(33).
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

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def build_cycle_wavelet_and_M(m: int, angle: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    For base m (5 or 7) and angle theta_ang in {pi/m, 3pi/m, ...}:
      M(0) = 1, M(+-1) = 1 / (2 cos(angle)), M(else) = 0.
      lam = fft(M).real = 1 + cos(2 pi k / m) / cos(angle).
      hat_K = sqrt(lam + 0j) (complex when lam < 0 under nontrivial Galois conjugates).
    """
    c = 1.0 / (2.0 * math.cos(angle))
    M = np.zeros(m, dtype=np.float64)
    M[0] = 1.0
    M[1] = c
    M[m - 1] = c
    lam = np.fft.fft(M).real
    # Snap exact theoretical zero mode (k = +-(m-1)/2) if tiny numerical noise
    lam[np.abs(lam) < 1e-13] = 0.0
    hat_K = np.sqrt(lam.astype(np.complex128))
    return M, lam, hat_K


def tensor_outer_power(vec: np.ndarray, n: int) -> np.ndarray:
    out = vec
    for _ in range(n - 1):
        out = np.multiply.outer(out, vec)
    return out


def analyze_galois_wavelet(
    pts: Sequence[Sequence[int]],
    m: int,
    angles: Sequence[float],
    name: str,
) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    ind = np.zeros((m,) * n, dtype=np.float64)
    ind[tuple(arr.T)] = 1.0
    F_ind = np.fft.fftn(ind)

    fs: List[np.ndarray] = []
    gs: List[np.ndarray] = []
    for ang in angles:
        _, lam, hat_K = build_cycle_wavelet_and_M(m, ang)
        L_n = tensor_outer_power(lam, n)
        K_n = tensor_outer_power(hat_K, n)
        g = np.fft.ifftn(F_ind * L_n).real
        f = np.fft.ifftn(F_ind * K_n)
        gs.append(g)
        fs.append(f)

    # Primary wavelet Renyi-1/2 and negativity (matches Cycle 1 Thm P2.1)
    f1 = fs[0].real
    l2_sq = float(np.sum(f1 ** 2))
    assert abs(l2_sq - float(N)) < 1e-7, f"{name}: L2^2={l2_sq} != N={N}"
    p_I = (f1 ** 2) / float(N)
    H_half = 2.0 * math.log2(float(np.sum(np.sqrt(p_I))))
    D_half = n * math.log2(m) - H_half
    delta_neg = (float(np.sum(np.abs(f1))) - float(np.sum(f1))) / (2.0 * max(1e-15, float(np.sum(f1))))
    neg_term = 2.0 * math.log2(1.0 + delta_neg)

    # Algebraic integer norm N_{K/Q}(g_I(x)) = prod_sigma g_I^(sigma)(x) in Z
    norm_g = np.ones_like(gs[0])
    for g in gs:
        norm_g *= g
    norm_g_round = np.round(norm_g)
    max_int_err = float(np.max(np.abs(norm_g - norm_g_round)))
    assert max_int_err < 1e-6, f"{name}: N(g_I) not integer, err={max_int_err}"
    norm_g_int = norm_g_round.astype(np.int64)

    # Product of wavelet conjugates |prod_sigma f_I^(sigma)(x)|
    prod_f = np.ones_like(fs[0], dtype=np.complex128)
    for f in fs:
        prod_f *= f
    abs_prod_f = np.abs(prod_f)

    # Cover check: g_1(x) > 0 iff x in I + {-1, 0, 1}^n
    nonzero_mask = np.abs(gs[0]) > 1e-10
    void_frac = float(np.mean(~nonzero_mask))
    covered_count = int(np.sum(nonzero_mask))
    if covered_count > 0:
        assert np.all(np.abs(norm_g_int[nonzero_mask]) >= 1), f"{name}: nonzero g_I had zero norm!"
        min_abs_ng_cov = int(np.min(np.abs(norm_g_int[nonzero_mask])))
        min_g1_cov = float(np.min(np.abs(gs[0][nonzero_mask])))
        # AM-GM / norm integrality ratio on covered points: (|g2 * g3| * g1)^(1/deg) >= 1
        geom_mean_cov = np.abs(norm_g[nonzero_mask]) ** (1.0 / len(angles))
        min_geom_g_cov = float(np.min(geom_mean_cov))
        mean_geom_g_cov = float(np.mean(geom_mean_cov))
    else:
        min_abs_ng_cov = 0
        min_g1_cov = 0.0
        min_geom_g_cov = 0.0
        mean_geom_g_cov = 0.0

    f_stats: List[Dict[str, float]] = []
    for idx, f in enumerate(fs):
        af = np.abs(f)
        l1 = float(np.sum(af))
        l2 = float(math.sqrt(float(np.sum(af ** 2))))
        linf = float(np.max(af))
        f_stats.append({
            "sigma": idx + 1,
            "L1": l1,
            "L2": l2,
            "Linf": linf,
            "L2_per_rootN": l2 / math.sqrt(float(N)),
            "L2_rate": (l2 / math.sqrt(float(N))) ** (1.0 / n) if idx > 0 else 1.0,
        })

    g_stats: List[Dict[str, float]] = []
    for idx, g in enumerate(gs):
        ag = np.abs(g)
        g_stats.append({
            "sigma": idx + 1,
            "L1": float(np.sum(ag)),
            "L2": float(math.sqrt(float(np.sum(ag ** 2)))),
            "Linf": float(np.max(ag)),
            "min_val": float(np.min(g)),
            "max_val": float(np.max(g)),
        })

    # Log-Galois energy excess: (1/n) * log2( ||f^(sig2)||_2 / sqrt(N) )
    sig2_l2_excess_per_n = math.log2(max(1e-15, f_stats[1]["L2"] / math.sqrt(float(N)))) / n
    sig3_l2_excess_per_n = (
        math.log2(max(1e-15, f_stats[2]["L2"] / math.sqrt(float(N)))) / n
        if len(f_stats) > 2 else 0.0
    )

    return {
        "name": name,
        "base_m": m,
        "dim": n,
        "N": N,
        "rate": float(N ** (1.0 / n)),
        "D_half_per_n": D_half / n,
        "neg_term_per_n": neg_term / n,
        "total_deficit_per_n": (D_half + neg_term) / n,
        "void_frac": void_frac,
        "covered_count": covered_count,
        "max_norm_int_err": max_int_err,
        "min_abs_norm_g_covered": min_abs_ng_cov,
        "min_g1_covered": min_g1_cov,
        "min_geom_g_covered": min_geom_g_cov,
        "mean_geom_g_covered": mean_geom_g_cov,
        "max_abs_prod_f": float(np.max(abs_prod_f)),
        "mean_abs_prod_f": float(np.mean(abs_prod_f)),
        "min_abs_prod_f_covered": float(np.min(abs_prod_f[nonzero_mask])) if covered_count > 0 else 0.0,
        "sig2_l2_excess_bits_per_n": sig2_l2_excess_per_n,
        "sig3_l2_excess_bits_per_n": sig3_l2_excess_per_n,
        "f_stats": f_stats,
        "g_stats": g_stats,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("probe_galois_wavelet.py — Galois Conjugates of Lovasz Wavelets f_I and g_I")
    print("=" * 84)

    angs_5 = [math.pi / 5.0, 3.0 * math.pi / 5.0]
    angs_7 = [math.pi / 7.0, 3.0 * math.pi / 7.0, 5.0 * math.pi / 7.0]

    cases = [
        ("C5_sq(5)", 5, angs_5, bk.get_witness("C5_sq")),
        ("C7_sq(10)", 7, angs_7, bk.get_witness("C7_sq")),
        ("C7_cube(33)", 7, angs_7, bk.get_witness("C7_cube")),
        ("C7_p4(108)", 7, angs_7, bk.get_witness("C7_p4")),
        ("C7_p5(367)", 7, angs_7, bk.get_witness("C7_p5")),
    ]

    results: List[Dict[str, Any]] = []
    for label, m, angs, pts in cases:
        res = analyze_galois_wavelet(pts, m, angs, label)
        results.append(res)
        f1, f2 = res["f_stats"][0], res["f_stats"][1]
        g1, g2 = res["g_stats"][0], res["g_stats"][1]
        print(f"\n--- {label} (m={m}, n={res['dim']}, N={res['N']}, rate={res['rate']:.6f}) ---")
        print(
            f"  Wavelet deficit: D_half/n={res['D_half_per_n']:.5f}, "
            f"neg/n={res['neg_term_per_n']:.5f}, sum/n={res['total_deficit_per_n']:.5f}"
        )
        print(
            f"  f_I^(sig1): L1={f1['L1']:.4f}, L2={f1['L2']:.4f}, Linf={f1['Linf']:.5f}"
        )
        print(
            f"  f_I^(sig2): L1={f2['L1']:.4f}, L2={f2['L2']:.4f}, Linf={f2['Linf']:.5f}, "
            f"L2_rate={f2['L2_rate']:.5f}, excess/n={res['sig2_l2_excess_bits_per_n']:.5f} bits"
        )
        if len(res["f_stats"]) > 2:
            f3 = res["f_stats"][2]
            print(
                f"  f_I^(sig3): L1={f3['L1']:.4f}, L2={f3['L2']:.4f}, Linf={f3['Linf']:.5f}, "
                f"L2_rate={f3['L2_rate']:.5f}, excess/n={res['sig3_l2_excess_bits_per_n']:.5f} bits"
            )
        print(
            f"  |prod_sigma f_I^(sigma)|: mean={res['mean_abs_prod_f']:.5f}, "
            f"max={res['max_abs_prod_f']:.5f}, min_cov={res['min_abs_prod_f_covered']:.5f}"
        )
        print(
            f"  g_I (O_K integer!): max_int_err={res['max_norm_int_err']:.2e}, "
            f"void={res['void_frac']:.4f}, min|N(g)|_cov={res['min_abs_norm_g_covered']}, "
            f"min_geom_cov={res['min_geom_g_covered']:.4f}"
        )
        print(
            f"  g_I^(sig1) Linf={g1['Linf']:.4f} | g_I^(sig2) L2={g2['L2']:.4f}, Linf={g2['Linf']:.4f}"
            + (f" | g_I^(sig3) L2={res['g_stats'][2]['L2']:.4f}, Linf={res['g_stats'][2]['Linf']:.4f}" if len(res["g_stats"]) > 2 else "")
        )

    # Exhaustive census on ALL 1,016 Aut(C7^3)-orbits of C7^3(33)
    orbits = bk.load_c7_cube_all_33_orbits()
    min_sig2_l2 = float("inf")
    max_sig2_l2 = 0.0
    min_def = float("inf")
    max_def = 0.0
    min_g2_l2 = float("inf")
    corr_pairs: List[Tuple[float, float]] = []
    for oid, orb in enumerate(orbits):
        r = analyze_galois_wavelet(orb, 7, angs_7, f"C7_cube_orb_{oid}")
        s2_l2 = r["f_stats"][1]["L2"]
        g2_l2 = r["g_stats"][1]["L2"]
        td = r["total_deficit_per_n"]
        min_sig2_l2 = min(min_sig2_l2, s2_l2)
        max_sig2_l2 = max(max_sig2_l2, s2_l2)
        min_g2_l2 = min(min_g2_l2, g2_l2)
        min_def = min(min_def, td)
        max_def = max(max_def, td)
        corr_pairs.append((td, r["sig2_l2_excess_bits_per_n"]))

    tds = np.array([p[0] for p in corr_pairs])
    ex2 = np.array([p[1] for p in corr_pairs])
    corr = float(np.corrcoef(tds, ex2)[0, 1])

    print(f"\n--- Exhaustive Census over ALL {len(orbits)} Aut(C7^3)-Orbits of C7^3(33) ---")
    print(f"  total_deficit/n in [{min_def:.5f}, {max_def:.5f}]")
    print(f"  ||f_I^(sig2)||_2 in [{min_sig2_l2:.4f}, {max_sig2_l2:.4f}] (vs sqrt(33)={math.sqrt(33):.4f})")
    print(f"  ||g_I^(sig2)||_2 min = {min_g2_l2:.4f}")
    print(f"  corr(total_deficit/n, sig2_l2_excess_bits/n) = {corr:+.4f}")

    out_path = C7_NEW_MATH / "cycle2" / "coder" / "probe_galois_wavelet_results.json"
    out_path.write_text(
        json.dumps(
            {
                "cases": results,
                "c7_cube_1016_orbits": {
                    "count": len(orbits),
                    "total_deficit_per_n_min": min_def,
                    "total_deficit_per_n_max": max_def,
                    "f_sig2_L2_min": min_sig2_l2,
                    "f_sig2_L2_max": max_sig2_l2,
                    "g_sig2_L2_min": min_g2_l2,
                    "corr_deficit_vs_sig2_excess": corr,
                },
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
