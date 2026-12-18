#!/usr/bin/env python3
"""
probe_m3_galois_spectrum.py — Cycle 5 Probe #1 (`@lab-coder` -> `@inventor-packing`, `@inventor-algebra`, `@inventor-sift`, `@inventor-banach`)

Part (a): Exact Fourier & Galois-orbit spectral census on C5_sq(5) vs C7_sq(10),
  C7_cube(33) (canonical + ALL 1,016 Aut(C7^3)-orbits!), C7_p4(108), C7_p5(367):
    - Mass split across DC, M3 ({c1,c2,c3 >= 1}), S3 ({c1=c2=0, c3 >= 1}),
      2-color mixed (exactly one c_j == 0), and S1/S2 ({c3 == 0}).
    - Galois-orbit ratio max_j W(j k)/min_j W(j k), integer orbit trace
      sum_{j=1}^3 W(j k) in Z_{>=0}, and integer orbit norm prod_{j=1}^3 W(j k) in Z_{>=0}
      across (c0, c1, c2, c3) types.
    - Additive energy E(I)/7^n (= Tr(Y_sym^2)) vs 3.995^n vs |I|^2 (= Tr(Y^2)).

Part (b): Symmetric multilinear edge-zero LP on M3 vs M2 (C5) for n = 2, 3, 4, 5, 6, 7, 8, 10:
    - Strict M3-only (E_1..E_n == 0 and E_1..E_n <= 0) vs M2-only on C5^n.
    - E_1-only M3 LP (showing (0, 1, 1, n-2) concentration).
    - Minimum non-M3 spillover mass (1 - p_DC - p_M3) required for full E_1..E_n == 0.
    - M3 + 2-color (forbidding 1-color S1, S2, S3) full E_1..E_n == 0 LP.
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
from scipy.optimize import linprog

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def classify_c7_spectrum(pts: Sequence[Sequence[int]]) -> Dict[str, Any]:
    """Exact Fourier mass split & Galois-orbit invariants on (Z/7Z)^n."""
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    m = 7
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2  # Algebraic integer in O_K^+; sum = 7^n * N
    tot_W = float(np.sum(W))
    assert abs(tot_W - (7 ** n) * N) < 1e-6

    # Precompute coordinates of every grid index in (Z/7Z)^n
    # Use fast vectorized index arrays
    grid_axes = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid_axes], axis=1)  # (7^n, n)
    W_flat = W.ravel()

    # Shell color counts (c0, c1, c2, c3)
    cls = np.minimum(K_mat, m - K_mat)  # values in {0, 1, 2, 3}
    c0 = np.sum(cls == 0, axis=1)
    c1 = np.sum(cls == 1, axis=1)
    c2 = np.sum(cls == 2, axis=1)
    c3 = np.sum(cls == 3, axis=1)

    is_dc = (c0 == n)
    is_m3 = (c1 >= 1) & (c2 >= 1) & (c3 >= 1)
    is_s3 = (c1 == 0) & (c2 == 0) & (c3 >= 1)
    is_s12_only = (c3 == 0) & (~is_dc)
    n_colors = (c1 > 0).astype(int) + (c2 > 0).astype(int) + (c3 > 0).astype(int)
    is_2color = (n_colors == 2)
    is_2color_c1_0 = is_2color & (c1 == 0)
    is_2color_c2_0 = is_2color & (c2 == 0)
    is_2color_c3_0 = is_2color & (c3 == 0)

    def frac(mask: np.ndarray) -> float:
        return float(np.sum(W_flat[mask])) / tot_W

    def non_dc_frac(mask: np.ndarray) -> float:
        return float(np.sum(W_flat[mask])) / max(1e-15, tot_W - float(W_flat[is_dc][0]))

    # Galois conjugates W(k), W(2k), W(3k) via index lookup
    pows = np.array([m ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    idx_2k = ((2 * K_mat) % m) @ pows
    idx_3k = ((3 * K_mat) % m) @ pows
    W1 = W_flat
    W2 = W_flat[idx_2k]
    W3 = W_flat[idx_3k]

    tr_orbit = W1 + W2 + W3
    norm_orbit = W1 * W2 * W3
    max_tr_err = float(np.max(np.abs(tr_orbit - np.round(tr_orbit))))
    max_norm_err = float(np.max(np.abs(norm_orbit - np.round(norm_orbit))))
    assert max_tr_err < 1e-5, f"Orbit trace not integer: {max_tr_err}"
    assert max_norm_err < 1e-3, f"Orbit norm not integer: {max_norm_err}"

    # Orbit stats by category (excluding DC)
    nz_orbit = (W1 > 1e-8) & (W2 > 1e-8) & (W3 > 1e-8) & (~is_dc)
    ratios = np.maximum(np.maximum(W1, W2), W3) / np.maximum(1e-12, np.minimum(np.minimum(W1, W2), W3))

    def cat_stats(mask: np.ndarray) -> Dict[str, Any]:
        sub = mask & (~is_dc)
        sub_nz = sub & nz_orbit
        zero_part = sub & (~nz_orbit)
        return {
            "count_modes": int(np.sum(sub)),
            "mass_frac_total": frac(sub),
            "mass_frac_non_dc": non_dc_frac(sub),
            "nonzero_norm_modes": int(np.sum(sub_nz)),
            "zero_norm_modes": int(np.sum(zero_part)),
            "max_ratio_nz": float(np.max(ratios[sub_nz])) if np.any(sub_nz) else None,
            "median_ratio_nz": float(np.median(ratios[sub_nz])) if np.any(sub_nz) else None,
            "max_orbit_trace": int(np.round(np.max(tr_orbit[sub]))) if np.any(sub) else 0,
            "max_orbit_norm": int(np.round(np.max(norm_orbit[sub]))) if np.any(sub) else 0,
        }

    # Additive energy E(I) / 7^n = Tr(Y_sym^2) = sum W^2 / 7^{2n}
    tr_ysym_sq = float(np.sum(W_flat ** 2)) / float(7 ** (2 * n))
    tr_y_sq = float(N ** 2)
    y_opt_tr_sq = (
        (bk.THETA_C7_EXACT ** 2)
        * float(np.sum(bk.build_lovasz_spectral_data("C7").primal_fourier_weights ** 2))
    ) ** n

    return {
        "n": n,
        "N": N,
        "dc_frac": frac(is_dc),
        "M3": cat_stats(is_m3),
        "S3": cat_stats(is_s3),
        "S12_only": cat_stats(is_s12_only),
        "two_color_all": cat_stats(is_2color),
        "two_color_c1_0": cat_stats(is_2color_c1_0),
        "two_color_c2_0": cat_stats(is_2color_c2_0),
        "two_color_c3_0": cat_stats(is_2color_c3_0),
        "max_tr_int_err": max_tr_err,
        "max_norm_int_err": max_norm_err,
        "Tr_Ysym_sq": tr_ysym_sq,
        "Tr_Yopt_sq": y_opt_tr_sq,
        "Tr_Y_rank1_sq": tr_y_sq,
        "Tr_Ysym_over_Tr_Yopt": tr_ysym_sq / y_opt_tr_sq,
    }


def classify_c5_spectrum(pts: Sequence[Sequence[int]]) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    m = 5
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2
    tot_W = float(np.sum(W))
    grid_axes = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid_axes], axis=1)
    W_flat = W.ravel()
    cls = np.minimum(K_mat, m - K_mat)
    c0 = np.sum(cls == 0, axis=1)
    c1 = np.sum(cls == 1, axis=1)
    c2 = np.sum(cls == 2, axis=1)
    is_dc = (c0 == n)
    is_m2 = (c1 >= 1) & (c2 >= 1)
    is_s1 = (c1 >= 1) & (c2 == 0)
    is_s2 = (c1 == 0) & (c2 >= 1)
    tr_ysym_sq = float(np.sum(W_flat ** 2)) / float(5 ** (2 * n))
    return {
        "n": n,
        "N": N,
        "dc_frac": float(np.sum(W_flat[is_dc])) / tot_W,
        "M2_frac_total": float(np.sum(W_flat[is_m2])) / tot_W,
        "S1_frac_total": float(np.sum(W_flat[is_s1])) / tot_W,
        "S2_frac_total": float(np.sum(W_flat[is_s2])) / tot_W,
        "Tr_Ysym_sq": tr_ysym_sq,
        "Tr_Y_rank1_sq": float(N ** 2),
    }


def solve_multilinear_lps(ns: Sequence[int]) -> List[Dict[str, Any]]:
    """
    Solve symmetric multilinear edge-zero LPs on C7^n (M3-only, M3 E1-only,
    min non-M3 spillover, and M3 + 2-color) vs C5^n (M2-only) for n in ns.
    """
    r5 = [1.0, math.cos(2.0 * math.pi / 5.0), math.cos(4.0 * math.pi / 5.0)]
    r7 = [1.0, math.cos(2.0 * math.pi / 7.0), math.cos(4.0 * math.pi / 7.0), math.cos(6.0 * math.pi / 7.0)]

    def build_constraints(types: Sequence[Tuple[int, ...]], r_vals: Sequence[float], n: int) -> np.ndarray:
        M_eq = np.zeros((n, len(types)), dtype=float)
        for col, counts in enumerate(types):
            poly = np.array([1.0])
            for a, cnt in enumerate(counts):
                for _ in range(cnt):
                    poly = np.convolve(poly, [1.0, r_vals[a]])
            for k in range(1, n + 1):
                M_eq[k - 1, col] = poly[k] / math.comb(n, k)
        return M_eq

    rows: List[Dict[str, Any]] = []
    for n in ns:
        # C5 M2-only LP
        types5 = [
            (m0, m1, n - m0 - m1)
            for m0 in range(n + 1)
            for m1 in range(n - m0 + 1)
            if m0 == n or (m1 >= 1 and (n - m0 - m1) >= 1)
        ]
        M5 = build_constraints(types5, r5, n)
        c5 = np.zeros(len(types5))
        c5[types5.index((n, 0, 0))] = -(5.0 ** n)
        res5 = linprog(
            c5,
            A_eq=np.vstack([np.ones((1, len(types5))), M5]),
            b_eq=np.array([1.0] + [0.0] * n),
            bounds=(0, None),
            method="highs",
        )
        c5_m2_eq = float(-res5.fun) if res5.success else None

        # C7 all types
        types7 = [
            (m0, m1, m2, n - m0 - m1 - m2)
            for m0 in range(n + 1)
            for m1 in range(n - m0 + 1)
            for m2 in range(n - m0 - m1 + 1)
        ]
        M7 = build_constraints(types7, r7, n)
        dc7 = types7.index((n, 0, 0, 0))
        c7 = np.zeros(len(types7))
        c7[dc7] = -(7.0 ** n)

        # 1. Strict M3-only (eq & ub)
        idx_m3 = [i for i, t in enumerate(types7) if t == (n, 0, 0, 0) or (t[1] >= 1 and t[2] >= 1 and t[3] >= 1)]
        res7_m3_eq = linprog(
            c7[idx_m3],
            A_eq=np.vstack([np.ones((1, len(idx_m3))), M7[:, idx_m3]]),
            b_eq=np.array([1.0] + [0.0] * n),
            bounds=(0, None),
            method="highs",
        )
        res7_m3_ub = linprog(
            c7[idx_m3],
            A_ub=M7[:, idx_m3],
            b_ub=np.zeros(n),
            A_eq=np.ones((1, len(idx_m3))),
            b_eq=np.array([1.0]),
            bounds=(0, None),
            method="highs",
        )

        # 2. M3-only with E_1 == 0 only (shows (0,1,1,n-2) dual concentration!)
        res7_m3_e1 = linprog(
            c7[idx_m3],
            A_eq=np.vstack([np.ones((1, len(idx_m3))), M7[:1, idx_m3]]),
            b_eq=np.array([1.0, 0.0]),
            bounds=(0, None),
            method="highs",
        )
        v_e1 = float(-res7_m3_e1.fun) if res7_m3_e1.success else 0.0
        top_e1 = [
            (list(types7[idx_m3[i]]), round(float(res7_m3_e1.x[i]), 5))
            for i in range(len(idx_m3))
            if res7_m3_e1.success and res7_m3_e1.x[i] > 1e-5
        ]

        # 3. Minimum non-M3 spillover mass subject to full E_1..E_n == 0 and obj >= theta_7^n
        is_m3_dc = np.array([1.0 if (t == (n, 0, 0, 0) or (t[1] >= 1 and t[2] >= 1 and t[3] >= 1)) else 0.0 for t in types7])
        non_m3 = 1.0 - is_m3_dc
        A_ub_th = np.zeros((1, len(types7)))
        A_ub_th[0, dc7] = -(7.0 ** n)
        res_spill = linprog(
            non_m3,
            A_ub=A_ub_th,
            b_ub=np.array([-(bk.THETA_C7_EXACT ** n)]),
            A_eq=np.vstack([np.ones((1, len(types7))), M7]),
            b_eq=np.array([1.0] + [0.0] * n),
            bounds=(0, None),
            method="highs",
        )
        min_spill = float(res_spill.fun) if res_spill.success else None
        top_spill = [
            (list(types7[i]), round(float(res_spill.x[i]), 5))
            for i in range(len(types7))
            if res_spill.success and res_spill.x[i] > 1e-4
        ]

        # 4. M3 + 2-color (forbidding 1-color S1, S2, S3) with full E_1..E_n == 0
        idx_23 = [i for i, t in enumerate(types7) if t == (n, 0, 0, 0) or ((t[1] > 0) + (t[2] > 0) + (t[3] > 0) >= 2)]
        res_23 = linprog(
            c7[idx_23],
            A_eq=np.vstack([np.ones((1, len(idx_23))), M7[:, idx_23]]),
            b_eq=np.array([1.0] + [0.0] * n),
            bounds=(0, None),
            method="highs",
        )
        v_23 = float(-res_23.fun) if res_23.success else 0.0

        rows.append({
            "n": n,
            "C5_M2_eq": c5_m2_eq,
            "C7_M3_eq_feasible": bool(res7_m3_eq.success),
            "C7_M3_ub_feasible": bool(res7_m3_ub.success),
            "C7_M3_E1_only": v_e1,
            "C7_M3_E1_only_rate": v_e1 ** (1.0 / n) if v_e1 > 0 else 0.0,
            "C7_M3_E1_support": top_e1,
            "min_non_M3_mass_at_theta7n": min_spill,
            "min_non_M3_support": top_spill,
            "C7_M3_plus_2color_eq": v_23,
            "C7_M3_plus_2color_rate": v_23 ** (1.0 / n) if v_23 > 0 else 0.0,
        })
    return rows


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("probe_m3_galois_spectrum.py — M3 / Galois Spectrum & Multilinear LP Probe")
    print("=" * 84)

    c5_spec = classify_c5_spectrum(bk.get_witness("C5_sq"))
    print(f"\n[C5_sq(5)] DC={c5_spec['dc_frac']:.5f}, M2={c5_spec['M2_frac_total']:.5f}, "
          f"S1={c5_spec['S1_frac_total']:.5f}, S2={c5_spec['S2_frac_total']:.5f} | "
          f"Tr(Ysym^2)={c5_spec['Tr_Ysym_sq']:.2f} vs |I|^2={c5_spec['Tr_Y_rank1_sq']:.1f}")

    c7_specs: Dict[str, Any] = {}
    for wname in ("C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        sp = classify_c7_spectrum(bk.get_witness(wname))
        c7_specs[wname] = sp
        print(
            f"[{wname:7s}] n={sp['n']}, N={sp['N']:3d} | "
            f"DC={sp['dc_frac']:.5f}, M3_nonDC={sp['M3']['mass_frac_non_dc']:.5f}, "
            f"2col_nonDC={sp['two_color_all']['mass_frac_non_dc']:.5f}, "
            f"S3_nonDC={sp['S3']['mass_frac_non_dc']:.5f}, "
            f"S12_nonDC={sp['S12_only']['mass_frac_non_dc']:.5f}"
        )
        mr = sp['M3']['max_ratio_nz']
        mr_s = f"{mr:.2f}" if mr is not None else "NA"
        print(
            f"           Tr(Ysym^2)={sp['Tr_Ysym_sq']:.3f} vs Tr(Yopt^2)={sp['Tr_Yopt_sq']:.3f} "
            f"(ratio={sp['Tr_Ysym_over_Tr_Yopt']:.4f}) vs |I|^2={sp['Tr_Y_rank1_sq']:.1f} | "
            f"M3 max_ratio_nz={mr_s}, max_norm={sp['M3']['max_orbit_norm']}"
        )

    # All 1,016 Aut(C7^3) orbits of C7^3(33)
    orbits = bk.load_c7_cube_all_33_orbits()
    m3_ndc: List[float] = []
    s3_ndc: List[float] = []
    twocol_ndc: List[float] = []
    tr_ysym_vals: List[float] = []
    for orb in orbits:
        sp = classify_c7_spectrum(orb)
        m3_ndc.append(sp["M3"]["mass_frac_non_dc"])
        s3_ndc.append(sp["S3"]["mass_frac_non_dc"])
        twocol_ndc.append(sp["two_color_all"]["mass_frac_non_dc"])
        tr_ysym_vals.append(sp["Tr_Ysym_sq"])
    print(
        f"\n[All {len(orbits)} orbits of C7^3(33)] "
        f"M3_nonDC in [{min(m3_ndc):.5f}, {max(m3_ndc):.5f}] | "
        f"2col_nonDC in [{min(twocol_ndc):.5f}, {max(twocol_ndc):.5f}] | "
        f"S3_nonDC in [{min(s3_ndc):.5f}, {max(s3_ndc):.5f}] | "
        f"Tr(Ysym^2) in [{min(tr_ysym_vals):.3f}, {max(tr_ysym_vals):.3f}] (vs Yopt={c7_specs['C7_cube']['Tr_Yopt_sq']:.3f})"
    )

    print("\n--- Part (b): Multilinear Edge-Zero LPs (M3 on C7^n vs M2 on C5^n) ---")
    lp_rows = solve_multilinear_lps([2, 3, 4, 5, 6, 7, 8, 10])
    for row in lp_rows:
        top_s = str(row['C7_M3_E1_support'][0][0]) if row['C7_M3_E1_support'] else "[]"
        spill_s = f"{row['min_non_M3_mass_at_theta7n']:.5f}" if row['min_non_M3_mass_at_theta7n'] is not None else "NA"
        print(
            f"  n={row['n']:2d}: C5_M2_eq={str(round(row['C5_M2_eq'], 4)) if row['C5_M2_eq'] else 'INFEAS':>8s} | "
            f"C7_M3_eq={row['C7_M3_eq_feasible']} | C7_M3_ub={row['C7_M3_ub_feasible']} | "
            f"min_nonM3_spill={spill_s} | "
            f"E1_M3={row['C7_M3_E1_only_rate']:.5f} (top={top_s}) | "
            f"M3+2col={row['C7_M3_plus_2color_rate']:.6f}"
        )

    out_path = C7_NEW_MATH / "cycle5" / "coder" / "probe_m3_galois_spectrum_results.json"
    out_path.write_text(
        json.dumps(
            {
                "c5_sq": c5_spec,
                "c7_cases": c7_specs,
                "c7_cube_1016_orbits": {
                    "count": len(orbits),
                    "m3_non_dc_range": [min(m3_ndc), max(m3_ndc)],
                    "two_color_non_dc_range": [min(twocol_ndc), max(twocol_ndc)],
                    "s3_non_dc_range": [min(s3_ndc), max(s3_ndc)],
                    "tr_ysym_sq_range": [min(tr_ysym_vals), max(tr_ysym_vals)],
                },
                "multilinear_lps": lp_rows,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
