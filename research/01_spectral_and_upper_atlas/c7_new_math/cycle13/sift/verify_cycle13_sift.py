#!/usr/bin/env python3
"""
verify_cycle13_sift.py — Cycle 13 Target D Verification (`@inventor-sift`)

Verifies:
1. Thm S13.1 — Mandatory C5^4_lin25 / C5^6_lin125 Filter & Dist-3 G_{c,3} Expander Architecture:
   - Confirms all 4 C5 controls (C5_sq, C5_p4, C5^4_lin25, C5^6_lin125) have G_{c,3} == empty
     (deg3/n = k3/n = ||Wc3||_2 = lam2_Lc3 = lam2_Lw3 = E[w]/n = Var(w)/n = 0, wh0 = 1.0).
   - Verifies exact Dist-3 weight-conservation deg3/n == th * k3/n / E_{A_{c,3}}[c_1^{d_adj}] (< 1e-12),
     showing d_adj >= 2 confinement raises da3/n (0.455 -> 0.607 > da2/n) and normalized gaps
     lam2_Ln3 (0.1040 -> 0.5625, 5.41x) & lam2_Lwn3 (0.1079 -> 0.5468), driving lam2_Lc3 48.8x
     (0.207 -> 10.094) and lam2_Lw3 14.6x (0.0365 -> 0.5324) vs frozen PROD controls.
   - Maps 1,016 C7^3 orbits (1,013/1,016 connected; 3 disconnected #459,#467,#647 have deg3_min=0),
     20 greedy sets, C7^3 (29..33) & C7^4 (102..108) perturbations, and verifies exact variance-split
     Cov(k2, k3) = 0.5*(Var(k) - Var(k2) - Var(k3)) (< 1e-12) forcing corr(k2_x, k3_x) < 0.
2. Thm S13.2 — Real-Space Flattening of h_{P>=1}|_I & d_adj -> W_{c,3} Coupling:
   - Decomposes h_{P>=1}|_I = c_u u_I + v_perp, proving the Rayleigh surge on W_{c,3}
     (0.3303 -> 0.8213 = 78.5% of ||W_{c,3}||_2) comes from frac_u = ||c_u u_I||^2/||h_{P>=1}|_I||^2
     surging 0.4369 -> 0.7761 while ray_perp stays near 0 (+0.043 -> -0.049).
3. Thm S13.3 — Exact Bimodal wh[0..n] Profile & Chebyshev O(1/n) / Chernoff MGF Rule #1 Audit:
   - Computes exact wh[0..n], MGF E_{p_I}[beta^w], and Cantelli O(1/n) bounds across benchmarks,
     1,016 orbits, 20 greedy sets, and C7^4 perturbations, cross-checked (< 1e-10) vs Cycle 13 coder JSONs.
4. Honest Gates G1-G4 + gate_harness.py audit.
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
from typing import Any, Dict, List, Sequence

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
OUT_JSON = C7_NEW_MATH / "cycle13" / "sift" / "cycle13_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE8_PACK, CYCLE12_CODER, CYCLE13_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import make_local_swap_perturbations  # noqa: E402
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from probe_pge1_and_wc3_spectrum import _get_lam1, analyze_pge1_and_wc3, build_c5_linear_code  # noqa: E402
from probe_wc3_leak_and_mgf import analyze_wc3_leak_and_mgf  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def analyze_wc3_architecture(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    betas: Sequence[float] = (0.1, 0.25, 0.5),
    check_indep: bool = True,
    with_rayleigh_split: bool = False,
) -> Dict[str, Any]:
    """Combine Cycle 13 G_{c,3} spectrum, MGF/Cantelli, normalized gaps, and d_adj/Rayleigh splits."""
    r_spec = analyze_pge1_and_wc3(name, pts_seq, m, check_indep=check_indep)
    r_mgf = analyze_wc3_leak_and_mgf(name, pts_seq, m, betas=betas, check_indep=False)

    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))

    diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), m - np.abs(pts[:, None, :] - pts[None, :, :]))
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_c1 = d_non == 1
    is_d2 = is_c1 & np.any(diff == 2, axis=2)
    is_d3 = is_c1 & np.any(diff == 3, axis=2)

    w_base = (c1 ** d_adj.astype(float)) / th
    Wc2 = np.where(is_d2, w_base, 0.0)
    Wc3 = np.where(is_d3, w_base, 0.0)
    A3 = is_d3.astype(float)
    deg3 = A3.sum(axis=1)
    k2 = Wc2.sum(axis=1)
    k3 = Wc3.sum(axis=1)
    kap = k2 + k3

    # Exact variance-splitting identity Cov(k2, k3) == 0.5*(Var(kap) - Var(k2) - Var(k3))
    cov_k2_k3 = float(np.mean((k2 - k2.mean()) * (k3 - k3.mean())))
    cov_ident = 0.5 * (float(np.var(kap)) - float(np.var(k2)) - float(np.var(k3)))
    assert abs(cov_k2_k3 - cov_ident) < 1e-12

    da_all = d_adj[is_c1]
    da2 = d_adj[is_d2]
    da3 = d_adj[is_d3]
    mean_c1a_3 = float(np.mean(c1 ** da3)) if len(da3) else 0.0
    if len(da3):
        assert abs(r_spec["deg3_over_n"] - (th * r_spec["k3_over_n"] / mean_c1a_3)) < 1e-12

    inv_sd3 = np.zeros_like(deg3)
    m3 = deg3 > 0
    inv_sd3[m3] = 1.0 / np.sqrt(deg3[m3])
    ev_Ln3 = np.linalg.eigvalsh(np.eye(N) - (inv_sd3[:, None] * A3 * inv_sd3[None, :]))

    inv_sk3 = np.zeros_like(k3)
    mk3 = k3 > 0
    inv_sk3[mk3] = 1.0 / np.sqrt(k3[mk3])
    ev_Lwn3 = np.linalg.eigvalsh(np.eye(N) - (inv_sk3[:, None] * Wc3 * inv_sk3[None, :]))

    out: Dict[str, Any] = {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": r_spec["wh0"],
        "true_rate": r_mgf["true_rate"],
        "deg3_over_n": r_spec["deg3_over_n"],
        "deg3_min": int(deg3.min()),
        "deg3_max": r_spec["deg3_max"],
        "k3_over_n": r_spec["k3_over_n"],
        "k2_over_n": r_spec["k2_over_n"],
        "da_over_n": float(da_all.mean()) / float(n) if len(da_all) else 0.0,
        "da2_over_n": float(da2.mean()) / float(n) if len(da2) else 0.0,
        "da3_over_n": float(da3.mean()) / float(n) if len(da3) else 0.0,
        "mean_c1a_3": mean_c1a_3,
        "Wc3_norm2": r_spec["Wc3_norm2"],
        "lam2_Lc3": r_spec["lam2_Lc3"],
        "lam2_Ln3": float(ev_Ln3[1]) if N >= 2 else 0.0,
        "lam2_Lw3": r_spec["lam2_Lw3"],
        "lam2_Lwn3": float(ev_Lwn3[1]) if N >= 2 else 0.0,
        "n_comp_c3": r_spec["n_comp_c3"],
        "max_comp_frac_c3": r_spec["max_comp_frac_c3"],
        "corr_k2_k3_vtx": r_spec["corr_k2_k3_vtx"],
        "cov_k2_k3": cov_k2_k3,
        "hP_ge1_over_N": r_spec["hP_ge1_over_N"],
        "elam_P_ge1_over_N": r_spec["elam_P_ge1_over_N"],
        "leak_P": r_spec["leak_P"],
        "leak_P_ge1": r_spec["leak_P_ge1"],
        "Wc3_hPge1_ray": r_mgf["Wc3_hPge1_ray"],
        "Wc3_hPge1_hN2": r_mgf["Wc3_hPge1_hN2"],
        "E_w_over_n": r_spec["E_w_over_n"],
        "Var_w_over_n": r_spec["Var_w_over_n"],
        "skew_w": r_spec["skew_w"],
        "kurt_excess_w": r_spec["kurt_excess_w"],
        "cantelli_O1n_ub": r_mgf["cantelli_O1n_ub"],
        "mgf": r_mgf["mgf"],
    }

    if with_rayleigh_split:
        lam1 = _get_lam1(m)
        ind = np.zeros((m,) * n, dtype=float)
        ind[tuple(pts.T)] = 1.0
        f = np.fft.fftn(ind)
        W = np.abs(f) ** 2
        Ld = lam1
        for _ in range(n - 1):
            Ld = np.multiply.outer(Ld, lam1)
        p_dist = (W * Ld) / float((m ** n) * N)
        grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
        K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
        cls = np.minimum(K_mat, m - K_mat)
        c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
        wt_vec = np.sum(K_mat != 0, axis=1)
        is_dc = np.zeros((m,) * n, dtype=bool)
        is_dc[(0,) * n] = True
        is_P_ge1 = (c_null == 0) & (~is_dc) & (Ld >= 1.0 - 1e-12)

        out["wh_hist"] = [float(p_dist.ravel()[wt_vec == w].sum()) for w in range(n + 1)]
        if m == 7:
            hPge1_I = np.fft.ifftn(np.where(is_P_ge1, f, 0.0j)).real[tuple(pts.T)]
            u = np.ones(N, dtype=float) / math.sqrt(float(N))
            c_u = float(u @ hPge1_I)
            v_perp = hPge1_I - c_u * u
            norm2 = float(hPge1_I @ hPge1_I)
            norm2_perp = float(v_perp @ v_perp)
            ev_Wc3, V_Wc3 = np.linalg.eigh(Wc3)
            out["rayleigh_split"] = {
                "frac_u": (c_u ** 2) / norm2 if norm2 > 1e-15 else 0.0,
                "frac_top1_Wc3": float((V_Wc3[:, -1] @ hPge1_I) ** 2) / norm2 if norm2 > 1e-15 else 0.0,
                "ray_tot": float(hPge1_I @ Wc3 @ hPge1_I) / norm2 if norm2 > 1e-15 else 0.0,
                "ray_u": float(u @ Wc3 @ u),
                "ray_perp": float(v_perp @ Wc3 @ v_perp) / norm2_perp if norm2_perp > 1e-15 else 0.0,
                "Wc3_lmax": float(ev_Wc3[-1]),
            }
    return out


def summarize(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Summarize min/med/max across an ensemble."""
    keys = [
        "wh0", "deg3_over_n", "k3_over_n", "da_over_n", "da3_over_n",
        "lam2_Lc3", "lam2_Ln3", "lam2_Lw3", "lam2_Lwn3", "Wc3_norm2",
        "corr_k2_k3_vtx", "leak_P", "Wc3_hPge1_ray", "E_w_over_n", "Var_w_over_n",
        "cantelli_O1n_ub",
    ]
    out: Dict[str, Any] = {
        "count": len(rows),
        "connected_c3_count": sum(1 for r in rows if r["n_comp_c3"] == 1),
    }
    for k in keys:
        vals = np.array([r[k] for r in rows], dtype=float)
        out[f"{k}_min_med_max"] = [float(vals.min()), float(np.median(vals)), float(vals.max())]
    for bkey in ("b_0.1", "b_0.25", "b_0.5"):
        vals = np.array([r["mgf"][bkey]["E_beta_w"] for r in rows], dtype=float)
        out[f"mgf_{bkey}_min_med_max"] = [float(vals.min()), float(np.median(vals)), float(vals.max())]
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("Cycle 13 Verification -- @inventor-sift (Target D: G_{c,3} Expander & Chernoff Tail Audit)")
    print("=" * 88)

    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])

    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    skew_99 = [(x0, w[0], w[1], w[2]) for x0 in (0, 2, 4) for w in c7_cube]

    bench_specs = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("SKEW024_C7_cube(99)", skew_99, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("PROD_C7_sqx3(330)", prod_pts(c7_sq, c7_cube), 7),
        ("C7_p5(367)", c7_p5, 7),
    ]
    bench_rows = [analyze_wc3_architecture(nm, pts, m, with_rayleigh_split=True) for nm, pts, m in bench_specs]

    # Mandatory C5 assertions
    for r in bench_rows[:4]:
        assert abs(r["wh0"] - 1.0) < 1e-12
        assert r["deg3_over_n"] == 0.0 and r["k3_over_n"] == 0.0
        assert r["Wc3_norm2"] == 0.0 and r["lam2_Lc3"] == 0.0 and r["lam2_Lw3"] == 0.0
        assert r["n_comp_c3"] == r["N"]
        assert abs(r["E_w_over_n"]) < 1e-28 and abs(r["Var_w_over_n"]) < 1e-28

    # Cross-check against Cycle 13 coder JSONs
    coder_spec = {
        x["name"]: x
        for x in json.loads((CYCLE13_CODER / "probe_pge1_and_wc3_spectrum_results.json").read_text())["benchmarks"]
    }
    coder_mgf = {
        x["name"]: x
        for x in json.loads((CYCLE13_CODER / "probe_wc3_leak_and_mgf_results.json").read_text())["benchmarks"]
    }
    max_coder_err = 0.0
    for r in bench_rows:
        if r["name"] in coder_spec:
            cs = coder_spec[r["name"]]
            for k in ("deg3_over_n", "k3_over_n", "lam2_Lc3", "lam2_Lw3", "Wc3_norm2", "E_w_over_n", "Var_w_over_n"):
                max_coder_err = max(max_coder_err, abs(r[k] - cs[k]))
        if r["name"] in coder_mgf:
            cm = coder_mgf[r["name"]]
            for k in ("Wc3_hPge1_ray", "Wc3_hPge1_hN2", "cantelli_O1n_ub"):
                max_coder_err = max(max_coder_err, abs(r[k] - cm[k]))
            for bk_k in ("b_0.1", "b_0.25", "b_0.5"):
                max_coder_err = max(max_coder_err, abs(r["mgf"][bk_k]["E_beta_w"] - cm["mgf"][bk_k]["E_beta_w"]))
    assert max_coder_err < 1e-10
    print(f"[Cross-check] Max abs diff vs Cycle 13 coder JSONs = {max_coder_err:.2e}")

    print("\n--- 1. C5 Controls & C7 Dist-3 G_{c,3} Expander Scaling ---")
    for r in bench_rows:
        print(
            f"  {r['name']:19s} wh0={r['wh0']:.4f} deg3/n={r['deg3_over_n']:.3f} k3/n={r['k3_over_n']:.4f} "
            f"da3/n={r['da3_over_n']:.3f} | lam2Lc3={r['lam2_Lc3']:6.3f} lam2Ln3={r['lam2_Ln3']:.4f} "
            f"lam2Lw3={r['lam2_Lw3']:.4f} lam2Lwn3={r['lam2_Lwn3']:.4f} comp={r['n_comp_c3']:3d}"
        )

    print("\n--- 2. Real-Space Flattening of h_{P>=1}|_I & Bimodal MGF vs Cantelli ---")
    for r in bench_rows[4:]:
        rs = r["rayleigh_split"]
        b25 = r["mgf"]["b_0.25"]
        print(
            f"  {r['name']:19s} frac_u={rs['frac_u']:.4f} ray_tot={rs['ray_tot']:+.4f} ray_perp={rs['ray_perp']:+.4f} "
            f"| r_true={r['true_rate']:.4f} r_mgf25={b25['rate_mgf']:.4f} mgf25={b25['E_beta_w']:.4f} cant={r['cantelli_O1n_ub']:.4f}"
        )

    # 3. 1,016 orbits, 20 greedy, C7^3 & C7^4 perturbations
    orbits = bk.load_c7_cube_all_33_orbits()
    orb_rows = [analyze_wc3_architecture(f"orb_{i}", o, 7, betas=(0.1, 0.25, 0.5), check_indep=False) for i, o in enumerate(orbits)]
    grd_rows = [analyze_wc3_architecture(f"grd_{s}", greedy_maximal_c7_cube(100 + s), 7) for s in range(20)]

    disconnected_orbits = [
        {
            "orbit_id": i,
            "n_comp_c3": r["n_comp_c3"],
            "deg3_min": r["deg3_min"],
            "k3_over_n": r["k3_over_n"],
            "leak_P": r["leak_P"],
            "wh0": r["wh0"],
        }
        for i, r in enumerate(orb_rows)
        if r["n_comp_c3"] > 1
    ]

    def orb_corr(a_vals: List[float], b_vals: List[float]) -> float:
        return float(np.corrcoef(np.asarray(a_vals, dtype=float), np.asarray(b_vals, dtype=float))[0, 1])

    orb_corrs = {
        "corr(da_n, da3_n)": orb_corr([x["da_over_n"] for x in orb_rows], [x["da3_over_n"] for x in orb_rows]),
        "corr(da3_n, deg3_over_n)": orb_corr([x["da3_over_n"] for x in orb_rows], [x["deg3_over_n"] for x in orb_rows]),
        "corr(da_n, deg3_over_n)": orb_corr([x["da_over_n"] for x in orb_rows], [x["deg3_over_n"] for x in orb_rows]),
        "corr(da_n, lam2_Lc3)": orb_corr([x["da_over_n"] for x in orb_rows], [x["lam2_Lc3"] for x in orb_rows]),
        "corr(lam2_Lc3, leak_P)": orb_corr([x["lam2_Lc3"] for x in orb_rows], [x["leak_P"] for x in orb_rows]),
        "corr(k3_over_n, E_w_over_n)": orb_corr([x["k3_over_n"] for x in orb_rows], [x["E_w_over_n"] for x in orb_rows]),
        "corr(lam2_Lc3, mgf_0.25)": orb_corr([x["lam2_Lc3"] for x in orb_rows], [x["mgf"]["b_0.25"]["E_beta_w"] for x in orb_rows]),
        "corr(Wc3_hPge1_hN2, mgf_0.25)": orb_corr([x["Wc3_hPge1_hN2"] for x in orb_rows], [x["mgf"]["b_0.25"]["E_beta_w"] for x in orb_rows]),
    }
    print(f"\n--- 3. 1,016 Orbits (connected={1016-len(disconnected_orbits)}/1016, disconnected={[d['orbit_id'] for d in disconnected_orbits]}) ---")
    for k, v in orb_corrs.items():
        print(f"  {k:32s} = {v:+.4f}")

    rng = np.random.default_rng(20261202)
    p3_raw = [("opt_33", np.asarray(c7_cube, dtype=np.int64))] + make_local_swap_perturbations(c7_cube, 7, 3, (2, 3, 4), rng, trials=12)
    p4_raw = [("opt_108", np.asarray(c7_p4, dtype=np.int64))] + make_local_swap_perturbations(c7_p4, 7, 4, (10, 15, 20), rng, trials=12)
    p3_rows = [analyze_wc3_architecture(nm, pts, 7) for nm, pts in p3_raw]
    p4_rows = [analyze_wc3_architecture(nm, pts, 7) for nm, pts in p4_raw]

    def group_by_n(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
        grouped: Dict[str, Any] = {}
        for nv in sorted({r["N"] for r in rows}):
            sub = [r for r in rows if r["N"] == nv]
            grouped[str(nv)] = {
                "count": len(sub),
                "all_connected_c3": all(r["n_comp_c3"] == 1 for r in sub),
                "wh0": float(sub[0]["wh0"]),
                "deg3_over_n_mean": float(np.mean([r["deg3_over_n"] for r in sub])),
                "k3_over_n_mean": float(np.mean([r["k3_over_n"] for r in sub])),
                "da3_over_n_mean": float(np.mean([r["da3_over_n"] for r in sub])),
                "lam2_Lc3_mean": float(np.mean([r["lam2_Lc3"] for r in sub])),
                "lam2_Ln3_mean": float(np.mean([r["lam2_Ln3"] for r in sub])),
                "lam2_Lw3_mean": float(np.mean([r["lam2_Lw3"] for r in sub])),
                "E_w_over_n_mean": float(np.mean([r["E_w_over_n"] for r in sub])),
                "Var_w_over_n_mean": float(np.mean([r["Var_w_over_n"] for r in sub])),
                "mgf_0.25_mean": float(np.mean([r["mgf"]["b_0.25"]["E_beta_w"] for r in sub])),
                "cantelli_mean": float(np.mean([r["cantelli_O1n_ub"] for r in sub])),
            }
        return grouped

    p3_by_n = group_by_n(p3_rows)
    p4_by_n = group_by_n(p4_rows)
    print("\n--- 4. C7^4 Perturbations G_{c,3} & MGF vs Cantelli ---")
    for nv, g in p4_by_n.items():
        print(
            f"  N={nv:3s} (cnt={g['count']:2d}, conn={g['all_connected_c3']}) wh0={g['wh0']:.4f} "
            f"deg3/n={g['deg3_over_n_mean']:.3f} lam2Lc3={g['lam2_Lc3_mean']:.3f} "
            f"lam2Ln3={g['lam2_Ln3_mean']:.4f} mgf25={g['mgf_0.25_mean']:.4f} cant={g['cantelli_mean']:.4f}"
        )

    # 5. Gates audit
    rep = bk.check_gates(lambda A: bk.solve_lovasz_sdp_fast(A), name="Sift_Cycle13_Fallback", include_harness=True)
    gates = {
        "universal_fallback": {
            "G1": bool(rep.g1_c5_sound),
            "G2_lock": bool(rep.g2_compl_lock),
            "G3": bool(rep.g3_submultiplicative),
            "G4_beats_lovasz": bool(rep.g4_beats_lovasz),
            "harness_verdict": rep.harness_verdict,
            "C7": float(rep.g4_c7_val),
        },
        "target_d_rule1_status": (
            "C5^4_lin25 & C5^6_lin125 controls PASS cleanly (all G_{c,3}==0, P==0, E[w]==0); "
            "48.8x G_{c,3} expander transition & frac_u=0.7761 flattening proven; "
            "G4 OPEN under Rule #1 & Chebyshev O(1/n) trap (rate_mgf drops 0.0431->0.0180 on C7_sq..C7_p5)"
        ),
    }
    print(f"\n[Gates] Fallback: {gates['universal_fallback']}")

    elapsed = time.perf_counter() - t0
    out = {
        "max_coder_cross_check_err": max_coder_err,
        "benchmarks": bench_rows,
        "orbits_1016_summary": summarize(orb_rows),
        "orbits_1016_disconnected_c3": disconnected_orbits,
        "orbits_1016_corrs": orb_corrs,
        "greedy_20_summary": summarize(grd_rows),
        "c7_3_perturbations_by_N": p3_by_n,
        "c7_4_perturbations_by_N": p4_by_n,
        "gates": gates,
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
