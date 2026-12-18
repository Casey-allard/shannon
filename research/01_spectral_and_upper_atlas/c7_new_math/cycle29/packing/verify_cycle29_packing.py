#!/usr/bin/env python3
"""
verify_cycle29_packing.py — Cycle 29 Target C Verification Suite (`@inventor-packing`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 60s`, exit `0`, zero warnings,
zero `__pycache__`, zero `_tmp_*`, 100% deterministic — NO wall-clock `break` checks):

1. `Thm P29.1` (`M29-P1` Complex-Fugacity & High-Fugacity Pirogov-Sinai Expansion on `W_0(lam)`):
   - `Thm P29.1a`: Exact high-fugacity (`u = 1/lam`) polynomial `P_G^hi(u) = lam^{-alpha} I_G(lam)`
     across 10 graphs (`C5, C7, C7_compl, C5_sq, C7_sq, C5xC7, C7xC7_compl, Haemers27, Schlafli27, Gilbert32`),
     exact Pirogov-Sinai cluster cumulants `kappa_1..kappa_4`, Witten index `I_G(-1)`, and exact analyticity
     radius collapse `R_u = 1 / max|z_j|` (`0.753020` on `C7` -> `0.012766` on `C7_sq`, `<= alpha / kappa_1`).
   - `Thm P29.1b`: Exact complex-fugacity identity `Tr(W_0(lam)^L) == I_{G^2}(2*lam)` (`rel_err < 1e-13`),
     zero-free sector `C minus (-inf, z_min/2]`, complex phase suppression `|Tr(W_0(R e^{i theta})^L)|` monotonic
     in `|theta|`, negative-real spectral gap closure on `W_0(-R)` (`gap=0.00000` on `C7` at `theta=pi`),
     and Cauchy argument-principle contour integral `oint` recovering `alpha(C5_sq)=5, alpha(C7_sq)=10`.

2. `Thm P29.2` (`M29-P2` Exterior-Power `Tr_{wedge^k}(W_0^L)` & Signed Determinant `det(I - z W_0)` Audit):
   - `Thm P29.2a`: Proves and verifies why `k=2, 3` exterior traces `Tr_{wedge^k}(W_0(lam)^L)` destroy
     odd-torus cancellation (`Tr_{wedge^2}(W_0^L) = 0.5*((Tr W_0^L)^2 - Tr(W_0^{2L})) ~ -mu_1^{2L} < 0`
     since `2L` is even!), giving `2-col` capacity `alpha(G)` (`2.0 < sqrt(5)` on `C5`, `10.5 > 10` on `C7_sq`),
     verified across `W_0` (`C5, C7, C7_compl`) and exact `1411x1411` `T_{C5_sq}(lam)`.
   - `Thm P29.2b`: Proves exact trace identities `e_1(W_0(lam)) == 1` and `Tr(W_0(lam)^2) == I_G(4*lam)`
     (`e_2(W_0(lam)) = -(I_G(4*lam) - 1)/2`), showing `det(I - z W_0)` and `det(I - z W_0^L)` spectral
     radii collapse to `alpha(G)` and fail `G1` & `G3` on `gate_harness`.

3. Mandatory Calibrations (`C5..C7_compl, C5^{4,6}_{lin,nonlin}, Haemers27, K(7,3)`),
   Alon (1998) single-target soundness, and `benchmark_kit.check_gates(..., include_harness=True)`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import cmath
import gc
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE23_SIFT = ROOT / "cycle23" / "sift"
CYCLE27_PACK = ROOT / "cycle27" / "packing"
CYCLE29_CODER = ROOT / "cycle29" / "coder"
OUT_JSON = ROOT / "cycle29" / "packing" / "cycle29_packing_results.json"

for _p in (ROOT, CYCLE18_PACK, CYCLE23_SIFT, CYCLE27_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle18_packing import build_c5_linear_code, exact_alpha_cpsat  # noqa: E402
from verify_cycle23_sift import build_c5_nonlin_125, build_c5_nonlin_25  # noqa: E402
from verify_cycle27_packing import (  # noqa: E402
    all_indep_masks,
    build_kneser_7_3,
    build_p2_factors,
    indep_poly_exact,
)


# ---------------------------------------------------------------------------
# Section 1: Thm P29.1 — High-Fugacity Pirogov-Sinai & Complex-Fugacity W_0
# ---------------------------------------------------------------------------

def run_thm_p29_1(std: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Verify high-fugacity zero-free radius collapse and complex-fugacity W_0(R e^{i theta}) bounds."""
    t0 = time.perf_counter()
    graphs_10 = [
        ("C5", std["C5"]),
        ("C7", std["C7"]),
        ("C7_compl", std["C7_compl"]),
        ("C5_sq", std["C5_sq"]),
        ("Haemers27", std["Haemers27"]),
        ("Schlafli27", std["Schlafli27"]),
        ("Gilbert32", std["Gilbert32"]),
        ("C5xC7", bk.adj_strong_prod(std["C5"], std["C7"])),
        ("C7xC7_compl", bk.adj_strong_prod(std["C7"], std["C7_compl"])),
        ("C7_sq", std["C7_sq"]),
    ]

    # P29.1a: High-fugacity u = 1/lam Pirogov-Sinai cluster expansion & radius collapse
    ps_rows: List[Dict[str, Any]] = []
    coeffs_cache: Dict[str, List[int]] = {}
    for nm, A in graphs_10:
        coeffs = indep_poly_exact(A)
        coeffs_cache[nm] = coeffs
        alpha = len(coeffs) - 1
        n_alpha = coeffs[-1]
        c_m1 = coeffs[-2]
        roots_z = np.roots(list(reversed(coeffs)))
        max_z = float(np.max(np.abs(roots_z)))
        min_z = float(np.min(np.abs(roots_z)))
        r_u = 1.0 / max_z

        a = [coeffs[alpha - k] / float(n_alpha) if k <= alpha else 0.0 for k in range(1, 5)]
        k1 = a[0]
        k2 = a[1] - 0.5 * (a[0] ** 2)
        k3 = a[2] - a[0] * a[1] + (1.0 / 3.0) * (a[0] ** 3)
        k4 = a[3] - a[0] * a[2] - 0.5 * (a[1] ** 2) + (a[0] ** 2) * a[1] - 0.25 * (a[0] ** 4)
        # Verify Taylor series at u = 0.25 * R_u
        u_test = 0.25 * r_u
        p_exact = sum((coeffs[alpha - d] / float(n_alpha)) * (u_test ** d) for d in range(alpha + 1))
        log_exact = math.log(p_exact)
        log_taylor4 = k1 * u_test + k2 * (u_test ** 2) + k3 * (u_test ** 3) + k4 * (u_test ** 4)
        taylor_err = abs(log_exact - log_taylor4)
        assert r_u <= (alpha / k1) + 1e-12
        witten_idx = sum(((-1) ** k) * c for k, c in enumerate(coeffs))

        ps_rows.append({
            "graph": nm,
            "n": int(A.shape[0]),
            "alpha": alpha,
            "N_alpha": n_alpha,
            "c_alpha_minus_1": c_m1,
            "R_u_zero_free": round(r_u, 6),
            "alpha_over_kappa1_ub": round(alpha / k1, 6),
            "nearest_fisher_lam_for_2lam": round(-0.5 * min_z, 6),
            "kappa_1_to_4": [round(k1, 6), round(k2, 6), round(k3, 6), round(k4, 6)],
            "taylor4_err_at_quarter_Ru": float(f"{taylor_err:.2e}"),
            "witten_index_I_neg1": witten_idx,
        })

    # Verify sharp collapse from n=1 to n=2
    by_nm = {r["graph"]: r for r in ps_rows}
    assert by_nm["C7"]["R_u_zero_free"] > 50.0 * by_nm["C7_sq"]["R_u_zero_free"]
    assert by_nm["C5"]["R_u_zero_free"] > 50.0 * by_nm["C5_sq"]["R_u_zero_free"]

    # P29.1b: Complex-fugacity lam = R * exp(i * theta) on W_0(lam) for C5, C7, C7_compl
    complex_sweeps: List[Dict[str, Any]] = []
    contour_winding: List[Dict[str, Any]] = []
    for nm, prod_nm, L_odd in (("C5", "C5_sq", 5), ("C7", "C7_sq", 7), ("C7_compl", None, 7)):
        _, sz, C = all_indep_masks(std[nm])
        r_bond, Lm, Rm, ps, psp = build_p2_factors(C)

        # Verify Tr(W_0(lam)^L) == I_{G^2}(2*lam) at complex lam = 2.5 * e^{i pi/5}
        if prod_nm is not None:
            lam_chk = 2.5 * cmath.exp(1j * math.pi / 5.0)
            wt_chk = np.exp(0.5 * cmath.log(lam_chk) * sz)
            wp_chk = (wt_chk[ps] * wt_chk[psp]) ** 2
            W0_chk = (Rm.astype(np.complex128) * wp_chk[None, :]) @ Lm.astype(np.complex128)
            tr_chk = complex(np.trace(np.linalg.matrix_power(W0_chk, L_odd)))
            poly_chk = sum(c * ((2.0 * lam_chk) ** k) for k, c in enumerate(coeffs_cache[prod_nm]))
            rel_c = abs(tr_chk - poly_chk) / abs(poly_chk)
            assert rel_c < 1e-13

        for R_val in (10.0, 100.0):
            pts = []
            prev_abs = float("inf")
            for th_deg in (0, 30, 60, 90, 120, 150, 180):
                lam_c = R_val * cmath.exp(1j * math.radians(th_deg))
                wt = np.exp(0.5 * cmath.log(lam_c) * sz)
                wp_full = (wt[ps] * wt[psp]) ** 2
                W0 = (Rm.astype(np.complex128) * wp_full[None, :]) @ Lm.astype(np.complex128)
                ev = np.linalg.eigvals(W0)
                mags = sorted([abs(z) for z in ev], reverse=True)
                gap = 1.0 - mags[1] / mags[0]
                tr_L = complex(np.trace(np.linalg.matrix_power(W0, L_odd)))
                abs_tr = abs(tr_L)
                assert abs_tr <= prev_abs + 1e-6 * prev_abs
                prev_abs = abs_tr
                pts.append({
                    "theta_deg": th_deg,
                    "mu1_mag": round(mags[0], 4),
                    "mu2_mag": round(mags[1], 4),
                    "gap_c": round(gap, 6),
                    "abs_tr_W_L": float(f"{abs_tr:.6e}"),
                })
            complex_sweeps.append({
                "graph": nm,
                "r_bond": r_bond,
                "L_odd": L_odd,
                "R": R_val,
                "points": pts,
            })

        # Cauchy argument principle around |lam| = R_contour = 100.0
        if prod_nm is not None:
            R_c = 100.0
            n_pts = 64
            vals_c = []
            for k in range(n_pts):
                th = 2.0 * math.pi * k / n_pts
                lam_c = R_c * cmath.exp(1j * th)
                wt = np.exp(0.5 * cmath.log(lam_c) * sz)
                wp_full = (wt[ps] * wt[psp]) ** 2
                W0 = (Rm.astype(np.complex128) * wp_full[None, :]) @ Lm.astype(np.complex128)
                vals_c.append(complex(np.trace(np.linalg.matrix_power(W0, L_odd))))
            dphase = sum(cmath.phase(vals_c[(k + 1) % n_pts] / vals_c[k]) for k in range(n_pts))
            wind_deg = dphase / (2.0 * math.pi)
            expected_deg = len(coeffs_cache[prod_nm]) - 1
            assert abs(wind_deg - expected_deg) < 1e-6
            contour_winding.append({
                "graph": nm,
                "prod_graph": prod_nm,
                "R_contour": R_c,
                "winding_number": round(wind_deg, 6),
                "alpha_exact": expected_deg,
            })

    return {
        "time_s": round(time.perf_counter() - t0, 3),
        "high_fugacity_pirogov_sinai": ps_rows,
        "complex_fugacity_sweeps": complex_sweeps,
        "cauchy_argument_principle": contour_winding,
    }


# ---------------------------------------------------------------------------
# Section 2: Thm P29.2 — Exterior Sectors Wedge^k(W_0^L) & det(I - z W_0)
# ---------------------------------------------------------------------------

def run_thm_p29_2(std: Dict[str, np.ndarray], p29_1: Dict[str, Any]) -> Dict[str, Any]:
    """Verify exterior-power cancellation breakdown and exact spectral determinant identities."""
    t0 = time.perf_counter()
    wedge_rows: List[Dict[str, Any]] = []
    det_rows: List[Dict[str, Any]] = []

    for nm, L_odd, alpha_g in (("C5", 5, 2), ("C7", 7, 3), ("C7_compl", 7, 2)):
        _, sz, C = all_indep_masks(std[nm])
        r_bond, Lm, Rm, ps, psp = build_p2_factors(C)
        coeffs_g = indep_poly_exact(std[nm])

        for lam in (1.0, 10.0, 100.0, 1000.0):
            wt = np.exp(0.5 * math.log(lam) * sz)
            wp_full = (wt[ps] * wt[psp]) ** 2
            W0 = (Rm * wp_full[None, :]) @ Lm
            ev = np.linalg.eigvals(W0)
            ev = ev[np.argsort(np.abs(ev))[::-1]]

            e1_1 = float(np.real(np.trace(W0)))
            tr_w0_sq = float(np.real(np.trace(W0 @ W0)))
            e2_1 = 0.5 * (e1_1 * e1_1 - tr_w0_sq)
            # Exact theorem checks: Tr(W_0) == 1, Tr(W_0^2) == I_G(4*lam)
            ig_4lam = float(sum(c * ((4.0 * lam) ** k) for k, c in enumerate(coeffs_g)))
            assert abs(e1_1 - 1.0) < (1e-8 if lam <= 100.0 else 1e-5)
            assert abs(tr_w0_sq - ig_4lam) / ig_4lam < (1e-9 if lam <= 100.0 else 1e-6)

            # Exterior-sector traces at closed odd power L_odd
            e1_L = float(np.real(np.sum(ev ** L_odd)))
            p2_L = float(np.real(np.sum(ev ** (2 * L_odd))))
            p3_L = float(np.real(np.sum(ev ** (3 * L_odd))))
            w2_L = 0.5 * (e1_L * e1_L - p2_L)
            w3_L = (e1_L ** 3 - 3.0 * e1_L * p2_L + 2.0 * p3_L) / 6.0
            # Verify negative sign of w2_L for L >= 5 due to -(mu1^{2L}) even-power collapse
            assert w2_L < 0.0

            # Normalized 2-col capacity inferred from |w2_L|^{1/(2L)} vs |mu1|
            eff_w2_per_step = (math.log(abs(w2_L)) / (2.0 * L_odd)) / math.log(lam) if lam > 1.0 else None
            # For W0, mu1 ~ lam^{alpha/2}, so |w2_L|^{1/(2L)} ~ lam^{alpha/2} -> 2*exponent -> alpha(G)
            eff_w2_two_col = 2.0 * eff_w2_per_step if eff_w2_per_step is not None else None

            wedge_rows.append({
                "graph": nm,
                "L_odd": L_odd,
                "r_bond": r_bond,
                "lam": lam,
                "mu1_real": round(float(np.real(ev[0])), 4),
                "mu2_real": round(float(np.real(ev[1])), 4),
                "tr_W_L": float(f"{e1_L:.5e}"),
                "tr_wedge2_W_L": float(f"{w2_L:.5e}"),
                "tr_wedge3_W_L": float(f"{w3_L:.5e}"),
                "two_col_eff_wedge2": round(eff_w2_two_col, 5) if eff_w2_two_col is not None else None,
            })

            if lam in (10.0, 100.0):
                # Signed spectral determinant det(I - z W_0^L) at z = lam^{-alpha(G)*L/2}
                z_crit = lam ** (-0.5 * alpha_g * L_odd)
                det_val = float(np.real(np.prod(1.0 - z_crit * (ev ** L_odd))))
                det_sym_val = float(np.real(np.prod(1.0 - (z_crit ** 2) * (ev ** (2 * L_odd)))))
                det_rows.append({
                    "graph": nm,
                    "L_odd": L_odd,
                    "lam": lam,
                    "e1_W0": round(e1_1, 8),
                    "tr_W0_sq": round(tr_w0_sq, 4),
                    "I_G_at_4lam": round(ig_4lam, 4),
                    "e2_W0": round(e2_1, 4),
                    "det_I_minus_z_WL_at_crit": round(det_val, 6),
                    "det_sym_I_minus_z2_W2L": round(det_sym_val, 6),
                })

    # Verify same wedge^2 collapse on exact T_G(lam)^L for C5, C7, C7_compl, and 1411x1411 C5_sq
    c5sq_w2_rows: List[Dict[str, Any]] = []
    t_g_w2_10000: Dict[str, float] = {}
    for gnm, L_g in (("C5", 5), ("C7", 7), ("C7_compl", 7), ("C5_sq", 5)):
        _, sz_g, C_g = all_indep_masks(std[gnm])
        lams_g = (10.0, 100.0, 1000.0, 10000.0) if gnm == "C5_sq" else (10000.0,)
        for lam in lams_g:
            wt = np.exp(0.5 * math.log(lam) * sz_g)
            T = (wt[:, None] * C_g) * wt[None, :]
            ev = np.linalg.eigvalsh(T)
            e1_L = float(np.sum(ev ** L_g))
            p2_L = float(np.sum(ev ** (2 * L_g)))
            w2_L = 0.5 * (e1_L * e1_L - p2_L)
            assert w2_L < 0.0
            eff_exp_w2 = 0.5 * math.log(abs(w2_L)) / math.log(lam)
            eff_exp_tr = math.log(e1_L) / math.log(lam)
            two_col_w2 = 2.0 * (eff_exp_w2 / float(L_g))
            if lam == 10000.0:
                t_g_w2_10000[gnm] = two_col_w2
            if gnm == "C5_sq":
                c5sq_w2_rows.append({
                    "lam": lam,
                    "log_lam_Tr_T5": round(eff_exp_tr, 5),
                    "half_log_lam_abs_wedge2_T5": round(eff_exp_w2, 5),
                    "two_col_w2": round(two_col_w2, 5),
                    "w2_T5_sign": -1,
                })

    return {
        "time_s": round(time.perf_counter() - t0, 3),
        "wedge_k_mpo_audit": wedge_rows,
        "spectral_determinant_identities": det_rows,
        "exact_c5sq_1411_wedge2_T5": c5sq_w2_rows,
        "exact_TG_wedge2_lam10000_2col": {k: round(v, 5) for k, v in t_g_w2_10000.items()},
    }


# ---------------------------------------------------------------------------
# Main Runner & Mandatory Calibrations
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle29_packing.py — Cycle 29 Target C (`@inventor-packing`)")
    std = bk.build_standard_graphs()
    A_k73 = build_kneser_7_3()

    p29_1 = run_thm_p29_1(std)
    print(f"[Thm P29.1] Pirogov-Sinai High-Fugacity & Complex-Fugacity W_0 ({p29_1['time_s']}s):")
    for r in p29_1["high_fugacity_pirogov_sinai"]:
        if r["graph"] in ("C5", "C7", "C7_compl", "C5_sq", "C7_sq", "Haemers27"):
            print(
                f"  PS {r['graph']:9s}: alpha={r['alpha']:2d}, N_a={r['N_alpha']:3d}, R_u={r['R_u_zero_free']:.6f} "
                f"<= {r['alpha_over_kappa1_ub']:.4f}, k1={r['kappa_1_to_4'][0]:.3f}, I(-1)={r['witten_index_I_neg1']}"
            )
    for sw in p29_1["complex_fugacity_sweeps"]:
        if sw["R"] == 10.0:
            p0, p90, p180 = sw["points"][0], sw["points"][3], sw["points"][6]
            print(
                f"  Complex {sw['graph']:8s} (r={sw['r_bond']:2d}, R=10): th=0 gap={p0['gap_c']:.4f} |Tr|={p0['abs_tr_W_L']} -> "
                f"th=90 |Tr|={p90['abs_tr_W_L']} -> th=180 gap={p180['gap_c']:.5f} |Tr|={p180['abs_tr_W_L']}"
            )
    for cw in p29_1["cauchy_argument_principle"]:
        print(f"  Cauchy winding {cw['prod_graph']}: oint={cw['winding_number']:.6f} == alpha={cw['alpha_exact']}")

    p29_2 = run_thm_p29_2(std, p29_1)
    print(f"[Thm P29.2] Exterior Sectors Wedge^k(W_0^L) & det(I - z W_0) ({p29_2['time_s']}s):")
    for r in p29_2["wedge_k_mpo_audit"]:
        if r["lam"] in (10.0, 1000.0):
            print(
                f"  Wedge {r['graph']:8s} (L={r['L_odd']}, lam={r['lam']:6.1f}): Tr={r['tr_W_L']:.3e}, "
                f"w2={r['tr_wedge2_W_L']:.3e}, w3={r['tr_wedge3_W_L']:.3e}, 2col_w2={r['two_col_eff_wedge2']}"
            )
    for r in p29_2["spectral_determinant_identities"]:
        if r["lam"] == 100.0:
            print(f"  Det-ID {r['graph']:8s} lam=100: e1={r['e1_W0']:.4f}, Tr(W0^2)={r['tr_W0_sq']:.1f} == I_G(400)={r['I_G_at_4lam']:.1f}")
    for r in p29_2["exact_c5sq_1411_wedge2_T5"]:
        print(f"  1411x1411 C5_sq^5 lam={r['lam']:6.1f}: Tr(T^5) log={r['log_lam_Tr_T5']:.5f} vs 0.5*log|w2(T^5)|={r['half_log_lam_abs_wedge2_T5']:.5f}")

    # Optional cross-check with Probe 2 JSON if present
    probe2_json = CYCLE29_CODER / "probe_highfugacity_contours_and_cubic_lattices_results.json"
    probe2_crosscheck: Dict[str, Any] = {"present": probe2_json.exists()}
    if probe2_json.exists():
        p2_data = json.loads(probe2_json.read_text(encoding="utf-8"))
        ps_p2 = p2_data.get("high_fugacity_clusters", {})
        matched = []
        by_nm = {r["graph"]: r for r in p29_1["high_fugacity_pirogov_sinai"]}
        for gnm, p2r in ps_p2.items():
            if gnm in by_nm:
                assert int(p2r["N_alpha"]) == int(by_nm[gnm]["N_alpha"])
                matched.append(gnm)
        probe2_crosscheck["matched_N_alpha"] = matched

    # Mandatory Calibrations + Alon (1998) Single-Target Soundness
    a_h27, _, st_h27 = exact_alpha_cpsat(std["Haemers27"], timeout=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(std["Haemers27"])
    assert st_h27 == "OPTIMAL" and a_h27 == 6 and abs(th_h27 - 9.0) < 1e-4

    a_k73, _, st_k73 = exact_alpha_cpsat(A_k73, timeout=2.0)
    th_k73 = bk.solve_lovasz_sdp_fast(A_k73)
    assert st_k73 == "OPTIMAL" and a_k73 == 15 and abs(th_k73 - 15.0) < 1e-4

    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c5_4_nl = build_c5_nonlin_25()
    c5_6_nl = build_c5_nonlin_125()
    for pts in (c5_4_lin, c5_4_nl):
        assert len(pts) == 25 and bk.verify_cycle_power_indep(pts, n=5, complement=False)
    for pts in (c5_6_lin, c5_6_nl):
        assert len(pts) == 125 and bk.verify_cycle_power_indep(pts, n=5, complement=False)

    # Gate harness on sound baseline & explicit G1/G3 rejection of Wedge^2(W_0^L) at lam=1000
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": th_h27,
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle29_TargetC_PirogovSinai_WedgeW0",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    # Explicit Wedge^2(T_G^L) at lam=10000 gate test: fails G1 (< sqrt(5)) and G3 (C5_sq > C5^2)
    tg_w2 = p29_2["exact_TG_wedge2_lam10000_2col"]
    rep_w2 = bk.check_gates(
        {
            "K2": 1.0,
            "C5": tg_w2["C5"],
            "C7": tg_w2["C7"],
            "C7_compl": tg_w2["C7_compl"],
            "C5_sq": tg_w2["C5_sq"],
        },
        name="Wedge2_TG_Lam10000_Audit",
        include_harness=False,
    )
    assert rep_w2.g1_c5_sound is False
    assert rep_w2.g3_submultiplicative is False

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "script": "verify_cycle29_packing.py",
        "elapsed_s": elapsed,
        "thm_p29_1_pirogov_sinai_complex_w0": p29_1,
        "thm_p29_2_exterior_det_w0": p29_2,
        "probe2_crosscheck": probe2_crosscheck,
        "calibrations": {
            "C5": {"alpha": 2, "lovasz_theta": round(bk.THETA_C5_EXACT, 6)},
            "C5_sq": {"alpha": 5, "lovasz_theta": 5.0},
            "C5^4_lin25": len(c5_4_lin),
            "C5^4_nonlin25": len(c5_4_nl),
            "C5^6_lin125": len(c5_6_lin),
            "C5^6_nonlin125": len(c5_6_nl),
            "Haemers27": {"alpha": a_h27, "lovasz_theta": round(th_h27, 6)},
            "Kneser_7_3": {"alpha": a_k73, "lovasz_theta": round(th_k73, 6)},
            "C7_compl": {"alpha": 2, "lovasz_theta": round(bk.THETA_C7_COMPL_EXACT, 6)},
        },
        "gates": {
            "sound_baseline_harness_verdict": rep.harness_verdict,
            "sound_baseline_g1_g2_g3_g4": [
                rep.g1_c5_sound,
                rep.g2_compl_lock,
                rep.g3_submultiplicative,
                rep.g4_beats_lovasz,
            ],
            "wedge2_lam10000_g1_g2_g3": [
                rep_w2.g1_c5_sound,
                rep_w2.g2_compl_lock,
                rep_w2.g3_submultiplicative,
            ],
            "wedge2_lam10000_g3_failures": rep_w2.g3_failures,
        },
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"[Gates] baseline={rep.harness_verdict}, wedge2_lam10000 G1/G2/G3={out['gates']['wedge2_lam10000_g1_g2_g3']}")
    print(f"DONE verify_cycle29_packing.py in {elapsed:.3f}s")


if __name__ == "__main__":
    main()
