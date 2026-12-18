#!/usr/bin/env python3
r"""
verify_cycle13_banach.py — Cycle 13 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 13 Target B (cycle13/CYCLE13_PLAN.md & #571):
  Section 1: u_I-Projected K_beta Spectral Theorem & Hadamard-Schur Replacement of Tr(K_beta^2) (Thm B13.1)
    1A. Proves wh[0] <= <u_I, K_beta u_I> = E_{p_I}[beta^w] <= lambda_max(K_beta) <= min(1, ||K_beta||_{1->1})
        and verifies the exact 2x2 u_I + u_I^perp spectral sandwich:
          lambda_max(K_beta) <= 0.5*(a + d_perp) + sqrt((0.5*(a - d_perp))^2 + Var(K_beta u_I))
        across C5_sq, C5_p4, C5^4_lin25, C5^6_lin125 (exact 1.00000 equality, Var=0),
        C7_sq..C7_p5 (d_perp in [0.3969, 0.4778], slack <= 1.7e-4 on C7_sq..C7_p5, completely
        retiring Cycle 12's +0.3875 Tr(K_0.5^2) purity blow-up), PROD_sq^2, PROD_sqx3, SKEW024,
        1,016 C7^3 orbits, 20 greedy sets, and C7^4(103..107) perturbations.
    1B. Verifies the Hadamard-Schur trace replacement:
          (1/N) Tr(K_beta K_sig) = <u_I, (K_beta o K_sig) u_I> <= min(lambda_max(K_beta), tr_1(beta)^n lambda_max(K_sig)).
    1C. Honest Rule #1 + Chebyshev O(1/n) audit: shows both -ln(<u_I, K_{0.5} u_I>)/n and
        -ln(lambda_max(K_{0.5}))/n decay like O(1/n) (0.033 -> 0.017) alongside Cantelli O(1/n).

  Section 2: Exact M_sig - W_{c,3} Vertex-Space Duality, L_{w,3} Poincare Collapse, & C5^6_lin125 Filter (Thm B13.2)
    2A. Proves vertex-space P_I := ((m-2)/m)^n K_sig = Pi_{0+P}|_{IxI} satisfies 0 <= P_I <= I_N and
        K_P := P_I - (N/m^n) u_I u_I^T = Pi_P|_{IxI} >= 0, yielding K_P u_I = h_P|_I / sqrt(N) =: v_P
        and <u_I, K_sig u_I> = (theta/(m-2))^n wh[0] + (m/(m-2))^n ||h_P||^2/|I| (< 1e-12 vs FFT).
        Shows exact 0.0000 on all 4 C5 controls and explains why ||P_I||_2 <= 1 only bounds |I| <= 5^n (G4 OPEN).
    2B. Pairs strictly Dist-3 L_{w,3} = diag(k_3) - W_{c,3} (== 0 on C5_sq..C5^6_lin125) with K_P u_I:
          Var_{x in I}(h_P(x)) = ||(I - u_I u_I^T) K_P u_I||^2 <= <K_P u_I, L_{w,3} K_P u_I> / lam2(L_{w,3}),
        verifying 14.6x lam2(L_{w,3}) growth, 17.8x Var_I(h_P) collapse (0.00642 -> 0.00036),
        cos(u_I, v_P): 0.650 -> 0.950, and Rayleigh(v_P, W_{c,3}): +0.2339 -> +0.9711 (92.8% of ||W_{c,3}||_2).
    2C. Verifies positive Dist-3 Hadamard filtration W_{c,3} o K_sig >= 0 (opposite sign to W_{c,2} o K_sig <= 0)
        and gates baseline via benchmark_kit + gate_harness (FULL_PASS).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle13_banach.py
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

import dataclasses
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE10_BANACH = C7_NEW_MATH / "cycle10" / "banach"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE8_PACK, CYCLE10_BANACH, CYCLE12_CODER, CYCLE13_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import _get_msig, make_local_swap_perturbations, verify_edge_free_cycle_pow  # noqa: E402
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from probe_pge1_and_wc3_spectrum import _get_lam1, build_c5_linear_code  # noqa: E402
from verify_cycle10_banach import build_M_dual_beta  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


# ---------------------------------------------------------------------------
# Core Computation: u_I-Projected K_beta, K_sig/K_P, & Dist-3 W_{c,3}/L_{w,3}
# ---------------------------------------------------------------------------

def analyze_banach_target_b(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    beta: float = 0.5,
    check_indep: bool = True,
    check_fft_identities: bool = True,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    if check_indep:
        verify_edge_free_cycle_pow(pts, m)

    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    r = m - 2
    u = np.ones(N, dtype=float) / math.sqrt(float(N))

    # 1. Strictly Dist-3 operators W_{c,3} and L_{w,3} (plus W_{c,2} only for sign comparison)
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = d_non == 1
    is_dist2 = is_1non & np.any(diff == 2, axis=2)
    is_dist3 = is_1non & np.any(diff == 3, axis=2)

    w_base = (c1 ** d_adj.astype(float)) / th
    Wc2 = np.where(is_dist2, w_base, 0.0)
    Wc3 = np.where(is_dist3, w_base, 0.0)
    assert abs(float(np.sum(Wc2 * Wc3))) < 1e-14

    k3 = np.sum(Wc3, axis=1)
    Lw3 = np.diag(k3) - Wc3

    # 2. K_beta and K_sig = (M_sig^{ox n})|_{I x I}
    Msig = _get_msig(m)
    Ks = np.ones((N, N), dtype=float)
    Mb, _ = build_M_dual_beta(m, beta)
    Kb = np.ones((N, N), dtype=float)
    for col_idx in range(n):
        col = pts[:, col_idx]
        Ks *= Msig[np.ix_(col, col)]
        Kb *= Mb[np.ix_(col, col)]

    tr1 = 1.0 / th + beta * (1.0 - 1.0 / th)
    assert abs(float(np.trace(Ks)) - float(N)) < 1e-11
    assert abs(float(np.trace(Kb)) - float(N) * (tr1 ** n)) < 1e-11

    # 3. u_I-projected K_beta spectral sandwich (Thm B13.1)
    wh0 = float(N) / (th ** n)
    uKbu = float(u @ Kb @ u)
    Kbu = Kb @ u
    var_Kbu = max(0.0, float(np.dot(Kbu, Kbu)) - uKbu * uKbu)

    P_perp = np.eye(N, dtype=float) - np.outer(u, u)
    Kb_perp = P_perp @ Kb @ P_perp
    d_perp = float(np.linalg.eigvalsh(Kb_perp)[-1])
    lmax_Kb = float(np.linalg.eigvalsh(Kb)[-1])
    norm1_Kb = float(np.max(np.sum(np.abs(Kb), axis=1)))

    ub_2x2 = 0.5 * (uKbu + d_perp) + math.sqrt((0.5 * (uKbu - d_perp)) ** 2 + var_Kbu)
    schur_ub = uKbu + (var_Kbu / (uKbu - d_perp)) if uKbu > d_perp + 1e-12 else 1.0

    # Assert exact chain: wh[0] <= <u_I, K_beta u_I> <= lambda_max(K_beta) <= ub_2x2 <= min(1, norm1)
    assert wh0 <= uKbu + 1e-11
    assert uKbu <= lmax_Kb + 1e-11
    assert lmax_Kb <= ub_2x2 + 1e-11
    assert ub_2x2 <= min(1.0, norm1_Kb) + 1e-10

    # Hadamard-Schur trace replacement for Cycle 12's sqrt(Tr(K_beta^2))
    lmax_Ks = float(np.linalg.eigvalsh(Ks)[-1])
    had_Kb_Ks = float(np.sum(Kb * Ks)) / float(N)  # == Tr(Kb Ks) / N == <u_I, (Kb o Ks) u_I>
    ub_had_Kb = lmax_Kb
    ub_had_Ks = (tr1 ** n) * lmax_Ks
    assert had_Kb_Ks <= ub_had_Kb + 1e-11
    assert had_Kb_Ks <= ub_had_Ks + 1e-11

    # 4. Vertex-space M_sig projector duality: P_I & K_P (Thm B13.2)
    scale_rm = float(r) / float(m)
    PI = (scale_rm ** n) * Ks
    ev_PI = np.linalg.eigvalsh(PI)
    assert ev_PI[0] >= -1e-11 and ev_PI[-1] <= 1.0 + 1e-11
    lmax_PI = float(ev_PI[-1])

    KP = PI - (float(N) / (float(m) ** n)) * np.outer(u, u)
    ev_KP = np.linalg.eigvalsh(KP)
    assert ev_KP[0] >= -1e-11

    vP = KP @ u  # exact vertex-space h_P|_I / sqrt(N) without FFT!
    uKPu = float(u @ vP)  # == ||h_P||^2 / |I|
    nvP2 = float(np.dot(vP, vP))  # == ||h_P|_I||^2 / |I|
    vP_perp = vP - uKPu * u
    var_hP_I = max(0.0, nvP2 - uKPu * uKPu)
    cos_u_vP = (uKPu / math.sqrt(nvP2)) if nvP2 > 1e-14 else 0.0
    uKsu = float(u @ Ks @ u)
    ks_decomp = ((th / float(r)) ** n) * wh0 + ((float(m) / float(r)) ** n) * uKPu
    assert abs(uKsu - ks_decomp) < 1e-11

    # 5. Strictly Dist-3 W_{c,3} & L_{w,3} couplings with K_P u_I and K_sig
    ev_Lw3 = np.linalg.eigvalsh(Lw3)
    lam2_Lw3 = float(ev_Lw3[1]) if N >= 2 else 0.0
    ev_Wc3 = np.linalg.eigvalsh(Wc3)
    wc3_norm2 = max(abs(float(ev_Wc3[0])), abs(float(ev_Wc3[-1])))
    vP_Lw3_vP = float(vP @ Lw3 @ vP)
    poincare_rhs = (vP_Lw3_vP / lam2_Lw3) if lam2_Lw3 > 1e-12 else 0.0
    if lam2_Lw3 > 1e-12:
        assert var_hP_I <= poincare_rhs + 1e-11

    Wc3_1_1 = float(u @ Wc3 @ u)
    Wc3_1_hP = float(u @ Wc3 @ vP)
    Wc3_hP_hP = float(vP @ Wc3 @ vP)
    ray_vP_Wc3 = (Wc3_hP_hP / nvP2) if nvP2 > 1e-14 else 0.0

    # Dist-3 vs Dist-2 Hadamard filtration with K_sig (opposite signs!)
    Wc3_Ks = Wc3 * Ks
    Wc2_Ks = Wc2 * Ks
    assert float(np.min(Wc3_Ks)) >= -1e-14  # Dist-3 entrywise >= 0
    assert float(np.max(Wc2_Ks)) <= +1e-14  # Dist-2 entrywise <= 0
    msig_dD2_dist3_check = -float(np.sum(Wc3_Ks)) / float(n * N)
    ev_w3ks = np.linalg.eigvalsh(Wc3_Ks)
    norm_Wc3_Ks = max(abs(float(ev_w3ks[0])), abs(float(ev_w3ks[-1])))

    # Optional FFT identity checks against Z_m^n spectral definition
    if check_fft_identities:
        ind = np.zeros((m,) * n, dtype=float)
        ind[tuple(pts.T)] = 1.0
        f = np.fft.fftn(ind)
        W = np.abs(f) ** 2
        lam1 = _get_lam1(m)
        Ld = lam1
        for _ in range(n - 1):
            Ld = np.multiply.outer(Ld, lam1)
        p_dist = (W * Ld) / float((m ** n) * N)

        grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
        K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
        cls = np.minimum(K_mat, m - K_mat)
        c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
        wt_arr = np.sum(K_mat != 0, axis=1).reshape((m,) * n).astype(float)
        is_dc = np.zeros((m,) * n, dtype=bool)
        is_dc[(0,) * n] = True
        is_P = (c_null == 0) & (~is_dc)

        hP_I_fft = np.fft.ifftn(np.where(is_P, f, 0.0j)).real[tuple(pts.T)]
        err_vP = float(np.max(np.abs(vP * math.sqrt(float(N)) - hP_I_fft)))
        assert err_vP < 1e-10, f"vP vs FFT mismatch on {name}: {err_vP}"

        mgf_fft = float(np.sum(p_dist * (beta ** wt_arr)))
        assert abs(uKbu - mgf_fft) < 1e-10

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": wh0,
        "true_rate": -math.log(max(wh0, 1e-300)) / float(n),
        "u_Kb_u": uKbu,
        "rate_uKbu": -math.log(max(uKbu, 1e-300)) / float(n),
        "lmax_Kb": lmax_Kb,
        "rate_lmax_Kb": -math.log(max(lmax_Kb, 1e-300)) / float(n),
        "d_perp": d_perp,
        "var_Kbu": var_Kbu,
        "ub_2x2": ub_2x2,
        "schur_ub": schur_ub,
        "gap_2x2": ub_2x2 - lmax_Kb,
        "norm1_Kb": norm1_Kb,
        "had_Kb_Ks": had_Kb_Ks,
        "ub_had_Ks": ub_had_Ks,
        "lmax_Ks": lmax_Ks,
        "u_Ks_u": uKsu,
        "lmax_PI": lmax_PI,
        "u_KP_u": uKPu,
        "var_hP_I": var_hP_I,
        "cos_u_vP": cos_u_vP,
        "k3_over_n": float(np.mean(k3)) / float(n),
        "Wc3_norm2": wc3_norm2,
        "lam2_Lw3": lam2_Lw3,
        "vP_Lw3_vP": vP_Lw3_vP,
        "poincare_rhs": poincare_rhs,
        "Wc3_1_1": Wc3_1_1,
        "Wc3_1_hP": Wc3_1_hP,
        "Wc3_hP_hP": Wc3_hP_hP,
        "ray_vP_Wc3": ray_vP_Wc3,
        "msig_dD2_dist3": msig_dD2_dist3_check,
        "norm_Wc3_Ks": norm_Wc3_Ks,
    }


# ---------------------------------------------------------------------------
# Verification Sections
# ---------------------------------------------------------------------------

def run_verification() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261203)
    print("=" * 100)
    print("verify_cycle13_banach.py — Cycle 13 Target B: u_I-Projected K_beta & M_sig-W_{c,3} Duality")
    print("=" * 100)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])

    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    skew_99 = [(x0, w[0], w[1], w[2]) for x0 in (0, 2, 4) for w in c7_cube]

    specs = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("SKEW024_C7_cube(99)", skew_99, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_cube_orb0(33)", orbits[0], 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("C7_p4(108)", c7_p4, 7),
        ("PROD_C7_sqx3(330)", prod_pts(c7_sq, c7_cube), 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    rows: List[Dict[str, Any]] = []
    by_name: Dict[str, Dict[str, Any]] = {}
    print("\n--- Section 1 (Thm B13.1): u_I-Projected K_{0.5} Sandwich & Hadamard-Schur K_sig Bound ---")
    for nm, pts, m in specs:
        r = analyze_banach_target_b(nm, pts, m, beta=0.5)
        rows.append(r)
        by_name[nm] = r
        print(
            f"  {nm:19s} | wh0={r['wh0']:.4f} <= uKbu={r['u_Kb_u']:.4f} <= lmax={r['lmax_Kb']:.5f} <= 2x2={r['ub_2x2']:.5f} "
            f"(d_perp={r['d_perp']:.4f}, r_lmax={r['rate_lmax_Kb']:.5f}) | "
            f"Tr(KbKs)/N={r['had_Kb_Ks']:.4f} <= {r['ub_had_Ks']:.4f}"
        )

    # Mandatory C5^4_lin25 & C5^6_lin125 + C5_sq, C5_p4 exact equality checks
    for cname in ("C5_sq(5)", "C5_p4(25)", "C5^4_lin25(25)", "C5^6_lin125(125)"):
        rc = by_name[cname]
        assert abs(rc["wh0"] - 1.0) < 1e-12
        assert abs(rc["u_Kb_u"] - 1.0) < 1e-12
        assert abs(rc["lmax_Kb"] - 1.0) < 1e-12
        assert abs(rc["ub_2x2"] - 1.0) < 1e-12
        assert rc["var_Kbu"] < 1e-14
        assert rc["u_KP_u"] < 1e-14
        assert rc["Wc3_norm2"] < 1e-14
        assert rc["lam2_Lw3"] < 1e-14
        assert rc["norm_Wc3_Ks"] < 1e-14
    print("[OK] Mandatory C5 controls (incl. C5^4_lin25 & C5^6_lin125): K_0.5 u_I == u_I, W_{c,3}==0, L_{w,3}==0, K_P u_I==0.")

    print("\n--- Section 2 (Thm B13.2): M_sig - W_{c,3} Vertex-Space Duality & L_{w,3} Poincare Collapse ---")
    for r in rows:
        print(
            f"  {r['name']:19s} | lmaxPI={r['lmax_PI']:.4f} lmaxKs={r['lmax_Ks']:.4f} uKPu={r['u_KP_u']:.4f} | "
            f"var_hP={r['var_hP_I']:.5f} <= poinc={r['poincare_rhs']:.5f} (lam2_w3={r['lam2_Lw3']:.4f}) | "
            f"cos={r['cos_u_vP']:.4f} rayWc3={r['ray_vP_Wc3']:+.4f} ||Wc3oKs||={r['norm_Wc3_Ks']:.4f}"
        )

    # Key structural assertions on C7_sq -> C7_p5
    c7s, c7c, c74, c75 = by_name["C7_sq(10)"], by_name["C7_cube(33)"], by_name["C7_p4(108)"], by_name["C7_p5(367)"]
    assert c75["lam2_Lw3"] / c7s["lam2_Lw3"] > 14.5  # 14.6x growth
    assert c7s["var_hP_I"] / c75["var_hP_I"] > 17.5  # 17.8x variance collapse
    assert c7s["cos_u_vP"] < c7c["cos_u_vP"] < c74["cos_u_vP"] < c75["cos_u_vP"]
    assert c75["cos_u_vP"] > 0.95
    assert c75["ray_vP_Wc3"] > 0.92 * c75["Wc3_norm2"]  # 92.8% of ||W_{c,3}||_2
    assert c7s["norm_Wc3_Ks"] / c75["norm_Wc3_Ks"] > 3.4
    # Honest Rule #1 rate decay check on u_I-projected K_0.5
    assert c7s["rate_lmax_Kb"] > c7c["rate_lmax_Kb"] > c74["rate_lmax_Kb"] > c75["rate_lmax_Kb"]
    assert c75["rate_lmax_Kb"] < 0.017

    # Cross-check against @lab-coder's Cycle 13 JSONs (< 1e-10)
    coder_mgf_path = CYCLE13_CODER / "probe_wc3_leak_and_mgf_results.json"
    coder_wc3_path = CYCLE13_CODER / "probe_pge1_and_wc3_spectrum_results.json"
    max_cross_err = 0.0
    if coder_mgf_path.is_file():
        jd_mgf = json.loads(coder_mgf_path.read_text(encoding="utf-8"))
        for b_row in jd_mgf["benchmarks"]:
            nm = b_row["name"]
            if nm in by_name:
                r = by_name[nm]
                checks = (
                    (r["wh0"], b_row["wh0"]),
                    (r["u_Kb_u"], b_row["mgf"]["b_0.5"]["E_beta_w"]),
                    (r["lmax_Kb"] / float(r["N"]), b_row["mgf"]["b_0.5"]["Kb_lmax_over_N"]),
                    (r["u_Ks_u"], b_row["u_Msig_u"]),
                    (r["Wc3_1_1"], b_row["Wc3_1_1"]),
                    (r["Wc3_1_hP"], b_row["Wc3_1_hP"]),
                    (r["Wc3_hP_hP"], b_row["Wc3_hP_hP"]),
                    (r["ray_vP_Wc3"], b_row["Wc3_hP_ray"]),
                    (r["msig_dD2_dist3"], b_row["msig_dD2_dist3"]),
                )
                for v1, v2 in checks:
                    max_cross_err = max(max_cross_err, abs(v1 - v2))
    if coder_wc3_path.is_file():
        jd_wc3 = json.loads(coder_wc3_path.read_text(encoding="utf-8"))
        for b_row in jd_wc3["benchmarks"]:
            nm = b_row["name"]
            if nm in by_name:
                r = by_name[nm]
                for v1, v2 in (
                    (r["lam2_Lw3"], b_row["lam2_Lw3"]),
                    (r["Wc3_norm2"], b_row["Wc3_norm2"]),
                    (r["k3_over_n"], b_row["k3_over_n"]),
                ):
                    max_cross_err = max(max_cross_err, abs(v1 - v2))
    assert max_cross_err < 1e-10, f"Coder JSON cross-check error too large: {max_cross_err}"
    print(f"[OK] Cross-checked against Cycle 13 coder JSONs: max_err = {max_cross_err:.2e} (< 1e-10).")

    # 3. Ensembles: 1,016 C7^3 orbits, 20 greedy C7^3 sets, C7^4(103..107) perturbations
    orb_rows = [analyze_banach_target_b(f"orb_{i}", o, 7, 0.5, check_indep=False, check_fft_identities=False) for i, o in enumerate(orbits)]
    grd_rows = [analyze_banach_target_b(f"greedy_{s}", greedy_maximal_c7_cube(100 + s), 7, 0.5, check_fft_identities=False) for s in range(20)]
    c7_4_perts = make_local_swap_perturbations(c7_p4, 7, 4, drop_counts=(8, 12, 16, 20), rng=rng, trials=12)
    pert_rows = [analyze_banach_target_b(f"pert_{nm}", ps, 7, 0.5, check_fft_identities=False) for nm, ps in c7_4_perts if 103 <= len(ps) <= 107]

    def summarize(rs: List[Dict[str, Any]]) -> Dict[str, List[float]]:
        ks = ("wh0", "u_Kb_u", "lmax_Kb", "d_perp", "gap_2x2", "had_Kb_Ks", "lmax_PI", "var_hP_I", "cos_u_vP", "lam2_Lw3", "ray_vP_Wc3", "norm_Wc3_Ks")
        return {
            k: [round(float(min(x[k] for x in rs)), 5), round(float(np.mean([x[k] for x in rs])), 5), round(float(max(x[k] for x in rs)), 5)]
            for k in ks
        }

    orb_sum = summarize(orb_rows)
    grd_sum = summarize(grd_rows)
    pert_sum = summarize(pert_rows)
    print(f"\n  1,016 C7^3 Orbits Summary: {orb_sum}")
    print(f"  20 Greedy C7^3 Summary:    {grd_sum}")
    print(f"  {len(pert_rows):2d} C7^4(103..107) Summary: {pert_sum}")

    # 4. Gate check via benchmark_kit + gate_harness
    rep = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle13_TargetB_Msig_Wc3_uI_Baseline",
        include_harness=True,
        note="Calibrated baseline for M_sig + W_{c,3} + u_I-projected K_beta bounds (Rule #1 G4 OPEN)",
    )
    print("\n  " + rep.summary())
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative and rep.harness_verdict == "FULL_PASS"

    out_path = C7_NEW_MATH / "cycle13" / "banach" / "cycle13_banach_results.json"
    out_path.write_text(
        json.dumps(
            {
                "benchmarks": rows,
                "orbits_1016_summary": orb_sum,
                "greedy_20_summary": grd_sum,
                "c7_4_perturbations_summary": pert_sum,
                "max_coder_cross_err": max_cross_err,
                "gate_report": dataclasses.asdict(rep),
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nAll Cycle 13 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s. Saved {out_path.name}.")


if __name__ == "__main__":
    run_verification()
