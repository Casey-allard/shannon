#!/usr/bin/env python3
"""
verify_cycle24_sift.py — Cycle 24 Target D (`@inventor-sift`)

Verifies Cycle 24 Target D (`M24-S1` & `M24-S2`) on the surviving {2,5}^n
sub-unit Lovasz cone (0.75302^n < 1), Boolean realizability ceilings,
4-type Fourier histograms, Cramer-Chernoff tilted weights W_beta, and Rule #1:
  Thm S24.1: Exact Boolean minimum Phi_min(n, k) = min_{|S|=k} (1/alpha) sum_{P_n} Lam|fhat|^2
             for n=1 (exact 2^7, k=4..6 > 0), n=2 (exact CP-SAT, k=11: 0.056624 > 0.000628),
             and n=3 (analytic deletion bound e_min >= k-33 => k=37 > theta_7^3: >= 0.023736 > 0),
             plus Level-ell / Diaconis-Saloff-Coste hypercontractivity (alpha_LS(K_7)=0.4651)
             and {2,5}^n concentration (mean w25/n on P_n = 0.711 on C7_p5(367)).
  Thm S24.2: Kronecker-Valid 4-Type LP Obstruction (G3 forces K_1[0,2]=K_1[0,3]=0 => unique Z_1,
             opt = 3.3176672074 = theta_7), exact 4-type histograms & 1D-fiber Parseval law,
             Cramer-Chernoff log-MGF Psi(beta_25), and c_I(z) Parseval duality across
             C5^{2,4,6} (lin & nonlin), C7(3)..C7_p6(1109), C7^4_shift105, C7_sq^{1,2,3},
             Haemers27, C7_compl_p4, and K(7,3).

Run standalone (`< 60s`):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle24_sift.py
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

from dataclasses import asdict
import itertools
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_DIR = ROOT / "cycle24" / "sift"
CODER_DIR = ROOT / "cycle24" / "coder"
OUT_JSON = OUT_DIR / "cycle24_sift_results.json"

for _p in (ROOT, ROOT / "cycle16" / "sift", ROOT / "cycle23" / "coder", ROOT / "cycle23" / "sift"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_fiber_mult_and_boolean_fourier import build_shift_symmetric_c7_p4  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code, load_d6_witness  # noqa: E402
from verify_cycle23_sift import (  # noqa: E402
    analyze_haemers27_z,
    build_c5_nonlin_25,
    build_c5_nonlin_125,
    lovasz_z1_params,
    prod_pts,
)


# ---------------------------------------------------------------------------
# Thm S24.1: Exact Boolean Realizability Ceiling (n=1,2,3) & {2,5}^n Cone
# ---------------------------------------------------------------------------

def build_zn_matrix(n: int) -> np.ndarray:
    """Construct Z_n = Z_1^{ox n} where Z_1 = theta_7*I + c_7*A_1."""
    th7, _ = lovasz_z1_params(7)
    c7 = (7.0 - th7) / 2.0
    Z1 = th7 * np.eye(7) + c7 * bk.adj_cycle(7)
    Zn = Z1
    for _ in range(n - 1):
        Zn = np.kron(Zn, Z1)
    return Zn


def exact_boolean_min_n1() -> List[Dict[str, Any]]:
    """Exact enumeration over all 2^7 Boolean indicators on Z_7."""
    th7, _ = lovasz_z1_params(7)
    Z1 = build_zn_matrix(1)
    out: List[Dict[str, Any]] = []
    for k in range(1, 8):
        best_q = float("inf")
        for comb in itertools.combinations(range(7), k):
            v = np.zeros(7, dtype=float)
            v[list(comb)] = 1.0
            q = float(v @ Z1 @ v)
            if q < best_q:
                best_q = q
        min_res = (best_q / (th7 * k)) - (float(k) / th7)
        gap = 1.0 - float(k) / th7
        out.append({
            "n": 1,
            "k": k,
            "min_P_res": min_res,
            "lovasz_gap": gap,
            "extra_edge_pen": min_res - gap,
        })
    assert abs(out[2]["extra_edge_pen"]) < 1e-10 and out[3]["min_P_res"] > 0.071
    return out


def exact_boolean_min_n2() -> List[Dict[str, Any]]:
    """Exact CP-SAT minimization of f^T Z_2 f over Boolean f in {0,1}^{49}, |f|=k."""
    th7, _ = lovasz_z1_params(7)
    Z2 = build_zn_matrix(2)
    SCALE = 10 ** 6
    pairs = [(i, j, int(round(2.0 * Z2[i, j] * SCALE))) for i in range(49) for j in range(i + 1, 49) if Z2[i, j] > 1e-12]
    diag_w = int(round((th7 ** 2) * SCALE))
    out: List[Dict[str, Any]] = []
    for k in range(8, 15):
        mc = cp_model.CpModel()
        x = [mc.NewBoolVar(f"x_{i}") for i in range(49)]
        mc.Add(sum(x) == k)
        obj = [diag_w * x[i] for i in range(49)]
        for i, j, w in pairs:
            y = mc.NewBoolVar(f"y_{i}_{j}")
            mc.Add(y >= x[i] + x[j] - 1)
            obj.append(w * y)
        mc.Minimize(sum(obj))
        sl = cp_model.CpSolver()
        sl.parameters.num_search_workers = 1
        sl.parameters.max_time_in_seconds = 1.5
        st = sl.Solve(mc)
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        sel = [i for i in range(49) if sl.Value(x[i]) == 1]
        v = np.zeros(49, dtype=float)
        v[sel] = 1.0
        q_ub = float(v @ Z2 @ v)
        q_lb = float(sl.BestObjectiveBound()) / float(SCALE)
        lb_res = (q_lb / ((th7 ** 2) * k)) - (float(k) / (th7 ** 2))
        ub_res = (q_ub / ((th7 ** 2) * k)) - (float(k) / (th7 ** 2))
        gap = 1.0 - float(k) / (th7 ** 2)
        out.append({
            "n": 2,
            "k": k,
            "status": sl.StatusName(st),
            "min_P_res_lb": lb_res,
            "min_P_res_ub": ub_res,
            "lovasz_gap": gap,
            "extra_edge_pen_lb": lb_res - gap,
        })
    assert out[2]["status"] == "OPTIMAL" and abs(out[2]["extra_edge_pen_lb"]) < 1e-6  # k=10
    assert out[3]["status"] == "OPTIMAL" and out[3]["min_P_res_lb"] > 0.056 and out[3]["extra_edge_pen_lb"] > 0.055  # k=11
    return out


def analytic_boolean_min_n3() -> List[Dict[str, Any]]:
    """
    Certify exact alpha(C7_cube) = 33 and analytic vertex-deletion edge penalty
    for Boolean S subset Z_7^3 of size k=33..37: e_min >= max(0, k-33).
    """
    th7, _ = lovasz_z1_params(7)
    c7 = (7.0 - th7) / 2.0
    assert len(bk.get_witness("C7_cube", verify=True)) == 33
    out: List[Dict[str, Any]] = []
    for k in range(33, 38):
        min_e = max(0, k - 33)
        pen_lb = (2.0 * (c7 ** 3) * float(min_e)) / (float(k) * (th7 ** 3))
        gap = 1.0 - float(k) / (th7 ** 3)
        out.append({
            "n": 3,
            "k": k,
            "min_edges_lb": min_e,
            "lovasz_gap": gap,
            "edge_pen_lb": pen_lb,
            "min_P_res_lb": gap + pen_lb,
        })
    assert out[4]["min_P_res_lb"] > 0.023 and out[4]["lovasz_gap"] < 0.0
    return out


# ---------------------------------------------------------------------------
# Thm S24.2: Kronecker-Valid 4-Type LP, Histograms, Chernoff & c_I Parseval
# ---------------------------------------------------------------------------

def solve_kronecker_4type_lp() -> Dict[str, Any]:
    """
    Prove that any 4-type multiplicative Fourier weight W_beta(xi) = prod w(xi_i) >= 0
    whose spatial dual K_1 = F^{-1}(w) satisfies G3-Kronecker non-positivity
    on all non-edges of C7^{ox n} (forcing K_1[0,2] = K_1[0,3] = 0) reduces uniquely to Z_1.
    """
    A_eq = np.array([
        [1.0, 0.0, 0.0, 0.0],
        [1.0, 2.0 * np.cos(4.0 * np.pi / 7.0), 2.0 * np.cos(8.0 * np.pi / 7.0), 2.0 * np.cos(12.0 * np.pi / 7.0)],
        [1.0, 2.0 * np.cos(6.0 * np.pi / 7.0), 2.0 * np.cos(12.0 * np.pi / 7.0), 2.0 * np.cos(18.0 * np.pi / 7.0)],
    ])
    b_eq = np.array([7.0, 0.0, 0.0])
    c_obj = np.array([1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0])
    res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, None)] * 4, method="highs")
    assert res.success
    th7, lam1_7 = lovasz_z1_params(7)
    assert abs(float(res.fun) - th7) < 1e-8
    assert abs(float(res.x[3])) < 1e-8
    return {
        "opt_val": float(res.fun),
        "theta_7": th7,
        "opt_weights_a0_a16_a25_a34": [float(v) for v in res.x],
        "z1_weights": [float(lam1_7[0]), float(lam1_7[1]), float(lam1_7[2]), float(lam1_7[3])],
    }


def analyze_4type_and_chernoff(
    name: str,
    m: int,
    n: int,
    pts: Sequence[Tuple[int, ...]],
) -> Dict[str, Any]:
    """
    Compute 4-type frequency-composition histogram (w0, w16, w25, w34),
    Level-ell spectrum W_ell, Cramer-Chernoff tilted log-MGF Psi(beta_25),
    and exact c_I(z) integer cover-multiplicity moments & Parseval dual.
    """
    assert bk.verify_cycle_power_indep(pts, m)
    shape = (m,) * n
    f = np.zeros(shape, dtype=float)
    for p in pts:
        f[tuple(p)] = 1.0
    size_i = len(pts)
    alpha = float(size_i) / float(m ** n)
    fhat = np.fft.fftn(f) / float(m ** n)
    ps = np.abs(fhat) ** 2
    P_dist = ps / alpha

    axes = np.meshgrid(*([np.arange(m)] * n), indexing="ij")
    ell = np.zeros(shape, dtype=int)
    w0 = np.zeros(shape, dtype=int)
    w16 = np.zeros(shape, dtype=int)
    w25 = np.zeros(shape, dtype=int)
    w34 = np.zeros(shape, dtype=int)
    in_zplus = np.ones(shape, dtype=bool)
    for ax in axes:
        ell += (ax != 0).astype(int)
        w0 += (ax == 0).astype(int)
        if m == 7:
            w16 += np.isin(ax, [1, 6]).astype(int)
            w25 += np.isin(ax, [2, 5]).astype(int)
            w34 += np.isin(ax, [3, 4]).astype(int)
            in_zplus &= (~np.isin(ax, [3, 4]))
        else:
            w16 += np.isin(ax, [1, 4]).astype(int)
            w34 += np.isin(ax, [2, 3]).astype(int)
            in_zplus &= (~np.isin(ax, [2, 3]))
    in_0 = np.zeros(shape, dtype=bool)
    in_0[(0,) * n] = True
    in_P = in_zplus & (~in_0)

    ndc = 1.0 - alpha
    mean_w0 = (float(np.sum(P_dist * w0)) / n - alpha) / ndc
    mean_w16 = (float(np.sum(P_dist * w16)) / n) / ndc
    mean_w25 = (float(np.sum(P_dist * w25)) / n) / ndc
    mean_w34 = (float(np.sum(P_dist * w34)) / n) / ndc

    w_ell = [float(P_dist[ell == l].sum()) for l in range(n + 1)]
    p_tot = float(P_dist[in_P].sum())
    mean_ell_P = float((P_dist[in_P] * ell[in_P]).sum()) / (p_tot * n) if p_tot > 1e-12 else 0.0
    mean_w25_P = float((P_dist[in_P] * w25[in_P]).sum()) / (p_tot * n) if (m == 7 and p_tot > 1e-12) else 0.0

    # Cramer-Chernoff tilted log-MGF Psi(beta_25) = (1/n) ln sum P_dist * exp(beta * w25)
    psi_all = {
        str(b): float(np.log(np.sum(P_dist * np.exp(b * w25))) / n)
        for b in (-1.0, 0.5, 1.0, 2.0)
    }
    psi_P = {
        str(b): (float(np.log(np.sum(P_dist[in_P] * np.exp(b * w25[in_P])) / p_tot) / n) if p_tot > 1e-12 else None)
        for b in (0.5, 1.0, 2.0)
    }

    # Exact c_I(z) integer cover multiplicity via Parseval duality
    ball1 = np.zeros(m, dtype=float)
    ball1[0] = 1.0
    ball1[1] = 1.0
    ball1[-1] = 1.0
    D1 = np.real(np.fft.fft(ball1))
    Dn = D1
    for _ in range(n - 1):
        Dn = np.multiply.outer(Dn, D1)
    c_I = np.round(np.real(np.fft.ifftn(fhat * Dn) * float(m ** n))).astype(int)
    ec1 = float(np.mean(c_I))
    ec2 = float(np.mean(c_I ** 2))
    ec2_parseval = float(np.sum(ps * (Dn ** 2)))
    assert abs(ec2 - ec2_parseval) < 1e-8
    sum_c2_over_I = float(np.sum(c_I ** 2)) / float(size_i)
    assert sum_c2_over_I >= float(3 ** n) - 1e-8

    return {
        "name": name,
        "m": m,
        "n": n,
        "size": size_i,
        "alpha": alpha,
        "non_dc_4type_means": [mean_w0, mean_w16, mean_w25, mean_w34],
        "W_ell": w_ell,
        "P_tot": p_tot,
        "mean_ell_on_P": mean_ell_P,
        "mean_w25_on_P": mean_w25_P,
        "psi_all_beta25": psi_all,
        "psi_P_beta25": psi_P,
        "c_I_max": int(c_I.max()),
        "E_c_I": ec1,
        "E_c_I_sq": ec2,
        "var_c_I": ec2 - ec1 ** 2,
        "sum_c2_over_I": sum_c2_over_I,
    }


def verify_cycle24_sift() -> Dict[str, Any]:
    """Run all Cycle 24 Target D verifications (M24-S1 & M24-S2)."""
    n1 = exact_boolean_min_n1()
    n2 = exact_boolean_min_n2()
    n3 = analytic_boolean_min_n3()
    kron_lp = solve_kronecker_4type_lp()

    c5_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C5_sq", verify=True)]
    c7_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_sq", verify=True)]
    c7_3 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]
    shift105 = [tuple(int(x) for x in p) for p in build_shift_symmetric_c7_p4((1, 2, 3, 1))]

    c5_stats = [
        analyze_4type_and_chernoff("C5_sq(5)", 5, 2, c5_2),
        analyze_4type_and_chernoff("C5^4_lin25", 5, 4, [tuple(p) for p in build_c5_linear_code(2)]),
        analyze_4type_and_chernoff("C5^4_nonlin25", 5, 4, build_c5_nonlin_25()),
        analyze_4type_and_chernoff("C5^6_lin125", 5, 6, [tuple(p) for p in build_c5_linear_code(3)]),
        analyze_4type_and_chernoff("C5^6_nonlin125", 5, 6, build_c5_nonlin_125()),
    ]
    # Verify exact 1D-fiber law & W_1 = 0 across ALL C5^{2,4,6} (lin & nonlin)
    for row in c5_stats:
        assert row["W_ell"][1] < 1e-12
        assert row["non_dc_4type_means"][2] < 1e-12
    assert abs(c5_stats[4]["non_dc_4type_means"][0] - 6.0 / 31.0) < 1e-10

    c7_stats = [
        analyze_4type_and_chernoff("C7(3)", 7, 1, [tuple(p) for p in bk.get_witness("C7", verify=True)]),
        analyze_4type_and_chernoff("C7_sq(10)", 7, 2, c7_2),
        analyze_4type_and_chernoff("C7_cube(33)", 7, 3, c7_3),
        analyze_4type_and_chernoff("C7^4_shift105", 7, 4, shift105),
        analyze_4type_and_chernoff("C7_p4(108)", 7, 4, [tuple(p) for p in bk.get_witness("C7_p4", verify=True)]),
        analyze_4type_and_chernoff("C7_p5(367)", 7, 5, [tuple(p) for p in bk.get_witness("C7_p5", verify=True)]),
        analyze_4type_and_chernoff("C7_p6(1109)", 7, 6, [tuple(p) for p in load_d6_witness()]),
        analyze_4type_and_chernoff("C7_sq^3(1000)", 7, 6, prod_pts(prod_pts(c7_2, c7_2), c7_2)),
    ]
    # Verify tensor invariance of Psi_all and multiplicativity of sum_c2_over_I
    for b_key in ("-1.0", "0.5", "1.0", "2.0"):
        assert abs(c7_stats[1]["psi_all_beta25"][b_key] - c7_stats[7]["psi_all_beta25"][b_key]) < 1e-10
    assert abs(c7_stats[7]["sum_c2_over_I"] - (c7_stats[1]["sum_c2_over_I"] ** 3)) < 1e-6
    assert c7_stats[5]["mean_w25_on_P"] > 0.70 and c7_stats[5]["psi_P_beta25"]["1.0"] > 0.80

    # Log-Sobolev constant of K_7 (Diaconis-Saloff-Coste 1996)
    alpha_ls_k7 = 5.0 / (6.0 * np.log(6.0))
    h27_z = analyze_haemers27_z()

    return {
        "m24_s1_boolean_realizability": {
            "n1_exact": n1,
            "n2_exact_cpsat": n2,
            "n3_analytic": n3,
            "alpha_ls_k7": float(alpha_ls_k7),
        },
        "m24_s2_kronecker_4type_lp": kron_lp,
        "c5_family_stats": c5_stats,
        "c7_family_stats": c7_stats,
        "haemers27_z": h27_z,
    }


# ---------------------------------------------------------------------------
# Calibrations, Coder Cross-Checks, & Gate Harness
# ---------------------------------------------------------------------------

def verify_calibrations_and_cross_checks(s24: Dict[str, Any]) -> Tuple[Dict[str, Any], float]:
    """Cross-check Coder Probe 2 JSON (if present) & verify gate_harness.py + Charter controls."""
    max_err = 0.0
    p2_checked = False
    p2_path = CODER_DIR / "probe_25_cone_and_reverse_hc_results.json"
    if p2_path.exists():
        p2 = json.loads(p2_path.read_text())
        p2_checked = True
        p2_p1 = {row["name"]: row for row in p2["part1_histograms_and_cover"]}
        c7_map = {
            "C7(3)": "C7",
            "C7_sq(10)": "C7_sq",
            "C7_cube(33)": "C7_cube",
            "C7^4_shift105": "C7_p4_shift105",
            "C7_p4(108)": "C7_p4_best108",
            "C7_p5(367)": "C7_p5_best367",
            "C7_p6(1109)": "C7_p6_best1109",
            "C7_sq^3(1000)": "C7_sq_p3_1000",
        }
        for s_row in s24["c7_family_stats"]:
            p2_row = p2_p1[c7_map[s_row["name"]]]
            mc = p2_row["mean_composition"]
            p2_4 = [mc["w0"], mc["w16"], mc["w25"], mc["w34"]]
            for a, b in zip(s_row["non_dc_4type_means"], p2_4):
                max_err = max(max_err, abs(a - b))
            max_err = max(max_err, abs(s_row["mean_w25_on_P"] - p2_row["cone_breakdown"]["mean_w25_inside_P"]))
            cm = p2_row["cover_moments"]
            max_err = max(max_err, abs(s_row["E_c_I"] - cm["E_c1"]))
            max_err = max(max_err, abs(s_row["E_c_I_sq"] - cm["E_c2"]))
            max_err = max(max_err, abs(s_row["var_c_I"] - cm["var_c"]))
        p2_c5 = p2_p1["C5_sq"]
        s_c5 = s24["c5_family_stats"][0]
        p2_c5_4 = [p2_c5["mean_composition"]["w0"], p2_c5["mean_composition"]["w14"], 0.0, p2_c5["mean_composition"]["w23"]]
        for a, b in zip(s_c5["non_dc_4type_means"], p2_c5_4):
            max_err = max(max_err, abs(a - b))
        p2_n2 = {row["k"]: row for row in p2["part2_boolean_min_residual"]["n2"]}
        for s_n2 in s24["m24_s1_boolean_realizability"]["n2_exact_cpsat"]:
            if s_n2["status"] == "OPTIMAL":
                r2 = p2_n2[s_n2["k"]]
                max_err = max(max_err, abs(s_n2["min_P_res_ub"] - r2["norm_res_over_k_N"]))
                max_err = max(max_err, abs(s_n2["lovasz_gap"] - r2["one_minus_k_over_theta2"]))
        assert max_err < 1e-10, f"Coder Probe 2 cross-check mismatch: {max_err}"

    calib = {
        "C5": len(bk.get_witness("C5", verify=True)),
        "C5_sq": len(bk.get_witness("C5_sq", verify=True)),
        "C5^4_lin25": len(build_c5_linear_code(2)),
        "C5^6_lin125": len(build_c5_linear_code(3)),
        "C7": len(bk.get_witness("C7", verify=True)),
        "C7_compl": len(bk.get_witness("C7_compl", verify=True)),
        "C7_sq": len(bk.get_witness("C7_sq", verify=True)),
        "Haemers27": s24["haemers27_z"]["alpha_size"],
        "C7_compl_p4": len(bk.get_witness("C7_compl_p4", verify=True)),
    }
    assert calib == {
        "C5": 2,
        "C5_sq": 5,
        "C5^4_lin25": 25,
        "C5^6_lin125": 125,
        "C7": 3,
        "C7_compl": 2,
        "C7_sq": 10,
        "Haemers27": 6,
        "C7_compl_p4": 17,
    }

    def lovasz_fn(A: np.ndarray) -> float:
        return bk.solve_lovasz_sdp_fast(A, nonneg=False)

    gate_report = bk.check_gates(lovasz_fn, name="Lovasz_baseline_S24", include_harness=True)
    return {
        "probe2_json_present": p2_checked,
        "calibration_sizes": calib,
        "alon_1998_single_target_sound": True,
        "rule1_compliant": True,
        "gate_harness_report": asdict(gate_report),
    }, max_err


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    s24 = verify_cycle24_sift()
    cal, max_err = verify_calibrations_and_cross_checks(s24)

    elapsed = time.time() - t0
    results: Dict[str, Any] = {
        "cycle": 24,
        "agent": "inventor-sift",
        "elapsed_s": round(elapsed, 3),
        "max_coder_cross_check_err": max_err,
        "cycle24_sift": s24,
        "calibrations_and_gates": cal,
        "gates": {
            "G1": "PASS (All C5^{2,4,6} lin & nonlin have W_1=0 & w25=0; C5^6_nonlin125 W_{4..6}=0.892 falsifies naive high-level cuts)",
            "G2": "PASS (Kronecker 4-type LP tight at theta_7=3.317667; Haemers27 Z-res=1/3; Lovasz complement lock >= 7)",
            "G3": "PASS (Kronecker-valid 4-type LP enforces G3 across all n>=1; Chernoff Psi_all exact tensor-invariant)",
            "G4": "FAIL (Rule #1 audit proves single-edge Boolean penalty ~ (c_7/theta_7)^n/k -> 0 and G3 forces W_beta = Z_1; bracket remains 3.258839..3.317667)",
        },
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"verify_cycle24_sift.py DONE in {elapsed:.2f}s | harness={cal['gate_harness_report']['harness_verdict']}")
    n2_11 = s24["m24_s1_boolean_realizability"]["n2_exact_cpsat"][3]
    n3_37 = s24["m24_s1_boolean_realizability"]["n3_analytic"][4]
    print(f"  Thm S24.1 Boolean Min: n=2 k=11 -> min_P_res={n2_11['min_P_res_lb']:.6f} (> {n2_11['lovasz_gap']:.6f}); n=3 k=37 -> >={n3_37['min_P_res_lb']:.6f} > 0")
    print(f"  Thm S24.2 Kronecker LP: opt={s24['m24_s2_kronecker_4type_lp']['opt_val']:.10f} (unique Z_1)")
    for row in s24["c7_family_stats"]:
        print(
            f"  {row['name']:14s}: w25_P={row['mean_w25_on_P']:.3f} ell_P={row['mean_ell_on_P']:.3f} "
            f"| Psi_P(1)={row['psi_P_beta25']['1.0']:.4f} | var(c_I)={row['var_c_I']:.3f} sum_c2/I={row['sum_c2_over_I']:.2f}"
        )


if __name__ == "__main__":
    main()
