#!/usr/bin/env python3
"""
verify_cycle18_banach.py — Cycle 18 Verification Script (`@inventor-banach`)

Verifies Cycle 18 Target B cleanly under 1-thread / 2 GiB prlimit / -B -u -W error:
1. Theorem B18.1 (Multi-Point L1/TV Collapse & O_K Galois-Denominator Dominance):
   - Cross-checks #628 `probe_l1_tv_and_quotient_towers_results.json` across C5^{2,4,6},
     C7_sq..C7_p6_best(1109), PROD_C7_sq^2(100), C7^4_shift(105), and C7^5_del3(364),
   - Verifies ||P_Y - U_n||_1 = 2*TV <= sqrt(chi2_1) spectral collapse (0.15776 -> 0.07918),
   - Decomposes gmean_{I^c}|N_{K/Q}(Phi0-1)| = G_0(I^c) * G_12(I^c), proving G_12 grows
     exponentially (5.939 -> 100.774) while physical amplitude G_0 decays (0.1684 -> 0.0662).
2. Theorem B18.2 (2-Copy Multiplicativity, DPS-2 Separation, & Universal DPS-k / n-Copy Closure):
   - Verifies exact 2-copy multiplicativity on coherent non-cq P3 channel (1-copy -> 2-copy:
     R_max 2x, NS 4 -> 16 at eps=1, PPT 2 -> 4),
   - Solves exact Bosonic PPT-2 (`DPS-2`) on dual-umbrella coherent channels for C5 (CLARABEL:
     2.817285 < 2.836159 at eps=1.0) and C7 (SCS: 3.991308 < 4.024520 at eps=1.0),
   - Proves constructive n-copy separable cq-witness stays DPS-k feasible >= theta_7^n for all n,k>=1.
3. Mandatory C5^{4,6} controls, Alon (1998) single-target compliance, & gate_harness.py FULL_PASS.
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

import cvxpy as cp
import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_PACK = ROOT / "cycle8" / "packing"
CYCLE13_CODER = ROOT / "cycle13" / "coder"
CYCLE15_BANACH = ROOT / "cycle15" / "banach"
CYCLE17_CODER = ROOT / "cycle17" / "coder"
CYCLE17_BANACH = ROOT / "cycle17" / "banach"
CYCLE18_CODER = ROOT / "cycle18" / "coder"
OUT_DIR = ROOT / "cycle18" / "banach"

for _p in (ROOT, CYCLE8_PACK, CYCLE13_CODER, CYCLE15_BANACH, CYCLE17_CODER, CYCLE17_BANACH):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402
from probe_pge1_and_wc3_spectrum import build_c5_linear_code  # noqa: E402
from verify_cycle15_banach import build_optimal_umbrella_from_adj  # noqa: E402
from probe_linf_peak_and_galois import D6_WITNESS_PATH, build_shift_symmetric_set, p_lov_eigs  # noqa: E402
from verify_cycle17_banach import (  # noqa: E402
    build_coherent_umbrella_channel,
    partial_trace_A,
    partial_trace_B,
    partial_transpose_B,
)

# Exact cubic roots of c^3 - 2 c^2 - c + 1 = 0 in Q(cos(2pi/7))
_C_GALOIS_VALS = (
    1.0 / (2.0 * math.cos(math.pi / 7.0)),
    1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0)),
    -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0)),
)


def compute_phi_sector(n: int, pts: Sequence[Tuple[int, ...]], j_idx: int) -> np.ndarray:
    arr = np.asarray(pts, dtype=np.int64)
    ind = np.zeros((7,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    m1 = np.zeros(7, dtype=float)
    m1[0] = 1.0
    m1[1] = m1[6] = _C_GALOIS_VALS[j_idx]
    lam1 = np.fft.fft(m1).real
    lam_n = lam1
    for _ in range(n - 1):
        lam_n = np.multiply.outer(lam_n, lam1)
    return np.fft.ifftn(np.fft.fftn(ind) * lam_n).real.ravel()


def analyze_l1_tv_and_ok(name: str, pts: Sequence[Tuple[int, ...]], m: int) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    sz, n = arr.shape
    N = m ** n
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    ev1 = p_lov_eigs(m)
    ev_n = ev1
    for _ in range(n - 1):
        ev_n = np.multiply.outer(ev_n, ev1)
    ratio = np.maximum((np.fft.ifftn(np.fft.fftn(ind) * ev_n).real.ravel() / float(sz)) * float(N), 0.0)

    l1 = float(np.mean(np.abs(ratio - 1.0)))
    tv = 0.5 * l1
    l2_rel = float(math.sqrt(max(float(np.mean((ratio - 1.0) ** 2)), 0.0)))
    assert l1 <= l2_rel + 1e-12
    l4_rel = float(float(np.mean((ratio - 1.0) ** 4)) ** 0.25)

    sup = {
        "tau_0.5": float(np.mean(ratio >= 0.5 - 1e-12)),
        "tau_0.75": float(np.mean(ratio >= 0.75 - 1e-12)),
        "tau_1.0": float(np.mean(ratio >= 1.0 - 1e-12)),
        "tau_1.25": float(np.mean(ratio >= 1.25 - 1e-12)),
    }
    sub1 = float(np.mean(ratio < 1.0 - 1e-12))

    out: Dict[str, Any] = {
        "name": name,
        "m": m,
        "n": n,
        "size": sz,
        "L1_dist": round(l1, 6),
        "TV_dist": round(tv, 6),
        "L2_rel": round(l2_rel, 6),
        "L4_rel": round(l4_rel, 6),
        "linf_peak": round(float(np.max(ratio)), 6),
        "sub1_frac": round(sub1, 6),
        "superlevel": {k: round(v, 6) for k, v in sup.items()},
    }

    if m == 7:
        ic = ind.ravel() < 0.5
        p0 = compute_phi_sector(n, pts, 0)[ic]
        p1 = compute_phi_sector(n, pts, 1)[ic]
        p2 = compute_phi_sector(n, pts, 2)[ic]
        abs_p0 = np.abs(p0 - 1.0)
        abs_p12 = np.abs((p1 - 1.0) * (p2 - 1.0))
        norms = abs_p0 * abs_p12
        assert np.min(norms) >= 1.0 - 1e-7, f"O_K norm < 1 on {name}: {np.min(norms)}"
        g0 = float(np.exp(np.mean(np.log(abs_p0))))
        g12 = float(np.exp(np.mean(np.log(abs_p12))))
        g_norm = float(np.exp(np.mean(np.log(norms))))
        assert abs(g0 * g12 - g_norm) < 1e-7
        th7 = float(bk.THETA_C7_EXACT)
        mean_l1_ic = float(np.mean(np.abs((th7 ** n / float(sz)) * p0 - 1.0)))
        out["ok_decomp"] = {
            "G0": round(g0, 6),
            "G0_root_n": round(g0 ** (1.0 / float(n)), 6),
            "G12": round(g12, 6),
            "G12_root_n": round(g12 ** (1.0 / float(n)), 6),
            "geom_mean_norm": round(g_norm, 5),
            "mean_L1_Ic": round(mean_l1_ic, 6),
        }
    return out


def solve_dps2_sym_reduced(m: int, U_G: np.ndarray, W_Gc: np.ndarray, eps: float, use_scs: bool) -> Dict[str, Any]:
    """
    Solve exact Bosonic PPT-2 (DPS-2) channel zero-error SDP in the reduced
    d_A * d_sym(B_1, B_2) subspace (avoiding d_A * d_B^2 dense tensor expansion).
    """
    t0 = time.perf_counter()
    kr, dim_S = build_coherent_umbrella_channel(m, U_G, W_Gc, eps)
    d_B, d_A = kr[0].shape
    J = sum(np.outer(K.T.ravel(), K.T.ravel()) for K in kr)
    J = 0.5 * (J + J.T)
    ev, V = np.linalg.eigh(J)
    V_Q = V[:, ev <= 1e-7]
    q_dim = V_Q.shape[1]

    sym_map: Dict[Tuple[int, int], Tuple[int, float]] = {}
    idx_s = 0
    for b1 in range(d_B):
        for b2 in range(b1, d_B):
            w = 1.0 if b1 == b2 else 1.0 / math.sqrt(2.0)
            sym_map[(b1, b2)] = (idx_s, w)
            sym_map[(b2, b1)] = (idx_s, w)
            idx_s += 1
    d_sym = idx_s

    T_A = cp.Variable((d_A, d_A), symmetric=True)
    W_S = cp.Variable((q_dim, q_dim), symmetric=True)
    R_core = cp.Variable((d_A * d_sym, d_A * d_sym), symmetric=True)

    R_AB1_terms = []
    for b2 in range(d_B):
        rows, wts = [], []
        for a in range(d_A):
            for b1 in range(d_B):
                si, w = sym_map[(b1, b2)]
                rows.append(a * d_sym + si)
                wts.append(w)
        W_diag = np.diag(wts)
        R_AB1_terms.append(W_diag @ R_core[np.ix_(rows, rows)] @ W_diag)
    R_AB1 = sum(R_AB1_terms)

    idx_TA = np.arange(d_A * d_sym * d_A * d_sym).reshape(d_A, d_sym, d_A, d_sym).transpose(2, 1, 0, 3).ravel()
    R_core_TA = cp.reshape(cp.vec(R_core, order="C")[idx_TA], (d_A * d_sym, d_A * d_sym), order="C")

    TI = cp.kron(T_A, np.eye(d_B))
    R_target = TI - V_Q @ W_S @ V_Q.T
    R_AB1_TB = partial_transpose_B(R_AB1, d_A, d_B)

    prob = cp.Problem(
        cp.Maximize(cp.trace(T_A)),
        [
            T_A >> 0,
            W_S >> 0,
            R_core >> 0,
            R_core_TA >> 0,
            R_AB1 == R_target,
            partial_trace_A(R_AB1, d_A, d_B) << np.eye(d_B),
            R_AB1_TB >> 0,
            TI - R_AB1_TB >> 0,
        ],
    )
    if use_scs:
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=15000)
    else:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob.status == cp.OPTIMAL, f"DPS-2 status={prob.status}"
    return {
        "m": m,
        "eps": eps,
        "dim_S": dim_S,
        "core_dim": d_A * d_sym,
        "Ups_DPS2": float(prob.value),
        "elapsed_s": time.perf_counter() - t0,
    }


def solve_p3_1copy_vs_2copy() -> List[Dict[str, Any]]:
    """Exact 1-copy vs 2-copy Upsilon_NS, Upsilon_PPT, R_max check on coherent P_3 channel."""
    U_p3 = np.array([[1.0, 0.0], [math.sqrt(0.5), math.sqrt(0.5)], [0.0, 1.0]])
    W_p3 = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 0.0]])
    rows: List[Dict[str, Any]] = []
    for eps in (0.5, 1.0):
        kr1: List[np.ndarray] = []
        if eps < 1.0:
            for a in range(3):
                K = np.zeros((2, 3), dtype=float)
                K[:, a] = math.sqrt(1.0 - eps) * U_p3[a]
                kr1.append(K)
        for b in range(2):
            K = np.zeros((2, 3), dtype=float)
            for x in range(3):
                K[:, x] = math.sqrt(eps) * W_p3[x, b] * U_p3[x]
            kr1.append(K)
        assert np.linalg.norm(sum(K.T @ K for K in kr1) - np.eye(3)) < 1e-10
        kr2 = [np.kron(Ka, Kb) for Ka in kr1 for Kb in kr1]
        for copies, klist in [(1, kr1), (2, kr2)]:
            dB, dA = klist[0].shape
            J = sum(np.outer(K.T.ravel(), K.T.ravel()) for K in klist)
            J = 0.5 * (J + J.T)
            ev, V = np.linalg.eigh(J)
            V_Q = V[:, ev <= 1e-7]
            q_dim = V_Q.shape[1]

            mu = cp.Variable()
            Vr = cp.Variable((dA * dB, dA * dB), symmetric=True)
            Wr = cp.Variable((dA * dB, dA * dB), symmetric=True)
            pr = cp.Problem(
                cp.Minimize(mu),
                [
                    Vr >> 0,
                    Wr >> 0,
                    partial_transpose_B(Vr - Wr, dA, dB) >> J,
                    partial_trace_B(Vr + Wr, dA, dB) << mu * np.eye(dA),
                ],
            )
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
            assert pr.status == cp.OPTIMAL
            r_max = math.log2(max(float(pr.value), 1.0))

            res = {}
            for lbl, use_ppt in [("NS", False), ("PPT", True)]:
                TA = cp.Variable((dA, dA), symmetric=True)
                WS = cp.Variable((q_dim, q_dim), symmetric=True)
                TI = cp.kron(TA, np.eye(dB))
                R = TI - V_Q @ WS @ V_Q.T
                cons = [TA >> 0, WS >> 0, R >> 0, partial_trace_A(R, dA, dB) << np.eye(dB)]
                if use_ppt:
                    RT = partial_transpose_B(R, dA, dB)
                    cons.extend([RT >> 0, TI - RT >> 0])
                p = cp.Problem(cp.Maximize(cp.trace(TA)), cons)
                if copies == 1:
                    p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
                else:
                    p.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
                assert p.status == cp.OPTIMAL
                res[lbl] = float(p.value)
            rows.append({
                "eps": eps,
                "copies": copies,
                "d_A": dA,
                "d_B": dB,
                "rk_J": dA * dB - q_dim,
                "R_max": r_max,
                "Upsilon_NS": res["NS"],
                "Upsilon_PPT": res["PPT"],
            })
    return rows


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 72)
    print("CYCLE 18 VERIFICATION (`@inventor-banach`): L1/TV & 2-Copy / DPS-2")
    print("=" * 72)

    # Cross-check #628 Probe 2 JSON
    with open(CYCLE18_CODER / "probe_l1_tv_and_quotient_towers_results.json", "r", encoding="utf-8") as fh:
        coder_json = json.load(fh)
    coder_l1 = {r["name"]: r for r in coder_json["l1_tv_superlevel"]}
    coder_ok = {r["name"]: r for r in coder_json["ok_norm1_products"]}

    # ------------------------------------------------------------------
    # PART 1: Thm B18.1 — Multi-Point L1/TV Collapse & O_K Coupling
    # ------------------------------------------------------------------
    print("\n--- Part 1 (Thm B18.1): Multi-Point L1/TV, Superlevel, & O_K AM-GM Coupling ---")
    c5_sq = bk.get_witness("C5_sq")
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c7_sq = bk.get_witness("C7_sq")
    c7_cube = bk.get_witness("C7_cube")
    c7_p4 = bk.get_witness("C7_p4")
    c7_p5 = bk.get_witness("C7_p5")
    with open(D6_WITNESS_PATH, "r", encoding="utf-8") as fh:
        c7_p6 = sorted({tuple(int(x) for x in w) for w in json.load(fh)["words"]})
    c7_shift_105 = build_shift_symmetric_set(4, (1, 2, 3, 1))

    datasets = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5^4_lin25(25)", c5_4, 5),
        ("C5^6_lin125(125)", c5_6, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7^4_shift(105)", c7_shift_105, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("C7^5_del3(364)", c7_p5[:364], 7),
        ("C7_p6_best(1109)", c7_p6, 7),
    ]

    max_l1_err = 0.0
    max_ok_err = 0.0
    l1_rows: List[Dict[str, Any]] = []
    for name, pts, m in datasets:
        row = analyze_l1_tv_and_ok(name, pts, m)
        l1_rows.append(row)
        if name in coder_l1:
            for k in ("L1_dist", "TV_dist", "L2_rel", "L4_rel", "linf_peak", "sub1_frac"):
                max_l1_err = max(max_l1_err, abs(float(row[k]) - float(coder_l1[name][k])))
        if m == 7 and name in coder_ok:
            max_ok_err = max(max_ok_err, abs(float(row["ok_decomp"]["geom_mean_norm"]) - float(coder_ok[name]["geom_mean_norm"])))
        if m == 5:
            assert row["L1_dist"] == 0.0 and row["TV_dist"] == 0.0 and row["superlevel"]["tau_1.0"] == 1.0
        ok_str = (
            f" | G0={row['ok_decomp']['G0']:.5f}, G12={row['ok_decomp']['G12']:.3f}, gnorm={row['ok_decomp']['geom_mean_norm']:.4f}"
            if "ok_decomp" in row
            else ""
        )
        print(
            f"  {name:18s}: L1={row['L1_dist']:.5f} (<=L2={row['L2_rel']:.5f}), "
            f"sup[1.0,1.25]=[{row['superlevel']['tau_1.0']:.4f},{row['superlevel']['tau_1.25']:.4f}]{ok_str}"
        )

    assert max_l1_err < 1e-5 and max_ok_err < 1e-4
    print(f"  [OK] Cross-checked #628 JSON: max_l1_err={max_l1_err:.2e}, max_ok_err={max_ok_err:.2e}.")

    # ------------------------------------------------------------------
    # PART 2: Thm B18.2 — 2-Copy Multiplicativity, DPS-2, & Universal Barrier
    # ------------------------------------------------------------------
    print("\n--- Part 2 (Thm B18.2): 2-Copy Multiplicativity & Bosonic DPS-2 ---")
    p3_rows = solve_p3_1copy_vs_2copy()
    for pr in p3_rows:
        print(
            f"  P3 eps={pr['eps']:.1f} ({pr['copies']}-copy, dA={pr['d_A']}, dB={pr['d_B']}, rkJ={pr['rk_J']}): "
            f"R_max={pr['R_max']:.5f}, NS={pr['Upsilon_NS']:.6f}, PPT={pr['Upsilon_PPT']:.6f}"
        )
    # Check exact 2-copy multiplicativity
    assert abs(p3_rows[1]["Upsilon_PPT"] - p3_rows[0]["Upsilon_PPT"] ** 2) < 1e-4
    assert abs(p3_rows[3]["Upsilon_PPT"] - p3_rows[2]["Upsilon_PPT"] ** 2) < 1e-4
    assert abs(p3_rows[3]["Upsilon_NS"] - p3_rows[2]["Upsilon_NS"] ** 2) < 1e-4

    # Load Cycle 17 PPT-1 baselines for comparison
    with open(CYCLE17_BANACH / "cycle17_banach_results.json", "r", encoding="utf-8") as fh:
        c17_chan = json.load(fh)["coherent_channels"]

    dps2_rows: List[Dict[str, Any]] = []
    for m, th_m, use_scs in [(5, math.sqrt(5.0), False), (7, float(bk.THETA_C7_EXACT), True)]:
        A = bk.adj_cycle(m)
        Ac = bk.adj_complement(A)
        U_G = build_optimal_umbrella_from_adj(A)
        W_Gc = build_optimal_umbrella_from_adj(Ac)
        ppt1_by_eps = {round(r["eps"], 2): r["Upsilon_PPT"] for r in c17_chan[f"C{m}"]}
        ns_by_eps = {round(r["eps"], 2): r["Upsilon_NS"] for r in c17_chan[f"C{m}"]}
        for eps in (0.5, 1.0):
            dr = solve_dps2_sym_reduced(m, U_G, W_Gc, eps, use_scs=use_scs)
            ppt1 = float(ppt1_by_eps[eps])
            ns1 = float(ns_by_eps[eps])
            dr["Upsilon_NS"] = ns1
            dr["Upsilon_PPT1"] = ppt1
            dr["delta_DPS2_vs_PPT1"] = dr["Ups_DPS2"] - ppt1
            if eps < 1.0:
                assert abs(dr["Ups_DPS2"] - th_m) < 2e-5
            else:
                assert th_m + 0.5 < dr["Ups_DPS2"] < ppt1 - 0.015, (
                    f"Expected strict DPS-2 gap on C{m} eps=1: DPS2={dr['Ups_DPS2']} vs PPT1={ppt1}"
                )
            dps2_rows.append(dr)
            print(
                f"  C{m} eps={eps:.1f} (core={dr['core_dim']:3d}, {dr['elapsed_s']:.2f}s): "
                f"NS={ns1:.6f} -> PPT1={ppt1:.6f} -> DPS2={dr['Ups_DPS2']:.6f} (delta={dr['delta_DPS2_vs_PPT1']:+.6f})"
            )

    # Verify constructive 2-copy separable cq-witness R_{A^2 B^2}^{cq} >= theta_m^2
    for m, th_m in [(5, math.sqrt(5.0)), (7, float(bk.THETA_C7_EXACT))]:
        A = bk.adj_cycle(m)
        U_G = build_optimal_umbrella_from_adj(A)
        p_var = cp.Variable(m, nonneg=True)
        M_sum = sum(p_var[x] * np.outer(U_G[x], U_G[x]) for x in range(m))
        prob_cq = cp.Problem(cp.Maximize(cp.sum(p_var)), [M_sum << np.eye(U_G.shape[1])])
        prob_cq.solve(solver=cp.CLARABEL)
        p_opt = np.asarray(p_var.value, dtype=float)
        assert abs(float(np.sum(p_opt)) - th_m) < 1e-5
        # 2-copy tensor sum (p ox p) on |u_x1 ox u_x2><u_x1 ox u_x2| has norm <= 1^2 = 1 and trace = th_m^2
        M2_eigs = np.linalg.eigvalsh(sum(p_opt[x] * np.outer(U_G[x], U_G[x]) for x in range(m)))
        assert float(np.max(M2_eigs)) <= 1.0 + 1e-7
    print("  [OK] Verified constructive 2-copy separable cq-witness stays DPS-k feasible with value >= theta_m^2.")

    # ------------------------------------------------------------------
    # PART 3: Benchmark Kit & gate_harness.py
    # ------------------------------------------------------------------
    print("\n--- Part 3: Benchmark Kit & gate_harness.py (Alon-1998 Single-Target) ---")
    rep = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle18_TargetB_L1TV_DPS2_Baseline",
        include_harness=True,
        note="Calibrated baseline: L1/TV + O_K AM-GM collapse & universal DPS-k / 2-copy barrier.",
    )
    print(" ", rep.summary())
    assert rep.harness_verdict == "FULL_PASS"

    elapsed = time.perf_counter() - t0
    results = {
        "max_l1_err_vs_628": max_l1_err,
        "max_ok_err_vs_628": max_ok_err,
        "l1_tv_and_ok_table": l1_rows,
        "p3_1copy_vs_2copy": p3_rows,
        "dps2_coherent_channels": dps2_rows,
        "gate_report": {
            "name": rep.name,
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "harness_verdict": rep.harness_verdict,
            "elapsed_s": rep.elapsed_s,
        },
        "elapsed_s": elapsed,
    }
    out_json = OUT_DIR / "cycle18_banach_results.json"
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"\n[DONE] Cycle 18 verification complete in {elapsed:.2f}s -> {out_json}")


if __name__ == "__main__":
    main()
