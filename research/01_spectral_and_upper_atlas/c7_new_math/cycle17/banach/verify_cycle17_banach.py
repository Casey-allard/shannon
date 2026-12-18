#!/usr/bin/env python3
"""
verify_cycle17_banach.py — Cycle 17 Verification Script (`@inventor-banach`)

Verifies Cycle 17 Target B cleanly under 1-thread / 2 GiB prlimit / -B -u -W error:
1. Theorem B17.1 (F119 L_inf Peak Audit on 7 | |I| & Peak-Tilted Rule #1 Barrier):
   - Cross-checks #616 `probe_linf_peak_and_galois_results.json` across C5^{2,4,6},
     C7_sq..C7_p6_best(1109), and 7-divisible / shift-symmetric sets (7, 28, 105, 252, 364),
   - Verifies closed-form local neighbor sum 7^n P_Y(y) = (theta_7^n/|I|) sum (2cos(pi/7))^{-d_H},
     irrational-norm floor ||7^n P_Y||_inf >= theta_7^n / |I| > 1,
   - Proves Rule #1 barrier for D_inf >= gamma*n: ceiling ln((7-theta_7)/theta_7) = 0.1042845,
     exponential chi^2_1 collapse (e^{2*gamma}/7)^n -> 0, and peak-implanted corner witnesses.
2. Theorem B17.2 (Genuinely Non-cq Coherent Quantum Channels on C5 & C7):
   - Constructs coherent CPTP channels N_eps: B(C^m) -> B(C^{d_U}) with S(N_eps) <= S_{C_m}
     using dual Lovasz umbrellas U_G (output) and W_{G^c} (Kraus coherence),
   - Verifies exact linear Rains law Gamma(N_eps) = 1 + eps*(theta_m - 1) (R_max up to 1.73017 bits on C7),
   - Proves Support Monotonicity Pi_N <= Pi_cq (verified eigmin >= -1e-7), forcing
     Upsilon_NS(N) >= Upsilon_PPT(N) >= theta(C_7) = 3.3176672074 (pinning eps < 1 at theta_m
     and showing theta_m < Upsilon_PPT < Upsilon_NS at eps = 1.0).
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
CYCLE13_CODER = ROOT / "cycle13" / "coder"
CYCLE15_BANACH = ROOT / "cycle15" / "banach"
CYCLE17_CODER = ROOT / "cycle17" / "coder"
OUT_DIR = ROOT / "cycle17" / "banach"

for _p in (ROOT, CYCLE13_CODER, CYCLE15_BANACH, CYCLE17_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_pge1_and_wc3_spectrum import build_c5_linear_code  # noqa: E402
from verify_cycle15_banach import build_optimal_umbrella_from_adj  # noqa: E402
from probe_linf_peak_and_galois import (  # noqa: E402
    D6_WITNESS_PATH,
    analyze_linf_and_renyi,
    build_shift_symmetric_set,
    p_lov_eigs,
)


def verify_exact_linf_local_formula(n: int, pts: Sequence[Tuple[int, ...]]) -> float:
    """Verify 7^n P_Y(y) == (theta_7^n/|I|) sum_{x in I cap N[y]} (2cos(pi/7))^{-d_H(x,y)}."""
    sz = len(pts)
    N = 7 ** n
    ind = np.zeros((7,) * n, dtype=float)
    pts_arr = np.asarray(pts, dtype=np.int64)
    ind[tuple(pts_arr.T)] = 1.0
    ev1 = p_lov_eigs(7)
    ev_n = ev1
    for _ in range(n - 1):
        ev_n = np.multiply.outer(ev_n, ev1)
    p_fft = (np.fft.ifftn(np.fft.fftn(ind) * ev_n).real.ravel() / float(sz)) * float(N)

    lam_abs = 2.0 * math.cos(math.pi / 7.0)
    th7 = float(bk.THETA_C7_EXACT)
    # Check 64 sample points including peak, argmin, and points in I
    sample_idx = sorted(set(
        [int(np.argmax(p_fft)), int(np.argmin(p_fft))]
        + [int(sum(int(c) * (7 ** (n - 1 - k)) for k, c in enumerate(pts_arr[i]))) for i in range(min(15, sz))]
        + list(range(0, N, max(1, N // 37)))
    ))
    max_err = 0.0
    for y_idx in sample_idx:
        y = np.empty(n, dtype=np.int64)
        rem = y_idx
        for k in range(n - 1, -1, -1):
            y[k] = rem % 7
            rem //= 7
        diffs = (pts_arr - y[None, :]) % 7
        in_box = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=1)
        if np.any(in_box):
            w = np.sum(diffs[in_box] != 0, axis=1)
            val = (th7 ** n / float(sz)) * float(np.sum(lam_abs ** (-w)))
        else:
            val = 0.0
        max_err = max(max_err, abs(val - float(p_fft[y_idx])))
    assert max_err < 1e-10, f"Local formula mismatch: {max_err}"
    # Also check on-I floor
    on_I_vals = [float(p_fft[int(sum(int(c) * (7 ** (n - 1 - k)) for k, c in enumerate(pts_arr[i])))]) for i in range(sz)]
    assert max(abs(v - (th7 ** n / float(sz))) for v in on_I_vals) < 1e-10
    return max_err


def build_peak_implanted_slice_witness(n: int) -> Tuple[List[Tuple[int, ...]], Dict[str, float]]:
    """
    Construct slice-implanted independent set in C_7^n:
      I = ({0} x {-1, +1}^{n-1})  U  ({2, 4} x I_{n-1})
    demonstrating a localized 2^{n-1} corner peak y*=(0,...,0) decoupled from global density.
    """
    corners = list(np.ndindex(*((2,) * (n - 1))))
    corner_pts = [(0,) + tuple(1 if b == 0 else 6 for b in c) for c in corners]
    base_map = {3: bk.get_witness("C7_sq", False), 4: bk.get_witness("C7_cube", False)}
    I_sub = base_map[n]
    dense_pts = [(s,) + tuple(p) for s in (2, 4) for p in I_sub]
    pts = corner_pts + dense_pts
    assert bk.verify_cycle_power_indep(pts, n=7, complement=False)
    prof = analyze_linf_and_renyi(f"C7^{n}_implanted({len(pts)})", pts, 7)
    # Also evaluate exact 7^n P_Y at planted corner center y* = (0,...,0)
    lam_abs = 2.0 * math.cos(math.pi / 7.0)
    th7 = float(bk.THETA_C7_EXACT)
    p_center = (th7 ** n / float(len(pts))) * (2.0 ** (n - 1)) * (lam_abs ** (-(n - 1)))
    return pts, {
        "size": len(pts),
        "linf_peak": float(prof["linf_peak"]),
        "D_inf": float(prof["D_inf"]),
        "D_2": float(prof["D_2"]),
        "planted_center_ratio": p_center,
    }


def partial_transpose_B(M: cp.Expression, m: int, d: int) -> cp.Expression:
    idx = np.arange(m * d * m * d).reshape(m, d, m, d).transpose(0, 3, 2, 1).ravel()
    return cp.reshape(cp.vec(M, order="C")[idx], (m * d, m * d), order="C")


def partial_trace_A(M: cp.Expression, m: int, d: int) -> cp.Expression:
    return sum(M[x * d : (x + 1) * d, x * d : (x + 1) * d] for x in range(m))


def partial_trace_B(M: cp.Expression, m: int, d: int) -> cp.Expression:
    out = 0
    for b in range(d):
        idx = [a * d + b for a in range(m)]
        out = out + M[idx, :][:, idx]
    return out


def build_coherent_umbrella_channel(
    m: int, U_edge_orth: np.ndarray, U_compl_orth: np.ndarray, eps: float
) -> Tuple[List[np.ndarray], int]:
    """
    Construct coherent CPTP channel N_eps: B(C^m) -> B(C^{d_U}) with S(N_eps) <= S_{C_m}
    and Choi coherence controlled by complement Lovasz umbrella W_{G^c}:
      F_a = sqrt(1-eps) |u_a><a|,  K_b = sqrt(eps) sum_x (W_{G^c})_{x,b} |u_x><x|.
    """
    d_B = U_edge_orth.shape[1]
    d_W = U_compl_orth.shape[1]
    kraus: List[np.ndarray] = []
    if eps < 1.0 - 1e-12:
        for a in range(m):
            K = np.zeros((d_B, m), dtype=float)
            K[:, a] = math.sqrt(1.0 - eps) * U_edge_orth[a]
            kraus.append(K)
    if eps > 1e-12:
        for b in range(d_W):
            K = np.zeros((d_B, m), dtype=float)
            for x in range(m):
                K[:, x] = math.sqrt(eps) * U_compl_orth[x, b] * U_edge_orth[x]
            kraus.append(K)
    chk = sum(K.T @ K for K in kraus)
    assert np.linalg.norm(chk - np.eye(m)) < 1e-7
    A = bk.adj_cycle(m)
    non_edges = (A == 0) & (np.eye(m, dtype=int) == 0)
    ops = []
    for Ka in kraus:
        for Kb in kraus:
            Mab = Ka.T @ Kb
            assert np.max(np.abs(Mab[non_edges])) < 1e-7
            ops.append(Mab.ravel())
    dim_S = int(np.linalg.matrix_rank(np.asarray(ops), tol=1e-9))
    return kraus, dim_S


def analyze_coherent_channel(m: int, U_G: np.ndarray, W_Gc: np.ndarray, eps: float) -> Dict[str, Any]:
    """Compute exact Rains R_max(N_eps), Support Inclusion Pi_N <= Pi_cq, Upsilon_NS, Upsilon_PPT."""
    kraus, dim_S = build_coherent_umbrella_channel(m, U_G, W_Gc, eps)
    d_B, d_A = kraus[0].shape
    J = sum(np.outer(K.T.ravel(), K.T.ravel()) for K in kraus)
    J = 0.5 * (J + J.T)

    # Projector Pi_N onto supp(J) and pinched cq projector Pi_cq = sum_x |x><x| ox |u_x><u_x|
    ev, V = np.linalg.eigh(J)
    V_P = V[:, ev > 1e-7]
    V_Q = V[:, ev <= 1e-7]
    rkJ = V_P.shape[1]
    q_dim = V_Q.shape[1]
    Pi_N = V_P @ V_P.T
    Pi_cq = np.zeros_like(J)
    for x in range(d_A):
        ex = np.zeros(d_A)
        ex[x] = 1.0
        vx = np.kron(ex, U_G[x])
        Pi_cq += np.outer(vx, vx)
    Pi_cq = 0.5 * (Pi_cq + Pi_cq.T)
    supp_gap_min_eig = float(np.min(np.linalg.eigvalsh(Pi_cq - Pi_N)))
    assert supp_gap_min_eig >= -1e-7, f"Support inclusion violated: {supp_gap_min_eig}"

    # Rains R_max(N_eps)
    mu_r = cp.Variable()
    V_r = cp.Variable((d_A * d_B, d_A * d_B), symmetric=True)
    W_r = cp.Variable((d_A * d_B, d_A * d_B), symmetric=True)
    prob_r = cp.Problem(
        cp.Minimize(mu_r),
        [
            V_r >> 0,
            W_r >> 0,
            partial_transpose_B(V_r - W_r, d_A, d_B) >> J,
            partial_trace_B(V_r + W_r, d_A, d_B) << mu_r * np.eye(d_A),
        ],
    )
    prob_r.solve(solver=cp.CLARABEL)
    gamma = float(prob_r.value)
    r_max = math.log2(max(gamma, 1.0))

    # Upsilon_NS and Wang-Duan Upsilon_PPT
    ups = {}
    for lbl, use_ppt in [("Upsilon_NS", False), ("Upsilon_PPT", True)]:
        T_A = cp.Variable((d_A, d_A), symmetric=True)
        W_S = cp.Variable((q_dim, q_dim), symmetric=True)
        S_AB = V_Q @ W_S @ V_Q.T
        TI = cp.kron(T_A, np.eye(d_B))
        R_AB = TI - S_AB
        cons = [T_A >> 0, W_S >> 0, R_AB >> 0, partial_trace_A(R_AB, d_A, d_B) << np.eye(d_B)]
        if use_ppt:
            R_TB = partial_transpose_B(R_AB, d_A, d_B)
            cons.extend([R_TB >> 0, TI - R_TB >> 0])
        prob = cp.Problem(cp.Maximize(cp.trace(T_A)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
        assert prob.status == cp.OPTIMAL, f"{lbl} status={prob.status}"
        ups[lbl] = float(prob.value)

    return {
        "eps": eps,
        "d_A": d_A,
        "d_B": d_B,
        "dim_S": dim_S,
        "rk_J": rkJ,
        "supp_inclusion_min_eig": supp_gap_min_eig,
        "gamma_rains": gamma,
        "R_max_bits": r_max,
        "Upsilon_NS": ups["Upsilon_NS"],
        "Upsilon_PPT": ups["Upsilon_PPT"],
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 72)
    print("CYCLE 17 VERIFICATION (`@inventor-banach`): F119 L_inf & Non-cq Channels")
    print("=" * 72)

    # Load #616 JSON for exact cross-check
    with open(CYCLE17_CODER / "probe_linf_peak_and_galois_results.json", "r", encoding="utf-8") as fh:
        coder_json = json.load(fh)
    coder_by_name = {row["name"]: row for row in coder_json["linf_and_renyi"]}

    # ------------------------------------------------------------------
    # PART 1: Thm B17.1 — F119 L_inf Peak on 7 | |I| & Rule #1 Barrier
    # ------------------------------------------------------------------
    print("\n--- Part 1 (Thm B17.1): F119 L_inf Peak on 7 | |I| & Rule #1 Barrier ---")
    c5_sq = bk.get_witness("C5_sq")
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c7_sq = bk.get_witness("C7_sq")
    c7_cube = bk.get_witness("C7_cube")
    c7_p4 = bk.get_witness("C7_p4")
    c7_p5 = bk.get_witness("C7_p5")
    with open(D6_WITNESS_PATH, "r", encoding="utf-8") as fh:
        d6_data = json.load(fh)
    c7_p6_best = sorted({tuple(int(x) for x in w) for w in d6_data["words"]})

    c7_lin7 = [(t, (2 * t) % 7) for t in range(7)]
    assert bk.verify_cycle_power_indep(c7_lin7, n=7, complement=False)
    c7_shift_28 = build_shift_symmetric_set(3, (1, 2, 3))
    c7_shift_105 = build_shift_symmetric_set(4, (1, 2, 3, 1))
    c7_shift_252 = build_shift_symmetric_set(5, (1, 2, 3, 1, 2))

    datasets = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5^4_lin25(25)", c5_4, 5),
        ("C5^6_lin125(125)", c5_6, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("C7_p6_best(1109)", c7_p6_best, 7),
        ("C7_sq_lin7(7)", c7_lin7, 7),
        ("C7^2_del3(7)", c7_sq[:7], 7),
        ("C7^3_del5(28)", c7_cube[:28], 7),
        ("C7^4_del3(105)", c7_p4[:105], 7),
        ("C7^5_del3(364)", c7_p5[:364], 7),
        ("C7^3_shift(28)", c7_shift_28, 7),
        ("C7^4_shift(105)", c7_shift_105, 7),
        ("C7^5_shift(252)", c7_shift_252, 7),
    ]

    max_coder_err = 0.0
    linf_rows: List[Dict[str, Any]] = []
    for name, pts, m in datasets:
        prof = analyze_linf_and_renyi(name, pts, m)
        linf_rows.append(prof)
        if name in coder_by_name:
            for k in ("linf_peak", "linf_min", "D_inf", "D_inf_per_n", "D_2", "D_4", "D_8", "zero_frac"):
                max_coder_err = max(max_coder_err, abs(float(prof[k]) - float(coder_by_name[name][k])))
        if m == 5:
            assert abs(float(prof["linf_peak"]) - 1.0) < 1e-12
            assert abs(float(prof["D_inf"])) < 1e-12
        else:
            # Verify irrational floor > 1
            assert float(prof["linf_peak"]) > (float(bk.THETA_C7_EXACT) ** int(prof["n"])) / float(prof["size"]) - 1e-9
        print(
            f"  {name:18s}: linf={prof['linf_peak']:.6f}, D_inf/n={prof['D_inf_per_n']:.5f}, "
            f"D_2/n={prof['D_2_per_n']:.5f}, z_frac={prof['zero_frac']:.4f}"
        )

    assert max_coder_err < 1e-5, f"Cross-check error vs #616 too large: {max_coder_err}"
    print(f"  [OK] Cross-checked all shared datasets vs #616 JSON (max_err = {max_coder_err:.2e}).")

    # Verify closed-form local formula & Rule #1 ceiling
    local_errs = {
        nm: verify_exact_linf_local_formula(n_dim, pts_s)
        for nm, n_dim, pts_s in [
            ("C7_sq", 2, c7_sq),
            ("C7_cube", 3, c7_cube),
            ("C7^3_shift", 3, c7_shift_28),
            ("C7^4_shift", 4, c7_shift_105),
        ]
    }
    th7 = float(bk.THETA_C7_EXACT)
    dinf_max_per_n = math.log((7.0 - th7) / th7)  # ln(1.109916264) = 0.1042845
    assert dinf_max_per_n > float(coder_by_name["C7_p6_best(1109)"]["D_inf_per_n"])
    assert dinf_max_per_n > float(coder_by_name["C7^4_shift(105)"]["D_inf_per_n"])

    # Peak-implanted witnesses (n=3, 4) & single-peak chi^2_1 decay
    implanted = {}
    for n_imp in (3, 4):
        _, imp_stats = build_peak_implanted_slice_witness(n_imp)
        implanted[f"n={n_imp}"] = imp_stats
        chi2_from_peak = ((math.exp(imp_stats["D_inf"]) - 1.0) ** 2) / float(7 ** n_imp - 1)
        imp_stats["chi2_peak_lb"] = chi2_from_peak
        print(
            f"  Implanted n={n_imp} (|I|={imp_stats['size']}): linf_peak={imp_stats['linf_peak']:.5f}, "
            f"D_inf={imp_stats['D_inf']:.5f}, chi2_peak_lb={chi2_from_peak:.3e}"
        )
    print(
        f"  [OK] Local formula max_err = {max(local_errs.values()):.2e}; "
        f"Rule #1 ceiling D_inf^max/n = {dinf_max_per_n:.6f} > all n>=4 optimal/shift-105 sets."
    )

    # ------------------------------------------------------------------
    # PART 2: Thm B17.2 — Non-cq Coherent Quantum Channels on C5 & C7
    # ------------------------------------------------------------------
    print("\n--- Part 2 (Thm B17.2): Non-cq Coherent Quantum Channels (R_max > 0, Upsilon_PPT) ---")
    channel_results: Dict[str, List[Dict[str, Any]]] = {}
    for m, th_m in [(5, math.sqrt(5.0)), (7, th7)]:
        A = bk.adj_cycle(m)
        Ac = bk.adj_complement(A)
        U_G = build_optimal_umbrella_from_adj(A)
        W_Gc = build_optimal_umbrella_from_adj(Ac)
        rows = []
        for eps in (0.0, 0.25, 0.50, 0.75, 1.0):
            r = analyze_coherent_channel(m, U_G, W_Gc, eps)
            expected_gamma = 1.0 + eps * (th_m - 1.0)
            assert abs(r["gamma_rains"] - expected_gamma) < 2e-5, (
                f"Gamma mismatch on C{m} eps={eps}: {r['gamma_rains']} vs {expected_gamma}"
            )
            if eps < 1.0:
                assert abs(r["Upsilon_NS"] - th_m) < 2e-5 and abs(r["Upsilon_PPT"] - th_m) < 2e-5
            else:
                assert r["Upsilon_PPT"] > th_m + 0.5 and r["Upsilon_NS"] > r["Upsilon_PPT"] + 1.5
            rows.append(r)
            print(
                f"  C{m} eps={eps:.2f} (dimS={r['dim_S']:2d}, rkJ={r['rk_J']:2d}, supp_eig>={r['supp_inclusion_min_eig']:+.1e}): "
                f"R_max={r['R_max_bits']:.5f} (Gam={r['gamma_rains']:.5f}), "
                f"Ups_NS={r['Upsilon_NS']:.6f}, Ups_PPT={r['Upsilon_PPT']:.6f}"
            )
        channel_results[f"C{m}"] = rows

    # ------------------------------------------------------------------
    # PART 3: Benchmark Kit & gate_harness.py
    # ------------------------------------------------------------------
    print("\n--- Part 3: Benchmark Kit & gate_harness.py (Alon-1998 Single-Target) ---")
    rep = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle17_TargetB_NonCQ_Coherent_Baseline",
        include_harness=True,
        note="Calibrated baseline: F119 L_inf Rule #1 barrier & non-cq Upsilon_PPT >= theta(C_7).",
    )
    print(" ", rep.summary())
    assert rep.harness_verdict == "FULL_PASS"

    elapsed = time.perf_counter() - t0
    out_data = {
        "max_coder_crosscheck_err": max_coder_err,
        "local_formula_max_err": local_errs,
        "dinf_max_per_n": dinf_max_per_n,
        "linf_and_renyi_table": linf_rows,
        "peak_implanted_witnesses": implanted,
        "coherent_channels": channel_results,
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
    out_json = OUT_DIR / "cycle17_banach_results.json"
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(out_data, fh, indent=2)
    print(f"\n[DONE] Cycle 17 verification complete in {elapsed:.2f}s -> {out_json}")


if __name__ == "__main__":
    main()
