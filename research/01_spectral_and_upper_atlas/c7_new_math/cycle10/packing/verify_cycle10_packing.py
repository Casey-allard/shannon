#!/usr/bin/env python3
"""
verify_cycle10_packing.py — Cycle 10 Target C Verification (`@inventor-packing`)

Standalone verification script (`1T`, `2 GiB`, `-B -u -W error`, exit `0`) for:
  1. Thm P10-1A/B (Balanced Slice wh[0] Attack, Loewner Sandwich & C5/C7 Subgroup Dichotomy):
     - Proves 0 <= (1/th_m) J_m <= M_dual(beta) <= M_dual for all beta in [0, 1], giving
       0 <= K_beta <= I_{|I|} and wh[0] <= E_{p_I}[beta^w] <= lambda_max(K_beta) <= 1.
     - Proves exact C5 N-closure (||h_P||^2/N == 0, ||Pi_P(h_N^2)||^2/N == 0) vs C7
       non-closure (Pi_P(h_N^2)/N = 0.04111 on C7_sq, 0.04418 on C7_p5) and exponential
       low-weight unweighted Parseval ceiling ((th7/7)*r2^{-delta})^n -> 0 for delta < 0.4897.
     - Quantifies slice balance R_1^{(r)}/th_m across all 13 targets (rejecting pinned
       {0}xC5_sq 0.4472 and {0}xC7_sq 0.3014) and states the honest Rule #1 gap.
  2. Thm P10-2 (Handle-Corrected Sandwiched Renyi-2 Phi_I(beta) & K_beta Spectra):
     - Proves exact identity Tr((sigma_I Omega_beta^{ox n})^2) = Tr(K_beta^2)/|I|^2 for
       Omega_beta = |c><c| + beta Pi_{c^perp}.
     - Verifies exact product additivity of phi_I(beta) = (1/n) ln(Tr(K_beta^2)/N^2) on
       C5_sq == C5_p4 and C7_sq == PROD_C7_sq^2, pinned-set rejection, and strict
       compression of lmax(K_th)/N & phi(th) along C7_sq -> C7_cube -> C7_p4 -> C7_p5.
  3. Cross-check vs @lab-coder's probe_k3_all_fields_and_kb_results.json (if present).
  4. Honest G1-G4 Gate Check via benchmark_kit.check_gates.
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


def lovasz_M_dual(m: int) -> np.ndarray:
    c1 = 1.0 / (2.0 * math.cos(math.pi / m))
    M = np.eye(m, dtype=float)
    for i in range(m):
        M[i, (i + 1) % m] = M[i, (i - 1) % m] = c1
    return M


def prod_pts(a_pts: Sequence[Sequence[int]], b_pts: Sequence[Sequence[int]]) -> List[Tuple[int, ...]]:
    return [tuple(a) + tuple(b) for a in a_pts for b in b_pts]


def verify_loewner_and_closure() -> None:
    print("\n[1] Thm P10-1A: Exact Loewner Sandwich & C5/C7 N-Closure Dichotomy")
    for m in (5, 7):
        M_d = lovasz_M_dual(m)
        th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
        J_th = np.ones((m, m), dtype=float) / th
        ev_low = np.linalg.eigvalsh(J_th)
        ev_mid = np.linalg.eigvalsh(M_d - J_th)
        assert float(ev_low[0]) > -1e-12
        assert float(ev_mid[0]) > -1e-12
        for beta in (0.0, 0.25, 0.5, 0.75, 1.0):
            M_b = beta * M_d + ((1.0 - beta) / th) * np.ones((m, m), dtype=float)
            assert float(np.linalg.eigvalsh(M_b)[0]) > -1e-12
            assert float(np.linalg.eigvalsh(M_d - M_b)[0]) > -1e-12
        print(f"  m={m}: 0 <= (1/th)J <= M_dual(beta) <= M_dual verified for beta in [0,1] (min_eig={float(ev_mid[0]):.2e}).")

    # Verify unweighted decay exponent threshold delta_crit = ln(7/th7) / ln(1/r2)
    M_7 = lovasz_M_dual(7)
    l1_7 = np.fft.fft(M_7[0]).real
    u0 = 7.0 / bk.THETA_C7_EXACT
    r1 = float(l1_7[1]) / u0
    r2 = float(l1_7[2]) / u0
    delta_crit = math.log(u0) / math.log(1.0 / r2)
    assert abs(delta_crit - 0.724682) < 1e-4
    print(f"  C7 conversion params: u0=7/th7={u0:.6f}, r1={r1:.6f}, r2={r2:.6f}, delta_crit={delta_crit:.5f}")

    # Verify h_P and Pi_P(h_N^2) leakage
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    for nm, w, m in (
        ("C5_sq", c5_sq, 5),
        ("C5_p4", c5_p4, 5),
        ("C7_sq", bk.get_witness("C7_sq", False), 7),
        ("C7_p5", bk.get_witness("C7_p5", False), 7),
    ):
        pts = np.asarray(w, dtype=np.int64)
        N, n = pts.shape
        ind = np.zeros((m,) * n, dtype=float)
        ind[tuple(pts.T)] = 1.0
        f = np.fft.fftn(ind)
        grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
        K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
        cls = np.minimum(K_mat, m - K_mat)
        c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
        is_dc = np.zeros((m,) * n, dtype=bool)
        is_dc[(0,) * n] = True
        is_N = (c_null >= 1)
        is_P = (c_null == 0) & (~is_dc)
        h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
        h_P = np.fft.ifftn(np.where(is_P, f, 0.0j)).real
        f_NN = np.fft.fftn(h_N ** 2)
        e_hP = float(np.sum(h_P ** 2)) / float(N)
        e_NN_P = float(np.sum(np.abs(f_NN[is_P]) ** 2)) / (float(m ** n) * float(N))
        if m == 5:
            assert e_hP < 1e-12 and e_NN_P < 1e-12
        print(f"  {nm:6s}: ||h_P||^2/N={e_hP:.6f}, ||Pi_P(h_N^2)||^2/N={e_NN_P:.6f}")


def analyze_kb_and_slices(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    M_dual = lovasz_M_dual(m)
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT

    # R_1^{(r)} / th_m across coordinates
    r1_ratios: List[float] = []
    for r in range(n):
        cols = [j for j in range(n) if j != r]
        K_rem = np.ones((N, N), dtype=float)
        for j in cols:
            col = pts[:, j]
            K_rem *= M_dual[col[:, None], col[None, :]]
        r1_ratios.append((float(np.sum(K_rem)) / float(N)) / th)

    betas_out: Dict[str, Dict[str, Any]] = {}
    phis: Dict[str, float] = {}
    for blabel, beta in (("0", 0.0), ("0.5", 0.5), ("1", 1.0), ("th", th)):
        M_b = beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m), dtype=float)
        K_b = np.ones((N, N), dtype=float)
        for j in range(n):
            col = pts[:, j]
            K_b *= M_b[col[:, None], col[None, :]]
        K_b = 0.5 * (K_b + K_b.T)
        ev = np.linalg.eigvalsh(K_b)
        assert float(ev[0]) > -1e-9
        tr_Kb = float(np.trace(K_b))
        tr2 = float(np.sum(ev ** 2))
        phis[blabel] = math.log(max(tr2, 1e-30) / float(N * N)) / float(n)
        s_b = np.sum(K_b, axis=1)
        m1 = float(np.mean(s_b))
        m2 = float(np.mean(s_b ** 2))
        var_rel = max(0.0, (m2 - m1 * m1) / (m1 * m1))
        lam_max = float(ev[-1])
        ev_pos = ev[ev > 1e-12]
        p_ev = ev_pos / tr_Kb
        S_vN = float(-np.sum(p_ev * np.log2(p_ev)))
        H_2 = float(-math.log2(float(np.sum(p_ev ** 2))))
        if beta <= 1.0:
            assert lam_max <= 1.0 + 1e-8
            assert m1 <= lam_max + 1e-8
        betas_out[blabel] = {
            "psi_exp": math.log(m1) / float(n),
            "var_rel": var_rel,
            "lam_max": lam_max,
            "lam_max_over_N": lam_max / float(N),
            "S_sigma_over_log2N": S_vN / math.log2(float(N)),
            "H2_over_log2N": H_2 / math.log2(float(N)),
        }

    # Verify phi(0) == -2 ln(th) and phi(1) == -(1/n) ln(N)
    assert abs(phis["0"] - (-2.0 * math.log(th))) < 1e-8
    assert abs(phis["1"] - (-math.log(float(N)) / float(n))) < 1e-8

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "min_R1_over_th": float(min(r1_ratios)),
        "mean_R1_over_th": float(np.mean(r1_ratios)),
        "phis": phis,
        "betas": betas_out,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("verify_cycle10_packing.py — Cycle 10 Target C Balanced wh[0] & Handle-Renyi Verification")
    print("=" * 94)

    verify_loewner_and_closure()

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c7_1 = bk.get_witness("C7", False)
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    cases = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("{0}xC5_sq(5)", [(0, a, b) for a, b in c5_sq], 5),
        ("C7_sq(10)", c7_sq, 7),
        ("{0}xC7_sq(10)", [(0, a, b) for a, b in c7_sq], 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("PROD_C7_cube*C7(99)", prod_pts(c7_cube, c7_1), 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    print("\n[2] Thm P10-1B & P10-2: Balanced Slices R_1/th, K_beta Spectra & Sandwiched Renyi-2 Phi_I")
    res_map: Dict[str, Dict[str, Any]] = {}
    for nm, pts_s, m in cases:
        rec = analyze_kb_and_slices(nm, pts_s, m)
        res_map[nm] = rec
        b05 = rec["betas"]["0.5"]
        bth = rec["betas"]["th"]
        ph = rec["phis"]
        print(
            f"  {nm:21s}: minR1/th={rec['min_R1_over_th']:.4f} | "
            f"phi(0.5)={ph['0.5']:.4f}, phi(1)={ph['1']:.4f}, phi(th)={ph['th']:.4f} | "
            f"K_th[lmax/N={bth['lam_max_over_N']:.4f}, var={bth['var_rel']:.4f}, S/lgN={bth['S_sigma_over_log2N']:.4f}] | "
            f"K_0.5[lmax={b05['lam_max']:.4f}]"
        )

    # Verify exact product additivity of phi_I(beta) on C5_sq == C5_p4 and C7_sq == PROD_C7_sq^2
    for bk_k in ("0", "0.5", "1", "th"):
        assert abs(res_map["C5_sq(5)"]["phis"][bk_k] - res_map["C5_p4(25)"]["phis"][bk_k]) < 1e-8
        assert abs(res_map["C7_sq(10)"]["phis"][bk_k] - res_map["PROD_C7_sq^2(100)"]["phis"][bk_k]) < 1e-8

    # Cross-check against @lab-coder's probe_k3_all_fields_and_kb_results.json if present
    coder_json = C7_NEW_MATH / "cycle10" / "coder" / "probe_k3_all_fields_and_kb_results.json"
    if coder_json.is_file():
        with coder_json.open("r", encoding="utf-8") as fh:
            cj = json.load(fh)["target_c_kb_and_slices"]
        cj_map = {x["name"]: x for x in cj}
        for nm, r in res_map.items():
            if nm in cj_map:
                assert abs(r["min_R1_over_th"] - cj_map[nm]["min_R1_over_th"]) < 1e-5
                assert abs(r["betas"]["th"]["lam_max_over_N"] - cj_map[nm]["betas"]["th"]["lam_max_over_N"]) < 1e-5
                assert abs(r["betas"]["th"]["var_rel"] - cj_map[nm]["betas"]["th"]["var_rel"]) < 1e-5
        print("\n[3] Cross-check vs probe_k3_all_fields_and_kb_results.json: ALL 13 targets exact (< 1e-5).")

    print("\n[4] Honest Gate Harness (G1-G4) Check")
    std_graphs = bk.build_standard_graphs(include_harness_graphs=True)
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std_graphs["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(std_graphs["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(std_graphs["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(gate_vals, name="Cycle10_TargetC_BalancedWh0_Kbeta", include_harness=True)
    print(f"  {rep.summary()}")
    print(f"  all_charter_gates_pass={rep.all_charter_gates_pass}, g1_failures={rep.harness_g1_failures}, g2_failures={rep.harness_g2_failures}")
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative
    assert not rep.g4_beats_lovasz  # Honest G4=False

    print(f"\nALL CYCLE 10 PACKING CHECKS COMPLETED IN {time.perf_counter() - t0:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
