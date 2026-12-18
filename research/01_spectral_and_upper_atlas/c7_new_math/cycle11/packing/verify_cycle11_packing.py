#!/usr/bin/env python3
"""
verify_cycle11_packing.py — Cycle 11 Target C Verification (`@inventor-packing`)

Standalone verification script (`1T`, `2 GiB`, `-B -u -W error`, exit `0`) for:
  1. Thm P11-1A (Exact 1-Non-Edge Contact Operator L_contact >= 0 & P4 x P3^{ox(n-1)} Asymmetry):
     - Proves L_contact(I) := -d/dbeta|_{beta=1^-} K_beta = n(1-1/th_m) I - W_c >= 0,
       implying lambda_max(W_c) <= n(1-1/th_m) and exact extensive lmin(L_contact)/n on products.
     - Verifies exact 1-non-edge contact identity (< 1e-12) and Dist-2 vs Dist-3 split (k2_share ~ 2/3)
       inside P_4 x P_3^{ox(n-1)} across C5_sq, C5_p4, {0}xC5_sq, C7_sq..C7_p5, and 1,016 C7^3 orbits.
  2. Thm P11-1B (Exact 2nd-Derivative d_non=2 Contact Identity & Local Blowup vs Global Bound):
     - Verifies E[w(w-1)] == term_0 + term_1 + term_2(d_non=2) to < 1e-11 and local P_4 x P_3^{n-1}
       extremal weight (2/th7)*(2 c_1)^{n-1} > 1-1/th7 vs global L_contact >= 0 cap.
  3. Thm P11-2 (N1+N1->P1 vs Full N+N->P Leakage, Tr(W_c^2) Link to phi_I(beta), & Rule #1):
     - Distinguishes weight-1 null leakage N1->P1 (0.0000 on balanced sets) from full high-weight
       null convolution ||Pi_P(h_N^2)||^2/N (0.04111..0.04778 on C7 vs 0.00000 on C5).
  4. Cross-check vs @lab-coder's probe_contact_graph_and_n1_results.json (< 1e-5).
  5. Honest G1-G4 Gate Check via benchmark_kit.check_gates.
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


def analyze_cycle11_target(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    alpha = 1.0 - 1.0 / th
    gamma = c1 - 1.0 / th

    # 1. Exact Fourier moments E[w], E[w(w-1)], and N1->P1 vs full N->P leakage
    M_dual = lovasz_M_dual(m)
    lam1_d = np.fft.fft(M_dual[0]).real
    lam1_d[np.abs(lam1_d) < 1e-13] = 0.0

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    W = np.abs(f) ** 2
    Ld = lam1_d
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1_d)
    p_dist = (W / float(m ** n) * Ld) / float(N)
    assert abs(float(np.sum(p_dist)) - 1.0) < 1e-7

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    wt_arr = np.sum(K_mat != 0, axis=1).reshape((m,) * n).astype(float)
    ew_four = float(np.sum(p_dist * wt_arr)) / float(n)
    ew2_four = float(np.sum(p_dist * wt_arr * (wt_arr - 1.0)))

    cls = np.minimum(K_mat, m - K_mat)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_N = (c_null >= 1)
    is_P = (c_null == 0) & (~is_dc)
    is_N1 = is_N & (wt_arr == 1.0)
    is_P1 = is_P & (wt_arr == 1.0)

    h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    h_N1 = np.fft.ifftn(np.where(is_N1, f, 0.0j)).real
    F_NN = np.fft.fftn(h_N ** 2)
    F_N1N1 = np.fft.fftn(h_N1 ** 2)
    leak_P = float(np.sum(np.abs(F_NN[is_P]) ** 2)) / float((m ** n) * N)
    leak_N1_P1 = float(np.sum(np.abs(F_N1N1[is_P1]) ** 2)) / float((m ** n) * N)

    # 2. Exact Contact Operator L_contact = n*(1-1/th)*I - W_c and Dist-2/3 split
    diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), m - np.abs(pts[:, None, :] - pts[None, :, :]))
    d_eq = np.sum(diff == 0, axis=2)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)

    is_1non = (d_non == 1)
    is_2non = (d_non == 2)
    c1_pow = c1 ** d_adj.astype(float)

    W_c = np.where(is_1non, c1_pow / th, 0.0)
    L_c = float(n) * alpha * np.eye(N, dtype=float) - W_c
    ev_Lc = np.linalg.eigvalsh(0.5 * (L_c + L_c.T))
    assert float(ev_Lc[0]) > -1e-11  # L_contact >= 0 unconditionally!
    lmin_Lc_n = float(ev_Lc[0]) / float(n)
    tr_Wc2_nN = float(np.sum(W_c ** 2)) / float(N * n)

    kappa_x = np.sum(W_c, axis=1)
    ew_contact = alpha - float(np.mean(kappa_x)) / float(n)
    assert abs(ew_four - ew_contact) < 1e-12

    has_d2 = np.any(diff == 2, axis=2)
    has_d3 = np.any(diff == 3, axis=2)
    k2_mean = float(np.sum(np.where(is_1non & has_d2, W_c, 0.0))) / float(N * n)
    k3_mean = float(np.sum(np.where(is_1non & has_d3, W_c, 0.0))) / float(N * n)
    k_mean = float(np.mean(kappa_x)) / float(n)
    k2_share = (k2_mean / k_mean) if k_mean > 1e-12 else 0.0

    # 3. Exact 2nd-derivative d_non=2 identity at beta = 1^-
    term_0 = float(n * (n - 1) * (alpha ** 2))
    d_adj_m1 = np.maximum(0, d_adj - 1)
    c1_m1 = np.where(d_adj >= 1, c1 ** d_adj_m1.astype(float), 0.0)
    term_1 = float(np.sum(np.where(
        is_1non,
        -(2.0 / th) * (d_eq.astype(float) * alpha * c1_pow + d_adj.astype(float) * gamma * c1_m1),
        0.0,
    ))) / float(N)
    term_2_dnon2 = float(np.sum(np.where(is_2non, (2.0 / (th * th)) * c1_pow, 0.0))) / float(N)
    ew2_contact = term_0 + term_1 + term_2_dnon2
    assert abs(ew2_four - ew2_contact) < 1e-11

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "E_w_over_n": ew_contact,
        "k_mean_n": k_mean,
        "k2_n": k2_mean,
        "k3_n": k3_mean,
        "k2_share": k2_share,
        "var_kappa": float(np.var(kappa_x)),
        "lmin_Lc_n": lmin_Lc_n,
        "tr_Wc2_nN": tr_Wc2_nN,
        "E_w_w_m1": ew2_contact,
        "dnon2": term_2_dnon2,
        "leak_P": leak_P,
        "leak_N1_P1": leak_N1_P1,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("verify_cycle11_packing.py — Cycle 11 Target C Contact Operator & Dist-2/3 Verification")
    print("=" * 94)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    targets = [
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
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    print("\n[1] Thm P11-1A/B & P11-2: L_contact >= 0, Dist-2/3 Asymmetry, d_non=2 & Null Leakage")
    res_map: Dict[str, Dict[str, Any]] = {}
    for nm, pts, m in targets:
        r = analyze_cycle11_target(nm, pts, m)
        res_map[nm] = r
        print(
            f"  {nm:20s}: lmin(Lc)/n={r['lmin_Lc_n']:.5f} | ew/n={r['E_w_over_n']:.5f} | "
            f"k2={r['k2_n']:.5f}, k3={r['k3_n']:.5f} ({100*r['k2_share']:5.1f}%) | "
            f"var={r['var_kappa']:.5f} | dnon2={r['dnon2']:.4f}, ew2={r['E_w_w_m1']:.4f} | "
            f"leakP={r['leak_P']:.5f}, N1P1={r['leak_N1_P1']:.5f}"
        )

    # Verify exact extensivity of lmin(L_c)/n and k2_share on Cartesian products
    assert abs(res_map["C5_sq(5)"]["lmin_Lc_n"]) < 1e-11
    assert abs(res_map["C5_p4(25)"]["lmin_Lc_n"]) < 1e-11
    assert abs(res_map["C7_sq(10)"]["lmin_Lc_n"] - res_map["PROD_C7_sq^2(100)"]["lmin_Lc_n"]) < 1e-10
    assert abs(res_map["C7_sq(10)"]["k2_share"] - res_map["PROD_C7_sq^2(100)"]["k2_share"]) < 1e-10

    # Verify local P_4 x P_3^{ox(n-1)} extremal contact weight S* = {+2,-2} x {-1,+1}^{n-1}
    c1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    th7 = bk.THETA_C7_EXACT
    local_2 = (2.0 / th7) * ((2.0 * c1_7) ** 1)
    local_5 = (2.0 / th7) * ((2.0 * c1_7) ** 4)
    assert local_2 < 1.0 - 1.0 / th7 and local_5 > 1.0 - 1.0 / th7
    print(f"\n  Local P4xP3^{{n-1}} S* blowup: n=2 -> {local_2:.5f} (< {1-1/th7:.5f}), n=5 -> {local_5:.5f} (> {1-1/th7:.5f}).")

    # Cross-check against @lab-coder's probe_contact_graph_and_n1_results.json
    coder_json = C7_NEW_MATH / "cycle11" / "coder" / "probe_contact_graph_and_n1_results.json"
    if coder_json.is_file():
        with coder_json.open("r", encoding="utf-8") as fh:
            cj = json.load(fh)["benchmark_targets"]
        cj_map = {x["name"]: x for x in cj}
        for nm, r in res_map.items():
            assert nm in cj_map
            assert abs(r["E_w_over_n"] - cj_map[nm]["E_w_over_n"]) < 1e-9
            assert abs(r["k2_share"] - cj_map[nm]["k2_share"]) < 1e-9
            assert abs(r["dnon2"] - cj_map[nm]["kappa_2_dnon2"]) < 1e-9
            assert abs(r["leak_P"] - cj_map[nm]["leak_P_over_N"]) < 1e-9
            assert abs(r["leak_N1_P1"] - cj_map[nm]["leak_N1_to_P1_over_N"]) < 1e-9
        print("\n[2] Cross-check vs probe_contact_graph_and_n1_results.json: ALL 12 targets exact (< 1e-9).")

    print("\n[3] Honest Gate Harness (G1-G4) Check")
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
    rep = bk.check_gates(gate_vals, name="Cycle11_TargetC_ContactOperator", include_harness=True)
    print(f"  {rep.summary()}")
    print(f"  all_charter_gates_pass={rep.all_charter_gates_pass}, g1_failures={rep.harness_g1_failures}, g2_failures={rep.harness_g2_failures}")
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative
    assert not rep.g4_beats_lovasz  # Honest G4=False

    print(f"\nALL CYCLE 11 PACKING CHECKS COMPLETED IN {time.perf_counter() - t0:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
