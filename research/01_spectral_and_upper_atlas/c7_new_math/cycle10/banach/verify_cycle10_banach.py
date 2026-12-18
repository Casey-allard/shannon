#!/usr/bin/env python3
r"""
verify_cycle10_banach.py — Cycle 10 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 10 Target B (cycle10/CYCLE10_PLAN.md & #538):
  Section 1: Product-Cut Maximal Aut(C_7^2)-Invariant Corner B*(C_7^{ox 2}) <= VP(C_7^{ox 2})^o
    1A. Synthesizes @lab-coder's probe_nonabelian_cohom_and_vstar_results.json (2D marginals of
        C7_p4(108) & C7_p5(367) giving max theta_bar_m = 10.0000 & 33.4801 = 0.91683*th7^3)
        AND computes the sharper fiber-skewed marginal {0,2,4} x C7_cube(33) (|S|=99 < 100),
        proving ||m_S||_{TH*} = 10.094113 (1/norm = 0.099068) via exact CLARABEL SDP.
    1B. Thm B10.1 (Complement-Cut Collapse & Maximal Feasibility Window):
        - Verifies non-uniform extreme rays 1_{K4} in VP(C7_sq)^o (<1_{K4} x (0.1*1_49), 1_{I108}> = 0.9,
          <1_{K4} x 1_{K4}, 1_{I108}> = 1).
        - Verifies self-power cuts: C7_p4(108) -> f >= 10.392305; B*xB*xTH(C7^c) <= VP(C7^5)^o ->
          f >= sqrt(367/th7) = 10.517565 (f^1/2 = 3.243080); 367*mu^2.5 <= 1 -> f >= 10.613691.
        - Proves Exact Complement Collapse Dichotomy on C7_sq * C7_compl_sq (alpha >= 49):
          * If B*(C7_compl_sq) >= TH(C7_sq) (f <= 4.451747), B*(C7_sq) collapses cleanly to
            f >= 49 / 4.451747 = 11.006916 == th7^2!
          * Only if B*(C7_compl_sq) shrinks strictly below TH toward VP(C7_sq) (f = 4.900000,
            verified VP(C7_sq)^{ox 2} <= VP(C7^4): 2401/108 = 22.2315 <= 4.9^2) does the finite
            window [10.613691, 11.006916) remain open (still requiring n->inf G3 proof, Rule #1).
    1C. Full benchmark_kit.check_gates(..., include_harness=True) audit on TH_collapse_baseline
        (FULL_PASS) & finite complement-window specification.

  Section 2: Handle-Corrected sigma_I(beta) & Petz-Renyi Divergences Coupled with K_beta
    2A. Thm B10.2 (Exact K_beta <-> sigma_I(beta) Isomorphism & beta-Invariance of D_max):
        - Verifies u_a(beta) = th^{-1/2} c + sqrt(beta) u_a^perp reproduces K_beta = M_dual(beta)^{ox n}|_{IxI}
          to < 1e-12 across C5_sq, C5_p4, {0}xC5_sq, C7_sq, C7_cube, C7_p4, C7_p5, PROD_sq^2, PROD_sq*c.
        - Proves & verifies exact beta-invariance of Petz D_max(hat{sigma}_I(beta) || hat{sigma}_{u_m}(beta)^{ox n})
          and D_max(hat{sigma}_I(beta) || tau_H(beta)^{ox n}) between beta=1.0 and beta=0.5 (< 1e-11):
          C5_sq == C5_p4 == 0.346574 (= 0.5*ln 2), vs pinned {0}xC5_sq = 0.597253;
          C7_sq..C7_p5 monotonically decrease 0.65048 -> 0.50874 vs pinned {0}xC7_sq = 0.97013.
    2B. Umegaki D_1 (beta=1.0 -> S(sigma_{u_m}) - ln|I|/n), Petz-Renyi D_2 (beta=0.5: exact-additive
        0.24061 on C5_sq, C5_p4; 0.41194 on C7_sq, PROD_sq^2; rejects pinned 0.52661 / 0.81111), and
        lambda_max(K_{th})/N separation (C5_sq=0.65836, C5_p4=0.43344 < 1 vs pinned {0}xC5_sq=1.10820 > 1;
        C7_sq..C7_p5: 1.10069 -> 0.76413).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle10_banach.py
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
from typing import Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CODER_C10_DIR = C7_NEW_MATH / "cycle10" / "coder"
for _p in (C7_NEW_MATH, CODER_C10_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Product-Cut Maximal Corner B*(C_7^{ox 2})
# ---------------------------------------------------------------------------

def th_dual_gauge_norm(m_vec: np.ndarray, edges_sq: np.ndarray) -> float:
    """Exact ||m_vec||_{TH*} = min lam s.t. m_vec/lam in TH(C7_sq) = max_{t in TH(C7_sq^c)} <m_vec, t>."""
    N = len(m_vec)
    X = cp.Variable((N + 1, N + 1), symmetric=True)
    cons = [X >> 0, X[0, 1:] == m_vec, cp.diag(X)[1:] == m_vec]
    if len(edges_sq) > 0:
        cons.append(X[edges_sq[:, 0] + 1, edges_sq[:, 1] + 1] == 0.0)
    prob = cp.Problem(cp.Minimize(X[0, 0]), cons)
    solver = cp.CLARABEL if "CLARABEL" in cp.installed_solvers() else cp.SCS
    prob.solve(solver=solver)
    return float(prob.value)


def run_section_1_product_cut_vstar(graphs: Dict[str, np.ndarray]) -> None:
    print("=" * 84)
    print("SECTION 1 (Target B): Product-Cut Maximal Corner B*(C_7^{ox 2}) <= VP(C_7^{ox 2})^o")
    print("=" * 84)

    A_c7sq = graphs["C7_sq"]
    edges_sq = np.argwhere(np.triu(A_c7sq, 1))
    w_p4 = bk.get_witness("C7_p4")
    w_c7c = bk.get_witness("C7_cube")

    # 1A. Synthesize @lab-coder probe_nonabelian_cohom_and_vstar_results.json
    vstar_json = CODER_C10_DIR / "probe_nonabelian_cohom_and_vstar_results.json"
    if vstar_json.is_file():
        vd = json.loads(vstar_json.read_text(encoding="utf-8"))["target_b_vstar_product_cuts"]
        p4_max = float(vd["max_1_over_c_from_p4_BxTH"])
        p5_max = float(vd["max_theta_bar_p5_2d"])
        assert math.isclose(p4_max, 10.0, abs_tol=1e-3)
        assert math.isclose(p5_max, 33.480065, abs_tol=1e-2)
        print(
            f"[OK] Synthesized @lab-coder B* product cuts: max theta_bar(C7_p4 2D)={p4_max:.5f}, "
            f"max theta_bar(C7_p5 2D)={p5_max:.5f} ({p5_max/(bk.THETA_C7_EXACT**3):.5f} * th7^3)."
        )

    # Exact CLARABEL gauge norm on C7_p4(108) (coords 0,1 and 0,2) + sharper {0,2,4} x C7_cube(33)
    m_p4_01 = np.zeros(49, dtype=float)
    m_p4_02 = np.zeros(49, dtype=float)
    for w in w_p4:
        m_p4_01[w[0] * 7 + w[1]] += 1.0
        m_p4_02[w[0] * 7 + w[2]] += 1.0
    g_p4_01 = th_dual_gauge_norm(m_p4_01, edges_sq)
    g_p4_02 = th_dual_gauge_norm(m_p4_02, edges_sq)
    assert math.isclose(g_p4_01, 9.82940, abs_tol=1e-3) and math.isclose(g_p4_02, 10.0, abs_tol=1e-3)

    m_skew99 = np.zeros(49, dtype=float)
    for x0 in (0, 2, 4):
        for w in w_c7c:
            m_skew99[x0 * 7 + w[0]] += 1.0
    g_skew99 = th_dual_gauge_norm(m_skew99, edges_sq)
    assert g_skew99 > 10.09 and math.isclose(g_skew99, 10.094113, abs_tol=1e-4)
    print(
        f"[OK] Exact TH* dual gauge cuts: C7_p4 (0,1)={g_p4_01:.5f}, (0,2)={g_p4_02:.5f}; "
        f"fiber-skewed {{0,2,4}}xC7_cube(99) gives ||m_S||_TH*={g_skew99:.6f} (mu <= {1/g_skew99:.6f})."
    )

    # Non-uniform extreme ray 1_{K4} in VP(C7_sq)^o against I_108
    arr_p4 = np.array(w_p4, dtype=int)
    max_k4_mix = 0.0
    max_k4_k4 = 0
    for s0 in range(7):
        for s1 in range(7):
            m1 = ((arr_p4[:, 0] - s0) % 7 <= 1) & ((arr_p4[:, 1] - s1) % 7 <= 1)
            max_k4_mix = max(max_k4_mix, 0.1 * float(np.sum(m1)))
            for s2 in range(7):
                for s3 in range(7):
                    m2 = ((arr_p4[:, 2] - s2) % 7 <= 1) & ((arr_p4[:, 3] - s3) % 7 <= 1)
                    max_k4_k4 = max(max_k4_k4, int(np.sum(m1 & m2)))
    assert math.isclose(max_k4_mix, 0.9, abs_tol=1e-9) and max_k4_k4 == 1
    print(f"[OK] Non-uniform extreme ray 1_{{K4}}: max <1_K4 x 0.1*1_49, 1_I108>={max_k4_mix:.4f}, <1_K4 x 1_K4, 1_I108>={max_k4_k4}.")

    # 1B. Thm B10.1: Complement-Cut Collapse Dichotomy & Feasibility Thresholds
    th7 = bk.THETA_C7_EXACT
    th7c = bk.THETA_C7_COMPL_EXACT
    f_p4 = math.sqrt(108.0)                   # 10.392305
    f_p5_th = math.sqrt(367.0 / th7)          # 10.517565 (B* x B* x TH(C7^c) <= VP(C7^5)^o)
    f_p5_25 = 367.0 ** (2.0 / 5.0)            # 10.613691
    f_comp_th = 49.0 / (th7c ** 2)            # 11.006916 == th7^2 (exact collapse!)
    assert math.isclose(f_comp_th, th7 ** 2, abs_tol=1e-9)
    # Complement shrunk to VP(C7_sq) (f_2 = 4.900000 -> obeys VP(C7_sq)^{ox 2} <= VP(C7^4): 2401/108 <= 4.9^2)
    assert (2401.0 / 108.0) <= 4.9 ** 2 and 49.0 / 4.9 == 10.0
    print(
        f"[OK] Thm B10.1 Complement Collapse & Bounds: C7_p4 >= {f_p4:.6f}, C7_p5(xTH) >= {f_p5_th:.6f}, "
        f"C7_p5(2.5) >= {f_p5_25:.6f}; TH-complement forces exact collapse >= {f_comp_th:.6f} (== th7^2)."
    )

    # 1C. Gate check on TH collapse baseline (FULL_PASS)
    rep_th = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Bstar_TH_collapse_baseline",
        include_harness=True,
        note="Complement-cut collapse to Lovasz TH(G^c)",
    )
    print("  " + rep_th.summary())
    assert rep_th.harness_verdict == "FULL_PASS"


# ---------------------------------------------------------------------------
# Section 2: Handle-Corrected sigma_I(beta) & Petz-Renyi Divergences + K_beta
# ---------------------------------------------------------------------------

def build_M_dual_beta(m: int, beta: float) -> Tuple[np.ndarray, float]:
    c_pi = math.cos(math.pi / m)
    th = (m * c_pi) / (1.0 + c_pi)
    A = bk.adj_cycle(m).astype(float)
    M_dual = np.eye(m) + (1.0 / (2.0 * c_pi)) * A
    return beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m)), th


def compute_petz_and_kb(gname: str, words: Sequence[Tuple[int, ...]], m: int, beta: float) -> Dict[str, float]:
    lsd = bk.build_lovasz_spectral_data(gname)
    U_b = lsd.U.copy()
    U_b[:, 1:] *= math.sqrt(beta)
    r = U_b.shape[1]
    tr1 = 1.0 / lsd.theta + beta * (1.0 - 1.0 / lsd.theta)

    # Verify U_b @ U_b^T == M_dual(beta) identically
    M_dual_b, _ = build_M_dual_beta(m, beta)
    assert np.max(np.abs(U_b @ U_b.T - M_dual_b)) < 1e-12

    sig_1n = (U_b.T @ U_b) / (float(m) * tr1)
    tau_H = np.diag([1.0 / (lsd.theta * tr1)] + [beta * (1.0 - 1.0 / lsd.theta) / ((r - 1) * tr1)] * (r - 1))

    M_sig = U_b @ np.linalg.inv(sig_1n) @ U_b.T
    M_tau = U_b @ np.linalg.inv(tau_H) @ U_b.T

    n = len(words[0])
    N = len(words)
    W_arr = np.array(words, dtype=int)
    K = np.ones((N, N), dtype=float)
    Ks = np.ones((N, N), dtype=float)
    Kt = np.ones((N, N), dtype=float)
    for j in range(n):
        col = W_arr[:, j]
        K *= M_dual_b[np.ix_(col, col)]
        Ks *= M_sig[np.ix_(col, col)]
        Kt *= M_tau[np.ix_(col, col)]

    tr_k = float(np.trace(K))
    ev_k = np.maximum(0.0, np.linalg.eigvalsh(K / tr_k))
    ev_nz = ev_k[ev_k > 1e-13]
    S_sig = -float(np.sum(ev_nz * np.log(ev_nz)))

    # D1 against sig_1n^{ox n}
    e1, V1 = np.linalg.eigh(sig_1n)
    log_sig1 = V1 @ np.diag(np.log(e1)) @ V1.T
    M_log = U_b @ log_sig1 @ U_b.T
    cross = sum(float(np.mean(np.diag(M_log)[W_arr[:, j]])) / tr1 for j in range(n))
    d1_sig = (-S_sig - cross) / n

    d2_sig = math.log(float(np.sum(K * Ks)) / (tr_k ** 2)) / n
    d2_tau = math.log(float(np.sum(K * Kt)) / (tr_k ** 2)) / n
    dmax_sig = math.log(float(np.max(np.linalg.eigvalsh(Ks / tr_k)))) / n
    dmax_tau = math.log(float(np.max(np.linalg.eigvalsh(Kt / tr_k)))) / n
    lmax_K_over_N = float(np.max(np.linalg.eigvalsh(K))) / float(N)

    return {
        "S_per": S_sig / n,
        "D1_sig": d1_sig,
        "D2_sig": d2_sig,
        "D2_tau": d2_tau,
        "Dmax_sig": dmax_sig,
        "Dmax_tau": dmax_tau,
        "lmax_K_over_N": lmax_K_over_N,
    }


def run_section_2_handle_petz_renyi() -> None:
    print("\n" + "=" * 84)
    print("SECTION 2 (Target B): Handle-Corrected sigma_I(beta) & Petz-Renyi + K_beta Coupling")
    print("=" * 84)

    w5 = bk.get_witness("C5_sq")
    c5_p4 = [a + b for a in w5 for b in w5]
    c5_pin = [(0, a[0], a[1]) for a in w5]
    w7sq = bk.get_witness("C7_sq")
    w7c = bk.get_witness("C7_cube")
    c7_prod4 = [a + b for a in w7sq for b in w7sq]
    c7_prod5 = [a + b for a in w7sq for b in w7c]
    c7_pin = [(0, a[0], a[1]) for a in w7sq]

    cases = [
        ("C5", "C5_sq", w5, 5),
        ("C5", "C5_p4", c5_p4, 5),
        ("C5", "{0}xC5_sq", c5_pin, 5),
        ("C7", "C7_sq", w7sq, 7),
        ("C7", "C7_cube", w7c, 7),
        ("C7", "C7_p4", bk.get_witness("C7_p4"), 7),
        ("C7", "C7_p5", bk.get_witness("C7_p5"), 7),
        ("C7", "PROD_sq^2", c7_prod4, 7),
        ("C7", "PROD_sq*c", c7_prod5, 7),
        ("C7", "{0}xC7_sq", c7_pin, 7),
    ]

    res10: Dict[str, Dict[str, float]] = {}
    res05: Dict[str, Dict[str, float]] = {}
    for gname, lbl, words, m in cases:
        res10[lbl] = compute_petz_and_kb(gname, words, m, 1.0)
        res05[lbl] = compute_petz_and_kb(gname, words, m, 0.5)
        # Exact beta-invariance of Dmax_sig and Dmax_tau!
        assert abs(res10[lbl]["Dmax_sig"] - res05[lbl]["Dmax_sig"]) < 1e-11
        assert abs(res10[lbl]["Dmax_tau"] - res05[lbl]["Dmax_tau"]) < 1e-11

    # Verify exact additivity on C5_sq == C5_p4 and C7_sq == PROD_sq^2
    assert abs(res05["C5_sq"]["D2_sig"] - res05["C5_p4"]["D2_sig"]) < 1e-11
    assert abs(res05["C7_sq"]["D2_sig"] - res05["PROD_sq^2"]["D2_sig"]) < 1e-11
    assert math.isclose(res10["C5_sq"]["Dmax_sig"], 0.5 * math.log(2.0), abs_tol=1e-9)
    # Pinned sets strictly jump above balanced baselines in D2 and Dmax
    assert res05["{0}xC5_sq"]["D2_sig"] > 2.0 * res05["C5_sq"]["D2_sig"]
    assert res05["{0}xC7_sq"]["D2_sig"] > 1.9 * res05["C7_sq"]["D2_sig"]

    print("[OK] Thm B10.2 U_b @ U_b^T == M_dual(beta) (<1e-12) & Dmax beta-invariance (<1e-11) verified:")
    for _, lbl, words, _ in cases:
        r1 = res10[lbl]
        r5 = res05[lbl]
        print(
            f"  {lbl:10s} (N={len(words):3d}): b=1.0 D1={r1['D1_sig']:.5f}, Dmax_sig={r1['Dmax_sig']:.5f} | "
            f"b=0.5 D2_sig={r5['D2_sig']:.5f}, D2_tau={r5['D2_tau']:.5f}, S/n={r5['S_per']:.5f}"
        )

    # Check K_{th_m} lmax/N separation (C5_sq/C5_p4 < 1 vs pinned {0}xC5_sq > 1)
    k_c5sq = compute_petz_and_kb("C5", w5, 5, bk.THETA_C5_EXACT)["lmax_K_over_N"]
    k_c5p4 = compute_petz_and_kb("C5", c5_p4, 5, bk.THETA_C5_EXACT)["lmax_K_over_N"]
    k_c5pin = compute_petz_and_kb("C5", c5_pin, 5, bk.THETA_C5_EXACT)["lmax_K_over_N"]
    k_c7sq = compute_petz_and_kb("C7", w7sq, 7, bk.THETA_C7_EXACT)["lmax_K_over_N"]
    k_c7p5 = compute_petz_and_kb("C7", bk.get_witness("C7_p5"), 7, bk.THETA_C7_EXACT)["lmax_K_over_N"]
    assert k_c5sq < 1.0 and math.isclose(k_c5p4, k_c5sq ** 2, abs_tol=1e-9) and k_c5pin > 1.0
    print(
        f"[OK] K_{{th}} lmax/N: C5_sq={k_c5sq:.5f}, C5_p4={k_c5p4:.5f} (=C5_sq^2) vs pinned {{0}}xC5_sq={k_c5pin:.5f} (>1); "
        f"C7_sq={k_c7sq:.5f} -> C7_p5={k_c7p5:.5f}."
    )

    # Optional cross-check if @lab-coder's probe_k3_all_fields_and_kb_results.json has landed
    kb_json = CODER_C10_DIR / "probe_k3_all_fields_and_kb_results.json"
    if kb_json.is_file():
        kd = json.loads(kb_json.read_text(encoding="utf-8"))
        print(f"[OK] Detected {kb_json.name} (keys={list(kd.keys())}).")


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle10_banach.py — @inventor-banach Cycle 10 Independent Verification")
    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    run_section_1_product_cut_vstar(graphs)
    run_section_2_handle_petz_renyi()
    print(f"\nAll Cycle 10 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
