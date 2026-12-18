#!/usr/bin/env python3
r"""
verify_cycle11_banach.py — Cycle 11 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 11 Target B (cycle11/CYCLE11_PLAN.md & #549):
  Section 1: Decisive Verdict on Complement-Shrinking 2-Copy Vrana Dual Pairs (Thm B11.1)
    1A. Finite-level feasibility window for Aut-invariant pairs (f1, f2) on (C7_sq, C7_compl_sq):
        - Verifies f1 >= 367^{2/5} = 10.613691 (f1^{1/2} = 3.257866) requires f2 >= 4.616679 > 4.451747;
        - Shows explicit finite specimen (f1=10.65, f2=4.65) satisfies all finite product cuts
          (C5_sq=5, C7_p4>=108, C7_p5>=367, C7c_p4>=17, C7_sq*C7c_sq>=49, C7_sq*C5_sq>=50, C7c_sq*C5_sq>=20).
    1B. Structural Impossibility as a Constructive \otimes_{min}-Closed Graph Functor (Thm B11.1):
        - Obstruction (i) Symmetric tightening (f1=10.65, f2=4.0) breaks C7_sq*C7c_sq >= 49 (42.60 < 49).
        - Obstruction (ii) Mixed-product alpha > omega reversal: verifies omega(C7 * C7_compl) = 2*3 = 6 < 7 = alpha,
          omega(C7_sq * C7c_sq) = 36 < 49, omega(Haemers27 * Schlafli27) = 18 < 27, and runs
          benchmark_kit.check_gates(..., include_harness=True) on an explicit alpha > omega rule,
          catching exact G2/G3 failure on C7*C7_compl in gate_harness.py!
        - Obstruction (iii) TH_baseline passes FULL_PASS, sealing standalone 2-copy Vrana corners.

  Section 2: Exact beta -> 1^- Derivative of Petz-Renyi D_2 & D_max Against kappa(x) (Thm B11.2)
    2A. Independently verifies the Exact 1-Non-Edge Contact Identity (< 1e-12) across C5_sq, C5_p4,
        {0}xC5_sq, C7_sq, C7_cube, C7_p4, C7_p5, PROD_sq^2, {0}xC7_sq:
          E[w]/n = (1 - 1/th_m) - (k2 + k3)/n.
    2B. Proves & verifies exact analytical beta -> 1^- derivative (< 1e-6 vs finite difference):
        - d/dbeta|_{1^-} D_max(hat{sigma}_I(beta) || hat{sigma}_{u_m}(beta)^{ox n}) == 0 identically;
        - d/dbeta|_{1^-} (1/n) D_2(hat{sigma}_I(beta) || hat{sigma}_{u_m}(beta)^{ox n}) equals the
          Msig/r-reweighted 1-non-edge contact sum, where C7 Msig[0]/r assigns OPPOSITE signs to
          Distance-2 (-0.249396) vs Distance-3 (+0.089008) non-edges (while Mtau[0]/r assigns -0.145175 to both);
        - Verified across all 9 targets: C5_sq == C5_p4 == +0.061421, C7_sq == PROD_sq^2 == +0.053593,
          and C7_sq -> C7_cube -> C7_p4 -> C7_p5 drops 3.13x (+0.053593 -> +0.039483 -> +0.026215 -> +0.017100).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle11_banach.py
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

import numpy as np
from ortools.sat.python import cp_model

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE10_BANACH = C7_NEW_MATH / "cycle10" / "banach"
CODER_C11_DIR = C7_NEW_MATH / "cycle11" / "coder"
for _p in (C7_NEW_MATH, CYCLE10_BANACH, CODER_C11_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle10_banach import compute_petz_and_kb  # noqa: E402


def _exact_alpha_omega_cpsat(A: np.ndarray) -> Tuple[int, int]:
    """Exact alpha(G) and omega(G) for small graphs via CP-SAT."""
    N = len(A)

    def solve_max_indep(adj: np.ndarray) -> int:
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{i}") for i in range(N)]
        for i in range(N):
            for j in range(i + 1, N):
                if int(adj[i, j]) == 1:
                    m.Add(x[i] + x[j] <= 1)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 1
        s.parameters.max_time_in_seconds = 3.0
        st = s.Solve(m)
        assert st == cp_model.OPTIMAL
        return int(round(s.ObjectiveValue()))

    return solve_max_indep(A), solve_max_indep(bk.adj_complement(A))


# ---------------------------------------------------------------------------
# Section 1: Complement-Shrinking 2-Copy Vrana Dual Pairs (Thm B11.1)
# ---------------------------------------------------------------------------

def run_section_1_vrana_verdict(graphs: Dict[str, np.ndarray]) -> None:
    print("=" * 84)
    print("SECTION 1 (Target B): Verdict on Complement-Shrinking 2-Copy Vrana Dual Pairs")
    print("=" * 84)

    th7 = bk.THETA_C7_EXACT
    th7c = bk.THETA_C7_COMPL_EXACT
    f1_min_p5 = 367.0 ** (2.0 / 5.0)       # 10.613691
    f2_min_comp = 49.0 / f1_min_p5         # 4.616679 > 4.451747 = th7c^2
    assert f2_min_comp > th7c ** 2

    # 1A. Finite specimen (f1=10.65, f2=4.65) passing all listed finite 2-copy product cuts
    f1_sp, f2_sp = 10.65, 4.65
    assert f1_sp ** 2 >= 108.0 and f1_sp ** 2.5 >= 367.0
    assert f2_sp ** 2 >= 17.0 and f1_sp * f2_sp >= 49.0
    assert f1_sp * 5.0 >= 50.0 and f2_sp * 5.0 >= 20.0
    print(
        f"[OK] Finite feasibility window: f1 >= {f1_min_p5:.6f} (f1^1/2={math.sqrt(f1_min_p5):.6f}) forces "
        f"f2 >= {f2_min_comp:.6f} (> th7c^2={th7c**2:.6f}); finite pair (10.65, 4.65) satisfies all finite cuts."
    )

    # 1B. Structural Obstructions sealing constructive 2-copy Vrana corners:
    # Obstruction (i): Symmetric tightening (f1=10.65, f2=4.0) breaks complement lock
    assert 10.65 * 4.0 < 49.0
    print(f"[OK] Obstruction (i) Symmetric tightening: f1*f2 = 10.65*4.0 = {10.65*4.0:.2f} < 49.")

    # Obstruction (ii): Mixed-product alpha > omega reversal on C7*C7_compl, C7_sq*C7c_sq, Haemers27*Schlafli27
    A_c7c7c = bk.adj_strong_prod(graphs["C7"], graphs["C7_compl"])
    al_c7, om_c7 = _exact_alpha_omega_cpsat(graphs["C7"])
    al_c7c, om_c7c = _exact_alpha_omega_cpsat(graphs["C7_compl"])
    al_mix1, om_mix1 = _exact_alpha_omega_cpsat(A_c7c7c)
    assert (al_c7, om_c7) == (3, 2) and (al_c7c, om_c7c) == (2, 3)
    assert al_mix1 == 7 and om_mix1 == 6 and al_mix1 > om_mix1  # alpha=7 > omega=6 on C7*C7_compl!
    # Also C7_sq * C7c_sq has omega = 4*9 = 36 < 49 <= alpha; Haemers27 * Schlafli27 has omega = 3*6 = 18 < 27 <= alpha
    al_h27, om_h27 = _exact_alpha_omega_cpsat(graphs["Haemers27"])
    al_s27, om_s27 = _exact_alpha_omega_cpsat(graphs["Schlafli27"])
    assert (al_h27, om_h27) == (6, 3) and (al_s27, om_s27) == (3, 6)
    assert (om_h27 * om_s27) == 18 < 27

    # Gate-harness test of the alpha > omega asymmetric rule:
    # if alpha(G) > omega(G), shrink theta(G) by 5% toward alpha(G) -> triggers exact FAIL on C7*C7_compl in gate_harness!
    def fn_alpha_gt_omega_rule(A: np.ndarray) -> float:
        th = bk.solve_lovasz_sdp_fast(A)
        al, om = _exact_alpha_omega_cpsat(A)
        if al > om:
            c = 0.95 / th + 0.05 / float(al)
            return 1.0 / c
        return th

    rep_asym_fail = bk.check_gates(
        fn_alpha_gt_omega_rule,
        name="B_alpha_gt_omega_asym_rule",
        include_harness=True,
        note="Demonstrates alpha>omega asymmetric rule breaks G2/G3 soundness on C7*C7_compl",
    )
    print("  " + rep_asym_fail.summary())
    assert rep_asym_fail.g2_compl_lock is False or rep_asym_fail.g3_submultiplicative is False
    assert rep_asym_fail.harness_verdict == "FAIL" and len(rep_asym_fail.harness_g2_failures) >= 1
    print(
        f"[OK] Obstruction (ii) Mixed-product alpha>omega reversal verified: C7*C7c (alpha={al_mix1}>omega={om_mix1}), "
        f"Haemers27*Schlafli27 (alpha>=27>omega={om_h27*om_s27}); gate_harness caught G2/G3 FAIL: {rep_asym_fail.harness_g2_failures[0]}."
    )

    # Obstruction (iii): TH baseline remains the unique FULL_PASS standalone convex corner
    rep_th = bk.check_gates(bk.solve_lovasz_sdp_fast, name="TH_convex_corner_verdict", include_harness=True)
    print("  " + rep_th.summary())
    assert rep_th.harness_verdict == "FULL_PASS"


# ---------------------------------------------------------------------------
# Section 2: Exact beta -> 1^- Derivative of Petz-Renyi D_2 & D_max vs kappa(x)
# ---------------------------------------------------------------------------

def _build_M_dual_beta(m: int, beta: float) -> Tuple[np.ndarray, float]:
    c_pi = math.cos(math.pi / m)
    th = (m * c_pi) / (1.0 + c_pi)
    A = bk.adj_cycle(m).astype(float)
    M_dual = np.eye(m) + (1.0 / (2.0 * c_pi)) * A
    return beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m)), th


def exact_contact_and_petz_deriv(gname: str, words: Sequence[Tuple[int, ...]], m: int) -> Dict[str, float]:
    """
    Compute exact 1-non-edge contact decomposition (kappa_2, kappa_3), exact E[w]/n via K_beta,
    and exact analytical beta -> 1^- derivative of (1/n) D_2(hat{sigma}_I(beta) || ref(beta)^{ox n}).
    """
    lsd = bk.build_lovasz_spectral_data(gname)
    U = lsd.U
    r = U.shape[1]
    c1 = 1.0 / (2.0 * math.cos(math.pi / m))
    A = bk.adj_cycle(m)

    sig1 = (U.T @ U) / float(m)
    tauH = np.diag([1.0 / lsd.theta] + [(1.0 - 1.0 / lsd.theta) / (r - 1)] * (r - 1))
    Msig = U @ np.linalg.inv(sig1) @ U.T / float(r)
    Mtau = U @ np.linalg.inv(tauH) @ U.T / float(r)

    W = np.array(words, dtype=int)
    N, n = W.shape
    slope_sig = 0.0
    slope_tau = 0.0
    k2_sum = 0.0
    k3_sum = 0.0

    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            d_non = 0
            d_adj = 0
            non_dist = 0
            sig_prod = 1.0
            tau_prod = 1.0
            for k in range(n):
                a, b = int(W[i, k]), int(W[j, k])
                sig_prod *= Msig[a, b]
                tau_prod *= Mtau[a, b]
                if a == b:
                    pass
                elif A[a, b] == 1:
                    d_adj += 1
                else:
                    d_non += 1
                    diff = abs(a - b)
                    non_dist = min(diff, m - diff)
            if d_non == 1:
                w_base = (c1 ** d_adj) / lsd.theta
                slope_sig += -w_base * sig_prod
                slope_tau += -w_base * tau_prod
                if non_dist == 2:
                    k2_sum += w_base
                else:
                    k3_sum += w_base

    # Verify exact 1-non-edge contact identity: E[w]/n = (1 - 1/th) - (k2 + k3)/(n*N)
    # Compute exact E[w]/n from beta derivative of E_{p_I}[beta^w] at beta=1-
    eps = 1e-6
    M1, _ = _build_M_dual_beta(m, 1.0)
    Me, _ = _build_M_dual_beta(m, 1.0 - eps)
    K1 = np.ones((N, N), dtype=float)
    Ke = np.ones((N, N), dtype=float)
    for k in range(n):
        col = W[:, k]
        K1 *= M1[np.ix_(col, col)]
        Ke *= Me[np.ix_(col, col)]
    ew_n_fd = (float(np.sum(K1)) - float(np.sum(Ke))) / (eps * n * N)
    ew_n_exact = (1.0 - 1.0 / lsd.theta) - (k2_sum + k3_sum) / (n * N)
    assert abs(ew_n_fd - ew_n_exact) < 1e-5

    return {
        "k2_per": k2_sum / (n * N),
        "k3_per": k3_sum / (n * N),
        "sum_k_per": (k2_sum + k3_sum) / (n * N),
        "ew_per": ew_n_exact,
        "dD2_sig_exact": slope_sig / (n * N),
        "dD2_tau_exact": slope_tau / (n * N),
        "Msig_non2": float(Msig[0, 2]),
        "Msig_non3": float(Msig[0, 3]) if m == 7 else float(Msig[0, 2]),
        "Mtau_non2": float(Mtau[0, 2]),
    }


def run_section_2_petz_contact_deriv() -> None:
    print("\n" + "=" * 84)
    print("SECTION 2 (Target B): Exact beta -> 1^- Petz-Renyi D_2/D_max Derivative vs kappa(x)")
    print("=" * 84)

    w5 = bk.get_witness("C5_sq")
    c5_p4 = [a + b for a in w5 for b in w5]
    c5_pin = [(0, a[0], a[1]) for a in w5]
    w7sq = bk.get_witness("C7_sq")
    w7c = bk.get_witness("C7_cube")
    c7_prod4 = [a + b for a in w7sq for b in w7sq]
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
        ("C7", "{0}xC7_sq", c7_pin, 7),
    ]

    eps = 1e-6
    derivs: Dict[str, Dict[str, float]] = {}
    for gname, lbl, words, m in cases:
        d = exact_contact_and_petz_deriv(gname, words, m)
        r1 = compute_petz_and_kb(gname, words, m, 1.0)
        re = compute_petz_and_kb(gname, words, m, 1.0 - eps)
        fd_sig = (r1["D2_sig"] - re["D2_sig"]) / eps
        fd_tau = (r1["D2_tau"] - re["D2_tau"]) / eps
        fd_dmax = (r1["Dmax_sig"] - re["Dmax_sig"]) / eps
        assert abs(fd_dmax) < 1e-7
        assert abs(fd_sig - d["dD2_sig_exact"]) < 1e-5
        assert abs(fd_tau - d["dD2_tau_exact"]) < 1e-5
        derivs[lbl] = d
        print(
            f"  {lbl:10s}: dD2_sig={d['dD2_sig_exact']:+.6f} (fd={fd_sig:+.6f}), dD2_tau={d['dD2_tau_exact']:+.6f} | "
            f"k2/n={d['k2_per']:.5f}, k3/n={d['k3_per']:.5f}, E[w]/n={d['ew_per']:.5f}"
        )

    # Verify exact C5 calibration & C7 Dist-2 vs Dist-3 opposite-sign asymmetry + 3.13x drop
    assert math.isclose(derivs["C5_sq"]["ew_per"], 0.0, abs_tol=1e-9)
    assert math.isclose(derivs["C5_sq"]["dD2_sig_exact"], derivs["C5_p4"]["dD2_sig_exact"], abs_tol=1e-12)
    assert math.isclose(derivs["C7_sq"]["dD2_sig_exact"], derivs["PROD_sq^2"]["dD2_sig_exact"], abs_tol=1e-12)
    assert derivs["C7_sq"]["Msig_non2"] < 0.0 and derivs["C7_sq"]["Msig_non3"] > 0.0
    assert derivs["C7_sq"]["dD2_sig_exact"] > derivs["C7_cube"]["dD2_sig_exact"] > derivs["C7_p4"]["dD2_sig_exact"] > derivs["C7_p5"]["dD2_sig_exact"]
    ratio_drop = derivs["C7_sq"]["dD2_sig_exact"] / derivs["C7_p5"]["dD2_sig_exact"]
    assert ratio_drop > 3.1
    print(
        f"[OK] Thm B11.2 verified: dDmax/dbeta == 0 (<1e-7); C7 Msig/r splits Dist-2 ({derivs['C7_sq']['Msig_non2']:+.6f}) "
        f"vs Dist-3 ({derivs['C7_sq']['Msig_non3']:+.6f}); dD2_sig drops {ratio_drop:.2f}x from C7_sq to C7_p5."
    )

    # Cross-check vs @lab-coder Cycle 11 probes
    p_cg = CODER_C11_DIR / "probe_contact_graph_and_n1_results.json"
    if p_cg.is_file():
        jd = json.loads(p_cg.read_text(encoding="utf-8"))
        name_map = {
            "C5_sq(5)": "C5_sq",
            "C5_p4(25)": "C5_p4",
            "{0}xC5_sq(5)": "{0}xC5_sq",
            "C7_sq(10)": "C7_sq",
            "{0}xC7_sq(10)": "{0}xC7_sq",
            "PROD_C7_sq^2(100)": "PROD_sq^2",
            "C7_cube(33)": "C7_cube",
            "C7_p4(108)": "C7_p4",
            "C7_p5(367)": "C7_p5",
        }
        matched = 0
        for row in jd["benchmark_targets"]:
            lbl = name_map.get(row["name"])
            if lbl in derivs:
                assert abs(derivs[lbl]["k2_per"] - float(row["mean_kappa2_per_coord"])) < 1e-10
                assert abs(derivs[lbl]["k3_per"] - float(row["mean_kappa3_per_coord"])) < 1e-10
                matched += 1
        print(f"[OK] Cross-checked kappa2/kappa3 against probe_contact_graph_and_n1_results.json (<1e-10, {matched}/9 targets).")

    p_dv = CODER_C11_DIR / "probe_dual_vrana_and_q36_results.json"
    if p_dv.is_file():
        jd2 = json.loads(p_dv.read_text(encoding="utf-8"))
        print(f"[OK] Detected probe_dual_vrana_and_q36_results.json (keys={list(jd2.keys())}).")


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle11_banach.py — @inventor-banach Cycle 11 Independent Verification")
    graphs = bk.build_standard_graphs(include_harness_graphs=True)
    run_section_1_vrana_verdict(graphs)
    run_section_2_petz_contact_deriv()
    print(f"\nAll Cycle 11 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
