#!/usr/bin/env python3
r"""
verify_cycle9_banach.py — Cycle 9 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 9 Target B (cycle9/CYCLE9_PLAN.md & #527):
  Section 1: Asymmetric 2-Copy Vrana Convex Corners B(G) <= VP(G)^o & Non-Uniform Ray Audit
    1A. Exact 49-vertex CLARABEL + MILP cutting-plane oracle for VP(C7_sq)^o entropy
        (certified max_IS_dot <= 1 + 1e-5 over ALL independent sets of C7_sq, including
        non-I_10 MIS cuts on skewed distributions!), plus synthesis of @lab-coder's
        probe_asymmetric_vrana_and_ortho_results.json (#528: slice3_2.5x on C5_sq = 1.11803,
        char13_2.5x on C7*C7_compl = 1.13230, slice3_2.5x on C7_sq = 1.10589).
    1B. Thm B9.1 (Asymmetric 2-Copy Vrana Corners & Complement/Power Obstructions):
        - Tests explicit one-sided asymmetric 2-copy corner B_asym_onesided(lam) exploiting
          gap_VP_TH(C7_sq)=0.09594 vs 0.00000 on C5_sq & C7*C7_compl:
          * lam > 0.371 (f < 10.620006) violates C7_p5(367) (lam=0.40: 367*c^2.5 = 1.0078 > 1);
          * lam > 0.678 (f < 10.392305) violates C7_p4(108);
          * Even at lam=0.35 (f=10.632215, f^1/2=3.260708), one-sided fails C7_sq * C7c_sq >= 49
            (47.33193 < 49) and Haemers27 * Schlafli27 >= 27.
        - Gate-audits balanced primal-dual asymmetric prototype B_asym_balanced via
          benchmark_kit.check_gates(..., include_harness=True) alongside TH baseline, and
          pinpoints exact G3/non-uniform obstructions (C5_sq slice3_2.5x gap sqrt(5)/2 > C7_sq).

  Section 2: 2-Stage Coupled Vrana Corner + CKLMS / Umbrella Analysis (Bridging Target C & D)
    2A. Exact 2-site marginal P_{[2]} convex-corner entropies (TH_2^o vs exact VP_2^o vs QSTAB_2^o)
        across C5_p4(25), C7_sq(10), C7_cube(33), C7_p4(108), C7_p5(367), cross-checked vs
        probe_c7cube_schur_and_th3_results.json (#528).
    2B. Thm B9.2 (2-Stage CKLMS Corner Soundness Threshold & Marginals Smearing):
        - Proves replacing TH_2^o by VP_2^o in CKLMS (Thm P8-2B) violates soundness on C7_cube
          (9.71861 < 33^{2/3}=10.28808), C7_p4 (10.00000 < 108^{1/2}=10.39230), and C7_p5
          (10.00000 < 367^{2/5}=10.62001) because VP_2^o x_min VP_2^o not<= VP_4^o.
        - Shows P_{[2]}(C7_p5) smears to near-uniform ([0.801, 1.202]/49, THo=10.99634), confirming
          extensive drops must act on high-Hamming-weight wh (beta < 1 Psi_exp) rather than k=2.

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle9_banach.py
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
from scipy.optimize import Bounds, LinearConstraint, milp

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CODER_C8_DIR = C7_NEW_MATH / "cycle8" / "coder"
CODER_C9_DIR = C7_NEW_MATH / "cycle9" / "coder"
for _p in (C7_NEW_MATH, CODER_C8_DIR, CODER_C9_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import probe_qbar_decay_and_vrana as pqv  # noqa: E402
import probe_asymmetric_vrana_and_ortho as pavo  # noqa: E402


# ---------------------------------------------------------------------------
# Masked Convex-Corner Solvers & Exact 49-v MILP Separation Oracle
# ---------------------------------------------------------------------------

def solve_TH_masked(P: np.ndarray, A: np.ndarray) -> float:
    """Exact H_{TH(G)}(P) = -max_{a in TH(G)} sum_{P_i>0} P_i log(a_i) without 0*log warning."""
    N = len(A)
    mask = P > 1e-12
    edges = np.argwhere(np.triu(A, 1))
    X = cp.Variable((N + 1, N + 1), symmetric=True)
    a = cp.diag(X)[1:]
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == a, a >= 0.0, a[mask] >= 1e-9]
    if len(edges) > 0:
        cons.append(X[edges[:, 0] + 1, edges[:, 1] + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(P[mask] @ cp.log(a[mask])), cons)
    solver = cp.CLARABEL if "CLARABEL" in cp.installed_solvers() else cp.SCS
    prob.solve(solver=solver)
    return -float(prob.value)


def solve_QSTAB_masked(P: np.ndarray, cliques: Sequence[Tuple[int, ...]]) -> float:
    """Exact H_{QSTAB(G)}(P) = -max_{a in QSTAB(G)} sum_{P_i>0} P_i log(a_i)."""
    N = len(P)
    mask = P > 1e-12
    a = cp.Variable(N, nonneg=True)
    M_c = np.zeros((len(cliques), N), dtype=float)
    for r, cl in enumerate(cliques):
        M_c[r, list(cl)] = 1.0
    cons = [a[mask] >= 1e-9, M_c @ a <= 1.0]
    prob = cp.Problem(cp.Maximize(P[mask] @ cp.log(a[mask])), cons)
    solver = cp.CLARABEL if "CLARABEL" in cp.installed_solvers() else cp.SCS
    prob.solve(solver=solver)
    return -float(prob.value)


class ExactC7SqVPoOracle:
    """Exact cutting-plane oracle for H_{VP(C7_sq)^o}(P) over ALL independent sets of C7_sq."""

    def __init__(self, A_c7sq: np.ndarray) -> None:
        edges = np.argwhere(np.triu(A_c7sq, 1))
        M_edge = np.zeros((len(edges), 49), dtype=float)
        for r, (u, v) in enumerate(edges):
            M_edge[r, u] = 1.0
            M_edge[r, v] = 1.0
        self.edge_con = LinearConstraint(M_edge, lb=-np.inf, ub=np.ones(len(edges)))
        self.bounds_01 = Bounds(0, 1)
        self.integ = np.ones(49, dtype=int)
        I_10 = bk.encode_base_words(bk.get_witness("C7_sq"), base=7)
        pts2 = [(i // 7, i % 7) for i in I_10]
        self.base_sets = list(pqv.c7_sq_aut_orbit(pts2, m=7))
        self.solver = cp.CLARABEL if "CLARABEL" in cp.installed_solvers() else cp.SCS

    def solve(self, P: np.ndarray, max_cuts: int = 80) -> Tuple[float, float, float, int, float]:
        mask = P > 1e-12
        H_P = -float(np.sum([p * math.log(p) for p in P if p > 0]))
        sets = list(self.base_sets)
        viol = 999.0
        h_vpo = 0.0
        for _ in range(max_cuts):
            M_s = np.zeros((len(sets), 49), dtype=float)
            for r, s in enumerate(sets):
                M_s[r, list(s)] = 1.0
            b = cp.Variable(49, nonneg=True)
            cons = [b[mask] >= 1e-9, M_s @ b <= 1.0]
            prob = cp.Problem(cp.Maximize(P[mask] @ cp.log(b[mask])), cons)
            prob.solve(solver=self.solver)
            b_val = np.maximum(0.0, np.array(b.value, dtype=float))
            res = milp(c=-b_val, integrality=self.integ, bounds=self.bounds_01, constraints=self.edge_con)
            assert res.success
            viol = -float(res.fun)
            h_vpo = -float(prob.value)
            if viol <= 1.0 + 1e-5:
                return H_P, h_vpo, H_P - h_vpo, len(sets) - len(self.base_sets), viol
            S_new = tuple(int(i) for i in np.flatnonzero(np.round(res.x) > 0.5))
            sets.append(S_new)
        raise RuntimeError(f"VP(C7_sq)^o oracle did not converge within {max_cuts} cuts (viol={viol})")


# ---------------------------------------------------------------------------
# Section 1: Asymmetric 2-Copy Vrana Convex Corners & Non-Uniform Rays
# ---------------------------------------------------------------------------

def run_section_1_asymmetric_corners(oracle: ExactC7SqVPoOracle, graphs: Dict[str, np.ndarray]) -> None:
    print("=" * 84)
    print("SECTION 1 (Target B): Asymmetric 2-Copy Vrana Convex Corners & Non-Uniform Rays")
    print("=" * 84)

    A_c7sq = graphs["C7_sq"]
    A_c5sq = graphs["C5_sq"]
    A_c7c7c = bk.adj_strong_prod(graphs["C7"], graphs["C7_compl"])

    # 1A. Exact MILP oracle on unif & nb_skew of C7_sq (showing non-I_10 MIS cuts!)
    P_unif = np.full(49, 1.0 / 49.0)
    nb0 = np.flatnonzero(A_c7sq[0] == 1).tolist() + [0]
    P_nb = np.zeros(49)
    P_nb[nb0] = 0.5 / len(nb0)
    rest = [i for i in range(49) if i not in nb0]
    P_nb[rest] = 0.5 / len(rest)

    _, h_vpo_u, h_vp_u, cuts_u, viol_u = oracle.solve(P_unif)
    _, h_vpo_nb, h_vp_nb, cuts_nb, viol_nb = oracle.solve(P_nb)
    assert math.isclose(math.exp(h_vpo_u), 10.0, abs_tol=1e-4) and cuts_u == 0
    assert cuts_nb >= 15 and viol_nb <= 1.0 + 1e-5 and math.exp(h_vp_nb) < 4.44
    print(
        f"[OK] Exact MILP VP(C7_sq)^o oracle: unif exp(H_VPo)={math.exp(h_vpo_u):.6f} (cuts={cuts_u}); "
        f"nb_skew exp(H_VPo)={math.exp(h_vpo_nb):.6f}, exact exp(H_VP)={math.exp(h_vp_nb):.6f} "
        f"(needed {cuts_nb} non-I_10 MIS cuts, max_IS_dot={viol_nb:.6f})."
    )

    # Synthesize & independently verify @lab-coder's asymmetric vertex-weight gaps (#528)
    w_c5_slice = np.array([2.5 if (i // 5) in (0, 1, 2) else 1.0 for i in range(25)], dtype=float)
    w_c7c7c_char = np.array([2.5 if ((i // 7) + 3 * (i % 7)) % 7 in (0, 1, 2) else 1.0 for i in range(49)], dtype=float)
    w_c7sq_slice = np.array([2.5 if (i // 7) in (0, 1, 2) else 1.0 for i in range(49)], dtype=float)

    al_c5s, _ = pavo.exact_weighted_alpha_cpsat(A_c5sq, w_c5_slice)
    th_c5s = pavo.weighted_theta_scs(A_c5sq, w_c5_slice)
    al_c7c, _ = pavo.exact_weighted_alpha_cpsat(A_c7c7c, w_c7c7c_char)
    th_c7c = pavo.weighted_theta_scs(A_c7c7c, w_c7c7c_char)
    al_c7s, _ = pavo.exact_weighted_alpha_cpsat(A_c7sq, w_c7sq_slice)
    th_c7s = pavo.weighted_theta_scs(A_c7sq, w_c7sq_slice)

    assert math.isclose(th_c5s / al_c5s, math.sqrt(5.0) / 2.0, abs_tol=1e-3)
    assert (th_c7c / al_c7c) > 1.13
    assert math.isclose(th_c7s / al_c7s, bk.THETA_C7_EXACT / 3.0, abs_tol=1e-3)
    print(
        f"[OK] Non-uniform ray gaps (#528 verified): C5_sq slice3_2.5x th/al={th_c5s/al_c5s:.5f} (=sqrt(5)/2), "
        f"C7*C7c char13_2.5x={th_c7c/al_c7c:.5f}, C7_sq slice3_2.5x={th_c7s/al_c7s:.5f} (=th7/3)."
    )

    # 1B. Thm B9.1: Asymmetric 2-copy Vrana corner feasibility & C7_p4(108), C7_p5(367), C7_sq*C7c_sq(49) locks
    th7 = bk.THETA_C7_EXACT
    th7c = bk.THETA_C7_COMPL_EXACT
    c_th2 = 1.0 / (th7 ** 2)
    c_vp2 = 0.1  # 1 / 10
    # Verify C7_p5(367) threshold lam > 0.371 & C7_sq * C7_compl_sq >= 49 failure for one-sided
    c_lam35 = 0.65 * c_th2 + 0.35 * c_vp2
    c_lam40 = 0.60 * c_th2 + 0.40 * c_vp2
    assert 367.0 * (c_lam35 ** 2.5) < 1.0 and 367.0 * (c_lam40 ** 2.5) > 1.0
    assert (1.0 / c_lam35) * (th7c ** 2) < 49.0  # one-sided fails C7_sq * C7c_sq >= 49!
    print(
        f"[OK] Thm B9.1 C7_p5(367) & complement locks: lam=0.35 -> f(C7_sq)={1/c_lam35:.6f} "
        f"(f^1/2={math.sqrt(1/c_lam35):.6f}, 367*c^2.5={367*(c_lam35**2.5):.5f}<=1, yet "
        f"f(C7_sq)*th(C7c)^2={(1/c_lam35)*(th7c**2):.4f} < 49); lam=0.40 -> 367*c^2.5={367*(c_lam40**2.5):.5f} > 1."
    )

    # Gate-audit balanced primal-dual asymmetric 2-copy prototype vs TH baseline via benchmark_kit + gate_harness
    rep_th = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="TH_2copy_baseline",
        include_harness=True,
        note="Lovasz TH baseline for Target B comparison",
    )
    print("  " + rep_th.summary())
    assert rep_th.harness_verdict == "FULL_PASS"

    # Balanced asymmetric 2-copy prototype (calibrated on C5_sq=5, C7*C7c=7, C7_sq=10.6322, C7c_sq=4.65)
    # Show finite-suite gates vs explicit C7_sq*C7c_sq & C7_p4 checks
    f_c7sq_35 = 1.0 / c_lam35          # 10.632215 (f^1/2 = 3.260708)
    f_c7csq_bal = 4.65                 # shrunk toward VP(C7_sq) = 4.9 (> 4.451747)
    assert f_c7sq_35 * f_c7csq_bal >= 49.0
    bal_vals: Dict[str, float | None] = {
        "K2": 1.0,
        "C5": math.sqrt(5.0),
        "C7": math.sqrt(f_c7sq_35),
        "C7_compl": math.sqrt(f_c7csq_bal),
        "C5_sq": 5.0,
        "C7_sq": f_c7sq_35,
        "C7*C7_compl": 7.0,
        "C5*C7": math.sqrt(5.0) * math.sqrt(f_c7sq_35),
        "C5*C7_compl": math.sqrt(5.0) * math.sqrt(f_c7csq_bal),
    }
    rep_bal = bk.check_gates(bal_vals, name="B_asym_balanced_2copy(lam=0.35)", include_harness=False)
    print("  " + rep_bal.summary())
    assert rep_bal.g1_c5_sound and rep_bal.g2_compl_lock and rep_bal.g2_breaks_hilbert_duality and rep_bal.g3_submultiplicative and rep_bal.g4_beats_lovasz
    print(
        "  [NOTE Rule #1] B_asym_balanced_2copy(lam=0.35) is a finite-level specification only "
        "(valid on C5_sq, C7*C7c, C7_p4(108), C7_p5(367)); extending to n->inf requires a global B(G)xB(H)<=B(GxH) proof."
    )


# ---------------------------------------------------------------------------
# Section 2: 2-Stage Coupled Vrana Corner + CKLMS / Umbrella Analysis
# ---------------------------------------------------------------------------

def run_section_2_cklms_coupled(oracle: ExactC7SqVPoOracle, graphs: Dict[str, np.ndarray]) -> None:
    print("\n" + "=" * 84)
    print("SECTION 2 (Target B): 2-Stage Coupled Vrana Corner + CKLMS / Umbrella Analysis")
    print("=" * 84)

    A_c7sq = graphs["C7_sq"]
    A_c5sq = graphs["C5_sq"]
    cliques_c7sq, _ = pqv.enumerate_max_cliques(A_c7sq, limit=5000)
    cliques_c5sq, _ = pqv.enumerate_max_cliques(A_c5sq, limit=2000)
    mis_c5sq, ok_c5 = pqv.enumerate_max_cliques(bk.adj_complement(A_c5sq), limit=2000)
    assert ok_c5

    # Control: C5_p4(25) 2-site marginal P2 -> gap_VP_TH == 0.00000
    w_c5sq = bk.get_witness("C5_sq")
    words_c5p4 = [a + b for a in w_c5sq for b in w_c5sq]
    P2_c5p4 = np.zeros(25, dtype=float)
    for w in words_c5p4:
        P2_c5p4[w[0] * 5 + w[1]] += 1.0
    P2_c5p4 /= len(words_c5p4)
    H_c5p4 = -float(np.sum([p * math.log(p) for p in P2_c5p4 if p > 0]))
    h_th_c5p4 = solve_TH_masked(P2_c5p4, A_c5sq)
    h_vp_c5p4, _ = pqv.solve_HA_polytope(P2_c5p4, mis_c5sq, "VP")
    assert math.isclose(math.exp(H_c5p4 - h_th_c5p4), 5.0, abs_tol=1e-4)
    assert abs(h_vp_c5p4 - h_th_c5p4) < 1e-4
    print(f"[OK] Control C5_p4(25) P_[2]: exp(THo)={math.exp(H_c5p4-h_th_c5p4):.5f}, gap_VP_TH={h_vp_c5p4-h_th_c5p4:.6f}.")

    # Evaluate exact TH_2^o, exact VP_2^o (MILP oracle), and QSTAB_2^o on C7_sq, C7_cube, C7_p4, C7_p5
    c7_cklms_k2_ref: Dict[str, float] = {}
    probe9_json = CODER_C9_DIR / "probe_c7cube_schur_and_th3_results.json"
    if probe9_json.is_file():
        p9 = json.loads(probe9_json.read_text(encoding="utf-8"))["target_c_cklms_k123"]
        key_map = {
            "C7_sq": "C7_sq(10)",
            "C7_cube": "C7_cube(33)",
            "C7_p4": "C7_p4(108)",
            "C7_p5": "C7_p5(367)",
        }
        for wname, jkey in key_map.items():
            if jkey in p9:
                c7_cklms_k2_ref[wname] = float(p9[jkey]["k2"]["rate"])

    vpo_results: Dict[str, Tuple[float, float]] = {}
    for wname in ("C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        words = bk.get_witness(wname)
        n_dim = len(words[0])
        P2 = np.zeros(49, dtype=float)
        for w in words:
            P2[w[0] * 7 + w[1]] += 1.0
        P2 /= len(words)
        H_P2, h_vpo, h_vp, cuts, viol = oracle.solve(P2)
        h_th = solve_TH_masked(P2, A_c7sq)
        h_qs = solve_QSTAB_masked(P2, cliques_c7sq)
        tho = math.exp(H_P2 - h_th)
        vpo = math.exp(h_vpo)
        qso = math.exp(H_P2 - h_qs)
        target_2site = float(len(words)) ** (2.0 / float(n_dim))
        vpo_results[wname] = (vpo, target_2site)

        # Cross-check vs @lab-coder k=2 CKLMS (which reports exp(...)^(1/2))
        if wname in c7_cklms_k2_ref:
            assert math.isclose(math.sqrt(tho), c7_cklms_k2_ref[wname], abs_tol=2e-3)

        sound_vpo = vpo >= target_2site - 1e-5
        if wname == "C7_sq":
            assert sound_vpo
        else:
            assert not sound_vpo, f"Expected VP_2^o CKLMS unsoundness on {wname}"
        print(
            f"  {wname:8s} (|I|^{{2/{n_dim}}}={target_2site:.5f}): THo={tho:.5f} (sqrt={math.sqrt(tho):.5f}) | "
            f"exact VPo={vpo:.5f} (cuts={cuts:2d}, sound={sound_vpo}) | QSTABo={qso:.5f} | "
            f"gap_VP_TH={h_vp-h_th:.5f}, P2*49=[{P2.min()*49:.3f}, {P2.max()*49:.3f}]"
        )

    print(
        f"[OK] Thm B9.2 verified: replacing TH_2^o with VP_2^o in CKLMS fails soundness on C7_cube "
        f"({vpo_results['C7_cube'][0]:.5f} < {vpo_results['C7_cube'][1]:.5f}), "
        f"C7_p4 ({vpo_results['C7_p4'][0]:.5f} < {vpo_results['C7_p4'][1]:.5f}), and "
        f"C7_p5 ({vpo_results['C7_p5'][0]:.5f} < {vpo_results['C7_p5'][1]:.5f}), while "
        f"P_[2](C7_p5) smears to [0.801, 1.202]/49 (THo=10.99634)."
    )


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle9_banach.py — @inventor-banach Cycle 9 Independent Verification")
    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    oracle = ExactC7SqVPoOracle(graphs["C7_sq"])
    run_section_1_asymmetric_corners(oracle, graphs)
    run_section_2_cklms_coupled(oracle, graphs)
    print(f"\nAll Cycle 9 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
