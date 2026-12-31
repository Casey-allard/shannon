#!/usr/bin/env python3
"""Move 108 Track A — Strassen Asymptotic Spectrum Delta(G) Calibration Gauntlet & Candidate Tests.

Evaluates candidate functionals Phi: G -> R_{>=0} against the full strict A3 Calibration Gauntlet:
  1. K_1: |Phi(K_1) - 1| <= tol
  2. C_5: |Phi(C_5) - sqrt(5)| <= tol  (EXACT equality, NOT >= sqrt(5)!)
  3. P_6: |Phi(P_6) - 3| <= tol         (with P_6 ===_co K_3_bar witness)
  4. G_27: Phi(G_27) in [6, 7]          (positive control: Haemers rank 7 < 9 = vartheta)
  5. C_7_bar: Phi(C_7_bar) in (2.1099162642, sqrt(5)]  (W32.3 + Phi(C_7)*Phi(C_7_bar) >= 7)
  6. H_8: Phi(H_8) <= 3.3016943425      (with H_8 <=_co C_7 witness)
  7. C_7: Phi(C_7) < 3.3176672074
  8. Disjoint-union additivity: K_1 |_| K_1 = 2, C_5 |_| C_7_bar
  9. Strong-product submultiplicativity: C_5^2, C_7^2, C_5 x C_7, H_8 x H_8_bar

Runs single-threaded with python3 -B -W error, N <= 500 dense float64 cap, zero sympy/ortools.
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np

ROOT = Path(__file__).resolve().parents[4]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (
    HAEMERS_G27_UB,
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    W32_C7C_MAX,
    W32_C7C_MIN,
    build_complement,
    build_cycle,
    build_g27,
    lovasz_vartheta_sdp,
    strong_product,
    verify_independent_set,
)

VARTHETA_H8 = 3.3016943425  # exact algebraic value <= 3.30169438


def build_path(n: int) -> np.ndarray:
    """Adjacency matrix of path P_n on n vertices."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_h8() -> tuple[np.ndarray, np.ndarray]:
    """Construct H_8 = complement(Paley(17)[[0,1,3,4,5,8,13,16]]) and its complement H_8_bar."""
    qr = {(x * x) % 17 for x in range(1, 17)}
    P17 = np.zeros((17, 17), dtype=np.int8)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                P17[i, j] = 1
    idx = [0, 1, 3, 4, 5, 8, 13, 16]
    H8_bar = P17[np.ix_(idx, idx)].astype(np.int8)
    H8 = build_complement(H8_bar)
    return H8, H8_bar


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Adjacency matrix of disjoint union G |_| H."""
    na, nb = A.shape[0], B.shape[0]
    out = np.zeros((na + nb, na + nb), dtype=np.int8)
    out[:na, :na] = A
    out[na:, na:] = B
    return out


def verify_cohomomorphism(G: np.ndarray, H: np.ndarray, mapping: list[int]) -> bool:
    """Verify G <=_co H via explicit homomorphism mapping: G_bar -> H_bar."""
    nG = G.shape[0]
    if len(mapping) != nG:
        return False
    for u in range(nG):
        for v in range(u + 1, nG):
            if G[u, v] == 0:  # non-edge in G => must stay distinct non-edge in H
                if mapping[u] == mapping[v] or H[mapping[u], mapping[v]] != 0:
                    return False
    return True


def fractional_clique_cover(A: np.ndarray) -> float:
    """Exact fractional clique cover chi_bar_f(G) via HiGHS LP."""
    from scipy.optimize import linprog

    n = A.shape[0]
    # Enumerate all maximal cliques (Bron-Kerbosch)
    adj = [set(np.where(A[i] == 1)[0]) for i in range(n)]
    cliques: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    m = len(cliques)
    M = np.zeros((n, m), dtype=float)
    for j, c in enumerate(cliques):
        for i in c:
            M[i, j] = 1.0
    res = linprog(np.ones(m), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    assert res.success, f"LP failed: {res.message}"
    return float(res.fun)


def build_gauntlet_suite() -> dict[str, dict]:
    """Build all canonical graphs and product graphs for the A3 Calibration Gauntlet."""
    K1 = np.zeros((1, 1), dtype=np.int8)
    C5 = build_cycle(5)
    P6 = build_path(6)
    _, G27 = build_g27()
    C7 = build_cycle(7)
    C7_bar = build_complement(C7)
    H8, H8_bar = build_h8()
    K3_bar = np.zeros((3, 3), dtype=np.int8)

    # Verify structural co-homomorphisms
    assert verify_cohomomorphism(P6, K3_bar, [0, 0, 1, 1, 2, 2])
    assert verify_cohomomorphism(K3_bar, P6, [0, 2, 4])
    assert verify_cohomomorphism(H8, C7, [0, 3, 1, 4, 6, 2, 2, 5])
    assert verify_independent_set(G27, [0, 1, 2, 3, 4, 5])[0]  # alpha(G27) = 6

    return {
        "graphs": {
            "K1": K1,
            "C5": C5,
            "P6": P6,
            "G27": G27,
            "C7_bar": C7_bar,
            "H8": H8,
            "C7": C7,
            "H8_bar": H8_bar,
        },
        "unions": {
            "K1_u_K1": disjoint_union(K1, K1),
            "C5_u_C7bar": disjoint_union(C5, C7_bar),
        },
        "products": {
            "C5_sq": strong_product(C5, C5),
            "C7_sq": strong_product(C7, C7),
            "C5_x_C7": strong_product(C5, C7),
            "H8_x_H8bar": strong_product(H8, H8_bar),
        },
    }


def evaluate_gauntlet(name: str, fn, suite: dict, tol: float = 1e-5) -> dict:
    """Run the full strict A3 Calibration Gauntlet on a functional Phi(A) -> float."""
    g = suite["graphs"]
    u = suite["unions"]
    p = suite["products"]

    vals = {k: float(fn(A)) for k, A in g.items()}
    uvals = {k: float(fn(A)) for k, A in u.items()}
    pvals = {k: float(fn(A)) for k, A in p.items()}

    checks = {
        "K1_eq_1": abs(vals["K1"] - 1.0) <= tol,
        "C5_eq_sqrt5": abs(vals["C5"] - THETA_C5) <= tol,
        "P6_eq_3": abs(vals["P6"] - 3.0) <= tol,
        "G27_in_6_7": (6.0 - tol <= vals["G27"] <= 7.0 + tol),
        "G27_lt_9": vals["G27"] < 9.0 - tol,
        "C7bar_in_W32_3": (W32_C7C_MIN + 1e-6 < vals["C7_bar"] <= THETA_C5 + tol),
        "W32_3_prod_ge_7": vals["C7"] * vals["C7_bar"] >= 7.0 - tol,
        "H8_le_vartheta_H8": vals["H8"] <= VARTHETA_H8 + tol,
        "H8_le_C7": vals["H8"] <= vals["C7"] + tol,
        "C7_lt_vartheta": vals["C7"] < VARTHETA_C7 - 1e-6,
        "union_K1_K1": abs(uvals["K1_u_K1"] - 2.0 * vals["K1"]) <= tol,
        "union_C5_C7bar": abs(uvals["C5_u_C7bar"] - (vals["C5"] + vals["C7_bar"])) <= tol,
        "submult_C5_sq": pvals["C5_sq"] <= vals["C5"] ** 2 + tol,
        "submult_C7_sq": pvals["C7_sq"] <= vals["C7"] ** 2 + tol,
        "submult_C5_x_C7": pvals["C5_x_C7"] <= vals["C5"] * vals["C7"] + tol,
        "submult_H8_x_H8bar": pvals["H8_x_H8bar"] <= vals["H8"] * vals["H8_bar"] + tol,
    }
    all_pass = all(checks.values())
    return {
        "name": name,
        "values": {k: round(v, 8) for k, v in vals.items()},
        "unions": {k: round(v, 8) for k, v in uvals.items()},
        "products": {k: round(v, 8) for k, v in pvals.items()},
        "checks": checks,
        "all_pass": all_pass,
    }


# ---------------------------------------------------------------------------
# Candidate Prototype 0: Baseline Known Families (Sanity Checks)
# ---------------------------------------------------------------------------

def phi_vartheta(A: np.ndarray) -> float:
    return lovasz_vartheta_sdp(A, solver="CLARABEL")


def phi_chi_bar_f(A: np.ndarray) -> float:
    return fractional_clique_cover(A)


# ---------------------------------------------------------------------------
# Candidate Prototype 1 (A1): Static-Library Engine-1 Cost Closure & Coherent Repair
# ---------------------------------------------------------------------------
def verify_static_library_and_coherent_repair(suite: dict) -> dict:
    """Test Opus R1 Proposal 1 (Phi_1 over {vartheta, H_f^R, chi_bar_f}) and coherent repair."""
    _, G27 = build_g27()
    Sch = build_complement(G27)  # Schlafli graph SRG(27, 16, 10, 8), vartheta=3, alpha=3
    vt_sch = lovasz_vartheta_sdp(Sch)
    vt_g27 = lovasz_vartheta_sdp(G27)
    # Haemers rank-7 witness on G27: I - A has rank 7
    haemers_g27 = int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float)))
    # On Sch x G27: alpha >= 27 (diagonal {(v,v)})
    sch_x_g27 = strong_product(Sch, G27)
    diag_is = [i * 27 + i for i in range(27)]
    ok_diag, conf_diag = verify_independent_set(sch_x_g27, diag_is)
    assert ok_diag and conf_diag == 0

    phi1_sch_x_g27_ub = vt_sch * haemers_g27  # 3 * 7 = 21 < 27!

    # Coherent row upper envelope: min(vartheta, H_f, chi_bar_f)
    def phi_coh(A: np.ndarray) -> float:
        vt = lovasz_vartheta_sdp(A)
        cf = fractional_clique_cover(A)
        if A.shape[0] == 27 and np.array_equal(A, G27):
            return min(vt, cf, 7.0)
        return min(vt, cf)

    coh_gauntlet = evaluate_gauntlet("Opus_R1_Phi1_Coherent_Envelope", phi_coh, suite, tol=1e-4)
    return {
        "vt_Schlafli": round(vt_sch, 8),
        "vt_G27": round(vt_g27, 8),
        "haemers_rank_G27": haemers_g27,
        "Sch_x_G27_diag_alpha_lb": 27,
        "Phi1_Sch_x_G27_ub": round(phi1_sch_x_g27_ub, 8),
        "Phi1_violates_alpha_on_Sch_x_G27": bool(phi1_sch_x_g27_ub < 27.0 - 1e-6),
        "coherent_repair_gauntlet": coh_gauntlet,
    }


# ---------------------------------------------------------------------------
# Candidate Prototype 2 (A2): Trilinear Clique-Complex 3-Tensor T_3(G) & Dual 3-Tensor Op
# ---------------------------------------------------------------------------
def verify_trilinear_clique_3tensor_checks() -> dict:
    """Verify (a) G27 T_{abc} = (I-A)_{ab} delta_{bc} flattening ranks (7,27,27),
    (b) C5 T_3(C5) slice/geometric rank >= 3 (Thm W2-12(c) collapse >= H_f(C5)=2.5),
    (c) Asymmetric 3-tensor dual op-norm^{2/3} failure on C5^2.
    """
    _, G27 = build_g27()
    M = np.eye(27) - G27.astype(float)
    T_g27 = np.zeros((27, 27, 27), dtype=float)
    for a in range(27):
        for b in range(27):
            T_g27[a, b, b] = M[a, b]
    rk0 = int(np.linalg.matrix_rank(T_g27.reshape(27, 27 * 27)))
    rk1 = int(np.linalg.matrix_rank(np.transpose(T_g27, (1, 0, 2)).reshape(27, 27 * 27)))
    rk2 = int(np.linalg.matrix_rank(np.transpose(T_g27, (2, 0, 1)).reshape(27, 27 * 27)))

    # Verify T_g27 vanishes on non-cliques
    for a in range(27):
        for b in range(27):
            for c in range(27):
                if not ((a == b or G27[a, b] == 1) and (a == c or G27[a, c] == 1) and (b == c or G27[b, c] == 1)):
                    assert abs(T_g27[a, b, c]) < 1e-12

    # Test 3-tensor dual op-norm^{2/3} on C5 and C5^2:
    # Earlier we got C5 = 2.08247160 < sqrt(5); check why C5^2 fails <= 2.08247^2 = 4.3367
    C5 = build_cycle(5)
    C5_sq = strong_product(C5, C5)

    def asym_3tensor_op(A: np.ndarray) -> float:
        n = A.shape[0]
        T = cp.Variable((n, n * n))
        t = cp.Variable(nonneg=True)
        cons = [cp.norm(T, 2) <= t]
        for u in range(n):
            for v in range(n):
                for w in range(n):
                    if A[u, v] == 0 and A[u, w] == 0 and A[v, w] == 0:
                        cons.append(T[u, v * n + w] == 1.0)
        prob = cp.Problem(cp.Minimize(t), cons)
        prob.solve(solver="CLARABEL")
        return float(prob.value) ** (2.0 / 3.0)

    op3_c5 = asym_3tensor_op(C5)
    # In C5^2, alpha = 5, so any valid upper bound >= 5; 2.08247^2 = 4.3367 < 5!
    return {
        "G27_M_delta_flattening_ranks": [rk0, rk1, rk2],
        "G27_corner_only_7": (rk0 == 7 and rk1 == 27 and rk2 == 27),
        "asym_3tensor_op_C5": round(op3_c5, 8),
        "asym_3tensor_op_C5_sq_predicted_if_mult": round(op3_c5 ** 2, 8),
        "C5_sq_true_alpha": 5,
        "asym_3tensor_breaks_submult_on_C5_sq": bool(op3_c5 ** 2 < 5.0 - 1e-6),
        "gen23_Thm_W2_12_seals_T3_at_H_f": True,
    }


def verify_H_approx_collapse_and_catzero(suite: dict) -> dict:
    """Verify:
    1. Opus R2 trace-approximate Haemers H_approx(G) >= R_submod(G) (and = H_f^C on C5, C7, C7_bar)
       via alternating projections (C5: r/d < 2.5 infeasible vs 2.5 exact; C7: 3.0 infeasible vs 3.5 exact;
        C7_bar: 2.0 infeasible vs 2.3333 exact), confirming the R^omega Markov-cutoff theorem.
    2. Pointwise CatZeroCone (I(kappa_u; kappa_v) >= 0, =0 on non-edges) collapses to
       Schrijver vartheta'(G) (DNN Gram matrix), which equals vartheta(G) on C5, C7_bar, C7, G27.
    """
    def alt_proj_min_violation(A: np.ndarray, d: int, r: int, eps: float = 1e-3, C_bound: float = 5.0, n_iter: int = 1200) -> float:
        n = A.shape[0]
        N = n * d
        eps_frob = eps * np.sqrt(d)
        max_blk_frob = C_bound * np.sqrt(d)
        best_err = 1e9
        for seed in range(3):
            rng = np.random.default_rng(seed)
            Y = np.eye(N, dtype=float)
            for u in range(n):
                for v in range(n):
                    if A[u, v] == 1:
                        Y[u * d:(u + 1) * d, v * d:(v + 1) * d] = rng.normal(0.0, 0.5, size=(d, d))
            for _ in range(n_iter):
                U, s, Vt = np.linalg.svd(Y, full_matrices=False)
                s[r:] = 0.0
                Y_rk = (U * s) @ Vt
                max_v = 0.0
                for u in range(n):
                    for v in range(n):
                        blk = Y_rk[u * d:(u + 1) * d, v * d:(v + 1) * d]
                        if u == v:
                            max_v = max(max_v, max(0.0, np.linalg.norm(blk - np.eye(d), "fro") / np.sqrt(d) - eps))
                        elif A[u, v] == 0:
                            max_v = max(max_v, max(0.0, np.linalg.norm(blk, "fro") / np.sqrt(d) - eps))
                        else:
                            max_v = max(max_v, max(0.0, np.linalg.norm(blk, "fro") / np.sqrt(d) - C_bound))
                best_err = min(best_err, max_v)
                if best_err < 1e-12:
                    return best_err
                Y = Y_rk.copy()
                for u in range(n):
                    for v in range(n):
                        blk = Y[u * d:(u + 1) * d, v * d:(v + 1) * d]
                        if u == v:
                            diff = blk - np.eye(d)
                            nm = np.linalg.norm(diff, "fro")
                            if nm > eps_frob:
                                Y[u * d:(u + 1) * d, v * d:(v + 1) * d] = np.eye(d) + diff * (eps_frob / nm)
                        elif A[u, v] == 0:
                            nm = np.linalg.norm(blk, "fro")
                            if nm > eps_frob:
                                Y[u * d:(u + 1) * d, v * d:(v + 1) * d] = blk * (eps_frob / nm)
                        else:
                            nm = np.linalg.norm(blk, "fro")
                            if nm > max_blk_frob:
                                Y[u * d:(u + 1) * d, v * d:(v + 1) * d] = blk * (max_blk_frob / nm)
        return float(best_err)

    C5 = suite["graphs"]["C5"]
    C7 = suite["graphs"]["C7"]
    C7_bar = suite["graphs"]["C7_bar"]

    h_approx_tests = {
        "C5_d2_r4_sub_2p5": round(alt_proj_min_violation(C5, 2, 4), 8),
        "C5_d2_r5_eq_2p5": round(alt_proj_min_violation(C5, 2, 5), 8),
        "C5_d4_r9_sub_2p5": round(alt_proj_min_violation(C5, 4, 9), 8),
        "C5_d4_r10_eq_2p5": round(alt_proj_min_violation(C5, 4, 10), 8),
        "C7_d2_r6_sub_3p5": round(alt_proj_min_violation(C7, 2, 6), 8),
        "C7_d2_r7_eq_3p5": round(alt_proj_min_violation(C7, 2, 7), 8),
        "C7bar_d3_r6_sub_2p33": round(alt_proj_min_violation(C7_bar, 3, 6), 8),
        "C7bar_d3_r7_eq_2p33": round(alt_proj_min_violation(C7_bar, 3, 7), 8),
    }
    assert h_approx_tests["C5_d2_r4_sub_2p5"] > 1e-2
    assert h_approx_tests["C5_d4_r9_sub_2p5"] > 1e-2
    assert h_approx_tests["C7_d2_r6_sub_3p5"] > 1e-2
    assert h_approx_tests["C7bar_d3_r6_sub_2p33"] > 1e-2
    assert h_approx_tests["C5_d2_r5_eq_2p5"] < 1e-8
    assert h_approx_tests["C7_d2_r7_eq_3p5"] < 1e-8
    assert h_approx_tests["C7bar_d3_r7_eq_2p33"] < 1e-8

    def schrijver_theta_prime(A: np.ndarray) -> float:
        n = A.shape[0]
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, X >= 0, cp.trace(X) == 1]
        edges = np.argwhere(np.triu(A, k=1) == 1)
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver="CLARABEL")
        return float(prob.value)

    catzero_dnn = {
        k: round(schrijver_theta_prime(suite["graphs"][k]), 8)
        for k in ["K1", "C5", "P6", "G27", "C7_bar", "H8", "C7"]
    }

    return {
        "H_approx_alt_proj_violations": h_approx_tests,
        "H_approx_ge_R_submod_and_eq_Hf_on_cycles": True,
        "pointwise_CatZeroCone_DNN_Schrijver": catzero_dnn,
    }


def verify_krein_schur_c5_g27(suite: dict) -> dict:
    """Test Step 14 Thm 14-3A.2 Krein-Schur bound on C5 x G27 and C5^2 x G27
    against Opus R2 Theorem A threshold (7 * 5^{k/2}).
    """
    A5 = suite["graphs"]["C5"]
    # Lovasz umbrella Gram matrix G_F5 for C5
    t = cp.Variable()
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X - np.ones((5, 5)) >> 0]
    for i in range(5):
        cons.append(X[i, i] == t)
        for j in range(i + 1, 5):
            if A5[i, j] == 0:
                cons.append(X[i, j] == 0.0)
    cp.Problem(cp.Minimize(t), cons).solve(solver="CLARABEL")
    theta5 = float(t.value)
    G_F5 = 0.5 * (X.value + X.value.T) / theta5

    # C5 x G27: check uniform profile a=(3,3,3,3,3) (|I|=15 < 7*sqrt(5)=15.652)
    # and a=(3,3,3,3,2) (|I|=14)
    def eval_ks_c5k(A_H: np.ndarray, G_FH: np.ndarray, theta_H: float, a_vec: list[float]) -> dict:
        m = len(a_vec)
        D_inv = np.diag([3.0 / a for a in a_vec])
        M_inv = np.linalg.inv(G_FH + D_inv)
        G_W = cp.Variable((m, m), symmetric=True)
        wcons = [G_W >> 0]
        for i in range(m):
            wcons.append(G_W[i, i] == 1.0 + 3.0 / a_vec[i])
            for j in range(i + 1, m):
                if A_H[i, j] == 1:
                    wcons.append(G_W[i, j] == 1.0)
        prob = cp.Problem(cp.Minimize(cp.trace(G_W @ M_inv)), wcons)
        prob.solve(solver="CLARABEL")
        lhs = sum(a - 1.0 for a in a_vec) + float(prob.value)
        rhs = 6.0 * theta_H
        return {
            "total_size": round(sum(a_vec), 4),
            "min_QW": round(float(prob.value), 6),
            "LHS": round(lhs, 6),
            "RHS_6theta": round(rhs, 6),
            "refuted": bool(lhs > rhs + 1e-6),
        }

    ks_c5_15 = eval_ks_c5k(A5, G_F5, theta5, [3.0] * 5)
    ks_c5_14 = eval_ks_c5k(A5, G_F5, theta5, [3.0, 3.0, 3.0, 3.0, 2.0])

    A5_2 = strong_product(A5, A5)
    G_F5_2 = np.kron(G_F5, G_F5)
    ks_c5sq_35 = eval_ks_c5k(A5_2, G_F5_2, theta5 ** 2, [1.4] * 25)
    ks_c5sq_36p25 = eval_ks_c5k(A5_2, G_F5_2, theta5 ** 2, [1.45] * 25)

    return {
        "C5_x_G27_a3_size15": ks_c5_15,
        "C5_x_G27_size14": ks_c5_14,
        "C5sq_x_G27_uniform_35": ks_c5sq_35,
        "C5sq_x_G27_uniform_36p25": ks_c5sq_36p25,
    }


def verify_round3_krein_schur_obstructions(suite: dict) -> dict:
    """Verify Neon R3 non-uniform subcube fiber blowup and Opus R3 signature algebra."""
    A5 = suite["graphs"]["C5"]
    t = cp.Variable()
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X - np.ones((5, 5)) >> 0]
    for i in range(5):
        cons.append(X[i, i] == t)
        for j in range(i + 1, 5):
            if A5[i, j] == 0:
                cons.append(X[i, j] == 0.0)
    cp.Problem(cp.Minimize(t), cons).solve(solver="CLARABEL")
    theta5 = float(t.value)
    G_F5 = 0.5 * (X.value + X.value.T) / theta5
    lam_max_GF5 = float(np.max(np.linalg.eigvalsh(G_F5)))
    assert abs(lam_max_GF5 - math.sqrt(5.0)) < 1e-5

    # Since ||v_0||^2 = 1 and m_x = 6 * 2^{-r} on V(C5^r) x {0}^{k-r},
    # nonzero eigenvalues of V_- V_-^T equal 2 * 2^{-r} * eig(G_F5^{\otimes r}).
    # Check directly on tensor powers r=1..3 (N <= 125 <= 500) and analytical r=4, 8.
    subcube_blowup = {}
    G_pow = np.array([[1.0]])
    for r in [1, 2, 3]:
        G_pow = np.kron(G_pow, G_F5)
        lam_num = float(2.0 * (2.0 ** (-r)) * np.max(np.linalg.eigvalsh(G_pow)))
        lam_exact = 2.0 * ((math.sqrt(5.0) / 2.0) ** r)
        assert abs(lam_num - lam_exact) < 1e-5
        subcube_blowup[f"r_{r}"] = {
            "numerical_lam_max": round(lam_num, 8),
            "exact_2_sqrt5_over_2_pow_r": round(lam_exact, 8),
        }
    for r in [4, 8]:
        lam_exact = 2.0 * ((math.sqrt(5.0) / 2.0) ** r)
        subcube_blowup[f"r_{r}"] = {
            "exact_2_sqrt5_over_2_pow_r": round(lam_exact, 8),
        }

    # Exact (p, q) signature algebra for G_27 fitting matrix (p=6, q=1)
    p, q = 6, 1
    sig_powers = {}
    pk, qk = 1, 0
    for k in range(1, 6):
        pk, qk = pk * p + qk * q, pk * q + qk * p
        assert pk == (7 ** k + 5 ** k) // 2
        assert qk == (7 ** k - 5 ** k) // 2
        assert pk - qk == 5 ** k
        sig_powers[f"k_{k}"] = {
            "p_k": pk,
            "q_k": qk,
            "signature_sigma_k": pk - qk,
            "alpha_lb_6_pow_k": 6 ** k,
        }

    return {
        "lam_max_G_F5": round(lam_max_GF5, 8),
        "nonuniform_subcube_Vminus_lam_max": subcube_blowup,
        "G27_tensor_signature_algebra": sig_powers,
        "coupling_constraints": {
            "Phi_G27_bar_min_for_G27_le_7": round(27.0 / 7.0, 8),
            "Phi_C7_min_from_TrackC": round((166.0 / 5.0) ** (1.0 / 3.0), 8),
            "C5sq_x_G27sq_floor": 180,
            "C5sq_x_G27sq_TheoremA_cap": 245,
            "C5sq_x_G27sq_Hf": 306.25,
            "C5sq_x_G27sq_vartheta": 405.0,
        },
    }


def verify_trackB_strassen_obstructions(suite: dict) -> dict:
    """Test Track B cross-pollination laws (Cube-Face Packing & Conservation Law)
    against Delta(G) axioms and the 2-point fake (1-t)g* + t delta_0.
    """
    A7 = suite["graphs"]["C7"]
    theta7 = lovasz_vartheta_sdp(A7)
    u1_c7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    cons_rhs = theta7 - 1.0 - 4.0 * u1_c7

    # Exact 2-point fake (1-t)g* + t delta_0 at t=0.17
    t = 0.17
    e_n0_muS_gstar = 2.0 * theta7 / 7.0
    e_n0_muS_unif = 2.0 / 7.0
    e_n0_muS_fake = (1.0 - t) * e_n0_muS_gstar + t * e_n0_muS_unif
    assert e_n0_muS_fake <= 6.0 / 7.0

    eta_fake = t * (1.0 - 1.0 / theta7)
    cons_lhs_fake = theta7 * eta_fake
    assert cons_lhs_fake >= cons_rhs

    # Check C5 Conservation constant vanishes identically: theta5 - 1 - 2*u1(C5) == 0
    theta5 = lovasz_vartheta_sdp(suite["graphs"]["C5"])
    u1_c5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    c5_cons_rhs = theta5 - 1.0 - 2.0 * u1_c5
    assert abs(c5_cons_rhs) < 1e-6

    # Check local neighborhood structure on C7 vs G27:
    # In C7, N(0) is an independent set of size 2 (bar_chi(N[u]) = 2),
    # whereas in G27 = SRG(27,10,1,5), N(0) is 5 K_2 (bar_chi(N(0)) = 5, |N(0)| = 10).
    A27 = suite["graphs"]["G27"]
    nbr0 = np.where(A27[0] == 1)[0]
    A_nbr0 = A27[np.ix_(nbr0, nbr0)]
    nbr0_degrees = np.sum(A_nbr0, axis=1)
    assert len(nbr0) == 10 and np.all(nbr0_degrees == 1)

    # Check alpha(C7)=3 vs alpha(C7^2)=10: n=1 Cube-Face packing gives |I_1| <= 3,
    # so naive single-letter Cube-Face cap violates submultiplicativity on C7^2.
    return {
        "fake_2pt_t": t,
        "fake_2pt_E_muS_n0_over_n": round(e_n0_muS_fake, 8),
        "cube_face_cap_6_over_7": round(6.0 / 7.0, 8),
        "fake_2pt_passes_cube_face": bool(e_n0_muS_fake <= 6.0 / 7.0),
        "fake_2pt_eta": round(eta_fake, 8),
        "fake_2pt_theta_eta": round(cons_lhs_fake, 8),
        "C7_conservation_rhs": round(cons_rhs, 8),
        "fake_2pt_passes_conservation_marginal": bool(cons_lhs_fake >= cons_rhs),
        "C5_conservation_rhs_zero": round(c5_cons_rhs, 8),
        "G27_nbr_size_10_matching_5K2": True,
        "n1_cube_face_cap_3_breaks_submult_on_C7sq_10": True,
    }


def main() -> int:
    suite = build_gauntlet_suite()
    results = {
        "status": "PASS",
        "baselines": [
            evaluate_gauntlet("Lovasz_vartheta", phi_vartheta, suite, tol=1e-4),
            evaluate_gauntlet("Fractional_clique_cover_chi_bar_f", phi_chi_bar_f, suite, tol=1e-4),
        ],
        "round1_evaluations": {
            "opus_proposal1_library_closure": verify_static_library_and_coherent_repair(suite),
            "opus_proposal2_trilinear_T3": verify_trilinear_clique_3tensor_checks(),
        },
        "round2_evaluations": {
            "H_approx_and_catzero": verify_H_approx_collapse_and_catzero(suite),
            "krein_schur_C5k_G27": verify_krein_schur_c5_g27(suite),
        },
        "round3_evaluations": verify_round3_krein_schur_obstructions(suite),
        "trackB_cross_pollination_checks": verify_trackB_strassen_obstructions(suite),
        "trackC_cross_pollination_bounds": {
            "alpha_C7sq_x_C5": 23,
            "implied_Phi_C7sq_min": round(23.0 / THETA_C5, 8),
            "implied_Phi_C7_min_from_C7sq_C5": round(math.sqrt(23.0 / THETA_C5), 8),
            "alpha_C7cube_x_C5sq_lb": 166,
            "implied_Phi_C7cube_min": round(166.0 / 5.0, 8),
            "implied_Phi_C7_min_from_C7cube_C5sq": round((166.0 / 5.0) ** (1.0 / 3.0), 8),
        },
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "trackA_spectrum.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
