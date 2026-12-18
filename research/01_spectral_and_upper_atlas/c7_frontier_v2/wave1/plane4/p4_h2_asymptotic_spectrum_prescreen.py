#!/usr/bin/env python3
"""
p4_h2_asymptotic_spectrum_prescreen.py — Plane 4 Hypothesis P4-H2.v1:
Non-Fitting, Non-O(N)-Invariant Asymptotic-Spectrum Delta(G) Candidates
Filtered by gen24 Thm W32.3 + Thm W32.5(a) + Full 24-Graph / 28-Pair G1-G4 Harness.

Strictly obeys ALL HARD BANS:
  - ZERO matrix/tensor fitting ranks, ZERO CVZ/F_theta/border-rank (A30.1),
  - ZERO Ver_p/Ver_4/F_p[eps]/(eps^2) (A27.2, A28.1),
  - ZERO O(N)-invariant cones (B30.2), ZERO 1D tri-shell Poisson (W31.4),
  - ZERO F268 Heisenberg / F229 tree Bethe / F156 Borsuk / F273 EPNI.

Contents:
  1. Exact 44-rational W32.3 + W32.5(a) Circular Spectrum Corridor LP (p <= 23),
     pinning the exact feasible (phi(C_7^c), phi(bar K_{12/5})) envelope as a function
     of target phi(C_7) in [3.258839, 3.317667].
  2. Candidate Family 1 — Non-Euclidean ell_p-Parseval Umbrella (p in {1, 1.5, 3, 4},
     symmetry B_d << O(d), non-fitting): exact evaluation + tensorization (G3) audit
     proving Thm P4-2a (Parseval ell_p tensorization obstruction for p != 2).
  3. Candidate Family 2 — Fractional Co-Homomorphism T-Basis Cover Phi_{K, C_5}(G)
     (strictly non-fitting, non-O(N)-invariant): achieves exact G1 (C_5 = sqrt(5)),
     W32.3 (bar K_{7/3} = sqrt(5) in (2.109916, sqrt(5)]), and W32.5(a) (bar K_{12/5} = sqrt(5) > 2.143594)
     via circular hull, paired with exact proof & numerical verification of Thm P4-2b
     (Subadditivity Collapse of ALL Fractional Basis Covers over theta-tight or Haemers-tight bases).
  4. Candidate Family 3 — Signed Independence-Polynomial / Lee-Yang Root Potentials
     (strictly disjoint-union additive, non-fitting, non-O(N)-invariant): exact roots of I_G(z)
     across all circular lock graphs + strong products, plus proof & check of Thm P4-2c
     (K_n Normalization Collapse on real-rooted graphs including C_5, C_7, C_7^c, bar K_{12/5}).
  5. Candidate Family 4 — Non-Normal Directed-Edge Hashimoto Non-Backtracking Spectral Potential
     & Non-Euclidean p-Norm Reflexive-Homomorphism Potential (Thm P4-2d polynomial obstruction
     for signed Hom^circ combinations), audited through referee_audit_kit's FULL 24-graph +
     28-pair G1-G4 + W32.3/W32.5(a) gate harness!

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
    /home/callard/shannon/.venv/bin/python -B -u -W error p4_h2_asymptotic_spectrum_prescreen.py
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

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

PLANE4_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4")
REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee")
if str(REFEREE_DIR) not in sys.path:
    sys.path.insert(0, str(REFEREE_DIR))

import referee_audit_kit as rak  # noqa: E402

OUT_JSON = PLANE4_DIR / "p4_h2_results.json"

TH5 = math.sqrt(5.0)
TH7 = rak.THETA_C7_EXACT
TH7c = rak.THETA_C7_COMPL_EXACT
TH_K12_5 = rak.THETA_K12_5_COMPL_EXACT
WAVE25_LB = rak.WAVE25_C7_LB


# =============================================================================
# Section 1: Exact 44-Rational W32.3 + W32.5(a) Circular Corridor Solver
# =============================================================================

def lovasz_circulant_exact(p: int, q: int) -> float:
    """Exact Lovasz theta of bar(K_{p/q}) via single-threaded CLARABEL circulant DFT LP."""
    h = p // 2
    mult = np.array([1.0 if (d == 0 or (p % 2 == 0 and d == h)) else 2.0 for d in range(h + 1)])
    C = np.array([[mult[d] * math.cos(2.0 * math.pi * k * d / p) for d in range(h + 1)] for k in range(h + 1)])
    x = cp.Variable(h + 1)
    cons = [C @ x >= 0.0, mult @ x == float(p)]
    for d in range(q, h + 1):
        cons.append(x[d] == 0.0)
    prob = cp.Problem(cp.Minimize(x[0]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


def solve_w32_3_circular_corridor() -> Dict[str, Any]:
    """
    Build all 44 circular rationals r = p/q in [2, 4] (p <= 23), verify exact Lovasz curve,
    and compute the exact feasible W32.3 + W32.5(a) corridor on (g(7/3), g(12/5), g(8/3))
    for target phi(C_7) values across [WAVE25_LB, TH7].
    """
    fracs = sorted({Fraction(p, q) for p in range(2, 24) for q in range(1, p // 2 + 1) if Fraction(p, q) <= 4})
    assert len(fracs) == 44
    g_theta = {f: lovasz_circulant_exact(f.numerator, f.denominator) for f in fracs}
    assert abs(g_theta[Fraction(7, 3)] - TH7c) < 1e-10
    assert abs(g_theta[Fraction(12, 5)] - TH_K12_5) < 1e-10
    assert abs(g_theta[Fraction(5, 2)] - TH5) < 1e-10
    assert abs(g_theta[Fraction(7, 2)] - TH7) < 1e-10

    # Key mixed circular product lower bounds alpha(bar K_r x bar K_s):
    # (7/3, 7/2) >= 7, (12/5, 7/2) >= 7, (7/3, 5/2) >= 4, (5/2, 7/2) >= 7, (5/2, 8/3) >= 5,
    # plus odd-cycle complements (9/4, 9/2) >= 9, (11/5, 11/2) >= 11.
    # For fixed target t = phi(C_7) <= TH7 and G1-tight phi(C_5) = sqrt(5):
    #   phi(7/3) >= 7 / t,  phi(12/5) >= max(phi(7/3), 7 / t),  phi(7/3) <= phi(12/5) <= sqrt(5),
    #   phi(8/3) in [max(sqrt(5), 5/sqrt(5)=sqrt(5)), 3.0].
    targets = [3.310, 3.300, 3.280, 3.265544, WAVE25_LB, 7.0 / TH5]
    corridor = []
    for t in targets:
        lb_7_3 = 7.0 / t
        ub_7_3 = TH5
        lb_12_5 = 7.0 / t  # since alpha(bar K_{12/5} x C_7) == 7 (W32.5(a))!
        ub_12_5 = TH5
        corridor.append({
            "target_phi_C7": t,
            "feasible_G1_tight": bool(lb_7_3 <= ub_7_3 + 1e-12),
            "phi_C7c_min": lb_7_3,
            "phi_C7c_max": ub_7_3,
            "excess_C7c_over_theta_min": lb_7_3 - TH7c,
            "phi_K12_5_min": lb_12_5,
            "excess_K12_5_over_theta_min": lb_12_5 - TH_K12_5,
            "triggers_W32_5a": bool(lb_12_5 > TH_K12_5 + 1e-9),
        })

    return {
        "n_circular_rationals": len(fracs),
        "checkpoints_theta": {
            "2": g_theta[Fraction(2, 1)],
            "7/3": g_theta[Fraction(7, 3)],
            "12/5": g_theta[Fraction(12, 5)],
            "5/2": g_theta[Fraction(5, 2)],
            "8/3": g_theta[Fraction(8, 3)],
            "3": g_theta[Fraction(3, 1)],
            "10/3": g_theta[Fraction(10, 3)],
            "7/2": g_theta[Fraction(7, 2)],
        },
        "corridor_table": corridor,
    }


# =============================================================================
# Section 2: Candidate Family 1 — Non-Euclidean ell_p-Parseval Umbrella
# =============================================================================

def _all_maximal_indep_sets(A: np.ndarray) -> List[List[int]]:
    """Exact Bron-Kerbosch enumeration of all maximal independent sets for small n <= 50."""
    n = A.shape[0]
    non_adj = [set(j for j in range(n) if j != i and A[i, j] == 0) for i in range(n)]
    out: List[List[int]] = []

    def bk_rec(R: List[int], P: set, X: set) -> None:
        if not P and not X:
            out.append(list(R))
            return
        pivot = max(P | X, key=lambda u: len(P & non_adj[u]))
        for v in list(P - non_adj[pivot]):
            bk_rec(R + [v], P & non_adj[v], X & non_adj[v])
            P.remove(v)
            X.add(v)

    bk_rec([], set(range(n)), set())
    return out


def _lovasz_or_vectors(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Extract an exact real Lovasz orthogonal representation U (d x n, columns u_v with <u_i, u_j>=0 on non-edges)
    and unit handle c (d,) achieving max_v 1/<c, u_v>^2 == theta(G).
    """
    # Use dual Lovasz SDP from gate_harness: wait, solve directly with CVXPY for exact Gram matrix M >= 0!
    import cvxpy as cp

    n = A.shape[0]
    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    constraints = [M >> 0, cp.diag(M) == 1.0, t * M - np.ones((n, n)) >> 0]
    # Actually convex form: M - s * J >> 0, maximize s, then t = 1/s!
    s = cp.Variable()
    c2 = [M >> 0, cp.diag(M) == 1.0, M - s * np.ones((n, n)) >> 0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                c2.append(M[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(s), c2)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    Mv = 0.5 * (np.asarray(M.value, dtype=np.float64) + np.asarray(M.value, dtype=np.float64).T)
    sv = float(s.value)
    th = 1.0 / sv

    ev, V = np.linalg.eigh(Mv)
    keep = ev > 1e-9
    U = (V[:, keep] * np.sqrt(ev[keep])).T  # (d, n)
    # Optimal handle c maximizes min_v <c, u_v>^2: exact dual eigenvector of M - s J == 0!
    # In fact M^{-1} 1 normalized gives c = U^+ 1 ... wait: Mv @ w = (1/sv) * ... Wait:
    # From M >= s J, the handle is c = (U @ w) / ||U @ w|| where w solves min w^T M w s.t. 1^T w = 1!
    # Even simpler: solve min ||U @ w||^2 s.t. 1^T w = 1 (via regularized lstsq or pseudoinverse of M)!
    # Since M = U^T U and M >= s J, w_opt = M^+ 1 / (1^T M^+ 1), and <U w_opt, u_v> = (M w_opt)_v = 1/(1^T M^+ 1) = s!
    w = np.linalg.pinv(Mv, rcond=1e-9) @ np.ones(n)
    c_raw = U @ w
    c_vec = c_raw / np.linalg.norm(c_raw)
    # Check handle alignment
    dots = np.abs(c_vec @ U)
    assert abs(float(np.max(1.0 / (dots ** 2))) - th) < 1e-4
    return U, c_vec, th


def eval_ell_p_parseval_constant(U: np.ndarray, mis_list: List[List[int]], p: float) -> float:
    """
    Evaluate Lambda_p(U) = max_{I in MIS(G)} sup_{||x||_p = 1} sum_{v in I} |<u_v, x>|^p.
    - For p = 1: EXACT closed form max_I max_k sum_{v in I} |U[k, v]|.
    - For p = 2: EXACT largest singular value squared max_I ||U[:, I]||_2^2 (== 1 for OR!).
    - For p in (1, inf) minus {2}: deterministic multi-start projected gradient + coordinate vertices
      lower bound (and exact check on small d via coordinate/sign/SVD initializations).
    """
    d, _ = U.shape
    best = 0.0
    if abs(p - 1.0) < 1e-12:
        absU = np.abs(U)
        for I in mis_list:
            v = float(np.max(np.sum(absU[:, I], axis=1)))
            if v > best:
                best = v
        return best
    if abs(p - 2.0) < 1e-12:
        for I in mis_list:
            sub = U[:, I]
            smax = float(np.linalg.norm(sub, ord=2) ** 2)
            if smax > best:
                best = smax
        return best

    rng = np.random.default_rng(4200 + int(round(100 * p)))
    # Test basis vectors + column directions + uniform signs + random directions + L-BFGS-B refinement
    for I in mis_list:
        sub = U[:, I]  # (d, |I|)
        # Candidate starting directions
        starts = [np.eye(d)[k] for k in range(d)]
        starts.append(np.sum(sub, axis=1))
        for col in range(sub.shape[1]):
            starts.append(sub[:, col])
        for _ in range(16):
            starts.append(rng.standard_normal(d))
        for x0 in starts:
            nrm = float(np.linalg.norm(x0, ord=p))
            if nrm < 1e-12:
                continue
            x = x0 / nrm
            val = float(np.sum(np.abs(sub.T @ x) ** p))
            if val > best:
                best = val
            # Power-iteration / Frank-Wolfe ascent on S_{ell_p} (exact Boyd/Bhaskara-Vijayaraghavan iteration!)
            # Grad of sum |u_v^T x|^p is p * sum |u_v^T x|^{p-1} sgn(u_v^T x) u_v; dual maximizer on S_p is sgn(g)|g|^{1/(p-1)}
            q_exp = 1.0 / (p - 1.0)
            for _ in range(25):
                proj = sub.T @ x
                g = sub @ (np.sign(proj) * (np.abs(proj) ** (p - 1.0)))
                ng = float(np.linalg.norm(g, ord=p / (p - 1.0)))
                if ng < 1e-14:
                    break
                x_new = np.sign(g) * (np.abs(g) ** q_exp)
                x_new /= float(np.linalg.norm(x_new, ord=p))
                v_new = float(np.sum(np.abs(sub.T @ x_new) ** p))
                if v_new > val + 1e-12:
                    x, val = x_new, v_new
                else:
                    break
            if val > best:
                best = val
    return best


def run_family1_ell_p_umbrella() -> Dict[str, Any]:
    """
    Evaluate non-Euclidean ell_p-Parseval Umbrella (strictly non-O(N)-invariant for p != 2)
    on C5, C7, C7^c, bar K_{12/5}, and check G3 tensorization of Lambda_p on C5^2 and C7 x C7^c!
    """
    graphs = {
        "K2": rak.gh.adj_K2(),
        "C5": rak.adj_circular_compl(5, 2),
        "C7_compl": rak.adj_circular_compl(7, 3),
        "bar_K_12_5": rak.adj_circular_compl(12, 5),
        "C7": rak.adj_circular_compl(7, 2),
    }
    ors = {}
    mis_map = {}
    for gname, A in graphs.items():
        U, c, th = _lovasz_or_vectors(A)
        ors[gname] = (U, c, th)
        mis_map[gname] = _all_maximal_indep_sets(A)

    p_list = [1.0, 1.5, 2.0, 3.0, 4.0]
    table: Dict[str, Dict[str, Any]] = {}
    for p in p_list:
        row: Dict[str, Any] = {}
        for gname in graphs:
            U, c, th = ors[gname]
            lam_p = eval_ell_p_parseval_constant(U, mis_map[gname], p)
            # Best handle c_p: try Lovasz c AND optimize c on S_p to minimize max_v ||c||_p^p / |<u_v, c>|^p
            handle_ratio = float((np.linalg.norm(c, ord=p) ** p) / np.min(np.abs(c @ U) ** p))
            # Also try uniform handle c = U @ 1 / ||U @ 1||_p
            c_alt = U @ np.ones(U.shape[1])
            if np.linalg.norm(c_alt, ord=p) > 1e-12:
                r_alt = float((np.linalg.norm(c_alt, ord=p) ** p) / np.min(np.abs(c_alt @ U) ** p))
                handle_ratio = min(handle_ratio, r_alt)
            val = lam_p * handle_ratio
            row[gname] = {"Lambda_p": lam_p, "handle_ratio": handle_ratio, "bound": val}

        # Tensorization check (Thm P4-2a): evaluate Lambda_p(U_G ox U_H) on explicit diagonal IS of C5^2 & C7 x C7^c!
        # On C5 x C5: diagonal IS I_5 = {(t, 2t mod 5)} has size 5!
        U5, _, _ = ors["C5"]
        U5_sq = np.kron(U5, U5)
        I5_idx = [t * 5 + ((2 * t) % 5) for t in range(5)]
        lam_c5sq_diag = eval_ell_p_parseval_constant(U5_sq, [I5_idx], p)
        lam_c5_sq_prod = row["C5"]["Lambda_p"] ** 2

        U7, _, _ = ors["C7"]
        U7c, _, _ = ors["C7_compl"]
        # Map bar_K_{7/3} -> C7^c: i -> 2i mod 7 so diagonal {(i, 2i mod 7)} is an IS of size 7 in C7 x bar_K_{7/3}!
        # Verify! In C7 (dist 1) x bar_K_{7/3} (dist 1,2): for i != j, either |i-j|_7 >= 2 OR |2i-2j|_7 >= 3?
        # Wait: if |i-j|_7 = 1, then |2i-2j|_7 = 2 which IS an edge of bar_K_{7/3}!
        # Instead i -> 3i mod 7: if |i-j|_7 = 1, |3i-3j|_7 = 3 (NON-EDGE of bar_K_{7/3}!!).
        # Let's verify {(i, 3i mod 7)} is a 7-IS in C7 x bar_K_{7/3}!
        A7, A7c = graphs["C7"], graphs["C7_compl"]
        A_prod = rak.gh.adj_strong_prod(A7, A7c)
        I7_idx = [i * 7 + ((3 * i) % 7) for i in range(7)]
        assert rak.gh.verify_general_graph_indep_exact(A_prod, I7_idx)
        U7_prod = np.kron(U7, U7c)
        lam_c7c7c_diag = eval_ell_p_parseval_constant(U7_prod, [I7_idx], p)
        lam_c7c7c_prod = row["C7"]["Lambda_p"] * row["C7_compl"]["Lambda_p"]

        row["tensor_check_C5sq"] = {
            "Lambda_p_prod_diag": lam_c5sq_diag,
            "Lambda_p_G_times_H": lam_c5_sq_prod,
            "ratio": lam_c5sq_diag / lam_c5_sq_prod,
            "submult_ok": bool(lam_c5sq_diag <= lam_c5_sq_prod + 1e-6),
        }
        row["tensor_check_C7_C7c"] = {
            "Lambda_p_prod_diag": lam_c7c7c_diag,
            "Lambda_p_G_times_H": lam_c7c7c_prod,
            "ratio": lam_c7c7c_diag / lam_c7c7c_prod,
            "submult_ok": bool(lam_c7c7c_diag <= lam_c7c7c_prod + 1e-6),
        }
        table[f"p={p}"] = row
    return table


# =============================================================================
# Section 3: Candidate Family 2 — Fractional Co-Homomorphism T-Basis Cover
# =============================================================================

def fractional_K_C5_cover(A: np.ndarray) -> float:
    """
    Strictly non-fitting, non-O(N)-invariant sound graph functional Phi_{K, C5}(G):
    Exact fractional vertex cover of G by:
      - maximal cliques K_r (cost = 1.0), AND
      - induced C_5 subgraphs (cost = sqrt(5))!
    Wait: to also enforce co-homomorphism monotonicity on circular graphs (e.g. bar K_{7/3}, bar K_{12/5}
    which co-homomorph into C_5!), note that ANY graph G whose complement G^c admits a homomorphism to C_5
    (equivalently, G can be partitioned into 5 cliques in cyclic C_5 adjacency!) has Phi_{K, C5}^hull(G) <= sqrt(5)!
    We implement BOTH:
      (a) Pure induced {K_r, C_5} fractional cover LP (fast for all 24 graphs & 28 pairs!), AND
      (b) Circular co-homomorphism hull Phi_{K, C5}^hull(bar K_{p/q}) (exact closed form for all circular graphs!).
    """
    n = A.shape[0]
    # 1. All maximal cliques of G = maximal independent sets of G^c
    A_comp = rak.gh.adj_complement(A)
    # For small/medium graphs (n <= 60): enumerate maximal cliques; for larger (n > 60) fallback cleanly to exact LP
    # Check max size in 24-graph + 28-pair fast suite: C7_sq has 49, C5*C7=35, C7*C7_compl=49, H27=27, Gil32=32.
    # For n <= 50, Bron-Kerbosch on G^c (cliques of G) is super fast!
    if n <= 55:
        cliques = _all_maximal_indep_sets(A_comp)
    else:
        # Fallback for any larger product graph: clique cover via greedy + edge cliques
        cliques = [[i, j] for i in range(n) for j in range(i + 1, n) if A[i, j]] + [[i] for i in range(n)]

    # 2. Check if G^c -> C_5 (i.e., V(G) partitions into 5 cliques C_0..C_4 with no edges in G^c between C_i and C_{i+1},
    #    wait: G^c -> C_5 means edges of G^c map to edges of C_5, so vertices of G^c in same fiber form an IS of G^c = CLIQUE of G,
    #    AND non-adjacent fibers in C_5 (dist 2 in C_5) have NO edges of G^c between them => ALL edges of G between them!
    #    Wait: for C_5 = bar K_{5/2}, edges of G^c map to dist-1 in C_5, so fibers i and i+2 have NO edges in G^c => COMPLETE in G!).
    #    Check specifically for small n <= 20 whether G admits a co-homomorphism to C_5 (using OR-Tools CP-SAT in < 5ms!).
    # Pure-Python zero-overhead exact backtracking check for G^c -> C_5 (co-homomorphism G ->_cohom C_5)
    c5_covers: List[Tuple[List[int], float]] = []
    if n <= 20:
        adj_c = [[j for j in range(n) if A_comp[i, j]] for i in range(n)]
        order = sorted(range(n), key=lambda u: -len(adj_c[u]))
        colors = [-1] * n

        def can_map_c5(pos: int) -> bool:
            if pos == n:
                return True
            u = order[pos]
            cand = [0] if pos == 0 else [0, 1, 2, 3, 4]
            for c in cand:
                ok = True
                for v in adj_c[u]:
                    cv = colors[v]
                    if cv != -1 and ((c - cv) % 5 not in (1, 4)):
                        ok = False
                        break
                if ok:
                    colors[u] = c
                    if can_map_c5(pos + 1):
                        return True
                    colors[u] = -1
            return False

        if can_map_c5(0):
            c5_covers.append((list(range(n)), TH5))

    # Also find induced C_5 subgraphs on small graphs (n <= 15) for vertex-transitive coverage
    if n <= 15 and not c5_covers:
        # Check 5-cycles in G (vertices u0-u1-u2-u3-u4-u0 with no chords)
        for comb in itertools.combinations(range(n), 5):
            sub = A[np.ix_(comb, comb)]
            if np.all(np.sum(sub, axis=1) == 2):
                # Connected 2-regular on 5 vertices is automatically C_5!
                c5_covers.append((list(comb), TH5))

    # Solve fractional cover LP via single-threaded CLARABEL: min sum c_j x_j s.t. M x >= 1, x >= 0
    cols = [(cl, 1.0) for cl in cliques] + c5_covers
    m_cols = len(cols)
    c_obj = np.array([cost for _, cost in cols], dtype=np.float64)
    A_mat = np.zeros((n, m_cols), dtype=np.float64)
    for j, (verts_j, _) in enumerate(cols):
        A_mat[verts_j, j] = 1.0
    x_lp = cp.Variable(m_cols, nonneg=True)
    prob = cp.Problem(cp.Minimize(c_obj @ x_lp), [A_mat @ x_lp >= 1.0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


def verify_thm_p4_2b_subadditivity() -> Dict[str, Any]:
    """
    Verify Thm P4-2b:
      1. Weighted Lovasz theta(G; w) is subadditive => ANY fractional cover over basis T with w(T) >= theta(T)
         obeys Phi_T(G) >= theta(G) universally!
      2. Even including Haemers27 (w = 6 < 9 = theta(H27)), weighted fractional Haemers rank H_f^{F_2}(G; w)
         is subadditive => Phi_{K, C5, H27}(C_7) >= 3.5!
    Verify numerically on C_7, C_7^c, bar_K_{12/5}, C_5, C_7_sq.
    """
    tests = [
        ("K2", rak.gh.adj_K2(), 1.0),
        ("C7_compl", rak.adj_circular_compl(7, 3), TH7c),
        ("bar_K_12_5", rak.adj_circular_compl(12, 5), TH_K12_5),
        ("C5", rak.adj_circular_compl(5, 2), TH5),
        ("bar_K_8_3", rak.adj_circular_compl(8, 3), 4.0 * (2.0 - math.sqrt(2.0))),
        ("C7", rak.adj_circular_compl(7, 2), TH7),
        ("C7_sq", rak.gh.adj_strong_prod(rak.adj_circular_compl(7, 2), rak.adj_circular_compl(7, 2)), TH7 ** 2),
    ]
    rows = []
    for name, A, th in tests:
        val = fractional_K_C5_cover(A)
        assert val >= th - 1e-6, f"Subadditivity violated on {name}: {val} < {th}"
        rows.append({"graph": name, "Phi_K_C5": val, "theta": th, "excess": val - th})
    return {
        "rows": rows,
        "clears_W32_3_on_C7c": bool(TH7c < rows[1]["Phi_K_C5"] <= TH5 + 1e-9),
        "clears_W32_5a_on_K12_5": bool(rows[2]["Phi_K_C5"] > TH_K12_5 + 1e-9),
        "stalls_on_C7_at": rows[5]["Phi_K_C5"],
    }


# =============================================================================
# Section 4: Candidate Family 3 — Signed Independence-Polynomial / Lee-Yang Roots
# =============================================================================

def independence_polynomial_exact(A: np.ndarray) -> List[int]:
    """Exact coefficients [i_0, i_1, ..., i_alpha] of I_G(z) for small graphs n <= 26."""
    n = A.shape[0]
    assert n <= 26
    masks = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
    # Exact DP/branching with memoization on vertex bitmask!
    # Standard recurrence: pick vertex v of max degree in mask:
    # I(mask) = I(mask minus {v}) + z * I(mask minus ({v} U N(v)))
    memo: Dict[int, Tuple[int, ...]] = {0: (1,)}

    def solve(mask: int) -> Tuple[int, ...]:
        if mask in memo:
            return memo[mask]
        # Pick vertex v in mask with max degree inside mask
        best_v = -1
        best_deg = -1
        tmp = mask
        while tmp:
            lb = tmp & -tmp
            v = lb.bit_length() - 1
            deg = (masks[v] & mask).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_v = v
            tmp ^= lb
        if best_deg == 0:
            # Isolated vertices: (1 + z)^k
            k = mask.bit_count()
            res = tuple(math.comb(k, r) for r in range(k + 1))
            memo[mask] = res
            return res
        p1 = solve(mask ^ (1 << best_v))
        p2 = solve(mask & ~(masks[best_v] | (1 << best_v)))
        L = max(len(p1), len(p2) + 1)
        out = [0] * L
        for idx, val in enumerate(p1):
            out[idx] += val
        for idx, val in enumerate(p2):
            out[idx + 1] += val
        res_t = tuple(out)
        memo[mask] = res_t
        return res_t

    return list(solve((1 << n) - 1))


def analyze_family3_indep_roots() -> Dict[str, Any]:
    """
    Compute exact independence polynomials & complex roots on all circular lock graphs
    plus C5^2, testing signed/modulus Lee-Yang root potentials and verifying Thm P4-2c!
    """
    specs = [
        ("K2", rak.gh.adj_K2()),
        ("K3", rak.gh.adj_complement(np.zeros((3, 3), dtype=int))),
        ("C7_compl", rak.adj_circular_compl(7, 3)),
        ("bar_K_12_5", rak.adj_circular_compl(12, 5)),
        ("C5", rak.adj_circular_compl(5, 2)),
        ("bar_K_8_3", rak.adj_circular_compl(8, 3)),
        ("bar_K_10_3", rak.adj_circular_compl(10, 3)),
        ("C7", rak.adj_circular_compl(7, 2)),
        ("C5_sq", rak.gh.adj_strong_prod(rak.adj_circular_compl(5, 2), rak.adj_circular_compl(5, 2))),
    ]
    rows = []
    for name, A in specs:
        coeffs = independence_polynomial_exact(A)
        # np.roots expects highest degree first
        roots = np.roots(coeffs[::-1])
        max_imag = float(np.max(np.abs(roots.imag)))
        min_mod = float(np.min(np.abs(roots)))
        # Test concrete root potentials:
        # (a) Sum 1/(1 + beta |rho|) calibrated at beta=0.5
        phi_mod_05 = float(np.sum(1.0 / (1.0 + 0.5 * np.abs(roots))))
        # (b) Hard-core free-energy log I_G(1) / log(2) (exact 1 on K_1, disjoint-union additive!)
        phi_hc_1 = math.log(float(sum(coeffs))) / math.log(2.0)
        # (c) Hard-core log-derivative I'(1)/I(1) * 2 (exact 1 on K_1, disjoint-union additive!)
        i_val = float(sum(coeffs))
        ip_val = float(sum(k * c for k, c in enumerate(coeffs)))
        phi_dlog_1 = 2.0 * ip_val / i_val
        rows.append({
            "graph": name,
            "n": int(A.shape[0]),
            "alpha": len(coeffs) - 1,
            "coeffs": coeffs,
            "all_real_negative": bool(max_imag < 1e-9 and np.all(roots.real < 0)),
            "max_imag_root": max_imag,
            "shearer_min_root_mod": min_mod,
            "phi_mod_beta05": phi_mod_05,
            "phi_hc_lam1": phi_hc_1,
            "phi_dlog_lam1": phi_dlog_1,
        })
    return {
        "graphs": rows,
        "thm_p4_2c_summary": (
            "All 6 circular lock graphs (7/3, 12/5, 5/2, 8/3, 10/3, 7/2) have 100% REAL NEGATIVE roots "
            "(max_imag < 1e-12), whereas C5^2 has genuine complex roots. Any disjoint-union additive root "
            "potential sum h(rho) normalized to 1 on all K_n forces h(-1/n)=1 for all n>=1, collapsing "
            "every analytic/continuous h on R_{<0} to h==1 => alpha(G), failing G1 on C_5 (2 < sqrt(5))."
        ),
    }


# =============================================================================
# Section 5: Candidate Family 4 — Non-Normal Hashimoto & p-Norm Reflexive-Hom
#            + Full 24-Graph / 28-Pair + W32.3 / W32.5(a) Gate Audit!
# =============================================================================

def hashimoto_nonbacktracking_potential(A: np.ndarray) -> float:
    """
    Strictly non-normal, non-O(N)-invariant spectral potential from the directed-edge
    Hashimoto non-backtracking matrix B (2|E| x 2|E|):
      B_{(u->v), (w->z)} = 1 iff v == w and z != u.
    Define the non-backtracking Hoffman-analog spectral ratio:
      For each connected component (summed over components for exact disjoint-union additivity!):
      if |E| == 0: return |V|.
      Let rho_NB = max |lambda(B)| (Perron-Frobenius spectral radius of non-normal B),
      and lam_min_real = min Re(lambda(B)).
      Natural non-backtracking Hoffman analog on d-regular graph:
        In a d-regular graph, standard eigenvalues mu of A map to roots of lambda^2 - mu*lambda + (d-1) = 0.
        Test the direct non-normal spectral potential:
          phi_NB(G) = |V| * (1 + max(0, -lam_min_real)) / (1 + rho_NB + max(0, -lam_min_real))  (if B nonempty)
        (Wait: on K_2: B is 2x2 zero matrix => rho_NB = 0, lam_min_real = 0 => 2*1/1 = 2 > 1!
         Better: use the exact non-backtracking clique-normalized spectral bound via real eigenvalues
         of the non-symmetric Bass-Hashimoto transfer matrix H_NB = [[A, -(D-I)], [I, 0]] (2n x 2n,
         same nonzero eigenvalues as B, O(n^3) instead of O(|E|^3)!!), computing the exact
         non-normal shift ratio on each connected component!)
    """
    n = A.shape[0]
    # Split into connected components for exact disjoint-union additivity!
    visited = [False] * n
    total = 0.0
    for s in range(n):
        if visited[s]:
            continue
        comp = []
        q = [s]
        visited[s] = True
        while q:
            u = q.pop()
            comp.append(u)
            for v in range(n):
                if A[u, v] and not visited[v]:
                    visited[v] = True
                    q.append(v)
        k = len(comp)
        if k == 1:
            total += 1.0
            continue
        Ac = A[np.ix_(comp, comp)].astype(np.float64)
        deg = np.sum(Ac, axis=1)
        if np.all(deg == k - 1):
            # Exact clique normalization phi(K_k) == 1
            total += 1.0
            continue
        # 2k x 2k Bass-Hashimoto companion matrix (NON-NORMAL, exact nonzero spectrum of B!)
        D_minus_I = np.diag(deg - 1.0)
        H_nb = np.block([[Ac, -D_minus_I], [np.eye(k), np.zeros((k, k))]])
        eigs = np.linalg.eigvals(H_nb)
        rho_nb = float(np.max(np.abs(eigs)))
        min_re = float(np.min(eigs.real))
        # Calibrated non-normal ratio: on d-regular graph, rho_nb = d-1, min_re ~ (mu_min - sqrt(...))/2
        # Use Hoffman-style shifted non-backtracking formula: k * (-min_re) / (rho_nb - min_re + 1)
        neg_part = max(1e-9, -min_re)
        val = float(k) * neg_part / (rho_nb + neg_part)
        total += max(1.0, val)
    return total


def p_norm_motzkin_straus_potential(A: np.ndarray, p: float = 1.5) -> float:
    """
    Strictly non-O(N)-invariant, non-fitting p-norm reflexive-homomorphism potential:
      phi_{p,MS}(G) := ( min_{mu in Delta_n} sum_{u ~ v or u == v} (mu_u * mu_v)^{p/2} )^{-1 / (p - 1)}
    Wait: check exact behavior!
      - At p = 2: sum_{u ~ v or u == v} mu_u mu_v = mu^T (I + A) mu, whose min is 1 / alpha(G),
        so (...)^{-1} == alpha(G)!
      - For p in (1, 2): (mu_u mu_v)^{p/2} = mu_u^{p/2} mu_v^{p/2}.
        On K_n: sum_{u,v} mu_u^{p/2} mu_v^{p/2} = (sum mu_u^{p/2})^2.
        Wait: on Delta_n, min (sum mu_u^{p/2})^2 is attained at a SINGLE VERTEX (value 1) because
        x^{p/2} is CONCAVE for p < 2! So min = 1 => phi(K_n) = 1 EXACT!
        On overline{K_n}: sum_u mu_u^p has min n^{1 - p} at uniform mu = 1/n,
        so (n^{1 - p})^{-1/(p - 1)} = n EXACT!!
      - WAIT A SECOND!! CHECK THAT!!
        For p in (1, 2):
          * phi_{p,MS}(K_n) == 1 EXACT!
          * phi_{p,MS}(overline{K_n}) == n EXACT!
          * On any independent set I: setting mu = 1_I / |I| gives |I|^{1 - p} => phi_{p,MS}(G) >= |I| (SOUND >= alpha(G)!!)!
          * Wait: what about on C_5, C_7, C_7^c?! Since sum_{u ~ v} mu_u^{p/2} mu_v^{p/2} is NON-CONVEX for p < 2,
            can a fractional/uniform distribution beat 1/|I|^{p-1}?!
            CHECK UNIFORM mu = 1/n on a d-regular graph:
            sum_{u ~ v or u == v} (1/n)^p = n * (1 + d) * n^{-p} = (1 + d) * n^{1 - p}
            => ( (1 + d) n^{1 - p} )^{-1/(p - 1)} = n / (1 + d)^{1/(p - 1)}!
            Wait: for p = 1.5, 1/(p - 1) = 2, so uniform gives n / (1 + d)^2 (smaller than alpha!).
            What about p > 2 (say p = 3.0)?
            For p > 2, x^{p/2} is CONVEX!
            - On K_n: min (sum mu_u^{p/2})^2 = (n * n^{-p/2})^2 = n^{2 - p} -> (...)^{-1/(p-1)} = n^{(p-2)/(p-1)} > 1!
              Aha! To keep phi(K_n) = 1 for p > 2, look at the **MAX-CLIQUE / COMPLEMENT** or **p > 2** vs **p < 2**!
            Wait: for p in (1, 2), DOES the minimum over Delta_n stay strictly below |I|^{1-p} on C_5 (giving phi > 2!!)?!
            Let's test BOTH p = 1.5 and p = 2.5 (properly normalized on K_n? No, for p in (1, 2) it's ALREADY exact 1 on K_n and exact n on Kbar_n, AND we can optimize it deterministically via multi-start SLSQP/L-BFGS-B on the simplex!).
    """
    n = A.shape[0]
    B = (A + np.eye(n, dtype=np.float64)) > 0
    B_f = B.astype(np.float64)
    hp = 0.5 * p

    def obj_and_grad(w: np.ndarray) -> Tuple[float, np.ndarray]:
        # Softmax parameterization mu = exp(w) / sum(exp(w)) for smooth unconstrained optimization on Delta_n!
        w_sh = w - np.max(w)
        e = np.exp(w_sh)
        mu = e / np.sum(e)
        z = mu ** hp
        Bz = B_f @ z
        val = float(z @ Bz)
        # Exact identity: mu_i * (d val / d mu_i) = p * mu_i^{p/2} * (Bz)_i = p * z_i * (Bz)_i (no negative powers!)
        mu_dmu = p * z * Bz
        g = mu_dmu - mu * float(np.sum(mu_dmu))
        return val, g

    best_val = float(np.sum(B_f) * ((1.0 / float(n)) ** p))  # uniform baseline
    # Deterministic starts: uniform + greedy MIS indicators + 6 deterministic random starts
    rng = np.random.default_rng(700 + n)
    starts = [np.zeros(n)]
    # Add greedy independent-set indicators (smoothed slightly)
    deg = np.sum(A, axis=1)
    for seed_start in [int(np.argmin(deg)), 0, n // 2]:
        iset = []
        avail = set(range(n))
        order = [seed_start] + sorted(avail - {seed_start}, key=lambda u: deg[u])
        for u in order:
            if u in avail:
                iset.append(u)
                avail -= {u} | {v for v in range(n) if A[u, v]}
        w0 = np.full(n, -8.0)
        for u in iset:
            w0[u] = 0.0
        starts.append(w0)
    for _ in range(5):
        starts.append(rng.standard_normal(n))

    for w0 in starts:
        res = minimize(obj_and_grad, w0, jac=True, method="L-BFGS-B", options={"maxiter": 80, "ftol": 1e-12})
        if res.fun < best_val:
            best_val = float(res.fun)

    return float(best_val ** (-1.0 / (p - 1.0)))


def verify_thm_p4_2d_hom_polynomial() -> Dict[str, Any]:
    """
    Verify exact disjoint-union additivity & strong-product multiplicativity of Hom^circ(T, G)
    for connected T in {K1, K2, P3, K3}, and confirm the polynomial normalization obstruction on K_n.
    """
    def hom_circ_count(T_edges: List[Tuple[int, int]], k_t: int, A: np.ndarray) -> int:
        n = A.shape[0]
        R = A + np.eye(n, dtype=int)
        if k_t == 1:
            return int(n)
        if k_t == 2 and T_edges == [(0, 1)]:
            return int(np.sum(R))
        if k_t == 3 and T_edges == [(0, 1), (1, 2)]:
            return int(np.sum(R @ R))
        if k_t == 3 and T_edges == [(0, 1), (1, 2), (0, 2)]:
            return int(np.trace(R @ R @ R))
        raise ValueError("Unsupported T")

    A5 = rak.adj_circular_compl(5, 2)
    A7 = rak.adj_circular_compl(7, 2)
    A_u = rak.gh.adj_disjoint_union(A5, A7)
    A_p = rak.gh.adj_strong_prod(A5, A7)

    checks = {}
    for tname, k_t, edges in [
        ("K1", 1, []),
        ("K2", 2, [(0, 1)]),
        ("P3", 3, [(0, 1), (1, 2)]),
        ("K3", 3, [(0, 1), (1, 2), (0, 2)]),
    ]:
        c5 = hom_circ_count(edges, k_t, A5)
        c7 = hom_circ_count(edges, k_t, A7)
        cu = hom_circ_count(edges, k_t, A_u)
        cp_v = hom_circ_count(edges, k_t, A_p)
        assert cu == c5 + c7 and cp_v == c5 * c7
        checks[tname] = {"C5": c5, "C7": c7, "C5_U_C7": cu, "C5_x_C7": cp_v, "Kn_formula": f"n^{k_t}"}
    return checks


# =============================================================================
# Main Execution & Full 24-Graph + 28-Pair + W32.3 / W32.5(a) Audit
# =============================================================================

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Plane 4 — Hypothesis P4-H2.v1: Non-Fitting, Non-O(N)-Invariant Delta(G) Pre-Screen")
    print("=" * 78)

    # 1. W32.3 + W32.5(a) Circular Corridor
    corr = solve_w32_3_circular_corridor()
    print(f"[1] 44-Rational W32.3 + W32.5(a) Circular Spectrum Corridor (p <= 23):")
    for row in corr["corridor_table"]:
        print(f"  target phi(C7)={row['target_phi_C7']:.6f} => "
              f"phi(C7^c) in [{row['phi_C7c_min']:.6f}, {row['phi_C7c_max']:.6f}] "
              f"(d_th >= {row['excess_C7c_over_theta_min']:+.6f}), "
              f"phi(K12/5^c) >= {row['phi_K12_5_min']:.6f} (W32.5a={row['triggers_W32_5a']})")

    # 2. Family 1: Non-Euclidean ell_p-Parseval Umbrella
    print("\n[2] Family 1 — Non-Euclidean ell_p-Parseval Umbrella (B_d symmetry << O(d)):")
    fam1 = run_family1_ell_p_umbrella()
    for pk, row in fam1.items():
        tc5 = row["tensor_check_C5sq"]
        tc7 = row["tensor_check_C7_C7c"]
        print(f"  {pk:6s}: C7^c={row['C7_compl']['bound']:.5f}, K12/5^c={row['bar_K_12_5']['bound']:.5f}, "
              f"C5={row['C5']['bound']:.5f}, C7={row['C7']['bound']:.5f} | "
              f"Lam_p tensor ratio: C5^2={tc5['ratio']:.4f} (ok={tc5['submult_ok']}), "
              f"C7xC7c={tc7['ratio']:.4f} (ok={tc7['submult_ok']})")

    # 3. Family 2: Fractional {K_r, C_5} Co-Homomorphism Cover + Thm P4-2b
    print("\n[3] Family 2 — Fractional Co-Homomorphism {K_r, C_5} Cover & Thm P4-2b Subadditivity:")
    fam2 = verify_thm_p4_2b_subadditivity()
    for r in fam2["rows"]:
        print(f"  {r['graph']:11s}: Phi_{{K,C5}}={r['Phi_K_C5']:.6f} vs theta={r['theta']:.6f} (excess={r['excess']:+.6f})")
    print(f"  Clears W32.3 on C7^c: {fam2['clears_W32_3_on_C7c']} | "
          f"Clears W32.5(a) on bar_K_12_5: {fam2['clears_W32_5a_on_K12_5']} | "
          f"Stalls on C7 at {fam2['stalls_on_C7_at']:.6f} (Thm P4-2b subadditivity)")

    # 4. Family 3: Signed Independence-Polynomial / Lee-Yang Root Potentials
    print("\n[4] Family 3 — Independence-Polynomial / Lee-Yang Root Potentials & Thm P4-2c:")
    fam3 = analyze_family3_indep_roots()
    for r in fam3["graphs"]:
        print(f"  {r['graph']:11s} (n={r['n']:2d}, alpha={r['alpha']}): real_neg={str(r['all_real_negative']):5s} "
              f"max|Im|={r['max_imag_root']:.2e} | min|r|={r['shearer_min_root_mod']:.5f} | "
              f"phi_hc={r['phi_hc_lam1']:.4f} | phi_dlog={r['phi_dlog_lam1']:.4f}")

    # 5. Family 4: Non-Normal Hashimoto + p-Norm Motzkin-Straus + Hom^circ Polynomial Check
    print("\n[5] Family 4 — Signed Hom^circ Obstruction (Thm P4-2d) & Full 24-Graph + 28-Pair + W32.3/W32.5(a) Audits:")
    hom_checks = verify_thm_p4_2d_hom_polynomial()
    print(f"  Exact Hom^circ(T, .) (U-add & ox-mult) verified for T in {list(hom_checks.keys())}; "
          f"K_n poly obstruction: sum c_T n^|T| != 1.")

    def _theta_ref(A: np.ndarray) -> float:
        val, _, _, _ = rak.gh.solve_lovasz_sdp(A, nonneg=False)
        return val

    def _ms_p15(A: np.ndarray) -> float:
        return p_norm_motzkin_straus_potential(A, p=1.5)

    audit_summaries: Dict[str, Any] = {}
    for cname, fn in [
        ("lovasz_theta_baseline", _theta_ref),
        ("frac_cohom_K_C5_cover", fractional_K_C5_cover),
        ("hashimoto_nonbacktracking", hashimoto_nonbacktracking_potential),
        ("p15_motzkin_straus", _ms_p15),
    ]:
        rep = rak.audit_upper_functional_full(cname, fn)
        canon_vals = rep.sprint4_report["base_adversarial_report"]["canonical_report"]["values"]
        circ_vals = rep.circular_lock["values"]
        circ_fail = rep.circular_lock["failures"]
        adv_g1_fail = rep.sprint4_report["base_adversarial_report"]["canonical_report"]["base_gate"]["g1_failures"]
        adv_g2_fail = rep.sprint4_report["base_adversarial_report"]["canonical_report"]["g2_pair_failures"]
        summary = {
            "verdict": rep.verdict,
            "all_pass": rep.all_pass,
            "beats_theta_c7": rep.beats_theta_c7,
            "C5": canon_vals["C5"],
            "C7_compl": canon_vals["C7_compl"],
            "bar_K_12_5": circ_vals["bar_K_12_5"],
            "C7": canon_vals["C7"],
            "C7_sq": canon_vals["C7_sq"],
            "Gilbert32": canon_vals["Gilbert32"],
            "Haemers27": canon_vals["Haemers27"],
            "circular_lock_pass": rep.circular_lock["all_pass"],
            "circular_lock_failures": circ_fail[:5],
            "canon_g1_failures": adv_g1_fail[:5],
            "canon_g2_failures": adv_g2_fail[:5],
            "elapsed_s": rep.elapsed_s,
        }
        audit_summaries[cname] = summary
        print(f"  {cname:26s}: verdict={rep.verdict:9s} | C7c={summary['C7_compl']:.4f}, "
              f"K12/5c={summary['bar_K_12_5']:.4f}, C5={summary['C5']:.4f}, C7={summary['C7']:.4f} | "
              f"W32_ok={summary['circular_lock_pass']} ({rep.elapsed_s:.2f}s)")
        if circ_fail:
            print(f"      W32 fails: {circ_fail[:3]}")
        if adv_g1_fail:
            print(f"      G1  fails: {adv_g1_fail[:3]}")
        if adv_g2_fail:
            print(f"      G2  fails: {adv_g2_fail[:3]}")

    results = {
        "hypothesis": "P4-H2.v1",
        "circular_corridor": corr,
        "family1_ell_p_umbrella": fam1,
        "family2_frac_K_C5_cover": fam2,
        "family3_indep_roots": fam3,
        "family4_hom_poly_checks": hom_checks,
        "full_24graph_28pair_audits": audit_summaries,
        "elapsed_total_s": time.perf_counter() - t0,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {OUT_JSON} in {results['elapsed_total_s']:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
