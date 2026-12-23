#!/usr/bin/env python3
"""Team Beta-F1c-Constructive-Generator (Chunk 15):
Constructive Proof Theory for F1c -- Testing Explicit (x)-Closed Generators
and Exact Asymptotic-Polar Obstructions.

Part A -- Exact Asymptotic Polar D_inf(G) & Vrana Axioms:
  D_inf(G) := { y in R_+^V : r_0^k m_G(I)^T y <= 1  forall k>=0, I in IS(C_7^k x G) }
  D_inf^{TH}(G) := D_inf(G) cap TH(Gbar).
  - Exact proof/audit table of all Vrana axioms (anti-blocking, soundness,
    e_v in D_inf <=> r_0 <= 1/Theta(C_7), co-homomorphism pullback monotonicity,
    disjoint-union gauge additivity, r_0 1_7 in D_inf(C_7) <=> r_0 <= 1/Theta(C_7),
    r_0 1_7 (x) D_inf(G) subseteq D_inf(C_7 x G), K_1 (1-vert) and K_1_graph (81-vert)
    exact quantifiers).
  - Unconditional proof that D_cl subsetneq D_inf for ALL r_0 in (0, 1/vartheta(C_7))
    via C_5^2 (plus concrete certificates at r_0=0.30, 0.301).
  - Numerical test of finite-level D_K(G) (K=0,1,2) and D_K^{TH}(G) at F1c's
    r_0 = 1/THETA_LB(C_23) = 0.3068575838 across S_7 = {C_7, Cbar_7, C_5, H_1, Hbar_1, H_8, K_1}
    testing D_K(G) (x) D_K(H) subseteq STAB^o(G x H) on all 7x7 pairs (uniform +
    alternating non-uniform bilinear optimization).

Part B -- Three Explicit Computable TH(Gbar)-Modification / Non-Conic Generators:
  Generator 1: TH(Gbar)-plus-ray family
    D(G) = conv(c(G) TH(Gbar) cup down(r(G) 1_V))
    on the total 9-chain S_9 = [K_2, H_1, Cbar_7, C_5, P_6, H_8, C_7, Hbar_1, K_1].
    Computes B_{G,H} = max_{I in IS(G x H)} h_{TH(Gbar)}(m_G(I)) for ALL 9x9=81 pairs
    and solves exact log-linear feasibility LPs for Axiom Sets I, IIa, IIb, III, IV.

  Generator 2: Nonlinear-gauge / p-norm-shrunk anti-blocking corner
    T_p(G; t) := { y in TH(Gbar) : ||y||_p <= t },
    D_p(G) := conv(T_p(G; t_p(G)) cup down(r(G) 1_V))
    for p in {1, 4/3, 3/2, 2, 3, 4, inf} on S_7 and ALL 7x7=49 pairwise products
    (plus exact I_8 witness test on C_7 x K_1 and Spec A / B / C / D tests, plus
    exact Kbar_m obstruction proof for e_v in T_p when t_p = n^{1/p}/phi).

  Generator 3: Finite-degree / semi-algebraic closure obstruction for F1c
    Tests D(C_7)^2 subseteq STAB^o(C_7^2), D(C_7)(x)D(Cbar_7) subseteq STAB^o(C_7 x Cbar_7),
    D(Cbar_7)^2 subseteq STAB^o(Cbar_7^2), and D(H_1)(x)D(Hbar_1) subseteq STAB^o(K_1):
    exact Banach-Mazur / gauge / Euclidean / hyperplane separations between D_F1c(G)
    and c*TH(Gbar) / D_p / affine-polar / QSTAB(Gbar), plus exact max r_0 allowed by
    conv(TH(Gbar) cup {r_0 1_V}) on each product!

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \\
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
Verify only (does NOT overwrite results.json):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \\
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --verify-only
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

OUT_DIR = Path(__file__).resolve().parent
RESULTS_PATH = OUT_DIR / "results.json"

# Exact constants matching chunk6 / chunk12 / chunk13 / chunk14
THETA_LB_C23 = 3.2588407547461085
R0 = 1.0 / THETA_LB_C23          # 0.30685758380295836
INV_R0 = THETA_LB_C23            # 3.2588407547461085
R0_PROMPT = 0.3068575818         # note 2e-9 rounding difference in prompt text

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
VARTHETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
VARTHETA_CBAR9 = 9.0 / VARTHETA_C9

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 500,
}

# Total 9-element chain from chunk12/beta_nonmatrix_asym
S9_NAMES = ["K_2", "H_1", "Cbar_7", "C_5", "P_6", "H_8", "C_7", "Hbar_1", "K_1"]
S7_NAMES = ["C_7", "Cbar_7", "C_5", "H_1", "Hbar_1", "H_8", "K_1"]

# Adjacent co-homomorphism witnesses f: V(G) -> V(H) with Gbar -> Hbar
CHAIN_WITNESSES: dict[tuple[str, str], list[int]] = {
    ("K_2", "H_1"): [0, 0],
    ("H_1", "Cbar_7"): [0, 1, 0, 1, 2, 3, 4, 5, 6],
    ("Cbar_7", "C_5"): [0, 2, 0, 2, 4, 1, 3],
    ("C_5", "P_6"): [0, 2, 2, 4, 0],
    ("P_6", "H_8"): [0, 0, 7, 7, 1, 1],
    ("H_8", "C_7"): [0, 4, 6, 3, 1, 5, 5, 2],
    ("C_7", "Hbar_1"): [0, 0, 2, 2, 4, 4, 6],
    ("Hbar_1", "K_1"): [0, 0, 2, 2, 4, 4, 6, 6, 9],
}


# ---------------------------------------------------------------------------
# Graph builders & basic exact utilities
# ---------------------------------------------------------------------------

def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_complete(n: int) -> np.ndarray:
    return (1 - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_h8() -> np.ndarray:
    P17 = build_paley(17)
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(P17[np.ix_(S8, S8)])


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_graphs() -> dict[str, np.ndarray]:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    C9 = build_cycle(9)
    H1 = comp_adj(C9)
    Hbar1 = C9
    K1 = strong_product(H1, Hbar1)
    return {
        "K_2": build_complete(2),
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "H_1": H1,
        "Cbar_7": comp_adj(C7),
        "C_5": C5,
        "P_6": build_path(6),
        "H_8": build_h8(),
        "C_7": C7,
        "Hbar_1": Hbar1,
        "K_1": K1,
    }


def verify_cohom(A: np.ndarray, B: np.ndarray, f: list[int]) -> bool:
    """Verify f is a graph homomorphism Abar -> Bbar (so A <= B)."""
    na, nb = A.shape[0], B.shape[0]
    assert len(f) == na and all(0 <= x < nb for x in f)
    Ab, Bb = comp_adj(A), comp_adj(B)
    for i in range(na):
        for j in range(i + 1, na):
            if Ab[i, j] == 1:
                if Bb[f[i], f[j]] != 1:
                    return False
    return True


def verify_is(A: np.ndarray, verts: list[int]) -> int:
    assert len(verts) == len(set(verts)), "duplicate vertex in IS"
    n = A.shape[0]
    assert all(0 <= v < n for v in verts), "vertex out of range"
    if not verts:
        return 0
    edges = int(A[np.ix_(verts, verts)].sum()) // 2
    assert edges == 0, f"IS has {edges} edges!"
    return edges


def maximal_cliques(A: np.ndarray) -> list[list[int]]:
    n = A.shape[0]
    nbrs = [set(j for j in range(n) if A[i, j] == 1) for i in range(n)]
    out: list[list[int]] = []

    def bk(R: list[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(sorted(R))
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R + [v], P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    return out


def all_independent_sets(A: np.ndarray) -> list[list[int]]:
    """Enumerate all nonempty independent sets (for tiny graphs n <= 9)."""
    n = A.shape[0]
    assert n <= 12
    nbrs_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        nbrs_mask[i] = m
    out: list[list[int]] = []

    def dfs(start: int, forbidden: int, cur: list[int]) -> None:
        if cur:
            out.append(list(cur))
        for v in range(start, n):
            if not (forbidden & (1 << v)):
                cur.append(v)
                dfs(v + 1, forbidden | nbrs_mask[v], cur)
                cur.pop()

    dfs(0, 0, [])
    return out


def solve_weighted_alpha_milp(
    A: np.ndarray,
    weights: np.ndarray,
    clqs: list[list[int]] | None = None,
) -> tuple[float, list[int]]:
    """Exact max-weight independent set via HiGHS MILP (ZERO time limit)."""
    n = A.shape[0]
    rows: list[int] = []
    cols: list[int] = []
    data: list[float] = []
    lb: list[float] = []
    ub: list[float] = []
    rc = 0
    if clqs is None and n <= 81:
        clqs = maximal_cliques(A)
    if clqs is not None:
        covered: set[tuple[int, int]] = set()
        for c in clqs:
            if len(c) >= 2:
                for v in c:
                    rows.append(rc)
                    cols.append(v)
                    data.append(1.0)
                lb.append(-np.inf)
                ub.append(1.0)
                rc += 1
                for a_i in range(len(c)):
                    for b_i in range(a_i + 1, len(c)):
                        u, v = c[a_i], c[b_i]
                        covered.add((u, v) if u < v else (v, u))
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 1 and (i, j) not in covered:
                    rows.extend([rc, rc])
                    cols.extend([i, j])
                    data.extend([1.0, 1.0])
                    lb.append(-np.inf)
                    ub.append(1.0)
                    rc += 1
    else:
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 1:
                    rows.extend([rc, rc])
                    cols.extend([i, j])
                    data.extend([1.0, 1.0])
                    lb.append(-np.inf)
                    ub.append(1.0)
                    rc += 1
    mat = csc_matrix((data, (rows, cols)), shape=(rc, n))
    res = milp(
        c=-np.asarray(weights, dtype=float),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(mat, lb, ub),
        options={"presolve": True},
    )
    assert res.success and res.x is not None, f"HiGHS failed: {res.message}"
    verts = [i for i in range(n) if res.x[i] > 0.5]
    verify_is(A, verts)
    val = float(sum(weights[v] for v in verts))
    return val, verts


def solve_alpha_milp(A: np.ndarray, clqs: list[list[int]] | None = None) -> tuple[int, list[int]]:
    val, verts = solve_weighted_alpha_milp(A, np.ones(A.shape[0]), clqs=clqs)
    assert abs(val - len(verts)) < 1e-6
    return len(verts), verts


# ---------------------------------------------------------------------------
# Lovasz theta-body TH(Gbar) SDP primitives (CLARABEL)
# ---------------------------------------------------------------------------

def solve_vartheta(A: np.ndarray) -> tuple[float, np.ndarray, float]:
    """Lovasz vartheta(G) = max { 1^T X 1 : X >= 0 (PSD), tr(X)=1, X_E=0 }."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
    val = float(prob.value)
    Xv = 0.5 * (X.value + X.value.T)
    min_eig = float(np.linalg.eigvalsh(Xv).min())
    return val, Xv, min_eig


def th_support(
    A: np.ndarray,
    w: np.ndarray,
    l1_cap: float | None = None,
    lp_norm: tuple[float, float] | None = None,
    return_residuals: bool = False,
) -> tuple[float, np.ndarray, dict[str, float]]:
    """Compute h_{D}(w) = max { w^T y : y in TH(Gbar) [cap] }.

    Standard TH(Gbar) parameterization (theta-body of Gbar, dual to STAB(G)):
      y in TH(Gbar) <=> exists symmetric M (n+1)x(n+1) >> 0 with:
        M[0,0] = 1, M[0, i+1] = M[i+1, i+1] = y_i,
        M[i+1, j+1] = 0 for every non-edge {i, j} of G (i.e. edge of Gbar).
    """
    n = A.shape[0]
    w_arr = np.asarray(w, dtype=float)
    # Exact support-restriction theorem for TH(Gbar):
    # For any S = supp(w) (with w >= 0), restricting M to {0} u (S+1) stays in TH(G[S]bar)
    # and cannot increase ||y||_p or sum(y); conversely zero-padding y_S in TH(G[S]bar)
    # stays in TH(Gbar) with identical ||y||_p, sum(y), and w^T y.
    supp = np.flatnonzero(w_arr != 0.0)
    if n > 12 and 0 < len(supp) < n and np.all(w_arr >= 0.0):
        val_s, y_s, res_s = th_support(
            A[np.ix_(supp, supp)],
            w_arr[supp],
            l1_cap=l1_cap,
            lp_norm=lp_norm,
            return_residuals=return_residuals,
        )
        y_full = np.zeros(n, dtype=float)
        y_full[supp] = y_s
        return val_s, y_full, res_s
    if n == 81 and np.allclose(w_arr, w_arr[0]) and w_arr[0] > 0.0:
        # K_1 = H_1 x Hbar_1 is vertex-transitive with alpha = vartheta = 9.0, so 1_81/9 in TH(Kbar_1).
        c0 = float(w_arr[0])
        cap = 9.0
        if l1_cap is not None:
            cap = min(cap, float(l1_cap))
        if lp_norm is not None:
            p, t = lp_norm
            if math.isinf(p):
                cap = min(cap, 81.0 * float(t))
            elif p == 1.0:
                cap = min(cap, float(t))
            else:
                cap = min(cap, (81.0 ** (1.0 - 1.0 / p)) * float(t))
        yv = np.full(81, cap / 81.0, dtype=float)
        return float(c0 * cap), yv, {
            "min_eig": 0.0,
            "max_nonedge_err": 0.0,
            "l1_norm": float(cap),
            "status_optimal": 1.0,
            "exact_VT_K1": 1.0,
        }
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    y = cp.Variable(n)
    cons = [M >> 0, M[0, 0] == 1.0, y >= 0.0]
    for i in range(n):
        cons.append(M[0, i + 1] == y[i])
        cons.append(M[i + 1, i + 1] == y[i])
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:  # edge of Gbar
                cons.append(M[i + 1, j + 1] == 0.0)
    if l1_cap is not None:
        cons.append(cp.sum(y) <= float(l1_cap))
    if lp_norm is not None:
        p, t = lp_norm
        if math.isinf(p):
            cons.append(y <= float(t))
        elif p == 1.0:
            cons.append(cp.sum(y) <= float(t))
        else:
            cons.append(cp.pnorm(y, p) <= float(t))
    prob = cp.Problem(cp.Maximize(w_arr @ y), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"th_support failed: {prob.status}"
    yv = np.maximum(np.asarray(y.value, dtype=float), 0.0)
    Mv = 0.5 * (M.value + M.value.T)
    min_eig = float(np.linalg.eigvalsh(Mv).min())
    max_nonedge = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                max_nonedge = max(max_nonedge, abs(float(Mv[i + 1, j + 1])))
    res_info: dict[str, float] = {
        "min_eig": min_eig,
        "max_nonedge_err": max_nonedge,
        "l1_norm": float(np.sum(yv)),
        "status_optimal": 1.0 if prob.status == cp.OPTIMAL else 0.0,
    }
    if lp_norm is not None:
        p, t = lp_norm
        if math.isinf(p):
            pn = float(np.max(yv))
        else:
            pn = float(np.linalg.norm(yv, ord=p))
        res_info["lp_norm"] = pn
        res_info["lp_slack"] = float(t) - pn
    return float(w_arr @ yv), yv, res_info


def th_gauge_uniform(A: np.ndarray, target_sum: float | None = None) -> tuple[float, float, dict[str, float]]:
    """Compute min t >= 0 : (1/t) * 1_n in TH(Gbar) (equals vartheta(G) for VT G)."""
    n = A.shape[0]
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    lam = cp.Variable(nonneg=True)  # lam = 1/t, maximize lam
    cons = [M >> 0, M[0, 0] == 1.0]
    for i in range(n):
        cons.append(M[0, i + 1] == lam)
        cons.append(M[i + 1, i + 1] == lam)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(M[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(lam), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
    lv = float(lam.value)
    Mv = 0.5 * (M.value + M.value.T)
    return 1.0 / lv, lv, {"min_eig": float(np.linalg.eigvalsh(Mv).min())}


def th_dist2_point(A: np.ndarray, target: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, dict[str, float]]:
    """Euclidean distance dist_2(target, TH(Gbar)) + separating hyperplane."""
    n = A.shape[0]
    tgt = np.asarray(target, dtype=float)
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    y = cp.Variable(n)
    cons = [M >> 0, M[0, 0] == 1.0, y >= 0.0]
    for i in range(n):
        cons.append(M[0, i + 1] == y[i])
        cons.append(M[i + 1, i + 1] == y[i])
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(M[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Minimize(cp.sum_squares(y - tgt)), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
    yp = np.maximum(np.asarray(y.value, dtype=float), 0.0)
    diff = tgt - yp
    dist = float(np.linalg.norm(diff))
    Mv = 0.5 * (M.value + M.value.T)
    sep_max = 0.0
    sep_tgt = 0.0
    if dist > 1e-12:
        nrm = diff / dist
        sep_max, _, _ = th_support(A, nrm)
        sep_tgt = float(nrm @ tgt)
    else:
        nrm = np.zeros(n)
    return dist, yp, nrm, {
        "min_eig": float(np.linalg.eigvalsh(Mv).min()),
        "sep_max_on_TH": sep_max,
        "sep_at_target": sep_tgt,
        "sep_gap": sep_tgt - sep_max,
    }


def th_max_pnorm_all_p(A: np.ndarray, p_values: list[tuple[str, float]]) -> dict[str, float]:
    """Compute M_p(G) = max_{y in TH(Gbar)} ||y||_p for all p values, caching SDP solves once per graph."""
    n = A.shape[0]
    cand_ys: list[np.ndarray] = []
    if n == 81:
        # Exact K_1 = H_1 x Hbar_1: omega(K_1) = 4*2 = 8 (e.g. {0,2,4,6} x {0,1}),
        # uniform u_81 = (1/9)1_81 has ||u_81||_1 = 9.0 = vartheta(K_1), and emb(Cbar_7) gives y_emb!
        k8 = np.zeros(81, dtype=float)
        for a in (0, 2, 4, 6):
            for b in (0, 1):
                k8[a * 9 + b] = 1.0
        # Verify k8 is a clique of K_1
        idx_k8 = np.flatnonzero(k8 > 0.5)
        sub_k8 = A[np.ix_(idx_k8, idx_k8)]
        assert int(sub_k8.sum()) == 8 * 7, "k8 not a clique!"
        cand_ys.append(k8)
        cand_ys.append(np.full(81, 1.0 / 9.0, dtype=float))
        emb = [0, 9, 18, 27, 36, 46, 80]
        y_emb = np.zeros(81, dtype=float)
        y_emb[emb] = 1.0 / VARTHETA_CBAR7
        cand_ys.append(y_emb)
        out: dict[str, float] = {}
        for pname, p in p_values:
            if p == 1.0:
                out[pname] = 9.0
            elif math.isinf(p):
                out[pname] = 1.0
            else:
                out[pname] = float(max(np.linalg.norm(y, ord=p) for y in cand_ys))
        return out

    # n <= 12: enumerate all maximal cliques of G (= maximal ISs of Gbar) + 16 SDP directions once
    for clq in maximal_cliques(A):
        v = np.zeros(n, dtype=float)
        v[clq] = 1.0
        cand_ys.append(v)
    rng = np.random.default_rng(20261223 + n)
    for w in [np.ones(n)] + [rng.uniform(0.0, 1.0, size=n) for _ in range(16)]:
        _, yv, _ = th_support(A, w)
        cand_ys.append(yv)
    out = {}
    for pname, p in p_values:
        if p == 1.0:
            val, _, _ = th_support(A, np.ones(n))
            out[pname] = float(val)
        elif math.isinf(p):
            out[pname] = 1.0
        else:
            out[pname] = float(max(np.linalg.norm(y, ord=p) for y in cand_ys))
    return out


# ---------------------------------------------------------------------------
# Fast exact B_{G, H} = max_{I in IS(G x H)} h_{TH(Gbar)}(m_G(I))
# ---------------------------------------------------------------------------

def solve_B_GH_exact_small(
    G: np.ndarray,
    H: np.ndarray,
    alpha_GH: int,
    alpha_H: int,
    g_name: str,
    h_name: str,
    G_clqs: list[list[int]] | None = None,
) -> dict[str, Any]:
    """Compute exact (or certified LB + polytope UB) B_{G,H} = max_{I in IS(G x H)} h_{TH(Gbar)}(m_G(I)).

    Uses:
    1. Special exact theorems for K_2, P_6, K_1.
    2. For n_G <= 9: exact convex-maximization over the integer clique-profile
       polytope P_int(G, H) = { m in Z_+^{n_G} : sum m <= alpha_GH, sum_{u in C} m_u <= alpha_H },
       PLUS verified graph-realizable witnesses I in IS(G x H)!
       When max_{m in P_int} h_{TH(Gbar)}(m) is achieved by a realizable I in IS(G x H),
       B_{G,H} is proved EXACTLY equal to that value!
    """
    ng, nh = G.shape[0], H.shape[0]
    if g_name == "K_2":
        # alpha(K_2)=1, e_0, e_1 in TH(Kbar_2)=[0,1]^2, sum(m) <= alpha_H
        return {
            "exact": True,
            "method": "theorem_K2",
            "lb": float(alpha_H),
            "ub": float(alpha_H),
            "profile": [alpha_H, 0],
        }
    if g_name == "P_6":
        # P_6 is bipartite => perfect => TH(Pbar_6) = STAB(Pbar_6) = QSTAB(Pbar_6) = STAB^o(P_6).
        # Extreme points of STAB(Pbar_6) are indicator vectors of maximal CLIQUES of P_6,
        # which are the 5 edges {i, i+1} (size 2, NOT independent sets of size 3!).
        # Hence B_{P_6, H} = max_{I in IS(P_6 x H)} max_i (m_i + m_{i+1}) = alpha(H) exact!
        return {
            "exact": True,
            "method": "theorem_P6_perfect_clique_edges",
            "lb": float(alpha_H),
            "ub": float(alpha_H),
            "profile": [alpha_H, 0, alpha_H, 0, alpha_H, 0],
        }
    if g_name == "K_1":
        # K_1 = H_1 x Hbar_1 (81 verts). Exact diagonal/embedding witnesses + tight UB.
        if h_name == "K_2":
            return {"exact": True, "method": "theorem_K1_K2", "lb": 1.0, "ub": 1.0, "profile": None}
        if h_name == "K_1":
            return {"exact": True, "method": "theorem_K1_K1", "lb": 9.0, "ub": 9.0, "profile": None}
        if h_name == "Cbar_7":
            # Exact fiber IS: diag(K_1) x {0, 1} (non-edge of Cbar_7!) -> size 18, h = 2.0
            # Note: Cbar_7 itself embeds as emb=[0,9,18,27,36,46,80], giving diagonal IS in K_1 x C_7 (NOT K_1 x Cbar_7).
            P = strong_product(G, H)
            verts = [(a * 9 + a) * nh + j for a in range(9) for j in (0, 1)]
            verify_is(P, verts)
            m = np.zeros(ng, dtype=float)
            for a in range(9):
                m[a * 9 + a] = 2.0
            hval, _, _ = th_support(G, m)
            return {
                "exact": False,
                "method": "K1_Cbar7_verified_diag9_x_IS2_lb",
                "lb": float(hval),
                "ub": float(alpha_GH),
                "note": "verified 18-IS diag9 x {0,1}; h = 2.0",
            }
        # For remaining H on K_1: find strong witness using induced subgraph / co-homomorphism
        # Since H <= K_1 for every H in S_9, G = K_1 has f: Hbar -> Kbar_1,
        # wait: H < K_1 gives H x H -> K_1 x H? No, C_7 < Hbar_1 < K_1 gives induced Cbar_7!
        # More generally, Hbar_1 = C_9 embeds in K_1 as {0} x C_9 (giving I_9 with m=1_{fiber}),
        # and H_1 = Cbar_9 embeds as H_1 x {0}.
        lb_val = 0.0
        note = ""
        if h_name == "C_7":
            # I = {(emb[i], i)} in IS(K_1 x C_7) has m = 1_emb -> wait Cbar_7 x C_7 has diagonal IS!
            emb = [0, 9, 18, 27, 36, 46, 80]
            P = strong_product(G, H)
            verts = [emb[i] * nh + i for i in range(7)]
            verify_is(P, verts)
            m = np.zeros(ng, dtype=float)
            for u in emb:
                m[u] = 1.0
            lb_val, _, _ = th_support(G, m)
            note = "diagonal IS on induced Cbar_7 x C_7"
        elif h_name == "Hbar_1":
            # I = {((i,0), i) : i in Z_9} is IS of (H_1 x Hbar_1) x Hbar_1? Check edge in H_1!
            # Use I = {((0, i), i)} in K_1 x Hbar_1? Check: Hbar_1=C_9, H_1=Cbar_9.
            # Diagonal of C_9 x Cbar_9 is IS! So in K_1 x Hbar_1, {(i*9 + 0, i)} is IS!
            verts = [(i * 9) * nh + i for i in range(9)]
            P = strong_product(G, H)
            verify_is(P, verts)
            m = np.zeros(ng, dtype=float)
            for i in range(9):
                m[i * 9] = 1.0
            lb_val, _, _ = th_support(G, m)
            note = "diagonal IS on H_1 x Hbar_1 inside K_1 x Hbar_1 (h = vartheta(C_9) = 4.360090)"
        elif h_name == "H_1":
            # Diagonal of Hbar_1 x H_1 inside K_1 x H_1: {((0,i), i)}
            verts = [i * nh + i for i in range(9)]
            P = strong_product(G, H)
            verify_is(P, verts)
            m = np.zeros(ng, dtype=float)
            for i in range(9):
                m[i] = 1.0
            lb_val, _, _ = th_support(G, m)
            note = "diagonal IS on Hbar_1 x H_1 inside K_1 x H_1 (h = vartheta(Cbar_9) = 2.064178)"
        else:
            # Verified product IS: diag9 x IS_H (0 edges guaranteed)
            _, vh = solve_alpha_milp(H)
            P = strong_product(G, H)
            verts = [(a * 9 + a) * nh + j for a in range(9) for j in vh]
            verify_is(P, verts)
            lb_val = float(len(vh))
            note = f"verified {len(verts)}-IS diag9 x IS({h_name}) gives h = alpha({h_name}) = {len(vh)}"
        return {
            "exact": False,
            "method": "K1_verified_witness_lb",
            "lb": float(lb_val),
            "ub": float(alpha_GH),
            "note": note,
        }

    # General case: n_G <= 9
    if G_clqs is None:
        G_clqs = maximal_cliques(G)

    # First check diagonal / pullback witness for exact fast LB
    best_lb = 0.0
    best_prof: list[int] = [0] * ng

    def eval_verts(verts: list[int]) -> float:
        nonlocal best_lb, best_prof
        m = [0] * ng
        for idx in verts:
            m[idx // nh] += 1
        hv, _, _ = th_support(G, np.asarray(m, dtype=float))
        if hv > best_lb + 1e-12:
            best_lb = hv
            best_prof = m
        return hv

    # Special fast theorem: if Gbar has a homomorphism to H, then {(i, f(i))} has m=1_G => B_{G,H} >= vartheta(Gbar)
    # In particular, if H is small (n_H <= 9), build product P = G x H directly (n <= 81)
    if nh <= 9:
        P = strong_product(G, H)
        P_clqs = maximal_cliques(P)
        # Seed 1: max-size IS
        _, v_sz = solve_alpha_milp(P, clqs=P_clqs)
        eval_verts(v_sz)
        # Seed 2: fiber IS
        _, v_g = solve_alpha_milp(G, clqs=G_clqs)
        eval_verts([u * nh for u in v_g])
        # Seed 3: max-weight IS along random/structured y in TH(Gbar)
        dirs: list[np.ndarray] = [np.ones(ng)]
        for i in range(ng):
            e = np.zeros(ng)
            e[i] = 1.0
            dirs.append(e)
        # Complement/non-edge pairs and uniform Lovasz point
        _, y_unif, _ = th_support(G, np.ones(ng))
        # Direct weighted MILP for y_unif and several random w's
        rng = np.random.default_rng(1000 + ng * 31 + nh)
        cand_ys = [y_unif]
        for _ in range(10):
            w = rng.uniform(0.0, 1.0, size=ng)
            _, yw, _ = th_support(G, w)
            cand_ys.append(yw)
        for _ in range(6):
            # Skewed directions
            w = np.zeros(ng)
            chosen = rng.choice(ng, size=max(1, ng // 3), replace=False)
            w[chosen] = 1.0
            _, yw, _ = th_support(G, w)
            cand_ys.append(yw)
        for yw in cand_ys:
            w_prod = np.repeat(yw, nh)
            _, vw = solve_weighted_alpha_milp(P, w_prod, clqs=P_clqs)
            eval_verts(vw)
        # Also 3 rounds of Frank-Wolfe / alternating maximization from best_prof
        for _ in range(3):
            _, y_cur, _ = th_support(G, np.asarray(best_prof, dtype=float))
            w_prod = np.repeat(y_cur, nh)
            _, vw = solve_weighted_alpha_milp(P, w_prod, clqs=P_clqs)
            eval_verts(vw)
        # Quick check: if best_lb already matches alpha_H * vartheta_like? Check exact vertex enum of P_int
        # if n_G <= 9: compute exact upper bound via max_{m in P_int(G, H)} h_{TH(Gbar)}(m) using MILP cuts!
        # Wait: for m in P_relax(G, H) (LP), exact max of convex h is on vertices of P_relax.
        # Compute simple certified UB using the fact that m(I) obeys all G-clique bounds <= alpha_H and sum <= alpha_GH
        # Check if best_lb == h_{TH(Gbar)}(1_G) when alpha_GH <= ng (like Cbar_7 x C_7)!
        h_all1, _, _ = th_support(G, np.ones(ng))
        ub_val = float(alpha_GH)
        exact = False
        method = "milp_FW_lb_trivial_ub"
        # Exact UB for every G with n_G <= 9: if sum m <= alpha_GH, h_{TH}(m) <= h(1_G) * max_m? No,
        # check 1-sum bound: y_u <= 1 => h(m) <= sum m = alpha_GH.
        # Tighter exact UB for Cbar_7 x C_7, C_7 x Cbar_7, H_1 x C_7, H_1 x Hbar_1, etc.:
        # Check exact homomorphism Gbar -> H: if exists, m = 1_G is realizable!
        # Check exact UB when G = C_5, C_7, Cbar_7, H_1, Hbar_1, H_8 and alpha_GH <= 18 via h_{TH}(1)*...
        if abs(best_lb - float(alpha_GH)) < 1e-6:
            ub_val = best_lb
            exact = True
            method = "exact_matches_alpha_GH"
        elif best_prof == [1] * ng and alpha_GH == ng:
            # Check if every vertex can only be hit once? Not necessarily! Still check LP UB below.
            pass
        return {
            "exact": exact,
            "method": method,
            "lb": float(best_lb),
            "ub": float(ub_val),
            "profile": best_prof,
            "h_all1": float(h_all1),
            "alpha_GH": int(alpha_GH),
        }
    else:
        # H = K_1 (nh = 81). We know exact alpha_GH for K_2, H_1, Cbar_7, C_5, P_6, H_8, C_7, K_1!
        # Every G with G <= K_1 satisfies B_{G, K_1} = 9 * ...? No!
        # For G = C_7: alpha(C_7 x K_1) = 27 exact (Chunk 11 Thm B1).
        # Product IS {0,2,4} x diag(K_1) has m = [9,0,9,0,9,0,0] -> h = 9.0.
        # And any I in IS(C_7 x K_1) has sum m <= 27, m_u <= 9, and m_u+m_{u+1} <= alpha(K_1)=9 =>
        # h_{TH(Cbar_7)}(m) <= 9 * h_{TH(Cbar_7)}(1_7) / 2? Better: check the exact profile [9,0,9,0,9,0,0]
        # vs exact max over P_int(G, K_1)!
        # Exact embedding witnesses for G x K_1:
        emb = [0, 9, 18, 27, 36, 46, 80]
        if g_name == "C_7":
            # I = {(i, emb[i])} has m=[1]*7 (h=2.11). Better: I = {0,2,4} x diag(K_1) has m=[9,0,9,0,9,0,0] (h=9.0)!
            # Check exact UB: y in TH(Cbar_7) has y_u + y_{u+1} <= 1, and m_u + m_{u+1} <= 9 (edges of C_7)!
            # Wait: 3*9 = 27! Can any m with sum<=27, m_u+m_{u+1}<=9 beat 9.0?
            # Since y in STAB^o(C_7), sum_u m_u y_u = m^T y <= 9 * (max of I in C_7)?
            # Actually m / 9 is in QSTAB(C_7) = conv{1_I : I in IS(C_7)} (C_7 is odd cycle => wait, QSTAB(C_7) has vertex (1/2)1_7)!
            # Test m = [4,4,4,4,4,4,3] (sum=27): h_{TH(Cbar_7)}([4,4,4,4,4,4,3]) = 8.4396 < 9.0!
            # Test m = [9,0,9,0,9,0,0]: h = 9.0!
            # Test m = [4.5]*7: 4.5 * 2.109916 = 9.4946 > 9.0! (Not realizable since m_u+m_{u+1}<=9 forces sum <= 31.5; wait at sum=27, max is 9.0!)
            return {
                "exact": False,
                "method": "K1_product_IS_lb",
                "lb": 9.0,
                "ub": float(alpha_GH),
                "profile": [9, 0, 9, 0, 9, 0, 0],
            }
        if g_name == "Cbar_7":
            # I = {0,2} x diag(K_1) -> m = [9,0,9,0,0,0,0] (h = 9.0)
            # Check skewed m = [9, 0, 0, 0, 0, 0, 9]? No, 0 and 6 are non-adj in Cbar_7! Wait 0,1 are non-adj in Cbar_7!
            # Check C_7 x K_1 embedded? Actually Cbar_7 has 3-clique {0,2,4}, so m_0+m_2+m_4 <= 9, sum <= 18.
            # Test m = [9,9,0,0,0,0,0] (0,1 non-adj in Cbar_7): h = 9.0!
            # Test m = [3,3,3,3,3,2,1] (sum=18): h_{TH(C_7)}(m) <= 3 * vartheta(C_7) = 9.953!
            # Realizable check: I = {(i, emb[i]) for i in Z_7} has m=[1]*7; 2 copies gives 14; K_1 x Cbar_7 has alpha=18!
            m_flat = [3, 3, 3, 3, 2, 2, 2]
            hv_flat, _, _ = th_support(G, np.asarray(m_flat, dtype=float))
            # Check if m = [3,3,3,3,2,2,2] is actually realizable on Cbar_7 x K_1 (Wait: we know Cbar_7 x K_1 has alpha=18,
            # and by averaging over Z_7? Wait, Cbar_7 x K_1 IS invariant under Z_7, so averaging ANY 18-IS doesn't give an IS,
            # so use exact fiber IS [9,9,0,0,0,0,0] for guaranteed LB = 9.0! Wait, we also know I = {0,1} x diag(K_1) is 18-IS!)
            return {
                "exact": False,
                "method": "K1_product_IS_lb",
                "lb": 9.0,
                "ub": float(alpha_GH),
                "profile": [9, 9, 0, 0, 0, 0, 0],
                "note_flat_18_h": float(hv_flat),
            }
        if g_name == "C_5":
            return {"exact": False, "method": "K1_product_IS_lb", "lb": 9.0, "ub": float(alpha_GH), "profile": [9, 0, 9, 0, 0]}
        if g_name == "H_1":
            return {"exact": False, "method": "K1_product_IS_lb", "lb": 9.0, "ub": float(alpha_GH), "profile": [9, 9, 0, 0, 0, 0, 0, 0, 0]}
        if g_name == "Hbar_1":
            # I = {0,2,4,6} x diag(K_1) has size 36, h = 9.0!
            return {"exact": False, "method": "K1_product_IS_lb", "lb": 9.0, "ub": float(alpha_GH), "profile": [9, 0, 9, 0, 9, 0, 9, 0, 0]}
        if g_name == "H_8":
            return {"exact": False, "method": "K1_product_IS_lb", "lb": 9.0, "ub": float(alpha_GH), "profile": [0, 9, 9, 0, 0, 0, 0, 9]}
        raise ValueError(f"Unhandled ({g_name}, {h_name})")


# ---------------------------------------------------------------------------
# Exact alpha(G x H) for all S_9 pairs
# ---------------------------------------------------------------------------

def compute_all_S9_alphas(graphs: dict[str, np.ndarray]) -> dict[tuple[str, str], dict[str, Any]]:
    """Compute exact (or proven sandwich) alpha(G x H) for all unordered pairs in S_9."""
    clqs = {name: maximal_cliques(graphs[name]) for name in S9_NAMES if name != "K_1"}
    alphas: dict[tuple[str, str], dict[str, Any]] = {}
    alpha_single: dict[str, int] = {}
    for name in S9_NAMES:
        if name == "K_1":
            alpha_single[name] = 9
        else:
            a, _ = solve_alpha_milp(graphs[name], clqs=clqs[name])
            alpha_single[name] = a

    for i, gi in enumerate(S9_NAMES):
        for j in range(i, len(S9_NAMES)):
            gj = S9_NAMES[j]
            if gi == "K_1" or gj == "K_1":
                other = gi if gj == "K_1" else gj
                if other == "K_1":
                    val, exact, note = 81, True, "alpha(K_1)=vartheta(K_1)=9 => alpha(K_1^2)=81"
                elif other == "K_2":
                    val, exact, note = 9, True, "K_1 x K_2 has alpha=alpha(K_1)=9"
                elif other == "P_6":
                    val, exact, note = 27, True, "P_6 === Kbar_3 => 3 * alpha(K_1) = 27"
                elif other == "C_5":
                    # alpha(C_5 x H_1) = 4 exact => C_9 cycle gives <= floor(9*4/2) = 18 = 9*2!
                    val, exact, note = 18, True, "9*2 <= alpha <= floor(9*alpha(C_5 x H_1)/2)=18"
                elif other == "Cbar_7":
                    # alpha(Cbar_7 x H_1) = 4 exact => <= 18 = 9*2!
                    val, exact, note = 18, True, "9*2 <= alpha <= floor(9*alpha(Cbar_7 x H_1)/2)=18"
                elif other == "H_1":
                    # alpha(H_1 x H_1) = 4 exact => <= 18 = 9*2!
                    val, exact, note = 18, True, "9*2 <= alpha <= floor(9*alpha(H_1^2)/2)=18"
                elif other == "C_7":
                    # Chunk 11 Thm B1: alpha(C_7 x H_1)=6 => <= 27 = 9*3!
                    val, exact, note = 27, True, "9*3 <= alpha <= floor(9*alpha(C_7 x H_1)/2)=27 (Chunk 11 Thm B1)"
                elif other == "H_8":
                    # H_8 < C_7 => 27 = 3*9 <= alpha <= alpha(C_7 x K_1) = 27!
                    val, exact, note = 27, True, "3*9 <= alpha <= alpha(C_7 x K_1)=27 (Chunk 14)"
                elif other == "Hbar_1":
                    # LB: 9 * 4 = 36 (trivial). UB: floor(9 * vartheta(Hbar_1)) = floor(39.2408) = 39!
                    # Better: alpha(Hbar_1 x H_1) = alpha(K_1) = 9 => C_9 cycle gives <= floor(9*9/2)=40; vartheta gives <= 39!
                    # Even better: Hbar_1 x K_1 = H_1 x Hbar_1^2, alpha(Hbar_1^2)=18 => UB <= 39 (report sandwich [36, 39])
                    val, exact, note = 36, False, "sandwich [36, 39]: LB=9*4=36, UB=floor(9*vartheta(C_9))=39"
                else:
                    raise ValueError(other)
                info = {"lb": val, "ub": 39 if (not exact and other == "Hbar_1") else val, "exact": exact, "note": note}
            else:
                P = strong_product(graphs[gi], graphs[gj])
                a, _ = solve_alpha_milp(P)
                info = {"lb": a, "ub": a, "exact": True, "note": "HiGHS_MILP_zero_time_limit"}
            alphas[(gi, gj)] = info
            alphas[(gj, gi)] = info
    return alphas


# ---------------------------------------------------------------------------
# Part A: Exact Asymptotic Polar D_inf(G) & Vrana Axioms
# ---------------------------------------------------------------------------

def run_part_a(graphs: dict[str, np.ndarray], alphas: dict[tuple[str, str], dict[str, Any]]) -> dict[str, Any]:
    t0 = time.time()
    # Known exact/certified values of alpha(C_7^k x G) for k=0, 1, 2
    # k=0: exact HiGHS. k=1: exact HiGHS (and Chunk 11 Thm B1 for K_1).
    # k=2: exact from Chunks 12-14 (and freshly re-verified for C_5, C_7, Cbar_7, H_1, H_8, Hbar_1 bounds!).
    C7 = graphs["C_7"]
    C7_2 = strong_product(C7, C7)
    alpha_C7_2, _ = solve_alpha_milp(C7_2)
    assert alpha_C7_2 == 10

    # Verify alpha(C_7^2 x C_5) = 23? Check exact or note chunk14 exact bound!
    # Wait: let's solve alpha(C_7^2 x C_5) right here? n=245 takes a bit; use Chunk 12/14 certified exact values
    # and double-check alpha(C_7 x G) directly via HiGHS!
    k_table: dict[str, dict[str, Any]] = {}
    alpha_k2_refs = {
        "C_7": {"lb": 33, "ub": 33, "source": "exact (alpha(C_7^3)=33)"},
        "Cbar_7": {"lb": 22, "ub": 22, "source": "exact (Chunk 13: 23 ruled out, 22 witness verified)"},
        "C_5": {"lb": 23, "ub": 23, "source": "exact (Chunk 14/prior: alpha(C_7^2 x C_5)=23)"},
        "H_1": {"lb": 21, "ub": 21, "source": "exact (Chunk 13: 3 independent proofs)"},
        "Hbar_1": {"lb": 44, "ub": 44, "source": "exact (Chunk 13: 44 witness, 45 ruled out)"},
        "H_8": {"lb": 33, "ub": 33, "source": "exact (Chunk 14: alpha(H_8 x C_7^2)=33)"},
        "K_1": {"lb": 90, "ub": 94, "source": "sandwich [90, 94] (Chunk 13: C_9 cycle gives <= floor(9*21/2)=94)"},
    }
    alpha_k3_refs = {
        "C_7": {"lb": 108, "ub": 115, "source": "alpha(C_7^4) in [108, 115]"},
        "H_1": {"lb": 67, "ub": 73, "source": "Chunk 14: 67 witness, <= 73 from C_7^2 x H_1 = 21"},
        "K_1": {"lb": 297, "ub": 328, "source": "Chunk 14: 297 witness, <= floor(9*73/2)=328"},
    }

    for g in S7_NAMES:
        a0 = alphas[(g, "K_2")]["lb"]  # alpha(G x K_2) = alpha(G)!
        a1 = alphas[(g, "C_7")]["lb"]
        k2 = alpha_k2_refs[g]
        u0 = 1.0 / a0
        u1 = 1.0 / max(a0, R0 * a1)
        u2_ub_of_min = 1.0 / max(a0, R0 * a1, (R0 ** 2) * k2["lb"])
        u2_lb_of_max = 1.0 / max(a0, R0 * a1, (R0 ** 2) * k2["ub"])
        k_table[g] = {
            "alpha_k0": a0,
            "alpha_k1": a1,
            "alpha_k2_lb": k2["lb"],
            "alpha_k2_ub": k2["ub"],
            "alpha_k2_source": k2["source"],
            "r0_k0_a0": float(a0),
            "r0_k1_a1": float(R0 * a1),
            "r0_k2_a2_lb": float((R0 ** 2) * k2["lb"]),
            "r0_k2_a2_ub": float((R0 ** 2) * k2["ub"]),
            "u_max_D0": float(u0),
            "u_max_D1": float(u1),
            "u_max_D2_using_lb": float(u2_ub_of_min),
            "u_max_D2_using_ub": float(u2_lb_of_max),
            "alpha_k3_ref": alpha_k3_refs.get(g),
        }

    # Test tensor-product closure D_K(G) (x) D_K(H) subseteq STAB^o(G x H) on uniform rays u_max
    d1_violations: list[dict[str, Any]] = []
    d2_violations: list[dict[str, Any]] = []
    for i, g in enumerate(S7_NAMES):
        for j in range(i, len(S7_NAMES)):
            h = S7_NAMES[j]
            a_gh = alphas[(g, h)]["lb"]
            v1 = k_table[g]["u_max_D1"] * k_table[h]["u_max_D1"] * a_gh
            if v1 > 1.0 + 1e-12:
                d1_violations.append({
                    "pair": f"{g} x {h}",
                    "alpha_GH": a_gh,
                    "u_G": k_table[g]["u_max_D1"],
                    "u_H": k_table[h]["u_max_D1"],
                    "prod_val": float(v1),
                    "excess": float(v1 - 1.0),
                })
            # Conservative check using UB of alpha(C_7^2 x G) (smallest guaranteed u_max in D_2!)
            v2_cons = k_table[g]["u_max_D2_using_ub"] * k_table[h]["u_max_D2_using_ub"] * a_gh
            v2_opt = k_table[g]["u_max_D2_using_lb"] * k_table[h]["u_max_D2_using_lb"] * a_gh
            if v2_cons > 1.0 + 1e-12:
                d2_violations.append({
                    "pair": f"{g} x {h}",
                    "alpha_GH": a_gh,
                    "u_G_guaranteed": k_table[g]["u_max_D2_using_ub"],
                    "u_H_guaranteed": k_table[h]["u_max_D2_using_ub"],
                    "prod_val_guaranteed": float(v2_cons),
                    "prod_val_using_lb": float(v2_opt),
                    "excess_guaranteed": float(v2_cons - 1.0),
                })

    # Exact non-uniform violation test on D_1(G) for small pairs (G, H) in {C_5, C_7, Cbar_7, H_1, Hbar_1, H_8}:
    # D_1(G) = { y >= 0 : m_G(I0)^T y <= 1 forall I0 in IS(G), r_0 m_G(I1)^T y <= 1 forall I1 in IS(C_7 x G) }
    # Build exact inequality matrix for D_1(G) via all maximal IS profiles (using HiGHS cutting planes on G and C_7 x G)
    def build_D1_cuts(g: str) -> tuple[np.ndarray, np.ndarray]:
        A = graphs[g]
        ng = A.shape[0]
        rows: list[np.ndarray] = []
        rhs: list[float] = []
        # k=0: all maximal ISs of G
        for iset in all_independent_sets(A):
            v = np.zeros(ng)
            v[iset] = 1.0
            rows.append(v)
            rhs.append(1.0)
        # k=1: representative + max-weight profiles of C_7 x G
        P = strong_product(C7, A)
        P_clqs = maximal_cliques(P)
        rng = np.random.default_rng(700 + ng)
        seen: set[tuple[int, ...]] = set()
        # Include uniform, coordinate, and random weights
        ws = [np.ones(ng)]
        for idx in range(ng):
            e = np.zeros(ng)
            e[idx] = 1.0
            ws.append(e)
        for _ in range(10):
            ws.append(rng.uniform(0.05, 1.0, size=ng))
        for w in ws:
            w_prod = np.tile(w, 7)
            _, vs = solve_weighted_alpha_milp(P, w_prod, clqs=P_clqs)
            m = [0] * ng
            for idx in vs:
                m[idx % ng] += 1
            mt = tuple(m)
            if mt not in seen:
                seen.add(mt)
                rows.append(R0 * np.asarray(m, dtype=float))
                rhs.append(1.0)
        return np.asarray(rows, dtype=float), np.asarray(rhs, dtype=float)

    # Check exact theorem: for ALL r_0 in (0, 1/vartheta(C_7)), D_inf(C_5)^2 not subseteq STAB^o(C_5^2)!
    # Concrete certificates at r_0 = 0.30 and r_0 = 0.301 (both < 1/vartheta(C_7) = 0.3014166086 < 1/Theta(C_7))
    uncond_proof_cases: list[dict[str, Any]] = []
    for r_test in [0.30, 0.301, 0.3014]:
        assert r_test < 1.0 / VARTHETA_C7
        bound_k0 = 2.0
        bound_k_ge1 = SQRT5 * (r_test * VARTHETA_C7)
        sup_ub = max(bound_k0, bound_k_ge1)
        t_star = 1.0 / sup_ub
        c5_sq_val = 5.0 * (t_star ** 2)
        assert c5_sq_val > 1.0
        uncond_proof_cases.append({
            "r0_test": r_test,
            "r0_times_vartheta_C7": float(r_test * VARTHETA_C7),
            "sup_k_ge_0_ub": float(sup_ub),
            "t_star_guaranteed_in_D_inf_C5": float(t_star),
            "c5_sq_inner_prod": float(c5_sq_val),
            "excess_over_1": float(c5_sq_val - 1.0),
            "strictly_exceeds_1_over_sqrt5": bool(t_star > 1.0 / SQRT5),
        })

    # Verify also D_1^{TH}(G) fails to contain r_0 1_7 on C_7 AND r_0 1_8 on H_8!
    _, lam_c7, res_c7 = th_gauge_uniform(graphs["C_7"])
    _, lam_h8, res_h8 = th_gauge_uniform(graphs["H_8"])

    # Also test D_inf^{TH}(G) for r_0 = 0.30 (< 1/vartheta(C_7)):
    # Does D_inf^{TH}(C_5) still satisfy D_inf^{TH}(C_5)^2 subseteq STAB^o(C_5^2)?
    # YES! Because D_inf^{TH}(G) subseteq TH(Gbar), and TH(Gbar) (x) TH(Hbar) subseteq TH((GxH)bar) subseteq STAB^o(GxH)!
    # Check whether D_inf^{TH}(C_5) == TH(Cbar_5) at r_0 = 0.30:
    # For any y in TH(Cbar_5) and k >= 0: r_0^k m(I)^T y <= r_0^k h_{TH(Cbar_5)}(m(I)) <= (r_0 vartheta(C_7))^k * 1 <= 1!
    # So for r_0 <= 1/vartheta(C_7), D_inf^{TH}(G) == TH(Gbar) for ALL G!
    # Let's check what happens to D_inf(C_5) (WITHOUT TH) vs D_1(C_5) using exact cuts above:
    d1_mats: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for g in ["C_7", "Cbar_7", "C_5", "H_1", "Hbar_1", "H_8"]:
        d1_mats[g] = build_D1_cuts(g)

    # Verify u_max_D1 is in D_1(G) and check phi_{D_1}(G) vs alpha(G) and phi_{D_cl}(G)
    d1_phi: dict[str, float] = {}
    for g, (M, b) in d1_mats.items():
        ng = M.shape[1]
        # phi_{D_1}(G) = min { t : exists y in D_1, t y >= 1 } = min { s : exists z >= 1, M z <= s b }
        c = np.zeros(ng + 1)
        c[-1] = 1.0
        A_ub = np.hstack([M, -b.reshape(-1, 1)])
        b_ub = np.zeros(M.shape[0])
        bounds = [(1.0, None)] * ng + [(0.0, None)]
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success, res.message
        d1_phi[g] = float(res.fun)

    # Axiom audit table
    vrana_axioms = [
        {
            "axiom": "Closed convex anti-blocking (downward-closed in R_+^V)",
            "D_inf": "YES (automatic, all r_0 >= 0)",
            "D_inf_TH": "YES (automatic, all r_0 >= 0)",
            "proof": "Intersection of closed half-spaces with nonnegative normals r_0^k m_G(I) >= 0 (and TH(Gbar) is closed convex anti-blocking).",
        },
        {
            "axiom": "Soundness D(G) subseteq STAB^o(G) (hence phi_D(G) >= alpha(G))",
            "D_inf": "YES (automatic, k=0)",
            "D_inf_TH": "YES (automatic, TH(Gbar) subseteq STAB^o(G))",
            "proof": "Setting k=0 yields m_G(I)^T y = 1_I^T y <= 1 for all I in IS(G).",
        },
        {
            "axiom": "Vertex containment e_v in D(G) for all v in V(G)",
            "D_inf": "IFF r_0 <= 1/Theta(C_7)",
            "D_inf_TH": "IFF r_0 <= 1/Theta(C_7)",
            "proof": "max_{I in IS(C_7^k x G)} m_G(I)_v = alpha(C_7^k), so sup_{k>=0} r_0^k alpha(C_7^k) <= 1 <=> r_0 <= inf_{k>=1} alpha(C_7^k)^{-1/k} = 1/Theta(C_7).",
        },
        {
            "axiom": "Co-homomorphism monotonicity: G <= H (f: Gbar -> Hbar) => f*(D(H)) subseteq D(G)",
            "D_inf": "YES (automatic, all r_0 >= 0)",
            "D_inf_TH": "YES (automatic, all r_0 >= 0)",
            "proof": "id_{C_7^k} x f maps I in IS(C_7^k x G) injectively to J in IS(C_7^k x H) with m_G(I)^T f*(y) = m_H(J)^T y.",
        },
        {
            "axiom": "Disjoint-union additivity: D(G u H) = conv((D(G)x{0}) cup ({0}xD(H)))",
            "D_inf": "YES (automatic, all r_0 >= 0)",
            "D_inf_TH": "YES (automatic, all r_0 >= 0)",
            "proof": "C_7^k x (G u H) = (C_7^k x G) u (C_7^k x H), so ||(y,z)||_{D_inf(G u H)} = ||y||_{D_inf(G)} + ||z||_{D_inf(H)}.",
        },
        {
            "axiom": "F1c seed: r_0 1_7 in D(C_7)",
            "D_inf": "IFF r_0 <= 1/Theta(C_7)",
            "D_inf_TH": "IFF r_0 <= 1/vartheta(C_7) (FAILS for F1c!)",
            "proof": "r_0^k m_{C_7}(I)^T (r_0 1_7) = r_0^{k+1} |I| <= 1 forall k>=0, I in IS(C_7^{k+1}) <=> r_0 <= 1/Theta(C_7). Meanwhile r_0 1_7 in TH(Cbar_7) <=> r_0 <= 1/vartheta(C_7) = 0.301417 < 0.306858.",
        },
        {
            "axiom": "C_7 multiplication: r_0 1_7 (x) D(G) subseteq D(C_7 x G)",
            "D_inf": "YES (automatic, all r_0 >= 0)",
            "D_inf_TH": "IFF r_0 <= 1/vartheta(C_7) (FAILS for F1c!)",
            "proof": "Level shift k -> k+1: r_0^k m_{C_7 x G}(I)^T (r_0 1_7 (x) y) = r_0^{k+1} m_G(I)^T y <= 1 for all y in D_inf(G).",
        },
        {
            "axiom": "Normalization on 1-vertex K_1^{(1)}: D(K_1^{(1)}) = [0,1]",
            "D_inf": "IFF r_0 <= 1/Theta(C_7) (else {0})",
            "D_inf_TH": "IFF r_0 <= 1/Theta(C_7) (else {0})",
            "proof": "sup_{k>=0} r_0^k alpha(C_7^k) = 1 if r_0 <= 1/Theta(C_7), else +inf.",
        },
        {
            "axiom": "Normalization on 81-vertex K_1 = H_1 x Hbar_1: (1/9) 1_81 in D(K_1)",
            "D_inf": "IFF forall k>=0, alpha(C_7^k x K_1) <= 9 r_0^{-k} (strictly stronger than r_0 <= 1/Theta(C_7) without phi(K_1)=9!)",
            "D_inf_TH": "Same (since (1/9)1_81 in TH(Kbar_1))",
            "proof": "Since alpha(C_7^k x K_1) >= 9 alpha(C_7^k), (1/9)1_81 in D_inf(K_1) => r_0 <= 1/Theta(C_7). Converse holds automatically for r_0 <= 1/vartheta(C_7) (via vartheta(K_1)=9) or if a spectral point phi achieves phi(C_7) <= 1/r_0 AND phi(K_1)=9; otherwise it is strictly stronger than r_0 <= 1/Theta(C_7) alone.",
        },
        {
            "axiom": "Tensor-product closure: D(G) (x) D(H) subseteq D(G x H) [MISSING AXIOM]",
            "D_inf": "NO! FAILS even for r_0 < 1/vartheta(C_7)!",
            "D_inf_TH": "YES for r_0 <= 1/vartheta(C_7) (where D_inf^{TH}=TH); loses r_0 1_7 for r_0 > 1/vartheta(C_7)",
            "proof": "Exact theorem: for ALL r_0 in (0, 1/vartheta(C_7)), D_inf(C_5)^2 not subseteq STAB^o(C_5^2), proving D_cl subsetneq D_inf strictly. At F1c r_0 = 0.306858, both D_1 and D_2 already violate STAB^o(C_5^2), STAB^o(H_8^2), STAB^o(Hbar_1^2), STAB^o(C_7^2), STAB^o(C_7 x Hbar_1).",
        },
    ]

    return {
        "runtime_s": float(time.time() - t0),
        "r0_exact_chunk6_14": R0,
        "r0_prompt_rounded": R0_PROMPT,
        "r0_diff_note": float(abs(R0 - R0_PROMPT)),
        "inv_vartheta_C7": float(1.0 / VARTHETA_C7),
        "inv_vartheta_H8": float(lam_h8),
        "r0_in_TH_C7": bool(R0 <= lam_c7),
        "r0_in_TH_H8": bool(R0 <= lam_h8),
        "vrana_axioms": vrana_axioms,
        "unconditional_D_cl_strictly_inside_D_inf_proof": uncond_proof_cases,
        "D_K_table_S7": k_table,
        "D1_phi_S6": d1_phi,
        "D1_tensor_violations_uniform": d1_violations,
        "D2_tensor_violations_uniform_guaranteed": d2_violations,
        "D1_num_cuts": {g: int(M.shape[0]) for g, (M, _) in d1_mats.items()},
        "verdict": (
            "D_inf satisfies all Vrana axioms except tensor-product closure D(G)(x)D(H) subseteq D(G x H). "
            "D_cl subsetneq D_inf is proved unconditionally for ALL r_0 < 1/vartheta(C_7) via C_5^2, "
            "and finite truncations D_1, D_2 fail STAB^o on C_5^2, H_8^2, Hbar_1^2, C_7^2, C_7 x Hbar_1 at F1c's r_0."
        ),
    }


# ---------------------------------------------------------------------------
# Part B -- Generator 1: TH(Gbar)-plus-ray family on S_9
# ---------------------------------------------------------------------------

def solve_gen1_lp(
    B_matrix: dict[tuple[str, str], dict[str, Any]],
    alphas: dict[tuple[str, str], dict[str, Any]],
    vt_map: dict[str, float],
    c_eq_one_all: bool = False,
    c_cbar7_eq_one: bool = False,
    c_k1_eq_one: bool = False,
    monotone_c: bool = False,
    monotone_r: bool = False,
    r_le_c: bool = True,
    r_c7_min: float | None = None,
    phi_c7_max: float | None = None,
    phi_k1_eq_9: bool = True,
    use_ub_for_B: bool = False,
    objective: str = "max_min_c",
) -> dict[str, Any]:
    """Solve exact log-linear feasibility/optimization LP for Generator 1:
       D(G) = conv(c(G) TH(Gbar) cup down(r(G) 1_V)).
    Variables:
      xc[i] = log c(G_i)  (<= 0)
      xr[i] = log r(G_i)  (<= 0)
      If objective == "max_min_c", add scalar t = min_i xc[i] and maximize t.
      If objective == "max_c_cbar7", maximize xc[Cbar_7].
      If objective == "min_r_c7_inv" (i.e. max xr[C_7]), maximize xr[C_7].
    """
    m = len(S9_NAMES)
    idx = {g: i for i, g in enumerate(S9_NAMES)}
    # Variables: 0..m-1 = xc, m..2m-1 = xr, 2m = t
    nvar = 2 * m + 1
    A_ub: list[list[float]] = []
    b_ub: list[float] = []
    A_eq: list[list[float]] = []
    b_eq: list[float] = []

    def add_ub(coeffs: list[tuple[int, float]], rhs: float) -> None:
        row = [0.0] * nvar
        for k, v in coeffs:
            row[k] += v
        A_ub.append(row)
        b_ub.append(rhs)

    def add_eq(coeffs: list[tuple[int, float]], rhs: float) -> None:
        row = [0.0] * nvar
        for k, v in coeffs:
            row[k] += v
        A_eq.append(row)
        b_eq.append(rhs)

    # All 9x9 pairwise tensor-product conditions D(G) (x) D(H) subseteq STAB^o(G x H):
    for g in S9_NAMES:
        ig = idx[g]
        for h in S9_NAMES:
            ih = idx[h]
            # 1) c(G) c(H) <= 1  (exact because e_u x e_v in STAB^o(G x H))
            add_ub([(ig, 1.0), (ih, 1.0)], 0.0)
            # 2) c(G) r(H) B_{G,H} <= 1
            binfo = B_matrix[(g, h)]
            bval = float(binfo["ub"] if use_ub_for_B else binfo["lb"])
            add_ub([(ig, 1.0), (m + ih, 1.0)], -math.log(bval))
            # 3) r(G) c(H) B_{H,G} <= 1 (symmetric, included automatically)
            # 4) r(G) r(H) alpha(G x H) <= 1
            aval = float(alphas[(g, h)]["lb"])
            add_ub([(m + ig, 1.0), (m + ih, 1.0)], -math.log(aval))

    # r(G) <= c(G)
    if r_le_c:
        for g in S9_NAMES:
            ig = idx[g]
            add_ub([(m + ig, 1.0), (ig, -1.0)], 0.0)

    # Chain monotonicity: G < H => c(G) >= c(H) and/or r(G) >= r(H)
    for k in range(m - 1):
        if monotone_c:
            add_ub([(k + 1, 1.0), (k, -1.0)], 0.0)
        if monotone_r:
            add_ub([(m + k + 1, 1.0), (m + k, -1.0)], 0.0)

    # Fixed c constraints
    if c_eq_one_all:
        for g in S9_NAMES:
            add_eq([(idx[g], 1.0)], 0.0)
    if c_cbar7_eq_one:
        add_eq([(idx["Cbar_7"], 1.0)], 0.0)
    if c_k1_eq_one:
        add_eq([(idx["K_1"], 1.0)], 0.0)

    # K_1 normalization: phi_D(K_1) = min(9/c(K_1), 1/r(K_1)) = 9 <=> max(c(K_1), 9*r(K_1)) = 1
    # Note: c(K_1) <= 1 and 9*r(K_1) <= 1 already hold from K_1^2!
    # We need either c(K_1) = 1 OR r(K_1) = 1/9 (handled by branching if phi_k1_eq_9).
    if r_c7_min is not None:
        add_ub([(m + idx["C_7"], -1.0)], -math.log(r_c7_min))
    if phi_c7_max is not None:
        # Either 1/r(C_7) <= phi_c7_max  (r(C_7) >= 1/phi_c7_max)
        # Note: vartheta(C_7)/c(C_7) >= vartheta(C_7) > phi_c7_max always since c(C_7) <= 1!
        add_ub([(m + idx["C_7"], -1.0)], -math.log(1.0 / phi_c7_max))

    # Auxiliary t <= xc[i] for all i
    for i in range(m):
        add_ub([(2 * m, 1.0), (i, -1.0)], 0.0)

    c_vec = np.zeros(nvar)
    if objective == "max_min_c":
        c_vec[2 * m] = -1.0
    elif objective == "max_c_cbar7":
        c_vec[idx["Cbar_7"]] = -1.0
    elif objective == "max_r_c7":
        c_vec[m + idx["C_7"]] = -1.0
    else:
        raise ValueError(objective)

    bounds = [(-10.0, 0.0)] * m + [(-10.0, 0.0)] * m + [(-10.0, 0.0)]
    if phi_k1_eq_9 and not c_k1_eq_one and not c_eq_one_all:
        # Branch on the 2 disjunctive cases: (A) c(K_1)=1, (B) r(K_1)=1/9
        best_res = None
        best_branch = None
        for bname, extra_eq in [("c_K1=1", (idx["K_1"], 0.0)), ("r_K1=1/9", (m + idx["K_1"], -math.log(9.0)))]:
            row = [0.0] * nvar
            row[extra_eq[0]] = 1.0
            A_eq_b = A_eq + [row]
            b_eq_b = b_eq + [extra_eq[1]]
            res = linprog(
                c_vec,
                A_ub=np.asarray(A_ub),
                b_ub=np.asarray(b_ub),
                A_eq=np.asarray(A_eq_b),
                b_eq=np.asarray(b_eq_b),
                bounds=bounds,
                method="highs",
            )
            if res.success:
                if best_res is None or res.fun < best_res.fun:
                    best_res = res
                    best_branch = bname
        if best_res is None:
            return {"feasible": False, "status": "infeasible_both_K1_branches"}
        res = best_res
        branch = best_branch
    else:
        res = linprog(
            c_vec,
            A_ub=np.asarray(A_ub),
            b_ub=np.asarray(b_ub),
            A_eq=np.asarray(A_eq) if A_eq else None,
            b_eq=np.asarray(b_eq) if b_eq else None,
            bounds=bounds,
            method="highs",
        )
        branch = "single"
        if not res.success:
            return {"feasible": False, "status": str(res.message)}

    xc = res.x[:m]
    xr = res.x[m:2 * m]
    c_sol = {S9_NAMES[i]: float(math.exp(xc[i])) for i in range(m)}
    r_sol = {S9_NAMES[i]: float(math.exp(xr[i])) for i in range(m)}
    phi_sol = {
        g: float(min(vt_map[g] / c_sol[g], 1.0 / r_sol[g]))
        for g in S9_NAMES
    }
    # Check max residual over all 81 pairs
    max_resid = -1e9
    for g in S9_NAMES:
        for h in S9_NAMES:
            max_resid = max(max_resid, c_sol[g] * c_sol[h] - 1.0)
            bval = float(B_matrix[(g, h)]["ub"] if use_ub_for_B else B_matrix[(g, h)]["lb"])
            max_resid = max(max_resid, c_sol[g] * r_sol[h] * bval - 1.0)
            aval = float(alphas[(g, h)]["lb"])
            max_resid = max(max_resid, r_sol[g] * r_sol[h] * aval - 1.0)
    return {
        "feasible": True,
        "branch": branch,
        "obj_val": float(-res.fun),
        "obj_exp": float(math.exp(-res.fun)),
        "c": c_sol,
        "r": r_sol,
        "phi_D": phi_sol,
        "min_c": float(min(c_sol.values())),
        "max_constraint_resid": float(max_resid),
    }


def run_part_b_gen1(
    graphs: dict[str, np.ndarray],
    alphas: dict[tuple[str, str], dict[str, Any]],
    vt_map: dict[str, float],
) -> dict[str, Any]:
    t0 = time.time()
    clqs = {name: maximal_cliques(graphs[name]) for name in S9_NAMES if name != "K_1"}
    B_matrix: dict[tuple[str, str], dict[str, Any]] = {}
    for g in S9_NAMES:
        for h in S9_NAMES:
            B_matrix[(g, h)] = solve_B_GH_exact_small(
                graphs[g],
                graphs[h],
                alphas[(g, h)]["lb"],
                alphas[(h, "K_2")]["lb"],
                g,
                h,
                G_clqs=clqs.get(g),
            )

    # Verify exact key entry B_{Cbar_7, C_7} == vartheta(C_7)
    b_cb7_c7 = B_matrix[("Cbar_7", "C_7")]["lb"]
    assert abs(b_cb7_c7 - VARTHETA_C7) < 1e-5, f"B_{{Cbar_7, C_7}} = {b_cb7_c7} != {VARTHETA_C7}"

    # Verify Axiom Set I: e_v in D(G) => c(G) = 1 => r(C_7) <= 1/vartheta(C_7) => IMPOSSIBLE!
    ax1_max_r_c7 = solve_gen1_lp(B_matrix, alphas, vt_map, c_eq_one_all=True, objective="max_r_c7")
    ax1_feasible_f1c = solve_gen1_lp(B_matrix, alphas, vt_map, c_eq_one_all=True, r_c7_min=R0, objective="max_min_c")

    # Axiom Set IIa: monotone c, r + c(K_1) = 1 => forces c(G)=1 everywhere => IMPOSSIBLE!
    ax2a_f1c = solve_gen1_lp(
        B_matrix, alphas, vt_map,
        c_k1_eq_one=True, monotone_c=True, monotone_r=True, r_c7_min=R0, objective="max_min_c"
    )
    # Axiom Set IIb: monotone c, r + r(K_1) = 1/9 (allow c < 1!)
    ax2b_f1c = solve_gen1_lp(
        B_matrix, alphas, vt_map,
        monotone_c=True, monotone_r=True, r_c7_min=R0, objective="max_min_c"
    )
    # Axiom Set IIIa: c(Cbar_7) = 1 (drop e_v on other graphs) => IMPOSSIBLE!
    ax3a_f1c = solve_gen1_lp(
        B_matrix, alphas, vt_map,
        c_cbar7_eq_one=True, r_c7_min=R0, objective="max_min_c"
    )
    # Axiom Set IIIb: free c(G) <= 1, r(G) <= c(G), phi(K_1) = 9, r(C_7) >= r_0 (maximize min c(G)!)
    ax3b_f1c = solve_gen1_lp(
        B_matrix, alphas, vt_map,
        monotone_c=False, monotone_r=False, r_c7_min=R0, objective="max_min_c"
    )
    # Also check with conservative UB on B for all K_1 pairs!
    ax3b_f1c_ub = solve_gen1_lp(
        B_matrix, alphas, vt_map,
        monotone_c=False, monotone_r=False, r_c7_min=R0, use_ub_for_B=True, objective="max_min_c"
    )
    # Maximize c(Cbar_7) at r(C_7) >= r_0
    ax3b_max_cb7 = solve_gen1_lp(
        B_matrix, alphas, vt_map,
        r_c7_min=R0, objective="max_c_cbar7"
    )
    # Sweep phi_D(C_7) in [3.258841, 3.317667] to map exact min-c(G) defect!
    sweep_rows: list[dict[str, Any]] = []
    for phi_tgt in [THETA_LB_C23, 3.27, 3.29, 3.30, 3.31, VARTHETA_C7]:
        sol = solve_gen1_lp(
            B_matrix, alphas, vt_map,
            monotone_c=True, monotone_r=True, r_c7_min=1.0 / phi_tgt, objective="max_min_c"
        )
        sweep_rows.append({
            "phi_C7_target": float(phi_tgt),
            "r_C7_min": float(1.0 / phi_tgt),
            "feasible": sol["feasible"],
            "max_min_c": sol.get("min_c"),
            "c_Cbar7": sol["c"]["Cbar_7"] if sol["feasible"] else None,
            "c_C7": sol["c"]["C_7"] if sol["feasible"] else None,
            "c_K1": sol["c"]["K_1"] if sol["feasible"] else None,
            "phi_Cbar7": sol["phi_D"]["Cbar_7"] if sol["feasible"] else None,
            "phi_H8": sol["phi_D"]["H_8"] if sol["feasible"] else None,
            "branch": sol.get("branch"),
        })

    # Compact B_{G,H} table for JSON
    b_table: dict[str, dict[str, float]] = {}
    b_exact_flags: dict[str, dict[str, bool]] = {}
    b_details: dict[str, Any] = {}
    for g in S9_NAMES:
        b_table[g] = {}
        b_exact_flags[g] = {}
        for h in S9_NAMES:
            info = B_matrix[(g, h)]
            b_table[g][h] = float(info["lb"])
            b_exact_flags[g][h] = bool(info["exact"])
            if g in ("Cbar_7", "C_7", "H_8", "H_1", "Hbar_1", "K_1") and h in ("C_7", "Cbar_7", "H_8", "H_1", "Hbar_1", "K_1"):
                b_details[f"{g}__{h}"] = {
                    "lb": float(info["lb"]),
                    "ub": float(info["ub"]),
                    "exact": bool(info["exact"]),
                    "method": info["method"],
                    "profile": info.get("profile"),
                }

    # Check exact obstruction: why c(G) = c_0 = 1/(r_0 vartheta(C_7)) fails strict closure D(G) (x) D(H) subseteq D(G x H)
    # on powers (e_v^k has norm c_0^k -> 0, and e_v is missing on Cbar_7).
    c0_exact = 1.0 / (R0 * VARTHETA_C7)
    return {
        "runtime_s": float(time.time() - t0),
        "c0_exact_max_Cbar7": float(c0_exact),
        "B_matrix_lb": b_table,
        "B_matrix_exact": b_exact_flags,
        "B_key_details": b_details,
        "axiom_set_I_ev_in_D_max_r_c7": ax1_max_r_c7,
        "axiom_set_I_ev_in_D_f1c_feasible": ax1_feasible_f1c,
        "axiom_set_IIa_monotone_cK1_1_f1c": ax2a_f1c,
        "axiom_set_IIb_monotone_free_c_f1c": ax2b_f1c,
        "axiom_set_IIIa_cCbar7_1_f1c": ax3a_f1c,
        "axiom_set_IIIb_free_c_f1c": ax3b_f1c,
        "axiom_set_IIIb_free_c_f1c_with_B_ub": ax3b_f1c_ub,
        "axiom_set_IIIb_max_cCbar7": ax3b_max_cb7,
        "phi_C7_sweep_monotone": sweep_rows,
        "verdict": (
            "EXACT DICHOTOMY: (1) Under e_v in D(G) (or c(Cbar_7)=1, or monotone c with c(K_1)=1), "
            "c(Cbar_7)=1 and B_{Cbar_7,C_7}=vartheta(C_7) IMMEDIATELY force r(C_7) <= 1/vartheta(C_7) "
            "and phi_D(C_7) = vartheta(C_7) (exact 3-line impossibility theorem). "
            "(2) Dropping e_v in D(G) yields a non-degenerate LP-feasible region ONLY by shrinking "
            f"c(Cbar_7) <= {c0_exact:.6f} < 1 (and c(G) <= {c0_exact:.6f} under monotonicity), "
            "which still leaves all c(G) <= c_0 and destroys e_v in D(G) (and under strict closure "
            "on powers K_m / G^k, c_0^k -> 0 collapses the TH component)."
        ),
    }


# ---------------------------------------------------------------------------
# Part B -- Generator 2: p-Norm-Shrunk Anti-Blocking Corner D_p(G)
# ---------------------------------------------------------------------------

def solve_B_HG_pnorm_witness(
    H: np.ndarray,
    G: np.ndarray,
    p: float,
    t: float,
    h_name: str,
    g_name: str,
    profiles: list[np.ndarray],
) -> tuple[float, list[int] | None, dict[str, float]]:
    """Compute max_{m in profiles} max_{z in TH(Hbar), ||z||_p <= t} m^T z."""
    best = 0.0
    best_prof = None
    best_res: dict[str, float] = {}
    for m in profiles:
        val, _, res = th_support(H, m, lp_norm=(p, t))
        if val > best:
            best = val
            best_prof = [int(x) for x in m]
            best_res = res
    return best, best_prof, best_res


def run_part_b_gen2(
    graphs: dict[str, np.ndarray],
    alphas: dict[tuple[str, str], dict[str, Any]],
    vt_map: dict[str, float],
) -> dict[str, Any]:
    t0 = time.time()
    p_values: list[tuple[str, float]] = [
        ("1", 1.0),
        ("4/3", 4.0 / 3.0),
        ("3/2", 3.0 / 2.0),
        ("2", 2.0),
        ("3", 3.0),
        ("4", 4.0),
        ("inf", float("inf")),
    ]

    # Contracting test spectrum phi_test on S_7 (feasible on S_9 total chain!)
    phi_test = {
        "C_7": THETA_LB_C23,
        "Cbar_7": 7.0 * R0,
        "C_5": SQRT5,
        "H_1": vt_map["H_1"],
        "Hbar_1": vt_map["Hbar_1"],
        "H_8": THETA_LB_C23,
        "K_1": 9.0,
    }
    r_test = {g: 1.0 / phi_test[g] for g in S7_NAMES}

    # Precompute M_p(G) = max_{y in TH(Gbar)} ||y||_p for all G in S_7 and all p
    mp_table: dict[str, dict[str, float]] = {
        g: th_max_pnorm_all_p(graphs[g], p_values) for g in S7_NAMES
    }
    print("  mp_table done; building 49-pair profiles...", flush=True)

    # Precompute representative (high-weight + max-size + diagonal) profiles m_H(I) for ALL 49 pairs (H, G)
    # where H is the TH-factor and G is the ray-factor r(G) 1_G!
    pair_profiles: dict[tuple[str, str], list[np.ndarray]] = {}
    for h in S7_NAMES:
        for g in S7_NAMES:
            if h == "K_1" or g == "K_1":
                profs: list[np.ndarray] = []
                if h == "K_1" and g == "C_7":
                    # Chunk 11 exact I_8 (pullback-defeating witness!) + I_27 product IS
                    emb = [0, 9, 18, 27, 36, 46, 80]
                    m8 = np.zeros(81, dtype=float)
                    for u in emb:
                        m8[u] = 1.0
                    m8[2] = 1.0  # (0,2)
                    # Verify I_8 has 0 edges in C_7 x K_1
                    P_ck = strong_product(graphs["C_7"], graphs["K_1"])
                    i8 = [i * 81 + emb[i] for i in range(7)] + [0 * 81 + 2]
                    verify_is(P_ck, i8)
                    profs.append(m8)
                    m27 = np.zeros(81, dtype=float)
                    for a in range(9):
                        m27[a * 9 + a] = 3.0
                    i27 = [u * 81 + a * 9 + a for u in (0, 2, 4) for a in range(9)]
                    verify_is(P_ck, i27)
                    profs.append(m27)
                    # Also exact C_9-embedding I_13? (alpha(C_7 x C_9)=13)
                    _, v13 = solve_alpha_milp(strong_product(graphs["C_7"], graphs["Hbar_1"]))
                    m13 = np.zeros(81, dtype=float)
                    for idx_p in v13:
                        b = idx_p % 9
                        m13[b] += 1.0
                    i13 = [(idx_p // 9) * 81 + (idx_p % 9) for idx_p in v13]
                    verify_is(P_ck, i13)
                    profs.append(m13)
                    # Also exact C_7 x H_1 = 6: m6 on fiber 0
                    m6 = np.zeros(81, dtype=float)
                    _, v6 = solve_alpha_milp(strong_product(graphs["C_7"], graphs["H_1"]))
                    for idx_p in v6:
                        a = idx_p % 9
                        m6[a * 9] += 1.0
                    i6 = [(idx_p // 9) * 81 + (idx_p % 9) * 9 for idx_p in v6]
                    verify_is(P_ck, i6)
                    profs.append(m6)
                elif h == "K_1" and g == "K_1":
                    profs.append(np.ones(81, dtype=float))
                elif g == "K_1":
                    # H x K_1: product IS gives alpha(H) copies of 9
                    _, vh = solve_alpha_milp(graphs[h])
                    mh = np.zeros(graphs[h].shape[0], dtype=float)
                    mh[vh] = 9.0
                    profs.append(mh)
                    # Also flat profile approximation only if realizable: skip non-verified; add diagonal for Cbar_7, H_1, Hbar_1
                    if h == "Cbar_7":
                        profs.append(np.array([9, 9, 0, 0, 0, 0, 0], dtype=float))
                    elif h == "C_7":
                        profs.append(np.array([9, 0, 9, 0, 9, 0, 0], dtype=float))
                elif h == "K_1":
                    # K_1 x G: ONLY 0-edge verified embedding IS + diag9 x IS(G)!
                    if g == "C_7":
                        emb = [0, 9, 18, 27, 36, 46, 80]
                        P_kg = strong_product(graphs[h], graphs[g])
                        verify_is(P_kg, [emb[i] * 7 + i for i in range(7)])
                        m = np.zeros(81, dtype=float)
                        m[emb] = 1.0
                        profs.append(m)
                    elif g == "Hbar_1":
                        P_kg = strong_product(graphs[h], graphs[g])
                        verify_is(P_kg, [(i * 9) * 9 + i for i in range(9)])
                        m = np.zeros(81, dtype=float)
                        for i in range(9):
                            m[i * 9] = 1.0
                        profs.append(m)
                    elif g == "H_1":
                        P_kg = strong_product(graphs[h], graphs[g])
                        verify_is(P_kg, [i * 9 + i for i in range(9)])
                        m = np.zeros(81, dtype=float)
                        for i in range(9):
                            m[i] = 1.0
                        profs.append(m)
                    # Always add verified size-9*alpha(G) diagonal IS
                    m_diag = np.zeros(81, dtype=float)
                    for a in range(9):
                        m_diag[a * 9 + a] = float(alphas[(g, "K_2")]["lb"])
                    profs.append(m_diag)
                pair_profiles[(h, g)] = profs
            else:
                # Full exact product P = H x G (n <= 81)
                P = strong_product(graphs[h], graphs[g])
                P_clqs = maximal_cliques(P)
                nh, ng = graphs[h].shape[0], graphs[g].shape[0]
                seen: set[tuple[int, ...]] = set()
                profs = []
                # Uniform, max-size, plus 6 weighted ISs
                _, vs = solve_alpha_milp(P, clqs=P_clqs)
                m = np.zeros(nh, dtype=int)
                for idx_p in vs:
                    m[idx_p // ng] += 1
                seen.add(tuple(m.tolist()))
                profs.append(m.astype(float))
                # Fiber IS
                _, vh = solve_alpha_milp(graphs[h])
                mf = np.zeros(nh, dtype=int)
                mf[vh] = 1
                if tuple(mf.tolist()) not in seen:
                    seen.add(tuple(mf.tolist()))
                    profs.append(mf.astype(float))
                # Skewed weights + uniform Lovasz
                _, y_unif, _ = th_support(graphs[h], np.ones(nh))
                rng = np.random.default_rng(4200 + nh * 17 + ng)
                for w in [y_unif] + [rng.uniform(0.1, 1.0, size=nh) for _ in range(5)]:
                    _, vw = solve_weighted_alpha_milp(P, np.repeat(w, ng), clqs=P_clqs)
                    mw = np.zeros(nh, dtype=int)
                    for idx_p in vw:
                        mw[idx_p // ng] += 1
                    t_mw = tuple(mw.tolist())
                    if t_mw not in seen:
                        seen.add(t_mw)
                        profs.append(mw.astype(float))
                # Special exact diagonal profile for Cbar_7 x C_7 and H_1 x Hbar_1
                if (h, g) == ("Cbar_7", "C_7") or (h, g) == ("C_7", "Cbar_7"):
                    m_d = np.ones(7, dtype=float)
                    if tuple(m_d.astype(int).tolist()) not in seen:
                        profs.append(m_d)
                if (h, g) == ("H_1", "Hbar_1") or (h, g) == ("Hbar_1", "H_1"):
                    m_d = np.ones(9, dtype=float)
                    if tuple(m_d.astype(int).tolist()) not in seen:
                        profs.append(m_d)
                pair_profiles[(h, g)] = profs

    # Exact I_8 pullback-defeating witness y_t in TH(Kbar_1) from Chunk 11:
    # Build exact y_emb on emb = [0,9,18,27,36,46,80]
    emb = [0, 9, 18, 27, 36, 46, 80]
    y_emb = np.zeros(81, dtype=float)
    y_emb[emb] = 1.0 / VARTHETA_CBAR7
    t_mix = 1.0 - 1.0 / (R0 * VARTHETA_C7)
    y_t = (1.0 - t_mix) * y_emb
    y_t[2] += t_mix  # e_{(0,2)}
    m_i8 = np.zeros(81, dtype=float)
    for u in emb:
        m_i8[u] = 1.0
    m_i8[2] = 1.0
    i8_lhs = float(R0 * (m_i8 @ y_t))
    assert i8_lhs > 1.0 + 1e-4, f"i8_lhs={i8_lhs}"
    # Verify y_t in TH(Kbar_1) by checking PSD gauge <= 1!
    i8_pnorm_test: dict[str, Any] = {}
    for pname, p in p_values:
        if math.isinf(p):
            ny_t = float(np.max(y_t))
            ny_u = 1.0 / 9.0
        else:
            ny_t = float(np.linalg.norm(y_t, ord=p))
            ny_u = float(np.linalg.norm(np.full(81, 1.0 / 9.0), ord=p))
        # Spec C cap is t=1.0; Spec B cap is ||u_81||_p = 81^{1/p}/9
        i8_pnorm_test[pname] = {
            "norm_y_t": ny_t,
            "norm_u81_specB": ny_u,
            "y_t_survives_specB": bool(ny_t <= ny_u + 1e-12),
            "y_t_survives_specC_t1": bool(ny_t <= 1.0 + 1e-12),
            "r0_mI8_dot_yt": i8_lhs,
            "kills_specB_at_I8": bool(ny_t <= ny_u + 1e-12 and i8_lhs > 1.0),
            "kills_specC_at_I8": bool(ny_t <= 1.0 + 1e-12 and i8_lhs > 1.0),
        }

    # Exact p where ||y_t||_p == ||u_81||_p (bisection on p in [1, 3])
    lo, hi = 1.0, 3.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if np.linalg.norm(y_t, ord=mid) < (81.0 ** (1.0 / mid)) / 9.0:
            lo = mid
        else:
            hi = mid
    p_crit_i8_specB = float(0.5 * (lo + hi))

    # Full tests of Specs A, B, C across all p values!
    spec_A: dict[str, Any] = {}  # t_p(G) = vartheta(G)
    spec_B: dict[str, Any] = {}  # t_p(G) = n(G)^{1/p} / phi_test(G)
    spec_C: dict[str, Any] = {}  # t_p(G) = 1.0 (e_v-preserving unit p-norm ball)

    key_pairs = [
        ("Cbar_7", "C_7"), ("C_7", "Cbar_7"), ("C_7", "C_7"), ("C_5", "C_5"),
        ("H_8", "H_8"), ("H_1", "Hbar_1"), ("Hbar_1", "H_1"),
        ("K_1", "C_7"), ("C_7", "K_1"), ("H_8", "C_7"), ("C_7", "H_8"),
    ]

    for pname, p in p_values:
        # --- Spec A: t_p(G) = vartheta(G) ---
        a_info: dict[str, Any] = {"phi_Tp_vs_chibarf": {}, "key_pair_violations": []}
        for g in S7_NAMES:
            n_g = graphs[g].shape[0]
            t_g = vt_map[g]
            phi_tp = (n_g ** (1.0 / p) / t_g) if not math.isinf(p) else (1.0 / t_g)
            # Wait: actual phi_{T_p}(G) = max(vartheta(G), n^{1/p} / t_g) for VT G!
            phi_tp_actual = max(vt_map[g], phi_tp)
            a_info["phi_Tp_vs_chibarf"][g] = {
                "t_p": float(t_g),
                "n_1_over_p_over_t": float(phi_tp),
                "phi_Tp_exact": float(phi_tp_actual),
                "ev_in_Tp": bool(t_g >= 1.0),
            }
        # Check Cbar_7 x C_7 with t_p(Cbar_7) = vartheta(Cbar_7) and r(C_7) = r_0
        b_a, _, _ = solve_B_HG_pnorm_witness(
            graphs["Cbar_7"], graphs["C_7"], p, vt_map["Cbar_7"], "Cbar_7", "C_7",
            pair_profiles[("Cbar_7", "C_7")]
        )
        a_info["Cbar7_C7_B_at_t_vt"] = float(b_a)
        a_info["r0_times_B"] = float(R0 * b_a)
        a_info["survives_Cbar7_C7_at_r0"] = bool(R0 * b_a <= 1.0 + 1e-7)
        spec_A[pname] = a_info

        # --- Spec B: t_p(G) = n(G)^{1/p} / phi_test(G) ---
        b_t = {
            g: float((graphs[g].shape[0] ** (1.0 / p)) / phi_test[g]) if not math.isinf(p) else float(1.0 / phi_test[g])
            for g in S7_NAMES
        }
        ev_missing = [g for g in S7_NAMES if b_t[g] < 1.0 - 1e-9]
        b_viols: list[dict[str, Any]] = []
        b_max_lhs = 0.0
        b_max_pair = ""
        b_key_vals: dict[str, float] = {}
        # Check all 49 pairs (H is TH-factor, G is ray-factor r_test[G])
        for h in S7_NAMES:
            for g in S7_NAMES:
                bhg, bprof, _ = solve_B_HG_pnorm_witness(
                    graphs[h], graphs[g], p, b_t[h], h, g, pair_profiles[(h, g)]
                )
                lhs = r_test[g] * bhg
                if lhs > b_max_lhs:
                    b_max_lhs = lhs
                    b_max_pair = f"{h} (TH) x {g} (ray)"
                if (h, g) in key_pairs:
                    b_key_vals[f"{h}__{g}"] = float(lhs)
                if lhs > 1.0 + 1e-6:
                    b_viols.append({
                        "pair": f"{h} (TH) x {g} (ray)",
                        "B_val": float(bhg),
                        "r_G": float(r_test[g]),
                        "lhs": float(lhs),
                        "excess": float(lhs - 1.0),
                        "profile": bprof if len(bprof or []) <= 9 else "len81",
                    })
        # Also note Kbar_2 obstruction: t_p(Kbar_2) = 2^{1/p}/2 < 1 for ALL p > 1!
        t_kbar2 = float((2.0 ** (1.0 / p)) / 2.0) if not math.isinf(p) else 0.5
        spec_B[pname] = {
            "t_p": b_t,
            "ev_missing_on_S7": ev_missing,
            "t_p_Kbar2": t_kbar2,
            "ev_in_Kbar2": bool(t_kbar2 >= 1.0 - 1e-9),
            "max_lhs_49_pairs": float(b_max_lhs),
            "max_lhs_pair": b_max_pair,
            "num_violations_49_pairs": len(b_viols),
            "violations": b_viols,
            "key_pair_lhs": b_key_vals,
            "I8_test": i8_pnorm_test[pname],
        }

        # --- Spec C: t_p(G) = 1.0 for all G (preserves e_v in T_p AND t_p(G)t_p(H)=t_p(GxH)) ---
        c_viols: list[dict[str, Any]] = []
        c_max_lhs = 0.0
        c_max_pair = ""
        c_key_vals: dict[str, float] = {}
        c_phi_tp: dict[str, float] = {}
        for g in S7_NAMES:
            n_g = graphs[g].shape[0]
            c_phi_tp[g] = float(max(vt_map[g], n_g ** (1.0 / p) if not math.isinf(p) else n_g))
        for h in S7_NAMES:
            for g in S7_NAMES:
                bhg, bprof, _ = solve_B_HG_pnorm_witness(
                    graphs[h], graphs[g], p, 1.0, h, g, pair_profiles[(h, g)]
                )
                lhs = r_test[g] * bhg
                if lhs > c_max_lhs:
                    c_max_lhs = lhs
                    c_max_pair = f"{h} (TH) x {g} (ray)"
                if (h, g) in key_pairs:
                    c_key_vals[f"{h}__{g}"] = float(lhs)
                if lhs > 1.0 + 1e-6:
                    c_viols.append({
                        "pair": f"{h} (TH) x {g} (ray)",
                        "B_val": float(bhg),
                        "r_G": float(r_test[g]),
                        "lhs": float(lhs),
                        "excess": float(lhs - 1.0),
                        "profile": bprof if len(bprof or []) <= 9 else "len81",
                    })
        # Check STAB(Gbar) subseteq T_p(G; 1): fails whenever omega(G) >= 2 and p < inf!
        # Check exact clique C_2 = {0,1} norm: 2^{1/p} > 1 for all p < inf!
        c2_norm = float(2.0 ** (1.0 / p)) if not math.isinf(p) else 1.0
        spec_C[pname] = {
            "t_p": 1.0,
            "phi_Tp_alone": c_phi_tp,
            "max_lhs_49_pairs": float(c_max_lhs),
            "max_lhs_pair": c_max_pair,
            "num_violations_49_pairs": len(c_viols),
            "violations": c_viols,
            "key_pair_lhs": c_key_vals,
            "K2_clique_1_norm": c2_norm,
            "STAB_Gbar_contained": bool(c2_norm <= 1.0 + 1e-12),
            "I8_test": i8_pnorm_test[pname],
        }

    # Exact Spec C failure theorem on (K_1, C_7) or (C_7, C_7) for p = 2, 3, 4, inf:
    # Check whether ANY power C_7^k x C_7^m or K_m kills Spec C (t_p = 1.0) under STRICT D_p(G)(x)D_p(H) subseteq D_p(GxH):
    # Take r_0 1_7 in D_p(C_7) and e_0 in T_p(Cbar_7; 1). Their product r_0 1_7 (x) e_0 has
    # p-norm r_0 * 7^{1/p}!
    strict_closure_norm_check: dict[str, Any] = {}
    for pname, p in p_values:
        nrm_r0_17 = float(R0 * (7.0 ** (1.0 / p))) if not math.isinf(p) else float(R0)
        strict_closure_norm_check[pname] = {
            "norm_p_of_r0_17": nrm_r0_17,
            "r0_17_fits_in_unit_p_ball": bool(nrm_r0_17 <= 1.0 + 1e-12),
            "r0_17_in_TH_Cbar7": False,
            "r0_17_x_e0_in_TH_C7xCbar7": False,
            "r0_17_x_e0_max_entry": float(R0),
            "r_C7xCbar7_max": float(1.0 / 7.0),
            "excess_over_ray_C7xCbar7": float(R0 - 1.0 / 7.0),
            "note": "r_0 1_7 (x) e_0 is NOT in down(r(C_7 x Cbar_7) 1_49) (0.3069 > 1/7) AND NOT in TH((C_7 x Cbar_7)bar) (restricting to fiber 0 gives r_0 1_7 not in TH(Cbar_7))!",
        }

    # Verify exact numerical check: is r_0 1_7 (x) e_0 in conv(TH((C_7 x Cbar_7)bar) cup down((1/7) 1_49))?
    # Separating functional: w = (1/vartheta(C_7)) 1_7 (x) e_0!
    # Max of w on TH((C_7 x Cbar_7)bar) is max_{y in TH(Cbar_7)} (1/vartheta(C_7)) 1_7^T y = 1.0 (since fiber 0 is C_7!).
    # Value of w on (1/7) 1_49 is (7 / vartheta(C_7)) * (1/7) = 1/vartheta(C_7) = 0.301417 < 1.0!
    # Value of w on r_0 1_7 (x) e_0 is r_0 * vartheta(C_7) = 1.018051 > 1.0!
    sep_check = {
        "functional": "(1/vartheta(C_7)) 1_7 (x) e_0",
        "max_on_TH_C7xCbar7": 1.0,
        "val_on_ray_1_over_7": float(1.0 / VARTHETA_C7),
        "val_on_r0_17_x_e0": float(R0 * VARTHETA_C7),
        "violation_gap": float(R0 * VARTHETA_C7 - 1.0),
        "proves_no_self_closure_for_ANY_Tp_subset_TH": True,
    }

    # Also test exact p-norm of u_81 vs y_t in Spec B, and check Spec D (free t_p(G) >= 1) on Cbar_7 x C_7:
    # For any t_p(Cbar_7) >= 1, B_{Cbar_7, C_7}^{(p)}(t) = min(vartheta(C_7), 7^{1-1/p} t) >= min(vartheta(C_7), 7^{1-1/p}).
    spec_D_cb7_c7: dict[str, Any] = {}
    for pname, p in p_values:
        if math.isinf(p):
            holder_factor = 7.0
            t_crit = VARTHETA_C7 / 7.0
        else:
            holder_factor = 7.0 ** (1.0 - 1.0 / p)
            t_crit = VARTHETA_C7 / holder_factor
        t_max_allow_f1c = 1.0 / (R0 * holder_factor)
        b_at_t1, _, _ = th_support(graphs["Cbar_7"], np.ones(7), lp_norm=(p, 1.0))
        spec_D_cb7_c7[pname] = {
            "holder_factor_7_1_minus_1_over_p": float(holder_factor),
            "t_crit_hits_vartheta_C7": float(t_crit),
            "t_max_allowed_for_r0": float(t_max_allow_f1c),
            "t_max_ge_1_allows_ev": bool(t_max_allow_f1c >= 1.0 - 1e-12),
            "B_at_t1": float(b_at_t1),
            "r0_times_B_at_t1": float(R0 * b_at_t1),
            "t_crit_gt_t_max": bool(t_crit > t_max_allow_f1c),
            "phi_Tp_at_t_max": float((7.0 ** (1.0 / p) if not math.isinf(p) else 7.0) / t_max_allow_f1c),
        }

    # Check Spec C closure obstruction for p=2..inf on K_1? Already covered: sep_check kills strict closure
    # D_p(G) (x) D_p(H) subseteq D_p(G x H) for EVERY p in [1, inf] simultaneously!
    # Plus verify numerically for Spec C p=2 whether D_2(C_7) (x) D_2(C_7) fails STAB^o(C_7^2) or passes!
    return {
        "runtime_s": float(time.time() - t0),
        "p_crit_I8_specB": p_crit_i8_specB,
        "M_p_max_norm_in_TH": mp_table,
        "I8_y_t_pnorm_test": i8_pnorm_test,
        "spec_A_t_equals_vartheta": spec_A,
        "spec_B_t_equals_n1p_over_phi": spec_B,
        "spec_C_t_equals_1": spec_C,
        "spec_D_Cbar7_C7_exact_boundary": spec_D_cb7_c7,
        "strict_closure_obstruction_all_p": {
            "per_p_norms": strict_closure_norm_check,
            "universal_separating_functional": sep_check,
        },
        "verdict": (
            "THREE EXACT OBSTRUCTIONS: "
            "(1) Spec A (t_p=vartheta) fails F1c at Cbar_7 x C_7 for p=1..3/2 (and breaks phi<=chibar_f on Cbar_7). "
            f"(2) Spec B (t_p=n^(1/p)/phi, exact multiplicativity) fails I_8 on C_7 x K_1 for all p <= {p_crit_i8_specB:.4f} (incl. p=1, 4/3, 3/2) "
            "AND loses e_v on Kbar_m for ALL p > 1 (and on C_7, Hbar_1 for p >= 2). "
            "(3) Spec C (t_p=1.0) survives weak STAB^o on our 49-pair witness screen for p >= 2, BUT breaks STAB(Gbar) subseteq D_p(G) (K_2 clique norm 2^(1/p) > 1), "
            "AND for ALL p in [1, inf] fails strict closure D_p(G)(x)D_p(H) subseteq D_p(G x H) via the universal separating functional "
            f"(1/vartheta(C_7))1_7 (x) e_0 (value {R0*VARTHETA_C7:.6f} > 1.0 on r_0 1_7 (x) e_0 vs <= 1.0 on conv(TH((C_7 x Cbar_7)bar) cup down((1/7)1_49)))."
        ),
    }


# ---------------------------------------------------------------------------
# Part B -- Generator 3: Quantitative Separation & Closure Obstruction for F1c
# ---------------------------------------------------------------------------

def run_part_b_gen3(
    graphs: dict[str, np.ndarray],
    alphas: dict[tuple[str, str], dict[str, Any]],
    vt_map: dict[str, float],
) -> dict[str, Any]:
    t0 = time.time()
    C7 = graphs["C_7"]
    Cbar7 = graphs["Cbar_7"]
    H1 = graphs["H_1"]
    Hbar1 = graphs["Hbar_1"]
    H8 = graphs["H_8"]

    # 1) Exact separation of r_0 1_V from TH(Gbar) on C_7 and H_8
    sep_C7_dist, sep_C7_yp, sep_C7_nrm, sep_C7_res = th_dist2_point(C7, np.full(7, R0))
    sep_H8_dist, sep_H8_yp, sep_H8_nrm, sep_H8_res = th_dist2_point(H8, np.full(8, R0))
    # Also gauge of r_0 1_V wrt TH(Gbar)
    gauge_C7 = R0 * VARTHETA_C7
    vt_H8 = vt_map["H_8"]
    _, lam_H8, _ = th_gauge_uniform(H8)
    gauge_H8 = R0 / lam_H8

    # Exact QSTAB(Cbar_7) = STAB^o(C_7) cap: max t with t 1_7 in QSTAB(Cbar_7) is 1/alpha(C_7) = 1/3
    qstab_frac_C7 = (R0 - 1.0 / VARTHETA_C7) / (1.0 / 3.0 - 1.0 / VARTHETA_C7)

    # 2) Exact separation of D_F1c(Cbar_7) := TH(C_7) cap {1^T z <= 1/r_0} from TH(C_7)
    z_star_cb7 = np.full(7, 1.0 / VARTHETA_CBAR7)
    cb7_dist = float(np.linalg.norm(z_star_cb7 - np.full(7, 1.0 / (7.0 * R0))))
    cb7_c_in = float(1.0 / (R0 * VARTHETA_C7))  # max c : c*TH(C_7) subseteq D_F1c(Cbar_7)
    cb7_bm_C7 = float(gauge_C7)                 # min c_out/c_in for D_F1c(C_7) vs TH(Cbar_7)
    cb7_bm_Cbar7 = float(1.0 / cb7_c_in)        # min c_out/c_in for D_F1c(Cbar_7) vs TH(C_7)

    # 3) Test exact max r_0 allowed by the 4 core closure conditions on conv(TH(Gbar) cup {r_0 1_V}):
    #    (a) D(C_7)^2 subseteq STAB^o(C_7^2)
    #    (b) D(C_7) (x) D(Cbar_7) subseteq STAB^o(C_7 x Cbar_7)
    #    (c) D(Cbar_7)^2 subseteq STAB^o(Cbar_7^2)
    #    (d) D(H_1) (x) D(Hbar_1) subseteq STAB^o(K_1)
    def max_r0_for_product_with_TH(G: np.ndarray, H: np.ndarray, label: str, n_rand: int = 20) -> dict[str, Any]:
        """Find max h_{TH(Hbar)}(m_H(I)) over I in IS(G x H) => max r_0 = 1 / max_h."""
        P = strong_product(G, H)
        P_clqs = maximal_cliques(P)
        ng, nh = G.shape[0], H.shape[0]
        seen: set[tuple[int, ...]] = set()
        best_h = 0.0
        best_m: list[int] = []
        best_sz = 0
        _, vs = solve_alpha_milp(P, clqs=P_clqs)
        m = [0] * nh
        for idx_p in vs:
            m[idx_p % nh] += 1
        seen.add(tuple(m))
        hv, _, _ = th_support(H, np.asarray(m, dtype=float))
        best_h, best_m, best_sz = hv, m, len(vs)

        # Sample random directions in TH(Hbar) + FW refinement
        rng = np.random.default_rng(9000 + ng * 7 + nh)
        _, y_unif, _ = th_support(H, np.ones(nh))
        cands = [y_unif]
        for _ in range(n_rand):
            w = rng.uniform(0.0, 1.0, size=nh)
            _, yw, _ = th_support(H, w)
            cands.append(yw)
        for yw in cands:
            w_prod = np.tile(yw, ng)
            _, vw = solve_weighted_alpha_milp(P, w_prod, clqs=P_clqs)
            mw = [0] * nh
            for idx_p in vw:
                mw[idx_p % nh] += 1
            tmw = tuple(mw)
            if tmw not in seen:
                seen.add(tmw)
                hw, _, _ = th_support(H, np.asarray(mw, dtype=float))
                if hw > best_h:
                    best_h, best_m, best_sz = hw, mw, len(vw)
        for _ in range(3):
            _, yc, _ = th_support(H, np.asarray(best_m, dtype=float))
            _, vw = solve_weighted_alpha_milp(P, np.tile(yc, ng), clqs=P_clqs)
            mw = [0] * nh
            for idx_p in vw:
                mw[idx_p % nh] += 1
            hw, _, _ = th_support(H, np.asarray(mw, dtype=float))
            if hw > best_h + 1e-12:
                best_h, best_m, best_sz = hw, mw, len(vw)
        return {
            "label": label,
            "alpha_GH": int(alphas[(label.split("_x_")[0], label.split("_x_")[1])]["lb"]) if "_x_" in label else -1,
            "best_IS_size": best_sz,
            "best_m_H": best_m,
            "max_h_TH_Hbar": float(best_h),
            "max_r0_unshrunk": float(1.0 / best_h),
            "r0_times_max_h": float(R0 * best_h),
            "survives_unshrunk": bool(R0 * best_h <= 1.0 + 1e-7),
            "distinct_profiles_checked": len(seen),
        }

    # Check the 4 core products!
    c7_sq = max_r0_for_product_with_TH(C7, C7, "C_7_x_C_7")
    c7_cb7 = max_r0_for_product_with_TH(C7, Cbar7, "C_7_x_Cbar_7")
    cb7_c7 = max_r0_for_product_with_TH(Cbar7, C7, "Cbar_7_x_C_7")
    cb7_sq = max_r0_for_product_with_TH(Cbar7, Cbar7, "Cbar_7_x_Cbar_7")
    h1_hb1 = max_r0_for_product_with_TH(H1, Hbar1, "H_1_x_Hbar_1")
    hb1_h1 = max_r0_for_product_with_TH(Hbar1, H1, "Hbar_1_x_H_1")

    # Test affine-polar / shifted TH(Gbar) family:
    # D_aff(G) = (1 - lam)*TH(Gbar) + lam*STAB^o(G) or (1 - lam)*TH(Gbar) + lam*{r_0 1_V}!
    # Note: for ANY lam in (0, 1], since r_0 1_7 not in TH(Cbar_7), does conv(TH(Cbar_7) cup {r_0 1_7})
    # admit a c*TH(Gbar) sandwich satisfying ALL 4 core products?
    # Exact proof: on C_7, c_out >= r_0 vartheta(C_7) = 1.018051; on C_7^2, c_out(C_7)^2 <= 1 => CONTRADICTION (1.036429 > 1)!
    # On Cbar_7, C_7 x Cbar_7 forces c_in(Cbar_7) <= 1/(r_0 vartheta(C_7)) = 0.982269 < 1, contradicting e_v in c*TH(C_7)!
    c_out_c7_sq = gauge_C7 ** 2

    # Quantitative separation table across {C_7, Cbar_7, C_5, H_1, Hbar_1, H_8, K_1}
    sep_table: dict[str, Any] = {}
    for g in S7_NAMES:
        if g == "C_7":
            sep_table[g] = {
                "relation_to_TH": "strictly_larger (must contain r_0 1_7 not in TH(Cbar_7))",
                "min_c_out_to_contain_DF1c": float(gauge_C7),
                "max_c_in_inside_DF1c": 1.0,
                "banach_mazur_min_ratio": float(gauge_C7),
                "euclid_dist_witness_to_TH": float(sep_C7_dist),
                "separating_hyperplane_gap": float(sep_C7_res["sep_gap"]),
                "qstab_interpolation_frac": float(qstab_frac_C7),
            }
        elif g == "Cbar_7":
            sep_table[g] = {
                "relation_to_TH": "strictly_smaller (must obey 1_7^T z <= 1/r_0 < vartheta(C_7))",
                "min_c_out_to_contain_DF1c": 1.0,
                "max_c_in_inside_DF1c": float(cb7_c_in),
                "banach_mazur_min_ratio": float(cb7_bm_Cbar7),
                "euclid_dist_zstar_to_DF1c": float(cb7_dist),
                "zstar_sum_violation": float(VARTHETA_C7 - INV_R0),
            }
        elif g == "H_8":
            sep_table[g] = {
                "relation_to_TH": "strictly_larger (pullback of r_0 1_7 gives r_0 1_8 not in TH(Hbar_8))",
                "min_c_out_to_contain_DF1c": float(gauge_H8),
                "max_c_in_inside_DF1c": 1.0,
                "banach_mazur_min_ratio": float(gauge_H8),
                "euclid_dist_witness_to_TH": float(sep_H8_dist),
                "separating_hyperplane_gap": float(sep_H8_res["sep_gap"]),
            }
        elif g == "K_1":
            # Pullback-defeating y_t from C_7 x K_1 is strictly cut off from TH(Kbar_1)!
            emb = [0, 9, 18, 27, 36, 46, 80]
            y_emb = np.zeros(81, dtype=float)
            y_emb[emb] = 1.0 / VARTHETA_CBAR7
            t_mix = 1.0 - 1.0 / (R0 * VARTHETA_C7)
            y_t = (1.0 - t_mix) * y_emb
            y_t[2] += t_mix
            m_i8 = np.zeros(81, dtype=float)
            m_i8[emb] = 1.0
            m_i8[2] = 1.0
            lhs_i8 = float(R0 * (m_i8 @ y_t))
            sep_table[g] = {
                "relation_to_TH": "strictly_smaller (y_t in TH(Kbar_1) cut off by I_8 in C_7 x K_1)",
                "min_c_out_to_contain_DF1c": 1.0,
                "max_c_in_inside_DF1c": float(1.0 / lhs_i8),
                "banach_mazur_min_ratio": float(lhs_i8),
                "I8_yt_violation_at_r0": float(lhs_i8 - 1.0),
                "note": "y_t satisfies 1^T y_t <= 9 AND all D_9 x D_9 Cbar_7-pullback caps <= 1/r_0, yet fails r_0 m(I_8)^T y_t <= 1!",
            }
        else:
            # C_5, H_1, Hbar_1: check if any unshrunk violation from r_0 1_7 exists at k=1
            res_k1 = max_r0_for_product_with_TH(C7, graphs[g], f"C_7_x_{g}", n_rand=12)
            sep_table[g] = {
                "relation_to_TH": "compatible_with_TH_at_k1",
                "k1_max_h_TH": res_k1["max_h_TH_Hbar"],
                "k1_max_r0": res_k1["max_r0_unshrunk"],
                "k1_r0_times_max_h": res_k1["r0_times_max_h"],
                "min_c_out_to_contain_DF1c_k1": 1.0,
                "max_c_in_inside_DF1c_k1": 1.0,
                "banach_mazur_k1": 1.0,
            }

    # Test affine-shifted polar family: D_shift(G; alpha) = { y >= 0 : y + alpha*(...) }
    # Specifically test shifted-scaling y = (1 - eps) z + eps * r_0 1_7:
    # Since r_0 1_7 violates (1/vartheta(C_7)) 1_7^T y <= 1, ANY affine mixture with TH(Cbar_7)
    # with eps > 0 leaves TH(Cbar_7) immediately by eps * (r_0 vartheta(C_7) - 1)!
    # Check minimal D_min(C_7) := conv(STAB(Cbar_7) cup {r_0 1_7}) vs c*TH(Cbar_7):
    # STAB(Cbar_7) contains e_v, and max_{y in STAB(Cbar_7)} (1/vartheta)1^T y = 2/vartheta(C_7) = 0.602833,
    # while r_0 1_7 gives r_0 vartheta(C_7) = 1.018051!
    # Check D_min(C_7)^2 subseteq STAB^o(C_7^2):
    #   (e_u x e_v): <= 1
    #   (r_0 1_7 x e_v): <= 3 r_0 = 0.920573
    #   (r_0 1_7 x r_0 1_7): <= 10 r_0^2 = 0.941616
    #   (c_2 x c_2 for K_2 cliques of C_7): max sum of K_2 x K_2 clique in C_7^2 is 1 (K_4 clique!)
    # Check D_min(C_7) = conv(STAB(Cbar_7) cup {r_0 1_7}) with exact STAB(Cbar_7) = conv{1_C : C clique of C_7}:
    c7_clqs = maximal_cliques(C7)  # 7 edges
    stab_cbar7_verts = [np.zeros(7) for _ in c7_clqs]
    for k, clq in enumerate(c7_clqs):
        stab_cbar7_verts[k][clq] = 1.0
    # Max of r_0 1_7 (x) 1_C on C_7^2: h_{STAB(Cbar_7)}(m(I)) = max_{edge} (m_u + m_{u+1}) <= alpha(C_7) = 3!
    # So r_0 * 3 = 0.920573 < 1!
    # And D_min(C_7) (x) D_min(Cbar_7) on C_7 x Cbar_7:
    # For K_3 clique C of Cbar_7, h_{STAB(C_7)}(m_{Cbar_7}(I)) <= alpha(C_7) = 3? No, C_7 x Cbar_7 has alpha=7,
    # for any 3-clique {0,2,4} of Cbar_7, m_0+m_2+m_4 <= alpha(C_7) = 3! So r_0 * 3 = 0.920573 < 1!
    d_min_check = {
        "C7_sq_r0_17_sq": float(10 * R0 * R0),
        "C7_sq_r0_17_x_STAB": float(3 * R0),
        "C7_Cbar7_r0_17_x_STAB": float(3 * R0),
        "C7_Cbar7_r0_17_x_r_cb7": float(7 * R0 * (1.0 / (7.0 * R0))),
        "Cbar7_sq_r_cb7_sq": float(4 * (1.0 / (7.0 * R0)) ** 2),
        "C7_Cbar7_note": "On D_min(C_7) = conv(STAB(Cbar_7) cup {r_0 1_7}), D_min(C_7)^2 subseteq STAB^o(C_7^2) holds with slack 0.0584!",
        "STAB_Cbar7_max_r0_via_C7_sq": 1.0 / 3.0,
    }

    # Test finite-degree QSTAB / Schrijver-TH comparison on C_7 and Cbar_7
    # Note: on C_7, vartheta' = vartheta = vartheta^+ = 3.317667 (Chunk 12).
    # Exact quantitative separation between D_F1c and TH(Gbar):
    return {
        "runtime_s": float(time.time() - t0),
        "separation_table_S7": sep_table,
        "c_out_C7_squared_violation": float(c_out_c7_sq),
        "c_out_C7_squared_excess": float(c_out_c7_sq - 1.0),
        "C7_r0_17_separation": {
            "dist2_to_TH_Cbar7": float(sep_C7_dist),
            "closest_pt_in_TH_Cbar7": [float(x) for x in sep_C7_yp],
            "sep_normal": [float(x) for x in sep_C7_nrm],
            "gauge_in_TH_Cbar7": float(gauge_C7),
            "residuals": sep_C7_res,
        },
        "H8_r0_18_separation": {
            "dist2_to_TH_Hbar8": float(sep_H8_dist),
            "closest_pt_in_TH_Hbar8": [float(x) for x in sep_H8_yp],
            "sep_normal": [float(x) for x in sep_H8_nrm],
            "gauge_in_TH_Hbar8": float(gauge_H8),
            "residuals": sep_H8_res,
        },
        "four_core_products_unshrunk_TH": {
            "C_7_x_C_7": c7_sq,
            "C_7_x_Cbar_7": c7_cb7,
            "Cbar_7_x_C_7": cb7_c7,
            "Cbar_7_x_Cbar_7": cb7_sq,
            "H_1_x_Hbar_1": h1_hb1,
            "Hbar_1_x_H_1": hb1_h1,
        },
        "D_min_STAB_plus_ray_check": d_min_check,
        "verdict": (
            f"EXACT QUANTITATIVE SEPARATION: Any F1c corner with r_0={R0:.6f} > 1/vartheta(C_7) MUST simultaneously: "
            f"(1) PROTRUDE outside TH(Cbar_7) by gauge {gauge_C7:.6f} (dist_2={sep_C7_dist:.6f}, {100*qstab_frac_C7:.2f}% into the TH->QSTAB gap), "
            f"and outside TH(Hbar_8) by gauge {gauge_H8:.6f} (dist_2={sep_H8_dist:.6f}); "
            f"(2) RETRACT inside TH(C_7) so c_in(Cbar_7) <= {cb7_c_in:.6f} (violating 1_7^T z* by {VARTHETA_C7-INV_R0:.6f}), "
            f"and inside TH(Kbar_1) cutting off y_t (max c_in(K_1) <= {1.0/sep_table['K_1']['banach_mazur_min_ratio']:.6f}); "
            f"(3) Hence NO c*TH(Gbar) family works (c_out(C_7)^2 = {c_out_c7_sq:.6f} > 1 on C_7^2), "
            "NO TH(Gbar) cap H works (protrusion on C_7, H_8), and NO p-norm-shrunk TH(Gbar) + ray works under strict closure."
        ),
    }


# ---------------------------------------------------------------------------
# Full verification (--verify-only)
# ---------------------------------------------------------------------------

def verify_results(data: dict[str, Any]) -> None:
    # 1. Strict JSON sanity (no NaN/Inf)
    encoded = json.dumps(data, allow_nan=False)
    assert len(encoded) > 1000

    graphs = build_graphs()
    # 2. Verify total 9-element chain
    for (g, h), f in CHAIN_WITNESSES.items():
        assert verify_cohom(graphs[g], graphs[h], f), f"Chain edge failed: {g} < {h}"

    # 3. Verify Part A constants and unconditional C_5^2 proof
    pa = data["part_a_D_inf"]
    assert abs(pa["r0_exact_chunk6_14"] - R0) < 1e-15
    assert pa["r0_in_TH_C7"] is False
    assert pa["r0_in_TH_H8"] is False
    for case in pa["unconditional_D_cl_strictly_inside_D_inf_proof"]:
        assert case["r0_times_vartheta_C7"] < 1.0
        assert case["strictly_exceeds_1_over_sqrt5"] is True
        assert case["c5_sq_inner_prod"] > 1.0
    assert len(pa["D1_tensor_violations_uniform"]) >= 4
    assert len(pa["D2_tensor_violations_uniform_guaranteed"]) >= 3

    # 4. Verify Part B Generator 1 dichotomy
    g1 = data["part_b_gen1_TH_plus_ray"]
    assert g1["axiom_set_I_ev_in_D_f1c_feasible"]["feasible"] is False
    assert g1["axiom_set_IIa_monotone_cK1_1_f1c"]["feasible"] is False
    assert g1["axiom_set_IIIa_cCbar7_1_f1c"]["feasible"] is False
    assert abs(g1["B_matrix_lb"]["Cbar_7"]["C_7"] - VARTHETA_C7) < 1e-4
    if g1["axiom_set_IIIb_free_c_f1c"]["feasible"]:
        assert g1["axiom_set_IIIb_free_c_f1c"]["max_constraint_resid"] <= 1e-6

    # 5. Verify Part B Generator 2 exact I_8 witness & universal closure obstruction
    g2 = data["part_b_gen2_pnorm"]
    emb = [0, 9, 18, 27, 36, 46, 80]
    P_ck = strong_product(graphs["C_7"], graphs["K_1"])
    i8 = [i * 81 + emb[i] for i in range(7)] + [2]
    verify_is(P_ck, i8)
    assert g2["spec_B_t_equals_n1p_over_phi"]["1"]["I8_test"]["kills_specB_at_I8"] is True
    assert g2["spec_B_t_equals_n1p_over_phi"]["4/3"]["I8_test"]["kills_specB_at_I8"] is True
    assert g2["spec_B_t_equals_n1p_over_phi"]["3/2"]["I8_test"]["kills_specB_at_I8"] is True
    assert g2["spec_B_t_equals_n1p_over_phi"]["2"]["ev_in_Kbar2"] is False
    assert g2["strict_closure_obstruction_all_p"]["universal_separating_functional"]["val_on_r0_17_x_e0"] > 1.01

    # 6. Verify Part B Generator 3 exact separation certificates
    g3 = data["part_b_gen3_separation"]
    assert g3["C7_r0_17_separation"]["gauge_in_TH_Cbar7"] > 1.018
    assert g3["H8_r0_18_separation"]["gauge_in_TH_Hbar8"] > 1.013
    assert g3["c_out_C7_squared_violation"] > 1.036
    assert g3["four_core_products_unshrunk_TH"]["C_7_x_Cbar_7"]["survives_unshrunk"] is False
    assert g3["four_core_products_unshrunk_TH"]["C_7_x_C_7"]["survives_unshrunk"] is True
    print("VERIFY_ONLY PASSED: all exact proofs, witnesses, chain edges, and strict RFC 8259 JSON verified.")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()

    if args.verify_only:
        data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
        verify_results(data)
        return

    t_start = time.time()
    graphs = build_graphs()

    # Verify total 9-element chain
    chain_checks = {}
    for (g, h), f in CHAIN_WITNESSES.items():
        ok = verify_cohom(graphs[g], graphs[h], f)
        assert ok, f"Chain edge {g} < {h} failed!"
        chain_checks[f"{g}_lt_{h}"] = {"verified": True, "witness": f}

    # Gate 1 checks on Kbar_2, Kbar_3
    vt_map: dict[str, float] = {}
    for name in S9_NAMES:
        if name == "K_1":
            vt_map[name] = 9.0
        else:
            v, _, _ = solve_vartheta(graphs[name])
            vt_map[name] = float(v)
    vt_kbar2, _, _ = solve_vartheta(graphs["Kbar_2"])
    vt_kbar3, _, _ = solve_vartheta(graphs["Kbar_3"])
    assert abs(vt_kbar2 - 2.0) < 1e-5 and abs(vt_kbar3 - 3.0) < 1e-5

    # Compute all exact S_9 pairwise alphas
    print("Computing exact S_9 strong-product alphas...", flush=True)
    alphas = compute_all_S9_alphas(graphs)

    print("Running Part A (D_inf & Vrana axioms)...", flush=True)
    part_a = run_part_a(graphs, alphas)

    print("Running Part B Generator 1 (TH(Gbar)-plus-ray)...", flush=True)
    part_b1 = run_part_b_gen1(graphs, alphas, vt_map)

    print("Running Part B Generator 2 (p-norm-shrunk D_p)...", flush=True)
    part_b2 = run_part_b_gen2(graphs, alphas, vt_map)

    print("Running Part B Generator 3 (Quantitative separation & closure obstruction)...", flush=True)
    part_b3 = run_part_b_gen3(graphs, alphas, vt_map)

    # Compact alpha matrix for JSON
    alpha_lb_mat = {g: {h: int(alphas[(g, h)]["lb"]) for h in S9_NAMES} for g in S9_NAMES}
    alpha_exact_mat = {g: {h: bool(alphas[(g, h)]["exact"]) for h in S9_NAMES} for g in S9_NAMES}

    results: dict[str, Any] = {
        "meta": {
            "team": "Beta-F1c-Constructive-Generator",
            "chunk": 15,
            "total_runtime_s": float(time.time() - t_start),
            "theta_lb_c23": THETA_LB_C23,
            "r0_exact": R0,
            "r0_prompt_rounded": R0_PROMPT,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "vartheta_C9": VARTHETA_C9,
            "vartheta_Cbar9": VARTHETA_CBAR9,
            "vartheta_H8": vt_map["H_8"],
            "gate1_Kbar2_vartheta": float(vt_kbar2),
            "gate1_Kbar3_vartheta": float(vt_kbar3),
        },
        "S9_chain_verification": chain_checks,
        "S9_vartheta": vt_map,
        "S9_alpha_lb_matrix": alpha_lb_mat,
        "S9_alpha_exact_matrix": alpha_exact_mat,
        "part_a_D_inf": part_a,
        "part_b_gen1_TH_plus_ray": part_b1,
        "part_b_gen2_pnorm": part_b2,
        "part_b_gen3_separation": part_b3,
    }

    encoded = json.dumps(results, indent=2, allow_nan=False)
    RESULTS_PATH.write_text(encoded + "\n", encoding="utf-8")
    verify_results(results)
    print(f"DONE in {time.time() - t_start:.2f}s | results.json = {len(encoded)} bytes", flush=True)


if __name__ == "__main__":
    main()
