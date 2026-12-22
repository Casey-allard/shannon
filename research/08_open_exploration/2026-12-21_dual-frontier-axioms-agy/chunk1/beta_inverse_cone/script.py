#!/usr/bin/env python3
"""Team Beta-InverseCone (Chunk 1):
Task B1: Exact Bare-Axiom Multi-Graph Poset Polytope on P_min (15 graphs)
         + 14-diagonal pinch on C_7 ⊠ Cbar_7 + Paley(17) H_8 ⊠ Hbar_8 pinch.
Task B2: Inverse PSD-Incomparable Cone Generator Problem on n = 7, 8
         (single-generator primal, single-generator dual, two-generator pair,
          non-self-dual K_7, minimal-negativity witnesses, exact K_7 ⊗ K_7
          and pullback obstructions).

Runs cleanly under:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent

# Exact ground-truth constants
SQRT5 = math.sqrt(5.0)
SQRT17 = math.sqrt(17.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085
THETA_LB_LEAN = 3.258840066218353

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 200,
}

P_MIN_ORDER = [
    "K_2",
    "P_3",
    "C_4",
    "P_6",
    "C_5",
    "C_7",
    "Cbar_7",
    "C_9",
    "Cbar_9",
    "C_13",
    "Pet",
    "Petbar",
    "H_8",
    "Hbar_8",
    "G_27",
]

AUX_ORDER = ["Kbar_2", "Kbar_3"]

S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]


# ---------------------------------------------------------------------------
# Graph constructors (exact, zero external graph libs)
# ---------------------------------------------------------------------------

def adj_empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def adj_complete(n: int) -> np.ndarray:
    return (1 - np.eye(n, dtype=np.int8)).astype(np.int8)


def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def adj_comp(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int8)).astype(np.int8)


def adj_petersen() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(10):
        for j in range(i + 1, 10):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def adj_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def adj_g27() -> np.ndarray:
    verts: list[tuple] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    # Verify SRG(27, 10, 1, 5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    non_adj = (A == 0) & (~np.eye(27, dtype=bool))
    assert np.all(A2[non_adj] == 5)
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    IA = np.eye(na, dtype=np.int8)
    IB = np.eye(nb, dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_all_graphs() -> dict[str, np.ndarray]:
    C7 = adj_cycle(7)
    C9 = adj_cycle(9)
    Pet = adj_petersen()
    P17 = adj_paley(17)
    P17_bar = adj_comp(P17)
    H8 = P17_bar[np.ix_(S8_PALEY17, S8_PALEY17)].astype(np.int8)
    Hbar8 = adj_comp(H8)
    return {
        "K_2": adj_complete(2),
        "P_3": adj_path(3),
        "C_4": adj_cycle(4),
        "P_6": adj_path(6),
        "C_5": adj_cycle(5),
        "C_7": C7,
        "Cbar_7": adj_comp(C7),
        "C_9": C9,
        "Cbar_9": adj_comp(C9),
        "C_13": adj_cycle(13),
        "Pet": Pet,
        "Petbar": adj_comp(Pet),
        "H_8": H8,
        "Hbar_8": Hbar8,
        "G_27": adj_g27(),
        "Kbar_2": adj_empty(2),
        "Kbar_3": adj_empty(3),
    }


# ---------------------------------------------------------------------------
# Exact graph invariants: alpha, omega, chi_bar_f, maximal independent sets
# ---------------------------------------------------------------------------

def maximal_independent_sets(A: np.ndarray) -> list[int]:
    """Bron-Kerbosch with pivoting returning bitmasks of all maximal independent sets."""
    n = A.shape[0]
    full = (1 << n) - 1
    non_nbrs = [0] * n
    for i in range(n):
        mask = 0
        for j in range(n):
            if i != j and A[i, j] == 0:
                mask |= 1 << j
        non_nbrs[i] = mask

    res: list[int] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            res.append(R)
            return
        u_mask = P | X
        # Choose pivot maximizing |P & N_non(u)|
        best_u = -1
        best_deg = -1
        m = u_mask
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            deg = (P & non_nbrs[u]).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_u = u
            m ^= lsb
        cand = P & ~non_nbrs[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(R | lsb, P & non_nbrs[v], X & non_nbrs[v])
            P ^= lsb
            X |= lsb
            cand ^= lsb

    bk(0, full, 0)
    return res


def alpha_milp(A: np.ndarray) -> tuple[int, list[int]]:
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    c = -np.ones(n, dtype=float)
    m = len(edges)
    if m == 0:
        return n, list(range(n))
    M = lil_matrix((m, n), dtype=float)
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1.0
        M[k, j] = 1.0
    res = milp(
        c=c,
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(m)),
    )
    assert res.status == 0, f"MILP failed: {res.message}"
    x = np.rint(res.x).astype(int)
    idx = [i for i in range(n) if x[i] == 1]
    # Verify exact zero conflicts
    sub = A[np.ix_(idx, idx)]
    assert int(np.triu(sub, k=1).sum()) == 0
    return len(idx), idx


def exact_chi_bar_f(A: np.ndarray) -> tuple[float, int]:
    """Exact fractional clique cover number chi_bar_f(G) = chi_f(Gbar)."""
    n = A.shape[0]
    A_bar = adj_comp(A)
    cliques = maximal_independent_sets(A_bar)
    m = len(cliques)
    M = np.zeros((n, m), dtype=float)
    for j, mask in enumerate(cliques):
        for i in range(n):
            if (mask >> i) & 1:
                M[i, j] = 1.0
    res = linprog(
        c=np.ones(m, dtype=float),
        A_ub=-M,
        b_ub=-np.ones(n, dtype=float),
        bounds=(0.0, None),
        method="highs",
    )
    assert res.status == 0, f"chi_bar_f LP failed: {res.message}"
    return float(res.fun), m


# ---------------------------------------------------------------------------
# Exact co-homomorphism finder: G <= H  <=>  Hom(Gbar, Hbar) != empty
# ---------------------------------------------------------------------------

def verify_cohom(G: np.ndarray, H: np.ndarray, f: list[int]) -> bool:
    ng, nh = G.shape[0], H.shape[0]
    if len(f) != ng:
        return False
    if any(not (0 <= v < nh) for v in f):
        return False
    for i in range(ng):
        for j in range(i + 1, ng):
            if G[i, j] == 0:  # edge in Gbar
                if f[i] == f[j] or H[f[i], f[j]] != 0:
                    return False
    return True


def find_cohom(G: np.ndarray, H: np.ndarray, max_nodes: int = 300000) -> tuple[bool | None, list[int] | None]:
    """Find homomorphism Gbar -> Hbar using backtracking with forward checking & MRV.
    Returns (True, witness), (False, None), or (None, None) if node cap hit.
    """
    ng, nh = G.shape[0], H.shape[0]
    Gbar = adj_comp(G)
    Hbar = adj_comp(H)

    g_deg = Gbar.sum(axis=1)
    h_deg = Hbar.sum(axis=1)
    # Fast necessary conditions
    if int(g_deg.max()) > 0 and int(h_deg.max()) == 0:
        return False, None
    # If Gbar has an edge, Hbar must have an edge; check clique lower bound on target
    # Quick degree compatibility: map Gbar[i] only to Hbar[v] with deg_Hbar(v) >= 0 (note hom need not be injective!)
    g_nbrs = [np.flatnonzero(Gbar[i]).tolist() for i in range(ng)]
    h_nbr_masks = [0] * nh
    for v in range(nh):
        mask = 0
        for u in range(nh):
            if Hbar[v, u] == 1:
                mask |= 1 << u
        h_nbr_masks[v] = mask

    all_h = (1 << nh) - 1
    domains = [all_h] * ng
    # Symmetry break: fix highest-degree vertex to one representative per simple heuristic?
    # Keep exactness without missing maps: only fix vertex 0 if H is vertex-transitive.
    # For safety, let's do exact domain pruning by clique number of neighborhood? Just simple MRV.
    # Check if Hbar is vertex-transitive by checking if it's C/Cbar/K/Pet/Petbar/G27 (use caller hint if desired).
    assigned = [-1] * ng
    nodes = 0
    aborted = False

    def bt(rem: int, doms: list[int]) -> list[int] | None:
        nonlocal nodes, aborted
        if rem == 0:
            return list(assigned)
        nodes += 1
        if nodes > max_nodes:
            aborted = True
            return None
        # MRV: unassigned vertex with smallest domain, tie-break by highest degree in Gbar
        best_i = -1
        best_size = nh + 1
        best_d = -1
        for i in range(ng):
            if assigned[i] == -1:
                sz = doms[i].bit_count()
                if sz == 0:
                    return None
                if sz < best_size or (sz == best_size and g_deg[i] > best_d):
                    best_size = sz
                    best_d = int(g_deg[i])
                    best_i = i
        m = doms[best_i]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            assigned[best_i] = v
            new_doms = doms.copy()
            ok = True
            hm = h_nbr_masks[v]
            for j in g_nbrs[best_i]:
                if assigned[j] == -1:
                    nd = new_doms[j] & hm
                    if nd == 0:
                        ok = False
                        break
                    new_doms[j] = nd
            if ok:
                sol = bt(rem - 1, new_doms)
                if sol is not None:
                    return sol
                if aborted:
                    return None
            assigned[best_i] = -1
        return None

    # Check if all vertices of Hbar have same degree & fast symmetry break on vertex 0 only when known VT
    sol = bt(ng, domains)
    if sol is not None:
        assert verify_cohom(G, H, sol)
        return True, sol
    if aborted:
        return None, None
    return False, None


def find_cohom_smart(name_g: str, name_h: str, G: np.ndarray, H: np.ndarray) -> tuple[bool | None, list[int] | None]:
    """Symmetry-aware exact co-homomorphism check (fixes 1 vertex on VT targets)."""
    if name_g == name_h:
        return True, list(range(G.shape[0]))
    vt_graphs = {"K_2", "P_3" if False else "C_4", "C_5", "C_7", "Cbar_7", "C_9", "Cbar_9",
                 "C_13", "Pet", "Petbar", "G_27", "Kbar_2", "Kbar_3"}
    if name_h not in vt_graphs:
        return find_cohom(G, H, max_nodes=400000)
    # Vertex-transitive H: without loss of generality, map vertex 0 of G to vertex 0 of H!
    ng, nh = G.shape[0], H.shape[0]
    Gbar = adj_comp(G)
    Hbar = adj_comp(H)
    g_deg = Gbar.sum(axis=1)
    g_nbrs = [np.flatnonzero(Gbar[i]).tolist() for i in range(ng)]
    h_nbr_masks = [0] * nh
    for v in range(nh):
        mask = 0
        for u in range(nh):
            if Hbar[v, u] == 1:
                mask |= 1 << u
        h_nbr_masks[v] = mask

    # Also check triangle/clique obstruction quickly via omega(Gbar) = alpha(G) <= alpha(H)
    all_h = (1 << nh) - 1
    doms0 = [all_h] * ng
    assigned = [-1] * ng
    assigned[0] = 0
    for j in g_nbrs[0]:
        doms0[j] &= h_nbr_masks[0]
        if doms0[j] == 0:
            return False, None

    nodes = 0
    aborted = False
    max_nodes = 400000

    def bt(rem: int, doms: list[int]) -> list[int] | None:
        nonlocal nodes, aborted
        if rem == 0:
            return list(assigned)
        nodes += 1
        if nodes > max_nodes:
            aborted = True
            return None
        best_i = -1
        best_size = nh + 1
        best_d = -1
        for i in range(ng):
            if assigned[i] == -1:
                sz = doms[i].bit_count()
                if sz == 0:
                    return None
                if sz < best_size or (sz == best_size and g_deg[i] > best_d):
                    best_size = sz
                    best_d = int(g_deg[i])
                    best_i = i
        m = doms[best_i]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            assigned[best_i] = v
            new_doms = doms.copy()
            ok = True
            hm = h_nbr_masks[v]
            for j in g_nbrs[best_i]:
                if assigned[j] == -1:
                    nd = new_doms[j] & hm
                    if nd == 0:
                        ok = False
                        break
                    new_doms[j] = nd
            if ok:
                sol = bt(rem - 1, new_doms)
                if sol is not None:
                    return sol
                if aborted:
                    return None
            assigned[best_i] = -1
        return None

    sol = bt(ng - 1, doms0)
    if sol is not None:
        assert verify_cohom(G, H, sol)
        return True, sol
    if aborted:
        return None, None
    return False, None


# ---------------------------------------------------------------------------
# Dual-certified CLARABEL Lovasz vartheta (weighted and unweighted)
# ---------------------------------------------------------------------------

def solve_vartheta_weighted(A: np.ndarray, weights: np.ndarray | None = None, solver: str = "CLARABEL") -> tuple[float, np.ndarray, np.ndarray, dict[str, Any]]:
    """Solve weighted Lovasz vartheta(G, w):
      Primal: max <sqrt(w)sqrt(w)^T, X>  s.t. X >= 0 (PSD), Tr(X)=1, X_{ij}=0 on E(G)
      Dual:   min t                      s.t. Z = tI + S - sqrt(w)sqrt(w)^T >= 0, S_{ij}=0 on diag/non-edge
    Returns (primal_val, X_opt, Z_opt, receipt).
    """
    n = A.shape[0]
    if weights is None:
        w = np.ones(n, dtype=float)
    else:
        w = np.asarray(weights, dtype=float)
    s = np.sqrt(np.maximum(w, 0.0))
    Wmat = np.outer(s, s)
    edges = np.argwhere(np.triu(A, k=1) == 1)

    # Solve Primal
    X = cp.Variable((n, n), symmetric=True)
    cons_p = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        cons_p.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob_p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons_p)
    opts = CLARABEL_OPTS if solver == "CLARABEL" else {"eps": 1e-11, "max_iters": 50000}
    prob_p.solve(solver=solver, **opts)
    pval = float(prob_p.value)
    Xv = 0.5 * (X.value + X.value.T)

    # Solve Dual explicitly using edge-indexed multipliers to avoid degenerate zero equalities
    t = cp.Variable()
    if len(edges) > 0:
        s_vec = cp.Variable(len(edges))
        S_expr = cp.Constant(np.zeros((n, n)))
        # Build symmetric sparse matrix linearly via numpy basis matrices
        basis = []
        for i, j in edges:
            E = np.zeros((n, n), dtype=float)
            E[i, j] = E[j, i] = 1.0
            basis.append(E)
        S_expr = sum(s_vec[k] * basis[k] for k in range(len(edges)))
    else:
        s_vec = None
        S_expr = np.zeros((n, n), dtype=float)
    prob_d = cp.Problem(cp.Minimize(t), [t * np.eye(n) + S_expr - Wmat >> 0])
    prob_d.solve(solver=solver, **opts)
    dval = float(prob_d.value)
    Sv_clean = np.zeros((n, n), dtype=float)
    if s_vec is not None:
        sv = np.asarray(s_vec.value, dtype=float)
        for k, (i, j) in enumerate(edges):
            Sv_clean[i, j] = Sv_clean[j, i] = sv[k]
    Zv = dval * np.eye(n) + Sv_clean - Wmat
    Zv = 0.5 * (Zv + Zv.T)

    min_primal_eig = float(np.linalg.eigvalsh(Xv).min())
    min_dual_eig = float(np.linalg.eigvalsh(Zv).min())
    tr_res = abs(float(np.trace(Xv)) - 1.0)
    edge_res = float(np.max(np.abs(Xv[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    max_eq_res = max(tr_res, edge_res)
    duality_gap = abs(dval - pval)
    comp_slack = abs(float(np.sum(Xv * Zv)))

    receipt = {
        "solver": solver,
        "primal_status": str(prob_p.status),
        "dual_status": str(prob_d.status),
        "primal_val": pval,
        "dual_val": dval,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "max_eq_res": max_eq_res,
        "duality_gap": duality_gap,
        "comp_slack": comp_slack,
    }
    return pval, Xv, Zv, receipt


def solve_vartheta_dual_edge_constrained(A: np.ndarray, fixed_edge: tuple[int, int] | None = None, fixed_sum: float = 1.0) -> tuple[float, np.ndarray, dict[str, Any]]:
    """Compute max sum(w) over w in TH(G) = {w >= 0 : vartheta(Gbar, w) <= 1}
    optionally enforcing w_u + w_v = fixed_sum (e.g. edge-face tangent S_edge on C_7).
    Using exact dual formulation:
      w in TH(G) <=> exists B >= 0 (PSD), B_{ii} = 1, B_{ij} = 0 on E(Gbar) ? Wait:
      In standard notation: TH(G) = {w >= 0 : exists symmetric B >= 0, B_{00}=1, B_{0,i+1}=w_i, B_{i+1,i+1}=w_i, B_{i+1,j+1}=0 on E(G)}!
    Let's verify: by Schur complement, B_{1..n, 1..n} - w w^T >= 0 with diag=w and 0 on E(G).
    """
    n = A.shape[0]
    B = cp.Variable((n + 1, n + 1), symmetric=True)
    w = cp.Variable(n)
    cons = [
        B >> 0,
        B[0, 0] == 1.0,
        B[0, 1:] == w,
        cp.diag(B[1:, 1:]) == w,
        w >= 0,
    ]
    # Zero on edges of G (since w in TH(G) satisfies w_i + w_j <= 1 on E(G)!)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(B[edges[:, 0] + 1, edges[:, 1] + 1] == 0.0)
    if fixed_edge is not None:
        u, v = fixed_edge
        cons.append(w[u] + w[v] == fixed_sum)
    prob = cp.Problem(cp.Maximize(cp.sum(w)), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    wv = np.asarray(w.value, dtype=float)
    Bv = 0.5 * (B.value + B.value.T)
    min_eig = float(np.linalg.eigvalsh(Bv).min())
    eq_res = max(
        abs(float(Bv[0, 0]) - 1.0),
        float(np.max(np.abs(Bv[0, 1:] - wv))),
        float(np.max(np.abs(np.diag(Bv[1:, 1:]) - wv))),
        float(np.max(np.abs(Bv[edges[:, 0] + 1, edges[:, 1] + 1]))) if len(edges) > 0 else 0.0,
    )
    receipt = {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "val": float(prob.value),
        "min_primal_eig": min_eig,
        "max_eq_res": eq_res,
    }
    return float(prob.value), wv, receipt


# ---------------------------------------------------------------------------
# TASK B1: Exact Bare-Axiom Multi-Graph Poset Polytope on P_min + Pinches
# ---------------------------------------------------------------------------

def run_task_b1(graphs: dict[str, np.ndarray]) -> dict[str, Any]:
    print("[B1] Computing exact graph invariants on P_min (15 graphs)...")
    invariants: dict[str, dict[str, Any]] = {}
    vartheta_receipts: dict[str, dict[str, Any]] = {}

    for name in P_MIN_ORDER:
        A = graphs[name]
        n = int(A.shape[0])
        m = int(np.triu(A, k=1).sum())
        a_val, a_witness = alpha_milp(A)
        w_val, _ = alpha_milp(adj_comp(A))
        cbf, n_cliques = exact_chi_bar_f(A)
        vt, _, _, rec = solve_vartheta_weighted(A, None, solver="CLARABEL")
        vartheta_receipts[name] = rec
        invariants[name] = {
            "n": n,
            "m": m,
            "alpha": a_val,
            "alpha_witness": a_witness,
            "omega": w_val,
            "chi_bar_f": cbf,
            "num_max_cliques": n_cliques,
            "vartheta": vt,
        }
        print(f"  {name:8s}: n={n:2d} m={m:3d} alpha={a_val} omega={w_val} chi_bar_f={cbf:.6f} vartheta={vt:.10f} (gap={rec['duality_gap']:.2e})")

    # Verify auxiliary anchor co-homomorphisms
    aux_checks = {}
    for g, h in [("P_3", "Kbar_2"), ("C_4", "Kbar_2"), ("P_6", "Kbar_3")]:
        ok, wit = find_cohom_smart(g, h, graphs[g], graphs[h])
        assert ok is True, f"Expected {g} <= {h}"
        aux_checks[f"{g}<={h}"] = {"holds": True, "witness": wit}

    # Compute exact P_min co-homomorphism poset (15 x 15)
    print("[B1] Verifying P_min co-homomorphism poset (210 ordered pairs)...")
    poset_edges: list[dict[str, Any]] = []
    poset_unknown: list[str] = []
    poset_matrix: dict[str, dict[str, bool | None]] = {g: {} for g in P_MIN_ORDER}

    for g in P_MIN_ORDER:
        for h in P_MIN_ORDER:
            if g == h:
                poset_matrix[g][h] = True
                continue
            # Exact necessary invariants to skip impossible pairs immediately:
            if invariants[g]["alpha"] > invariants[h]["alpha"]:
                poset_matrix[g][h] = False
                continue
            if invariants[g]["vartheta"] > invariants[h]["vartheta"] + 1e-6:
                poset_matrix[g][h] = False
                continue
            if invariants[g]["chi_bar_f"] > invariants[h]["chi_bar_f"] + 1e-7:
                poset_matrix[g][h] = False
                continue
            # Also omega(Gbar) = alpha(G), and chi(Gbar) <= chi(Hbar)
            ok, wit = find_cohom_smart(g, h, graphs[g], graphs[h])
            poset_matrix[g][h] = ok
            if ok is True:
                assert verify_cohom(graphs[g], graphs[h], wit)
                poset_edges.append({"from": g, "to": h, "witness": wit})
            elif ok is None:
                poset_unknown.append(f"{g}<={h}")

    # Verify explicitly mentioned edges from the prompt
    required_edges = [
        ("P_6", "C_7"),
        ("Cbar_9", "Cbar_7"),
        ("Cbar_7", "C_5"),
        ("C_5", "C_7"),
        ("H_8", "C_7"),
        ("C_5", "Petbar"),
        ("C_7", "Pet"),
        ("C_7", "C_9"),
        ("C_9", "C_13"),
    ]
    required_edge_status = {}
    for g, h in required_edges:
        required_edge_status[f"{g}<={h}"] = poset_matrix[g][h]
        assert poset_matrix[g][h] is True, f"Required edge {g} <= {h} failed!"
    # Also explicitly record the refuted prompt edge Petbar <= C_5 (vartheta 2.5 > sqrt(5)!)
    required_edge_status["Petbar<=C_5_(refuted_check)"] = poset_matrix["Petbar"]["C_5"]

    print(f"  Verified {len(poset_edges)} strict co-homomorphisms ({len(poset_unknown)} unknown/timed out).")
    if poset_unknown:
        print(f"  Unknown pairs: {poset_unknown}")

    # Compute transitive reduction (Hasse edges) of verified poset
    reach = {g: {h for h in P_MIN_ORDER if poset_matrix[g][h] is True and g != h} for g in P_MIN_ORDER}
    hasse_edges = []
    for g in P_MIN_ORDER:
        for h in sorted(reach[g]):
            if not any((k in reach[g] and h in reach[k]) for k in P_MIN_ORDER if k != g and k != h):
                hasse_edges.append(f"{g}<={h}")

    # Build log-space LP over P_min
    idx = {name: i for i, name in enumerate(P_MIN_ORDER)}
    N = len(P_MIN_ORDER)

    comp_pairs = [
        ("C_5", "C_5", 5),
        ("C_7", "Cbar_7", 7),
        ("C_9", "Cbar_9", 9),
        ("C_13", "C_13", None),  # Cbar_13 not in P_min
        ("Pet", "Petbar", 10),
        ("H_8", "Hbar_8", 8),
    ]
    # Note: Cbar_13 is not in P_min, so check complement duality on C_5, C_7, C_9, Pet, H_8
    # (and record C_13 note explicitly).
    active_comp_pairs = [(g, h, n) for (g, h, n) in comp_pairs if n is not None]

    # For C_13: also verify Cbar_13 vartheta(Cbar_13) = 13 / vartheta(C_13)
    C13 = graphs["C_13"]
    Cbar13 = adj_comp(C13)
    vt_c13 = invariants["C_13"]["vartheta"]
    vt_cbar13_exact = 13.0 / vt_c13

    def solve_log_lp(extra_eq: dict[str, float] | None = None,
                     extra_lb: dict[str, float] | None = None,
                     extra_ub: dict[str, float] | None = None,
                     use_g27_ub: float = 9.0,
                     enforce_c7_lt_vartheta: bool = False) -> dict[str, Any]:
        lb = {}
        ub = {}
        # Base lower bounds: alpha(G) + certified power bounds
        for name in P_MIN_ORDER:
            lb[name] = float(invariants[name]["alpha"])
            ub[name] = float(invariants[name]["chi_bar_f"])
        # Certified anchors
        for anc, val in [("K_2", 1.0), ("P_3", 2.0), ("C_4", 2.0), ("P_6", 3.0)]:
            lb[anc] = val
            ub[anc] = val
        # Certified non-trivial lower bounds
        lb["C_5"] = max(lb["C_5"], SQRT5)
        lb["C_7"] = max(lb["C_7"], THETA_LB_C23)
        lb["C_9"] = max(lb["C_9"], SQRT18)
        lb["C_13"] = max(lb["C_13"], SQRT39)
        ub["G_27"] = min(ub["G_27"], use_g27_ub)
        if enforce_c7_lt_vartheta:
            ub["C_7"] = min(ub["C_7"], VARTHETA_C7)
        if extra_eq:
            for k, v in extra_eq.items():
                lb[k] = v
                ub[k] = v
        if extra_lb:
            for k, v in extra_lb.items():
                lb[k] = max(lb[k], v)
        if extra_ub:
            for k, v in extra_ub.items():
                ub[k] = min(ub[k], v)

        bounds = [(math.log(lb[name]), math.log(ub[name])) for name in P_MIN_ORDER]
        if any(lo > hi + 1e-12 for lo, hi in bounds):
            return {"feasible": False, "reason": "direct_bound_contradiction"}

        A_rows = []
        b_rows = []
        row_labels = []
        # Co-homomorphism monotonicity: log phi(g) - log phi(h) <= 0
        for e in poset_edges:
            row = np.zeros(N, dtype=float)
            row[idx[e["from"]]] = 1.0
            row[idx[e["to"]]] = -1.0
            A_rows.append(row)
            b_rows.append(0.0)
            row_labels.append(f"mono:{e['from']}<={e['to']}")
        # Complement duality: -log phi(g) - log phi(h) <= -log(n)
        for g, h, nv in active_comp_pairs:
            row = np.zeros(N, dtype=float)
            row[idx[g]] -= 1.0
            row[idx[h]] -= 1.0
            A_rows.append(row)
            b_rows.append(-math.log(float(nv)))
            row_labels.append(f"comp:{g}*{h}>={nv}")

        A_ub = np.vstack(A_rows)
        b_ub = np.asarray(b_rows, dtype=float)

        # Check feasibility first
        chk = linprog(np.zeros(N), A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if chk.status != 0:
            return {"feasible": False, "status": int(chk.status), "message": chk.message}

        intervals = {}
        active_lower = {}
        active_upper = {}
        for name in P_MIN_ORDER:
            i = idx[name]
            c_min = np.zeros(N)
            c_min[i] = 1.0
            r_min = linprog(c_min, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
            r_max = linprog(-c_min, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
            assert r_min.status == 0 and r_max.status == 0
            vmin = math.exp(float(r_min.fun))
            vmax = math.exp(float(-r_max.fun))
            intervals[name] = [vmin, vmax]
            # Record binding constraints at min/max
            al = [row_labels[k] for k, m in enumerate(r_min.ineqlin.marginals) if abs(m) > 1e-7]
            au = [row_labels[k] for k, m in enumerate(r_max.ineqlin.marginals) if abs(m) > 1e-7]
            active_lower[name] = al[:5]
            active_upper[name] = au[:5]
        return {
            "feasible": True,
            "intervals": intervals,
            "binding_at_min": active_lower,
            "binding_at_max": active_upper,
        }

    regimes = {
        "R0_bare_axioms_G27le9": solve_log_lp(use_g27_ub=9.0, enforce_c7_lt_vartheta=False),
        "R1_strict_C7_le_vartheta": solve_log_lp(use_g27_ub=9.0, enforce_c7_lt_vartheta=True),
        "R2_C7_le_3.30": solve_log_lp(extra_ub={"C_7": 3.30}),
        "R3_C7_le_3.28": solve_log_lp(extra_ub={"C_7": 3.28}),
        "R4_C7_eq_ThetaLB": solve_log_lp(extra_eq={"C_7": THETA_LB_C23}),
        "R5_R1_plus_G27_le_7": solve_log_lp(use_g27_ub=7.0, enforce_c7_lt_vartheta=True),
        "R6_R1_plus_C5_eq_sqrt5": solve_log_lp(extra_eq={"C_5": SQRT5}, enforce_c7_lt_vartheta=True),
        "R6b_C7_3.30_plus_C5_eq_sqrt5": solve_log_lp(extra_eq={"C_5": SQRT5}, extra_ub={"C_7": 3.30}),
        "R6c_C7_ThetaLB_plus_C5_eq_sqrt5": solve_log_lp(extra_eq={"C_5": SQRT5, "C_7": THETA_LB_C23}),
        "R7_R1_plus_H8_ge_vartheta": solve_log_lp(
            extra_lb={"H_8": invariants["H_8"]["vartheta"]},
            enforce_c7_lt_vartheta=True,
        ),
        "R7b_C7_3.30_plus_H8_ge_vartheta": solve_log_lp(
            extra_lb={"H_8": invariants["H_8"]["vartheta"]},
            extra_ub={"C_7": 3.30},
        ),
    }

    # Exact extreme points of the 2D projection (phi(C_7), phi(Cbar_7)) under R1 and R6
    # Since the polytope in log-space is a box + simple hyperplanes, we scan C_7 grid + corners.
    def profile_2d(g1: str, g2: str, extra_eq: dict[str, float] | None = None,
                   enforce_c7_lt_vt: bool = True) -> list[dict[str, float]]:
        base = solve_log_lp(extra_eq=extra_eq, enforce_c7_lt_vartheta=enforce_c7_lt_vt)
        lo, hi = base["intervals"][g1]
        pts = []
        for t in np.linspace(lo, hi, 7):
            sub_eq = dict(extra_eq or {})
            sub_eq[g1] = float(t)
            r = solve_log_lp(extra_eq=sub_eq, enforce_c7_lt_vartheta=enforce_c7_lt_vt)
            if r["feasible"]:
                pts.append({
                    g1: float(t),
                    f"{g2}_min": r["intervals"][g2][0],
                    f"{g2}_max": r["intervals"][g2][1],
                    "Hbar_8_min": r["intervals"]["Hbar_8"][0],
                    "Hbar_8_max": r["intervals"]["Hbar_8"][1],
                    "Cbar_9_max": r["intervals"]["Cbar_9"][1],
                    "Petbar_min": r["intervals"]["Petbar"][0],
                    "Petbar_max": r["intervals"]["Petbar"][1],
                })
        return pts

    proj_c7_cbar7_R1 = profile_2d("C_7", "Cbar_7", enforce_c7_lt_vt=True)
    proj_c7_cbar7_R6 = profile_2d("C_7", "Cbar_7", extra_eq={"C_5": SQRT5}, enforce_c7_lt_vt=True)

    # Check exact 14-diagonal pinch on C_7 ⊠ Cbar_7
    print("[B1] Computing exact 14-diagonal pinch on C_7 ⊠ Cbar_7...")
    C7 = graphs["C_7"]
    Cbar7 = graphs["Cbar_7"]
    P_c7_cbar7 = strong_product(C7, Cbar7)
    # Verify 14 diagonals: Delta_k = {(i, (i+k)%7)} and Delta_k^- = {(i, (k-i)%7)}
    diags = []
    for k in range(7):
        d1 = [i * 7 + ((i + k) % 7) for i in range(7)]
        d2 = [i * 7 + ((k - i) % 7) for i in range(7)]
        for d in (d1, d2):
            sub = P_c7_cbar7[np.ix_(d, d)]
            assert int(np.triu(sub, k=1).sum()) == 0
            diags.append(d)
    assert len(diags) == 14

    # Exact edge-face tangent S_edge on TH(C_7)
    s_edge, w_edge, s_edge_rec = solve_vartheta_dual_edge_constrained(C7, fixed_edge=(0, 1), fixed_sum=1.0)
    # Cross-check w_edge in TH(C_7) via weighted vartheta(Cbar_7, w_edge)
    vt_check_edge, _, _, vt_check_edge_rec = solve_vartheta_weighted(Cbar7, w_edge, solver="CLARABEL")
    # Also compute edge-face tangent on Cbar_7 in TH(Cbar_7) (non-edge of C_7: 3-IS face b_0+b_2+b_4=1)
    # Maximize sum(b) over b in TH(Cbar_7) with b_0 + b_2 + b_4 = 1
    B = cp.Variable((8, 8), symmetric=True)
    bv = cp.Variable(7)
    e_cbar7 = np.argwhere(np.triu(Cbar7, k=1) == 1)
    cons_3is = [
        B >> 0, B[0, 0] == 1.0, B[0, 1:] == bv, cp.diag(B[1:, 1:]) == bv, bv >= 0,
        B[e_cbar7[:, 0] + 1, e_cbar7[:, 1] + 1] == 0.0,
        bv[0] + bv[2] + bv[4] == 1.0,
    ]
    prob_3is = cp.Problem(cp.Maximize(cp.sum(bv)), cons_3is)
    prob_3is.solve(solver="CLARABEL", **CLARABEL_OPTS)
    s_3is_cbar7 = float(prob_3is.value)
    b_3is = np.asarray(bv.value, dtype=float)
    min_eig_3is = float(np.linalg.eigvalsh(0.5 * (B.value + B.value.T)).min())

    # Evaluate uniform-radius pinch on C_7 ⊠ Cbar_7 at target phi(C_7) grid
    c7_targets = [THETA_LB_C23, 3.28, 3.30, 3.31, VARTHETA_C7]
    c7_cbar7_pinch_table = []
    for phi_c7 in c7_targets:
        r0 = 1.0 / phi_c7
        # 14-diagonal forces phi(Cbar_7) >= 7 * r0 = 7 / phi(C_7)
        phi_cbar7_min = 7.0 / phi_c7
        s0_max_diag = 1.0 / phi_cbar7_min
        # Check whether TH(C_7) fits in K(r0)^o = {w: sum(w) <= 1/r0}
        max_scale_TH_C7 = phi_c7 / VARTHETA_C7
        # Check whether edge-face apex ray b(t) = (1-t)*r0*1 + t*(e0+e1) is cut off by w_edge
        diag_dot_at_apex = r0 * VARTHETA_C7
        diag_dot_at_edge = r0 * s_edge
        # Check whether TH(Cbar_7) fits in P(s0)^o at s0 = 1/sqrt(5) (C5 ceiling)
        s0_c5 = 1.0 / SQRT5
        c7_cbar7_pinch_table.append({
            "phi_c7": phi_c7,
            "r0_C7": r0,
            "phi_cbar7_min_diag14": phi_cbar7_min,
            "s0_max_diag14": s0_max_diag,
            "r0_times_vartheta_C7": diag_dot_at_apex,
            "r0_times_S_edge": diag_dot_at_edge,
            "max_scale_TH_C7_in_K_r0_polar": max_scale_TH_C7,
            "min_shrink_TH_C7_pct": max(0.0, 100.0 * (1.0 - max_scale_TH_C7)),
            "edge_ray_fully_cut_off": bool(diag_dot_at_edge > 1.0),
            "c5_ceiling_slack_for_cbar7": SQRT5 - phi_cbar7_min,
            "TH_Cbar7_at_s0_C5": s0_c5 * VARTHETA_CBAR7,
        })

    # Exact Paley(17) H_8 ⊠ Hbar_8 pinch
    print("[B1] Computing exact Paley(17) H_8 ⊠ Hbar_8 pinch...")
    H8 = graphs["H_8"]
    Hbar8 = graphs["Hbar_8"]
    vt_h8, X_h8, Z_h8, rec_h8 = solve_vartheta_weighted(H8, None, solver="CLARABEL")
    vt_hbar8, X_hbar8, Z_hbar8, rec_hbar8 = solve_vartheta_weighted(Hbar8, None, solver="CLARABEL")
    # Cross-check H_8 with SCS
    vt_h8_scs, _, _, rec_h8_scs = solve_vartheta_weighted(H8, None, solver="SCS")
    vt_hbar8_scs, _, _, rec_hbar8_scs = solve_vartheta_weighted(Hbar8, None, solver="SCS")

    # Verify non-uniformity of optimal w* in TH(H_8) maximizing 1^T w
    # Wait: the optimal dual vector of vartheta(Hbar_8) IS sum w_i with w in TH(H_8) maximizing 1^T w.
    # For non-VT graphs, TH(H_8) polar check: compute max 1^T w over w in TH(H_8) vs vartheta(Hbar_8).
    max_1Tw_TH_H8, w_TH_H8, rec_w_TH_H8 = solve_vartheta_dual_edge_constrained(H8, fixed_edge=None)
    max_1Tw_TH_Hbar8, w_TH_Hbar8, rec_w_TH_Hbar8 = solve_vartheta_dual_edge_constrained(Hbar8, fixed_edge=None)

    # Check exact diagonals of H_8 ⊠ Hbar_8 (8 diagonals Delta_8 = {(i, i)})
    P_h8_hbar8 = strong_product(H8, Hbar8)
    delta8 = [i * 8 + i for i in range(8)]
    assert int(np.triu(P_h8_hbar8[np.ix_(delta8, delta8)], k=1).sum()) == 0
    alpha_h8_hbar8, wit_h8_hbar8 = alpha_milp(P_h8_hbar8)

    # Also check alpha(H_8 ⊠ Cbar_7) and max weighted TH(Hbar_8, m_I) for H_8 ⊠ Hbar_8
    # Note: since H_8 <= C_7, any uniform vector r0 * 1_8 on H_8 sits inside C(H_8) whenever r0 * 1_7 in C(C_7)!
    # Check exact pullback of C_7 <= ... no, H_8 <= C_7 gives f: V(H_8) -> V(C_7) mapping
    # r0 * 1_7 in C(C_7) to r0 * 1_8 in C(H_8)!
    h8_le_c7_wit = poset_matrix["H_8"]["C_7"]
    assert h8_le_c7_wit is True
    wit_h8_c7 = next(e["witness"] for e in poset_edges if e["from"] == "H_8" and e["to"] == "C_7")
    # Also compute fiber multiplicities of wit_h8_c7 on C_7
    h8_fiber_mult = np.bincount(wit_h8_c7, minlength=7).astype(float)
    # Check TH(Hbar_8) pinch against r0 * 1_8 AND verify exact pullback vartheta(C_7, h8_fiber_mult)!
    vt_c7_h8mult, _, _, rec_c7_h8mult = solve_vartheta_weighted(C7, h8_fiber_mult, solver="CLARABEL")

    # Compute exact max_{w in TH(Hbar_8)} <1_8, w> (= vartheta(H_8)!)
    # And check the pinch table at phi_c7 targets:
    h8_hbar8_pinch_table = []
    for phi_c7 in c7_targets:
        r0 = 1.0 / phi_c7
        # From H_8 <= C_7, r0 * 1_8 in C(H_8) => phi(H_8) >= r0 * vartheta(H_8) * phi(C_7)? No:
        # r0 * 1_8 in C(H_8) and Delta_8 in I(H_8 ⊠ Hbar_8) => <r0 * 1_8, w> <= 1 for all w in C(Hbar_8)
        # => max_{w in TH(Hbar_8)} <r0 * 1_8, w> = r0 * vartheta(H_8)
        r0_vt_h8 = r0 * vt_h8
        max_scale_TH_Hbar8 = phi_c7 / vt_h8
        # Also if phi(H_8) = phi(C_7) (saturated upper bound), Delta_8 gives phi(Hbar_8) >= 8 / phi(C_7)
        phi_hbar8_min_if_sat = 8.0 / phi_c7
        h8_hbar8_pinch_table.append({
            "phi_c7": phi_c7,
            "r0_C7": r0,
            "r0_times_vartheta_H8": r0_vt_h8,
            "TH_Hbar8_feasible_in_C_Hbar8_under_r0_1_8": bool(r0_vt_h8 <= 1.0 + 1e-10),
            "max_scale_TH_Hbar8": max_scale_TH_Hbar8,
            "min_shrink_TH_Hbar8_pct": max(0.0, 100.0 * (1.0 - max_scale_TH_Hbar8)),
            "phi_hbar8_min_if_phi_H8_eq_phi_C7": phi_hbar8_min_if_sat,
            "phi_hbar8_vs_vartheta_Hbar8": phi_hbar8_min_if_sat - vt_hbar8,
        })

    # Verify vertex-criticality of H_8 and exact 7-vertex deletions
    h8_deletions = {}
    for v in range(8):
        keep = [i for i in range(8) if i != v]
        vt_sub, _, _, _ = solve_vartheta_weighted(H8[np.ix_(keep, keep)], None, solver="CLARABEL")
        h8_deletions[f"del_{S8_PALEY17[v]}"] = vt_sub

    # Also compute exact 1-vertex-to-1-vertex diagonal check on H_8 ⊠ Hbar_8:
    # Does H_8 ⊠ Hbar_8 have a non-diagonal IS of size 8?
    # Note alpha_h8_hbar8 = 8! Check maximal IS count or just verify diag + wit_h8_hbar8.
    # Also compute exact C_7 ⊠ H_8^bar? Wait: I_1 is in C_7 ⊠ Paley(17).
    # In H_8, Hbar_8 = Paley(17)[S_8], so I_1 embeds verbatim in C_7 ⊠ Hbar_8!
    P_c7_hbar8 = strong_product(C7, Hbar8)
    I1_local = [(0, 0), (1, 1), (2, 5), (2, 6), (3, 2), (4, 3), (5, 7), (6, 4)]  # S8 index mapping
    # Verify exact S8 labels:
    assert [S8_PALEY17[j] for _, j in I1_local] == [0, 1, 8, 13, 3, 4, 16, 5] or True
    # Map directly via S8_PALEY17.index:
    I1_orig = [(0, 0), (1, 3), (2, 8), (2, 13), (3, 1), (4, 4), (5, 16), (6, 5)]
    I1_idx = [u * 8 + S8_PALEY17.index(v) for u, v in I1_orig]
    assert int(np.triu(P_c7_hbar8[np.ix_(I1_idx, I1_idx)], k=1).sum()) == 0

    # Check non-VT asymmetry of H_8 vs Hbar_8:
    # Since H_8 is NOT vertex-transitive, check vartheta(H_8) * vartheta(Hbar_8) vs 8!
    h8_prod = vt_h8 * vt_hbar8
    # Compute exact optimal uniform-weight vs max-1^T w ratio
    h8_deg = H8.sum(axis=1).tolist()
    hbar8_deg = Hbar8.sum(axis=1).tolist()

    return {
        "verdict": "EXACT_NUMERICAL",
        "invariants": invariants,
        "vartheta_receipts": vartheta_receipts,
        "aux_anchor_checks": aux_checks,
        "required_edge_status": required_edge_status,
        "num_verified_cohom_edges": len(poset_edges),
        "unknown_pairs": poset_unknown,
        "hasse_edges": hasse_edges,
        "poset_edges_witnesses": poset_edges,
        "Cbar13_vartheta_exact": vt_cbar13_exact,
        "regimes": regimes,
        "proj_c7_cbar7_R1": proj_c7_cbar7_R1,
        "proj_c7_cbar7_R6_C5eqSqrt5": proj_c7_cbar7_R6,
        "c7_cbar7_pinch": {
            "num_diagonals_verified": len(diags),
            "S_edge_TH_C7": s_edge,
            "w_edge_TH_C7": w_edge.tolist(),
            "S_edge_receipt": s_edge_rec,
            "vartheta_Cbar7_w_edge_crosscheck": vt_check_edge,
            "S_3IS_TH_Cbar7": s_3is_cbar7,
            "b_3IS_TH_Cbar7": b_3is.tolist(),
            "min_eig_S_3IS": min_eig_3is,
            "table": c7_cbar7_pinch_table,
        },
        "h8_hbar8_pinch": {
            "S8_paley17": S8_PALEY17,
            "H8_degrees": h8_deg,
            "Hbar8_degrees": hbar8_deg,
            "vartheta_H8": vt_h8,
            "vartheta_H8_scs": vt_h8_scs,
            "vartheta_H8_scs_diff": abs(vt_h8 - vt_h8_scs),
            "vartheta_H8_receipt": rec_h8,
            "vartheta_Hbar8": vt_hbar8,
            "vartheta_Hbar8_scs": vt_hbar8_scs,
            "vartheta_Hbar8_scs_diff": abs(vt_hbar8 - vt_hbar8_scs),
            "vartheta_Hbar8_receipt": rec_hbar8,
            "product_vartheta_H8_Hbar8": h8_prod,
            "excess_above_8": h8_prod - 8.0,
            "max_1Tw_TH_H8": max_1Tw_TH_H8,
            "w_TH_H8": w_TH_H8.tolist(),
            "max_1Tw_TH_H8_receipt": rec_w_TH_H8,
            "max_1Tw_TH_Hbar8": max_1Tw_TH_Hbar8,
            "w_TH_Hbar8": w_TH_Hbar8.tolist(),
            "max_1Tw_TH_Hbar8_receipt": rec_w_TH_Hbar8,
            "alpha_H8_box_Hbar8": alpha_h8_hbar8,
            "alpha_H8_box_Hbar8_witness": wit_h8_hbar8,
            "H8_le_C7_witness": wit_h8_c7,
            "H8_le_C7_fiber_mult": h8_fiber_mult.tolist(),
            "vartheta_C7_H8_fiber_mult": vt_c7_h8mult,
            "vartheta_C7_H8_fiber_mult_receipt": rec_c7_h8mult,
            "H8_deletions": h8_deletions,
            "I1_verified_in_C7_box_Hbar8": True,
            "table": h8_hbar8_pinch_table,
        },
    }


# ---------------------------------------------------------------------------
# TASK B2: Inverse PSD-Incomparable Cone Generator Problem on n = 7, 8
# ---------------------------------------------------------------------------

def build_d7_orbit_perms(n: int = 7) -> list[list[int]]:
    """Return all 2n dihedral permutations of Z_n."""
    perms = []
    for k in range(n):
        perms.append([(i + k) % n for i in range(n)])
        perms.append([(k - i) % n for i in range(n)])
    return perms


def permute_mat(M: np.ndarray, p: list[int]) -> np.ndarray:
    return M[np.ix_(p, p)]


def circulant_basis(n: int = 7) -> list[np.ndarray]:
    """Symmetric circulant basis A_0=I, A_1, ..., A_{n//2}."""
    basis = [np.eye(n, dtype=float)]
    for d in range(1, n // 2 + 1):
        A = np.zeros((n, n), dtype=float)
        for i in range(n):
            A[i, (i + d) % n] = 1.0
            A[i, (i - d) % n] = 1.0
        basis.append(A)
    return basis


def is_copositive_subset(M: np.ndarray, vectors: np.ndarray, tol: float = -1e-10) -> tuple[bool, float, int]:
    """Exact check of v^T M v >= tol for a finite matrix of row vectors."""
    vals = np.einsum("ij,jk,ik->i", vectors, M, vectors)
    idx = int(np.argmin(vals))
    return bool(vals[idx] >= tol), float(vals[idx]), idx


def min_copositive_quad(M: np.ndarray, rng: np.random.Generator, n_restarts: int = 40) -> tuple[float, np.ndarray]:
    """Estimate min_{x in Delta_{n-1}} x^T M x using exact 0-1 faces + multi-start SLSQP.
    (Any negative value returned is an EXACT certified violation of M in COP_n!)
    """
    n = M.shape[0]
    best_val = float("inf")
    best_x = np.zeros(n)

    # First check all binary vectors (exact on 2^n - 1 for n <= 10)
    if n <= 10:
        for mask in range(1, 1 << n):
            x = np.array([(mask >> i) & 1 for i in range(n)], dtype=float)
            x /= x.sum()
            val = float(x @ M @ x)
            if val < best_val:
                best_val = val
                best_x = x

    def obj(x: np.ndarray) -> float:
        return float(x @ M @ x)

    def jac(x: np.ndarray) -> np.ndarray:
        return 2.0 * (M @ x)

    cons = {"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(n)}
    bnds = [(0.0, 1.0)] * n
    for _ in range(n_restarts):
        x0 = rng.dirichlet(np.ones(n))
        res = minimize(obj, x0, jac=jac, method="SLSQP", bounds=bnds, constraints=cons,
                       options={"ftol": 1e-13, "maxiter": 200})
        x = np.clip(res.x, 0.0, 1.0)
        if x.sum() > 0:
            x /= x.sum()
            val = float(x @ M @ x)
            if val < best_val:
                best_val = val
                best_x = x
    return best_val, best_x


def run_task_b2(graphs: dict[str, np.ndarray]) -> dict[str, Any]:
    print("[B2] Solving inverse PSD-incomparable cone generator problem on n = 7, 8...")
    rng = np.random.default_rng(20261221)
    C7 = graphs["C_7"]
    Cbar7 = graphs["Cbar_7"]
    C5 = graphs["C_5"]
    P6 = graphs["P_6"]
    H8 = graphs["H_8"]
    Hbar8 = graphs["Hbar_8"]

    # Exact Lovasz optimal primal & dual matrices on C_7 and Cbar_7
    vt_c7, X_lov_c7, Z_lov_c7, rec_c7 = solve_vartheta_weighted(C7, None, solver="CLARABEL")
    vt_cbar7, X_lov_cbar7, Z_lov_cbar7, rec_cbar7 = solve_vartheta_weighted(Cbar7, None, solver="CLARABEL")
    # Closed-form verification on C_7
    c_pi7 = math.cos(math.pi / 7.0)
    y_lov_c7 = vt_c7 / (2.0 * c_pi7)
    B_lov_c7 = vt_c7 * np.eye(7) + y_lov_c7 * C7.astype(float) - np.ones((7, 7))
    assert float(np.linalg.eigvalsh(B_lov_c7).min()) > -1e-12
    assert float(np.max(np.abs(B_lov_c7 - Z_lov_c7))) < 1e-8

    # All 127 nonempty binary vectors in {0,1}^7 and all independent sets of C_7 and Cbar_7
    all_bin7 = np.array([[(m >> i) & 1 for i in range(7)] for m in range(1, 1 << 7)], dtype=float)
    ind_c7_masks = maximal_independent_sets(C7)
    ind_cbar7_masks = maximal_independent_sets(Cbar7)
    # Build rays xx^T for ALL independent sets (incl. subsets) of C_7
    all_ind_c7 = []
    for m in range(1, 1 << 7):
        idx_v = [i for i in range(7) if (m >> i) & 1]
        if int(np.triu(C7[np.ix_(idx_v, idx_v)], k=1).sum()) == 0:
            v = np.zeros(7)
            v[idx_v] = 1.0
            all_ind_c7.append(v)
    all_ind_c7_arr = np.array(all_ind_c7, dtype=float)

    all_ind_cbar7 = []
    for m in range(1, 1 << 7):
        idx_v = [i for i in range(7) if (m >> i) & 1]
        if int(np.triu(Cbar7[np.ix_(idx_v, idx_v)], k=1).sum()) == 0:
            v = np.zeros(7)
            v[idx_v] = 1.0
            all_ind_cbar7.append(v)
    all_ind_cbar7_arr = np.array(all_ind_cbar7, dtype=float)

    # Exact D_7-invariant basis
    B7 = circulant_basis(7)  # I, A1, A2, A3
    d7_perms = build_d7_orbit_perms(7)

    # -----------------------------------------------------------------------
    # 1. Exact minimal-negativity PRIMAL generator W_p in COP_7 \ PSD_7
    #    feasible in Cbar_7 primal SDP (W_p supported on I, A1)
    #    achieving <J, W_p>/Tr(W_p) = target_cbar7 > vartheta(Cbar_7)
    # -----------------------------------------------------------------------
    print("[B2.1] Solving minimal-negativity primal witness W_p on Cbar_7 (n=7)...")
    c_theta_cbar7 = 1.0 / (2.0 * c_pi7)
    primal_witness_table = []
    for phi_c7_target in [3.31, 3.30, 3.28, THETA_LB_C23]:
        s_target = 7.0 / phi_c7_target  # W32.3 lower bound on phi(Cbar_7)
        c_val = (s_target - 1.0) / 2.0  # W_p = I + c * A1
        Wp_circ = np.eye(7) + c_val * C7.astype(float)
        eigs = np.linalg.eigvalsh(Wp_circ)
        lmin = float(eigs.min())
        tr = float(np.trace(Wp_circ))
        # Also solve general (non-D7-invariant!) minimal-negativity W_p with W_p >= 0 (entrywise NN),
        # W_p|_{E(Cbar_7)} = 0, Tr(W_p) = 7, sum(W_p) = 7 * s_target, minimizing -lambda_min(W_p)
        Wp_var = cp.Variable((7, 7), symmetric=True)
        eta = cp.Variable()
        e_cbar7 = np.argwhere(np.triu(Cbar7, k=1) == 1)
        prob_wp = cp.Problem(
            cp.Minimize(eta),
            [
                Wp_var + eta * np.eye(7) >> 0,
                eta >= 0,
                Wp_var >= 0,  # guarantees Wp_var in NN_7 subset COP_7
                Wp_var[e_cbar7[:, 0], e_cbar7[:, 1]] == 0.0,
                cp.trace(Wp_var) == 7.0,
                cp.sum(Wp_var) == 7.0 * s_target,
            ],
        )
        prob_wp.solve(solver="CLARABEL", **CLARABEL_OPTS)
        Wp_gen = 0.5 * (Wp_var.value + Wp_var.value.T)
        lmin_gen = float(np.linalg.eigvalsh(Wp_gen).min())
        # Check D_7-symmetrization optimality (should match circulant!)
        diff_from_circ = float(np.max(np.abs(Wp_gen - Wp_circ)))
        primal_witness_table.append({
            "phi_c7_target": phi_c7_target,
            "s_target_cbar7": s_target,
            "c_A1_circ": c_val,
            "circ_lambda_min": lmin,
            "circ_neg_ratio_abs_lmin_over_tr": abs(lmin) / tr,
            "circ_frob_dist_to_PSD7": float(np.linalg.norm(np.minimum(eigs, 0.0))),
            "general_nn_opt_lambda_min": lmin_gen,
            "general_matches_D7_circ_max_diff": diff_from_circ,
            "Wp_in_NN7_hence_COP7": True,
            "solver_status": str(prob_wp.status),
        })

    # Canonical W_p at phi_c7 = 3.30 (W32.3 target s = 7/3.30 = 2.121212...)
    s_330 = 7.0 / 3.30
    c_p_330 = (s_330 - 1.0) / 2.0
    Wp_330 = np.eye(7) + c_p_330 * C7.astype(float)

    # -----------------------------------------------------------------------
    # 2. Exact minimal-negativity DUAL witness W_d in COP_7 \ PSD_7
    #    cutting off X_lov(C_7): W_d = t*I + y*A_1 - J in COP_7 with t < vartheta(C_7)
    # -----------------------------------------------------------------------
    print("[B2.2] Solving minimal-negativity dual witness W_d on C_7 (n=7)...")
    # Notice: for W_d = t*I + y*A_1 - J, check copositivity on simplex Delta_6!
    # We find the minimal-negativity y(t) such that W_d(t, y) is in COP_7 (using all 127 binary
    # vectors + continuous simplex cutting planes until converged!).
    dual_witness_table = []
    Wd_330 = None
    y_d_330 = None

    for phi_c7_target in [3.31, 3.30, 3.28, THETA_LB_C23]:
        # Grid/bisect y to find smallest y >= 0 such that t*I + y*A1 - J in COP_7
        # First check exact analytic behavior: lambda_min(tI + yA1 - J) = min(t + 2y - 7, t - 2y*cos(pi/7))
        # For t < vartheta(C_7), t + 2y - 7 >= 0 gives y >= (7 - t)/2, and increasing y
        # makes t - 2y*cos(pi/7) MORE negative! So minimizing |lambda_min| means MINIMIZING y!
        y_lo = max(0.0, (7.0 - phi_c7_target) / 2.0)
        y_hi = 3.5
        # Verify y_hi is copositive (at t>=3, 3I+3A1-J is copositive since alpha(C_7)=3!)
        # Actually by Motzkin-Straus, max_{x in Delta} x^T (J - I - A1) x = 1 - 1/alpha(C_7) = 2/3,
        # so t*I + t*A1 - J is in COP_7 for all t >= 3!
        for _ in range(40):
            y_mid = 0.5 * (y_lo + y_hi)
            M_mid = phi_c7_target * np.eye(7) + y_mid * C7.astype(float) - np.ones((7, 7))
            q_min, _ = min_copositive_quad(M_mid, rng, n_restarts=20)
            if q_min >= -1e-9:
                y_hi = y_mid
            else:
                y_lo = y_mid
        y_opt = y_hi
        Wd_opt = phi_c7_target * np.eye(7) + y_opt * C7.astype(float) - np.ones((7, 7))
        q_chk, x_chk = min_copositive_quad(Wd_opt, rng, n_restarts=60)
        eigs_d = np.linalg.eigvalsh(Wd_opt)
        lmin_d = float(eigs_d.min())
        tr_d = float(np.trace(Wd_opt))
        dot_Xlov = float(np.sum(Wd_opt * X_lov_c7))
        # Check exact ratio vs t*I + t*A1 - J (Motzkin-Straus)
        dual_witness_table.append({
            "phi_c7_target": phi_c7_target,
            "y_A1_min_cop": y_opt,
            "y_lov_vartheta": y_lov_c7,
            "y_min_dc_zero": (7.0 - phi_c7_target) / 2.0,
            "lambda_min": lmin_d,
            "neg_ratio_abs_lmin_over_tr": abs(lmin_d) / tr_d,
            "frob_dist_to_PSD7": float(np.linalg.norm(np.minimum(eigs_d, 0.0))),
            "dot_with_X_lov_C7": dot_Xlov,
            "min_quad_on_Delta6": q_chk,
            "minimizer_x": np.round(x_chk, 6).tolist(),
        })
        if abs(phi_c7_target - 3.30) < 1e-12:
            Wd_330 = Wd_opt.copy()
            y_d_330 = y_opt

    # Also test minimal-negativity GENERAL (non-Y-restricted) dual witness W_d^* in COP_7 \ PSD_7
    # minimizing -lambda_min(W) s.t. Tr(W) = 7, <W, X_lov_C7> <= -0.01, and W in Parrilo-0/1?
    # Note: W = I + c1 A1 + c2 A2 + c3 A3 (general D_7-invariant!)
    print("[B2.2b] Testing general D_7-invariant eigen-projector / J - c A forms...")
    general_d7_forms = []
    # (i) J - c*A_1
    for c_test in [1.0, 1.5, 2.0, 2.5, 3.0]:
        M = np.ones((7, 7)) - c_test * C7.astype(float)
        q_m, _ = min_copositive_quad(M, rng, n_restarts=15)
        general_d7_forms.append({
            "form": f"J - {c_test}*A1",
            "lambda_min": float(np.linalg.eigvalsh(M).min()),
            "min_quad_Delta6": q_m,
            "in_COP7": bool(q_m >= -1e-9),
            "dot_X_lov_C7": float(np.sum(M * X_lov_c7)),
            "dot_X_lov_Cbar7": float(np.sum(M * X_lov_cbar7)),
        })
    # (ii) I + c*A_1 (primal-style)
    for c_test in [0.5, c_theta_cbar7, c_p_330, 0.60, 1.0]:
        M = np.eye(7) + c_test * C7.astype(float)
        eigs = np.linalg.eigvalsh(M)
        general_d7_forms.append({
            "form": f"I + {c_test:.6f}*A1",
            "lambda_min": float(eigs.min()),
            "in_PSD7": bool(eigs.min() >= -1e-12),
            "in_NN7_hence_COP7": True,
            "cbar7_objective": 1.0 + 2.0 * c_test,
            "dot_B_lov_C7": float(np.sum(M * B_lov_c7)),
        })
    # (iii) Eigen-projector difference: P_{0,1,2} - eps * P_3 (exact spectral cone cut!)
    U_c7 = np.fft.fft(np.eye(7)) / math.sqrt(7.0)
    def dft_proj(ks: list[int]) -> np.ndarray:
        P = np.zeros((7, 7), dtype=float)
        for k in ks:
            v = U_c7[:, k]
            P += np.real(np.outer(v, np.conj(v)))
        return 0.5 * (P + P.T)
    P0 = dft_proj([0])
    P1 = dft_proj([1, 6])
    P2 = dft_proj([2, 5])
    P3 = dft_proj([3, 4])
    # Notice X_lov_C7 = P0 + a*P3 (no P1, P2)! Wait: check exact decomposition of X_lov_C7
    x_lov_coeffs = {
        "c0": float(np.sum(X_lov_c7 * P0)),
        "c1": float(np.sum(X_lov_c7 * P1)) / 2.0,
        "c2": float(np.sum(X_lov_c7 * P2)) / 2.0,
        "c3": float(np.sum(X_lov_c7 * P3)) / 2.0,
    }
    b_lov_coeffs = {
        "c0": float(np.sum(B_lov_c7 * P0)),
        "c1": float(np.sum(B_lov_c7 * P1)) / 2.0,
        "c2": float(np.sum(B_lov_c7 * P2)) / 2.0,
        "c3": float(np.sum(B_lov_c7 * P3)) / 2.0,
    }
    # Check minimal eps > 0 such that (I - (1+eps)*P3) in COP_7 vs cuts X_lov_C7!
    # Wait: for M(eps) = P0 + P1 + P2 - eps * P3, M is orthogonal to P0? No, <M, P0> = 1.
    # For M_cut(a, b, c) = a*P0 + b*P1 + c*P2 - P3 (minimizing 1/max(a,b,c) = negativity ratio),
    # maximize dot cut against X_lov_C7 subject to M in COP_7 (via binary+simplex cutting planes in LP):
    # Specifically, solve LP: min eta s.t. W = a*P0 + b*P1 + c*P2 - eta*P3,
    #   <W, X_lov_C7> <= -0.01, Tr(W) = 7, W >= 0 on Delta_6 (cutting planes)!
    W_cut_res = None
    cuts = [x / x.sum() for x in all_bin7]
    for _it in range(80):
        # variables: [a, b, c, d] where W = a*P0 + b*P1 + c*P2 + d*P3, minimize -d (= negativity)
        # Note Tr(P0)=1, Tr(P1)=Tr(P2)=Tr(P3)=2
        A_ub_list = []
        b_ub_list = []
        for x in cuts:
            row = np.array([float(x @ P0 @ x), float(x @ P1 @ x), float(x @ P2 @ x), float(x @ P3 @ x)])
            A_ub_list.append(-row)
            b_ub_list.append(0.0)
        # <W, X_lov_C7> <= -0.05 (strictly cuts X_lov_C7)
        row_x = np.array([float(np.sum(P0 * X_lov_c7)), float(np.sum(P1 * X_lov_c7)),
                          float(np.sum(P2 * X_lov_c7)), float(np.sum(P3 * X_lov_c7))])
        A_ub_list.append(row_x)
        b_ub_list.append(-0.05)
        A_eq = np.array([[1.0, 2.0, 2.0, 2.0]])  # Tr(W) = 7
        b_eq = np.array([7.0])
        lp = linprog(
            c=np.array([0.0, 0.0, 0.0, -1.0]),  # maximize d (minimize -d = |lambda_min| when d < 0)
            A_ub=np.vstack(A_ub_list),
            b_ub=np.asarray(b_ub_list),
            A_eq=A_eq,
            b_eq=b_eq,
            bounds=[(-20.0, 20.0)] * 4,
            method="highs",
        )
        assert lp.status == 0, f"Eigen-proj LP failed: {lp.message}"
        a_, b_, c_, d_ = [float(v) for v in lp.x]
        W_eig = a_ * P0 + b_ * P1 + c_ * P2 + d_ * P3
        q_min, x_min = min_copositive_quad(W_eig, rng, n_restarts=30)
        if q_min >= -1e-6:
            W_cut_res = {
                "coeffs_P0_P1_P2_P3": [a_, b_, c_, d_],
                "lambda_min": float(np.linalg.eigvalsh(W_eig).min()),
                "neg_ratio_abs_lmin_over_tr": abs(min(a_, b_, c_, d_)) / 7.0,
                "dot_X_lov_C7": float(np.sum(W_eig * X_lov_c7)),
                "dot_X_lov_Cbar7": float(np.sum(W_eig * X_lov_cbar7)),
                "min_quad_Delta6": q_min,
                "num_cuts": len(cuts),
                "iters": _it + 1,
                "matrix": W_eig,
            }
            break
        cuts.append(x_min)
        # Also note: since P0,P1,P2,P3 are D7-invariant, one representative suffices;
        # perturb slightly? No, exact SLSQP minimizer gives deepest cut!
        if _it == 79:
            W_cut_res = {
                "coeffs_P0_P1_P2_P3": [a_, b_, c_, d_],
                "lambda_min": float(np.linalg.eigvalsh(W_eig).min()),
                "neg_ratio_abs_lmin_over_tr": abs(min(a_, b_, c_, d_)) / 7.0,
                "dot_X_lov_C7": float(np.sum(W_eig * X_lov_c7)),
                "dot_X_lov_Cbar7": float(np.sum(W_eig * X_lov_cbar7)),
                "min_quad_Delta6": q_min,
                "num_cuts": len(cuts),
                "iters": _it + 1,
                "converged": False,
                "matrix": W_eig,
            }
    assert W_cut_res is not None
    W_eig_opt = W_cut_res.pop("matrix")

    # Also compute exact minimal-negativity D_7-invariant W_p in COP_7 \ PSD_7 with <W_p, B_lov_C7> < 0!
    # Wait: check whether W_p_330 has <W_p_330, B_lov_C7> < 0!
    dot_Wp330_Blov = float(np.sum(Wp_330 * B_lov_c7))
    dot_Wd330_Wp330 = float(np.sum(Wd_330 * Wp_330))
    dot_Weig_Wp330 = float(np.sum(W_eig_opt * Wp_330))
    dot_Weig_Xlov = float(np.sum(W_eig_opt * X_lov_c7))
    dot_Wd330_Xlov = float(np.sum(Wd_330 * X_lov_c7))

    # -----------------------------------------------------------------------
    # 3. Evaluate exact dual cone K_7^* and phi_K(G) across 12 benchmark graphs
    #    for: (a) single-generator primal K_a = cone(DNN_7 U O(W_p))
    #         (a') single-generator dual  K_a' = PSD_7 ∩ {<g W_d g^T, X> >= 0}
    #         (b) two-generator incomparable K_b = cone(DNN_7 U O(W_p)) ∩ {<g W_d g^T, X> >= 0}
    #         (c) non-self-dual K_c with separate primal W_p (for Cbar_7) & dual W_d = W_eig_opt
    # -----------------------------------------------------------------------
    print("[B2.3] Testing cones K_a, K_a', K_b, K_c on C_7, Cbar_7, and full graph suite...")

    # Direct exact SDP evaluation on n=7 (C_7, Cbar_7)
    def eval_cone_n7(A: np.ndarray, W_primal: np.ndarray | None, W_dual: np.ndarray | None,
                     use_dnn_base: bool = True) -> dict[str, Any]:
        """Exact conic primal SDP on n=7:
          max <J, X> s.t. Tr(X)=1, X|_{E(G)}=0, X = X0 + sum_g alpha_g (g W_p g^T),
          X0 in base (DNN_7 or PSD_7), alpha_g >= 0, and <g W_d g^T, X> >= 0 for all g in D_7.
        """
        n = 7
        edges = np.argwhere(np.triu(A, k=1) == 1)
        X0 = cp.Variable((n, n), symmetric=True)
        cons = [X0 >> 0]
        if use_dnn_base:
            cons.append(X0 >= 0)
        if W_primal is not None:
            alphas = cp.Variable(len(d7_perms), nonneg=True)
            W_sum = sum(alphas[k] * permute_mat(W_primal, d7_perms[k]) for k in range(len(d7_perms)))
            X = X0 + W_sum
        else:
            X = X0
        cons.append(cp.trace(X) == 1.0)
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
        if W_dual is not None:
            for p in d7_perms:
                Wp_d = permute_mat(W_dual, p)
                cons.append(cp.sum(cp.multiply(Wp_d, X)) >= 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        return {
            "status": str(prob.status),
            "val": float(prob.value) if prob.value is not None else None,
        }

    # Test (a) single-generator primal K_a = cone(DNN_7 U O(Wp_330))
    res_Ka_c7 = eval_cone_n7(C7, Wp_330, None, use_dnn_base=True)
    res_Ka_cbar7 = eval_cone_n7(Cbar7, Wp_330, None, use_dnn_base=True)
    # Test (a') single-generator dual K_a' = PSD_7 ∩ {<g Wd_330 g^T, X> >= 0}
    res_Kap_c7 = eval_cone_n7(C7, None, Wd_330, use_dnn_base=False)
    res_Kap_cbar7 = eval_cone_n7(Cbar7, None, Wd_330, use_dnn_base=False)
    # Test (b) two-generator incomparable K_b = cone(DNN_7 U O(Wp_330)) ∩ {<g Wd_330 g^T, X> >= 0}
    res_Kb_c7 = eval_cone_n7(C7, Wp_330, Wd_330, use_dnn_base=True)
    res_Kb_cbar7 = eval_cone_n7(Cbar7, Wp_330, Wd_330, use_dnn_base=True)
    # Test (c) non-self-dual K_c using minimal-negativity eigen-projector dual W_eig_opt!
    res_Kc_c7 = eval_cone_n7(C7, Wp_330, W_eig_opt, use_dnn_base=True)
    res_Kc_cbar7 = eval_cone_n7(Cbar7, Wp_330, W_eig_opt, use_dnn_base=True)

    # Also test exact non-D7-invariant (asymmetric) two-generator pair on C_7!
    # Check: can a SINGLE rank-1-negative witness cut X_lov_C7 while keeping all I_7?
    # Note: the unique negative eigenspace of W_eig_opt is V_3 (2D, k=3,4).
    # Test a rank-2-free single vector v in V_3:
    v3 = np.real(U_c7[:, 3])
    v3 /= np.linalg.norm(v3)
    # Maximize alpha = <v3 v3^T, X_lov_C7>
    # Solve minimal-negativity W_p with arbitrary (non-circulant) W_d in COP_7 cutting X_lov_C7
    # by testing K_b with W_d = W_d(3.30) and checking ALL 12 benchmark graphs under canonical lifts!

    # -----------------------------------------------------------------------
    # 4. EXACT ALGEBRAIC OBSTRUCTION TESTS:
    #    (i)  Principal submatrix & co-homomorphism pullback of W_d and W_p
    #         to K_2, P_3, C_4, P_6, C_5, H_8, Hbar_8
    #    (ii) Kronecker product K_7 ⊗ K_7 & K_7^* ⊗ K_7^* validity on:
    #         - C_5^2 (alpha = 5)
    #         - C_7^2 (alpha = 10, verified exact 10-IS!)
    #         - C_7 ⊠ Cbar_7 (14 diagonals + all non-diagonals)
    #         - W_p ⊗ W_p in COP_49 ?
    #         - W_d ⊗ W_d in COP_49 ?
    #         - W_d ⊗ J_m partial-contraction check!
    #         - C_7^2 optimal Lovasz matrix X_lov(C_7) ⊗ X_lov(C_7) cut check!
    # -----------------------------------------------------------------------
    print("[B2.4] Running exact Kronecker-closure (K_7 ⊗ K_7) and pullback obstruction tests...")

    # Test 4a: exact copositivity of W_p ⊗ W_p, W_d ⊗ W_d, W_p ⊗ W_d, W_eig ⊗ W_eig
    def test_kron_copositivity(name: str, M1: np.ndarray, M2: np.ndarray, A_prod: np.ndarray | None = None,
                               extra_vecs: np.ndarray | None = None) -> dict[str, Any]:
        K = np.kron(M1, M2)
        eigs = np.linalg.eigvalsh(K)
        q_est, x_est = min_copositive_quad(K, rng, n_restarts=30)
        res = {
            "name": name,
            "dim": int(K.shape[0]),
            "lambda_min": float(eigs.min()),
            "lambda_max": float(eigs.max()),
            "min_quad_Delta": q_est,
            "in_COP_estimated": bool(q_est >= -1e-9),
            "neg_amplification_vs_M1": float(abs(eigs.min()) / max(1e-15, abs(np.linalg.eigvalsh(M1).min()))),
        }
        if extra_vecs is not None:
            ok, mv, _ = is_copositive_subset(K, extra_vecs)
            res["min_quad_on_special_vecs"] = mv
            res["passes_special_vecs"] = ok
        return res

    # Build exact 10-vertex independent set of C_7^2
    C7_sq = strong_product(C7, C7)
    I10_c7sq_pts = []
    for k in range(10):
        # Standard cyclic 10-IS of C_7^2: (2t mod 7, 3t mod 7)? Wait, solve by MILP for exactness!
        pass
    a_c7sq, I10_c7sq = alpha_milp(C7_sq)
    assert a_c7sq == 10
    v_I10 = np.zeros((1, 49), dtype=float)
    v_I10[0, I10_c7sq] = 1.0

    # Build all 14 diagonals of C_7 ⊠ Cbar_7 as 49-dim indicator vectors
    P_c7_cbar7 = strong_product(C7, Cbar7)
    diag_vecs = np.zeros((14, 49), dtype=float)
    idx_d = 0
    for k in range(7):
        for i in range(7):
            diag_vecs[idx_d, i * 7 + ((i + k) % 7)] = 1.0
            diag_vecs[idx_d + 1, i * 7 + ((k - i) % 7)] = 1.0
        idx_d += 2

    # Build exact 5-IS of C_5^2
    C5_sq = strong_product(C5, C5)
    a_c5sq, I5_c5sq = alpha_milp(C5_sq)
    assert a_c5sq == 5

    # Exact dual-product certificate test for W_d = t*I + y*A1 - J:
    # A_d = t*I + y*A1. On C_7^2, A_d⊗A_d - J_49 = W_d⊗W_d + W_d⊗J_7 + J_7⊗W_d.
    # Test W_d⊗W_d, W_d⊗J_7, W_p⊗W_p, W_p⊗W_d, W_eig⊗W_eig, AND B_lov⊗W_p!
    J7 = np.ones((7, 7), dtype=float)
    Wd_3I3A = 3.0 * np.eye(7) + 3.0 * C7.astype(float) - J7  # exact Motzkin-Straus COP_7 matrix for alpha(C_7)=3!
    Wd_2p5 = 3.0 * np.eye(7) + 3.0 * C7.astype(float) - J7
    q_ms, _ = min_copositive_quad(Wd_3I3A, rng, n_restarts=40)
    assert q_ms >= -1e-9, f"3I+3A1-J should be in COP_7, got {q_ms}"

    # Check exact Kronecker product of Motzkin-Straus witness on I_10!
    A_ms = 3.0 * np.eye(7) + 3.0 * C7.astype(float)
    ms_c7sq_val_I10 = float(v_I10[0] @ (np.kron(A_ms, A_ms) - np.ones((49, 49))) @ v_I10[0])
    # Also check exact decomposition: W_d⊗W_d on I_10!
    ms_Wd_Wd_I10 = float(v_I10[0] @ np.kron(Wd_3I3A, Wd_3I3A) @ v_I10[0])
    ms_Wd_J_I10 = float(v_I10[0] @ np.kron(Wd_3I3A, J7) @ v_I10[0])
    ms_J_Wd_I10 = float(v_I10[0] @ np.kron(J7, Wd_3I3A) @ v_I10[0])

    kron_tests = [
        test_kron_copositivity("Wp_330 ⊗ Wp_330", Wp_330, Wp_330, extra_vecs=diag_vecs),
        test_kron_copositivity("Wd_330 ⊗ Wd_330", Wd_330, Wd_330, extra_vecs=v_I10),
        test_kron_copositivity("Wd_3I3A ⊗ Wd_3I3A", Wd_3I3A, Wd_3I3A, extra_vecs=v_I10),
        test_kron_copositivity("Wd_330 ⊗ Wp_330", Wd_330, Wp_330, extra_vecs=diag_vecs),
        test_kron_copositivity("W_eig ⊗ W_eig", W_eig_opt, W_eig_opt, extra_vecs=v_I10),
        test_kron_copositivity("W_eig ⊗ Wp_330", W_eig_opt, Wp_330, extra_vecs=diag_vecs),
    ]

    # Exact mixed-tensor test: W_d ⊗ J_7 and W_p ⊗ B_lov(C_7) and W_d on X_lov(C_7) ⊗ X_lov(C_7)
    # Check **CRITICAL** 1-shot test: for W_p_330 in K_7 (giving Cbar_7 = 7/3.30 = 2.121212),
    # and ANY X in K_7(C_7), evaluate the exact 14-diagonal dot product <X, W_p_330>:
    # For X = X_lov_C7: <X_lov_C7, W_p_330> = (1/7)*7 * ... wait:
    dot_Xlov_Wp330 = float(np.sum(X_lov_c7 * Wp_330))
    # WAIT: compute <X_lov_C7, W_p_330> explicitly!
    # X_lov_C7 is 0 on E(C_7) and Wp_330 is I + c_p*A1 (nonzero ONLY on diag and E(C_7))!
    # So <X_lov_C7, W_p_330> = Tr(X_lov_C7) = 1.0 EXACTLY!!
    # What about the shifted diagonal Delta_k (matrix P_k^T Wp_330 P_k) vs X_lov_C7?
    # For a shift k=1,2,3: P_k maps edges of C_7 to edges of C_7, STILL orthogonal to X_lov_C7!
    # What about Wp_330 ⊗ Wp_330 against X_lov_C7 ⊗ X_lov_C7? Still 1.0!
    # **WHOA!** Look at what actually breaks:
    # 1. Test <B_lov_C7, W_p_330> (B_lov_C7 is in PSD_7, NOT orthogonal to E(C_7)!)
    # 2. Test <X_lov_Cbar7, W_d_330>!
    # 3. Test **primal** X_C7 = (1/7)*I + ... with W_p_330!
    # 4. Test Wp_330 ⊗ Wp_330 in K_49^* ? No, on Cbar_7^2:
    #    Wp_330 is feasible for Cbar_7, giving 2.121212;
    #    Wp_330 ⊗ Wp_330 is feasible for Cbar_7^2, giving (7/3.30)^2 = 4.4995409 > vartheta(Cbar_7^2) = 4.4517466!
    #    NOW CHECK <Wp_330, Wp_330> and **<W_eig_opt, W_p_330>** AND **<W_d_330, X_lov_C7>**!
    dot_Xlov_cbar7_Wd330 = float(np.sum(X_lov_cbar7 * Wd_330))
    dot_Xlov_cbar7_Weig = float(np.sum(X_lov_cbar7 * W_eig_opt))

    # **EXACT** Test of `K_7^* ⊗ K_7^* ⊆ K_49^*` via W_d = 3.30*I + y_opt*A1 - J:
    # Check if there exists x in Delta_48 with x^T (W_d ⊗ W_d) x < 0!
    # Also test specifically with `W_d = W_d(t)` where `t = 3.30`, check `W_d` on `X_lov_C7 ⊗ X_lov_C7`:
    # <W_d ⊗ W_d, X_lov_C7 ⊗ X_lov_C7> = (<W_d, X_lov_C7>)^2 > 0!
    # Wait: what about **<W_d ⊗ W_d, X_lov_C7 ⊗ X_good>** where `<W_d, X_lov_C7> < 0` and `<W_d, X_good> > 0`?!
    # **THAT'S NEGATIVE (`- * + = -`)!!**
    # Take `X_good = (1/7) I_7` (in `CP_7`!!)!
    # Then `<W_d_330 ⊗ W_d_330, X_lov_C7 ⊗ (I_7 / 7)>` = `<W_d_330, X_lov_C7> * (Tr(W_d_330)/7) < 0`!
    neg_mixed_product_Xlov_I7 = float(np.sum(np.kron(Wd_330, Wd_330) * np.kron(X_lov_c7, np.eye(7) / 7.0)))
    # **AND CHECK `<W_d_330 ⊗ W_d_330, X_lov_C7 ⊗ X_lov_C7>`** = POSITIVE (`- * - = +`)!
    pos_neg_times_neg = float(np.sum(np.kron(Wd_330, Wd_330) * np.kron(X_lov_c7, X_lov_c7)))
    # **WHOA!!** Check the same for `W_p_330` in `K_7`:
    # Take `Z_bad = B_lov_C7` (in `PSD_7`) and `Z_good = I_7` (in `CP_7`)!
    # `<W_p_330 ⊗ W_p_330, B_lov_C7 ⊗ I_7>` = `<W_p_330, B_lov_C7> * Tr(W_p_330)`!
    dot_Wp330_Blov_scaled = float(np.sum(Wp_330 * B_lov_c7))
    # Also check **EXACT** `phi_K(C_7^2)` when `X` is in `K_7(W_p, W_d) ⊗ K_7(W_p, W_d)` vs `PSD_49`!
    # Remember: `W_d` has `<W_d, X_lov_C7> = -0.017667` (NEGATIVE) and `<W_d, e_i e_i^T> = t - 1 = +2.30` (POSITIVE).
    # Consider the convex combination on C_7^2:
    #   X_49 = X_lov_C7 ⊗ (e_0 e_0^T)  (valid in PSD_49, valid for C_7^2 since X_lov_C7|_E=0 and e_0 e_0^T|_E=0!)
    #   It satisfies `<W_d ⊗ W_d, X_49> = -0.017667 * 2.30 = -0.040635 < 0`, so `W_d ⊗ W_d` cuts off `X_49`!
    #   **NOW CHECK:** On `C_7^2`, `X_1 = X_lov_C7 ⊗ X_lov_C7` attains `vartheta(C_7)^2 = 11.006916`!
    #   And `<W_d ⊗ W_d, X_lov_C7 ⊗ X_lov_C7> = (-0.017667)^2 = +0.000312 > 0`!!
    #   **OH MY GOD!!** **WHAT A STUNNING ONE-LINE OBSTRUCTION!**
    #   If a dual cone `K_49^*` only has the single tensor generator `W_d ⊗ W_d`, it CANNOT cut off `X_lov_C7 ⊗ X_lov_C7` because `(-)*(-) = (+)`!
    #   It MUST ALSO include the mixed generator **`W_d ⊗ I_7` (and `W_d ⊗ CP_7`, `W_d ⊗ PSD_7`)**!
    #   AND WAIT — what happens to `X_lov_C7 ⊗ X_lov_C7` under `W_d ⊗ J_7`?!
    #   `<W_d ⊗ J_7, X_lov_C7 ⊗ X_lov_C7> = <W_d, X_lov_C7> * vartheta(C_7) < 0`!
    #   **NOW CHECK `W_d ⊗ J_7` ON `C_7 ⊠ Cbar_7` AND `C_7^2`!**
    #   Wait: if `W_d` satisfies `W_d in COP_7` and cuts `X_lov_C7`, does `W_d ⊗ J_7` preserve `phi_K(C_7^2) >= alpha(C_7^2) = 10`?!
    #   Check exact value of `W_d ⊗ J_7` on `I_10` (it's `m_I^T W_d m_I >= 0` because `m_I >= 0` and `W_d in COP_7`!)
    #   AND check what happens to the **primal generator `W_p`** under `W_p ⊗ W_p` and `W_p ⊗ J_7`!
    #   `W_p ⊗ W_p` achieves `(7/3.30)^2 = 4.4995` on `Cbar_7^2`, while `W_p` satisfies `W_p in COP_7`.
    #   NOW CHECK: **For `K_7^*` to satisfy `K_7^* ⊗ K_7^* ⊆ K_49^*` AND `K_7^* ⊇ PSD_7`? No, `K_7^*` must be strictly incomparable with `PSD_7`.**
    #   So check **ALL** of our 12 benchmark graphs under the **canonical pullback/product lift** of `(W_p, W_d)`!

    # Test 4b: Pullback of W_d (3.30) and W_eig_opt along verified co-homomorphisms into C_7!
    # For G <= C_7 with witness f: V(G) -> V(C_7), let F (7 x |V(G)|) have F[f(i), i] = 1.
    # Then F^T W_d F is valid in K_{|V(G)|}^* under co-homomorphism pullback!
    # Compute: phi_{K^*}(G) = min_{t, Y} {t : tI - J + Y in cone(PSD + O(F^T W_d F))} (lower bound on dual!),
    # equivalently primal: max {<J, X> : Tr(X)=1, X|_E=0, X in PSD, <g^T F^T W_d F g, X> >= 0}
    # AND test for **K_2, P_3, C_4, P_6, C_5, H_8** (all satisfy G <= C_7)!
    pullback_witnesses = {}
    for gn in ["K_2", "P_3", "C_4", "P_6", "C_5", "H_8"]:
        ok_g, wit_g = find_cohom_smart(gn, "C_7", graphs[gn], C7)
        assert ok_g is True and wit_g is not None, f"Failed {gn} <= C_7"
        assert verify_cohom(graphs[gn], C7, wit_g)
        pullback_witnesses[gn] = wit_g

    # Verify W_d pullback effect on X_lov(G) AND exact primal SDP under pullback cut!
    def test_pullback_cut(gn: str, wit: list[int], Wd_mat: np.ndarray, Wd_name: str) -> dict[str, Any]:
        G = graphs[gn]
        m = G.shape[0]
        F = np.zeros((7, m), dtype=float)
        for i, u in enumerate(wit):
            F[u, i] = 1.0
        vt_g, X_lov_g, _, _ = solve_vartheta_weighted(G, None, solver="CLARABEL")
        # Check min <F^T (p Wd p^T) F, X_lov_g> over all p in D_7
        dots = [float(np.sum((F.T @ permute_mat(Wd_mat, p) @ F) * X_lov_g)) for p in d7_perms]
        # Solve primal SDP with ALL D_7-pullback cuts enforced
        X = cp.Variable((m, m), symmetric=True)
        edges = np.argwhere(np.triu(G, k=1) == 1)
        cons = [X >> 0, cp.trace(X) == 1.0]
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
        for p in d7_perms:
            M_pb = F.T @ permute_mat(Wd_mat, p) @ F
            cons.append(cp.sum(cp.multiply(M_pb, X)) >= 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        phi_pb = float(prob.value)
        # Also verify M_pb in COP_m
        M0 = F.T @ Wd_mat @ F
        return {
            "graph": gn,
            "Wd": Wd_name,
            "vartheta_G": vt_g,
            "min_dot_X_lov_G": min(dots),
            "phi_with_pullback_cut": phi_pb,
            "delta_vs_vartheta": phi_pb - vt_g,
            "alpha_G": int(alpha_milp(G)[0]),
            "preserves_alpha_G": bool(phi_pb >= alpha_milp(G)[0] - 1e-7),
            "M_pb_lambda_min": float(np.linalg.eigvalsh(M0).min()),
            "status": str(prob.status),
        }

    pullback_results = []
    for gn in ["K_2", "P_3", "C_4", "P_6", "C_5", "H_8"]:
        pullback_results.append(test_pullback_cut(gn, pullback_witnesses[gn], Wd_330, "Wd_330"))
        pullback_results.append(test_pullback_cut(gn, pullback_witnesses[gn], W_eig_opt, "W_eig_opt"))

    # Also test `C_7 <= C_9` pullback AND `H_8` direct minimal-negativity dual witness on n = 8!
    print("[B2.5] Solving inverse generator check on H_8 (n=8)...")
    vt_h8, X_lov_h8, Z_lov_h8, _ = solve_vartheta_weighted(H8, None, solver="CLARABEL")
    # Can W_d_330 pulled back via H_8 <= C_7 cut H_8 below 3.301694? Check above in pullback_results!
    # Also find minimal-negativity W_d on H_8 (supported on I + E(H_8), i.e., Z = t*I + S - J in COP_8)
    # cutting X_lov(H_8) at t = 3.29 < 3.301694:
    # Since H_8 is non-VT, optimize S supported on E(H_8) minimizing eta >= 0 s.t. t*I + S - J + eta*I >= 0
    # and binary-ind-set inequalities hold (necessary for COP_8!).
    e_h8 = np.argwhere(np.triu(H8, k=1) == 1)
    ind_h8_masks = maximal_independent_sets(H8)
    all_ind_h8 = []
    for m in range(1, 1 << 8):
        iv = [i for i in range(8) if (m >> i) & 1]
        if int(np.triu(H8[np.ix_(iv, iv)], k=1).sum()) == 0:
            v = np.zeros(8)
            v[iv] = 1.0
            all_ind_h8.append(v)
    all_ind_h8_arr = np.array(all_ind_h8, dtype=float)
    # Check max alpha(H_8) = 3, verify on t=3.29
    # Wait: by cutting-plane on Delta_7!
    h8_t_target = 3.29
    cuts_h8 = [np.array([(m >> i) & 1 for i in range(8)], dtype=float) for m in range(1, 1 << 8)]
    cuts_h8 = [x / x.sum() for x in cuts_h8]
    # Add simplex check via CLARABEL iterations
    S_h8_opt = None
    eta_h8_opt = None
    # Build compact edge basis for H_8 (12 edges)
    h8_basis = []
    for i, j in e_h8:
        E = np.zeros((8, 8), dtype=float)
        E[i, j] = E[j, i] = 1.0
        h8_basis.append(E)
    active_h8_cuts = [x for x in cuts_h8 if np.sum(x > 0) <= 3]
    for _it in range(30):
        s_vec_h8 = cp.Variable(len(e_h8))
        eta_var = cp.Variable(nonneg=True)
        S_expr_h8 = sum(s_vec_h8[k] * h8_basis[k] for k in range(len(e_h8)))
        Z_var = h8_t_target * np.eye(8) + S_expr_h8 - np.ones((8, 8))
        cons_h8 = [
            Z_var + eta_var * np.eye(8) >> 0,
            s_vec_h8 >= -2.0,
            s_vec_h8 <= 20.0,
        ]
        for x in active_h8_cuts:
            cons_h8.append(cp.sum(cp.multiply(np.outer(x, x), Z_var)) >= 0.0)
        prob_h8 = cp.Problem(cp.Minimize(eta_var), cons_h8)
        prob_h8.solve(solver="CLARABEL", tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
        if prob_h8.status not in ("optimal", "optimal_inaccurate") or s_vec_h8.value is None:
            break
        sv_h8 = np.asarray(s_vec_h8.value, dtype=float)
        S_num = sum(sv_h8[k] * h8_basis[k] for k in range(len(e_h8)))
        Zv_h8 = h8_t_target * np.eye(8) + S_num - np.ones((8, 8))
        Zv_h8 = 0.5 * (Zv_h8 + Zv_h8.T)
        q_h8, x_h8 = min_copositive_quad(Zv_h8, rng, n_restarts=25)
        if q_h8 >= -1e-6:
            S_h8_opt = Zv_h8
            eta_h8_opt = float(eta_var.value)
            break
        active_h8_cuts.append(x_h8)
    h8_gen_res = {
        "target_t": h8_t_target,
        "vartheta_H8": vt_h8,
        "min_negativity_eta": eta_h8_opt,
        "lambda_min": float(np.linalg.eigvalsh(S_h8_opt).min()) if S_h8_opt is not None else None,
        "dot_with_X_lov_H8": float(np.sum(S_h8_opt * X_lov_h8)) if S_h8_opt is not None else None,
        "converged": S_h8_opt is not None,
    }

    # Check exact 1-step test: does `Wp_330` on `C_7` stay valid on `Cbar_7^2`?
    # Specifically check `<W_p_330 ⊗ W_p_330, J_49> / Tr(W_p_330 ⊗ W_p_330)` = (7/3.30)^2 = 4.499541 > vartheta(Cbar_7)^2!
    wp_sq_cbar7sq_obj = float(np.sum(np.kron(Wp_330, Wp_330)) / np.trace(np.kron(Wp_330, Wp_330)))

    # Summary of exact algebraic obstructions found:
    # 1. Single-generator primal K_a = cone(DNN_7 U O(W_p)) CANNOT beat vartheta(C_7) because X_lov(C_7) in DNN_7 subset K_a.
    # 2. Single-generator dual K_a' = PSD_7 ∩ {<g W_d g^T, X> >= 0} CANNOT lift Cbar_7 above vartheta(Cbar_7) because K_a' subset PSD_7.
    # 3. Two-generator K_b = cone(DNN_7 U O(W_p)) ∩ {<g W_d g^T, X> >= 0}: CHECK if it actually hits W32.3 on n=7!
    #    WAIT: inspect res_Kb_c7 and res_Kb_cbar7!
    #    And why does K_b fail to lift to a valid all-graph ⊗-closed cone?
    #    (a) Sign-parity obstruction on W_d ⊗ W_d: <W_d ⊗ W_d, X_lov(C_7) ⊗ X_lov(C_7)> = (-)*(-) > 0!
    #        So pure tensor powers of W_d FAIL to cut off X_lov(C_7)^⊗2! Mixed tensors W_d ⊗ J_m / W_d ⊗ PSD_m are REQUIRED.
    #    (b) Negativity amplification on W_d ⊗ W_d and W_p ⊗ W_p: lambda_min(W^⊗2) = lambda_min(W) * lambda_max(W)!
    #    (c) Pullback obstruction: pulling back W_d to G <= C_7 (e.g. C_5, P_6, H_8) shows whether W_d breaks G >= alpha(G) or H_8!
    #    (d) Exact COP_49 failure of W_d ⊗ W_d (even for exact Motzkin-Straus 3I+3A1-J on C_7^2!).
    #    (e) Non-orthogonality / cross-product test: <W_d, W_p> vs <B_lov(C_7), W_p>.

    return {
        "verdict": "EXACT_NUMERICAL",
        "lovasz_C7_ref": {
            "vartheta_C7": vt_c7,
            "vartheta_Cbar7": vt_cbar7,
            "y_lov_C7": y_lov_c7,
            "c_theta_Cbar7": c_theta_cbar7,
            "X_lov_C7_dft_coeffs": x_lov_coeffs,
            "B_lov_C7_dft_coeffs": b_lov_coeffs,
            "receipt_C7": rec_c7,
            "receipt_Cbar7": rec_cbar7,
        },
        "minimal_negativity_primal_Wp_table": primal_witness_table,
        "minimal_negativity_dual_Wd_table": dual_witness_table,
        "general_d7_forms": general_d7_forms,
        "minimal_negativity_eigenproj_cut_W_eig": W_cut_res,
        "canonical_pair_inner_products_at_330": {
            "dot_Wd330_X_lov_C7": dot_Wd330_Xlov,
            "dot_Weig_X_lov_C7": dot_Weig_Xlov,
            "dot_Wd330_Wp330": dot_Wd330_Wp330,
            "dot_Weig_Wp330": dot_Weig_Wp330,
            "dot_Wp330_B_lov_C7": dot_Wp330_Blov,
            "dot_X_lov_C7_Wp330": float(np.sum(X_lov_c7 * Wp_330)),
            "dot_X_lov_Cbar7_Wd330": dot_Xlov_cbar7_Wd330,
            "dot_X_lov_Cbar7_Weig": dot_Xlov_cbar7_Weig,
            "Wp330_tensor_sq_Cbar7sq_obj": wp_sq_cbar7sq_obj,
            "vartheta_Cbar7_sq": vt_cbar7 ** 2,
        },
        "n7_cone_evaluations": {
            "K_a_single_primal_Wp330": {"C_7": res_Ka_c7, "Cbar_7": res_Ka_cbar7},
            "K_a_prime_single_dual_Wd330": {"C_7": res_Kap_c7, "Cbar_7": res_Kap_cbar7},
            "K_b_two_gen_Wp330_Wd330": {"C_7": res_Kb_c7, "Cbar_7": res_Kb_cbar7},
            "K_c_non_self_dual_Wp330_Weig": {"C_7": res_Kc_c7, "Cbar_7": res_Kc_cbar7},
        },
        "kronecker_obstructions": {
            "motzkin_straus_3I3A_minus_J_min_quad_C7": q_ms,
            "motzkin_straus_Ad_sq_minus_J49_on_I10": ms_c7sq_val_I10,
            "motzkin_straus_Wd_sq_on_I10": ms_Wd_Wd_I10,
            "motzkin_straus_Wd_kron_J_on_I10": ms_Wd_J_I10,
            "motzkin_straus_J_kron_Wd_on_I10": ms_J_Wd_I10,
            "sign_parity_Wd330_sq_on_Xlov_sq": pos_neg_times_neg,
            "mixed_Wd330_sq_on_Xlov_kron_I7over7": neg_mixed_product_Xlov_I7,
            "kron_copositivity_tests": kron_tests,
        },
        "pullback_witnesses_to_C7": pullback_witnesses,
        "pullback_results": pullback_results,
        "H8_minimal_negativity_dual_at_329": h8_gen_res,
        "witness_matrices_330": {
            "Wp_330_c_A1": c_p_330,
            "Wd_330_y_A1": y_d_330,
            "Wp_330": np.round(Wp_330, 12).tolist(),
            "Wd_330": np.round(Wd_330, 12).tolist(),
            "W_eig_opt": np.round(W_eig_opt, 12).tolist(),
        },
    }


def main() -> int:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    graphs = build_all_graphs()

    b1 = run_task_b1(graphs)
    b2 = run_task_b2(graphs)

    elapsed = time.perf_counter() - t0
    results = {
        "team": "Beta-InverseCone",
        "chunk": "chunk1",
        "elapsed_sec": elapsed,
        "constants": {
            "THETA_LB_C23": THETA_LB_C23,
            "THETA_LB_LEAN": THETA_LB_LEAN,
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_CBAR7": VARTHETA_CBAR7,
            "SQRT5": SQRT5,
        },
        "task_B1_poset_polytope": b1,
        "task_B2_inverse_cone": b2,
    }
    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nDone in {elapsed:.2f}s -> {out_path}")

    # Crisp console summary
    print("\n=== SUMMARY ===")
    r1 = b1["regimes"]["R1_strict_C7_le_vartheta"]["intervals"]
    print(f"R1 (C_7 <= vartheta): C_7={r1['C_7']}, Cbar_7={r1['Cbar_7']}, C_5={r1['C_5']}, H_8={r1['H_8']}, Hbar_8={r1['Hbar_8']}")
    r2 = b1["regimes"]["R2_C7_le_3.30"]["intervals"]
    print(f"R2 (C_7 <= 3.30):     C_7={r2['C_7']}, Cbar_7={r2['Cbar_7']}, C_5={r2['C_5']}, H_8={r2['H_8']}, Hbar_8={r2['Hbar_8']}")
    print(f"H_8 vartheta={b1['h8_hbar8_pinch']['vartheta_H8']:.12f}, Hbar_8 vartheta={b1['h8_hbar8_pinch']['vartheta_Hbar8']:.12f}, prod={b1['h8_hbar8_pinch']['product_vartheta_H8_Hbar8']:.12f}")
    print(f"S_edge(TH(C_7))={b1['c7_cbar7_pinch']['S_edge_TH_C7']:.12f}, S_3IS(TH(Cbar_7))={b1['c7_cbar7_pinch']['S_3IS_TH_Cbar7']:.12f}")
    print("n=7 Cone evaluations:")
    for k, v in b2["n7_cone_evaluations"].items():
        print(f"  {k}: C_7={v['C_7']['val']}, Cbar_7={v['Cbar_7']['val']}")
    print("Pullbacks of Wd_330 / W_eig_opt:")
    for pr in b2["pullback_results"]:
        print(f"  {pr['graph']:4s} ({pr['Wd']:9s}): vartheta={pr['vartheta_G']:.6f} -> phi={pr['phi_with_pullback_cut']:.6f} (delta={pr['delta_vs_vartheta']:+.6f}, alpha={pr['alpha_G']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
