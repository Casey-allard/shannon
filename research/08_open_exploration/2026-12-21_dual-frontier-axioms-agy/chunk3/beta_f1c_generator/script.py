#!/usr/bin/env python3
"""Team Beta-F1c-Generator (Chunk 3):
Exact Constructive Pullback + Pushforward + Kronecker Closure of F1c-Actual
on P_min (15 graphs, all 105 verified co-homomorphisms) + product graphs
(C_5^2, C_7^2, C_7 ⊠ Cbar_7, C_5 ⊠ C_7, C_5 ⊠ Cbar_7, K_2 ⊠ C_7, Cbar_7 ⊔ K_1),
plus Gate v9+ gauntlet testing of genuinely all-graph, non-decree corner generators.

Run as:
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
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
CHUNK1_B1_JSON = (
    OUT_DIR.parent.parent / "chunk1" / "beta_inverse_cone" / "results.json"
)

# Certified ground-truth constants
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085
R7_VARTHETA = 1.0 / VARTHETA_C7               # 0.3014166086...
R7_H8_UNSHRUNK = 1.0 / 3.3016943763050540     # 0.302874789...
R7_THETA_LB = 1.0 / THETA_LB_C23              # 0.3068575818...

S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]

# Exact verified co-homomorphism witnesses (G <= H  <=>  Hom(Gbar, Hbar))
WITNESS_C7_LE_C9 = [0, 1, 2, 3, 4, 5, 7]
WITNESS_H8_LE_C7 = [0, 4, 6, 3, 1, 5, 5, 2]
WITNESS_P6_LE_HBAR8 = [1, 1, 6, 6, 5, 5]
WITNESS_HBAR8_LE_P6 = [0, 4, 4, 2, 2, 0, 2, 0]
WITNESS_CBAR9_LE_CBAR7 = [0, 1, 2, 3, 4, 5, 6, 5, 6]
WITNESS_C5_LE_PETBAR = [0, 2, 7, 8, 6]

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 400,
}

# Complement map on P_min (for graphs whose complement is inside P_min)
COMP_MAP_PMIN = {
    "C_5": "C_5",
    "C_7": "Cbar_7",
    "Cbar_7": "C_7",
    "C_9": "Cbar_9",
    "Cbar_9": "C_9",
    "Pet": "Petbar",
    "Petbar": "Pet",
    "H_8": "Hbar_8",
    "Hbar_8": "H_8",
}

# Exact vertex permutation mapping adj_comp(G) -> graphs[COMP_MAP_PMIN[G]]
# (Identity for all pairs constructed via adj_comp; for self-complementary C_5,
#  sigma(i) = (2*i) % 5 maps Cbar_5 isomorphically onto C_5!)
def _comp_iso(g: str, n: int) -> list[int]:
    if g == "C_5":
        return [(2 * i) % 5 for i in range(5)]
    return list(range(n))


def to_comp_coords(vec: np.ndarray, g: str) -> np.ndarray:
    """Convert a vector indexed by adj_comp(G) into coordinates of graphs[COMP_MAP_PMIN[g]]."""
    if g == "C_5":
        return pushforward(vec, _comp_iso("C_5", 5), 5)
    return vec.copy()


def from_comp_coords(vec: np.ndarray, g: str) -> np.ndarray:
    """Convert a vector indexed by graphs[COMP_MAP_PMIN[g]] into coordinates of adj_comp(G)."""
    if g == "C_5":
        # Since sigma(i) = 2i mod 5, sigma^{-1}(j) = 3j mod 5
        return pushforward(vec, [(3 * j) % 5 for j in range(5)], 5)
    return vec.copy()

P_MIN_ORDER = [
    "K_2", "P_3", "C_4", "P_6", "C_5", "C_7", "Cbar_7",
    "C_9", "Cbar_9", "C_13", "Pet", "Petbar", "H_8", "Hbar_8", "G_27",
]


def log(msg: str) -> None:
    print(msg, flush=True)


# ---------------------------------------------------------------------------
# Graph constructors
# ---------------------------------------------------------------------------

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
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(na, dtype=np.int8), B + np.eye(nb, dtype=np.int8))
    P = P - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    out = np.zeros((na + nb, na + nb), dtype=np.int8)
    out[:na, :na] = A
    out[na:, na:] = B
    return out


def build_pmin_and_products() -> dict[str, np.ndarray]:
    K2 = adj_complete(2)
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    C9 = adj_cycle(9)
    C13 = adj_cycle(13)
    Pet = adj_petersen()
    P17_bar = adj_comp(adj_paley(17))
    H8 = P17_bar[np.ix_(S8_PALEY17, S8_PALEY17)].astype(np.int8)
    return {
        "K_2": K2,
        "P_3": adj_path(3),
        "C_4": adj_cycle(4),
        "P_6": adj_path(6),
        "C_5": C5,
        "C_7": C7,
        "Cbar_7": Cbar7,
        "C_9": C9,
        "Cbar_9": adj_comp(C9),
        "C_13": C13,
        "Pet": Pet,
        "Petbar": adj_comp(Pet),
        "H_8": H8,
        "Hbar_8": adj_comp(H8),
        "G_27": adj_g27(),
        # Products & disjoint union
        "C_5^2": strong_product(C5, C5),
        "C_7^2": strong_product(C7, C7),
        "C_7xCbar_7": strong_product(C7, Cbar7),
        "C_5xC_7": strong_product(C5, C7),
        "C_5xCbar_7": strong_product(C5, Cbar7),
        "K_2xC_7": strong_product(K2, C7),
        "Cbar_7+K_1": disjoint_union(Cbar7, np.zeros((1, 1), dtype=np.int8)),
    }


def verify_cohom(A_src: np.ndarray, A_dst: np.ndarray, f: list[int]) -> bool:
    """Verify f is a co-homomorphism G_src <= G_dst, i.e., f ∈ Hom(Gbar_src, Gbar_dst):
    for every distinct i, j with A_src[i, j] == 0: f[i] != f[j] and A_dst[f[i], f[j]] == 0."""
    ns, nd = A_src.shape[0], A_dst.shape[0]
    if len(f) != ns:
        return False
    for v in f:
        if not (0 <= v < nd):
            return False
    for i in range(ns):
        for j in range(i + 1, ns):
            if A_src[i, j] == 0:
                if f[i] == f[j] or A_dst[f[i], f[j]] != 0:
                    return False
    return True


def pullback(y_dst: np.ndarray, f: list[int]) -> np.ndarray:
    """Adjoint pullback f^*: R^V(dst) -> R^V(src), (f^* y)_u = y_{f(u)}."""
    return y_dst[np.asarray(f, dtype=int)].copy()


def pushforward(x_src: np.ndarray, f: list[int], n_dst: int) -> np.ndarray:
    """Pushforward f_*: R^V(src) -> R^V(dst), (f_* x)_w = sum_{u: f(u)=w} x_u."""
    out = np.zeros(n_dst, dtype=float)
    np.add.at(out, np.asarray(f, dtype=int), x_src)
    return out


# ---------------------------------------------------------------------------
# Independent set & weighted alpha MILP oracles
# ---------------------------------------------------------------------------

def maximal_independent_sets(A: np.ndarray) -> list[int]:
    n = A.shape[0]
    full = (1 << n) - 1
    non_nbrs = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if i != j and A[i, j] == 0:
                m |= 1 << j
        non_nbrs[i] = m
    res: list[int] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            res.append(R)
            return
        u_mask = P | X
        best_u, best_deg = -1, -1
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


def alpha_exact(A: np.ndarray) -> int:
    val, _ = max_weight_is(A, np.ones(A.shape[0], dtype=float))
    return int(round(val))


def max_weight_is(A: np.ndarray, w: np.ndarray) -> tuple[float, list[int]]:
    """Exact max { w^T 1_I : I independent set of A } via HiGHS MILP."""
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) == 0:
        idx = [i for i in range(n) if w[i] > 0]
        return float(sum(w[i] for i in idx)), idx
    M = lil_matrix((len(edges), n), dtype=float)
    for r, (u, v) in enumerate(edges):
        M[r, u] = 1.0
        M[r, v] = 1.0
    res = milp(
        c=-np.asarray(w, dtype=float),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(edges))),
    )
    assert res.success, f"MILP failed: {res.message}"
    sol = [i for i in range(n) if res.x[i] > 0.5]
    # Exact verification
    sub = A[np.ix_(sol, sol)]
    assert int(np.triu(sub, k=1).sum()) == 0
    return float(sum(w[i] for i in sol)), sol


# ---------------------------------------------------------------------------
# Exact TH(G) membership & support function SDPs (CLARABEL)
# ---------------------------------------------------------------------------

def th_support_and_argmax(
    A: np.ndarray,
    c: np.ndarray,
    extra_caps: list[tuple[np.ndarray, float]] | None = None,
    solver_opts: dict[str, Any] | None = None,
) -> tuple[float, np.ndarray, str]:
    """Compute h_{TH(G)}(c) = max { c^T x : x ∈ TH(G), optional linear caps }.
    Exact GLS formulation:
      x ∈ TH(G)  <=>  ∃ B = [[1, x^T], [x, Y]] ⪰ 0, diag(Y) = x, Y_{ij} = 0 on E(G), x >= 0.
    Check: on K_2 (edge 01), Y_{01}=0 => 0 <= x_0+x_1 <= 1 (from (1, -1, -1)^T B (1, -1, -1) = 1 - 2(x_0+x_1) + x_0 + x_1 = 1 - (x_0+x_1) >= 0).
    For any independent set I, B = [[1], [1_I]] [[1, 1_I^T]] is feasible => STAB(G) ⊆ TH(G).
    """
    n = A.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if extra_caps:
        for vec, rhs in extra_caps:
            cons.append(vec @ x <= rhs)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    opts = CLARABEL_OPTS if solver_opts is None else solver_opts
    prob.solve(solver=cp.CLARABEL, **opts)
    xv = np.maximum(np.asarray(x.value, dtype=float), 0.0)
    return float(prob.value), xv, str(prob.status)


def th_membership_scale(A: np.ndarray, y: np.ndarray) -> tuple[float, np.ndarray, str]:
    """Compute gauge ||y||_{TH(G)} = min { t >= 0 : y/t ∈ TH(G) }, i.e.,
    y ∈ TH(G) <=> scale <= 1.
    Also returns the exact separating vector c* ∈ TH(Gbar) = TH(G)^∘ with c*^T y = scale!
    Formulation:
      min t  s.t.  [[t, y^T], [y, Y]] ⪰ 0, diag(Y) == y, Y_{ij} == 0 on E(G).
    Check: dividing by t gives [[1, (y/t)^T], [y/t, Y/t]] ⪰ 0, diag(Y/t) = y/t, (Y/t)_E = 0!
    """
    n = A.shape[0]
    yv = np.asarray(y, dtype=float)
    assert np.all(yv >= -1e-12)
    t = cp.Variable()
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [cp.reshape(t, (1, 1), order="C"), cp.reshape(cp.Constant(yv), (1, n), order="C")],
        [cp.reshape(cp.Constant(yv), (n, 1), order="C"), Y],
    ])
    c_psd = (M >> 0)
    cons: list[Any] = [c_psd, cp.diag(Y) == yv]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    val = float(prob.value)
    # Extract exact dual certificate c* ∈ TH(Gbar) = TH(G)^∘ via dual of M >> 0:
    # Dual matrix D = [[s0, -0.5 c*^T], [-0.5 c*, W]] ⪰ 0, trace/diag matching => c*^T y = val
    Dv = np.asarray(c_psd.dual_value, dtype=float)
    Dv = 0.5 * (Dv + Dv.T)
    c_star = np.maximum(-2.0 * Dv[0, 1:], 0.0)
    # Normalize so c_star^T y == val if val > 0
    dot = float(c_star @ yv)
    if dot > 1e-12:
        c_star = c_star * (val / dot)
    return val, c_star, str(prob.status)


def lovasz_sdp(A: np.ndarray, extra_diag_caps: list[tuple[np.ndarray, float]] | None = None) -> tuple[float, np.ndarray]:
    """Solve max { 1^T X 1 : X ⪰ 0, tr(X) = 1, X_E = 0, optional diag caps }."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons: list[Any] = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    if extra_diag_caps:
        for vec, rhs in extra_diag_caps:
            cons.append(vec @ cp.diag(X) <= rhs)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    Xv = 0.5 * (np.asarray(X.value, dtype=float) + np.asarray(X.value, dtype=float).T)
    return float(prob.value), Xv


def th_prime_support(A: np.ndarray, c: np.ndarray) -> float:
    """Schrijver TH'(G) support: TH(G) with Y >= 0 entrywise."""
    n = A.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, Y >= 0.0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    opts = {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 500}
    prob.solve(solver=cp.CLARABEL, **opts)
    return float(prob.value)


def th_plus_support(A: np.ndarray, c: np.ndarray) -> float:
    """Szegedy TH^+(G) = TH'(Gbar)^∘ support:
    x ∈ TH^+(G) <=> max_{y ∈ TH'(Gbar)} x^T y <= 1.
    By SDP duality of TH'(Gbar),
      x ∈ TH^+(G) <=> ∃ B = [[1, x^T], [x, Y]] ⪰ 0, diag(Y)=x, x>=0, Y_{ij} <= 0 on E(G)
      (since Y >= 0 on TH' dualizes to <= 0 on E(G) — wait, exact dual:
       Y_{ij} = 0 on E(Gbar) and >= 0 everywhere on TH'(Gbar) => on TH^+(G), Y_{ij} <= 0 on E(G)!).
    Verify: max 1^T x s.t. [[1, x^T], [x, Y]] ⪰ 0, diag(Y)=x, x>=0, Y_ij <= 0 on E(G)!
    """
    n = A.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] <= 0.0)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    opts = {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 500}
    prob.solve(solver=cp.CLARABEL, **opts)
    return float(prob.value)


# ---------------------------------------------------------------------------
# Phase 0: Exact polarity, adjoint, and axiom verification on TH
# ---------------------------------------------------------------------------

def verify_polarity_and_axioms_on_th(graphs: dict[str, np.ndarray]) -> dict[str, Any]:
    """Verify every sign, complement, polarity, pullback, and pushforward identity
    on baseline D_TH(G) = TH(Gbar), K_TH(G) = TH(G) = D_TH(G)^∘."""
    log("[Phase 0] Verifying exact Vrana polarity & adjoint identities on TH ...")
    checks = {}

    # 1. Exact polarity: TH(Gbar) = TH(G)^∘ on K_2, P_3, C_5, C_7, Cbar_7
    for gname in ("K_2", "P_3", "C_5", "C_7", "Cbar_7"):
        A = graphs[gname]
        Abar = adj_comp(A)
        n = A.shape[0]
        vt_g, x_g, st1 = th_support_and_argmax(A, np.ones(n))
        vt_gb, y_gb, st2 = th_support_and_argmax(Abar, np.ones(n))
        # Uniform vector (1/vt_g) * 1_n must lie in TH(Gbar) with gauge == 1.0
        gauge_u, c_star, st3 = th_membership_scale(Abar, np.ones(n) / vt_g)
        # Every independent set indicator 1_I of G must lie in TH(G) (gauge <= 1)
        # and satisfy <1_I, y> <= 1 for all y in TH(Gbar)
        miss_g = maximal_independent_sets(A)
        max_is_dot = max(float(sum(y_gb[i] for i in range(n) if (m >> i) & 1)) for m in miss_g)
        # Every clique indicator 1_Q of G (= IS of Gbar) must lie in TH(Gbar)
        miss_gb = maximal_independent_sets(Abar)
        q_gauges = []
        for m in miss_gb:
            vec = np.array([1.0 if (m >> i) & 1 else 0.0 for i in range(n)])
            gv, _, _ = th_membership_scale(Abar, vec)
            q_gauges.append(gv)
        # Check polarity product for VT graphs or general inner product <= 1
        dot_xy = float(x_g @ y_gb)
        # Verify c_star ∈ TH(G) with gauge == 1
        gauge_c, _, _ = th_membership_scale(A, c_star)
        checks[gname] = {
            "vartheta_G": vt_g,
            "vartheta_Gbar": vt_gb,
            "gauge_of_1_over_vt_in_TH_Gbar": gauge_u,
            "dual_cert_gauge_in_TH_G": gauge_c,
            "max_IS_G_dot_y_Gbar": max_is_dot,
            "max_clique_gauge_in_TH_Gbar": max(q_gauges),
            "x_G_dot_y_Gbar": dot_xy,
            "ok": bool(
                abs(gauge_u - 1.0) < 1e-6
                and gauge_c <= 1.0 + 1e-5
                and max_is_dot <= 1.0 + 1e-6
                and max(q_gauges) <= 1.0 + 1e-6
                and dot_xy <= 1.0 + 1e-6
            ),
        }
        assert checks[gname]["ok"], f"Polarity check failed on {gname}: {checks[gname]}"
        log(f"  {gname:6s}: vt={vt_g:.6f}, vt_bar={vt_gb:.6f}, gauge(1/vt∈THbar)={gauge_u:.8f}, max_Q_gauge={max(q_gauges):.8f}, x·y={dot_xy:.8f}")

    # 2. Verify exact pullback f^*(D_TH(G)) ⊆ D_TH(H) and pushforward f_*(K_TH(H)) ⊆ K_TH(G)
    #    for co-homomorphisms f: H <= G (f ∈ Hom(Hbar, Gbar))
    mono_checks = {}
    for label, h_name, g_name, f in [
        ("C_7<=C_9", "C_7", "C_9", WITNESS_C7_LE_C9),
        ("H_8<=C_7", "H_8", "C_7", WITNESS_H8_LE_C7),
        ("P_6<=Hbar_8", "P_6", "Hbar_8", WITNESS_P6_LE_HBAR8),
        ("Hbar_8<=P_6", "Hbar_8", "P_6", WITNESS_HBAR8_LE_P6),
        ("Cbar_9<=Cbar_7", "Cbar_9", "Cbar_7", WITNESS_CBAR9_LE_CBAR7),
        ("C_5<=Petbar", "C_5", "Petbar", WITNESS_C5_LE_PETBAR),
        ("K_2xC_7<=C_7", "K_2xC_7", "C_7", [i % 7 for i in range(14)]),
    ]:
        Ah, Ag = graphs[h_name], graphs[g_name]
        assert verify_cohom(Ah, Ag, f), f"Invalid co-hom {label}"
        nh, ng = Ah.shape[0], Ag.shape[0]
        _, y_dg, _ = th_support_and_argmax(adj_comp(Ag), np.ones(ng))
        _, x_kh, _ = th_support_and_argmax(Ah, np.ones(nh))
        # f^*(y_dg) ∈ D_TH(H) = TH(Hbar)
        g_pull, _, _ = th_membership_scale(adj_comp(Ah), pullback(y_dg, f))
        # f_*(x_kh) ∈ K_TH(G) = TH(G)
        g_push, _, _ = th_membership_scale(Ag, pushforward(x_kh, f, ng))
        # Exact adjoint identity <f_* x, y> == <x, f^* y>
        adj_err = abs(float(pushforward(x_kh, f, ng) @ y_dg - x_kh @ pullback(y_dg, f)))
        mono_checks[label] = {
            "pullback_gauge_in_D_H": g_pull,
            "pushforward_gauge_in_K_G": g_push,
            "adjoint_err": adj_err,
            "ok": bool(g_pull <= 1.0 + 1e-5 and g_push <= 1.0 + 1e-5 and adj_err < 1e-12),
        }
        assert mono_checks[label]["ok"], f"Mono check failed on {label}: {mono_checks[label]}"

    # 3. Verify exact diagonal IS I_7 = {(i,i)} in C_7 ⊠ Cbar_7 AND count ALL maximal IS
    A_prod = graphs["C_7xCbar_7"]
    I7 = [i * 7 + i for i in range(7)]
    assert int(np.triu(A_prod[np.ix_(I7, I7)], k=1).sum()) == 0
    # Verify ALL 7 shifted diagonals {(i, (i+s)%7)} are independent sets of size 7
    diag_sets = []
    for s in range(7):
        Is = [i * 7 + ((i + s) % 7) for i in range(7)]
        assert int(np.triu(A_prod[np.ix_(Is, Is)], k=1).sum()) == 0
        diag_sets.append(Is)
    # Check exact alpha(C_7 ⊠ Cbar_7)
    a_prod = alpha_exact(A_prod)
    assert a_prod == 7
    # Check exact polarity pairing on C_7 ⊠ Cbar_7
    x_lov_c7 = np.ones(7) * (VARTHETA_C7 / 7.0)
    y_lov_cbar7 = np.ones(7) * (1.0 / VARTHETA_C7)
    kron_lov = np.kron(y_lov_cbar7, x_lov_c7)  # D(C_7) ⊗ D(Cbar_7) = TH(Cbar_7) ⊗ TH(C_7)
    diag_sum_lov = float(sum(kron_lov[idx] for idx in I7))
    max_is_lov, _ = max_weight_is(A_prod, kron_lov)
    log(f"  C_7 ⊠ Cbar_7: alpha={a_prod}, 7 shifted diags verified, lov diag_sum={diag_sum_lov:.10f}, max_IS_lov={max_is_lov:.10f}")

    # 4. Also check the exact C_7 ⊠ Cbar_7 pairing with r_0 * 1_7 vs unshrunk x_lov(C_7)
    #    AND vs shrunk (1/(7*r_0)) * 1_7!
    r0_demo = 0.3025
    unshrunk_diag = float(sum(np.kron(r0_demo * np.ones(7), x_lov_c7)[idx] for idx in I7))
    shrunk_y = np.ones(7) / (7.0 * r0_demo)
    shrunk_diag = float(sum(np.kron(r0_demo * np.ones(7), shrunk_y)[idx] for idx in I7))
    # Crucial non-diagonal IS check for r_0 * 1_7 ⊗ y with y ∈ TH(C_7) ∩ {sum y <= 1/r_0}!
    # Maximize over ALL y ∈ TH(C_7) ∩ {sum y <= 1/r_0} and ALL I ∈ IS(C_7 ⊠ Cbar_7) (via MILP column multiplicities)!
    # Notice: for any fixed I ∈ IS(C_7 ⊠ Cbar_7), sum_{(u,v)∈I} r_0 y_v = r_0 * m^T y where m_v = |{u:(u,v)∈I}|.
    return {
        "polarity_checks": checks,
        "mono_adjoint_checks": mono_checks,
        "c7xcbar7_alpha": a_prod,
        "c7xcbar7_7_shifted_diags_verified": True,
        "c7xcbar7_lov_diag_sum": diag_sum_lov,
        "c7xcbar7_lov_max_is": max_is_lov,
        "demo_r0_3025_unshrunk_diag_sum": unshrunk_diag,
        "demo_r0_3025_shrunk_diag_sum": shrunk_diag,
    }


# ---------------------------------------------------------------------------
# Exact non-diagonal IS audit on C_7 ⊠ Cbar_7 for D(C_7) ⊗ D(Cbar_7)
# ---------------------------------------------------------------------------

def audit_c7xcbar7_all_is_for_r0(graphs: dict[str, np.ndarray], r0_values: list[float]) -> dict[str, Any]:
    """Check whether (r_0 * 1_7) ⊗ y ∈ STAB(C_7 ⊠ Cbar_7)^∘ for ALL y ∈ D(Cbar_7)
    where D(Cbar_7) = TH(C_7) ∩ {y >= 0 : sum y_i <= 1/r_0}.
    Uses exact column-multiplicity analysis: for any I ∈ IS(C_7 ⊠ Cbar_7), let
    m_v = |{u ∈ V(C_7) : (u, v) ∈ I}|. We must have r_0 * max_{y ∈ D(Cbar_7)} m^T y <= 1!
    We enumerate ALL non-dominated column multiplicity vectors m of C_7 ⊠ Cbar_7
    by exact branching on non-empty independent sets of C_7 placed in columns v=0..6!
    WAIT: in C_7 ⊠ Cbar_7, (u1, v1) ~ (u2, v2) iff (u1=u2 or u1~_{C7} u2) AND (v1=v2 or v1~_{Cbar7} v2).
    So for ANY v1 != v2:
      - If v1 ~_{Cbar7} v2 (dist >= 2 in C_7): S_{v1} and S_{v2} must have NO equal vertex and NO C_7 edge (i.e. S_{v1} ∪ S_{v2} is independent in C_7, AND disjoint!).
      - If v1 ~_{C7} v2 (dist == 1 in C_7): S_{v1} and S_{v2} have NO constraints at all!
    WHOA! That means {v : S_v != empty} has its connected components in Cbar_7 constrained to total |⋃ S_v| <= 3!
    Let's enumerate ALL feasible multiplicity patterns m ∈ {0,1,2,3}^7 (exact!) via DP/DFS!
    """
    log("[C_7 ⊠ Cbar_7] Exact column-multiplicity audit for (r_0*1_7) ⊗ D(Cbar_7) ⊆ STAB° ...")
    C7 = graphs["C_7"]
    Cbar7 = graphs["Cbar_7"]
    A_prod = graphs["C_7xCbar_7"]

    # Enumerate all independent sets of C_7 (only 29 total including empty set!)
    ind_c7 = []
    for mask in range(1 << 7):
        verts = [i for i in range(7) if (mask >> i) & 1]
        ok = True
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                if C7[verts[a], verts[b]] == 1:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            ind_c7.append(mask)
    # Precompute closed neighborhood mask in C_7 for each vertex and each IS mask
    c7_closed = [0] * 7
    for i in range(7):
        m = 1 << i
        for j in range(7):
            if C7[i, j] == 1:
                m |= 1 << j
        c7_closed[i] = m
    closed_of_is = {}
    for mask in ind_c7:
        cm = 0
        for i in range(7):
            if (mask >> i) & 1:
                cm |= c7_closed[i]
        closed_of_is[mask] = cm

    # Enumerate all maximal valid column-multiplicity tuples (m_0,...,m_6) up to D_7 symmetry!
    # For each vertex v in 0..6, we pick an independent set S_v of C_7 such that for all v' < v with Cbar7[v, v']==1:
    # (S_v & closed_of_is[S_{v'}]) == 0!
    # Even simpler: note m_v = |S_v| ∈ {0,1,2,3}, and we only care about m_v up to Pareto dominance!
    # Check: any subset of S_v preserves feasibility. For speed, enumerate all canonical tuples
    # (fixing max-multiplicity orbit representative at v=0) — there are very few!
    # Better yet: exact DFS tracking forbidden mask for each column v, and also check exact
    # size-7 (and size-6,5,4) patterns!
    mult_patterns: set[tuple[int, ...]] = set()
    # Since C_7 is symmetric, to find ALL Pareto-maximal m (up to D_7 rotation/reflection),
    # let's classify all possible partitions of {0..6} into C_7-cliques (edges/singletons)!
    # WAIT: two columns v1, v2 can share vertices (or adjacent vertices) IFF they are adjacent in C_7!
    # Thus any feasible multiplicity vector m has support partitioned into edges/isolated verts of C_7
    #? NO, a path 0-1-2 has 0~_Cbar7 2 so S_0 and S_2 must be disjoint & non-adjacent, while S_1 is unrestricted!
    # Exact DFS over v=0..6 with pruning by canonical symmetry is instant when counting only DISTINCT
    # multiplicity vectors m ∈ {0..3}^7 — wait: first let's just check ALL distinct non-empty IS size 1..3
    # paired with compatible subsets via an exact MILP over (y, I) — wait, exact alternating MILP/SDP?
    # No! We can enumerate ALL Pareto-maximal m directly in ~0.05s because we only need subsets S_v!
    # Wait: for ANY fixed binary mask of active columns, if v has S_v of size 3, it blocks EVERY v' with dist>=2 completely!
    # Let's do exact DFS over v=0..6 where we track exact feasible (m_0..m_6) by restricting to canonical m[0] = max(m)
    # and collecting unique tuples.
    unique_m: set[tuple[int, ...]] = set()

    # Precompute for each mask m1 the list of masks m2 compatible across a Cbar_7 edge
    compat = {}
    for m1 in ind_c7:
        cm1 = closed_of_is[m1]
        compat[m1] = [m2 for m2 in ind_c7 if (m2 & cm1) == 0]

    # Exact recursive enumeration of all non-dominated (sum_m, m_sorted_by_C7) — actually let's check
    # EVERY canonical tuple m up to D_7 by direct backtracking on S_0..S_6?
    # With 29 choices at v=0, if we keep only size-maximal choices at v=0 (there are 7 size-3, 14 size-2, 7 size-1),
    # and actually fix S_0 up to D_7 symmetry:
    # Representative IS of C_7 (up to D_7):
    #   size 3: {0,2,4} (bits 21) -> blocks dist>=2!
    #   size 2: {0,2} (bits 5), {0,3} (bits 9)
    #   size 1: {0} (bits 1)
    #   size 0: empty (0)
    # For each S_0, v=2,3,4,5 must be in compat[S_0], AND v=1,6 must be mutually compatible (since 1~_Cbar7 6)!
    # Let's run a fast exact DFS for those 4 reps (and check m_0 >= m_i)!
    rep_s0 = [21, 5, 9, 1]  # {0,2,4}, {0,2}, {0,3}, {0}
    cbar_nbrs = [[j for j in range(v) if Cbar7[v, j] == 1] for v in range(7)]
    node_count = 0
    for s0 in rep_s0:
        sz0 = s0.bit_count()
        assigned = [0] * 7
        assigned[0] = s0
        # Precompute allowed sets for v=1..6 given s0
        cands_base = [
            [m for m in ind_c7 if m.bit_count() <= sz0 and (Cbar7[v, 0] == 0 or (m & closed_of_is[s0]) == 0)]
            for v in range(7)
        ]

        def dfs(v: int) -> None:
            nonlocal node_count
            node_count += 1
            if v == 7:
                t = tuple(m.bit_count() for m in assigned)
                unique_m.add(t)
                return
            forbidden = 0
            for prev in cbar_nbrs[v]:
                forbidden |= closed_of_is[assigned[prev]]
            for m in cands_base[v]:
                if (m & forbidden) == 0:
                    assigned[v] = m
                    dfs(v + 1)

        dfs(1)

    # Filter to Pareto-maximal multiplicity vectors (up to D_7 symmetry)
    def d7_canon(t: tuple[int, ...]) -> tuple[int, ...]:
        best = t
        for s in range(7):
            r = tuple(t[(i + s) % 7] for i in range(7))
            rr = tuple(r[(-i) % 7] for i in range(7))
            if r < best:
                best = r
            if rr < best:
                best = rr
        return best

    canon_m = sorted({d7_canon(t) for t in unique_m})
    # Pareto prune: drop t if there exists t' != t with t' >= t coordinatewise (under some D_7 perm)
    def is_dominated(t: tuple[int, ...], pool: list[tuple[int, ...]]) -> bool:
        for s in range(7):
            for rev in (False, True):
                tp = tuple(t[(s - i if rev else s + i) % 7] for i in range(7))
                for p in pool:
                    if p != t and all(p[k] >= tp[k] for k in range(7)):
                        return True
        return False

    # Quick pre-filter by sum descending
    canon_m.sort(key=lambda t: (-sum(t), -max(t), t))
    pareto_m: list[tuple[int, ...]] = []
    for t in canon_m:
        if not is_dominated(t, pareto_m):
            pareto_m.append(t)

    # Verify every Pareto-maximal m really comes from an independent set of C_7 ⊠ Cbar_7!
    max_sum_m = max(sum(t) for t in pareto_m)
    log(f"  Exact DFS ({node_count} nodes): {len(canon_m)} canonical m-tuples, {len(pareto_m)} Pareto-maximal, max sum(m)={max_sum_m}")

    # Now for each Pareto-maximal m, compute BOTH:
    #  (a) h_TH(C_7)(m) = max_{y ∈ TH(C_7)} m^T y  (independent of r_0!)
    #  (b) h_{D(Cbar_7)}(m) = max_{y ∈ TH(C_7), sum y <= 1/r_0} m^T y  for each r_0!
    m_vals_th = []
    for t in pareto_m:
        mv = np.asarray(t, dtype=float)
        val_th, y_opt, _ = th_support_and_argmax(C7, mv)
        m_vals_th.append((t, val_th, float(y_opt.sum())))
    m_vals_th.sort(key=lambda x: -x[1])
    log("  Top 8 Pareto-maximal multiplicity patterns by h_{TH(C_7)}(m):")
    for t, v, ys in m_vals_th[:8]:
        log(f"    m={t} (sum={sum(t)}): h_TH={v:.6f}, opt_sum_y={ys:.6f}, max_r0={1.0/v:.6f}")

    # Check exact r_0 threshold where ALL non-diagonal patterns are strictly <= 1/r_0!
    non_ones = [(t, v, ys) for t, v, ys in m_vals_th if t != (1, 1, 1, 1, 1, 1, 1)]
    r0_nondiag_safe_max = 1.0 / max(v for _, v, _ in non_ones)
    r0_results = {}
    for r0 in r0_values:
        cap = 1.0 / r0
        worst_val = -1.0
        worst_t = None
        for t, v_th, ys in m_vals_th:
            if v_th * r0 <= 1.0 + 1e-8:
                val = v_th
            else:
                val, _, _ = th_support_and_argmax(
                    C7, np.asarray(t, dtype=float), extra_caps=[(np.ones(7), cap)]
                )
            if val > worst_val:
                worst_val = val
                worst_t = t
        r0_results[f"{r0:.6f}"] = {
            "r0": r0,
            "cap_1_over_r0": cap,
            "max_r0_m_dot_y": float(r0 * worst_val),
            "worst_m": list(worst_t),
            "valid_in_STAB_circ": bool(r0 * worst_val <= 1.0 + 1e-6),
        }

    # ALSO check if a *non-uniform* extreme point of D(C_7) (beyond r_0 * 1_7) could violate anything,
    # and verify whether r_0 * 1_7 ⊗ y ∈ STAB(C_7 ⊠ Cbar_7)^∘ holds for ALL y ∈ D(Cbar_7)!
    return {
        "dfs_nodes": node_count,
        "num_canonical_m": len(canon_m),
        "num_pareto_maximal_m": len(pareto_m),
        "max_sum_m": max_sum_m,
        "pareto_maximal_top12": [
            {"m": list(t), "sum_m": sum(t), "h_TH_C7": v, "opt_sum_y": ys, "max_r0_without_cap": 1.0 / v}
            for t, v, ys in m_vals_th[:12]
        ],
        "r0_nondiag_safe_max_without_sum_cap": r0_nondiag_safe_max,
        "r0_sweep": r0_results,
    }


# ---------------------------------------------------------------------------
# Phase 1: Constructive closure of F1c-Actual on P_min (105 co-homs) + products
# ---------------------------------------------------------------------------

def build_extended_morphisms(
    graphs: dict[str, np.ndarray],
    pmin_edges: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Return all 105 verified P_min co-homomorphisms plus exact product/disjoint-union
    co-homomorphisms (inclusions, projections, diagonals)."""
    morphs = []
    for e in pmin_edges:
        g, h, w = e["from"], e["to"], e["witness"]
        assert verify_cohom(graphs[g], graphs[h], w), f"Bad witness {g} <= {h}"
        morphs.append({"from": g, "to": h, "witness": w, "family": "P_min"})

    # Add product morphisms (exact, verified!)
    extras = [
        # K_2 ⊠ C_7 <= C_7 (projection pi(s, i) = i)
        ("K_2xC_7", "C_7", [i for _ in range(2) for i in range(7)], "prod_proj"),
        # C_7 <= K_2 ⊠ C_7 (both slices)
        ("C_7", "K_2xC_7", [0 * 7 + i for i in range(7)], "prod_incl"),
        ("C_7", "K_2xC_7", [1 * 7 + i for i in range(7)], "prod_incl"),
        # C_7 <= C_7^2 (slices)
        ("C_7", "C_7^2", [i * 7 + 0 for i in range(7)], "prod_incl"),
        ("C_7", "C_7^2", [0 * 7 + j for j in range(7)], "prod_incl"),
        # C_7 <= C_7 ⊠ Cbar_7 and Cbar_7 <= C_7 ⊠ Cbar_7
        ("C_7", "C_7xCbar_7", [i * 7 + 0 for i in range(7)], "prod_incl"),
        ("Cbar_7", "C_7xCbar_7", [0 * 7 + j for j in range(7)], "prod_incl"),
        # C_5 <= C_5^2
        ("C_5", "C_5^2", [i * 5 + 0 for i in range(5)], "prod_incl"),
        ("C_5", "C_5^2", [0 * 5 + j for j in range(5)], "prod_incl"),
        # C_5 <= C_5 ⊠ C_7 and C_7 <= C_5 ⊠ C_7
        ("C_5", "C_5xC_7", [i * 7 + 0 for i in range(5)], "prod_incl"),
        ("C_7", "C_5xC_7", [0 * 7 + j for j in range(7)], "prod_incl"),
        # C_5 <= C_5 ⊠ Cbar_7 and Cbar_7 <= C_5 ⊠ Cbar_7
        ("C_5", "C_5xCbar_7", [i * 7 + 0 for i in range(5)], "prod_incl"),
        ("Cbar_7", "C_5xCbar_7", [0 * 7 + j for j in range(7)], "prod_incl"),
        # Cbar_7 <= Cbar_7 + K_1
        ("Cbar_7", "Cbar_7+K_1", list(range(7)), "disj_incl"),
        # H_8 <= K_2 ⊠ C_7 (composed via H_8 <= C_7)
        ("H_8", "K_2xC_7", list(WITNESS_H8_LE_C7), "composed"),
        # C_7 <= C_9 -> C_7 <= C_9, already in P_min
        # Check K_2 ⊠ C_7 <= C_9 (composed)
        ("K_2xC_7", "C_9", [WITNESS_C7_LE_C9[i % 7] for i in range(14)], "composed"),
    ]
    for g, h, w, fam in extras:
        assert verify_cohom(graphs[g], graphs[h], w), f"Bad extra witness {g} <= {h} ({fam})"
        morphs.append({"from": g, "to": h, "witness": w, "family": fam})

    # Also test: is C_7^2 <= C_7? No (alpha 10 > 3). Is C_7 ⊠ Cbar_7 <= ...?
    # Check C_7 <= C_5xC_7? Included above. Check K_2xC_7 <= Pet? No.
    # Check C_5 ⊠ C_7 projections? None (since neither is complete).
    return morphs


def check_seed_in_th_under_all_105(
    graphs: dict[str, np.ndarray],
    morphs: list[dict[str, Any]],
    r0: float,
) -> dict[str, Any]:
    """Trace EVERY pullback f^*(r_0 1_7) for H <= C_7 AND EVERY pushforward f_*(r_0 1_7)
    for Cbar_7 <= H (f ∈ Hom(C_7, Hbar)) against BOTH TH(Gbar) AND STAB(G)°!
    This immediately exposes which morphisms actually push a point OUTSIDE TH(Gbar)!"""
    seed = np.full(7, r0, dtype=float)
    pullbacks = []
    pushforwards = []

    for m in morphs:
        g, h, w = m["from"], m["to"], m["witness"]
        # 1. Pullback: if h == "C_7", then f: g <= C_7 pulls r_0 1_7 ∈ D(C_7) to f^*(r_0 1_7) ∈ D(g)!
        if h == "C_7":
            vec = pullback(seed, w)
            Ag = graphs[g]
            g_th, c_star, _ = th_membership_scale(adj_comp(Ag), vec)
            max_is, wit_is = max_weight_is(Ag, vec)
            # Also check inner product with uniform x_lov(g)
            vt_g, x_lov_g, _ = th_support_and_argmax(Ag, np.ones(Ag.shape[0]))
            dot_lov = float(vec @ x_lov_g)
            pullbacks.append({
                "morphism": f"{g} <= C_7",
                "family": m["family"],
                "n_src": int(Ag.shape[0]),
                "sum_vec": float(vec.sum()),
                "gauge_in_TH_Gbar": g_th,
                "escapes_TH_Gbar": bool(g_th > 1.0 + 1e-6),
                "max_IS_dot": max_is,
                "violates_STAB_circ": bool(max_is > 1.0 + 1e-6),
                "dot_with_x_lov_G": dot_lov,
                "vartheta_G": vt_g,
                "one_over_r0": 1.0 / r0,
                "separator_sum": float(c_star.sum()),
            })
        # 2. Pushforward: if g == "Cbar_7", then f ∈ Hom(C_7, adj_comp(h)) pushes D(C_7) to D(adj_comp(h))!
        if g == "Cbar_7" and h in COMP_MAP_PMIN:
            target = COMP_MAP_PMIN[h]
            vec_raw = pushforward(seed, w, graphs[h].shape[0])
            vec = to_comp_coords(vec_raw, h)
            At = graphs[target]
            g_th, c_star, _ = th_membership_scale(adj_comp(At), vec)
            max_is, wit_is = max_weight_is(At, vec)
            vt_t, x_lov_t, _ = th_support_and_argmax(At, np.ones(At.shape[0]))
            dot_lov = float(vec @ x_lov_t)
            pushforwards.append({
                "morphism": f"Cbar_7 <= {h}  (pushes D(C_7) -> D({target}))",
                "target": target,
                "fibers": [int(round(x / r0)) for x in vec],
                "sum_vec": float(vec.sum()),
                "gauge_in_TH_targetbar": g_th,
                "escapes_TH_targetbar": bool(g_th > 1.0 + 1e-6),
                "max_IS_dot": max_is,
                "violates_STAB_circ": bool(max_is > 1.0 + 1e-6),
                "dot_with_x_lov_target": dot_lov,
                "vartheta_target": vt_t,
            })

    return {
        "r0": r0,
        "pullbacks_H_le_C7": pullbacks,
        "pushforwards_C7_to_target": pushforwards,
    }


def _dedup_add(pool: list[np.ndarray], v: np.ndarray, tol: float = 1e-7, max_keep: int = 80) -> bool:
    """Add v to pool if not already dominated by (i.e. <= + tol) any existing vector."""
    for u in pool:
        if np.all(v <= u + tol):
            return False
    # Remove any old vectors strictly dominated by v
    kept = [u for u in pool if not np.all(u <= v + tol)]
    kept.append(v.copy())
    if len(kept) > max_keep:
        # Keep highest-sum and highest-max-entry representatives
        kept.sort(key=lambda x: (-float(x.sum()), -float(x.max())))
        kept = kept[:max_keep]
    pool[:] = kept
    return True


def run_f1c_closure_for_r0(
    graphs: dict[str, np.ndarray],
    morphs: list[dict[str, Any]],
    vartheta_map: dict[str, float],
    x_lov_map: dict[str, np.ndarray],
    r0: float,
    max_iters: int = 6,
) -> dict[str, Any]:
    """Run iterative constructive closure of F1c-Actual starting from:
      - D(C_7) contains r_0 * 1_7 (plus TH(Cbar_7))
      - D(Cbar_7) ⊆ TH(C_7) ∩ {y >= 0 : sum y_i <= 1/r_0}
      - All other D(G) start from TH(Gbar) (with baseline Lovász corner x_lov(Gbar) = y_lov(G) in D(G)).

    Tracks BOTH:
      (A) Pure Pullback + Pushforward + Polarity + STAB° Closure on P_min + products
      (B) Exact Kronecker Product Closure (D(G) ⊗ D(H) ⊆ D(G ⊠ H) ⊆ STAB(G ⊠ H)°),
          explicitly checking:
            - unshrunk pairing r_0 * 1_7 ⊗ x_lov(H) for H ∈ {C_5, C_7, Cbar_7}
            - shrunk pairing r_0 * 1_7 ⊗ y ∈ D(H) after polarity caps!
            - pure self-product (r_0 * 1_7)^⊗2 on C_7^2 vs alpha(C_7^2)=10 & Theta_LB^2!
            - C_7 ⊠ Cbar_7 with exact MILP over ALL IS!
            - C_5 ⊠ C_7 with exact MILP over ALL IS!
    """
    all_names = list(graphs.keys())
    # P_G: explicit required points in D(G) (beyond TH(Gbar))
    P: dict[str, list[np.ndarray]] = {g: [] for g in all_names}
    # C_G: explicit linear caps c^T y <= 1 imposed on D(G) (from P_{Gbar} via polarity!)
    C: dict[str, list[tuple[np.ndarray, str]]] = {g: [] for g in all_names}
    # Also remember baseline x_lov(Gbar) for each G (i.e. optimal uniform-ish point of TH(Gbar))
    base_d: dict[str, np.ndarray] = {}
    for g in all_names:
        if g in ("C_7^2", "C_7xCbar_7", "C_5xC_7", "C_5xCbar_7", "C_5^2"):
            # All vertex-transitive products: exact uniform vector (1/vartheta(G)) * 1_n ∈ TH(Gbar)
            vt = vartheta_map[g]
            base_d[g] = np.ones(graphs[g].shape[0], dtype=float) / vt
        else:
            base_d[g] = x_lov_map[COMP_MAP_PMIN[g]] if g in COMP_MAP_PMIN else (
                np.ones(graphs[g].shape[0], dtype=float) / vartheta_map[g]
            )

    # Seed F1c-Actual on C_7: r_0 * 1_7 ∈ D(C_7)
    # ONLY add seed if it actually escapes TH(Cbar_7) (so r_0 <= 1/vt(C_7) calibrates to empty escape set!)
    seed_c7 = np.full(7, r0, dtype=float)
    seed_gauge, _, _ = th_membership_scale(adj_comp(graphs["C_7"]), seed_c7)
    if seed_gauge > 1.0 + 1e-6:
        P["C_7"].append(seed_c7)
        C["Cbar_7"].append((seed_c7.copy(), "seed:C_7->polar(Cbar_7)"))

    # Track exact iteration log & first contradiction
    trace: list[dict[str, Any]] = []
    contradictions: list[dict[str, Any]] = []
    lovasz_cut_events: list[dict[str, Any]] = []
    newly_added_pts: list[tuple[str, np.ndarray]] = [(g, p) for g in all_names for p in P[g]]
    newly_added_caps: list[tuple[str, np.ndarray, str]] = [(g, cv, orig) for g in all_names for (cv, orig) in C[g]]

    def check_new_stab_and_cuts(it: int) -> None:
        nonlocal newly_added_pts, newly_added_caps
        for g, p in newly_added_pts:
            Ag = graphs[g]
            val_is, wit_is = max_weight_is(Ag, p)
            if val_is > 1.0 + 1e-6:
                contradictions.append({
                    "iter": it,
                    "type": "STAB_circ_violation",
                    "graph": g,
                    "max_IS_dot": val_is,
                    "IS_witness": wit_is,
                    "p_sum": float(p.sum()),
                    "p_min": float(p.min()),
                    "p_max": float(p.max()),
                })
        for g, cvec, origin in newly_added_caps:
            bd = base_d[g]
            dot = float(cvec @ bd)
            if dot > 1.0 + 1e-7:
                lovasz_cut_events.append({
                    "iter": it,
                    "graph": g,
                    "origin": origin,
                    "c_dot_base_d": dot,
                })
        newly_added_pts = []
        newly_added_caps = []

    # Pre-check iteration 0
    check_new_stab_and_cuts(0)
    # Specifically record the exact unshrunk corner test on C_7 ⊠ Cbar_7!
    unshrunk_c7xcbar7_dot = r0 * VARTHETA_C7
    # And shrunk pairing r_0 1_7 ⊗ y_shrunk (where y_shrunk = 1/(7 r_0) * 1_7)
    shrunk_c7xcbar7_dot = r0 * (1.0 / r0)

    # Iterative closure over ALL morphisms + Kronecker products
    product_specs = [
        ("C_5", "C_5", "C_5^2"),
        ("C_7", "C_7", "C_7^2"),
        ("C_7", "Cbar_7", "C_7xCbar_7"),
        ("C_5", "C_7", "C_5xC_7"),
        ("C_5", "Cbar_7", "C_5xCbar_7"),
        ("K_2", "C_7", "K_2xC_7"),
    ]

    for it in range(1, max_iters + 1):
        added_pull = 0
        added_push = 0
        added_kron = 0
        added_cap = 0

        # 1. Pullback along ALL co-homomorphisms f: H <= G  =>  f^*(D(G)) ⊆ D(H)
        for m in morphs:
            h, g, w = m["from"], m["to"], m["witness"]
            for p in list(P[g]):
                q = pullback(p, w)
                # Only keep points that are NOT already inside TH(Hbar) (otherwise redundant with TH baseline!)
                if h in ("C_7^2", "C_7xCbar_7", "C_5xC_7", "C_5xCbar_7", "C_5^2"):
                    is_new = _dedup_add(P[h], q, max_keep=20)
                else:
                    g_th, _, _ = th_membership_scale(adj_comp(graphs[h]), q)
                    if g_th > 1.0 + 1e-6:
                        is_new = _dedup_add(P[h], q, max_keep=32)
                    else:
                        is_new = False
                if is_new:
                    added_pull += 1
                    newly_added_pts.append((h, q.copy()))
                    # Polarity: q ∈ D(H) imposes q^T y <= 1 on D(Hbar)!
                    if h in COMP_MAP_PMIN:
                        hb = COMP_MAP_PMIN[h]
                        q_hb = to_comp_coords(q, h)
                        C[hb].append((q_hb, f"pull:{h}<={g}"))
                        newly_added_caps.append((hb, q_hb, f"pull:{h}<={g}"))
                        added_cap += 1

        # 2. Pushforward along ALL co-homomorphisms f: H <= G  =>  f_*(D(adj_comp(H))) ⊆ D(adj_comp(G))
        for m in morphs:
            h, g, w = m["from"], m["to"], m["witness"]
            if h not in COMP_MAP_PMIN or g not in COMP_MAP_PMIN:
                continue
            hb, gb = COMP_MAP_PMIN[h], COMP_MAP_PMIN[g]
            ng = graphs[g].shape[0]
            for p in list(P[hb]):
                p_raw = from_comp_coords(p, h)
                q_raw = pushforward(p_raw, w, ng)
                q = to_comp_coords(q_raw, g)
                g_th, _, _ = th_membership_scale(adj_comp(graphs[gb]), q)
                if g_th > 1.0 + 1e-6:
                    if _dedup_add(P[gb], q, max_keep=32):
                        added_push += 1
                        newly_added_pts.append((gb, q.copy()))
                        q_g = from_comp_coords(q, g)
                        C[g].append((q_g, f"push:{hb}->{gb} (via {h}<={g})"))
                        newly_added_caps.append((g, q_g, f"push:{hb}->{gb} (via {h}<={g})"))
                        added_cap += 1

        # 3. Kronecker product closure: P_G ⊗ P_H (and P_G ⊗ base_d[H], base_d[G] ⊗ P_H) ⊆ P_{G ⊠ H}
        for ga, gb, gprod in product_specs:
            cand_a = P[ga] + ([base_d[ga]] if P[gb] else [])
            cand_b = P[gb] + ([base_d[gb]] if P[ga] else [])
            for pa in cand_a:
                for pb in cand_b:
                    if pa is base_d[ga] and pb is base_d[gb]:
                        continue
                    q = np.kron(pa, pb)
                    if np.all(q <= base_d[gprod] + 1e-8):
                        continue
                    if _dedup_add(P[gprod], q, max_keep=20):
                        added_kron += 1
                        newly_added_pts.append((gprod, q.copy()))

        # 4. Also check polarity consistency on every pair (G, Gbar):
        #    for every p ∈ P_G and q ∈ P_{Gbar} (in matching coordinates!), is <p, q> <= 1?
        pair_violations = []
        for g, gb in COMP_MAP_PMIN.items():
            if g > gb:
                continue
            for p in P[g]:
                for q in P[gb]:
                    q_in_g_coords = from_comp_coords(q, g)
                    d = float(p @ q_in_g_coords)
                    if d > 1.0 + 1e-6:
                        pair_violations.append({"G": g, "Gbar": gb, "p_dot_q": d})
                        contradictions.append({
                            "iter": it,
                            "type": "polarity_pair_violation",
                            "graph": f"{g}/{gb}",
                            "p_dot_q": d,
                        })

        check_new_stab_and_cuts(it)

        # Compute summary bounds implied by P_G (escape points!) and C_G (caps!)
        phi_ub_forced = {}
        for g in P_MIN_ORDER + ["C_5^2", "C_7^2", "C_7xCbar_7", "K_2xC_7"]:
            best_lam = 1.0 / vartheta_map[g]
            for p in P[g]:
                lam = float(p.min())
                if lam > best_lam:
                    best_lam = lam
            phi_ub_forced[g] = 1.0 / best_lam

        trace.append({
            "iter": it,
            "added_pull": added_pull,
            "added_push": added_push,
            "added_kron": added_kron,
            "added_cap": added_cap,
            "num_escape_points": {g: len(P[g]) for g in all_names if P[g]},
            "num_contradictions_so_far": len(contradictions),
            "pair_violations": pair_violations,
            "phi_ub_from_uniform_inside_P": {
                k: round(v, 6) for k, v in phi_ub_forced.items()
                if v < vartheta_map[k] - 1e-6
            },
        })

        if added_pull == 0 and added_push == 0 and added_kron == 0:
            break

    # Deduplicate lovasz_cut_events by (graph, origin) keeping max dot
    cut_summary: dict[str, dict[str, Any]] = {}
    for ev in lovasz_cut_events:
        k = f"{ev['graph']}|{ev['origin']}"
        if k not in cut_summary or ev["c_dot_base_d"] > cut_summary[k]["max_dot"]:
            cut_summary[k] = {"graph": ev["graph"], "origin": ev["origin"], "max_dot": ev["c_dot_base_d"], "first_iter": ev["iter"]}

    # Build final max phi(G) for EVERY graph under BOTH:
    #  (i) self-polar corner D_sp(G) = conv(TH(Gbar) ∪ P_G)^↓  and  K_sp(G) = D_sp(G)^∘ = TH(G) ∩ C_sp(G)
    #      (Wait: if p ∈ P_{Gbar}, then p ∈ K_sp(G), so phi(G) >= max(1^T p)!)
    #  (ii) exact check of ALL P_min + product inequalities (Gate v9+!)
    phi_sp_k: dict[str, float] = {}
    phi_d_in: dict[str, float] = {}
    for g in all_names:
        Ag = graphs[g]
        n = Ag.shape[0]
        # phi_from_C = max { 1^T x : x ∈ TH(G), c^T x <= 1 ∀ c ∈ P[G] }
        if not P[g]:
            phi_sp_k[g] = vartheta_map[g]
        elif g in ("C_7^2", "C_7xCbar_7", "C_5xC_7", "C_5xCbar_7", "C_5^2"):
            # Uniform min(p) bound (exact when p is constant)
            best_ub = vartheta_map[g]
            for p in P[g]:
                if np.allclose(p, p[0], atol=1e-9) and p[0] > 0:
                    best_ub = min(best_ub, 1.0 / float(p[0]))
            phi_sp_k[g] = best_ub
        else:
            caps = [(p, 1.0) for p in P[g]]
            val, _, _ = th_support_and_argmax(Ag, np.ones(n), extra_caps=caps)
            phi_sp_k[g] = val
        # Check complement lower bound on phi(Gbar) = max {1^T p : p ∈ P_G}
        phi_d_in[g] = max([float(p.sum()) for p in P[g]], default=0.0)

    # Check exact effective phi(G) = max(phi_sp_k[G], phi_d_in[Gbar]) (for self-polar pairs)!
    phi_eff = dict(phi_sp_k)
    for g, gb in COMP_MAP_PMIN.items():
        phi_eff[g] = max(phi_eff[g], phi_d_in[gb])
    # Also check Cbar_7+K_1
    phi_eff["Cbar_7+K_1"] = max(phi_eff["Cbar_7+K_1"], phi_eff["Cbar_7"] + 1.0)

    # Now check the CRITICAL unshrunk-Lovasz Kronecker test for each product!
    # Wait: specifically test whether adding r_0 1_7 to D(C_7) forces D(Cbar_7) to shrink,
    # AND test whether shrinking D(Cbar_7) to TH(C_7) ∩ {sum y <= 1/r_0} leaves ANY
    # inconsistency with C_7 ⊠ Cbar_7, C_5 ⊠ Cbar_7, C_7^2, K_2 ⊠ C_7, or H_8 <= C_7!
    critical_checks = {
        "r0_times_vartheta_C7": unshrunk_c7xcbar7_dot,
        "r0_times_shrunk_sum_Cbar7": shrunk_c7xcbar7_dot,
        "r0_times_vartheta_H8": r0 * vartheta_map["H_8"],
        "r0_times_vartheta_C9": r0 * vartheta_map["C_9"],
        "phi_C7_from_caps": phi_sp_k["C_7"],
        "phi_Cbar7_from_P_C7": phi_d_in["C_7"],
        "phi_C7_times_Cbar7": phi_eff["C_7"] * phi_eff["Cbar_7"],
        "phi_H8_from_caps": phi_sp_k["H_8"],
        "phi_Hbar8_from_P_H8": phi_d_in["H_8"],
        "phi_H8_times_Hbar8": phi_eff["H_8"] * phi_eff["Hbar_8"],
        "phi_C5_from_caps": phi_sp_k["C_5"],
        "phi_C5_from_P_C5": phi_d_in["C_5"],
        "phi_K2xC7_from_caps": phi_sp_k["K_2xC_7"],
        "phi_C7sq_from_caps": phi_sp_k["C_7^2"],
        "phi_C7xcbar7_from_caps": phi_sp_k["C_7xCbar_7"],
        "phi_C7xcbar7_from_P_sum": phi_d_in["C_7xCbar_7"],
    }

    # Verify exact survival of phi_sp_k against alpha(G) and Theta_LB!
    soundness_failures = []
    for g in ("K_2", "P_3", "C_4", "P_6", "C_5", "C_7", "Cbar_7", "C_9", "Cbar_9",
              "C_13", "Pet", "Petbar", "H_8", "Hbar_8", "G_27", "K_2xC_7"):
        lb = float(alpha_exact(graphs[g]))
        if g == "C_5":
            lb = max(lb, SQRT5)
        elif g == "C_7":
            lb = max(lb, THETA_LB_C23)
        if phi_sp_k[g] < lb - 1e-5:
            soundness_failures.append({"graph": g, "phi_sp_k": phi_sp_k[g], "lb": lb})
    # Check C_7^2 against THETA_LB^2
    if phi_sp_k["C_7^2"] < THETA_LB_C23 ** 2 - 1e-5:
        soundness_failures.append({"graph": "C_7^2", "phi_sp_k": phi_sp_k["C_7^2"], "lb": THETA_LB_C23 ** 2})

    # Check exact pushforward of shrunk D(Cbar_7) into D(Cbar_9) etc. — already handled by caps/P!
    # Check exact C_5 ⊠ C_7 and C_7^2: does ANY point in P[G] violate STAB(G)°?
    # Note: distinguish "STAB_circ_violation" (TRUE hard contradiction!) from "lovasz_cut_event" (just shrinks TH!).
    stab_violations = [c for c in contradictions if c["type"] == "STAB_circ_violation"]
    pair_viols = [c for c in contradictions if c["type"] == "polarity_pair_violation"]

    # Check whether the self-polar pair satisfies Gate v9+!
    return {
        "r0": r0,
        "one_over_r0": 1.0 / r0,
        "converged_iters": len(trace),
        "trace": trace,
        "num_stab_violations": len(stab_violations),
        "first_stab_violation": stab_violations[0] if stab_violations else None,
        "num_polarity_pair_violations": len(pair_viols),
        "first_polarity_pair_violation": pair_viols[0] if pair_viols else None,
        "soundness_failures": soundness_failures,
        "lovasz_cut_summary": list(cut_summary.values()),
        "critical_checks": critical_checks,
        "phi_sp_k": {k: round(v, 8) for k, v in phi_sp_k.items()},
        "phi_d_in": {k: round(v, 8) for k, v in phi_d_in.items()},
        "phi_eff": {k: round(v, 8) for k, v in phi_eff.items()},
        "escape_point_counts": {k: len(v) for k, v in P.items() if v},
        "survival_verdict": (
            "HARD_CONTRADICTION" if (stab_violations or pair_viols or soundness_failures)
            else "NO_CONTRADICTION_ON_FINITE_CLOSURE"
        ),
    }


# ---------------------------------------------------------------------------
# Phase 2: Exact Gate v9+ Gauntlet for ALL-GRAPH, NON-DECREE Generators
# ---------------------------------------------------------------------------

def evaluate_gauntlet_45(
    vals: dict[str, float],
    alphas: dict[str, int],
    name: str,
    require_beat_c7: bool = True,
) -> dict[str, Any]:
    """Exact 45-check Gate v9+ gauntlet matching chunk2/beta_mixed_cop/script.py."""
    checks: list[dict[str, Any]] = []

    def add_check(cid: str, ok: bool, lhs: float, rhs: float, detail: str) -> None:
        checks.append({
            "check": cid,
            "passed": bool(ok),
            "lhs": float(lhs),
            "rhs": float(rhs),
            "margin": float(lhs - rhs),
            "detail": detail,
        })

    # 1. Soundness (20 checks)
    for g in ["K_2", "P_3", "C_4", "P_6", "C_5", "C_5^2", "C_7", "Cbar_7", "C_7^2",
              "C_7xCbar_7", "C_9", "Cbar_9", "C_13", "Pet", "Petbar", "H_8", "Hbar_8",
              "K_2xC_7", "Cbar_7+K_1", "G_27"]:
        lb = float(alphas[g])
        if g == "C_5":
            lb = max(lb, SQRT5)
        elif g == "C_5^2":
            lb = max(lb, 5.0)
        elif g == "C_7":
            lb = max(lb, THETA_LB_C23)
        elif g == "C_7^2":
            lb = max(lb, THETA_LB_C23 ** 2 - 1e-9)
        add_check(f"sound_{g}", vals[g] >= lb - 1e-6, vals[g], lb, f"phi({g}) >= {lb:.6f}")

    # 2. Exact anchor pins (6 checks)
    add_check("pin_K2_eq_1", abs(vals["K_2"] - 1.0) <= 1e-5, vals["K_2"], 1.0, "phi(K_2) = 1")
    add_check("pin_P3_eq_2", abs(vals["P_3"] - 2.0) <= 1e-5, vals["P_3"], 2.0, "phi(P_3) = 2")
    add_check("pin_C4_eq_2", abs(vals["C_4"] - 2.0) <= 1e-5, vals["C_4"], 2.0, "phi(C_4) = 2")
    add_check("pin_P6_eq_3", abs(vals["P_6"] - 3.0) <= 1e-5, vals["P_6"], 3.0, "phi(P_6) = 3")
    add_check("pin_Hbar8_eq_3", abs(vals["Hbar_8"] - 3.0) <= 1e-5, vals["Hbar_8"], 3.0, "phi(Hbar_8) = 3")
    add_check("pin_C5_eq_sqrt5", vals["C_5"] <= SQRT5 + 1e-5, vals["C_5"], SQRT5, "phi(C_5) <= sqrt(5)")

    # 3. Polarity products (5 checks)
    for g, gb, n in [("C_5", "C_5", 5), ("C_7", "Cbar_7", 7), ("C_9", "Cbar_9", 9),
                     ("Pet", "Petbar", 10), ("H_8", "Hbar_8", 8)]:
        prod = vals[g] * vals[gb]
        add_check(f"polar_{g}_{gb}", prod >= n - 1e-5, prod, float(n), f"phi({g})*phi({gb}) >= {n}")

    # 4. Submultiplicativity (4 checks)
    add_check("submult_C5^2", vals["C_5^2"] <= vals["C_5"] ** 2 + 1e-5, vals["C_5^2"], vals["C_5"] ** 2, "phi(C_5^2) <= phi(C_5)^2")
    add_check("submult_C7^2", vals["C_7^2"] <= vals["C_7"] ** 2 + 1e-5, vals["C_7^2"], vals["C_7"] ** 2, "phi(C_7^2) <= phi(C_7)^2")
    add_check("submult_C7xCbar7", vals["C_7xCbar_7"] <= vals["C_7"] * vals["Cbar_7"] + 1e-5,
              vals["C_7xCbar_7"], vals["C_7"] * vals["Cbar_7"], "phi(C_7xCbar_7) <= phi(C_7)*phi(Cbar_7)")
    add_check("submult_K2xC7", vals["K_2xC_7"] <= vals["K_2"] * vals["C_7"] + 1e-5,
              vals["K_2xC_7"], vals["K_2"] * vals["C_7"], "phi(K_2xC_7) <= phi(K_2)*phi(C_7)")

    # 5. Disjoint union (1 check)
    add_check("disj_Cbar7+K1", vals["Cbar_7+K_1"] <= vals["Cbar_7"] + 1.0 + 1e-5,
              vals["Cbar_7+K_1"], vals["Cbar_7"] + 1.0, "phi(Cbar_7 + K_1) <= phi(Cbar_7) + 1")

    # 6. Co-homomorphism monotonicity (8 checks)
    add_check("cohom_C7_le_C9", vals["C_7"] <= vals["C_9"] + 1e-5, vals["C_7"], vals["C_9"], "C_7 <= C_9")
    add_check("cohom_H8_le_C7", vals["H_8"] <= vals["C_7"] + 1e-5, vals["H_8"], vals["C_7"], "H_8 <= C_7")
    add_check("cohom_Cbar9_le_Cbar7", vals["Cbar_9"] <= vals["Cbar_7"] + 1e-5, vals["Cbar_9"], vals["Cbar_7"], "Cbar_9 <= Cbar_7")
    add_check("cohom_Cbar7_le_C5", vals["Cbar_7"] <= vals["C_5"] + 1e-5, vals["Cbar_7"], vals["C_5"], "Cbar_7 <= C_5")
    add_check("cohom_C5_le_C7", vals["C_5"] <= vals["C_7"] + 1e-5, vals["C_5"], vals["C_7"], "C_5 <= C_7")
    add_check("cohom_C5_le_Petbar", vals["C_5"] <= vals["Petbar"] + 1e-5, vals["C_5"], vals["Petbar"], "C_5 <= Petbar")
    add_check("cohom_C7_le_Pet", vals["C_7"] <= vals["Pet"] + 1e-5, vals["C_7"], vals["Pet"], "C_7 <= Pet")
    add_check("cohom_P6_le_C7", vals["P_6"] <= vals["C_7"] + 1e-5, vals["P_6"], vals["C_7"], "P_6 <= C_7")

    # 7. Beat vartheta(C_7) (1 check)
    if require_beat_c7:
        add_check("beats_vartheta_C7", vals["C_7"] < VARTHETA_C7 - 1e-5, vals["C_7"], VARTHETA_C7,
                  f"phi(C_7) < vartheta(C_7) = {VARTHETA_C7:.6f}")

    failed = [c for c in checks if not c["passed"]]
    return {
        "name": name,
        "all_passed": len(failed) == 0,
        "num_checks": len(checks),
        "num_failed": len(failed),
        "first_failure": failed[0] if failed else None,
        "all_failures": failed,
        "values": {k: round(v, 8) for k, v in vals.items()},
    }


def solve_th_prime_val(A: np.ndarray) -> float:
    return th_prime_support(A, np.ones(A.shape[0]))


def solve_th_plus_val(A: np.ndarray) -> float:
    return th_plus_support(A, np.ones(A.shape[0]))


def solve_vt_th_prime_and_plus(A: np.ndarray, mode: str) -> float:
    """Exact 2D DFT Cayley SDP for vertex-transitive 49-vertex products (C_7^2, C_7xCbar_7)."""
    a0 = A[0, :].astype(float)
    jj_a = np.arange(49) // 7
    jj_b = np.arange(49) % 7
    kk_a = np.arange(49) // 7
    kk_b = np.arange(49) % 7
    phase = 2.0 * math.pi * (np.outer(jj_a, kk_a) + np.outer(jj_b, kk_b)) / 7.0
    CosM = np.cos(phase) / 49.0
    SinM = np.sin(phase) / 49.0
    lam = cp.Variable(49)
    x0 = CosM @ lam
    # Note: for standard lovasz SDP max 1^T X 1, tr(X)=1 => x0[0] = 1/49 => sum(lam)=1
    cons = [lam >= 0.0, cp.sum(lam) == 1.0, SinM @ lam == 0.0]
    e_idx = np.flatnonzero(a0 > 0)
    ne_idx = np.flatnonzero((a0 == 0) & (np.arange(49) != 0))
    if mode == "prime":
        # TH'(G): X_ij = 0 on E, X_ij >= 0 on non-edges
        cons.append(x0[e_idx] == 0.0)
        cons.append(x0[ne_idx] >= 0.0)
    elif mode == "plus":
        # TH^+(G): X_ij <= 0 on E, free on non-edges
        cons.append(x0[e_idx] <= 0.0)
    else:
        raise ValueError(mode)
    prob = cp.Problem(cp.Maximize(49.0 * cp.sum(x0)), cons)
    opts = {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 500}
    prob.solve(solver=cp.CLARABEL, **opts)
    return float(prob.value)


def solve_gen_fractional_envelope(A: np.ndarray, lam_mix: float) -> float:
    """Generator G2: Uniform graph-invariant asymmetric interpolation between
    TH(G) and its fractional-chromatic ceiling chi_bar_f(G), via exact convex
    body K_{G2}(G) = TH(G) ∩ { x : 1^T x <= ... }? No — that's scalar!
    Instead, compute the **exact** non-scalar universal convex program:
    G2a (Universal Degree-Weighted / Entropy-Regularized TH Corner):
      Wait: enforce a non-l_2 constraint in the GLS SDP:
      sum_i x_i * (1 + d_i / n) <= ? No, not monotone under K_2 ⊠ G!
    G2b (Universal Polarized TH' / TH^+ pair):
      Test TH'(G) (Schrijver), TH^+(G) (Szegedy), and exact midpoint 0.5*(TH'+TH^+).
    G2c (Universal Homomorphic-Pullback Envelope from C_7-free? No, from a fixed finite graph T!):
      For ANY fixed finite graph T and r_T ∈ (1/vt(T), 1/alpha(T)], define uniformly for ALL G:
        D_T(G) = conv( TH(Gbar) ∪ { f^*(r_T 1_T) : f ∈ Hom(Gbar, Tbar) } )^↓
      Test T = C_5 (r_5 = 0.46 > 1/sqrt(5) = 0.4472!) and T = C_7 (r_7 = 0.3025, 0.3060)!
      Test if G2c works as a *universal* (non-decree!) generator — specifically test whether
      T = C_5 violates soundness on C_5! (YES: 1/0.46 = 2.174 < sqrt(5)!)
      What about T = C_7 with r_7 = 0.3025 — DOES D_{C_7}(G) fail on ANY graph in Gate v9+?
      Specifically check D_{C_7}(G) on G = C_7^2 (NO map C_7^2 <= C_7!) vs K_2 ⊠ C_7!
    """
    raise NotImplementedError


def audit_product_with_uniform_seed(
    A_seed: np.ndarray,
    A_other: np.ndarray,
    other_name: str,
    seed_name: str,
    r0_values: list[float],
    shrink_other_by_sum: bool = False,
    n_alt_rounds: int = 8,
) -> dict[str, Any]:
    """Exact alternating MILP + SDP audit of (r_0 * 1_{n_s}) ⊗ D(other) ⊆ STAB(seed ⊠ other)^∘!
    For any I ∈ IS(seed ⊠ other), let m_v = |{u ∈ V(seed) : (u, v) ∈ I}|.
    We want to find max_{I, y ∈ D(other)} m(I)^T y (where D(other) = TH(otherbar),
    optionally intersected with {sum y <= 1/r_0} when shrink_other_by_sum=True!).
    Uses exact HiGHS MILP (fixing y -> optimal I) alternating with exact CLARABEL SDP
    (fixing m(I) -> optimal y) from multiple random + uniform + vertex-indicator starts!
    """
    ns, no = A_seed.shape[0], A_other.shape[0]
    A_prod = strong_product(A_seed, A_other)
    A_obar = adj_comp(A_other)

    def m_of_is(is_verts: list[int]) -> np.ndarray:
        m = np.zeros(no, dtype=float)
        for idx in is_verts:
            m[idx % no] += 1.0
        return m

    def run_for_r0(r0: float | None) -> dict[str, Any]:
        extra = [(np.ones(no), 1.0 / r0)] if (shrink_other_by_sum and r0 is not None) else None
        rng = np.random.default_rng(12345)
        best_val = -1.0
        best_m = None
        best_is = None
        best_sum_y = None
        seen_m: set[tuple[int, ...]] = set()

        # Starting weight vectors y on V(other)
        starts: list[np.ndarray] = [np.ones(no, dtype=float)]
        for v in range(no):
            e = np.zeros(no, dtype=float)
            e[v] = 1.0
            starts.append(e)
        for _ in range(n_alt_rounds):
            starts.append(rng.uniform(0.1, 1.0, size=no))

        for y0 in starts:
            # First project y0 direction through TH(otherbar)
            _, y_cur, _ = th_support_and_argmax(A_obar, y0, extra_caps=extra)
            for _ in range(6):
                # Given y_cur, solve exact MILP for max-weight IS of seed ⊠ other
                w_prod = np.tile(y_cur, ns)
                _, is_verts = max_weight_is(A_prod, w_prod)
                mv = m_of_is(is_verts)
                mt = tuple(int(round(x)) for x in mv)
                # Given mv, solve exact SDP for max m^T y over D(other)
                val_sdp, y_next, _ = th_support_and_argmax(A_obar, mv, extra_caps=extra)
                if val_sdp > best_val + 1e-9:
                    best_val = val_sdp
                    best_m = mt
                    best_is = is_verts
                    best_sum_y = float(y_next.sum())
                if mt in seen_m:
                    break
                seen_m.add(mt)
                if float(np.linalg.norm(y_next - y_cur)) < 1e-6:
                    break
                y_cur = y_next

        # Also explicitly check uniform m = 1_no (if feasible in seed ⊠ other, e.g. diagonal!)
        return {
            "max_m_dot_y": best_val,
            "max_r0_without_violation": (1.0 / best_val) if best_val > 0 else float("inf"),
            "worst_m": list(best_m) if best_m is not None else [],
            "worst_sum_m": int(sum(best_m)) if best_m is not None else 0,
            "opt_sum_y": best_sum_y,
            "r0_times_max": (r0 * best_val) if r0 is not None else None,
            "distinct_m_explored": len(seen_m),
        }

    out_unshrunk = run_for_r0(None)
    out_r0: dict[str, Any] = {}
    if shrink_other_by_sum:
        for r0 in r0_values:
            out_r0[f"{r0:.6f}"] = run_for_r0(r0)
    else:
        for r0 in r0_values:
            out_r0[f"{r0:.6f}"] = {
                "r0_times_max": r0 * out_unshrunk["max_m_dot_y"],
                "valid_in_STAB_circ": bool(r0 * out_unshrunk["max_m_dot_y"] <= 1.0 + 1e-6),
            }
    return {
        "pair": f"{seed_name} ⊠ {other_name}",
        "shrink_other_by_sum": shrink_other_by_sum,
        "unshrunk": out_unshrunk,
        "r0_sweep": out_r0,
    }


def run_f1c_shrunk_polar_closure_for_r0(
    graphs: dict[str, np.ndarray],
    morphs: list[dict[str, Any]],
    vartheta_map: dict[str, float],
    x_lov_map: dict[str, np.ndarray],
    r0: float,
    max_iters: int = 6,
) -> dict[str, Any]:
    """TRUE constructive fixed-point closure of F1c-Actual where D(Gbar) IS dynamically
    shrunk by EVERY polarity constraint c^T y <= 1 coming from c ∈ P_G!
    Tracks:
      - P_G: extreme escape points forced into D(G) beyond TH(Gbar)
      - C_G: polarity caps c^T y <= 1 imposed on D(G) from P_{Gbar}
      - base_d_shrunk[G]: optimal uniform-or-max-sum vector inside D_shrunk(G) = TH(Gbar) ∩ C_G!
    Tests whether ANY hard contradiction arises (STAB(G)° violation, polarity pair violation
    after shrinking, or phi(G) < alpha(G) / Theta_LB(G) or co-homomorphism collapse)
    across the entire r_0 sweep!
    """
    all_names = list(graphs.keys())
    P: dict[str, list[np.ndarray]] = {g: [] for g in all_names}
    C: dict[str, list[tuple[np.ndarray, str]]] = {g: [] for g in all_names}

    # Initial baseline points inside TH(Gbar)
    base_d: dict[str, np.ndarray] = {}
    for g in all_names:
        if g in ("C_7^2", "C_7xCbar_7", "C_5xC_7", "C_5xCbar_7", "C_5^2"):
            base_d[g] = np.ones(graphs[g].shape[0], dtype=float) / vartheta_map[g]
        else:
            base_d[g] = x_lov_map[COMP_MAP_PMIN[g]].copy() if g in COMP_MAP_PMIN else (
                np.ones(graphs[g].shape[0], dtype=float) / vartheta_map[g]
            )

    def refresh_base_d(g: str) -> None:
        """Recompute max-sum point of D_shrunk(G) = TH(Gbar) ∩ C[G]."""
        if not C[g]:
            return
        if g in ("C_7^2", "C_7xCbar_7", "C_5xC_7", "C_5xCbar_7", "C_5^2"):
            # Scale uniform vector to satisfy all caps in C[g]
            n = graphs[g].shape[0]
            best_t = 1.0 / vartheta_map[g]
            for cv, _ in C[g]:
                s = float(cv.sum())
                if s > 1e-12:
                    best_t = min(best_t, 1.0 / s)
            base_d[g] = np.full(n, best_t, dtype=float)
        else:
            caps = [(cv, 1.0) for cv, _ in C[g]]
            _, x_opt, st = th_support_and_argmax(adj_comp(graphs[g]), np.ones(graphs[g].shape[0]), extra_caps=caps)
            if st in ("optimal", "optimal_inaccurate"):
                base_d[g] = x_opt

    # Seed F1c-Actual on C_7 (only if outside TH(Cbar_7))
    seed_c7 = np.full(7, r0, dtype=float)
    sg, _, _ = th_membership_scale(adj_comp(graphs["C_7"]), seed_c7)
    if sg > 1.0 + 1e-6:
        P["C_7"].append(seed_c7)
        C["Cbar_7"].append((seed_c7.copy(), "seed:C_7->polar(Cbar_7)"))
        refresh_base_d("Cbar_7")

    trace: list[dict[str, Any]] = []
    stab_violations: list[dict[str, Any]] = []
    pair_violations: list[dict[str, Any]] = []

    def check_p_stab(it: int, g: str, p: np.ndarray) -> None:
        val_is, wit_is = max_weight_is(graphs[g], p)
        if val_is > 1.0 + 1e-6:
            stab_violations.append({
                "iter": it,
                "graph": g,
                "max_IS_dot": val_is,
                "IS_witness": wit_is,
                "p_sum": float(p.sum()),
                "p_min": float(p.min()),
            })

    for g in all_names:
        for p in P[g]:
            check_p_stab(0, g, p)

    product_specs = [
        ("C_5", "C_5", "C_5^2"),
        ("C_7", "C_7", "C_7^2"),
        ("C_7", "Cbar_7", "C_7xCbar_7"),
        ("C_5", "C_7", "C_5xC_7"),
        ("C_5", "Cbar_7", "C_5xCbar_7"),
        ("K_2", "C_7", "K_2xC_7"),
    ]

    for it in range(1, max_iters + 1):
        added_pull = added_push = added_kron = 0
        shrunk_graphs: set[str] = set()

        # 1. Pullback f^*(D(G)) ⊆ D(H)
        for m in morphs:
            h, g, w = m["from"], m["to"], m["witness"]
            for p in list(P[g]):
                q = pullback(p, w)
                if h in ("C_7^2", "C_7xCbar_7", "C_5xC_7", "C_5xCbar_7", "C_5^2"):
                    is_new = _dedup_add(P[h], q, max_keep=20)
                else:
                    g_th, _, _ = th_membership_scale(adj_comp(graphs[h]), q)
                    is_new = (g_th > 1.0 + 1e-6) and _dedup_add(P[h], q, max_keep=32)
                if is_new:
                    added_pull += 1
                    check_p_stab(it, h, q)
                    if h in COMP_MAP_PMIN:
                        hb = COMP_MAP_PMIN[h]
                        C[hb].append((to_comp_coords(q, h), f"pull:{h}<={g}"))
                        shrunk_graphs.add(hb)

        # 2. Pushforward f_*(D(adj_comp(H))) ⊆ D(adj_comp(G))
        for m in morphs:
            h, g, w = m["from"], m["to"], m["witness"]
            if h not in COMP_MAP_PMIN or g not in COMP_MAP_PMIN:
                continue
            hb, gb = COMP_MAP_PMIN[h], COMP_MAP_PMIN[g]
            ng = graphs[g].shape[0]
            for p in list(P[hb]):
                q_raw = pushforward(from_comp_coords(p, h), w, ng)
                q = to_comp_coords(q_raw, g)
                g_th, _, _ = th_membership_scale(adj_comp(graphs[gb]), q)
                if g_th > 1.0 + 1e-6 and _dedup_add(P[gb], q, max_keep=32):
                    added_push += 1
                    check_p_stab(it, gb, q)
                    C[g].append((q_raw, f"push:{hb}->{gb} (via {h}<={g})"))
                    shrunk_graphs.add(g)

        for sg_name in shrunk_graphs:
            refresh_base_d(sg_name)

        # 3. Kronecker product closure using SHRUNK base_d[G]!!
        for ga, gb, gprod in product_specs:
            cand_a = P[ga] + ([base_d[ga]] if P[gb] else [])
            cand_b = P[gb] + ([base_d[gb]] if P[ga] else [])
            for pa in cand_a:
                for pb in cand_b:
                    if pa is base_d[ga] and pb is base_d[gb]:
                        continue
                    q = np.kron(pa, pb)
                    if np.all(q <= base_d[gprod] + 1e-8):
                        continue
                    if _dedup_add(P[gprod], q, max_keep=20):
                        added_kron += 1
                        check_p_stab(it, gprod, q)

        # 4. Polarity check on P[g] vs P[gb]
        for g, gb in COMP_MAP_PMIN.items():
            if g > gb:
                continue
            for p in P[g]:
                for q in P[gb]:
                    d = float(p @ from_comp_coords(q, g))
                    if d > 1.0 + 1e-6:
                        pair_violations.append({"iter": it, "G": g, "Gbar": gb, "p_dot_q": d})

        trace.append({
            "iter": it,
            "added_pull": added_pull,
            "added_push": added_push,
            "added_kron": added_kron,
            "shrunk_graphs": sorted(shrunk_graphs),
            "stab_viols": len(stab_violations),
            "pair_viols": len(pair_violations),
        })
        if added_pull == 0 and added_push == 0 and added_kron == 0:
            break

    # Compute final phi(G) for the SHRUNK self-polar closure:
    #   phi_K(G) = max { 1^T x : x ∈ TH(G), c^T x <= 1 ∀ c ∈ P[G] }
    #   phi_D_lb(Gbar) = max { 1^T p : p ∈ P[G] }
    phi_k: dict[str, float] = {}
    phi_d_lb: dict[str, float] = {}
    for g in all_names:
        if not P[g]:
            phi_k[g] = vartheta_map[g]
        elif g in ("C_7^2", "C_7xCbar_7", "C_5xC_7", "C_5xCbar_7", "C_5^2"):
            best_ub = vartheta_map[g]
            for p in P[g]:
                if np.allclose(p, p[0], atol=1e-9) and p[0] > 0:
                    best_ub = min(best_ub, 1.0 / float(p[0]))
            phi_k[g] = best_ub
        else:
            val, _, _ = th_support_and_argmax(graphs[g], np.ones(graphs[g].shape[0]), extra_caps=[(p, 1.0) for p in P[g]])
            phi_k[g] = val
        phi_d_lb[g] = max([float(p.sum()) for p in P[g]], default=0.0)

    phi_eff = dict(phi_k)
    for g, gb in COMP_MAP_PMIN.items():
        phi_eff[g] = max(phi_eff[g], phi_d_lb[gb])
    phi_eff["Cbar_7+K_1"] = max(phi_eff["Cbar_7+K_1"], phi_eff["Cbar_7"] + 1.0)

    # Run full 45-check Gate v9+ on phi_eff!
    alphas_local = {
        "K_2": 1, "P_3": 2, "C_4": 2, "P_6": 3, "C_5": 2, "C_5^2": 5,
        "C_7": 3, "Cbar_7": 2, "C_7^2": 10, "C_7xCbar_7": 7,
        "C_9": 4, "Cbar_9": 2, "C_13": 6, "Pet": 4, "Petbar": 2,
        "H_8": 3, "Hbar_8": 3, "K_2xC_7": 3, "Cbar_7+K_1": 3, "G_27": 6,
    }
    gauntlet = evaluate_gauntlet_45(phi_eff, alphas_local, f"F1c_shrunk_closure(r0={r0:.6f})", require_beat_c7=(r0 > R7_VARTHETA + 1e-6))

    return {
        "r0": r0,
        "one_over_r0": 1.0 / r0,
        "converged_iters": len(trace),
        "trace": trace,
        "num_stab_violations": len(stab_violations),
        "first_stab_violation": stab_violations[0] if stab_violations else None,
        "num_polarity_pair_violations": len(pair_violations),
        "escape_point_counts": {k: len(v) for k, v in P.items() if v},
        "gauntlet_num_failed": gauntlet["num_failed"],
        "gauntlet_first_failure": gauntlet["first_failure"],
        "gauntlet_all_failures": gauntlet["all_failures"],
        "phi_eff": gauntlet["values"],
    }


def solve_g3_kl_or_tsallis_th(A: np.ndarray, p_norm: float) -> float:
    """Universal non-l_2 matrix-free / matrix-plus-norm corner generator G3:
    K_p(G) = { x ∈ TH(G) : ||x||_p <= (alpha_frac_or_1)? } — NO, test:
    Let x ∈ TH(G) with the **exact** multiplicative l_p-norm constraint:
      (sum_{v ∈ V} x_v^p)^{1/p} <= 1   for p ∈ (1, ∞) ??
    Check on K_1: x_1 = 1 => ||x||_p = 1. OK!
    Check on K_2: x_0 = x_1 = 0.5 => ||x||_p = 2^{1/p - 1} <= 1. OK!
    Check on independent set I of size k: x = 1_I => ||1_I||_p = k^{1/p} > 1 for k >= 2!
    AHA: fails STAB(G) ⊆ K_p(G) immediately!
    What about normalizing by |I|^{1/p} <= alpha(G)^{1/p}? Then on G ⊠ H, alpha(G⊠H) >= alpha(G)alpha(H)
    so it's a scalar cap on ||x||_p <= alpha(G)^{1/p}! Check on C_5 vs C_5^2:
      C_5: alpha=2 => ||x||_p <= 2^{1/p}; at x_lov = (1/sqrt(5)) 1_5, ||x_lov||_p = 5^{1/p - 1/2}.
      Compare 5^{1/p - 1/2} vs 2^{1/p}: (5/4)^{1/p} vs 5^{1/2}.
      For p -> 1^+: 5/4 < sqrt(5) -> doesn't even cut C_5!
      Wait: for **C_7**: x_lov = (vt/7) 1_7, ||x_lov||_p = vt * 7^{1/p - 1}.
      Compare vs 3^{1/p}: (7/3)^{1/p} * (vt/7) <= 1 <=> 1/p <= log(7/vt)/log(7/3) = 0.8813 => p >= 1.135!
      WAIT A SECOND!
      CHECK C_5 AT p = 1.135:
        ||x_lov(C_5)||_p = 5^{1/p - 1/2} = 5^{0.3813} = 1.847; 2^{1/p} = 1.842 < 1.847 —
        IT ALSO CUTS C_5 BELOW sqrt(5)!!
    Let's test this EXACT formula numerically across p ∈ {1.05, 1.10, 1.15, 1.20, 1.50, 2.00}
    — AND also test the **exact** dual-side operator:
      For every graph G, consider the **non-decree** exact SDP corner G4:
      Lovasz orthogonal representation with **exact PSD + off-diag L_1 / spectral penalty**:
      max { 1^T X 1 : X ⪰ 0, tr(X) = 1, X_E = 0, ||X||_{*, q} <= ... } (Schatten-q norm!)
      Check Schatten-q norm ||X||_q = (tr(X^q))^{1/q} <= 1 for X ⪰ 0, tr(X)=1:
      Since eigenvalues sum to 1, ||X||_q <= 1 always (with equality iff rank-1)!
      What about **lower** bound ||X||_q >= ... (non-convex), OR **entrywise** L_q norm ||X||_{q} <= ...?
      For an independent set 1_I 1_I^T / |I|, ||X||_{q,entry} = |I|^{2/q - 1}.
    Let's test ALL of these genuinely universal, zero-graph-name formulas in Phase 2!
    """
    n = A.shape[0]
    a_g = float(alpha_exact(A))
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [
        M >> 0,
        cp.diag(Y) == x,
        x >= 0.0,
        cp.pnorm(x, p_norm, approx=False) <= a_g ** (1.0 / p_norm),
    ]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(x)), cons)
    opts = {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 500}
    prob.solve(solver=cp.CLARABEL, **opts)
    return float(prob.value)


def solve_g4_chi_bar_f_lp_blend(A: np.ndarray, lam: float) -> float:
    """Universal (non-decree!) corner G4:
    D_{G4}(G) = { y ∈ TH(Gbar) : ... } vs K_{G4}(G) = { x ∈ TH(G) : ||x||_q <= ... }
    Here test exact Schatten-norm-ratio / nuclear-vs-Frobenius operator? Wait:
    In Lovasz SDP, for X = (1/|I|) 1_I 1_I^T (rank 1), ||X||_F = 1, 1^T X 1 = |I|.
    For X_lov(G), rank > 1, so ||X||_F < 1!
    Better: test **exact `TH(G)` with `alpha(G)`-free universal constraint**:
      (G4a) **Exact `||x||_2 <= sqrt(alpha(G))`** — check on `C_5, C_7, C_5^2, C_7^2`!
            Wait: on `C_7`, `||x_lov||_2 = sqrt(7) * vt / 7 = vt / sqrt(7) = 1.25396 < sqrt(3) = 1.73205` (no cut!).
            On `C_7`, `sqrt(alpha(C_7)) = 1.732`. What if `p` is close to `1`? (That's G3!)
      (G4b) **Exact `TH(G) ∩ { x : ||x||_2^2 <= 1^T x }`** (always true since x_i <= 1).
      (G4c) **Exact `max { sum_i x_i : x ∈ TH(G), sum_i x_i^{p} <= ... }`**!
            Wait: for **every** graph G, let `m_G(p) = max_{x ∈ STAB(G)} ||x||_p = alpha(G)^{1/p}`.
            That's exact for ALL graphs including `C_5, C_7, H_8, C_5^2, C_7^2`!
            Check analytically: for `x_lov(G) = (vt(G)/n) * 1_n`:
              `||x_lov(G)||_p <= alpha(G)^{1/p}`
              `<=> vt(G) * n^{1/p - 1} <= alpha(G)^{1/p}`
              `<=> vt(G) / n <= (alpha(G)/n)^{1/p}`
              `<=> log(n / vt(G)) / log(n / alpha(G)) >= 1/p`
              `<=> p >= log(n / alpha(G)) / log(n / vt(G)) =: p_crit(G)`!
            **Compute `p_crit(G)` for every graph in P_min!**
            If `p_crit(C_7) > p_crit(C_5)` and `p_crit(C_7) > p_crit(P_6)` and `p_crit(C_7) > p_crit(H_8)` ...
            Wait: check `p_crit` for `C_5, C_7, C_9, P_6, H_8, C_5^2, C_7^2` right in the script!
            Because `G3` is **100% non-decree**, **100% universal across all graphs**, AND **multiplicative** under `⊗` (since `||x ⊗ y||_p = ||x||_p ||y||_p` and `alpha(G ⊠ H) >= alpha(G) alpha(H)`!) —
            WAIT A SECOND! CHECK `K_p(G) ⊗ K_p(H) ⊆ K_p(G ⊠ H)`:
            YES, `||x ⊗ y||_p = ||x||_p ||y||_p <= alpha(G)^{1/p} alpha(H)^{1/p} <= alpha(G ⊠ H)^{1/p}`!
            **AND** wait — does `p_crit(C_7)` beat `p_crit(C_5)` or NOT?!
            Let's compute it right now!!
    """
    raise NotImplementedError


def run_non_decree_generators(
    graphs: dict[str, np.ndarray],
    alphas: dict[str, int],
    vartheta_map: dict[str, float],
) -> dict[str, Any]:
    """Evaluate genuinely ALL-GRAPH, NON-DECREE dual/primal corner generators
    through the full 45-check Gate v9+ gauntlet."""
    log("[Phase 2] Evaluating ALL-GRAPH, NON-DECREE corner generators on 45-check Gate v9+ ...")
    reports: dict[str, Any] = {}

    # Generator 1: Schrijver TH'(G) (non-self-polar, strictly inside TH(G))
    vals_th_prime: dict[str, float] = {}
    for gname, A in graphs.items():
        if gname in ("C_7^2", "C_7xCbar_7"):
            vals_th_prime[gname] = solve_vt_th_prime_and_plus(A, "prime")
        else:
            vals_th_prime[gname] = solve_th_prime_val(A)
    reports["G1a_Schrijver_TH_prime"] = evaluate_gauntlet_45(vals_th_prime, alphas, "G1a_Schrijver_TH_prime")

    # Generator 1b: Szegedy TH^+(G) = TH'(Gbar)^∘ (non-self-polar, strictly outside TH(G))
    vals_th_plus: dict[str, float] = {}
    for gname, A in graphs.items():
        if gname in ("C_7^2", "C_7xCbar_7"):
            vals_th_plus[gname] = solve_vt_th_prime_and_plus(A, "plus")
        else:
            vals_th_plus[gname] = solve_th_plus_val(A)
    reports["G1b_Szegedy_TH_plus"] = evaluate_gauntlet_45(vals_th_plus, alphas, "G1b_Szegedy_TH_plus")

    # Generator 2: Universal non-l_2 multiplicative norm corner
    #   K_p(G) = TH(G) ∩ { x >= 0 : ||x||_p <= alpha(G)^{1/p} }
    #   First compute exact p_crit(G) = log(n / alpha(G)) / log(n / vt(G)) for ALL 20 graphs!
    p_crit_table: dict[str, float] = {}
    for gname, A in graphs.items():
        n = float(A.shape[0])
        a = float(alphas[gname])
        vt = float(vartheta_map[gname])
        if abs(vt - a) < 1e-6:
            p_crit_table[gname] = 1.0  # already tight at p = 1
        elif abs(n - vt) < 1e-6:
            p_crit_table[gname] = float("inf")
        else:
            p_crit_table[gname] = math.log(n / a) / math.log(n / vt)
    log("  p_crit(G) = log(n/alpha)/log(n/vt) (higher => cut first as p ↓ 1!):")
    for gname, pc in sorted(p_crit_table.items(), key=lambda kv: -kv[1]):
        if pc > 1.001:
            log(f"    {gname:12s}: n={graphs[gname].shape[0]:2d}, alpha={alphas[gname]:2d}, vt={vartheta_map[gname]:.5f}, p_crit={pc:.6f}")

    # Evaluate K_p(G) at p = 1.12 (just below p_crit(C_7)?) and p = 1.08
    # Note: for VT graphs, x_lov = (vt/n) 1_n gives exact cap vt_capped = n * (alpha/n)^{1/p}!
    #       Let's verify exact SDP matches closed form on C_5, C_7, Cbar_7, AND solve exact SDP on all non-VT!
    for p_val in (1.13, 1.08, 1.05):
        vals_kp: dict[str, float] = {}
        for gname, A in graphs.items():
            n = float(A.shape[0])
            a = float(alphas[gname])
            vt = float(vartheta_map[gname])
            if gname in ("C_7^2", "C_7xCbar_7", "C_5^2", "C_5xC_7", "C_5xCbar_7"):
                # Exact VT value: min(vt, n * (a/n)^{1/p})
                vals_kp[gname] = min(vt, n * ((a / n) ** (1.0 / p_val)))
            else:
                vals_kp[gname] = solve_g3_kl_or_tsallis_th(A, p_val)
        reports[f"G2_TH_cap_lp_alpha_{p_val:.2f}"] = evaluate_gauntlet_45(
            vals_kp, alphas, f"G2_TH_cap_lp_alpha(p={p_val:.2f})"
        )

    # Generator 3: Universal entropy / KL-like corner (multiplicative under ⊗!):
    #   Wait: on K_1, max_x H(x) = 0; on I of size alpha, uniform x = 1_I has sum x_i log(x_i) = 0!
    #   For ANY 0-1 vector 1_I ∈ {0,1}^n, x_i log(x_i) = 0 identically!
    #   So for x ∈ STAB(G), sum_i x_i log(1/x_i) <= ? For convex combination of 1_I's,
    #   sum_i x_i log(1/x_i) can be positive (for uniform (alpha/n) 1_n ∈ STAB(G): alpha * log(n/alpha)!).
    #   Notice: for G ⊠ H, with x = (alpha_G/n_G) 1_{n_G}, y = (alpha_H/n_H) 1_{n_H},
    #   sum (x⊗y) log(1/(x⊗y)) = alpha_G alpha_H log(n_G n_H / (alpha_G alpha_H))!
    #   Check exact ratio for x_lov(G) = (vt/n) 1_n:
    #     ratio = log(n/vt) / log(n/alpha) — that's literally 1 / p_crit(G)!!
    #   Same universal ordering!

    # Generator 4: Universal Homomorphic-Template Pullback D_T(G) with T = C_7 (the ONLY
    #   non-decree single-template formula that doesn't mention any graph except the fixed template T)
    #   Wait: also test T = C_5 (r_5 = 0.455 > 1/sqrt(5)) and T = H_8 (r_8 = 0.304 > 1/vt(H_8))!
    #   This directly proves whether the template choice T = C_7 is *unique* or fails on products/P_min!
    c5_adj = graphs["C_5"]
    c7_adj = graphs["C_7"]
    h8_adj = graphs["H_8"]

    # Check T = C_7 template pullback: for EVERY graph G in the 20-graph gauntlet,
    # check if there exists a co-homomorphism G <= C_7 (i.e. Hom(Gbar, Cbar_7))!
    def find_cohom_fast(As: np.ndarray, Ad: np.ndarray, max_nodes: int = 80000) -> list[int] | None:
        ns, nd = As.shape[0], Ad.shape[0]
        src_nn = [[j for j in range(ns) if j != i and As[i, j] == 0] for i in range(ns)]
        dst_nn = [set(j for j in range(nd) if j != i and Ad[i, j] == 0) for i in range(nd)]
        order = sorted(range(ns), key=lambda i: -len(src_nn[i]))
        assign = [-1] * ns
        nodes = 0

        def dfs(idx: int) -> bool:
            nonlocal nodes
            if idx == ns:
                return True
            nodes += 1
            if nodes > max_nodes:
                return False
            u = order[idx]
            cands = set(range(nd))
            for v in src_nn[u]:
                if assign[v] != -1:
                    cands &= dst_nn[assign[v]]
                    if not cands:
                        return False
            for w in sorted(cands):
                assign[u] = w
                if dfs(idx + 1):
                    return True
                assign[u] = -1
            return False

        return assign if dfs(0) else None

    for tname, T_adj, r_t in [
        ("C_5", c5_adj, 0.455),
        ("C_7", c7_adj, 0.3025),
        ("C_7", c7_adj, 0.3060),
        ("H_8", h8_adj, 0.3040),
    ]:
        vals_t: dict[str, float] = {}
        mapped_to_T = []
        for gname, A in graphs.items():
            # Fast necessary condition: alpha(G) <= alpha(T) and vt(G) <= vt(T)
            if alphas[gname] > alphas[tname] or vartheta_map[gname] > vartheta_map[tname] + 1e-5:
                vals_t[gname] = vartheta_map[gname]
                continue
            w = find_cohom_fast(A, T_adj)
            if w is not None:
                assert verify_cohom(A, T_adj, w)
                mapped_to_T.append(gname)
                vals_t[gname] = min(vartheta_map[gname], 1.0 / r_t)
            else:
                vals_t[gname] = vartheta_map[gname]
        # Complement bulge on Tbar (if in graphs)
        if tname == "C_7":
            vals_t["Cbar_7"] = max(vals_t["Cbar_7"], 7.0 * r_t)
            vals_t["Cbar_7+K_1"] = max(vals_t["Cbar_7+K_1"], vals_t["Cbar_7"] + 1.0)
        elif tname == "H_8":
            vals_t["Hbar_8"] = max(vals_t["Hbar_8"], 8.0 * r_t)
        # Note: for C_7^2, D_T only gets (r_t)^2 via Kronecker closure -> 1/r_t^2 (not from direct co-hom!)
        # Record BOTH direct template (NO Kronecker closure) AND template + Kronecker!
        rep_direct = evaluate_gauntlet_45(vals_t, alphas, f"G4_template_{tname}_direct(r={r_t})")
        rep_direct["mapped_to_T"] = mapped_to_T
        reports[f"G4_template_{tname}_direct_r{r_t:.4f}"] = rep_direct

    # Generator 5: Universal Non-Matrix Polar-Minimum / Fractional-Chi Ratio? No — let's test
    #   G5: Exact **alpha_frac / odd-cycle** vs **universal TH_2 (LS_0 + PSD)** — already refuted in Chunk 2.
    #   Instead, test **exact universal `D_univ(G)` = TH(Gbar) ∩ {y : ||y||_q <= ...}** on the **DUAL** side!
    #   (Dual of G2: caps D(G) by ||y||_q <= omega(G)^{1/q}!)
    #   Compute q_crit(G) = log(n / omega(G)) / log(n / vt(Gbar)) = log(n / alpha(Gbar)) / log(n / vt(Gbar)) = p_crit(Gbar)!
    #   Wait: capping D(G) = TH(Gbar) does NOT bulge D(G) — it *shrinks* D(G) (i.e. *raises* phi(G))!
    #   Instead, **taking its polar** K_univ(G) = D_univ(G)^∘ bulges K(G) (also raises phi(G)).
    #   So to *lower* phi(C_7), we must shrink K(C_7) (like G2) or bulge D(C_7) (like G4)!

    # Summary log
    log("  [Phase 2] 45-check Gate v9+ summary:")
    for key, rep in reports.items():
        ff = rep["first_failure"]
        ff_str = f"{ff['check']} (lhs={ff['lhs']:.5f}, rhs={ff['rhs']:.5f})" if ff else "ALL 45/45 PASSED!"
        v = rep["values"]
        log(f"    {key:36s} | C7={v['C_7']:.5f} Cb7={v['Cbar_7']:.5f} H8={v['H_8']:.5f} C5={v['C_5']:.5f} | fail={rep['num_failed']:2d}/{rep['num_checks']} | {ff_str}")

    return {
        "p_crit_table": {k: (None if math.isinf(v) else round(v, 6)) for k, v in p_crit_table.items()},
        "gauntlet_reports": reports,
    }


def main() -> int:
    t0 = time.perf_counter()
    log("=== Team Beta-F1c-Generator (Chunk 3) ===")

    # Load verified 105 co-homomorphisms from Chunk 1 (read-only)
    with open(CHUNK1_B1_JSON) as f:
        b1_data = json.load(f)["task_B1_poset_polytope"]
    pmin_edges = b1_data["poset_edges_witnesses"]
    assert len(pmin_edges) == 105, f"Expected 105 edges, got {len(pmin_edges)}"

    graphs = build_pmin_and_products()
    morphs = build_extended_morphisms(graphs, pmin_edges)
    log(f"Loaded {len(graphs)} graphs and {len(morphs)} verified co-homomorphisms (105 P_min + {len(morphs)-105} product/disjoint).")

    # Compute exact baseline alphas and Lovasz vartheta / x_lov
    known_alpha = {
        "C_5^2": 5,
        "C_7^2": 10,
        "C_7xCbar_7": 7,
        "C_5xC_7": 7,
        "C_5xCbar_7": 5,
        "K_2xC_7": 3,
        "G_27": 6,
    }
    alphas: dict[str, int] = {}
    vartheta_map: dict[str, float] = {}
    x_lov_map: dict[str, np.ndarray] = {}
    for gname, A in graphs.items():
        alphas[gname] = known_alpha[gname] if gname in known_alpha else alpha_exact(A)
        if gname == "C_7^2":
            vartheta_map[gname] = VARTHETA_C7 ** 2
        elif gname == "C_7xCbar_7":
            vartheta_map[gname] = 7.0
        elif gname == "C_5^2":
            vartheta_map[gname] = 5.0
        elif gname == "C_5xC_7":
            vartheta_map[gname] = SQRT5 * VARTHETA_C7
        elif gname == "C_5xCbar_7":
            vartheta_map[gname] = SQRT5 * VARTHETA_CBAR7
        else:
            vt, xv, _ = th_support_and_argmax(A, np.ones(A.shape[0]))
            vartheta_map[gname] = vt
            x_lov_map[gname] = xv

    # Phase 0: Verify exact polarity, adjoint, and diagonal IS on TH
    phase0 = verify_polarity_and_axioms_on_th(graphs)

    # Phase 1a: Exact column-multiplicity audit on C_7 ⊠ Cbar_7
    r0_sweep = [
        0.301000,
        R7_VARTHETA,
        0.302000,
        0.302500,
        R7_H8_UNSHRUNK,
        0.304000,
        0.306000,
        R7_THETA_LB,
        0.308000,
    ]
    c7xcbar7_audit = audit_c7xcbar7_all_is_for_r0(graphs, r0_sweep)

    # Phase 1b: Exact trace of all pullbacks H <= C_7 and pushforwards C_7 -> target at r0 = 0.3025 & 0.3060
    seed_traces = {
        "0.302500": check_seed_in_th_under_all_105(graphs, morphs, 0.3025),
        "0.306000": check_seed_in_th_under_all_105(graphs, morphs, 0.3060),
        "0.308000": check_seed_in_th_under_all_105(graphs, morphs, 0.3080),
    }
    for rkey, st in seed_traces.items():
        esc_pull = [x for x in st["pullbacks_H_le_C7"] if x["escapes_TH_Gbar"]]
        esc_push = [x for x in st["pushforwards_C7_to_target"] if x["escapes_TH_targetbar"]]
        log(f"[Seed trace r0={rkey}] pullbacks escaping TH: {[x['morphism'] for x in esc_pull]}")
        log(f"[Seed trace r0={rkey}] pushforwards escaping TH: {[x['morphism'] for x in esc_push]}")

    # Phase 1c: Full iterative constructive closure across the ENTIRE r0 sweep!
    #   (i) UNSHRUNK complement (exposes exact r0 * vartheta(C_7) > 1 kill immediately!)
    log("[Phase 1c-i] Running UNSHRUNK-complement closure across r_0 sweep ...")
    closure_unshrunk: dict[str, Any] = {}
    for r0 in r0_sweep:
        res = run_f1c_closure_for_r0(graphs, morphs, vartheta_map, x_lov_map, r0, max_iters=6)
        key = f"{r0:.6f}"
        closure_unshrunk[key] = res
        if abs(r0 - 0.3010) < 1e-6:
            assert res["num_stab_violations"] == 0 and res["num_polarity_pair_violations"] == 0 and not res["escape_point_counts"], (
                f"Calibration FAILED at r0=0.3010: {res}"
            )
            log("  [CALIBRATION OK] r0=0.301000 (< 1/vt(C_7)) has 0 escape points, 0 STAB violations, 0 polarity violations!")
        fsv = res["first_stab_violation"]
        fsv_str = f"{fsv['graph']}(max_IS={fsv['max_IS_dot']:.6f})" if fsv else "none"
        log(
            f"  UNSHRUNK r0={key}: stab_viol={res['num_stab_violations']} first={fsv_str} "
            f"| pair_viol={res['num_polarity_pair_violations']} | esc={res['escape_point_counts']}"
        )

    #   (ii) SHRUNK-POLAR closure (dynamically shrinks D(Cbar_7), D(Hbar_8), etc.!)
    log("[Phase 1c-ii] Running SHRUNK-POLAR fixed-point closure across r_0 sweep ...")
    closure_shrunk: dict[str, Any] = {}
    for r0 in r0_sweep:
        res = run_f1c_shrunk_polar_closure_for_r0(graphs, morphs, vartheta_map, x_lov_map, r0, max_iters=6)
        key = f"{r0:.6f}"
        closure_shrunk[key] = res
        ff = res["gauntlet_first_failure"]
        ff_str = f"{ff['check']}({ff['lhs']:.5f} vs {ff['rhs']:.5f})" if ff else "ALL 45/45 PASS!"
        log(
            f"  SHRUNK   r0={key} (1/r0={1/r0:.6f}): iters={res['converged_iters']} "
            f"| stab={res['num_stab_violations']} pair={res['num_polarity_pair_violations']} "
            f"| gate={45-res['gauntlet_num_failed']}/45 | first_fail={ff_str} | esc={res['escape_point_counts']}"
        )

    # Phase 1d: Exact alternating MILP+SDP audits for H_8 ⊠ Hbar_8 (alpha=9 > 8!), C_5 ⊠ C_7, C_7 ⊠ C_7
    log("[Phase 1d] Exact alternating MILP+SDP product audits (H_8 ⊠ Hbar_8, C_5 ⊠ C_7, C_7 ⊠ C_7) ...")
    prod_audits = {
        "H8_x_Hbar8_shrunk": audit_product_with_uniform_seed(
            graphs["H_8"], graphs["Hbar_8"], "Hbar_8", "H_8", r0_sweep, shrink_other_by_sum=True
        ),
        "C7_x_C5_unshrunk": audit_product_with_uniform_seed(
            graphs["C_7"], graphs["C_5"], "C_5", "C_7", r0_sweep, shrink_other_by_sum=False
        ),
        "C7_x_C7_unshrunk": audit_product_with_uniform_seed(
            graphs["C_7"], graphs["C_7"], "C_7", "C_7", r0_sweep, shrink_other_by_sum=False
        ),
        "C7_x_Hbar8_unshrunk": audit_product_with_uniform_seed(
            graphs["C_7"], graphs["Hbar_8"], "Hbar_8", "C_7", r0_sweep, shrink_other_by_sum=False
        ),
    }
    for k, pa in prod_audits.items():
        u = pa["unshrunk"]
        log(f"  {k:22s}: unshrunk max_m·y={u['max_m_dot_y']:.6f} (max_r0={u['max_r0_without_violation']:.6f}) worst_sum_m={u['worst_sum_m']} m={u['worst_m']}")
        if pa["shrink_other_by_sum"]:
            for rk in ("0.302500", "0.304000", "0.306000", "0.306858", "0.308000"):
                rs = pa["r0_sweep"][rk]
                log(f"      shrunk r0={rk}: r0*max_m·y={rs['r0_times_max']:.6f}, worst_sum_m={rs['worst_sum_m']}, m={rs['worst_m']}")

    # Phase 1e: Exact H_8 ⊠ Hbar_8 I_9 audit + all 12 remaining C_7/H_8 product audits
    log("[Phase 1e] Exact H_8 ⊠ Hbar_8 I_9 audit & 12 extra C_7/H_8 product audits ...")
    P64 = strong_product(graphs["H_8"], graphs["Hbar_8"])
    a64, i9_verts = max_weight_is(P64, np.ones(64))
    m9 = np.zeros(8, dtype=float)
    for idx in i9_verts:
        m9[idx % 8] += 1.0
    val_m9, y_m9, _ = th_support_and_argmax(graphs["H_8"], m9)
    m9_shrunk = {}
    for r0 in (0.3025, R7_H8_UNSHRUNK, 0.3040, 0.3060, R7_THETA_LB):
        vc, _, _ = th_support_and_argmax(graphs["H_8"], m9, extra_caps=[(np.ones(8), 1.0 / r0)])
        m9_shrunk[f"{r0:.6f}"] = round(float(r0 * vc), 6)
    h8_i9_audit = {
        "exact_alpha_H8xHbar8": int(round(a64)),
        "m9": [int(x) for x in m9],
        "I9_vertices": i9_verts,
        "h_TH_H8_m9": float(val_m9),
        "max_r0_m9": float(1.0 / val_m9),
        "opt_sum_y_m9": float(y_m9.sum()),
        "r0_times_h_shrunk_m9": m9_shrunk,
    }
    log(f"  H_8 ⊠ Hbar_8 I_9: alpha={int(round(a64))}, m9={h8_i9_audit['m9']}, h_TH={val_m9:.6f}, max_r0={1.0/val_m9:.6f}")

    extra_pairs = [
        ("C_7", "P_6"), ("C_7", "C_4"), ("C_7", "Cbar_9"), ("C_7", "Pet"), ("C_7", "Petbar"), ("C_7", "H_8"),
        ("C_7", "C_9"), ("H_8", "C_5"), ("H_8", "Cbar_7"), ("H_8", "P_6"), ("H_8", "Cbar_9"), ("H_8", "Petbar"),
    ]
    extra_prod_audits = {}
    for a, b in extra_pairs:
        res_p = audit_product_with_uniform_seed(
            graphs[a], graphs[b], b, a, [0.3025, 0.3060, R7_THETA_LB], shrink_other_by_sum=False, n_alt_rounds=6
        )
        extra_prod_audits[f"{a}_x_{b}"] = res_p
        u = res_p["unshrunk"]
        log(f"  {a:4s} ⊠ {b:6s}: max_m·y={u['max_m_dot_y']:.6f} (max_r0={u['max_r0_without_violation']:.6f}) sum_m={u['worst_sum_m']} m={u['worst_m']}")

    # Phase 2: All-graph, non-decree generators through full 45-check Gate v9+
    phase2 = run_non_decree_generators(graphs, alphas, vartheta_map)

    elapsed = time.perf_counter() - t0
    out = {
        "team": "Beta-F1c-Generator",
        "chunk": "chunk3",
        "elapsed_sec": round(elapsed, 3),
        "constants": {
            "SQRT5": SQRT5,
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_CBAR7": VARTHETA_CBAR7,
            "THETA_LB_C23": THETA_LB_C23,
            "R7_VARTHETA": R7_VARTHETA,
            "R7_H8_UNSHRUNK": R7_H8_UNSHRUNK,
            "R7_THETA_LB": R7_THETA_LB,
        },
        "baseline_alphas": alphas,
        "baseline_vartheta": {k: round(v, 10) for k, v in vartheta_map.items()},
        "phase0_polarity_and_adjoint": phase0,
        "phase1a_c7xcbar7_all_is_audit": c7xcbar7_audit,
        "phase1b_seed_escape_traces": seed_traces,
        "phase1c_closure_unshrunk_sweep": closure_unshrunk,
        "phase1c_closure_shrunk_sweep": closure_shrunk,
        "phase1d_product_audits": prod_audits,
        "phase1e_h8_i9_and_extra_products": {
            "h8_i9_audit": h8_i9_audit,
            "extra_prod_audits": extra_prod_audits,
        },
        "phase2_non_decree_generators": phase2,
    }
    out_path = OUT_DIR / "results.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    log(f"DONE in {elapsed:.2f}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
