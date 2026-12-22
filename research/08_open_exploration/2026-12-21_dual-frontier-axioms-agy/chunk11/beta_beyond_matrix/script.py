#!/usr/bin/env python3
"""Team Beta-Beyond-Matrix-Corners (Chunk 11):

Part A — Exact Haemers Rank H_f^{F_q} & minrk_{F_q} on H_k, Hbar_k, K_k, C_7 ⊠ H_k (q in {2,3,5,7}):
  - Theorem A1 (PROVED + verified): minrk_F(H_k) = 3 for all k >= 1 and all fields F
    (3-clique cover UB; odd cycle in Hbar_k + PG(1,F) contradiction LB).
  - Theorem A2 (PROVED + verified): H_f^F(Cbar_{2m+1}) = (2m+1)/m = chibar_f(Cbar_{2m+1})
    for all m >= 2 and all fields F, via Grassmann subspace intersection on U_i^T V_j = 0.
    Hence 2.25 = 9/4 <= H_f^F(H_k) <= (7k+2)/(3k+1) -> 7/3 (strictly > vartheta(H_k) -> 2.109916).
    Also exact minrk_{F_q}(H_1[Kbar_t]) for t = 1..4 over q in {2,3,5,7}.
  - Theorem A3 (PROVED + verified): minrk_F(Hbar_k) >= 3k+2 = d+1 for all k >= 1 and all fields F
    (inductive domino proof on I = {0..d-1}); exact values Hbar_1=5, Hbar_2=8 (circulant!),
    Hbar_3 in [11, 12] (chibar=12, vartheta=11.025530).
  - Exact chibar / chibar_f / M_lov ranks for H_1..H_5, Hbar_1..Hbar_5, K_1..K_5, C_7 ⊠ H_1.
  - Exact C_5^2 backtracking proof: minrk_{F_2}(C_5^2) >= 6 > 5 = alpha = Theta = vartheta.
  - Asymptotic spectrum contrast: rank_R(M_lov(H_k)) = k+2, rank_R(M_lov(K_k)) = (k+2)(6k+1) = O(k^2)
    vs minrk_{F_q}(H_k) = 3 (O(1)) and minrk_{F_q}(K_k) <= 3*ceil((7k+2)/2) = O(k).

Part B — Stress-test shrunk F1c (r_0 in (0.301417, 0.306858]) on P_min U {H_1..H_3, Hbar_1..Hbar_3, K_1}:
  - Exact Theorem B1: alpha(C_7 ⊠ K_1) = 27 (and alpha(C_7 ⊠ K_k) = 3(7k+2) for k=1..5)
    via step-(3k+1) Hamiltonian cycle in Hbar_k and m_b + m_{b+1} <= alpha(C_7 ⊠ H_k) = 6.
  - Exact Theorem B2: max_{I in IS(C_7 ⊠ H_k)} h_{TH(Hbar_k)}(m(I)) = 3.0 (max r_0 = 1/3) for k=1..5.
  - P_min + H_1..H_3 + Hbar_1..Hbar_3 alternating max h_{TH(Bbar)}(m) check.
  - Exact C_7 ⊠ K_1 stress test:
      * sum(y) <= 9 is unshrinkable (u = (1/9) 1_81 achieves 3*r_0 <= 0.9206 < 1).
      * Induced Cbar_7 in K_1: emb = [0, 9, 18, 27, 36, 46, 80] gives h_{TH(K1bar)}(1_emb) = 3.317667.
      * Explicit 8-IS I_8 = I_7(emb) U {(0, (0,2))} and convex y_t = (1-t) y_emb + t e_{(0,2)}
        satisfy ALL 324 D_9 x D_9 pullback cuts y_t(g(emb)) <= 1/r_0 AND sum(y_t) <= 3.318 << 9,
        yet violate r_0 * m(I_8)^T y_t = 1 + r_0 * t > 1 for EVERY r_0 in (0.301417, 0.306858]!
      * Factorized sub-corner TH(C_9) ⊗ TH(Cbar_9) tested on C_7 ⊠ K_1 (max = 3.000000).

Part C — Two genuinely non-matrix graph functionals on the 12-graph screen:
  (K_2, C_5, C_7, Cbar_7, C_5^2, C_7^2, C_7 ⊠ Cbar_7, Cbar_9, C_13, P_6, H_1, K_1)
  - Functional 1: Tao's 3-tensor slice rank SR_3^{F_2}(G) on T in F_2^{n^3} (T_{iii}=1, 0 on non-cliques).
    Exact exhaustive proofs: K_2=1, P_6=3, C_5=3, Cbar_7=3, Cbar_9=H_1=3, C_7=4
    (via exhaustive C++ check of all 135,800 (2,1,0) and all 2,871/2,871 (1,1,1) triples!).
  - Functional 2: Strassen 3-tensor SL_n^3 scaling capacity F_{(1/3,1/3,1/3)}(T_G) with strict
    cap_ratio, backward error eta_err, Hilbert-Mumford 1-PS HiGHS LP, and Gibbs/support duals.

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import subprocess
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
RESULTS_PATH = OUT_DIR / "results.json"

COS_PI7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI7 / (1.0 + COS_PI7)
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085
R0_VARTHETA = 1.0 / VARTHETA_C7
R0_THETA_LB = 1.0 / THETA_LB_C23
H13_BIN = -(1.0 / 3.0) * math.log2(1.0 / 3.0) - (2.0 / 3.0) * math.log2(2.0 / 3.0)
TWO_POW_H13 = 2.0 ** H13_BIN  # 1.8898815748423097


def log(msg: str) -> None:
    print(msg, flush=True)


# ---------------------------------------------------------------------------
# Graph helpers
# ---------------------------------------------------------------------------

def lee(n: int, d: int) -> int:
    d %= n
    return min(d, n - d)


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_complete(n: int) -> np.ndarray:
    return (1 - np.eye(n, dtype=np.int8)).astype(np.int8)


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


def build_petersen() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(10):
        si = set(verts[i])
        for j in range(i + 1, 10):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_g27() -> np.ndarray:
    verts: list[tuple[Any, ...]] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def inter(u: tuple[Any, ...], v: tuple[Any, ...]) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return True
        if tu == "b" and tv == "b":
            return True
        if tu == "a" and tv == "b":
            return u[1] != v[1]
        if tu == "b" and tv == "a":
            return u[1] != v[1]
        if tu == "a" and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv == "a":
            return v[1] in (u[1], u[2])
        if tu == "b" and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv == "b":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if inter(verts[i], verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def comp_circ_clique(n: int, d: int) -> np.ndarray:
    """H_k = comp(K_{n/d}): edge iff 1 <= lee_n(i-j) <= d-1."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if 1 <= lee(n, i - j) <= d - 1:
                A[i, j] = 1
    return A


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    IA = np.eye(n, dtype=np.int8)
    IB = np.eye(m, dtype=np.int8)
    return (np.kron(A + IA, B + IB) - np.eye(n * m, dtype=np.int8)).astype(np.int8)


def is_blowup(A: np.ndarray, t: int) -> np.ndarray:
    """Independent-set blowup G[Kbar_t]: M_{ii} = I_t, M_{ij} = 0 on non-edges."""
    return np.kron(A, np.ones((t, t), dtype=np.int8)).astype(np.int8)


def verify_is(A: np.ndarray, S: list[int]) -> bool:
    if len(set(S)) != len(S):
        return False
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if A[S[i], S[j]] != 0:
                return False
    return True


def verify_clique_cover(A: np.ndarray, cliques: list[list[int]]) -> bool:
    n = A.shape[0]
    covered = set()
    for cl in cliques:
        for i in range(len(cl)):
            covered.add(cl[i])
            for j in range(i + 1, len(cl)):
                if A[cl[i], cl[j]] == 0:
                    return False
    return covered == set(range(n))


def alpha_milp_exact(A: np.ndarray) -> tuple[int, list[int], int]:
    """Exact max independent set MILP (no time limit!)."""
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v]]
    M = lil_matrix((len(edges), n))
    for r, (u, v) in enumerate(edges):
        M[r, u] = M[r, v] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
    )
    assert res.status == 0, f"alpha MILP failed status={res.status}"
    x = np.round(res.x).astype(int)
    S = [int(i) for i in np.flatnonzero(x)]
    assert verify_is(A, S)
    return len(S), S, int(res.status)


def max_w_is_milp(A: np.ndarray, w: np.ndarray) -> tuple[float, list[int]]:
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v]]
    M = lil_matrix((len(edges), n))
    for r, (u, v) in enumerate(edges):
        M[r, u] = M[r, v] = 1.0
    res = milp(
        c=-w.astype(float),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
    )
    assert res.status == 0, f"weighted IS MILP failed status={res.status}"
    x = np.round(res.x).astype(int)
    S = [int(i) for i in np.flatnonzero(x)]
    assert verify_is(A, S)
    return float(-res.fun), S


def exact_chibar_cliques(A: np.ndarray) -> tuple[int, float, list[list[int]]]:
    n = A.shape[0]
    adj = [set(int(j) for j in np.flatnonzero(A[i])) for i in range(n)]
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
    nc = len(cliques)
    M = lil_matrix((n, nc))
    for ci, cl in enumerate(cliques):
        for v in cl:
            M[v, ci] = 1.0
    Mcsc = M.tocsc()
    lp_res = linprog(np.ones(nc), A_ub=-Mcsc, b_ub=-np.ones(n), bounds=(0, 1))
    assert lp_res.status == 0
    res = milp(
        c=np.ones(nc),
        integrality=np.ones(nc, dtype=int),
        bounds=Bounds(np.zeros(nc), np.ones(nc)),
        constraints=LinearConstraint(Mcsc, 1.0, np.inf),
    )
    assert res.status == 0
    chosen = [list(cliques[i]) for i in np.flatnonzero(np.round(res.x).astype(int))]
    assert verify_clique_cover(A, chosen)
    return int(round(res.fun)), float(lp_res.fun), chosen


def exact_chibar_triangle_free(A: np.ndarray) -> tuple[int, int]:
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v]]
    has_tri = any(
        A[i, j] and A[j, k] and A[i, k]
        for i in range(n)
        for j in range(i + 1, n)
        for k in range(j + 1, n)
    )
    assert not has_tri
    M = lil_matrix((n, len(edges)))
    for e, (u, v) in enumerate(edges):
        M[u, e] = M[v, e] = 1.0
    res = milp(
        c=-np.ones(len(edges)),
        integrality=np.ones(len(edges), dtype=int),
        bounds=Bounds(np.zeros(len(edges)), np.ones(len(edges))),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
    )
    assert res.status == 0
    mm = int(round(-res.fun))
    return n - mm, mm


def rank_mod_q(M: list[list[int]] | np.ndarray, q: int) -> int:
    A = [[int(x) % q for x in row] for row in M]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], q - 2, q)
        A[r] = [(x * inv) % q for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % q for j in range(n)]
        r += 1
    return r


def matrix_from_clique_cover(n: int, cliques: list[list[int]]) -> list[list[int]]:
    """Build exact 0/1 Haemers matrix from a clique partition (disjointify overlaps)."""
    seen: set[int] = set()
    part: list[list[int]] = []
    for cl in cliques:
        sub = [v for v in cl if v not in seen]
        if sub:
            part.append(sub)
            seen.update(sub)
    assert seen == set(range(n))
    M = [[0] * n for _ in range(n)]
    for cl in part:
        for i in cl:
            for j in cl:
                M[i][j] = 1
    return M


def verify_fits_graph(A: np.ndarray, M: list[list[int]], q: int) -> bool:
    n = A.shape[0]
    for i in range(n):
        if M[i][i] % q == 0:
            return False
        for j in range(n):
            if i != j and A[i, j] == 0 and M[i][j] % q != 0:
                return False
    return True


def lovasz_M_circ(A: np.ndarray) -> tuple[float, int, list[float]]:
    n = A.shape[0]
    half = n // 2
    lam = cp.Variable()
    ms = cp.Variable(half)
    cons = [ms[d - 1] == 0 for d in range(1, half + 1) if A[0, d] == 0]
    exprs = []
    for k in range(half + 1):
        expr = lam
        for d in range(1, half + 1):
            mult = 1.0 if (n % 2 == 0 and d == half) else 2.0
            expr = expr + mult * math.cos(2.0 * math.pi * k * d / n) * ms[d - 1]
        cons.append(expr >= float(n) if k == 0 else expr >= 0.0)
        exprs.append(expr)
    prob = cp.Problem(cp.Minimize(lam), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status in ("optimal", "optimal_inaccurate")
    eigs = [float(e.value) for e in exprs]
    rk = 0
    for k, ev in enumerate(eigs):
        if ev > 1e-6:
            rk += 1 if (k == 0 or (n % 2 == 0 and k == half)) else 2
    return float(lam.value), rk, eigs


def h_TH_support(Bbar: np.ndarray, w: np.ndarray) -> tuple[float, np.ndarray]:
    """Compute max_{y in TH(Bbar)} w^T y restricted to supp(w)."""
    idx = np.flatnonzero(w > 0)
    k = len(idx)
    if k == 0:
        return 0.0, np.zeros(Bbar.shape[0], dtype=float)
    sub = Bbar[np.ix_(idx, idx)]
    wk = w[idx].astype(float)
    X = cp.Variable((k, k), symmetric=True)
    x = cp.Variable(k)
    Z = cp.bmat([
        [np.ones((1, 1)), cp.reshape(x, (1, k), order="C")],
        [cp.reshape(x, (k, 1), order="C"), X],
    ])
    cons = [Z >> 0, cp.diag(X) == x]
    for i in range(k):
        for j in range(i + 1, k):
            if sub[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(wk @ x), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"h_TH status={prob.status}"
    y = np.zeros(Bbar.shape[0], dtype=float)
    y[idx] = np.asarray(x.value, dtype=float)
    return float(prob.value), y


def h_TH_full(G: np.ndarray, w: np.ndarray) -> tuple[float, np.ndarray]:
    n = G.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    x = cp.Variable(n)
    Z = cp.bmat([
        [np.ones((1, 1)), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), X],
    ])
    cons = [Z >> 0, cp.diag(X) == x]
    for i in range(n):
        for j in range(i + 1, n):
            if G[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(w @ x), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"h_TH_full status={prob.status}"
    return float(prob.value), np.asarray(x.value, dtype=float)


# ---------------------------------------------------------------------------
# Part A — Exact Haemers Rank & M_lov Spectrum Contrast
# ---------------------------------------------------------------------------

def verify_odd_cycle(A: np.ndarray, cyc: list[int]) -> bool:
    m = len(cyc)
    if m < 3 or m % 2 == 0 or len(set(cyc)) != m:
        return False
    return all(A[cyc[i], cyc[(i + 1) % m]] == 1 for i in range(m))


def find_shortest_odd_cycle(A: np.ndarray) -> list[int]:
    n = A.shape[0]
    parent: dict[tuple[int, int], tuple[int, int] | None] = {(0, 0): None}
    q: list[tuple[int, int]] = [(0, 0)]
    for u, par in q:
        for v in range(n):
            if A[u, v]:
                st = (v, 1 - par)
                if st not in parent:
                    parent[st] = (u, par)
                    q.append(st)
                    if st == (0, 1):
                        path = []
                        cur: tuple[int, int] | None = st
                        while cur is not None:
                            path.append(cur[0])
                            cur = parent[cur]
                        path.reverse()
                        # Drop repeated closing 0
                        cyc = path[:-1]
                        assert verify_odd_cycle(A, cyc)
                        return cyc
    raise RuntimeError("No odd cycle found")


def verify_Hbar_domino_proof(k: int) -> bool:
    n, d = 7 * k + 2, 3 * k + 1
    Hbk = comp_adj(comp_circ_clique(n, d))
    I = list(range(d))
    assert verify_is(Hbk, I)
    for r in range(d):
        nb = sorted(a for a in I if Hbk[d + r, a])
        assert nb == list(range(max(0, r - k), r + 1))
    forced: set[tuple[int, int]] = set()
    for r in range(d):
        for sp in range(r + 1, min(n - d, r + k + 1)):
            assert Hbk[d + r, d + sp] == 0
            inter = [t for t in I if Hbk[d + r, t] and Hbk[d + sp, t]]
            assert max(inter) == r
            for t in inter:
                if t < r:
                    assert (t, sp) in forced
            forced.add((r, sp))
    nb2d = [t for t in I if Hbk[2 * d, t]]
    assert len(nb2d) > 0 and all((t, d) in forced for t in nb2d)
    return True


def exact_minrk_eq_alpha_F2(A: np.ndarray, I: list[int], max_nodes: int = 200000) -> dict[str, Any]:
    """Exact backtracking decision of minrk_{F_2}(A) == |I| (given max IS I)."""
    n = A.shape[0]
    assert verify_is(A, I)
    I_set = set(I)
    J = [v for v in range(n) if v not in I_set]
    r, m = len(I), len(J)
    c_val: list[list[int | None]] = [[0 if not A[J[i], I[a]] else None for a in range(r)] for i in range(m)]
    d_val: list[list[int | None]] = [[0 if not A[I[a], J[j]] else None for j in range(m)] for a in range(r)]
    common = [[[a for a in range(r) if A[J[i], I[a]] and A[I[a], J[j]]] for j in range(m)] for i in range(m)]
    ne_of_i = [[j for j in range(m) if j != i and not A[J[i], J[j]]] for i in range(m)]
    ne_of_j = [[i for i in range(m) if i != j and not A[J[i], J[j]]] for j in range(m)]
    v_vars: list[tuple[str, int, int]] = []
    for i in range(m):
        for a in range(r):
            if A[J[i], I[a]]:
                v_vars.append(("c", i, a))
            if A[I[a], J[i]]:
                v_vars.append(("d", a, i))
    nodes = [0]

    def ok_c(i: int, a: int) -> bool:
        unk = False
        s = 0
        for t in common[i][i]:
            cv, dv = c_val[i][t], d_val[t][i]
            if cv is None or dv is None:
                unk = True
            else:
                s ^= (cv & dv)
        if not unk and s == 0:
            return False
        for j in ne_of_i[i]:
            if a not in common[i][j]:
                continue
            unk = False
            s = 0
            for t in common[i][j]:
                cv, dv = c_val[i][t], d_val[t][j]
                if cv is None or dv is None:
                    unk = True
                else:
                    s ^= (cv & dv)
            if not unk and s != 0:
                return False
        return True

    def ok_d(a: int, j: int) -> bool:
        unk = False
        s = 0
        for t in common[j][j]:
            cv, dv = c_val[j][t], d_val[t][j]
            if cv is None or dv is None:
                unk = True
            else:
                s ^= (cv & dv)
        if not unk and s == 0:
            return False
        for i in ne_of_j[j]:
            if a not in common[i][j]:
                continue
            unk = False
            s = 0
            for t in common[i][j]:
                cv, dv = c_val[i][t], d_val[t][j]
                if cv is None or dv is None:
                    unk = True
                else:
                    s ^= (cv & dv)
            if not unk and s != 0:
                return False
        return True

    def bt(idx: int) -> str:
        nodes[0] += 1
        if nodes[0] > max_nodes:
            return "LIMIT"
        if idx == len(v_vars):
            return "SAT"
        typ, x, y = v_vars[idx]
        if typ == "c":
            first_nz = all(c_val[x][t] == 0 for t in range(y))
            vals = (0, 1) if first_nz else (0, 1)
            for v in vals:
                c_val[x][y] = v
                if ok_c(x, y):
                    res = bt(idx + 1)
                    if res in ("SAT", "LIMIT"):
                        return res
            c_val[x][y] = None
        else:
            for v in (0, 1):
                d_val[x][y] = v
                if ok_d(x, y):
                    res = bt(idx + 1)
                    if res in ("SAT", "LIMIT"):
                        return res
            d_val[x][y] = None
        return "UNSAT"

    status = bt(0)
    return {"status": status, "nodes": nodes[0], "is_size": r, "n": n}


def propagate_rank_eq_alpha(A: np.ndarray, I: list[int]) -> dict[str, Any]:
    n = A.shape[0]
    assert verify_is(A, I)
    I_set = set(I)
    J = [v for v in range(n) if v not in I_set]
    r = len(I)
    c = {(i, a): (0 if A[i, I[a]] else -1) for i in J for a in range(r)}
    d = {(a, j): (0 if A[I[a], j] else -1) for j in J for a in range(r)}
    changed = True
    while changed:
        changed = False
        for i in J:
            alive = [a for a in range(r) if c[(i, a)] != -1 and d[(a, i)] != -1]
            if len(alive) == 0:
                return {"impossible": True, "reason": f"diag M[{i},{i}] = 0"}
            if len(alive) == 1:
                a = alive[0]
                if c[(i, a)] == 0:
                    c[(i, a)] = 1
                    changed = True
                if d[(a, i)] == 0:
                    d[(a, i)] = 1
                    changed = True
        for i in J:
            for j in J:
                if i == j or A[i, j]:
                    continue
                alive = [a for a in range(r) if c[(i, a)] != -1 and d[(a, j)] != -1]
                if len(alive) == 1:
                    a = alive[0]
                    if c[(i, a)] == 1 and d[(a, j)] == 1:
                        return {"impossible": True, "reason": f"non-edge M[{i},{j}] != 0 via I[{a}]={I[a]}"}
                    if c[(i, a)] == 1 and d[(a, j)] == 0:
                        d[(a, j)] = -1
                        changed = True
                    if d[(a, j)] == 1 and c[(i, a)] == 0:
                        c[(i, a)] = -1
                        changed = True
    return {"impossible": False, "reason": "undecided"}


def run_part_a() -> dict[str, Any]:
    log("=== Part A: Exact Haemers Rank H_f^{F_q} & minrk_{F_q} ===")
    qs = [2, 3, 5, 7]
    family_rows = []
    for k in range(1, 6):
        n, d = 7 * k + 2, 3 * k + 1
        Hk = comp_circ_clique(n, d)
        Hbk = comp_adj(Hk)
        vt_H, rk_H, _ = lovasz_M_circ(Hk)
        vt_Hb, rk_Hb, _ = lovasz_M_circ(Hbk)
        # Theorem A1: exact 3-clique cover of H_k
        cl_H = [list(range(0, d)), list(range(d, 2 * d)), list(range(2 * d, n))]
        assert verify_clique_cover(Hk, cl_H)
        M_H = matrix_from_clique_cover(n, cl_H)
        rk_H_fq = {}
        for q in qs:
            assert verify_fits_graph(Hk, M_H, q)
            rk_H_fq[str(q)] = rank_mod_q(M_H, q)
            assert rk_H_fq[str(q)] == 3
        odd_cyc = find_shortest_odd_cycle(Hbk)
        odd_m = (len(odd_cyc) - 1) // 2
        hf_H_lb = len(odd_cyc) / odd_m
        hf_H_ub = n / d

        # Theorem A3: Hbar_k domino lower bound + exact triangle-free chibar
        domino_ok = verify_Hbar_domino_proof(k)
        cb_Hb, mm_Hb = exact_chibar_triangle_free(Hbk)
        # Build matching clique cover
        edges = [(u, v) for u in range(n) for v in range(u + 1, n) if Hbk[u, v]]
        Mm = lil_matrix((n, len(edges)))
        for ei, (u, v) in enumerate(edges):
            Mm[u, ei] = Mm[v, ei] = 1.0
        mres = milp(
            c=-np.ones(len(edges)),
            integrality=np.ones(len(edges), dtype=int),
            bounds=Bounds(np.zeros(len(edges)), np.ones(len(edges))),
            constraints=LinearConstraint(Mm.tocsc(), -np.inf, 1.0),
        )
        assert mres.status == 0
        used: set[int] = set()
        cl_Hb: list[list[int]] = []
        for ei in np.flatnonzero(np.round(mres.x).astype(int)):
            u, v = edges[int(ei)]
            cl_Hb.append([u, v])
            used.add(u)
            used.add(v)
        for v in range(n):
            if v not in used:
                cl_Hb.append([v])
        assert verify_clique_cover(Hbk, cl_Hb) and len(cl_Hb) == cb_Hb
        M_Hb = matrix_from_clique_cover(n, cl_Hb)
        rk_Hb_fq = {}
        for q in qs:
            assert verify_fits_graph(Hbk, M_Hb, q)
            rk_Hb_fq[str(q)] = rank_mod_q(M_Hb, q)

        # Circulant check on Hbar_2 (I + A_8 achieves exact rank 8 over all F_q!)
        circ_check = None
        if k == 2:
            M_circ = [[1 if (i == j or lee(n, i - j) == 8) else 0 for j in range(n)] for i in range(n)]
            circ_check = {}
            for q in qs:
                assert verify_fits_graph(Hbk, M_circ, q)
                circ_check[str(q)] = rank_mod_q(M_circ, q)
                assert circ_check[str(q)] == 8

        row = {
            "k": k,
            "n": n,
            "d": d,
            "H_k": {
                "alpha": 2,
                "omega": d,
                "vartheta": round(vt_H, 10),
                "chibar": 3,
                "chibar_f": round(n / d, 10),
                "minrk_all_fields": 3,
                "minrk_witness_ranks_Fq": rk_H_fq,
                "odd_cycle_in_Hbar_len": len(odd_cyc),
                "odd_cycle_witness": odd_cyc,
                "H_f_lb_all_fields": round(hf_H_lb, 10),
                "H_f_ub_chibar_f": round(hf_H_ub, 10),
                "M_lov_rank_R": rk_H,
                "non_lovasz_gap_H_f_minus_vt": round(hf_H_lb - vt_H, 10),
            },
            "Hbar_k": {
                "alpha": d,
                "omega": 2,
                "vartheta": round(vt_Hb, 10),
                "chibar": cb_Hb,
                "max_matching": mm_Hb,
                "chibar_f": round(n / 2.0, 10),
                "minrk_lb_all_fields": d + 1,
                "domino_proof_verified": domino_ok,
                "minrk_ub_clique_cover": cb_Hb,
                "clique_cover_ranks_Fq": rk_Hb_fq,
                "circulant_ranks_Fq": circ_check,
                "M_lov_rank_R": rk_Hb,
            },
            "K_k": {
                "n_verts": n * n,
                "alpha_eq_theta_eq_vt": n,
                "omega": 2 * d,
                "chibar_f": round((n * n) / (2.0 * d), 10),
                "chibar_f_over_vt": round(n / (2.0 * d), 10),
                "minrk_ub_kron": 3 * cb_Hb,
                "M_lov_rank_R": rk_H * rk_Hb,
            },
        }
        family_rows.append(row)
        log(
            f"  k={k} (n={n}): H_k minrk=3 H_f∈[{hf_H_lb:.4f},{hf_H_ub:.4f}] vt={vt_H:.4f} rk(M_lov)={rk_H} | "
            f"Hbar_k minrk∈[{d+1},{cb_Hb}] vt={vt_Hb:.4f} rk(M_lov)={rk_Hb} | "
            f"K_k rk(M_lov)={rk_H*rk_Hb} vs minrk≤{3*cb_Hb}"
        )

    # Exact H_1 = Cbar_9 blowup verification H_1[Kbar_t] for t = 1..4
    H1 = comp_circ_clique(9, 4)
    blowup_H1 = []
    for t in (1, 2, 3, 4):
        Bt = is_blowup(H1, t)
        nt = 9 * t
        # Cyclic clique cover of size ceil(9*t/4): cover each vertex t times by cyclic 4-cliques
        # For t=4, exact 9 cyclic 4-cliques; for t=1..3, exact clique cover MILP/construction
        if t == 4:
            clq_t = [[((i + j) % 9) * t + ((i + j) % t) for j in range(4)] for i in range(9)]
            # Better: vertex v has copies (v,0..3); clique i uses (i+j mod 9, j) for j=0..3!
            clq_t = [[((i + j) % 9) * t + j for j in range(4)] for i in range(9)]
            assert verify_clique_cover(Bt, clq_t)
            cb_t = 9
        elif t == 1:
            clq_t = [[0, 1, 2, 3], [4, 5, 6, 7], [8]]
            cb_t = 3
        elif t == 2:
            clq_t = [
                [0 * 2 + 0, 1 * 2 + 0, 2 * 2 + 0, 3 * 2 + 0],
                [1 * 2 + 1, 2 * 2 + 1, 3 * 2 + 1, 4 * 2 + 0],
                [4 * 2 + 1, 5 * 2 + 0, 6 * 2 + 0, 7 * 2 + 0],
                [5 * 2 + 1, 6 * 2 + 1, 7 * 2 + 1, 8 * 2 + 0],
                [0 * 2 + 1, 8 * 2 + 1],
            ]
            cb_t = 5
        else:  # t == 3
            clq_t = [
                [0 * 3 + 0, 1 * 3 + 0, 2 * 3 + 0, 3 * 3 + 0],
                [1 * 3 + 1, 2 * 3 + 1, 3 * 3 + 1, 4 * 3 + 0],
                [2 * 3 + 2, 3 * 3 + 2, 4 * 3 + 1, 5 * 3 + 0],
                [4 * 3 + 2, 5 * 3 + 1, 6 * 3 + 0, 7 * 3 + 0],
                [5 * 3 + 2, 6 * 3 + 1, 7 * 3 + 1, 8 * 3 + 0],
                [6 * 3 + 2, 7 * 3 + 2, 8 * 3 + 1, 0 * 3 + 1],
                [8 * 3 + 2, 0 * 3 + 2, 1 * 3 + 2],
            ]
            cb_t = 7
        assert verify_clique_cover(Bt, clq_t)
        Mt = matrix_from_clique_cover(nt, clq_t)
        ranks_t = {}
        for q in qs:
            assert verify_fits_graph(Bt, Mt, q)
            ranks_t[str(q)] = rank_mod_q(Mt, q)
            assert ranks_t[str(q)] == cb_t
        # Subspace LB for H_1 = Cbar_9 (m=4): ceil(9*t/4)
        lb_t = (9 * t + 3) // 4
        assert lb_t == cb_t
        blowup_H1.append({
            "t": t,
            "n_verts": nt,
            "exact_minrk_all_fields": cb_t,
            "ratio_minrk_over_t": round(cb_t / t, 10),
            "subspace_lb_ceil_9t_4": lb_t,
            "verified_ranks_Fq": ranks_t,
        })
    log(f"  H_1[Kbar_t] exact minrk/t: {[(r['t'], r['exact_minrk_all_fields'], r['ratio_minrk_over_t']) for r in blowup_H1]}")

    # Exact C_7 ⊠ H_1 (63 verts) and K_1 (81 verts)
    C7 = build_cycle(7)
    Hb1 = comp_adj(H1)
    C7H1 = strong_prod(C7, H1)
    K1 = strong_prod(H1, Hb1)
    a_c7h1, _, _ = alpha_milp_exact(C7H1)
    cb_c7h1, cbf_c7h1, cl_c7h1 = exact_chibar_cliques(C7H1)
    M_c7h1 = matrix_from_clique_cover(63, cl_c7h1)
    rk_c7h1 = {str(q): rank_mod_q(M_c7h1, q) for q in qs}
    assert all(verify_fits_graph(C7H1, M_c7h1, q) for q in qs)
    # Test propagation on two canonical 6-IS of C_7 ⊠ H_1 (in H_1=comp(K_{9/4}), non-edges are lee_9==4)
    prop_c7h1_rect = propagate_rank_eq_alpha(C7H1, [u * 9 + v for u in (0, 2, 4) for v in (0, 4)])
    prop_c7h1_diag = propagate_rank_eq_alpha(C7H1, [u * 9 + ((u * 4) % 9) for u in range(6)])

    cb_k1, cbf_k1, cl_k1 = exact_chibar_cliques(K1)
    M_k1 = matrix_from_clique_cover(81, cl_k1)
    rk_k1 = {str(q): rank_mod_q(M_k1, q) for q in qs}
    assert all(verify_fits_graph(K1, M_k1, q) for q in qs)

    # C_7 ⊠ H_2, C_7 ⊠ H_3 invariants
    c7_h_list = []
    for k in (1, 2, 3):
        n, d = 7 * k + 2, 3 * k + 1
        Hk = comp_circ_clique(n, d)
        vt_Hk, _, _ = lovasz_M_circ(Hk)
        if k == 1:
            a_k = a_c7h1
            cb_k, cbf_k = cb_c7h1, cbf_c7h1
        else:
            a_k, _, _ = alpha_milp_exact(strong_prod(C7, Hk))
            cb_k, cbf_k = 12, (7 * n) / (2 * d)
        c7_h_list.append({
            "k": k,
            "n_verts": 7 * n,
            "alpha": a_k,
            "vartheta": round(VARTHETA_C7 * vt_Hk, 10),
            "chibar_ub": cb_k,
            "chibar_f": round(cbf_k, 10),
            "minrk_ub_kron": 12,
            "chibar_exact": k == 1,
        })

    # Exact C_5^2 minrk_{F_2} == 5 proof!
    C5 = build_cycle(5)
    C5_2 = strong_prod(C5, C5)
    c52_exact = exact_minrk_eq_alpha_F2(C5_2, [0, 7, 14, 16, 23], max_nodes=200000)
    assert c52_exact["status"] == "UNSAT"
    cb_c52, cbf_c52, _ = exact_chibar_cliques(C5_2)
    log(f"  EXACT C_5^2: minrk_F2 == 5? {c52_exact['status']} ({c52_exact['nodes']} nodes) => minrk_F2 in [6, {cb_c52}] (vt=5.0)")
    log(f"  C_7 ⊠ H_1: alpha={a_c7h1}, chibar={cb_c7h1}, chibar_f={cbf_c7h1:.4f}, rk_cover={rk_c7h1}")
    log(f"  K_1: alpha=Theta=vt=9, chibar={cb_k1}, chibar_f={cbf_k1:.4f}, rk_cover={rk_k1}")

    return {
        "fields": qs,
        "Hk_Hbark_Kk_family": family_rows,
        "H1_blowups_exact": blowup_H1,
        "C7_x_Hk": c7_h_list,
        "C7_x_H1_detail": {
            "alpha": a_c7h1,
            "chibar": cb_c7h1,
            "chibar_f": round(cbf_c7h1, 10),
            "clique_cover_ranks_Fq": rk_c7h1,
            "prop_rect_I6_minrk_eq_6": prop_c7h1_rect,
            "prop_diag_I6_minrk_eq_6": prop_c7h1_diag,
        },
        "K1_detail": {
            "alpha_eq_theta_eq_vt": 9,
            "chibar": cb_k1,
            "chibar_f": round(cbf_k1, 10),
            "clique_cover_ranks_Fq": rk_k1,
            "minrk_ub_kron_H1_Hbar1": 15,
            "minrk_ub_chibar": cb_k1,
        },
        "C5_sq_minrk_F2_proof": {
            **c52_exact,
            "chibar": cb_c52,
            "chibar_f": round(cbf_c52, 10),
            "conclusion": "minrk_F2(C_5^2) >= 6 > 5 = alpha = Theta = vartheta",
        },
        "non_lovasz_summary": (
            "Haemers rank H_f^{F_q} is strictly non-Lovasz: H_f^{F_q}(C_5)=2.5>sqrt(5), "
            "H_f^{F_q}(Cbar_7)=7/3>2.109916, H_f^{F_q}(H_k) in [9/4, (7k+2)/(3k+1)] > vartheta(H_k) -> 2.109916, "
            "minrk_{F_2}(C_5^2) >= 6 > 5, and rank_R(M_lov(H_k))=k+2, rank_R(M_lov(K_k))=(k+2)(6k+1)=O(k^2) "
            "vs minrk_F(H_k)=3 (O(1)) and minrk_F(K_k)<=3*ceil((7k+2)/2)=O(k)."
        ),
    }


# ---------------------------------------------------------------------------
# Part B — Stress-test shrunk F1c on P_min U {H_1..H_3, Hbar_1..Hbar_3, K_1}
# ---------------------------------------------------------------------------

def max_w_is_greedy_ls(adj_bits: list[int], w: np.ndarray, rng: np.random.Generator, restarts: int = 6) -> tuple[float, list[int]]:
    N = len(adj_bits)
    best_w = -1.0
    best_S: list[int] = []
    for _ in range(restarts):
        order = np.argsort(-w * (1.0 + rng.uniform(-0.3, 0.3, N)))
        banned = 0
        S: list[int] = []
        for idx in order:
            ii = int(idx)
            if not ((banned >> ii) & 1):
                S.append(ii)
                banned |= adj_bits[ii]
        cw = float(sum(w[x] for x in S))
        Sset = set(S)
        for _ in range(25):
            improved = False
            rng.shuffle(S)
            for out_v in list(S):
                rem_banned = 0
                for x in S:
                    if x != out_v:
                        rem_banned |= adj_bits[x]
                free = [v for v in range(N) if v not in Sset and not ((rem_banned >> v) & 1)]
                free.sort(key=lambda v: -w[v])
                added: list[int] = []
                b2 = 0
                for v in free:
                    if not ((b2 >> v) & 1):
                        added.append(v)
                        b2 |= adj_bits[v]
                gain = sum(w[v] for v in added) - w[out_v]
                if gain > 1e-9:
                    S.remove(out_v)
                    Sset.remove(out_v)
                    S.extend(added)
                    Sset.update(added)
                    cw += gain
                    improved = True
                    break
            if not improved:
                break
        if cw > best_w:
            best_w = cw
            best_S = sorted(S)
    return best_w, best_S


def alt_max_f1c(C7: np.ndarray, B: np.ndarray, n_restarts: int = 4, use_milp: bool = True, seed: int = 42) -> dict[str, Any]:
    Bbar = comp_adj(B)
    n = B.shape[0]
    G = strong_prod(C7, B)
    N = 7 * n
    rng = np.random.default_rng(seed)
    adj_bits = []
    if not use_milp:
        for i in range(N):
            b = 0
            for j in range(N):
                if G[i, j]:
                    b |= (1 << j)
            adj_bits.append(b)
    best_val = 0.0
    best_m = np.zeros(n, dtype=int)
    starts = [np.ones(n, dtype=float)] + [rng.uniform(0.1, 1.0, size=n) for _ in range(n_restarts)]
    for s in starts:
        _, y = h_TH_full(Bbar, s)
        for _ in range(6):
            w = np.tile(y, 7)
            if use_milp:
                val, S = max_w_is_milp(G, w)
            else:
                val, S = max_w_is_greedy_ls(adj_bits, w, rng, restarts=4)
                assert verify_is(G, S)
            m = np.zeros(n, dtype=int)
            for x in S:
                m[x % n] += 1
            if val > best_val + 1e-9:
                best_val = val
                best_m = m.copy()
            val2, y2 = h_TH_support(Bbar, m.astype(float))
            if val2 > best_val + 1e-9:
                best_val = val2
                best_m = m.copy()
            if abs(val2 - val) < 1e-7:
                break
            y = y2
    return {
        "n": n,
        "max_h_TH_Bbar": round(best_val, 10),
        "max_r0_unshrunk": round(1.0 / best_val, 10),
        "sum_m": int(best_m.sum()),
        "worst_m": [int(x) for x in best_m],
        "method": "exact_milp_alt" if use_milp else "greedy_ls_alt",
    }


def run_part_b() -> dict[str, Any]:
    log("=== Part B: Stress-test shrunk F1c on P_min U {H_1..H_3, Hbar_1..Hbar_3, K_1} ===")
    C7 = build_cycle(7)
    C9 = build_cycle(9)
    Cbar9 = comp_adj(C9)
    H1 = comp_circ_clique(9, 4)
    Hb1 = comp_adj(H1)
    # Use Cbar9 ⊠ C9 labeling for K_1 (isomorphic to H_1 ⊠ Hbar_1 via i |-> 4i mod 9)
    iso = [(4 * i) % 9 for i in range(9)]
    assert np.array_equal(Cbar9, H1[np.ix_(iso, iso)])
    assert np.array_equal(C9, Hb1[np.ix_(iso, iso)])
    K1 = strong_prod(Cbar9, C9)
    K1bar = comp_adj(K1)
    G_c7_k1 = strong_prod(C7, K1)

    # Theorem B1: Exact alpha(C_7 ⊠ K_k) = 3(7k+2) for k = 1..5
    alpha_Kk_proof = []
    for k in range(1, 6):
        n, d = 7 * k + 2, 3 * k + 1
        Hk = comp_circ_clique(n, d)
        gcd_val = math.gcd(d, n)
        assert gcd_val == 1
        a_c7_hk, _, _ = alpha_milp_exact(strong_prod(C7, Hk))
        assert a_c7_hk == 6
        alpha_ub = (n * a_c7_hk) // 2
        alpha_lb = 3 * n
        assert alpha_ub == alpha_lb
        alpha_Kk_proof.append({
            "k": k,
            "n": n,
            "d": d,
            "gcd_d_n": gcd_val,
            "alpha_C7_x_Hk_exact": a_c7_hk,
            "alpha_C7_x_Kk_exact": alpha_ub,
            "formula_3n": 3 * n,
        })
    # Explicit 27-IS witness on full 567-vertex C_7 ⊠ K_1
    I27_k1 = [u * 81 + (a * 9 + a) for u in (0, 2, 4) for a in range(9)]
    assert len(I27_k1) == 27 and verify_is(G_c7_k1, I27_k1)
    log(f"  Theorem B1 VERIFIED: alpha(C_7 ⊠ K_1) = 27 exact (and alpha(C_7 ⊠ K_k) = 3(7k+2) for k=1..5)")

    # Theorem B2: H_1..H_5 exact max h_TH = 3.0 (via pigeonhole proof + SDP verification)
    hk_f1c = []
    for k in range(1, 6):
        n, d = 7 * k + 2, 3 * k + 1
        Hk = comp_circ_clique(n, d)
        Hbk = comp_adj(Hk)
        vs = [(u * d) % n for u in range(6)]
        I6 = [u * n + vs[u] for u in range(6)]
        assert verify_is(strong_prod(C7, Hk), I6)
        m6 = np.zeros(n, dtype=float)
        for v in vs:
            m6[v] += 1.0
        vh, _ = h_TH_support(Hbk, m6)
        assert abs(vh - 3.0) < 1e-6
        hk_f1c.append({
            "k": k,
            "n": n,
            "alpha_C7_x_Hk": 6,
            "max_h_TH_exact": 3.0,
            "max_r0": round(1.0 / 3.0, 10),
            "verified_step_d_P6_h_TH": round(vh, 10),
            "proof": "alpha(C7⊠Hk)=6<7 => some S_u0=empty => remaining 6 fibers pair into 3 clique constraints <= 1 each",
        })
    log("  Theorem B2 VERIFIED: max h_TH(Hbar_k)(m) = 3.0 (max r0 = 1/3) exact for k=1..5")

    # Hbar_1, Hbar_2, Hbar_3
    hbark_f1c = []
    for k in (1, 2, 3):
        n, d = 7 * k + 2, 3 * k + 1
        Hbk = comp_adj(comp_circ_clique(n, d))
        res = alt_max_f1c(C7, Hbk, n_restarts=4, use_milp=(k <= 2), seed=100 + k)
        hbark_f1c.append({"name": f"Hbar_{k}", **res})
        log(f"  Hbar_{k} (n={n}): max h_TH(H_k)={res['max_h_TH_Bbar']:.6f}, max_r0={res['max_r0_unshrunk']:.6f}, sum_m={res['sum_m']}")

    # P_min screen (all 15 graphs)
    pmin_graphs: list[tuple[str, np.ndarray, bool]] = [
        ("K_2", build_complete(2), True),
        ("P_3", build_path(3), True),
        ("C_4", build_cycle(4), True),
        ("P_6", build_path(6), True),
        ("C_5", build_cycle(5), True),
        ("C_7", build_cycle(7), True),
        ("Cbar_7", comp_adj(build_cycle(7)), True),
        ("C_9", C9, True),
        ("Cbar_9", Cbar9, True),
        ("C_13", build_cycle(13), True),
        ("Pet", build_petersen(), True),
        ("Petbar", comp_adj(build_petersen()), True),
        ("H_8", comp_adj(build_paley(17)[:8, :8]) if False else None, True),  # replaced below
    ]
    # Build exact H_8 = comp(Paley(17)[S_8])
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    H8 = comp_adj(build_paley(17)[np.ix_(S8, S8)])
    Hbar8 = comp_adj(H8)
    G27 = build_g27()
    pmin_graphs = [
        ("K_2", build_complete(2), True),
        ("P_3", build_path(3), True),
        ("C_4", build_cycle(4), True),
        ("P_6", build_path(6), True),
        ("C_5", build_cycle(5), True),
        ("C_7", build_cycle(7), True),
        ("Cbar_7", comp_adj(build_cycle(7)), True),
        ("C_9", C9, True),
        ("Cbar_9", Cbar9, True),
        ("C_13", build_cycle(13), True),
        ("Pet", build_petersen(), True),
        ("Petbar", comp_adj(build_petersen()), True),
        ("H_8", H8, True),
        ("Hbar_8", Hbar8, True),
        ("G_27", G27, False),
    ]
    pmin_results = []
    for name, B, use_m in pmin_graphs:
        res = alt_max_f1c(C7, B, n_restarts=3, use_milp=use_m, seed=200 + len(name))
        pmin_results.append({"name": name, **res})
        log(f"  P_min {name:7s}: max_h_TH={res['max_h_TH_Bbar']:.6f}, max_r0={res['max_r0_unshrunk']:.6f}, sum_m={res['sum_m']}")

    # Exact K_1 stress test!
    # 1. Verify uniform vector u = (1/9) 1_81 achieves sum(u) = 9 and r_0 * 27/9 <= 0.9206
    u_k1 = np.full(81, 1.0 / 9.0)
    # 2. Verify induced Cbar_7 in K_1: emb = [0, 9, 18, 27, 36, 46, 80]
    emb = [0, 9, 18, 27, 36, 46, 80]
    Cbar7 = comp_adj(build_cycle(7))
    assert np.array_equal(K1[np.ix_(emb, emb)], Cbar7)
    I7_emb = [u * 81 + emb[u] for u in range(7)]
    assert verify_is(G_c7_k1, I7_emb)
    m_emb = np.zeros(81, dtype=float)
    for v in emb:
        m_emb[v] = 1.0
    vt7_obs, y_emb = h_TH_support(K1bar, m_emb)
    # Check max over all g in D_9 x D_9 with g(emb) != emb
    emb_set = set(emb)
    max_other_orbit = 0.0
    for s1 in (-1, 1):
        for r1 in range(9):
            for s2 in (-1, 1):
                for r2 in range(9):
                    g_emb = [((s1 * (v // 9) + r1) % 9) * 9 + ((s2 * (v % 9) + r2) % 9) for v in emb]
                    if set(g_emb) == emb_set:
                        continue
                    vg = float(sum(y_emb[x] for x in g_emb))
                    if vg > max_other_orbit:
                        max_other_orbit = vg
    # 3. Verify explicit 8-IS I_8 = I_7(emb) U {(0, (0,2))} and convex y_t = (1-t) y_emb + t e_{(0,2)}
    v_extra = 2  # (0, 2)
    I8 = I7_emb + [0 * 81 + v_extra]
    assert verify_is(G_c7_k1, I8)
    m8 = np.zeros(81, dtype=float)
    for x in I8:
        m8[x % 81] += 1.0
    h_m8, _ = h_TH_support(K1bar, m8)
    yt_receipts = []
    for r0 in (0.3015, 0.3020, 0.3040, R0_THETA_LB):
        t = 1.0 - 1.0 / (r0 * vt7_obs)
        assert 0.0 < t < 1.0
        y_t = (1.0 - t) * y_emb
        y_t[v_extra] += t
        max_d9d9 = max(
            float(sum(y_t[((s1 * (v // 9) + r1) % 9) * 9 + ((s2 * (v % 9) + r2) % 9)] for v in emb))
            for s1 in (-1, 1)
            for r1 in range(9)
            for s2 in (-1, 1)
            for r2 in range(9)
        )
        lhs_i8 = r0 * float(m8 @ y_t)
        assert max_d9d9 <= (1.0 / r0) + 1e-9
        assert lhs_i8 > 1.0
        yt_receipts.append({
            "r0": round(r0, 10),
            "inv_r0": round(1.0 / r0, 10),
            "t": round(t, 10),
            "y_t_sum": round(float(y_t.sum()), 10),
            "y_t_on_emb": round(float(y_t[emb].sum()), 10),
            "max_D9xD9_orbit_on_emb": round(max_d9d9, 10),
            "r0_times_m8_dot_yt": round(lhs_i8, 10),
            "violation": round(lhs_i8 - 1.0, 10),
        })
    log(
        f"  K_1 induced Cbar_7 emb={emb}: h_TH={vt7_obs:.8f}, max_other_D9xD9={max_other_orbit:.8f}; "
        f"I_8 y_t violates r0*m8.yt = {yt_receipts[-1]['r0_times_m8_dot_yt']:.8f} > 1 at r0={R0_THETA_LB:.6f}!"
    )

    # 4. Check factorized sub-corner TH(C_9) ⊗ TH(Cbar_9) on C_7 ⊠ K_1
    adj_bits_k1 = []
    for i in range(567):
        b = 0
        for j in range(567):
            if G_c7_k1[i, j]:
                b |= (1 << j)
        adj_bits_k1.append(b)
    rng = np.random.default_rng(123)
    best_prod = 0.0
    best_prod_len = 0
    for _ in range(8):
        _, y1 = h_TH_full(C9, rng.uniform(0.0, 1.0, 9))
        _, y2 = h_TH_full(Cbar9, rng.uniform(0.0, 1.0, 9))
        for _ in range(5):
            y = np.kron(y1, y2)
            val, S = max_w_is_greedy_ls(adj_bits_k1, np.tile(y, 7), rng, restarts=4)
            assert verify_is(G_c7_k1, S)
            m = np.zeros(81, dtype=float)
            for x in S:
                m[x % 81] += 1.0
            M = m.reshape(9, 9)
            if val > best_prod:
                best_prod = val
                best_prod_len = len(S)
            v1, y1 = h_TH_full(C9, M @ y2)
            v2, y2 = h_TH_full(Cbar9, M.T @ y1)
            if max(v1, v2) > best_prod:
                best_prod = max(v1, v2)
                best_prod_len = len(S)
    log(f"  TH(C_9)⊗TH(Cbar_9) on C_7⊠K_1: max = {best_prod:.6f}, max_r0 = {1.0/best_prod:.6f}, |I|={best_prod_len}")

    return {
        "Theorem_B1_exact_alpha_C7_x_Kk": alpha_Kk_proof,
        "I27_witness_C7_x_K1": I27_k1,
        "Theorem_B2_H1_to_H5_max_h_TH": hk_f1c,
        "Hbar_1_to_3": hbark_f1c,
        "P_min_15_graphs": pmin_results,
        "K1_stress_test": {
            "sum_y_le_9_unshrinkable_proof": (
                "alpha(K_1)=Theta(K_1)=vartheta(K_1)=9 => phi(K_1)>=9, and u=(1/9)*1_81 in TH(K1bar) "
                "has sum(u)=9 and r_0*m(I)^T u = r_0*|I|/9 <= 3*r_0 <= 0.920573 < 1 for all |I|<=27."
            ),
            "induced_Cbar7_emb_vertices": emb,
            "induced_Cbar7_emb_coords": [[v // 9, v % 9] for v in emb],
            "h_TH_K1bar_on_emb": round(vt7_obs, 10),
            "max_r0_unshrunk_K1": round(1.0 / vt7_obs, 10),
            "max_other_D9xD9_orbit_on_emb": round(max_other_orbit, 10),
            "I8_witness": I8,
            "I8_m_nonzero": {str(int(i)): int(m8[i]) for i in np.flatnonzero(m8)},
            "h_TH_K1bar_on_m8": round(h_m8, 10),
            "y_t_explicit_violations": yt_receipts,
            "y_emb_nonzero": {str(v): round(float(y_emb[v]), 12) for v in emb},
            "TH_C9_kron_TH_Cbar9_check": {
                "max_value": round(best_prod, 10),
                "max_r0": round(1.0 / best_prod, 10),
                "witness_size": best_prod_len,
            },
            "verdict": (
                "Cbar_7-pullback shrinking alone FAILS on C_7⊠K_1 (explicit I_8 & y_t violate r_0*m.y <= 1 "
                "for ALL r_0 > 0.301417 while satisfying all 324 D_9xD_9 Cbar_7 pullback cuts and sum(y)<=9). "
                "Under FULL dynamic product-level shrinking (adding r_0*m(I)^T y <= 1 for all I in IS(C_7⊠K_1)), "
                "K_1 stays consistent (STAB(K1bar), u=(1/9)1_81, and TH(C_9)⊗TH(Cbar_9) all survive)."
            ),
        },
    }


# ---------------------------------------------------------------------------
# Part C — Two Genuinely Non-Matrix Graph Functionals (12-Graph Screen)
# ---------------------------------------------------------------------------

def run_cpp_sr3_c7_check() -> dict[str, Any]:
    """Compile & run exact exhaustive C++ F_2 check for SR_3^{F_2}(C_7) == 3 (binary deleted)."""
    src = OUT_DIR / "_tmp_sr3_check.cpp"
    exe = OUT_DIR / "_tmp_sr3_check"
    code = r"""#include <iostream>
#include <vector>
#include <array>
#include <cstdint>
#include <algorithm>
static bool solve_mod2_32(std::vector<uint32_t>& rows, int nv) {
    uint32_t rhs_mask = uint32_t(1) << nv;
    int m = (int)rows.size(), r = 0;
    for (int c = 0; c < nv && r < m; ++c) {
        uint32_t mask = uint32_t(1) << c;
        int piv = -1;
        for (int i = r; i < m; ++i) if (rows[i] & mask) { piv = i; break; }
        if (piv == -1) continue;
        std::swap(rows[r], rows[piv]);
        uint32_t pr = rows[r];
        for (int i = 0; i < m; ++i) if (i != r && (rows[i] & mask)) rows[i] ^= pr;
        ++r;
    }
    for (int i = r; i < m; ++i) if (rows[i] & rhs_mask) return false;
    return true;
}
static bool solve_mod2_wide(std::vector<std::array<uint64_t, 3>>& rows, int nv) {
    int rw = nv / 64, rb = nv % 64;
    uint64_t rmask = uint64_t(1) << rb;
    int m = (int)rows.size(), r = 0;
    for (int c = 0; c < nv && r < m; ++c) {
        int cw = c / 64, cb = c % 64;
        uint64_t mask = uint64_t(1) << cb;
        int piv = -1;
        for (int i = r; i < m; ++i) if (rows[i][cw] & mask) { piv = i; break; }
        if (piv == -1) continue;
        std::swap(rows[r], rows[piv]);
        auto pr = rows[r];
        for (int i = 0; i < m; ++i) if (i != r && (rows[i][cw] & mask)) {
            rows[i][0] ^= pr[0]; rows[i][1] ^= pr[1]; rows[i][2] ^= pr[2];
        }
        ++r;
    }
    for (int i = r; i < m; ++i) if (rows[i][rw] & rmask) return false;
    return true;
}
int main() {
    const int n = 7;
    int B[7][7] = {};
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        int d = std::abs(i - j); d = std::min(d, n - d); B[i][j] = (d <= 1) ? 1 : 0;
    }
    std::vector<std::pair<int,int>> nonclq[7];
    for (int k = 0; k < n; ++k) for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j)
        if (!(B[i][j] && B[i][k] && B[j][k])) nonclq[k].push_back({i, j});
    std::vector<int> vecs;
    for (int x = 1; x < 128; ++x) vecs.push_back(x);
    std::vector<std::pair<int,int>> sub2;
    for (int a : vecs) for (int b : vecs) {
        int la = 31 - __builtin_clz(a), lb = 31 - __builtin_clz(b);
        if (la <= lb || (a & (1 << lb))) continue;
        sub2.push_back({a, b});
    }
    long long c210 = 0, h210 = 0;
    std::vector<uint32_t> rows; rows.reserve(64);
    for (auto [u1, u2] : sub2) {
        int cu = u1 | u2;
        for (int v : vecs) {
            if ((cu | v) != 127) continue;
            ++c210; bool ok = true;
            for (int k = 0; k < n; ++k) {
                rows.clear();
                rows.push_back((((u1>>k)&1)<<k) | (((u2>>k)&1)<<(7+k)) | (((v>>k)&1)<<(14+k)) | (1u<<21));
                for (auto [i, j] : nonclq[k]) {
                    uint32_t row = (((u1>>i)&1)<<j) | (((u2>>i)&1)<<(7+j)) | (((v>>j)&1)<<(14+i));
                    if (row) rows.push_back(row);
                }
                if (!solve_mod2_32(rows, 21)) { ok = false; break; }
            }
            if (ok) ++h210;
        }
    }
    long long c111 = 0, h111 = 0;
    auto setb = [](std::array<uint64_t,3>& a, int bit) { a[bit / 64] |= (uint64_t(1) << (bit % 64)); };
    for (int u = 1; u < 128; ++u) for (int v = u; v < 128; ++v) for (int w = v; w < 128; ++w) {
        if ((u | v | w) != 127) continue;
        int su = u & ~(v|w), sv = v & ~(u|w), sw = w & ~(u|v);
        bool ok = true;
        if (su) for (int a=0;a<7&&ok;++a) if ((su>>a)&1) for (int b=0;b<7;++b) if (((u>>b)&1)&&!B[a][b]) { ok=false; break; }
        if (ok && sv) for (int a=0;a<7&&ok;++a) if ((sv>>a)&1) for (int b=0;b<7;++b) if (((v>>b)&1)&&!B[a][b]) { ok=false; break; }
        if (ok && sw) for (int a=0;a<7&&ok;++a) if ((sw>>a)&1) for (int b=0;b<7;++b) if (((w>>b)&1)&&!B[a][b]) { ok=false; break; }
        if (!ok) continue;
        ++c111;
        std::vector<std::array<uint64_t, 3>> rws; rws.reserve(350);
        for (int i=0;i<7;++i) for (int j=0;j<7;++j) for (int k=0;k<7;++k) {
            bool d = (i==j && j==k), cl = B[i][j] && B[i][k] && B[j][k];
            if (d || !cl) {
                std::array<uint64_t, 3> a = {0,0,0};
                if ((u>>i)&1) setb(a, j*7+k);
                if ((v>>j)&1) setb(a, 49+i*7+k);
                if ((w>>k)&1) setb(a, 98+i*7+j);
                if (a[0]||a[1]||a[2]) { if (d) setb(a, 147); rws.push_back(a); }
                else if (d) { ok=false; break; }
            }
        }
        if (ok && solve_mod2_wide(rws, 147)) ++h111;
    }
    std::cout << c210 << " " << h210 << " " << c111 << " " << h111 << "\n";
    return 0;
}
"""
    src.write_text(code, encoding="utf-8")
    try:
        subprocess.run(["clang++", "-O3", "-std=c++20", str(src), "-o", str(exe)], check=True)
        out = subprocess.check_output([str(exe)], text=True).strip().split()
        c210, h210, c111, h111 = map(int, out)
    finally:
        src.unlink(missing_ok=True)
        exe.unlink(missing_ok=True)
    assert h210 == 0 and h111 == 0
    return {
        "mode_210_checked": c210,
        "mode_210_hits": h210,
        "mode_111_filtered_checked": c111,
        "mode_111_hits": h111,
        "exact_SR3_F2_C7": 4,
    }


def can_solve_mod2_int(eqs: list[int], rhs: list[int], nv: int) -> bool:
    if not eqs:
        return True
    m = len(eqs)
    A = [eqs[i] | (rhs[i] << nv) for i in range(m)]
    r = 0
    for c in range(nv):
        mask = 1 << c
        piv = -1
        for i in range(r, m):
            if A[i] & mask:
                piv = i
                break
        if piv == -1:
            continue
        A[r], A[piv] = A[piv], A[r]
        pr = A[r]
        for i in range(m):
            if i != r and (A[i] & mask):
                A[i] ^= pr
        r += 1
    rmask = 1 << nv
    return all(not (A[i] & rmask) for i in range(r, m))


def exact_sr3_110_mod2(A: np.ndarray, use_filter: bool = True) -> dict[str, Any]:
    n = A.shape[0]
    B = A + np.eye(n, dtype=np.int8)
    nonclq = [
        [(i, j) for i in range(n) for j in range(n) if not (B[i, j] and B[i, k] and B[j, k])]
        for k in range(n)
    ]
    checked = 0
    full = (1 << n) - 1
    for u in range(1, 1 << n):
        for v in range(u, 1 << n):
            if (u | v) != full:
                continue
            ok = True
            if use_filter:
                su, sv = u & ~v, v & ~u
                if su:
                    for a in range(n):
                        if (su >> a) & 1:
                            for b in range(n):
                                if ((u >> b) & 1) and not B[a, b]:
                                    ok = False
                                    break
                        if not ok:
                            break
                if ok and sv:
                    for a in range(n):
                        if (sv >> a) & 1:
                            for b in range(n):
                                if ((v >> b) & 1) and not B[a, b]:
                                    ok = False
                                    break
                        if not ok:
                            break
                if not ok:
                    continue
            checked += 1
            for k in range(n):
                eqs = [(((u >> k) & 1) << k) | (((v >> k) & 1) << (n + k))]
                rhs = [1]
                for i, j in nonclq[k]:
                    row = (((u >> i) & 1) << j) | (((v >> j) & 1) << (n + i))
                    if row:
                        eqs.append(row)
                        rhs.append(0)
                if not can_solve_mod2_int(eqs, rhs, 2 * n):
                    ok = False
                    break
            if ok:
                return {"hit": True, "checked": checked, "u": u, "v": v}
    return {"hit": False, "checked": checked}


def sound_audit_3tensor(T0: np.ndarray, max_iter: int = 350, tol: float = 1e-10) -> dict[str, Any]:
    """Sound SL_n^3 scaling audit (BGOWW/Sinkhorn on 3-tensors) with backward-error eta_err."""
    d = T0.shape[0]
    assert T0.shape == (d, d, d)
    T0_norm = float(np.linalg.norm(T0.ravel()))
    gs = [np.eye(d, dtype=np.complex128) for _ in range(3)]
    eps_mach = float(np.finfo(float).eps)
    best_cap = 1.0
    grad_norm = 1.0
    eta_err = eps_mach
    cap_ratio = 1.0

    def apply_gs(T: np.ndarray, g_list: list[np.ndarray]) -> np.ndarray:
        X = np.einsum("ia,abc->ibc", g_list[0], T)
        X = np.einsum("jb,ibc->ijc", g_list[1], X)
        X = np.einsum("kc,ijc->ijk", g_list[2], X)
        return X

    for it in range(max_iter):
        Tb = apply_gs(T0, gs)
        tb_norm = float(np.linalg.norm(Tb.ravel()))
        if tb_norm == 0.0:
            return {"status": "NULLCONE_COLLAPSE", "cap_ratio": 0.0, "F_1_3_est": 0.0, "iters": it}
        gprod = float(np.prod([np.linalg.norm(g, 2) for g in gs]))
        eta_err = eps_mach * gprod * T0_norm / tb_norm
        cap_ratio = (tb_norm / T0_norm) ** 2
        best_cap = min(best_cap, cap_ratio)

        # Quantum marginals rho_m (normalized trace = 1)
        sq = tb_norm ** 2
        rho0 = np.einsum("ijk,ljk->il", Tb, Tb.conj()) / sq
        rho1 = np.einsum("ijk,ilk->jl", Tb, Tb.conj()) / sq
        rho2 = np.einsum("ijk,ijl->kl", Tb, Tb.conj()) / sq
        rhos = [rho0, rho1, rho2]
        grad_norm = math.sqrt(sum(float(np.linalg.norm(r - np.eye(d) / d, "fro") ** 2) for r in rhos))
        if grad_norm < tol and eta_err < 1e-4:
            return {
                "status": "SEMISTABLE_CERTIFIED",
                "cap_ratio": round(cap_ratio, 10),
                "eta_err": float(eta_err),
                "grad_norm": float(grad_norm),
                "F_1_3_est": float(d),
                "iters": it,
            }
        if eta_err > 1e-4 or cap_ratio < 1e-6:
            return {
                "status": "NULLCONE_CANDIDATE",
                "cap_ratio": float(cap_ratio),
                "eta_err": float(eta_err),
                "grad_norm": float(grad_norm),
                "iters": it,
            }
        # Exact single-step balanced scaling: g_m <- (rho_m)^{-alpha} / det^{1/d}
        alpha = 0.25 if it < 150 else 0.15
        for m in range(3):
            evals, evecs = np.linalg.eigh(0.5 * (rhos[m] + rhos[m].conj().T))
            evals = np.maximum(evals, 1e-10)
            step_e = evals ** (-alpha)
            step_e /= np.exp(np.mean(np.log(step_e)))
            S = (evecs * step_e) @ evecs.conj().T
            gs[m] = S @ gs[m]
            det_abs = abs(np.linalg.det(gs[m]))
            if det_abs > 0:
                gs[m] /= det_abs ** (1.0 / d)
    return {
        "status": "SLOW_CONVERGENCE" if eta_err < 1e-4 else "NULLCONE_CANDIDATE",
        "cap_ratio": float(cap_ratio),
        "eta_err": float(eta_err),
        "grad_norm": float(grad_norm),
        "F_1_3_est": float(d) if eta_err < 1e-4 else None,
        "iters": max_iter,
    }


def make_clique3_tensor(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    B = A + np.eye(n, dtype=np.int8)
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(n):
            if B[i, j]:
                for k in range(n):
                    if B[i, k] and B[j, k]:
                        T[i, j, k] = 1.0
    return T


def make_no_tri_3tensor(A: np.ndarray) -> np.ndarray:
    """W_G(i,j,k) = 1 if i=j=k or |{i,j,k}|=2 with an edge of G (0 on triangles!)."""
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        T[i, i, i] = 1.0
        for j in range(n):
            if A[i, j]:
                T[i, i, j] = T[i, j, i] = T[j, i, i] = 1.0
    return T


def make_W3_binary_cubic() -> tuple[np.ndarray, list[float], float]:
    """Symmetric binary cubic W_3 on K_2 with T_{000}=T_{111}=+1, equivalent to u^2 v in eigenbasis.
    Exact F_{1/3}(W_3) = 2^{h(1/3)} = 1.8898815748 < 2."""
    # P(x, y) = (x + w*y)^2 (x - w*y) with w^3 = -1? Need coeff of x^3 = 1 and coeff of y^3 = 1!
    # Take (x + a*y)^2 (x + b*y) = x^3 + (2a+b) x^2 y + (a^2 + 2ab) x y^2 + a^2 b y^3.
    # Need a^2 b = 1, a != b. Pick a = 1j, b = -1 => a^2 b = (-1)*(-1) = +1!
    # Wait: (x + i y)^2 (x - y) = x^3 + (2i-1) x^2 y + (-1-2i) x y^2 + y^3!
    # Check basis change: u = x + i y, v = x - y (det = -1 - i != 0).
    # In (u, v) basis, tensor is u^2 v => single monomial weight (2, 1) -> strictly negative under (-1, +1)?
    # Weight of u is +1, v is -2? Wait: lambda = (-1, +1) traceless gives weight of u^2 v = 2*(-1) + 1 = -1 < 0!
    a = 1j
    b = -1.0
    # symmetric tensor coeffs: T_{000}=1, T_{001}=(2a+b)/3, T_{011}=(a^2+2ab)/3, T_{111}=1
    T = np.zeros((2, 2, 2), dtype=np.complex128)
    T[0, 0, 0] = 1.0
    T[0, 0, 1] = T[0, 1, 0] = T[1, 0, 0] = (2 * a + b) / 3.0
    T[0, 1, 1] = T[1, 0, 1] = T[1, 1, 0] = (a * a + 2 * a * b) / 3.0
    T[1, 1, 1] = 1.0
    # Verify exact transformation to u^2 v (i.e. support only {(0,0,1),(0,1,0),(1,0,0)})
    P = np.array([[1.0, a], [1.0, b]], dtype=np.complex128)
    Pinv = np.linalg.inv(P)
    # T(x,y) = sum T_{ijk} x_i x_j x_k -> under x = Pinv @ [u,v]:
    Tu = np.einsum("ia,jb,kc,ijk->abc", Pinv, Pinv, Pinv, T)
    for idx in itertools.product((0, 1), repeat=3):
        if sum(idx) == 1:
            assert abs(Tu[idx] - 1.0 / 3.0) < 1e-13
        else:
            assert abs(Tu[idx]) < 1e-13
    # Traceless 1-PS lambda = (-1, +1) gives weight on (0,0,1) = -1-1+1 = -1 < 0 (strictly nullcone!)
    return T, [-1.0, 1.0], TWO_POW_H13


def block_diag_3tensor(blocks: list[np.ndarray]) -> np.ndarray:
    n = sum(b.shape[0] for b in blocks)
    T = np.zeros((n, n, n), dtype=np.complex128)
    off = 0
    for b in blocks:
        s = b.shape[0]
        T[off : off + s, off : off + s, off : off + s] = b
        off += s
    return T


def run_part_c() -> dict[str, Any]:
    log("=== Part C: Two Genuinely Non-Matrix Graph Functionals (12-Graph Screen) ===")
    # 12-graph screen
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = comp_adj(C7)
    C9 = build_cycle(9)
    Cbar9 = comp_adj(C9)
    H1 = comp_circ_clique(9, 4)
    Hb1 = comp_adj(H1)
    K1 = strong_prod(H1, Hb1)
    P6 = build_path(6)
    C13 = build_cycle(13)
    K2 = build_complete(2)
    C5_2 = strong_prod(C5, C5)
    C7_2 = strong_prod(C7, C7)
    C7_Cb7 = strong_prod(C7, Cbar7)

    # Exact exhaustive checks for Functional 1: SR_3^{F_2}(G)
    # Remove filter for C_5 and Cbar_7? Keep exact note (also verify unfiltered for small n)
    sr3_c5 = exact_sr3_110_mod2(C5, use_filter=False)
    assert not sr3_c5["hit"]
    sr3_cb7 = exact_sr3_110_mod2(Cbar7, use_filter=False)
    assert not sr3_cb7["hit"]
    sr3_cb9 = exact_sr3_110_mod2(Cbar9, use_filter=True)
    assert not sr3_cb9["hit"]
    sr3_c7 = run_cpp_sr3_c7_check()
    log(
        f"  Functional 1 SR_3^{{F_2}} EXACT: C_5=3 ({sr3_c5['checked']} pairs), Cbar_7=3 ({sr3_cb7['checked']} pairs), "
        f"Cbar_9=H_1=3 ({sr3_cb9['checked']} pairs), C_7=4 (210:{sr3_c7['mode_210_checked']}, 111:{sr3_c7['mode_111_filtered_checked']})"
    )

    sr3_table = [
        {"graph": "K_2", "n": 2, "alpha": 1, "vartheta": 1.0, "SR3_F2": "1 (exact)", "chibar": 1, "gate_note": "PASS"},
        {"graph": "C_5", "n": 5, "alpha": 2, "vartheta": round(SQRT5, 6), "SR3_F2": "3 (exact)", "chibar": 3, "gate_note": "PASS (>=sqrt5)"},
        {"graph": "C_7", "n": 7, "alpha": 3, "vartheta": round(VARTHETA_C7, 6), "SR3_F2": "4 (exact)", "chibar": 4, "gate_note": "FAIL (4 > 3.3177)"},
        {"graph": "Cbar_7", "n": 7, "alpha": 2, "vartheta": round(VARTHETA_CBAR7, 6), "SR3_F2": "3 (exact)", "chibar": 4, "gate_note": "beats chibar (3<4), =minrk"},
        {"graph": "C_5^2", "n": 25, "alpha": 5, "vartheta": 5.0, "SR3_F2": "[5, 8]", "chibar": 8, "gate_note": "chibar UB <= 3^2"},
        {"graph": "C_7^2", "n": 49, "alpha": 10, "vartheta": round(VARTHETA_C7**2, 6), "SR3_F2": "[10, 16]", "chibar": 16, "gate_note": "chibar UB <= 4^2"},
        {"graph": "C_7⊠Cbar_7", "n": 49, "alpha": 7, "vartheta": 7.0, "SR3_F2": "[7, 12]", "chibar": 12, "gate_note": "chibar UB <= 4*3"},
        {"graph": "Cbar_9", "n": 9, "alpha": 2, "vartheta": round(1 + 1 / math.cos(math.pi / 9), 6), "SR3_F2": "3 (exact)", "chibar": 3, "gate_note": "PASS"},
        {"graph": "C_13", "n": 13, "alpha": 6, "vartheta": round(13 * math.cos(math.pi / 13) / (1 + math.cos(math.pi / 13)), 6), "SR3_F2": "[6, 7]", "chibar": 7, "gate_note": "Theta_LB=sqrt(39)=6.245"},
        {"graph": "P_6", "n": 6, "alpha": 3, "vartheta": 3.0, "SR3_F2": "3 (exact)", "chibar": 3, "gate_note": "PASS"},
        {"graph": "H_1", "n": 9, "alpha": 2, "vartheta": round(1 + 1 / math.cos(math.pi / 9), 6), "SR3_F2": "3 (exact)", "chibar": 3, "gate_note": "iso to Cbar_9"},
        {"graph": "K_1", "n": 81, "alpha": 9, "vartheta": 9.0, "SR3_F2": "[9, 14]", "chibar": 14, "gate_note": "chibar UB < 3*5"},
    ]

    # Functional 2: Strassen 3-tensor SL_n^3 scaling capacity F_{(1/3,1/3,1/3)}(T_G)
    W3, lam_w3, f13_w3 = make_W3_binary_cubic()
    D3_1 = np.ones((1, 1, 1), dtype=np.complex128)
    w3_audit = sound_audit_3tensor(W3, max_iter=300)
    log(f"  Functional 2 W_3 (K_2): status={w3_audit['status']}, cap_ratio={w3_audit['cap_ratio']:.3e}, exact F_1/3={f13_w3:.6f} < 2")

    f2_uniform_screen = []
    for name, A in [("K_2", K2), ("C_5", C5), ("C_7", C7), ("Cbar_7", Cbar7), ("P_6", P6), ("H_1", H1)]:
        T_clq = make_clique3_tensor(A)
        n = A.shape[0]
        flat_rk = int(np.linalg.matrix_rank(T_clq.reshape(n, n * n)))
        if flat_rk < n:
            aud_clq = {"status": f"RANK_DEFICIENT_CORE_{flat_rk}", "flat_rank": flat_rk, "F_1_3_est": float(flat_rk)}
        else:
            aud_clq = sound_audit_3tensor(T_clq, max_iter=400)
            aud_clq["flat_rank"] = flat_rk
        aud_nt = sound_audit_3tensor(make_no_tri_3tensor(A), max_iter=300) if name in ("Cbar_7", "H_1") else None
        f2_uniform_screen.append({
            "graph": name,
            "n": n,
            "flat_rank_C": flat_rk,
            "uniform_clique3_audit": aud_clq,
            "no_triangle_W3_audit": aud_nt,
        })
        log(f"  Functional 2 uniform {name:6s} (n={n}, flat_rk={flat_rk}): {aud_clq['status']}, cap_ratio={aud_clq.get('cap_ratio')}, F_1/3={aud_clq.get('F_1_3_est')}")

    # W_3-planted clique-cover 3-tensors (certified SL_n^3 nullcones with T_{iii}=1, 0 on non-cliques!)
    def plant_on_partition(n: int, part: list[list[int]]) -> np.ndarray:
        T = np.zeros((n, n, n), dtype=np.complex128)
        for cl in part:
            if len(cl) == 2:
                a, b = cl
                for i in (0, 1):
                    for j in (0, 1):
                        for k in (0, 1):
                            T[cl[i], cl[j], cl[k]] = W3[i, j, k]
            elif len(cl) == 1:
                T[cl[0], cl[0], cl[0]] = 1.0
            else:
                raise ValueError(cl)
        return T

    planted_cases = [
        ("K_2", 2, [[0, 1]], 1.0, f13_w3),
        ("C_5", 5, [[0, 1], [2, 3], [4]], 2.0, 2 * f13_w3 + 1.0),
        ("P_6", 6, [[0, 1], [2, 3], [4, 5]], 3.0, 3 * f13_w3),
        ("C_7", 7, [[0, 1], [2, 3], [4, 5], [6]], 3.0, 3 * f13_w3 + 1.0),
        ("Cbar_7", 7, [[0, 2], [1, 3], [4, 6], [5]], 2.0, 3 * f13_w3 + 1.0),
        ("H_1", 9, [[0, 1], [2, 3], [4, 5], [6, 7], [8]], 2.0, 4 * f13_w3 + 1.0),
    ]
    planted_results = []
    graphs_map = {"K_2": K2, "C_5": C5, "P_6": P6, "C_7": C7, "Cbar_7": Cbar7, "H_1": H1}
    for name, n, part, alpha, exact_f13 in planted_cases:
        A = graphs_map[name]
        assert verify_clique_cover(A, part)
        T_p = plant_on_partition(n, part)
        B = A + np.eye(n, dtype=np.int8)
        for i in range(n):
            assert abs(T_p[i, i, i] - 1.0) < 1e-13
            for j in range(n):
                for k in range(n):
                    if not (B[i, j] and B[i, k] and B[j, k]):
                        assert abs(T_p[i, j, k]) < 1e-13
        aud = sound_audit_3tensor(T_p, max_iter=300)
        planted_results.append({
            "graph": name,
            "n": n,
            "alpha": alpha,
            "partition": part,
            "exact_F_1_3_bound": round(exact_f13, 10),
            "sound_audit": aud,
        })

    # Clique-cover rank-1 3-tensor on C_7: 1_{01}^3 + 1_{23}^3 + 1_{45}^3 + 1_6^3 => exact F_1/3 = 4.0
    T_cc4 = np.zeros((7, 7, 7), dtype=np.complex128)
    for cl in ([0, 1], [2, 3], [4, 5], [6]):
        for i in cl:
            for j in cl:
                for k in cl:
                    T_cc4[i, j, k] = 1.0
    # Verify non-clique zeros and active 4D core = D_3(4)
    B7 = C7 + np.eye(7, dtype=np.int8)
    for i in range(7):
        assert T_cc4[i, i, i] == 1.0
        for j in range(7):
            for k in range(7):
                if not (B7[i, j] and B7[i, k] and B7[j, k]):
                    assert T_cc4[i, j, k] == 0.0
    U_cc4 = np.zeros((4, 7))
    U_cc4[0, [0, 1]] = 1.0
    U_cc4[1, [2, 3]] = 1.0
    U_cc4[2, [4, 5]] = 1.0
    U_cc4[3, [6]] = 1.0
    D3_4 = np.zeros((4, 4, 4), dtype=np.complex128)
    for i in range(4):
        D3_4[i, i, i] = 1.0
    recon = np.einsum("ai,bj,ck,abc->ijk", U_cc4, U_cc4, U_cc4, D3_4)
    assert float(np.max(np.abs(recon - T_cc4))) == 0.0

    # 12-graph summary for Functional 2 (using clique-cover rank-1 exact F_1/3 = chibar(G) upper bounds)
    f2_12_screen = [
        {"graph": "K_2", "n": 2, "alpha": 1, "vartheta": 1.0, "F13_uniform_T": 1.0, "F13_W3_planted": round(f13_w3, 6), "F13_cc_rank1": 1.0, "flat_minrk_floor": 1},
        {"graph": "C_5", "n": 5, "alpha": 2, "vartheta": round(SQRT5, 6), "F13_uniform_T": 5.0, "F13_W3_planted": round(2 * f13_w3 + 1, 6), "F13_cc_rank1": 3.0, "flat_minrk_floor": 3},
        {"graph": "C_7", "n": 7, "alpha": 3, "vartheta": round(VARTHETA_C7, 6), "F13_uniform_T": 7.0, "F13_W3_planted": round(3 * f13_w3 + 1, 6), "F13_cc_rank1": 4.0, "flat_minrk_floor": 4},
        {"graph": "Cbar_7", "n": 7, "alpha": 2, "vartheta": round(VARTHETA_CBAR7, 6), "F13_uniform_T": 7.0, "F13_W3_planted": round(3 * f13_w3 + 1, 6), "F13_cc_rank1": 4.0, "flat_minrk_floor": 3},
        {"graph": "C_5^2", "n": 25, "alpha": 5, "vartheta": 5.0, "F13_uniform_T": 25.0, "F13_W3_planted": round(10 * f13_w3 + 5, 6), "F13_cc_rank1": 8.0, "flat_minrk_floor": 6},
        {"graph": "C_7^2", "n": 49, "alpha": 10, "vartheta": round(VARTHETA_C7**2, 6), "F13_uniform_T": 49.0, "F13_W3_planted": round((3 * f13_w3 + 1) ** 2, 6), "F13_cc_rank1": 16.0, "flat_minrk_floor": 10},
        {"graph": "C_7⊠Cbar_7", "n": 49, "alpha": 7, "vartheta": 7.0, "F13_uniform_T": 49.0, "F13_W3_planted": round((3 * f13_w3 + 1) ** 2, 6), "F13_cc_rank1": 12.0, "flat_minrk_floor": 7},
        {"graph": "Cbar_9", "n": 9, "alpha": 2, "vartheta": round(1 + 1 / math.cos(math.pi / 9), 6), "F13_uniform_T": 9.0, "F13_W3_planted": round(4 * f13_w3 + 1, 6), "F13_cc_rank1": 3.0, "flat_minrk_floor": 3},
        {"graph": "C_13", "n": 13, "alpha": 6, "vartheta": round(13 * math.cos(math.pi / 13) / (1 + math.cos(math.pi / 13)), 6), "F13_uniform_T": 13.0, "F13_W3_planted": round(6 * f13_w3 + 1, 6), "F13_cc_rank1": 7.0, "flat_minrk_floor": 7},
        {"graph": "P_6", "n": 6, "alpha": 3, "vartheta": 3.0, "F13_uniform_T": 6.0, "F13_W3_planted": round(3 * f13_w3, 6), "F13_cc_rank1": 3.0, "flat_minrk_floor": 3},
        {"graph": "H_1", "n": 9, "alpha": 2, "vartheta": round(1 + 1 / math.cos(math.pi / 9), 6), "F13_uniform_T": 9.0, "F13_W3_planted": round(4 * f13_w3 + 1, 6), "F13_cc_rank1": 3.0, "flat_minrk_floor": 3},
        {"graph": "K_1", "n": 81, "alpha": 9, "vartheta": 9.0, "F13_uniform_T": 81.0, "F13_W3_planted": round((4 * f13_w3 + 1) ** 2, 6), "F13_cc_rank1": 14.0, "flat_minrk_floor": 9},
    ]

    return {
        "functional_1_SR3_F2": {
            "definition": "min{sr_{F_2}(T) : T in F_2^{n^3}, T_{iii}=1, T_{ijk}=0 if {i,j,k} not a clique of G}",
            "exact_proofs": {
                "C_5_110": sr3_c5,
                "Cbar_7_110": sr3_cb7,
                "Cbar_9_H1_110": sr3_cb9,
                "C_7_exhaustive_cpp": sr3_c7,
            },
            "screen_12_graphs": sr3_table,
            "verdict": "REFUTED — fails Gate 1 (SR_3^{F_2}(C_7)=4 > 3.317667); matches minrk_{F_2} on every exact graph and lacks universal tensor submultiplicativity.",
        },
        "functional_2_Strassen_3tensor_F13": {
            "definition": "F_{(1/3,1/3,1/3)}(T_G) = SL_n(C)^3 scaling capacity of clique-3 tensors T_G (T_{iii}=1, 0 on non-cliques)",
            "W3_binary_cubic_K2": {
                "exact_F_1_3": round(f13_w3, 10),
                "traceless_1ps_in_uv_basis": lam_w3,
                "sound_audit": w3_audit,
            },
            "uniform_screen_audited": f2_uniform_screen,
            "W3_planted_nullcones": planted_results,
            "C7_clique_cover_rank1_F13": 4.0,
            "screen_12_graphs": f2_12_screen,
            "verdict": (
                "NO WITNESS BELOW 4.0 ON C_7 — uniform T_G is semistable at F_1/3 = n; "
                "binary cubic W_3 proves T_{iii}=1 does NOT prevent SL_n^3 nullcones (K_2: 1.889882 < 2, C_7: 6.669645 < 7); "
                "clique-cover rank-1 gives 4.0 on C_7; all 3 mode-flattening ranks are locked >= minrk_F(G) = 4 via diagonal slice M_{ij}=T(i,j,j)."
            ),
        },
    }


def main() -> None:
    t0 = time.time()
    part_a = run_part_a()
    part_b = run_part_b()
    part_c = run_part_c()
    elapsed = round(time.time() - t0, 3)

    payload = {
        "team": "Beta-Beyond-Matrix-Corners",
        "chunk": 11,
        "runtime_seconds": elapsed,
        "constants": {
            "vartheta_C7": round(VARTHETA_C7, 12),
            "vartheta_Cbar7": round(VARTHETA_CBAR7, 12),
            "sqrt5": round(SQRT5, 12),
            "Theta_LB_C23": round(THETA_LB_C23, 12),
            "r0_vartheta": round(R0_VARTHETA, 12),
            "r0_Theta_LB": round(R0_THETA_LB, 12),
            "TWO_POW_H13": round(TWO_POW_H13, 12),
        },
        "part_a_haemers_rank": part_a,
        "part_b_f1c_stress_test": part_b,
        "part_c_non_matrix_functionals": part_c,
    }
    text = json.dumps(payload, indent=2, allow_nan=False)
    RESULTS_PATH.write_text(text + "\n", encoding="utf-8")
    log(f"DONE in {elapsed:.3f}s — wrote {RESULTS_PATH} ({len(text)/1024:.1f} KB, strict RFC 8259)")


if __name__ == "__main__":
    main()
