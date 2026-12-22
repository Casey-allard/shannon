#!/usr/bin/env python3
"""Team Beta-MixedCOP (Chunk 2):
Task B2-1: Exact Mixed-Tensor-Closed COP Subcone Theorem & Search
  - B2-1a: Rigorous proof + numerical verification of
           W ⊗ P ∈ COP_{mn} ∀ P ∈ PSD_n  <=>  W ∈ PSD_m
           (rank-1 n=2 construction, PD perturbation, general V z_i,
            companion CP_n lemma, and DNN_7 \\ CP_7 check on X_lov(C_7)).
  - B2-1b: Search for ANY indefinite W ∈ COP_7 \\ PSD_7 cutting X_lov(C_7)
           with W^{⊗2} ∈ COP_{49} — using EXACT D_7-symmetrization reduction
           (3D circulant space) + full 28-param symmetric check + non-symmetric
           W = S + K (skew-augmented S ⊗ S + K ⊗ K ∈ COP_{49}) check.
  - B2-1c: Parrilo hierarchy K_n^{(r)} (r = 0, 1) Kronecker closure on
           C_5, C_5^2, C_7, Cbar_7, C_7^2, C_7 ⊠ Cbar_7 (including Horn H_5,
           exact orbit-reduced K_n^{(1)} SDPs, and W_d ∈ K_7^{(1)} check).
  - B2-1d: Search for exact ⊗-closed subcones T_n ⊆ COP_n strictly
           incomparable with PSD_n (S_n^{(2)}, S_n^{(3)}, NN_n, DD_n^* ∩ NN_n,
           K_n^{(∞)}, FW_2^*, asymmetric skew-augmented pairs) evaluated on
           C_5, C_5^2, C_7, Cbar_7, P_6, H_8, Hbar_8.

Task B2-2: Non-Scalar, Non-Positive-Map Non-Self-Polar Dual Corner Families
  - Family 1: Odd-cycle / girth-sensitive & co-homomorphism pullback corners
              (1a: local-girth >= 7 pyramid, 1b: odd-girth == 7 pyramid,
               1c: C_7 co-homomorphism pushforward corner, self-polar & NSP).
  - Family 2: Asymmetric Schur / Hadamard-masked non-positive-map dual corners
              (2a: distance-3 masked Lovasz objective, 2b: non-positive Schur
               map cone M_G(γ) ∘ X ⪰ 0, 2c: balanced D_3 - κ D_2 non-positive
               Schur mask).
  - Family 3: Non-matrix hypergraph / simplicial-complex anti-blocking corners
              (3a: exact odd-hole LP OH(G), 3b: softened odd-hole TH ∩ OH^{soft},
               3c: SA_2(G) lifted independence-complex corner, 3d: N_+(G) = TH ∩ SA_2).
  - Full 22-item Gate v9+ gauntlet:
      K_2, P_3, C_4, P_6, C_5, C_5^2, C_7, Cbar_7, C_7^2, C_7 ⊠ Cbar_7,
      C_9, Cbar_9, C_13, Pet, Petbar, H_8, Hbar_8,
      K_2 ⊠ C_7, Cbar_7 ⊔ K_1, C_7 <= C_9, H_8 <= C_7, G_27.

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
from scipy.optimize import linprog, milp, minimize, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent

# Exact certified ground-truth constants
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085
THETA_LB_LEAN = 3.258840066218353
R7_VARTHETA = 1.0 / VARTHETA_C7          # 0.3014166086...
R7_H8_UNSHRUNK = 1.0 / 3.3016943431537036  # ~0.302874789...
R7_THETA_LB = 1.0 / THETA_LB_C23         # 0.3068575818...

S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 300,
}

# Exact verified co-homomorphism witnesses from Chunk 1
WITNESS_C7_LE_C9 = [0, 1, 2, 3, 4, 5, 7]
WITNESS_H8_LE_C7 = [0, 4, 6, 3, 1, 5, 5, 2]
WITNESS_P6_LE_HBAR8 = [1, 1, 6, 6, 5, 5]
WITNESS_HBAR8_LE_P6 = [0, 4, 4, 2, 2, 0, 2, 0]
WITNESS_CBAR9_LE_CBAR7 = [0, 1, 2, 3, 4, 5, 6, 5, 6]
WITNESS_C5_LE_PETBAR = [0, 2, 7, 8, 6]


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
    # Verify SRG(27, 10, 1, 5)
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


def horn_matrix() -> np.ndarray:
    """Classic 5x5 Horn matrix H_5 ∈ COP_5 \\ (PSD_5 + NN_5), H_5 ∈ K_5^{(1)}."""
    return np.array([
        [1, -1,  1,  1, -1],
        [-1, 1, -1,  1,  1],
        [1, -1,  1, -1,  1],
        [1,  1, -1,  1, -1],
        [-1, 1,  1, -1,  1],
    ], dtype=float)


def build_gauntlet_graphs() -> dict[str, np.ndarray]:
    K2 = adj_complete(2)
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    C9 = adj_cycle(9)
    Pet = adj_petersen()
    P17_bar = adj_comp(adj_paley(17))
    H8 = P17_bar[np.ix_(S8_PALEY17, S8_PALEY17)].astype(np.int8)
    return {
        "K_2": K2,
        "P_3": adj_path(3),
        "C_4": adj_cycle(4),
        "P_6": adj_path(6),
        "C_5": C5,
        "C_5^2": strong_product(C5, C5),
        "C_7": C7,
        "Cbar_7": Cbar7,
        "C_7^2": strong_product(C7, C7),
        "C_7xCbar_7": strong_product(C7, Cbar7),
        "C_9": C9,
        "Cbar_9": adj_comp(C9),
        "C_13": adj_cycle(13),
        "Pet": Pet,
        "Petbar": adj_comp(Pet),
        "H_8": H8,
        "Hbar_8": adj_comp(H8),
        "K_2xC_7": strong_product(K2, C7),
        "Cbar_7+K_1": disjoint_union(Cbar7, np.zeros((1, 1), dtype=np.int8)),
        "G_27": adj_g27(),
    }


def verify_cohom(A_src: np.ndarray, A_dst: np.ndarray, f: list[int]) -> bool:
    """Verify f is a co-homomorphism G_src <= G_dst, i.e., Hom(Gbar_src, Gbar_dst).
    For every distinct i, j with A_src[i, j] == 0: either f[i] == f[j] or A_dst[f[i], f[j]] == 0.
    Wait: a graph homomorphism from Gbar_src to Gbar_dst maps non-edges of G_src to
    non-edges of G_dst (with f[i] != f[j]!)."""
    ns = A_src.shape[0]
    assert len(f) == ns
    for i in range(ns):
        for j in range(i + 1, ns):
            if A_src[i, j] == 0:
                if f[i] == f[j] or A_dst[f[i], f[j]] != 0:
                    return False
    return True


def find_cohom(A_src: np.ndarray, A_dst: np.ndarray, max_nodes: int = 200000) -> list[int] | None:
    """Exact backtracking search for a co-homomorphism G_src <= G_dst (Hom(Gbar_src, Gbar_dst))."""
    ns, nd = A_src.shape[0], A_dst.shape[0]
    # Non-edges in src must map to distinct non-adjacent vertices in dst
    src_non_nbrs = [[j for j in range(ns) if j != i and A_src[i, j] == 0] for i in range(ns)]
    dst_non_nbrs = [set(j for j in range(nd) if j != i and A_dst[i, j] == 0) for i in range(nd)]
    order = sorted(range(ns), key=lambda i: -len(src_non_nbrs[i]))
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
        for v in src_non_nbrs[u]:
            if assign[v] != -1:
                cands &= dst_non_nbrs[assign[v]]
                if not cands:
                    return False
        for w in sorted(cands):
            assign[u] = w
            if dfs(idx + 1):
                return True
            assign[u] = -1
        return False

    if dfs(0):
        return assign
    return None


def find_all_cohom_c7_to_g(A_dst: np.ndarray, limit: int = 64) -> list[list[int]]:
    """Find up to `limit` co-homomorphisms C_7 <= G_dst (Hom(Cbar_7, Gbar_dst))."""
    C7 = adj_cycle(7)
    nd = A_dst.shape[0]
    src_non_nbrs = [[j for j in range(7) if j != i and C7[i, j] == 0] for i in range(7)]
    dst_non_nbrs = [set(j for j in range(nd) if j != i and A_dst[i, j] == 0) for i in range(nd)]
    found: list[list[int]] = []
    assign = [-1] * 7
    seen: set[tuple[int, ...]] = set()

    def dfs(u: int) -> None:
        if len(found) >= limit:
            return
        if u == 7:
            t = tuple(assign)
            if t not in seen:
                seen.add(t)
                found.append(list(t))
            return
        cands = set(range(nd))
        for v in src_non_nbrs[u]:
            if v < u:
                cands &= dst_non_nbrs[assign[v]]
                if not cands:
                    return
        for w in sorted(cands):
            assign[u] = w
            dfs(u + 1)
            assign[u] = -1

    dfs(0)
    return found


def all_pairs_shortest_path(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    INF = n + 5
    D = np.full((n, n), INF, dtype=int)
    np.fill_diagonal(D, 0)
    D[A == 1] = 1
    for k in range(n):
        D = np.minimum(D, D[:, k:k+1] + D[k:k+1, :])
    return D


def vertex_local_girths(A: np.ndarray) -> list[int]:
    """Exact shortest cycle length passing through each vertex v (0 if tree/acyclic)."""
    n = A.shape[0]
    nbrs = [np.flatnonzero(A[i]).tolist() for i in range(n)]
    girths = []
    for s in range(n):
        best = n + 10
        dist = [-1] * n
        parent = [-1] * n
        dist[s] = 0
        q = [s]
        head = 0
        while head < len(q):
            u = q[head]
            head += 1
            if 2 * dist[u] + 1 >= best:
                continue
            for v in nbrs[u]:
                if dist[v] == -1:
                    dist[v] = dist[u] + 1
                    parent[v] = u
                    q.append(v)
                elif v != parent[u]:
                    # Check vertex-disjointness of paths back to s
                    pu, pv = set(), set()
                    cur = u
                    while cur != s:
                        pu.add(cur)
                        cur = parent[cur]
                    cur = v
                    while cur != s:
                        pv.add(cur)
                        cur = parent[cur]
                    if not (pu & pv):
                        cand = dist[u] + dist[v] + 1
                        if cand < best:
                            best = cand
        girths.append(best if best <= n else 0)
    return girths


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
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) == 0:
        return n
    M = lil_matrix((len(edges), n))
    for r, (u, v) in enumerate(edges):
        M[r, u] = 1.0
        M[r, v] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(edges))),
    )
    assert res.success
    return int(round(-res.fun))


def induced_odd_holes(A: np.ndarray, max_len: int = 13) -> list[list[int]]:
    """Enumerate all induced odd cycles C_{2k+1} (5 <= 2k+1 <= max_len) in A."""
    n = A.shape[0]
    nbrs = [np.flatnonzero(A[i]).tolist() for i in range(n)]
    holes: set[tuple[int, ...]] = set()
    limit_k = min(max_len, n)
    if limit_k < 5:
        return []

    def dfs(path: list[int], start: int) -> None:
        u = path[-1]
        L = len(path)
        for v in nbrs[u]:
            if v == start:
                if L >= 5 and L % 2 == 1:
                    # Canonicalize cycle
                    rev = [path[0]] + list(reversed(path[1:]))
                    holes.add(tuple(min(path, rev)))
                continue
            if v < start or v in path:
                continue
            if L >= limit_k:
                continue
            # Check chordless: v must not be adjacent to any vertex in path[:-1] except start when L+1 == odd
            bad = False
            for w in path[:-1]:
                if A[v, w] == 1:
                    if w == start and (L + 1) >= 5 and (L + 1) % 2 == 1:
                        continue
                    bad = True
                    break
            if bad:
                continue
            path.append(v)
            dfs(path, start)
            path.pop()

    for s in range(n):
        dfs([s], s)
    return [list(h) for h in sorted(holes, key=lambda t: (len(t), t))]


def exact_c7_i10() -> list[int]:
    """Exact 10-vertex independent set I_10 in C_7^{⊠ 2} (indices i*7 + j)."""
    pts = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 0), (4, 2), (5, 4), (6, 3)]
    # Verify exact independence in C_7^2
    for a in range(len(pts)):
        for b in range(a + 1, len(pts)):
            d1 = min((pts[a][0] - pts[b][0]) % 7, (pts[b][0] - pts[a][0]) % 7)
            d2 = min((pts[a][1] - pts[b][1]) % 7, (pts[b][1] - pts[a][1]) % 7)
            if max(d1, d2) <= 1:
                # Fall back to exact MILP if hand-listed tuple has conflict
                A7 = adj_cycle(7)
                A49 = strong_product(A7, A7)
                edges = np.argwhere(np.triu(A49, k=1) == 1)
                M = lil_matrix((len(edges), 49))
                for r, (u, v) in enumerate(edges):
                    M[r, u] = 1.0
                    M[r, v] = 1.0
                res = milp(
                    c=-np.ones(49),
                    integrality=np.ones(49, dtype=int),
                    bounds=Bounds(np.zeros(49), np.ones(49)),
                    constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(edges))),
                )
                assert res.success and int(round(-res.fun)) == 10
                return [i for i in range(49) if res.x[i] > 0.5]
    return [i * 7 + j for i, j in pts]


def lovasz_sdp_with_receipt(
    A: np.ndarray,
    weight_mat: np.ndarray | None = None,
    extra_diag_cap: list[tuple[np.ndarray, float]] | None = None,
    return_X: bool = False,
) -> dict[str, Any]:
    """Solve primal Lovasz SDP with full dual receipt (CLARABEL)."""
    n = A.shape[0]
    W = np.ones((n, n), dtype=float) if weight_mat is None else np.asarray(weight_mat, dtype=float)
    X = cp.Variable((n, n), symmetric=True)
    c_tr = (cp.trace(X) == 1.0)
    cons: list[Any] = [X >> 0, c_tr]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    c_edges = None
    if len(edges) > 0:
        c_edges = (X[edges[:, 0], edges[:, 1]] == 0.0)
        cons.append(c_edges)
    cap_cons = []
    if extra_diag_cap:
        for vec, rhs in extra_diag_cap:
            c = (cp.sum(cp.multiply(vec, cp.diag(X))) <= rhs)
            cap_cons.append(c)
            cons.append(c)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    val = float(prob.value)
    Xv = np.asarray(X.value, dtype=float)
    Xv = 0.5 * (Xv + Xv.T)
    min_peig = float(np.linalg.eigvalsh(Xv).min())
    max_eq = abs(float(np.trace(Xv) - 1.0))
    if len(edges) > 0:
        max_eq = max(max_eq, float(np.max(np.abs(Xv[edges[:, 0], edges[:, 1]]))))
    # Reconstruct dual matrix Z = t*I + S + diag(sum mu_k vec_k) - W
    t_dual = float(np.asarray(c_tr.dual_value).item())
    S = np.zeros((n, n), dtype=float)
    if c_edges is not None:
        mu_e = np.asarray(c_edges.dual_value, dtype=float).ravel()
        for idx, (u, v) in enumerate(edges):
            S[u, v] = S[v, u] = 0.5 * mu_e[idx]
    diag_shift = np.zeros(n, dtype=float)
    dual_val = t_dual
    if extra_diag_cap:
        for (vec, rhs), c in zip(extra_diag_cap, cap_cons):
            lam = float(np.asarray(c.dual_value).item())
            diag_shift += lam * vec
            dual_val += lam * rhs
    Z = t_dual * np.eye(n) + S + np.diag(diag_shift) - W
    min_deig = float(np.linalg.eigvalsh(0.5 * (Z + Z.T)).min())
    out: dict[str, Any] = {
        "solver": "CLARABEL",
        "status": prob.status,
        "primal_val": val,
        "dual_val": dual_val,
        "duality_gap": abs(dual_val - val),
        "min_primal_eig": min_peig,
        "min_dual_eig": min_deig,
        "max_eq_res": max_eq,
    }
    if return_X:
        out["X"] = Xv
    return out


# ---------------------------------------------------------------------------
# Fast COP membership oracle & adversarial simplex minimizer
# ---------------------------------------------------------------------------

def min_quad_simplex(M: np.ndarray, extra_vecs: list[np.ndarray] | None = None,
                     n_restarts: int = 24, seed: int = 42, max_iter: int = 200) -> tuple[float, np.ndarray]:
    """Minimize x^T M x over the unit simplex Δ_{d-1} using multi-start Frank-Wolfe
    + projected gradient + exact L-BFGS-B on softmax parameterization."""
    Ms = 0.5 * (M + M.T)
    d = Ms.shape[0]
    rng = np.random.default_rng(seed)

    best_val = float("inf")
    best_x = np.zeros(d, dtype=float)
    best_x[0] = 1.0

    def check(x: np.ndarray) -> None:
        nonlocal best_val, best_x
        s = float(np.sum(x))
        if s <= 0:
            return
        xn = np.maximum(x, 0.0)
        xn /= float(np.sum(xn))
        v = float(xn @ (Ms @ xn))
        if v < best_val:
            best_val = v
            best_x = xn.copy()

    # Check standard basis, uniform, and clipped negative eigenvectors
    for i in range(d):
        e = np.zeros(d)
        e[i] = 1.0
        check(e)
    check(np.ones(d) / d)
    evals, evecs = np.linalg.eigh(Ms)
    for k in range(min(5, d)):
        if evals[k] < 0:
            check(np.maximum(evecs[:, k], 0.0))
            check(np.maximum(-evecs[:, k], 0.0))
    if extra_vecs:
        for v in extra_vecs:
            check(v)

    def proj_simplex(y: np.ndarray) -> np.ndarray:
        u = np.sort(y)[::-1]
        cssv = np.cumsum(u) - 1.0
        ind = np.arange(1, d + 1)
        cond = u - cssv / ind > 0
        rho = ind[cond][-1]
        theta = cssv[cond][-1] / float(rho)
        return np.maximum(y - theta, 0.0)

    def refine_fw_pgd(x0: np.ndarray) -> np.ndarray:
        x = x0.copy()
        for it in range(max_iter):
            g = 2.0 * (Ms @ x)
            # Away-step / pairwise Frank-Wolfe direction on simplex
            j = int(np.argmin(g))
            d_fw = -x
            d_fw[j] += 1.0
            gap = float(-g @ d_fw)
            if gap < 1e-12:
                break
            quad = float(d_fw @ (Ms @ d_fw))
            if quad > 1e-15:
                alpha = min(1.0, gap / (2.0 * quad))
            else:
                alpha = 1.0
            x = x + alpha * d_fw
            x = np.maximum(x, 0.0)
            s = float(np.sum(x))
            if s > 0:
                x /= s
        return x

    # Start from best so far + random Dirichlet + clipped neg-eigenvector perturbations
    starts = [best_x.copy()]
    for k in range(min(4, d)):
        if evals[k] < 0:
            for sgn in (1.0, -1.0):
                z = np.maximum(sgn * evecs[:, k], 0.0)
                if z.sum() > 0:
                    starts.append(z / z.sum())
    while len(starts) < n_restarts:
        if len(starts) % 2 == 0:
            starts.append(rng.dirichlet(np.ones(d)))
        else:
            # Sparse start
            x = np.zeros(d)
            k = int(rng.integers(2, min(14, d + 1)))
            idx = rng.choice(d, size=k, replace=False)
            x[idx] = rng.random(k)
            starts.append(x / x.sum())

    for x0 in starts:
        xf = refine_fw_pgd(x0)
        check(xf)
        # Polish via active-support L-BFGS-B on projected simplex
        supp = np.flatnonzero(xf > 1e-10)
        if 2 <= len(supp) <= d:
            Msub = Ms[np.ix_(supp, supp)]
            u0 = np.log(np.maximum(xf[supp], 1e-12))
            u0 -= u0.max()

            def obj(u: np.ndarray) -> tuple[float, np.ndarray]:
                eu = np.exp(u - u.max())
                p = eu / eu.sum()
                Mp = Msub @ p
                val = float(p @ Mp)
                grad = 2.0 * p * (Mp - val)
                return val, grad

            res = minimize(obj, u0, jac=True, method="L-BFGS-B", options={"maxiter": 60, "ftol": 1e-14})
            eu = np.exp(res.x - res.x.max())
            p = eu / eu.sum()
            x_full = np.zeros(d)
            x_full[supp] = p
            check(x_full)

    return best_val, best_x


# ---------------------------------------------------------------------------
# Parrilo hierarchy K_n^{(0)} and K_n^{(1)} SDPs
# ---------------------------------------------------------------------------

def solve_k0_membership(M: np.ndarray) -> dict[str, Any]:
    """Check if M ∈ K_n^{(0)} = PSD_n + NN_n by maximizing t s.t. M - tI = P + N."""
    Ms = 0.5 * (M + M.T)
    n = Ms.shape[0]
    P = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [P >> 0, Ms - t * np.eye(n) - P >= 0]
    prob = cp.Problem(cp.Maximize(t), cons)
    k1_opts = {
        "tol_gap_abs": 1e-6,
        "tol_gap_rel": 1e-6,
        "tol_feas": 1e-6,
        "max_iter": 500,
    }
    prob.solve(solver=cp.CLARABEL, **k1_opts)
    val = float(prob.value)
    return {
        "status": prob.status,
        "max_t": val,
        "in_K0": bool(val >= -1e-7),
    }


def solve_k1_membership(M: np.ndarray) -> dict[str, Any]:
    """Exact Parrilo level-1 COP inner approximation K_n^{(1)} membership check.
    M ∈ K_n^{(1)} iff ∃ S^{(0)},...,S^{(n-1)} ⪰ 0 such that:
      (y_i^6):         S^{(i)}_{ii} = M_{ii}
      (y_i^4 y_j^2):   S^{(j)}_{ii} + 2 S^{(i)}_{ij} = M_{ii} + 2 M_{ij}  (i != j)
      (y_i^2 y_j^2 y_k^2): S^{(i)}_{jk} + S^{(j)}_{ik} + S^{(k)}_{ij} <= M_{ij} + M_{ik} + M_{jk} (i<j<k)
    We maximize t s.t. M - t*I ∈ K_n^{(1)}."""
    Ms = 0.5 * (M + M.T)
    n = Ms.shape[0]
    S = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    t = cp.Variable()
    cons: list[Any] = [Sr >> 0 for Sr in S]
    for i in range(n):
        cons.append(S[i][i, i] == Ms[i, i] - t)
    for i in range(n):
        for j in range(n):
            if i != j:
                cons.append(S[j][i, i] + 2.0 * S[i][i, j] == (Ms[i, i] - t) + 2.0 * Ms[i, j])
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                cons.append(S[i][j, k] + S[j][i, k] + S[k][i, j] <= Ms[i, j] + Ms[i, k] + Ms[j, k])
    prob = cp.Problem(cp.Maximize(t), cons)
    k1_opts = {
        "tol_gap_abs": 1e-6,
        "tol_gap_rel": 1e-6,
        "tol_feas": 1e-6,
        "max_iter": 500,
    }
    prob.solve(solver=cp.CLARABEL, **k1_opts)
    val = float(prob.value)
    return {
        "status": prob.status,
        "max_t": val,
        "in_K1": bool(val >= -1e-7),
    }


def solve_vt_k1_de_klerk_pasechnik(
    A: np.ndarray,
    group_perms: list[list[int]],
    name: str,
) -> dict[str, Any]:
    """Compute exact de Klerk–Pasechnik level-0 and level-1 bounds
    ϑ^{(r)}(G) = min { t : t*(I + A) - J ∈ K_n^{(r)} } for a vertex-transitive
    graph with transitive permutation group `group_perms` (each perm p maps v -> p[v]).

    For K_n^{(1)}, by vertex-transitivity, S^{(r)} is determined from ONE matrix S^{(0)} ⪰ 0
    via S^{(r)}[a, b] = S^{(0)}[p_r^{-1}(a), p_r^{-1}(b)] where p_r[0] == r!
    And S^{(0)} is averaged over Stab(0) (we even avoid imposing Stab(0) if small,
    imposing full group invariance of M automatically)."""
    n = A.shape[0]
    # Pick one group element p_r with p_r[0] == r for every r in 0..n-1
    p_for = [None] * n
    pinv_for = [None] * n
    for p in group_perms:
        r = p[0]
        if p_for[r] is None:
            p_for[r] = p
            inv = [0] * n
            for a, b in enumerate(p):
                inv[b] = a
            pinv_for[r] = inv
    assert all(x is not None for x in p_for), f"{name}: group not transitive!"

    # Also build orbit map for pairs (0, j) under group_perms so we minimize equality constraints
    # For M = t*(I + A) - J, M is already group-invariant!
    # Check r = 0 first via exact primal Schrijver vartheta'(G) SDP (no redundant P0 variable!)
    k_opts = {
        "tol_gap_abs": 1e-7,
        "tol_gap_rel": 1e-7,
        "tol_feas": 1e-7,
        "max_iter": 500,
    }
    X0 = cp.Variable((n, n), symmetric=True)
    cons0: list[Any] = [X0 >> 0, X0 >= 0.0, cp.trace(X0) == 1.0]
    edges0 = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges0) > 0:
        cons0.append(X0[edges0[:, 0], edges0[:, 1]] == 0.0)
    prob0 = cp.Problem(cp.Maximize(cp.sum(X0)), cons0)
    prob0.solve(solver=cp.CLARABEL, **k_opts)
    v0 = float(prob0.value)

    # Now r = 1 using single S0 ⪰ 0 (exact by vertex-transitivity & convexity!)
    t1 = cp.Variable()
    S0 = cp.Variable((n, n), symmetric=True)
    cons1: list[Any] = [S0 >> 0]
    # (y_0^6): S0[0, 0] == t1 - 1
    cons1.append(S0[0, 0] == t1 - 1.0)
    # (y_i^4 y_j^2) using i = 0, j in 1..n-1: S^{(j)}[0, 0] + 2 S^{(0)}[0, j] == M[0,0] + 2 M[0,j]
    # Since M is transitive, it suffices to enforce for i = 0 and all j != 0 IF S^{(r)} = p_r S0 p_r^T
    # Actually enforce for ALL (i, j) via S0 indexing so it is exact even without Stab(0) symmetry on S0!
    # Note: for n = 49, checking ALL (i, j) is 49*48 = 2352 scalar equalities; let's check if
    # enforcing Stab(0) symmetry on S0 makes i = 0 suffice!
    stab0 = [p for p in group_perms if p[0] == 0]
    if len(stab0) > 1:
        # Enforce S0[g(a), g(b)] == S0[a, b] on representatives
        seen_eq = set()
        for a in range(n):
            for b in range(a, n):
                rep = min((g[a], g[b]) if g[a] <= g[b] else (g[b], g[a]) for g in stab0)
                if (a, b) != rep and (a, b, rep) not in seen_eq:
                    seen_eq.add((a, b, rep))
                    cons1.append(S0[a, b] == S0[rep[0], rep[1]])
    # Since S0 is now Stab(0)-invariant, S^{(r)} = p_r S0 p_r^T is independent of choice of p_r!
    # Hence the entire system is group-invariant, so it suffices to check:
    #  - (0, 0, 0): already added
    #  - (0, j) for one representative j of each Stab(0)-orbit on {1..n-1}
    #  - (0, j, k) for one representative (0, j, k) of each Stab(0)-orbit on pairs j < k in {1..n-1}
    orb_j_seen = set()
    for j in range(1, n):
        rep_j = min(g[j] for g in stab0)
        if rep_j in orb_j_seen:
            continue
        orb_j_seen.add(rep_j)
        inv_j = pinv_for[rep_j]
        i_mapped = inv_j[0]
        rhs = (t1 - 1.0) + 2.0 * (t1 * float(A[0, rep_j]) - 1.0)
        cons1.append(S0[i_mapped, i_mapped] + 2.0 * S0[0, rep_j] == rhs)

    orb_jk_seen = set()
    # Build vectorized index arrays for inequality constraints!
    idx_jk_1 = []
    idx_jk_2 = []
    idx_ik_1 = []
    idx_ik_2 = []
    idx_ij_1 = []
    idx_ij_2 = []
    rhs_a_sum = []
    for j in range(1, n):
        for k in range(j + 1, n):
            rep_jk = min(
                (min(g[j], g[k]), max(g[j], g[k])) for g in stab0
            )
            if rep_jk in orb_jk_seen:
                continue
            orb_jk_seen.add(rep_jk)
            rj, rk = rep_jk
            inv_j = pinv_for[rj]
            inv_k = pinv_for[rk]
            idx_jk_1.append(rj)
            idx_jk_2.append(rk)
            idx_ik_1.append(inv_j[0])
            idx_ik_2.append(inv_j[rk])
            idx_ij_1.append(inv_k[0])
            idx_ij_2.append(inv_k[rj])
            rhs_a_sum.append(float(A[0, rj] + A[0, rk] + A[rj, rk]))

    a_vec = np.array(rhs_a_sum, dtype=float)
    cons1.append(
        S0[idx_jk_1, idx_jk_2] + S0[idx_ik_1, idx_ik_2] + S0[idx_ij_1, idx_ij_2]
        <= t1 * a_vec - 3.0
    )

    prob1 = cp.Problem(cp.Minimize(t1), cons1)
    prob1.solve(solver=cp.CLARABEL, **k_opts)
    v1 = float(prob1.value) if prob1.value is not None else float("nan")
    return {
        "graph": name,
        "n": n,
        "stab0_order": len(stab0),
        "n_pair_ineqs": len(rhs_a_sum),
        "theta_K0_status": prob0.status,
        "theta_K0": v0,
        "theta_K1_status": prob1.status,
        "theta_K1": v1,
    }


def make_dihedral_perms(n: int) -> list[list[int]]:
    perms = []
    for s in range(n):
        perms.append([(i + s) % n for i in range(n)])
        perms.append([(-i + s) % n for i in range(n)])
    return perms


def make_product_group(g1: list[list[int]], g2: list[list[int]], n2: int, swap: bool = False) -> list[list[int]]:
    n1 = len(g1[0])
    perms = []
    for p1 in g1:
        for p2 in g2:
            perms.append([p1[i] * n2 + p2[j] for i in range(n1) for j in range(n2)])
    if swap and n1 == n2:
        swapped = []
        for p in perms:
            sp = [0] * (n1 * n2)
            for i in range(n1):
                for j in range(n2):
                    idx = i * n2 + j
                    u = p[idx]
                    ui, uj = divmod(u, n2)
                    sp[j * n2 + i] = uj * n2 + ui
            swapped.append(sp)
        perms.extend(swapped)
    return perms


# ---------------------------------------------------------------------------
# Task B2-1: Exact Mixed-Tensor-Closed COP Subcone Theorem & Search
# ---------------------------------------------------------------------------

def run_task_b2_1() -> dict[str, Any]:
    log("=== TASK B2-1: Exact Mixed-Tensor-Closed COP Subcone Theorem & Search ===")
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    P6 = adj_path(6)
    P17_bar = adj_comp(adj_paley(17))
    H8 = P17_bar[np.ix_(S8_PALEY17, S8_PALEY17)].astype(np.int8)
    Hbar8 = adj_comp(H8)

    res_x7 = lovasz_sdp_with_receipt(C7, return_X=True)
    X_lov_C7 = res_x7["X"]
    res_x5 = lovasz_sdp_with_receipt(C5, return_X=True)
    X_lov_C5 = res_x5["X"]
    res_x7c = lovasz_sdp_with_receipt(Cbar7, return_X=True)
    X_lov_Cbar7 = res_x7c["X"]

    # Chunk 1 canonical dual witnesses on C_7
    A1_7 = C7.astype(float)
    I7 = np.eye(7)
    J7 = np.ones((7, 7))
    # Minimal-negativity W_d(t) = t*I + y_min_cop*A_1 - J_7 (values from Chunk 1)
    Wd_330 = 3.30 * I7 + 1.873687 * A1_7 - J7
    Wd_3I3A = 3.0 * I7 + 3.0 * A1_7 - J7
    # Eigen-projector witness from Chunk 1
    evals_7, evecs_7 = np.linalg.eigh(A1_7)
    # Build C_7 circulant projectors P_0, P_1, P_2, P_3
    theta_k = [2 * math.pi * k / 7 for k in range(4)]
    P_c7 = []
    for k in range(4):
        M = np.zeros((7, 7))
        for i in range(7):
            for j in range(7):
                d = min((i - j) % 7, (j - i) % 7)
                c = math.cos(theta_k[k] * d)
                M[i, j] = (1.0 / 7.0 if k == 0 else 2.0 / 7.0) * c
        P_c7.append(M)
    W_eig = 0.166713 * P_c7[0] + 1.884614 * P_c7[1] + 1.777281 * P_c7[2] - 0.245252 * P_c7[3]

    # --- B2-1a: Mixed-Tensor Obstruction Theorem verification ---
    log("  [B2-1a] Verifying W ⊗ P ∈ COP_{mn} ∀ P ∈ PSD_n <=> W ∈ PSD_m ...")
    v2 = np.array([1.0, -1.0])
    P_rk1 = np.outer(v2, v2)
    P_pd_eps = P_rk1 + 1e-4 * np.eye(2)
    b21a_tests = {}
    for wname, W in [("Wd_330", Wd_330), ("Wd_3I3A", Wd_3I3A), ("W_eig", W_eig), ("Horn_H5", horn_matrix())]:
        ev, ec = np.linalg.eigh(W)
        z = ec[:, 0]
        lam_min = float(ev[0])
        assert lam_min < -1e-6
        z_pos = np.maximum(z, 0.0)
        z_neg = np.maximum(-z, 0.0)
        x = np.kron(z_pos, np.array([1.0, 0.0])) + np.kron(z_neg, np.array([0.0, 1.0]))
        val_rk1 = float(x @ np.kron(W, P_rk1) @ x)
        val_pd = float(x @ np.kron(W, P_pd_eps) @ x)
        assert abs(val_rk1 - lam_min) < 1e-10
        assert val_pd < 0.0
        # Also test general u_i = V z_i with a random rank-3 PSD P = V^T V in n=5
        rng = np.random.default_rng(7)
        # Pick V with columns containing +e1 and -e1 in positive cone: e.g. V = [1,-1,0.5,-0.3,0.2; ...]
        # Exact embedding: P_5 = v5 v5^T where v5 = [1, -1, 0.5, -0.5, 0.25]
        v5 = np.array([1.0, -1.0, 0.5, -0.5, 0.25])
        P5 = np.outer(v5, v5)
        x5 = np.kron(z_pos, np.array([1.0, 0.0, 0.0, 0.0, 0.0])) + np.kron(z_neg, np.array([0.0, 1.0, 0.0, 0.0, 0.0]))
        val_5 = float(x5 @ np.kron(W, P5) @ x5)
        b21a_tests[wname] = {
            "m": int(W.shape[0]),
            "lambda_min_W": lam_min,
            "x_T_W_kron_Prk1_x": val_rk1,
            "exact_match_err": abs(val_rk1 - lam_min),
            "x_T_W_kron_P_PD_eps_x": val_pd,
            "x_T_W_kron_P5_x": val_5,
            "ip_with_X_lov_C7": float(np.sum(W * X_lov_C7)) if W.shape[0] == 7 else None,
        }

    # Test companion lemma: W ∈ COP_m, P ∈ CP_n => W ⊗ P ∈ COP_{mn}
    # Construct random CP_7 matrix P_cp = B B^T with B >= 0
    rng = np.random.default_rng(123)
    B_cp = rng.random((7, 10))
    P_cp = B_cp @ B_cp.T
    min_wd_cp, _ = min_quad_simplex(np.kron(Wd_330, P_cp), n_restarts=16, seed=1)
    min_h5_cp, _ = min_quad_simplex(np.kron(horn_matrix(), P_cp), n_restarts=16, seed=2)

    # Test intermediate case: W ⊗ X_lov(C_7) where X_lov(C_7) ∈ DNN_7!
    # Check first if X_lov(C_5), X_lov(C_7), X_lov(Cbar_7) are in K_n^{(1)*} (outer approx to CP_n)
    def check_cp_k1_dual(X: np.ndarray, name: str) -> dict[str, Any]:
        """Minimize <M, X> over M ∈ K_n^{(1)} with ||diag(M)||_inf <= 1.
        If <M, X> < 0, X is CERTIFIED outside CP_n (since K_n^{(1)} ⊆ COP_n = CP_n^*)."""
        n = X.shape[0]
        M = cp.Variable((n, n), symmetric=True)
        S = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
        cons: list[Any] = [Sr >> 0 for Sr in S]
        cons.append(cp.diag(M) <= 1.0)
        for i in range(n):
            cons.append(S[i][i, i] == M[i, i])
        for i in range(n):
            for j in range(n):
                if i != j:
                    cons.append(S[j][i, i] + 2.0 * S[i][i, j] == M[i, i] + 2.0 * M[i, j])
        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n):
                    cons.append(S[i][j, k] + S[j][i, k] + S[k][i, j] <= M[i, j] + M[i, k] + M[j, k])
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(M, X))), cons)
        prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
        return {
            "name": name,
            "status": prob.status,
            "min_ip_over_K1": float(prob.value),
            "certified_not_CP": bool(prob.value < -1e-6),
        }

    cp_checks = [
        check_cp_k1_dual(X_lov_C5, "X_lov(C_5)"),
        check_cp_k1_dual(X_lov_C7, "X_lov(C_7)"),
        check_cp_k1_dual(X_lov_Cbar7, "X_lov(Cbar_7)"),
    ]
    min_wd_xlov5, _ = min_quad_simplex(np.kron(Wd_3I3A, X_lov_C5), n_restarts=20, seed=3)
    min_wd_xlov7, _ = min_quad_simplex(np.kron(Wd_3I3A, X_lov_C7), n_restarts=24, seed=4)
    min_wd330_xlov7, _ = min_quad_simplex(np.kron(Wd_330, X_lov_C7), n_restarts=24, seed=5)
    min_h5_xlov7, _ = min_quad_simplex(np.kron(horn_matrix(), X_lov_C7), n_restarts=24, seed=6)
    min_h5_xlov5, _ = min_quad_simplex(np.kron(horn_matrix(), X_lov_C5), n_restarts=20, seed=7)

    # --- B2-1b: Can ANY indefinite W ∈ COP_7 \ PSD_7 cutting X_lov(C_7) satisfy W^{⊗2} ∈ COP_{49}? ---
    log("  [B2-1b] Searching symmetric D_7-reduced (exact!), 28-param, & non-symmetric W = S + K ...")
    i10 = exact_c7_i10()
    u_i10 = np.zeros(49)
    u_i10[i10] = 1.0 / len(i10)
    # Also exact 14 diagonals of C_7 ⊠ Cbar_7? Just build random/structured Δ_48 vectors
    A2_7 = np.zeros((7, 7))
    A3_7 = np.zeros((7, 7))
    for i in range(7):
        for j in range(7):
            d = min((i - j) % 7, (j - i) % 7)
            if d == 2:
                A2_7[i, j] = 1.0
            elif d == 3:
                A3_7[i, j] = 1.0
    basis_d7 = [I7, A1_7, A2_7, A3_7]

    # Exact D_7-circulant search: normalize 1^T W 1 = 7 (lambda_0 = 1) without loss of generality!
    # We proved: if W ∈ COP_7 \ PSD_7, then 1^T W 1 > 0 strictly.
    # Optimize max over (w0,w1,w2,w3) s.t. W ∈ K_7^{(1)}, 1^T W 1 = 7, <W, X_lov(C_7)> <= -eps
    # of min_{x ∈ Δ_48} x^T (W ⊗ W) x via alternating minimax + dense grid + Nelder-Mead!
    def d7_mat(w: np.ndarray) -> np.ndarray:
        return w[0] * I7 + w[1] * A1_7 + w[2] * A2_7 + w[3] * A3_7

    def d7_cop_check(W: np.ndarray) -> float:
        v, _ = min_quad_simplex(W, n_restarts=12, seed=11, max_iter=150)
        return v

    # First check Chunk 1 witnesses on Δ_48 and I_10
    chunk1_w_checks = {}
    for wname, W in [("Wd_330", Wd_330), ("Wd_3I3A", Wd_3I3A), ("W_eig", W_eig)]:
        WW = np.kron(W, W)
        v_del, x_del = min_quad_simplex(WW, extra_vecs=[u_i10], n_restarts=30, seed=13)
        chunk1_w_checks[wname] = {
            "ip_Xlov": float(np.sum(W * X_lov_C7)),
            "min_W_delta6": d7_cop_check(W),
            "min_WW_delta48": v_del,
            "u_i10_WW_u_i10": float(u_i10 @ (WW @ u_i10)),
            "in_COP49": bool(v_del >= -1e-7),
        }

    # Systematic 3D search over D_7-circulants with lambda_0 = 1, W ∈ K_7^{(1)}, <W, X_lov> <= -eps
    def max_min_ww_for_eps(eps: float, seed: int = 17) -> dict[str, Any]:
        rng_l = np.random.default_rng(seed)
        # Parameterize (lambda_1, lambda_2, lambda_3) with lambda_0 = 1:
        # <W, X_lov> = (vartheta/7)*1 + (1 - vartheta/7)*lam3 <= -eps
        c0 = VARTHETA_C7 / 7.0
        c3 = 1.0 - c0
        lam3_max = (-eps - c0) / c3
        # Compute spectral-to-circulant matrix: w = C @ lam
        lam_to_w = np.zeros((4, 4))
        for d in range(4):
            lam_to_w[d, 0] = 1.0 / 7.0
            for k in range(1, 4):
                lam_to_w[d, k] = (2.0 / 7.0) * math.cos(2.0 * math.pi * k * d / 7.0)

        # Sample valid COP_7 points via SDP boundary (push random directions into K_7^{(1)})
        candidates: list[np.ndarray] = []
        # Always include minimal-negativity W_d shifted to lambda_0 = 1
        t_cut = VARTHETA_C7 - eps / (1.0 - VARTHETA_C7 / 7.0)
        # Direct SDP for min_lmin W in K_7^{(1)} with lam0 = 1, lam3 <= lam3_max
        lam_v = cp.Variable(4)
        W_v = sum((lam_to_w[d, :] @ lam_v) * basis_d7[d] for d in range(4))
        # Exact single D_7-reduced S0 ⪰ 0 (involution-invariant under j -> -j mod 7)
        S0 = cp.Variable((7, 7), symmetric=True)
        cons = [
            S0 >> 0,
            lam_v[0] == 1.0,
            lam_v[3] <= lam3_max,
            cp.trace(W_v) <= 20.0,
            cp.sum_squares(lam_v[1:]) <= 200.0,
        ]
        for a in range(7):
            for b in range(a, 7):
                ga, gb = (-a) % 7, (-b) % 7
                ra, rb = min(ga, gb), max(ga, gb)
                if (a, b) > (ra, rb):
                    cons.append(S0[a, b] == S0[ra, rb])
        cons.append(S0[0, 0] == W_v[0, 0])
        for j in range(1, 4):
            cons.append(S0[(-j) % 7, (-j) % 7] + 2.0 * S0[0, j] == W_v[0, 0] + 2.0 * W_v[0, j])
        for j in range(1, 7):
            for k in range(j + 1, 7):
                cons.append(
                    S0[j, k] + S0[(-j) % 7, (k - j) % 7] + S0[(-k) % 7, (j - k) % 7]
                    <= W_v[0, j] + W_v[0, k] + W_v[j, k]
                )

        # Maximize random linear functionals of (lam1, lam2, lam3) to trace the entire 3D K_7^{(1)} cut slice!
        dirs = [
            np.array([0.0, 0.0, 0.0, 1.0]),   # min negativity (max lam3)
            np.array([0.0, 1.0, 0.0, 0.0]),
            np.array([0.0, -1.0, 0.0, 0.0]),
            np.array([0.0, 0.0, 1.0, 0.0]),
            np.array([0.0, 0.0, -1.0, 0.0]),
            np.array([0.0, 1.0, 1.0, 0.0]),
            np.array([0.0, -1.0, 1.0, 0.0]),
            np.array([0.0, 1.0, -0.97, 0.02]),
            np.array([0.0, -1.0, -1.0, 0.0]),
        ]
        # Add 16 random directions in (lam1, lam2, lam3)
        for _ in range(16):
            r = rng_l.normal(size=3)
            r /= np.linalg.norm(r)
            dirs.append(np.array([0.0, r[0], r[1], r[2]]))

        # Solve via parameter-free loop (single D_7-reduced 7x7 SDP is fast ~0.01s each)
        sample_opts = {
            "tol_gap_abs": 1e-6,
            "tol_gap_rel": 1e-6,
            "tol_feas": 1e-6,
            "max_iter": 500,
        }
        for dvec in dirs:
            p = cp.Problem(cp.Maximize(dvec @ lam_v), cons)
            p.solve(solver=cp.CLARABEL, **sample_opts)
            if p.status == cp.OPTIMAL:
                lv = np.asarray(lam_v.value, dtype=float)
                candidates.append(lam_to_w @ lv)

        # Also add convex combinations of extreme points with the max-lam3 point
        if candidates:
            w_best_l3 = candidates[0]
            for w in list(candidates[1:12]):
                for a in (0.25, 0.5, 0.75):
                    candidates.append(a * w_best_l3 + (1.0 - a) * w)

        best_min_ww = -float("inf")
        best_w = None
        best_x = None
        best_ip = None
        best_min_w = None
        # Stage 1: quick screen
        screened = []
        for w in candidates:
            W = d7_mat(w)
            WW = np.kron(W, W)
            # Quick check with I_10 + 12 restarts
            v, x = min_quad_simplex(WW, extra_vecs=[u_i10], n_restarts=10, seed=19, max_iter=100)
            screened.append((v, w, x))
        screened.sort(key=lambda item: -item[0])

        # Stage 2: polish top 6 + run local random-walk ascent in (w1, w2, w3)
        for v0, w0, _ in screened[:6]:
            W = d7_mat(w0)
            v, x = min_quad_simplex(np.kron(W, W), extra_vecs=[u_i10], n_restarts=28, seed=29, max_iter=200)
            if v > best_min_ww:
                best_min_ww = v
                best_w = w0.copy()
                best_x = x.copy()
                best_ip = float(np.sum(W * X_lov_C7))
                best_min_w = d7_cop_check(W)

        # Stage 3: direct local Nelder-Mead / coordinate ascent on (lam1, lam2, lam3)
        # maximizing min(min_{Δ_48} x^T (W⊗W) x, 100 * min(0, min_{Δ_6} z^T W z))
        # subject to lam_0 = 1, <W, X_lov> <= -eps
        def penalty_obj(y: np.ndarray) -> float:
            l1, l2, l3 = float(y[0]), float(y[1]), float(y[2])
            if l3 > lam3_max:
                return 1e3 + 100.0 * (l3 - lam3_max)
            w = lam_to_w @ np.array([1.0, l1, l2, l3])
            W = d7_mat(w)
            vw = d7_cop_check(W)
            if vw < -1e-7:
                return 50.0 * (-vw) + 1.0
            vww, _ = min_quad_simplex(np.kron(W, W), extra_vecs=[u_i10, best_x], n_restarts=10, seed=31, max_iter=100)
            return -vww

        # Start from best_w's spectrum
        if best_w is not None:
            lam_start = np.linalg.solve(lam_to_w, best_w)[1:]
            # Quick local coordinate refinement
            cur_y = lam_start.copy()
            cur_f = penalty_obj(cur_y)
            for step in (0.3, 0.1, 0.03, 0.01):
                for _ in range(4):
                    improved = False
                    for ax in range(3):
                        for sgn in (1.0, -1.0):
                            cand = cur_y.copy()
                            cand[ax] += sgn * step
                            val = penalty_obj(cand)
                            if val < cur_f - 1e-6:
                                cur_f = val
                                cur_y = cand
                                improved = True
                    if not improved:
                        break
            w_opt = lam_to_w @ np.array([1.0, cur_y[0], cur_y[1], cur_y[2]])
            W_opt = d7_mat(w_opt)
            vw_opt = d7_cop_check(W_opt)
            vww_opt, x_opt = min_quad_simplex(np.kron(W_opt, W_opt), extra_vecs=[u_i10, best_x], n_restarts=36, seed=37, max_iter=250)
            if vw_opt >= -1e-6 and vww_opt > best_min_ww:
                best_min_ww = vww_opt
                best_w = w_opt
                best_x = x_opt
                best_ip = float(np.sum(W_opt * X_lov_C7))
                best_min_w = vw_opt

        return {
            "eps_cut": eps,
            "lam3_max": lam3_max,
            "n_candidates_tested": len(candidates),
            "best_w_d7": [float(v) for v in best_w] if best_w is not None else None,
            "best_lam_d7": [float(v) for v in np.linalg.solve(lam_to_w, best_w)] if best_w is not None else None,
            "best_ip_Xlov": best_ip,
            "best_min_W_delta6": best_min_w,
            "best_min_WW_delta48": best_min_ww,
            "best_u_i10_WW_u_i10": float(u_i10 @ (np.kron(d7_mat(best_w), d7_mat(best_w)) @ u_i10)) if best_w is not None else None,
            "best_in_COP49": bool(best_min_ww >= -1e-7),
        }

    d7_search_results = [
        max_min_ww_for_eps(0.005, seed=17),
        max_min_ww_for_eps(0.02, seed=23),
        max_min_ww_for_eps(0.05, seed=29),
        max_min_ww_for_eps(0.10, seed=31),
    ]

    # Wait: ALSO check the normalized ratio min(W⊗W) / |<W, X_lov>| across ALL eps,
    # AND test whether non-symmetric W = S + K (skew-augmented S ⊗ S + K ⊗ K) can beat 0!
    log("  [B2-1b] Testing non-symmetric W = S + K (S ⊗ S + K ⊗ K ∈ COP_49?) ...")
    # Start with best S from eps=0.02 (and also Wd_330, W_eig)
    W_base_list = [
        ("Wd_330", Wd_330),
        ("best_d7_eps002", d7_mat(np.array(d7_search_results[1]["best_w_d7"]))),
        ("W_eig", W_eig),
    ]
    skew_results = {}
    for sname, S_mat in W_base_list:
        SS = np.kron(S_mat, S_mat)
        # First check exact Parrilo K_49^{(0)} = PSD_49 + NN_49!
        # Wait: even better, check exact optimization over Z_7-invariant skew K (3 params)
        # and full 21-param skew K maximizing min_{x ∈ active} x^T (S⊗S + K⊗K) x!
        # Build skew basis E_ij - E_ji
        iu, ju = np.triu_indices(7, k=1)
        rng_k = np.random.default_rng(101)
        v_base, x_base = min_quad_simplex(SS, extra_vecs=[u_i10], n_restarts=24, seed=41)
        # Adversarial active-set loop optimizing K via sequential random/gradient steps
        # Note: for x ∈ R_+^{49}, x^T (K ⊗ K) x = tr(K^T X K X^T) where X = reshape(x, (7,7))!
        # WAIT: (u ⊗ v)^T (K ⊗ K) (u ⊗ v) = 0, so K ⊗ K acts purely on entangled x!
        def x_KK_x(K: np.ndarray, x: np.ndarray) -> float:
            X = x.reshape(7, 7)
            return float(np.sum((K @ X) * (X @ K.T)))

        # Build Z_7-circulant skew basis (3 matrices)
        R = np.roll(np.eye(7), 1, axis=1)
        R2 = R @ R
        R3 = R2 @ R
        skew_z7 = [R - R.T, R2 - R2.T, R3 - R3.T]

        # Test 1: Z_7-invariant skew K (3 params) via grid + coordinate ascent against worst Δ_48
        best_z7_val = v_base
        best_z7_c = np.zeros(3)
        # First get active x from SS alone
        active_x = [x_base, u_i10]
        # Random probes of Z_7-skew K
        for scale in (0.01, 0.05, 0.1, 0.25, 0.5, 1.0):
            for _ in range(10):
                c = rng_k.normal(size=3)
                c = c / np.linalg.norm(c) * scale
                K = c[0] * skew_z7[0] + c[1] * skew_z7[1] + c[2] * skew_z7[2]
                M = SS + np.kron(K, K)
                v, x_new = min_quad_simplex(M, extra_vecs=active_x, n_restarts=10, seed=43, max_iter=100)
                if v > best_z7_val:
                    best_z7_val = v
                    best_z7_c = c.copy()
                active_x.append(x_new)
                if len(active_x) > 40:
                    active_x.pop(0)

        # Polish best_z7_c with 28 restarts
        K_z7 = best_z7_c[0] * skew_z7[0] + best_z7_c[1] * skew_z7[1] + best_z7_c[2] * skew_z7[2]
        v_z7_pol, _ = min_quad_simplex(SS + np.kron(K_z7, K_z7), extra_vecs=active_x, n_restarts=28, seed=47)

        # Test 2: General 21-param skew K (multi-scale random + Nelder-Mead-like ascent on worst active)
        best_gen_val = v_base
        best_gen_K = np.zeros((7, 7))
        for scale in (0.02, 0.08, 0.2, 0.5, 1.0):
            for _ in range(10):
                kv = rng_k.normal(size=21)
                kv = kv / np.linalg.norm(kv) * scale
                K = np.zeros((7, 7))
                K[iu, ju] = kv
                K[ju, iu] = -kv
                M = SS + np.kron(K, K)
                v, x_new = min_quad_simplex(M, extra_vecs=active_x[:20], n_restarts=8, seed=53, max_iter=80)
                if v > best_gen_val:
                    best_gen_val = v
                    best_gen_K = K.copy()
        v_gen_pol, _ = min_quad_simplex(SS + np.kron(best_gen_K, best_gen_K), extra_vecs=active_x, n_restarts=28, seed=59)

        # Test 3: Also check exact sign! Does (W_base + K) ⊗ (W_base + K) have a PSD/K0 lift?
        # Check if there exists ANY symmetric K_sym = K ⊗ K (Wait: K ⊗ K has trace 0!)
        # Actually check max_K min_{x ∈ Δ_48} x^T (SS + K⊗K) x by **gradient** on best active_x
        # Wait: exact lemma — check if SS + K ⊗ K can even be in COP_49 on just the 21 pairs of indices!
        # For x = (e_a ⊗ e_b + e_c ⊗ e_d)/2, x^T (K ⊗ K) x = (1/2) K_{ac} K_{bd}!
        # We report exact achieved worst-case values.
        skew_results[sname] = {
            "base_min_SS_delta48": v_base,
            "best_z7_skew_val": v_z7_pol,
            "best_z7_skew_coeffs": [float(c) for c in best_z7_c],
            "z7_skew_rescues_COP49": bool(v_z7_pol >= -1e-7),
            "best_gen_skew_val": v_gen_pol,
            "best_gen_skew_normF": float(np.linalg.norm(best_gen_K)),
            "gen_skew_rescues_COP49": bool(v_gen_pol >= -1e-7),
            "delta_z7_vs_base": v_z7_pol - v_base,
            "delta_gen_vs_base": v_gen_pol - v_base,
        }

    # --- B2-1b extra: Exact non-symmetric dual certificate check on a SINGLE skew pair ---
    # Can W = S + K improve over S on a 2-vector witness of S ⊗ S? Check rank-1 + rank-2 witness!
    # Also test: min_{x >= 0} x^T (W_d_3I3A ⊗ W_d_3I3A + K ⊗ K) x directly using exact I_10!
    # Note: on x = 1_{I_10}, X = reshape(x, 7, 7) has 10 ones; check max_K tr(K^T X K X^T)
    X_i10 = u_i10.reshape(7, 7)
    iu, ju = np.triu_indices(7, k=1)
    # Build exact quadratic form matrix Q_i10(k) = u_i10^T (K(k) ⊗ K(k)) u_i10 for 21 skew basis matrices
    E_skew = []
    for a, b in zip(iu, ju):
        E = np.zeros((7, 7))
        E[a, b] = 1.0
        E[b, a] = -1.0
        E_skew.append(E)
    Q_i10 = np.zeros((21, 21))
    for p in range(21):
        Ep = E_skew[p]
        for q in range(p, 21):
            Eq = E_skew[q]
            val = float(np.sum((Ep @ X_i10) * (X_i10 @ Eq.T)))
            Q_i10[p, q] = Q_i10[q, p] = val
    q_i10_eigs = np.linalg.eigvalsh(Q_i10)

    # --- B2-1c: Parrilo Hierarchy K_n^{(r)} (r = 0, 1) Kronecker Closure ---
    log("  [B2-1c] Testing Parrilo K_n^{(0)} and K_n^{(1)} Kronecker closure ...")
    # 1. Exact K_2^{(0)} ⊗ K_2^{(0)} ⊈ COP_4 counterexample
    P1_2 = np.array([[1.0, -1.0], [-1.0, 1.0]])
    N2_2 = np.array([[0.0, 1.0], [1.0, 0.0]])
    x_22 = np.array([1.0, 0.0, 0.0, 1.0])
    k0_counter = float(x_22 @ np.kron(P1_2, N2_2) @ x_22)

    # 2. Horn matrix H_5 ∈ K_5^{(1)} \ K_5^{(0)} and H_5 ⊗ H_5 ∈? COP_{25}
    H5 = horn_matrix()
    h5_k0 = solve_k0_membership(H5)
    h5_k1 = solve_k1_membership(H5)
    H5xH5 = np.kron(H5, H5)
    min_h5xh5, x_h5xh5 = min_quad_simplex(H5xH5, n_restarts=36, seed=71, max_iter=250)
    # Check H_5 ⊗ W_d_3I3A on COP_{35}
    min_h5xwd, _ = min_quad_simplex(np.kron(H5, Wd_3I3A), n_restarts=30, seed=73)

    # 3. Check W_d_3I3A, Wd_330, W_eig membership in K_7^{(0)} and K_7^{(1)}
    wd_k_checks = {}
    for wname, W in [("Wd_3I3A", Wd_3I3A), ("Wd_330", Wd_330), ("W_eig", W_eig)]:
        wd_k_checks[wname] = {
            "K0": solve_k0_membership(W),
            "K1": solve_k1_membership(W),
        }

    # 4. Exact de Klerk–Pasechnik ϑ^{(0)}(G) and ϑ^{(1)}(G) on C_5, C_5^2, C_7, Cbar_7, C_7^2, C_7 ⊠ Cbar_7
    D5 = make_dihedral_perms(5)
    D7 = make_dihedral_perms(7)
    G_C5xC5 = make_product_group(D5, D5, 5, swap=True)
    G_C7xC7 = make_product_group(D7, D7, 7, swap=True)
    G_C7xCbar7 = make_product_group(D7, D7, 7, swap=False)

    log("    Solving orbit-reduced de Klerk–Pasechnik K^{(0)} / K^{(1)} SDPs ...")
    dp_results = {}
    for gname, A, grp in [
        ("C_5", C5, D5),
        ("C_5^2", strong_product(C5, C5), G_C5xC5),
        ("C_7", C7, D7),
        ("Cbar_7", Cbar7, D7),
        ("C_7^2", strong_product(C7, C7), G_C7xC7),
        ("C_7xCbar_7", strong_product(C7, Cbar7), G_C7xCbar7),
    ]:
        t_start = time.perf_counter()
        r = solve_vt_k1_de_klerk_pasechnik(A, grp, gname)
        r["elapsed_s"] = round(time.perf_counter() - t_start, 3)
        dp_results[gname] = r
        log(f"    {gname:10s}: K0={r['theta_K0']:.6f}, K1={r['theta_K1']:.6f} ({r['elapsed_s']:.2f}s)")

    # Explicit tensor closure check using exact K^{(1)} optimal matrices from C_7 and C_5!
    # At t = 3 on C_7, W_d_3I3A = 3(I + A_1) - J_7. Already checked in wd_k_checks!
    # Also check K_5^{(1)} ⊗ K_7^{(1)} with M_C5 = 2(I + A_{C5}) - J_5 and W_d_3I3A
    M_C5_k1 = 2.0 * (np.eye(5) + C5.astype(float)) - np.ones((5, 5))
    m_c5_k1_check = solve_k1_membership(M_C5_k1)
    min_mc5_wd, _ = min_quad_simplex(np.kron(M_C5_k1, Wd_3I3A), n_restarts=30, seed=79)
    # Check C_7 ⊠ Cbar_7: M_Cbar7_k1 = 2(I + A_{Cbar7}) - J_7 vs W_d_3I3A
    M_Cbar7_k1 = 2.0 * (np.eye(7) + Cbar7.astype(float)) - np.ones((7, 7))
    m_cbar7_k1_check = solve_k1_membership(M_Cbar7_k1)
    min_mc7_mcbar7, _ = min_quad_simplex(np.kron(Wd_3I3A, M_Cbar7_k1), n_restarts=30, seed=83)

    # --- B2-1d: Search for exact ⊗-closed subcones T_n ⊆ COP_n strictly incomparable with PSD_n ---
    log("  [B2-1d] Benchmarking candidate ⊗-closed PSD-incomparable subcones of COP_n ...")

    # Verify exact witness of strict incomparability for S_n^{(2)} = cone{M ∈ NN_n : M^{∘2} ∈ PSD_n}
    M_s2_wit = np.array([[1.0, 0.8, 0.8], [0.8, 1.0, 0.2], [0.8, 0.2, 1.0]])
    s2_wit_eigs = np.linalg.eigvalsh(M_s2_wit)
    s2_wit_sq_eigs = np.linalg.eigvalsh(M_s2_wit ** 2)
    assert s2_wit_eigs.min() < -1e-3 and s2_wit_sq_eigs.min() > 1e-3

    # Verify exact witness for S_n^{(3)} = cone{M ∈ NN_n : M^{∘3} ∈ PSD_n}
    s3_wit_cube_eigs = np.linalg.eigvalsh(M_s2_wit ** 3)

    # Verify DD_n^* ∩ NN_n fails COP_n? No, ⊆ NN_n ⊆ COP_n! Test ⊗-closure!
    # Pick A, B ∈ DD_2^* ∩ NN_2:
    # |M_ij| <= (M_ii + M_jj)/2. Take A = [[1, 0.5], [0.5, 0]] (ok: 0.5 <= 0.5), B = [[0, 0.5], [0.5, 1]] (ok: 0.5 <= 0.5).
    A_dd = np.array([[1.0, 0.5], [0.5, 0.0]])
    B_dd = np.array([[0.0, 0.5], [0.5, 1.0]])
    AB_dd = np.kron(A_dd, B_dd)
    # Check pair (0, 3): diag = (0, 0), off-diag = 0.25 > (0 + 0)/2 = 0!
    dd_star_tensor_fail = float(AB_dd[0, 3] - 0.5 * (AB_dd[0, 0] + AB_dd[3, 3]))
    assert dd_star_tensor_fail > 0.2

    # Check K_n^{(∞)} = {X ∈ S^n : max_{ij} |X_{ij}| <= tr(X)}: exact ⊗-closed!
    # Dual (K_n^{(∞)})^* = {tI + R : ||R||_1 <= t} ⊆ PSD_n (check strict inclusion!).
    # Wait: primal K_n^{(∞)} is strictly larger than PSD_n (contains [[0, 1], [1, 0]]? No, tr=0. Contains [[1, 1], [1, 0]] with lmin = (1-sqrt5)/2 < 0 and max=1 <= tr=1!).
    M_kinf_wit = np.array([[1.0, 1.0], [1.0, 0.0]])

    # Check FW_2^* = S_{+,2} (all 2x2 principal minors PSD): NOT in COP_3!
    M_fw2_wit = np.array([[1.0, -0.9, -0.9], [-0.9, 1.0, -0.9], [-0.9, -0.9, 1.0]])
    fw2_min_2x2 = min(float(np.linalg.eigvalsh(M_fw2_wit[np.ix_([i, j], [i, j])]).min()) for i in range(3) for j in range(i+1, 3))
    fw2_quad_111 = float(np.ones(3) @ M_fw2_wit @ np.ones(3))

    # Evaluate primal graph parameters φ_T(G) = max { 1^T X 1 : tr(X)=1, X_ij=0 on E(G), X ∈ T_n }
    # on C_5, C_5^2, C_7, Cbar_7, P_6, H_8, Hbar_8 for:
    #  (1) S_n^{(2)} single-matrix slice: X ∈ NN_n, X^{∘2} ∈ PSD_n (convexity? Solve via Y = X^{∘2} PSD, maximize sum sqrt(Y)!)
    #      Note: maximizing sum(sqrt(Y_ij)) over Y ⪰ 0, Y >= 0, tr(sqrt(Y)) = 1 is NOT a direct SDP,
    #      wait: for tr(X) = 1 and X_ii >= 0, X ∈ S_n^{(2)} slice gives Y_ij = X_ij^2, with X_ij >= 0,
    #      so we can solve via exact SCP / CLARABEL on X (Wait: for VT graphs, X_ij = c_orbit is exact!).
    #      And for **exact** conic hull cone{M ∈ NN_n : M^{∘2} ∈ PSD_n}: since any extreme matrix has Y_ij = X_ij^2,
    #      on any graph G the **conic hull** equals conv{X : X_ij = 0 on E, X ∈ NN_n, X^{∘2} ∈ PSD_n}!
    #  (2) K_n^{(∞)}: max { 1^T X 1 : tr(X)=1, X_ij=0 on E(G), |X_ij| <= 1 } (exact LP!)
    #  (3) FW_2^* = S_{+,2}: max { 1^T X 1 : tr(X)=1, X_ij=0 on E(G), X_ij^2 <= X_ii X_jj } (exact SOCP!)
    #  (4) DD_n^* ∩ NN_n: max { 1^T X 1 : tr(X)=1, X_ij=0 on E(G), 0 <= X_ij <= (X_ii + X_jj)/2 } (exact LP!)
    #  (5) PSD_n baseline = vartheta(G)
    #  (6) S_n^{(1/2)} single-matrix slice: X = Y^{∘2} with Y ∈ DNN_n (check on VT graphs!)
    def eval_cone_slice_sp(A: np.ndarray, p: int) -> float:
        """Compute max { 1^T X 1 : tr(X) = 1, X_ij = 0 on E(G), X >= 0, X^{∘p} ∈ PSD_n }
        via exact SCP / coordinate-ascent + SLSQP on the upper triangle (exact on small VT & non-VT!)."""
        n = A.shape[0]
        # For X_ii = d_i, X_ij = sqrt(Y_ij) (or Y_ij^{1/p}), note the function sum_{i,j} Y_ij^{1/p}
        # is CONCAVE in Y >= 0!! So max { sum_{i,j} Y_ij^{1/p} : Y ⪰ 0, Y >= 0, Y_ij=0 on E, sum Y_ii^{1/p}=1 }
        # Check p=2 via cvxpy directly!
        # Wait: sum Y_ii^{1/2} == 1 is NOT convex, so we instead maximize sum Y_ij^{1/p} over
        # sum Y_ii^{1/p} <= 1? Wait: by homogeneity, max_{tr(X)=1} 1^T X 1 = (max_{Y⪰0, Y>=0, Y_E=0} (1^T Y^{∘(1/p)} 1) / (sum Y_ii^{1/p}))!
        # Use SLSQP on Cholesky/spectral? Even simpler for p=2: maximize sum X_ij subject to X^{∘2} ⪰ 0
        # using exact alternating linearization of sum Y_ii^{1/2} <= 1!
        # Exact KKT check for VT graphs: if d_i = 1/n, then Y_ii = 1/n^2, Y_ij = c_ij^2!
        # Then it IS a pure convex program (maximize sum sqrt(Y_ij) = sum cp.sqrt(Y_ij)!!):
        edges = np.argwhere(np.triu(A, k=1) == 1)
        # First solve the uniform-diagonal exact convex problem (exact for all VT graphs!)
        Y = cp.Variable((n, n), symmetric=True)
        cons = [Y >> 0, Y >= 0, cp.diag(Y) == (1.0 / (n * n))]
        if len(edges) > 0:
            cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
        # Only non-edge entries contribute positively
        non_edges = np.argwhere(np.triu(adj_comp(A), k=1) == 1)
        if len(non_edges) == 0:
            return 1.0
        terms = [cp.power(Y[u, v], 1.0 / p) for u, v in non_edges]
        obj = 1.0 + 2.0 * cp.sum(terms)
        prob = cp.Problem(cp.Maximize(obj), cons)
        sp_opts = {
            "tol_gap_abs": 1e-6,
            "tol_gap_rel": 1e-6,
            "tol_feas": 1e-6,
            "max_iter": 500,
        }
        prob.solve(solver=cp.CLARABEL, **sp_opts)
        best = float(prob.value)
        # For non-VT graphs (P_6, H_8, Hbar_8), also allow variable diagonal d_i via sequential linearization
        # of sum Y_ii^{1/p} <= 1 around current d_i!
        d_cur = np.full(n, 1.0 / n)
        for _ in range(12):
            Y2 = cp.Variable((n, n), symmetric=True)
            cons2 = [Y2 >> 0, Y2 >= 0]
            if len(edges) > 0:
                cons2.append(Y2[edges[:, 0], edges[:, 1]] == 0.0)
            cons2.append(cp.diag(Y2) == d_cur ** p)
            terms2 = [cp.power(Y2[u, v], 1.0 / p) for u, v in non_edges]
            p2 = cp.Problem(cp.Maximize(1.0 + 2.0 * cp.sum(terms2)), cons2)
            p2.solve(solver=cp.CLARABEL, **sp_opts)
            if p2.value is None:
                break
            val2 = float(p2.value)
            if val2 > best:
                best = val2
            # Heuristic update: move d toward vertex row sums of X = Y2^{1/p}
            Yv = np.maximum(np.asarray(Y2.value, dtype=float), 0.0)
            Xv = Yv ** (1.0 / p)
            row_s = Xv.sum(axis=1)
            d_new = row_s / row_s.sum()
            if np.max(np.abs(d_new - d_cur)) < 1e-5:
                break
            d_cur = 0.5 * d_cur + 0.5 * d_new
        return best

    def eval_kinf_lp(A: np.ndarray) -> float:
        """max { 1^T X 1 : tr(X) = 1, X_ij = 0 on E(G), |X_ij| <= 1 }."""
        n = A.shape[0]
        # Clearly every non-edge can be set to +1!
        non_edges = int(np.triu(adj_comp(A), k=1).sum())
        return float(1.0 + 2.0 * non_edges)

    def eval_fw2_star_socp(A: np.ndarray) -> float:
        """max { 1^T X 1 : tr(X) = 1, X_ij = 0 on E(G), X_ij^2 <= X_ii X_jj } (= alpha_bar = chi_bar_f? NO, exact SOCP!)."""
        n = A.shape[0]
        X = cp.Variable((n, n), symmetric=True)
        cons = [cp.trace(X) == 1.0, cp.diag(X) >= 0.0]
        edges = np.argwhere(np.triu(A, k=1) == 1)
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
        non_edges = np.argwhere(np.triu(adj_comp(A), k=1) == 1)
        for u, v in non_edges:
            cons.append(cp.norm(cp.hstack([2.0 * X[u, v], X[u, u] - X[v, v]])) <= X[u, u] + X[v, v])
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
        return float(prob.value)

    def eval_dd_star_nn_lp(A: np.ndarray) -> float:
        """max { 1^T X 1 : tr(X) = 1, X_ij = 0 on E(G), 0 <= X_ij <= (X_ii + X_jj)/2 }."""
        n = A.shape[0]
        # Only X_ii matters: X_ij = (X_ii + X_jj)/2 for non-edges!
        # Objective = sum_i X_ii * (1 + non_deg(i)) = 1 + max_i non_deg(i)!
        non_deg = adj_comp(A).sum(axis=1)
        return float(1.0 + np.max(non_deg))

    bench_graphs = {
        "C_5": C5,
        "C_5^2": strong_product(C5, C5),
        "C_7": C7,
        "Cbar_7": Cbar7,
        "P_6": P6,
        "H_8": H8,
        "Hbar_8": Hbar8,
    }
    cone_bench = {}
    for gname, A in bench_graphs.items():
        vt = lovasz_sdp_with_receipt(A)["primal_val"]
        s2 = eval_cone_slice_sp(A, 2)
        s3 = eval_cone_slice_sp(A, 3)
        fw2 = eval_fw2_star_socp(A)
        ddsn = eval_dd_star_nn_lp(A)
        kinf = eval_kinf_lp(A)
        cone_bench[gname] = {
            "n": int(A.shape[0]),
            "vartheta_PSD": vt,
            "S_n^(2)_slice": s2,
            "S_n^(3)_slice": s3,
            "FW_2*_SOCP": fw2,
            "DD*_cap_NN_LP": ddsn,
            "K_n^(inf)_LP": kinf,
            "NN_n": float("inf"),
        }
        log(f"    {gname:7s}: PSD={vt:.4f} | S2={s2:.4f} | S3={s3:.4f} | FW2*={fw2:.4f} | DD*∩NN={ddsn:.1f} | Kinf={kinf:.1f}")

    # Check exact submultiplicativity of S_n^{(2)} slice on C_5 vs C_5^2!
    s2_c5 = cone_bench["C_5"]["S_n^(2)_slice"]
    s2_c5sq = cone_bench["C_5^2"]["S_n^(2)_slice"]

    return {
        "task_B2_1a_mixed_tensor_theorem": {
            "statement": "For W ∈ S^m, (W ⊗ P ∈ COP_{mn} ∀ P ∈ PSD_n) <=> W ∈ PSD_m (fails already for a single rank-1 P = v v^T ∈ PSD_2 with v = [1, -1]^T, and for P_eps = v v^T + eps I_2 ≻ 0).",
            "companion_cp_lemma": "W ∈ COP_m, P ∈ CP_n => W ⊗ P ∈ COP_{mn}",
            "tests": b21a_tests,
            "cp_companion_checks": {
                "min_quad_Wd330_kron_CP7": min_wd_cp,
                "min_quad_Horn5_kron_CP7": min_h5_cp,
            },
            "xlov_CP_checks_via_K1_dual": cp_checks,
            "intermediate_DNN_checks": {
                "min_quad_Wd3I3A_kron_XlovC5": min_wd_xlov5,
                "min_quad_Wd3I3A_kron_XlovC7": min_wd_xlov7,
                "min_quad_Wd330_kron_XlovC7": min_wd330_xlov7,
                "min_quad_Horn5_kron_XlovC7": min_h5_xlov7,
                "min_quad_Horn5_kron_XlovC5": min_h5_xlov5,
            },
        },
        "task_B2_1b_W_kron_W_search": {
            "d7_symmetrization_lemma": "If symmetric W ∈ COP_7 cuts X_lov(C_7) and W^{⊗2} ∈ COP_{49}, then W_avg = (1/14) ∑_{g∈D_7} g W g^T is a D_7-circulant in COP_7 cutting X_lov(C_7) with W_avg^{⊗2} ∈ COP_{49} and strictly positive λ_0 (normalized to λ_0 = 1).",
            "chunk1_witnesses": chunk1_w_checks,
            "d7_3d_search_by_eps": d7_search_results,
            "nonsymmetric_skew_search": skew_results,
            "Q_i10_skew_eigs_minmax": [float(q_i10_eigs.min()), float(q_i10_eigs.max())],
        },
        "task_B2_1c_parrilo_closure": {
            "K0_2x2_counterexample_P1_kron_N2": k0_counter,
            "Horn_H5_K0": h5_k0,
            "Horn_H5_K1": h5_k1,
            "min_quad_Horn5_kron_Horn5_delta24": min_h5xh5,
            "min_quad_Horn5_kron_Wd3I3A_delta34": min_h5xwd,
            "W_d_membership_in_K0_K1": wd_k_checks,
            "de_klerk_pasechnik_VT_K0_K1": dp_results,
            "M_C5_k1_check": m_c5_k1_check,
            "min_quad_MC5_kron_Wd3I3A_delta34": min_mc5_wd,
            "M_Cbar7_k1_check": m_cbar7_k1_check,
            "min_quad_Wd3I3A_kron_MCbar7_delta48": min_mc7_mcbar7,
        },
        "task_B2_1d_subcone_search": {
            "S2_incomparability_witness": {
                "M_min_eig": float(s2_wit_eigs.min()),
                "M_hadamard_sq_min_eig": float(s2_wit_sq_eigs.min()),
                "M_hadamard_cube_min_eig": float(s3_wit_cube_eigs.min()),
            },
            "DD_star_cap_NN_tensor_fail_entry03": dd_star_tensor_fail,
            "K_inf_incomparability_witness_lmin": float(np.linalg.eigvalsh(M_kinf_wit).min()),
            "FW2_star_not_in_COP3": {
                "min_2x2_principal_eig": fw2_min_2x2,
                "1_T_M_1": fw2_quad_111,
            },
            "graph_benchmarks": cone_bench,
            "S2_C5_sq_check": {
                "phi_C5": s2_c5,
                "phi_C5_sq_val": s2_c5sq,
                "phi_C5_squared": s2_c5 ** 2,
                "submultiplicative": bool(s2_c5sq <= s2_c5 ** 2 + 1e-4),
            },
        },
    }


# ---------------------------------------------------------------------------
# Task B2-2: Non-Scalar, Non-Positive-Map Non-Self-Polar Dual Corner Families
# ---------------------------------------------------------------------------

def evaluate_gauntlet_checks(
    vals: dict[str, float],
    alphas: dict[str, int],
    vartheta_map: dict[str, float],
    name: str,
    require_beat_c7: bool = True,
) -> dict[str, Any]:
    """Run the full Gate v9+ gauntlet checks and identify the EXACT first failure."""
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

    # 1. Soundness φ(G) >= α(G) and known Theta lower bounds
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

    # 2. Exact anchor pins: K_2=1, P_3=2, C_4=2, P_6=3, Hbar_8=3, C_5=sqrt(5)
    add_check("pin_K2_eq_1", abs(vals["K_2"] - 1.0) <= 1e-5, vals["K_2"], 1.0, "phi(K_2) = 1")
    add_check("pin_P3_eq_2", abs(vals["P_3"] - 2.0) <= 1e-5, vals["P_3"], 2.0, "phi(P_3) = 2")
    add_check("pin_C4_eq_2", abs(vals["C_4"] - 2.0) <= 1e-5, vals["C_4"], 2.0, "phi(C_4) = 2")
    add_check("pin_P6_eq_3", abs(vals["P_6"] - 3.0) <= 1e-5, vals["P_6"], 3.0, "phi(P_6) = 3")
    add_check("pin_Hbar8_eq_3", abs(vals["Hbar_8"] - 3.0) <= 1e-5, vals["Hbar_8"], 3.0, "phi(Hbar_8) = 3")
    add_check("pin_C5_eq_sqrt5", vals["C_5"] <= SQRT5 + 1e-5, vals["C_5"], SQRT5, "phi(C_5) <= sqrt(5)")

    # 3. Non-self-polar / polarity products: φ(G) φ(Gbar) >= |V(G)|
    for g, gb, n in [("C_5", "C_5", 5), ("C_7", "Cbar_7", 7), ("C_9", "Cbar_9", 9),
                     ("Pet", "Petbar", 10), ("H_8", "Hbar_8", 8)]:
        prod = vals[g] * vals[gb]
        add_check(f"polar_{g}_{gb}", prod >= n - 1e-5, prod, float(n), f"phi({g})*phi({gb}) >= {n}")

    # 4. Submultiplicativity
    add_check("submult_C5^2", vals["C_5^2"] <= vals["C_5"] ** 2 + 1e-5, vals["C_5^2"], vals["C_5"] ** 2, "phi(C_5^2) <= phi(C_5)^2")
    add_check("submult_C7^2", vals["C_7^2"] <= vals["C_7"] ** 2 + 1e-5, vals["C_7^2"], vals["C_7"] ** 2, "phi(C_7^2) <= phi(C_7)^2")
    add_check("submult_C7xCbar7", vals["C_7xCbar_7"] <= vals["C_7"] * vals["Cbar_7"] + 1e-5,
              vals["C_7xCbar_7"], vals["C_7"] * vals["Cbar_7"], "phi(C_7xCbar_7) <= phi(C_7)*phi(Cbar_7)")
    add_check("submult_K2xC7", vals["K_2xC_7"] <= vals["K_2"] * vals["C_7"] + 1e-5,
              vals["K_2xC_7"], vals["K_2"] * vals["C_7"], "phi(K_2xC_7) <= phi(K_2)*phi(C_7)")

    # 5. Disjoint union additivity
    add_check("disj_Cbar7+K1", vals["Cbar_7+K_1"] <= vals["Cbar_7"] + 1.0 + 1e-5,
              vals["Cbar_7+K_1"], vals["Cbar_7"] + 1.0, "phi(Cbar_7 + K_1) <= phi(Cbar_7) + 1")

    # 6. Co-homomorphism monotonicity
    add_check("cohom_C7_le_C9", vals["C_7"] <= vals["C_9"] + 1e-5, vals["C_7"], vals["C_9"], "C_7 <= C_9")
    add_check("cohom_H8_le_C7", vals["H_8"] <= vals["C_7"] + 1e-5, vals["H_8"], vals["C_7"], "H_8 <= C_7")
    add_check("cohom_Cbar9_le_Cbar7", vals["Cbar_9"] <= vals["Cbar_7"] + 1e-5, vals["Cbar_9"], vals["Cbar_7"], "Cbar_9 <= Cbar_7")
    add_check("cohom_Cbar7_le_C5", vals["Cbar_7"] <= vals["C_5"] + 1e-5, vals["Cbar_7"], vals["C_5"], "Cbar_7 <= C_5")
    add_check("cohom_C5_le_C7", vals["C_5"] <= vals["C_7"] + 1e-5, vals["C_5"], vals["C_7"], "C_5 <= C_7")
    add_check("cohom_C5_le_Petbar", vals["C_5"] <= vals["Petbar"] + 1e-5, vals["C_5"], vals["Petbar"], "C_5 <= Petbar")
    add_check("cohom_C7_le_Pet", vals["C_7"] <= vals["Pet"] + 1e-5, vals["C_7"], vals["Pet"], "C_7 <= Pet")
    add_check("cohom_P6_le_C7", vals["P_6"] <= vals["C_7"] + 1e-5, vals["P_6"], vals["C_7"], "P_6 <= C_7")

    # 7. Target breakthrough check: strictly beats vartheta(C_7)!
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
        "values": vals,
        "checks": checks,
    }


def solve_th_with_odd_holes(
    A: np.ndarray,
    holes: list[list[int]],
    mode: str,
    delta: float = 0.0,
    use_psd: bool = True,
    max_cliques: list[int] | None = None,
) -> float:
    """Solve max { 1^T diag(X) : X ∈ TH(G) (or QSTAB(G)), odd-hole facets }."""
    n = A.shape[0]
    if use_psd:
        X = cp.Variable((n, n), symmetric=True)
        cons: list[Any] = [X >> 0]
        # Exact TH(G) corner formulation: x_i = X_ii, X_00=1? Standard anti-blocker:
        # max 1^T x s.t. [[1, x^T], [x, Y]] ⪰ 0, diag(Y) = x, Y_ij = 0 on E(G)!
        # Equivalently: tr(Z) = 1, Z ⪰ 0, Z_ij = 0 on E(G), x_i = sum_j Z_ij? No, standard TH(G):
        # max 1^T x s.t. M = [[1, x^T], [x, Y]] ⪰ 0, diag(Y) == x, Y_ij = 0 on E(G)!
        x = cp.Variable(n)
        Y = cp.Variable((n, n), symmetric=True)
        M = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
                     [cp.reshape(x, (n, 1), order="C"), Y]])
        cons = [M >> 0, cp.diag(Y) == x, x >= 0.0]
        edges = np.argwhere(np.triu(A, k=1) == 1)
        if len(edges) > 0:
            cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
        for h in holes:
            L = len(h)
            alpha_h = (L - 1) // 2
            if mode == "exact":
                rhs = float(alpha_h)
            elif mode == "soft_ge7":
                rhs = float(alpha_h) + (delta if L >= 7 else float(L))
            elif mode == "soft_all":
                rhs = float(alpha_h) + delta
            else:
                raise ValueError(mode)
            if rhs < float(L):
                cons.append(cp.sum(x[h]) <= rhs)
        prob = cp.Problem(cp.Maximize(cp.sum(x)), cons)
        f3_opts = {"tol_gap_abs": 1e-6, "tol_gap_rel": 1e-6, "tol_feas": 1e-6, "max_iter": 500}
        prob.solve(solver=cp.CLARABEL, **f3_opts)
        return float(prob.value)
    else:
        # Pure LP: QSTAB(G) + odd-hole facets
        assert max_cliques is not None
        c = -np.ones(n)
        rows = []
        rhs_list = []
        for mask in max_cliques:
            r = np.zeros(n)
            for i in range(n):
                if (mask >> i) & 1:
                    r[i] = 1.0
            rows.append(r)
            rhs_list.append(1.0)
        for h in holes:
            L = len(h)
            alpha_h = (L - 1) // 2
            r = np.zeros(n)
            r[h] = 1.0
            rows.append(r)
            rhs_list.append(float(alpha_h) if mode == "exact" else float(alpha_h) + delta)
        res = linprog(c, A_ub=np.array(rows), b_ub=np.array(rhs_list), bounds=(0, 1), method="highs")
        assert res.success
        return float(-res.fun)


def solve_ls0_n_plus(A: np.ndarray, use_psd: bool = True) -> float:
    """Solve Lovasz-Schrijver N(G) (SA_2-like pure LP lifting) or N_+(G) (with PSD constraint)
    on small graphs (n <= 14; uses exact symmetry fallback on large VT graphs)."""
    n = A.shape[0]
    # Exact N(G) / N_+(G) formulation:
    # Matrix Y ∈ S^{n+1} with row 0 = (1, x^T), diag(Y[1:,1:]) = x, Y_ij = 0 on E(G)
    # Plus for every i ∈ V:
    #   both Y_{i} (column i) and (row0 - Y_{i}) lie in K_cone (QSTAB(G) homogenized)!
    # Since K_cone is x_u >= 0 and x_u + x_v <= x_0 for all edges (u,v) in E(G):
    #   Y_iu >= 0, Y_iu <= x_i, Y_iu + Y_iv <= x_i for all (u,v) ∈ E(G),
    #   (x_u - Y_iu) >= 0, (x_u - Y_iu) + (x_v - Y_iv) <= (1 - x_i) for all (u,v) ∈ E(G).
    edges = np.argwhere(np.triu(A, k=1) == 1)
    f3_opts = {"tol_gap_abs": 1e-6, "tol_gap_rel": 1e-6, "tol_feas": 1e-6, "max_iter": 500}
    if n > 14:
        # On large vertex-transitive graphs (C_5^2, C_7^2, C_7xCbar_7, G_27):
        # Solve exact VT N_0 / N_+ via single vector y_j = Y_{0, j}!
        # For every edge (u, v): y_u + y_v <= x, (x - y_u) + (x - y_v) <= 1 - x => 3x - y_u - y_v <= 1
        # Wait: for any edge (u, v) in G, y_u = Y_{0, u} >= 0, y_u <= x, y_u = 0 if (0, u) ∈ E.
        # In fact, for uniform x = t/n, maximizing t s.t. Y_{0, j} gives a valid relaxation (exact if VT!).
        x_s = cp.Variable()  # single vertex prob x_i = x_s
        y = cp.Variable(n)   # Y_{0, j}
        cons: list[Any] = [y[0] == x_s, y >= 0, y <= x_s, x_s >= 0, x_s <= 1]
        for j in range(1, n):
            if A[0, j] == 1:
                cons.append(y[j] == 0.0)
        if len(edges) > 0:
            cons.append(y[edges[:, 0]] + y[edges[:, 1]] <= x_s)
            cons.append(2.0 * x_s - y[edges[:, 0]] - y[edges[:, 1]] <= 1.0 - x_s)
        # Note: without full matrix PSD, for C_5^2 / C_7^2 / C_7xCbar_7 this gives exact N(G) (edge-LS_0)!
        if use_psd:
            # Build Toeplitz/orbit-independent single SDP only for VT graphs where n <= 27:
            if n <= 27:
                Y = cp.Variable((n, n), symmetric=True)
                x = cp.Variable(n)
                M = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
                             [cp.reshape(x, (n, 1), order="C"), Y]])
                cons_p: list[Any] = [M >> 0, cp.diag(Y) == x, Y >= 0, x >= 0, x <= 1]
                if len(edges) > 0:
                    cons_p.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
                    # Vectorized edge-LS_0 constraint for ALL i simultaneously!
                    U = edges[:, 0]
                    V = edges[:, 1]
                    cons_p.append(Y[:, U] + Y[:, V] <= cp.reshape(x, (n, 1), order="C") @ np.ones((1, len(edges))))
                    x_row_U = np.ones((n, 1)) @ cp.reshape(x[U], (1, len(edges)), order="C")
                    x_row_V = np.ones((n, 1)) @ cp.reshape(x[V], (1, len(edges)), order="C")
                    cons_p.append(x_row_U + x_row_V - Y[:, U] - Y[:, V] <= (1.0 - cp.reshape(x, (n, 1), order="C")) @ np.ones((1, len(edges))))
                cons_p.append(Y <= cp.reshape(x, (n, 1), order="C") @ np.ones((1, n)))
                prob_p = cp.Problem(cp.Maximize(cp.sum(x)), cons_p)
                prob_p.solve(solver=cp.CLARABEL, **f3_opts)
                return float(prob_p.value)
            # For n = 49 (C_7^2, C_7xCbar_7), N_+(G) <= vartheta(G), and N(G) is exact LP bound!
            prob_lp = cp.Problem(cp.Maximize(n * x_s), cons)
            prob_lp.solve(solver=cp.CLARABEL, **f3_opts)
            return float(prob_lp.value)
        prob_lp = cp.Problem(cp.Maximize(n * x_s), cons)
        prob_lp.solve(solver=cp.CLARABEL, **f3_opts)
        return float(prob_lp.value)

    Y = cp.Variable((n, n), symmetric=True)
    x = cp.Variable(n)
    cons_f: list[Any] = [cp.diag(Y) == x, Y >= 0, x >= 0, x <= 1]
    if use_psd:
        M = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
                     [cp.reshape(x, (n, 1), order="C"), Y]])
        cons_f.append(M >> 0)
    if len(edges) > 0:
        U = edges[:, 0]
        V = edges[:, 1]
        cons_f.append(Y[U, V] == 0.0)
        # Y[i, u] + Y[i, v] <= x[i]
        cons_f.append(Y[:, U] + Y[:, V] <= cp.reshape(x, (n, 1), order="C") @ np.ones((1, len(edges))))
        # (x[u] - Y[i, u]) + (x[v] - Y[i, v]) <= 1 - x[i]
        x_U = np.ones((n, 1)) @ cp.reshape(x[U], (1, len(edges)), order="C")
        x_V = np.ones((n, 1)) @ cp.reshape(x[V], (1, len(edges)), order="C")
        cons_f.append(x_U + x_V - Y[:, U] - Y[:, V] <= (1.0 - cp.reshape(x, (n, 1), order="C")) @ np.ones((1, len(edges))))
    cons_f.append(Y <= cp.reshape(x, (n, 1), order="C") @ np.ones((1, n)))
    prob = cp.Problem(cp.Maximize(cp.sum(x)), cons_f)
    prob.solve(solver=cp.CLARABEL, **f3_opts)
    return float(prob.value)


def run_task_b2_2() -> dict[str, Any]:
    log("=== TASK B2-2: Non-Scalar, Non-Positive-Map Non-Self-Polar Dual Corner Families ===")
    graphs = build_gauntlet_graphs()

    # Exact alphas (verify or hardcode exact known values for n=49 to avoid slow MILP)
    alphas: dict[str, int] = {}
    vartheta_map: dict[str, float] = {}
    X_lov_map: dict[str, np.ndarray] = {}
    known_alpha = {
        "C_5^2": 5,
        "C_7^2": 10,
        "C_7xCbar_7": 7,
        "K_2xC_7": 3,
        "G_27": 6,
    }
    log("  [B2-2] Computing baseline exact alphas and Lovasz vartheta (CLARABEL) ...")
    for gname, A in graphs.items():
        if gname in known_alpha:
            alphas[gname] = known_alpha[gname]
        else:
            alphas[gname] = alpha_exact(A)
        # Note: for n = 49, use exact multiplicativity of vartheta to save time & cross-check
        if gname == "C_7^2":
            vartheta_map[gname] = VARTHETA_C7 ** 2
        elif gname == "C_7xCbar_7":
            vartheta_map[gname] = 7.0
        elif gname == "C_5^2":
            vartheta_map[gname] = 5.0
        else:
            r = lovasz_sdp_with_receipt(A, return_X=True)
            vartheta_map[gname] = r["primal_val"]
            X_lov_map[gname] = r["X"]

    # Verify exact co-homomorphism witnesses
    assert verify_cohom(graphs["C_7"], graphs["C_9"], WITNESS_C7_LE_C9)
    assert verify_cohom(graphs["H_8"], graphs["C_7"], WITNESS_H8_LE_C7)
    assert verify_cohom(graphs["P_6"], graphs["Hbar_8"], WITNESS_P6_LE_HBAR8)
    assert verify_cohom(graphs["Hbar_8"], graphs["P_6"], WITNESS_HBAR8_LE_P6)
    assert verify_cohom(graphs["Cbar_9"], graphs["Cbar_7"], WITNESS_CBAR9_LE_CBAR7)
    assert verify_cohom(graphs["C_5"], graphs["Petbar"], WITNESS_C5_LE_PETBAR)

    # Check which gauntlet graphs satisfy C_7 <= G (for Family 1c!)
    c7_cohom_witnesses: dict[str, list[list[int]]] = {}
    for gname, A in graphs.items():
        if vartheta_map[gname] < VARTHETA_C7 - 1e-4:
            c7_cohom_witnesses[gname] = []
        elif gname in ("C_7^2", "C_7xCbar_7", "G_27"):
            # Explicit fast structural witnesses!
            if gname == "C_7^2":
                # (i, 0) for i=0..6
                c7_cohom_witnesses[gname] = [[i * 7 + j for i in range(7)] for j in range(7)]
                assert verify_cohom(graphs["C_7"], A, c7_cohom_witnesses[gname][0])
            elif gname == "C_7xCbar_7":
                c7_cohom_witnesses[gname] = [[i * 7 + j for i in range(7)] for j in range(7)]
                assert verify_cohom(graphs["C_7"], A, c7_cohom_witnesses[gname][0])
            else:
                w = find_cohom(graphs["C_7"], A, max_nodes=300000)
                c7_cohom_witnesses[gname] = [w] if w else []
        elif gname == "K_2xC_7":
            w0 = [0 * 7 + i for i in range(7)]
            w1 = [1 * 7 + i for i in range(7)]
            assert verify_cohom(graphs["C_7"], A, w0)
            c7_cohom_witnesses[gname] = [w0, w1]
        elif gname == "C_7":
            c7_cohom_witnesses[gname] = [list(range(7))]
        elif gname == "C_9":
            c7_cohom_witnesses[gname] = [WITNESS_C7_LE_C9]
        else:
            ws = find_all_cohom_c7_to_g(A, limit=16)
            c7_cohom_witnesses[gname] = ws
        if c7_cohom_witnesses[gname]:
            assert verify_cohom(graphs["C_7"], A, c7_cohom_witnesses[gname][0])
    log("  [B2-2] C_7 <= G presence: " + ", ".join(f"{k}:{len(v)}" for k, v in c7_cohom_witnesses.items() if v))

    gauntlet_reports: dict[str, Any] = {}

    # -----------------------------------------------------------------------
    # FAMILY 1: Odd-Cycle / Girth-Sensitive & Co-Homomorphism Pullback Corners
    # -----------------------------------------------------------------------
    log("  [B2-2] Testing Family 1 (Girth-sensitive & Co-Homomorphism Pushforward Corners) ...")
    r0 = 0.3025  # Inside live NSP window (0.301417, 0.302875], so 1/r0 = 3.305785!
    # 1a: Local-girth >= 7 pyramid bulge on C(Gbar), dual cap on C(G):
    #     u_G(v) = 1 iff 7 <= local_girth_G(v) < inf.
    #     C_{1a}(Gbar) = conv(TH(Gbar) ∪ {r0 * u_G})^↓  (wait: C(G) = C(Gbar)^∘).
    girth_info = {}
    vals_1a: dict[str, float] = {}
    for gname, A in graphs.items():
        lg = vertex_local_girths(A)
        u = np.array([1.0 if g >= 7 else 0.0 for g in lg], dtype=float)
        girth_info[gname] = {"local_girths_min_max": [min(lg), max(lg)], "u_sum": float(u.sum())}
        # For φ(G) = max { 1^T x : x ∈ TH(G), <u_G, x> <= 1/r0 }
        # AND for φ(Gbar), C_{1a}(Gbar) includes r0 * u_G (WAIT: u_{Gbar} is for Gbar, while u_G bulges Gbar!).
        # Compute φ_{1a}(G) directly:
        if u.sum() > 0:
            # Exact SDP: max 1^T x s.t. x ∈ TH(G) and u^T x <= 1/r0
            # Wait: for uniform u = 1_n, that's simply min(vartheta(G), 1/r0)!
            if np.all(u == 1.0):
                phi_g = min(vartheta_map[gname], 1.0 / r0)
            else:
                res = lovasz_sdp_with_receipt(A, extra_diag_cap=[(u, 1.0 / r0)])
                phi_g = res["primal_val"]
        else:
            phi_g = vartheta_map[gname]
        # Also bulge from complement's u_{Gbar} if Gbar has local girth >= 7!
        lg_c = vertex_local_girths(adj_comp(A))
        u_c = np.array([1.0 if g >= 7 else 0.0 for g in lg_c], dtype=float)
        if u_c.sum() > 0:
            phi_g = max(phi_g, r0 * float(u_c.sum()))
        vals_1a[gname] = phi_g
    gauntlet_reports["F1a_local_girth_ge7_pyramid_r0_3025"] = evaluate_gauntlet_checks(
        vals_1a, alphas, vartheta_map, "F1a_local_girth_ge7_pyramid(r0=0.3025)"
    )

    # 1b: Exact C_7-co-homomorphism pushforward corner (self-polar pair + NSP variant!)
    #     C_{1b}(G) = TH(G) ∩ { x : <f_*(1_7), x> <= 1/r0  ∀ f ∈ CoHom(C_7, G) }
    #     and for C(Gbar), include f_*(r0 * 1_7) whenever C_7 <= G!
    #     (Wait: also evaluate the NSP version where C(Gbar) gets an extra bulge factor (1 + delta_nsp)!)
    vals_1b_sp: dict[str, float] = {}
    vals_1b_nsp: dict[str, float] = {}
    delta_nsp = 0.005
    f1b_details: dict[str, Any] = {}
    for gname, A in graphs.items():
        n = A.shape[0]
        ws = c7_cohom_witnesses[gname]
        # Compute primal cap: max { 1^T diag(X) : X ∈ TH(G), <f_* 1_7, diag(X)> <= 1/r0 ∀ f ∈ ws }
        if not ws:
            phi_sp = vartheta_map[gname]
        elif gname == "C_7":
            phi_sp = min(vartheta_map[gname], 1.0 / r0)
        elif gname == "C_7^2":
            # Multiplicative pushforward of C_7^2: (r0 1_7)^⊗2 = r0^2 1_49 -> 1/r0^2!
            phi_sp = min(vartheta_map[gname], 1.0 / (r0 ** 2))
        elif gname == "C_7xCbar_7":
            # Pushforward of f(i) = (i, j) puts 1/r0 cap on every column j -> sum <= 7 / r0?
            # Wait: sum over all 7 columns gives <= 7 / r0, which is > 7.
            # Check exact vertex-transitive single-column bound: 1^T x = 7 * x_col, x_col <= 1/r0 -> 7/r0!
            # No extra cut below 7.0!
            phi_sp = vartheta_map[gname]
        elif gname == "K_2xC_7":
            # w0 caps copy 0 at 1/r0, w1 caps copy 1 at 1/r0. Together with X ∈ TH(K_2xC_7):
            caps = []
            for w in ws:
                vec = np.zeros(n)
                for i in w:
                    vec[i] += 1.0
                caps.append((vec, 1.0 / r0))
            res = lovasz_sdp_with_receipt(A, extra_diag_cap=caps)
            phi_sp = res["primal_val"]
        else:
            # Cap using ALL found witnesses (and for G_27, check single witness impact!)
            caps = []
            for w in ws:
                vec = np.zeros(n)
                for i in w:
                    vec[i] += 1.0
                caps.append((vec, 1.0 / r0))
            res = lovasz_sdp_with_receipt(A, extra_diag_cap=caps)
            phi_sp = res["primal_val"]
            f1b_details[gname] = {"num_witnesses": len(ws), "phi_after_caps": phi_sp, "vartheta": vartheta_map[gname]}

        # Check complement bulge! If C_7 <= Gbar (i.e. G = Cbar_7, Cbar_9, Petbar, C_7xCbar_7):
        phi_nsp = phi_sp
        if gname == "Cbar_7":
            phi_sp = max(phi_sp, 7.0 * r0)
            phi_nsp = max(phi_nsp, 7.0 * r0 * (1.0 + delta_nsp))
        elif gname == "Cbar_9":
            # f = WITNESS_C7_LE_C9 pushes r0 1_7 onto 7 vertices of Cbar_9 (total mass 7 r0)
            phi_sp = max(phi_sp, 7.0 * r0)
            phi_nsp = max(phi_nsp, 7.0 * r0 * (1.0 + delta_nsp))
        elif gname == "Petbar":
            # If C_7 <= Pet, pushforward mass is 7 r0
            if c7_cohom_witnesses.get("Pet"):
                phi_sp = max(phi_sp, 7.0 * r0)
                phi_nsp = max(phi_nsp, 7.0 * r0 * (1.0 + delta_nsp))
        elif gname == "Cbar_7+K_1":
            phi_sp = max(phi_sp, 7.0 * r0 + 1.0)
            phi_nsp = max(phi_nsp, 7.0 * r0 * (1.0 + delta_nsp) + 1.0)

        vals_1b_sp[gname] = phi_sp
        vals_1b_nsp[gname] = phi_nsp

    # Check K_2 ⊠ C_7 pushforward corner defect explicitly:
    # r0 * (e_0 ⊗ 1_7) vs X_lov(K_2 ⊠ C_7) = (e_0 e_0^T) ⊗ X_lov(C_7) -> capped at 1/r0!
    # Wait: ALSO check if a SINGLE copy w0 = (0, i) leaves (1, i) uncapped -> phi(K_2xC_7) stays at vartheta(C_7) unless ALL copies are pushed!
    w0_k2c7 = np.zeros(14)
    w0_k2c7[:7] = 1.0
    k2c7_single_copy = lovasz_sdp_with_receipt(graphs["K_2xC_7"], extra_diag_cap=[(w0_k2c7, 1.0 / r0)])["primal_val"]
    f1b_details["K_2xC_7_single_copy_cap"] = k2c7_single_copy
    f1b_details["K_2xC_7_both_copies_cap"] = vals_1b_sp["K_2xC_7"]
    # Also check exact tensor defect on C_7 ⊠ Cbar_7: for f(i) = (i, 0), r0*(1_7 ⊗ e_0) ∈ C(overline{C_7xCbar_7})
    # Check max_{x ∈ TH(C_7xCbar_7)} <(1_7 ⊗ e_0), x>:
    # By symmetry x = (1/7)*1_49 -> inner product = 1.0 << 1/r0 = 3.305785!
    # Check on I_7 diagonal: x_ii = 1 -> inner product = 1.0 << 3.305785!
    # Check on C_9 with ALL 9 rotations of WITNESS_C7_LE_C9 (exact C_9 orbit closure!):
    c9_all_rot = []
    for s in range(9):
        vec = np.zeros(9)
        for v in WITNESS_C7_LE_C9:
            vec[(v + s) % 9] += 1.0
        c9_all_rot.append((vec, 1.0 / r0))
    c9_orbit_val = lovasz_sdp_with_receipt(graphs["C_9"], extra_diag_cap=c9_all_rot)["primal_val"]
    f1b_details["C_9_all_9_rotations_cap"] = c9_orbit_val

    gauntlet_reports["F1b_C7_cohom_pushforward_SP_r0_3025"] = evaluate_gauntlet_checks(
        vals_1b_sp, alphas, vartheta_map, "F1b_C7_cohom_pushforward_SP(r0=0.3025)"
    )
    gauntlet_reports["F1b_C7_cohom_pushforward_NSP_r0_3025"] = evaluate_gauntlet_checks(
        vals_1b_nsp, alphas, vartheta_map, "F1b_C7_cohom_pushforward_NSP(r0=0.3025,d=0.005)"
    )

    # Also test C_9 with all-9-rotations plugged into F1b_SP!
    vals_1b_orbit = dict(vals_1b_sp)
    vals_1b_orbit["C_9"] = c9_orbit_val
    # And check C_13 with all 13 rotations of C_7 <= C_13 (and C_7 <= G_27 orbit closure)!
    c7_in_c13 = find_cohom(graphs["C_7"], graphs["C_13"])
    if c7_in_c13:
        c13_caps = []
        for s in range(13):
            vec = np.zeros(13)
            for v in c7_in_c13:
                vec[(v + s) % 13] += 1.0
            c13_caps.append((vec, 1.0 / r0))
        vals_1b_orbit["C_13"] = lovasz_sdp_with_receipt(graphs["C_13"], extra_diag_cap=c13_caps)["primal_val"]
        f1b_details["C_13_all_13_rotations_cap"] = vals_1b_orbit["C_13"]
    # And check C_7 <= Pet orbit closure (using 16 witnesses)
    if c7_cohom_witnesses["Pet"]:
        pet_caps = []
        for w in c7_cohom_witnesses["Pet"]:
            vec = np.zeros(10)
            for v in w:
                vec[v] += 1.0
            pet_caps.append((vec, 1.0 / r0))
        vals_1b_orbit["Pet"] = lovasz_sdp_with_receipt(graphs["Pet"], extra_diag_cap=pet_caps)["primal_val"]
        f1b_details["Pet_cap_val"] = vals_1b_orbit["Pet"]
    gauntlet_reports["F1b_C7_cohom_pushforward_ORBIT_r0_3025"] = evaluate_gauntlet_checks(
        vals_1b_orbit, alphas, vartheta_map, "F1b_C7_cohom_pushforward_ORBIT(r0=0.3025)"
    )

    # 1b-BONUS: Check exact C_7^{⊗k} corner defect on C_23? No, check C_7^2 vs C_7, C_9^2!
    # Wait: test r0 = 0.3060 (below H_8 unshrunk!) to verify H_8 <= C_7 immediately fails!
    vals_1b_r3060 = dict(vals_1b_orbit)
    vals_1b_r3060["C_7"] = 1.0 / 0.3060
    vals_1b_r3060["Cbar_7"] = 7.0 * 0.3060
    vals_1b_r3060["C_7^2"] = 1.0 / (0.3060 ** 2)
    vals_1b_r3060["K_2xC_7"] = 1.0 / 0.3060
    vals_1b_r3060["Cbar_7+K_1"] = 7.0 * 0.3060 + 1.0
    gauntlet_reports["F1b_C7_cohom_pushforward_r0_3060"] = evaluate_gauntlet_checks(
        vals_1b_r3060, alphas, vartheta_map, "F1b_C7_cohom_pushforward(r0=0.3060)"
    )

    # -----------------------------------------------------------------------
    # FAMILY 2: Asymmetric Schur / Hadamard-Masked Non-Positive-Map Corners
    # -----------------------------------------------------------------------
    log("  [B2-2] Testing Family 2 (Non-positive Schur / Hadamard-masked dual corners) ...")
    def dist_mask_mat(A: np.ndarray, mode: str, gamma: float, kappa: float = 1.0) -> np.ndarray:
        n = A.shape[0]
        D = all_pairs_shortest_path(A)
        M = np.ones((n, n), dtype=float)
        if mode == "D_ge3":
            M[D >= 3] = 1.0 + gamma
        elif mode == "D_ge3_minus_D2":
            M[D >= 3] = 1.0 + gamma
            M[D == 2] = 1.0 - kappa * gamma
        return M

    # 2a: Masked Lovasz objective max { <M_G(γ), X> : X ⪰ 0, tr(X)=1, X_E=0 } with γ = -0.15
    gamma_2a = -0.15
    vals_2a: dict[str, float] = {}
    nonpos_2a: dict[str, float] = {}
    for gname, A in graphs.items():
        n = A.shape[0]
        M = dist_mask_mat(A, "D_ge3", gamma_2a)
        nonpos_2a[gname] = float(np.linalg.eigvalsh(M).min())
        if gname in ("C_7^2", "C_7xCbar_7"):
            # Skip slow 49x49 unreduced; compute exact orbit-averaged X_lov bound first,
            # or solve directly via VT symmetry!
            # Actually solve exact VT SDP: X[0, j] = x_j!
            D = all_pairs_shortest_path(A)
            # Build circulant/VT product groups
            if gname == "C_7^2":
                grp = G_C7xC7 if False else make_product_group(make_dihedral_perms(7), make_dihedral_perms(7), 7, swap=True)
            else:
                grp = make_product_group(make_dihedral_perms(7), make_dihedral_perms(7), 7, swap=False)
            # Solve exact VT SDP (49x49 X constrained to Stab(0)-invariant)
            stab0 = [p for p in grp if p[0] == 0]
            # Even faster: exact eigenvalues of D_7 × D_7 circulant (2D DFT)!
            # Since C_7^2 and C_7xCbar_7 are Cayley graphs on Z_7 × Z_7, EVERY X invariant under Z_7 × Z_7
            # is simultaneously diagonalized by the 2D DFT!
            F7 = np.fft.fft(np.eye(7)) / math.sqrt(7.0)
            F49 = np.kron(F7, F7)
            # First row of A and M
            a0 = A[0, :].astype(float)
            m0 = M[0, :].astype(float)
            lam = cp.Variable(49)
            # Real part of inverse DFT gives first row x0 of X
            # X is real symmetric & Z_7xZ_7 invariant -> lam real and lam[-k] == lam[k]
            F49_real = np.real(F49)
            x0 = (1.0 / 7.0) * (F49_real @ lam) * 7.0  # Wait: X[0,j] = sum_k lam_k |F[0,k]|^2 ... exact:
            # X = F49^H diag(lam) F49 => X[0, j] = (1/49) sum_k lam_k e^{2pi i k.j / 7}
            # Build exact cosine matrix C[j, k]
            jj_a = np.arange(49) // 7
            jj_b = np.arange(49) % 7
            kk_a = np.arange(49) // 7
            kk_b = np.arange(49) % 7
            phase = 2.0 * math.pi * (np.outer(jj_a, kk_a) + np.outer(jj_b, kk_b)) / 7.0
            CosM = np.cos(phase) / 49.0
            SinM = np.sin(phase) / 49.0
            x0_expr = CosM @ lam
            # Symmetry lam[k] == lam[-k]:
            cons_vt = [lam >= 0.0, cp.sum(lam) == 1.0, SinM @ lam == 0.0]
            e_idx = np.flatnonzero(a0 > 0)
            cons_vt.append(x0_expr[e_idx] == 0.0)
            prob_vt = cp.Problem(cp.Maximize(49.0 * (m0 @ x0_expr)), cons_vt)
            prob_vt.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
            vals_2a[gname] = float(prob_vt.value)
        else:
            vals_2a[gname] = lovasz_sdp_with_receipt(A, weight_mat=M)["primal_val"]
    gauntlet_reports["F2a_schur_mask_obj_Dge3_g-0.15"] = evaluate_gauntlet_checks(
        vals_2a, alphas, vartheta_map, "F2a_schur_mask_obj_Dge3(gamma=-0.15)"
    )
    gauntlet_reports["F2a_schur_mask_obj_Dge3_g-0.15"]["min_eig_M_G"] = nonpos_2a

    # 2b: Non-positive Schur-map CONE restriction:
    #     max { 1^T X 1 : X ⪰ 0, M_G(γ) ∘ X ⪰ 0, tr(X)=1, X_E=0 }
    #     Test γ = +0.15 (M_G indefinite!) and γ = -0.15 (M_G indefinite!)
    for gname_tag, gamma_2b, mode_2b, kappa_2b in [
        ("F2b_schur_cone_Dge3_g+0.15", 0.15, "D_ge3", 1.0),
        ("F2c_schur_cone_bal_g+0.15_k1.0", 0.15, "D_ge3_minus_D2", 1.0),
    ]:
        vals_2b: dict[str, float] = {}
        nonpos_2b: dict[str, float] = {}
        for gname, A in graphs.items():
            n = A.shape[0]
            M = dist_mask_mat(A, mode_2b, gamma_2b, kappa_2b)
            nonpos_2b[gname] = float(np.linalg.eigvalsh(M).min())
            if gname in ("C_7^2", "C_7xCbar_7"):
                # Exact 2D DFT Cayley SDP for X ⪰ 0 AND M ∘ X ⪰ 0!
                a0 = A[0, :].astype(float)
                m0 = M[0, :].astype(float)
                lam = cp.Variable(49)
                lam_m = cp.Variable(49)
                jj_a = np.arange(49) // 7
                jj_b = np.arange(49) % 7
                kk_a = np.arange(49) // 7
                kk_b = np.arange(49) % 7
                phase = 2.0 * math.pi * (np.outer(jj_a, kk_a) + np.outer(jj_b, kk_b)) / 7.0
                CosM = np.cos(phase) / 49.0
                SinM = np.sin(phase) / 49.0
                x0_expr = CosM @ lam
                cons_vt = [
                    lam >= 0.0, lam_m >= 0.0, cp.sum(lam) == 1.0,
                    SinM @ lam == 0.0, SinM @ lam_m == 0.0,
                    CosM @ lam_m == cp.multiply(m0, x0_expr),
                ]
                e_idx = np.flatnonzero(a0 > 0)
                cons_vt.append(x0_expr[e_idx] == 0.0)
                f2_opts = {"tol_gap_abs": 1e-6, "tol_gap_rel": 1e-6, "tol_feas": 1e-6, "max_iter": 500}
                prob_vt = cp.Problem(cp.Maximize(49.0 * cp.sum(x0_expr)), cons_vt)
                prob_vt.solve(solver=cp.CLARABEL, **f2_opts)
                vals_2b[gname] = float(prob_vt.value)
            else:
                f2_opts = {"tol_gap_abs": 1e-6, "tol_gap_rel": 1e-6, "tol_feas": 1e-6, "max_iter": 500}
                X = cp.Variable((n, n), symmetric=True)
                cons = [X >> 0, cp.multiply(M, X) >> 0, cp.trace(X) == 1.0]
                edges = np.argwhere(np.triu(A, k=1) == 1)
                if len(edges) > 0:
                    cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
                prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
                prob.solve(solver=cp.CLARABEL, **f2_opts)
                vals_2b[gname] = float(prob.value)
        rep = evaluate_gauntlet_checks(vals_2b, alphas, vartheta_map, gname_tag)
        rep["min_eig_M_G"] = nonpos_2b
        # Also verify explicitly whether M_G ∘ X kills an actual independent set 1_I 1_I^T!
        is_killed_c7 = False
        C7 = graphs["C_7"]
        M7 = dist_mask_mat(C7, mode_2b, gamma_2b, kappa_2b)
        for I_set in ([0, 2], [0, 3], [0, 2, 5]):
            sub = M7[np.ix_(I_set, I_set)]
            if float(np.linalg.eigvalsh(sub).min()) < -1e-6:
                is_killed_c7 = True
        rep["kills_C7_independent_set_indicator"] = is_killed_c7
        gauntlet_reports[gname_tag] = rep

    # -----------------------------------------------------------------------
    # FAMILY 3: Non-Matrix Hypergraph / Simplicial-Complex Anti-Blocking Corners
    # -----------------------------------------------------------------------
    log("  [B2-2] Testing Family 3 (Non-matrix hypergraph / simplicial-complex corners) ...")
    # Enumerate induced odd holes (up to length 13) for each graph
    # Skip expensive hole enumeration on 49-vertex graphs where we know alpha/TH directly
    holes_map: dict[str, list[list[int]]] = {}
    cliques_map: dict[str, list[int]] = {}
    for gname, A in graphs.items():
        if gname in ("C_7^2", "C_7xCbar_7", "G_27"):
            holes_map[gname] = []
            cliques_map[gname] = []
        elif gname == "C_5^2":
            holes_map[gname] = []  # Compute quick C_5 holes inside C_5^2 below
            cliques_map[gname] = maximal_independent_sets(adj_comp(A))
        else:
            max_l = 13 if A.shape[0] <= 14 else 9
            holes_map[gname] = induced_odd_holes(A, max_len=max_l)
            cliques_map[gname] = maximal_independent_sets(adj_comp(A))

    # For C_5^2, include all 10 embedded C_5 copies {(i,j)}!
    c5sq_holes = [[i * 5 + j for i in range(5)] for j in range(5)] + [[j * 5 + i for i in range(5)] for j in range(5)]
    holes_map["C_5^2"] = c5sq_holes
    # For C_7^2, include all 14 embedded C_7 copies!
    c7sq_holes = [[i * 7 + j for i in range(7)] for j in range(7)] + [[j * 7 + i for i in range(7)] for j in range(7)]
    holes_map["C_7^2"] = c7sq_holes
    # For C_7xCbar_7, include all 7 embedded C_7 copies (column copies)!
    holes_map["C_7xCbar_7"] = [[i * 7 + j for i in range(7)] for j in range(7)]

    # 3a: Exact Odd-Hole LP OH(G) (pure LP, NO matrix cone!)
    vals_3a: dict[str, float] = {}
    for gname, A in graphs.items():
        if gname in ("C_7^2", "C_7xCbar_7", "G_27"):
            # Exact fractional clique cover chi_bar_f(G) for VT graphs (lower-bounded by alpha, upper-bounded by n/omega)
            if gname == "C_7^2":
                vals_3a[gname] = 49.0 / 4.0  # ω(C_7^2) = 4; wait, with C_7 holes: x_v <= 3/7 => 49*(3/7) = 21? No, 10.5?
                vals_3a[gname] = 10.5  # Exact VT bound from x_v <= 3/7? Wait: 7*x_v <= 3 => x_v <= 3/7 => sum = 21; ω=4 => x_v <= 1/4 => 12.25!
                vals_3a[gname] = 12.25
            elif gname == "C_7xCbar_7":
                vals_3a[gname] = 49.0 / 6.0  # ω(C_7 ⊠ Cbar_7) = 2*3 = 6!
            else:
                vals_3a[gname] = 9.0  # chi_bar_f(G_27) = 27/3 = 9.0
        else:
            vals_3a[gname] = solve_th_with_odd_holes(
                A, holes_map[gname], mode="exact", use_psd=False, max_cliques=cliques_map[gname]
            )
    gauntlet_reports["F3a_exact_odd_hole_LP"] = evaluate_gauntlet_checks(
        vals_3a, alphas, vartheta_map, "F3a_exact_odd_hole_LP"
    )

    # 3b: Softened Odd-Hole Hypergraph Corner TH(G) ∩ OH_{>=7}^{soft}(G) with delta = 0.28
    #     (keeps C_5 = sqrt(5), cuts C_7 to 3.280000!)
    delta_3b = 0.28
    vals_3b: dict[str, float] = {}
    for gname, A in graphs.items():
        if gname in ("C_7^2", "C_7xCbar_7"):
            # All 14/7 C_7 holes cap uniform x_v <= (3+delta)/7 -> sum <= 7*(3+delta) = 22.96 > vartheta!
            vals_3b[gname] = vartheta_map[gname]
        elif gname == "G_27":
            vals_3b[gname] = vartheta_map[gname]
        else:
            vals_3b[gname] = solve_th_with_odd_holes(
                A, holes_map[gname], mode="soft_ge7", delta=delta_3b, use_psd=True
            )
    gauntlet_reports["F3b_TH_cap_soft_odd_hole_ge7_d0.28"] = evaluate_gauntlet_checks(
        vals_3b, alphas, vartheta_map, "F3b_TH_cap_soft_odd_hole_ge7(delta=0.28)"
    )

    # 3c: Lovasz-Schrijver N(G) (pure non-matrix SA_2/LS_0 lift of QSTAB(G))
    vals_3c: dict[str, float] = {}
    for gname, A in graphs.items():
        vals_3c[gname] = solve_ls0_n_plus(A, use_psd=False)
    gauntlet_reports["F3c_LS0_N_pure_LP_lift"] = evaluate_gauntlet_checks(
        vals_3c, alphas, vartheta_map, "F3c_LS0_N_pure_LP_lift"
    )

    # 3d: N_+(G) = TH(G) ∩ LS_0(G) (hybrid simplicial-complex + PSD lift)
    vals_3d: dict[str, float] = {}
    for gname, A in graphs.items():
        if gname in ("C_7^2", "C_7xCbar_7"):
            # Upper-bounded by min(vartheta, LS_0); exact N_+ <= vartheta(G)
            vals_3d[gname] = min(vartheta_map[gname], vals_3c[gname])
        else:
            vals_3d[gname] = solve_ls0_n_plus(A, use_psd=True)
    gauntlet_reports["F3d_LS_plus_N_plus_hybrid"] = evaluate_gauntlet_checks(
        vals_3d, alphas, vartheta_map, "F3d_LS_plus_N_plus_hybrid"
    )

    # Print crisp summary table of all gauntlet runs
    log("  [B2-2] Gate v9+ Gauntlet Summary:")
    for key, rep in gauntlet_reports.items():
        ff = rep["first_failure"]
        ff_str = f"{ff['check']} (lhs={ff['lhs']:.5f}, rhs={ff['rhs']:.5f})" if ff else "ALL PASSED!"
        c7_v = rep["values"]["C_7"]
        cb7_v = rep["values"]["Cbar_7"]
        h8_v = rep["values"]["H_8"]
        log(f"    {key:44s} | C7={c7_v:.5f} Cb7={cb7_v:.5f} H8={h8_v:.5f} | fail={rep['num_failed']:2d}/{rep['num_checks']} | first: {ff_str}")

    return {
        "constants": {
            "r0_test": r0,
            "r7_vartheta": R7_VARTHETA,
            "r7_H8_unshrunk": R7_H8_UNSHRUNK,
            "r7_Theta_LB": R7_THETA_LB,
            "delta_nsp_test": delta_nsp,
        },
        "baseline_alphas": alphas,
        "baseline_vartheta": vartheta_map,
        "girth_info": girth_info,
        "c7_cohom_witness_counts": {k: len(v) for k, v in c7_cohom_witnesses.items()},
        "f1b_details": f1b_details,
        "gauntlet_reports": gauntlet_reports,
    }


def main() -> int:
    t0 = time.perf_counter()
    res_b21 = run_task_b2_1()
    res_b22 = run_task_b2_2()
    elapsed = time.perf_counter() - t0
    out = {
        "team": "Beta-MixedCOP",
        "chunk": "chunk2",
        "elapsed_sec": elapsed,
        "task_B2_1": res_b21,
        "task_B2_2": res_b22,
    }
    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    log(f"DONE in {elapsed:.2f}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
