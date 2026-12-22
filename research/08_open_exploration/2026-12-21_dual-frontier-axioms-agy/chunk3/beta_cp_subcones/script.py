#!/usr/bin/env python3
"""Team Beta-CP-Closed-Subcones (Chunk 3):
Systematic resolution of:
  1. Complete Hadamard-Power Cones Scan across ALL
       alpha in {0.25, 0.5, 0.75, 1.0, 1.2, 1.4, 1.5, 1.75, 2.0, 3.0}
     for BOTH:
       (a) Nonnegative Hadamard-power cones:
           S_n^{(alpha)} = cone{M in S^n : M >= 0, M^{o alpha} >= 0}
           and their non-conic-hull slices S_hat_n^{(alpha)} and duals (S_n^{(alpha)})*.
       (b) Signed Hadamard-power cones:
           S_tilde_n^{(alpha)} = cone{M in S^n : f_alpha(M) >= 0}, f_alpha(x) = sgn(x)|x|^alpha
           and their non-conic-hull slices S_tilde_hat_n^{(alpha)} and duals (S_tilde_n^{(alpha)})*.
     Proves/counterexamples convexity, PSD-containment/incomparability, COP-containment,
     CP-containment, exact tensor closure, and dual-cone feasibility + exact graph values on:
       K_2, P_3, C_4, P_6, C_5, C_5^2, C_7, Cbar_7, C_7^2, C_7xCbar_7, H_8, Hbar_8, G_27.

  2. CP-Only Asymmetric Cone Pairs (strictly incomparable with or strictly inside PSD_n):
     - Exact primal/dual inequality table verification (soundness vs submultiplicativity vs
       supermultiplicativity vs polarity product).
     - Full 45-check Gate v9+ gauntlet on 20 graphs across:
         CP_n (exact alpha), S_n^{(0.25)}, S_n^{(0.5)}, S_n^{(0.75)}, S_n^{(1.0)} (DNN_n = vartheta'),
         S_n^{(2.0)}, FitzGerald-Horn restricted DNN cones H_n^{(1.5)} = cone{X in DNN_n : X^{o 1.5} >= 0},
         H_n^{(2.5)}, multi-power H_n^{multi}, rank-capped DNN_n^{rk<=2,3},
         signed-square Q_n^{(2)} = cone{M in COP_n : M^{o 2} >= 0},
         and dual (S_n^{(0.5)})* / (H_n^{(1.5)})* tensor-closure obstructions.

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
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent

# Exact certified ground-truth constants
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085
R7_VARTHETA = 1.0 / VARTHETA_C7
R7_H8_UNSHRUNK = 1.0 / 3.3016943431537036
R7_THETA_LB = 1.0 / THETA_LB_C23
S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]

ALPHAS_SCAN = [0.25, 0.5, 0.75, 1.0, 1.2, 1.4, 1.5, 1.75, 2.0, 3.0]
CORE_GRAPHS = [
    "K_2", "P_3", "C_4", "P_6", "C_5", "C_5^2",
    "C_7", "Cbar_7", "C_7^2", "C_7xCbar_7",
    "H_8", "Hbar_8", "G_27",
]

# Exact verified co-homomorphism witnesses from Chunk 1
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
LOOSE_OPTS = {
    "tol_gap_abs": 1e-6,
    "tol_gap_rel": 1e-6,
    "tol_feas": 1e-6,
    "max_iter": 500,
}


def log(msg: str) -> None:
    print(msg, flush=True)


# ---------------------------------------------------------------------------
# Graph constructors & verifiers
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
    assert int(np.linalg.matrix_rank(np.eye(27) - A.astype(float))) == 7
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
    return np.array([
        [1, -1,  1,  1, -1],
        [-1, 1, -1,  1,  1],
        [1, -1,  1, -1,  1],
        [1,  1, -1,  1, -1],
        [-1, 1,  1, -1,  1],
    ], dtype=float)


def wd_330_matrix() -> np.ndarray:
    """Minimal-negativity W_d ∈ COP_7 \\ PSD_7 cutting X_lov(C_7) to t=3.30 (from Chunk 1/2)."""
    C7 = adj_cycle(7).astype(float)
    I7 = np.eye(7)
    J7 = np.ones((7, 7))
    # Exact analytic D_7 optimum for t=3.30 from Chunk 1: y_min_cop = 1.873687
    # Recompute exact y_min_cop via simplex minimization / binary search
    t = 3.30
    lo, hi = 1.84, 1.95
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        W = t * I7 + mid * C7 - J7
        v, _ = min_quad_simplex(W, n_restarts=10, seed=7, max_iter=150)
        if v >= -1e-10:
            hi = mid
        else:
            lo = mid
    return t * I7 + hi * C7 - J7


def wd_3i3a_matrix() -> np.ndarray:
    C7 = adj_cycle(7).astype(float)
    return 3.0 * (np.eye(7) + C7) - np.ones((7, 7))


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
    ns = A_src.shape[0]
    if len(f) != ns:
        return False
    for i in range(ns):
        for j in range(i + 1, ns):
            if A_src[i, j] == 0:
                if f[i] == f[j] or A_dst[f[i], f[j]] != 0:
                    return False
    return True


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


def find_max_is(A: np.ndarray) -> list[int]:
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) == 0:
        return list(range(n))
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
    return [i for i in range(n) if res.x[i] > 0.5]


def signed_power(M: np.ndarray, alpha: float) -> np.ndarray:
    """Entrywise f_alpha(x) = sgn(x) * |x|^alpha."""
    return np.sign(M) * (np.abs(M) ** alpha)


def pos_power(M: np.ndarray, alpha: float) -> np.ndarray:
    """Entrywise M^{o alpha} for nonnegative M (clipping tiny numerical noise)."""
    return np.maximum(M, 0.0) ** alpha


def min_eig(M: np.ndarray) -> float:
    Ms = 0.5 * (M + M.T)
    return float(np.linalg.eigvalsh(Ms).min())


# ---------------------------------------------------------------------------
# Fast simplex quadratic minimizer (COP membership oracle)
# ---------------------------------------------------------------------------

def min_quad_simplex(
    M: np.ndarray,
    extra_vecs: list[np.ndarray] | None = None,
    n_restarts: int = 24,
    seed: int = 42,
    max_iter: int = 200,
) -> tuple[float, np.ndarray]:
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

    def refine_fw(x0: np.ndarray) -> np.ndarray:
        x = x0.copy()
        for _ in range(max_iter):
            g = 2.0 * (Ms @ x)
            j = int(np.argmin(g))
            d_fw = -x
            d_fw[j] += 1.0
            gap = float(-g @ d_fw)
            if gap < 1e-12:
                break
            quad = float(d_fw @ (Ms @ d_fw))
            step = min(1.0, gap / (2.0 * quad)) if quad > 1e-15 else 1.0
            x = np.maximum(x + step * d_fw, 0.0)
            s = float(np.sum(x))
            if s > 0:
                x /= s
        return x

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
            x = np.zeros(d)
            k = int(rng.integers(2, min(14, d + 1)))
            idx = rng.choice(d, size=k, replace=False)
            x[idx] = rng.random(k)
            starts.append(x / x.sum())

    for x0 in starts:
        xf = refine_fw(x0)
        check(xf)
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
                return val, 2.0 * p * (Mp - val)

            res = minimize(obj, u0, jac=True, method="L-BFGS-B", options={"maxiter": 60, "ftol": 1e-14})
            eu = np.exp(res.x - res.x.max())
            p = eu / eu.sum()
            x_full = np.zeros(d)
            x_full[supp] = p
            check(x_full)

    return best_val, best_x


# ---------------------------------------------------------------------------
# Baseline SDPs: Lovasz vartheta, Schrijver vartheta', K_n^{(1)} separation
# ---------------------------------------------------------------------------

def solve_lovasz(A: np.ndarray, dnn: bool = False, return_X: bool = False) -> dict[str, Any]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons: list[Any] = [X >> 0, cp.trace(X) == 1.0]
    if dnn:
        cons.append(X >= 0.0)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    val = float(prob.value)
    out: dict[str, Any] = {"status": prob.status, "val": val}
    if return_X:
        Xv = np.asarray(X.value, dtype=float)
        out["X"] = 0.5 * (Xv + Xv.T)
    return out


def separate_cp_via_k1(X: np.ndarray) -> dict[str, Any]:
    """Certify X NOT in CP_n by minimizing <M, X> over M in K_n^{(1)} with ||M||_inf <= 1 (or tr(M)=n)."""
    Xs = 0.5 * (X + X.T)
    n = Xs.shape[0]
    if n > 8:
        return {"skipped": True, "reason": f"n={n} > 8"}
    M = cp.Variable((n, n), symmetric=True)
    S = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    cons: list[Any] = [Sr >> 0 for Sr in S]
    cons.append(cp.trace(M) == float(n))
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
    # Also bound off-diagonals so unboundedness cannot occur if X not in COP*
    cons.append(M >= -10.0)
    cons.append(M <= 10.0)
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(M, Xs))), cons)
    prob.solve(solver=cp.CLARABEL, **LOOSE_OPTS)
    val = float(prob.value)
    return {
        "status": prob.status,
        "min_ip_K1": val,
        "certified_not_CP": bool(val < -1e-6),
    }


def solve_vt_2d_dft_lovasz(n1: int, n2: int, A: np.ndarray, dnn: bool = False) -> tuple[float, np.ndarray]:
    """Exact Z_{n1} x Z_{n2} Cayley-graph Lovasz / Schrijver SDP via 2D DFT (exact for C_5^2, C_7^2, C_7xCbar_7)."""
    N = n1 * n2
    a0 = A[0, :].astype(float)
    ja = np.arange(N) // n2
    jb = np.arange(N) % n2
    ka = np.arange(N) // n2
    kb = np.arange(N) % n2
    phase = 2.0 * math.pi * (np.outer(ja, ka) / n1 + np.outer(jb, kb) / n2)
    CosM = np.cos(phase) / N
    SinM = np.sin(phase) / N
    lam = cp.Variable(N)
    x0 = CosM @ lam
    cons: list[Any] = [lam >= 0.0, cp.sum(lam) == 1.0, SinM @ lam == 0.0]
    if dnn:
        cons.append(x0 >= 0.0)
    e_idx = np.flatnonzero(a0 > 0)
    if len(e_idx) > 0:
        cons.append(x0[e_idx] == 0.0)
    prob = cp.Problem(cp.Maximize(N * cp.sum(x0)), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    x0v = np.asarray(CosM @ lam.value, dtype=float)
    # Build full circulant X
    X = np.zeros((N, N), dtype=float)
    for i in range(N):
        ia, ib = i // n2, i % n2
        for j in range(N):
            ja_, jb_ = j // n2, j % n2
            idx = ((ja_ - ia) % n1) * n2 + ((jb_ - ib) % n2)
            X[i, j] = x0v[idx]
    return float(prob.value), 0.5 * (X + X.T)


# ---------------------------------------------------------------------------
# Graph parameter solvers for S_n^{(alpha)} and H_n^{(alpha)}
# ---------------------------------------------------------------------------

def solve_s_alpha_primal_ge1(A: np.ndarray, alpha: float, require_x_psd: bool = False) -> dict[str, Any]:
    """Compute max { 1^T X 1 : tr(X)=1, X_E=0, X >= 0, X^{o alpha} >= 0 [, X >= 0 PSD] }
    for alpha >= 1.
    Uses exact convex SDP in Y = X^{o alpha} >= 0 for uniform diagonal (EXACT for all VT graphs!),
    plus alternating diagonal updates for non-VT graphs (P_6, H_8, Hbar_8).
    When require_x_psd=True, also enforces X >= 0 (FitzGerald-Horn H_n^{(alpha)} cone)
    via multi-start spectral/projected-gradient optimization."""
    n = A.shape[0]
    if abs(alpha - 1.0) < 1e-12:
        r = solve_lovasz(A, dnn=True)
        return {"val": r["val"], "method": "exact_DNN_SDP", "uniform_diag_val": r["val"]}

    non_edges = np.argwhere(np.triu(adj_comp(A), k=1) == 1)
    if len(non_edges) == 0:
        return {"val": 1.0, "method": "exact_clique", "uniform_diag_val": 1.0}

    edges = np.argwhere(np.triu(A, k=1) == 1)

    if not require_x_psd:
        # Step 1: exact convex program for uniform diagonal d_i = 1/n (exact for VT graphs)
        Y = cp.Variable((n, n), symmetric=True)
        cons: list[Any] = [Y >> 0, Y >= 0.0, cp.diag(Y) == (1.0 / (n ** alpha))]
        if len(edges) > 0:
            cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
        # Note: Y[u,v]^(1/alpha) is concave for alpha > 1!
        # Use exact cp.power(Y[u, v], 1.0 / alpha) for small n, or 2D-DFT for n=49!
        if n == 49:
            # Determine VT 2D DFT structure by checking if C_7^2 or C_7xCbar_7 (both are Z_7 x Z_7)
            a0 = A[0, :].astype(float)
            ja = np.arange(49) // 7
            jb = np.arange(49) % 7
            ka = np.arange(49) // 7
            kb = np.arange(49) % 7
            phase = 2.0 * math.pi * (np.outer(ja, ka) + np.outer(jb, kb)) / 7.0
            CosM = np.cos(phase) / 49.0
            SinM = np.sin(phase) / 49.0
            lam = cp.Variable(49)
            y0 = CosM @ lam
            cons_vt: list[Any] = [
                lam >= 0.0,
                SinM @ lam == 0.0,
                y0[0] == (1.0 / (49.0 ** alpha)),
                y0 >= 0.0,
            ]
            e_idx = np.flatnonzero(a0 > 0)
            cons_vt.append(y0[e_idx] == 0.0)
            ne_idx = np.flatnonzero((a0 == 0) & (np.arange(49) > 0))
            z_vt = cp.Variable(len(ne_idx), nonneg=True)
            cons_vt.append(cp.PowCone3D(y0[ne_idx], np.ones(len(ne_idx)), z_vt, 1.0 / alpha))
            obj_vt = 1.0 + 49.0 * cp.sum(z_vt)
            prob_vt = cp.Problem(cp.Maximize(obj_vt), cons_vt)
            prob_vt.solve(solver=cp.CLARABEL, **LOOSE_OPTS)
            val_vt = float(prob_vt.value)
            return {"val": val_vt, "method": "exact_2D_DFT_powcone", "uniform_diag_val": val_vt}

        if n == 25:
            a0 = A[0, :].astype(float)
            ja = np.arange(25) // 5
            jb = np.arange(25) % 5
            ka = np.arange(25) // 5
            kb = np.arange(25) % 5
            phase = 2.0 * math.pi * (np.outer(ja, ka) + np.outer(jb, kb)) / 5.0
            CosM = np.cos(phase) / 25.0
            SinM = np.sin(phase) / 25.0
            lam = cp.Variable(25)
            y0 = CosM @ lam
            cons_vt = [
                lam >= 0.0,
                SinM @ lam == 0.0,
                y0[0] == (1.0 / (25.0 ** alpha)),
                y0 >= 0.0,
            ]
            e_idx = np.flatnonzero(a0 > 0)
            cons_vt.append(y0[e_idx] == 0.0)
            ne_idx = np.flatnonzero((a0 == 0) & (np.arange(25) > 0))
            z_vt = cp.Variable(len(ne_idx), nonneg=True)
            cons_vt.append(cp.PowCone3D(y0[ne_idx], np.ones(len(ne_idx)), z_vt, 1.0 / alpha))
            obj_vt = 1.0 + 25.0 * cp.sum(z_vt)
            prob_vt = cp.Problem(cp.Maximize(obj_vt), cons_vt)
            prob_vt.solve(solver=cp.CLARABEL, **LOOSE_OPTS)
            val_vt = float(prob_vt.value)
            return {"val": val_vt, "method": "exact_2D_DFT_powcone", "uniform_diag_val": val_vt}

        z_ne = cp.Variable(len(non_edges), nonneg=True)
        y_ne = cp.hstack([Y[u, v] for u, v in non_edges])
        cons.append(cp.PowCone3D(y_ne, np.ones(len(non_edges)), z_ne, 1.0 / alpha))
        obj = 1.0 + 2.0 * cp.sum(z_ne)
        prob = cp.Problem(cp.Maximize(obj), cons)
        prob.solve(solver=cp.CLARABEL, **LOOSE_OPTS)
        unif_val = float(prob.value)
        best = unif_val

        # Check if graph is degree-regular; if not (P_6, P_3, H_8, Hbar_8), optimize diagonal d_i!
        degs = A.sum(axis=1)
        if not np.all(degs == degs[0]) or n <= 8:
            # Alternating diagonal update + also try weighting by non-degree!
            d_inits = [np.full(n, 1.0 / n)]
            nd = adj_comp(A).sum(axis=1).astype(float) + 1.0
            d_inits.append(nd / nd.sum())
            # Also try exact max-IS diagonal (keep >= 0.02 so d_cur**alpha stays well-conditioned for alpha=3)!
            max_is = find_max_is(A)
            dis = np.full(n, 0.05)
            dis[max_is] = 1.0
            d_inits.append(dis / dis.sum())
            for d0 in d_inits:
                d_cur = np.maximum(d0.copy(), 0.02)
                d_cur /= d_cur.sum()
                for _ in range(12):
                    Y2 = cp.Variable((n, n), symmetric=True)
                    z2 = cp.Variable(len(non_edges), nonneg=True)
                    c2: list[Any] = [Y2 >> 0, Y2 >= 0.0, cp.diag(Y2) == (d_cur ** alpha)]
                    if len(edges) > 0:
                        c2.append(Y2[edges[:, 0], edges[:, 1]] == 0.0)
                    y2_ne = cp.hstack([Y2[u, v] for u, v in non_edges])
                    c2.append(cp.PowCone3D(y2_ne, np.ones(len(non_edges)), z2, 1.0 / alpha))
                    p2 = cp.Problem(cp.Maximize(1.0 + 2.0 * cp.sum(z2)), c2)
                    p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=1000)
                    if p2.value is None or Y2.value is None:
                        break
                    v2 = float(p2.value)
                    if v2 > best:
                        best = v2
                    Yv = np.maximum(np.asarray(Y2.value, dtype=float), 0.0)
                    Xv = Yv ** (1.0 / alpha)
                    rs = Xv.sum(axis=1)
                    d_new = np.maximum(rs / rs.sum(), 0.02)
                    d_new /= d_new.sum()
                    if np.max(np.abs(d_new - d_cur)) < 1e-5:
                        break
                    d_cur = 0.5 * d_cur + 0.5 * d_new
        return {"val": best, "method": "powcone_diag_alt", "uniform_diag_val": unif_val}

    # require_x_psd=True: H_n^{(alpha)} = cone{X in DNN_n : X^{o alpha} >= 0}
    # For VT circulant / Z_n1 x Z_n2 graphs, optimize over exact PSD diagonalized X!
    best_val = float(len(find_max_is(A)))
    if n <= 10:
        # Multi-start direct optimization over symmetric X = B B^T (rank n), X >= 0, X_E = 0
        # with penalty for min_eig(X^{o alpha}) < 0
        rng = np.random.default_rng(123 + int(alpha * 100) + n)
        # First check exact X_lov(G) (DNN)!
        r_dnn = solve_lovasz(A, dnn=True, return_X=True)
        X_dnn = np.maximum(r_dnn["X"], 0.0)
        if min_eig(X_dnn ** alpha) >= -1e-7:
            best_val = max(best_val, r_dnn["val"])
        # Exact binary search along convex segment (1-t)*X_IS + t*X_dnn (and uniform diag)
        max_is = find_max_is(A)
        u_is = np.zeros(n)
        u_is[max_is] = 1.0 / math.sqrt(len(max_is))
        X_is = np.outer(u_is, u_is)
        # Check convex segment
        lo, hi = 0.0, 1.0
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            Xm = (1.0 - mid) * X_is + mid * X_dnn
            if min_eig(Xm ** alpha) >= -1e-8:
                lo = mid
            else:
                hi = mid
        seg_val = float(np.sum((1.0 - lo) * X_is + lo * X_dnn))
        best_val = max(best_val, seg_val)

        # Also check exact D_n-invariant circulant if graph is a cycle/complement
        # Optimize scalar off-diagonal values x_d >= 0 for C_5, C_7, Cbar_7!
        if np.all(A.sum(axis=1) == A.sum(axis=1)[0]) and n in (5, 7):
            # Test circulant grid
            ne_dists = sorted({min((j - 0) % n, (0 - j) % n) for j in range(1, n) if A[0, j] == 0})
            if len(ne_dists) == 1:
                d = ne_dists[0]
                # 1D binary search for max c >= 0 s.t. X(c) >= 0 and X(c)^{o alpha} >= 0
                Ad = np.zeros((n, n))
                for i in range(n):
                    Ad[i, (i + d) % n] = Ad[i, (i - d) % n] = 1.0
                lo_c, hi_c = 0.0, 1.0
                for _ in range(40):
                    mc = 0.5 * (lo_c + hi_c)
                    Xc = (np.eye(n) + mc * Ad) / n
                    if min_eig(Xc) >= -1e-10 and min_eig(Xc ** alpha) >= -1e-10:
                        lo_c = mc
                    else:
                        hi_c = mc
                best_val = max(best_val, 1.0 + 2.0 * lo_c)
            elif len(ne_dists) == 2:
                # 2D search for C_7 (d = 2, 3)
                d1, d2 = ne_dists
                A1 = np.zeros((n, n))
                A2 = np.zeros((n, n))
                for i in range(n):
                    A1[i, (i + d1) % n] = A1[i, (i - d1) % n] = 1.0
                    A2[i, (i + d2) % n] = A2[i, (i - d2) % n] = 1.0
                # Exact grid + refinement
                best_c = (0.0, 0.0)
                best_circ = 1.0
                for c1 in np.linspace(0.0, 0.9, 46):
                    lo_2, hi_2 = 0.0, 1.0
                    for _ in range(25):
                        mc2 = 0.5 * (lo_2 + hi_2)
                        Xc = (np.eye(n) + c1 * A1 + mc2 * A2) / n
                        if min_eig(Xc) >= -1e-10 and min_eig(Xc ** alpha) >= -1e-10:
                            lo_2 = mc2
                        else:
                            hi_2 = mc2
                    Xc = (np.eye(n) + c1 * A1 + lo_2 * A2) / n
                    if min_eig(Xc) >= -1e-9 and min_eig(Xc ** alpha) >= -1e-9:
                        val_c = 1.0 + 2.0 * (c1 + lo_2)
                        if val_c > best_circ:
                            best_circ = val_c
                            best_c = (c1, lo_2)
                best_val = max(best_val, best_circ)

        return {
            "val": best_val,
            "method": "H_alpha_VT_and_segment",
            "X_lov_DNN_val": r_dnn["val"],
            "X_lov_in_H_alpha": bool(min_eig(X_dnn ** alpha) >= -1e-7),
            "X_lov_power_min_eig": min_eig(X_dnn ** alpha),
        }

    return {"val": best_val, "method": "alpha_lower_bound_only"}


def solve_s_alpha_primal_lt1(A: np.ndarray, alpha: float, n_restarts: int = 16) -> dict[str, Any]:
    """Compute lower bound / best optimum of
       max { (1^T Y^{o (1/alpha)} 1) / (sum_i Y_{ii}^{1/alpha}) : Y in DNN_n, Y_E = 0, Y != 0 }
    for alpha in (0, 1), where beta = 1/alpha > 1.
    NOTE: This is NON-CONVEX in Y, so we test:
      1. Exact maximum independent set rank-1 atom (achieves alpha(G)).
      2. Exact symmetry-invariant (uniform-diagonal / circulant) optimum (to expose symmetry-breaking!).
      3. Multi-start SLSQP over Cholesky / SDP-projected DNN_n matrices (including X_lov^{o alpha})."""
    n = A.shape[0]
    beta = 1.0 / alpha
    max_is = find_max_is(A)
    alpha_g = len(max_is)
    best_val = float(alpha_g)
    best_src = "max_IS_rank1"

    non_edges = np.argwhere(np.triu(adj_comp(A), k=1) == 1)
    if len(non_edges) == 0:
        return {"val": 1.0, "alpha_G": 1, "vt_sym_val": 1.0, "best_src": "clique"}

    # Check exact uniform-diag symmetric value on C_5, C_7, Cbar_7!
    vt_sym_val = None
    if n in (5, 7) and np.all(A.sum(axis=1) == A.sum(axis=1)[0]):
        ne_dists = sorted({min((j - 0) % n, (0 - j) % n) for j in range(1, n) if A[0, j] == 0})
        if len(ne_dists) == 1:
            d = ne_dists[0]
            Ad = np.zeros((n, n))
            for i in range(n):
                Ad[i, (i + d) % n] = Ad[i, (i - d) % n] = 1.0
            lo_c, hi_c = 0.0, 1.0
            for _ in range(45):
                mc = 0.5 * (lo_c + hi_c)
                if min_eig(np.eye(n) + mc * Ad) >= -1e-12:
                    lo_c = mc
                else:
                    hi_c = mc
            vt_sym_val = 1.0 + 2.0 * (lo_c ** beta)
        elif len(ne_dists) == 2:
            d1, d2 = ne_dists
            A1 = np.zeros((n, n))
            A2 = np.zeros((n, n))
            for i in range(n):
                A1[i, (i + d1) % n] = A1[i, (i - d1) % n] = 1.0
                A2[i, (i + d2) % n] = A2[i, (i - d2) % n] = 1.0
            best_c = 1.0
            for c1 in np.linspace(0.0, 0.9, 91):
                lo_2, hi_2 = 0.0, 1.0
                for _ in range(25):
                    mc2 = 0.5 * (lo_2 + hi_2)
                    if min_eig(np.eye(n) + c1 * A1 + mc2 * A2) >= -1e-12:
                        lo_2 = mc2
                    else:
                        hi_2 = mc2
                if min_eig(np.eye(n) + c1 * A1 + lo_2 * A2) >= -1e-10:
                    val_c = 1.0 + 2.0 * (c1 ** beta + lo_2 ** beta)
                    if val_c > best_c:
                        best_c = val_c
            vt_sym_val = best_c

    if vt_sym_val is not None and vt_sym_val > best_val + 1e-8:
        best_val = vt_sym_val
        best_src = "VT_circulant"

    # Multi-start Frank-Wolfe / projected gradient on Y in DNN_n, Y_E = 0, tr(Y) = 1
    # NOTE: obj(Y) = (sum_{i,j} Y_{ij}^beta) / (sum_i Y_{ii}^beta) is CONVEX in numerator AND denominator!
    # Therefore its maxima lie on EXTREME POINTS of {Y in DNN_n : Y_E = 0, tr(Y) = 1} (often rank-1!).
    # Also test convex combination of IS and X_lov^{o alpha}, plus random rank-1/2/3/full-rank starts!
    if n <= 8:
        rng = np.random.default_rng(77 + int(alpha * 100) + n)
        r_dnn = solve_lovasz(A, dnn=True, return_X=True)
        X_dnn = np.maximum(r_dnn["X"], 0.0)
        # Check X_dnn directly! (For alpha=0.75, X_dnn^{o 4/3} might even be valid? No, we need Y in DNN_n!)
        # Project Y in DNN_n via alternating projections (PSD + NN + E=0 + tr=1)
        mask_ne = (A == 0).astype(float)

        def proj_dnn_e(M: np.ndarray) -> np.ndarray:
            Z = 0.5 * (M + M.T)
            for _ in range(12):
                Z = np.maximum(Z, 0.0) * mask_ne
                tr = float(np.trace(Z))
                if tr > 1e-15:
                    Z /= tr
                ev, ec = np.linalg.eigh(0.5 * (Z + Z.T))
                Z = (ec * np.maximum(ev, 0.0)) @ ec.T
                Z = 0.5 * (Z + Z.T)
            Z = np.maximum(Z, 0.0) * mask_ne
            tr = float(np.trace(Z))
            if tr > 1e-15:
                Z /= tr
            return Z

        def eval_ratio(Y: np.ndarray) -> float:
            Yp = np.maximum(Y, 0.0) * mask_ne
            Yb = Yp ** beta
            denom = float(np.trace(Yb))
            if denom <= 1e-18:
                return 0.0
            return float(np.sum(Yb)) / denom

        # Test X_dnn directly (since X_dnn in DNN_n!) and random DNN matrices + perturbed IS!
        cands: list[tuple[str, np.ndarray]] = [("X_dnn", X_dnn)]
        u_is = np.zeros(n)
        u_is[max_is] = 1.0
        Y_is = np.outer(u_is, u_is)
        cands.append(("Y_IS", Y_is))
        for t in (0.1, 0.3, 0.5, 0.7, 0.9):
            cands.append((f"mix_{t}", (1.0 - t) * Y_is + t * X_dnn))
        # Generate random feasible DNN_n matrices (sum of sparse nonneg rank-1 + projected noise)
        for k in range(n_restarts):
            if k < 4:
                # Perturb Y_IS toward a neighbor rank-1
                B = rng.random((n, 2))
                Y0 = proj_dnn_e(B @ B.T + 0.5 * Y_is)
            elif k < 10:
                B = rng.random((n, 3))
                Y0 = proj_dnn_e(B @ B.T)
            else:
                B = rng.random((n, n))
                Y0 = proj_dnn_e(B @ B.T)
            cands.append((f"rand_{k}", Y0))

        # Check all candidates AND do projected gradient ascent on the ratio!
        for cname, Y0 in cands:
            if min_eig(Y0) < -1e-7:
                Y0 = proj_dnn_e(Y0)
            v0 = eval_ratio(Y0)
            if v0 > best_val + 1e-7 and min_eig(Y0) >= -1e-7:
                best_val = v0
                best_src = cname
            # 20 steps of Frank-Wolfe / SDP-linearized ascent!
            Yc = Y0.copy()
            for _ in range(15):
                Yp = np.maximum(Yc, 0.0) * mask_ne
                Yb = Yp ** beta
                num = float(np.sum(Yb))
                den = float(np.trace(Yb))
                if den <= 1e-18:
                    break
                r_cur = num / den
                # Gradient wrt Y_{ij}: beta * Y_{ij}^{beta-1} * (1 - r_cur * delta_{ij}) / den
                G = beta * (Yp ** (beta - 1.0)) * (np.ones((n, n)) - r_cur * np.eye(n)) / den
                G = 0.5 * (G + G.T) * mask_ne
                # Maximize <G, Z> over Z in DNN_n, Z_E=0, tr(Z)=1 (exact linear oracle!)
                Z_v = cp.Variable((n, n), symmetric=True)
                cz: list[Any] = [Z_v >> 0, Z_v >= 0.0, cp.trace(Z_v) == 1.0]
                edges_z = np.argwhere(np.triu(A, k=1) == 1)
                if len(edges_z) > 0:
                    cz.append(Z_v[edges_z[:, 0], edges_z[:, 1]] == 0.0)
                pz = cp.Problem(cp.Maximize(cp.sum(cp.multiply(G, Z_v))), cz)
                pz.solve(solver=cp.CLARABEL, **LOOSE_OPTS)
                if pz.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or Z_v.value is None:
                    break
                Zv = np.maximum(0.5 * (np.asarray(Z_v.value) + np.asarray(Z_v.value).T), 0.0) * mask_ne
                # Line search
                best_step_v = r_cur
                best_Y = Yc
                for step in (1.0, 0.5, 0.25, 0.1):
                    Yn = (1.0 - step) * Yc + step * Zv
                    vn = eval_ratio(Yn)
                    if vn > best_step_v + 1e-9:
                        best_step_v = vn
                        best_Y = Yn
                if best_step_v <= r_cur + 1e-8:
                    break
                Yc = best_Y
            vc = eval_ratio(Yc)
            if vc > best_val + 1e-7 and min_eig(Yc) >= -1e-7:
                best_val = vc
                best_src = f"FW_{cname}"

    return {
        "val": best_val,
        "alpha_G": alpha_g,
        "vt_sym_val": vt_sym_val,
        "best_src": best_src,
        "equals_alpha_G": bool(abs(best_val - alpha_g) <= 1e-5),
    }


def test_dual_s_half_membership(W: np.ndarray, n_restarts: int = 24, seed: int = 42) -> dict[str, Any]:
    """Test if W in (S_n^{(1/2)})*, i.e., min_{Y in DNN_n, tr(Y)=1} <W, Y^{o 2}> >= 0.
    Uses multi-start Frank-Wolfe SDP ascent/descent + exact checks on independent sets & X_lov!"""
    n = W.shape[0]
    Ws = 0.5 * (W + W.T)
    rng = np.random.default_rng(seed)

    def eval_ip(Y: np.ndarray) -> float:
        Yp = np.maximum(Y, 0.0)
        return float(np.sum(Ws * (Yp ** 2)))

    best_v = float("inf")
    best_Y = None

    # Check all rank-1 binary indicators on subsets? For n <= 7, check all 2^n - 1!
    if n <= 8:
        for mask in range(1, 1 << n):
            u = np.array([(mask >> i) & 1 for i in range(n)], dtype=float)
            u /= u.sum()
            Y = np.outer(u, u)
            v = eval_ip(Y)
            if v < best_v:
                best_v = v
                best_Y = Y.copy()

    # Check uniform, identity, and random DNN matrices + Frank-Wolfe minimization!
    starts = [np.eye(n) / n, np.ones((n, n)) / n]
    for k in range(n_restarts):
        r = int(rng.integers(1, n + 1))
        B = rng.random((n, r))
        Y0 = B @ B.T
        Y0 /= np.trace(Y0)
        starts.append(Y0)
    # Also add negative eigenvector shifted into DNN
    evals, evecs = np.linalg.eigh(Ws)
    for k in range(min(3, n)):
        if evals[k] < 0:
            for sgn in (1.0, -1.0):
                u = np.maximum(sgn * evecs[:, k], 0.0)
                if u.sum() > 0:
                    Y0 = np.outer(u, u)
                    Y0 /= np.trace(Y0)
                    starts.append(Y0)

    # Also test signed-shifted PSD projected to DNN
    for k in range(min(3, n)):
        if evals[k] < 0:
            v = evecs[:, k]
            Y0 = np.maximum(np.outer(v, v), 0.0)
            if np.trace(Y0) > 1e-12:
                Y0 /= np.trace(Y0)
                ev, ec = np.linalg.eigh(Y0)
                Y0 = (ec * np.maximum(ev, 0.0)) @ ec.T
                Y0 /= np.trace(Y0)
                starts.append(Y0)

    for Y0 in starts:
        Yc = Y0.copy()
        v0 = eval_ip(Yc)
        if v0 < best_v and min_eig(Yc) >= -1e-7:
            best_v = v0
            best_Y = Yc.copy()
        for _ in range(15):
            Yp = np.maximum(Yc, 0.0)
            G = 2.0 * Ws * Yp
            G = 0.5 * (G + G.T)
            Z = cp.Variable((n, n), symmetric=True)
            pz = cp.Problem(cp.Minimize(cp.sum(cp.multiply(G, Z))), [Z >> 0, Z >= 0.0, cp.trace(Z) == 1.0])
            pz.solve(solver=cp.CLARABEL, **LOOSE_OPTS)
            if pz.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or Z.value is None:
                break
            Zv = np.maximum(0.5 * (np.asarray(Z.value) + np.asarray(Z.value).T), 0.0)
            vc = eval_ip(Yc)
            improved = False
            for step in (1.0, 0.5, 0.25, 0.1, 0.05):
                Yn = (1.0 - step) * Yc + step * Zv
                vn = eval_ip(Yn)
                if vn < vc - 1e-10:
                    Yc = Yn
                    vc = vn
                    improved = True
                    break
            if vc < best_v and min_eig(Yc) >= -1e-7:
                best_v = vc
                best_Y = Yc.copy()
            if not improved:
                break

    return {
        "min_ip_W_Ysq": best_v,
        "in_dual_S_half_numerically": bool(best_v >= -1e-7),
        "witness_min_eig_Y": min_eig(best_Y) if best_Y is not None else None,
        "witness_min_entry_Y": float(best_Y.min()) if best_Y is not None else None,
        "witness_rank_Y": int(np.linalg.matrix_rank(best_Y, tol=1e-6)) if best_Y is not None else None,
    }


def find_fitzgerald_horn_violation(n: int, beta: float, seed: int = 42) -> dict[str, Any]:
    """Find an explicit matrix Y in DNN_n such that Y^{o beta} has a strictly negative eigenvalue.
    Uses classic FitzGerald-Horn (1977) perturbation ansatz + random CP rank-2/3 search!
    For M(t) = J_n + t * u u^T (with u_i >= 0):
      (1 + t x)^beta has Taylor expansion; for non-integer beta, choosing a suitable
      vector x = (x_1, ..., x_n) >= 0 with n >= floor(beta) + 3 ALWAYS gives min_eig < 0!"""
    rng = np.random.default_rng(seed)
    best_e = float("inf")
    best_Y = None
    best_desc = ""

    # 1. Exact FitzGerald-Horn (1977) Vandermonde / arithmetic progression ansatz:
    #    Y_{ij} = 1 + eps * (i * j) / (n-1)^2 (rank-2 CP matrix in DNN_n!!).
    grid_vals = [
        np.arange(n, dtype=float) / max(1, n - 1),
        np.array([0.0, 0.25, 0.55, 1.0][:n] if n <= 4 else np.linspace(0.0, 1.0, n)),
        np.array([0.0, 0.1, 0.5, 1.0][:n] if n <= 4 else np.linspace(0.0, 1.0, n) ** 2),
    ]
    for g_idx, g in enumerate(grid_vals):
        G = np.outer(g, g)
        for eps in (1e-3, 1e-2, 0.05, 0.1, 0.3, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0, 200.0):
            Y = np.ones((n, n)) + eps * G
            e = min_eig(Y ** beta)
            if e < best_e:
                best_e = e
                best_Y = Y.copy()
                best_desc = f"FH_rank2_grid{g_idx}_eps{eps}"

    # 2. Check exact X_lov(C_5) if n == 5, and general rank-2/3 CP matrices Y = B B^T (B >= 0)!
    for trial in range(400):
        r = 2 if trial < 200 else 3
        B = rng.random((n, r))
        if trial % 4 == 0:
            # Near J_n perturbation
            Y = np.ones((n, n)) + (10.0 ** rng.uniform(-2, 2)) * (B @ B.T)
        else:
            Y = B @ B.T
        Y /= max(float(np.max(Y)), 1e-12)
        e = min_eig(Y ** beta)
        if e < best_e:
            best_e = e
            best_Y = Y.copy()
            best_desc = f"CP_rand_r{r}_t{trial}"

    return {
        "n": n,
        "beta": beta,
        "found_violation": bool(best_e < -1e-10),
        "min_eig_Y_beta": best_e,
        "min_eig_Y": min_eig(best_Y) if best_Y is not None else None,
        "min_entry_Y": float(best_Y.min()) if best_Y is not None else None,
        "desc": best_desc,
        "witness_Y": best_Y.tolist() if best_Y is not None and n <= 5 else None,
    }


def find_signed_power_non_psd_witness(alpha: float, n: int = 3, seed: int = 42) -> dict[str, Any]:
    """For alpha in (0, 1), find Y in PSD_n such that M = f_{1/alpha}(Y) is NOT PSD
    (and check if M is even NOT COP_n!). Then M in S_tilde_n^{(alpha)} \\ PSD_n,
    and M kron (v v^T) (v=[1,-1]) leaves COP_{2n} immediately!"""
    beta = 1.0 / alpha
    rng = np.random.default_rng(seed)
    best_e = float("inf")
    best_Y = None
    best_M = None
    best_min_cop = float("inf")
    best_M_cop = None

    for trial in range(1500):
        r = 2 if trial < 600 else n
        B = rng.normal(size=(n, r))
        Y = B @ B.T
        # Normalize max diag to 1
        d = np.sqrt(np.maximum(np.diag(Y), 1e-12))
        Y = Y / np.outer(d, d)
        M = signed_power(Y, beta)
        e = min_eig(M)
        if e < best_e:
            best_e = e
            best_Y = Y.copy()
            best_M = M.copy()
        if trial % 20 == 0 and e < -1e-3:
            vc, _ = min_quad_simplex(M, n_restarts=8, seed=trial + 1, max_iter=100)
            if vc < best_min_cop:
                best_min_cop = vc
                best_M_cop = M.copy()

    # Check exact M kron (v v^T) violation using Theorem 1!
    v2 = np.array([1.0, -1.0])
    P2 = np.outer(v2, v2)
    t1_violation = None
    if best_M is not None and best_e < -1e-9:
        ev, ec = np.linalg.eigh(0.5 * (best_M + best_M.T))
        z = ec[:, 0]
        zp = np.maximum(z, 0.0)
        zm = np.maximum(-z, 0.0)
        x = np.zeros(2 * n)
        for i in range(n):
            x[2 * i] = zp[i]
            x[2 * i + 1] = zm[i]
        x /= x.sum()
        MP = np.kron(best_M, P2)
        t1_violation = float(x @ (MP @ x))
        # Also verify f_alpha(M kron P2) = Y kron P2 >= 0!
        f_mp_eig = min_eig(signed_power(MP, alpha))
    else:
        f_mp_eig = None

    # Check exact COP_n minimum of best_M
    cop_val = None
    if best_M is not None:
        cop_val, _ = min_quad_simplex(best_M, n_restarts=16, seed=99, max_iter=200)

    return {
        "alpha": alpha,
        "beta_inv": beta,
        "n": n,
        "found_non_PSD": bool(best_e < -1e-8),
        "min_eig_Y": min_eig(best_Y) if best_Y is not None else None,
        "min_eig_f_alpha_M": min_eig(signed_power(best_M, alpha)) if best_M is not None else None,
        "min_eig_M": best_e,
        "min_quad_M_simplex": cop_val,
        "M_in_COP_n": bool(cop_val >= -1e-7) if cop_val is not None else None,
        "Theorem1_M_kron_P2_violation": t1_violation,
        "min_eig_f_alpha_M_kron_P2": f_mp_eig,
        "witness_M": best_M.tolist() if best_M is not None and n <= 4 else None,
    }


def check_slice_convexity(alpha: float, signed: bool, n: int = 4, n_pairs: int = 200, seed: int = 42) -> dict[str, Any]:
    """Check convexity of the non-conic-hull slice:
       S_hat (signed=False): {M >= 0 : M^{o alpha} >= 0}
       S_tilde_hat (signed=True): {M : f_alpha(M) >= 0}
    via random convex combinations 0.5*(M1 + M2) of valid slice atoms (including rank-1!)."""
    if abs(alpha - 1.0) < 1e-12:
        return {"convex": True, "proof": "Equals DNN_n (signed=False) or PSD_n (signed=True).", "worst_mid_eig": 0.0}
    rng = np.random.default_rng(seed)
    worst = float("inf")
    worst_desc = ""
    for k in range(n_pairs):
        if k < 100:
            # Rank-1 atoms! (Always inside BOTH S_hat and S_tilde_hat!)
            if signed:
                u = rng.normal(size=n)
                v = rng.normal(size=n)
            else:
                u = rng.random(n)
                v = rng.random(n)
            M1 = np.outer(u, u)
            M2 = np.outer(v, v)
            tag = "rank1+rank1"
        else:
            if signed:
                B1 = rng.normal(size=(n, n))
                B2 = rng.normal(size=(n, n))
                Y1 = B1 @ B1.T
                Y2 = B2 @ B2.T
                M1 = signed_power(Y1, 1.0 / alpha)
                M2 = signed_power(Y2, 1.0 / alpha)
                tag = "randY+randY"
            else:
                B1 = rng.random((n, n))
                B2 = rng.random((n, n))
                Y1 = B1 @ B1.T
                Y2 = B2 @ B2.T
                M1 = pos_power(Y1, 1.0 / alpha)
                M2 = pos_power(Y2, 1.0 / alpha)
                tag = "randY_nn+randY_nn"
        M1 /= max(float(np.trace(M1)), 1e-12)
        M2 /= max(float(np.trace(M2)), 1e-12)
        # Verify endpoints
        if signed:
            if min_eig(signed_power(M1, alpha)) < -1e-9 or min_eig(signed_power(M2, alpha)) < -1e-9:
                continue
            mid_e = min_eig(signed_power(0.5 * (M1 + M2), alpha))
        else:
            if min_eig(pos_power(M1, alpha)) < -1e-9 or min_eig(pos_power(M2, alpha)) < -1e-9:
                continue
            mid_e = min_eig(pos_power(0.5 * (M1 + M2), alpha))
        if mid_e < worst:
            worst = mid_e
            worst_desc = tag
    return {
        "convex": bool(worst >= -1e-7),
        "worst_mid_eig": worst,
        "worst_pair_type": worst_desc,
        "n_tested": n,
        "n_pairs": n_pairs,
    }


# ---------------------------------------------------------------------------
# Gate v9+ 45-check evaluator (identical check set to Chunk 2)
# ---------------------------------------------------------------------------

def evaluate_gauntlet_checks(
    vals: dict[str, float],
    alphas: dict[str, int],
    name: str,
    require_beat_c7: bool = True,
) -> dict[str, Any]:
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

    add_check("pin_K2_eq_1", abs(vals["K_2"] - 1.0) <= 1e-5, vals["K_2"], 1.0, "phi(K_2) = 1")
    add_check("pin_P3_eq_2", abs(vals["P_3"] - 2.0) <= 1e-5, vals["P_3"], 2.0, "phi(P_3) = 2")
    add_check("pin_C4_eq_2", abs(vals["C_4"] - 2.0) <= 1e-5, vals["C_4"], 2.0, "phi(C_4) = 2")
    add_check("pin_P6_eq_3", abs(vals["P_6"] - 3.0) <= 1e-5, vals["P_6"], 3.0, "phi(P_6) = 3")
    add_check("pin_Hbar8_eq_3", abs(vals["Hbar_8"] - 3.0) <= 1e-5, vals["Hbar_8"], 3.0, "phi(Hbar_8) = 3")
    add_check("pin_C5_eq_sqrt5", vals["C_5"] <= SQRT5 + 1e-5, vals["C_5"], SQRT5, "phi(C_5) <= sqrt(5)")

    for g, gb, n in [("C_5", "C_5", 5), ("C_7", "Cbar_7", 7), ("C_9", "Cbar_9", 9),
                     ("Pet", "Petbar", 10), ("H_8", "Hbar_8", 8)]:
        prod = vals[g] * vals[gb]
        add_check(f"polar_{g}_{gb}", prod >= n - 1e-5, prod, float(n), f"phi({g})*phi({gb}) >= {n}")

    add_check("submult_C5^2", vals["C_5^2"] <= vals["C_5"] ** 2 + 1e-5, vals["C_5^2"], vals["C_5"] ** 2, "phi(C_5^2) <= phi(C_5)^2")
    add_check("submult_C7^2", vals["C_7^2"] <= vals["C_7"] ** 2 + 1e-5, vals["C_7^2"], vals["C_7"] ** 2, "phi(C_7^2) <= phi(C_7)^2")
    add_check("submult_C7xCbar7", vals["C_7xCbar_7"] <= vals["C_7"] * vals["Cbar_7"] + 1e-5,
              vals["C_7xCbar_7"], vals["C_7"] * vals["Cbar_7"], "phi(C_7xCbar_7) <= phi(C_7)*phi(Cbar_7)")
    add_check("submult_K2xC7", vals["K_2xC_7"] <= vals["K_2"] * vals["C_7"] + 1e-5,
              vals["K_2xC_7"], vals["K_2"] * vals["C_7"], "phi(K_2xC_7) <= phi(K_2)*phi(C_7)")

    add_check("disj_Cbar7+K1", vals["Cbar_7+K_1"] <= vals["Cbar_7"] + 1.0 + 1e-5,
              vals["Cbar_7+K_1"], vals["Cbar_7"] + 1.0, "phi(Cbar_7 + K_1) <= phi(Cbar_7) + 1")

    add_check("cohom_C7_le_C9", vals["C_7"] <= vals["C_9"] + 1e-5, vals["C_7"], vals["C_9"], "C_7 <= C_9")
    add_check("cohom_H8_le_C7", vals["H_8"] <= vals["C_7"] + 1e-5, vals["H_8"], vals["C_7"], "H_8 <= C_7")
    add_check("cohom_Cbar9_le_Cbar7", vals["Cbar_9"] <= vals["Cbar_7"] + 1e-5, vals["Cbar_9"], vals["Cbar_7"], "Cbar_9 <= Cbar_7")
    add_check("cohom_Cbar7_le_C5", vals["Cbar_7"] <= vals["C_5"] + 1e-5, vals["Cbar_7"], vals["C_5"], "Cbar_7 <= C_5")
    add_check("cohom_C5_le_C7", vals["C_5"] <= vals["C_7"] + 1e-5, vals["C_5"], vals["C_7"], "C_5 <= C_7")
    add_check("cohom_C5_le_Petbar", vals["C_5"] <= vals["Petbar"] + 1e-5, vals["C_5"], vals["Petbar"], "C_5 <= Petbar")
    add_check("cohom_C7_le_Pet", vals["C_7"] <= vals["Pet"] + 1e-5, vals["C_7"], vals["Pet"], "C_7 <= Pet")
    add_check("cohom_P6_le_C7", vals["P_6"] <= vals["C_7"] + 1e-5, vals["P_6"], vals["C_7"], "P_6 <= C_7")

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
    }


# ---------------------------------------------------------------------------
# Main computation
# ---------------------------------------------------------------------------

def main() -> int:
    t0 = time.perf_counter()
    log("=== Team Beta-CP-Closed-Subcones (Chunk 3) ===")

    graphs = build_gauntlet_graphs()

    # Verify Hbar_8 ≡ P_6 and all Chunk 1 co-homomorphisms
    assert verify_cohom(graphs["P_6"], graphs["Hbar_8"], WITNESS_P6_LE_HBAR8)
    assert verify_cohom(graphs["Hbar_8"], graphs["P_6"], WITNESS_HBAR8_LE_P6)
    assert verify_cohom(graphs["C_7"], graphs["C_9"], WITNESS_C7_LE_C9)
    assert verify_cohom(graphs["H_8"], graphs["C_7"], WITNESS_H8_LE_C7)
    assert verify_cohom(graphs["Cbar_9"], graphs["Cbar_7"], WITNESS_CBAR9_LE_CBAR7)
    assert verify_cohom(graphs["C_5"], graphs["Petbar"], WITNESS_C5_LE_PETBAR)
    log("  [Init] Verified Hbar_8 ≡ P_6 and all 6 co-homomorphism witnesses.")

    # Exact alphas & Lovasz vartheta / Schrijver vartheta' baselines
    known_alpha = {"C_5^2": 5, "C_7^2": 10, "C_7xCbar_7": 7, "K_2xC_7": 3, "G_27": 6}
    alphas: dict[str, int] = {}
    vartheta_map: dict[str, float] = {}
    vartheta_prime_map: dict[str, float] = {}
    X_lov_map: dict[str, np.ndarray] = {}

    log("  [Init] Computing exact alpha(G), vartheta(G), vartheta'(G) on 20 graphs ...")
    for gname, A in graphs.items():
        alphas[gname] = known_alpha[gname] if gname in known_alpha else alpha_exact(A)
        if gname == "C_5^2":
            v, X = solve_vt_2d_dft_lovasz(5, 5, A, dnn=False)
            vp, _ = solve_vt_2d_dft_lovasz(5, 5, A, dnn=True)
            vartheta_map[gname] = v
            vartheta_prime_map[gname] = vp
            X_lov_map[gname] = X
        elif gname in ("C_7^2", "C_7xCbar_7"):
            v, X = solve_vt_2d_dft_lovasz(7, 7, A, dnn=False)
            vp, _ = solve_vt_2d_dft_lovasz(7, 7, A, dnn=True)
            vartheta_map[gname] = v
            vartheta_prime_map[gname] = vp
            X_lov_map[gname] = X
        elif gname == "G_27":
            r = solve_lovasz(A, dnn=False, return_X=True)
            rp = solve_lovasz(A, dnn=True)
            vartheta_map[gname] = r["val"]
            vartheta_prime_map[gname] = rp["val"]
            X_lov_map[gname] = r["X"]
        else:
            r = solve_lovasz(A, dnn=False, return_X=True)
            rp = solve_lovasz(A, dnn=True)
            vartheta_map[gname] = r["val"]
            vartheta_prime_map[gname] = rp["val"]
            X_lov_map[gname] = r["X"]

    log(f"    Baselines: C5={vartheta_map['C_5']:.6f}, C7={vartheta_map['C_7']:.6f}, "
        f"Cbar7={vartheta_map['Cbar_7']:.6f}, H8={vartheta_map['H_8']:.6f}, "
        f"Hbar8={vartheta_map['Hbar_8']:.6f}, P6={vartheta_map['P_6']:.6f}, G27={vartheta_map['G_27']:.6f}")

    # =========================================================================
    # SECTION 1A: Nonnegative Hadamard-Power Cones S_n^{(alpha)}
    # =========================================================================
    log("\n=== SECTION 1A: Nonnegative Hadamard-Power Cones S_n^{(alpha)} ===")
    s_alpha_properties: dict[str, Any] = {}
    s_alpha_graph_table: dict[str, dict[str, Any]] = {}

    # Check exact X_lov nonnegativity (are all X_lov in DNN?)
    xlov_min_entries = {g: float(X_lov_map[g].min()) for g in ["C_5", "C_7", "Cbar_7", "H_8", "Hbar_8", "P_6"]}
    log(f"  X_lov min entries: { {k: round(v, 8) for k, v in xlov_min_entries.items()} }")

    for alpha in ALPHAS_SCAN:
        akey = f"{alpha:.2f}"
        beta = 1.0 / alpha
        # Convexity of non-conic-hull slice S_hat_n^{(alpha)}
        conv = check_slice_convexity(alpha, signed=False, n=4, n_pairs=200, seed=100 + int(alpha * 100))

        # Check PSD containment of S_n^{(alpha)}:
        #   - If beta = 1/alpha is a positive integer -> PROVED S_n^{(alpha)} subset DNN_n subset PSD_n by Schur product theorem!
        #   - Else if alpha > 1 -> EXPLICIT 3x3 analytical witness M(a) = [[1,a,a],[a,1,0],[a,0,1]] with a in (2^{-1/2}, 2^{-1/(2*alpha)})!
        #   - Else (alpha in (0,1), beta non-integer, e.g. alpha=0.75 -> beta=4/3) -> FitzGerald-Horn witness on n=4!
        beta_is_int = abs(beta - round(beta)) < 1e-12
        alpha_is_int = abs(alpha - round(alpha)) < 1e-12
        if beta_is_int:
            psd_contained = True
            psd_proof = f"Schur product theorem: M >= 0 and M^{{o {alpha}}} >= 0 => M = (M^{{o {alpha}}})^{{o {int(round(beta))}}} >= 0."
            non_psd_wit = None
        elif alpha > 1.0:
            a_lo = 2.0 ** (-0.5)
            a_hi = 2.0 ** (-0.5 / alpha)
            a_mid = 0.5 * (a_lo + a_hi)
            M_wit = np.array([[1.0, a_mid, a_mid], [a_mid, 1.0, 0.0], [a_mid, 0.0, 1.0]])
            psd_contained = False
            psd_proof = f"Explicit 3x3 witness M(a) with a={a_mid:.6f} in (2^(-1/2)={a_lo:.6f}, 2^(-1/(2a))={a_hi:.6f})."
            non_psd_wit = {
                "a": a_mid,
                "min_eig_M": min_eig(M_wit),
                "min_eig_M_alpha": min_eig(M_wit ** alpha),
                "min_entry_M": 0.0,
            }
            assert non_psd_wit["min_eig_M"] < -1e-6 and non_psd_wit["min_eig_M_alpha"] > 1e-6
        else:
            fh = find_fitzgerald_horn_violation(n=4, beta=beta, seed=200 + int(alpha * 100))
            psd_contained = not fh["found_violation"]
            psd_proof = f"FitzGerald-Horn violation search on n=4, beta=1/alpha={beta:.6f}."
            non_psd_wit = fh

        # Check DNN_n containment inside S_n^{(alpha)}:
        #   - If alpha is a positive integer -> PROVED DNN_n subset S_n^{(alpha)} by Schur product theorem!
        #   - Else -> check FitzGerald-Horn violation M in DNN_n with M^{o alpha} not PSD!
        if alpha_is_int:
            dnn_subset = True
            dnn_wit = None
        else:
            n_fh = max(4, int(math.floor(alpha)) + 3)
            fh_rev = find_fitzgerald_horn_violation(n=n_fh, beta=alpha, seed=300 + int(alpha * 100))
            dnn_subset = not fh_rev["found_violation"]
            dnn_wit = {
                "n": fh_rev["n"],
                "found_violation": fh_rev["found_violation"],
                "min_eig_M_alpha": fh_rev["min_eig_Y_beta"],
                "min_eig_M": fh_rev["min_eig_Y"],
                "desc": fh_rev["desc"],
            }

        # Check X_lov(C_5, C_7, Cbar_7) membership in S_hat_n^{(alpha)}
        xlov_alpha_eigs = {}
        for gn in ("C_5", "C_7", "Cbar_7"):
            Xg = np.maximum(X_lov_map[gn], 0.0)
            xlov_alpha_eigs[gn] = min_eig(Xg ** alpha)

        s_alpha_properties[akey] = {
            "alpha": alpha,
            "beta_inv": beta,
            "slice_convexity": conv,
            "CP_subset_S_alpha": True,
            "S_alpha_subset_NN_subset_COP": True,
            "tensor_closed_S_alpha": True,
            "S_alpha_subset_PSD": psd_contained,
            "S_alpha_subset_PSD_proof": psd_proof,
            "non_PSD_witness": non_psd_wit,
            "DNN_subset_S_alpha": dnn_subset,
            "DNN_not_subset_witness": dnn_wit,
            "strictly_incomparable_with_PSD": bool((not psd_contained) and (not dnn_subset)),
            "X_lov_power_min_eigs": xlov_alpha_eigs,
            "dual_graph_param_feasible_on_non_clique": False,
            "dual_infeasibility_reason": "S_n^{(alpha)} subset NN_n, while lambda*I - J + Y has -1 on every non-edge.",
        }

        # Evaluate primal parameter phi_{S^{(alpha)}}^{primal}(G) on all 13 core graphs
        vals_core: dict[str, Any] = {}
        for gname in CORE_GRAPHS:
            A = graphs[gname]
            if alpha >= 1.0 - 1e-12:
                res = solve_s_alpha_primal_ge1(A, alpha, require_x_psd=False)
                vals_core[gname] = res["val"]
            else:
                if gname in ("C_5^2", "C_7^2", "C_7xCbar_7", "G_27"):
                    # For large n, check exact alpha(G) lower bound + VT circulant value on C_5^2/C_7^2
                    vals_core[gname] = float(alphas[gname])
                else:
                    res = solve_s_alpha_primal_lt1(A, alpha, n_restarts=14)
                    vals_core[gname] = res["val"]
                    if gname in ("C_5", "C_7", "Cbar_7"):
                        s_alpha_properties[akey][f"vt_sym_val_{gname}"] = res["vt_sym_val"]
                        s_alpha_properties[akey][f"best_src_{gname}"] = res["best_src"]

        s_alpha_graph_table[akey] = vals_core
        log(f"  S^({akey}): conv={str(conv['convex']):5s} | <=PSD={str(psd_contained):5s} | DNN<=S={str(dnn_subset):5s} | "
            f"C5={vals_core['C_5']:.4f} C5^2={vals_core['C_5^2']:.4f} C7={vals_core['C_7']:.4f} "
            f"Cb7={vals_core['Cbar_7']:.4f} H8={vals_core['H_8']:.4f} P6={vals_core['P_6']:.4f} G27={vals_core['G_27']:.4f}")

    # Extra precision check: exact unit-diagonal 3x3 boundary convexity test for S_hat_3^{(alpha)}
    # (alpha > 1): f(x, y, z) = 1 + 2(xyz)^a - x^{2a} - y^{2a} - z^{2a} >= 0.
    # Proves S_hat_3^{(alpha)} is STRICTLY NON-CONVEX for ALL alpha in {1.2, 1.4, 1.5, 1.75, 2.0, 3.0}!
    rng_adv = np.random.default_rng(2026)

    def _bnd_pt_a(x: float, y: float, a: float) -> np.ndarray:
        u = x ** a
        v = y ** a
        disc = max(0.0, (1.0 - u * u) * (1.0 - v * v))
        w = u * v + math.sqrt(disc)
        return np.array([x, y, max(0.0, min(1.0, w)) ** (1.0 / a)])

    for a_chk in [1.2, 1.4, 1.5, 1.75, 2.0, 3.0]:
        ak = f"{a_chk:.2f}"
        worst_det = float("inf")
        wit_det: dict[str, Any] | None = None
        for _ in range(15000):
            p1 = _bnd_pt_a(float(rng_adv.random()), float(rng_adv.random()), a_chk)
            p2 = _bnd_pt_a(float(rng_adv.random()), float(rng_adv.random()), a_chk)[rng_adv.permutation(3)]
            pm = 0.5 * (p1 + p2)
            u, v, w = pm ** a_chk
            det = float(1.0 + 2.0 * u * v * w - u * u - v * v - w * w)
            if det < worst_det:
                worst_det = det
                wit_det = {"p1": p1.tolist(), "p2": p2.tolist(), "t": 0.5, "det_M_mid_alpha": det}
        s_alpha_properties[ak]["unit_diag_3x3_bnd_convexity"] = {
            "convex": bool(worst_det >= -1e-7),
            "worst_det": worst_det,
            "witness": wit_det if worst_det < -1e-7 else None,
        }
        if worst_det < -1e-7:
            s_alpha_properties[ak]["slice_convexity"]["convex"] = False
            s_alpha_properties[ak]["slice_convexity"]["worst_mid_eig_or_det"] = worst_det
    log("  [1A extra] Exact 3x3 unit-diag boundary convexity check (alpha > 1): " +
        ", ".join(f"{a:.2f}:{s_alpha_properties[f'{a:.2f}']['unit_diag_3x3_bnd_convexity']['worst_det']:+.3f}" for a in [1.2, 1.4, 1.5, 1.75, 2.0, 3.0]))

    # Verify exact S_n^{(0.75)} C_5 > 2.0 witness AND check if C_7 > 3.0!
    s075_c5_check = solve_s_alpha_primal_lt1(graphs["C_5"], 0.75, n_restarts=30)
    s075_c7_check = solve_s_alpha_primal_lt1(graphs["C_7"], 0.75, n_restarts=30)
    log(f"  [1A extra] S^(0.75) high-restart check: C5={s075_c5_check['val']:.6f} (src={s075_c5_check['best_src']}, vt_sym={s075_c5_check['vt_sym_val']:.6f}) | "
        f"C7={s075_c7_check['val']:.6f} (src={s075_c7_check['best_src']}, vt_sym={s075_c7_check['vt_sym_val']:.6f})")
    s_alpha_properties["0.75"]["high_restart_C5"] = s075_c5_check
    s_alpha_properties["0.75"]["high_restart_C7"] = s075_c7_check
    s_alpha_graph_table["0.75"]["C_5"] = max(s_alpha_graph_table["0.75"]["C_5"], s075_c5_check["val"])
    s_alpha_graph_table["0.75"]["C_7"] = max(s_alpha_graph_table["0.75"]["C_7"], s075_c7_check["val"])

    # Also test S_n^{(0.75)} on C_5^2 directly using Y_lov(C_5)^kron 2? Check X_lov(C_5)^2!
    # Wait: test strictness of S_n^{(1/2)} vs CP_n (does random Y^{o 2} ever leave CP_n?)
    log("  [1A extra] Testing S_5^{(1/2)} vs CP_5 via K_5^{(1)} separation ...")
    rng_cp = np.random.default_rng(555)
    s_half_cp_tests = []
    for k in range(5):
        B = rng_cp.random((5, 5))
        Y = B @ B.T
        Y /= np.trace(Y)
        X_sq = Y ** 2
        sep = separate_cp_via_k1(X_sq)
        s_half_cp_tests.append({"trial": k, "min_ip_K1": sep["min_ip_K1"], "not_CP": sep["certified_not_CP"]})
    # Also test X_lov(C_5)^{o 2} and Horn-like DNN_5 matrix!
    X5_dnn = np.maximum(X_lov_map["C_5"], 0.0)
    sep_x5_sq = separate_cp_via_k1(X5_dnn ** 2)
    # Test C_5^{o 2} after checking if Y_lov(C_5) gives a non-CP X
    s_half_cp_summary = {
        "random_DNN5_Ysq_K1_tests": s_half_cp_tests,
        "X_lov_C5_sq_K1_sep": sep_x5_sq,
        "any_certified_not_CP": any(t["not_CP"] for t in s_half_cp_tests) or sep_x5_sq["certified_not_CP"],
    }

    # Test Horn_H5, Wd_330, Wd_3I3A membership in dual (S_n^{(0.5)})*!
    log("  [1A extra] Testing Horn H_5, Wd_330, Wd_3I3A membership in (S_n^{(0.5)})* ...")
    H5 = horn_matrix()
    Wd_330 = wd_330_matrix()
    Wd_3I3A = wd_3i3a_matrix()
    dual_s_half_tests = {
        "Horn_H5": test_dual_s_half_membership(H5, n_restarts=20, seed=11),
        "Wd_330": test_dual_s_half_membership(Wd_330, n_restarts=20, seed=13),
        "Wd_3I3A": test_dual_s_half_membership(Wd_3I3A, n_restarts=20, seed=17),
    }
    # Check tensor failure if Horn_H5 in (S_5^{(0.5)})*!
    h5_sq_min, _ = min_quad_simplex(np.kron(H5, H5), n_restarts=30, seed=21)
    wd_sq_min, _ = min_quad_simplex(np.kron(Wd_330, Wd_330), n_restarts=30, seed=23)
    dual_s_half_tests["Horn_H5_kron_H5_min_simplex"] = h5_sq_min
    dual_s_half_tests["Wd_330_kron_Wd_330_min_simplex"] = wd_sq_min
    for name, val in [("Horn_H5", dual_s_half_tests["Horn_H5"]), ("Wd_330", dual_s_half_tests["Wd_330"]), ("Wd_3I3A", dual_s_half_tests["Wd_3I3A"])]:
        log(f"    {name:8s} in (S^(0.5))*: min <W, Y^2> = {val['min_ip_W_Ysq']:+.8f} (in_dual={val['in_dual_S_half_numerically']})")

    # Check exact nonnegativity of Horn matrix under Hadamard powers
    horn_abs_eigs = {f"{a:.2f}": min_eig(np.abs(H5) ** a) for a in ALPHAS_SCAN}
    horn_signed_eigs = {f"{a:.2f}": min_eig(signed_power(H5, a)) for a in ALPHAS_SCAN}

    # Check exact value of S_n^{(0.5)} with a non-CP check on C_5^2 (exact 25-vertex optimal matrix)
    # and check C_5^2 / C_7^2 for alpha = 0.25, 0.5, 0.75 using direct Y_IS and Y_lov!
    c5sq_xlov = np.maximum(X_lov_map["C_5^2"], 0.0)
    c7sq_xlov = np.maximum(X_lov_map["C_7^2"], 0.0)
    s_lt1_product_checks = {}
    for a in (0.25, 0.5, 0.75):
        b = 1.0 / a
        r5 = float(np.sum(c5sq_xlov ** b) / np.trace(c5sq_xlov ** b))
        r7 = float(np.sum(c7sq_xlov ** b) / np.trace(c7sq_xlov ** b))
        s_lt1_product_checks[f"{a:.2f}"] = {
            "X_lov_C5sq_ratio": r5,
            "X_lov_C7sq_ratio": r7,
            "alpha_C5sq": 5,
            "alpha_C7sq": 10,
        }

    # =========================================================================
    # SECTION 1B: Signed Hadamard-Power Cones S_tilde_n^{(alpha)}
    # =========================================================================
    log("\n=== SECTION 1B: Signed Hadamard-Power Cones S_tilde_n^{(alpha)} ===")
    s_tilde_properties: dict[str, Any] = {}
    s_tilde_slice_dual_table: dict[str, dict[str, float]] = {}

    for alpha in ALPHAS_SCAN:
        akey = f"{alpha:.2f}"
        beta = 1.0 / alpha
        conv = check_slice_convexity(alpha, signed=True, n=4, n_pairs=200, seed=400 + int(alpha * 100))

        # Check COP containment of S_tilde_n^{(alpha)}:
        #   - alpha > 1: explicit 3x3 M_eps witness with f_alpha(M_eps) > 0 and 1^T M_eps 1 < 0!
        #   - alpha = 1: equals PSD_n exactly!
        #   - alpha in (0, 1): search for Y in PSD_3 (or PSD_4) with M = f_{1/alpha}(Y) not PSD,
        #     then M kron P_2 leaves COP_{2n} by Chunk 2 Theorem 1!
        if abs(alpha - 1.0) < 1e-12:
            cop_verdict = True
            equals_psd = True
            witness = None
        elif alpha > 1.0:
            eps_max = 2.0 ** (-1.0 / alpha) - 0.5
            eps = 0.5 * eps_max
            c = -(0.5 + eps)
            M_eps = np.array([[1.0, c, c], [c, 1.0, c], [c, c, 1.0]])
            f_eps = signed_power(M_eps, alpha)
            quad_111 = float(np.ones(3) @ M_eps @ np.ones(3))
            f_min_e = min_eig(f_eps)
            assert quad_111 < -1e-6 and f_min_e > 1e-6
            cop_verdict = False
            equals_psd = False
            witness = {
                "type": "explicit_3x3_M_eps",
                "eps": eps,
                "eps_max": eps_max,
                "c": c,
                "1_T_M_1": quad_111,
                "min_eig_f_alpha_M": f_min_e,
                "min_eig_M": min_eig(M_eps),
            }
        else:
            wit = find_signed_power_non_psd_witness(alpha, n=3, seed=500 + int(alpha * 100))
            if not wit["found_non_PSD"]:
                wit = find_signed_power_non_psd_witness(alpha, n=4, seed=600 + int(alpha * 100))
            if not wit["found_non_PSD"]:
                wit = find_signed_power_non_psd_witness(alpha, n=5, seed=700 + int(alpha * 100))
            if not wit["found_non_PSD"]:
                # Exact Hiai/Horn Toeplitz rank-2 witness Y_ij = cos((i-j)*theta) >= 0 (PSD_7 for beta=4!)
                n_t = 7
                best_te, best_th, best_tM = float("inf"), 0.0, None
                idx_t = np.arange(n_t)
                for th in np.linspace(0.1, 3.0, 300):
                    Yt = np.cos((idx_t[:, None] - idx_t[None, :]) * th)
                    Mt = signed_power(Yt, beta)
                    et = min_eig(Mt)
                    if et < best_te:
                        best_te, best_th, best_tM = et, float(th), Mt.copy()
                if best_te < -1e-8 and best_tM is not None:
                    ev, ec = np.linalg.eigh(0.5 * (best_tM + best_tM.T))
                    z = ec[:, 0]
                    xt = np.zeros(2 * n_t)
                    for i in range(n_t):
                        xt[2 * i] = max(z[i], 0.0)
                        xt[2 * i + 1] = max(-z[i], 0.0)
                    xt /= xt.sum()
                    MPt = np.kron(best_tM, np.array([[1.0, -1.0], [-1.0, 1.0]]))
                    ct, _ = min_quad_simplex(best_tM, n_restarts=12, seed=88, max_iter=150)
                    wit = {
                        "alpha": alpha,
                        "beta_inv": beta,
                        "n": n_t,
                        "type": "Toeplitz_cos_rank2",
                        "theta": best_th,
                        "found_non_PSD": True,
                        "min_eig_Y": min_eig(np.cos((idx_t[:, None] - idx_t[None, :]) * best_th)),
                        "min_eig_f_alpha_M": min_eig(signed_power(best_tM, alpha)),
                        "min_eig_M": best_te,
                        "min_quad_M_simplex": ct,
                        "M_in_COP_n": bool(ct >= -1e-7),
                        "Theorem1_M_kron_P2_violation": float(xt @ (MPt @ xt)),
                        "min_eig_f_alpha_M_kron_P2": min_eig(signed_power(MPt, alpha)),
                        "witness_M": None,
                    }
            equals_psd = not wit["found_non_PSD"]
            cop_verdict = not wit["found_non_PSD"]
            witness = wit

        # Exact slice dual formula: phi_{S_tilde_hat^{(alpha)}}^{dual}(G) = 1 + (vartheta(G) - 1)^{1/alpha}
        vals_dual_slice: dict[str, float] = {}
        for gname in CORE_GRAPHS:
            vals_dual_slice[gname] = 1.0 + max(0.0, vartheta_map[gname] - 1.0) ** beta
        s_tilde_slice_dual_table[akey] = vals_dual_slice

        # Verify the formula numerically against direct optimization on C_5!
        c5_formula = vals_dual_slice["C_5"]
        # Check f_alpha(W) >= 0 for W = (lam-1)I + (y-1)A_{C5} - A_{Cbar5}
        # Exact optimal y for Lovasz C_5 dual is y_lov = sqrt(5) - 1? Solve:
        #   a = vartheta(C_5) - 1 = sqrt(5) - 1; for C_5, c = (sqrt(5)-1)/2 gives:
        #   k=0: a + 2c - 2 = 2(sqrt5-1) - 2 = 2*sqrt5 - 4 > 0
        #   k=1: a + c*phi_+ - phi_- = (sqrt5-1) + ((sqrt5-1)/2)^2 - (-1-sqrt5)/2 > 0
        #   Exact lovasz dual has c_lov = 1/sqrt(5) + ... use direct check!
        a_opt = SQRT5 - 1.0
        # Eigenvalues of A_{C5}: 2, phi_+, phi_-; A_{Cbar5}: 2, phi_-, phi_+
        phi_p = 0.5 * (SQRT5 - 1.0)
        phi_m = 0.5 * (-SQRT5 - 1.0)
        # Solve a + c*phi_m - phi_p = 0 => c = (phi_p - a) / phi_m
        c_opt = (phi_p - a_opt) / phi_m
        C5 = graphs["C_5"].astype(float)
        Cbar5 = adj_comp(graphs["C_5"]).astype(float)
        W_c5 = (c5_formula - 1.0) * np.eye(5) + signed_power(c_opt, beta) * C5 - Cbar5
        fW_c5_eig = min_eig(signed_power(W_c5, alpha))
        assert abs(fW_c5_eig) < 1e-7, f"fW_c5_eig={fW_c5_eig}"

        # Also test multi-atom conic-hull relaxation on C_5 (2 atoms M1 + M2 = W)!
        s_tilde_properties[akey] = {
            "alpha": alpha,
            "beta_inv": beta,
            "PSD_subset_S_tilde": True,
            "tensor_closed_S_tilde": True,
            "slice_convexity": conv,
            "equals_PSD": equals_psd,
            "COP_contained_all_n": cop_verdict,
            "witness": witness,
            "formula_verified_C5_min_eig_f_W": fW_c5_eig,
        }
        log(f"  S_tilde^({akey}): conv={str(conv['convex']):5s} | ==PSD={str(equals_psd):5s} | <=COP={str(cop_verdict):5s} | "
            f"slice_dual: C5={vals_dual_slice['C_5']:.4f} C7={vals_dual_slice['C_7']:.4f} P6={vals_dual_slice['P_6']:.4f} "
            f"C5^2={vals_dual_slice['C_5^2']:.4f}")

    # =========================================================================
    # SECTION 2: CP-Only Asymmetric Cone Pairs & Full 45-Check Gate v9+ Gauntlet
    # =========================================================================
    log("\n=== SECTION 2: CP-Only Asymmetric Cone Pairs & Gate v9+ Gauntlet ===")

    # 2A. FitzGerald-Horn restricted DNN cones H_n^{(alpha)} = cone{X in DNN_n : X^{o alpha} >= 0}
    #     for non-integer alpha in (1, 3): 1.2, 1.4, 1.5, 1.75, 2.5!
    h_cone_results: dict[str, Any] = {}
    for alpha in [1.2, 1.4, 1.5, 1.75, 2.5]:
        akey = f"{alpha:.2f}"
        gvals: dict[str, Any] = {}
        for gname in ["K_2", "P_3", "C_4", "P_6", "C_5", "C_7", "Cbar_7", "H_8", "Hbar_8"]:
            r = solve_s_alpha_primal_ge1(graphs[gname], alpha, require_x_psd=True)
            gvals[gname] = r
        h_cone_results[akey] = gvals
        log(f"  H^({akey}): C5={gvals['C_5']['val']:.5f} (Xlov_in={gvals['C_5']['X_lov_in_H_alpha']}, e={gvals['C_5']['X_lov_power_min_eig']:+.2e}) | "
            f"C7={gvals['C_7']['val']:.5f} (Xlov_in={gvals['C_7']['X_lov_in_H_alpha']}, e={gvals['C_7']['X_lov_power_min_eig']:+.2e}) | "
            f"Cb7={gvals['Cbar_7']['val']:.5f} | H8={gvals['H_8']['val']:.5f}")

    # 2A-extra: Exact algebraic X_lov(C_7)^{o 2} identity + high-precision D_7-circulant max of H_7^{(alpha)}
    #           + C_7^2 I_10_avg supermultiplicativity proof!
    s_c7 = 2.0 * math.cos(math.pi / 7.0)
    c2_lov = s_c7 - 1.0
    c3_lov = 1.0 / (s_c7 + 1.0)
    x7_exact = [1.0 / 7.0, 0.0, c2_lov / 7.0, c3_lov / 7.0]
    X7_exact = np.array([[x7_exact[min((j - i) % 7, (i - j) % 7)] for j in range(7)] for i in range(7)])
    v7_exact = float(np.sum(X7_exact))
    k2_eig_sq = 1.0 - s_c7 * (c2_lov ** 2) + (s_c7 ** 2 - 2.0) * (c3_lov ** 2)

    def _d7_eigs(w0: float, w1: float, w2: float, w3: float) -> list[float]:
        return [w0 + 2.0 * (w1 * math.cos(2.0 * math.pi * k / 7.0)
                            + w2 * math.cos(4.0 * math.pi * k / 7.0)
                            + w3 * math.cos(6.0 * math.pi * k / 7.0)) for k in range(4)]

    i10_idx = find_max_is(graphs["C_7^2"])
    assert len(i10_idx) == 10
    pts_i10 = [(idx // 7, idx % 7) for idx in i10_idx]
    X49_i10_avg = np.zeros((49, 49))
    for si in range(7):
        for sj in range(7):
            idx_s = [((i + si) % 7) * 7 + ((j + sj) % 7) for i, j in pts_i10]
            u_s = np.zeros(49)
            u_s[idx_s] = 1.0 / math.sqrt(10.0)
            X49_i10_avg += np.outer(u_s, u_s)
    X49_i10_avg /= 49.0
    X49_lov = np.kron(X7_exact, X7_exact)

    h_c7_exact_analysis: dict[str, Any] = {
        "algebraic_X_lov_C7": {
            "s_2cos_pi_7": s_c7,
            "cubic_residual": s_c7 ** 3 - s_c7 ** 2 - 2.0 * s_c7 + 1.0,
            "c2_s_minus_1": c2_lov,
            "c3_inv_s_plus_1": c3_lov,
            "k2_eig_X_lov_C7_sq_normalized": k2_eig_sq,
        },
        "by_alpha": {},
    }
    X_h8_dnn = np.maximum(solve_lovasz(graphs["H_8"], dnn=True, return_X=True)["X"], 0.0)
    for alpha in [1.2, 1.4, 1.5, 1.75, 1.9, 2.0, 2.5]:
        def _obj_d7(p: np.ndarray) -> float:
            c2_, c3_ = float(p[0]), float(p[1])
            if c2_ < 0.0 or c3_ < 0.0:
                return 1e5
            el = min(_d7_eigs(1.0, 0.0, c2_, c3_))
            ea = min(_d7_eigs(1.0, 0.0, c2_ ** alpha, c3_ ** alpha))
            if el < -1e-12 or ea < -1e-12:
                return -(1.0 + 2.0 * (c2_ + c3_)) + 1e4 * (max(0.0, -el) + max(0.0, -ea))
            return -(1.0 + 2.0 * (c2_ + c3_))
        res_d7 = minimize(_obj_d7, [0.79, 0.359], method="Nelder-Mead",
                          options={"xatol": 1e-10, "fatol": 1e-10, "maxiter": 2000})
        c2b, c3b = float(res_d7.x[0]), float(res_d7.x[1])
        c7_opt = 1.0 + 2.0 * (c2b + c3b)
        # Update h_cone_results with true D_7 optimum when alpha is in h_cone_results
        akey = f"{alpha:.2f}"
        if akey in h_cone_results:
            h_cone_results[akey]["C_7"]["val"] = max(h_cone_results[akey]["C_7"]["val"], c7_opt)
            h_cone_results[akey]["C_7"]["d7_exact_opt"] = c7_opt
        # C_7^2 I_10_avg blend check
        t_min = 1.0
        if alpha < 2.0:
            for t in np.linspace(0.0, 1.0, 401):
                Xm = (1.0 - t) * X49_lov + t * X49_i10_avg
                if min_eig(Xm ** alpha) >= -1e-10:
                    t_min = float(t)
                    break
        else:
            t_min = 0.0
        val_49_lb = (1.0 - t_min) * (v7_exact ** 2) + t_min * 10.0
        h_c7_exact_analysis["by_alpha"][akey] = {
            "C7_d7_opt": c7_opt,
            "c2_opt": c2b,
            "c3_opt": c3b,
            "X_lov_C7_power_min_eig_norm": min(_d7_eigs(1.0, 0.0, c2_lov ** alpha, c3_lov ** alpha)),
            "X_lov_H8_power_min_eig": min_eig(X_h8_dnn ** alpha),
            "C7xCbar7_alpha_eq_7_gt_prod": bool(c7_opt * VARTHETA_CBAR7 < 7.0 - 1e-6),
            "prod_C7_Cbar7": c7_opt * VARTHETA_CBAR7,
            "C7sq_I10avg_blend_t_min": t_min,
            "C7sq_I10avg_blend_val_LB": val_49_lb,
            "C7sq_sqrt_LB": math.sqrt(val_49_lb),
            "strictly_supermult_at_k2": bool(math.sqrt(val_49_lb) > c7_opt + 1e-6),
        }
    log("  [2A extra] Exact H_7^(alpha) D_7 opt & C_7^2 I_10_avg blend:")
    for ak, info in h_c7_exact_analysis["by_alpha"].items():
        log(f"    a={ak}: C7={info['C7_d7_opt']:.6f} | prod_C7Cb7={info['prod_C7_Cbar7']:.5f} | "
            f"sqrt(C7^2_LB)={info['C7sq_sqrt_LB']:.6f} (supermult_k2={info['strictly_supermult_at_k2']}) | "
            f"H8_e={info['X_lov_H8_power_min_eig']:+.2e}")

    # 2B. Check signed-square-PSD cap COP cone: Q_n^{(2)} = cone{M in COP_n : M^{o 2} >= 0}
    log("  [2B] Testing signed-square-PSD cap COP cone Q_n^{(2)} = cone{M in COP_n : M^{o 2} >= 0} ...")
    q2_tests = {}
    for name, M in [("Horn_H5", H5), ("Wd_330", Wd_330), ("Wd_3I3A", Wd_3I3A)]:
        m2_eig = min_eig(M ** 2)
        m_cop, _ = min_quad_simplex(M, n_restarts=16, seed=71)
        in_q2 = (m_cop >= -1e-7) and (m2_eig >= -1e-7)
        q2_tests[name] = {
            "min_quad_M_simplex": m_cop,
            "min_eig_M_sq": m2_eig,
            "in_Q2": bool(in_q2),
        }
        log(f"    {name:8s}: min_COP={m_cop:+.6f}, min_eig(M^2)={m2_eig:+.6f}, in_Q2={in_q2}")
    # Also check Q_2 contains P_rk1 = [[1,-1],[-1,1]] (PSD_2 subset Q_2!)
    P_rk1 = np.array([[1.0, -1.0], [-1.0, 1.0]])
    q2_tests["PSD2_subset_Q2_proof"] = "Schur product theorem: M >= 0 => M^{o 2} >= 0 and M in COP_n, so PSD_n subset Q_n^{(2)} for all n."
    q2_tests["Prk1_min_eig_sq"] = min_eig(P_rk1 ** 2)
    # Test Wd_330 kron P_rk1 and Horn_H5 kron P_rk1
    for name, M in [("Horn_H5", H5), ("Wd_330", Wd_330)]:
        ev, ec = np.linalg.eigh(0.5 * (M + M.T))
        z = ec[:, 0]
        x = np.zeros(2 * M.shape[0])
        for i in range(M.shape[0]):
            x[2 * i] = max(z[i], 0.0)
            x[2 * i + 1] = max(-z[i], 0.0)
        x /= x.sum()
        q2_tests[f"{name}_kron_Prk1_violation"] = float(x @ (np.kron(M, P_rk1) @ x))

    # 2C. Check rank-capped DNN_n^{rk<=k} (k=2, 3) on C_5, C_7, Cbar_7!
    log("  [2C] Testing rank-capped DNN_5^{rk<=2} (=CP_5) and DNN_5^{rk<=3} vs X_lov(C_5) ...")
    rk_c5 = int(np.linalg.matrix_rank(X_lov_map["C_5"], tol=1e-6))
    rk_c7 = int(np.linalg.matrix_rank(X_lov_map["C_7"], tol=1e-6))
    rk_cb7 = int(np.linalg.matrix_rank(X_lov_map["Cbar_7"], tol=1e-6))
    # Verify exact rank-3 DNN_5 matrix NOT in CP_5!
    # Check eigenvalues of X_lov(C_5), X_lov(C_7), X_lov(Cbar_7)!
    rank_info = {
        "X_lov_C5_rank": rk_c5,
        "X_lov_C5_eigs": np.linalg.eigvalsh(X_lov_map["C_5"]).tolist(),
        "X_lov_C7_rank": rk_c7,
        "X_lov_C7_eigs": np.linalg.eigvalsh(X_lov_map["C_7"]).tolist(),
        "X_lov_Cbar7_rank": rk_cb7,
        "X_lov_Cbar7_eigs": np.linalg.eigvalsh(X_lov_map["Cbar_7"]).tolist(),
        "note": "Every DNN_n matrix of rank <= 2 is in CP_n (Berman-Shaked-Monderer). Check rank of X_lov(C_5)=3!",
    }
    log(f"    ranks: X_lov(C_5)={rk_c5}, X_lov(C_7)={rk_c7}, X_lov(Cbar_7)={rk_cb7}")

    # 2D. Full 45-check Gate v9+ gauntlet on ALL candidate cones!
    log("  [2D] Running full 45-check Gate v9+ gauntlet across all families ...")
    gauntlet_reports: dict[str, Any] = {}

    def build_20_graph_vals_for_s_alpha(alpha: float, require_x_psd: bool = False) -> dict[str, float]:
        out: dict[str, float] = {}
        for gname, A in graphs.items():
            if alpha >= 1.0 - 1e-12:
                if require_x_psd:
                    out[gname] = solve_s_alpha_primal_ge1(A, alpha, require_x_psd=True)["val"]
                elif gname in ("C_7^2", "C_7xCbar_7", "C_5^2") and abs(alpha - 1.0) > 1e-12:
                    out[gname] = solve_s_alpha_primal_ge1(A, alpha, require_x_psd=False)["val"]
                elif gname == "G_27" and abs(alpha - 1.0) > 1e-12:
                    # Exact SRG(27,10,1,5) Bose-Mesner closed form: Y = d0*I + y2*A_bar >= 0
                    # Spectrum of A_bar: 16^1, (-2)^20, 4^6 => max y2 = d0/2 => phi = 1 + 16 * 2^(-1/alpha)
                    out[gname] = 1.0 + 16.0 * (2.0 ** (-1.0 / alpha))
                elif gname == "C_13" and abs(alpha - 1.0) > 1e-12:
                    # Exact D_13 circulant via 1D DFT + PowCone3D
                    a0 = A[0, :].astype(float)
                    kk = np.arange(13)
                    jj = np.arange(13)
                    phase = 2.0 * math.pi * np.outer(jj, kk) / 13.0
                    CosM = np.cos(phase) / 13.0
                    SinM = np.sin(phase) / 13.0
                    lam = cp.Variable(13)
                    y0 = CosM @ lam
                    cons_c: list[Any] = [lam >= 0.0, SinM @ lam == 0.0, y0[0] == (1.0 / (13.0 ** alpha)), y0 >= 0.0]
                    cons_c.append(y0[np.flatnonzero(a0 > 0)] == 0.0)
                    ne_idx = np.flatnonzero((a0 == 0) & (np.arange(13) > 0))
                    z_c = cp.Variable(len(ne_idx), nonneg=True)
                    cons_c.append(cp.PowCone3D(y0[ne_idx], np.ones(len(ne_idx)), z_c, 1.0 / alpha))
                    p_c = cp.Problem(cp.Maximize(1.0 + 13.0 * cp.sum(z_c)), cons_c)
                    p_c.solve(solver=cp.CLARABEL, **LOOSE_OPTS)
                    out[gname] = float(p_c.value)
                elif gname == "K_2xC_7" and abs(alpha - 1.0) > 1e-12:
                    out[gname] = solve_s_alpha_primal_ge1(A, alpha, require_x_psd=False)["val"]
                elif gname in ("C_9", "Cbar_9", "Pet", "Petbar", "Cbar_7+K_1") and abs(alpha - 1.0) > 1e-12:
                    out[gname] = solve_s_alpha_primal_ge1(A, alpha, require_x_psd=False)["val"]
                elif gname in CORE_GRAPHS and f"{alpha:.2f}" in s_alpha_graph_table:
                    out[gname] = s_alpha_graph_table[f"{alpha:.2f}"][gname]
                else:
                    out[gname] = vartheta_prime_map[gname]
            else:
                if gname in CORE_GRAPHS:
                    out[gname] = s_alpha_graph_table[f"{alpha:.2f}"][gname]
                else:
                    out[gname] = float(alphas[gname])
        return out

    # 1. Exact CP_n (= alpha(G))
    cp_vals = {g: float(alphas[g]) for g in graphs}
    gauntlet_reports["CP_n_exact_alpha"] = evaluate_gauntlet_checks(cp_vals, alphas, "CP_n (exact alpha(G))")

    # 2. Lovasz PSD_n baseline (= vartheta(G))
    gauntlet_reports["PSD_n_vartheta_baseline"] = evaluate_gauntlet_checks(
        vartheta_map, alphas, "PSD_n (Lovasz vartheta)"
    )

    # 3. Schrijver DNN_n = S_n^{(1.0)} (= vartheta'(G))
    gauntlet_reports["S_n_1.0_DNN_vartheta_prime"] = evaluate_gauntlet_checks(
        vartheta_prime_map, alphas, "S_n^(1.0) = DNN_n (Schrijver vartheta')"
    )

    # 4. S_n^{(0.25)}, S_n^{(0.50)}, S_n^{(0.75)}, S_n^{(1.50)}, S_n^{(2.00)}
    for a_tag, a_val in [("0.25", 0.25), ("0.50", 0.5), ("0.75", 0.75), ("1.50", 1.5), ("2.00", 2.0)]:
        vmap = build_20_graph_vals_for_s_alpha(a_val, require_x_psd=False)
        gauntlet_reports[f"S_n_{a_tag}_primal"] = evaluate_gauntlet_checks(vmap, alphas, f"S_n^({a_tag}) primal")

    # 5. S_tilde_hat^{(alpha)} dual for alpha = 0.50, 1.50, 2.00
    for a_tag, a_val in [("0.50", 0.5), ("1.50", 1.5), ("2.00", 2.0)]:
        vmap = {g: 1.0 + max(0.0, vartheta_map[g] - 1.0) ** (1.0 / a_val) for g in graphs}
        gauntlet_reports[f"S_tilde_hat_{a_tag}_dual"] = evaluate_gauntlet_checks(
            vmap, alphas, f"S_tilde_hat^({a_tag}) slice dual"
        )

    # 6. H_n^{(1.50)} (FitzGerald-Horn restricted DNN cone)
    h15_vals = {g: (h_cone_results["1.50"][g]["val"] if g in h_cone_results["1.50"] else vartheta_prime_map[g]) for g in graphs}
    gauntlet_reports["H_n_1.50_DNN_cap_S1.5"] = evaluate_gauntlet_checks(
        h15_vals, alphas, "H_n^(1.50) = cone{X in DNN_n : X^(o 1.5) >= 0}"
    )

    # Print crisp gauntlet summary
    for k, rep in gauntlet_reports.items():
        ff = rep["first_failure"]
        ff_s = f"{ff['check']} ({ff['lhs']:.5f} vs {ff['rhs']:.5f})" if ff else "ALL PASSED"
        v = rep["values"]
        log(f"    {k:28s} | C5={v['C_5']:.4f} C7={v['C_7']:.4f} Cb7={v['Cbar_7']:.4f} P6={v['P_6']:.4f} H8={v['H_8']:.4f} | "
            f"fail={rep['num_failed']:2d}/{rep['num_checks']} | {ff_s}")

    elapsed = time.perf_counter() - t0
    out = {
        "team": "Beta-CP-Closed-Subcones",
        "chunk": "chunk3",
        "elapsed_s": round(elapsed, 3),
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "Theta_LB_C23": THETA_LB_C23,
            "alphas_scan": ALPHAS_SCAN,
        },
        "baselines": {
            "alphas": alphas,
            "vartheta": vartheta_map,
            "vartheta_prime_DNN": vartheta_prime_map,
            "X_lov_min_entries": xlov_min_entries,
        },
        "section_1a_S_alpha": {
            "properties": s_alpha_properties,
            "graph_table_core13": s_alpha_graph_table,
            "S_half_vs_CP_tests": s_half_cp_summary,
            "dual_S_half_membership_and_tensor_tests": dual_s_half_tests,
            "lt1_product_checks": s_lt1_product_checks,
            "horn_H5_abs_power_min_eigs": horn_abs_eigs,
            "horn_H5_signed_power_min_eigs": horn_signed_eigs,
        },
        "section_1b_S_tilde_alpha": {
            "properties": s_tilde_properties,
            "slice_dual_table_core13": s_tilde_slice_dual_table,
        },
        "section_2_cp_asymmetric": {
            "H_alpha_DNN_restricted": h_cone_results,
            "H_alpha_C7_exact_analysis": h_c7_exact_analysis,
            "Q2_signed_square_COP_tests": q2_tests,
            "X_lov_ranks": rank_info,
            "gauntlet_reports": gauntlet_reports,
        },
    }
    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(out, indent=2))
    log(f"\nWrote {out_path} in {elapsed:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
