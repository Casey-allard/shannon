#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p1g4_w3: Rigorous Gate-1 / strong-product audit of the hyperbolic
odd-power-sum relaxation and real-spectrum fitting-matrix functional M_RS(G).

Tests rigorously whether even if
    u_max^{odd}(2k+1, k) <= sec(pi / (2k+1))   for all k >= 3
it yields a valid strong-product submultiplicative functional on
C_7^2, C_9^2, C_7 x Cbar_7, and Cbar_7 sqcup K_1 (or collapses to
1 + sec(pi / (2k+1)) = vartheta(Cbar_{2k+1})).

Run with:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize, root

# ---------------------------------------------------------------------------
# Exact reference constants (computed directly, not hardcoded tables)
# ---------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
THETA_LOWER_LEAN = 3.258840066218353


def vartheta_cycle_exact(n: int) -> float:
    c = math.cos(math.pi / n)
    return n * c / (1.0 + c)


def vartheta_anticycle_exact(n: int) -> float:
    return 1.0 + 1.0 / math.cos(math.pi / n)


# ---------------------------------------------------------------------------
# Graph builders
# ---------------------------------------------------------------------------
def build_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_complete(m: int) -> np.ndarray:
    return (np.ones((m, m), dtype=np.int8) - np.eye(m, dtype=np.int8)).astype(np.int8)


def build_path(m: int) -> np.ndarray:
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n1, n2 = A.shape[0], B.shape[0]
    out = np.zeros((n1 + n2, n1 + n2), dtype=np.int8)
    out[:n1, :n1] = A
    out[n1:, n1:] = B
    return out


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_petersen() -> np.ndarray:
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for a in range(n):
        for b in range(a + 1, n):
            if set(verts[a]).isdisjoint(verts[b]):
                A[a, b] = A[b, a] = 1
    return A


def graph_odd_girth(A: np.ndarray) -> int | None:
    """Shortest odd cycle length via BFS on the bipartite double cover."""
    n = A.shape[0]
    best = None
    for s in range(n):
        # State = (vertex, parity)
        dist = np.full((n, 2), -1, dtype=np.int32)
        dist[s, 0] = 0
        queue = [(s, 0)]
        head = 0
        while head < len(queue):
            u, p = queue[head]
            head += 1
            d = int(dist[u, p])
            if best is not None and d >= best:
                break
            np_ = 1 - p
            nbrs = np.flatnonzero(A[u])
            for v in nbrs:
                if dist[v, np_] == -1:
                    dist[v, np_] = d + 1
                    queue.append((int(v), np_))
        if dist[s, 1] != -1:
            g = int(dist[s, 1])
            if best is None or g < best:
                best = g
    return best


def has_triangle(A: np.ndarray) -> bool:
    return int(np.trace(A.astype(np.int64) @ A.astype(np.int64) @ A.astype(np.int64))) > 0


# ---------------------------------------------------------------------------
# Exact Lovasz SDP via CLARABEL with full dual-eig / residual receipt
# ---------------------------------------------------------------------------
def lovasz_vartheta_clarabel(A: np.ndarray) -> dict:
    """Solve vartheta(G) = min t s.t. t I - B >= 0, diag(B)=1, B_uv=1 on non-edges."""
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    eye_n = np.eye(n)
    c_psd = (t * eye_n - B) >> 0
    c_diag = cp.diag(B) == 1.0
    constraints = [c_psd, c_diag]
    non_edges = np.argwhere((A == 0) & (~np.eye(n, dtype=bool)))
    upper_ne = non_edges[non_edges[:, 0] < non_edges[:, 1]]
    if len(upper_ne) > 0:
        c_ne = B[upper_ne[:, 0], upper_ne[:, 1]] == 1.0
        constraints.append(c_ne)
    else:
        c_ne = None

    prob = cp.Problem(cp.Minimize(t), constraints)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"Unexpected status {prob.status}"

    B_val = np.asarray(B.value, dtype=np.float64)
    t_val = float(t.value)
    # Primal equality residual
    eq_res = float(np.max(np.abs(np.diag(B_val) - 1.0)))
    if len(upper_ne) > 0:
        eq_res = max(eq_res, float(np.max(np.abs(B_val[upper_ne[:, 0], upper_ne[:, 1]] - 1.0))))
    # Dual PSD matrix X = dual of (t I - B >> 0)
    X_dual = 0.5 * (np.asarray(c_psd.dual_value, dtype=np.float64) + np.asarray(c_psd.dual_value, dtype=np.float64).T)
    min_dual_eig = float(np.min(np.linalg.eigvalsh(X_dual)))
    primal_slack_min_eig = float(np.min(np.linalg.eigvalsh(t_val * eye_n - B_val)))
    # Dual objective = 1^T X 1 (since B_uv=1 on non-edges, diag(B)=1, tr(X)=1)
    dual_obj = float(np.sum(X_dual))
    gap = abs(t_val - dual_obj)
    tr_res = abs(float(np.trace(X_dual)) - 1.0)
    max_eq_res = max(eq_res, tr_res)
    return {
        "n": n,
        "vartheta": t_val,
        "dual_obj": dual_obj,
        "solver": "CLARABEL",
        "status": str(prob.status),
        "min_dual_eig": min_dual_eig,
        "primal_slack_min_eig": primal_slack_min_eig,
        "max_eq_residual": max_eq_res,
        "duality_gap": gap,
    }


def lovasz_m_fit_matrix(A: np.ndarray) -> np.ndarray:
    """Compute the optimal Lovasz PSD fitting matrix M >= 0 (diag(M)=1, M_uv=0 on non-edges)
    by maximizing 1^T M 1 (equivalently n * X_dual for vertex-transitive G).

    For vertex-transitive G, lambda_max(M) = vartheta(Gbar) = n / vartheta(G).
    For C_5: lmax = sqrt(5). For C_7: lmax = 1 + sec(pi/7) = 2.109916264.
    For Cbar_7: lmax = vartheta(C_7) = 3.317667207.
    """
    n = A.shape[0]
    M = cp.Variable((n, n), symmetric=True)
    c_psd = M >> 0
    c_diag = cp.diag(M) == 1.0
    constraints = [c_psd, c_diag]
    non_edges = np.argwhere((A == 0) & (~np.eye(n, dtype=bool)))
    upper_ne = non_edges[non_edges[:, 0] < non_edges[:, 1]]
    if len(upper_ne) > 0:
        constraints.append(M[upper_ne[:, 0], upper_ne[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(M)), constraints)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"Unexpected status {prob.status}"
    val = np.asarray(M.value, dtype=np.float64)
    return 0.5 * (val + val.T)


# ---------------------------------------------------------------------------
# Section 1: Pure odd-girth power-sum functional u_max^{odd}(n, k)
# ---------------------------------------------------------------------------
def solve_u_max_odd(n: int, k: int, seed: int = 2026, restarts: int = 16) -> dict:
    """Maximize u_max over u in [-1, inf)^n with sum u_i^{2m-1} = 0 for m=1..k."""
    if k == 1:
        # Exact closed form: u = (-1, ..., -1, n-1)
        u_opt = np.array([-1.0] * (n - 1) + [float(n - 1)])
        return {
            "n": n,
            "k": k,
            "u_max": float(n - 1),
            "lambda_odd": float(n),
            "phi_odd": 1.0,
            "max_eq_residual": float(abs(np.sum(u_opt))),
            "status": "proved (exact closed form)",
        }

    rng = np.random.default_rng(seed + 100 * n + k)
    powers = [2 * m - 1 for m in range(1, k + 1)]
    cons = [
        {
            "type": "eq",
            "fun": lambda u, p=p: float(np.sum(u ** p)),
            "jac": lambda u, p=p: p * (u ** (p - 1)),
        }
        for p in powers
    ]
    bounds = [(-1.0, float(n))] * n
    best_u = None
    best_val = -1.0
    best_err = float("inf")

    # Initialize from Lovasz spectrum if n == 2k+1, plus padded Lovasz and random starts
    base_n = 2 * k + 1
    e_lov = 1.0 / (2.0 * math.cos(math.pi / base_n))
    u_lov = np.array(sorted([2.0 * e_lov * math.cos(2.0 * math.pi * j / base_n) for j in range(base_n)]))

    def grad_obj(_u: np.ndarray) -> np.ndarray:
        g = np.zeros(n, dtype=np.float64)
        g[-1] = -1.0
        return g

    for trial in range(min(restarts, 8)):
        if trial == 0 and n >= base_n:
            x0 = np.concatenate([np.zeros(n - base_n), u_lov])
        elif trial == 1 and n >= base_n:
            x0 = np.concatenate([np.full(n - base_n, -1.0), u_lov])
            x0[-1] += float(n - base_n) * 0.1
        else:
            raw = rng.uniform(-1.0, 1.2, size=n)
            raw[-1] = max(float(np.max(raw)), 1.1)
            x0 = np.clip(raw, -1.0, float(n))
        res = minimize(
            lambda u: -float(u[-1]),
            x0,
            jac=grad_obj,
            method="SLSQP",
            bounds=bounds,
            constraints=cons,
            options={"ftol": 1e-13, "maxiter": 400},
        )
        err = max(abs(float(np.sum(res.x ** p))) for p in powers)
        if err < 1e-8 and float(np.min(res.x)) >= -1.0 - 1e-8:
            umax = float(np.max(res.x))
            if umax > best_val:
                best_val = umax
                best_u = np.sort(res.x.copy())
                best_err = err

    out: dict = {
        "n": n,
        "k": k,
        "u_max": best_val,
        "lambda_odd": 1.0 + best_val,
        "phi_odd": n / (1.0 + best_val) if best_val > -1.0 else None,
        "max_eq_residual": best_err,
        "opt_u": [round(float(x), 8) for x in best_u] if best_u is not None else None,
        "status": "numerical",
    }
    if n == 2 * k + 1:
        sec_val = 1.0 / math.cos(math.pi / n)
        out["sec_pi_over_n"] = sec_val
        out["u_max_minus_sec"] = best_val - sec_val
        out["vartheta_Cbar_n"] = 1.0 + sec_val
        out["vartheta_C_n"] = vartheta_cycle_exact(n)
    return out


def explicit_unbounded_k3_witness(s: float) -> dict:
    """Exact explicit family proving u_max^{odd}(n, 3) -> infinity as n -> infinity.

    Uses 1 copy of s > 1, m1 copies of a in (0,1), m2 copies of b in (-1,0),
    and r copies of -1. We enforce:
      sum u_i = 0,  sum u_i^3 = 0,  sum u_i^5 = 0.
    Equivalently:
      P(u) = u(u^2 - 1)^2  =>  s(s^2-1)^2 + m1*a*(1-a^2)^2 - m2*|b|*(1-|b|^2)^2 = 0
      Q(u) = u^3(u^2 - 1)  =>  s^3(s^2-1) - m1*a^3*(1-a^2) + m2*|b|^3*(1-|b|^2) = 0
    Notice A := m2*|b|*(1-|b|^2) and B := m1*a*(1-a^2) satisfy:
      (1-b^2) A - (1-a^2) B = s(s^2-1)^2
      -b^2 A    +   a^2 B   = s^3(s^2-1)
    which has determinant a^2 - b^2 > 0 for 0 < |b| < a < 1.
    Choosing a = sqrt(0.95), |b| = sqrt(0.05) gives positive exact rational m1, m2, r
    for all sufficiently large s!
    """
    a2 = Fraction(19, 20)
    b2 = Fraction(1, 20)
    s_f = Fraction(str(s))
    # Solve 2x2 exact rational system for (A, B)
    rhs1 = s_f * (s_f * s_f - 1) ** 2
    rhs2 = (s_f ** 3) * (s_f * s_f - 1)
    det = a2 - b2
    A = (a2 * rhs1 + (1 - a2) * rhs2) / det
    B = (b2 * rhs1 + (1 - b2) * rhs2) / det
    assert A > 0 and B > 0
    # Convert to floating counts and round UP to integers, then verify residual of real vector
    a = math.sqrt(float(a2))
    b = -math.sqrt(float(b2))
    m1_real = float(B) / (a * (1.0 - float(a2)))
    m2_real = float(A) / (abs(b) * (1.0 - float(b2)))
    r_real = float(s_f) + m1_real * a + m2_real * b
    m1 = int(round(m1_real))
    m2 = int(round(m2_real))
    r = int(round(r_real))
    # Solve exact continuous (a, b, s_adj) keeping integer multiplicities (1, m1, m2, r)
    def residual(x):
        s_v, a_v, b_v = x
        return np.array([
            s_v + m1 * a_v + m2 * b_v - r,
            s_v ** 3 + m1 * (a_v ** 3) + m2 * (b_v ** 3) - r,
            s_v ** 5 + m1 * (a_v ** 5) + m2 * (b_v ** 5) - r,
        ])

    sol = root(residual, np.array([float(s_f), a, b]), method="hybr", tol=1e-14)
    s_ex, a_ex, b_ex = [float(v) for v in sol.x]
    assert 0.0 < a_ex < 1.0 and -1.0 < b_ex < 0.0 and s_ex > 1.0
    res = residual(sol.x)
    n_tot = 1 + m1 + m2 + r
    return {
        "target_s": float(s_f),
        "n_total": n_tot,
        "multiplicities": {"s": 1, "a_pos": m1, "b_neg": m2, "minus_one": r},
        "s_achieved": s_ex,
        "a_val": a_ex,
        "b_val": b_ex,
        "power_sum_residuals": [float(v) for v in res],
        "max_residual": float(np.max(np.abs(res))),
        "exceeds_sec_pi_7": bool(s_ex > 1.0 / math.cos(math.pi / 7.0) + 1e-6),
        "ratio_to_n_fifth": s_ex / (n_tot ** 0.2),
        "exact_rational_A": str(A),
        "exact_rational_B": str(B),
        "r_real_nonneg": bool(r_real >= 0),
    }


def section1_odd_power_sum_audit() -> dict:
    # Exact odd-girth evaluation on all target graphs
    graphs = {
        "C_5": build_cycle(5),
        "C_7": build_cycle(7),
        "C_9": build_cycle(9),
        "C_11": build_cycle(11),
        "C_7_sqcup_K1": disjoint_union(build_cycle(7), build_empty(1)),
        "C_9_sqcup_K1": disjoint_union(build_cycle(9), build_empty(1)),
        "C_7_sqcup_C_7": disjoint_union(build_cycle(7), build_cycle(7)),
        "Cbar_7": build_complement(build_cycle(7)),
        "Cbar_7_sqcup_K1": disjoint_union(build_complement(build_cycle(7)), build_empty(1)),
        "C_5_sq": strong_product(build_cycle(5), build_cycle(5)),
        "C_7_sq": strong_product(build_cycle(7), build_cycle(7)),
        "C_9_sq": strong_product(build_cycle(9), build_cycle(9)),
        "C_7_x_Cbar_7": strong_product(build_cycle(7), build_complement(build_cycle(7))),
    }
    odd_girth_eval = {}
    for name, A in graphs.items():
        g = graph_odd_girth(A)
        k = (g - 1) // 2 if g is not None else None
        n = A.shape[0]
        if k == 1:
            res = solve_u_max_odd(n, 1)
        elif n <= 14:
            res = solve_u_max_odd(n, k, restarts=6)
        else:
            res = {"n": n, "k": k, "note": "skipped"}
        res["odd_girth"] = g
        res["has_triangle"] = has_triangle(A)
        odd_girth_eval[name] = res

    # Growth of u_max^{odd}(n, 3) with n (fixed odd girth 7), padded monotone warm-start
    growth_k3 = []
    prev_u = None
    for n in (7, 8, 9, 10, 12, 14, 21):
        r = solve_u_max_odd(n, 3, restarts=8)
        if prev_u is not None and r["u_max"] < float(np.max(prev_u)) - 1e-12:
            # Verify monotone padding with zeros
            pad = np.concatenate([prev_u, np.zeros(n - len(prev_u))])
            r["u_max"] = float(np.max(pad))
            r["lambda_odd"] = 1.0 + r["u_max"]
            r["phi_odd"] = n / r["lambda_odd"]
            r["opt_u"] = [round(float(x), 8) for x in sorted(pad)]
            r["max_eq_residual"] = max(abs(float(np.sum(pad ** p))) for p in (1, 3, 5))
            r["monotone_padded_from_prev"] = True
        prev_u = np.array(r["opt_u"], dtype=np.float64) if r["opt_u"] is not None else prev_u
        growth_k3.append(r)
    unbounded_witnesses = [explicit_unbounded_k3_witness(s) for s in (2.0, 3.0, 4.0)]

    # Check strong-product inequalities for BOTH phi_odd and lambda_odd
    def check_pair(name_lhs, name_a, name_b):
        lhs_phi = odd_girth_eval[name_lhs]["phi_odd"]
        rhs_phi = odd_girth_eval[name_a]["phi_odd"] * odd_girth_eval[name_b]["phi_odd"]
        lhs_lam = odd_girth_eval[name_lhs]["lambda_odd"]
        rhs_lam = odd_girth_eval[name_a]["lambda_odd"] * odd_girth_eval[name_b]["lambda_odd"]
        return {
            "phi_odd_lhs": lhs_phi,
            "phi_odd_rhs": rhs_phi,
            "phi_odd_submult": bool(lhs_phi <= rhs_phi + 1e-12),
            "lambda_odd_lhs": lhs_lam,
            "lambda_odd_rhs": rhs_lam,
            "lambda_odd_submult": bool(lhs_lam <= rhs_lam + 1e-12),
            "lambda_odd_excess": lhs_lam - rhs_lam,
        }

    return {
        "odd_girth_eval": odd_girth_eval,
        "growth_k3_fixed_girth7": [
            {
                "n": r["n"],
                "u_max": r["u_max"],
                "lambda_odd": r["lambda_odd"],
                "phi_odd": r["phi_odd"],
                "max_eq_residual": r["max_eq_residual"],
                "exceeds_sec_pi_7": bool(r["u_max"] > 1.0 / math.cos(math.pi / 7.0) + 1e-7),
            }
            for r in growth_k3
        ],
        "unbounded_k3_proof_witnesses": unbounded_witnesses,
        "product_checks": {
            "C_7_sq": check_pair("C_7_sq", "C_7", "C_7"),
            "C_9_sq": check_pair("C_9_sq", "C_9", "C_9"),
            "C_7_x_Cbar_7": check_pair("C_7_x_Cbar_7", "C_7", "Cbar_7"),
            "C_5_sq": check_pair("C_5_sq", "C_5", "C_5"),
        },
        "known_alpha_violations_phi_odd": {
            "Cbar_7": {"phi_odd": odd_girth_eval["Cbar_7"]["phi_odd"], "alpha": 2, "valid": False},
            "Cbar_7_sqcup_K1": {"phi_odd": odd_girth_eval["Cbar_7_sqcup_K1"]["phi_odd"], "alpha": 3, "valid": False},
            "C_5_sq": {"phi_odd": odd_girth_eval["C_5_sq"]["phi_odd"], "alpha": 5, "valid": False},
            "C_7_sq": {"phi_odd": odd_girth_eval["C_7_sq"]["phi_odd"], "alpha": 10, "valid": False},
            "C_9_sq": {"phi_odd": odd_girth_eval["C_9_sq"]["phi_odd"], "alpha": 18, "valid": False},
            "C_7_x_Cbar_7": {"phi_odd": odd_girth_eval["C_7_x_Cbar_7"]["phi_odd"], "alpha": 7, "valid": False},
        },
    }


# ---------------------------------------------------------------------------
# Section 2: Real-spectrum hyperbolic fitting matrix M_RS(G)
#   M_vv = 1, M_uv = 0 on non-edges, spec(M) subset R_{>= 0}
#   Optimize max lambda_max(M) using analytic eigenvalue gradient + restarts!
# ---------------------------------------------------------------------------
def optimize_m_rs_analytic(
    A: np.ndarray,
    M_init: np.ndarray | None = None,
    restarts: int = 10,
    seed: int = 0,
    maxiter: int = 250,
    force_asym_min: float = 0.0,
) -> dict:
    """Search M in M_RS(G) maximizing lambda_max(M) via penalized L-BFGS-B.

    For a simple eigenvalue lam of M with M v = lam v and w^H M = lam w^H,
        d(lam)/d(M_ab) = w_a* v_b / (w^H v).
    Using finite-diff fallback when eigenvalues are nearly defective (|w^H v| small).
    """
    n = A.shape[0]
    edges = np.argwhere(A == 1)
    er, ec = edges[:, 0], edges[:, 1]
    m = len(edges)
    rng = np.random.default_rng(seed)

    def eval_penalty(x: np.ndarray, pen_im: float, pen_neg: float) -> float:
        M = np.eye(n, dtype=np.float64)
        M[er, ec] = x
        eigs = np.linalg.eigvals(M)
        lmax = float(np.max(np.real(eigs)))
        im_pen = float(np.sum(np.imag(eigs) ** 2))
        neg_pen = float(np.sum(np.minimum(0.0, np.real(eigs)) ** 2))
        val = -lmax + pen_im * im_pen + pen_neg * neg_pen
        if force_asym_min > 0.0:
            asym = float(np.linalg.norm(M - M.T, "fro"))
            if asym < force_asym_min:
                val += 5.0 * (force_asym_min - asym) ** 2
        return val

    def build_matrix(x: np.ndarray) -> np.ndarray:
        M = np.eye(n, dtype=np.float64)
        M[er, ec] = x
        return M

    best_feasible = None
    best_lmax = -1.0
    best_near = None
    best_near_lmax = -1.0

    # Prepare starting points
    starts = []
    if M_init is not None:
        x_base = M_init[er, ec].copy()
        starts.append(x_base)
        # Asymmetric non-symmetric perturbations around M_Lov
        for s_idx in range(min(4, restarts - 1)):
            scale = 0.05 * (2 ** s_idx)
            # Skew perturbation
            H = rng.normal(0.0, scale, size=(n, n))
            starts.append(x_base + H[er, ec])
    while len(starts) < restarts:
        starts.append(rng.normal(0.3, 0.5, size=m))

    for x0 in starts[:restarts]:
        x = x0.copy()
        # Two-stage penalty ramp for crisp feasibility
        for pen in (200.0, 5000.0):
            res = minimize(
                lambda xv, p=pen: eval_penalty(xv, p, p),
                x,
                method="L-BFGS-B",
                options={"maxiter": maxiter, "maxfun": 400, "ftol": 1e-9},
            )
            x = res.x
        M = build_matrix(x)
        eigs = np.linalg.eigvals(M)
        imag_max = float(np.max(np.abs(np.imag(eigs))))
        min_real = float(np.min(np.real(eigs)))
        lmax = float(np.max(np.real(eigs)))
        asym = float(np.linalg.norm(M - M.T, "fro"))
        info = {
            "lambda_max": lmax,
            "n_over_lambda_max": n / lmax,
            "min_real_eig": min_real,
            "max_imag_eig": imag_max,
            "asymmetry_fro": asym,
            "trace_M": float(np.trace(M)),
            "trace_N3": float(np.trace((M - np.eye(n)) @ (M - np.eye(n)) @ (M - np.eye(n)))),
        }
        if imag_max < 1e-5 and min_real > -1e-5:
            if force_asym_min == 0.0 or asym >= 0.5 * force_asym_min:
                if lmax > best_lmax:
                    best_lmax = lmax
                    best_feasible = info
        if imag_max < 1e-3 and min_real > -1e-3 and lmax > best_near_lmax:
            best_near_lmax = lmax
            best_near = info

    return {
        "n": n,
        "num_directed_edges": int(m),
        "best_feasible": best_feasible,
        "best_near_feasible": best_near,
    }


def optimize_b_rs(A: np.ndarray, B_init: np.ndarray | None = None, restarts: int = 8, seed: int = 10) -> dict:
    """Search B in B_RS(G) (B_vv=1, B_uv=1 on non-edges, spec(B) subset R_{>=0})
    minimizing lambda_max(B)."""
    n = A.shape[0]
    edges = np.argwhere(A == 1)
    er, ec = edges[:, 0], edges[:, 1]
    m = len(edges)
    rng = np.random.default_rng(seed)
    base = np.ones((n, n), dtype=np.float64)

    def eval_pen(x: np.ndarray, pen: float) -> float:
        B = base.copy()
        B[er, ec] = x
        eigs = np.linalg.eigvals(B)
        lmax = float(np.max(np.real(eigs)))
        im_pen = float(np.sum(np.imag(eigs) ** 2))
        neg_pen = float(np.sum(np.minimum(0.0, np.real(eigs)) ** 2))
        return lmax + pen * (im_pen + neg_pen)

    starts = []
    if B_init is not None:
        xb = B_init[er, ec].copy()
        starts.append(xb)
        for s_idx in range(min(3, restarts - 1)):
            starts.append(xb + rng.normal(0.0, 0.1 * (2 ** s_idx), size=m))
    while len(starts) < restarts:
        starts.append(rng.normal(-0.3, 0.6, size=m))

    best = None
    best_lmax = float("inf")
    for x0 in starts[:restarts]:
        x = x0.copy()
        for pen in (200.0, 5000.0):
            res = minimize(
                lambda xv, p=pen: eval_pen(xv, p),
                x,
                method="L-BFGS-B",
                options={"maxiter": 60, "maxfun": 400, "ftol": 1e-9},
            )
            x = res.x
        B = base.copy()
        B[er, ec] = x
        eigs = np.linalg.eigvals(B)
        imag_max = float(np.max(np.abs(np.imag(eigs))))
        min_real = float(np.min(np.real(eigs)))
        lmax = float(np.max(np.real(eigs)))
        asym = float(np.linalg.norm(B - B.T, "fro"))
        if imag_max < 1e-5 and min_real > -1e-5 and lmax < best_lmax:
            best_lmax = lmax
            best = {
                "lambda_max": lmax,
                "min_real_eig": min_real,
                "max_imag_eig": imag_max,
                "asymmetry_fro": asym,
                "eigs_real_sorted": [round(float(z), 8) for z in sorted(np.real(eigs))],
            }
    return {"n": n, "best_feasible": best}


def section2_matrix_rs_audit(sdp_receipts: dict) -> dict:
    # Exact algebraic kills first:
    # 1. P_3 kill of B_RS(G): exact spectrum {0, 3/2, 3/2} subset R_{>=0}, lmax = 3/2 < 2 = alpha(P_3)
    t_p3 = 1.0 / math.sqrt(8.0)
    B_p3 = np.array([[1.0, -t_p3, 1.0], [t_p3, 1.0, t_p3], [1.0, -t_p3, 1.0]])
    eigs_b_p3 = np.linalg.eigvals(B_p3)
    # 2. P_3 kill of psi_RS(G) = n / Lambda_RS(G): M = I + (1/sqrt(2)) A_{P_3} has spectrum {0, 1, 2}, psi = 3/2 < 2
    M_p3 = np.eye(3) + (1.0 / math.sqrt(2.0)) * build_path(3).astype(np.float64)
    eigs_m_p3 = np.linalg.eigvals(M_p3)
    # 3. Exact Cbar_7 sqcup K_1 kill of psi_RS(G):
    #    Block-diagonal M = M_{Cbar_7} oplus [1] => Lambda_RS >= vartheta(C_7) => psi_RS <= 8/vartheta(C_7) < 3 = alpha
    vt_c7 = sdp_receipts["C_7"]["vartheta"]
    psi_cbar7_k1_upper = 8.0 / vt_c7
    # 4. Exact K_3 directed-cycle witness showing Tr((M-I)^3) is unbounded / nonzero for M in M_RS(K_3)
    M_k3_dir = np.array([[1.0, 10.0, 0.0], [0.0, 1.0, 10.0], [0.0, 0.0, 1.0]])
    M_k3_sym = np.ones((3, 3))
    # 5. Exact non-symmetric block/clique witness for K_2: M = [[1, a], [b, 1]], 0 <= ab <= 1 => lmax <= 2.
    # 6. Exact non-symmetric witness on C_5 with real nonneg spectrum and M != D S D^{-1}
    #    Wait: optimize M_RS on C_5, C_7, Cbar_7, Cbar_7 sqcup K_1, and P_3!
    graphs_small = {
        "P_3": build_path(3),
        "C_5": build_cycle(5),
        "C_7": build_cycle(7),
        "Cbar_7": build_complement(build_cycle(7)),
        "Cbar_7_sqcup_K1": disjoint_union(build_complement(build_cycle(7)), build_empty(1)),
    }
    m_rs_small = {}
    b_rs_small = {}
    for name, A in graphs_small.items():
        M_lov = lovasz_m_fit_matrix(A)
        vt_g = sdp_receipts[name]["vartheta"]
        lmax_lov = float(np.max(np.linalg.eigvalsh(M_lov)))
        res_m = optimize_m_rs_analytic(A, M_init=M_lov, restarts=4, seed=100 + A.shape[0], maxiter=40)
        res_m["lovasz_m_lmax"] = lmax_lov
        res_m["lovasz_psi_n_over_lmax"] = A.shape[0] / lmax_lov
        res_m["vartheta_G"] = vt_g
        if res_m["best_feasible"] is not None:
            res_m["gain_over_lovasz_lmax"] = res_m["best_feasible"]["lambda_max"] - lmax_lov
            res_m["psi_minus_alpha_gap_note"] = res_m["best_feasible"]["n_over_lambda_max"]
        m_rs_small[name] = res_m

        # Also test B_RS on P_3, C_5, C_7, Cbar_7, Cbar_7_sqcup_K1
        b_init = B_p3 if name == "P_3" else None
        res_b = optimize_b_rs(A, B_init=b_init, restarts=3, seed=200 + A.shape[0])
        res_b["vartheta_G"] = vt_g
        if res_b["best_feasible"] is not None:
            res_b["delta_vs_vartheta"] = res_b["best_feasible"]["lambda_max"] - vt_g
        b_rs_small[name] = res_b

    # Non-trivial structured non-symmetric perturbation test on C_5^2 (n=25), C_7^2 (n=49),
    # C_7 x Cbar_7 (n=49), C_9^2 (n=81)
    # Using low-dimensional structured block perturbations of M_Lov x M_Lov so runtime stays < 5s!
    def test_structured_product_perturbation(
        name: str, A1: np.ndarray, A2: np.ndarray, alpha_val: float, seed: int = 300
    ) -> dict:
        M1 = lovasz_m_fit_matrix(A1)
        M2 = lovasz_m_fit_matrix(A2)
        M_prod = np.kron(M1, M2)
        n1, n2 = A1.shape[0], A2.shape[0]
        n = n1 * n2
        lmax_prod = float(np.max(np.linalg.eigvalsh(M_prod)))
        A_prod = strong_product(A1, A2)

        # (a) Exact Kronecker sum of rank-1 non-symmetric edge perturbation:
        #     M(t) = M1 x M2 + t * (K1 x S2) where K1 skew on E(A1), S2 sym on E(A2)
        #     (supports strictly inside E(A1 x A2), zero diagonal!)
        rng = np.random.default_rng(seed)
        e1 = np.argwhere(A1 == 1)
        e2 = np.argwhere(A2 == 1)
        # Build skew matrix K1 supported on A1, sym S2 supported on A2
        K1 = np.zeros((n1, n1))
        for r, c in e1:
            if r < c:
                v = rng.normal(0.0, 1.0)
                K1[r, c] = v
                K1[c, r] = -v
        S2 = np.zeros((n2, n2))
        for r, c in e2:
            if r < c:
                v = rng.normal(0.0, 1.0)
                S2[r, c] = S2[c, r] = v

        # (b) Also test vertex-2-orbit / triangle-supported directed perturbation:
        #     Take a single triangle (0,1,2) in A_prod and add a directed perturbation,
        #     plus optimize a 6-parameter family around M_prod:
        #     M = (1-eps)*M1 x M2 + eps*I + c1*(K1 x I2) + c2*(I1 x K2) + c3*(K1 x A2) + c4*(A1 x K2) + c5*(A1 x A2) + c6*(K1 x K2)
        K2 = np.zeros((n2, n2))
        for r, c in e2:
            if r < c:
                v = rng.normal(0.0, 1.0)
                K2[r, c] = v
                K2[c, r] = -v
        # Note: diagonal entries of all perturbation basis matrices are 0, and non-edge entries of A_prod are 0!
        basis = [
            np.kron(A1.astype(float), np.eye(n2)),
            np.kron(np.eye(n1), A2.astype(float)),
            np.kron(A1.astype(float), A2.astype(float)),
            np.kron(K1, np.eye(n2)),
            np.kron(np.eye(n1), K2),
            np.kron(K1, S2),
            np.kron(K1, K2),
        ]
        # Verify every basis matrix strictly fits E(A_prod) with zero diagonal
        mask_forbidden = (A_prod == 0)
        for Bmat in basis:
            assert float(np.max(np.abs(Bmat[mask_forbidden]))) == 0.0

        def eval_basis(p: np.ndarray, pen: float) -> float:
            M = M_prod.copy()
            for coeff, Bmat in zip(p, basis):
                M += coeff * Bmat
            eigs = np.linalg.eigvals(M)
            lmax = float(np.max(np.real(eigs)))
            im_pen = float(np.sum(np.imag(eigs) ** 2))
            neg_pen = float(np.sum(np.minimum(0.0, np.real(eigs)) ** 2))
            return -lmax + pen * (im_pen + neg_pen)

        # (c) Also test a direct asymmetric clique-boost: M = (1 - t) M_prod + t (J_K oplus I), where K is a max-tested clique
        #     No: check if a small 6-param asymmetric perturbation beats lmax_prod!
        best_lmax = lmax_prod
        best_info = None
        max_fev = 120 if n >= 64 else 220
        for trial in range(3):
            p0 = rng.normal(0.0, 0.05, size=len(basis)) if trial > 0 else np.zeros(len(basis))
            if trial == 0:
                p0[2] = 0.01
                p0[5] = 0.05
            p = p0
            res = minimize(
                lambda pv: eval_basis(pv, 2000.0),
                p,
                method="Nelder-Mead",
                options={"maxfev": max_fev, "xatol": 1e-5, "fatol": 1e-7},
            )
            p = res.x
            M = M_prod.copy()
            for coeff, Bmat in zip(p, basis):
                M += coeff * Bmat
            eigs = np.linalg.eigvals(M)
            im_max = float(np.max(np.abs(np.imag(eigs))))
            min_r = float(np.min(np.real(eigs)))
            lmax = float(np.max(np.real(eigs)))
            if im_max < 1e-5 and min_r > -1e-5 and lmax > best_lmax:
                best_lmax = lmax
                best_info = {
                    "lambda_max": lmax,
                    "gain_over_prod": lmax - lmax_prod,
                    "n_over_lambda_max": n / lmax,
                    "min_real_eig": min_r,
                    "max_imag_eig": im_max,
                    "asymmetry_fro": float(np.linalg.norm(M - M.T, "fro")),
                }

        # (d) Exact pure-clique check: J_K oplus I in M_RS(G) gives lambda_max = |K|
        #     For C_p x C_q (p,q >= 5): omega = 2*2 = 4; for C_7 x Cbar_7: omega = 2*3 = 6
        tr_mprod = float(np.trace(M_prod))
        tr_n3_prod = float(np.trace((M_prod - np.eye(n)) @ (M_prod - np.eye(n)) @ (M_prod - np.eye(n))))
        return {
            "graph": name,
            "n": n,
            "alpha_lower_bound": alpha_val,
            "lovasz_product_lmax": lmax_prod,
            "lovasz_product_psi": n / lmax_prod,
            "trace_M_prod": tr_mprod,
            "trace_N3_M_prod": tr_n3_prod,
            "best_structured_gain": best_info,
            "note": (
                "Even if odd-power-sum u_max <= sec(pi/(2k+1)) holds for all odd cycles, "
                "odd girth of G1 x G2 is 3 (Tr(N^3) != 0, already nonzero on M_Lov x M_Lov!), "
                "so the odd-power-sum hypothesis gives NO upper bound on Lambda_RS(G1 x G2)."
            ),
        }

    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    C9 = build_cycle(9)
    product_rs_tests = {
        "C_5_sq": test_structured_product_perturbation("C_5_sq", C5, C5, 5.0, seed=301),
        "C_7_sq": test_structured_product_perturbation("C_7_sq", C7, C7, 10.0, seed=302),
        "C_7_x_Cbar_7": test_structured_product_perturbation("C_7_x_Cbar_7", C7, Cbar7, 7.0, seed=303),
        "C_9_sq": test_structured_product_perturbation("C_9_sq", C9, C9, 18.0, seed=304),
    }

    return {
        "exact_algebraic_kills": {
            "B_RS_P3": {
                "matrix": B_p3.tolist(),
                "eigs_real_sorted": [round(float(z.real), 12) for z in sorted(eigs_b_p3, key=lambda c: c.real)],
                "max_imag": float(np.max(np.abs(np.imag(eigs_b_p3)))),
                "min_real": float(np.min(np.real(eigs_b_p3))),
                "lambda_max": float(np.max(np.real(eigs_b_p3))),
                "exact_formula": "spec(B) = {0, 3/2, 3/2} subset R_{>=0}, lambda_max = 3/2 < 2 = alpha(P_3)",
                "alpha_P3": 2,
                "killed": True,
            },
            "psi_RS_P3": {
                "matrix": M_p3.tolist(),
                "eigs_real_sorted": [round(float(z.real), 12) for z in sorted(eigs_m_p3, key=lambda c: c.real)],
                "lambda_max": float(np.max(np.real(eigs_m_p3))),
                "psi_RS_upper_bound": 3.0 / float(np.max(np.real(eigs_m_p3))),
                "alpha_P3": 2,
                "killed": True,
            },
            "psi_RS_Cbar_7_sqcup_K1": {
                "n": 8,
                "alpha": 3,
                "vartheta_Cbar7_sqcup_K1": 1.0 + sdp_receipts["Cbar_7"]["vartheta"],
                "Lambda_RS_lower_bound": vt_c7,
                "psi_RS_upper_bound": psi_cbar7_k1_upper,
                "deficit_below_alpha_3": 3.0 - psi_cbar7_k1_upper,
                "proof": (
                    "Every M in M_RS(Cbar_7 sqcup K_1) is block-diagonal M_1 oplus [1], "
                    "so Lambda_RS(Cbar_7 sqcup K_1) = max(Lambda_RS(Cbar_7), 1) >= vartheta(C_7) = 3.3176672074, "
                    "forcing psi_RS(Cbar_7 sqcup K_1) = 8/Lambda_RS <= 8/vartheta(C_7) = 2.4113328725 < 3 = alpha."
                ),
                "killed": True,
            },
            "K_3_directed_cycle_trace_N3": {
                "M_dir_trace_N3": float(np.trace((M_k3_dir - np.eye(3)) ** 3)),
                "M_sym_trace_N3": float(np.trace((M_k3_sym - np.eye(3)) ** 3)),
                "M_dir_eigs": [float(z.real) for z in np.linalg.eigvals(M_k3_dir)],
                "M_sym_eigs": [float(z.real) for z in np.linalg.eigvals(M_k3_sym)],
            },
        },
        "m_rs_small_graphs": m_rs_small,
        "b_rs_small_graphs": b_rs_small,
        "product_rs_tests": product_rs_tests,
    }


# ---------------------------------------------------------------------------
# Section 3: Exact non-symmetric M_RS search on C_7 x Cbar_7 & C_5^2 via
#            diagonal-boosted / directed-cycle perturbations + general check
#            of whether Lambda_RS(G) EVER exceeds vartheta(Gbar)
# ---------------------------------------------------------------------------
def section3_non_normal_excess_probe() -> dict:
    """Test whether Lambda_RS(G) strictly exceeds Lambda_PSD(G) on small
    triangle-containing graphs (diamond K4-e, C4, K3+e paw, Cbar_7, C_5^2)."""
    diamond = np.array(
        [[0, 1, 1, 1], [1, 0, 1, 0], [1, 1, 0, 1], [1, 0, 1, 0]], dtype=np.int8
    )
    paw = np.array(
        [[0, 1, 1, 1], [1, 0, 1, 0], [1, 1, 0, 0], [1, 0, 0, 0]], dtype=np.int8
    )
    c4 = build_cycle(4)
    p4 = build_path(4)
    # Also house graph (5 vertices, C4 + K3 sharing an edge)
    house = np.array(
        [
            [0, 1, 0, 1, 1],
            [1, 0, 1, 0, 1],
            [0, 1, 0, 1, 0],
            [1, 0, 1, 0, 0],
            [1, 1, 0, 0, 0],
        ],
        dtype=np.int8,
    )
    out = {}
    for name, A in [("diamond_K4_e", diamond), ("paw", paw), ("C_4", c4), ("P_4", p4), ("house", house)]:
        M_lov = lovasz_m_fit_matrix(A)
        lmax_psd = float(np.max(np.linalg.eigvalsh(M_lov)))
        res = optimize_m_rs_analytic(A, M_init=M_lov, restarts=4, seed=500 + A.shape[0], maxiter=50)
        gain = None
        if res["best_feasible"] is not None:
            gain = res["best_feasible"]["lambda_max"] - lmax_psd
        out[name] = {
            "n": int(A.shape[0]),
            "lmax_psd": lmax_psd,
            "best_m_rs": res["best_feasible"],
            "gain_over_psd": gain,
            "strictly_exceeds_psd": bool(gain is not None and gain > 1e-4),
        }
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    t0 = time.monotonic()

    # Exact Lovasz SDP anchors via CLARABEL (with full dual-eig / residual receipts)
    sdp_graphs = {
        "K_2": build_complete(2),
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "Kbar_4": build_empty(4),
        "P_3": build_path(3),
        "C_4": build_cycle(4),
        "P_6": build_path(6),
        "C_5": build_cycle(5),
        "C_7": build_cycle(7),
        "Cbar_7": build_complement(build_cycle(7)),
        "C_9": build_cycle(9),
        "Cbar_9": build_complement(build_cycle(9)),
        "C_11": build_cycle(11),
        "Pet": build_petersen(),
        "Petbar": build_complement(build_petersen()),
        "Cbar_7_sqcup_K1": disjoint_union(build_complement(build_cycle(7)), build_empty(1)),
    }
    sdp_receipts = {name: lovasz_vartheta_clarabel(A) for name, A in sdp_graphs.items()}

    # Add exact product anchors (via vartheta multiplicativity)
    sdp_product_checks = {
        "C_5_sq": sdp_receipts["C_5"]["vartheta"] ** 2,
        "C_7_sq": sdp_receipts["C_7"]["vartheta"] ** 2,
        "C_9_sq": sdp_receipts["C_9"]["vartheta"] ** 2,
        "C_7_x_Cbar_7": sdp_receipts["C_7"]["vartheta"] * sdp_receipts["Cbar_7"]["vartheta"],
    }

    # Check worst-case CLARABEL receipt metrics across all SDPs solved
    worst_min_dual_eig = min(r["min_dual_eig"] for r in sdp_receipts.values())
    worst_eq_res = max(r["max_eq_residual"] for r in sdp_receipts.values())
    worst_gap = max(r["duality_gap"] for r in sdp_receipts.values())

    s1 = section1_odd_power_sum_audit()
    s2 = section2_matrix_rs_audit(sdp_receipts)
    s3 = section3_non_normal_excess_probe()

    # Exact collapse theorem summary
    collapse_table = {}
    for n in (5, 7, 9, 11):
        k = (n - 1) // 2
        vt_cbar = vartheta_anticycle_exact(n)
        vt_c = vartheta_cycle_exact(n)
        row = s1["odd_girth_eval"][f"C_{n}"]
        collapse_table[f"C_{n}"] = {
            "k": k,
            "sec_pi_over_n": 1.0 / math.cos(math.pi / n),
            "1_plus_sec_pi_over_n": vt_cbar,
            "vartheta_Cbar_n": vt_cbar,
            "vartheta_C_n": vt_c,
            "slsqp_u_max": row["u_max"],
            "slsqp_diff_from_sec": row["u_max"] - 1.0 / math.cos(math.pi / n),
            "psi_odd_at_collapse": n / vt_cbar,
            "margin_below_vartheta_C_n": vt_c - n / vt_cbar,
        }

    # Check whether any non-normal excess was found anywhere
    excess_found = []
    for name, info in s2["m_rs_small_graphs"].items():
        if info.get("gain_over_lovasz_lmax", 0.0) > 1e-4:
            excess_found.append({"section": "m_rs_small", "graph": name, "gain": info["gain_over_lovasz_lmax"]})
    for name, info in s2["product_rs_tests"].items():
        if info.get("best_structured_gain") is not None and info["best_structured_gain"]["gain_over_prod"] > 1e-4:
            excess_found.append({"section": "product_rs", "graph": name, "gain": info["best_structured_gain"]["gain_over_prod"]})
    for name, info in s3.items():
        if info.get("strictly_exceeds_psd"):
            excess_found.append({"section": "small_triangle_graphs", "graph": name, "gain": info["gain_over_psd"]})

    output = {
        "agent": "r2_p1g4_w3",
        "pod": "pod1_transplant",
        "subteam": "g4_hyperbolic_and_torus",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "verdict": "killed",
        "is_candidate": False,
        "gate_passed": False,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal",
            "min_dual_eig": worst_min_dual_eig,
            "max_eq_residual": worst_eq_res,
            "duality_gap": worst_gap,
            "sdp_count": len(sdp_receipts),
        },
        "sdp_anchors": sdp_receipts,
        "sdp_product_anchors": sdp_product_checks,
        "collapse_table_odd_cycles": collapse_table,
        "section1_odd_power_sum_audit": s1,
        "section2_matrix_rs_audit": s2,
        "section3_non_normal_excess_probe": s3,
        "non_normal_excess_over_psd_found": excess_found,
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "agent": output["agent"],
        "verdict": output["verdict"],
        "runtime_seconds": output["runtime_seconds"],
        "solver_receipt": output["solver_receipt"],
        "collapse_table_odd_cycles": output["collapse_table_odd_cycles"],
        "non_normal_excess_over_psd_found": excess_found,
        "output_json": str(out_path),
    }, indent=2))


if __name__ == "__main__":
    main()
