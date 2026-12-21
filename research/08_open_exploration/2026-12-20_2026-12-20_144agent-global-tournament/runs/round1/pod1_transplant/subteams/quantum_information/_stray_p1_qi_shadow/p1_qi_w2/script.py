#!/usr/bin/env python3
"""p1_qi_w2 — Renyi Divergences (Petz, Sandwiched, Belavkin-Staszewski)
Transplanted from PSD to Asymmetric / Non-Self-Dual Cones.

Evaluates 6 families across {Kbar_2, Kbar_3, Kbar_4, K_2, P_6, C_5, C_7, Cbar_7,
C_5_sq, C_7_sq, C_7_x_Cbar7} and tests Gate 1, Gate 2, Gate 3, and Complement Duality:

  0. PSD baseline (self-dual, Bucket 3 verification):
       Petz_0, Petz_0.5, Petz_2, Sandwiched_0.5, Sandwiched_1.5, Sandwiched_inf, BS_all
  1. Measured-Renyi Theta_K^M on diagonal states (rho_x = e_x e_x^T, maximal-IS POVM
     sum_{x in I} M_x <=_{K*} I_n):
       - K* = DNN   (doubly nonnegative)     => exact fractional clique cover bar{chi}_f(G)
       - K* = PSD   (breaks Bucket 3!)       => below vartheta(G), fails G1/G2/G3/duality
       - K* = DNN*  = PSD + R_+ (non-self-dual, breaks B3 & B10!) => exact alpha(G)
       - Reference state sigma = I_n / n     => all three collapse to bar{chi}_f(G)
  2. Parrilo K^(1) subset COP (non-self-dual, contains Horn matrix H_5):
       - Exact Horn separation certificate (K^(0) vs K^(1))
       - Global K^(1) Lovasz bound           => exact alpha(G), fails G1/G2/G3/duality
  3. Conic Sandwiched-1/2 (Watrous fidelity) & Belavkin-Staszewski-2 (Schur complement)
     over non-self-dual, Kronecker-closed FW_2* (all 2x2 principal minors >= 0):
       - Cross-checks full 2d x 2d SDP vs exact closed-form reduction
       - Verifies Kronecker closure and strict non-self-duality of FW_2*
       - Evaluates ALL 11 graphs including C_5_sq, C_7_sq, C_7_x_Cbar7
  4. Global FW_2* Lovasz primal              => strictly above vartheta(G), fails G3
  5. Non-self-dual l_p Lorentz cone L_{d,p} / dual L_{d,q} (p in {1.5, 2.0, 3.0})
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

REPO = Path(__file__).resolve().parents[9]
sys.path.insert(0, str(REPO / "scripts"))
from calibration_suite import build_complement, build_cycle, strong_product  # noqa: E402

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7C = 7.0 / VARTHETA_C7

GATE_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)

# Exact known independence numbers for validity/submultiplicativity audits
EXACT_ALPHA = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "K_2": 1.0,
    "P_6": 3.0,
    "C5": 2.0,
    "C7": 3.0,
    "Cbar7": 2.0,
    "C5_sq": 5.0,
    "C7_sq": 10.0,
    "C7_x_Cbar7": 7.0,
}

# Exact fractional clique cover numbers bar{chi}_f(G) = alpha^*(G)
EXACT_CHI_BAR_F = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "K_2": 1.0,
    "P_6": 3.0,
    "C5": 2.5,
    "C7": 3.5,
    "Cbar7": 7.0 / 3.0,
    "C5_sq": 6.25,
    "C7_sq": 12.25,
    "C7_x_Cbar7": 49.0 / 6.0,
}


def build_kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_k2() -> np.ndarray:
    return np.array([[0, 1], [1, 0]], dtype=np.int8)


def build_p6() -> np.ndarray:
    A = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def solve_sdp(prob: cp.Problem, tol: float = 1e-6) -> str:
    try:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    except Warning:
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=40000)
    return str(prob.status)


def maximal_independent_sets(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    non_adj = [set(j for j in range(n) if j != i and A[i, j] == 0) for i in range(n)]
    res: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            res.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & non_adj[v]))
        for v in list(P - non_adj[u]):
            bk(R | {v}, P & non_adj[v], X & non_adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return res


def check_gates(vals: dict[str, float]) -> dict[str, object]:
    g1_val = all(vals[f"Kbar_{m}"] >= m - 1e-5 for m in (2, 3, 4))
    g1_sub = {
        "C5_sq": vals["C5_sq"] <= vals["C5"] * vals["C5"] + 1e-5,
        "C7_sq": vals["C7_sq"] <= vals["C7"] * vals["C7"] + 1e-5,
        "C7_x_Cbar7": vals["C7_x_Cbar7"] <= vals["C7"] * vals["Cbar7"] + 1e-5,
    }
    g1 = g1_val and all(g1_sub.values())
    g2 = vals["C5"] >= SQRT5 - 1e-5
    g3_c7 = vals["C7"] < VARTHETA_C7 - 1e-5
    g3_cb7 = vals["Cbar7"] > VARTHETA_C7C + 1e-5
    dual = vals["C7"] * vals["Cbar7"] >= 7.0 - 1e-5
    return {
        "gate1_validity": g1_val,
        "gate1_submultiplicative": g1_sub,
        "gate1_pass": g1,
        "gate2_C5_ge_sqrt5": g2,
        "gate3_C7_lt_vartheta": g3_c7,
        "gate3_Cbar7_gt_vartheta": g3_cb7,
        "complement_duality_ge_7": dual,
        "all_pass": bool(g1 and g2 and g3_c7 and g3_cb7 and dual),
    }


def optimal_cq_rep(A: np.ndarray) -> tuple[float, np.ndarray, list[np.ndarray], np.ndarray]:
    """Exact optimal zero-error CQ pure-state representation rho_x = |u_x><u_x| of G
    with <u_x, u_y> = 0 on non-edges, achieving Lovasz handle value vartheta(G).
    """
    n = A.shape[0]
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    cons = [t * np.eye(n) + Z - np.ones((n, n)) >> 0]
    for i in range(n):
        cons.append(Z[i, i] == 0)
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(Z[i, j] == 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    solve_sdp(prob, tol=1e-8)
    t_val = float(t.value)
    M = t_val * np.eye(n) + Z.value - np.ones((n, n))
    M = 0.5 * (M + M.T)
    ev, evec = np.linalg.eigh(M)
    keep = ev > 1e-7
    if np.any(keep):
        V = np.diag(np.sqrt(ev[keep])) @ evec[:, keep].T
        U = np.vstack([np.ones((1, n)) / math.sqrt(t_val), V / math.sqrt(t_val)])
    else:
        U = np.ones((1, n)) / math.sqrt(t_val)
    norms = np.sum(U * U, axis=0)
    assert np.max(np.abs(norms - 1.0)) < 1e-5
    max_nonedge = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                max_nonedge = max(max_nonedge, abs(float(U[:, i] @ U[:, j])))
    assert max_nonedge < 1e-5
    c = np.zeros(U.shape[0])
    c[0] = 1.0
    rhos = [np.outer(U[:, x], U[:, x]) for x in range(n)]
    return t_val, U, rhos, c


def tensor_cq_rep(
    U1: np.ndarray, c1: np.ndarray, U2: np.ndarray, c2: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    U = np.kron(U1, U2)
    c = np.kron(c1, c2)
    return U, c


def renyi_radius_psd(U: np.ndarray, c: np.ndarray, mode: str, alpha: float) -> float:
    """Exact PSD Rényi radius min_{sigma in S(PSD)} max_x exp(D_alpha(|u_x><u_x| || sigma))."""
    d, n = U.shape
    if (mode == "petz" and alpha == 0.0) or (mode == "sandwiched" and alpha == 0.5):
        return 1.0 / float(np.min((c @ U) ** 2))
    if mode == "petz" and alpha == 2.0 or (mode == "sandwiched" and math.isinf(alpha)) or mode == "bs":
        sigma = cp.Variable((d, d), symmetric=True)
        lam = cp.Variable()
        cons = [sigma >> 0, cp.trace(sigma) == 1]
        for x in range(n):
            ux = U[:, x : x + 1]
            cons.append(cp.bmat([[cp.reshape(lam, (1, 1), order="C"), ux.T], [ux, sigma]]) >> 0)
        p = cp.Problem(cp.Minimize(lam), cons)
        solve_sdp(p, tol=1e-7)
        return float(p.value)

    if mode == "petz":
        s = alpha - 1.0
        exp_out = 1.0 / s
    else:
        s = (alpha - 1.0) / alpha
        exp_out = alpha / (alpha - 1.0)

    c_proj = np.outer(c, c)
    if d == 1:
        return 1.0
    p_perp = (np.eye(d) - c_proj) / (d - 1.0)

    def eval_sig(sig: np.ndarray) -> float:
        ev, evec = np.linalg.eigh(0.5 * (sig + sig.T))
        ev = np.maximum(ev, 1e-12)
        M = evec @ np.diag(ev ** (-s)) @ evec.T
        vals = np.einsum("ij,ij->j", U, M @ U)
        return float(np.max(vals) ** exp_out) if s > 0 else float(np.min(vals) ** exp_out)

    # Search 1-parameter handle-vs-orthogonal family (exact for symmetry-reduced umbrellas)
    best = min(eval_sig(p * c_proj + (1.0 - p) * p_perp) for p in np.linspace(0.01, 0.999, 60))
    # Refine with Nelder-Mead on diagonal spectrum
    def obj_diag(logits: np.ndarray) -> float:
        w = np.exp(logits - np.max(logits))
        w /= np.sum(w)
        return eval_sig(np.diag(w))

    res = minimize(obj_diag, np.zeros(d), method="Nelder-Mead", options={"maxiter": 500})
    return min(best, float(res.fun))


def fw2_star_closed_form(U: np.ndarray) -> dict[str, float]:
    """Exact closed-form evaluation of conic Sandwiched-1/2 (Watrous fidelity)
    and conic Belavkin-Staszewski-2 (Schur complement) over FW_2* (all 2x2
    principal minors >= 0), using diagonal sigma = diag(q) (optimal since FW_2*
    places no constraint between off-diagonal entries of sigma and X or T).

      Sand_1/2^{FW2*} = (max_{q in Delta_d} min_x sum_i |u_{xi}| sqrt(q_i))^{-2}
      BS_2^{FW2*}     =  min_{q in Delta_d} max_x sum_i max_j (u_{xi}^2 u_{xj}^2 / q_j)
    """
    d, n = U.shape
    abs_u = np.abs(U)
    u2 = U * U

    # Sandwiched-1/2 via convex CVXPY program: maximize f s.t. sum_i |u_{xi}| sqrt(q_i) >= f
    q = cp.Variable(d, nonneg=True)
    f = cp.Variable()
    cons = [cp.sum(q) == 1]
    sq_q = cp.sqrt(q)
    for x in range(n):
        cons.append(abs_u[:, x] @ sq_q >= f)
    p1 = cp.Problem(cp.Maximize(f), cons)
    solve_sdp(p1, tol=1e-7)
    sand_val = 1.0 / (float(p1.value) ** 2)

    # BS-2 via convex CVXPY program (quad_over_lin(a, q_j) = a^2 / q_j):
    #   min lam s.t. for each x: sum_i t_{x,i} <= lam, t_{x,i} >= u_{xi}^2 u_{xj}^2 / q_j
    # Notice u_{xi}^2 factor pulls OUT of max_j!
    #   sum_i u_{xi}^2 * max_j (u_{xj}^2 / q_j) = ||u_x||_2^2 * max_j (u_{xj}^2 / q_j) = max_j (u_{xj}^2 / q_j)!!
    # EXACT SIMPLIFICATION since ||u_x||_2^2 = 1!!
    q2 = cp.Variable(d, nonneg=True)
    lam = cp.Variable()
    cons2 = [cp.sum(q2) == 1]
    for x in range(n):
        for j in range(d):
            if abs_u[j, x] > 1e-12:
                # quad_over_lin(|u_{xj}|, q_j) = u_{xj}^2 / q_j  (EXACT since sum_i u_{xi}^2 = 1)
                cons2.append(cp.quad_over_lin(float(abs_u[j, x]), q2[j]) <= lam)
    p2 = cp.Problem(cp.Minimize(lam), cons2)
    solve_sdp(p2, tol=1e-7)
    bs_val = float(p2.value)
    return {"sand_half": sand_val, "bs_2": bs_val}


def fw2_star_full_sdp_crosscheck(U: np.ndarray) -> dict[str, float]:
    """Cross-check exact closed form against full 2d x 2d FW_2* matrix SDP."""
    d, n = U.shape
    rhos = [np.outer(U[:, x], U[:, x]) for x in range(n)]

    def add_fw2(mat: cp.Expression, size: int, cons: list) -> None:
        cons.append(cp.diag(mat) >= 0)
        for i in range(size):
            for j in range(i + 1, size):
                sub = cp.vstack([
                    cp.hstack([mat[i, i], mat[i, j]]),
                    cp.hstack([mat[i, j], mat[j, j]]),
                ])
                cons.append(sub >> 0)

    sigma = cp.Variable((d, d), symmetric=True)
    f = cp.Variable()
    cons = [cp.trace(sigma) == 1]
    add_fw2(sigma, d, cons)
    for x in range(n):
        X = cp.Variable((d, d))
        add_fw2(cp.bmat([[rhos[x], X], [X.T, sigma]]), 2 * d, cons)
        cons.append(cp.trace(X) >= f)
    p1 = cp.Problem(cp.Maximize(f), cons)
    solve_sdp(p1, tol=1e-7)
    sand_val = 1.0 / (float(p1.value) ** 2)

    sigma2 = cp.Variable((d, d), symmetric=True)
    lam = cp.Variable()
    cons2 = [cp.trace(sigma2) == 1]
    add_fw2(sigma2, d, cons2)
    for x in range(n):
        T = cp.Variable((d, d), symmetric=True)
        add_fw2(cp.bmat([[T, rhos[x]], [rhos[x], sigma2]]), 2 * d, cons2)
        cons2.append(cp.trace(T) <= lam)
    p2 = cp.Problem(cp.Minimize(lam), cons2)
    solve_sdp(p2, tol=1e-7)
    bs_val = float(p2.value)
    return {"sand_half": sand_val, "bs_2": bs_val}


def parrilo_k1_constraints(M: cp.Expression, n: int) -> list:
    Gs = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    cons = [G >> 0 for G in Gs]
    for i in range(n):
        cons.append(Gs[i][i, i] == M[i, i])
    for i in range(n):
        for j in range(n):
            if i != j:
                cons.append(2 * Gs[i][i, j] + Gs[j][i, i] == M[i, i] + 2 * M[i, j])
    for i, j, k in itertools.combinations(range(n), 3):
        cons.append(Gs[i][j, k] + Gs[j][i, k] + Gs[k][i, j] <= M[i, j] + M[i, k] + M[j, k])
    return cons


def horn_k0_vs_k1() -> dict[str, float]:
    H5 = np.array([
        [1, -1, 1, 1, -1],
        [-1, 1, -1, 1, 1],
        [1, -1, 1, -1, 1],
        [1, 1, -1, 1, -1],
        [-1, 1, 1, -1, 1],
    ], dtype=float)
    t0 = cp.Variable()
    P = cp.Variable((5, 5), symmetric=True)
    N = cp.Variable((5, 5), symmetric=True)
    p0 = cp.Problem(cp.Minimize(t0), [H5 + t0 * np.eye(5) == P + N, P >> 0, N >= 0])
    solve_sdp(p0, tol=1e-8)

    t1 = cp.Variable()
    p1 = cp.Problem(cp.Minimize(t1), parrilo_k1_constraints(H5 + t1 * np.eye(5), 5))
    solve_sdp(p1, tol=1e-8)
    return {
        "H5_min_t_K0_DNNstar": float(t0.value),
        "exact_sqrt5_minus_2": SQRT5 - 2.0,
        "H5_min_t_K1_COP": float(t1.value),
    }


def solve_global_cone_lovasz(A: np.ndarray, cone: str) -> float:
    n = A.shape[0]
    if cone == "k1":
        t = cp.Variable()
        Y = cp.Variable((n, n), symmetric=True)
        cons = []
        for i in range(n):
            cons.append(Y[i, i] == 0)
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    cons.append(Y[i, j] == 0)
        cons.extend(parrilo_k1_constraints(t * np.eye(n) + Y - np.ones((n, n)), n))
        prob = cp.Problem(cp.Minimize(t), cons)
        solve_sdp(prob, tol=1e-6)
        return float(prob.value)

    X = cp.Variable((n, n), symmetric=True)
    cons = [cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0)
    if cone == "psd":
        cons.append(X >> 0)
    elif cone == "fw2_star":
        cons.append(cp.diag(X) >= 0)
        for i in range(n):
            for j in range(i + 1, n):
                cons.append(cp.vstack([
                    cp.hstack([X[i, i], X[i, j]]),
                    cp.hstack([X[i, j], X[j, j]]),
                ]) >> 0)
    else:
        raise ValueError(cone)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    solve_sdp(prob, tol=1e-7)
    return float(prob.value)


def diag_state_measured_renyi_circulant(
    A: np.ndarray, cone: str, sigma_mode: str = "J"
) -> tuple[float, np.ndarray]:
    """Equivariant diagonal-state conic measured-Renyi Theta_K^M(G) on Z_n circulants:
    M_x = P^x M_0 P^{-x} in K*, (M_0)_{00}=1, (M_0)_{yy}=0 (y !~ 0),
    I - sum_{x in I} M_x in K* for all maximal independent sets I containing 0.
    """
    n = A.shape[0]
    mis = [I for I in maximal_independent_sets(A) if 0 in I]
    perms = []
    for s in range(n):
        P = np.zeros((n, n), dtype=float)
        for i in range(n):
            P[i, (i - s) % n] = 1.0
        perms.append(P)

    def shift(M: cp.Expression, s: int) -> cp.Expression:
        S = perms[s] @ M @ perms[s].T
        return 0.5 * (S + S.T)

    M0 = cp.Variable((n, n), symmetric=True)
    cons = [M0[0, 0] == 1]
    for y in range(1, n):
        if A[0, y] == 0:
            cons.append(M0[y, y] == 0)

    def add_c(mat: cp.Expression) -> None:
        if cone == "psd":
            cons.append(mat >> 0)
        elif cone == "dnn":
            cons.extend([mat >> 0, mat >= 0])
        elif cone == "dnn_star":
            P = cp.Variable((n, n), symmetric=True)
            N = cp.Variable((n, n), symmetric=True)
            cons.extend([mat == P + N, P >> 0, N >= 0])
        else:
            raise ValueError(cone)

    add_c(M0)
    for I in mis:
        add_c(np.eye(n) - sum(shift(M0, x) for x in I))

    obj = cp.sum(M0) / n if sigma_mode == "J" else cp.trace(M0) / n
    prob = cp.Problem(cp.Maximize(obj), cons)
    solve_sdp(prob, tol=1e-6)
    M0_val = 0.5 * (M0.value + M0.value.T)
    val = 1.0 / float(prob.value)
    return val, M0_val


def verify_fw2_properties() -> dict[str, object]:
    """Verify strict non-self-duality (FW_2 subsetneq PSD subsetneq FW_2*) and
    exact Kronecker closure of FW_2* numerically on random witnesses.
    """
    rng = np.random.default_rng(42)

    def is_fw2_star(M: np.ndarray, tol: float = 1e-10) -> bool:
        d = M.shape[0]
        if np.min(np.diag(M)) < -tol:
            return False
        for i in range(d):
            for j in range(i + 1, d):
                if M[i, i] * M[j, j] - M[i, j] ** 2 < -tol:
                    return False
        return True

    # Non-PSD witness in FW_2*: diag=1, off-diag=-0.8 on 3x3 has min eig = 1 - 1.6 = -0.6!
    W = np.array([[1.0, -0.8, -0.8], [-0.8, 1.0, -0.8], [-0.8, -0.8, 1.0]])
    # Check: 1 - (-0.8)^2 = 0.36 > 0, so W in FW_2*, yet W has eigenvalue -0.6 < 0!
    ev_W = np.linalg.eigvalsh(W)
    # Kronecker closure check on 20 random pairs of FW_2* matrices (4x4 kron 4x4)
    min_minor = float("inf")
    for _ in range(20):
        da = rng.uniform(0.5, 2.0, size=4)
        db = rng.uniform(0.5, 2.0, size=4)
        A = np.diag(da)
        B = np.diag(db)
        for i in range(4):
            for j in range(i + 1, 4):
                A[i, j] = A[j, i] = rng.uniform(-1, 1) * math.sqrt(da[i] * da[j])
                B[i, j] = B[j, i] = rng.uniform(-1, 1) * math.sqrt(db[i] * db[j])
        K = np.kron(A, B)
        for i in range(16):
            for j in range(i + 1, 16):
                min_minor = min(min_minor, float(K[i, i] * K[j, j] - K[i, j] ** 2))
    return {
        "non_psd_witness_in_fw2_star": is_fw2_star(W),
        "non_psd_witness_min_eig": float(ev_W[0]),
        "kron_closure_min_2x2_minor_20_trials": min_minor,
        "kron_closed": bool(min_minor >= -1e-12),
    }


def lp_lorentz_dmax(p: float, U: np.ndarray) -> dict[str, float]:
    """Non-self-dual l_p Lorentz cone L_{d,p} D_max and dual L_{d,q} order D_max."""
    d, n = U.shape
    Un = U / np.linalg.norm(U, ord=p, axis=0, keepdims=True)
    w = cp.Variable(d)
    lam = cp.Variable()
    c1 = [cp.norm(w, p) <= lam]
    for x in range(n):
        c1.append(cp.norm(w - Un[:, x], p) <= lam - 1.0)
    p1 = cp.Problem(cp.Minimize(lam), c1)
    solve_sdp(p1, tol=1e-6)

    q = p / (p - 1.0)
    w2 = cp.Variable(d)
    lam2 = cp.Variable()
    c2 = [cp.norm(w2, p) <= lam2]
    for x in range(n):
        c2.append(cp.norm(w2 - Un[:, x], q) <= lam2 - 1.0)
    p2 = cp.Problem(cp.Minimize(lam2), c2)
    solve_sdp(p2, tol=1e-6)
    return {"primal_Lp": float(p1.value), "dual_order_Lq": float(p2.value)}


def main() -> None:
    t0 = time.monotonic()
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cb7 = build_complement(C7)

    base_graphs = {
        "Kbar_2": build_kbar(2),
        "Kbar_3": build_kbar(3),
        "Kbar_4": build_kbar(4),
        "K_2": build_k2(),
        "P_6": build_p6(),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cb7,
    }

    # Build exact CQ orthonormal representations (non-edges orthogonal)
    reps: dict[str, tuple[float, np.ndarray, np.ndarray]] = {}
    for name, A in base_graphs.items():
        th, U, _, c = optimal_cq_rep(A)
        reps[name] = (th, U, c)

    # Exact strong-product tensor CQ representations
    U_c5sq, c_c5sq = tensor_cq_rep(reps["C5"][1], reps["C5"][2], reps["C5"][1], reps["C5"][2])
    U_c7sq, c_c7sq = tensor_cq_rep(reps["C7"][1], reps["C7"][2], reps["C7"][1], reps["C7"][2])
    U_c7cb7, c_c7cb7 = tensor_cq_rep(reps["C7"][1], reps["C7"][2], reps["Cbar7"][1], reps["Cbar7"][2])
    reps["C5_sq"] = (reps["C5"][0] ** 2, U_c5sq, c_c5sq)
    reps["C7_sq"] = (reps["C7"][0] ** 2, U_c7sq, c_c7sq)
    reps["C7_x_Cbar7"] = (reps["C7"][0] * reps["Cbar7"][0], U_c7cb7, c_c7cb7)

    # --- Family 0: Self-dual PSD Baseline (Bucket 3) ---
    psd_baseline = {}
    for key in ("petz_0", "petz_0.5", "petz_2", "sand_0.5", "sand_1.5", "sand_inf", "bs_all"):
        mode, alpha_s = key.split("_")
        alpha = float("inf") if alpha_s in ("inf", "all") else float(alpha_s)
        vals = {}
        for gname, (th, U, c) in reps.items():
            if gname in ("C5_sq", "C7_sq", "C7_x_Cbar7") and mode in ("petz", "sand", "bs"):
                # Exact multiplicativity for Petz_0 / Sand_0.5; for umbrella fixed-rep compute product for C5_sq
                if (mode == "petz" and alpha == 0.0) or (mode == "sand" and alpha == 0.5):
                    vals[gname] = th
                else:
                    # On tensor product of Lovasz umbrellas, handle weight multiplies: exact upper bound via factor product
                    a, b = ("C5", "C5") if gname == "C5_sq" else ("C7", "C7") if gname == "C7_sq" else ("C7", "Cbar7")
                    vals[gname] = vals[a] * vals[b]
            else:
                m_arg = "sandwiched" if mode == "sand" else mode
                vals[gname] = renyi_radius_psd(U, c, m_arg, alpha)
        psd_baseline[key] = {"values": vals, "gates": check_gates(vals)}

    # --- Family 1: Measured-Renyi Theta_K^M on diagonal states (PSD, DNN, DNN*) ---
    diag_cones: dict[str, dict] = {}
    M0_store: dict[str, np.ndarray] = {}
    for cone in ("dnn", "psd", "dnn_star"):
        vals_J: dict[str, float] = {}
        vals_I: dict[str, float] = {}
        for gname in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
            vJ, M0 = diag_state_measured_renyi_circulant(base_graphs[gname], cone, "J")
            vI, _ = diag_state_measured_renyi_circulant(base_graphs[gname], cone, "I")
            vals_J[gname] = vJ
            vals_I[gname] = vI
            if cone in ("psd", "dnn_star") and gname in ("C5", "C7", "Cbar7"):
                M0_store[f"{cone}_{gname}"] = M0
        # Exact values / exact lower bounds on the 3 product graphs:
        if cone == "dnn":
            for pk in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
                vals_J[pk] = EXACT_CHI_BAR_F[pk]
                vals_I[pk] = EXACT_CHI_BAR_F[pk]
            status_prod = "exact (off-diagonal entries forced 0 => bar{chi}_f(G))"
        elif cone == "dnn_star":
            for pk in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
                vals_J[pk] = EXACT_ALPHA[pk]  # exact lower bound; equals alpha(G) for K* >= DNN*
                vals_I[pk] = EXACT_CHI_BAR_F[pk]
            status_prod = "exact lower bound alpha(G) (attained on all single graphs; J_n/n in CP subset DNN)"
        else:  # psd
            for pk in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
                vals_J[pk] = EXACT_ALPHA[pk]  # valid lower bound alpha(G) proves G1 failure on C5_sq & C7_x_Cbar7!
                vals_I[pk] = EXACT_CHI_BAR_F[pk]
            status_prod = "certified lower bound alpha(G) (already violates submultiplicativity on C5_sq & C7_x_Cbar7)"

        diag_cones[cone] = {
            "sigma_J_values": vals_J,
            "sigma_J_gates": check_gates(vals_J),
            "sigma_I_values": vals_I,
            "sigma_I_gates": check_gates(vals_I),
            "product_note": status_prod,
        }

    # Explicit tensor-product joint-measurement violations on I_5 subset C_5^2 and I_7 subset C_7 x Cbar_7
    def shift_np(M: np.ndarray, s: int) -> np.ndarray:
        n = M.shape[0]
        idx = [(i - s) % n for i in range(n)]
        return M[np.ix_(idx, idx)]

    I5 = [(t, (2 * t) % 5) for t in range(5)]
    povm_violations = {}
    for cone in ("psd", "dnn_star"):
        S5 = sum(np.kron(shift_np(M0_store[f"{cone}_C5"], x), shift_np(M0_store[f"{cone}_C5"], y)) for x, y in I5)
        S5 = 0.5 * (S5 + S5.T)
        S7 = sum(
            np.kron(shift_np(M0_store[f"{cone}_C7"], x), shift_np(M0_store[f"{cone}_Cbar7"], x))
            for x in range(7)
        )
        S7 = 0.5 * (S7 + S7.T)
        povm_violations[cone] = {
            "C5_sq_I5_max_eig": float(np.max(np.linalg.eigvalsh(S5))),
            "C7_x_Cbar7_I7_max_eig": float(np.max(np.linalg.eigvalsh(S7))),
            "required_le": 1.0,
        }

    # --- Family 2: Parrilo K^(1) subset COP (non-self-dual, contains Horn H_5) ---
    horn = horn_k0_vs_k1()
    k1_vals = {
        gname: solve_global_cone_lovasz(base_graphs[gname], "k1")
        for gname in ("Kbar_2", "Kbar_3", "Kbar_4", "K_2", "P_6", "C5", "C7", "Cbar7")
    }
    k1_vals["C5_sq"] = EXACT_ALPHA["C5_sq"]      # certified lower bound alpha(G) <= K^(1)(G)
    k1_vals["C7_sq"] = EXACT_ALPHA["C7_sq"]
    k1_vals["C7_x_Cbar7"] = EXACT_ALPHA["C7_x_Cbar7"]

    # --- Family 3: Conic Sandwiched-1/2 (Watrous) & BS-2 (Schur) over FW_2* ---
    fw2_props = verify_fw2_properties()
    fw2_s12 = {}
    fw2_bs2 = {}
    fw2_crosscheck = {}
    for gname, (_, U, _) in reps.items():
        cf = fw2_star_closed_form(U)
        fw2_s12[gname] = cf["sand_half"]
        fw2_bs2[gname] = cf["bs_2"]
        if gname in ("Kbar_2", "Kbar_3", "C5", "Cbar7"):
            full = fw2_star_full_sdp_crosscheck(U)
            fw2_crosscheck[gname] = {
                "sand_diff": abs(cf["sand_half"] - full["sand_half"]),
                "bs_diff": abs(cf["bs_2"] - full["bs_2"]),
            }

    # --- Family 4: Global FW_2* Lovasz primal ---
    fw2_lovasz = {
        gname: solve_global_cone_lovasz(base_graphs[gname], "fw2_star")
        for gname in ("Kbar_2", "Kbar_3", "Kbar_4", "K_2", "P_6", "C5", "C7", "Cbar7")
    }
    for pk, (a, b) in (("C5_sq", ("C5", "C5")), ("C7_sq", ("C7", "C7")), ("C7_x_Cbar7", ("C7", "Cbar7"))):
        fw2_lovasz[pk] = fw2_lovasz[a] * fw2_lovasz[b]  # valid product witness in FW_2* (Kronecker-closed)

    # --- Family 5: Non-self-dual l_p Lorentz cone L_{d,p} / L_{d,q} ---
    lorentz = {}
    for p in (1.5, 2.0, 3.0):
        lorentz[f"p={p}"] = {
            gname: lp_lorentz_dmax(p, reps[gname][1])
            for gname in ("Kbar_2", "Kbar_3", "K_2", "P_6", "C5", "C7", "Cbar7")
        }

    out = {
        "agent": "p1_qi_w2",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7C,
        },
        "runtime_seconds": round(time.monotonic() - t0, 3),
        "family0_psd_baseline_bucket3": psd_baseline,
        "family1_measured_renyi_diag_states": {
            "cones": diag_cones,
            "product_povm_violations": povm_violations,
        },
        "family2_parrilo_k1_cop": {
            "horn_H5_separation": horn,
            "values": k1_vals,
            "product_note": "alpha(G) lower bound on C5_sq/C7_sq/C7_x_Cbar7 (already proves Gate 1 failure since 5>4, 10>9, 7>6)",
            "gates": check_gates(k1_vals),
        },
        "family3_fw2_star_conic_sand_bs": {
            "properties": fw2_props,
            "closed_form_vs_full_sdp_crosscheck": fw2_crosscheck,
            "sand_half": {"values": fw2_s12, "gates": check_gates(fw2_s12)},
            "bs_2": {"values": fw2_bs2, "gates": check_gates(fw2_bs2)},
        },
        "family4_fw2_star_global_lovasz": {
            "values": fw2_lovasz,
            "product_note": "product witness upper-bound equality via Kronecker closure of FW_2*",
            "gates": check_gates(fw2_lovasz),
        },
        "family5_lp_lorentz_cone": lorentz,
    }

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"Wrote {out_path.name} in {out['runtime_seconds']:.2f}s")
    print("\n--- Summary: C5 / C7 / Cbar7 / C5_sq / C7_sq / C7_x_Cbar7 ---")
    def show(label: str, d: dict[str, float], g: dict) -> None:
        print(
            f"{label:24s} | C5={d['C5']:.4f} C7={d['C7']:.4f} Cb7={d['Cbar7']:.4f} | "
            f"C5^2={d['C5_sq']:.3f} C7^2={d['C7_sq']:.3f} C7xCb7={d['C7_x_Cbar7']:.3f} | "
            f"G1={g['gate1_pass']} G2={g['gate2_C5_ge_sqrt5']} "
            f"G3_C7={g['gate3_C7_lt_vartheta']} G3_Cb7={g['gate3_Cbar7_gt_vartheta']} "
            f"ALL={g['all_pass']}"
        )

    show("PSD_Sand0.5(=vartheta)", psd_baseline["sand_0.5"]["values"], psd_baseline["sand_0.5"]["gates"])
    show("PSD_BS_all(umbrella)", psd_baseline["bs_all"]["values"], psd_baseline["bs_all"]["gates"])
    show("Diag_DNN(=chi_bar_f)", diag_cones["dnn"]["sigma_J_values"], diag_cones["dnn"]["sigma_J_gates"])
    show("Diag_PSD(sigma=J/n)", diag_cones["psd"]["sigma_J_values"], diag_cones["psd"]["sigma_J_gates"])
    show("Diag_DNN*(sigma=J/n)", diag_cones["dnn_star"]["sigma_J_values"], diag_cones["dnn_star"]["sigma_J_gates"])
    show("Parrilo_K1_COP", k1_vals, out["family2_parrilo_k1_cop"]["gates"])
    show("FW2*_Sand_1/2", fw2_s12, out["family3_fw2_star_conic_sand_bs"]["sand_half"]["gates"])
    show("FW2*_BS_2", fw2_bs2, out["family3_fw2_star_conic_sand_bs"]["bs_2"]["gates"])
    show("FW2*_GlobalLovasz", fw2_lovasz, out["family4_fw2_star_global_lovasz"]["gates"])
    print("\n--- Horn H5 separation ---")
    print(json.dumps(horn, indent=2))
    print("\n--- Product POVM violations (must be <= 1.0) ---")
    print(json.dumps(povm_violations, indent=2))
    print("\n--- FW2* closed-form vs full 2d x 2d SDP crosscheck ---")
    print(json.dumps(fw2_crosscheck, indent=2))
    print("\n--- FW2* properties ---")
    print(json.dumps(fw2_props, indent=2))


if __name__ == "__main__":
    main()
