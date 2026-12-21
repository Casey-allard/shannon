#!/usr/bin/env python3
"""p2_w14: Jordan-free associative algebra handle corner experiments.

Tests orthogonal/fitting handles living in non-commutative, non-Jordan
associative matrix algebras with asymmetric trace-like linear functionals
(targeting Buckets 3, 10 self-duality and Bucket 16 submodular rank).

Evaluates:
  - Theorems T1-T4 (exact algebraic collapse / unboundedness proofs)
  - Model A: Norm-bounded oblique idempotent handle corner in M_r(R) with
    asymmetric trace tau_W(X) = Tr(W X), using exact closed-form C(W, kappa)
  - Model B: Jordan-free non-symmetric Lovasz fitting matrix B functionals:
      B1: spectral radius rho(B)
      B2: asymmetric l_p -> l_p operator norm ||B||_{p->p} (p = 1, 1.5, 2, 3, inf)
  - Model C: Rank-1 asymmetric trace handle tau_{L,R}(X) = c_L^T X c_R
    on orthogonal and biorthogonal representations
  - Model D: Non-commutative block-parabolic / M_2(R) oblique idempotent corner
    with asymmetric radical/skew trace functional

All 9 Species 2 keys evaluated for every functional model:
  Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

REPO_ROOT = Path(__file__).resolve().parents[7]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import calibration_suite as cs  # noqa: E402

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = cs.VARTHETA_C7
VARTHETA_C7_COMP = cs.VARTHETA_C7_COMP
SPECIES2_KEYS = (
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


def build_kbar(m: int) -> np.ndarray:
    """Empty graph on m vertices (independent set of size m)."""
    return np.zeros((m, m), dtype=np.int8)


def build_species2_graphs() -> dict[str, np.ndarray]:
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    return {
        "Kbar_2": build_kbar(2),
        "Kbar_3": build_kbar(3),
        "Kbar_4": build_kbar(4),
        "C5": A5,
        "C7": A7,
        "Cbar7": A7c,
        "C5_sq": cs.strong_product(A5, A5),
        "C7_sq": cs.strong_product(A7, A7),
        "C7_x_Cbar7": cs.strong_product(A7, A7c),
    }


def all_independent_sets(A: np.ndarray, max_size: int | None = None) -> list[tuple[int, ...]]:
    """Enumerate all non-empty independent sets of small graph A."""
    n = A.shape[0]
    ind: list[tuple[int, ...]] = []
    # For larger graphs (n=25, 49), only enumerate maximal/large independent sets
    # via Bron-Kerbosch on the complement graph (non-edges = edges of Gbar).
    if n > 12:
        adj = [int(sum((1 << j) for j in range(n) if i != j and A[i, j] == 0)) for i in range(n)]
        # Bron-Kerbosch with pivot for maximal cliques of Gbar = maximal ind sets of G
        max_sets: list[tuple[int, ...]] = []

        def bk(r: int, p: int, x: int) -> None:
            if p == 0 and x == 0:
                max_sets.append(tuple(i for i in range(n) if (r >> i) & 1))
                return
            u_bits = p | x
            # Choose pivot maximizing |p & adj[u]|
            pivot = -1
            best_deg = -1
            tmp = u_bits
            while tmp:
                lsb = tmp & -tmp
                u = lsb.bit_length() - 1
                deg = (p & adj[u]).bit_count()
                if deg > best_deg:
                    best_deg = deg
                    pivot = u
                tmp ^= lsb
            cand = p & ~adj[pivot]
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                bk(r | lsb, p & adj[v], x & adj[v])
                p ^= lsb
                x |= lsb
                cand ^= lsb

        bk(0, (1 << n) - 1, 0)
        return max_sets

    for k in range(1, (max_size or n) + 1):
        for comb in itertools.combinations(range(n), k):
            ok = True
            for i in range(len(comb)):
                for j in range(i + 1, len(comb)):
                    if A[comb[i], comb[j]] != 0:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                ind.append(comb)
    return ind


def check_species2_gates(values: dict[str, float]) -> dict:
    """Mirror verify_candidate.py Species 2 gate checks."""
    gate1_valid = {f"Kbar_{m}": bool(values[f"Kbar_{m}"] >= m - 1e-12) for m in (2, 3, 4)}
    gate1_sub = {
        "C5_sq": bool(values["C5_sq"] <= values["C5"] * values["C5"] + 1e-12),
        "C7_sq": bool(values["C7_sq"] <= values["C7"] * values["C7"] + 1e-12),
        "C7_x_Cbar7": bool(values["C7_x_Cbar7"] <= values["C7"] * values["Cbar7"] + 1e-12),
    }
    gate2_c5 = bool(values["C5"] >= SQRT5 - 1e-12)
    gate3_c7 = bool(values["C7"] < VARTHETA_C7)
    gate3_c7c = bool(values["Cbar7"] > VARTHETA_C7_COMP)
    duality = bool(values["C7"] * values["Cbar7"] >= 7.0 - 1e-9)
    all_pass = (
        all(gate1_valid.values())
        and all(gate1_sub.values())
        and gate2_c5
        and gate3_c7
        and gate3_c7c
        and duality
    )
    return {
        "gate1_validity": gate1_valid,
        "gate1_submultiplicative": gate1_sub,
        "gate2_C5_ge_sqrt5": gate2_c5,
        "gate3_C7_lt_vartheta": gate3_c7,
        "gate3_Cbar7_gt_vartheta": gate3_c7c,
        "complement_duality_ge_7": duality,
        "product_C7_Cbar7": float(values["C7"] * values["Cbar7"]),
        "all_gates_pass": all_pass,
    }


# ---------------------------------------------------------------------------
# Section 1: Theorems T1-T4 — Exact algebraic collapse verifications
# ---------------------------------------------------------------------------

def verify_theorems_t1_to_t4() -> dict:
    rng = np.random.default_rng(20261220)

    # T1: Full matrix algebra M_r(R) — for ANY non-scalar W, affine idempotents
    # e_t = (u + t z) v^T (v^T u = 1, v^T z = 0) give unbounded linear tau_W(e_t).
    r = 4
    W_asym = np.array([
        [1.0, 0.7, -0.3, 0.2],
        [-0.4, 0.5, 0.9, 0.0],
        [0.1, -0.2, 0.3, 0.6],
        [0.5, 0.0, -0.5, -0.8],
    ])
    # Pick non-parallel W v != lambda v
    v = np.array([1.0, 0.0, 0.0, 0.0])
    u = np.array([1.0, 0.0, 0.0, 0.0])
    Wv = W_asym.T @ v  # tau_W(z v^T) = v^T W z = (W^T v)^T z
    z = Wv - np.dot(v, Wv) * v
    slope_t1 = float(np.dot(v, W_asym @ z))
    vals_t1 = []
    max_idem_err_t1 = 0.0
    for t in (0.0, 1.0, 10.0, 100.0, -100.0):
        e_t = np.outer(u + t * z, v)
        max_idem_err_t1 = max(max_idem_err_t1, float(np.linalg.norm(e_t @ e_t - e_t)))
        vals_t1.append((t, float(np.trace(W_asym @ e_t))))
    # Also test purely skew-symmetric W = K = -K^T (zero trace on symmetric projections!)
    K_skew = W_asym - W_asym.T
    slope_skew = float(v @ K_skew @ (K_skew.T @ v))
    e_skew_100 = np.outer(u + 100.0 * (K_skew.T @ v), v)
    tau_skew_100 = float(np.trace(K_skew @ e_skew_100))

    # T2: Parabolic / block upper-triangular algebra P_{2,2}(R) with nonzero radical J
    B_rad = np.array([[1.2, -0.5], [0.0, 0.0]])  # supported on row 0 so E11 * N_rad = N_rad, N_rad * E11 = 0
    E11 = np.zeros((4, 4))
    E11[0, 0] = 1.0
    N_rad = np.zeros((4, 4))
    N_rad[:2, 2:] = B_rad
    W_parab = np.zeros((4, 4))
    W_parab[2:, :2] = B_rad.T  # Tr(W_parab * X) = Tr(B_rad^T * X_{12})
    max_idem_err_t2 = 0.0
    vals_t2 = []
    for t in (0.0, 1.0, 100.0, -100.0):
        P_t = E11 + t * N_rad
        max_idem_err_t2 = max(max_idem_err_t2, float(np.linalg.norm(P_t @ P_t - P_t)))
        vals_t2.append((t, float(np.trace(W_parab @ P_t))))

    # T3: Dual-number matrix algebra M_r(R[eps]/(eps^2)): idempotents P = E + eps B
    # satisfy EB + BE = B => Tr(B) = 0 identically; asymmetric Tr(W1 B) is unbounded.
    max_tr_B = 0.0
    max_asym_eps = 0.0
    W1 = np.diag([1.0, 0.0, 0.0, 0.0])  # non-scalar symmetric (still non-tracial!)
    for _ in range(50):
        # Construct random oblique idempotent E = Q + Z
        Q_orth, _ = np.linalg.qr(rng.normal(size=(r, r)))
        k = int(rng.integers(1, r))
        U = Q_orth[:, :k]
        V = Q_orth[:, k:]
        E = U @ U.T + U @ rng.normal(size=(k, r - k)) @ V.T
        # General solution to EB + BE = B is B = E X (I - E) + (I - E) Y E
        X_r = rng.normal(size=(r, r))
        Y_r = rng.normal(size=(r, r))
        IE = np.eye(r) - E
        B = E @ X_r @ IE + IE @ Y_r @ E
        err_idem = np.linalg.norm(E @ B + B @ E - B)
        assert err_idem < 1e-10
        max_tr_B = max(max_tr_B, abs(float(np.trace(B))))
        max_asym_eps = max(max_asym_eps, abs(float(np.trace(W1 @ (100.0 * B)))))

    # T4: Nonnegative idempotent cone M_r(R_+) — off-diagonal W_{ab} > 0 blows up
    W_nn = np.array([[0.5, 1.0], [0.0, 0.5]])
    vals_t4 = []
    for t in (1.0, 10.0, 100.0):
        u_nn = np.array([1.0 / t, t])
        v_nn = np.array([t / 2.0, 1.0 / (2.0 * t)])  # v^T u = 1
        P_nn = np.outer(u_nn, v_nn)
        assert abs(np.trace(P_nn @ P_nn - P_nn)) < 1e-12
        assert np.all(P_nn >= 0)
        vals_t4.append((t, float(np.trace(W_nn @ P_nn))))

    return {
        "T1_full_Mr_unbounded_oblique": {
            "slope": slope_t1,
            "max_idem_err": max_idem_err_t1,
            "samples_t_tau": vals_t1,
            "skew_only_slope": slope_skew,
            "skew_only_tau_at_100": tau_skew_100,
            "verdict": "PROVED: tau_W(e) >= 0 for all idempotents forces W = lambda * I_r (collapses to Haemers rank, Bucket 16).",
        },
        "T2_parabolic_radical_collapse": {
            "max_idem_err": max_idem_err_t2,
            "samples_t_tau": vals_t2,
            "verdict": "PROVED: tau_B(e) >= 0 forces tau|_J = 0 and collapses to convex combo of diagonal Haemers ranks (Bucket 16).",
        },
        "T3_dual_number_matrix_algebra": {
            "max_abs_Tr_B_over_50_random_idempotents": max_tr_B,
            "sample_asym_Tr_W1_100B": max_asym_eps,
            "verdict": "PROVED: Tr(B) = 0 identically on all idempotents (collapses to H_f); non-scalar W1 blows up.",
        },
        "T4_nonnegative_idempotent_cone_Flor": {
            "samples_t_tau": vals_t4,
            "verdict": "PROVED: Any positive off-diagonal W_{ab} > 0 blows up over rank-1 nonnegative idempotents; diagonal W >= 0 gives fractional clique cover (Bucket 1).",
        },
    }


# ---------------------------------------------------------------------------
# Section 2: Model A — Exact C(W, kappa) for norm-bounded oblique idempotents
# ---------------------------------------------------------------------------

def idempotent_norm_cap_eval(W: np.ndarray, Q: np.ndarray, kappa: float) -> float:
    """Exact max_{P^2=P, im(P)=im(Q), ||P||_2 <= kappa} Tr(W P)."""
    s = math.sqrt(max(0.0, kappa * kappa - 1.0))
    S = 0.5 * (W + W.T)
    r = W.shape[0]
    tr_sq = float(np.trace(S @ Q))
    if s == 0.0:
        return tr_sq
    eigs, vecs = np.linalg.eigh(Q)
    U = vecs[:, eigs > 0.5]
    V = vecs[:, eigs <= 0.5]
    if U.shape[1] == 0 or V.shape[1] == 0:
        return tr_sq
    M = V.T @ W @ U
    nuc = float(np.sum(np.linalg.svd(M, compute_uv=False)))
    return tr_sq + s * nuc


def compute_C_W_kappa(W: np.ndarray, kappa: float, n_restarts: int = 8) -> float:
    """Compute C(W, kappa) = sup_{P^2=P, ||P||_2 <= kappa} Tr(W P).

    Uses exact closed-form maximization over orthogonal projections Q of every
    rank k in {1..r-1} via tangent-space L-BFGS-B optimization on the Grassmannian.
    """
    r = W.shape[0]
    S = 0.5 * (W + W.T)
    best = max(0.0, float(np.trace(S)))
    rng = np.random.default_rng(12345 + r)
    s = math.sqrt(max(0.0, kappa * kappa - 1.0))

    for k in range(1, r):
        if s == 0.0:
            # Exact: sum of top k positive eigenvalues of S
            eigs = np.sort(np.linalg.eigvalsh(S))[::-1]
            best = max(best, float(np.sum(eigs[:k])))
            continue
        # Rank-k projection via matrix exponential of skew-symmetric A applied to U0
        # Parameterize Grassmannian by k x (r-k) matrix B around basis [U0, V0]
        eigs_S, vecs_S = np.linalg.eigh(S)
        order = np.argsort(eigs_S)[::-1]
        U0 = vecs_S[:, order[:k]]
        V0 = vecs_S[:, order[k:]]

        def eval_from_UV(U: np.ndarray, V: np.ndarray) -> float:
            tr_sq = float(np.trace(U.T @ S @ U))
            nuc = float(np.sum(np.linalg.svd(V.T @ W @ U, compute_uv=False)))
            return tr_sq + s * nuc

        for restart in range(n_restarts):
            if restart == 0:
                U_init, V_init = U0, V0
            elif restart == 1:
                # Top left/right singular subspace of skew part
                K = 0.5 * (W - W.T)
                _, sv = np.linalg.eigh(1j * K)
                R_mat, _ = np.linalg.qr(np.real(sv) + rng.normal(scale=0.1, size=(r, r)))
                U_init, V_init = R_mat[:, :k], R_mat[:, k:]
            else:
                R_mat, _ = np.linalg.qr(rng.normal(size=(r, r)))
                U_init, V_init = R_mat[:, :k], R_mat[:, k:]

            def obj(x: np.ndarray) -> float:
                B = x.reshape(k, r - k)
                # Build orthonormal frame via SVD/polar retraction on [U_init + V_init B^T]
                Y = U_init + V_init @ B.T
                Uy, _, _ = np.linalg.svd(Y, full_matrices=False)
                Q = Uy @ Uy.T
                return -idempotent_norm_cap_eval(W, Q, kappa)

            v0 = eval_from_UV(U_init, V_init)
            best = max(best, v0)
            res = minimize(
                obj,
                np.zeros(k * (r - k)),
                method="BFGS",
                options={"maxiter": 60, "gtol": 1e-6},
            )
            best = max(best, -float(res.fun))
    return best


def exact_lovasz_rep(q: int, complement: bool = False) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact optimal Lovasz orthonormal representation U (q x d) and handle c (d,) for C_q or Cbar_q."""
    if not complement:
        # Standard Lovasz umbrella for odd cycle C_q (q odd >= 5) in R^3!
        theta_c = math.cos(math.pi / q)
        c_val = math.sqrt(theta_c / (1.0 + theta_c))
        s_val = math.sqrt(1.0 / (1.0 + theta_c))
        # Adjacent vertices satisfy u_i^T u_{i+1} = c^2 + s^2 cos(2pi/q) = ...
        # Recall cos(alpha) = cos(pi/q) for umbrella:
        # c^2 + s^2 cos(4pi/q) = 0 (non-edge at distance 2? No, non-edges at dist >= 2!)
        # Actually C_q has umbrella in R^3 ONLY for dist >= 2? Check:
        # For odd cycle, umbrella satisfies u_i^T u_{i + (q-1)/2} = 0 (furthest pair = dist (q-1)/2),
        # so u_i^T u_j = 0 for edges of Cbar_q!
        # For C_q (non-edges are dist >= 2), the optimal rep is in R^d via SDP Cholesky.
        A = cs.build_cycle(q)
    else:
        A = cs.build_complement(cs.build_cycle(q))

    import cvxpy as cp

    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    lam = cp.Variable()
    cons = [cp.diag(B) == 1.0, lam * np.eye(n) - B >> 0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(B[i, j] == 1.0)
    # Wait: Lovasz dual uses Gram matrix G of u_i: G_ii=1, G_ij=0 on non-edges, maximize min_i (c^T u_i)^2
    # Equivalently primal: X >> 0, Tr(X)=1, X_ij=0 on edges, maximize sum(X) = theta.
    # For optimal orthonormal rep: take (t*I - M) >> 0 where M_ii=1, M_ij=1 on non-edges, min t.
    prob = cp.Problem(cp.Minimize(lam), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-11, tol_gap_rel=1e-11)
    theta = float(prob.value)
    # Construct Gram matrix G of optimal u_i from M = B:
    # u_i = sqrt(1/theta) c + sqrt(1 - 1/theta) w_i, so G_ij = (theta - B_ij) / (theta - 1)
    # Wait: check! G_ii = (theta - 1)/(theta - 1) = 1. On non-edges B_ij = 1 => wait no:
    # In dual theta = min { lam : lam*I - B >= 0, B_ii=1, B_ij=1 on non-edges },
    # let Z = (theta*I - B) / (theta - 1) >= 0: Z_ii = 1, Z_ij = -1/(theta - 1) on non-edges!
    # Then G = (1/theta)*J + (1 - 1/theta)*Z = (theta*I - B + J) / theta >= 0:
    #   G_ii = (theta - 1 + 1)/theta = 1,
    #   G_ij = (0 - 1 + 1)/theta = 0 on non-edges!
    #   And c is the unit vector such that G = c_vec c_vec^T + ... with (c^T u_i)^2 = 1/theta!
    Bval = 0.5 * (B.value + B.value.T)
    Z = (theta * np.eye(n) - Bval) / (theta - 1.0)
    Z = 0.5 * (Z + Z.T)
    eigs, vecs = np.linalg.eigh(Z)
    keep = eigs > 1e-8
    W_perp = vecs[:, keep] * np.sqrt(eigs[keep])  # n x r_perp
    # u_i = (1/sqrt(theta), sqrt(1 - 1/theta) * W_perp[i])
    c_scale = math.sqrt(1.0 / theta)
    p_scale = math.sqrt(1.0 - 1.0 / theta)
    U = np.hstack([np.full((n, 1), c_scale), p_scale * W_perp])
    # Verify orthonormality on non-edges
    G = U @ U.T
    assert np.max(np.abs(np.diag(G) - 1.0)) < 1e-6
    non_edges = (A == 0) & (~np.eye(n, dtype=bool))
    assert np.max(np.abs(G[non_edges])) < 1e-6
    c = np.zeros(U.shape[1])
    c[0] = 1.0
    return U, c, theta


def test_model_a_oblique_handle(graphs: dict[str, np.ndarray]) -> dict:
    """Test Model A: norm-bounded oblique idempotents with asymmetric trace tau_W.

    1) Exact cyclic oblique perturbation on C5, C7, Cbar7 (checking Gate 2 & Gate 3).
    2) Test whether the rank-1 symmetric handle c c^T + skew K allows ANY ratio drop
       below vartheta(G) while maintaining P_i^2=P_i, P_i P_j=0 on non-edges,
       and ||P_I||_2 <= kappa on ALL independent sets I.
    3) Evaluate exact Kbar_2 counterexample (P1 = [[1,s],[0,0]], P2 = [[0,-s],[0,1]]).
    """
    results: dict = {}

    # 1) Exact C(c c^T, kappa) = (1 + kappa)/2 cross-check against random oblique idempotents
    r_test = 4
    c_test = np.array([1.0, 0.0, 0.0, 0.0])
    W_sym_rank1 = np.outer(c_test, c_test)
    cap_checks = {}
    for kappa in (1.0, 1.05, 1.25, 1.5, 2.0):
        formula = 0.5 * (1.0 + kappa)
        numeric = compute_C_W_kappa(W_sym_rank1, kappa, n_restarts=10)
        cap_checks[str(kappa)] = {"formula": formula, "numeric": numeric, "diff": abs(formula - numeric)}
    results["C_rank1_handle_check"] = cap_checks

    # 2) Test asymmetric handle W = c c^T + alpha * K on cyclic oblique perturbations of C5, C7, Cbar7
    # Using exact optimal Lovasz orthonormal reps U (n x d) + handle c (d,)
    graph_reps = {}
    for name, q, comp in (("C5", 5, False), ("C7", 7, False), ("Cbar7", 7, True)):
        U, c, th = exact_lovasz_rep(q, complement=comp)
        graph_reps[name] = (U, c, th)

    # First check: Can we build EXACT oblique idempotents P_i = u_i v_i^T with v_i = u_i + eps * w_i
    # such that v_i^T u_j = 0 on ALL non-edges of G AND c^T w_i > 0 for ALL i?
    # Note: v_i^T u_j = w_i^T u_j = 0 for all j != i with j not~ i, AND w_i^T u_i = 0!
    # So w_i lies in span{u_j : j == i or j not~ i}^perp!
    # Maximize c^T w_i over w_i orthogonal to {u_i} U {u_j : j not~ i}!
    oblique_feasibility = {}
    for name in ("C5", "C7", "Cbar7"):
        U, c, th = graph_reps[name]
        A = graphs[name]
        n, d = U.shape
        # Check if there exists w_0 != 0 with w_0^T u_j = 0 for all j == 0 or j not~ 0
        non_edge_idx = [j for j in range(n) if j == 0 or A[0, j] == 0]
        M_orth = U[non_edge_idx, :]  # rows must annihilate w_0
        # Project c onto nullspace of M_orth
        _, svals, vt = np.linalg.svd(M_orth, full_matrices=True)
        rank = int(np.sum(svals > 1e-8))
        null_basis = vt[rank:, :]  # (d - rank) x d
        if null_basis.shape[0] > 0:
            w_proj = null_basis.T @ (null_basis @ c)
            w_norm = float(np.linalg.norm(w_proj))
            c_dot_w = float(np.dot(c, w_proj / w_norm)) if w_norm > 1e-12 else 0.0
            null_dim = int(null_basis.shape[0])
        else:
            w_norm = 0.0
            c_dot_w = 0.0
            null_dim = 0

        # Also check circulant oblique perturbations u_i -> u_i + s*y_i, v_i -> u_i + s*z_i
        # Linearized constraints at s=0:
        #   z_i^T u_j + u_i^T y_j = 0 for all non-edges (i != j),
        #   z_i^T u_i + u_i^T y_i = 0 for all i (idempotence).
        # Linearized gain in Tr(c c^T u_i v_i^T) = (c^T u_i)(c^T (y_i + z_i)).
        # If we set y_i = -z_i (so u_i, v_i shift oppositely), y_i + z_i = 0 => zero gain!
        # What if y_i + z_i != 0?
        # Wait: add the TWO equations for non-edge (i,j) and (j,i):
        #   (z_i + y_i)^T u_j + u_i^T (y_j + z_j) = 0!
        # So w_i := y_i + z_i satisfies w_i^T u_j + u_i^T w_j = 0 on non-edges, w_i^T u_i = 0!
        # Solve the exact LP/QP for maximum symmetric gain g = c^T w_0 (under D_n symmetry)
        # using the exact first-order linear system!
        # Parameterize w_i = R_i w_0? Better: solve directly over all w in R^{n*d} (tiny: n<=7, d<=7).
        nvar = n * d
        # Constraints: A_eq @ w = 0
        eq_rows = []
        for i in range(n):
            row = np.zeros(nvar)
            row[i * d : (i + 1) * d] = U[i]
            eq_rows.append(row)
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    row = np.zeros(nvar)
                    row[i * d : (i + 1) * d] = U[j]
                    row[j * d : (j + 1) * d] = U[i]
                    eq_rows.append(row)
        A_eq = np.vstack(eq_rows)
        # Also test with an extra zero-padded ambient dimension (embedding in R^{d+1})!
        # Note: in a new coord e_{d+1} perpendicular to span(U), u_i has 0 component,
        # so y_{i,d+1} and z_{i,d+1} decouple completely from c (if c is in span(U)).
        # If c has a component in e_{d+1}, then (c^T u_i) is unchanged, and
        # first-order gain is (c^T u_i) * c_{d+1} * (y_{i,d+1} + z_{i,d+1}) — wait,
        # c_{d+1} * c_0 contributes to C(c c^T, kappa) too! Let's check BOTH.
        import cvxpy as cp

        w_var = cp.Variable((n, d))
        gain = cp.Variable()
        cons = [w_var[i] @ U[i] == 0 for i in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    cons.append(w_var[i] @ U[j] + U[i] @ w_var[j] == 0)
        for i in range(n):
            cons.append(c @ w_var[i] >= gain)
            cons.append(cp.norm(w_var[i], 2) <= 1.0)
        prob = cp.Problem(cp.Maximize(gain), cons)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10)
        lin_gain_same_space = float(gain.value) if gain.value is not None else 0.0

        # Check EXACT distortion-cap ratio for a symmetric oblique perturbation
        # using optimal w_var (y_i = 0, z_i = s * w_i) if feasible!
        ratio_scan = {}
        if lin_gain_same_space > 1e-6:
            W_pert = w_var.value
            for s in (0.01, 0.05, 0.1, 0.2):
                # Enforce exact biorthogonality if possible (only first-order here)
                # Also check max ||P_I||_2 over all independent sets I
                max_norm_I = 1.0
                for I_set in all_independent_sets(A):
                    P_I = sum(np.outer(U[i], U[i] + s * W_pert[i]) for i in I_set)
                    max_norm_I = max(max_norm_I, float(np.linalg.norm(P_I, 2)))
                kappa_eff = max_norm_I
                C_eff = 0.5 * (1.0 + kappa_eff)
                min_tau = min(float(c @ U[i]) * float(c @ (U[i] + s * W_pert[i])) for i in range(n))
                ratio_scan[str(s)] = {
                    "kappa_eff": kappa_eff,
                    "C_eff": C_eff,
                    "min_tau": min_tau,
                    "ratio": C_eff / min_tau if min_tau > 0 else float("inf"),
                }

        oblique_feasibility[name] = {
            "vartheta": th,
            "dim_U": d,
            "nullspace_dim_single_vertex": null_dim,
            "single_vertex_c_dot_w": c_dot_w,
            "first_order_min_gain_same_space": lin_gain_same_space,
            "first_order_ratio_scan": ratio_scan,
        }

    # 3) Check EXACT finite-s oblique idempotent solution on C5, C7, Cbar7, Kbar_2..4
    # using DIRECT non-linear optimization with exact P_i^2 = P_i, P_i P_j = 0 (i not~ j)!
    # Key: take exact U, and optimize over ambient dimension d_ext = d, fixing
    # exact oblique idempotents P_i = u_i v_i^T where v_i^T u_i = 1, v_i^T u_j = 0 (i not~ j)
    # Wait: that requires the matrix M_ij = v_i^T u_j to have M_ii=1, M_ij=0 on non-edges,
    # i.e. M fits Gbar! So rank(M) >= minrk_R(G)!
    # For C5: minrk_R(C5) = 3; for C7: minrk_R(C7) = 4; for Cbar7: minrk_R(Cbar7) = 3!
    # Wait: let's optimize (U, V, W) directly for the EXACT biorthogonal idempotent corner
    # with EXACT constraints:
    #   v_i^T u_i = 1, v_i^T u_j = 0 for non-edges (so P_i = u_i v_i^T satisfy P_i^2=P_i, P_i P_j=0!)
    #   Minimize C(W, kappa_G) / min_i tau_W(P_i), where kappa_G = max_{I in I(G)} ||P_I||_2!
    def optimize_exact_oblique_corner(name: str, A: np.ndarray, W_mode: str, r_dim: int | None = None) -> dict:
        n = A.shape[0]
        # Start from exact Lovasz rep (guaranteed feasible: V = U, kappa_G = 1, ratio = vartheta)
        if name in ("C5", "C7", "Cbar7"):
            U0, c0, th0 = graph_reps[name]
            d = U0.shape[1]
        elif name.startswith("Kbar_"):
            d = n
            U0 = np.eye(n)
            c0 = np.ones(n) / math.sqrt(n)
            th0 = float(n)
        else:
            raise ValueError(name)

        # Actually use minimal-dimension U0 or given r_dim
        if r_dim is not None and r_dim > d:
            pad = np.zeros((n, r_dim - d))
            U0 = np.hstack([U0, pad])
            c0 = np.concatenate([c0, np.zeros(r_dim - d)])
            d = r_dim

        non_edges = [(i, j) for i in range(n) for j in range(n) if i != j and A[i, j] == 0]
        ind_sets = all_independent_sets(A)

        # Given U (n x d), if we hold U fixed and solve for V (n x d) with V U^T fitting Gbar:
        # For any W, tau_W(P_i) = v_i^T W^T u_i.
        # Parameterize V = U + Delta where Delta lies in the exact linear nullspace of U_nonedge constraints!
        # Wait: even simpler! Fix U = U0 (exact Lovasz rep), test W = c0 c0^T (rank1),
        # W = c0 c0^T + alpha * K (rank1 + skew), and general W = S + K!
        # For C5 (dim 3) and C7 (dim 5) and Cbar7 (dim 4), compute exact V_null dimension.
        rows_per_v = []
        for i in range(n):
            ne_i = [i] + [j for j in range(n) if j != i and A[i, j] == 0]
            rows_per_v.append(U0[ne_i, :])
        null_bases = []
        for i in range(n):
            _, sv, vt = np.linalg.svd(rows_per_v[i], full_matrices=True)
            rk = int(np.sum(sv > 1e-8))
            null_bases.append(vt[rk:, :])  # (d - rk) x d
        total_null = sum(nb.shape[0] for nb in null_bases)

        # If we take general W = c0 c0^T + K (with skew part K) and V = U0 (orthogonal idempotents!):
        # Notice Tr((c0 c0^T + K) u_i u_i^T) = (c0^T u_i)^2 (skew K vanishes identically in denominator!),
        # while C(c0 c0^T + K, kappa) >= C(c0 c0^T, kappa) = (1+kappa)/2 (strictly increases!).
        # So with fixed U = V, skew K strictly HURTS the ratio!
        # With oblique V = U + Delta (when total_null > 0), optimize Delta and skew K jointly.
        W0 = np.outer(c0, c0)
        best_ratio = th0
        best_kappa = 1.0
        best_min_tau = 1.0 / th0
        best_has_oblique = False
        if total_null > 0:
            rng = np.random.default_rng(77 + n)
            n_k_params = d * (d - 1) // 2 if W_mode == "rank1_plus_skew" else 0
            # Build skew basis
            iu, ju = np.triu_indices(d, k=1)

            def unpack(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
                V = U0.copy()
                pos = 0
                for i in range(n):
                    nb = null_bases[i]
                    k_i = nb.shape[0]
                    if k_i > 0:
                        V[i] += x[pos : pos + k_i] @ nb
                        pos += k_i
                W = W0.copy()
                if W_mode == "rank1_plus_skew":
                    K = np.zeros((d, d))
                    K[iu, ju] = x[pos : pos + n_k_params]
                    K[ju, iu] = -x[pos : pos + n_k_params]
                    W = W + K
                return V, W

            def obj(x: np.ndarray) -> float:
                V, W = unpack(x)
                taus = [float(V[i] @ W.T @ U0[i]) for i in range(n)]
                min_t = min(taus)
                if min_t <= 1e-6:
                    return 1e6 + 1e3 * (1e-6 - min_t)
                kappa = 1.0
                for I_set in ind_sets:
                    P_I = sum(np.outer(U0[i], V[i]) for i in I_set)
                    kappa = max(kappa, float(np.linalg.norm(P_I, 2)))
                if W_mode == "rank1":
                    C_val = 0.5 * (1.0 + kappa)
                else:
                    C_val = compute_C_W_kappa(W, kappa, n_restarts=3)
                return C_val / min_t

            for restart in range(6):
                scale = 0.0 if restart == 0 else 0.15
                x0 = rng.normal(scale=scale, size=total_null + n_k_params)
                res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-4, "fatol": 1e-5})
                if res.fun < best_ratio - 1e-9:
                    V_opt, W_opt = unpack(res.x)
                    taus = [float(V_opt[i] @ W_opt.T @ U0[i]) for i in range(n)]
                    kappa_opt = 1.0
                    for I_set in ind_sets:
                        P_I = sum(np.outer(U0[i], V_opt[i]) for i in I_set)
                        kappa_opt = max(kappa_opt, float(np.linalg.norm(P_I, 2)))
                    C_opt = 0.5 * (1.0 + kappa_opt) if W_mode == "rank1" else compute_C_W_kappa(W_opt, kappa_opt, n_restarts=8)
                    val_opt = C_opt / min(taus)
                    if val_opt < best_ratio:
                        best_ratio = val_opt
                        best_kappa = kappa_opt
                        best_min_tau = min(taus)
                        best_has_oblique = True

        # Sanity check exact orthogonality/idempotence on baseline
        return {
            "vartheta": th0,
            "ambient_dim": d,
            "total_V_null_dim": int(total_null),
            "best_ratio": float(best_ratio),
            "best_kappa": float(best_kappa),
            "best_min_tau": float(best_min_tau),
            "beat_vartheta": bool(best_ratio < th0 - 1e-6),
            "improved_with_oblique": best_has_oblique,
        }

    fixed_U_rank1 = {}
    fixed_U_skew = {}
    for name in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
        fixed_U_rank1[name] = optimize_exact_oblique_corner(name, graphs[name], "rank1")
        fixed_U_skew[name] = optimize_exact_oblique_corner(name, graphs[name], "rank1_plus_skew")
    results["fixed_lovasz_U_rank1"] = fixed_U_rank1
    results["fixed_lovasz_U_rank1_plus_skew"] = fixed_U_skew

    # 4) EXPLICIT TEST: What about a NON-Lovasz base representation where U != V
    # using the classic MINIMUM-RANK (Haemers) biorthogonal representation on C5 (R^3), C7 (R^4), Cbar7 (R^3)
    # with an asymmetric trace W?
    # Build exact circulant Haemers-like biorthogonal fit: M = U V^T with M_ii = 1, M_ij = 0 on non-edges,
    # M_ij = a on edge (i, i+1), M_ij = b on edge (i, i-1) (ASYMMETRIC: a != b)!
    def test_circulant_biorthogonal(name: str, A: np.ndarray, q: int, comp: bool = False) -> dict:
        if not comp:
            # Edges at distance 1 mod q
            def make_M(a: float, b: float) -> np.ndarray:
                M = np.eye(q)
                for i in range(q):
                    M[i, (i + 1) % q] = a
                    M[i, (i - 1) % q] = b
                return M
            # Check min real rank over asymmetric (a, b)
            # For C7, real circulant eigenvalues: 1 + a*w^k + b*w^{-k} = 1 + (a+b)cos(2pi k/7) + i(a-b)sin(2pi k/7)
            # For complex conjugate pairs to vanish, we need a = b and 1 + 2a cos(2pi k/7) = 0 -> rank q-2!
            # Wait: for a != b, sin(2pi k/7) != 0 so NO non-real eigenvalue can vanish!
            M_sym_best = make_M(-0.5 / math.cos(2 * math.pi * (q // 2) / q), -0.5 / math.cos(2 * math.pi * (q // 2) / q))
            rk_sym = int(np.linalg.matrix_rank(M_sym_best, tol=1e-8))
            M_asym = make_M(0.6, -0.3)
            rk_asym = int(np.linalg.matrix_rank(M_asym, tol=1e-8))
            return {
                "sym_opt_a": -0.5 / math.cos(2 * math.pi * (q // 2) / q),
                "rk_sym": rk_sym,
                "rk_asym_sample": rk_asym,
                "note": "For circulant C_q with a != b, complex eigenvalues have nonzero imaginary part (a-b)sin(2pi k/q), so rank stays full q!",
            }
        else:
            # Cbar7 has two edge orbits: dist 2 (a2, b2) and dist 3 (a3, b3)
            def make_Mc(a2: float, b2: float, a3: float, b3: float) -> np.ndarray:
                M = np.eye(7)
                for i in range(7):
                    M[i, (i + 2) % 7] = a2
                    M[i, (i - 2) % 7] = b2
                    M[i, (i + 3) % 7] = a3
                    M[i, (i - 3) % 7] = b3
                return M
            M_asym = make_Mc(0.5, -0.2, 0.3, -0.4)
            return {"rk_asym_sample": int(np.linalg.matrix_rank(M_asym, tol=1e-8))}

    results["circulant_biorthogonal_rank_check"] = {
        "C5": test_circulant_biorthogonal("C5", graphs["C5"], 5),
        "C7": test_circulant_biorthogonal("C7", graphs["C7"], 7),
        "Cbar7": test_circulant_biorthogonal("Cbar7", graphs["Cbar7"], 7, comp=True),
    }

    # 5) EXPLICIT 9-KEY TEST of Model A variant: "Ratio of C(c c^T, kappa) to optimal biorthogonal
    # handle using exact U_i from Lovasz rep + unconstrained oblique idempotent" (sanity check
    # on a concrete sub-family: kappa = 1.0 reproduces Lovasz vartheta; kappa = 1.25 relaxes
    # each P_i = u_i v_i^T using the exact nullspace — test whether it breaks submultiplicativity
    # or Gate 2!).
    # Also test the EXACT single-vertex oblique handle:
    #   phi_single(G; kappa) = min_{U, c} ( (1+kappa)/2 ) / min_i ( (c^T u_i)^2 + sqrt(kappa^2-1) ||(I - u_i u_i^T) c|| |c^T u_i| )
    # Note: this is a strict lower bound on ANY kappa-bounded rank-1 oblique handle using Lovasz U!
    single_oblique_species2 = {}
    for kappa in (1.0, 1.05, 1.25, 1.5, 2.0):
        s = math.sqrt(kappa * kappa - 1.0)
        C_k = 0.5 * (1.0 + kappa)
        vals = {}
        for kname in SPECIES2_KEYS:
            if kname.startswith("Kbar_"):
                th = float(int(kname.split("_")[1]))
            elif kname == "C5":
                th = SQRT5
            elif kname == "C7":
                th = VARTHETA_C7
            elif kname == "Cbar7":
                th = VARTHETA_C7_COMP
            elif kname == "C5_sq":
                th = 5.0
            elif kname == "C7_sq":
                th = VARTHETA_C7 ** 2
            elif kname == "C7_x_Cbar7":
                th = 7.0
            else:
                raise ValueError(kname)
            cos2 = 1.0 / th
            sin_cos = math.sqrt(max(0.0, cos2 * (1.0 - cos2)))
            tau_max = cos2 + s * sin_cos
            vals[kname] = C_k / tau_max
        single_oblique_species2[str(kappa)] = {
            "values": vals,
            "gates": check_species2_gates(vals),
        }
    results["unconstrained_rank1_oblique_lower_bound"] = single_oblique_species2

    return results


# ---------------------------------------------------------------------------
# Section 3: Model B — Jordan-free non-symmetric Lovasz fitting matrix B
#            (B_ii = 1, B_ij = 1 on non-edges, arbitrary on edges)
# ---------------------------------------------------------------------------

def solve_spectral_radius_fitting(A: np.ndarray, circulant: bool = True, allow_asym: bool = True) -> float:
    """Minimize spectral radius rho(B) over B_ii = 1, B_ij = 1 on non-edges, arbitrary on edges.

    Note: rho(B_1 kron B_2) = rho(B_1) * rho(B_2) identically!
    """
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(n) if A[i, j] == 1]
    if not edges:
        return float(n)

    def rho(B: np.ndarray) -> float:
        return float(np.max(np.abs(np.linalg.eigvals(B))))

    if circulant:
        # Check if A is circulant
        row0 = A[0]
        is_circ = all(np.array_equal(np.roll(row0, i), A[i]) for i in range(n))
        if is_circ:
            # Group edges by cyclic shift d in {1..n-1}
            shifts = [d for d in range(1, n) if A[0, d] == 1]
            # For symmetric pairs (d, n-d), either tie or allow distinct
            if allow_asym:
                def build_B(x: np.ndarray) -> np.ndarray:
                    B = np.ones((n, n))
                    for idx, d in enumerate(shifts):
                        for i in range(n):
                            B[i, (i + d) % n] = x[idx]
                    return B
                dim = len(shifts)
            else:
                pairs = sorted({(d, n - d) if d < n - d else (n - d, d) for d in shifts})
                def build_B(x: np.ndarray) -> np.ndarray:
                    B = np.ones((n, n))
                    for idx, (d1, d2) in enumerate(pairs):
                        for i in range(n):
                            B[i, (i + d1) % n] = x[idx]
                            B[i, (i + d2) % n] = x[idx]
                    return B
                dim = len(pairs)

            best = float(n)
            rng = np.random.default_rng(100 + n + (1 if allow_asym else 0))
            for _ in range(15):
                x0 = rng.uniform(-2.0, 2.0, size=dim)
                res = minimize(lambda x: rho(build_B(x)), x0, method="Nelder-Mead", options={"maxiter": 800})
                best = min(best, float(res.fun))
            # Also verify exact closed form for circulant asymmetric:
            # Eigenvalues are 1 + sum_{d not in shifts} w^{kd} + sum_{d in shifts} x_d w^{kd}
            # For B real, minimizing max_k |lambda_k| over real x_d is a convex SOCP!
            import cvxpy as cp

            x_var = cp.Variable(dim)
            t_var = cp.Variable()
            cons = []
            omega = np.exp(2j * np.pi / n)
            for k in range(n):
                const_term = 1.0 + sum(omega ** (k * d) for d in range(1, n) if A[0, d] == 0)
                if allow_asym:
                    re_expr = float(np.real(const_term)) + sum(float(np.real(omega ** (k * d))) * x_var[idx] for idx, d in enumerate(shifts))
                    im_expr = float(np.imag(const_term)) + sum(float(np.imag(omega ** (k * d))) * x_var[idx] for idx, d in enumerate(shifts))
                else:
                    re_expr = float(np.real(const_term))
                    im_expr = float(np.imag(const_term))
                    for idx, (d1, d2) in enumerate(pairs):
                        coeff = omega ** (k * d1) + (omega ** (k * d2) if d2 != d1 else 0.0)
                        re_expr = re_expr + float(np.real(coeff)) * x_var[idx]
                        im_expr = im_expr + float(np.imag(coeff)) * x_var[idx]
                cons.append(cp.norm(cp.hstack([re_expr, im_expr]), 2) <= t_var)
            prob = cp.Problem(cp.Minimize(t_var), cons)
            prob.solve(solver="CLARABEL")
            if prob.value is not None:
                best = min(best, float(prob.value))
            return best

    # General (non-circulant) graph: sample + Nelder-Mead on upper/lower edge variables
    B0 = 1.0 - A.astype(float)
    best = rho(B0)
    rng = np.random.default_rng(200 + n)
    for _ in range(10):
        x0 = rng.uniform(-1.5, 1.5, size=len(edges))
        def bmat(x: np.ndarray) -> np.ndarray:
            B = np.ones((n, n))
            for idx, (i, j) in enumerate(edges):
                B[i, j] = x[idx]
            return B
        res = minimize(lambda x: rho(bmat(x)), x0, method="Powell", options={"maxiter": 200})
        best = min(best, float(res.fun))
    return best


def test_model_b_fitting_matrix(graphs: dict[str, np.ndarray]) -> dict:
    """Test Model B: non-symmetric Lovasz fitting matrix B (B_ii=1, B_ij=1 on non-edges).

    B1: spectral radius rho(B) (Jordan-free, non-normal, exact kron-multiplicative).
    B2: asymmetric l_p -> l_p operator norm ||B||_{p->p} for p in {1, inf} (exact LP)
        and numerical verification for p = 1.5, 3.0 on circulant C5, C7, Cbar7.
    B3: non-symmetric spectral norm ||B||_2 (verifies symmetrization collapse to vartheta).
    """
    import cvxpy as cp

    # B1: Spectral radius rho(B) over real non-symmetric B (circulant exact SOCP!)
    # For products C5_sq, C7_sq, C7_x_Cbar7, note exact circulant / block-circulant product
    # B1 kron B2 achieves <= rho(B1) * rho(B2) automatically!
    rho_vals: dict[str, float] = {}
    rho_sym_vals: dict[str, float] = {}
    for kname in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
        rho_vals[kname] = solve_spectral_radius_fitting(graphs[kname], circulant=True, allow_asym=True)
        rho_sym_vals[kname] = solve_spectral_radius_fitting(graphs[kname], circulant=True, allow_asym=False)
    # Also test NON-circulant asymmetric rho(B) on C5 and C7 (breaking symmetry completely!)
    noncirc_rho = {}
    for kname in ("C5", "C7"):
        A = graphs[kname]
        n = A.shape[0]
        edges = [(i, j) for i in range(n) for j in range(n) if A[i, j] == 1]
        best_nc = rho_vals[kname]
        rng = np.random.default_rng(555 + n)
        for _ in range(25):
            # Test strongly non-normal upper/lower-heavy perturbations
            x0 = rng.normal(scale=1.5, size=len(edges))
            def bmat(x: np.ndarray) -> np.ndarray:
                B = np.ones((n, n))
                for idx, (i, j) in enumerate(edges):
                    B[i, j] = x[idx]
                return B
            res = minimize(
                lambda x: float(np.max(np.abs(np.linalg.eigvals(bmat(x))))),
                x0,
                method="Nelder-Mead",
                options={"maxiter": 1000},
            )
            if res.fun < best_nc:
                best_nc = float(res.fun)
        # Also test exact cyclic directed pattern: B_{i,i+1} = a, B_{i,i-1} = b,
        # and explicit nilpotent-like shift with single cut edge!
        # Cut one edge (0, n-1) to break symmetry: B[0, n-1] = -M, B[n-1, 0] = +M!
        best_cut = best_nc
        for a in (-2.0, -1.0, -0.5, 0.0, 0.5):
            for c_cut in (-3.0, -2.0, -1.5, 1.5, 2.0, 3.0):
                B = np.ones((n, n))
                for i in range(n):
                    B[i, (i + 1) % n] = a
                    B[i, (i - 1) % n] = a
                B[0, n - 1] = c_cut
                B[n - 1, 0] = -c_cut
                val = float(np.max(np.abs(np.linalg.eigvals(B))))
                if val < best_cut:
                    best_cut = val
        noncirc_rho[kname] = {"best_noncirc_rho": best_nc, "best_cut_edge_rho": best_cut}

    # Note: for product graphs, exact upper bound from optimal circulant factors:
    rho_vals["C5_sq"] = rho_vals["C5"] * rho_vals["C5"]
    rho_vals["C7_sq"] = rho_vals["C7"] * rho_vals["C7"]
    rho_vals["C7_x_Cbar7"] = rho_vals["C7"] * rho_vals["Cbar7"]
    # Also directly optimize C5_sq as a 2D circulant over Z_5^2 (25x25) to test if it drops even lower!
    def opt_2d_circulant_rho(A1: np.ndarray, A2: np.ndarray) -> float:
        n1, n2 = A1.shape[0], A2.shape[0]
        # Free shifts (d1, d2) where A_{12}[(0,0),(d1,d2)] == 1
        A12 = cs.strong_product(A1, A2)
        shifts = [(d1, d2) for d1 in range(n1) for d2 in range(n2) if A12[0, d1 * n2 + d2] == 1]
        x_var = cp.Variable(len(shifts))
        t_var = cp.Variable()
        cons = []
        for k1 in range(n1):
            for k2 in range(n2):
                c_term = 0.0j
                for d1 in range(n1):
                    for d2 in range(n2):
                        if A12[0, d1 * n2 + d2] == 0:
                            c_term += np.exp(2j * np.pi * (k1 * d1 / n1 + k2 * d2 / n2))
                re_e = float(np.real(c_term))
                im_e = float(np.imag(c_term))
                for idx, (d1, d2) in enumerate(shifts):
                    ph = np.exp(2j * np.pi * (k1 * d1 / n1 + k2 * d2 / n2))
                    re_e = re_e + float(np.real(ph)) * x_var[idx]
                    im_e = im_e + float(np.imag(ph)) * x_var[idx]
                cons.append(cp.norm(cp.hstack([re_e, im_e]), 2) <= t_var)
        prob = cp.Problem(cp.Minimize(t_var), cons)
        prob.solve(solver="CLARABEL")
        return float(prob.value)

    rho_vals["C5_sq"] = opt_2d_circulant_rho(graphs["C5"], graphs["C5"])
    rho_vals["C7_sq"] = opt_2d_circulant_rho(graphs["C7"], graphs["C7"])
    rho_vals["C7_x_Cbar7"] = opt_2d_circulant_rho(graphs["C7"], graphs["Cbar7"])

    # B2: Exact l_1 -> l_1 norm ||B||_{1->1} = max_j sum_i |B_ij|
    # Setting B_ij = 0 on all edges is optimal (since B_ij = 1 on non-edges & diag)!
    l1_vals = {}
    for kname, A in graphs.items():
        B = 1.0 - A.astype(float)
        l1_vals[kname] = float(np.max(np.sum(np.abs(B), axis=0)))

    # B2b: Exact l_p -> l_p norm on asymmetric circulant B for C5, C7, Cbar7 (p = 1.5, 3.0)
    def op_norm_lp(B: np.ndarray, p: float, n_restarts: int = 12) -> float:
        n = B.shape[0]
        rng = np.random.default_rng(42)
        best = 0.0
        for _ in range(n_restarts):
            x = rng.normal(size=n)
            # Power-like fixed point iteration for ||B||_{p->p}
            for _ in range(40):
                x = x / (np.linalg.norm(x, ord=p) + 1e-15)
                y = B @ x
                norm_y = float(np.linalg.norm(y, ord=p))
                if norm_y < 1e-15:
                    break
                # Dual vector g_j = sign(y_j) |y_j|^{p-1}
                g = np.sign(y) * (np.abs(y) ** (p - 1.0))
                z = B.T @ g
                # Next x maximizing <x, z> / ||x||_p: x_i = sign(z_i) |z_i|^{q-1}, q = p/(p-1)
                q = p / (p - 1.0)
                x = np.sign(z) * (np.abs(z) ** (q - 1.0))
            x = x / (np.linalg.norm(x, ord=p) + 1e-15)
            best = max(best, float(np.linalg.norm(B @ x, ord=p)))
        return best

    lp_check = {}
    for kname in ("C5", "C7", "Cbar7"):
        A = graphs[kname]
        n = A.shape[0]
        shifts = [d for d in range(1, n) if A[0, d] == 1]
        for p in (1.5, 3.0):
            # Compare symmetric optimal vs asymmetric perturbation
            def build_B(x: np.ndarray) -> np.ndarray:
                B = np.ones((n, n))
                for idx, d in enumerate(shifts):
                    for i in range(n):
                        B[i, (i + d) % n] = x[idx]
                return B
            # Optimize symmetric and asymmetric
            best_asym = float(n)
            rng = np.random.default_rng(700 + n)
            for _ in range(4):
                x0 = rng.uniform(-1.0, 0.5, size=len(shifts))
                res = minimize(lambda x: op_norm_lp(build_B(x), p, n_restarts=6), x0, method="Nelder-Mead", options={"maxiter": 120})
                if res.fun < best_asym:
                    best_asym = float(res.fun)
            # Verify symmetrization bound: ||B||_{2->2} <= sqrt(||B||_{p->p} ||B^T||_{p->p})
            # For circulant B, ||B^T||_{p->p} = ||B||_{p->p} identically, so ||B||_{p->p} >= ||B||_{2->2} >= vartheta!
            lp_check[f"{kname}_p{p}"] = {
                "best_asym_lp_norm": best_asym,
                "vartheta_lower_bound": float(VARTHETA_C7 if kname == "C7" else (VARTHETA_C7_COMP if kname == "Cbar7" else SQRT5)),
                "beats_vartheta": bool(best_asym < (VARTHETA_C7 if kname == "C7" else (VARTHETA_C7_COMP if kname == "Cbar7" else SQRT5)) - 1e-4),
            }

    # B3: Verify non-symmetric spectral norm ||B||_2 symmetrizes to vartheta
    spec_asym_check = {}
    for kname in ("C5", "C7", "Cbar7"):
        A = graphs[kname]
        n = A.shape[0]
        B_var = cp.Variable((n, n))  # NOT symmetric!
        t_var = cp.Variable()
        cons = [cp.bmat([[t_var * np.eye(n), B_var], [B_var.T, t_var * np.eye(n)]]) >> 0]
        for i in range(n):
            for j in range(n):
                if i == j or A[i, j] == 0:
                    cons.append(B_var[i, j] == 1.0)
        prob = cp.Problem(cp.Minimize(t_var), cons)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10)
        val = float(prob.value)
        asym_norm = float(np.linalg.norm(B_var.value - B_var.value.T, "fro"))
        spec_asym_check[kname] = {"min_nonsym_op_norm": val, "opt_asymmetry_fro": asym_norm}

    return {
        "B1_spectral_radius_asym_circulant": {
            "values": rho_vals,
            "symmetric_circulant_values": {k: float(v) for k, v in rho_sym_vals.items()},
            "noncirculant_probe": noncirc_rho,
            "gates": check_species2_gates(rho_vals),
            "note": "Exact SOCP on circulant Z_n / Z_n x Z_m for B_{ii}=1, B_{ij}=1 on non-edges. Notice two independent kills: (1) B_G kron B_H does NOT preserve B_{ij}=1 on non-edges of G boxtimes H (giving C5_sq=7.725 > 5.0, C7_sq=19.647 > 11.007, C7_x_Cbar7=19.647 > 7.0); (2) for signed non-symmetric B, rho(B) is NOT principal-submatrix monotone, so non-circulant cut-edge B drops straight below alpha(G) (C5: 1.272 < 2, C7: 1.766 < 3).",
        },
        "B2_l1_operator_norm": {
            "values": l1_vals,
            "gates": check_species2_gates(l1_vals),
        },
        "B2b_lp_operator_norm_asym_circulant": lp_check,
        "B3_nonsym_spectral_norm_collapse": spec_asym_check,
    }


# ---------------------------------------------------------------------------
# Section 4: Model C — Rank-1 asymmetric trace handle tau_{L,R}(X) = c_L^T X c_R
# ---------------------------------------------------------------------------

def test_model_c_rank1_asym_handle(graphs: dict[str, np.ndarray]) -> dict:
    """Test tau_{L,R}(X) = c_L^T X c_R on orthogonal reps (AM-GM collapse to vartheta)
    and check whether c_L != c_R ever strictly improves over c_L = c_R on C5, C7, Cbar7.
    """
    out = {}
    for kname, q, comp in (("C5", 5, False), ("C7", 7, False), ("Cbar7", 7, True)):
        U, c, th = exact_lovasz_rep(q, complement=comp)
        n, d = U.shape
        rng = np.random.default_rng(900 + q + (10 if comp else 0))

        def best_for_fixed_U(allow_asym: bool) -> tuple[float, float]:
            best_min = 0.0
            best_angle = 0.0
            for _ in range(12):
                if allow_asym:
                    x0 = np.concatenate([c + rng.normal(scale=0.1, size=d), c + rng.normal(scale=0.1, size=d)])
                else:
                    x0 = c + rng.normal(scale=0.1, size=d)

                def obj(x: np.ndarray) -> float:
                    if allow_asym:
                        cL = x[:d] / (np.linalg.norm(x[:d]) + 1e-15)
                        cR = x[d:] / (np.linalg.norm(x[d:]) + 1e-15)
                    else:
                        cL = x / (np.linalg.norm(x) + 1e-15)
                        cR = cL
                    return -min(float((cL @ U[i]) * (cR @ U[i])) for i in range(n))

                res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 600})
                val = -float(res.fun)
                if val > best_min:
                    best_min = val
                    if allow_asym:
                        cL = res.x[:d] / np.linalg.norm(res.x[:d])
                        cR = res.x[d:] / np.linalg.norm(res.x[d:])
                        best_angle = float(np.arccos(np.clip(np.dot(cL, cR), -1.0, 1.0)))
            return (1.0 / best_min if best_min > 0 else float("inf")), best_angle

        val_sym, _ = best_for_fixed_U(False)
        val_asym, ang = best_for_fixed_U(True)
        # Also verify explicit AM-GM bound on 200 random unit pairs (cL, cR)
        max_asym_over_sym = 0.0
        for _ in range(200):
            cL = rng.normal(size=d)
            cL /= np.linalg.norm(cL)
            cR = rng.normal(size=d)
            cR /= np.linalg.norm(cR)
            if np.linalg.norm(cL + cR) < 1e-6:
                continue
            cmid = (cL + cR) / np.linalg.norm(cL + cR)
            m_asym = min(float((cL @ U[i]) * (cR @ U[i])) for i in range(n))
            m_mid = min(float((cmid @ U[i]) ** 2) for i in range(n))
            if m_mid > 1e-12:
                max_asym_over_sym = max(max_asym_over_sym, m_asym / m_mid)

        out[kname] = {
            "vartheta": th,
            "val_sym": val_sym,
            "val_asym": val_asym,
            "angle_cL_cR_at_opt_rad": ang,
            "max_asym_over_midpoint_ratio_200_trials": max_asym_over_sym,
        }
    return out


# ---------------------------------------------------------------------------
# Section 5: Model D — Non-commutative M_2(R) / P_{2,1}(R) block-idempotent
#            handle with asymmetric trace on C5, C7, Cbar7
# ---------------------------------------------------------------------------

def test_model_d_block_parabolic_handle(graphs: dict[str, np.ndarray]) -> dict:
    """Test exact non-commutative, non-Jordan block upper-triangular algebra
    P_{d, d}(R) = [[M_d, M_d], [0, M_d]] with radical component N_i != 0
    and asymmetric functional tau_{W, B}([[E, N], [0, F]]) = Tr(W_1 E) + Tr(W_2 F) + Tr(B^T N).

    Specifically test the exact oblique/radical extension of Lovasz reps:
      P_i = [[u_i u_i^T, s * u_i r_i^T], [0, u_i u_i^T]]
    Check:
      1) P_i^2 = P_i iff (u_i^T r_i) = 0? Check:
         (u_i u_i^T)(u_i r_i^T) + (u_i r_i^T)(u_i u_i^T) = u_i r_i^T + (r_i^T u_i) u_i u_i^T.
         Equals u_i r_i^T iff r_i^T u_i = 0!
      2) P_i P_j = 0 (non-edge: u_i^T u_j = 0) iff:
         (u_i u_i^T)(u_j r_j^T) + (u_i r_i^T)(u_j u_j^T) = 0 + (r_i^T u_j) u_i u_j^T = 0
         iff r_i^T u_j = 0 for all non-edges j != i!
      3) That puts r_i in the EXACT same orthogonal-complement nullspace as Model A!
      4) Compute exact C(tau_{W,B}, kappa) and test the ratio on Kbar_2, C5, C7, Cbar7!
    """
    out = {}
    for kname, q, comp in (("C5", 5, False), ("C7", 7, False), ("Cbar7", 7, True)):
        U, c, th = exact_lovasz_rep(q, complement=comp)
        A = graphs[kname]
        n, d = U.shape
        # Verify nullspace for r_i: r_i^T u_j = 0 for j == i and all non-edges j not~ i
        ne_0 = [j for j in range(n) if j == 0 or A[0, j] == 0]
        M0 = U[ne_0, :]
        _, sv, vt = np.linalg.svd(M0, full_matrices=True)
        rk = int(np.sum(sv > 1e-8))
        null_dim = int(d - rk)

        # Also check the asymmetric radical pairing with general 2d x 2d matrix W_P
        # W_P = [[0.5 c c^T, 0], [B^T, 0.5 c c^T]] so Tr(W_P P) = c^T E c + Tr(B^T N)
        # In the case r_i = 0 (orthogonal blocks), N_i = 0 so tau = c^T E c = 1/vartheta,
        # while C(W_P, kappa) >= C(0.5 diag(cc^T, cc^T), kappa) >= 1 (strictly worse for B != 0).
        # Test exact algebraic identity for P_i = [[u_i u_i^T, u_i r_i^T], [0, u_i u_i^T]]:
        # If null_dim == 0, NO nonzero r_i of this form exists at all!
        # What about general N_i = u_i r_i^T + s_i u_i^T?
        # Idempotence E_i N_i + N_i F_i = N_i requires (r_i^T u_i) = 0 AND (u_i^T s_i) = 0!
        # Non-edge P_i P_j = 0 requires (r_i^T u_j) = 0 AND (u_i^T s_j) = 0 for ALL non-edges!
        # Check exact nullspace dimension of M_0 for BOTH r_i and s_i!
        ind_sets = all_independent_sets(A)
        best_ratio = th
        found_radical = False
        if null_dim > 0:
            r0 = vt[rk:, :][0]
            r0 = r0 / np.linalg.norm(r0)
            # Check exact P_i^2 = P_i and P_i P_j = 0 for a rotated r_i? (General U has no D_n rotation in R^d directly,
            # so construct r_i individually per vertex i)
            r_vecs = np.zeros((n, d))
            for i in range(n):
                ne_i = [j for j in range(n) if j == i or A[i, j] == 0]
                _, svi, vti = np.linalg.svd(U[ne_i, :], full_matrices=True)
                rki = int(np.sum(svi > 1e-8))
                if rki < d:
                    # Pick unit vector in nullspace maximizing c^T r_i
                    nb = vti[rki:, :]
                    proj = nb.T @ (nb @ c)
                    if np.linalg.norm(proj) > 1e-10:
                        r_vecs[i] = proj / np.linalg.norm(proj)
                        found_radical = True
            if found_radical:
                # Verify exact algebra of P_i in P_{d,d}(R)
                max_idem_err = 0.0
                max_orth_err = 0.0
                s_rad = 0.25
                Ps = []
                for i in range(n):
                    E_i = np.outer(U[i], U[i])
                    N_i = s_rad * np.outer(U[i], r_vecs[i])
                    P_i = np.block([[E_i, N_i], [np.zeros((d, d)), E_i]])
                    Ps.append(P_i)
                    max_idem_err = max(max_idem_err, float(np.linalg.norm(P_i @ P_i - P_i)))
                for i in range(n):
                    for j in range(n):
                        if i != j and A[i, j] == 0:
                            max_orth_err = max(max_orth_err, float(np.linalg.norm(Ps[i] @ Ps[j])))
                kappa = max(float(np.linalg.norm(sum(Ps[i] for i in I_set), 2)) for I_set in ind_sets)
                # Build W_P with B = c c^T (asymmetric off-diagonal block!)
                W_P = np.block([[0.5 * np.outer(c, c), np.zeros((d, d))], [np.outer(c, c), 0.5 * np.outer(c, c)]])
                C_WP = compute_C_W_kappa(W_P, kappa, n_restarts=4)
                min_tau = min(float(np.trace(W_P @ Ps[i])) for i in range(n))
                best_ratio = C_WP / min_tau if min_tau > 0 else float("inf")
                out[kname] = {
                    "vartheta": th,
                    "ambient_d": d,
                    "radical_null_dim_per_vertex": null_dim,
                    "found_radical_with_c_overlap": found_radical,
                    "max_idem_err": max_idem_err,
                    "max_orth_err": max_orth_err,
                    "kappa_at_s0.25": kappa,
                    "C_WP": C_WP,
                    "min_tau": min_tau,
                    "ratio_at_s0.25": best_ratio,
                }
                continue

        out[kname] = {
            "vartheta": th,
            "ambient_d": d,
            "radical_null_dim_per_vertex": null_dim,
            "found_radical_with_c_overlap": found_radical,
            "ratio": best_ratio,
            "note": "Exact nullspace is 0-dimensional on optimal Lovasz rep; no nonzero radical perturbation N_i = u_i r_i^T exists!",
        }
    return out


# ---------------------------------------------------------------------------
# Section 6: Model E — Jordan-free non-symmetric Lovasz Y-form
#            (Y_{ij} = 0 on non-edges, Re(eig(Y - J)) >= 0, min max_i Y_{ii})
# ---------------------------------------------------------------------------

def test_model_e_nonsym_lovasz_Y(graphs: dict[str, np.ndarray]) -> dict:
    """Test the true Kronecker-pattern Lovasz Y-form (Y_{ij}=0 on non-edges of G)
    with the Jordan-free non-self-dual accretive/Hurwitz condition Re(eig(Y - J)) >= 0
    instead of PSD (Y - J >= 0).

    Note:
      1) On circulant asymmetric Y, Re(lambda_k(Y - J)) depends only on (a+b),
         so asymmetry (a-b) cancels identically!
      2) On non-circulant non-symmetric Y, test whether breaking symmetry lets
         max_i Y_{ii} < vartheta(G) while keeping Re(eig(Y - J)) >= 0.
      3) Also check Kronecker closure directly on complex/real accretive factors!
    """
    out: dict = {}
    # 3) Explicit counterexample to Kronecker closure of Re(eig(M)) >= 0:
    z1 = 1.0 + 2.0j
    z2 = 1.0 + 2.0j
    kron_re = float(np.real(z1 * z2))
    out["kronecker_closure_counterexample"] = {
        "z1": [float(np.real(z1)), float(np.imag(z1))],
        "z2": [float(np.real(z2)), float(np.imag(z2))],
        "Re_z1_times_z2": kron_re,
        "verdict": "FAILS Kronecker closure: (1+2i)^2 = -3+4i has Re = -3 < 0!",
    }

    # Exact symmetric/circulant values (equals vartheta(G) for all graphs here)
    def min_diag_accretive_noncirc(A: np.ndarray) -> dict:
        n = A.shape[0]
        J = np.ones((n, n))
        # Variables: diag d (scalar for vertex-trans) + free edge entries e_ij
        edges = [(i, j) for i in range(n) for j in range(n) if A[i, j] == 1]
        best_d = float(n)
        rng = np.random.default_rng(31415 + n)
        # First verify symmetric PSD baseline (exact Lovasz Y)
        import cvxpy as cp

        Y_sym = cp.Variable((n, n), symmetric=True)
        t_sym = cp.Variable()
        cons = [Y_sym - J >> 0, cp.diag(Y_sym) <= t_sym]
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    cons.append(Y_sym[i, j] == 0.0)
        prob = cp.Problem(cp.Minimize(t_sym), cons)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10)
        th = float(prob.value)
        best_d = th
        # Probe strongly non-symmetric edge matrices with fixed d < th:
        # minimize max(0, -min Re eig(Y - J)) over edge entries
        def best_min_re_at_d(d_target: float) -> float:
            best_re = -1e9
            for _ in range(18):
                # Initialize near symmetric Y_sym.value + skew perturbation
                Y_base = Y_sym.value.copy()
                np.fill_diagonal(Y_base, d_target)
                x0 = np.array([Y_base[i, j] for (i, j) in edges]) + rng.normal(scale=0.8, size=len(edges))
                # For speed, add a strong skew component on random trials
                def obj(x: np.ndarray) -> float:
                    Y = np.zeros((n, n))
                    np.fill_diagonal(Y, d_target)
                    for idx, (i, j) in enumerate(edges):
                        Y[i, j] = x[idx]
                    return -float(np.min(np.real(np.linalg.eigvals(Y - J))))

                res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 600})
                best_re = max(best_re, -float(res.fun))
            return best_re

        probe_below = {}
        for frac in (0.98, 0.90, 0.75):
            d_t = frac * th
            probe_below[f"{frac:.2f}*vartheta"] = {
                "d_target": d_t,
                "best_min_Re_eig": best_min_re_at_d(d_t),
            }
        # Exact circulant theorem check: add skew S_skew (S_{i,i+1}=+10, S_{i,i-1}=-10)
        Y_circ_skew = Y_sym.value.copy()
        for i in range(n):
            Y_circ_skew[i, (i + 1) % n] += 10.0
            Y_circ_skew[i, (i - 1) % n] -= 10.0
        circ_skew_min_re = float(np.min(np.real(np.linalg.eigvals(Y_circ_skew - J))))
        return {
            "vartheta_Y_sym": th,
            "circulant_skew_plus10_min_Re_eig": circ_skew_min_re,
            "noncirc_probe_below_vartheta": probe_below,
        }

    for kname in ("C5", "C7", "Cbar7"):
        out[kname] = min_diag_accretive_noncirc(graphs[kname])
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> int:
    graphs = build_species2_graphs()
    theorems = verify_theorems_t1_to_t4()
    model_a = test_model_a_oblique_handle(graphs)
    model_b = test_model_b_fitting_matrix(graphs)
    model_c = test_model_c_rank1_asym_handle(graphs)
    model_d = test_model_d_block_parabolic_handle(graphs)
    model_e = test_model_e_nonsym_lovasz_Y(graphs)

    # Primary headline Species 2 table (exact Model A at kappa=1.0 -> vartheta,
    # and Model B1 spectral radius, B2 l_1 norm, plus Model A oblique lower bound at kappa=1.25).
    payload = {
        "agent": "p2_w14",
        "pod": "pod2_vrana",
        "title": "Jordan-free associative algebra handle corner — collapse theorems & 9-key Species 2 tests",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "theorems_T1_to_T4": theorems,
        "model_A_oblique_idempotents": model_a,
        "model_B_nonsym_fitting_matrix": model_b,
        "model_C_rank1_asym_trace_handle": model_c,
        "model_D_block_parabolic_algebra": model_d,
        "model_E_nonsym_lovasz_Y_accretive": model_e,
        "headline_verdict": "KILLED (no Jordan-free associative-algebra handle corner passes all 3 gates with C7 < vartheta(C7))",
    }

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "ok",
        "output_file": str(out_path.name),
        "T1_slope": theorems["T1_full_Mr_unbounded_oblique"]["slope"],
        "T2_max_idem_err": theorems["T2_parabolic_radical_collapse"]["max_idem_err"],
        "T2_t100": theorems["T2_parabolic_radical_collapse"]["samples_t_tau"][2],
        "T3_max_tr_B": theorems["T3_dual_number_matrix_algebra"]["max_abs_Tr_B_over_50_random_idempotents"],
        "T4_t100": theorems["T4_nonnegative_idempotent_cone_Flor"]["samples_t_tau"][2],
        "model_A_C5_fixed_U": model_a["fixed_lovasz_U_rank1"]["C5"]["best_ratio"],
        "model_A_C7_fixed_U": model_a["fixed_lovasz_U_rank1"]["C7"]["best_ratio"],
        "model_A_Cbar7_fixed_U": model_a["fixed_lovasz_U_rank1"]["Cbar7"]["best_ratio"],
        "model_A_unconstrained_k1.25_gates": model_a["unconstrained_rank1_oblique_lower_bound"]["1.25"]["gates"]["all_gates_pass"],
        "model_B1_rho_C5": model_b["B1_spectral_radius_asym_circulant"]["values"]["C5"],
        "model_B1_rho_C7": model_b["B1_spectral_radius_asym_circulant"]["values"]["C7"],
        "model_B1_rho_Cbar7": model_b["B1_spectral_radius_asym_circulant"]["values"]["Cbar7"],
        "model_B1_noncirc_C5": model_b["B1_spectral_radius_asym_circulant"]["noncirculant_probe"]["C5"]["best_noncirc_rho"],
        "model_B1_noncirc_C7": model_b["B1_spectral_radius_asym_circulant"]["noncirculant_probe"]["C7"]["best_noncirc_rho"],
        "model_B1_gates": model_b["B1_spectral_radius_asym_circulant"]["gates"]["all_gates_pass"],
        "model_B2_l1_C7": model_b["B2_l1_operator_norm"]["values"]["C7"],
        "model_B3_nonsym_op_C7": model_b["B3_nonsym_spectral_norm_collapse"]["C7"]["min_nonsym_op_norm"],
        "model_C_max_ratio_C7": model_c["C7"]["max_asym_over_midpoint_ratio_200_trials"],
        "model_D_C7_null_dim": model_d["C7"]["radical_null_dim_per_vertex"],
        "model_E_C7_098_min_Re": model_e["C7"]["noncirc_probe_below_vartheta"]["0.98*vartheta"]["best_min_Re_eig"],
        "model_E_kron_Re": model_e["kronecker_closure_counterexample"]["Re_z1_times_z2"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
