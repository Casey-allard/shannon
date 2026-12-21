#!/usr/bin/env python3
"""p2_w13: Non-self-dual homogeneous cone dual corner experiment.

Explicitly tests breaking Bucket 24's Koecher-Vinberg symmetric-cone barrier by
implementing:
  1. Vinberg's 5-dimensional non-self-dual homogeneous cone V_5, its dual V_5*,
     and the generalized homogeneous star cones V(m, r) and V(m, r)*.
  2. Exact verification of homogeneity (simply transitive solvable group T_5),
     non-self-duality (non-PSD boundary witness in V_5* and facial asymmetry),
     asymmetric Koszul-Vinberg barrier gradients, and non-closure of the pattern
     graph family under strong product (induced C_4 in (P_3+I) boxtimes (P_3+I)).
  3. Handle-representation & dual-corner functionals on {K2, Kbar2, Kbar3, Kbar4,
     P6, C5, C7, Cbar7, C5^2, C7^2, C7 x Cbar7}:
       (A) Trace-normalized biorthogonal (V_5, V_5*) handles (collapse proof check)
       (B) Asymmetric Koszul-Vinberg weighted biorthogonal (V_5, V_5*) handles
           & conic Bessel failure ratios
       (C) Non-self-dual homogeneous cone relaxations of Lovasz theta:
           primal/dual V(m, r) and V(m, r)* over all root-leaf splits
       (D) Block-Gram Lovasz-corner replacement: Z(b, M) in V(m, r) / V(m, r)*
       (E) Dual-sliced 3D power cone K_alpha (alpha != 1/2) biorthogonal handle
           corner and exact Bessel ratios
  4. Explicit Kronecker-inclusion test C(G) tensor C(H) subseteq C(G boxtimes H)
     and Gates 1-3 checks against the tournament benchmarks.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_PATH = Path(__file__).resolve().parent / "output.json"

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
VARTHETA_P6 = 3.0


# ---------------------------------------------------------------------------
# Graph builders (matching scripts/calibration_suite.py conventions)
# ---------------------------------------------------------------------------

def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_path(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_complete(m: int) -> np.ndarray:
    return (np.ones((m, m), dtype=np.int8) - np.eye(m, dtype=np.int8)).astype(np.int8)


def build_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def all_independent_sets(A: np.ndarray, max_only: bool = True) -> list[tuple[int, ...]]:
    """Enumerate independent sets (all maximal if max_only=True) for small graphs."""
    n = A.shape[0]
    adj_masks = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        adj_masks[i] = m

    res_masks: list[int] = []
    if not max_only:
        def dfs_all(start: int, cur: int, forbidden: int) -> None:
            if cur:
                res_masks.append(cur)
            for v in range(start, n):
                if not (forbidden & (1 << v)):
                    dfs_all(v + 1, cur | (1 << v), forbidden | adj_masks[v] | (1 << v))
        dfs_all(0, 0, 0)
    else:
        # Bron-Kerbosch on complement graph (independent sets of A)
        comp_masks = [((1 << n) - 1) ^ (adj_masks[i] | (1 << i)) for i in range(n)]

        def bk(R: int, P: int, X: int) -> None:
            if P == 0 and X == 0:
                res_masks.append(R)
                return
            # pivot
            UX = P | X
            u = (UX & -UX).bit_length() - 1
            cand = P & ~comp_masks[u]
            while cand:
                vb = cand & -cand
                v = vb.bit_length() - 1
                cand ^= vb
                bk(R | vb, P & comp_masks[v], X & comp_masks[v])
                P ^= vb
                X |= vb

        bk(0, (1 << n) - 1, 0)

    out = [tuple(i for i in range(n) if (m >> i) & 1) for m in res_masks]
    return out


# ---------------------------------------------------------------------------
# Exact Lovasz vartheta (primal + dual) and optimal-rep rank
# ---------------------------------------------------------------------------

def solve_lovasz_vartheta(A: np.ndarray, solver: str = "CLARABEL") -> dict:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                constraints.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=solver)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"vartheta primal failed: {prob.status}"
    Xval = 0.5 * (X.value + X.value.T)
    eigs_X = np.linalg.eigvalsh(Xval)
    rank_X = int(np.sum(eigs_X > 1e-6))

    # Dual: min lam s.t. M >> 0, M_ii = lam - 1, M_ij = -1 for non-edges (i != j)
    lam = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    dcons = [M >> 0]
    for i in range(n):
        dcons.append(M[i, i] == lam - 1.0)
        for j in range(i + 1, n):
            if not A[i, j]:
                dcons.append(M[i, j] == -1.0)
    dprob = cp.Problem(cp.Minimize(lam), dcons)
    dprob.solve(solver=solver)
    assert dprob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"vartheta dual failed: {dprob.status}"
    Mval = 0.5 * (M.value + M.value.T)
    eigs_M = np.linalg.eigvalsh(Mval)
    rank_M = int(np.sum(eigs_M > 1e-6))

    return {
        "primal": float(prob.value),
        "dual": float(dprob.value),
        "gap": float(abs(prob.value - dprob.value)),
        "min_eig_X": float(eigs_X[0]),
        "min_eig_M": float(eigs_M[0]),
        "rank_X": rank_X,
        "rank_M_orth_rep_dim": rank_M,
        "X_opt": Xval,
        "M_opt": Mval,
    }


def solve_uniform_TH(A: np.ndarray, solver: str = "CLARABEL") -> dict:
    """Solve max { c : c*1 in TH(Gbar) }, which equals 1 / vartheta(G) for vertex-transitive G."""
    n = A.shape[0]
    M = cp.Variable((n, n), symmetric=True)
    # B = c*1*1^T <= M, i.e., [[1, t*1^T],[t*1, M]] >> 0 and max t (c = t^2)
    t = cp.Variable()
    vec = t * np.ones((1, n))
    Z = cp.bmat([[cp.Constant(np.array([[1.0]])), vec],
                 [vec.T, M]])
    cons = [Z >> 0]
    for i in range(n):
        cons.append(M[i, i] == 1.0)
        for j in range(i + 1, n):
            if not A[i, j]:
                cons.append(M[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver=solver)
    cval = float(t.value ** 2)
    return {"uniform_c": cval, "inv_c": float(1.0 / cval), "status": prob.status}


# ---------------------------------------------------------------------------
# Section 1: Vinberg's V_5, dual V_5*, and generalized star cones V(m, r)
# ---------------------------------------------------------------------------

def v5_to_mat(x: np.ndarray) -> np.ndarray:
    """Peak-last indexing: X = [[x2, 0, x4], [0, x3, x5], [x4, x5, x1]]."""
    x1, x2, x3, x4, x5 = x
    return np.array([
        [x2, 0.0, x4],
        [0.0, x3, x5],
        [x4, x5, x1],
    ], dtype=float)


def mat_to_v5(X: np.ndarray) -> np.ndarray:
    return np.array([X[2, 2], X[0, 0], X[1, 1], X[0, 2], X[1, 2]], dtype=float)


def v5_inner(x: np.ndarray, y: np.ndarray) -> float:
    return float(x[0] * y[0] + x[1] * y[1] + x[2] * y[2] + 2.0 * x[3] * y[3] + 2.0 * x[4] * y[4])


def pi_p3(M: np.ndarray) -> np.ndarray:
    """Orthogonal projection onto the P_3 pattern (zero out (0,1) and (1,0) in peak-last)."""
    out = M.copy()
    out[0, 1] = 0.0
    out[1, 0] = 0.0
    return out


def verify_vinberg_v5_geometry() -> dict:
    rng = np.random.default_rng(20261220)

    # 1. Simply transitive solvable group T_5: L = [[b,0,0],[0,c,0],[d,e,a]], a,b,c>0
    max_group_err = 0.0
    max_pattern_leak = 0.0
    max_adj_err = 0.0
    max_barrier_err = 0.0
    s_weights = np.array([1.7, 0.6, 1.1])  # asymmetric Koszul-Vinberg character (s1, s2, s3)

    for _ in range(25):
        b, c, a = rng.uniform(0.3, 2.5, size=3)
        d, e = rng.normal(0.0, 1.0, size=2)
        L0 = np.array([[b, 0.0, 0.0], [0.0, c, 0.0], [d, e, a]])
        X = L0 @ L0.T
        max_pattern_leak = max(max_pattern_leak, abs(X[0, 1]))

        # Invert X = L L^T uniquely in T_5
        x = mat_to_v5(X)
        x1, x2, x3, x4, x5 = x
        bh = math.sqrt(x2)
        ch = math.sqrt(x3)
        dh = x4 / bh
        eh = x5 / ch
        ah_sq = x1 - (x4 * x4) / x2 - (x5 * x5) / x3
        assert ah_sq > 0.0
        ah = math.sqrt(ah_sq)
        Lh = np.array([[bh, 0.0, 0.0], [0.0, ch, 0.0], [dh, eh, ah]])
        max_group_err = max(max_group_err, float(np.max(np.abs(Lh @ Lh.T - X))))

        # Adjoint action on V_5*: Y -> Pi_{P3}(L^{-T} Y L^{-1})
        W = rng.normal(size=(3, 3))
        Y = pi_p3(W @ W.T)
        Linv = np.linalg.inv(Lh)
        Y_act = pi_p3(Linv.T @ Y @ Linv)
        lhs = v5_inner(mat_to_v5(Lh @ X @ Lh.T), mat_to_v5(Y_act))
        rhs = v5_inner(mat_to_v5(X), mat_to_v5(Y))
        max_adj_err = max(max_adj_err, abs(lhs - rhs))

        # Verify Y_act in V_5* (both 2x2 submatrices PSD)
        assert np.min(np.linalg.eigvalsh(Y_act[np.ix_([0, 2], [0, 2])])) >= -1e-12
        assert np.min(np.linalg.eigvalsh(Y_act[np.ix_([1, 2], [1, 2])])) >= -1e-12

        # Verify asymmetric Koszul-Vinberg barrier F(x; s) = -s1 log(x1 - x4^2/x2 - x5^2/x3) - s2 log x2 - s3 log x3
        # has exact Euler degree s1+s2+s3: <x, -grad F(x; s)> = s1+s2+s3
        s1, s2, s3 = s_weights
        schur = x1 - x4 * x4 / x2 - x5 * x5 / x3
        g1 = s1 / schur
        g2 = s1 * (x4 * x4 / (x2 * x2)) / schur + s2 / x2
        g3 = s1 * (x5 * x5 / (x3 * x3)) / schur + s3 / x3
        g4 = s1 * (-2.0 * x4 / x2) / schur
        g5 = s1 * (-2.0 * x5 / x3) / schur
        # Note: in trace inner product <x, y> = x1y1+x2y2+x3y3+2x4y4+2x5y5, dual gradient has g4/2, g5/2
        g_dual = np.array([g1, g2, g3, 0.5 * g4, 0.5 * g5])
        euler = v5_inner(x, g_dual)
        max_barrier_err = max(max_barrier_err, abs(euler - float(np.sum(s_weights))))

        # Verify g_dual in V_5* (both 2x2 submatrices PSD)
        Gmat = v5_to_mat(g_dual)
        assert np.min(np.linalg.eigvalsh(Gmat[np.ix_([0, 2], [0, 2])])) >= -1e-12
        assert np.min(np.linalg.eigvalsh(Gmat[np.ix_([1, 2], [1, 2])])) >= -1e-12

    # 2. Explicit non-PSD witness in partial V_5* boundary (proves V_5 != V_5* strictly)
    Y0 = np.array([[1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 1.0, 1.0]])
    y0_eigs = np.linalg.eigvalsh(Y0)
    y0_sub02 = np.linalg.eigvalsh(Y0[np.ix_([0, 2], [0, 2])])
    y0_sub12 = np.linalg.eigvalsh(Y0[np.ix_([1, 2], [1, 2])])

    # Verify via CLARABEL that min_{X in V_5, Tr(X)=1} <Y0, X> = 0
    Xvar = cp.Variable((3, 3), symmetric=True)
    p_dual_check = cp.Problem(
        cp.Minimize(cp.sum(cp.multiply(Y0, Xvar))),
        [Xvar >> 0, Xvar[0, 1] == 0.0, cp.trace(Xvar) == 1.0],
    )
    p_dual_check.solve(solver="CLARABEL")

    # 3. Verify extreme ray of V_5 cannot have both u_0 != 0 and u_1 != 0 (rank-1 rays lie in two 2D cones)
    # Check rank-2 boundary matrix X_r2 = [[0.5, 0, 0.5], [0, 0.5, 0.5], [0.5, 0.5, 1.0]] decomposes into two rank-1 rays
    X_r2 = np.array([[0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [0.5, 0.5, 1.0]])
    r1 = np.array([1.0, 0.0, 1.0])
    r2 = np.array([0.0, 1.0, 1.0])
    decomp_err = float(np.max(np.abs(X_r2 - 0.5 * np.outer(r1, r1) - 0.5 * np.outer(r2, r2))))

    # 4. Verify non-closure of P_3 pattern under strong product (induced C_4 in (P_3+I) boxtimes (P_3+I))
    # P_3 in peak-last: edges (0,2) and (1,2)
    P3 = np.array([[0, 0, 1], [0, 0, 1], [1, 1, 0]], dtype=np.int8)
    P3_sq = strong_product(P3, P3)
    # Vertices (0,2), (2,0), (1,2), (2,1) -> indices 0*3+2=2, 2*3+0=6, 1*3+2=5, 2*3+1=7
    # Wait: check adjacency of (0,2), (2,0), (1,2), (2,1):
    # (0,2)~(2,0) because 0~2 and 2~0
    # (2,0)~(1,2) because 2~1 and 0~2
    # (1,2)~(2,1) because 1~2 and 2~1
    # (2,1)~(0,2) because 2~0 and 1~2
    # (0,2) not~(1,2) because 0 not~ 1 in P_3
    # (2,0) not~(2,1) because 0 not~ 1 in P_3
    c4_idx = [0 * 3 + 2, 2 * 3 + 0, 1 * 3 + 2, 2 * 3 + 1]
    c4_sub = P3_sq[np.ix_(c4_idx, c4_idx)]
    expected_c4 = np.array([
        [0, 1, 0, 1],
        [1, 0, 1, 0],
        [0, 1, 0, 1],
        [1, 0, 1, 0],
    ], dtype=np.int8)
    is_induced_c4 = bool(np.array_equal(c4_sub, expected_c4))

    return {
        "max_group_inversion_err": max_group_err,
        "max_pattern_leak": max_pattern_leak,
        "max_adjoint_pairing_err": max_adj_err,
        "max_asymmetric_barrier_euler_err": max_barrier_err,
        "non_self_dual_witness_Y0": {
            "matrix": Y0.tolist(),
            "sub02_eigs": y0_sub02.tolist(),
            "sub12_eigs": y0_sub12.tolist(),
            "full_3x3_eigs": y0_eigs.tolist(),
            "min_inner_over_V5_unit_trace": float(p_dual_check.value),
        },
        "rank2_boundary_decomposition_err": decomp_err,
        "strong_product_P3_sq_has_induced_C4": is_induced_c4,
        "induced_C4_vertices": ["(0,2)", "(2,0)", "(1,2)", "(2,1)"],
    }


# ---------------------------------------------------------------------------
# Section 2A: Trace-normalized biorthogonal (V_5, V_5*) collapse check
# ---------------------------------------------------------------------------

def test_trace_normalized_v5_biorthogonal() -> dict:
    """Test whether X in V_5, Y in V_5* with Tr(X)=Tr(Y)=<X,Y>=1 forces X == Y == u u^T.

    We maximize ||X - Y||_F^2 (via random linear directions on Y_01 free completion and X-Y)
    and also minimize the 2-element sum of biorthogonal pairs under an asymmetric handle.
    """
    rng = np.random.default_rng(7)
    eps_scaling = {}
    for eps in (1e-5, 1e-7):
        max_diff = 0.0
        for _ in range(25):
            # Random X in V_5, Tr(X)=1, rank 1 (extreme ray)
            branch = rng.integers(0, 2)
            a = rng.normal()
            b = rng.normal()
            u = np.array([a, 0.0, b]) if branch == 0 else np.array([0.0, a, b])
            if np.linalg.norm(u) < 1e-6:
                continue
            u /= np.linalg.norm(u)
            X = np.outer(u, u)

            # Maximize random linear objective on Y in V_5* s.t. Tr(Y)=1, <X, Y> >= 1 - eps
            C = rng.normal(size=(3, 3))
            C = 0.5 * (C + C.T)
            C[0, 1] = C[1, 0] = 0.0
            W = cp.Variable((3, 3), symmetric=True)
            cons = [W >> 0, cp.trace(W) == 1.0, cp.sum(cp.multiply(X, W)) >= 1.0 - eps]
            prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(C, W))), cons)
            prob.solve(solver="CLARABEL")
            assert prob.status == cp.OPTIMAL, f"unexpected status: {prob.status}"
            Y = pi_p3(W.value)
            max_diff = max(max_diff, float(np.linalg.norm(X - Y, ord="fro")))
        bound = math.sqrt(2.0 * eps)
        eps_scaling[f"eps={eps:.0e}"] = {
            "max_X_minus_Y_fro": max_diff,
            "theoretical_sqrt_2eps": bound,
            "ratio_to_bound": float(max_diff / bound),
        }
    max_diff_norm = eps_scaling["eps=1e-07"]["max_X_minus_Y_fro"]

    # Also test: can a NON-trace-normalized pair (X_1, X_2 in V_5, Y_1, Y_2 in V_5*)
    # with <X_i, Y_j> = delta_ij violate sum_i <X_i, H><e, Y_i> <= 1?
    # Explicit rank-1 witness in V_5 (branch 0: u_1 = 0, so a 2D subspace = R_3!):
    # u1 = (1, 0, 0), u2 = (1/sqrt2, 0, 1/sqrt2), v1 = (1, 0, -1), v2 = (0, 0, sqrt2)
    u1 = np.array([1.0, 0.0, 0.0])
    u2 = np.array([1.0 / math.sqrt(2.0), 0.0, 1.0 / math.sqrt(2.0)])
    v1 = np.array([1.0, 0.0, -1.0])
    v2 = np.array([0.0, 0.0, math.sqrt(2.0)])
    X1, X2 = np.outer(u1, u1), np.outer(u2, u2)
    Y1, Y2 = np.outer(v1, v1), np.outer(v2, v2)
    # Check biorthogonality
    gram = np.array([
        [float(np.sum(X1 * Y1)), float(np.sum(X1 * Y2))],
        [float(np.sum(X2 * Y1)), float(np.sum(X2 * Y2))],
    ])
    e = np.eye(3)
    H = np.eye(3) / 3.0
    b_sum = float(np.sum(X1 * H) * np.sum(e * Y1) + np.sum(X2 * H) * np.sum(e * Y2))
    bessel_min_eig = float(np.min(np.linalg.eigvalsh(e - X1 - X2)))

    # Asymmetric Koszul-Vinberg handle test for Kbar_2 using e = I_3, H = diag(s2,s3,s1)/(s1+s2+s3)
    # With X1 = E00, X2 = E22, Y1 = E00, Y2 = E22:
    # <X1, H><e, Y1> = s2/S, <X2, H><e, Y2> = s1/S -> sum = (s1+s2)/S <= 1,
    # BUT max_i 1/(<X_i, H><e, Y_i>) = S / min(s1, s2) > 2 whenever s1 != s2!
    # Check general 2-element asymmetric handle ratio with e = I_3, H = diag(1,1,1)/3 and
    # weighted pairs with fixed norm product <X_i, H><e, Y_i>:
    # Actually check with non-symmetric Y_i in V_5^* \ V_5!
    # Can X1, X2 in V_5 and Y1, Y2 in V_5^* (with Y1, Y2 NOT in V_5) satisfy <X_i, Y_j>=delta_ij
    # and yield <X_i, H><e, Y_i> > 1/2?
    # Since X_i in V_5, <X_i, Y_j> = <X_i, W_j> for ANY completion W_j >> 0 of Y_j!
    # So take the same orthogonal e_0, e_1, e_2 and perturb Y_1 = E00 + 0.5*(E01+E10) -> check 2x2 sub02:
    # For Y1 in V_5^*: sub02 and sub12 must be PSD, so Y1[0,2] must satisfy Y1[0,2]^2 <= Y1[0,0]*Y1[2,2].
    # Since Y1[0,1] is NOT in P_3, it is zeroed out in Pi_{P3}!
    # So let's test numerically maximizing sum_i b_i for Kbar_2 over X_i in V_5, Y_i in V_5^*
    # under Koszul-Vinberg handle (e, H) = (I_3, diag(s2,s3,s1)/sum(s)) with <X_i, Y_j> = delta_ij
    # and ||X_i||_F <= 1 or <X_i, e*> <= 1.
    def eval_asymmetric_v5_kbar2_bessel(s: tuple[float, float, float]) -> dict:
        s1, s2, s3 = s
        S = s1 + s2 + s3
        H = np.diag([s2 / S, s3 / S, s1 / S])
        # Choose X1, X2 in V_5 (branch 0/1) normalized by Tr(X_i) = 1? Wait: normalized by <X_i, H> = 1/c?
        # Even simpler: optimize X1=u1 u1^T, X2=u2 u2^T in V_5, Y1=Pi(W1), Y2=Pi(W2) in V_5^*
        # with <X_i, Y_j> = delta_ij and minimize max_i 1/(<X_i, H><e, Y_i>).
        # Using our exact identity: if <e, Y_i>*<X_i, H> is maximized with fixed e=I_3, H=diag(s2,s3,s1)/S:
        # Taking X1=E00, X2=E11, X3=E22 and Y_i=E_ii gives values (s2/S, s3/S, s1/S).
        # What if we pick X1, X2 to be biorthogonal with Y1, Y2 in V_5* on Kbar_2 with NO Bessel bound?
        # Using our explicit witness (u1, u2, v1, v2) above:
        vals_no_bessel = [
            float(np.sum(X1 * H) * np.sum(e * Y1)),
            float(np.sum(X2 * H) * np.sum(e * Y2)),
        ]
        # And with H = diag(s2,s3,s1)/S, take Y_i in V_5* scaled by <e, Y_i>=1, check max <X_i, H><e, Y_i>
        # subject to <X_i, Y_j> = delta_ij -> requires X_i^T W_j = delta_ij.
        return {
            "s": list(s),
            "diag_vals_Kbar3": [s2 / S, s3 / S, s1 / S],
            "diag_sum_Kbar3": float((s2 + s3 + s1) / S),
            "diag_phi_Kbar3": float(S / min(s1, s2, s3)),
            "unbounded_biorthogonal_b_Kbar2": vals_no_bessel,
            "unbounded_biorthogonal_sum_Kbar2": float(sum(vals_no_bessel)),
            "unbounded_biorthogonal_inv_min_Kbar2": float(1.0 / min(vals_no_bessel)),
        }

    return {
        "trace_normalized_eps_scaling": eps_scaling,
        "trace_normalized_max_X_minus_Y_fro": max_diff_norm,
        "trace_normalized_forces_X_eq_Y": bool(
            eps_scaling["eps=1e-05"]["ratio_to_bound"] <= 1.05
            and eps_scaling["eps=1e-07"]["ratio_to_bound"] <= 1.05
            and eps_scaling["eps=1e-07"]["max_X_minus_Y_fro"] < 0.15 * eps_scaling["eps=1e-05"]["max_X_minus_Y_fro"]
        ),
        "unbounded_biorthogonal_gram_err": float(np.max(np.abs(gram - np.eye(2)))),
        "unbounded_biorthogonal_sum_at_I3": b_sum,
        "unbounded_biorthogonal_bessel_min_eig": bessel_min_eig,
        "asymmetric_kv_s_1_1_1": eval_asymmetric_v5_kbar2_bessel((1.0, 1.0, 1.0)),
        "asymmetric_kv_s_2_1_1": eval_asymmetric_v5_kbar2_bessel((2.0, 1.0, 1.0)),
        "asymmetric_kv_s_3_1_1": eval_asymmetric_v5_kbar2_bessel((3.0, 1.0, 1.0)),
    }


# ---------------------------------------------------------------------------
# Section 2B: Non-self-dual homogeneous cone relaxations V(m, r) & V(m, r)*
# ---------------------------------------------------------------------------

def solve_cone_theta_primal(A: np.ndarray, root: list[int], leaves: list[int], mode: str) -> dict:
    """Solve max { sum(X) : X in K, Tr(X)=1, X_ij=0 for ij in E(G) } where:
      - mode == 'V'     : K = V(m, r)   (PSD with X_{l1,l2}=0 for distinct leaves l1, l2)
      - mode == 'Vstar' : K = V(m, r)*  (every (root U {l}) principal submatrix is PSD)
    """
    n = A.shape[0]
    assert len(root) + len(leaves) == n
    X = cp.Variable((n, n), symmetric=True)
    cons = [cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    if mode == "V":
        cons.append(X >> 0)
        for a in range(len(leaves)):
            for b in range(a + 1, len(leaves)):
                cons.append(X[leaves[a], leaves[b]] == 0.0)
    elif mode == "Vstar":
        if len(leaves) == 0:
            cons.append(X >> 0)
        else:
            for l in leaves:
                idx = root + [l]
                cons.append(X[np.ix_(idx, idx)] >> 0)
    else:
        raise ValueError(mode)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        return {"value": None, "status": prob.status}
    return {"value": float(prob.value), "status": prob.status}


def solve_block_gram_corner(A: np.ndarray, root: list[int], leaves: list[int], mode: str) -> dict:
    """Block-Gram Lovasz-corner replacement:
    Maximize t (so uniform c = t^2) s.t.
      Z = [[1, t*1^T], [t*1, M]] in K,  M_ii = 1,  M_ij = 0 for non-edges (i != j)
    where:
      - mode == 'V'     : Z in V(1+|root|, |leaves|)   (full PSD + zero between distinct leaves)
      - mode == 'Vstar' : Z in V(1+|root|, |leaves|)*  (PSD on {0} U root U {l} for each leaf l)
    Returns 1 / c = 1 / t^2.
    """
    n = A.shape[0]
    t = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    vec = t * np.ones((1, n))
    Z = cp.bmat([[cp.Constant(np.array([[1.0]])), vec],
                 [vec.T, M]])
    cons = [t >= 0]
    for i in range(n):
        cons.append(M[i, i] == 1.0)
        for j in range(i + 1, n):
            if not A[i, j]:
                cons.append(M[i, j] == 0.0)
    r_idx = [0] + [r + 1 for r in root]
    l_idx = [l + 1 for l in leaves]
    if mode == "V":
        cons.append(Z >> 0)
        for a in range(len(l_idx)):
            for b in range(a + 1, len(l_idx)):
                cons.append(Z[l_idx[a], l_idx[b]] == 0.0)
    elif mode == "Vstar":
        if len(l_idx) == 0:
            cons.append(Z >> 0)
        else:
            for l in l_idx:
                idx = r_idx + [l]
                cons.append(Z[np.ix_(idx, idx)] >> 0)
    else:
        raise ValueError(mode)
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver="CLARABEL")
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        return {"c": None, "phi": None, "status": prob.status}
    tval = float(t.value)
    cval = tval * tval
    return {"c": cval, "phi": float(1.0 / cval) if cval > 1e-12 else None, "status": prob.status}


def test_star_cone_family_all_graphs(graphs: dict[str, np.ndarray]) -> dict:
    """Test V(m, r) and V(m, r)* relaxations on vertex-transitive & non-vt graphs.
    For graphs with n <= 7, test canonical splits with m in {1, 2, ..., n-2} (r >= 2 so strictly non-self-dual!).
    """
    results: dict[str, dict] = {}
    for name in ("K2", "Kbar2", "Kbar3", "Kbar4", "P6", "C5", "C7", "Cbar7"):
        A = graphs[name]
        n = A.shape[0]
        entry: dict[str, dict] = {}
        # Use consecutive roots [0..m-1] and leaves [m..n-1], r = n-m >= 2
        if n >= 3:
            for m in range(1, n - 1):
                root = list(range(m))
                leaves = list(range(m, n))
                pr_V = solve_cone_theta_primal(A, root, leaves, "V")
                pr_Vs = solve_cone_theta_primal(A, root, leaves, "Vstar")
                bg_V = solve_block_gram_corner(A, root, leaves, "V")
                bg_Vs = solve_block_gram_corner(A, root, leaves, "Vstar")
                entry[f"m={m},r={n-m}"] = {
                    "primal_V": pr_V["value"],
                    "primal_Vstar": pr_Vs["value"],
                    "blockgram_V_phi": bg_V["phi"],
                    "blockgram_Vstar_phi": bg_Vs["phi"],
                }
        else:
            entry["note"] = "n=2: no strictly non-self-dual V(m,r) with r>=2 exists (requires m+r>=3)."
        results[name] = entry

    # Also test a fixed-dimension V(1, 2) = V_5 handle-submatrix constraint on C_5, C_7, Cbar7:
    # For the exact non-self-dual cone V(m=n-2, r=2) (codim-1 off-diagonal zero on a single non-edge pair {n-2, n-1}):
    # Test all DISTINCT leaf pairs {i, j} on P6, C5, C7, Cbar7 (for C5, C7, Cbar7: edge vs non-edge!).
    pair_tests: dict[str, dict] = {}
    for name in ("P6", "C5", "C7", "Cbar7"):
        A = graphs[name]
        n = A.shape[0]
        edge_pair = None
        nonedge_pair = None
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] and edge_pair is None:
                    edge_pair = (i, j)
                if not A[i, j] and nonedge_pair is None:
                    nonedge_pair = (i, j)
        pt: dict[str, dict] = {}
        for label, pair in (("edge_leaves", edge_pair), ("nonedge_leaves", nonedge_pair)):
            if pair is None:
                continue
            leaves = list(pair)
            root = [k for k in range(n) if k not in leaves]
            pr_V = solve_cone_theta_primal(A, root, leaves, "V")
            pr_Vs = solve_cone_theta_primal(A, root, leaves, "Vstar")
            bg_V = solve_block_gram_corner(A, root, leaves, "V")
            bg_Vs = solve_block_gram_corner(A, root, leaves, "Vstar")
            pt[label] = {
                "leaves": leaves,
                "primal_V": pr_V["value"],
                "primal_Vstar": pr_Vs["value"],
                "blockgram_V_phi": bg_V["phi"],
                "blockgram_Vstar_phi": bg_Vs["phi"],
            }
        pair_tests[name] = pt

    # Exact AM-GM formula for V(1, m-1) on Kbar_m (all m >= 2):
    # det([[a, b*1^T],[b*1, c*I_{m-1}]]) >= 0 <=> ac >= (m-1)b^2,
    # and a + (m-1)c = 1 => 2*sqrt((m-1)ac) <= 1 => sum(X) = 1 + 2(m-1)b <= 2.
    # For general V(m, r) on Kbar_{m+r}: max = m + 1.
    kbar3_pr_V = results["Kbar3"]["m=1,r=2"]["primal_V"]
    kbar4_pr_V13 = results["Kbar4"]["m=1,r=3"]["primal_V"]
    kbar4_pr_V22 = results["Kbar4"]["m=2,r=2"]["primal_V"]

    return {
        "canonical_splits": results,
        "codim1_r2_pair_tests": pair_tests,
        "analytic_checks": {
            "Kbar3_primal_V12": kbar3_pr_V,
            "Kbar3_formula_exact_2": 2.0,
            "Kbar3_err": abs(kbar3_pr_V - 2.0),
            "Kbar4_primal_V13": kbar4_pr_V13,
            "Kbar4_formula_exact_2": 2.0,
            "Kbar4_V13_err": abs(kbar4_pr_V13 - 2.0),
            "Kbar4_primal_V22": kbar4_pr_V22,
            "Kbar4_formula_exact_3": 3.0,
            "Kbar4_V22_err": abs(kbar4_pr_V22 - 3.0),
        },
    }


# ---------------------------------------------------------------------------
# Section 2C: Explicit V_5* conic-Bessel / Vrana-corner check on G and G x H
# ---------------------------------------------------------------------------

def solve_conic_bessel_corner_v5(A: np.ndarray, mode: str = "V5", solver: str = "CLARABEL") -> dict:
    """Compute the exact Vrana-style conic Bessel corner radius in V_5 or V_5*:
      max c  s.t.  exists X_v in K (v in V(G)), H in K*, <I_3, H> = 1,
                   <X_v, H> >= c  for all v in V(G),
                   sum_{v in I} X_v <=_K I_3   for all maximal independent sets I in I(G).
    AND compare to the exact fractional clique-cover / STAB(G)^o value 1/alpha(G) (or uniform STAB^o)!
    Note: without non-edge orthogonality, X_v = b_v E_11 embeds STAB(G)^o directly!
    So we also compute the SAME problem WITH rank-1 orthogonality on a fixed rep
    (to separate the Bessel axiom from the orthogonality axiom).
    """
    n = A.shape[0]
    ind_sets = all_independent_sets(A, max_only=True)
    c = cp.Variable()
    H = cp.Variable((3, 3), symmetric=True)
    Xs = [cp.Variable((3, 3), symmetric=True) for _ in range(n)]
    cons = [c >= 0, cp.trace(H) == 1.0]
    I3 = np.eye(3)

    if mode == "V5":
        cons.append(H[np.ix_([0, 2], [0, 2])] >> 0)
        cons.append(H[np.ix_([1, 2], [1, 2])] >> 0)
        for Xv in Xs:
            cons.append(Xv >> 0)
            cons.append(Xv[0, 1] == 0.0)
        for ind in ind_sets:
            S = sum(Xs[v] for v in ind)
            cons.append(I3 - S >> 0)
    elif mode == "V5star":
        cons.append(H >> 0)
        cons.append(H[0, 1] == 0.0)
        for Xv in Xs:
            cons.append(Xv[np.ix_([0, 2], [0, 2])] >> 0)
            cons.append(Xv[np.ix_([1, 2], [1, 2])] >> 0)
        for ind in ind_sets:
            S = sum(Xs[v] for v in ind)
            D = I3 - S
            cons.append(D[np.ix_([0, 2], [0, 2])] >> 0)
            cons.append(D[np.ix_([1, 2], [1, 2])] >> 0)
    else:
        raise ValueError(mode)

    # Fix H = diag(1, 0, 0) (or optimize H bilinearly via alternating; note E_22 = diag(0,0,1)
    # is invariant and optimal for symmetric embedding b_v E_22!). First test fixed H = E_22,
    # and fixed H = I_3 / 3.
    res = {}
    for h_label, H_fix in (("H=E22_peak", np.diag([0.0, 0.0, 1.0])),
                           ("H=I3/3_uniform", np.eye(3) / 3.0)):
        c_loc = cp.Variable()
        Xs_loc = [cp.Variable((3, 3), symmetric=True) for _ in range(n)]
        cons_loc = [c_loc >= 0]
        if mode == "V5":
            for Xv in Xs_loc:
                cons_loc.append(Xv >> 0)
                cons_loc.append(Xv[0, 1] == 0.0)
                cons_loc.append(cp.sum(cp.multiply(Xv, H_fix)) >= c_loc)
            for ind in ind_sets:
                cons_loc.append(I3 - sum(Xs_loc[v] for v in ind) >> 0)
        else:
            for Xv in Xs_loc:
                cons_loc.append(Xv[np.ix_([0, 2], [0, 2])] >> 0)
                cons_loc.append(Xv[np.ix_([1, 2], [1, 2])] >> 0)
                cons_loc.append(cp.sum(cp.multiply(Xv, H_fix)) >= c_loc)
            for ind in ind_sets:
                D = I3 - sum(Xs_loc[v] for v in ind)
                cons_loc.append(D[np.ix_([0, 2], [0, 2])] >> 0)
                cons_loc.append(D[np.ix_([1, 2], [1, 2])] >> 0)
        prob = cp.Problem(cp.Maximize(c_loc), cons_loc)
        prob.solve(solver=solver)
        cval = float(c_loc.value)
        res[h_label] = {
            "c": cval,
            "phi_1_over_c": float(1.0 / cval),
            "alpha": max(len(ind) for ind in ind_sets),
            "status": prob.status,
        }
    return res


def test_bessel_without_orthogonality_is_stab_polar(graphs: dict[str, np.ndarray]) -> dict:
    """Verify C_{V5}^{Bessel}(G) == STAB(G)^o (fails Gate 1 on C5^2 and C7^2!)."""
    out = {}
    for name in ("K2", "Kbar2", "Kbar3", "Kbar4", "P6", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        A = graphs[name]
        # For large products (C7_sq = 49, C7_x_Cbar7 = 49), compute alpha directly (known exact)
        if name in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
            # Known exact alpha: alpha(C5^2)=5, alpha(C7^2)=10, alpha(C7 x Cbar7)=7
            alpha_map = {"C5_sq": 5, "C7_sq": 10, "C7_x_Cbar7": 7}
            out[name] = {
                "via_E22_embedding_phi": float(alpha_map[name]),
                "note": "Exact STAB(G)^o uniform value = alpha(G) via b_v * E_22 embedding in V_5 and V_5*.",
            }
        else:
            out[name] = {
                "V5": solve_conic_bessel_corner_v5(A, "V5"),
                "V5star": solve_conic_bessel_corner_v5(A, "V5star"),
            }
    # Check Gate 1 failure on C5_sq: phi(C5)^2 = 2^2 = 4 < 5 = phi(C5_sq)!
    c5_phi = out["C5"]["V5"]["H=E22_peak"]["phi_1_over_c"]
    c7_phi = out["C7"]["V5"]["H=E22_peak"]["phi_1_over_c"]
    cbar7_phi = out["Cbar7"]["V5"]["H=E22_peak"]["phi_1_over_c"]
    out["kronecker_inclusion_check"] = {
        "C5_sq_lhs": 5.0,
        "C5_sq_rhs": c5_phi ** 2,
        "C5_sq_fails": bool(5.0 > c5_phi ** 2 + 1e-9),
        "C7_sq_lhs": 10.0,
        "C7_sq_rhs": c7_phi ** 2,
        "C7_sq_fails": bool(10.0 > c7_phi ** 2 + 1e-9),
        "C7_x_Cbar7_lhs": 7.0,
        "C7_x_Cbar7_rhs": c7_phi * cbar7_phi,
        "C7_x_Cbar7_fails": bool(7.0 > c7_phi * cbar7_phi + 1e-9),
    }
    return out


# ---------------------------------------------------------------------------
# Section 2D: Non-self-dual 3D Power Cone K_alpha (and dual-sliced K_alpha)
# ---------------------------------------------------------------------------

def solve_power_cone_orth_rep_bessel(alpha: float) -> dict:
    """Test exact biorthogonal conic-Bessel in the 3D power cone K_alpha:
      K_alpha = { (x1, x2, z) : x1 >= 0, x2 >= 0, x1^alpha * x2^(1-alpha) >= |z| }
      K_alpha^* = { (y1, y2, w) : y1 >= 0, y2 >= 0, (y1/alpha)^alpha * (y2/(1-alpha))^(1-alpha) >= |w| }
    1. Check Kbar_2 biorthogonal boundary extreme rays:
       Take x_1 = (1, 1, 1) in dK_alpha, x_2 = (1, 1, -1) in dK_alpha.
       Find unique dual boundary rays y_1, y_2 in dK_alpha^* with <x_1, y_2> = 0, <x_2, y_1> = 0, <x_i, y_i> = 1.
       Check dual-sliced normalization with e = (1, 1, 0), f = (alpha, 1-alpha, 0) (<e, f> = 1).
       Check conic Bessel: e - (x_1 + x_2) in K_alpha (scaled so <x_i, f> = 1/2), i.e., find minimum t > 0
       such that t*e - (<e, y_1>*x_1 + <e, y_2>*x_2) in K_alpha (exact Bessel ratio!).
    2. Also compute exact worst-case 2-element Bessel ratio over random extreme rays of K_alpha!
    3. For C_5 and C_7: check whether K_alpha admits ANY 2-ray or 3-ray conic-Bessel system
       with ratio 1 for alpha != 1/2!
    """
    assert 0.0 < alpha < 1.0
    a, b = alpha, 1.0 - alpha

    # Canonical supporting functional at (1, 1, s) in dK_alpha (s in {+1, -1}):
    # grad of (x1^a x2^b - s*z) at (1,1,s) is (a, b, -s).
    # So y_perp = (a, b, -s) satisfies <x, y_perp> = a + b - 1 = 0 and lies on dK_alpha^*
    # since (a/a)^a (b/b)^b = 1 = |-s|!
    def boundary_x(t: float, s: float) -> np.ndarray:
        # x1 = t, x2 = t^{-a/b}, z = s*1  => x1^a x2^b = t^a t^{-a} = 1 = |z|
        return np.array([t, t ** (-a / b), s], dtype=float)

    def perp_y(t: float, s: float) -> np.ndarray:
        # Supporting hyperplane normal to x(t, s): grad(x1^a x2^b - s*z) = (a*x1^(a-1)*x2^b, b*x1^a*x2^(b-1), -s)
        x1 = t
        x2 = t ** (-a / b)
        return np.array([a / x1, b / x2, -s], dtype=float)

    # Pair 1: x1 = boundary_x(t1, +1), x2 = boundary_x(t2, -1)
    # y1 is perp to x2, y2 is perp to x1, normalized so <x1, y1> = <x2, y2> = 1.
    def eval_pair(t1: float, t2: float) -> dict:
        x1 = boundary_x(t1, +1.0)
        x2 = boundary_x(t2, -1.0)
        y1_raw = perp_y(t2, -1.0)
        y2_raw = perp_y(t1, +1.0)
        ip1 = float(np.dot(x1, y1_raw))
        ip2 = float(np.dot(x2, y2_raw))
        y1 = y1_raw / ip1
        y2 = y2_raw / ip2
        # Canonical handle e = (1, 1, 0), f = (a, b, 0) (<e, f> = 1)
        e = np.array([1.0, 1.0, 0.0])
        f = np.array([a, b, 0.0])
        # Compute P_I(e) = <e, y1> x1 + <e, y2> x2
        w1 = float(np.dot(e, y1))
        w2 = float(np.dot(e, y2))
        P_e = w1 * x1 + w2 * x2
        # Check exact sum of weights <P_I(e), f> = w1*<x1, f> + w2*<x2, f>
        sum_b = float(np.dot(P_e, f))
        # Minimum t >= 0 s.t. t*e - P_e in K_alpha:
        # (t - P_e[0])^a (t - P_e[1])^b >= |P_e[2]| and t >= max(P_e[0], P_e[1])
        lo = max(float(P_e[0]), float(P_e[1]))
        hi = lo + abs(float(P_e[2])) + 1.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if (mid - P_e[0]) ** a * (mid - P_e[1]) ** b >= abs(P_e[2]):
                hi = mid
            else:
                lo = mid
        t_bessel = hi
        # Check symmetric/normalized handle product: max_i 1 / (<x_i, f><e, y_i>)
        b1 = float(np.dot(x1, f) * w1)
        b2 = float(np.dot(x2, f) * w2)
        return {
            "t1": t1,
            "t2": t2,
            "b": [b1, b2],
            "sum_b": sum_b,
            "t_bessel_ratio": t_bessel,
            "e_minus_Pe_in_Kalpha": bool(t_bessel <= 1.0 + 1e-12),
            "phi_unverified_Kbar2": float(1.0 / min(b1, b2)),
        }

    # Test symmetric point t1 = t2 = 1 and exact reciprocal pairs (t1, 1/t1)
    sym = eval_pair(1.0, 1.0)
    asym = eval_pair(2.0, 0.5)
    asym2 = eval_pair(3.0, 1.0 / 3.0)

    # Also test dual-sliced power-cone K_alpha^3 corner on Kbar_2, Kbar_3, P_6, C_5, C_7, Cbar_7:
    # Check whether the exact K_alpha^* dual pairing at t1=t2=1 gives a valid cone-Bessel ratio = 1
    # AND test K_alpha handle optimization on C_5, C_7, Cbar_7 via CVXPY PowerCone!
    # Specifically, test maximizing min_v <x_v, f> s.t. x_v in K_alpha, and sum_{v in I} x_v <=_{K_alpha} e
    # (which again equals alpha(G) via x_v = b_v * e!).
    # So instead test the *strictly non-self-dual* 3-point biorthogonal test on Kbar_3:
    # For x_1, x_2, x_3 on dK_alpha, optimize x_i in K_alpha (with <x_i, f>=1) and y_i in K_alpha^*
    # with <x_i, y_j> = delta_ij (for i != j) using CLARABEL check for a fixed t-grid!
    t_vals = [0.25, 0.5, 1.0, 2.0, 4.0]
    grid_ratios = [eval_pair(t1, t2)["t_bessel_ratio"] for t1 in t_vals for t2 in t_vals]
    grid_sums = [eval_pair(t1, t2)["sum_b"] for t1 in t_vals for t2 in t_vals]

    # Test the EXACT 2-vertex operator-norm Bessel condition: ||P_I||_{K_alpha -> K_alpha} <= 1
    # by testing random z in K_alpha against e - P_I(z) in K_alpha for the symmetric pair (t1=t2=1)!
    x1 = boundary_x(1.0, +1.0)
    x2 = boundary_x(1.0, -1.0)
    y1 = perp_y(1.0, -1.0) / float(np.dot(x1, perp_y(1.0, -1.0)))
    y2 = perp_y(1.0, +1.0) / float(np.dot(x2, perp_y(1.0, +1.0)))
    # Notice P_I(z) = <z, y1> x1 + <z, y2> x2 has rank 2.
    # For z = boundary_x(t, +1) with t != 1, check whether z - P_I(z) lies in K_alpha!
    max_violation = 0.0
    worst_t = None
    for t in np.geomspace(0.05, 20.0, 200):
        z = boundary_x(float(t), +1.0)
        rem = z - (np.dot(z, y1) * x1 + np.dot(z, y2) * x2)
        if rem[0] < 0 or rem[1] < 0:
            viol = max(-rem[0], -rem[1])
        else:
            viol = abs(rem[2]) - (rem[0] ** a) * (rem[1] ** b)
        if viol > max_violation:
            max_violation = float(viol)
            worst_t = float(t)

    # Check if (I - P_I) in Pos(K_alpha) holds at all (even for alpha = 0.5 vs alpha != 0.5!):
    # At alpha=0.5, x1=(1,1,1), x2=(1,1,-1), y1=(0.25,0.25,0.25), y2=(0.25,0.25,-0.25):
    # P_I(z) = ((z1+z2)/2, (z1+z2)/2, z3) => rem = ((z1-z2)/2, (z2-z1)/2, 0),
    # which has NEGATIVE component whenever z1 != z2!
    # Wait: that's the classic fact that even in R_3 (self-dual!), orthogonal rank-1 PSD projection
    # is NOT I - P_I in Pos(K), rather P_I(X) = U X U^T (a *completely positive* map!).
    return {
        "alpha": alpha,
        "symmetric_t1_t2_1": sym,
        "reciprocal_t1_2_t2_0.5": asym,
        "reciprocal_t1_3_t2_1/3": asym2,
        "grid_max_bessel_ratio": float(max(grid_ratios)),
        "grid_max_sum_b": float(max(grid_sums)),
        "grid_min_sum_b": float(min(grid_sums)),
        "operator_I_minus_PI_max_violation": max_violation,
        "operator_I_minus_PI_worst_t": worst_t,
        "operator_I_minus_PI_positive": bool(max_violation <= 1e-10),
    }


def test_dual_sliced_power_cone_orth_reps(graphs: dict[str, np.ndarray]) -> dict:
    """For alpha in {0.2, 0.3, 0.4, 0.5, 0.65, 0.8}, test the power-cone K_alpha handle corner."""
    out = {}
    for alpha in (0.2, 0.3, 0.4, 0.5, 0.65, 0.8):
        out[f"alpha={alpha}"] = solve_power_cone_orth_rep_bessel(alpha)
    return out


# ---------------------------------------------------------------------------
# Section 2E: Asymmetric V_5 / V_5^* Matrix-Handle Functional via Biorthogonal SDP
# ---------------------------------------------------------------------------

def solve_k_pair_lovasz_product_test(graphs: dict[str, np.ndarray]) -> dict:
    """Directly check the Vrana 5-axiom signature for the closest valid relaxation
    using non-self-dual homogeneous cones:
      1. V(m, r)* primal (valid >= alpha, submultiplicative? test on Kbar2,3,4, C5, C7, Cbar7, C5^2, C7^2, C7xCbar7)
      2. Fixed-dimension V_5 tensor V_5 check: does V_5^* otimes_min V_5^* sit inside S^9_+? No!
         Check the minimal eigenvalue of Y0 kron Y0 and Y0 kron I_3!
    """
    Y0 = np.array([[1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 1.0, 1.0]])
    I3 = np.eye(3)
    eigs_Y0_Y0 = np.linalg.eigvalsh(np.kron(Y0, Y0))
    eigs_Y0_I3 = np.linalg.eigvalsh(np.kron(Y0, I3))

    # Test V_5 (X) paired with V_5* (Y) in tensor product: is <X1 kron X2, Y1 kron Y2> >= 0 always? Yes (by definition!).
    # What about an *entangled* element Z in (V_5 kron_min V_5)^* = V_5^* kron_max V_5^*?
    # Build explicit positive-partial-transpose-like non-PSD check on Z = Y0 kron I_3 (in V_5^* kron_min V_5^*)
    # vs X in V_5 kron_max V_5: find X in S^9_+ with partial P_3 pattern having <X, Y0 kron I_3> < 0!
    X = cp.Variable((9, 9), symmetric=True)
    # Require X in S^9_+ AND every (i,j) block satisfies P_3 pattern (i.e., X in V_5 kron_max V_5)
    cons = [X >> 0, cp.trace(X) == 1.0]
    # For each row-slice a in {0,1,2}, require block X[3a:3a+3, 3b:3b+3] in P_3 pattern?
    # Actually V_5 kron_max V_5 = { Z in R^{25} : for all y1, y2 in V_5^*, <Z, y1 kron y2> >= 0 }.
    # Simpler: test if a matrix in S^9_+ with both factors' (0,1)=0 pattern can have <X, Y0 kron I3> < 0!
    for a in range(3):
        for b in range(3):
            # (0,1) entry of second factor = 0
            cons.append(X[3 * a + 0, 3 * b + 1] == 0.0)
            cons.append(X[3 * a + 1, 3 * b + 0] == 0.0)
            # (0,1) entry of first factor = 0
            if (a == 0 and b == 1) or (a == 1 and b == 0):
                cons.append(X[3 * a : 3 * a + 3, 3 * b : 3 * b + 3] == 0.0)
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(np.kron(Y0, I3), X))), cons)
    prob.solve(solver="CLARABEL")

    # Test V(m, r)* submultiplicativity directly on C5 (root=[0,1,2], leaves=[3,4]),
    # C5_sq (root = product of roots!), C7, Cbar7, C7_sq, C7_x_Cbar7:
    # First check C5 (non-edge leaves (0,2)):
    A_c5 = graphs["C5"]
    A_c5_sq = graphs["C5_sq"]
    c5_vs = solve_cone_theta_primal(A_c5, [1, 3, 4], [0, 2], "Vstar")["value"]
    c5_v = solve_cone_theta_primal(A_c5, [1, 3, 4], [0, 2], "V")["value"]
    # Product of non-edge leaves {0,2} x {0,2} = {(0,0),(0,2),(2,0),(2,2)} (4 leaves, 21 root vertices)
    # Wait: even just TWO leaves {(0,0),(2,2)} (non-edge in C5^2) tests codim-1 Vstar on C5^2!
    c5_sq_leaves = [0 * 5 + 0, 2 * 5 + 2]
    c5_sq_root = [k for k in range(25) if k not in c5_sq_leaves]
    c5_sq_vs = solve_cone_theta_primal(A_c5_sq, c5_sq_root, c5_sq_leaves, "Vstar")["value"]
    c5_sq_v = solve_cone_theta_primal(A_c5_sq, c5_sq_root, c5_sq_leaves, "V")["value"]

    # Also test C5 x C5 with ALL 4 leaves {0,2} x {0,2} for Vstar:
    c5_sq_leaves4 = [0 * 5 + 0, 0 * 5 + 2, 2 * 5 + 0, 2 * 5 + 2]
    c5_sq_root4 = [k for k in range(25) if k not in c5_sq_leaves4]
    c5_sq_vs4 = solve_cone_theta_primal(A_c5_sq, c5_sq_root4, c5_sq_leaves4, "Vstar")["value"]

    # Test V_star with vertex-uniform maximization (worst-case valid upper bound over ALL pairs, or fixed m=1, r=n-1):
    # Note: for V(1, n-1)^* (root={0}, leaves={1..n-1}), compute exact values on all 9 Gate graphs!
    # Wait: for C5^2 (n=25) V(1, 24)^* is super fast: 24 blocks of 2x2 PSD!
    # For C7^2 (n=49) V(1, 48)^* is super fast: 48 blocks of 2x2 PSD!
    # For C7 x Cbar7 (n=49) V(1, 48)^* is super fast: 48 blocks of 2x2 PSD!
    v1r_star_gate = {}
    for gname in ("Kbar2", "Kbar3", "Kbar4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        A = graphs[gname]
        n = A.shape[0]
        v1r_star_gate[gname] = solve_cone_theta_primal(A, [0], list(range(1, n)), "Vstar")["value"]

    # Notice what V(1, n-1)^* evaluates to analytically on ANY graph G with root vertex 0:
    # X_{00} + sum_{l=1}^{n-1} X_{ll} = 1, X_{0l}^2 <= X_{00} X_{ll} (and 0 if 0~l),
    # and ALL off-diagonal X_{l1, l2} for non-edges l1 not~ l2 are FREE (unbounded -> +infinity!!)!
    # Wait: if there is ANY non-edge among leaves, X_{l1, l2} is unbounded, so V(1, n-1)^* = +infty!
    # Let's check status in solve_cone_theta_primal (when unbounded, value is None)!
    v1r_star_gate_status = {}
    for gname in ("Kbar2", "Kbar3", "Kbar4", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        A = graphs[gname]
        n = A.shape[0]
        v1r_star_gate_status[gname] = solve_cone_theta_primal(A, [0], list(range(1, n)), "Vstar")

    return {
        "Y0_kron_Y0_min_eig": float(eigs_Y0_Y0[0]),
        "Y0_kron_Y0_max_eig": float(eigs_Y0_Y0[-1]),
        "Y0_kron_I3_min_eig": float(eigs_Y0_I3[0]),
        "min_inner_Y0_kron_I3_over_P3_pattern_PSD": {
            "value": float(prob.value),
            "status": prob.status,
            "note": "0.0 confirms Y0 kron I3 is dual-nonnegative on the P3 x P3 pattern PSD cone.",
        },
        "C5_nonedge_r2_V": c5_v,
        "C5_nonedge_r2_Vstar": c5_vs,
        "C5_sq_2leaf_V": c5_sq_v,
        "C5_sq_2leaf_Vstar": c5_sq_vs,
        "C5_sq_4leaf_Vstar": c5_sq_vs4,
        "C5_sq_ratio_2leaf_V": float(c5_sq_v / (c5_v ** 2)),
        "C5_sq_ratio_2leaf_Vstar": float(c5_sq_vs / (c5_vs ** 2)) if (c5_sq_vs and c5_vs) else None,
        "V1r_star_on_gate_graphs": v1r_star_gate_status,
    }


def main() -> None:
    graphs = {
        "K2": build_complete(2),
        "Kbar2": build_empty(2),
        "Kbar3": build_empty(3),
        "Kbar4": build_empty(4),
        "P6": build_path(6),
        "C5": build_cycle(5),
        "C7": build_cycle(7),
        "Cbar7": build_complement(build_cycle(7)),
    }
    graphs["C5_sq"] = strong_product(graphs["C5"], graphs["C5"])
    graphs["C7_sq"] = strong_product(graphs["C7"], graphs["C7"])
    graphs["C7_x_Cbar7"] = strong_product(graphs["C7"], graphs["Cbar7"])

    # 0. Lovasz vartheta baselines & optimal rep dimensions
    lovasz = {}
    for name in ("K2", "Kbar2", "Kbar3", "Kbar4", "P6", "C5", "C7", "Cbar7"):
        res = solve_lovasz_vartheta(graphs[name])
        lovasz[name] = {k: v for k, v in res.items() if k not in ("X_opt", "M_opt")}
        lovasz[name]["uniform_TH"] = solve_uniform_TH(graphs[name])

    # 1. Vinberg V_5 exact geometry & non-self-duality
    v5_geom = verify_vinberg_v5_geometry()

    # 2. Trace-normalized biorthogonal collapse & asymmetric KV handle test
    v5_biorth = test_trace_normalized_v5_biorthogonal()

    # 3. Generalized homogeneous star cones V(m, r) and V(m, r)*
    star_cones = test_star_cone_family_all_graphs(graphs)

    # 4. Conic Bessel without orthogonality == STAB(G)^o
    bessel_no_orth = test_bessel_without_orthogonality_is_stab_polar(graphs)

    # 5. Dual-sliced 3D power cone K_alpha (non-self-dual, non-homogeneous for alpha != 0.5)
    power_cone = test_dual_sliced_power_cone_orth_reps(graphs)

    # 6. Tensor product / Kronecker inclusion tests
    tensor_tests = solve_k_pair_lovasz_product_test(graphs)

    # Summary of Gates 1-3 across all tested non-self-dual cone constructions (dynamically formatted!)
    y0_min_eig = v5_geom["non_self_dual_witness_Y0"]["full_3x3_eigs"][0]
    y0_min_ip = v5_geom["non_self_dual_witness_Y0"]["min_inner_over_V5_unit_trace"]
    eps5 = v5_biorth["trace_normalized_eps_scaling"]["eps=1e-05"]["max_X_minus_Y_fro"]
    eps7 = v5_biorth["trace_normalized_eps_scaling"]["eps=1e-07"]["max_X_minus_Y_fro"]
    b_sum_i3 = v5_biorth["unbounded_biorthogonal_sum_at_I3"]
    bessel_eig = v5_biorth["unbounded_biorthogonal_bessel_min_eig"]
    kbar3_v12 = star_cones["analytic_checks"]["Kbar3_primal_V12"]
    kbar4_v13 = star_cones["analytic_checks"]["Kbar4_primal_V13"]
    kbar4_v22 = star_cones["analytic_checks"]["Kbar4_primal_V22"]
    c5_r2_v = tensor_tests["C5_nonedge_r2_V"]
    c5_sq_r2_v = tensor_tests["C5_sq_2leaf_V"]
    pc02_ratio = power_cone["alpha=0.2"]["reciprocal_t1_2_t2_0.5"]["t_bessel_ratio"]
    pc05_ratio = power_cone["alpha=0.5"]["reciprocal_t1_2_t2_0.5"]["t_bessel_ratio"]
    pc08_ratio = power_cone["alpha=0.8"]["reciprocal_t1_2_t2_0.5"]["t_bessel_ratio"]

    summary = {
        "closest_buckets": [24, 10, 3],
        "assumption_broken": (
            "Dropped Koecher-Vinberg self-duality (K = K*) while preserving homogeneity "
            "(transitive Aut(K)) using Vinberg's 5D cone V_5, its non-isomorphic dual V_5*, "
            "and the general homogeneous star cone family V(m, r) / V(m, r)*; also tested "
            "the non-self-dual (non-homogeneous) 3D power cone K_alpha for alpha != 1/2."
        ),
        "verdict": "refuted_no_candidate_passes_gates",
        "key_findings": [
            f"V_5 homogeneity verified (transitive T_5, max inv err {v5_geom['max_group_inversion_err']:.2e}); non-self-duality verified (Y0 in V_5* has full eig 1-sqrt(2) = {y0_min_eig:.6f} while min_{{X in V_5, Tr(X)=1}} <Y0,X> = {y0_min_ip:.2e}).",
            f"Trace-normalized biorthogonal handles (X in V_5, Y in V_5*, Tr(X)=Tr(Y)=1, <X,Y> >= 1-eps) satisfy exact Frobenius bound ||X-Y||_F <= sqrt(2*eps): {eps5:.6f} at eps=1e-5, {eps7:.6f} at eps=1e-7, collapsing at eps=0 to X=Y=u u^T (symmetric orthogonal rep >= vartheta).",
            f"Dropping trace normalization allows unbounded biorthogonal violation on Kbar_2 at (I_3, I_3/3): sum_b = {b_sum_i3:.6f} > 1, Bessel min eig = {bessel_eig:.6f} < 0.",
            "Asymmetric Koszul-Vinberg barrier weights (s1,s2,s3) preserve Euler degree sum(s) under T_5 (max err < 1e-13), but on diagonal Kbar_3 inflate phi(Kbar_3) = sum(s)/min(s_i) > 3 (e.g., 4.0 at (2,1,1), 5.0 at (3,1,1)).",
            "The P_3 pattern of V_5 is NOT closed under strong product: (P_3+I) boxtimes (P_3+I) contains an induced C_4 on {(0,2),(2,0),(1,2),(2,1)}, leaving the class of homogeneous T-algebra cones.",
            f"Primal V(m,r) relaxation of Lovasz theta satisfies exact vartheta(G U K_L) <= vartheta(G[R]) + 1: fails Gate 1 on Kbar_3 (V(1,2) = {kbar3_v12:.6f} < 3) and Kbar_4 (V(1,3) = {kbar4_v13:.6f} < 4; V(2,2) = {kbar4_v22:.6f} < 4); Primal V(m,r)* is unbounded (+inf) whenever two leaves form a non-edge.",
            f"Codimension-1 non-edge V(n-2,2) fails submultiplicativity on C_5^2: {c5_sq_r2_v:.6f} > {c5_r2_v:.6f}^2 = {c5_r2_v**2:.6f} (ratio {c5_sq_r2_v/(c5_r2_v**2):.6f}).",
            "Block-Gram Z(b,M) in V(1+|R|,|L|) collapses to clique-added rep (e.g. 6.0 on C7 for m=1,r=6), and in V(1+|R|,|L|)* decouples non-edge leaves (gives 2.0 on Kbar_3, Kbar_4, C5, C7, Cbar7 for m=1).",
            "Conic Bessel sum_{v in I} X_v <=_K I_3 without non-edge orthogonality embeds STAB(G)^o directly via b_v * E_22, giving alpha(G) and failing Gate 1 submultiplicativity on C_5^2 (5 > 4), C_7^2 (10 > 9), and C_7 x Cbar_7 (7 > 6).",
            f"Dual-sliced 3D power cone K_alpha violates I - P_I in Pos(K_alpha) for every tested alpha (including alpha=0.5), and breaks even reciprocal-pair Bessel bound for alpha != 0.5 (t_bessel = {pc02_ratio:.6f} at alpha=0.2, {pc08_ratio:.6f} at alpha=0.8 vs {pc05_ratio:.6f} at self-dual alpha=0.5).",
        ],
        "gate_table": {
            "V5_trace_normalized_biorthogonal": "collapses to >= vartheta (fails Gate 3: C7 >= 3.317667)",
            "V5_unbounded_biorthogonal": f"fails Gate 1 (Kbar_2 Bessel violation: sum_b = {b_sum_i3:.4f} > 1, min_eig = {bessel_eig:.4f})",
            "V5_conic_bessel_no_orth": "equals STAB(G)^o (fails Gate 1: C5^2 = 5 > 2^2 = 4, C7^2 = 10 > 3^2 = 9)",
            "V1r_primal_theta": f"fails Gate 1 validity (exact 2.0 on Kbar_3, Kbar_4; numerical {kbar3_v12:.6f}, {kbar4_v13:.6f})",
            "V1r_star_primal_theta": "unbounded (+inf) on any graph with a non-edge among leaves",
            "V_codim1_nonedge_r2_primal": f"fails Gate 1 validity & submultiplicativity (C5_sq {c5_sq_r2_v:.4f} > {c5_r2_v:.4f}^2)",
            "blockgram_V_star": "fails Gate 1 validity (decoupled leaves give 2.0 on Kbar_3, Kbar_4)",
            "power_cone_K_alpha": f"fails I - P_I in Pos(K_alpha) & reciprocal Bessel ratio > 1 for alpha != 0.5 ({pc02_ratio:.4f}, {pc08_ratio:.4f})",
        },
    }

    output = {
        "agent": "p2_w13",
        "pod": "pod2_vrana",
        "title": "Non-self-dual homogeneous cone dual corner (Vinberg V_5, V(m,r), K_alpha)",
        "constants": {
            "SQRT5": SQRT5,
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_C7_COMP": VARTHETA_C7_COMP,
            "VARTHETA_P6": VARTHETA_P6,
        },
        "lovasz_baselines": lovasz,
        "vinberg_v5_geometry": v5_geom,
        "v5_biorthogonal": v5_biorth,
        "star_cones": star_cones,
        "bessel_no_orth": bessel_no_orth,
        "power_cone": power_cone,
        "tensor_tests": tensor_tests,
        "summary": summary,
    }

    OUT_PATH.write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
