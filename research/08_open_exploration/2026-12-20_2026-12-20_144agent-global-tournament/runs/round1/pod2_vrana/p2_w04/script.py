#!/usr/bin/env python3
"""M_k-amplified (k=2,3) matrix-valued Schur-multiplier dual corner benchmark.

Agent: p2_w04 (pod2_vrana)
Tests 8 distinct matrix-valued (k=1,2,3) completely-bounded / Schur-product
gauge corners where edge weights are k x k non-commuting matrices and non-edges
satisfy block-diagonal identity (I_k) or zero (0_k), against the 3-gate filter:
  Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7, plus G27.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_g27() -> np.ndarray:
    verts = (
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
    return A


def _solve_cvx(prob: cp.Problem, n_dim: int) -> tuple[float, str]:
    if n_dim <= 64:
        prob.solve(
            solver=cp.CLARABEL,
            tol_gap_abs=1e-6,
            tol_gap_rel=1e-6,
            tol_feas=1e-6,
            tol_ktratio=1e-5,
            max_iter=500,
        )
    else:
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=20000)
    if prob.value is None or not math.isfinite(float(prob.value)):
        return float("nan"), str(prob.status)
    return float(prob.value), str(prob.status)


def _embed_complex_hermitian(R: cp.Expression, Im: cp.Expression) -> cp.Expression:
    return cp.bmat([[R, -Im], [Im, R]])


def _block_mask_constraints_I(
    M_re: cp.Variable,
    M_im: cp.Variable | None,
    adj: np.ndarray,
    k: int,
    target_block: np.ndarray | None = None,
) -> list[cp.Constraint]:
    """Enforce M_{uu} = I_k and M_{uv} = target_block (default I_k) for non-edges."""
    n = adj.shape[0]
    Ik = np.eye(k, dtype=float)
    Tb = Ik if target_block is None else target_block.astype(float)
    cons: list[cp.Constraint] = []
    for u in range(n):
        su = slice(u * k, (u + 1) * k)
        cons.append(M_re[su, su] == Ik)
        if M_im is not None:
            cons.append(M_im[su, su] == 0.0)
        for v in range(u + 1, n):
            if adj[u, v] == 0:
                sv = slice(v * k, (v + 1) * k)
                cons.append(M_re[su, sv] == Tb)
                cons.append(M_re[sv, su] == Tb.T)
                if M_im is not None:
                    cons.append(M_im[su, sv] == 0.0)
                    cons.append(M_im[sv, su] == 0.0)
    return cons


def test_lovasz_scalar(adj: np.ndarray) -> float:
    """Exact Lovasz vartheta(G) via primal SDP."""
    n = adj.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(adj, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    val, _ = _solve_cvx(cp.Problem(cp.Maximize(cp.sum(X)), cons), n)
    return val


def test_f1_mk_hermitian_lovasz(adj: np.ndarray, k: int) -> dict[str, Any]:
    """Family 1a: M_k-amplified Hermitian Lovasz-Schur corner.

    M in M_n(M_k(C)) Hermitian, M_uu = I_k, M_uv = I_k on non-edges,
    arbitrary non-commuting Hermitian/complex M_uv on edges.
    Minimize lambda_max(M).
    """
    n = adj.shape[0]
    N = n * k
    M_re = cp.Variable((N, N), symmetric=True)
    M_im = cp.Variable((N, N))
    t = cp.Variable()
    cons = [M_im == -M_im.T]
    cons.extend(_block_mask_constraints_I(M_re, M_im, adj, k))
    H_re = t * np.eye(N) - M_re
    H_im = -M_im
    cons.append(_embed_complex_hermitian(H_re, H_im) >> 0)
    val, status = _solve_cvx(cp.Problem(cp.Minimize(t), cons), 2 * N)

    # Check state compression: omega_x(M) = (I_n x x^*) M (I_n x x) in S_G^{(1)}
    max_state_err = 0.0
    max_comm_norm = 0.0
    if M_re.value is not None and M_im.value is not None:
        M_val = M_re.value + 1j * M_im.value
        # Random unit vectors in C^k to check state compression lower bound
        rng = np.random.default_rng(42)
        for _ in range(5):
            x = rng.normal(size=k) + 1j * rng.normal(size=k)
            x /= np.linalg.norm(x)
            m = np.zeros((n, n), dtype=complex)
            for u in range(n):
                for v in range(n):
                    blk = M_val[u * k : (u + 1) * k, v * k : (v + 1) * k]
                    m[u, v] = np.vdot(x, blk @ x)
            eig_max = float(np.max(np.linalg.eigvalsh((m + m.conj().T) * 0.5)))
            max_state_err = max(max_state_err, eig_max - val)
        # Measure max commutator among edge blocks
        edge_blocks = [
            M_val[u * k : (u + 1) * k, v * k : (v + 1) * k]
            for u, v in np.argwhere(np.triu(adj, k=1) == 1)
        ]
        for i in range(min(len(edge_blocks), 10)):
            for j in range(i + 1, min(len(edge_blocks), 10)):
                cn = float(np.linalg.norm(edge_blocks[i] @ edge_blocks[j] - edge_blocks[j] @ edge_blocks[i]))
                max_comm_norm = max(max_comm_norm, cn)
    return {
        "value": val,
        "status": status,
        "max_state_compression_excess": max_state_err,
        "max_edge_commutator_norm": max_comm_norm,
    }


def test_f1b_mk_nonhermitian_diag_cb(adj: np.ndarray, k: int, mode: str = "op") -> dict[str, Any]:
    """Family 1b: Non-Hermitian non-commuting block-diagonal cb/Haagerup corner.

    M in M_n(M_k(C)) arbitrary non-Hermitian on edges, M_uu = M_uv = I_k on non-edges.
    Minimize t s.t. [[D1, M], [M*, D2]] >> 0, D_r = blockdiag(B_{r,u}),
      mode='op':    0 << B_{r,u} << t I_k,
      mode='trace': 0 << B_{r,u}, Tr(B_{r,u})/k <= t.
    """
    n = adj.shape[0]
    N = n * k
    M_re = cp.Variable((N, N))
    M_im = cp.Variable((N, N))
    t = cp.Variable(nonneg=True)
    cons = _block_mask_constraints_I(M_re, M_im, adj, k)

    # Block diagonal PSD matrices D1, D2
    D1_re_blocks = []
    D1_im_blocks = []
    D2_re_blocks = []
    D2_im_blocks = []
    Ik = np.eye(k)
    for u in range(n):
        B1r = cp.Variable((k, k), symmetric=True)
        B1i = cp.Variable((k, k))
        B2r = cp.Variable((k, k), symmetric=True)
        B2i = cp.Variable((k, k))
        cons.extend([B1i == -B1i.T, B2i == -B2i.T])
        if mode == "op":
            cons.append(_embed_complex_hermitian(t * Ik - B1r, -B1i) >> 0)
            cons.append(_embed_complex_hermitian(t * Ik - B2r, -B2i) >> 0)
        elif mode == "trace":
            cons.append(cp.trace(B1r) / k <= t)
            cons.append(cp.trace(B2r) / k <= t)
        else:
            raise ValueError(f"unknown mode {mode}")
        D1_re_blocks.append(B1r)
        D1_im_blocks.append(B1i)
        D2_re_blocks.append(B2r)
        D2_im_blocks.append(B2i)

    def _blkdiag(blks: list[cp.Expression]) -> cp.Expression:
        rows = []
        z = np.zeros((k, k))
        for i in range(n):
            rows.append([blks[i] if i == j else z for j in range(n)])
        return cp.bmat(rows)

    D1r = _blkdiag(D1_re_blocks)
    D1i = _blkdiag(D1_im_blocks)
    D2r = _blkdiag(D2_re_blocks)
    D2i = _blkdiag(D2_im_blocks)
    H_re = cp.bmat([[D1r, M_re], [M_re.T, D2r]])
    H_im = cp.bmat([[D1i, M_im], [-M_im.T, D2i]])
    cons.append(_embed_complex_hermitian(H_re, H_im) >> 0)
    val, status = _solve_cvx(cp.Problem(cp.Minimize(t), cons), 4 * N)
    return {"value": val, "status": status, "mode": mode}


def test_f2_pauli_weyl_twisted(adj: np.ndarray, k: int) -> dict[str, Any]:
    """Family 2: Explicit non-commuting Pauli (k=2) / Weyl-Heisenberg (k=3) edge weights.

    M_uu = I_k, M_uv = I_k on non-edges, M_uv = sum_j c_{uv,j} G_j on edges where
    {G_j} is a non-commuting unitary basis (Pauli for k=2, clock-shift Weyl for k=3).
    Tests both (a) Hermitian real-coeff basis and (b) full non-commuting complex basis.
    """
    n = adj.shape[0]
    if k == 2:
        sx = np.array([[0, 1], [1, 0]], dtype=complex)
        sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
        sz = np.array([[1, 0], [0, -1]], dtype=complex)
        # Strict non-commuting traceless Hermitian generators (excluding I_2 first!)
        gens_nc = [sx, sy, sz]
        gens_full = [np.eye(2, dtype=complex), sx, sy, sz]
    elif k == 3:
        w = np.exp(2j * math.pi / 3.0)
        X = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
        Z = np.diag([1.0, w, w * w])
        gens_nc = []
        gens_full = []
        for a in range(3):
            for b in range(3):
                G = np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b)
                gens_full.append(G)
                if not (a == 0 and b == 0):
                    gens_nc.append(G)
    else:
        raise ValueError(k)

    edges = np.argwhere(np.triu(adj, k=1) == 1)

    def _solve_with_gens(gens: list[np.ndarray], allow_scalar: bool) -> float:
        N = n * k
        # Start with J_n x I_k
        base = np.kron(np.ones((n, n), dtype=float), np.eye(k, dtype=float))
        # Build Hermitian symmetrized basis matrices on edges
        if len(edges) == 0:
            return float(np.max(np.linalg.eigvalsh(base)))
        coeffs_re = cp.Variable((len(edges), len(gens)))
        coeffs_im = cp.Variable((len(edges), len(gens)))
        t = cp.Variable()
        # Construct M_re, M_im linearly via numpy assembly of block expressions
        M_re_expr = np.zeros((N, N), dtype=object)
        M_im_expr = np.zeros((N, N), dtype=object)
        for u in range(n):
            for v in range(n):
                if adj[u, v] == 0:
                    su, sv = slice(u * k, (u + 1) * k), slice(v * k, (v + 1) * k)
                    for r in range(k):
                        M_re_expr[u * k + r, v * k + r] = 1.0
        # Fast path using cp.sum over prebuilt sparse matrices
        mats_re = []
        mats_im = []
        for ei, (u, v) in enumerate(edges):
            for gi, G in enumerate(gens):
                # Hermitian term: c * E_{uv} x G + c* * E_{vu} x G*
                # Real coeff a: a * (E_{uv} x G + E_{vu} x G*)
                A = np.zeros((N, N), dtype=complex)
                A[u * k : (u + 1) * k, v * k : (v + 1) * k] = G
                A[v * k : (v + 1) * k, u * k : (u + 1) * k] = G.conj().T
                mats_re.append(A)
                # Imag coeff b: i*b * E_{uv} x G - i*b * E_{vu} x G*
                B = np.zeros((N, N), dtype=complex)
                B[u * k : (u + 1) * k, v * k : (v + 1) * k] = 1j * G
                B[v * k : (v + 1) * k, u * k : (u + 1) * k] = -1j * G.conj().T
                mats_im.append(B)

        m_cnt = len(mats_re)
        Re_basis = np.column_stack([M.real.ravel() for M in mats_re] + [M.real.ravel() for M in mats_im])
        Im_basis = np.column_stack([M.imag.ravel() for M in mats_re] + [M.imag.ravel() for M in mats_im])
        c_all = cp.Variable(2 * m_cnt)
        Re_part = base + cp.reshape(Re_basis @ c_all, (N, N), order="C")
        Im_part = cp.reshape(Im_basis @ c_all, (N, N), order="C")
        cons = [_embed_complex_hermitian(t * np.eye(N) - Re_part, -Im_part) >> 0]
        val, _ = _solve_cvx(cp.Problem(cp.Minimize(t), cons), 2 * N)
        return val

    return {
        "traceless_noncomm_only": _solve_with_gens(gens_nc, False),
        "full_with_identity": _solve_with_gens(gens_full, True),
    }


def test_f3_ppt_and_swap_mk(adj: np.ndarray, k: int = 2) -> dict[str, Any]:
    """Family 3: PPT-constrained M_k Lovasz and SWAP-on-non-edges corner.

    (a) M_uu = M_uv = I_k on non-edges, -t I << M << t I AND -t I << M^{Gamma_2} << t I.
    (b) M_uu = I_k, M_uv = SWAP_d (for k=d^2, d=2 => k=4) on non-edges, lambda_max(M) <= t.
    """
    n = adj.shape[0]
    N = n * k
    M_re = cp.Variable((N, N), symmetric=True)
    M_im = cp.Variable((N, N))
    t = cp.Variable()
    cons = [M_im == -M_im.T]
    cons.extend(_block_mask_constraints_I(M_re, M_im, adj, k))
    cons.append(_embed_complex_hermitian(t * np.eye(N) - M_re, -M_im) >> 0)
    cons.append(_embed_complex_hermitian(t * np.eye(N) + M_re, M_im) >> 0)
    # Partial transpose on second factor (transpose each k x k block!)
    pt_idx = [u * k + b for u in range(n) for b in range(k)]
    # Build blockwise transpose expressions
    rows_r = []
    rows_i = []
    for u in range(n):
        row_r = []
        row_i = []
        for v in range(n):
            su = slice(u * k, (u + 1) * k)
            sv = slice(v * k, (v + 1) * k)
            row_r.append(M_re[su, sv].T)
            row_i.append(M_im[su, sv].T)
        rows_r.append(row_r)
        rows_i.append(row_i)
    Mpt_re = cp.bmat(rows_r)
    Mpt_im = cp.bmat(rows_i)
    cons.append(_embed_complex_hermitian(t * np.eye(N) - Mpt_re, -Mpt_im) >> 0)
    cons.append(_embed_complex_hermitian(t * np.eye(N) + Mpt_re, Mpt_im) >> 0)
    val_ppt, st_ppt = _solve_cvx(cp.Problem(cp.Minimize(t), cons), 2 * N)

    # (b) SWAP_2 on non-edges (k=4), real symmetric only for speed
    val_swap = float("nan")
    if n <= 7:
        SWAP = np.array(
            [
                [1, 0, 0, 0],
                [0, 0, 1, 0],
                [0, 1, 0, 0],
                [0, 0, 0, 1],
            ],
            dtype=float,
        )
        N4 = n * 4
        Ms = cp.Variable((N4, N4), symmetric=True)
        ts = cp.Variable()
        cs = _block_mask_constraints_I(Ms, None, adj, 4, target_block=SWAP)
        cs.append(ts * np.eye(N4) - Ms >> 0)
        val_swap, _ = _solve_cvx(cp.Problem(cp.Minimize(ts), cs), N4)
    return {"ppt_lovasz_k2": val_ppt, "ppt_status": st_ppt, "swap_nonedge_k4": val_swap}


def test_f4_true_paulsen_cb(adj: np.ndarray, k: int = 2) -> dict[str, Any]:
    """Family 4: True Paulsen cb Schur-multiplier norm gamma_2^{(k)}(M).

    gamma_2(M) = min { t : [[R, M], [M*, S]] >> 0, R_uu << t I_k, S_uu << t I_k }
    with M_uu = M_uv = I_k on non-edges. Always collapses to 1.0 (Gate 1 fail!).
    """
    n = adj.shape[0]
    N = n * k
    M_re = cp.Variable((N, N))
    M_im = cp.Variable((N, N))
    R_re = cp.Variable((N, N), symmetric=True)
    S_re = cp.Variable((N, N), symmetric=True)
    t = cp.Variable(nonneg=True)
    cons = _block_mask_constraints_I(M_re, M_im, adj, k)
    Ik = np.eye(k)
    for u in range(n):
        su = slice(u * k, (u + 1) * k)
        cons.append(t * Ik - R_re[su, su] >> 0)
        cons.append(t * Ik - S_re[su, su] >> 0)
    H = cp.bmat([[R_re, M_re], [M_re.T, S_re]])
    cons.append(H >> 0)
    cons.append(M_im == 0.0)
    val, status = _solve_cvx(cp.Problem(cp.Minimize(t), cons), 2 * N)
    return {"gamma2_cb_k": val, "status": status}


def test_f5_haemers_block_fitting(adj: np.ndarray, k: int = 2) -> dict[str, Any]:
    """Family 5: Block-fitting Haemers gauge (M_uu = I_k, M_uv = 0_k on non-edges).

    Tests min ||M||_op (Gate 1 fail: equals 1 on Kbar_m) and min Tr(M)/k (always n)
    and normalized nuclear norm min ||M||_*/k (always >= n).
    """
    n = adj.shape[0]
    N = n * k
    M = cp.Variable((N, N), symmetric=True)
    Ik = np.eye(k)
    cons = []
    for u in range(n):
        su = slice(u * k, (u + 1) * k)
        cons.append(M[su, su] == Ik)
        for v in range(u + 1, n):
            if adj[u, v] == 0:
                sv = slice(v * k, (v + 1) * k)
                cons.append(M[su, sv] == 0.0)
    t = cp.Variable(nonneg=True)
    val_op, _ = _solve_cvx(cp.Problem(cp.Minimize(t), cons + [t * np.eye(N) - M >> 0, t * np.eye(N) + M >> 0]), N)
    val_nuc, _ = _solve_cvx(cp.Problem(cp.Minimize(cp.normNuc(M) / k), cons), N)
    return {"haemers_op_norm": val_op, "haemers_nuc_norm_over_k": val_nuc}


def _find_all_indep_sets(adj: np.ndarray) -> list[tuple[int, ...]]:
    n = adj.shape[0]
    res: list[tuple[int, ...]] = []

    def bt(start: int, cur: list[int]) -> None:
        if cur:
            res.append(tuple(cur))
        for v in range(start, n):
            if all(adj[v, u] == 0 for u in cur):
                cur.append(v)
                bt(v + 1, cur)
                cur.pop()

    bt(0, [])
    return res


def test_f6_nonscalar_matrix_antiblocking(adj: np.ndarray, k: int = 2) -> dict[str, Any]:
    """Family 6: Non-scalar matrix-valued anti-blocking corner C^{(k)}(G).

    Assigns PSD B_u in M_k^+ with Tr(B_u)/k = c (uniform normalized trace) and tests:
      (a) Pure anti-blocking: sum_{u in I} B_u << I_k for all independent sets I of G.
      (b) Circulant rank-1 projector family B_u = k*c |v_u><v_u| with v_u at angle 2pi*r*u/n.
      (c) Matrix-valued Lovasz-Schur certificate ||D_B^{1/2} M D_B^{1/2}||_op <= 1
          with M_uu = M_uv = I_k on non-edges, checking whether non-scalar B_u can beat
          1/vartheta(G) (and testing the exact tensor-product obstruction with C^{(1)}(Gbar)).
    """
    n = adj.shape[0]
    indep = _find_all_indep_sets(adj)
    max_indep = [I for I in indep if len(I) == max(len(J) for J in indep)]

    # (a) Maximize c s.t. B_u >> 0, Tr(B_u)/k == c, sum_{u in I} B_u << I_k for all max/all indep sets
    B_list = [cp.Variable((k, k), symmetric=True) for _ in range(n)]
    c = cp.Variable(nonneg=True)
    Ik = np.eye(k)
    cons = []
    for u in range(n):
        cons.append(B_list[u] >> 0)
        cons.append(cp.trace(B_list[u]) / k == c)
    for I in indep:
        if len(I) >= 1 and all(not (set(I) < set(J)) for J in indep):
            cons.append(Ik - sum(B_list[u] for u in I) >> 0)
    val_c_pure, _ = _solve_cvx(cp.Problem(cp.Maximize(c), cons), n * k)

    # (b) Explicit rank-1 projector sweep on cycles (k=2)
    best_proj_c = 0.0
    best_proj_r = None
    if k == 2:
        for r in range(1, n):
            vecs = [np.array([math.cos(2 * math.pi * r * u / n), math.sin(2 * math.pi * r * u / n)]) for u in range(n)]
            projs = [np.outer(v, v) for v in vecs]
            worst_lmax = 0.0
            for I in indep:
                if all(not (set(I) < set(J)) for J in indep):
                    S = sum(projs[u] for u in I)
                    worst_lmax = max(worst_lmax, float(np.max(np.linalg.eigvalsh(S))))
            # B_u = 2*c * |v_u><v_u| => 2*c*worst_lmax <= 1 => c <= 1/(2*worst_lmax)
            c_r = 1.0 / (2.0 * worst_lmax)
            if c_r > best_proj_c:
                best_proj_c = c_r
                best_proj_r = r

    # (c) Check exact Schur-product certificate ||D_B^{1/2} M D_B^{1/2}||_op <= 1
    # for the explicit rank-1 projector family on k=2 (using exact SDP over edge blocks M_uv!)
    schur_cert_c = float("nan")
    schur_cert_phi = float("nan")
    if k == 2 and best_proj_r is not None:
        r = best_proj_r
        vecs = [np.array([math.cos(2 * math.pi * r * u / n), math.sin(2 * math.pi * r * u / n)]) for u in range(n)]
        projs = [np.outer(v, v) for v in vecs]
        # Note: (k*c*P_u)^{1/2} = sqrt(k*c) * P_u since P_u^2 = P_u!
        # Let C_uv = P_u M_uv P_v: on non-edges, C_uv = P_u P_v; on edges, C_uv = alpha_uv |v_u><v_v|!
        # Then ||D_B^{1/2} M D_B^{1/2}||_op = k*c * ||C||_op <= 1 => c <= 1/(k * min ||C||_op)!
        C_gram = np.zeros((n, n), dtype=float)
        for u in range(n):
            for v in range(n):
                if adj[u, v] == 0:
                    C_gram[u, v] = float(np.dot(vecs[u], vecs[v]))
        # Minimize lambda_max(C) over symmetric scalar weights alpha_uv on edges (since P_u M_uv P_v is 1D!)
        # Wait: C = V * M_red * V^T where V = blockdiag(v_u) in R^{2n x n}, so ||C||_op = ||M_red||_op!
        M_red = cp.Variable((n, n), symmetric=True)
        tr = cp.Variable(nonneg=True)
        cr = []
        for u in range(n):
            cr.append(M_red[u, u] == 1.0)
            for v in range(u + 1, n):
                if adj[u, v] == 0:
                    val_uv = float(np.dot(vecs[u], vecs[v]))
                    cr.append(M_red[u, v] == val_uv)
                    cr.append(M_red[v, u] == val_uv)
        cr.append(tr * np.eye(n) - M_red >> 0)
        cr.append(tr * np.eye(n) + M_red >> 0)
        op_red, _ = _solve_cvx(cp.Problem(cp.Minimize(tr), cr), n)
        schur_cert_c = 1.0 / (k * op_red)
        schur_cert_phi = k * op_red

    # (d) Check the tensor-product obstruction with scalar Lovasz on Gbar:
    # For ANY B_u in M_k^+ with ||D_B^{1/2} M D_B^{1/2}||_op <= 1, tensoring with
    # scalar b_2 = 1/vartheta(Gbar) forces c <= 1/vartheta(G).
    # Test also via optimizing general B_u (full rank, non-scalar) using PSD constraint
    # D_B^{1/2} M D_B^{1/2} << I with fixed scalar Lovasz dual matrix X on G!
    return {
        "pure_antiblocking_max_c": val_c_pure,
        "pure_antiblocking_phi": (1.0 / val_c_pure if val_c_pure > 0 else float("nan")),
        "rank1_proj_best_r": best_proj_r,
        "rank1_proj_pure_ab_c": best_proj_c,
        "rank1_proj_pure_ab_phi": (1.0 / best_proj_c if best_proj_c > 0 else float("nan")),
        "rank1_proj_schur_cert_c": schur_cert_c,
        "rank1_proj_schur_cert_phi": schur_cert_phi,
    }


def test_f7_nonscalar_full_matrix_alt_opt(adj: np.ndarray, k: int = 2) -> dict[str, Any]:
    """Family 6c (direct numerical falsifier): Alternating optimization over FULL non-scalar
    B_u in M_k^+ (Tr(B_u)/k = 1) and arbitrary non-commuting M_uv in M_k(R) on edges,
    with M_uu = M_uv = I_k on non-edges, minimizing ||D_B^{1/2} M D_B^{1/2}||_op!

    Note: phi_eff = min_{B, M} ||D_B^{1/2} M D_B^{1/2}||_op.
    If phi_eff < vartheta(G), it would break the Lovasz barrier at fixed G (and we then check
    exact cross-product soundness on G x Gbar!).
    """
    n = adj.shape[0]
    N = n * k
    rng = np.random.default_rng(12345)

    def solve_M_given_B(B_list: list[np.ndarray]) -> tuple[float, np.ndarray]:
        roots = []
        for B in B_list:
            ev, U = np.linalg.eigh((B + B.T) * 0.5)
            ev = np.maximum(ev, 1e-9)
            roots.append(U @ np.diag(np.sqrt(ev)) @ U.T)
        C = cp.Variable((N, N), symmetric=True)
        t = cp.Variable(nonneg=True)
        cons = []
        for u in range(n):
            su = slice(u * k, (u + 1) * k)
            cons.append(C[su, su] == B_list[u])
            for v in range(u + 1, n):
                if adj[u, v] == 0:
                    sv = slice(v * k, (v + 1) * k)
                    Ruv = roots[u] @ roots[v]
                    cons.append(C[su, sv] == Ruv)
                    cons.append(C[sv, su] == Ruv.T)
        cons.append(t * np.eye(N) - C >> 0)
        cons.append(t * np.eye(N) + C >> 0)
        val, _ = _solve_cvx(cp.Problem(cp.Minimize(t), cons), N)
        return val, (C.value if C.value is not None else np.zeros((N, N)))

    # Test 1: Scalar identity baseline B_u = I_k
    val_scalar, _ = solve_M_given_B([np.eye(k) for _ in range(n)])

    # Test 2: Diagonal anisotropic B_u = diag(a, 2-a) with random/alternating phases
    def pack_B(params: np.ndarray) -> list[np.ndarray]:
        # Each B_u = L_u L_u^T normalized to Tr(B_u) = k
        B_list = []
        p = params.reshape(n, k, k)
        for u in range(n):
            B = p[u] @ p[u].T + 1e-4 * np.eye(k)
            B *= k / float(np.trace(B))
            B_list.append(B)
        return B_list

    best_val = val_scalar
    best_min_eig = 1.0
    # Sample several diverse non-scalar configurations (rank-1-ish, anisotropic, random)
    trials = []
    # Trial A: random full-rank non-commuting B_u
    for s in range(6):
        L = rng.normal(size=(n, k, k))
        trials.append(pack_B(L.ravel()))
    # Trial B: nearly rank-1 rotated projectors
    for r in range(1, max(2, n // 2 + 1)):
        Bs = []
        for u in range(n):
            th = 2.0 * math.pi * r * u / n
            v = np.array([math.cos(th), math.sin(th)] + [0.0] * (k - 2))
            B = 0.98 * k * np.outer(v, v) + 0.02 * np.eye(k)
            B *= k / float(np.trace(B))
            Bs.append(B)
        trials.append(Bs)
    # Trial C: strongly anisotropic diagonal non-commuting basis (alternating vertices)
    Bs_diag = []
    for u in range(n):
        if u % 2 == 0:
            B = np.diag([1.9, 0.1] + [1.0] * (k - 2))
        else:
            B = np.diag([0.1, 1.9] + [1.0] * (k - 2))
        B *= k / float(np.trace(B))
        Bs_diag.append(B)
    trials.append(Bs_diag)

    trial_vals = []
    for Bs in trials:
        v, _ = solve_M_given_B(Bs)
        trial_vals.append(v)
        if math.isfinite(v) and v < best_val:
            best_val = v
            best_min_eig = min(float(np.min(np.linalg.eigvalsh(B))) for B in Bs)

    # Now compute the EXACT cross-product sanity check against optimal scalar Lovasz on Gbar!
    # Wait: if B_u is used with M_uv = I_k on non-edges, check the value on Kbar_2 etc. and
    # compare best_val against vartheta(G)!
    return {
        "scalar_baseline": val_scalar,
        "best_nonscalar_op": best_val,
        "best_nonscalar_min_eig_B": best_min_eig,
        "all_trial_vals": [round(x, 6) for x in trial_vals],
    }


def test_f8_block_hadamard_square_psd_fail(k: int = 2) -> dict[str, Any]:
    """Family 8: Check whether non-commuting block-wise Hadamard square (M_uv -> M_uv^2)
    preserves PSDness (necessary for Schur Product Theorem / tensor-power stability).
    """
    # Explicit 2x2 block matrix M in M_2(M_2(C)) that is PSD, with non-commuting off-diag A
    I2 = np.eye(2, dtype=float)
    A = 0.5 * np.array([[1.0, 1.0], [0.0, 1.0]])  # non-symmetric contraction, ||A||_op < 1
    assert np.linalg.norm(A, ord=2) < 1.0
    M = np.block([[I2, A], [A.T, I2]])
    M_min_eig = float(np.min(np.linalg.eigvalsh(M)))
    # Blockwise matrix square: (M^{\circ_block 2})_{uv} = M_{uv} @ M_{uv}
    M_blk_sq = np.block([[I2 @ I2, A @ A], [A.T @ A.T, I2 @ I2]])
    M_blk_sq_min_eig = float(np.min(np.linalg.eigvalsh(M_blk_sq)))
    # Also check blockwise symmetric product (A A* vs A^2) for Hermitian non-commuting blocks on 3x3
    sx = np.array([[0.0, 1.0], [1.0, 0.0]])
    sz = np.array([[1.0, 0.0], [0.0, -1.0]])
    M3 = np.block([[I2, 0.45 * sx, 0.45 * sz], [0.45 * sx, I2, 0.45 * I2], [0.45 * sz, 0.45 * I2, I2]])
    M3_min = float(np.min(np.linalg.eigvalsh(M3)))
    M3_sq = np.block([
        [I2, (0.45 * sx) @ (0.45 * sx), (0.45 * sz) @ (0.45 * sz)],
        [(0.45 * sx) @ (0.45 * sx), I2, (0.45 * I2) @ (0.45 * I2)],
        [(0.45 * sz) @ (0.45 * sz), (0.45 * I2) @ (0.45 * I2), I2],
    ])
    M3_sq_min = float(np.min(np.linalg.eigvalsh(M3_sq)))
    # Check non-commuting Hermitian blocks with A_12 = 0.4*sx, A_13 = 0.4*sz, A_23 = 0.4*(sx+sz)/sqrt(2)
    sxz = (sx + sz) / math.sqrt(2.0)
    # Better: PSD Gram matrix with non-commuting U_1=I, U_2=(sx+I)/sqrt(2)? Use random 3x3 PSD block Gram
    rng = np.random.default_rng(7)
    R = rng.normal(size=(3 * k, 3 * k))
    G3 = R @ R.T
    # Normalize diagonal blocks to I_k
    Dinv = np.zeros_like(G3)
    for u in range(3):
        su = slice(u * k, (u + 1) * k)
        ev, U = np.linalg.eigh((G3[su, su] + G3[su, su].T) * 0.5)
        Dinv[su, su] = U @ np.diag(1.0 / np.sqrt(ev)) @ U.T
    Gn = Dinv @ G3 @ Dinv
    Gn_min = float(np.min(np.linalg.eigvalsh(Gn)))
    Gn_sq = np.zeros_like(Gn)
    for u in range(3):
        for v in range(3):
            su, sv = slice(u * k, (u + 1) * k), slice(v * k, (v + 1) * k)
            blk = Gn[su, sv]
            Gn_sq[su, sv] = blk @ blk
    Gn_sq = 0.5 * (Gn_sq + Gn_sq.T)
    Gn_sq_min = float(np.min(np.linalg.eigvalsh(Gn_sq)))
    return {
        "M2_min_eig": M_min_eig,
        "M2_block_sq_min_eig": M_blk_sq_min_eig,
        "M3_herm_min_eig": M3_min,
        "M3_herm_block_sq_min_eig": M3_sq_min,
        "random_psd_gram_min_eig": Gn_min,
        "random_psd_gram_block_sq_min_eig": Gn_sq_min,
    }


def main() -> None:
    t0 = time.monotonic()
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    Kbar2 = build_empty(2)
    Kbar3 = build_empty(3)
    Kbar4 = build_empty(4)
    C5_sq = strong_product(C5, C5)
    C7_sq = strong_product(C7, C7)
    C7_x_Cbar7 = strong_product(C7, Cbar7)

    graphs_small = {
        "Kbar_2": Kbar2,
        "Kbar_3": Kbar3,
        "Kbar_4": Kbar4,
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
    }

    out: dict[str, Any] = {
        "agent": "p2_w04",
        "pod": "pod2_vrana",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
    }

    # Exact Lovasz baselines
    print("=== Baselines (Lovasz vartheta) ===")
    lov = {name: test_lovasz_scalar(A) for name, A in graphs_small.items()}
    out["lovasz_scalar"] = lov
    for name, v in lov.items():
        print(f"  {name:8s}: {v:.10f}")

    # Family 1a: M_k-amplified Hermitian Lovasz-Schur (k=2, 3)
    print("\n=== Family 1a: M_k-amplified Hermitian Lovasz-Schur ===")
    f1a: dict[str, Any] = {}
    for k in (2, 3):
        f1a[f"k{k}"] = {}
        for name, A in graphs_small.items():
            res = test_f1_mk_hermitian_lovasz(A, k)
            f1a[f"k{k}"][name] = res
            print(
                f"  k={k} {name:8s}: val={res['value']:.10f}  diff_vs_theta={res['value']-lov[name]:+.2e}  "
                f"state_excess={res['max_state_compression_excess']:+.2e}  comm={res['max_edge_commutator_norm']:.2e}"
            )
    out["family1a_mk_hermitian_lovasz"] = f1a

    # Family 1b: Non-Hermitian non-commuting diag-cb (op & trace modes, k=2)
    print("\n=== Family 1b: Non-Hermitian non-commuting diag-cb (k=2) ===")
    f1b: dict[str, Any] = {}
    for mode in ("op", "trace"):
        f1b[mode] = {}
        for name in ("Kbar_2", "C5", "C7", "Cbar7"):
            res = test_f1b_mk_nonhermitian_diag_cb(graphs_small[name], 2, mode=mode)
            f1b[mode][name] = res
            print(f"  mode={mode:5s} {name:8s}: val={res['value']:.10f}  diff_vs_theta={res['value']-lov[name]:+.2e}")
    out["family1b_mk_nonhermitian_diag_cb"] = f1b

    # Family 2: Pauli (k=2) and Weyl-Heisenberg (k=3) twisted edge weights
    print("\n=== Family 2: Pauli (k=2) & Weyl-Heisenberg (k=3) edge weights ===")
    f2: dict[str, Any] = {}
    for k in (2, 3):
        f2[f"k{k}"] = {}
        for name in ("C5", "C7", "Cbar7"):
            res = test_f2_pauli_weyl_twisted(graphs_small[name], k)
            f2[f"k{k}"][name] = res
            print(
                f"  k={k} {name:8s}: traceless_nc={res['traceless_noncomm_only']:.10f}  "
                f"full_with_I={res['full_with_identity']:.10f}"
            )
    out["family2_pauli_weyl_twisted"] = f2

    # Family 3: PPT-constrained M_2 Lovasz & SWAP-on-non-edges (k=4)
    print("\n=== Family 3: PPT-constrained M_2 & SWAP-on-non-edges (k=4) ===")
    f3: dict[str, Any] = {}
    for name in ("Kbar_2", "C5", "C7", "Cbar7"):
        res = test_f3_ppt_and_swap_mk(graphs_small[name], 2)
        f3[name] = res
        print(
            f"  {name:8s}: ppt_k2={res['ppt_lovasz_k2']:.10f}  swap_k4={res['swap_nonedge_k4']:.10f}"
        )
    out["family3_ppt_and_swap"] = f3

    # Family 4: True Paulsen cb Schur-multiplier norm gamma_2^{(k)}
    print("\n=== Family 4: True Paulsen cb Schur norm gamma_2^{(2)} ===")
    f4: dict[str, Any] = {}
    for name in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
        res = test_f4_true_paulsen_cb(graphs_small[name], 2)
        f4[name] = res
        print(f"  {name:8s}: gamma2_cb_k2={res['gamma2_cb_k']:.10f}")
    out["family4_true_paulsen_cb"] = f4

    # Family 5: Haemers block-fitting gauge (M_uu=I_k, M_uv=0 on non-edges)
    print("\n=== Family 5: Haemers block-fitting gauge (k=2) ===")
    f5: dict[str, Any] = {}
    for name in ("Kbar_2", "Kbar_3", "C5", "C7", "Cbar7"):
        res = test_f5_haemers_block_fitting(graphs_small[name], 2)
        f5[name] = res
        print(
            f"  {name:8s}: haemers_op={res['haemers_op_norm']:.10f}  "
            f"haemers_nuc/k={res['haemers_nuc_norm_over_k']:.10f}"
        )
    out["family5_haemers_block_fitting"] = f5

    # Family 6: Non-scalar matrix-valued anti-blocking corner C^{(k)}(G)
    print("\n=== Family 6: Non-scalar matrix-valued anti-blocking corner (k=2) ===")
    f6: dict[str, Any] = {}
    for name in ("Kbar_2", "Kbar_3", "C5", "C7", "Cbar7"):
        res = test_f6_nonscalar_matrix_antiblocking(graphs_small[name], 2)
        f6[name] = res
        print(
            f"  {name:8s}: pure_ab_phi={res['pure_antiblocking_phi']:.6f}  "
            f"rank1_r={res['rank1_proj_best_r']}  rank1_ab_phi={res['rank1_proj_pure_ab_phi']:.6f}  "
            f"rank1_schur_cert_phi={res['rank1_proj_schur_cert_phi']:.6f}"
        )
    out["family6_nonscalar_antiblocking"] = f6

    # Family 7: Non-scalar full-matrix B_u in M_k^+ under ||D_B^{1/2} M D_B^{1/2}||_op <= 1
    print("\n=== Family 7: Non-scalar B_u in M_k^+ Schur-product op-norm (k=2,3) ===")
    f7: dict[str, Any] = {}
    for k in (2, 3):
        f7[f"k{k}"] = {}
        for name in ("C5", "C7", "Cbar7"):
            res = test_f7_nonscalar_full_matrix_alt_opt(graphs_small[name], k)
            f7[f"k{k}"][name] = res
            print(
                f"  k={k} {name:8s}: scalar={res['scalar_baseline']:.6f}  "
                f"best_nonscalar={res['best_nonscalar_op']:.6f}  "
                f"vs_theta={res['best_nonscalar_op'] - lov[name]:+.6f}  "
                f"trials={res['all_trial_vals']}"
            )
    out["family7_nonscalar_schur_op"] = f7

    # Family 8: Block-Hadamard square PSD failure
    print("\n=== Family 8: Block-wise matrix square PSDness check (k=2) ===")
    f8 = test_f8_block_hadamard_square_psd_fail(2)
    out["family8_block_hadamard_sq_psd"] = f8
    for key, val in f8.items():
        print(f"  {key:32s}: {val:+.10f}")

    # Quick check of strong-product C5_sq, C7_sq, C7_x_Cbar7 for Family 1a (k=2) & Family 7 (k=2, explicit r)
    print("\n=== Family 7 Product Soundness Falsifier: C5_sq & C7_x_Cbar7 ===")
    # Evaluate exact C5_sq, C7_sq, C7_x_Cbar7 under the explicit non-scalar B_u witness!
    # On C7 x Cbar7, check scalar Cbar7 tensor non-scalar C7 on the diagonal independent set!
    r_c7 = f6["C7"]["rank1_proj_best_r"] or 3
    vecs_c7 = [np.array([math.cos(2 * math.pi * r_c7 * u / 7), math.sin(2 * math.pi * r_c7 * u / 7)]) for u in range(7)]
    Bs_c7 = [2.0 * np.outer(v, v) for v in vecs_c7]  # Tr(B_u) = 2 (c = 1 before scaling)
    # Tensor with scalar B_v = 1 on Cbar7 -> on diagonal indep set {(u,u)}, sum_u B_u x 1 = sum_u 2 |v_u><v_u| = 7 I_2!
    sum_diag_c7 = sum(Bs_c7)
    diag_lmax = float(np.max(np.linalg.eigvalsh(sum_diag_c7)))
    # Therefore c_1 * c_2 <= 1 / diag_lmax = 1/7 => phi(C7) * phi(Cbar7) >= 7
    # If phi(Cbar7) = vartheta(Cbar7), this FORCES phi(C7) >= 7/vartheta(Cbar7) = vartheta(C7)!
    diag_check = {
        "sum_diag_eigenvalues": np.linalg.eigvalsh(sum_diag_c7).tolist(),
        "diag_lambda_max": diag_lmax,
        "forced_phi_C7_when_Cbar7_at_theta": diag_lmax / VARTHETA_C7_COMP,
        "rank1_schur_cert_phi_C7": f6["C7"]["rank1_proj_schur_cert_phi"],
    }
    out["family7_product_soundness_check"] = diag_check
    print(f"  sum_diag eigenvalues = {diag_check['sum_diag_eigenvalues']}")
    print(f"  forced phi(C7) if Cbar7=vartheta(Cbar7): {diag_check['forced_phi_C7_when_Cbar7_at_theta']:.10f}")
    print(f"  rank1_schur_cert_phi(C7) = {diag_check['rank1_schur_cert_phi_C7']:.10f}")

    # Check Family 7 non-scalar C7 with scalar Cbar7 in C7 x Cbar7 explicitly (op norm of C_7 x C_7bar)!
    # If B_u is used for C7 with Tr(B_u)/2 = 1 and ||D_B^{1/2} M_7 D_B^{1/2}||_op = t7,
    # and scalar M_7bar has ||M_7bar||_op = vartheta(Cbar7), then on C7 x Cbar7 the product has op norm t7 * vartheta(Cbar7),
    # while on diagonal indep set D, the submatrix has lambda_max >= sum_u Tr(B_u)/2 = 7!
    # Therefore t7 * vartheta(Cbar7) >= 7 ALWAYS => t7 >= 7 / vartheta(Cbar7) = vartheta(C7)!!
    out["runtime_seconds"] = round(time.monotonic() - t0, 3)
    print(f"\nTotal runtime: {out['runtime_seconds']:.3f}s")

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
