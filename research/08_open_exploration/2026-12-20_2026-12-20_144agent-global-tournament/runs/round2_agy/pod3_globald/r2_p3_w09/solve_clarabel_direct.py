#!/opt/homebrew/opt/python@3.15/bin/python3
"""Direct CLARABEL H_0-reduced 3-point Terwilliger SDP for continuous P_d(rho).

Zero CVXPY overhead: builds the exact sparse conic problem directly for
clarabel.DefaultSolver using column-major upper-triangular sqrt(2)-scaled svec
(verified experimentally against clarabel 0.11.1).

Extracts complete, exact primal AND dual certificates:
  - status == 'Solved' (mapped to 'optimal')
  - primal_obj, dual_obj, duality_gap
  - min_primal_eig across all PSD blocks
  - min_dual_eig across all dual PSD blocks
  - max_eq_residual = ||A_eq x - b_eq||_inf
  - max_ineq_violation = max(0, max(A_ineq x - b_ineq))
  - max_dual_residual = ||A^T z + c||_inf
"""
from __future__ import annotations

import math
import time
from typing import Dict, List, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp

from build_terwilliger_sdp import (
    build_block_projection_matrices,
    build_clique3_sparse,
    build_exact_spatial_data,
    lovasz_theta,
)
from terwilliger_core import TerwilligerAlgebra


def _col_upper_indices(m: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (ri, ci, scale) for CLARABEL col-major upper triangle with sqrt(2) off-diag."""
    ri = np.empty(m * (m + 1) // 2, dtype=np.int32)
    ci = np.empty(m * (m + 1) // 2, dtype=np.int32)
    sc = np.empty(m * (m + 1) // 2, dtype=np.float64)
    p = 0
    s2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            ri[p] = i
            ci[p] = j
            sc[p] = 1.0 if i == j else s2
            p += 1
    return ri, ci, sc


def _svec_to_sym(v: np.ndarray, m: int, ri: np.ndarray, ci: np.ndarray, sc: np.ndarray) -> np.ndarray:
    M = np.zeros((m, m), dtype=np.float64)
    raw = v / sc
    M[ri, ci] = raw
    M[ci, ri] = raw
    return M


def build_b0_reduced_bases(ta: TerwilligerAlgebra) -> Tuple[List[np.ndarray], List[np.ndarray]]:
    """For each block b, compute orthonormal bases (V_b, W_b) where:
      W_b spans the exact B_0\\{0} subspace (must vanish in M^{(0)} at rho=vartheta),
      V_b spans its orthogonal complement B_{>=1} (plus DC in the trivial block).
    """
    q, d = ta.q, ta.d
    r_max = (q - 1) // 2
    b0_1d = [k for k in range(q) if k not in (r_max, q - r_max)]
    P1 = np.zeros((q, q), dtype=float)
    for k_f in b0_1d:
        vec = np.exp(2j * np.pi * k_f * np.arange(q) / q) / math.sqrt(q)
        P1 += np.real(np.outer(vec, np.conj(vec)))
    P1 = 0.5 * (P1 + P1.T)
    B1 = ta.U1.T @ P1 @ ta.U1
    P1p = B1[:ta.d_plus, :ta.d_plus]
    P1m = B1[ta.d_plus:, ta.d_plus:]

    V_list: List[np.ndarray] = []
    W_list: List[np.ndarray] = []
    for k, lam, mu, m_b in ta.blocks:
        n = d - k
        Pp = np.array([[1.0]])
        for _ in range(n):
            Pp = np.kron(Pp, P1p)
        Pm = np.array([[1.0]])
        for _ in range(k):
            Pm = np.kron(Pm, P1m)
        Qp = ta.Q_plus[n][lam]
        Qm = ta.Q_minus[k][mu]
        Pb = np.kron(Qp.T @ Pp @ Qp, Qm.T @ Pm @ Qm)
        if k == 0 and lam == (d,) and mu == ():
            ones_p = ta.U1[:, :ta.d_plus].T @ np.ones(q) / math.sqrt(q)
            ones_n = np.array([1.0])
            for _ in range(n):
                ones_n = np.kron(ones_n, ones_p)
            v0 = Qp.T @ ones_n
            Pb = Pb - np.outer(v0, v0)
        Pb = 0.5 * (Pb + Pb.T)
        ev, evec = np.linalg.eigh(Pb)
        V_b = evec[:, np.abs(ev) < 1e-10]
        W_b = evec[:, np.abs(ev - 1.0) < 1e-10]
        assert V_b.shape[1] + W_b.shape[1] == m_b
        V_list.append(V_b)
        W_list.append(W_b)
    return V_list, W_list


def build_clarabel_block_maps(
    ta: TerwilligerAlgebra,
    H_t_by_k: List[sp.csr_matrix],
    H_a_by_k: List[sp.csr_matrix],
    *,
    V_list: List[np.ndarray] | None = None,
    W_list: List[np.ndarray] | None = None,
    tol: float = 1e-13,
):
    """Build exact sparse maps in CLARABEL col-major sqrt(2)-scaled svec format:
      - L_t[bi]: t -> svec(V_b^T M_b V_b)
      - L_a[bi]: a -> svec(V_b^T X_b V_b)
      - Z_t[bi]: t -> vec(W_b^T M_b [W_b, V_b])  (only if W_list given, for rho=vartheta)
    Also returns svec metadata (m_red, ri, ci, sc) for each block.
    """
    d = ta.d
    d_p, d_m = ta.d_plus, ta.d_minus
    L_t_list: List[sp.csc_matrix] = []
    L_a_list: List[sp.csc_matrix] = []
    Z_t_list: List[sp.csc_matrix] = []
    meta: List[Tuple[int, np.ndarray, np.ndarray, np.ndarray]] = []

    for bi, (k, lam, mu, m_b) in enumerate(ta.blocks):
        n = d - k
        D_k = (d_p ** n) * (d_m ** k)
        Q_full = np.kron(ta.Q_plus[n][lam], ta.Q_minus[k][mu])  # (D_k, m_b)
        if V_list is not None:
            Q = Q_full @ V_list[bi]
            W = Q_full @ W_list[bi] if W_list is not None else None
        else:
            Q = Q_full
            W = None
        m_r = Q.shape[1]
        ri, ci, sc = _col_upper_indices(m_r)
        meta.append((m_r, ri, ci, sc))
        n_svec = len(ri)

        Ha_csc = H_a_by_k[k].tocsc()
        La_dense = np.empty((n_svec, ta.n_v), dtype=float)
        for j in range(ta.n_v):
            col = Ha_csc[:, j].toarray().reshape(D_k, D_k)
            Xb = Q.T @ col @ Q
            Xb = 0.5 * (Xb + Xb.T)
            La_dense[:, j] = Xb[ri, ci] * sc
        La_dense[np.abs(La_dense) < tol] = 0.0
        L_a_list.append(sp.csc_matrix(La_dense))

        Ht_csc = H_t_by_k[k].tocsc()
        Lt_rows = []
        Lt_cols = []
        Lt_vals = []
        Zt_rows = []
        Zt_cols = []
        Zt_vals = []
        n_w = W.shape[1] if W is not None else 0
        w_ri, w_ci, _ = _col_upper_indices(n_w) if n_w > 0 else (np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32), None)
        n_z = len(w_ri) + n_w * m_r

        for j in range(ta.n_triples):
            s0 = Ht_csc.indptr[j]
            s1 = Ht_csc.indptr[j + 1]
            if s0 == s1:
                continue
            idxs = Ht_csc.indices[s0:s1]
            vals = Ht_csc.data[s0:s1]
            rp = idxs // D_k
            cp_ = idxs % D_k
            Mb = (Q[rp].T * vals[None, :]) @ Q[cp_]
            Mb = 0.5 * (Mb + Mb.T)
            v = Mb[ri, ci] * sc
            nz = np.flatnonzero(np.abs(v) > tol)
            if len(nz):
                Lt_rows.append(nz)
                Lt_cols.append(np.full(len(nz), j, dtype=np.int32))
                Lt_vals.append(v[nz])
            if n_w > 0:
                # W^T M W (upper tri) and W^T M V (full n_w x m_r) must BOTH be 0!
                MWW = (W[rp].T * vals[None, :]) @ W[cp_]
                MWW = 0.5 * (MWW + MWW.T)
                MWV = (W[rp].T * vals[None, :]) @ Q[cp_]
                vz = np.concatenate([MWW[w_ri, w_ci], MWV.reshape(-1)])
                nzz = np.flatnonzero(np.abs(vz) > tol)
                if len(nzz):
                    Zt_rows.append(nzz)
                    Zt_cols.append(np.full(len(nzz), j, dtype=np.int32))
                    Zt_vals.append(vz[nzz])

        if Lt_rows:
            L_t_list.append(
                sp.csc_matrix(
                    (np.concatenate(Lt_vals), (np.concatenate(Lt_rows), np.concatenate(Lt_cols))),
                    shape=(n_svec, ta.n_triples),
                )
            )
        else:
            L_t_list.append(sp.csc_matrix((n_svec, ta.n_triples)))

        if n_w > 0:
            if Zt_rows:
                Z_t_list.append(
                    sp.csc_matrix(
                        (np.concatenate(Zt_vals), (np.concatenate(Zt_rows), np.concatenate(Zt_cols))),
                        shape=(n_z, ta.n_triples),
                    )
                )
            else:
                Z_t_list.append(sp.csc_matrix((n_z, ta.n_triples)))
        else:
            Z_t_list.append(sp.csc_matrix((0, ta.n_triples)))

    return L_t_list, L_a_list, Z_t_list, meta


def _independent_rows(A: sp.csc_matrix, tol: float = 1e-11) -> np.ndarray:
    """Return row indices forming a linearly independent basis of A via QR? (Small matrices only.)"""
    if A.shape[0] == 0:
        return np.empty(0, dtype=np.int32)
    Ad = A.toarray() if A.shape[0] * A.shape[1] <= 5_000_000 else None
    if Ad is None:
        return np.arange(A.shape[0], dtype=np.int32)
    _, R, piv = sp.linalg.splu if False else (None, None, None)
    import scipy.linalg
    _, R, piv = scipy.linalg.qr(Ad.T, pivoting=True)
    diag = np.abs(np.diag(R))
    r = int(np.sum(diag > tol * max(1.0, float(diag[0]))))
    return np.sort(piv[:r].astype(np.int32))


def solve_clarabel_p_d(
    ta: TerwilligerAlgebra,
    sp_data: dict,
    rho: float,
    L_t_list: List[sp.csc_matrix],
    L_a_list: List[sp.csc_matrix],
    meta: List[Tuple[int, np.ndarray, np.ndarray, np.ndarray]],
    *,
    Z_t_list: List[sp.csc_matrix] | None = None,
    clq3_data=None,
    use_m_absent: bool = True,
    use_cxc: bool = True,
    use_clq3: bool = True,
    use_lov3: bool = True,
    use_box3: bool = True,
    use_b0_m3_eq: bool = True,
    binary_is_mode: bool = False,
    tol_gap: float = 1e-9,
    tol_feas: float = 1e-9,
    max_iter: int = 200,
    verbose: bool = False,
    direct_solve_method: str = "qdldl",
) -> dict:
    """Solve:  max a_norm[0]   <=>   min -a_norm[0]
    subject to A x + s = b, s in K, where x = [a_norm (n_v); t_norm (n_t)].
    """
    t0 = time.perf_counter()
    q, d, N = ta.q, ta.d, ta.N
    theta = lovasz_theta(q)
    n_v, n_t = ta.n_v, ta.n_triples
    n_x = n_v + n_t
    sigma = float(rho ** d)
    c = sigma / N
    L = sp_data["L"]
    is_theta = abs(rho - theta) < 1e-11

    q_obj = np.zeros(n_x, dtype=np.float64)
    q_obj[0] = -1.0  # minimize -a_norm[0] => maximize Phi_d

    eq_A: List[sp.csc_matrix] = []
    eq_b: List[np.ndarray] = []
    ineq_A: List[sp.csc_matrix] = []  # G x <= h  <=>  G x + s = h, s >= 0
    ineq_b: List[np.ndarray] = []

    def add_eq(A_block: sp.spmatrix, b_vec: np.ndarray) -> None:
        if A_block.shape[0] == 0:
            return
        eq_A.append(sp.csc_matrix(A_block))
        eq_b.append(np.asarray(b_vec, dtype=np.float64).reshape(-1))

    def add_le(G_block: sp.spmatrix, h_vec: np.ndarray) -> None:
        if G_block.shape[0] == 0:
            return
        ineq_A.append(sp.csc_matrix(G_block))
        ineq_b.append(np.asarray(h_vec, dtype=np.float64).reshape(-1))

    Z_va = sp.csc_matrix((1, n_t))
    P_f = sp_data["P_fourier"]

    # ---- Equality constraints ----
    # Sum-RLT-2: P_f[0] @ a == sigma
    add_eq(sp.hstack([sp.csc_matrix(P_f[0:1, :]), Z_va]), np.array([sigma]))

    # B_0\{0} zeros at rho = vartheta
    if is_theta:
        b0_idx = sp_data["b0_eq_idx"]
        add_eq(sp.hstack([sp.csc_matrix(P_f[b0_idx, :]), sp.csc_matrix((len(b0_idx), n_t))]), np.zeros(len(b0_idx)))

    # Sum-RLT-3: sum3 @ t - sigma * a == 0
    sum3 = sp_data["sum3_rows"]
    add_eq(sp.hstack([sp.csc_matrix(-sigma * np.eye(n_v)), sp.csc_matrix(sum3)]), np.zeros(n_v))

    # Optional: B_0\{0} nullspace equations on M^{(0)} at rho = vartheta
    # (note: we filter linearly dependent rows only if small; for d=4 check!)
    if is_theta and use_b0_m3_eq and Z_t_list is not None:
        # Actually instead of potentially redundant Z_t rows, check the exact trace equation
        # sum_b sum_{w} (W_b^T M_b W_b)_{w,w} = 0  (Wait: since M_b >= 0 on V_b AND
        # f_chi^T M^{(0)} f_chi = 0 => W_b^T M_b = 0, enforcing all Z_t rows can create
        # redundant equations -> take exact independent row basis when fast, or enforce
        # only the B_0\{0} trace = 0 if needed!)
        # Note: in fact, W_b^T M_b = 0 has a MUCH smaller direct spatial form:
        #   E[x_0 x_{v_o} hat{x}(chi)] = 0 for all chi in B_0\{0}!
        # Better: for each block, just include Z_t_list[bi] directly if non-redundant!
        # Let's include the diagonal sum3-Fourier zeros (only n_v * |b0_idx| tiny rows) OR test both!
        Z_all = sp.vstack([Z for Z in Z_t_list if Z.shape[0] > 0])
        if Z_all.shape[0] > 0:
            # Remove identically zero rows
            row_norms = np.asarray(np.abs(Z_all).sum(axis=1)).reshape(-1)
            nz_r = np.flatnonzero(row_norms > 1e-12)
            Z_nz = Z_all[nz_r].tocsc()
            if Z_nz.shape[0] <= 2000 and Z_nz.shape[1] <= 1000:
                ind = _independent_rows(Z_nz)
                Z_nz = Z_nz[ind]
            # Wait: for d=4, Z_all is guaranteed to have redundant rows against sum3 + b0_zeros!
            # We only pass the trace-zero scalar equation per block (1 equation per block!), OR
            # let's check: does W_b^T M_b V_b = 0 follow from W_b^T M_b W_b = 0?
            # YES!! Because the FULL matrix M_b is PSD, if W_b^T M_b W_b = 0 then M_b W_b = 0!
            # So if we enforce PSD on the FULL block OR enforce only Z_t_list trace=0:
            # WARNING: if we only enforce PSD on V_b^T M_b V_b, we MUST ALSO enforce
            # W_b^T M_b W_b = 0 AND W_b^T M_b V_b = 0 (since we dropped PSD on W_b)!
            # So keeping Z_nz is mathematically REQUIRED for soundness when dropping W_b!
            # For d=4 where Z_nz might have slight redundancy, Clarabel handles it cleanly via presolve!
            add_eq(sp.hstack([sp.csc_matrix((Z_nz.shape[0], n_v)), Z_nz]), np.zeros(Z_nz.shape[0]))

    # Binary independent-set diagnostic mode (ONLY if explicitly requested!)
    if binary_is_mode:
        e0 = np.zeros((1, n_v))
        e0[0, 0] = 1.0
        add_eq(sp.hstack([sp.csc_matrix(e0), sp.csc_matrix((1, n_t))]), np.array([1.0]))
        edge_orbs = [io for io, vo in enumerate(ta.v_orbits) if io != 0 and all(x <= 1 for x in vo)]
        if edge_orbs:
            Ee = np.zeros((len(edge_orbs), n_v))
            for r_i, o in enumerate(edge_orbs):
                Ee[r_i, o] = 1.0
            add_eq(sp.hstack([sp.csc_matrix(Ee), sp.csc_matrix((len(edge_orbs), n_t))]), np.zeros(len(edge_orbs)))
        e_orbs = np.array(sp_data["triple_edge_orbs"], dtype=np.int32)
        edge_set = set(edge_orbs)
        zero_t = [tid for tid in range(n_t) if any(int(e_orbs[tid, s]) in edge_set for s in range(3))]
        if zero_t:
            Et = sp.csc_matrix((np.ones(len(zero_t)), (np.arange(len(zero_t)), zero_t)), shape=(len(zero_t), n_t))
            add_eq(sp.hstack([sp.csc_matrix((len(zero_t), n_v)), Et]), np.zeros(len(zero_t)))
        diag_pairs = [(tid, int(e_orbs[tid, 1])) for tid in range(n_t) if e_orbs[tid, 0] == 0]
        if diag_pairs:
            di_t = [p[0] for p in diag_pairs]
            di_a = [p[1] for p in diag_pairs]
            Ea = sp.csc_matrix((-np.ones(len(di_a)), (np.arange(len(di_a)), di_a)), shape=(len(di_a), n_v))
            Et2 = sp.csc_matrix((np.ones(len(di_t)), (np.arange(len(di_t)), di_t)), shape=(len(di_t), n_t))
            add_eq(sp.hstack([Ea, Et2]), np.zeros(len(di_t)))

    # ---- Inequality constraints (G x <= h) ----
    # Lovasz-2 (when rho < vartheta)
    if not is_theta:
        add_le(sp.hstack([sp.csc_matrix(sp_data["K_v"][None, :]), Z_va]), np.array([1.0]))

    # Nonzero Fourier PSD (M_2 >= 0): -P_f[1:] @ a <= 0
    add_le(sp.hstack([sp.csc_matrix(-P_f[1:, :]), sp.csc_matrix((n_v - 1, n_t))]), np.zeros(n_v - 1))

    # Box-RLT-2: -a <= 0, a <= 1
    Iv = sp.eye(n_v, format="csc")
    Zv_t = sp.csc_matrix((n_v, n_t))
    add_le(sp.hstack([-Iv, Zv_t]), np.zeros(n_v))
    add_le(sp.hstack([Iv, Zv_t]), np.ones(n_v))

    # Clique-RLT-2
    C2 = sp_data["C2_mat"]
    add_le(sp.hstack([sp.csc_matrix(C2), sp.csc_matrix((C2.shape[0], n_t))]), np.ones(C2.shape[0]))
    rhs_c2_lb = (L + 1.0) - 1.0 / c
    if rhs_c2_lb > 0.0:
        add_le(sp.hstack([sp.csc_matrix(-C2), sp.csc_matrix((C2.shape[0], n_t))]), np.full(C2.shape[0], -rhs_c2_lb))

    # Clique x Clique-RLT-2
    if use_cxc:
        rhs_cxc = 2.0 * L - 1.0 / c
        if rhs_cxc > 0.0:
            CxC = sp_data["CxC_mat"]
            add_le(sp.hstack([sp.csc_matrix(-CxC), sp.csc_matrix((CxC.shape[0], n_t))]), np.full(CxC.shape[0], -rhs_cxc))

    # Lovasz-3 (present & absent)
    if use_lov3 and not is_theta:
        lov3 = sp_data["lov3_row"]
        add_le(sp.hstack([sp.csc_matrix((1, n_v)), sp.csc_matrix(lov3[None, :])]), np.array([sigma]))
        add_le(
            sp.hstack([sp.csc_matrix(N * sp_data["K_v"][None, :]), sp.csc_matrix(-lov3[None, :])]),
            np.array([sigma * (1.0 / c - 1.0)]),
        )

    # Box-RLT-3
    if use_box3:
        e_orbs = np.array(sp_data["triple_edge_orbs"], dtype=np.int32)
        It = sp.eye(n_t, format="csc")
        Zt_v = sp.csc_matrix((n_t, n_v))
        # -t <= 0
        add_le(sp.hstack([Zt_v, -It]), np.zeros(n_t))
        # t - a[e_s] <= 0 for s=0,1,2
        # Deduplicate per-triple if two edges share the same vertex orbit!
        for s in range(3):
            idx_s = np.arange(n_t)
            if s > 0:
                mask = np.ones(n_t, dtype=bool)
                for p_s in range(s):
                    mask &= (e_orbs[:, s] != e_orbs[:, p_s])
                idx_s = np.flatnonzero(mask)
            if len(idx_s):
                m_s = len(idx_s)
                Ga = sp.csc_matrix((-np.ones(m_s), (np.arange(m_s), e_orbs[idx_s, s])), shape=(m_s, n_v))
                Gt = sp.csc_matrix((np.ones(m_s), (np.arange(m_s), idx_s)), shape=(m_s, n_t))
                add_le(sp.hstack([Ga, Gt]), np.zeros(m_s))
        # (1-x_0)(1-x_v)x_w >= 0 <=> a[e1] + a[e2] - t <= 1
        pair_defs = [(0, 1), (0, 2), (1, 2)]
        rows_a_r, rows_a_c, rows_a_v = [], [], []
        rows_t_r, rows_t_c = [], []
        rr = 0
        seen_p = set()
        for tid in range(n_t):
            e0, e1, e2 = int(e_orbs[tid, 0]), int(e_orbs[tid, 1]), int(e_orbs[tid, 2])
            for p_a, p_b in ((min(e0, e1), max(e0, e1)), (min(e0, e2), max(e0, e2)), (min(e1, e2), max(e1, e2))):
                key = (tid, p_a, p_b)
                if key in seen_p:
                    continue
                seen_p.add(key)
                rows_a_r.append(rr)
                rows_a_c.append(p_a)
                rows_a_v.append(1.0)
                if p_a == p_b:
                    rows_a_v[-1] = 2.0
                else:
                    rows_a_r.append(rr)
                    rows_a_c.append(p_b)
                    rows_a_v.append(1.0)
                rows_t_r.append(rr)
                rows_t_c.append(tid)
                rr += 1
        if rr > 0:
            Ga = sp.csc_matrix((rows_a_v, (rows_a_r, rows_a_c)), shape=(rr, n_v))
            Gt = sp.csc_matrix((-np.ones(rr), (rows_t_r, rows_t_c)), shape=(rr, n_t))
            add_le(sp.hstack([Ga, Gt]), np.ones(rr))

    # Clique-RLT-3
    if use_clq3 and clq3_data is not None:
        T_c3, a_rhs_idx, c2_idx = clq3_data
        m_c3 = T_c3.shape[0]
        Ga1 = sp.csc_matrix((-np.ones(m_c3), (np.arange(m_c3), a_rhs_idx)), shape=(m_c3, n_v))
        add_le(sp.hstack([Ga1, sp.csc_matrix(T_c3)]), np.zeros(m_c3))
        # C2[c2_idx] @ a + a[a_rhs_idx] - T_c3 @ t <= 1
        Ga2 = sp.csc_matrix(C2[c2_idx, :]) + sp.csc_matrix((np.ones(m_c3), (np.arange(m_c3), a_rhs_idx)), shape=(m_c3, n_v))
        add_le(sp.hstack([Ga2, sp.csc_matrix(-T_c3)]), np.ones(m_c3))

    # ---- PSD blocks (s = -A_psd x in PSDTriangleConeT(m_r)  <=>  A_psd x + s = 0, s in K) ----
    psd_A: List[sp.csc_matrix] = []
    psd_cones = []
    psd_meta_present = []
    psd_meta_absent = []
    for bi in range(len(ta.blocks)):
        m_r = meta[bi][0]
        if m_r == 0:
            continue
        n_svec = L_t_list[bi].shape[0]
        # M_p = L_t @ t >= 0  <=>  (-L_t @ t) + s = 0, s in PSD(m_r)
        psd_A.append(sp.hstack([sp.csc_matrix((n_svec, n_v)), -L_t_list[bi]]))
        psd_cones.append(clarabel.PSDTriangleConeT(m_r))
        psd_meta_present.append((bi, meta[bi]))
    if use_m_absent:
        for bi in range(len(ta.blocks)):
            m_r = meta[bi][0]
            if m_r == 0:
                continue
            # M_a = L_a @ a - L_t @ t >= 0  <=>  (-L_a @ a + L_t @ t) + s = 0, s in PSD(m_r)
            psd_A.append(sp.hstack([-L_a_list[bi], L_t_list[bi]]))
            psd_cones.append(clarabel.PSDTriangleConeT(m_r))
            psd_meta_absent.append((bi, meta[bi]))

    A_eq_mat = sp.vstack(eq_A, format="csc") if eq_A else sp.csc_matrix((0, n_x))
    b_eq_vec = np.concatenate(eq_b) if eq_b else np.empty(0, dtype=np.float64)
    A_in_mat = sp.vstack(ineq_A, format="csc") if ineq_A else sp.csc_matrix((0, n_x))
    b_in_vec = np.concatenate(ineq_b) if ineq_b else np.empty(0, dtype=np.float64)
    A_psd_mat = sp.vstack(psd_A, format="csc") if psd_A else sp.csc_matrix((0, n_x))
    b_psd_vec = np.zeros(A_psd_mat.shape[0], dtype=np.float64)

    n_eq = A_eq_mat.shape[0]
    n_in = A_in_mat.shape[0]
    A_all = sp.vstack([A_eq_mat, A_in_mat, A_psd_mat], format="csc")
    b_all = np.concatenate([b_eq_vec, b_in_vec, b_psd_vec])
    cones = []
    if n_eq > 0:
        cones.append(clarabel.ZeroConeT(n_eq))
    if n_in > 0:
        cones.append(clarabel.NonnegativeConeT(n_in))
    cones.extend(psd_cones)
    P_zero = sp.csc_matrix((n_x, n_x))

    settings = clarabel.DefaultSettings()
    settings.verbose = verbose
    settings.tol_gap_abs = tol_gap
    settings.tol_gap_rel = tol_gap
    settings.tol_feas = tol_feas
    settings.max_iter = max_iter
    settings.direct_solve_method = direct_solve_method
    settings.presolve_enable = True

    t_build = time.perf_counter() - t0
    t_s0 = time.perf_counter()
    solver = clarabel.DefaultSolver(P_zero, q_obj, A_all, b_all, cones, settings)
    sol = solver.solve()
    t_solve = time.perf_counter() - t_s0

    status_raw = str(sol.status)
    status_map = {
        "SolverStatus.Solved": "optimal",
        "Solved": "optimal",
        "SolverStatus.AlmostSolved": "optimal_inaccurate",
        "AlmostSolved": "optimal_inaccurate",
        "SolverStatus.PrimalInfeasible": "infeasible",
        "PrimalInfeasible": "infeasible",
        "SolverStatus.DualInfeasible": "unbounded",
        "DualInfeasible": "unbounded",
    }
    status = status_map.get(status_raw, status_raw)

    out: dict = {
        "q": q,
        "d": d,
        "rho": float(rho),
        "sigma": sigma,
        "c": c,
        "is_theta": bool(is_theta),
        "n_vars": int(n_x),
        "n_eq": int(n_eq),
        "n_ineq": int(n_in),
        "n_psd_blocks": int(len(psd_cones)),
        "n_psd_svec": int(A_psd_mat.shape[0]),
        "A_nnz": int(A_all.nnz),
        "build_s": round(t_build, 4),
        "solve_s": round(t_solve, 4),
        "status_raw": status_raw,
        "status": status,
        "iterations": int(sol.iterations),
    }

    if status not in {"optimal", "optimal_inaccurate"}:
        out["phi_upper"] = None
        return out

    x = np.asarray(sol.x, dtype=np.float64)
    z = np.asarray(sol.z, dtype=np.float64)
    s = np.asarray(sol.s, dtype=np.float64)

    primal_obj = float(-sol.obj_val)
    dual_obj = float(-sol.obj_val_dual)
    duality_gap = abs(primal_obj - dual_obj) / max(1.0, abs(primal_obj))

    # Exact residuals
    res_all = A_all @ x + s - b_all
    max_eq_res = float(np.max(np.abs(A_eq_mat @ x - b_eq_vec))) if n_eq > 0 else 0.0
    max_ineq_viol = float(max(0.0, np.max(A_in_mat @ x - b_in_vec))) if n_in > 0 else 0.0
    max_dual_res = float(np.max(np.abs(A_all.T @ z + q_obj)))
    min_nonneg_dual = float(np.min(z[n_eq:n_eq + n_in])) if n_in > 0 else 0.0

    # Exact eigenvalues of every primal AND dual PSD block!
    min_primal_eig = float("inf")
    min_dual_eig = float("inf")
    off = n_eq + n_in
    for bi, (m_r, ri, ci, sc) in psd_meta_present + psd_meta_absent:
        ns = len(ri)
        Mp = _svec_to_sym(s[off:off + ns], m_r, ri, ci, sc)
        Zd = _svec_to_sym(z[off:off + ns], m_r, ri, ci, sc)
        min_primal_eig = min(min_primal_eig, float(np.min(np.linalg.eigvalsh(Mp))))
        min_dual_eig = min(min_dual_eig, float(np.min(np.linalg.eigvalsh(Zd))))
        off += ns

    out.update(
        {
            "phi_upper": primal_obj,
            "phi_dual": dual_obj,
            "duality_gap": duality_gap,
            "max_eq_residual": max_eq_res,
            "max_ineq_violation": max_ineq_viol,
            "max_dual_residual": max_dual_res,
            "max_cone_eq_residual": float(np.max(np.abs(res_all))),
            "min_nonneg_dual": min_nonneg_dual,
            "min_primal_eig": min_primal_eig if math.isfinite(min_primal_eig) else 0.0,
            "min_dual_eig": min_dual_eig if math.isfinite(min_dual_eig) else 0.0,
            "solver_receipt": {
                "solver": "CLARABEL",
                "status": status,
                "min_dual_eig": min_dual_eig if math.isfinite(min_dual_eig) else 0.0,
                "max_eq_residual": max_eq_res,
                "duality_gap": duality_gap,
                "min_primal_eig": min_primal_eig if math.isfinite(min_primal_eig) else 0.0,
                "max_dual_residual": max_dual_res,
                "primal_obj": primal_obj,
                "dual_obj": dual_obj,
            },
        }
    )
    return out


def run_benchmark_d123():
    print("=== DIRECT CLARABEL BENCHMARK & CALIBRATION (C_5 d=1,2; C_7 d=1,2,3) ===")
    for q, d, rhos in [
        (5, 1, [lovasz_theta(5)]),
        (5, 2, [lovasz_theta(5)]),
        (7, 1, [lovasz_theta(7)]),
        (7, 2, [3.25884, 3.26, 3.28, 3.30, lovasz_theta(7)]),
        (7, 3, [3.25884, 3.26, 3.28, 3.30, 3.31, lovasz_theta(7)]),
    ]:
        ta = TerwilligerAlgebra(q, d)
        sp_data = build_exact_spatial_data(ta)
        H_t, H_a = build_block_projection_matrices(ta)
        clq3 = build_clique3_sparse(ta, sp_data)
        L_t_full, L_a_full, _, meta_full = build_clarabel_block_maps(ta, H_t, H_a)
        V_list, W_list = build_b0_reduced_bases(ta)
        L_t_b0, L_a_b0, Z_t_b0, meta_b0 = build_clarabel_block_maps(ta, H_t, H_a, V_list=V_list, W_list=W_list)
        theta = lovasz_theta(q)
        print(f"\n--- C_{q}^{d} (theta={theta:.6f}) ---")
        for rho in rhos:
            is_th = abs(rho - theta) < 1e-11
            r = solve_clarabel_p_d(
                ta, sp_data, rho,
                L_t_b0 if is_th else L_t_full,
                L_a_b0 if is_th else L_a_full,
                meta_b0 if is_th else meta_full,
                Z_t_list=Z_t_b0 if is_th else None,
                clq3_data=clq3,
                use_m_absent=True, use_cxc=True, use_clq3=True, use_lov3=True,
                tol_gap=1e-9, tol_feas=1e-9, max_iter=200,
            )
            if r["phi_upper"] is not None:
                print(
                    f"  rho={rho:.5f}: Phi={r['phi_upper']:.8f} dual={r['phi_dual']:.8f} "
                    f"gap={r['duality_gap']:.1e} eq={r['max_eq_residual']:.1e} "
                    f"deig={r['min_dual_eig']:.1e} peig={r['min_primal_eig']:.1e} "
                    f"dres={r['max_dual_residual']:.1e} st={r['status']} it={r['iterations']} "
                    f"t={r['solve_s']:.2f}s (nnz={r['A_nnz']})"
                )
            else:
                print(f"  rho={rho:.5f}: FAILED status={r['status_raw']} t={r['solve_s']:.2f}s")


if __name__ == "__main__":
    run_benchmark_d123()
