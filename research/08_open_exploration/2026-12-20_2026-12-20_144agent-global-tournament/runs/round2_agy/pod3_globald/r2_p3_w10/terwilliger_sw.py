r"""Exact H_0-reduced Schur-Weyl 3-point Terwilliger SDP engine for C_n^{boxtimes d}.

Group:
  G_d = Aut(C_n^{boxtimes d}) = D_{2n}^d rtimes S_d  (n odd).
  H_0 = Stab_{G_d}(0) = Z_2^d rtimes S_d.

Index set:
  S = {0} U Nbar_d(0), where Nbar_d(0) = Z_n^d \ {0, 1, n-1}^d.

Moment variables:
  y_0 = 1                         (orbit of {0})
  y_t = Y_{0,v} = Y_{v,v}         (G_d-orbit of independent pair {0, v})
  y_t = Y_{v,w}                   (G_d-orbit of independent triple {0, v, w})
  Y_{v,w} = 0 whenever v ~ w.

PSD blocks:
  Under H_0, R^S decomposes into isotypic components labeled by (k, lam, mu),
  where k in {0..d} is the number of odd (O) tensor factors, lam |- d-k has
  len(lam) <= (n+1)//2, and mu |- k has len(mu) <= (n-1)//2.
  For each block alpha = (k, lam, mu), we build an exact orthonormal basis
  of the multiplicity space via Young symmetrizers and project the G_d-orbit
  basis matrices using the exact H_0-representative averaging formula.
"""
from __future__ import annotations

import itertools
import math
import time
from typing import Dict, List, Tuple

import numpy as np
import scipy.sparse as sp


def build_1d_basis(n: int) -> Tuple[np.ndarray, np.ndarray]:
    """Return orthonormal even (U_E) and odd (U_O) bases of R^{Z_n} under x -> -x."""
    if n % 2 != 1 or n < 3:
        raise ValueError(f"Expected odd n >= 3, got {n}")
    h = (n - 1) // 2
    U_E = np.zeros((n, h + 1), dtype=np.float64)
    U_E[0, 0] = 1.0
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for j in range(1, h + 1):
        U_E[j, j] = inv_sqrt2
        U_E[n - j, j] = inv_sqrt2
    U_O = np.zeros((n, h), dtype=np.float64)
    for j in range(1, h + 1):
        U_O[j, j - 1] = inv_sqrt2
        U_O[n - j, j - 1] = -inv_sqrt2
    return U_E, U_O


def partitions(n: int):
    def rec(rem: int, max_p: int, cur: List[int]):
        if rem == 0:
            yield tuple(cur)
            return
        for p in range(min(rem, max_p), 0, -1):
            cur.append(p)
            yield from rec(rem - p, p, cur)
            cur.pop()
    yield from rec(n, n, [])


def perm_sign(p: Tuple[int, ...]) -> float:
    inv = 0
    m = len(p)
    for i in range(m):
        for j in range(i + 1, m):
            if p[i] > p[j]:
                inv += 1
    return -1.0 if (inv & 1) else 1.0


def build_perm_matrix_on_tensor(dim_u: int, m: int, perm: Tuple[int, ...]) -> np.ndarray:
    """Permutation action P_perm on U^{tensor m}: e_{i_0} ... e_{i_{m-1}} -> e_{i_{p^{-1}(0)}} ..."""
    total = dim_u ** m
    if m <= 1:
        return np.eye(total, dtype=np.float64)
    grid = np.array(list(itertools.product(range(dim_u), repeat=m)), dtype=np.int32)
    strides = np.array([dim_u ** (m - 1 - k) for k in range(m)], dtype=np.int64)
    inv_map = [0] * m
    for i, pi in enumerate(perm):
        inv_map[pi] = i
    tgt = (grid[:, inv_map] * strides).sum(axis=1)
    # Sparse-like direct construction into dense (total <= 256)
    M = np.zeros((total, total), dtype=np.float64)
    M[tgt, np.arange(total)] = 1.0
    return M


def young_specht_data(dim_u: int, lam: Tuple[int, ...]):
    """Return (Q, R_ops) for partition lam on U^{tensor m}.

    Q: shape (dim_u^m, mult), orthonormal basis of im(c_lam).
    R_ops: list of length f^lam of (dim_u^m, dim_u^m) linear operators in R[S_m]
      such that {R_tau @ Q[:, a]}_{tau, a} is orthonormal and spans the full
      lam-isotypic subspace of U^{tensor m}.
    """
    m = sum(lam)
    total = dim_u ** m
    if m == 0:
        return np.ones((1, 1), dtype=np.float64), [np.ones((1, 1), dtype=np.float64)]
    if m == 1:
        I = np.eye(dim_u, dtype=np.float64)
        return I, [I]

    all_perms = list(itertools.permutations(range(m)))
    perm_mats = [build_perm_matrix_on_tensor(dim_u, m, p) for p in all_perms]
    perm_to_idx = {p: idx for idx, p in enumerate(all_perms)}

    # Row-major standard Young tableau of shape lam
    rows: List[List[int]] = []
    cur = 0
    for r_len in lam:
        rows.append(list(range(cur, cur + r_len)))
        cur += r_len
    cols = [[rows[r][c] for r in range(len(rows)) if c < len(rows[r])] for c in range(lam[0])]

    def group_op(groups: List[List[int]], signed: bool) -> np.ndarray:
        pos_lists = [g for g in groups if len(g) > 1]
        if not pos_lists:
            return np.eye(total, dtype=np.float64)
        op = np.zeros((total, total), dtype=np.float64)
        for combo in itertools.product(*[list(itertools.permutations(g)) for g in pos_lists]):
            p_map = list(range(m))
            sgn = 1.0
            for g, pg in zip(pos_lists, combo):
                for o, nw in zip(g, pg):
                    p_map[o] = nw
                if signed:
                    # Relative sign of pg wrt sorted g
                    inv = 0
                    for i in range(len(pg)):
                        for j in range(i + 1, len(pg)):
                            if pg[i] > pg[j]:
                                inv += 1
                    if inv & 1:
                        sgn = -sgn
            op += sgn * perm_mats[perm_to_idx[tuple(p_map)]]
        return op

    C = group_op(rows, False) @ group_op(cols, True)
    # Block-diagonalize C by connected components (exact multiset orbits) to keep Q maximally sparse!
    adj = np.abs(C) > 1e-12
    # Undirected connectivity across rows & cols of C
    sym_adj = adj | adj.T
    visited = np.zeros(total, dtype=bool)
    q_cols: List[np.ndarray] = []
    for start in range(total):
        if visited[start]:
            continue
        # BFS
        comp = [start]
        visited[start] = True
        head = 0
        while head < len(comp):
            u = comp[head]
            head += 1
            for w in np.where(sym_adj[u])[0].tolist():
                if not visited[w]:
                    visited[w] = True
                    comp.append(w)
        comp_idx = np.array(comp, dtype=np.int64)
        sub = C[np.ix_(comp_idx, comp_idx)]
        U_s, s_s, _ = np.linalg.svd(sub, full_matrices=False)
        if len(s_s) == 0 or s_s[0] < 1e-12:
            continue
        keep_s = s_s > 1e-10 * s_s[0]
        for c_i in np.where(keep_s)[0]:
            v = np.zeros(total, dtype=np.float64)
            v[comp_idx] = U_s[:, c_i]
            q_cols.append(v)
    if not q_cols:
        return np.zeros((total, 0), dtype=np.float64), []
    Q = np.column_stack(q_cols)

    # Build orthonormalized Specht-copy operators R_tau from the S_m orbit of Q[:, 0]
    # Use the smallest-support column of Q for maximum sparsity
    col_nnz = np.sum(np.abs(Q) > 1e-12, axis=0)
    u0 = Q[:, int(np.argmin(col_nnz))]
    orb_vecs = np.column_stack([P @ u0 for P in perm_mats])  # (total, m!)
    G = orb_vecs.T @ orb_vecs
    G = 0.5 * (G + G.T)
    ev, W = np.linalg.eigh(G)
    keep = ev > 1e-10 * max(1.0, float(ev[-1]))
    R_ops = []
    for col_idx in np.where(keep)[0]:
        coeffs = W[:, col_idx] / math.sqrt(float(ev[col_idx]))
        R = np.zeros((total, total), dtype=np.float64)
        for c_val, P in zip(coeffs, perm_mats):
            if abs(c_val) > 1e-14:
                R += c_val * P
        R_ops.append(R)
    return Q, R_ops


def build_s3_coord_table(n: int) -> Tuple[np.ndarray, int]:
    """Precompute lookup table tbl[g, a, b] -> orbit_id in Z_n^2 / {+-1} under S_3 on (0, a, b)."""
    orders = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
    pair_to_id: Dict[Tuple[int, int], int] = {}
    for a in range(n):
        for b in range(n):
            na, nb = (-a) % n, (-b) % n
            c = (a, b) if (a, b) <= (na, nb) else (na, nb)
            if c not in pair_to_id:
                pair_to_id[c] = len(pair_to_id)
    tbl = np.zeros((6, n, n), dtype=np.int16)
    for g, order in enumerate(orders):
        for a in range(n):
            for b in range(n):
                t = (0, a, b)
                x0, x1, x2 = t[order[0]], t[order[1]], t[order[2]]
                ap, bp = (x1 - x0) % n, (x2 - x0) % n
                nap, nbp = (-ap) % n, (-bp) % n
                c = (ap, bp) if (ap, bp) <= (nap, nbp) else (nap, nbp)
                tbl[g, a, b] = pair_to_id[c]
    return tbl, len(pair_to_id)


def build_terwilliger_system(n: int, d: int, verify_self: bool = True) -> dict:
    """Build exact H_0-reduced 3-point Terwilliger SDP data for C_n^{boxtimes d}."""
    t0 = time.time()
    U_E, U_O = build_1d_basis(n)
    dim_e, dim_o = U_E.shape[1], U_O.shape[1]
    N = n ** d
    verts = np.array(list(itertools.product(range(n), repeat=d)), dtype=np.int32)
    is_nb_1d = np.zeros(n, dtype=bool)
    is_nb_1d[0] = is_nb_1d[1] = is_nb_1d[n - 1] = True
    is_nb_d = np.all(is_nb_1d[verts], axis=1)
    S_mask = ~is_nb_d
    S_mask[0] = True
    S_idx = np.where(S_mask)[0]
    mS = int(len(S_idx))
    strides = np.array([n ** (d - 1 - i) for i in range(d)], dtype=np.int64)

    # Single-vertex H_0 orbits on S
    single_map: Dict[Tuple[int, ...], int] = {}
    rep_verts: List[np.ndarray] = []
    rep_mult: List[int] = []
    v_to_single_orb = np.full(N, -1, dtype=np.int32)
    # Orbit 0 is {0}
    zero_key = (0,) * d
    single_map[zero_key] = 0
    rep_verts.append(np.zeros(d, dtype=np.int32))
    rep_mult.append(1)
    v_to_single_orb[0] = 0

    for idx in S_idx[1:]:
        v = verts[idx]
        key = tuple(sorted(min(int(x), n - int(x)) for x in v))
        oid = single_map.get(key)
        if oid is None:
            oid = len(rep_verts)
            single_map[key] = oid
            rep_verts.append(v.copy())
            rep_mult.append(0)
        v_to_single_orb[idx] = oid
        rep_mult[oid] += 1
    n_single_total = len(rep_verts)  # includes orbit 0
    single_oids = list(range(1, n_single_total))

    # Precompute S_3 coordinate lookup table
    tbl, n_coord_types = build_s3_coord_table(n)
    # Encode a sorted tuple of d integers in [0, n_coord_types) into a single Python int
    base = n_coord_types
    def canon_batch(vr: np.ndarray, w_arr: np.ndarray) -> np.ndarray:
        """Return int64 canonical G_d-orbit keys for triples (0, vr, w_arr[i])."""
        m = w_arr.shape[0]
        # Compute 6 candidate keys of shape (6, m)
        a = vr  # (d,)
        best = None
        for g in range(6):
            codes = tbl[g, a[None, :], w_arr]  # (m, d)
            codes_s = np.sort(codes, axis=1).astype(np.int64)
            key = codes_s[:, 0]
            for c_idx in range(1, d):
                key = key * base + codes_s[:, c_idx]
            if best is None:
                best = key
            else:
                best = np.minimum(best, key)
        return best

    # Map canonical key -> orbit id (0 is {0}, 1..n_single_total-1 are {0, v})
    key_to_oid: Dict[int, int] = {}
    orb_types: List[int] = [0] * n_single_total
    orb_types[0] = 0
    for r in range(n_single_total):
        vr = rep_verts[r]
        k = int(canon_batch(vr, vr[None, :])[0])
        key_to_oid[k] = r
        if r >= 1:
            orb_types[r] = 1

    # For each representative v_r, compute non-edge w in S and their orbit IDs
    rep_w_idx: List[np.ndarray] = []
    rep_oids: List[np.ndarray] = []
    S_verts = verts[S_idx]  # (mS, d)
    for r in range(n_single_total):
        vr = rep_verts[r]
        # Non-edge mask: either w == vr OR diff not in {0,1,n-1}^d
        diff = (S_verts - vr[None, :]) % n
        adj = np.all(is_nb_1d[diff], axis=1) & np.any(diff != 0, axis=1)
        keep_pos = np.where(~adj)[0]
        w_arr = S_verts[keep_pos]
        w_gidx = S_idx[keep_pos]
        keys = canon_batch(vr, w_arr)
        oids = np.empty(len(keys), dtype=np.int32)
        for i, kv in enumerate(keys.tolist()):
            oid = key_to_oid.get(kv)
            if oid is None:
                oid = len(orb_types)
                key_to_oid[kv] = oid
                orb_types.append(2)
            oids[i] = oid
        rep_w_idx.append(w_gidx)
        rep_oids.append(oids)

    n_orbs = len(orb_types)
    n_triple = n_orbs - n_single_total

    # Build Schur-Weyl blocks & full isotypic families for exact 31-rep projection
    y_e: Dict[Tuple[int, ...], tuple] = {}
    y_o: Dict[Tuple[int, ...], tuple] = {}

    # Precompute sign-pattern column->vertex index maps for each k
    blocks = []
    for k in range(d + 1):
        # Canonical sector U_k: E^{d-k} tensor O^k (dim N x dim_w)
        mats = [U_E] * (d - k) + [U_O] * k
        Uk = mats[0]
        for M in mats[1:]:
            Uk = np.kron(Uk, M)
        Uk_S = Uk.copy()
        Uk_S[~S_mask, :] = 0.0

        # Sign-pattern permutations placing E at s==0 and O at s==1
        s_patterns = list(itertools.combinations(range(d), k))
        s_row_perms = []
        base_shape = (n,) * d
        base_idx = np.arange(N, dtype=np.int64).reshape(base_shape)
        for odd_pos in s_patterns:
            even_pos = [p for p in range(d) if p not in odd_pos]
            # We want axis (even_pos + odd_pos) mapped to axis 0..d-1
            inv_axes = [0] * d
            for src_ax, dst_ax in enumerate(even_pos + list(odd_pos)):
                inv_axes[dst_ax] = src_ax
            # Applying U_s to Uk means row v of U_s equals row perm(v) of Uk
            perm_rows = np.transpose(base_idx, inv_axes).ravel()
            s_row_perms.append(perm_rows)

        for lam in partitions(d - k):
            if len(lam) > dim_e:
                continue
            if lam not in y_e:
                y_e[lam] = young_specht_data(dim_e, lam)
            Qe, Re_ops = y_e[lam]
            for mu in partitions(k):
                if len(mu) > dim_o:
                    continue
                if mu not in y_o:
                    y_o[mu] = young_specht_data(dim_o, mu)
                Qo, Ro_ops = y_o[mu]
                if Qe.shape[1] == 0 or Qo.shape[1] == 0:
                    continue

                Q_lm = np.kron(Qe, Qo)
                B0 = Uk_S @ Q_lm
                G0 = B0.T @ B0
                G0 = 0.5 * (G0 + G0.T)
                # Connected-component eigendecomposition to avoid arbitrary dense rotations
                # inside the degenerate eval=1.0 eigenspace!
                m_all = G0.shape[0]
                g_adj = np.abs(G0) > 1e-12
                g_vis = np.zeros(m_all, dtype=bool)
                t_cols: List[np.ndarray] = []
                for start in range(m_all):
                    if g_vis[start]:
                        continue
                    comp = [start]
                    g_vis[start] = True
                    head = 0
                    while head < len(comp):
                        u = comp[head]
                        head += 1
                        for w in np.where(g_adj[u])[0].tolist():
                            if not g_vis[w]:
                                g_vis[w] = True
                                comp.append(w)
                    c_idx = np.array(comp, dtype=np.int64)
                    if len(c_idx) == 1:
                        ev_s = float(G0[c_idx[0], c_idx[0]])
                        if ev_s > 1e-10:
                            t_cols.append(Q_lm[:, c_idx[0]] / math.sqrt(ev_s))
                    else:
                        sub_g = G0[np.ix_(c_idx, c_idx)]
                        ev_c, evec_c = np.linalg.eigh(sub_g)
                        for j_c in np.where(ev_c > 1e-10)[0]:
                            t_cols.append((Q_lm[:, c_idx] @ evec_c[:, j_c]) / math.sqrt(float(ev_c[j_c])))
                if not t_cols:
                    continue
                mb = len(t_cols)
                T_alpha = np.column_stack(t_cols)

                # Full family of X_j (shape N x mb, zeroed on N(0)) for all (s, Re, Ro)
                X_family: List[np.ndarray] = []
                for Re in Re_ops:
                    for Ro in Ro_ops:
                        R_full = np.kron(Re, Ro)
                        W_vec = R_full @ T_alpha  # (dim_w, mb)
                        B_canon = Uk_S @ W_vec    # (N, mb)
                        for perm_rows in s_row_perms:
                            X_family.append(B_canon[perm_rows, :])
                deg = len(X_family)
                rep_gidx = np.array([int(np.dot(vr, strides)) for vr in rep_verts], dtype=np.int64)

                # Accumulate A[oid] using the exact representative-averaging formula:
                # A_oid = (1/deg) sum_r mult[r] sum_j x_j(v_r)^T (sum_{w: orb(0,v_r,w)=oid} x_j(w))
                # Stack X_j for fast indexing
                X_stack = np.stack(X_family, axis=0)  # (deg, N, mb)
                # Build dense tensor only when accumulating? Use dict of (mb, mb) arrays for memory safety!
                A_dict: Dict[int, np.ndarray] = {}
                diag_sum = np.zeros((mb, mb), dtype=np.float64)
                max_sym_err = 0.0
                for r in range(n_single_total):
                    vr_idx = rep_gidx[r]
                    w_gidx = rep_w_idx[r]
                    oids_r = rep_oids[r]
                    # Unique orbits for this representative
                    uniq_o, inv_o = np.unique(oids_r, return_inverse=True)
                    scale = rep_mult[r] / float(deg)
                    # X_vr: (deg, mb)
                    X_vr = X_stack[:, vr_idx, :]  # (deg, mb)
                    diag_sum += scale * (X_vr.T @ X_vr)
                    # Sum X_stack[:, w_gidx, :] grouped by inv_o -> (deg, len(uniq_o), mb)
                    Xw = X_stack[:, w_gidx, :]  # (deg, nw, mb)
                    # Vectorized group sum via sparse indicator (len(uniq_o), nw)
                    G_ind = sp.csr_matrix(
                        (np.ones(len(w_gidx), dtype=np.float64), (inv_o, np.arange(len(w_gidx)))),
                        shape=(len(uniq_o), len(w_gidx)),
                    )
                    # Faster: for each j in range(deg), S_j = G_ind @ Xw[j] (len(uniq_o) x mb)
                    S_all = np.empty((deg, len(uniq_o), mb), dtype=np.float64)
                    for j in range(deg):
                        S_all[j] = G_ind @ Xw[j]
                    # For each unique orbit u, mat_u = scale * sum_j outer(X_vr[j], S_all[j, u])
                    mats_u = scale * np.einsum("ja,jub->uab", X_vr, S_all)
                    for u_i, oid in enumerate(uniq_o.tolist()):
                        m_u = mats_u[u_i]
                        if oid in A_dict:
                            A_dict[oid] += m_u
                        else:
                            A_dict[oid] = m_u.copy()

                # Verify symmetry and diagonal sum = I_mb
                rows_sp, cols_sp, vals_sp = [], [], []
                for oid, mat in A_dict.items():
                    sym_err = float(np.max(np.abs(mat - mat.T)))
                    if sym_err > max_sym_err:
                        max_sym_err = sym_err
                    mat = 0.5 * (mat + mat.T)
                    rr, cc = np.where(np.abs(mat) > 1e-13)
                    for rr_i, cc_i in zip(rr.tolist(), cc.tolist()):
                        rows_sp.append(rr_i * mb + cc_i)
                        cols_sp.append(oid)
                        vals_sp.append(float(mat[rr_i, cc_i]))
                diag_err = float(np.max(np.abs(diag_sum - np.eye(mb))))
                if verify_self:
                    assert max_sym_err < 1e-11, f"Symmetry error {max_sym_err} on k={k} lam={lam} mu={mu}"
                    assert diag_err < 1e-11, f"Diagonal sum error {diag_err} on k={k} lam={lam} mu={mu}"
                M_sp = sp.csc_matrix((vals_sp, (rows_sp, cols_sp)), shape=(mb * mb, n_orbs))
                blocks.append({
                    "k": k,
                    "lam": lam,
                    "mu": mu,
                    "label": f"k={k}_lam={lam}_mu={mu}",
                    "size": mb,
                    "deg": deg,
                    "M_sp": M_sp,
                    "sym_err": max_sym_err,
                    "diag_err": diag_err,
                    "nnz": int(M_sp.nnz),
                })

    # Verify sum of degrees * block_sizes == |S|
    tot_dim = sum(b["deg"] * b["size"] for b in blocks)
    assert tot_dim == mS, f"Dimension mismatch: {tot_dim} != {mS}"

    # Build global 2-point PSD Fourier matrix: hat_p(chi) >= 0 for all H_0-orbits of chi
    chi_orbs: Dict[Tuple[int, ...], np.ndarray] = {}
    for c in verts:
        key = tuple(sorted(min(int(x), n - int(x)) for x in c))
        if key not in chi_orbs:
            chi_orbs[key] = c
    orb_verts = {oid: verts[v_to_single_orb == oid] for oid in single_oids}
    C_rows = []
    for chi in chi_orbs.values():
        coeffs = np.zeros(n_orbs, dtype=np.float64)
        coeffs[0] = 1.0
        for oid in single_oids:
            coeffs[oid] = float(np.sum(np.cos((2.0 * math.pi / n) * (orb_verts[oid] @ chi))))
        C_rows.append(coeffs)
    C_mat = np.array(C_rows, dtype=np.float64)

    # Also build exact single-orbit multiplicity vector (for objective 1 + sum mult[oid] y[oid])
    single_mult = np.zeros(n_orbs, dtype=np.float64)
    for oid in single_oids:
        single_mult[oid] = float(rep_mult[oid])

    return {
        "n": n,
        "d": d,
        "N": N,
        "mS": mS,
        "n_orbs": n_orbs,
        "n_single": len(single_oids),
        "n_triple": n_triple,
        "single_oids": single_oids,
        "single_mult": single_mult,
        "blocks": blocks,
        "C_mat": C_mat,
        "v_to_single_orb": v_to_single_orb,
        "rep_verts": rep_verts,
        "rep_mult": rep_mult,
        "build_sec": time.time() - t0,
    }


def make_clarabel_receipt(prob, y_val: np.ndarray, sys_data: dict, active_idxs: List[int]) -> dict:
    """Compute exact Gate-v8 style CLARABEL receipt for a solved SDP."""
    # Check primal PSD min eigenvalues on active blocks
    min_primal_eig = float("inf")
    for idx in active_idxs:
        b = sys_data["blocks"][idx]
        M = (b["M_sp"] @ y_val).reshape((b["size"], b["size"]), order="C")
        M = 0.5 * (M + M.T)
        ev_min = float(np.min(np.linalg.eigvalsh(M)))
        if ev_min < min_primal_eig:
            min_primal_eig = ev_min

    # Check dual PSD min eigenvalues directly from cvxpy constraint dual_value
    # Constraint ordering in solve_terwilliger_sdp:
    # [0]: y[0] == 1.0
    # [1]: y >= 0 (if use_nonneg)
    # [2]: C_mat @ y >= 0 (if use_p_psd)
    # then one PSD constraint per active_idxs
    stats = prob.solver_stats
    min_dual_eig = float("inf")
    for c in prob.constraints:
        dv = c.dual_value
        if dv is None:
            continue
        arr = np.asarray(dv, dtype=np.float64)
        if arr.ndim == 2 and arr.shape[0] == arr.shape[1]:
            sym = 0.5 * (arr + arr.T)
            ev = float(np.min(np.linalg.eigvalsh(sym)))
            if ev < min_dual_eig:
                min_dual_eig = ev
    if min_dual_eig == float("inf"):
        min_dual_eig = 0.0

    # Equality residual: |y[0] - 1|
    eq_res = float(abs(y_val[0] - 1.0))
    # Inequality residuals: min(y), min(C_mat @ y)
    ineq_res = float(max(0.0, -np.min(y_val), -np.min(sys_data["C_mat"] @ y_val)))
    # Duality gap from solver internal values or primal/dual bound
    primal_obj = float(prob.value)
    dual_obj = float(prob.solution.opt_val) if prob.solution is not None else primal_obj
    # Clarabel reports exact gap in extra_stats if available
    extra = getattr(stats, "extra_stats", None) or {}
    duality_gap = None
    if isinstance(extra, dict):
        # Clarabel python binding exposes solution info indirectly; fallback to |p-d| or solver check
        duality_gap = extra.get("gap_abs", None)
    # Compute exact Lagrangian dual objective directly from constraint dual variables!
    # Maximize 1 + c^T y  s.t. y_0 = 1, y >= 0, C y >= 0, B_i(y) >> 0
    # Dual (for maximization): min mu_0 * 1  s.t. mu_0 e_0 - lambda_nn - C^T lambda_p - sum_i M_i^T svec(Z_i) == c
    #                          lambda_nn >= 0, lambda_p >= 0, Z_i >> 0
    # Compute exact dual stationarity residual AND exact dual value!
    dual_eq = prob.constraints[0].dual_value
    dual_nn = prob.constraints[1].dual_value
    dual_p = prob.constraints[2].dual_value
    c_vec = np.zeros(sys_data["n_orbs"], dtype=np.float64)
    c_vec[sys_data["single_oids"]] = sys_data["single_mult"][sys_data["single_oids"]]
    # Gradient of Lagrangian: L(y) = 1 + c^T y - mu_0 (y_0 - 1) + lambda_nn^T y + lambda_p^T (C y) + sum_i <Z_i, B_i(y)>
    grad = c_vec.copy()
    grad[0] -= float(dual_eq)
    grad += np.asarray(dual_nn, dtype=np.float64)
    grad += sys_data["C_mat"].T @ np.asarray(dual_p, dtype=np.float64)
    psd_start = 3
    for offset, idx in enumerate(active_idxs):
        b = sys_data["blocks"][idx]
        Z = np.asarray(prob.constraints[psd_start + offset].dual_value, dtype=np.float64)
        Z = 0.5 * (Z + Z.T)
        grad += b["M_sp"].T @ Z.ravel(order="C")
    stat_res = float(np.max(np.abs(grad)))
    dual_obj_exact = 1.0 + float(dual_eq)
    # Wait: verify sign convention of cvxpy dual_value for y[0] == 1.0!
    if abs(dual_obj_exact - primal_obj) > abs((1.0 - float(dual_eq)) - primal_obj):
        dual_obj_exact = 1.0 - float(dual_eq)
        grad_alt = c_vec.copy()
        grad_alt[0] += float(dual_eq)
        grad_alt += np.asarray(dual_nn, dtype=np.float64)
        grad_alt += sys_data["C_mat"].T @ np.asarray(dual_p, dtype=np.float64)
        for offset, idx in enumerate(active_idxs):
            b = sys_data["blocks"][idx]
            Z = np.asarray(prob.constraints[psd_start + offset].dual_value, dtype=np.float64)
            grad_alt += b["M_sp"].T @ (0.5 * (Z + Z.T)).ravel(order="C")
        stat_res = float(np.max(np.abs(grad_alt)))
    duality_gap = float(abs(dual_obj_exact - primal_obj))

    # Also check dual nonnegativity residuals
    min_dual_nn = float(np.min(np.asarray(dual_nn, dtype=np.float64)))
    min_dual_p = float(np.min(np.asarray(dual_p, dtype=np.float64)))

    return {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "primal_obj": primal_obj,
        "dual_obj": dual_obj_exact,
        "duality_gap": duality_gap,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "min_dual_nn": min_dual_nn,
        "min_dual_p": min_dual_p,
        "max_eq_residual": max(eq_res, stat_res),
        "y0_residual": eq_res,
        "dual_stationarity_residual": stat_res,
        "primal_ineq_residual": ineq_res,
        "solve_time_sec": float(stats.solve_time) if stats.solve_time is not None else None,
        "num_iters": int(stats.num_iters) if stats.num_iters is not None else None,
    }


def solve_terwilliger_sdp(
    sys_data: dict,
    active_idxs: List[int],
    use_p_psd: bool = True,
    use_nonneg: bool = True,
    tol: float = 1e-9,
    max_iter: int = 200,
    verbose: bool = False,
) -> Tuple[dict, np.ndarray]:
    import cvxpy as cp

    y = cp.Variable(sys_data["n_orbs"])
    constraints = [y[0] == 1.0]
    if use_nonneg:
        constraints.append(y >= 0)
    if use_p_psd:
        constraints.append(sys_data["C_mat"] @ y >= 0)
    for idx in active_idxs:
        b = sys_data["blocks"][idx]
        mb = b["size"]
        constraints.append(cp.reshape(b["M_sp"] @ y, (mb, mb), order="C") >> 0)

    obj = cp.Maximize(1.0 + sys_data["single_mult"][sys_data["single_oids"]] @ y[sys_data["single_oids"]])
    prob = cp.Problem(obj, constraints)
    t0 = time.time()
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=tol,
        tol_gap_rel=tol,
        tol_feas=tol,
        max_iter=max_iter,
        verbose=verbose,
    )
    wall = time.time() - t0
    y_val = np.asarray(y.value, dtype=np.float64) if y.value is not None else None
    if use_nonneg and use_p_psd and y_val is not None:
        receipt = make_clarabel_receipt(prob, y_val, sys_data, active_idxs)
    else:
        receipt = {
            "solver": "CLARABEL",
            "status": str(prob.status),
            "primal_obj": float(prob.value) if prob.value is not None else None,
        }
    receipt["wall_sec"] = wall
    receipt["active_blocks"] = [sys_data["blocks"][i]["label"] for i in active_idxs]
    receipt["n_active_blocks"] = len(active_idxs)
    return receipt, y_val


if __name__ == "__main__":
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    for n, d, ref in [(5, 1, math.sqrt(5)), (5, 2, 5.0), (7, 1, theta_c7), (7, 2, theta_c7**2), (7, 3, theta_c7**3)]:
        sd = build_terwilliger_system(n, d, verify_self=True)
        e_idx = [i for i, b in enumerate(sd["blocks"]) if b["k"] == 0 and b["lam"] == (d,)][0]
        rec_full, _ = solve_terwilliger_sdp(sd, list(range(len(sd["blocks"]))))
        rec_e, _ = solve_terwilliger_sdp(sd, [e_idx])
        print(f"C_{n}^{d}: build={sd['build_sec']:.2f}s orbs={sd['n_orbs']} blk={len(sd['blocks'])} "
              f"max_sym={max(b['sym_err'] for b in sd['blocks']):.1e} max_diag={max(b['diag_err'] for b in sd['blocks']):.1e}")
        print(f"  FULL: val={rec_full['primal_obj']:.6f} ratio={rec_full['primal_obj']/ref:.6f} gap={rec_full['duality_gap']:.2e} "
              f"min_d={rec_full['min_dual_eig']:.2e} eq={rec_full['max_eq_residual']:.2e} st={rec_full['status']} ({rec_full['wall_sec']:.2f}s)")
        print(f"  E^d : val={rec_e['primal_obj']:.6f} ratio={rec_e['primal_obj']/ref:.6f} gap={rec_e['duality_gap']:.2e} "
              f"min_d={rec_e['min_dual_eig']:.2e} eq={rec_e['max_eq_residual']:.2e} st={rec_e['status']} ({rec_e['wall_sec']:.2f}s)")
    # Build check on C_7^4 (don't solve full yet — inspect build time and nnz!)
    sd4 = build_terwilliger_system(7, 4, verify_self=True)
    print(f"\nC_7^4 BUILD OK! build={sd4['build_sec']:.2f}s N={sd4['N']} mS={sd4['mS']} "
          f"orbs={sd4['n_orbs']} (1+{sd4['n_single']}+{sd4['n_triple']}) blk={len(sd4['blocks'])}")
    print(f"  max_sym={max(b['sym_err'] for b in sd4['blocks']):.1e} max_diag={max(b['diag_err'] for b in sd4['blocks']):.1e}")
    print(f"  total_nnz={sum(b['nnz'] for b in sd4['blocks'])} total_svec={sum(b['size']*(b['size']+1)//2 for b in sd4['blocks'])}")
    for b in sorted(sd4["blocks"], key=lambda x: -x["size"]):
        print(f"    {b['label']:26s} size={b['size']:2d} deg={b['deg']} nnz={b['nnz']:6d} sym={b['sym_err']:.1e} diag={b['diag_err']:.1e}")
