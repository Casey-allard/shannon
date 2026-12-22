#!/usr/bin/env python3
"""Goal B helper:
1. Exact 2-step Schrijver theta'(C_7^3 \\ (N[0] U N[u])) for all 4 symmetric orbits
   u in {(0,0,2), (0,0,3), (2,2,2), (3,3,3)} via active-set cutting planes.
2. Exact ker(M_d) / F_d spectral anatomy of theta(C_7^d \\ N[0]) optimal X* and
   the dual nonnegativity matrix Y* (for d = 2, 3), plus comparison against C_5^{2,3}.
3. Exact dual lift test: check whether d=2 active nonnegativity motif lifts to d=3.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from collections import Counter

import clarabel
import numpy as np
import scipy.sparse as sp

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_PATH = os.path.join(BASE_DIR, "goal_b_results.json")


def vartheta_cn(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def pack_sym(M: np.ndarray) -> np.ndarray:
    m = M.shape[0]
    out = np.zeros(m * (m + 1) // 2, dtype=np.float64)
    idx = 0
    rt2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            out[idx] = M[i, j] if i == j else M[i, j] * rt2
            idx += 1
    return out


def unpack_sym(v: np.ndarray, m: int) -> np.ndarray:
    M = np.zeros((m, m), dtype=np.float64)
    idx = 0
    rt2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            val = v[idx] if i == j else v[idx] / rt2
            M[i, j] = val
            M[j, i] = val
            idx += 1
    return M


def cyc_dist(a: int, b: int, n: int) -> int:
    d = (a - b) % n
    return d if d <= n - d else n - d


def solve_c7_3_2step_schrijver(u: tuple[int, int, int], tol: float = 1e-8) -> dict:
    """Exact active-set Schrijver theta'(C_7^3 \\ (N[0] U N[u])) using symmetry group G_u."""
    t0 = time.time()
    n, d = 7, 3
    z = (0, 0, 0)

    def is_e(a, b):
        return a != b and all(min((a[k] - b[k]) % n, (b[k] - a[k]) % n) <= 1 for k in range(d))

    verts = [
        v
        for v in itertools.product(range(n), repeat=d)
        if v != z and v != u and not is_e(z, v) and not is_e(u, v)
    ]
    m = len(verts)
    v_idx = {v: i for i, v in enumerate(verts)}

    if u in [(3, 3, 3), (2, 2, 2)]:
        s3 = list(itertools.permutations([0, 1, 2]))

        def s3_sgn(p):
            inv = sum(1 for i in range(3) for j in range(i + 1, 3) if p[i] > p[j])
            return -1 if inv % 2 else 1

        idems = [
            ((3,), 1, {p: 1.0 / 6.0 for p in s3}),
            ((1, 1, 1), 1, {p: s3_sgn(p) / 6.0 for p in s3}),
            (
                (2, 1),
                2,
                {
                    (0, 1, 2): 1.0 / 3.0,
                    (1, 0, 2): 1.0 / 3.0,
                    (2, 1, 0): -1.0 / 6.0,
                    (0, 2, 1): -1.0 / 6.0,
                    (1, 2, 0): -1.0 / 6.0,
                    (2, 0, 1): -1.0 / 6.0,
                },
            ),
        ]
        group_perms = []
        for p in s3:
            for sw in (0, 1):
                perm = []
                for v in verts:
                    w = tuple(v[p[j]] for j in range(3))
                    if sw:
                        w = tuple((u[j] - w[j]) % n for j in range(3))
                    perm.append(v_idx[w])
                group_perms.append((p, sw, perm))
        blocks = []
        for _, dm, e in idems:
            for sw_sgn in (1.0, -1.0):
                P = np.zeros((m, m), dtype=np.float64)
                for p, sw, perm in group_perms:
                    c = e[p] * (0.5 * (1.0 if sw == 0 else sw_sgn))
                    for i in range(m):
                        P[perm[i], i] += c
                ev, ec = np.linalg.eigh(0.5 * (P + P.T))
                keep = ev > 0.5
                if np.any(keep):
                    blocks.append((ec[:, keep], dm))
        all_perms = [gp[2] for gp in group_perms]
    else:
        gens = []
        for s0 in (1, -1):
            for s1 in (1, -1):
                for sw in (0, 1):
                    perm = [
                        v_idx[
                            (
                                ((s0 * v[0]) % n, (s1 * v[1]) % n, (u[2] - v[2]) % n)
                                if sw
                                else ((s0 * v[0]) % n, (s1 * v[1]) % n, v[2])
                            )
                        ]
                        for v in verts
                    ]
                    gens.append((s0, s1, sw, perm))
        blocks = []
        for c0 in (1, -1):
            for c1 in (1, -1):
                for c2 in (1, -1):
                    P = np.zeros((m, m), dtype=np.float64)
                    for s0, s1, sw, perm in gens:
                        chi = (
                            (1.0 if s0 == 1 else c0)
                            * (1.0 if s1 == 1 else c1)
                            * (1.0 if sw == 0 else c2)
                            / 8.0
                        )
                        for i in range(m):
                            P[perm[i], i] += chi
                    ev, ec = np.linalg.eigh(0.5 * (P + P.T))
                    keep = ev > 0.5
                    if np.any(keep):
                        blocks.append((ec[:, keep], 1))
        all_perms = [g[3] for g in gens]

    assert sum(U.shape[1] * d_ir for U, d_ir in blocks) == m
    # Build exact group-orbit labeling for ALL unordered pairs (i < j) using numpy!
    all_perms_arr = np.array(all_perms, dtype=np.int32)  # (G, m)
    G = all_perms_arr.shape[0]

    # Map every pair (i, j) to canonical orbit representative (min_pair)
    edge_id: dict[int, int] = {}
    ne_id: dict[int, int] = {}
    e_pairs: dict[int, list[tuple[int, int]]] = {}
    ne_pairs: dict[int, list[tuple[int, int]]] = {}
    # Precompute pair -> orbit key via vectorized min over G
    ii, jj = np.triu_indices(m, k=1)
    # Use integer key a*m + b
    pi = all_perms_arr[:, ii]
    pj = all_perms_arr[:, jj]
    a_min = np.minimum(pi, pj)
    b_max = np.maximum(pi, pj)
    keys = np.min(a_min * m + b_max, axis=0)

    # Check edges
    verts_arr = np.array(verts, dtype=np.int32)
    diff = np.abs(verts_arr[ii] - verts_arr[jj])
    cdist = np.minimum(diff, n - diff)
    is_edge = np.all(cdist <= 1, axis=1)

    for idx_p in range(len(ii)):
        key = int(keys[idx_p])
        i, j = int(ii[idx_p]), int(jj[idx_p])
        if is_edge[idx_p]:
            oid = edge_id.get(key)
            if oid is None:
                oid = len(edge_id)
                edge_id[key] = oid
                e_pairs[oid] = []
            e_pairs[oid].append((i, j))
        else:
            oid = ne_id.get(key)
            if oid is None:
                oid = len(ne_id)
                ne_id[key] = oid
                ne_pairs[oid] = []
            ne_pairs[oid].append((i, j))

    n_e = len(edge_id)
    n_ne = len(ne_id)
    # For fast non-edge evaluation from X_full (size m x m): just average over orbit reps!
    ne_rep_i = np.array([ne_pairs[k][0][0] for k in range(n_ne)], dtype=np.int32)
    ne_rep_j = np.array([ne_pairs[k][0][1] for k in range(n_ne)], dtype=np.int32)
    ne_counts = np.array([2 * len(ne_pairs[k]) for k in range(n_ne)], dtype=np.float64)

    var_off = []
    tot = 0
    for U, _ in blocks:
        sz = U.shape[1]
        var_off.append(tot)
        tot += sz * (sz + 1) // 2
    c_obj = np.zeros(tot, dtype=np.float64)
    tr_row = np.zeros(tot, dtype=np.float64)
    ones = np.ones(m, dtype=np.float64)
    for bi, (U, d_ir) in enumerate(blocks):
        sz = U.shape[1]
        off = var_off[bi]
        tr_row[off : off + sz * (sz + 1) // 2] = d_ir * pack_sym(np.eye(sz))
        uj = U.T @ ones
        if np.linalg.norm(uj) > 1e-10:
            c_obj[off : off + sz * (sz + 1) // 2] = -d_ir * pack_sym(np.outer(uj, uj))

    # Build edge rows once
    e_r, e_c, e_d = [], [], []
    tr_nz = np.nonzero(np.abs(tr_row) > 0)[0]
    e_r.append(np.zeros(len(tr_nz), dtype=np.int32))
    e_c.append(tr_nz.astype(np.int32))
    e_d.append(tr_row[tr_nz])
    for k in range(n_e):
        ps = e_pairs[k]
        rr = [p[0] for p in ps] + [p[1] for p in ps]
        cc = [p[1] for p in ps] + [p[0] for p in ps]
        Bk = sp.coo_matrix((np.ones(len(rr)), (rr, cc)), shape=(m, m)).tocsr()
        for bi, (U, d_ir) in enumerate(blocks):
            Bblk = U.T @ (Bk @ U)
            v = d_ir * pack_sym(0.5 * (Bblk + Bblk.T))
            off = var_off[bi]
            nz = np.nonzero(np.abs(v) > 1e-13)[0]
            if len(nz):
                e_r.append(np.full(len(nz), 1 + k, dtype=np.int32))
                e_c.append(off + nz.astype(np.int32))
                e_d.append(v[nz])

    base_r = np.concatenate(e_r)
    base_c = np.concatenate(e_c)
    base_d = np.concatenate(e_d)

    # Precompute permutation arrays for full-matrix symmetrization in X_eval
    ne_row_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    def get_ne_row(k: int) -> tuple[np.ndarray, np.ndarray]:
        cached = ne_row_cache.get(k)
        if cached is not None:
            return cached
        ps = ne_pairs[k]
        rr = [p[0] for p in ps] + [p[1] for p in ps]
        cc = [p[1] for p in ps] + [p[0] for p in ps]
        Bk = sp.coo_matrix((np.ones(len(rr)), (rr, cc)), shape=(m, m)).tocsr()
        cs, ds = [], []
        for bi, (U, d_ir) in enumerate(blocks):
            Bblk = U.T @ (Bk @ U)
            v = d_ir * pack_sym(0.5 * (Bblk + Bblk.T))
            off = var_off[bi]
            nz = np.nonzero(np.abs(v) > 1e-13)[0]
            if len(nz):
                cs.append(off + nz.astype(np.int32))
                ds.append(v[nz])
        res = (np.concatenate(cs), np.concatenate(ds)) if cs else (np.empty(0, dtype=np.int32), np.empty(0))
        ne_row_cache[k] = res
        return res

    def eval_all_ne(x: np.ndarray) -> np.ndarray:
        X_raw = np.zeros((m, m), dtype=np.float64)
        for bi, (U, d_ir) in enumerate(blocks):
            sz = U.shape[1]
            off = var_off[bi]
            Xblk = unpack_sym(x[off : off + sz * (sz + 1) // 2], sz)
            X_raw += d_ir * (U @ Xblk @ U.T)
        # Symmetrize over group G (size 8 or 12)
        X_sym = np.zeros((m, m), dtype=np.float64)
        for g in range(G):
            p = all_perms_arr[g]
            X_sym += X_raw[np.ix_(p, p)]
        X_sym /= float(G)
        return X_sym[ne_rep_i, ne_rep_j]

    # Active-set loop
    active_set: set[int] = set()
    active_list: list[int] = []
    history = []
    theta_val = None
    min_ne_r0 = None
    n_neg_r0 = None
    neg_mass_r0 = None

    print(f"=== 2-step C_7^3 u={u} [n_V2={m}, G={G}, vars={tot}, nE={n_e}, nNE={n_ne}] ===", flush=True)
    for rnd in range(20):
        n_cuts = len(active_list)
        r_parts = [base_r]
        c_parts = [base_c]
        d_parts = [base_d]
        for ci, k in enumerate(active_list):
            cs, ds = get_ne_row(k)
            if len(cs):
                r_parts.append(np.full(len(cs), 1 + n_e + ci, dtype=np.int32))
                c_parts.append(cs)
                d_parts.append(-ds)
        eq_rows = 1 + n_e
        psd_start = eq_rows + n_cuts
        r_lin = np.concatenate(r_parts)
        c_lin = np.concatenate(c_parts)
        d_lin = np.concatenate(d_parts)
        A_lin = sp.csr_matrix((d_lin, (r_lin, c_lin)), shape=(psd_start, tot))
        rn = np.sqrt(np.asarray(A_lin.multiply(A_lin).sum(axis=1)).ravel())
        rn[rn < 1e-12] = 1.0
        w_row = 1.0 / rn
        d_lin_s = d_lin * w_row[r_lin]

        psd_r = np.arange(psd_start, psd_start + tot, dtype=np.int32)
        psd_c = np.arange(tot, dtype=np.int32)
        psd_d = np.full(tot, -1.0, dtype=np.float64)
        A = sp.csc_matrix(
            (np.concatenate([d_lin_s, psd_d]), (np.concatenate([r_lin, psd_r]), np.concatenate([c_lin, psd_c]))),
            shape=(psd_start + tot, tot),
        )
        b_vec = np.zeros(psd_start + tot, dtype=np.float64)
        b_vec[0] = w_row[0]
        cones = [clarabel.ZeroConeT(eq_rows)]
        if n_cuts > 0:
            cones.append(clarabel.NonnegativeConeT(n_cuts))
        cones += [clarabel.PSDTriangleConeT(U.shape[1]) for U, _ in blocks]

        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = tol
        settings.tol_gap_rel = tol
        settings.tol_feas = tol
        settings.equilibrate_enable = True
        settings.equilibrate_max_iter = 10
        ts = time.time()
        sol = clarabel.DefaultSolver(
            sp.csc_matrix((tot, tot)), c_obj, A, b_vec, cones, settings
        ).solve()
        dt = time.time() - ts

        x = np.array(sol.x, dtype=np.float64)
        ne_vals = eval_all_ne(x)
        val = -float(sol.obj_val)
        dval = -float(sol.obj_val_dual)
        min_ne = float(np.min(ne_vals))
        viol_idx = np.nonzero(ne_vals < -1e-6)[0]
        n_viol = int(len(viol_idx))
        neg_mass_w = float(np.sum(ne_counts * np.maximum(0.0, -ne_vals)))
        max_ev_d = 0.0
        if n_cuts > 0:
            for k in active_list[: min(15, n_cuts)]:
                cs, ds = get_ne_row(k)
                rv = float(ds @ x[cs]) / ne_counts[k]
                max_ev_d = max(max_ev_d, abs(rv - ne_vals[k]))
        if rnd == 0:
            theta_val = val
            min_ne_r0 = min_ne
            n_neg_r0 = int(np.sum(ne_vals < -1e-6))
            neg_mass_r0 = neg_mass_w
        history.append(
            {
                "round": rnd,
                "n_cuts": n_cuts,
                "primal_val": val,
                "dual_val": dval,
                "status": str(sol.status),
                "min_entry": min_ne,
                "n_viol": n_viol,
                "neg_mass_w": neg_mass_w,
                "eval_d": max_ev_d,
                "solve_s": round(dt, 3),
            }
        )
        print(
            f"  [r={rnd:02d}] cuts={n_cuts:4d} p={val:.7f} [{sol.status}] minX={min_ne:+.2e} "
            f"viol={n_viol:4d} negM={neg_mass_w:.4f} ev_d={max_ev_d:.1e} ({dt:.2f}s)",
            flush=True,
        )
        if n_viol == 0:
            break
        cands = [int(k) for k in viol_idx[np.argsort(ne_vals[viol_idx])] if int(k) not in active_set]
        if not cands:
            break
        active_set.update(cands[:400])
        active_list = sorted(active_set)

    vd = vartheta_cn(7) ** 3
    return {
        "u": list(u),
        "n_V2": m,
        "group_order": G,
        "n_edge_orbits": n_e,
        "n_nonedge_orbits": n_ne,
        "sym_vars": tot,
        "theta": theta_val,
        "theta_prime": history[-1]["primal_val"],
        "schrijver_gap": theta_val - history[-1]["primal_val"],
        "gamma2": (2.0 + theta_val) / vd,
        "gamma2_prime": (2.0 + history[-1]["primal_val"]) / vd,
        "cond_gap_prime": history[-1]["primal_val"] - (vd - 2.0),
        "min_ne_theta": min_ne_r0,
        "n_neg_lt_m1e6_theta": n_neg_r0,
        "neg_mass_w_theta": neg_mass_r0,
        "n_cuts_final": history[-1]["n_cuts"],
        "converged": history[-1]["n_viol"] == 0,
        "status_final": history[-1]["status"],
        "history": history,
        "elapsed_s": round(time.time() - t0, 3),
    }


def ker_md_spectral_anatomy(n: int, d: int) -> dict:
    """Extend theta(H) optimal X* (and theta'(H) optimal X'*) to {0} U V_H on C_n^d
    and decompose both X and its negative part X_- into ker(M_d) vs F_d = ker(M_d)^perp!
    """
    from script import BdCondModel

    m_f = (n - 1) // 2
    model = BdCondModel(n, d)
    r_th = model.build_and_solve([], tol=1e-9, row_scale=True)
    # Solve full theta'(H) (all non-edge orbits at once for exactness on d<=3)
    r_thp = model.build_and_solve(list(range(model.n_non)), tol=1e-9, row_scale=True)

    # Reconstruct FULL X_H on V_H (size n_V x n_V) via exact B_d formula!
    def build_full_X(x_vec: np.ndarray) -> np.ndarray:
        n_V = model.n_V
        v_map = {v: i for i, v in enumerate(model.Vlist)}
        # Build sector matrices X_sec[a]
        X_secs = {}
        for (a, _), bis in model.ab_groups.items():
            m_w = len(model.blocks[bis[0]]["s_list"])
            X_raw = np.zeros((m_w, m_w), dtype=np.float64)
            for bi in bis:
                blk = model.blocks[bi]
                sz = blk["m"]
                off = model.var_offsets[bi]
                Xblk = unpack_sym(x_vec[off : off + sz * (sz + 1) // 2], sz)
                U = blk["U"]
                X_raw += blk["sym_dim_prod"] * (U @ Xblk @ U.T)
            perms = model._ab_perms[a]
            X_sec = np.zeros((m_w, m_w), dtype=np.float64)
            for pidx in perms:
                X_sec += X_raw[np.ix_(pidx, pidx)]
            X_sec /= float(len(perms))
            X_secs[a] = X_sec
        # Build full matrix using sector formula directly on V_list
        X_full = np.zeros((n_V, n_V), dtype=np.float64)
        V_arr = model.Vlist
        abs_V = [tuple(min(x, n - x) for x in u) for u in V_arr]
        supp_rt = np.array([math.sqrt(1 << sum(1 for x in au if x > 0)) for au in abs_V], dtype=np.float64)
        inv_supp = 1.0 / supp_rt
        s_idx_by_a = {a: model.blocks[bis[0]]["s_idx"] for (a, _), bis in model.ab_groups.items()}
        for a, perm, Ic in model._subsets:
            s_idx = s_idx_by_a[a]
            valid = [i for i in range(n_V) if all(abs_V[i][j] > 0 for j in Ic)]
            if not valid:
                continue
            v_arr = np.array(valid, dtype=np.int32)
            s_pos = np.array([s_idx[tuple(abs_V[i][j] for j in perm)] for i in valid], dtype=np.int32)
            sgn = np.ones(len(valid), dtype=np.float64)
            for i_pos, i in enumerate(valid):
                u = V_arr[i]
                for j in Ic:
                    if u[j] > n - u[j]:
                        sgn[i_pos] = -sgn[i_pos]
            w = sgn * inv_supp[v_arr]
            block = X_secs[a][np.ix_(s_pos, s_pos)]
            X_full[np.ix_(v_arr, v_arr)] += (w[:, None] * w[None, :]) * block
        return 0.5 * (X_full + X_full.T)

    # Embed into full C_n^d (N = n^d) via Theorem 1.2
    all_verts = list(itertools.product(range(n), repeat=d))
    N = len(all_verts)
    v_full_idx = {v: i for i, v in enumerate(all_verts)}
    H_idx = np.array([v_full_idx[v] for v in model.Vlist], dtype=np.int32)
    N0_idx = np.array(
        [i for i, v in enumerate(all_verts) if i != 0 and max(min(x, n - x) for x in v) <= 1],
        dtype=np.int32,
    )

    # 1D DFT matrix for C_n
    omega = np.exp(2j * math.pi / n)
    F1 = np.array([[omega ** (k * x) for x in range(n)] for k in range(n)]) / math.sqrt(n)
    Fd = F1
    for _ in range(d - 1):
        Fd = np.kron(Fd, F1)
    # Identify Fourier modes in ker(M_d) vs F_d (forbidden)
    freqs = list(itertools.product(range(n), repeat=d))
    is_forbid = np.array(
        [any(x != 0 for x in xi) and all(x not in (m_f, n - m_f) for x in xi) for xi in freqs],
        dtype=bool,
    )
    # Also compute exact B_1 eigenvalues
    lam1 = np.array(
        [
            vartheta_cn(n) * (1.0 + math.cos(2.0 * math.pi * k / n) / math.cos(math.pi / n))
            for k in range(n)
        ],
        dtype=np.float64,
    )
    lam_d = np.array([math.prod(lam1[k] for k in xi) for xi in freqs], dtype=np.float64)
    # Zero eigenvalue of M_d = B_1^d - J: at xi=0, lam_d = n^d, J has n^d so eig=0!
    eig_Md = lam_d.copy()
    eig_Md[0] = 0.0

    # Compute real symmetric projector P_forb = Re(Fd[forbid]^H @ Fd[forbid])
    F_forb = Fd[is_forbid, :]
    P_forb = np.real(F_forb.conj().T @ F_forb)
    P_ker = np.eye(N) - P_forb

    # Check exact support of F_d on {0} U V_H vs N(0)
    # Rank of P_forb restricted to {0} U V_H and to N(0)
    U_idx = np.concatenate([[0], H_idx])
    rk_forb_N0 = int(np.linalg.matrix_rank(P_forb[np.ix_(N0_idx, N0_idx)], tol=1e-10))
    ev_forb_U = np.linalg.eigvalsh(P_forb[np.ix_(U_idx, U_idx)])
    rk_forb_U = int(np.sum(ev_forb_U > 1e-10))
    dim_forb_strict_on_U = int(np.sum(ev_forb_U > 1.0 - 1e-10))

    # Build W_d = ker(M_d) cap {g|_{N(0)} = 0}
    ev_W = np.linalg.eigvalsh(P_ker[np.ix_(U_idx, U_idx)])
    dim_Wd = int(np.sum(ev_W > 1.0 - 1e-10))

    results = {
        "n": n,
        "d": d,
        "N": N,
        "n_N0": len(N0_idx),
        "n_U": len(U_idx),
        "dim_ker_Md": int(np.sum(~is_forbid)),
        "dim_F_d": int(np.sum(is_forbid)),
        "deficit": len(U_idx) - int(np.sum(~is_forbid)),
        "rk_forb_N0": rk_forb_N0,
        "rk_forb_U": rk_forb_U,
        "dim_forb_supported_inside_U": dim_forb_strict_on_U,
        "dim_Wd_ker_vanishing_on_N0": dim_Wd,
        "min_nonzero_Md_eig_on_Fd": float(np.min(eig_Md[is_forbid])),
    }

    for tag, res in [("theta", r_th), ("theta_prime", r_thp)]:
        XH = build_full_X(res["x"])
        th = float(np.sum(XH))
        tr_XH = float(np.trace(XH))
        w = XH @ np.ones(model.n_V)
        X_tilde = np.zeros((N, N), dtype=np.float64)
        X_tilde[0, 0] = 1.0 / (1.0 + th)
        X_tilde[0, H_idx] = w / (1.0 + th)
        X_tilde[H_idx, 0] = w / (1.0 + th)
        X_tilde[np.ix_(H_idx, H_idx)] = (th / (1.0 + th)) * XH

        # Split X_tilde into X_+ and X_- (entrywise)
        X_neg = np.minimum(0.0, X_tilde)
        X_pos = np.maximum(0.0, X_tilde)
        # Project energy onto F_d and ker(M_d)
        frob_tot = float(np.sum(X_tilde * X_tilde))
        forb_trace = float(np.trace(P_forb @ X_tilde))
        # Exact <M_d, X_tilde>
        diag_phat = np.real(np.einsum("ij,jk,ik->i", Fd.conj(), X_tilde, Fd))
        md_energy = float(np.sum(eig_Md * diag_phat))
        # Breakdown of forb_trace by frequency orbit?
        forb_e_by_wt = {}
        for idx_xi, xi in enumerate(freqs):
            if not is_forbid[idx_xi]:
                continue
            nz_c = sum(1 for x in xi if x != 0)
            k_wt = str(nz_c)
            forb_e_by_wt[k_wt] = forb_e_by_wt.get(k_wt, 0.0) + float(diag_phat[idx_xi])
        # How much of X_neg lies in F_d vs ker(M_d)?
        neg_frob = float(np.sum(X_neg * X_neg))
        neg_in_forb = float(np.sum(X_neg * (P_forb @ X_neg @ P_forb))) if neg_frob > 0 else 0.0
        # Also linear overlap <P_forb X_tilde, X_neg> (since X_tilde = X_pos + X_neg)
        neg_quad_forb = float(np.trace(P_forb @ X_neg))  # can be negative
        neg_quad_Md = float(np.sum(eig_Md * np.real(np.einsum("ij,jk,ik->i", Fd.conj(), X_neg, Fd))))
        pos_quad_Md = float(np.sum(eig_Md * np.real(np.einsum("ij,jk,ik->i", Fd.conj(), X_pos, Fd))))

        results[tag] = {
            "val": res["primal_val"],
            "tr_XH": tr_XH,
            "sum_XH": th,
            "frob_X_tilde": frob_tot,
            "tr_Pforb_X_tilde": forb_trace,
            "tr_Pforb_X_tilde_frac": forb_trace,  # since tr(X_tilde)=1
            "Md_dot_X_tilde": md_energy,
            "expected_vd_minus_1_plus_th": vartheta_cn(n) ** d - (1.0 + th),
            "forb_trace_by_hamming_weight": {k: round(v, 8) for k, v in sorted(forb_e_by_wt.items())},
            "neg_frob": neg_frob,
            "neg_L1": float(np.sum(np.abs(X_neg))),
            "neg_energy_Md_Xneg": neg_quad_Md,
            "pos_energy_Md_Xpos": pos_quad_Md,
            "tr_Pforb_Xneg": neg_quad_forb,
            "neg_frob_in_Pforb_proj": neg_in_forb,
            "neg_frob_in_Pforb_frac": (neg_in_forb / neg_frob) if neg_frob > 1e-18 else 0.0,
        }
    return results


def main():
    out = {}
    # 1. Exact ker(M_d) / F_d spectral anatomy on C_5^{2,3} and C_7^{2,3}
    print("=== 1. ker(M_d) / F_d Spectral Anatomy ===", flush=True)
    spec = {}
    for n, d in [(5, 2), (7, 2), (5, 3), (7, 3)]:
        r = ker_md_spectral_anatomy(n, d)
        spec[f"C{n}_d{d}"] = r
        print(
            f"  C_{n}^{d}: def={r['deficit']:2d} dim_Fd={r['dim_F_d']:3d} "
            f"dim_Fd_in_U={r['dim_forb_supported_inside_U']:2d} dim_Wd={r['dim_Wd_ker_vanishing_on_N0']:3d} | "
            f"th: Pforb={r['theta']['tr_Pforb_X_tilde']:.6f} Md={r['theta']['Md_dot_X_tilde']:.6f} "
            f"Md(X+)={r['theta']['pos_energy_Md_Xpos']:.5f} Md(X-)={r['theta']['neg_energy_Md_Xneg']:+.5f} | "
            f"th': Pforb={r['theta_prime']['tr_Pforb_X_tilde']:.6f} Md={r['theta_prime']['Md_dot_X_tilde']:.6f}",
            flush=True,
        )
    out["ker_md_spectral_anatomy"] = spec

    # 2. Exact 2-step Schrijver on C_7^3 \ (N[0] U N[u]) for all 4 symmetric orbits
    print("\n=== 2. 2-Step Schrijver on C_7^3 \\ (N[0] U N[u]) ===", flush=True)
    two_step_sch = []
    for u in [(2, 2, 2), (3, 3, 3), (0, 0, 2), (0, 0, 3)]:
        r = solve_c7_3_2step_schrijver(u, tol=1e-8)
        two_step_sch.append(r)
        print(
            f"  DONE u={u}: th={r['theta']:.6f} th'={r['theta_prime']:.6f} "
            f"sch={r['schrijver_gap']:.6f} g2={r['gamma2']:.6f} g2'={r['gamma2_prime']:.6f} "
            f"cuts={r['n_cuts_final']}/{r['n_nonedge_orbits']} ({r['elapsed_s']:.1f}s)",
            flush=True,
        )
    out["c7_d3_2step_schrijver"] = two_step_sch

    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
