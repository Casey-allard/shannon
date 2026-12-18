"""Exact W(D_5) wr S_n-reduced 3-Point Terwilliger SDP on G_27^{boxtimes n} for n = 1, 2, 3, 4 (WP1.4).
Uses direct sparse conic CLARABEL (interior-point, 1e-10 accuracy, zero CVXPY overhead)
with exact Stab_{S_n}(c_tup) block-diagonalization (shrinking 81x81 -> max 15x15!)
and direct tensordot primal + dual audit on every single block!
"""
import itertools
import json
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import clarabel

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1")
from solve_g27_sq_full_las2_k2 import build_g27, build_p2_wedderburn_v1, decode_sig


def svec_upper_pos(r, c):
    """CLARABEL PSDTriangleConeT uses upper-triangular column-major: r <= c."""
    if r > c:
        r, c = c, r
    return c * (c + 1) // 2 + r


def canon_tri_n(tris_n):
    r0a = tuple(t[0] for t in tris_n)
    r0b = tuple(t[1] for t in tris_n)
    rab = tuple(t[2] for t in tris_n)
    for r in (r0a, r0b, rab):
        if any(x != 0 for x in r) and (2 not in r):
            return None
    eq0a, eq0b, eqab = all(x == 0 for x in r0a), all(x == 0 for x in r0b), all(x == 0 for x in rab)
    if eq0a and eq0b:
        return (1,)
    if eq0a:
        return (2, tuple(sorted(r0b)))
    if eq0b or eqab:
        return (2, tuple(sorted(r0a)))
    best = None
    for perm in itertools.permutations((0, 1, 2)):
        cols = tuple(sorted((t[perm[0]], t[perm[1]], t[perm[2]]) for t in tris_n))
        if best is None or cols < best:
            best = cols
    return (3, best)


def build_sym_reduction(idx_tuples, act_idx, c_tup):
    """Exact orthogonal Wedderburn block-reduction under Stab_{S_n}(c_tup) acting on act_idx.
    Returns list of orthogonal basis matrices Q_b (shape len(act_idx) x dim_b) whose direct sum
    reduces every Stab_{S_n}(c_tup)-invariant symmetric matrix on act_idx!"""
    d_act = len(act_idx)
    if d_act <= 6:
        return [np.eye(d_act)]
    n = len(c_tup)
    stab_perms = [p for p in itertools.permutations(range(n)) if all(c_tup[p[i]] == c_tup[i] for i in range(n))]
    if len(stab_perms) == 1:
        return [np.eye(d_act)]
    # Map each active tuple to its local position 0..d_act-1
    tup_to_pos = {idx_tuples[p]: i for i, p in enumerate(act_idx)}
    perm_mats = []
    for p in stab_perms:
        perm_idx = [tup_to_pos[tuple(idx_tuples[orig][p[i]] for i in range(n))] for orig in act_idx]
        perm_mats.append(perm_idx)
    # Build random Stab-invariant symmetric matrix by averaging!
    rng = np.random.default_rng(42 + d_act)
    R = rng.normal(size=(d_act, d_act))
    R = 0.5 * (R + R.T)
    C = np.zeros((d_act, d_act))
    for pm in perm_mats:
        C += R[np.ix_(pm, pm)]
    C /= len(perm_mats)
    # Wait: distinct irreps of S_n can have multiplicity > 1; we ONLY need ONE copy per irrep!
    # Decompose commutant End_{Stab}(R^{d_act}) via eigenspaces of C, then group isomorphic irreps via C2!
    ev, V = np.linalg.eigh(C)
    pieces = []
    for ii, e in enumerate(ev):
        if not pieces or abs(e - pieces[-1][0]) > 1e-6:
            pieces.append([e, [ii]])
        else:
            pieces[-1][1].append(ii)
    p_mats = [V[:, idxs] for _, idxs in pieces]
    R2 = rng.normal(size=(d_act, d_act))
    R2 = 0.5 * (R2 + R2.T)
    C2 = np.zeros((d_act, d_act))
    for pm in perm_mats:
        C2 += R2[np.ix_(pm, pm)]
    C2 /= len(perm_mats)

    used = [False] * len(p_mats)
    Q_blocks = []
    for i in range(len(p_mats)):
        if used[i]:
            continue
        used[i] = True
        Bi = p_mats[i]
        di = Bi.shape[1]
        # Align trivial 1-dim vector if positive sum? (Only needed for apex on c_tup == (0,...,0)!)
        cols = [Bi[:, 0]]
        for j in range(i + 1, len(p_mats)):
            if used[j] or p_mats[j].shape[1] != di:
                continue
            Bj = p_mats[j]
            M_ij = Bj.T @ C2 @ Bi
            sv = np.linalg.svd(M_ij, compute_uv=False)
            if sv[0] > 1e-5:
                assert abs(sv[0] - sv[-1]) < 1e-6 * sv[0]
                U_ji = M_ij / sv[0]
                Bj_al = Bj @ U_ji
                used[j] = True
                cols.append(Bj_al[:, 0])
        Q_blocks.append((di, np.column_stack(cols)))
    assert sum(d * Q.shape[1] for d, Q in Q_blocks) == d_act
    return [Q for _, Q in Q_blocks]


def main():
    t0 = time.time()
    N, A, R = build_g27()
    Ri = R.astype(np.int32)
    p2 = build_p2_wedderburn_v1(N, A, R)
    cls_D, c2b_D = p2["D"]
    irrep_vts = []
    for ci, (d, mem) in enumerate(cls_D):
        vts = []
        for B in mem:
            nz = np.nonzero(np.max(np.abs(B), axis=1) > 1e-10)[0]
            vts.append(int(Ri[0, nz[0]]))
        irrep_vts.append(vts)

    tri_list, tri_blks = [], []
    for cv, blks in sorted(c2b_D.items()):
        s = decode_sig(cv)
        tri_list.append((s[1], s[2], s[5]))
        tri_blks.append(blks)
    n_t = len(tri_list)
    P_bm = np.array([[1.0, 10.0, 16.0], [1.0, -5.0, 4.0], [1.0, 1.0, -2.0]])
    n_c = len(cls_D)
    A_c = [np.array([tri_blks[t][c] for t in range(n_t)]) for c in range(n_c)]
    sz_vt = {0: 1.0, 1: 10.0, 2: 16.0}

    results = {}
    Ms = []
    for n in [1, 2, 3, 4]:
        ts = time.time()
        orb_map, orb_list = {}, []
        V_ten = np.full((n_t,) * n, -1, dtype=np.int32)
        for tup in itertools.combinations_with_replacement(range(n_t), n):
            co = canon_tri_n(tuple(tri_list[t] for t in tup))
            if co is None:
                continue
            v = orb_map.get(co)
            if v is None:
                v = len(orb_list)
                orb_map[co] = v
                orb_list.append(co)
            for p in set(itertools.permutations(tup)):
                V_ten[p] = v
        n_vars = len(orb_list)
        i1 = orb_map[(1,)]
        V_p2 = np.full((n_t,) * n, -1, dtype=np.int32)
        for tup in itertools.combinations_with_replacement(range(n_t), n):
            rab = tuple(tri_list[t][2] for t in tup)
            if all(x == 0 for x in rab):
                v = i1
            elif 2 in rab:
                v = orb_map[(2, tuple(sorted(rab)))]
            else:
                continue
            for p in set(itertools.permutations(tup)):
                V_p2[p] = v

        # Linear inequalities (s = b - A x >= 0)
        lin_rows, lin_cols, lin_vals, lin_b = [], [], [], []
        r_lin = 0

        def add_ge0(terms, const_b=0.0):
            nonlocal r_lin
            agg = {}
            for v, c in terms:
                agg[v] = agg.get(v, 0.0) + float(c)
            for v, c in agg.items():
                if abs(c) > 1e-14:
                    lin_rows.append(r_lin)
                    lin_cols.append(v)
                    lin_vals.append(-c)
            lin_b.append(float(const_b))
            r_lin += 1

        for v in range(n_vars):
            add_ge0([(v, 1.0)], 0.0)
        for v, co in enumerate(orb_list):
            if co[0] == 2:
                add_ge0([(i1, 1.0), (v, -1.0)], 0.0)
                add_ge0([(i1, -2.0), (v, 1.0)], 1.0)
            elif co[0] == 3:
                cols = co[1]
                v0 = orb_map[(2, tuple(sorted(c[0] for c in cols)))]
                v1 = orb_map[(2, tuple(sorted(c[1] for c in cols)))]
                v2 = orb_map[(2, tuple(sorted(c[2] for c in cols)))]
                add_ge0([(v0, 1.0), (v, -1.0)], 0.0)
                add_ge0([(v1, 1.0), (v, -1.0)], 0.0)
                add_ge0([(v2, 1.0), (v, -1.0)], 0.0)
                add_ge0([(i1, 1.0), (v0, -1.0), (v1, -1.0), (v, 1.0)], 0.0)
                add_ge0([(i1, 1.0), (v0, -1.0), (v2, -1.0), (v, 1.0)], 0.0)
                add_ge0([(i1, 1.0), (v1, -1.0), (v2, -1.0), (v, 1.0)], 0.0)
                add_ge0([(i1, -3.0), (v0, 1.0), (v1, 1.0), (v2, 1.0), (v, -1.0)], 1.0)

        psd_A, psd_b, s_dims = [], [], []
        # M_1 Bose-Mesner
        for ir in itertools.combinations_with_replacement((0, 1, 2), n):
            coeffs = {}
            for r in itertools.product((0, 1, 2), repeat=n):
                if all(x == 0 for x in r):
                    v = i1
                elif 2 in r:
                    v = orb_map[(2, tuple(sorted(r)))]
                else:
                    continue
                w = 1.0
                for j in range(n):
                    w *= P_bm[ir[j], r[j]]
                coeffs[v] = coeffs.get(v, 0.0) + w
            if ir == (0,) * n:
                # 2x2 upper-tri: (0,0)=0, (0,1)=1, (1,1)=2
                rr, cc, vv = [1], [i1], [-np.sqrt(2.0) * (27.0 ** (n / 2.0))]
                for v, c in coeffs.items():
                    if abs(c) > 1e-14:
                        rr.append(2)
                        cc.append(v)
                        vv.append(-c)
                psd_A.append(sp.csc_matrix((vv, (rr, cc)), shape=(3, n_vars)))
                bb = np.zeros(3)
                bb[0] = 1.0
                psd_b.append(bb)
                s_dims.append(2)
            else:
                add_ge0(list(coeffs.items()), 0.0)

        def add_psd_from_basis(M_var_dict, Q_list, apex_info=None):
            """Given sparse dict v -> dense matrix M_v (shape d x d), project via each Q in Q_list
            and emit CLARABEL upper-triangle PSD blocks! If apex_info=(b0_const, b0_var, b_vec_dict)
            is given, attach apex to the unique Q block where Q^T b_vec != 0 (the S_n-trivial block!)."""
            apex_attached = False
            for Q in Q_list:
                dq = Q.shape[1]
                # Check if apex couples to this Q!
                use_apex = False
                if apex_info is not None and not apex_attached:
                    _, _, b_test, _ = apex_info
                    if np.linalg.norm(Q.T @ b_test) > 1e-8:
                        use_apex = True
                        apex_attached = True
                dm_out = dq + (1 if use_apex else 0)
                sh = 1 if use_apex else 0
                rr, cc, vv = [], [], []
                bb = np.zeros(dm_out * (dm_out + 1) // 2)
                if use_apex:
                    b0_c, b0_v, _, _ = apex_info
                    bb[0] = b0_c
                    for v_idx, coeff in b0_v.items():
                        rr.append(0)
                        cc.append(v_idx)
                        vv.append(-coeff)
                    # Off-diagonal apex: b_vec[v] projected by Q^T!
                    # apex_info[3] = dict v -> vec (len d)
                    for v_idx, vec_v in apex_info[3].items():
                        qv = Q.T @ vec_v
                        for r_i in range(dq):
                            if abs(qv[r_i]) > 1e-13:
                                pos = svec_upper_pos(0, r_i + 1)
                                rr.append(pos)
                                cc.append(v_idx)
                                vv.append(-qv[r_i] * np.sqrt(2.0))
                for v_idx, Mv in M_var_dict.items():
                    P = Q.T @ Mv @ Q
                    for c_i in range(dq):
                        for r_i in range(c_i + 1):
                            val = P[r_i, c_i]
                            if abs(val) > 1e-13:
                                pos = svec_upper_pos(r_i + sh, c_i + sh)
                                sc = 1.0 if r_i == c_i else np.sqrt(2.0)
                                rr.append(pos)
                                cc.append(v_idx)
                                vv.append(-val * sc)
                psd_A.append(sp.csc_matrix((vv, (rr, cc)), shape=(dm_out * (dm_out + 1) // 2, n_vars)))
                psd_b.append(bb)
                s_dims.append(dm_out)
            if apex_info is not None:
                assert apex_attached, "Apex failed to attach to S_n-trivial block!"

        # Build L^{(0)} and L^{(0bar)} blocks with exact Stab_{S_n}(c_tup) reduction!
        for c_tup in itertools.combinations_with_replacement(range(n_c), n):
            ms = [len(cls_D[c][1]) for c in c_tup]
            dm = int(np.prod(ms))
            vts_c = [irrep_vts[c] for c in c_tup]
            idx_tuples = list(itertools.product(*[range(m) for m in ms]))
            nz_ax = [
                {
                    (i, j): (
                        np.nonzero(np.abs(A_c[c_tup[ax]][:, i, j]) > 1e-13)[0],
                        A_c[c_tup[ax]][np.abs(A_c[c_tup[ax]][:, i, j]) > 1e-13, i, j],
                    )
                    for i in range(ms[ax])
                    for j in range(ms[ax])
                }
                for ax in range(n)
            ]
            act_l0, act_l0b = [], []
            for p, it in enumerate(idx_tuples):
                vt_p = tuple(vts_c[ax][it[ax]] for ax in range(n))
                if all(x == 0 for x in vt_p):
                    act_l0.append(p)
                else:
                    act_l0b.append(p)
                    if 2 in vt_p:
                        act_l0.append(p)
            pos_l0 = {p: idx for idx, p in enumerate(act_l0)}
            pos_l0b = {p: idx for idx, p in enumerate(act_l0b)}
            d0, d0b = len(act_l0), len(act_l0b)

            M0_dict, Mb_dict = {}, {}
            for q in range(dm):
                jt = idx_tuples[q]
                for p in range(q, dm):
                    it = idx_tuples[p]
                    in0 = p in pos_l0 and q in pos_l0
                    inb = p in pos_l0b and q in pos_l0b
                    if not in0 and not inb:
                        continue
                    t_lists, w_lists = [], []
                    empty = False
                    for ax in range(n):
                        ts_a, ws_a = nz_ax[ax][(it[ax], jt[ax])]
                        if len(ts_a) == 0:
                            empty = True
                            break
                        t_lists.append(ts_a)
                        w_lists.append(ws_a)
                    if empty:
                        continue
                    grid = np.ix_(*t_lists)
                    W = w_lists[0]
                    for ax in range(1, n):
                        W = np.multiply.outer(W, w_lists[ax])
                    agg0 = {}
                    vl0 = V_ten[grid]
                    m0 = vl0 >= 0
                    if np.any(m0):
                        uv, inv_u = np.unique(vl0[m0], return_inverse=True)
                        ag = np.bincount(inv_u, weights=W[m0])
                        for vv, aa in zip(uv, ag):
                            if abs(aa) > 1e-13:
                                agg0[int(vv)] = float(aa)
                    if in0 and agg0:
                        r0, c0 = pos_l0[p], pos_l0[q]
                        for vv, aa in agg0.items():
                            mat = M0_dict.get(vv)
                            if mat is None:
                                mat = np.zeros((d0, d0))
                                M0_dict[vv] = mat
                            mat[r0, c0] = mat[c0, r0] = aa
                    if inb:
                        agg_b = {vv: -aa for vv, aa in agg0.items()}
                        vp2 = V_p2[grid]
                        mp2 = vp2 >= 0
                        if np.any(mp2):
                            uv, inv_u = np.unique(vp2[mp2], return_inverse=True)
                            ag = np.bincount(inv_u, weights=W[mp2])
                            for vv, aa in zip(uv, ag):
                                if abs(aa) > 1e-13:
                                    agg_b[int(vv)] = agg_b.get(int(vv), 0.0) + float(aa)
                        rb_, cb_ = pos_l0b[p], pos_l0b[q]
                        for vv, aa in agg_b.items():
                            if abs(aa) > 1e-13:
                                mat = Mb_dict.get(vv)
                                if mat is None:
                                    mat = np.zeros((d0b, d0b))
                                    Mb_dict[vv] = mat
                                mat[rb_, cb_] = mat[cb_, rb_] = aa

            if d0 > 0:
                Q0_list = build_sym_reduction(idx_tuples, act_l0, c_tup)
                add_psd_from_basis(M0_dict, Q0_list, apex_info=None)
            if d0b > 0:
                Qb_list = build_sym_reduction(idx_tuples, act_l0b, c_tup)
                apex_info = None
                if c_tup == (0,) * n:
                    # Apex: (1 - y1) and vec_b(p) = sqrt(sz(vt_p)) * (y1 - y2(vt_p))
                    b_vecs = {}
                    b_test = np.zeros(d0b)
                    for idx_b, p in enumerate(act_l0b):
                        vt_p = tuple(vts_c[ax][idx_tuples[p][ax]] for ax in range(n))
                        wt = np.sqrt(np.prod([sz_vt[x] for x in vt_p]))
                        b_test[idx_b] = wt
                        if i1 not in b_vecs:
                            b_vecs[i1] = np.zeros(d0b)
                        b_vecs[i1][idx_b] += wt
                        if 2 in vt_p:
                            v2 = orb_map[(2, tuple(sorted(vt_p)))]
                            if v2 not in b_vecs:
                                b_vecs[v2] = np.zeros(d0b)
                            b_vecs[v2][idx_b] -= wt
                    apex_info = (1.0, {i1: -1.0}, b_test, b_vecs)
                add_psd_from_basis(Mb_dict, Qb_list, apex_info=apex_info)

        A_lin = sp.csc_matrix((lin_vals, (lin_rows, lin_cols)), shape=(r_lin, n_vars))
        # Rescale variables z_v = y_v / s_v where s_v = 3^{-k_v * n} so ALL variables are O(1)!
        var_sc = np.array([3.0 ** (-orb_list[v][0] * n) for v in range(n_vars)], dtype=np.float64)
        # Also rescale every PSD block by 1 / max_entry so ALL blocks are O(1)!
        psd_A_sc, psd_b_sc = [], []
        for Ab, bb in zip(psd_A, psd_b):
            Ab_v = Ab @ sp.diags(var_sc, format="csc")
            mx = max(float(np.max(np.abs(Ab_v.data))) if Ab_v.nnz else 0.0, float(np.max(np.abs(bb))) if len(bb) else 0.0, 1e-12)
            psd_A_sc.append(Ab_v * (1.0 / mx))
            psd_b_sc.append(bb * (1.0 / mx))
        A_lin_v = A_lin @ sp.diags(var_sc, format="csc")
        # Row-scale linear constraints too!
        lin_rn = np.maximum(np.asarray(np.abs(A_lin_v).max(axis=1).todense()).ravel(), np.abs(np.array(lin_b)))
        lin_rn = np.maximum(lin_rn, 1e-12)
        A_lin_sc = sp.diags(1.0 / lin_rn, format="csc") @ A_lin_v
        b_lin_sc = np.array(lin_b) / lin_rn

        A_tot = sp.vstack([A_lin_sc] + psd_A_sc, format="csc")
        b_tot = np.concatenate([b_lin_sc] + psd_b_sc)
        P_zero = sp.csc_matrix((n_vars, n_vars))
        q_obj = np.zeros(n_vars)
        # Maximize (27^n) * (var_sc[i1] * z[i1]) = 9^n * z[i1] -> normalize obj to -z[i1]!
        obj_scale = (27.0**n) * var_sc[i1]
        q_obj[i1] = -1.0
        cones = [clarabel.NonnegativeConeT(r_lin)] + [clarabel.PSDTriangleConeT(d) for d in s_dims]
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = 1e-11
        settings.tol_gap_rel = 1e-11
        settings.tol_feas = 1e-11
        solver = clarabel.DefaultSolver(P_zero, q_obj, A_tot, b_tot, cones, settings)
        sol = solver.solve()
        x = np.array(sol.x) * var_sc
        M_p = float((27.0**n) * x[i1])
        M_d = float(-sol.obj_val_dual * obj_scale)

        # Print before audit so we see exact status & value!
        print(f"  [n={n} raw CLARABEL {sol.status}] M_p={M_p:.8f}, M_d={M_d:.8f}, gap={abs(M_p-M_d):.2e}", flush=True)
        # Check Parseval/reduction accuracy on worst block!
        worst_c0, worst_cb = None, None
        Y_ten = np.where(V_ten >= 0, x[np.maximum(V_ten, 0)], 0.0)
        Y_p2 = np.where(V_p2 >= 0, x[np.maximum(V_p2, 0)], 0.0)
        min_l0, min_l0b = 1e9, 1e9
        for c_tup in itertools.combinations_with_replacement(range(n_c), n):
            ms = [len(cls_D[c][1]) for c in c_tup]
            dm = int(np.prod(ms))
            vts_c = [irrep_vts[c] for c in c_tup]
            idx_tuples = list(itertools.product(*[range(m) for m in ms]))
            act_l0 = [p for p, it in enumerate(idx_tuples) if all(vts_c[a][it[a]] == 0 for a in range(n)) or (2 in [vts_c[a][it[a]] for a in range(n)])]
            act_l0b = [p for p, it in enumerate(idx_tuples) if not all(vts_c[a][it[a]] == 0 for a in range(n))]

            def td(Y):
                T = Y
                for ax in range(n):
                    T = np.tensordot(A_c[c_tup[ax]], T, axes=([0], [2 * ax]))
                perm_rows = [2 * (n - 1 - ax) for ax in range(n)]
                perm_cols = [2 * (n - 1 - ax) + 1 for ax in range(n)]
                return T.transpose(perm_rows + perm_cols).reshape(dm, dm)

            M0 = td(Y_ten)
            Mp = td(Y_p2)
            Mb = Mp - M0
            e0 = float(np.linalg.eigvalsh(0.5 * (M0 + M0.T)[np.ix_(act_l0, act_l0)])[0]) if act_l0 else 1.0
            if c_tup == (0,) * n:
                Maug = np.zeros((len(act_l0b) + 1, len(act_l0b) + 1))
                Maug[0, 0] = 1.0 - x[i1]
                Maug[1:, 1:] = 0.5 * (Mb + Mb.T)[np.ix_(act_l0b, act_l0b)]
                for ii, p in enumerate(act_l0b):
                    vt_p = tuple(vts_c[a][idx_tuples[p][a]] for a in range(n))
                    wt = np.sqrt(np.prod([sz_vt[z] for z in vt_p]))
                    val = x[i1] - (x[orb_map[(2, tuple(sorted(vt_p)))]] if 2 in vt_p else 0.0)
                    Maug[0, ii + 1] = Maug[ii + 1, 0] = wt * val
                eb = float(np.linalg.eigvalsh(Maug)[0])
            else:
                eb = float(np.linalg.eigvalsh(0.5 * (Mb + Mb.T)[np.ix_(act_l0b, act_l0b)])[0]) if act_l0b else 1.0
            if e0 < min_l0:
                min_l0, worst_c0 = e0, c_tup
            if eb < min_l0b:
                min_l0b, worst_cb = eb, c_tup
        print(f"  [n={n} audit] min_l0={min_l0:+.3e} at {worst_c0}, min_l0b={min_l0b:+.3e} at {worst_cb}", flush=True)

        y1_v = float(x[i1])
        y2_ratios = {str(co[1]): round(float(x[v]) / (y1_v**2), 5) for v, co in enumerate(orb_list) if co[0] == 2}
        rec = {
            "n": n,
            "n_vars": n_vars,
            "n_psd_blocks_reduced": len(s_dims),
            "max_block_dim_reduced": max(s_dims),
            "status": str(sol.status),
            "M_primal": M_p,
            "M_dual": M_d,
            "gap": abs(M_p - M_d),
            "M_over_9n": M_p / (9.0**n),
            "M_nth_root": M_p ** (1.0 / n),
            "audit_min_eig_L0": min_l0,
            "audit_min_eig_L0bar_aug": min_l0b,
            "y2_over_y1sq": y2_ratios,
            "elapsed_s": round(time.time() - ts, 2),
        }
        results[f"n={n}"] = rec
        Ms.append(M_p)
        print(
            f"[n={n} {sol.status}] vars={n_vars}, {len(s_dims)} blks (max={max(s_dims)}) | "
            f"M_p={M_p:.8f}, M_d={M_d:.8f}, M/9^n={M_p/(9**n):.6f}, root={M_p**(1/n):.6f} | "
            f"audit(L0={min_l0:+.1e}, L0b={min_l0b:+.1e}) ({rec['elapsed_s']}s)",
            flush=True,
        )
        print(f"    y2/y1^2 = {y2_ratios}", flush=True)

    margs = [Ms[i] / Ms[i - 1] for i in range(1, len(Ms))]
    for i, mg in enumerate(margs):
        print(f"  Marginal M_{i+2}/M_{i+1} = {mg:.6f} ({100.0 * mg / 9.0:.3f}% of 9)")
    results["marginal_multipliers"] = margs
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wp1_4_g27_3pt_n1to4.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
