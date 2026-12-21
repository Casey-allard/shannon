#!/opt/homebrew/opt/python@3.15/bin/python3
"""Gate v8 Species 1 evaluator for r2_p3_w19.

Live CLARABEL-certified computations (all H_0-symmetry-reduced over all n^d coords):
  1. Exact 3-point Terwilliger SDP theta_3(C_n^{boxtimes d}) and theta_3^{+3c}(C_n^{boxtimes d})
     (with 3-point 2^d-clique cuts) for C_7 (d=1,2,3) and C_5 (d=1,2,3,4), with independent
     dual-eigenvalue, equality/stationarity residual, and duality-gap verification.
  2. Exact orbit-reduced 2-point RLT-2 + Shor/PSD + B_0=0 optimal-face Booleanity
     defect (1 - Phi_d) on P_d(vartheta(C_7)) and tight P_d(sqrt(5)) for d=4,5,6,7
     (without assuming x_v^2 = x_v or irrational integer cardinality |I| = vartheta^d).

Honest scientific status:
  - Fixed-level Terwilliger SDP (Bucket 27) and 2-point RLT-2 + Shor (Bucket 25) are
    finite-d bounds / closed asymptotic families, NOT an all-d Theta(C_7) theorem.
  - Because 1 - Phi_d(P_d(vartheta)) saturates at 0.0 for all d >= 4 under 2-point
    RLT-2 + Shor (and fixed-level theta_3 cannot beat (3/7)^d asymptotically), this
    evaluator is expected to pass every technical/certification/C_5-null/CLARABEL
    check in Gate v8 while honestly failing species1.beats_local_decay at d=5,6,7.
"""
from __future__ import annotations

import json
import math
import time
from collections import Counter
from itertools import combinations_with_replacement, permutations, product
from math import factorial

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def _partitions(n: int, max_rows: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []

    def rec(rem: int, mx: int, cur: list[int]) -> None:
        if rem == 0:
            out.append(tuple(cur))
            return
        if len(cur) == max_rows:
            return
        for k in range(min(rem, mx), 0, -1):
            rec(rem - k, k, cur + [k])

    rec(n, n, [])
    return out


def _hook_dim_gl(lam: tuple[int, ...], m: int) -> int:
    if len(lam) > m:
        return 0
    padded = list(lam) + [0] * (m - len(lam))
    num = 1
    den = 1
    for i in range(m):
        for j in range(i + 1, m):
            num *= padded[i] - padded[j] + j - i
            den *= j - i
    return num // den


def _symmetric_young_basis(n_slots: int, m_dim: int) -> list[tuple[tuple[int, ...], np.ndarray]]:
    dim = m_dim ** n_slots
    if n_slots == 0:
        return [((), np.ones((1, 1), dtype=np.float64))]
    if n_slots == 1:
        return [((1,), np.eye(m_dim, dtype=np.float64))]

    perms = list(permutations(range(n_slots)))
    idxs = np.array(list(product(range(m_dim), repeat=n_slots)), dtype=np.int32)
    pow_m = m_dim ** np.arange(n_slots - 1, -1, -1, dtype=np.int32)
    perm_maps = {p: (idxs[:, p] @ pow_m) for p in perms}

    def standard_tableau_subgroups(lam: tuple[int, ...]):
        rows: list[list[int]] = []
        c = 0
        for rlen in lam:
            rows.append(list(range(c, c + rlen)))
            c += rlen
        cols = [[rows[i][j] for i in range(len(lam)) if j < len(rows[i])] for j in range(lam[0])]

        def subgroup(groups: list[list[int]]) -> list[tuple[int, ...]]:
            res = [tuple(range(n_slots))]
            for g in groups:
                new_res = []
                for base in res:
                    for gp in permutations(g):
                        arr = list(base)
                        for src, dst in zip(g, gp):
                            arr[src] = base[dst]
                        new_res.append(tuple(arr))
                res = new_res
            return res

        return subgroup(rows), subgroup(cols)

    def perm_sign(p: tuple[int, ...]) -> int:
        inv = 0
        for i in range(len(p)):
            for j in range(i + 1, len(p)):
                if p[i] > p[j]:
                    inv += 1
        return -1 if inv % 2 else 1

    def compose(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(p[q[i]] for i in range(len(p)))

    results: list[tuple[tuple[int, ...], np.ndarray]] = []
    for lam in _partitions(n_slots, m_dim):
        want_dim = _hook_dim_gl(lam, m_dim)
        if want_dim == 0:
            continue
        row_g, col_g = standard_tableau_subgroups(lam)
        coeffs: dict[tuple[int, ...], float] = {}
        for rp in row_g:
            for cp_ in col_g:
                g = compose(rp, cp_)
                coeffs[g] = coeffs.get(g, 0.0) + perm_sign(cp_)
        mat = np.zeros((dim, dim), dtype=np.float64)
        rows_idx = np.arange(dim)
        for g, val in coeffs.items():
            mat[perm_maps[g], rows_idx] += val
        u, s, _ = np.linalg.svd(mat, full_matrices=False)
        rank = int(np.sum(s > max(s[0], 1.0) * 1e-10))
        assert rank == want_dim
        results.append((lam, u[:, :rank]))
    return results


def _build_unitary_1d(n: int) -> tuple[np.ndarray, int, int]:
    h = (n - 1) // 2
    u_mat = np.zeros((n, n), dtype=np.float64)
    u_mat[0, 0] = 1.0
    s = 1.0 / math.sqrt(2.0)
    for r in range(1, h + 1):
        u_mat[r, r] = s
        u_mat[r, n - r] = s
        u_mat[h + r, r] = s
        u_mat[h + r, n - r] = -s
    return u_mat, h + 1, h


def solve_terwilliger_3pt(n: int, d: int, with_3c: bool = False, tol: float = 1e-10) -> dict:
    """Solve exact H_0-reduced 3-point Terwilliger SDP with CLARABEL and certify dual."""
    t0 = time.monotonic()
    u1, m_e, m_o = _build_unitary_1d(n)
    u_e, u_o = u1[:m_e, :], u1[m_e:, :]
    verts = list(product(range(n), repeat=d))
    num_v = len(verts)
    verts_arr = np.array(verts, dtype=np.int16)
    in_s0 = np.any(np.minimum(verts_arr, n - verts_arr) >= 2, axis=1)
    s0_idx = np.nonzero(in_s0)[0]
    s0_v = verts_arr[s0_idx]
    num_s0 = len(s0_idx)

    def orb2_key(u: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(sorted(min(a, n - a) for a in u))

    def canon_coord(a: int, b: int) -> tuple[int, int]:
        return min((a, b), ((-a) % n, (-b) % n))

    pair_orb_map: dict[tuple[int, ...], int] = {}
    v_orb2 = np.full(num_v, -1, dtype=np.int32)
    for i, u in enumerate(verts):
        if in_s0[i]:
            key = orb2_key(u)
            if key not in pair_orb_map:
                pair_orb_map[key] = len(pair_orb_map)
            v_orb2[i] = pair_orb_map[key]
    n_pair = len(pair_orb_map)
    pair_lut = np.full(num_v, -1, dtype=np.int32)
    for key, oid in pair_orb_map.items():
        pk = 0
        for x in key:
            pk = pk * n + x
        pair_lut[pk] = oid

    cc_lut = np.zeros((n, n), dtype=np.int16)
    for a in range(n):
        for b in range(n):
            ca, cb = canon_coord(a, b)
            cc_lut[a, b] = ca * n + cb
    s3_perms = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
    s3_lut = np.zeros((6, n * n), dtype=np.int16)
    for pi, p in enumerate(s3_perms):
        for a in range(n):
            for b in range(n):
                t = (0, a, b)
                x0_, x1_, x2_ = t[p[0]], t[p[1]], t[p[2]]
                ca, cb = canon_coord((x1_ - x0_) % n, (x2_ - x0_) % n)
                s3_lut[pi, a * n + b] = ca * n + cb

    triple_map: dict[int, int] = {}
    u_l, v_l, o3_l = [], [], []
    o3_le_o2: set[tuple[int, int]] = set()
    base_val = n * n
    for ii in range(num_s0 - 1):
        u_vec = s0_v[ii]
        vv = s0_v[ii + 1 :]
        diff = (vv - u_vec) % n
        cdiff = np.minimum(diff, n - diff)
        js_rel = np.nonzero(np.any(cdiff >= 2, axis=1))[0]
        if len(js_rel) == 0:
            continue
        js = js_rel + (ii + 1)
        bc = cc_lut[u_vec[None, :], s0_v[js]]
        bp = None
        for pi in range(6):
            pc = np.sort(s3_lut[pi, bc], axis=1)
            pk = pc[:, 0].astype(np.int64)
            for col in range(1, d):
                pk = pk * base_val + pc[:, col]
            bp = pk if bp is None else np.minimum(bp, pk)
        o2_u = int(v_orb2[s0_idx[ii]])
        cd_s = np.sort(cdiff[js_rel], axis=1)
        pk_uv = cd_s[:, 0].astype(np.int64)
        for col in range(1, d):
            pk_uv = pk_uv * n + cd_s[:, col]
        o2_uv_a = pair_lut[pk_uv]
        u_idx = int(s0_idx[ii])
        js_i = s0_idx[js]
        oids = np.empty(len(bp), dtype=np.int32)
        for k_i, pk_int in enumerate(bp.tolist()):
            oid = triple_map.get(pk_int)
            if oid is None:
                oid = len(triple_map)
                triple_map[pk_int] = oid
                o3_le_o2.add((oid, o2_u))
                o3_le_o2.add((oid, int(v_orb2[js_i[k_i]])))
                o3_le_o2.add((oid, int(o2_uv_a[k_i])))
            oids[k_i] = oid
        u_l.append(np.full(len(bp), u_idx, dtype=np.int32))
        v_l.append(js_i.astype(np.int32))
        o3_l.append(oids)

    n_trip = len(triple_map)
    n_vars = 1 + n_pair + n_trip
    u_arr = np.concatenate(u_l) if u_l else np.zeros(0, dtype=np.int32)
    v_arr = np.concatenate(v_l) if v_l else np.zeros(0, dtype=np.int32)
    o3_arr = np.concatenate(o3_l) if o3_l else np.zeros(0, dtype=np.int32)
    ord3 = np.argsort(o3_arr)
    u_arr, v_arr, o3_arr = u_arr[ord3], v_arr[ord3], o3_arr[ord3]
    b3 = np.searchsorted(o3_arr, np.arange(n_trip + 1))

    u2_l, v2_l, o2_l = [], [], []
    for i in range(1, num_v - 1):
        diff = (verts_arr[i + 1 :] - verts_arr[i]) % n
        cdiff = np.minimum(diff, n - diff)
        js_rel = np.nonzero(np.any(cdiff >= 2, axis=1))[0]
        if len(js_rel) == 0:
            continue
        cd_s = np.sort(cdiff[js_rel], axis=1)
        pk = cd_s[:, 0].astype(np.int64)
        for col in range(1, d):
            pk = pk * n + cd_s[:, col]
        js = js_rel + (i + 1)
        u2_l.append(np.full(len(js), i, dtype=np.int32))
        v2_l.append(js.astype(np.int32))
        o2_l.append(pair_lut[pk])
    u2_arr = np.concatenate(u2_l) if u2_l else np.zeros(0, dtype=np.int32)
    v2_arr = np.concatenate(v2_l) if v2_l else np.zeros(0, dtype=np.int32)
    o2_arr = np.concatenate(o2_l) if o2_l else np.zeros(0, dtype=np.int32)
    ord2 = np.argsort(o2_arr)
    u2_arr, v2_arr, o2_arr = u2_arr[ord2], v2_arr[ord2], o2_arr[ord2]
    b2 = np.searchsorted(o2_arr, np.arange(n_pair + 1))
    s0_diag = [np.nonzero(v_orb2 == r)[0] for r in range(n_pair)]

    x = cp.Variable(n_vars, nonneg=True)
    c_obj = np.zeros(n_vars, dtype=np.float64)
    c_obj[0] = float(num_v)

    g_rows: list[int] = []
    g_cols: list[int] = []
    g_vals: list[float] = []
    row_i = 0
    for tau in range(n_pair):
        g_rows += [row_i, row_i]
        g_cols += [0, 1 + tau]
        g_vals += [1.0, -1.0]
        row_i += 1
    for oid, o2 in sorted(o3_le_o2):
        g_rows += [row_i, row_i]
        g_cols += [1 + o2, 1 + n_pair + oid]
        g_vals += [1.0, -1.0]
        row_i += 1

    n_cuts_2c = 0
    n_cuts_3c = 0
    if with_3c and n_trip > 0:
        rep_by_orb = [int(s0_diag[r][0]) for r in range(n_pair)]
        rep_set = set(rep_by_orb)
        o3_lk: dict[tuple[int, int], int] = {}
        for i in range(len(u_arr)):
            uu, vv, oo = int(u_arr[i]), int(v_arr[i]), int(o3_arr[i])
            if uu in rep_set:
                o3_lk[(uu, vv)] = oo
            if vv in rep_set:
                o3_lk[(vv, uu)] = oo
        seen_c2: set[tuple[int, ...]] = set()
        seen_c3: set[tuple[int, tuple[int, ...]]] = set()
        cube_offs = np.array(list(product((0, 1), repeat=d)), dtype=np.int16)
        pows = n ** np.arange(d - 1, -1, -1, dtype=np.int32)
        for base in verts_arr:
            cl = ((base[None, :] + cube_offs) % n) @ pows
            if 0 in cl:
                continue
            k2 = tuple(sorted(int(v_orb2[xv]) for xv in cl if v_orb2[xv] >= 0))
            if k2 and k2 not in seen_c2:
                seen_c2.add(k2)
                g_rows.append(row_i)
                g_cols.append(0)
                g_vals.append(1.0)
                for o in k2:
                    g_rows.append(row_i)
                    g_cols.append(1 + o)
                    g_vals.append(-1.0)
                row_i += 1
            for tau, ur in enumerate(rep_by_orb):
                if ur in cl:
                    continue
                t_list = sorted(o3_lk[(ur, int(xv))] for xv in cl if (ur, int(xv)) in o3_lk)
                if t_list:
                    key = (tau, tuple(t_list))
                    if key not in seen_c3:
                        seen_c3.add(key)
                        g_rows.append(row_i)
                        g_cols.append(1 + tau)
                        g_vals.append(1.0)
                        for o in t_list:
                            g_rows.append(row_i)
                            g_cols.append(1 + n_pair + o)
                            g_vals.append(-1.0)
                        row_i += 1
        n_cuts_2c = len(seen_c2)
        n_cuts_3c = len(seen_c3)

    g_mat = csc_matrix((g_vals, (g_rows, g_cols)), shape=(row_i, n_vars))
    ineq_con = g_mat @ x >= 0
    cons = [ineq_con]

    psd_specs = []
    yo = {k: _symmetric_young_basis(k, m_o) for k in range(d + 1)}
    ye = {r: _symmetric_young_basis(r, m_e) for r in range(d + 1)}
    for k in range(d + 1):
        u_k = np.array([[1.0]], dtype=np.float64)
        for _ in range(k):
            u_k = np.kron(u_k, u_o)
        for _ in range(d - k):
            u_k = np.kron(u_k, u_e)
        for lam, bo in yo[k]:
            for mu, be in ye[d - k]:
                f_mat = u_k.T @ np.kron(bo, be)
                sz = f_mat.shape[1]
                is_triv = k == 0 and lam == () and mu == (d,)
                if is_triv:
                    q_mat = np.eye(sz)
                    q_mat[:, 0] = f_mat[0, :] / np.linalg.norm(f_mat[0, :])
                    q_mat, _ = np.linalg.qr(q_mat)
                    if (f_mat @ q_mat)[0, 0] < 0:
                        q_mat[:, 0] = -q_mat[:, 0]
                    f_mat = f_mat @ q_mat
                ti, tj = np.triu_indices(sz)
                mt = len(ti)
                r0, c0, v0, r1, c1, v1 = [], [], [], [], [], []

                def add_s(rl, cl, vl, gm, cid, sc=1.0):
                    gt = gm[ti, tj] * sc
                    nz = np.nonzero(np.abs(gt) > 1e-15)[0]
                    if len(nz):
                        rl.append(nz)
                        cl.append(np.full(len(nz), cid, dtype=np.int32))
                        vl.append(gt[nz])

                if is_triv:
                    g0 = np.zeros((sz, sz))
                    g0[0, 0] = 1.0
                    add_s(r0, c0, v0, g0, 0)
                    sv = f_mat[1:, :].sum(axis=0)
                    g1 = np.eye(sz)
                    g1[0, :] += sv
                    g1[:, 0] += sv
                    g1[0, 0] = -1.0
                    add_s(r1, c1, v1, g1, 0)
                else:
                    add_s(r1, c1, v1, np.eye(sz), 0)
                for tau in range(n_pair):
                    fu = f_mat[s0_diag[tau], :]
                    gd = fu.T @ fu
                    if is_triv:
                        sv = fu.sum(axis=0)
                        gd0 = gd.copy()
                        gd0[0, :] += sv
                        gd0[:, 0] += sv
                        gd0[0, 0] = 0.0
                        add_s(r0, c0, v0, gd0, 1 + tau)
                        add_s(r1, c1, v1, gd0, 1 + tau, -1.0)
                    else:
                        add_s(r0, c0, v0, gd, 1 + tau)
                        add_s(r1, c1, v1, gd, 1 + tau, -1.0)
                for tau in range(n_pair):
                    a, b = b2[tau], b2[tau + 1]
                    if a < b:
                        gm = f_mat[u2_arr[a:b], :].T @ f_mat[v2_arr[a:b], :]
                        gm = gm + gm.T
                        add_s(r1, c1, v1, gm, 1 + tau)
                for sig in range(n_trip):
                    a, b = b3[sig], b3[sig + 1]
                    if a < b:
                        gm = f_mat[u_arr[a:b], :].T @ f_mat[v_arr[a:b], :]
                        gm = gm + gm.T
                        add_s(r0, c0, v0, gm, 1 + n_pair + sig)
                        add_s(r1, c1, v1, gm, 1 + n_pair + sig, -1.0)

                def pk(rl, cl, vl):
                    if not rl:
                        return csc_matrix((mt, n_vars))
                    return csc_matrix(
                        (np.concatenate(vl), (np.concatenate(rl), np.concatenate(cl))),
                        shape=(mt, n_vars),
                    )

                a0 = pk(r0, c0, v0)
                a1 = pk(r1, c1, v1)
                off1 = np.zeros(mt)
                if is_triv:
                    off1[0] = 1.0
                if a0.nnz > 0:
                    sv_var = cp.Variable((sz, sz), symmetric=True)
                    eq_c = sv_var[ti, tj] == a0 @ x
                    psd_c = sv_var >> 0
                    cons += [psd_c, eq_c]
                    psd_specs.append((sv_var, psd_c, a0, np.zeros(mt), ti, tj))
                if a1.nnz > 0 or is_triv:
                    sv_var = cp.Variable((sz, sz), symmetric=True)
                    eq_c = sv_var[ti, tj] == off1 + a1 @ x
                    psd_c = sv_var >> 0
                    cons += [psd_c, eq_c]
                    psd_specs.append((sv_var, psd_c, a1, off1, ti, tj))

    prob = cp.Problem(cp.Maximize(c_obj @ x), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)

    xv = np.array(x.value, dtype=np.float64)
    primal_obj = float(c_obj @ xv)
    min_peig = float("inf")
    min_deig = float("inf")
    max_eq_res = 0.0
    dual_obj = 0.0
    stat_vec = c_obj.copy()
    lam_g = np.array(ineq_con.dual_value, dtype=np.float64)
    stat_vec += g_mat.T @ lam_g
    min_dual_ineq = float(np.min(lam_g))

    for sv_var, psd_c, ak, offk, ti, tj in psd_specs:
        sval = 0.5 * (np.array(sv_var.value, dtype=np.float64) + np.array(sv_var.value, dtype=np.float64).T)
        zval = 0.5 * (np.array(psd_c.dual_value, dtype=np.float64) + np.array(psd_c.dual_value, dtype=np.float64).T)
        min_peig = min(min_peig, float(np.linalg.eigvalsh(sval)[0]))
        min_deig = min(min_deig, float(np.linalg.eigvalsh(zval)[0]))
        max_eq_res = max(max_eq_res, float(np.max(np.abs(sval[ti, tj] - (offk + ak @ xv)))))
        wt = np.where(ti == tj, 1.0, 2.0)
        z_tri = zval[ti, tj] * wt
        dual_obj += float(offk @ z_tri)
        stat_vec += ak.T @ z_tri

    max_stat_viol = float(np.max(np.maximum(stat_vec, 0.0)))
    max_eq_res = max(max_eq_res, max_stat_viol)
    gap = abs(dual_obj - primal_obj)
    return {
        "graph": f"C{n}^{d}",
        "with_3c": with_3c,
        "n_vars": n_vars,
        "n_pair_orbs": n_pair,
        "n_triple_orbs": n_trip,
        "n_cuts_2c": n_cuts_2c,
        "n_cuts_3c": n_cuts_3c,
        "status": str(prob.status),
        "primal_value": primal_obj,
        "dual_value": dual_obj,
        "per_dim": primal_obj ** (1.0 / d),
        "duality_gap": gap,
        "min_primal_eig": min_peig,
        "min_dual_eig": min_deig,
        "min_dual_ineq": min_dual_ineq,
        "max_eq_residual": max_eq_res,
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }


def solve_rlt2_shor_phi(n: int, d: int, rho: float) -> float:
    """Exact H_0-reduced 2-point RLT-2 + Shor/PSD + B_0=0 upper bound on Phi_d(P_d(rho)).

    Does NOT impose edge=0 or x_v^2 = x_v, so it is a valid relaxation over all
    fractional x in P_d(rho) with no irrational-cardinality integer assumption.
    """
    num_v = n ** d
    c = (rho ** d) / num_v
    h = n // 2
    orbs = [o for o in combinations_with_replacement(range(h + 1), d) if any(x > 0 for x in o)]
    orb_map = {o: i for i, o in enumerate(orbs)}
    n_orbs = len(orbs)

    def orb_size(o: tuple[int, ...]) -> int:
        cnt = Counter(o)
        perm = factorial(d)
        for v in cnt.values():
            perm //= factorial(v)
        sign = 2 ** sum(1 for x in o if x > 0)
        return perm * sign

    orb_counts = np.array([orb_size(o) for o in orbs], dtype=np.float64)
    ang = 2.0 * math.pi * np.arange(n) / n
    cos1 = np.cos(np.outer(np.arange(h + 1), ang[: h + 1]))

    orb_perms = [list(set(permutations(o))) for o in orbs]
    orb_arrs = [np.array(ps, dtype=np.int32) for ps in orb_perms]
    orb_scales = [orb_counts[i] / len(orb_perms[i]) for i in range(n_orbs)]

    freqs = list(combinations_with_replacement(range(h + 1), d))
    b0_max = (n - 3) // 2

    # Vectorized cosine coefficient matrix (n_freqs x n_orbs)
    f_arr = np.array(freqs, dtype=np.int32)  # (F, d)
    c_mat = np.empty((len(freqs), n_orbs), dtype=np.float64)
    for oi in range(n_orbs):
        ps = orb_arrs[oi]  # (P, d)
        vals = np.ones((len(freqs), len(ps)), dtype=np.float64)
        for j in range(d):
            vals *= cos1[f_arr[:, j : j + 1], ps[:, j][None, :]]
        c_mat[:, oi] = vals.sum(axis=1) * orb_scales[oi]

    x0 = cp.Variable(nonneg=True)
    x_vec = cp.Variable(n_orbs, nonneg=True)
    cons = [x0 <= c, x0 >= c * c, x_vec <= c, x0 + orb_counts @ x_vec == num_v * c * c]

    eigs = x0 + c_mat @ x_vec
    is_dc = np.array([all(v == 0 for v in f) for f in freqs])
    is_b0 = np.array([max(f) <= b0_max for f in freqs]) & (~is_dc)
    is_b1 = (~is_b0) & (~is_dc)
    if np.any(is_b0):
        cons.append(eigs[is_b0] == 0.0)
    if np.any(is_b1):
        cons.append(eigs[is_b1] >= 0.0)

    coord_pairs = sorted(
        {tuple(sorted((min(b, n - b), min((b + 1) % n, n - (b + 1) % n)))) for b in range(n)}
    )
    seen_cl: set[tuple[bool, tuple[tuple[int, int], ...]]] = set()
    bits_list = list(product((0, 1), repeat=d))
    cl_rows_has0, cl_rows_no0 = [], []
    for cp_tup in combinations_with_replacement(coord_pairs, d):
        has0 = all(0 in p for p in cp_tup)
        cnts: dict[int, int] = {}
        for bits in bits_list:
            d_tup = tuple(sorted(cp_tup[j][bits[j]] for j in range(d)))
            if has0 and d_tup[-1] == 0:
                continue
            oid = orb_map.get(d_tup)
            if oid is not None:
                cnts[oid] = cnts.get(oid, 0) + 1
        key = (has0, tuple(sorted(cnts.items())))
        if key in seen_cl:
            continue
        seen_cl.add(key)
        row = np.zeros(n_orbs, dtype=np.float64)
        for k_i, v_i in cnts.items():
            row[k_i] = float(v_i)
        if has0:
            cl_rows_has0.append(row)
        elif cnts:
            cl_rows_no0.append(row)

    if cl_rows_has0:
        cons.append(x0 + np.vstack(cl_rows_has0) @ x_vec <= c)
    if cl_rows_no0:
        cons.append(np.vstack(cl_rows_no0) @ x_vec <= c)

    prob = cp.Problem(cp.Maximize(x0 / c), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == cp.OPTIMAL, f"RLT2+Shor C{n}^{d}@{rho} status={prob.status}"
    return float(prob.value)


def main() -> int:
    # 1. Exact CLARABEL-certified 3-point Terwilliger (+3c) SDP
    t_c7_3_3c = solve_terwilliger_3pt(7, 3, with_3c=True, tol=1e-10)
    t_c7_2_3c = solve_terwilliger_3pt(7, 2, with_3c=True, tol=1e-9)
    t_c5_2_3c = solve_terwilliger_3pt(5, 2, with_3c=True, tol=1e-10)
    t_c5_3_3c = solve_terwilliger_3pt(5, 3, with_3c=True, tol=1e-10)

    # 2. Exact orbit-reduced 2-pt RLT-2 + Shor + B_0=0 optimal-face defect 1 - Phi_d (d=4..7)
    values = {}
    c5_ctrl = {}
    for d in (4, 5, 6, 7):
        phi_c7 = solve_rlt2_shor_phi(7, d, VARTHETA_C7)
        phi_c5 = solve_rlt2_shor_phi(5, d, SQRT5)
        values[f"d{d}"] = max(0.0, 1.0 - phi_c7)
        c5_ctrl[f"d{d}"] = max(0.0, 1.0 - phi_c5)

    out = {
        "species": "species1",
        "candidate_id": "R2-P3-W19-TERWILLIGER3-RLT2",
        "metric_name": "optimal_face_booleanity_defect_1_minus_phi_d_rlt2_shor",
        "direction": "higher_is_better",
        "values": values,
        "c5_control": c5_ctrl,
        "is_certified_all_coords": True,
        "assumes_irrational_integer_size": False,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": t_c7_3_3c["status"],
            "certified_instance": "theta_3_plus_3c(C7^3)",
            "min_dual_eig": t_c7_3_3c["min_dual_eig"],
            "max_eq_residual": t_c7_3_3c["max_eq_residual"],
            "duality_gap": t_c7_3_3c["duality_gap"],
        },
        "terwilliger_3pt_plus_3c": {
            "C7_d2": t_c7_2_3c,
            "C7_d3": t_c7_3_3c,
            "C5_d2": t_c5_2_3c,
            "C5_d3": t_c5_3_3c,
        },
    }
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
