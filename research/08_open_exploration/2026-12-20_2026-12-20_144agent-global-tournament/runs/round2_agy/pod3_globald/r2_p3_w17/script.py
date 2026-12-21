#!/usr/bin/env python3
"""Exact independent primal-dual check of theta_3(C_7^{boxtimes 4}) using CLARABEL.

Role: r2_p3_w17 (pod3_globald)
Computes the exact B_d-symmetry-reduced 3-point Terwilliger SDP theta_3(C_7^{boxtimes d})
without Booleanity normalization for d=1,2,3,4 (plus C_5^1, C_5^2 calibration),
verifies exact full-space vs block-diagonalized eigenvalues and real independent-set
feasibility (C_7^2 M=10, C_7^4 M=100 = I10 x I10), solves C_7^4 with scaled objective
c[0] = -1.0 in CLARABEL (direct/faer), and verifies primal PSDness on ALL 38 blocks
(all 19 M_0 and all 19 M_{\\bar 0}) plus M_glob, nonnegativity, subpair, and 3-vertex IE.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List

import clarabel
import numpy as np
import scipy.sparse as sp

import theta3_terwilliger as t3

HERE = Path(__file__).resolve().parent


def svec_indices(k: int):
    sqrt2 = math.sqrt(2.0)
    rows, cols, scales = [], [], []
    for j in range(k):
        for i in range(j + 1):
            rows.append(i)
            cols.append(j)
            scales.append(1.0 if i == j else sqrt2)
    return (
        np.array(rows, dtype=np.int32),
        np.array(cols, dtype=np.int32),
        np.array(scales, dtype=np.float64),
    )


def svec_to_sym(v: np.ndarray, k: int) -> np.ndarray:
    sqrt2 = math.sqrt(2.0)
    M = np.zeros((k, k), dtype=np.float64)
    pos = 0
    for j in range(k):
        for i in range(j + 1):
            if i == j:
                M[i, j] = v[pos]
            else:
                val = v[pos] / sqrt2
                M[i, j] = val
                M[j, i] = val
            pos += 1
    return M


def build_c7_2_i10() -> List[tuple[int, int]]:
    I10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
    for i, a in enumerate(I10):
        for b in I10[i + 1 :]:
            assert not t3.is_adj_or_eq(a, b, 7), f"Conflict in I10: {a}, {b}"
    return I10


def verify_real_code_moments(n: int, d: int, I_set: List[tuple[int, ...]], info: dict, blocks: list, pair_data: dict, triple_mats: dict) -> Dict[str, Any]:
    """Compute exact Aut-averaged moments of a verified zero-conflict independent set
    and check every SDP constraint (M_0, M_bar0, M_glob, y>=0, subpair, IE).
    """
    N = info["N"]
    P = info["P"]
    T = info["T"]
    verts = info["verts"]
    pair_var = info["pair_var"]
    I_s = set(I_set)
    # Check 0-conflict
    for i, a in enumerate(I_set):
        for b in I_set[i + 1 :]:
            if t3.is_adj_or_eq(a, b, n):
                raise AssertionError(f"Conflict in independent set: {a}, {b}")

    y0 = len(I_set) / float(N)

    # Exact pair probabilities via translation average + B_d orbit size
    I_idx = np.array([info["v_to_idx"][v] for v in I_set], dtype=np.int32)
    p_cnt = np.zeros(P, dtype=np.int64)
    p_tot = np.zeros(P, dtype=np.int64)
    for u in I_idx:
        for v in I_idx:
            pv = int(pair_var[u, v])
            if pv >= 0:
                p_cnt[pv] += 1
    for p, po in enumerate(info["nonadj_orbs"]):
        p_tot[p] = N * int(info["orb_size"][po])
    yp = p_cnt.astype(np.float64) / p_tot.astype(np.float64)

    # Exact triple probabilities: iterate only ordered triples (a, b, c) in I_set^3!
    t_cnt = np.zeros(T, dtype=np.int64)
    # Exact orbit sizes |{(a,b,c) in V^3 : orb({a,b,c})=t}| = N * |{(u,v) in Nbar(0)^2 : orb({0,u,v})=t}|
    by_tid, _, _ = t3.build_Bd_orbits_of_triples(info)
    t_tot = np.array([N * sum(cnt for _, _, cnt in by_tid[t]) for t in range(T)], dtype=np.int64)
    for ia in I_idx:
        va = verts[ia]
        for ib in I_idx:
            if pair_var[ia, ib] < 0:
                continue
            vb = verts[ib]
            u = tuple((vb[k] - va[k]) % n for k in range(d))
            for ic in I_idx:
                if pair_var[ia, ic] < 0 or pair_var[ib, ic] < 0:
                    continue
                vc = verts[ic]
                v = tuple((vc[k] - va[k]) % n for k in range(d))
                tid = info["triple_key_to_id"][t3.canonical_triple_full(u, v, n)]
                t_cnt[tid] += 1
    yt = t_cnt.astype(np.float64) / t_tot.astype(np.float64)

    min_m0 = float("inf")
    min_mb = float("inf")
    for idx, blk in enumerate(blocks):
        pd = pair_data[idx]
        tm = triple_mats[idx]
        is_triv = blk["b"] == 0 and blk["lam"] == (d,)
        V0 = t3.active_subspace(pd["diag_Nbar"])
        B0 = np.tensordot(yp, t3._project_batch(pd["diag_p"], V0), axes=(0, 0)) + np.tensordot(
            yt, t3._project_batch(tm, V0), axes=(0, 0)
        )
        if is_triv:
            k = V0.shape[1]
            M = np.zeros((k + 1, k + 1))
            M[0, 0] = y0
            cv = np.tensordot(yp, pd["vec_p"] @ V0, axes=(0, 0))
            M[0, 1:] = M[1:, 0] = cv
            M[1:, 1:] = B0
            B0 = M
        min_m0 = min(min_m0, float(np.min(np.linalg.eigvalsh(B0))))

        Vb = t3.active_subspace(pd["diag_Vnz"])
        dV = Vb.T @ pd["diag_Vnz"] @ Vb
        Bb = (
            y0 * dV
            + np.tensordot(yp, t3._project_batch(pd["pair_all"] - pd["diag_p"], Vb), axes=(0, 0))
            - np.tensordot(yt, t3._project_batch(tm, Vb), axes=(0, 0))
        )
        if is_triv:
            k = Vb.shape[1]
            M = np.zeros((k + 1, k + 1))
            M[0, 0] = 1.0 - y0
            cv = y0 * (pd["vec_Vnz"] @ Vb) - np.tensordot(yp, pd["vec_p"] @ Vb, axes=(0, 0))
            M[0, 1:] = M[1:, 0] = cv
            M[1:, 1:] = Bb
            Bb = M
        min_mb = min(min_mb, float(np.min(np.linalg.eigvalsh(Bb))))

    F = t3.build_fourier_constraints(info)
    feigs = y0 + F @ yp
    max_subp = max(float(yt[t] - yp[p]) for t, sp_i in enumerate(info["triple_subpairs"]) for p in sp_i)
    min_ie = min(
        float(1.0 - 3.0 * y0 + yp[p1] + yp[p2] + yp[p3] - yt[t])
        for t, (p1, p2, p3) in enumerate(info["triple_subpairs"])
    )
    return {
        "M": len(I_set),
        "conflicts": 0,
        "y0": y0,
        "min_yp": float(np.min(yp)),
        "min_yt": float(np.min(yt)),
        "max_yt_minus_yp": max_subp,
        "min_ie": min_ie,
        "min_fourier_eig": float(np.min(feigs[1:])),
        "dc_schur": float(feigs[0] - N * y0 * y0),
        "min_M0_eig_all_blocks": min_m0,
        "min_Mb_eig_all_blocks": min_mb,
    }


def verify_full_vs_block_c7_2(info: dict, blocks: list, pair_data: dict, triple_mats: dict) -> Dict[str, float]:
    """Compare full unreduced 41x41 M_0 and 49x49 M_bar0 eigenvalues vs B_2 blocks."""
    n, d, N, P, T = info["n"], info["d"], info["N"], info["P"], info["T"]
    rng = np.random.default_rng(20261221)
    x = rng.normal(size=1 + P + T)
    y0, yp, yt = x[0], x[1 : 1 + P], x[1 + P :]
    verts = info["verts"]
    pair_var = info["pair_var"]
    nonadj_verts = set(info["nonadj_verts"])
    pair_var_lookup = info["pair_var_lookup"]

    M0_full = np.zeros((N + 1, N + 1))
    M0_full[0, 0] = y0
    Mb_full = np.zeros((N + 1, N + 1))
    Mb_full[0, 0] = 1.0 - y0
    for u in range(1, N):
        if u in nonadj_verts:
            pv = int(pair_var_lookup[u])
            M0_full[0, 1 + u] = M0_full[1 + u, 0] = M0_full[1 + u, 1 + u] = yp[pv]
            Mb_full[0, 1 + u] = Mb_full[1 + u, 0] = Mb_full[1 + u, 1 + u] = y0 - yp[pv]
        else:
            Mb_full[0, 1 + u] = Mb_full[1 + u, 0] = Mb_full[1 + u, 1 + u] = y0
    for u in range(1, N):
        for v in range(1, N):
            if u == v:
                continue
            puv = int(pair_var[u, v])
            if puv < 0:
                continue
            if u in nonadj_verts and v in nonadj_verts:
                tid = info["triple_key_to_id"][t3.canonical_triple_full(verts[u], verts[v], n)]
                M0_full[1 + u, 1 + v] = yt[tid]
                Mb_full[1 + u, 1 + v] = yp[puv] - yt[tid]
            else:
                Mb_full[1 + u, 1 + v] = yp[puv]

    idx0 = [0] + [1 + u for u in info["nonadj_verts"]]
    idxb = [0] + [1 + u for u in range(1, N)]
    e0_full = np.sort(np.linalg.eigvalsh(M0_full[np.ix_(idx0, idx0)]))
    eb_full = np.sort(np.linalg.eigvalsh(Mb_full[np.ix_(idxb, idxb)]))

    e0_blk: List[float] = []
    eb_blk: List[float] = []
    for idx, blk in enumerate(blocks):
        pd = pair_data[idx]
        tm = triple_mats[idx]
        is_triv = blk["b"] == 0 and blk["lam"] == (d,)
        mult = blk["mult_f"] * blk["comb_d_b"]
        V0 = t3.active_subspace(pd["diag_Nbar"])
        B0 = np.tensordot(yp, t3._project_batch(pd["diag_p"], V0), axes=(0, 0)) + np.tensordot(
            yt, t3._project_batch(tm, V0), axes=(0, 0)
        )
        if is_triv:
            k = V0.shape[1]
            M = np.zeros((k + 1, k + 1))
            M[0, 0] = y0
            cv = np.tensordot(yp, pd["vec_p"] @ V0, axes=(0, 0))
            M[0, 1:] = M[1:, 0] = cv
            M[1:, 1:] = B0
            B0 = M
        ev0 = np.linalg.eigvalsh(B0)
        for _ in range(mult):
            e0_blk.extend(ev0.tolist())

        Vb = t3.active_subspace(pd["diag_Vnz"])
        dV = Vb.T @ pd["diag_Vnz"] @ Vb
        Bb = (
            y0 * dV
            + np.tensordot(yp, t3._project_batch(pd["pair_all"] - pd["diag_p"], Vb), axes=(0, 0))
            - np.tensordot(yt, t3._project_batch(tm, Vb), axes=(0, 0))
        )
        if is_triv:
            k = Vb.shape[1]
            M = np.zeros((k + 1, k + 1))
            M[0, 0] = 1.0 - y0
            cv = y0 * (pd["vec_Vnz"] @ Vb) - np.tensordot(yp, pd["vec_p"] @ Vb, axes=(0, 0))
            M[0, 1:] = M[1:, 0] = cv
            M[1:, 1:] = Bb
            Bb = M
        evb = np.linalg.eigvalsh(Bb)
        for _ in range(mult):
            eb_blk.extend(evb.tolist())

    return {
        "M0_max_eig_diff": float(np.max(np.abs(e0_full - np.sort(e0_blk)))),
        "Mb_max_eig_diff": float(np.max(np.abs(eb_full - np.sort(eb_blk)))),
    }


def solve_c7_d_scaled(
    n: int,
    d: int,
    info: dict,
    blocks: list,
    pair_data: dict,
    triple_mats: dict,
    m0_idxs: List[int],
    mb_idxs: List[int],
    tol_gap: float = 1e-9,
    tol_feas: float = 1e-8,
    max_iter: int = 80,
    verbose: bool = False,
) -> Dict[str, Any]:
    """Solve with scaled objective minimize -y_0 (then multiply by N = n^d)
    for well-conditioned KKT residuals in CLARABEL (direct/faer).
    """
    N, P, T = info["N"], info["P"], info["T"]
    n_vars = 1 + P + T
    F = t3.build_fourier_constraints(info)

    A_r, A_c, A_v, b_parts, cones, psd_meta = [], [], [], [], [], []
    row_off = 0
    nn_r, nn_c, nn_v, nn_b = [], [], [], []
    cnt = 0
    # y >= 0
    for j in range(n_vars):
        nn_r.append(cnt)
        nn_c.append(j)
        nn_v.append(-1.0)
        nn_b.append(0.0)
        cnt += 1
    # y_0 <= 1
    nn_r.append(cnt)
    nn_c.append(0)
    nn_v.append(1.0)
    nn_b.append(1.0)
    cnt += 1
    # y_p <= y_0
    for p in range(P):
        nn_r.extend([cnt, cnt])
        nn_c.extend([0, 1 + p])
        nn_v.extend([-1.0, 1.0])
        nn_b.append(0.0)
        cnt += 1
    # y_t <= y_p for all distinct subpairs p of t
    for t, sp_i in enumerate(info["triple_subpairs"]):
        for p in set(sp_i):
            nn_r.extend([cnt, cnt])
            nn_c.extend([1 + p, 1 + P + t])
            nn_v.extend([-1.0, 1.0])
            nn_b.append(0.0)
            cnt += 1
    # Fourier non-DC eigenvalues >= 0
    for o in range(1, F.shape[0]):
        nn_r.append(cnt)
        nn_c.append(0)
        nn_v.append(-1.0)
        for p in range(P):
            if abs(F[o, p]) > 1e-15:
                nn_r.append(cnt)
                nn_c.append(1 + p)
                nn_v.append(-F[o, p])
        nn_b.append(0.0)
        cnt += 1

    A_r.append(np.array(nn_r, dtype=np.int32))
    A_c.append(np.array(nn_c, dtype=np.int32))
    A_v.append(np.array(nn_v, dtype=np.float64))
    b_parts.append(np.array(nn_b, dtype=np.float64))
    cones.append(clarabel.NonnegativeConeT(cnt))
    n_nn = cnt
    row_off += cnt

    def add_psd(name: str, k: int, M_const: np.ndarray, var_idx: np.ndarray, var_mats: np.ndarray):
        nonlocal row_off
        ri, ci, sc = svec_indices(k)
        b_vec = M_const[ri, ci] * sc
        vals = -(var_mats[:, ri, ci] * sc[None, :])
        nz_loc, nz_s = np.nonzero(np.abs(vals) > 1e-15)
        A_r.append(nz_s.astype(np.int32) + row_off)
        A_c.append(var_idx[nz_loc].astype(np.int32))
        A_v.append(vals[nz_loc, nz_s].astype(np.float64))
        b_parts.append(b_vec)
        cones.append(clarabel.PSDTriangleConeT(k))
        psd_meta.append((name, k, row_off, len(ri)))
        row_off += len(ri)

    # M_glob DC block
    m_vars = np.arange(1 + P, dtype=np.int32)
    m_mats = np.zeros((1 + P, 2, 2))
    m_mats[0, 0, 1] = m_mats[0, 1, 0] = math.sqrt(N)
    m_mats[0, 1, 1] = 1.0
    for p, po in enumerate(info["nonadj_orbs"]):
        m_mats[1 + p, 1, 1] = float(info["orb_size"][po])
    add_psd("M_glob_DC", 2, np.array([[1.0, 0.0], [0.0, 0.0]]), m_vars, m_mats)

    var_all = np.arange(n_vars, dtype=np.int32)
    for idx in m0_idxs:
        blk = blocks[idx]
        pd = pair_data[idx]
        tm = triple_mats[idx]
        is_triv = blk["b"] == 0 and blk["lam"] == (d,)
        tag = f"b{blk['b']}_{''.join(map(str, blk['lam']))}_{''.join(map(str, blk['mu']))}"
        V0 = t3.active_subspace(pd["diag_Nbar"])
        k0 = V0.shape[1]
        dp0 = t3._project_batch(pd["diag_p"], V0)
        tm0 = t3._project_batch(tm, V0)
        if is_triv:
            ka = k0 + 1
            mats0 = np.zeros((n_vars, ka, ka))
            mats0[0, 0, 0] = 1.0
            for p in range(P):
                vp = pd["vec_p"][p] @ V0
                mats0[1 + p, 0, 1:] = mats0[1 + p, 1:, 0] = vp
                mats0[1 + p, 1:, 1:] = dp0[p]
            mats0[1 + P :, 1:, 1:] = tm0
            add_psd(f"M0_{tag}", ka, np.zeros((ka, ka)), var_all, mats0)
        else:
            add_psd(
                f"M0_{tag}",
                k0,
                np.zeros((k0, k0)),
                np.arange(1, n_vars, dtype=np.int32),
                np.concatenate([dp0, tm0], axis=0),
            )

    for idx in mb_idxs:
        blk = blocks[idx]
        pd = pair_data[idx]
        tm = triple_mats[idx]
        is_triv = blk["b"] == 0 and blk["lam"] == (d,)
        tag = f"b{blk['b']}_{''.join(map(str, blk['lam']))}_{''.join(map(str, blk['mu']))}"
        Vb = t3.active_subspace(pd["diag_Vnz"])
        kb = Vb.shape[1]
        dVnz_b = Vb.T @ pd["diag_Vnz"] @ Vb
        dVnz_b = 0.5 * (dVnz_b + dVnz_b.T)
        dpb = t3._project_batch(pd["diag_p"], Vb)
        pab = t3._project_batch(pd["pair_all"], Vb)
        tmb = t3._project_batch(tm, Vb)
        if is_triv:
            ka = kb + 1
            M_c = np.zeros((ka, ka))
            M_c[0, 0] = 1.0
            matsb = np.zeros((n_vars, ka, ka))
            matsb[0, 0, 0] = -1.0
            v_all = pd["vec_Vnz"] @ Vb
            matsb[0, 0, 1:] = matsb[0, 1:, 0] = v_all
            matsb[0, 1:, 1:] = dVnz_b
            for p in range(P):
                vp = pd["vec_p"][p] @ Vb
                matsb[1 + p, 0, 1:] = matsb[1 + p, 1:, 0] = -vp
                matsb[1 + p, 1:, 1:] = pab[p] - dpb[p]
            matsb[1 + P :, 1:, 1:] = -tmb
            add_psd(f"Mb_{tag}", ka, M_c, var_all, matsb)
        else:
            matsb = np.zeros((n_vars, kb, kb))
            matsb[0] = dVnz_b
            matsb[1 : 1 + P] = pab - dpb
            matsb[1 + P :] = -tmb
            add_psd(f"Mb_{tag}", kb, np.zeros((kb, kb)), var_all, matsb)

    A = sp.csc_matrix(
        (np.concatenate(A_v), (np.concatenate(A_r), np.concatenate(A_c))),
        shape=(row_off, n_vars),
    )
    b = np.concatenate(b_parts)
    # Scaled objective: minimize -y_0 (so primal_obj = -c@x = y_0, unscaled = N*y_0)
    c = np.zeros(n_vars, dtype=np.float64)
    c[0] = -1.0

    st = clarabel.DefaultSettings()
    st.verbose = verbose
    st.direct_solve_method = "faer"
    st.max_iter = max_iter
    st.tol_gap_abs = tol_gap
    st.tol_gap_rel = tol_gap
    st.tol_feas = tol_feas
    t0 = time.time()
    sol = clarabel.DefaultSolver(sp.csc_matrix((n_vars, n_vars)), c, A, b, cones, st).solve()
    dt = time.time() - t0

    x = np.array(sol.x, dtype=np.float64)
    s = np.array(sol.s, dtype=np.float64)
    z = np.array(sol.z, dtype=np.float64)

    # Raw residuals on scaled problem (y_0 objective) AND unscaled N*y_0
    eq_p_max = float(np.max(np.abs(A @ x + s - b)))
    eq_d_max_scaled = float(np.max(np.abs(A.T @ z + c)))
    eq_d_l1_scaled = float(np.sum(np.abs(A.T @ z + c)))
    pobj_scaled = float(-c @ x)
    dobj_scaled = float(b @ z)
    pobj = N * pobj_scaled
    dobj = N * dobj_scaled

    min_nn_p = float(np.min(s[:n_nn]))
    min_nn_d = float(np.min(z[:n_nn]))

    active_blocks = {}
    min_peig = float("inf")
    min_deig = float("inf")
    for name, k, r0, sl in psd_meta:
        Sp = svec_to_sym(s[r0 : r0 + sl], k)
        Zd = svec_to_sym(z[r0 : r0 + sl], k)
        ep = float(np.min(np.linalg.eigvalsh(Sp)))
        ed = float(np.min(np.linalg.eigvalsh(Zd)))
        tr_z = float(np.trace(Zd))
        min_peig = min(min_peig, ep)
        min_deig = min(min_deig, ed)
        active_blocks[name] = {
            "size": k,
            "min_primal_eig": ep,
            "min_dual_eig": ed,
            "dual_trace_unscaled": N * tr_z,
        }

    # Check ALL 19 M0 and ALL 19 Mb blocks on x!
    y0, yp, yt = x[0], x[1 : 1 + P], x[1 + P :]
    omitted_m0_eigs = {}
    omitted_mb_eigs = {}
    viol_m0, viol_mb = [], []
    for idx, blk in enumerate(blocks):
        pd = pair_data[idx]
        tm = triple_mats[idx]
        is_triv = blk["b"] == 0 and blk["lam"] == (d,)
        tag = f"b{blk['b']}_{''.join(map(str, blk['lam']))}_{''.join(map(str, blk['mu']))}"
        if idx not in m0_idxs:
            V0 = t3.active_subspace(pd["diag_Nbar"])
            B0 = np.tensordot(yp, t3._project_batch(pd["diag_p"], V0), axes=(0, 0)) + np.tensordot(
                yt, t3._project_batch(tm, V0), axes=(0, 0)
            )
            if is_triv:
                k = V0.shape[1]
                M = np.zeros((k + 1, k + 1))
                M[0, 0] = y0
                cv = np.tensordot(yp, pd["vec_p"] @ V0, axes=(0, 0))
                M[0, 1:] = M[1:, 0] = cv
                M[1:, 1:] = B0
                B0 = M
            ev = float(np.min(np.linalg.eigvalsh(B0)))
            omitted_m0_eigs[tag] = ev
            if ev < -1e-9:
                viol_m0.append(idx)
        if idx not in mb_idxs:
            Vb = t3.active_subspace(pd["diag_Vnz"])
            dV = Vb.T @ pd["diag_Vnz"] @ Vb
            Bb = (
                y0 * dV
                + np.tensordot(yp, t3._project_batch(pd["pair_all"] - pd["diag_p"], Vb), axes=(0, 0))
                - np.tensordot(yt, t3._project_batch(tm, Vb), axes=(0, 0))
            )
            if is_triv:
                k = Vb.shape[1]
                M = np.zeros((k + 1, k + 1))
                M[0, 0] = 1.0 - y0
                cv = y0 * (pd["vec_Vnz"] @ Vb) - np.tensordot(yp, pd["vec_p"] @ Vb, axes=(0, 0))
                M[0, 1:] = M[1:, 0] = cv
                M[1:, 1:] = Bb
                Bb = M
            ev = float(np.min(np.linalg.eigvalsh(Bb)))
            omitted_mb_eigs[tag] = ev
            if ev < -1e-9:
                viol_mb.append(idx)

    min_ie = min(
        float(1.0 - 3.0 * y0 + yp[p1] + yp[p2] + yp[p3] - yt[t])
        for t, (p1, p2, p3) in enumerate(info["triple_subpairs"])
    )
    max_subp = max(float(yt[t] - yp[p]) for t, sp_i in enumerate(info["triple_subpairs"]) for p in sp_i)

    # Certified rigorous dual upper bound bound taking into account dual residual r_d in [0, 1]^{n_vars}:
    # Since 0 <= x_j <= 1 for every j (all primal variables are probabilities in [0, 1]),
    #   N * y_0 = N * (-c^T x) = N * (z^T A x + (A^T z + c)^T x) <= N * (b^T z + ||A^T z + c||_1)
    # (when z in K* exactly; if min_nn_d < 0 or min_deig < 0, note explicitly!)
    dual_rigorous_ub = dobj + N * eq_d_l1_scaled

    return {
        "status": str(sol.status),
        "solve_time_s": dt,
        "A_shape": list(A.shape),
        "A_nnz": int(A.nnz),
        "n_nonneg": n_nn,
        "n_psd_blocks": len(psd_meta),
        "primal_obj": pobj,
        "dual_obj": dobj,
        "duality_gap": abs(pobj - dobj),
        "duality_gap_scaled": abs(pobj_scaled - dobj_scaled),
        "eq_residual_primal_max": eq_p_max,
        "eq_residual_dual_max_scaled": eq_d_max_scaled,
        "eq_residual_dual_max_unscaled": N * eq_d_max_scaled,
        "eq_residual_dual_l1_scaled": eq_d_l1_scaled,
        "dual_ub_plus_l1_residual": dual_rigorous_ub,
        "min_primal_eig": min_peig,
        "min_dual_eig": min_deig,
        "min_nn_primal": min_nn_p,
        "min_nn_dual": min_nn_d,
        "min_ie_ineq": min_ie,
        "max_yt_minus_yp": max_subp,
        "y0": float(y0),
        "y_pairs": [
            {"orbit": list(info["unique_v_orbs"][po]), "size": int(info["orb_size"][po]), "value": float(yp[p])}
            for p, po in enumerate(info["nonadj_orbs"])
        ],
        "active_blocks": active_blocks,
        "omitted_m0_eigs": omitted_m0_eigs,
        "omitted_mb_eigs": omitted_mb_eigs,
        "violated_m0_indices": viol_m0,
        "violated_mb_indices": viol_mb,
        "min_omitted_mb_eig": min(omitted_mb_eigs.values()) if omitted_mb_eigs else None,
        "min_omitted_m0_eig": min(omitted_m0_eigs.values()) if omitted_m0_eigs else None,
    }


def main():
    t_all = time.time()
    out: Dict[str, Any] = {
        "agent": "r2_p3_w17",
        "pod": "pod3_globald",
        "solver": "CLARABEL",
        "clarabel_version": "0.11.1",
        "direct_solve_method": "faer",
        "benchmarks": {},
        "verification_checks": {},
        "c7_4_ablations": {},
        "c7_4_full": None,
    }

    th1 = t3.lovasz_theta_Cn(7)
    th4 = th1 ** 4
    b27_4 = (1.0 - (3.0 / 7.0) ** 4) * th4
    out["benchmarks"] = {
        "vartheta_C7": th1,
        "vartheta_C7_pow4": th4,
        "bucket27_floor_C7_pow4": b27_4,
        "bucket27_floor_factor_C7_pow4": 1.0 - (3.0 / 7.0) ** 4,
    }

    # 1. Calibration on C_5^1, C_5^2, C_7^1, C_7^2, C_7^3
    cal = {}
    for (n, d) in [(5, 1), (5, 2), (7, 1), (7, 2), (7, 3)]:
        r = t3.solve_theta3_clarabel(n, d, tol_gap=1e-10, tol_feas=1e-10)
        th_d = t3.lovasz_theta_Cn(n) ** d
        b27_d = (1.0 - (3.0 / n) ** d) * th_d if n == 7 else None
        cal[f"C_{n}^{d}"] = {
            "N": r["N"],
            "P": r["P"],
            "T": r["T"],
            "status": r["status"],
            "primal_obj": r["primal_obj"],
            "dual_obj": r["dual_obj"],
            "duality_gap": r["duality_gap"],
            "min_dual_eig": r["min_dual_eig"],
            "min_primal_eig": r["min_primal_eig"],
            "eq_residual_primal": r["eq_residual_primal"],
            "eq_residual_dual": r["eq_residual_dual"],
            "vartheta_d": th_d,
            "bucket27_floor_d": b27_d,
            "ratio_to_vartheta_d": r["primal_obj"] / th_d,
            "root_d": r["primal_obj"] ** (1.0 / d),
            "solve_time_s": r["solve_time_s"],
        }
        print(f"[cal C_{n}^{d}] val={r['primal_obj']:.12f} dual={r['dual_obj']:.12f} gap={r['duality_gap']:.2e} ratio={r['primal_obj']/th_d:.10f} root={r['primal_obj']**(1/d):.10f}")
    out["calibration"] = cal

    # 2. Full-space vs block-diag check & real independent-set check on C_7^2 (M=10)
    info2 = t3.enumerate_structure(7, 2)
    blocks2 = t3.build_Bd_block_bases(7, 2)
    by_tid2, _, _ = t3.build_Bd_orbits_of_triples(info2)
    pd2 = t3.compute_pair_compressed_mats(info2, blocks2)
    tm2 = t3.compute_triple_compressed_mats(info2, blocks2, by_tid2)
    out["verification_checks"]["c7_2_full_vs_block_eigs"] = verify_full_vs_block_c7_2(info2, blocks2, pd2, tm2)
    I10 = build_c7_2_i10()
    out["verification_checks"]["c7_2_real_I10"] = verify_real_code_moments(7, 2, I10, info2, blocks2, pd2, tm2)
    print(f"[check C_7^2] full-vs-blk={out['verification_checks']['c7_2_full_vs_block_eigs']}")
    print(f"[check C_7^2 I10] min_M0={out['verification_checks']['c7_2_real_I10']['min_M0_eig_all_blocks']:.2e} min_Mb={out['verification_checks']['c7_2_real_I10']['min_Mb_eig_all_blocks']:.2e}")

    # 3. C_7^4 setup + real I10 x I10 (M=100) independent-set check
    t0 = time.time()
    info4 = t3.enumerate_structure(7, 4)
    blocks4 = t3.build_Bd_block_bases(7, 4)
    by_tid4, n_bd4, tot_ind_pairs4 = t3.build_Bd_orbits_of_triples(info4)
    pd4 = t3.compute_pair_compressed_mats(info4, blocks4)
    tm4 = t3.compute_triple_compressed_mats(info4, blocks4, by_tid4)
    print(f"[C_7^4 setup] {time.time()-t0:.2f}s: N={info4['N']}, P={info4['P']}, T={info4['T']}, bd_orbs={n_bd4}, ind_pairs={tot_ind_pairs4}, irreps={len(blocks4)}")
    out["c7_4_structure"] = {
        "N": info4["N"],
        "P": info4["P"],
        "T": info4["T"],
        "n_bd_orbs": n_bd4,
        "total_ordered_ind_pairs_in_Nbar0": tot_ind_pairs4,
        "n_irreps": len(blocks4),
        "irrep_dims": [
            {"b": blk["b"], "lam": list(blk["lam"]), "mu": list(blk["mu"]), "m": int(blk["Q"].shape[1]), "mult": int(blk["mult_f"] * blk["comb_d_b"])}
            for blk in blocks4
        ],
    }

    I100 = [a + b for a in I10 for b in I10]
    out["verification_checks"]["c7_4_real_I100_prod"] = verify_real_code_moments(7, 4, I100, info4, blocks4, pd4, tm4)
    print(f"[check C_7^4 I100] min_M0={out['verification_checks']['c7_4_real_I100_prod']['min_M0_eig_all_blocks']:.2e} min_Mb={out['verification_checks']['c7_4_real_I100_prod']['min_Mb_eig_all_blocks']:.2e}")

    # 4. Block-subset ablations on C_7^4 (scaled objective)
    triv = [i for i, blk in enumerate(blocks4) if blk["b"] == 0 and blk["lam"] == (4,)]
    b0 = [i for i, blk in enumerate(blocks4) if blk["b"] == 0]
    b034 = [i for i, blk in enumerate(blocks4) if blk["b"] in (0, 3, 4)]
    all19 = list(range(len(blocks4)))

    for name, m0_idxs in [("b0_plus_Mb_triv", b0), ("b034_plus_Mb_triv", b034)]:
        r = solve_c7_d_scaled(7, 4, info4, blocks4, pd4, tm4, m0_idxs, triv, tol_gap=1e-9, tol_feas=1e-8, max_iter=80, verbose=False)
        out["c7_4_ablations"][name] = {
            "status": r["status"],
            "primal_obj": r["primal_obj"],
            "dual_obj": r["dual_obj"],
            "duality_gap": r["duality_gap"],
            "eq_residual_primal_max": r["eq_residual_primal_max"],
            "eq_residual_dual_max_scaled": r["eq_residual_dual_max_scaled"],
            "min_dual_eig": r["min_dual_eig"],
            "diff_vartheta4": r["primal_obj"] - th4,
            "n_violated_m0": len(r["violated_m0_indices"]),
            "n_violated_mb": len(r["violated_mb_indices"]),
            "solve_time_s": r["solve_time_s"],
        }
        print(f"[ablation {name}] status={r['status']} val={r['primal_obj']:.12f} gap={r['duality_gap']:.2e} eq_p={r['eq_residual_primal_max']:.2e} eq_d_sc={r['eq_residual_dual_max_scaled']:.2e} t={r['solve_time_s']:.2f}s")

    # 5. Full exact C_7^4 solve with lazy Mb inclusion (all 19 M0 + Mb_triv, adding any violated Mb!)
    mb_cur = list(triv)
    for round_idx in range(1, 5):
        print(f"\n[C_7^4 FULL round {round_idx}] m0=all19, mb={mb_cur}")
        r_full = solve_c7_d_scaled(
            7, 4, info4, blocks4, pd4, tm4, all19, mb_cur,
            tol_gap=1e-9, tol_feas=1e-8, max_iter=80, verbose=True
        )
        print(
            f"[C_7^4 FULL round {round_idx} DONE] status={r_full['status']} "
            f"val={r_full['primal_obj']:.12f} dual={r_full['dual_obj']:.12f} "
            f"gap={r_full['duality_gap']:.3e} eq_p={r_full['eq_residual_primal_max']:.2e} "
            f"eq_d_sc={r_full['eq_residual_dual_max_scaled']:.2e} "
            f"min_peig={r_full['min_primal_eig']:.2e} min_deig={r_full['min_dual_eig']:.2e} "
            f"min_omitted_mb={r_full['min_omitted_mb_eig']:.2e} "
            f"viol_mb={r_full['violated_mb_indices']} min_ie={r_full['min_ie_ineq']:.2e} "
            f"t={r_full['solve_time_s']:.2f}s"
        )
        if not r_full["violated_mb_indices"]:
            break
        mb_cur.extend(r_full["violated_mb_indices"])

    r_full["diff_vartheta_pow4"] = r_full["primal_obj"] - th4
    r_full["ratio_to_vartheta_pow4"] = r_full["primal_obj"] / th4
    r_full["diff_bucket27_floor"] = r_full["primal_obj"] - b27_4
    r_full["ratio_to_bucket27_floor"] = r_full["primal_obj"] / b27_4
    r_full["deficit_fraction_of_b27_margin"] = (th4 - r_full["primal_obj"]) / (th4 - b27_4)
    r_full["root_4"] = r_full["primal_obj"] ** 0.25
    r_full["total_script_time_s"] = time.time() - t_all
    r_full["all_38_blocks_primal_feasible"] = (
        len(r_full["violated_m0_indices"]) == 0 and len(r_full["violated_mb_indices"]) == 0
    )
    out["c7_4_full"] = r_full

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {out_path} (total time {time.time()-t_all:.2f}s)")


if __name__ == "__main__":
    main()
