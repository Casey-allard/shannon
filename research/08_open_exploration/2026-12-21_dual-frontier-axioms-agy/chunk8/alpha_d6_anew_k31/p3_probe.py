#!/opt/homebrew/opt/python@3.15/bin/python3
"""Test properly Ruiz-scaled B_3-symmetric P_3(C_7^3) SDP upper bounds on a_new."""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse

C4 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1")
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
W18 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w18")
sys.path.insert(0, str(C4))
sys.path.insert(0, str(W18))

import importlib.util
_spec4 = importlib.util.spec_from_file_location("s4_c4", str(C4 / "script.py"))
s4 = importlib.util.module_from_spec(_spec4)
_spec4.loader.exec_module(s4)
import terwilliger_sdp as ts
import test_c7_3_p3_cert as p3


def svec_rc(m: int):
    r, c = [], []
    for j in range(m):
        for i in range(j + 1):
            r.append(i)
            c.append(j)
    return np.array(r, dtype=np.int32), np.array(c, dtype=np.int32)


def ruiz_scale(q_obj, A, b, m_lin, blk_sizes, n_iters=10):
    n_vars = A.shape[1]
    n_rows = A.shape[0]
    Dr_lin = np.ones(m_lin, dtype=float)
    D_blks = [np.ones(m_b, dtype=float) for m_b in blk_sizes]
    blk_maps = []
    cur = m_lin
    for m_b in blk_sizes:
        ns = m_b * (m_b + 1) // 2
        sr, sc = svec_rc(m_b)
        blk_maps.append((m_b, cur, cur + ns, sr, sc))
        cur += ns
    assert cur == n_rows

    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    row_inv_sc = np.ones(n_rows, dtype=float)
    for _m_b, i0, i1, sr, sc in blk_maps:
        row_inv_sc[i0:i1] = np.where(sr == sc, 1.0, inv_sqrt2)

    Aw = A.tocoo()
    ar = Aw.row.astype(np.int32)
    ac = Aw.col.astype(np.int32)
    av = Aw.data.astype(float).copy()
    qw = q_obj.astype(float).copy()
    bw = b.astype(float).copy()
    Dx = np.ones(n_vars, dtype=float)

    for _ in range(n_iters):
        row_inf = np.abs(bw) * row_inv_sc
        np.maximum.at(row_inf, ar, np.abs(av) * row_inv_sc[ar])

        dr_lin = np.ones(m_lin, dtype=float)
        nz = row_inf[:m_lin] > 1e-30
        dr_lin[nz] = np.clip(1.0 / np.sqrt(row_inf[:m_lin][nz]), 1e-6, 1e6)
        Dr_lin *= dr_lin

        dr_full = np.ones(n_rows, dtype=float)
        dr_full[:m_lin] = dr_lin
        for bi, (m_b, i0, i1, sr, sc) in enumerate(blk_maps):
            ri = row_inf[i0:i1]
            mat_inf = np.zeros(m_b, dtype=float)
            np.maximum.at(mat_inf, sr, ri)
            np.maximum.at(mat_inf, sc, ri)
            db = np.ones(m_b, dtype=float)
            nzb = mat_inf > 1e-30
            db[nzb] = np.clip(1.0 / np.sqrt(mat_inf[nzb]), 1e-6, 1e6)
            D_blks[bi] *= db
            dr_full[i0:i1] = db[sr] * db[sc]

        av *= dr_full[ar]
        bw *= dr_full
        col_inf = np.abs(qw)
        np.maximum.at(col_inf, ac, np.abs(av))
        dx = np.ones(n_vars, dtype=float)
        nzc = col_inf > 1e-30
        dx[nzc] = np.clip(1.0 / np.sqrt(col_inf[nzc]), 1e-6, 1e6)
        Dx *= dx
        av *= dx[ac]
        qw *= dx

    return qw, sparse.csc_matrix((av, (ar, ac)), shape=A.shape), bw, Dx


def triu_row_to_clarabel_svec(m_b: int):
    """Return (perm, scale) mapping np.triu_indices(m_b) row-major -> Clarabel col-major svec (sqrt(2) off-diag)."""
    idx_map = {}
    ir, ic = np.triu_indices(m_b)
    for k, (i, j) in enumerate(zip(ir, ic)):
        idx_map[(int(i), int(j))] = k
    perm = []
    sc = []
    sq2 = math.sqrt(2.0)
    for j in range(m_b):
        for i in range(j + 1):
            perm.append(idx_map[(i, j)])
            sc.append(1.0 if i == j else sq2)
    return np.array(perm, dtype=np.int32), np.array(sc, dtype=float)


def solve_p3_scaled(k: int, a_n: np.ndarray, V7: np.ndarray, use_p2: bool = True, use_1d: bool = True, use_3pt_pos: bool = False, use_clique_rlt: bool = True, use_m1_exact: bool = True, tol: float = 1e-8):
    rho = float(k) ** (1.0 / 3.0)
    data = ts.build_terwilliger_sdp_data(7, 3, rho, eff_only=False, use_clique_localizer=True)
    lin = ts._build_objectives_and_linear_constraints(data)
    n_vars = data["n_vars"]
    M_n, c_n = p3.build_p_to_n3d_map(data)
    q_z = -(M_n.T @ a_n)
    obj_const = float(a_n @ c_n)

    # Check normalization: Phi=1 (implies n[0]=k), E_edge=0 (implies sum(n)=k^2)!
    eq_rows = [lin["phi_c"], lin["ee_c"]]
    eq_rhs = [1.0 - float(lin["phi_const"]), -float(lin["ee_const"])]

    ub_parts = [sparse.csc_matrix(lin["A_ub_2pt"])]
    bub_parts = [lin["b_ub_2pt"].astype(float).copy()]
    p_var_idx = data["p_var_idx"]
    p_nn = np.zeros((len(p_var_idx), n_vars), dtype=float)
    for r_i, vid in enumerate(sorted(p_var_idx.values())):
        p_nn[r_i, vid] = -1.0
    ub_parts.append(sparse.csc_matrix(p_nn))
    bub_parts.append(np.zeros(len(p_var_idx), dtype=float))

    if use_3pt_pos:
        res3 = ts.build_exact_3pt_phys_constraints(data, lin, include_clique_rlt=use_clique_rlt)
        if res3 is not None:
            A3, b3 = res3
            ub_parts.append(sparse.csc_matrix(A3))
            bub_parts.append(np.asarray(b3, dtype=float))

    if use_1d:
        # 1D A1 inequalities on n_o (e_f = sum over 2 axes of p_phys)
        # r_t = E[x_0 * (sum_{y,z} x_{t,y,z}) / ...]: use s4's A1_ub via exact map from n3d
        # n_o -> e1d: for a fixed axis difference t in {0,1,2,3}, e_t = (1/(343*k)) * ...
        # Actually simpler: use M_L7 (k, s2, a1, a2, a3) and check s2 >= k^2/7 etc, OR exact r1,r2,r3
        # Exact r_t = (1/343) * sum_o n_o * (count of t in orb_o) / (3 if t==0 else 6)
        r = np.zeros((4, 17), dtype=float)
        for oi, (a, b, c) in enumerate(s4.ORB7_3_COORDS):
            r[0, oi] = (a == 0) + (b == 0) + (c == 0)
            r[1, oi] = (a == 1) + (b == 1) + (c == 1)
            r[2, oi] = (a == 2) + (b == 2) + (c == 2)
            r[3, oi] = (a == 3) + (b == 3) + (c == 3)
        # r[t] @ n = sum_{u,v in I} avg_ax 1(|u_ax - v_ax| == t) * (1 if t==0 else 2) * 3
        # Wait: for a single unordered coord difference: s_t(I) counts sum_x N_x N_{x+t}.
        # For t=0: sum_x N_x^2 = (1/3) sum_o cnt_0(o) * n_o
        # For t>=1: sum_x N_x N_{x+t} = (1/6) sum_o cnt_t(o) * n_o (since cnt_t counts ordered pairs with +t or -t!)
        # In s4: ef_row(t) = c * p_1d(t) = (1/343) * sum_x N_x N_{x+t} (averaged over 3 axes).
        r0 = r[0] / (3.0 * 343.0)
        r1 = r[1] / (6.0 * 343.0)
        r2 = r[2] / (6.0 * 343.0)
        r3 = r[3] / (6.0 * 343.0)
        # A1 bounds in s4:
        #   r0 - 2 r2 + r3 >= 0
        #   2 r0 - r2 - 4 r3 >= 0
        #   2 r0 - r2 - r3 <= 3/7
        #   r0 - r2 - r3 <= 1/7
        # WAIT: in s4 r1=ef_row(0), r2=ef_row(2), r3=ef_row(3) are normalized by 343^2? Check!
        # Let's normalize by 343^2? No, in s4 cval = sigma / N = k / 343, sum_n = k^2, so e_1d = k / 343 * (s_t / k) = s_t / 343.
        # Actually check max value of 2*s0 - s2 - s3 on C_7! For alpha(C_7)=3, (1,0,1,0,1,0,0): s0=3, s1=1, s2=2, s3=0.
        #Wait for s = (N_0,...,N_6) on C_7^2 (each N_i <= 10, sum N_i <= 33): s4's A1_ub uses cval_1d = M / 7^d, which for d=3 is normalized per 2-slice (sum s_i <= 3 -> /7)!
        # So for 3D, r0,r1,r2,r3 divide by 343? No, by 343/7 = 49! Wait: (1/49)*(2*3-2-0) = 4/49 < 3/7!
        # Let's check exact normalization: ef_row(t) = (1/7) * E[x_0 * x_t * (N_y * N_z)] = (1/343) * sum_x N_x N_{x+t}.
        # For max 1D independent set in C_7 (size 3): 1/7 * (2*3 - 2 - 0) = 4/7? No, 1/7 * (2*3-2-0) = 4/7, wait s4 has b1_ub = [0, 0, 3/7, 1/7] because in C_7, max of 2*r0 - r2 - r3 over binary x in IS(C_7) is 3/7!
        # Check x = (1,0,1,0,1,0,0): sum_i x_i^2 = 3, sum x_i x_{i+2} = 2, sum x_i x_{i+3} = 1 (Wait (0,3),(2,5)no, (4,0)=3,(2,4)=2,(0,2)=2,(1,3)no -> pairs in {0,2,4}: diffs are 2,2,3!). So s0=3, s2=2, s3=1!
        # Thus 2*s0 - s2 - s3 = 6 - 2 - 1 = 3! And s0 - s2 - s3 = 3 - 2 - 1 = 0!
        # For x = (1,0,0,0,0,0,0): s0=1, s2=0, s3=0 => s0 - s2 - s3 = 1!
        # So divide by 7 per 1D line, and average over 49 lines => divide by 343! That's r0,r1,r2,r3 above!
        A1_n = np.array([
            -(r0 - 2.0 * r2 + r3),
            -(2.0 * r0 - r2 - 4.0 * r3),
            (2.0 * r0 - r2 - r3),
            (r0 - r2 - r3),
        ], dtype=float)
        b1_n = np.array([0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0], dtype=float)
        ub_parts.append(sparse.csc_matrix(A1_n @ M_n))
        bub_parts.append(b1_n - (A1_n @ c_n))

    A_ub = sparse.vstack(ub_parts, format="csc")
    b_ub = np.concatenate(bub_parts)
    m_ub = len(b_ub)

    if use_p2:
        E2, c2 = p3.build_p_to_e2d_map(data)
        K = V7.shape[0]
        n_tot = n_vars + K
        q_ext = np.concatenate([q_z, np.zeros(K)])
        A_eq = sparse.vstack([
            sparse.hstack([sparse.csc_matrix(np.array(eq_rows)), sparse.csc_matrix((len(eq_rows), K))]),
            sparse.hstack([sparse.csc_matrix(E2), sparse.csc_matrix(-V7.T)]),
            sparse.hstack([sparse.csc_matrix((1, n_vars)), sparse.csc_matrix(np.ones((1, K)))]),
        ], format="csc")
        b_eq = np.concatenate([np.array(eq_rhs), -c2, [1.0]])
        m_eq = len(b_eq)
        A_lam = sparse.hstack([sparse.csc_matrix((K, n_vars)), -sparse.eye(K, format="csc")], format="csc")
        A_parts = [A_eq, sparse.hstack([A_ub, sparse.csc_matrix((m_ub, K))], format="csc"), A_lam]
        b_parts = [b_eq, b_ub, np.zeros(K)]
        cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub + K)]
        m_lin = m_eq + m_ub + K
    else:
        K = 0
        n_tot = n_vars
        q_ext = q_z
        A_eq = sparse.csc_matrix(np.array(eq_rows))
        b_eq = np.array(eq_rhs)
        m_eq = len(b_eq)
        A_parts = [A_eq, A_ub]
        b_parts = [b_eq, b_ub]
        cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub)]
        m_lin = m_eq + m_ub

    blk_sizes = []
    for bd in data["blocks"]:
        mb = bd["size"]
        ns = mb * (mb + 1) // 2
        perm, sc = triu_row_to_clarabel_svec(mb)
        Dsc = sparse.diags(sc, format="csc")
        pad = sparse.csc_matrix((ns, K)) if K > 0 else None
        # M_0 >= 0, L(1-y_0) = A_x - A_ly >= 0, AND (optionally) M_1 = A_x - A_m0 >= 0, L(y_0) = A_ly >= 0!
        # Wait: A_m0 z + c_m0 >= 0  <=>  -A_m0 z + s = c_m0, s in PSD!
        psd_list = [
            (bd["A_m0"], bd["c_m0"]),
            (bd["A_x"] - bd["A_ly"], bd["cx_vec"] - bd["c_ly"]),
        ]
        if use_m1_exact:
            psd_list.append((bd["A_x"] - bd["A_m0"], bd["cx_vec"] - bd["c_m0"]))
            psd_list.append((bd["A_ly"], bd["c_ly"]))
        for mat_a, vec_c in psd_list:
            A_col = (-Dsc @ mat_a.tocsr()[perm, :]).tocsc()
            c_col = sc * np.asarray(vec_c, dtype=float)[perm]
            if K > 0:
                A_col = sparse.hstack([A_col, pad], format="csc")
            A_parts.append(A_col)
            b_parts.append(c_col)
            cones.append(clarabel.PSDTriangleConeT(mb))
            blk_sizes.append(mb)

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)

    q_s, A_s, b_s, Dx = ruiz_scale(q_ext, A_full, b_full, m_lin, blk_sizes, n_iters=10)
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
    st = str(sol.status)
    if "Infeasible" in st:
        return st, None, None, None
    x_orig = Dx * np.asarray(sol.x)
    p_val = -(float(q_ext @ x_orig) - obj_const)
    # Unscaled dual value equals scaled dual value: b_s^T z_s = b^T z!
    d_val = float(b_s @ np.asarray(sol.z)) + obj_const
    # Sanity check sum(n) and n[0]
    n_opt = M_n @ x_orig[:n_vars] + c_n
    return st, p_val, d_val, n_opt


def main():
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = s4.c3.enum_p2_c7sq()

    # Check normalization first on k=12 with pool_v5 max!
    p5 = np.load(C7 / "c7_3_pool_v5.npz")["samp"]
    print(f"tau = {tau:+.9f}")
    print("\n=== P_3 + 1D + P_2 (use_m1_exact=True, B_3 10-block SDP) for k=12..18, 20, 26, 31 ===")
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    for k in [12, 13, 14, 15, 16, 17, 18]:
        t0 = time.perf_counter()
        st, pv, dv, n_opt = solve_p3_scaled(k, a_p, V7, use_p2=True, use_1d=True, use_3pt_pos=False, use_m1_exact=True, tol=1e-7)
        dt = time.perf_counter() - t0
        lp_ub = res7["d3_lp_by_k"][k - 1]["pure_ub"]
        if pv is None:
            print(f"  k={k:2d}: st={st} LP={lp_ub:+.6f} ({dt:.2f}s)", flush=True)
        else:
            tag = "PROVED<tau!" if dv < tau else ""
            print(f"  k={k:2d}: st={st:20s} pv={pv:+.6f} dv={dv:+.6f} LP={lp_ub:+.6f} n0={n_opt[0]:.2f} sum={n_opt.sum():.1f} ({dt:.2f}s) {tag}", flush=True)


if __name__ == "__main__":
    main()
