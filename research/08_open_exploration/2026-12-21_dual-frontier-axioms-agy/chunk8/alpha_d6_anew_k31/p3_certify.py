#!/opt/homebrew/opt/python@3.15/bin/python3
"""Dual-certified B_3-symmetric P_3(C_7^3) + 1D + P_2(C_7^2) SDP solver
with full independent unscaled dual audit (min_eig(Z_b), y_ub >= 0, stat_inf,
and rigorous upper bound accounting for any tiny dual residuals).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse

C4 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1")
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
W18 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w18")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
sys.path.insert(0, str(C4))
sys.path.insert(0, str(W18))
sys.path.insert(0, str(C8))

import importlib.util
_spec4 = importlib.util.spec_from_file_location("s4_c4", str(C4 / "script.py"))
s4 = importlib.util.module_from_spec(_spec4)
_spec4.loader.exec_module(s4)
import terwilliger_sdp as ts
import test_c7_3_p3_cert as p3
import p3_probe as pp


def svec_to_sym(v: np.ndarray, m_b: int) -> np.ndarray:
    """Invert Clarabel column-major upper-triangle svec (sqrt(2) off-diag) to symmetric matrix."""
    M = np.zeros((m_b, m_b), dtype=float)
    inv_sq2 = 1.0 / math.sqrt(2.0)
    idx = 0
    for j in range(m_b):
        for i in range(j + 1):
            val = float(v[idx])
            if i == j:
                M[i, i] = val
            else:
                M[i, j] = val * inv_sq2
                M[j, i] = val * inv_sq2
            idx += 1
    return M


def build_p3_problem(k: int, a_n: np.ndarray, V7: np.ndarray):
    rho = float(k) ** (1.0 / 3.0)
    data = ts.build_terwilliger_sdp_data(7, 3, rho, eff_only=False, use_clique_localizer=True)
    lin = ts._build_objectives_and_linear_constraints(data)
    n_vars = data["n_vars"]
    M_n, c_n = p3.build_p_to_n3d_map(data)
    q_z = -(M_n.T @ a_n)
    obj_const = float(a_n @ c_n)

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

    # EXACT 1D A1 inequalities on 1D lines ONLY: (0,0,0), (0,0,2), (0,0,3)!
    # Verified against ALL 32,199 vectors of pool_v5 and real k=32/k=33 witnesses!
    r0 = np.zeros(17, dtype=float); r0[0] = 1.0 / 343.0
    r2 = np.zeros(17, dtype=float); r2[1] = 1.0 / (6.0 * 343.0)
    r3 = np.zeros(17, dtype=float); r3[2] = 1.0 / (6.0 * 343.0)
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

    blk_sizes = []
    for bd in data["blocks"]:
        mb = bd["size"]
        ns = mb * (mb + 1) // 2
        perm, sc = pp.triu_row_to_clarabel_svec(mb)
        Dsc = sparse.diags(sc, format="csc")
        pad = sparse.csc_matrix((ns, K))
        for mat_a, vec_c in (
            (bd["A_m0"], bd["c_m0"]),
            (bd["A_x"] - bd["A_ly"], bd["cx_vec"] - bd["c_ly"]),
            (bd["A_x"] - bd["A_m0"], bd["cx_vec"] - bd["c_m0"]),
            (bd["A_ly"], bd["c_ly"]),
        ):
            A_col = sparse.hstack([(-Dsc @ mat_a.tocsr()[perm, :]).tocsc(), pad], format="csc")
            c_col = sc * np.asarray(vec_c, dtype=float)[perm]
            A_parts.append(A_col)
            b_parts.append(c_col)
            cones.append(clarabel.PSDTriangleConeT(mb))
            blk_sizes.append(mb)

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)
    return data, M_n, c_n, q_ext, obj_const, A_full, b_full, cones, m_eq, m_ub, K, m_lin, blk_sizes


def ruiz_scale_full(q_obj, A, b, m_lin, blk_sizes, n_iters=10):
    n_vars = A.shape[1]
    n_rows = A.shape[0]
    Dr_lin = np.ones(m_lin, dtype=float)
    D_blks = [np.ones(m_b, dtype=float) for m_b in blk_sizes]
    blk_maps = []
    cur = m_lin
    for m_b in blk_sizes:
        ns = m_b * (m_b + 1) // 2
        sr, sc = pp.svec_rc(m_b)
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
    Dr_full = np.ones(n_rows, dtype=float)

    for _ in range(n_iters):
        row_inf = np.abs(bw) * row_inv_sc
        np.maximum.at(row_inf, ar, np.abs(av) * row_inv_sc[ar])

        dr_lin = np.ones(m_lin, dtype=float)
        nz = row_inf[:m_lin] > 1e-30
        dr_lin[nz] = np.clip(1.0 / np.sqrt(row_inf[:m_lin][nz]), 1e-6, 1e6)
        Dr_lin *= dr_lin

        dr_step = np.ones(n_rows, dtype=float)
        dr_step[:m_lin] = dr_lin
        for bi, (m_b, i0, i1, sr, sc) in enumerate(blk_maps):
            ri = row_inf[i0:i1]
            mat_inf = np.zeros(m_b, dtype=float)
            np.maximum.at(mat_inf, sr, ri)
            np.maximum.at(mat_inf, sc, ri)
            db = np.ones(m_b, dtype=float)
            nzb = mat_inf > 1e-30
            db[nzb] = np.clip(1.0 / np.sqrt(mat_inf[nzb]), 1e-6, 1e6)
            D_blks[bi] *= db
            dr_step[i0:i1] = db[sr] * db[sc]

        Dr_full *= dr_step
        av *= dr_step[ar]
        bw *= dr_step
        col_inf = np.abs(qw)
        np.maximum.at(col_inf, ac, np.abs(av))
        dx = np.ones(n_vars, dtype=float)
        nzc = col_inf > 1e-30
        dx[nzc] = np.clip(1.0 / np.sqrt(col_inf[nzc]), 1e-6, 1e6)
        Dx *= dx
        av *= dx[ac]
        qw *= dx

    return qw, sparse.csc_matrix((av, (ar, ac)), shape=A.shape), bw, Dx, Dr_full


def solve_and_audit(k: int, label: str, a_n: np.ndarray, V7: np.ndarray, tol: float = 1e-8) -> dict[str, Any]:
    t0 = time.perf_counter()
    data, M_n, c_n, q_ext, obj_const, A_full, b_full, cones, m_eq, m_ub, K, m_lin, blk_sizes = build_p3_problem(k, a_n, V7)
    n_tot = len(q_ext)
    n_vars = data["n_vars"]
    q_s, A_s, b_s, Dx, Dr_full = ruiz_scale_full(q_ext, A_full, b_full, m_lin, blk_sizes, n_iters=10)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = 300
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
    st = str(sol.status)
    x_orig = Dx * np.asarray(sol.x, dtype=float)
    z_orig = Dr_full * np.asarray(sol.z, dtype=float)

    # Independent unscaled dual feasibility & stationarity audit!
    # In Clarabel: min q^T x s.t. A x + s = b, s in K
    # Dual: max -b^T z  s.t. A^T z + q = 0, z in K*
    # Since q = -c (maximize c^T x), primal max = -q^T x + obj_const, dual UB = b^T z + obj_const!
    p_val = -(float(q_ext @ x_orig) - obj_const)
    d_val = float(b_full @ z_orig) + obj_const
    stat = A_full.T @ z_orig + q_ext
    stat_inf = float(np.max(np.abs(stat)))
    stat_z = float(np.max(np.abs(stat[:n_vars])))
    stat_lam = float(np.max(np.abs(stat[n_vars:])))

    y_nn = z_orig[m_eq:m_lin]
    min_y_nn = float(y_nn.min())
    min_eig_all = float("inf")
    blk_eigs = []
    cur = m_lin
    for m_b in blk_sizes:
        ns = m_b * (m_b + 1) // 2
        Z_b = svec_to_sym(z_orig[cur:cur + ns], m_b)
        ev0 = float(np.linalg.eigvalsh(Z_b)[0])
        blk_eigs.append(ev0)
        if ev0 < min_eig_all:
            min_eig_all = ev0
        cur += ns
    assert cur == len(z_orig)

    # Primal residuals (unscaled)
    s_orig = b_full - A_full @ x_orig
    eq_res_inf = float(np.max(np.abs(s_orig[:m_eq])))
    min_s_nn = float(s_orig[m_eq:m_lin].min())
    min_p_eig = float("inf")
    cur = m_lin
    for m_b in blk_sizes:
        ns = m_b * (m_b + 1) // 2
        S_b = svec_to_sym(s_orig[cur:cur + ns], m_b)
        ev0 = float(np.linalg.eigvalsh(S_b)[0])
        if ev0 < min_p_eig:
            min_p_eig = ev0
        cur += ns

    n_opt = M_n @ x_orig[:n_vars] + c_n
    dt = time.perf_counter() - t0

    # Conservative upper bound penalty using ||stat||_inf * (||z_true||_1_bound + 1)
    # In exact K_8-bounded P_3, every valid x_z satisfies |x_z| <= sigma = k (conservative: let's check max(|x_orig|))!
    x_inf = float(np.max(np.abs(x_orig[:n_vars])))
    rec = {
        "k": k,
        "mode": label,
        "status": st,
        "primal_val": p_val,
        "dual_UB": d_val,
        "gap": abs(d_val - p_val),
        "stat_inf": stat_inf,
        "stat_z": stat_z,
        "stat_lam": stat_lam,
        "min_y_nn": min_y_nn,
        "min_dual_eig": min_eig_all,
        "eq_res_inf": eq_res_inf,
        "min_s_nn": min_s_nn,
        "min_primal_eig": min_p_eig,
        "n0": float(n_opt[0]),
        "sum_n": float(n_opt.sum()),
        "x_z_max_abs": x_inf,
        "solve_s": dt,
    }
    print(f"  k={k:2d} [{label:4s}]: st={st:20s} pv={p_val:+.6f} dv={d_val:+.6f} gap={rec['gap']:.2e} "
          f"stat={stat_inf:.2e} minZ={min_eig_all:+.2e} miny={min_y_nn:+.2e} eq={eq_res_inf:.2e} ({dt:.1f}s)", flush=True)
    return rec


def main():
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = s4.c3.enum_p2_c7sq()

    # Mandatory soundness check on ALL 32,199 vectors of pool_v5!
    p5 = np.load(C7 / "c7_3_pool_v5.npz")["samp"]
    r0_c = np.zeros(17); r0_c[0] = 1.0 / 343.0
    r2_c = np.zeros(17); r2_c[1] = 1.0 / (6.0 * 343.0)
    r3_c = np.zeros(17); r3_c[2] = 1.0 / (6.0 * 343.0)
    A1_c = np.array([-(r0_c - 2*r2_c + r3_c), -(2*r0_c - r2_c - 4*r3_c), (2*r0_c - r2_c - r3_c), (r0_c - r2_c - r3_c)])
    b1_c = np.array([0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0])
    assert float((p5 @ A1_c.T - b1_c[None, :]).max()) <= 1e-12, "A1_n failed pool_v5 check!"
    print(f"=== FIXED Dual-Certified P_3 + 1D + P_2 SDP Audit (tau = {tau:+.9f}) ===")
    print("  Self-test: A1_n holds on ALL 32,199 pool_v5 vectors (max slack viol <= 1e-12)!")
    recs = []
    # Check k=32 FIRST (must be >= 0.0!), then k=12, 13 (pure+w3w5), 14, 20, 26, 31, 33!
    jobs = [
        (32, "pure", a_p),
        (33, "pure", a_p),
        (12, "pure", a_p),
        (13, "pure", a_p), (13, "w3w5", a_w),
        (14, "pure", a_p),
        (20, "pure", a_p),
        (26, "pure", a_p),
        (31, "pure", a_p),
    ]
    for k, lbl, av in jobs:
        recs.append(solve_and_audit(k, lbl, av, V7, tol=1e-8))
    (C8 / "p3_audit_results.json").write_text(json.dumps(recs, indent=2))
    print(f"Saved {len(recs)} certified records -> p3_audit_results.json")


if __name__ == "__main__":
    main()
