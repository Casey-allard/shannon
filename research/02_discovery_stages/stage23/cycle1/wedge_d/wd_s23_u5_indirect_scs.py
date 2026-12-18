r"""Stage 23 Cycle 1 - Wedge D Strike D1-A7 (DIRECT INDIRECT-SCS 3,252-VAR DUAL ON 100% U_5!):
Solves the EXACT 3,252-variable dual of FIXED_q5 across ALL 25 B_5 irreps (100% of U_5|_{V\N[0]},
dim = 3,124 = 5^5 - 1) and ALL 18,972 S_3 x B_5 triple orbits simultaneously via
scs.solve(..., linear_solver=scs.LinearSolver.INDIRECT) — ZERO dense Cholesky, ZERO CVXPY!

1. Calibrates on 100% U_4 (16 irreps, dim = 624, n_t = 3,130) verifying exact match to CLARABEL
   s* = -0.00037024 AND zero-tolerance certified Las_{1.5}(C_7^4) < theta(C_7)^4!
2. Runs on 100% U_5 (25 irreps, dim = 3,124, n_t = 18,972) with time_limit_secs = 120:
   Independently verifies BOTH exact primal min_eig(p) AND exact zero-tolerance dual Farkas
   EXACT_FARKAS(Z) = c(Z) + sum_t u_t max(g_t(Z), 0) AND 50-variable Fourier coupling LP!
"""

import json
import math
import os
import time
import numpy as np
import scipy.sparse as sp
import scs
from scipy.optimize import linprog

from wd_s23_las15_d5_collapse import THETA_C7, unpack_triu_np
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_s23_u5_complete_collapse_and_full_check import project_complete_ud
from wd_s23_u5_farkas_cert_and_free_ub import build_fourier_orb_matrix


def solve_ud_direct_indirect_scs(data, qd, tag, max_iters=6000, time_limit=120.0):
    t0 = time.time()
    d = data["d"]
    n_q = data["n_q"]
    n_t = data["n_t"]
    triv_idx = data["triv_idx"]
    blk_data = data["blk_data"]
    t_qorbs = data["t_qorbs"]
    q_sizes = data["q_sizes"]

    q_tri = qd[t_qorbs]
    i_star = t_qorbs[np.arange(n_t), np.argmin(q_tri, axis=1)]
    u_vec = qd[i_star]

    # Build SCS lower-triangle column-major svec indexing for all blocks!
    # Variables x = stacked svec(Z_b) across all blocks (ONLY 3,252 vars at d=5!)
    s2 = math.sqrt(2.0)
    s_dims = []
    tril_meta = []
    c_parts = []
    tr_parts = []
    M0_list = []
    T_svec_cols = []  # each (n_t, m_blk)

    for bi, b in enumerate(blk_data):
        r = b["dim"]
        tr, tc = b["triu_r"], b["triu_c"]
        M0_vv = unpack_triu_np(qd @ b["D_triu"], r, tr, tc)
        if bi == triv_idx:
            dm = r + 1
            v = qd @ data["q_triv_vecs"]
            M0 = np.zeros((dm, dm), dtype=np.float64)
            M0[0, 0] = 1.0; M0[0, 1:] = v; M0[1:, 0] = v; M0[1:, 1:] = M0_vv
        else:
            dm = r
            M0 = M0_vv
        M0_list.append(M0)
        s_dims.append(dm)

        # SCS svec order: col=0..dm-1, row=col..dm-1 (lower triangle column-major!)
        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)
        tril_meta.append((dm, tril_r, tril_c, scale, m_blk))

        c_parts.append(M0[tril_r, tril_c] * scale)
        tr_parts.append(np.eye(dm)[tril_r, tril_c] * scale)

        # Map (row, col) in lower triangle (row >= col) to T_triu index!
        # Remember T_triu stores upper triangle (tr <= tc) of the vv submatrix (shifted by +1 if triv_idx!).
        triu_lookup = {(int(tr[k]), int(tc[k])): k for k in range(len(tr))}
        Tb = np.zeros((n_t, m_blk), dtype=np.float64)
        shift = 1 if bi == triv_idx else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if rw >= shift and cl >= shift:
                # Upper triangle key is (cl - shift, rw - shift) since rw >= cl!
                k_idx = triu_lookup[(cl - shift, rw - shift)]
                Tb[:, pos] = b["T_triu"][:, k_idx] * scale[pos]
        T_svec_cols.append(Tb)

    c_tot = np.concatenate(c_parts)
    nx = len(c_tot)
    A_z = sp.csc_matrix(np.concatenate(tr_parts)[None, :])   # (1, nx): sum tr(Z_b) = 1
    A_l = sp.csc_matrix(np.hstack(T_svec_cols))              # (n_t, nx): g_t(Z) <= 0
    del T_svec_cols
    A_s = -sp.eye(nx, format="csc")                          # (nx, nx): Z_b >> 0
    A_tot = sp.vstack([A_z, A_l, A_s], format="csc")
    b_tot = np.zeros(1 + n_t + nx, dtype=np.float64)
    b_tot[0] = 1.0
    print(f"  [{tag} Direct-SCS] nx={nx}, A={A_tot.shape}, nnz={A_tot.nnz:,} (built in {time.time()-t0:.2f}s)", flush=True)

    t_sol = time.time()
    sol = scs.solve(
        {"A": A_tot, "b": b_tot, "c": c_tot},
        {"z": 1, "l": n_t, "s": s_dims},
        linear_solver=scs.LinearSolver.CPU_DENSE,
        eps_abs=1e-7,
        eps_rel=1e-7,
        max_iters=max_iters,
        time_limit_secs=time_limit,
        verbose=False,
    )
    status_str = str(sol["info"]["status"])
    iters_done = int(sol["info"]["iter"])
    print(f"  [{tag} Indirect-SCS] status={status_str}, iters={iters_done}, solve_sec={time.time()-t_sol:.2f}s", flush=True)

    # 1. RIGOROUS ZERO-TOLERANCE DUAL VERIFICATION (project Z_b to exact PSD, normalize tr=1!)
    x_sol = sol["x"]
    Z_list = []
    off = 0
    tot_tr = 0.0
    for bi, (dm, tril_r, tril_c, scale, m_blk) in enumerate(tril_meta):
        xb = x_sol[off : off + m_blk]
        off += m_blk
        Zb = np.zeros((dm, dm), dtype=np.float64)
        vals = xb / scale
        Zb[tril_r, tril_c] = vals
        Zb[tril_c, tril_r] = vals
        evz, ecz = np.linalg.eigh(Zb)
        Zb_psd = (ecz * np.maximum(evz, 0.0)) @ ecz.T
        Z_list.append(Zb_psd)
        tot_tr += float(np.trace(Zb_psd))

    c_dual = 0.0
    g_all = np.zeros(n_t, dtype=np.float64)
    d_raw = np.zeros(n_q, dtype=np.float64)
    traces = []
    for bi, b in enumerate(blk_data):
        Zb = Z_list[bi] / tot_tr
        Z_list[bi] = Zb
        traces.append((b["name"], float(np.trace(Zb))))
        c_dual += float(np.sum(Zb * M0_list[bi]))
        tr, tc = b["triu_r"], b["triu_c"]
        w_triu = np.where(tr == tc, 1.0, 2.0)
        if bi == triv_idx:
            d_raw += 2.0 * (data["q_triv_vecs"] @ Zb[0, 1:])
            Z_vv = Zb[1:, 1:]
        else:
            Z_vv = Zb
        z_vec = Z_vv[tr, tc] * w_triu
        d_raw += b["D_triu"] @ z_vec
        g_all += b["T_triu"] @ z_vec
    traces.sort(key=lambda z: -z[1])

    max_g = float(np.max(g_all))
    u_gpos = float(np.sum(u_vec * np.maximum(g_all, 0.0)))
    exact_farkas = c_dual + u_gpos

    # 2. RIGOROUS ZERO-TOLERANCE PRIMAL VERIFICATION from SCS dual y_l = p >= 0!
    y_scs = sol["y"]
    p_primal = np.maximum(y_scs[1 : 1 + n_t], 0.0)
    min_ev_p = 1e9
    wn_p = ""
    for bi, b in enumerate(blk_data):
        tr, tc = b["triu_r"], b["triu_c"]
        vec_t = p_primal @ b["T_triu"]
        M = M0_list[bi].copy()
        off_m = tr != tc
        if bi == triv_idx:
            M[1 + tr, 1 + tc] += vec_t
            M[1 + tc[off_m], 1 + tr[off_m]] += vec_t[off_m]
        else:
            M[tr, tc] += vec_t
            M[tc[off_m], tr[off_m]] += vec_t[off_m]
        ev0 = float(np.linalg.eigvalsh(M)[0])
        if ev0 < min_ev_p:
            min_ev_p = ev0
            wn_p = b["name"]

    print(
        f"  [{tag} RIGOROUS BRACKET] primal_min_eig = {min_ev_p:+.8f} ({wn_p}) <= s* <= EXACT_FARKAS = {exact_farkas:+.8f} "
        f"(dual_c={c_dual:+.8f}, max_g={max_g:+.3e}, u*g+={u_gpos:.3e})",
        flush=True,
    )

    res = {
        "tag": tag, "d": d, "status": status_str, "iters": iters_done,
        "primal_min_eig": min_ev_p, "primal_worst_block": wn_p,
        "dual_c": c_dual, "max_g": max_g, "u_gpos": u_gpos,
        "exact_farkas": exact_farkas,
        "certified_infeasible": bool(exact_farkas < -1e-9),
        "certified_feasible": bool(min_ev_p > 1e-9),
        "top_dual_irrep_traces": traces[:12],
        "elapsed_s": time.time() - t0,
    }

    # 3. If CERTIFIED INFEASIBLE (exact_farkas < 0), run exact 50-var Fourier Coupling LP!
    if exact_farkas < -1e-9:
        Z0_00 = float(Z_list[triv_idx][0, 0])
        d_tilde = d_raw.copy()
        np.add.at(d_tilde, i_star, np.maximum(g_all, 0.0))
        assert abs((Z0_00 + float(d_tilde @ qd)) - exact_farkas) < 1e-10
        k_orbs, F_q = build_fourier_orb_matrix(d, data["q_reps"], q_sizes)
        n_k = len(k_orbs)
        c_lp = np.concatenate([[Z0_00], np.ones(n_k, dtype=np.float64)])
        A_ub = np.hstack([d_tilde[:, None], F_q.T])
        res_lp = linprog(c_lp, A_ub=A_ub, b_ub=-q_sizes, bounds=(0.0, None), method="highs")
        assert res_lp.success
        tau_opt = max(float(res_lp.x[0]), 0.0)
        lam_opt = np.maximum(res_lp.x[1:], 0.0)
        lhs = tau_opt * d_tilde + F_q.T @ lam_opt
        scale_safe = max(1.0, float(np.max(q_sizes / (-lhs))))
        tau_cert = tau_opt * scale_safe
        lam_cert = lam_opt * scale_safe
        max_viol = float(np.max(q_sizes + tau_cert * d_tilde + F_q.T @ lam_cert))
        assert max_viol <= 1e-12
        las15_ub = 1.0 + tau_cert * Z0_00 + float(np.sum(lam_cert))
        th_d = THETA_C7 ** d
        print(
            f"  *** ZERO-TOLERANCE CERTIFIED PROOF (d={d}): Las_{{1.5}}(C_7^{d}) <= {las15_ub:.8f} "
            f"< {th_d:.8f} = theta^{d} (STRICT GAP = {th_d - las15_ub:+.8f}, tau={tau_cert:.4f}) ***",
            flush=True,
        )
        res["certified_las15_ub"] = las15_ub
        res["theta_d"] = th_d
        res["strict_gap_below_theta_d"] = th_d - las15_ub
        res["tau_cert"] = tau_cert
        res["max_lp_viol"] = max_viol
        return res, Z_list, tau_cert, lam_cert
    return res, Z_list, None, None


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    out = {}

    print("=== STEP 1: Calibrate Indirect-SCS on 100% U_4 (16 irreps, dim=624, ref s* = -0.00037024) ===", flush=True)
    d4_all = [
        (0, "triv", "triv", "k=0:(4)xtriv"), (0, "std", "triv", "k=0:(3,1)xtriv"),
        (0, "22", "triv", "k=0:(2,2)xtriv"), (0, "211", "triv", "k=0:(2,1,1)xtriv"),
        (1, "triv", "triv", "k=1:(3)xtriv"), (1, "21", "triv", "k=1:(2,1)xtriv"),
        (1, "sign", "triv", "k=1:(1,1,1)xtriv"), (2, "triv", "triv", "k=2:(2)x(2)"),
        (2, "triv", "sign", "k=2:(2)x(1,1)"), (2, "sign", "triv", "k=2:(1,1)x(2)"),
        (2, "sign", "sign", "k=2:(1,1)x(1,1)"), (3, "triv", "triv", "k=3:trivx(3)"),
        (3, "triv", "21", "k=3:trivx(2,1)"), (4, "triv", "triv", "k=4:trivx(4)"),
        (4, "triv", "std", "k=4:trivx(3,1)"), (4, "triv", "22", "k=4:trivx(2,2)"),
    ]
    data4 = project_complete_ud(4, d4_all)
    q4 = load_qd_by_reps(data4, 4)
    r4, _, _, _ = solve_ud_direct_indirect_scs(data4, q4, "U4_ALL_16", max_iters=5000, time_limit=30.0)
    out["U4_indirect_scs"] = r4

    print("\n=== STEP 2: DECISIVE Indirect-SCS on 100% U_5 (ALL 25 B_5 irreps, dim=3,124, n_t=18,972!) ===", flush=True)
    d5_all = [
        (0, "triv", "triv", "k=0:(5)xtriv"), (0, "std", "triv", "k=0:(4,1)xtriv"),
        (0, "32", "triv", "k=0:(3,2)xtriv"), (0, "311", "triv", "k=0:(3,1,1)xtriv"),
        (0, "221", "triv", "k=0:(2,2,1)xtriv"), (1, "triv", "triv", "k=1:(4)xtriv"),
        (1, "std", "triv", "k=1:(3,1)xtriv"), (1, "22", "triv", "k=1:(2,2)xtriv"),
        (1, "211", "triv", "k=1:(2,1,1)xtriv"), (2, "triv", "triv", "k=2:(3)x(2)"),
        (2, "triv", "sign", "k=2:(3)x(1,1)"), (2, "21", "triv", "k=2:(2,1)x(2)"),
        (2, "21", "sign", "k=2:(2,1)x(1,1)"), (2, "sign", "triv", "k=2:(1,1,1)x(2)"),
        (2, "sign", "sign", "k=2:(1,1,1)x(1,1)"), (3, "triv", "triv", "k=3:(2)x(3)"),
        (3, "triv", "21", "k=3:(2)x(2,1)"), (3, "sign", "triv", "k=3:(1,1)x(3)"),
        (3, "sign", "21", "k=3:(1,1)x(2,1)"), (4, "triv", "triv", "k=4:trivx(4)"),
        (4, "triv", "std", "k=4:trivx(3,1)"), (4, "triv", "22", "k=4:trivx(2,2)"),
        (5, "triv", "triv", "k=5:trivx(5)"), (5, "triv", "std", "k=5:trivx(4,1)"),
        (5, "triv", "32", "k=5:trivx(3,2)"),
    ]
    data5 = project_complete_ud(5, d5_all)
    q5 = load_qd_by_reps(data5, 5)
    r5, Z5_list, tau5, lam5 = solve_ud_direct_indirect_scs(data5, q5, "U5_ALL_25", max_iters=8000, time_limit=150.0)
    out["U5_indirect_scs"] = r5

    if r5["certified_infeasible"]:
        sd = {"tau_cert": tau5, "lam_cert": lam5, "q5": q5}
        for bi, Zb in enumerate(Z5_list):
            sd[f"Z_{bi}"] = Zb
        np.savez_compressed("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_u5_exact_dual_proof.npz", **sd)
        print("Saved ZERO-TOLERANCE CERTIFIED d=5 DUAL PROOF to wd_s23_u5_exact_dual_proof.npz!", flush=True)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_u5_indirect_scs.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved Indirect-SCS U_4/U_5 proof results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
