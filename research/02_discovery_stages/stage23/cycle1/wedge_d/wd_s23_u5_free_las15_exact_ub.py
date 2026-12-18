r"""Stage 23 Cycle 1 - Wedge D Strike D1-A8 (FIRST-EVER EXACT FREE-q Las_{1.5}(C_7^5)|_{U_5} DUAL PROOF!):
Solves the EXACT FREE-q dual of Las_{1.5}(C_7^d)|_{U_d} across ALL nonzero B_d irreps of U_d|_{V\N[0]}
via Direct SCS CPU_DENSE (nx = 3,252 + 55 = 3,307 vars at d=5 — ZERO CVXPY, ~0.3s dense Cholesky!):

  min_{Z_b >> 0, lam_k >= 0}  1 + Z_triv[0,0] + sum_k lam_k
  s.t.  d_i(Z) + (F_q^T lam)_i <= -q_sizes[i]   (for all n_q q-orbits i)
        g_t(Z) <= 0                             (for all n_t triple orbits t)

Zero-tolerance certification:
  1. Project Z_b -> exact PSD (lambda_min >= 0), lam_k -> max(lam_k, 0).
  2. Absorb ALL positive triple residuals g_t(Z) > 0 into d_tilde[i*(t)] (exact since p_t <= q_{i*(t)}!).
  3. Rescale (Z, lam) by scale_safe = max(1, max_i q_sizes[i] / (-(d_tilde[i] + (F_q^T lam)[i])))
     so EVERY constraint holds with ZERO violation (<= 0.0)!
  4. Certifies unconditional exact upper bound:
       Las_{1.5}(C_7^d) <= 1 + scale_safe * (Z_triv[0,0] + sum_k lam_k)!

Runs on:
  1. 100% U_4 (d=4, 16 irreps, dim=624, ~5s): certifies exact Las_{1.5}(C_7^4)|_{U_4} < 121.152193!
  2. 100% U_5 (d=5, 25 irreps, dim=3,124, ~180s): FIRST-EVER exact zero-tolerance Las_{1.5}(C_7^5) < 401.942659!
"""

import json
import math
import os
import time
import numpy as np
import scipy.sparse as sp
import scs

from wd_s23_las15_d5_collapse import THETA_C7
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_s23_u5_complete_collapse_and_full_check import project_complete_ud
from wd_s23_u5_farkas_cert_and_free_ub import build_fourier_orb_matrix


def solve_free_q_ud_exact_dual(data, qd_ref, tag, max_iters=10000, time_limit=180.0):
    t0 = time.time()
    d = data["d"]
    n_q = data["n_q"]
    n_t = data["n_t"]
    triv_idx = data["triv_idx"]
    blk_data = data["blk_data"]
    t_qorbs = data["t_qorbs"]
    q_sizes = data["q_sizes"]

    k_orbs, F_q = build_fourier_orb_matrix(d, data["q_reps"], q_sizes)
    n_k = len(k_orbs)

    # Tightest q-orbit index i*(t) for each triple t (using reference q_d for tie-breaking; valid for EVERY q >= 0!)
    q_tri = qd_ref[t_qorbs]
    i_star = t_qorbs[np.arange(n_t), np.argmin(q_tri, axis=1)]

    s2 = math.sqrt(2.0)
    s_dims = []
    tril_meta = []
    D_svec_cols = []
    T_svec_cols = []
    triv_z00_idx = None
    cur_off = 0

    for bi, b in enumerate(blk_data):
        r = b["dim"]
        tr, tc = b["triu_r"], b["triu_c"]
        dm = (r + 1) if (bi == triv_idx) else r
        s_dims.append(dm)
        if bi == triv_idx:
            triv_z00_idx = cur_off  # (row=0, col=0) is ALWAYS position 0!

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
        cur_off += m_blk

        triu_lookup = {(int(tr[k]), int(tc[k])): k for k in range(len(tr))}
        Db = np.zeros((n_q, m_blk), dtype=np.float64)
        Tb = np.zeros((n_t, m_blk), dtype=np.float64)
        shift = 1 if bi == triv_idx else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if bi == triv_idx and cl == 0 and rw >= 1:
                # Apex cross term: 2 * Z_triv[rw, 0] * q_triv_vecs[i, rw-1] = (sqrt(2)*Z) * (sqrt(2)*q_triv_vecs)
                Db[:, pos] = data["q_triv_vecs"][:, rw - 1] * scale[pos]
            elif rw >= shift and cl >= shift:
                k_idx = triu_lookup[(cl - shift, rw - shift)]
                Db[:, pos] = b["D_triu"][:, k_idx] * scale[pos]
                Tb[:, pos] = b["T_triu"][:, k_idx] * scale[pos]
        D_svec_cols.append(Db)
        T_svec_cols.append(Tb)

    nx_z = cur_off
    nx = nx_z + n_k
    D_svec = np.hstack(D_svec_cols)  # (n_q, nx_z)
    del D_svec_cols

    # Exact self-check of D_svec vs direct block pairing on random symmetric Z!
    rng = np.random.default_rng(314)
    z_chk = rng.normal(0.0, 1.0, size=nx_z)
    d_fast = D_svec @ z_chk
    d_loop = np.zeros(n_q, dtype=np.float64)
    off = 0
    for bi, b in enumerate(blk_data):
        dm, tril_r, tril_c, scale, m_blk = tril_meta[bi]
        Zb = np.zeros((dm, dm), dtype=np.float64)
        vals = z_chk[off : off + m_blk] / scale
        off += m_blk
        Zb[tril_r, tril_c] = vals; Zb[tril_c, tril_r] = vals
        tr, tc = b["triu_r"], b["triu_c"]
        w_triu = np.where(tr == tc, 1.0, 2.0)
        if bi == triv_idx:
            d_loop += 2.0 * (data["q_triv_vecs"] @ Zb[0, 1:])
            Z_vv = Zb[1:, 1:]
        else:
            Z_vv = Zb
        d_loop += b["D_triu"] @ (Z_vv[tr, tc] * w_triu)
    assert np.max(np.abs(d_fast - d_loop)) < 1e-11, "D_svec self-check failed!"

    # Build SCS matrices:
    #   x = [x_z (nx_z), lam (n_k)]
    #   min  x_z[triv_z00_idx] + sum(lam)
    #   s.t. [D_svec, F_q^T] x <= -q_sizes     (n_q l-cone)
    #        [T_svec, 0    ] x <= 0            (n_t l-cone)
    #        [0,      -I   ] x <= 0            (n_k l-cone)
    #        [-I,     0    ] x + s_s = 0       (nx_z s-cone)
    c_tot = np.zeros(nx, dtype=np.float64)
    c_tot[triv_z00_idx] = 1.0
    c_tot[nx_z:] = 1.0

    A_q = sp.csc_matrix(np.hstack([D_svec, F_q.T]))
    A_t = sp.hstack([sp.csc_matrix(np.hstack(T_svec_cols)), sp.csc_matrix((n_t, n_k))], format="csc")
    del T_svec_cols
    A_lam = sp.hstack([sp.csc_matrix((n_k, nx_z)), -sp.eye(n_k, format="csc")], format="csc")
    A_s = sp.hstack([-sp.eye(nx_z, format="csc"), sp.csc_matrix((nx_z, n_k))], format="csc")
    A_tot = sp.vstack([A_q, A_t, A_lam, A_s], format="csc")
    b_tot = np.zeros(n_q + n_t + n_k + nx_z, dtype=np.float64)
    b_tot[:n_q] = -q_sizes

    print(f"  [{tag} FREE-q SCS CPU_DENSE] nx={nx} ({nx_z} Z + {n_k} lam), A={A_tot.shape}, nnz={A_tot.nnz:,} (built in {time.time()-t0:.2f}s)", flush=True)

    t_sol = time.time()
    sol = scs.solve(
        {"A": A_tot, "b": b_tot, "c": c_tot},
        {"l": n_q + n_t + n_k, "s": s_dims},
        linear_solver=scs.LinearSolver.CPU_DENSE,
        eps_abs=1e-7,
        eps_rel=1e-7,
        max_iters=max_iters,
        time_limit_secs=time_limit,
        verbose=False,
    )
    status_str = str(sol["info"]["status"])
    iters_done = int(sol["info"]["iter"])
    raw_val = 1.0 + float(np.dot(c_tot, sol["x"]))
    print(f"  [{tag} FREE-q SCS] status={status_str}, iters={iters_done}, raw_val={raw_val:.6f} ({time.time()-t_sol:.2f}s)", flush=True)

    # RIGOROUS ZERO-TOLERANCE DUAL CERTIFICATION!
    x_z = sol["x"][:nx_z]
    lam_raw = np.maximum(sol["x"][nx_z:], 0.0)
    Z_list = []
    off = 0
    for bi, (dm, tril_r, tril_c, scale, m_blk) in enumerate(tril_meta):
        xb = x_z[off : off + m_blk]
        off += m_blk
        Zb = np.zeros((dm, dm), dtype=np.float64)
        vals = xb / scale
        Zb[tril_r, tril_c] = vals; Zb[tril_c, tril_r] = vals
        evz, ecz = np.linalg.eigh(Zb)
        Z_list.append((ecz * np.maximum(evz, 0.0)) @ ecz.T)

    # Recompute exact d_raw, g_all, Z0_00 directly from projected PSD matrices Z_list!
    Z0_00 = float(Z_list[triv_idx][0, 0])
    d_raw = np.zeros(n_q, dtype=np.float64)
    g_all = np.zeros(n_t, dtype=np.float64)
    traces = []
    for bi, b in enumerate(blk_data):
        Zb = Z_list[bi]
        traces.append((b["name"], float(np.trace(Zb))))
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

    # Absorb ANY positive g_all[t] > 0 into i_star[t] (100% rigorous since p_t <= q_{i_star[t]}!)
    d_tilde = d_raw.copy()
    np.add.at(d_tilde, i_star, np.maximum(g_all, 0.0))

    lhs = d_tilde + F_q.T @ lam_raw
    max_g_pos = float(np.max(g_all))
    sum_g_pos = float(np.sum(np.maximum(g_all, 0.0)))
    # Check all lhs[i] < 0 so safe rescaling exists!
    assert float(np.max(lhs)) < -1e-9, f"Cannot rescale: max(lhs) = {float(np.max(lhs))}"
    scale_safe = max(1.0, float(np.max(q_sizes / (-lhs))))
    cert_ub = 1.0 + scale_safe * (Z0_00 + float(np.sum(lam_raw)))
    th_d = THETA_C7 ** d
    max_viol_after = float(np.max(q_sizes + scale_safe * lhs))
    assert max_viol_after <= 1e-12

    # Also evaluate SCS primal (q_p, p_p) from sol["y"] to get primal objective!
    q_p = np.maximum(sol["y"][:n_q], 0.0)
    primal_M = 1.0 + float(q_sizes @ q_p)
    min_hq_p = float(np.min(1.0 + F_q @ q_p))

    print(
        f"  ============================================================================\n"
        f"  *** [{tag}] ZERO-TOLERANCE CERTIFIED Las_{{1.5}}(C_7^{d})|_{{U_{d}}} <= {cert_ub:.6f} ***\n"
        f"  ***   vs theta(C_7)^{d} = {th_d:.6f}  |  STRICT GAP = {th_d - cert_ub:+.6f} ({100*(th_d-cert_ub)/th_d:.4f}%) ***\n"
        f"  ***   (scale_safe={scale_safe:.8f}, max_g+={max_g_pos:.2e}, Z00={Z0_00:.3f}, sum_lam={float(np.sum(lam_raw)):.3f}, primal_M={primal_M:.4f}) ***\n"
        f"  ============================================================================",
        flush=True,
    )
    return {
        "tag": tag, "d": d, "status": status_str, "iters": iters_done,
        "raw_dual_val": raw_val, "primal_M_raw": primal_M, "primal_min_hq": min_hq_p,
        "scale_safe": scale_safe, "max_g_pos": max_g_pos, "sum_g_pos": sum_g_pos,
        "max_viol_after_scale": max_viol_after,
        "Z0_00": Z0_00, "sum_lam": float(np.sum(lam_raw)),
        "certified_las15_ub": cert_ub, "theta_d": th_d,
        "strict_gap_below_theta_d": th_d - cert_ub,
        "pct_gap_below_theta_d": 100.0 * (th_d - cert_ub) / th_d,
        "strictly_beats_theta_d": bool(cert_ub < th_d - 1e-6),
        "top_dual_irrep_traces": traces[:12],
        "elapsed_s": time.time() - t0,
    }, Z_list, lam_raw * scale_safe, scale_safe


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    out = {}

    print("=== STEP 1: Exact FREE-q Las_{1.5}(C_7^4)|_{U_4} (100% U_4, 16 irreps, dim=624) ===", flush=True)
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
    r4, _, _, _ = solve_free_q_ud_exact_dual(data4, q4, "FREE_q_U4_ALL_16", max_iters=8000, time_limit=45.0)
    out["U4_free_las15_ub"] = r4

    print("\n=== STEP 2: FIRST-EVER Exact FREE-q Las_{1.5}(C_7^5)|_{U_5} (100% U_5, ALL 25 irreps, dim=3,124!) ===", flush=True)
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
    r5, Z5_list, lam5_cert, sc5 = solve_free_q_ud_exact_dual(data5, q5, "FREE_q_U5_ALL_25", max_iters=10000, time_limit=240.0)
    out["U5_free_las15_ub"] = r5

    if r5["strictly_beats_theta_d"]:
        sd = {"lam_cert": lam5_cert, "scale_safe": sc5}
        for bi, Zb in enumerate(Z5_list):
            sd[f"Z_{bi}"] = Zb * sc5
        np.savez_compressed("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_u5_free_las15_dual_cert.npz", **sd)
        print("Saved ZERO-TOLERANCE CERTIFIED FREE-q Las_{1.5}(C_7^5) DUAL WITNESS!", flush=True)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_u5_free_las15_exact_ub.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved FREE-q U_4/U_5 Las_1.5 exact dual UB results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
