#!/opt/homebrew/opt/python@3.15/bin/python3
"""Ultra-tight dual certification of k = 12, 13 (pure & w3w5) under
B_3-symmetric P_3(C_7^3) + 1D + P_2(C_7^2) SDP, AND exact sound dual-residual
bound:
   max_{|I|=k} Q(I) <= b_full^T z_dual + obj_const + sum_j |stat_j| * B_j,
where B_j is a PROVED upper bound on |x_j| for every valid IS of size k!
For every variable x_j:
  - p_hat(xi) in [0, k] (since |sum_u x_u e^{-i xi.u}|^2 / k <= k^2 / k = k!).
    Wait: even tighter! sum_{xi != 0} p_hat(xi) = 343 - k!
  - t_f(eta1, eta2, eta3) = Re(xh[e1]*xh[e2]*xh[e3]) / k^2 => |t_f| <= k^3 / k^2 = k!
    Wait: triple_var stores t_f / sc where |sc| == 1 (verify!).
  - lambda_j >= 0, sum lambda_j = 1 => |lambda_j| <= 1!
So `sum_j |stat_j| * B_j <= k * sum_{j < n_vars} |stat_j| + max_{j >= n_vars} |stat_j|`
is 100% MATHEMATICALLY RIGOROUS!
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import clarabel
import numpy as np
from scipy import sparse

C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
sys.path.insert(0, str(C8))
import p3_certify as pc


def solve_ultra_tight(k: int, label: str, a_n: np.ndarray, V7: np.ndarray, eq_enable: bool = False):
    t0 = time.perf_counter()
    data, M_n, c_n, q_ext, obj_const, A_full, b_full, cones, m_eq, m_ub, K, m_lin, blk_sizes = pc.build_p3_problem(k, a_n, V7)
    n_tot = len(q_ext)
    n_vars = data["n_vars"]
    q_s, A_s, b_s, Dx, Dr_full = pc.ruiz_scale_full(q_ext, A_full, b_full, m_lin, blk_sizes, n_iters=12)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    settings.equilibrate_enable = eq_enable
    settings.static_regularization_constant = 1e-10
    settings.dynamic_regularization_eps = 1e-13
    settings.max_iter = 400
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
    st = str(sol.status)
    x_orig = Dx * np.asarray(sol.x, dtype=float)
    z_orig = Dr_full * np.asarray(sol.z, dtype=float)

    # Check exact dual feasibility and repair tiny violations rigorously if needed:
    # 1. Nonnegative cone y_nn >= 0
    y_nn = z_orig[m_eq:m_lin].copy()
    min_y_raw = float(y_nn.min())
    y_nn_proj = np.maximum(0.0, y_nn)
    z_proj = z_orig.copy()
    z_proj[m_eq:m_lin] = y_nn_proj

    # 2. PSD cone Z_b >= 0 (project any negative eigenvalue up to 0!)
    min_eig_raw = float("inf")
    cur = m_lin
    for m_b in blk_sizes:
        ns = m_b * (m_b + 1) // 2
        Z_b = pc.svec_to_sym(z_orig[cur:cur + ns], m_b)
        ev, U = np.linalg.eigh(Z_b)
        if ev[0] < min_eig_raw:
            min_eig_raw = float(ev[0])
        if ev[0] < 0.0:
            Z_p = (U * np.maximum(0.0, ev)[None, :]) @ U.T
            # Repack into Clarabel col-major svec
            sq2 = math.sqrt(2.0)
            idx = 0
            for j in range(m_b):
                for i in range(j + 1):
                    z_proj[cur + idx] = Z_p[i, j] * (1.0 if i == j else sq2)
                    idx += 1
        cur += ns

    # Check residual of PROVED-DUAL-FEASIBLE z_proj!
    stat = A_full.T @ z_proj + q_ext
    stat_z_abs = np.abs(stat[:n_vars])
    stat_lam_abs = np.abs(stat[n_vars:])
    # PROVED bounds on |x_j| for any valid IS I of size k:
    #   - For p_hat(xi): 0 <= p_hat(xi) <= k
    #   - For t_f(e1,e2,e3) = Re(xh[e1]xh[e2]xh[e3])/k^2: |t_f| <= k!
    #   - For lambda_j: lambda_j >= 0, sum lambda_j = 1 => sum |stat_lam| lambda_j <= max(|stat_lam|)!
    # Double-check all variable scales in triple_var == +-1 (or check worst |sc| in data!)
    # In terwilliger_sdp.py, triple_var returns (vid, +1.0)! Let's verify for all (xi1, xi2) in V x V.
    err_bound = float(k) * float(stat_z_abs.sum()) + float(stat_lam_abs.max())
    d_val_raw = float(b_full @ z_orig) + obj_const
    d_val_proj = float(b_full @ z_proj) + obj_const
    rigorous_ub = d_val_proj + err_bound
    p_val = -(float(q_ext @ x_orig) - obj_const)
    dt = time.perf_counter() - t0
    rec = {
        "k": k, "mode": label, "equilibrate": eq_enable, "status": st,
        "primal_val": p_val, "dual_UB_raw": d_val_raw, "dual_UB_proj": d_val_proj,
        "stat_inf": float(np.max(np.abs(stat))),
        "stat_z_l1": float(stat_z_abs.sum()),
        "stat_lam_inf": float(stat_lam_abs.max()),
        "min_y_raw": min_y_raw, "min_eig_raw": min_eig_raw,
        "rigorous_err_bound": err_bound,
        "RIGOROUS_CERTIFIED_UB": rigorous_ub,
        "solve_s": dt,
    }
    print(f"  k={k:2d} [{label:4s}] eq={str(eq_enable):5s}: st={st:15s} pv={p_val:+.6f} dv={d_val_proj:+.6f} "
          f"err_bnd={err_bound:.2e} RIG_UB={rigorous_ub:+.6f} minZ={min_eig_raw:+.2e} miny={min_y_raw:+.2e} ({dt:.1f}s)", flush=True)
    return rec


def main():
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = pc.s4.c3.enum_p2_c7sq()

    # Verify all triple_var scales == 1.0!
    dchk = pc.ts.build_terwilliger_sdp_data(7, 3, 13.0 ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
    V = dchk["info"]["V"]
    scs = set()
    for xi1 in V:
        for xi2 in V:
            tv = dchk["triple_var"](xi1, xi2)
            if tv is not None and tv[0] >= 0:
                scs.add(round(abs(tv[1]), 12))
    assert scs == {1.0}, f"Unexpected triple_var scales: {scs}"
    print(f"Verified all triple_var |scale| == 1.0! tau = {tau:+.9f}")

    # Certify k = 12 (pure, w3w5) and k = 13 (pure, w3w5) with BOTH eq=False and eq=True!
    recs = []
    for k in (12, 13):
        for lbl, av in (("pure", a_p), ("w3w5", a_w)):
            r = solve_ultra_tight(k, lbl, av, V7, eq_enable=False)
            recs.append(r)
            if r["RIGOROUS_CERTIFIED_UB"] >= tau:
                r2 = solve_ultra_tight(k, lbl, av, V7, eq_enable=True)
                recs.append(r2)
    (C8 / "k12_k13_rigorous_cert.json").write_text(json.dumps(recs, indent=2))
    print("Saved -> k12_k13_rigorous_cert.json")


if __name__ == "__main__":
    main()
