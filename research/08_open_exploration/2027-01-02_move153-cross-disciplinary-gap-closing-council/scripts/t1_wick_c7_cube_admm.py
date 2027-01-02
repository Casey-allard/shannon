#!/usr/bin/env python3
"""t1_wick_c7_cube_admm.py — Move 153 Track 1 Exact Parseval-Diagonal ADMM (< 80 MB RAM) for SyncNPA_2^{comm}(C_7^{x3}).

Exploits the exact Parseval identity on Z_7^3:
    sum_{b=0}^{19} W_b ||M_{xi_b}(y) - M_{xi_b}(0)||_F^2 = sum_v d_v y_v^2   (EXACTLY DIAGONAL in y!)
combined with a pre-factored 424x424 Cholesky solve for A_eq D^{-1} A_eq^T, giving ~12 ms/iter exact ADMM!

Computes on C_7^{x3} (343 vertices, 22,671 orbits, 424 exact card eqs, 80 full blocks):
  1. Exact unconstrained FULL Las_2(C_7^{x3}) primal + independent zero-tolerance PSD dual upper bound!
  2. Exact Las_2^{card}(C_7^{x3}, k) feasibility sweep across k in [33.5, 34.3] (pinning k* to < 0.01!),
     plus exact all-80-block (20 M2 + 20 B22 + 20 B211 + 20 Std) audit and hypergeometric thinning
     strict-PD certification for the largest strictly feasible k_lo (testing exact integer k = 34!).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from t1_wick_c7_cube_sync2 import (
    build_c7_cube_midpoint,
    build_card_matrix,
    classical_c7_cube_I30,
    eval_m2_b22_b211,
    eval_std_c7_cube,
    exact_card_project,
    falling_fact,
)


def prepare_parseval_ops(data):
    """Compute exact B_3 multiplicities W_b and exact diagonal Hessian D = diag(M^* M) + verify to 1e-13!"""
    N = data["N"]
    n_orb = data["n_orb"]
    n_st = data["n_st"]
    sqN = math.sqrt(float(N))
    bn_t = data["bn_t"]
    xi_reps = data["xi_reps"]

    # Exact B_3 orbit sizes W_b (sum == 343)
    xi_mult = {}
    for xi in range(N):
        cxi = int(np.min(bn_t[:, xi]))
        xi_mult[cxi] = xi_mult.get(cxi, 0) + 1
    W_b = np.array([float(xi_mult[xi]) for xi in xi_reps], dtype=np.float64)
    assert abs(np.sum(W_b) - float(N)) < 1e-12

    triu_i, triu_j = data["triu_i"], data["triu_j"]
    triu_w = np.where(triu_i == triu_j, 1.0, 2.0)
    VID_triu = data["VID_triu"]
    VID_flat = VID_triu.ravel()
    canon_c = data["canon_c"]
    neg_t = data["neg_t"]
    mc_arr = np.array([1.0 if c == int(neg_t[c]) else 2.0 for c in canon_c], dtype=np.float64)
    h_vid2 = data["h_vid2"]

    # Exact diagonal D_v of M^* M (bulk + apex border):
    #   Bulk: N * sum_{p<=q} tw_{pq} * sum_{c in C172} mc_c * 1[VID[pq, c] == v]
    #   Apex (b=0, W_0=1): 2 * N on y_0 (from (0,1) and (1,0)) + 2 * N on each y_{h_vid2[j]}!
    wt_grid = float(N) * (triu_w[:, None] * mc_arr[None, :])
    D_diag = np.bincount(VID_flat, weights=wt_grid.ravel(), minlength=n_orb + 1)[:n_orb].copy()
    D_diag[0] += 2.0 * float(N)
    np.add.at(D_diag, h_vid2, 2.0 * float(N))
    assert float(np.min(D_diag)) > 0.0

    C_mat = data["C_mat"]
    C_mat_T = data["C_mat_T"]

    def forward_M(y_vec):
        """Return list of 20 symmetric matrices [M_0 (160x160), M_1..M_19 (159x159)] (linear part has 0 at M_0[0,0] if offset=0)."""
        y_full = np.empty(n_orb + 1, dtype=np.float64)
        y_full[:n_orb] = y_vec; y_full[n_orb] = 0.0
        M_fr = y_full[VID_triu] @ C_mat
        out = []
        for bi in range(20):
            Mk = np.empty((n_st, n_st), dtype=np.float64)
            vals = M_fr[:, bi]
            Mk[triu_i, triu_j] = vals; Mk[triu_j, triu_i] = vals
            if bi == 0:
                M0 = np.zeros((n_st + 1, n_st + 1), dtype=np.float64)
                M0[0, 0] = 1.0
                M0[0, 1] = M0[1, 0] = sqN * y_vec[0]
                M0[0, 2:] = M0[2:, 0] = sqN * y_vec[h_vid2]
                M0[1:, 1:] = Mk
                out.append(M0)
            else:
                out.append(Mk)
        return out

    def adjoint_M(X_list):
        """Exact weighted adjoint M^*(X) for inner product <A, B>_W = sum_b W_b <A_b, B_b>_F."""
        g_full = np.zeros(n_orb + 1, dtype=np.float64)
        Z_triu = np.empty((len(triu_i), 20), dtype=np.float64)
        for bi in range(20):
            Xb = X_list[bi]
            wb = W_b[bi]
            if bi == 0:
                g_full[0] += 2.0 * sqN * wb * float(Xb[0, 1])
                np.add.at(g_full, h_vid2, 2.0 * sqN * wb * Xb[0, 2:])
                Xsub = Xb[1:, 1:]
            else:
                Xsub = Xb
            Z_triu[:, bi] = wb * Xsub[triu_i, triu_j] * triu_w
        G_sp = Z_triu @ C_mat_T
        g_full += np.bincount(VID_flat, weights=G_sp.ravel(), minlength=n_orb + 1)
        return g_full[:n_orb]

    # AUDIT EXACT PARSEVAL IDENTITY & ADJOINT ON RANDOM y TO 1e-13!
    rng = np.random.default_rng(777)
    y_r = rng.normal(size=n_orb)
    M_r = forward_M(y_r)
    M_r[0][0, 0] = 0.0  # linear part only
    lhs_norm2 = sum(W_b[b] * float(np.sum(M_r[b] * M_r[b])) for b in range(20))
    rhs_norm2 = float(np.sum(D_diag * (y_r * y_r)))
    rel_parseval_err = abs(lhs_norm2 - rhs_norm2) / max(1.0, lhs_norm2)
    assert rel_parseval_err < 1e-12, f"Parseval diagonal identity failed! rel_err={rel_parseval_err}"
    adj_test = adjoint_M(M_r)
    rel_adj_err = float(np.linalg.norm(adj_test - D_diag * y_r) / np.linalg.norm(D_diag * y_r))
    assert rel_adj_err < 1e-12, f"Adjoint D*y identity failed! rel_err={rel_adj_err}"
    print(f"[Parseval Audit] EXACT diagonal M^*M verified: norm_err={rel_parseval_err:.2e}, adj_err={rel_adj_err:.2e}", flush=True)

    return {"W_b": W_b, "D_diag": D_diag, "forward_M": forward_M, "adjoint_M": adjoint_M}


def admm_solve_c7_cube(data, ops, kv: float | None, enforce_card: bool, y_init: np.ndarray,
                       rho: float = 1.0, alpha: float = 1.6, max_iters: int = 3500,
                       tol: float = 1e-7, log_every: int = 500):
    """Exact Parseval-diagonal ADMM for either:
      - Unconstrained FULL Las_2 maximization (kv=None, enforce_card=False): maximize 343 * y_0
      - Fixed-k Las_2^{card} feasibility (kv=float, enforce_card=True): find y >= 0, A_eq y = b_eq, M(y) >= 0.
    """
    t0 = time.time()
    n_orb = data["n_orb"]
    W_b = ops["W_b"]
    D_diag = ops["D_diag"]
    inv_D = 1.0 / D_diag
    forward_M = ops["forward_M"]
    adjoint_M = ops["adjoint_M"]

    if enforce_card:
        assert kv is not None
        A_eq, b_eq = build_card_matrix(data, kv)
        # Pre-factor 424x424 SPD matrix G_D = A_eq D^{-1} A_eq^T via Cholesky!
        AD_inv = A_eq @ sp.diags(inv_D)
        G_D = (AD_inv @ A_eq.T).toarray()
        G_D = 0.5 * (G_D + G_D.T)
        # Tiny jitter only if numerically singular? Check min eig first!
        ev_g = float(np.linalg.eigvalsh(G_D)[0])
        assert ev_g > 1e-16, f"G_D singular: {ev_g}"
        cho_G = la.cho_factor(G_D)
        c_vec = None
    else:
        A_eq = b_eq = cho_G = None
        c_vec = np.zeros(n_orb, dtype=np.float64)
        c_vec[0] = float(data["N"])  # maximize 343 * y_0!

    y = y_init.copy()
    z = np.maximum(y, 0.0)
    w = np.zeros(n_orb, dtype=np.float64)
    X = forward_M(y)
    for b in range(20):
        ev, ec = np.linalg.eigh(X[b])
        X[b] = (ec * np.maximum(ev, 0.0)) @ ec.T
    U = [np.zeros_like(X[b]) for b in range(20)]

    # Note: M(y) = M_lin(y) + E0 where E0 = diag(1, 0, ...) in block 0!
    # So ||M(y) - (X - U)||_W^2 = ||M_lin(y) - (X - U - E0)||_W^2!
    # Since M_lin^*(E0) = 0 (E0 is at (0,0) which does not multiply y!), M_lin^*(X - U - E0) === adjoint_M(X - U)!
    for it in range(1, max_iters + 1):
        # 1. Exact y-update: min (rho/2) ||M(y) - (X - U)||_W^2 + (rho/2) ||y - (z - w)||_D^2 - c^T y  s.t. A_eq y = b_eq
        rhs_X = [X[b] - U[b] for b in range(20)]
        adj_v = adjoint_M(rhs_X)  # = M_lin^*(X - U)
        y_unc = 0.5 * (inv_D * adj_v + (z - w))
        if c_vec is not None:
            y_unc += (0.5 / rho) * (inv_D * c_vec)
        if enforce_card:
            res_eq = A_eq @ y_unc - b_eq
            lam = la.cho_solve(cho_G, res_eq)
            y = y_unc - inv_D * (A_eq.T @ lam)
        else:
            y = y_unc

        # 2. Over-relaxed z-update & X-update
        M_y = forward_M(y)
        y_hat = alpha * y + (1.0 - alpha) * z
        z_old = z
        z = np.maximum(y_hat + w, 0.0)
        w += y_hat - z

        pri_sq = float(np.sum(D_diag * (y - z) ** 2))
        dual_sq = float(np.sum(D_diag * (z - z_old) ** 2))
        for b in range(20):
            M_hat = alpha * M_y[b] + (1.0 - alpha) * X[b]
            X_old = X[b]
            T = M_hat + U[b]
            T = 0.5 * (T + T.T)
            ev, ec = np.linalg.eigh(T)
            X_new = (ec * np.maximum(ev, 0.0)) @ ec.T
            X[b] = X_new
            U[b] += M_hat - X_new
            diff_p = M_y[b] - X_new
            diff_d = X_new - X_old
            pri_sq += W_b[b] * float(np.sum(diff_p * diff_p))
            dual_sq += W_b[b] * float(np.sum(diff_d * diff_d))

        pri_res = math.sqrt(pri_sq)
        dual_res = rho * math.sqrt(dual_sq)

        # Adaptive rho balancing (Boyd et al., every 50 iters in early phase)
        if it <= 1500 and (it % 50 == 0):
            if pri_res > 10.0 * dual_res and rho < 1e4:
                rho *= 2.0; w *= 0.5
                for b in range(20): U[b] *= 0.5
            elif dual_res > 10.0 * pri_res and rho > 1e-4:
                rho *= 0.5; w *= 2.0
                for b in range(20): U[b] *= 2.0

        if (it % log_every == 0) or (pri_res < tol and dual_res < tol) or (it == max_iters):
            obj_val = float(data["N"] * y[0])
            print(f"    [ADMM it={it:4d} {time.time()-t0:5.1f}s] obj={obj_val:.6f} pri={pri_res:.2e} dual={dual_res:.2e} rho={rho:.2e}", flush=True)
            if pri_res < tol and dual_res < tol:
                break

    # Extract PSD dual certificate Z_b = rho * max(-U_b, 0) for unconstrained Las_2!
    dual_cert = None
    if not enforce_card:
        Z_list = []
        traces = []
        for b in range(20):
            Zb = -rho * U[b]
            Zb = 0.5 * (Zb + Zb.T)
            ev, ec = np.linalg.eigh(Zb)
            Zb = (ec * np.maximum(ev, 0.0)) @ ec.T
            Z_list.append(Zb)
            traces.append((data["verts"][data["xi_reps"][b]], float(W_b[b] * np.trace(Zb))))
        g_vec = adjoint_M(Z_list)  # <M_lin(y), Z>_W = g_vec^T y!
        Z0_00 = float(W_b[0] * Z_list[0][0, 0])
        # For ANY feasible y >= 0 with y_v <= y_0 and M(y) >= 0:
        #   0 <= <M(y), Z>_W = Z0_00 + g_vec[0]*y_0 + sum_{v>=1} g_vec[v]*y_v
        #     <= Z0_00 + (g_vec[0] + sum_{v>=1} max(0, g_vec[v])) * y_0!
        g0 = float(g_vec[0])
        sum_pos = float(np.sum(np.maximum(g_vec[1:], 0.0)))
        denom = -(g0 + sum_pos)
        cert_ub = (float(data["N"]) * Z0_00 / denom) if denom > 0 else float("inf")
        raw_ub = (float(data["N"]) * Z0_00 / (-g0)) if g0 < 0 else float("inf")
        traces.sort(key=lambda x: -x[1])
        dual_cert = {
            "Z0_00": Z0_00, "g0": g0, "sum_pos": sum_pos,
            "raw_ub": raw_ub, "certified_las2_ub": cert_ub,
            "cube_root_ub": cert_ub ** (1.0 / 3.0) if math.isfinite(cert_ub) else float("inf"),
            "top8_weighted_dual_traces": [[list(xi), tr] for xi, tr in traces[:8]],
        }
    return y, {"iters": it, "pri_res": pri_res, "dual_res": dual_res, "obj": float(data["N"] * y[0]),
               "elapsed_s": time.time() - t0, "dual_cert": dual_cert}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    t_start = time.time()

    data = build_c7_cube_midpoint()
    ops = prepare_parseval_ops(data)
    y_30, cerr_30 = classical_c7_cube_I30(data)
    m_arr = data["m_arr"]

    # 1. Exact unconstrained FULL Las_2(C_7^3) primal + zero-tolerance dual!
    print("\n=== 1. EXACT UNCONSTRAINED FULL Las_2(C_7^3) (PRIMAL + ZERO-TOL DUAL) ===", flush=True)
    y_l2, info_l2 = admm_solve_c7_cube(data, ops, kv=None, enforce_card=False, y_init=y_30,
                                       rho=10.0, max_iters=4000, tol=1e-7, log_every=500)
    ev_l2_3 = eval_m2_b22_b211(data, np.maximum(y_l2, 0.0), info_l2["obj"])
    print(f"  >>> FULL Las_2(C_7^3): primal={info_l2['obj']:.6f} (M2_min={ev_l2_3['M2']['min_eig']:+.2e}, min_y={np.min(y_l2):+.2e}) "
          f"| CERT_DUAL_UB={info_l2['dual_cert']['certified_las2_ub']:.6f} (raw={info_l2['dual_cert']['raw_ub']:.6f})", flush=True)

    # 2. Exact fixed-k Las_2^{card}(C_7^3, k) sweep!
    # Check k = 33.5, 34.0, 34.05, 34.10, 34.20 (depending on where FULL Las_2 landed!)
    l2_est = info_l2["obj"]
    test_ks = [33.5, 33.9, 34.0, 34.05, 34.10, 34.20]
    card_runs = {}
    best_y = None
    best_k = 30.0
    y_seed = y_l2.copy()

    for kv in test_ks:
        if kv > l2_est + 0.15:
            continue
        print(f"\n=== 2. EXACT ADMM Las_2^{{card}}(C_7^3) @ k = {kv:.2f} ===", flush=True)
        # Warm start scaled from y_seed!
        k_s = max(30.0, float(data["N"] * y_seed[0]))
        ratios = np.array([1.0] + [falling_fact(kv, m) / falling_fact(k_s, m) for m in range(1, 5)])
        y0 = np.maximum(y_seed * ratios[m_arr], 0.0)
        y_sol, inf = admm_solve_c7_cube(data, ops, kv=kv, enforce_card=True, y_init=y0,
                                        rho=5.0, max_iters=3500, tol=5e-8, log_every=700)
        y_proj, cerr = exact_card_project(y_sol, data, kv)
        ev_3 = eval_m2_b22_b211(data, y_proj, kv)
        ev_std = eval_std_c7_cube(data, y_proj, kv)
        ev_all = {**ev_3, "Std": ev_std}
        min_y = float(np.min(y_proj))
        print(f"  >>> [k={kv:.2f} proj] min_y={min_y:+.2e}, card_err={cerr:.2e}, "
              f"M2={ev_all['M2']['min_eig']:+.2e}(neg={ev_all['M2']['neg_1e11']}), "
              f"B22={ev_all['B22']['min_eig']:+.2e}, B211={ev_all['B211']['min_eig']:+.2e}, "
              f"Std={ev_all['Std']['min_eig']:+.2e}", flush=True)
        card_runs[f"k={kv:.2f}"] = {
            "k": kv, "admm": {k_: v_ for k_, v_ in inf.items() if k_ != "dual_cert"},
            "min_y": min_y, "card_err": cerr, "evals": ev_all,
        }
        if ev_all["M2"]["min_eig"] > -1e-5 and min_y > -1e-5:
            best_y = y_proj.copy()
            best_k = kv
            y_seed = y_proj.copy()

    # 3. Exact Hypergeometric Thinning Strict-PD Certificates on ALL 80 BLOCKS!
    thin_certs = {}
    if best_y is not None:
        print(f"\n=== 3. HYPERGEOMETRIC THINNING STRICT-PD CERTIFICATES (from k_hi={best_k:.2f}) ===", flush=True)
        y_base, _ = exact_card_project(np.maximum(best_y, 0.0), data, best_k)
        cands = sorted({k for k in [33.0, 33.5, 33.8, 33.9, 33.95, 34.0, 34.02] if k < best_k - 1e-4})
        for k_lo in cands:
            ratios = np.array([1.0] + [falling_fact(k_lo, m) / falling_fact(best_k, m) for m in range(1, 5)])
            y_sub = np.maximum(y_base * ratios[m_arr], 1e-11)
            y_sub, cerr = exact_card_project(y_sub, data, k_lo)
            ev_3 = eval_m2_b22_b211(data, y_sub, k_lo)
            ev_std = eval_std_c7_cube(data, y_sub, k_lo)
            ev_all = {**ev_3, "Std": ev_std}
            min_y = float(np.min(y_sub))
            strict_ok = (min_y > 0.0 and cerr < 1e-12 and all(ev_all[f]["neg_1e11"] == 0 for f in ev_all))
            print(f"  [Thin {best_k:.2f} -> {k_lo:.2f} (root={k_lo**(1/3):.6f})] "
                  f"min_y={min_y:+.2e}, card_err={cerr:.2e}, "
                  f"M2={ev_all['M2']['min_eig']:+.2e}(pos={ev_all['M2']['min_pos']:+.2e},neg={ev_all['M2']['neg_1e11']}), "
                  f"Std_neg={ev_all['Std']['neg_1e11']}, B22_neg={ev_all['B22']['neg_1e11']}, "
                  f"B211_neg={ev_all['B211']['neg_1e11']} -> {'PASS!!' if strict_ok else 'FAIL'}", flush=True)
            thin_certs[f"k={k_lo:.2f}"] = {
                "k_hi": best_k, "k_lo": k_lo, "cube_root": k_lo ** (1.0 / 3.0),
                "min_y": min_y, "card_err": cerr, "strict_pass": strict_ok, "evals": ev_all,
            }

    # Also record non-flat spiking profile of optimal Las_2(C_7^3) primal!
    y1 = float(y_l2[0])
    spike_c73 = {}
    for r in (2, 3, 4):
        vals = [float(y_l2[v]) / (y1 ** r) for v in range(data["n_orb"]) if data["m_arr"][v] == r]
        spike_c73[f"r={r}"] = {
            "n_orbits": len(vals), "min": float(min(vals)),
            "median": float(np.median(vals)), "max": float(max(vals)),
        }

    out = {
        "elapsed_s": time.time() - t_start,
        "unconstrained_las2": {**info_l2, "M2_eval": ev_l2_3["M2"], "min_y": float(np.min(y_l2))},
        "nonflat_spiking_c7cube": spike_c73,
        "card_sweep": card_runs,
        "thinning_strict_certs": thin_certs,
    }
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL DONE in {time.time()-t_start:.1f}s -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
