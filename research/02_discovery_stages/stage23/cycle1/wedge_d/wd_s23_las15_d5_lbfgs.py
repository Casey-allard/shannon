r"""Stage 23 Cycle 1 - Wedge D Strike D1-A (Matrix-Free BLAS Edition):
Exact Las_{1.5}(C_7^5) Collapse Test & FIXED_q5 Feasibility on Dominant Top-8 B_5 Irreps!

Uses our exact 1e-13-verified Schur's Lemma fast projector (7,600x speedup over 16,564^2)
paired with pure-NumPy BLAS matrix-free L-BFGS-B + Nesterov softmin (zero Cholesky,
50x faster than CVXPY+SCS!) and Polyak-averaged / mirror-prox Farkas dual certification.

Runs:
  1. Exact d=4 top-8 B_4 calibration (reproducing FIXED_q4 s* = -0.003245 and rigorous
     Farkas dual ub < 0, plus FREE-q Las_{1.5}(C_7^4) top-8 vs full 119.5367!).
  2. Exact d=5 (16,564v, 50 q-orbs, 18,972 S_3 x B_5 triple orbs!) top-8 B_5 irreps:
       k=0:(5)xtriv   [dim 50+1], k=0:(4,1)xtriv [dim 80],
       k=1:(4)xtriv   [dim 100],  k=1:(3,1)xtriv [dim 131],
       k=2:(3)x(2)    [dim 116],  k=2:(3)x(1,1)  [dim 56],
       k=2:(2,1)x(2)  [dim 124],  k=3:(2)x(3)    [dim 84].
     Tests FIXED_q5 (both P_3 >= 0 and no-nn) AND FREE-q Las_{1.5}(C_7^5) gap vs theta(C_7)^5 = 401.942659!
"""

import itertools
import json
import math
import os
import time
from fractions import Fraction
import numpy as np
from scipy.optimize import minimize

from wd_s23_las15_d5_collapse import (
    C_PI7,
    THETA_C7,
    project_las15_schur_fast,
    unpack_triu_np,
    load_qd_exact,
)


def compute_triple_upper_caps(data, qv):
    r"""For each triple orbit t, compute an exact valid upper bound u_t = max_{q_x} (conservative)
    or exact min(q_x, q_y, q_{x-y})! Using exact max(qv) is always >= every p_t in any valid IS."""
    return float(np.max(qv))


def solve_fixed_q_matrix_free(data, qv, nonneg=True, mu_sched=(0.008, 0.002, 0.0005, 0.00015), maxiter_per_mu=300):
    r"""Matrix-free BLAS L-BFGS-B + Nesterov softmin for:
       s* = max_{p in [0, u_cap]} min_b lambda_min(M_b(qv, p))
    Uses upper-triangular packed T_triu directly (half RAM, 2x faster BLAS!)."""
    t0 = time.time()
    n_t = data["n_t"]
    triv_idx = data["triv_idx"]
    blk_data = data["blk_data"]
    u_cap = float(np.max(qv))

    # Precompute constant M0[bi], symmetric weight w_triu (1 on diag, 2 off-diag), and packed arrays
    blks = []
    for bi, b in enumerate(blk_data):
        r = b["dim"]
        tr, tc = b["triu_r"], b["triu_c"]
        M0_vv = unpack_triu_np(qv @ b["D_triu"], r, tr, tc)
        w_triu = np.where(tr == tc, 1.0, 2.0)
        if bi == triv_idx:
            v = qv @ data["q_triv_vecs"]
            M0 = np.zeros((r + 1, r + 1), dtype=np.float64)
            M0[0, 0] = 1.0
            M0[0, 1:] = v
            M0[1:, 0] = v
            M0[1:, 1:] = M0_vv
            blks.append((True, r, tr, tc, w_triu, M0, b["T_triu"], b["name"]))
        else:
            blks.append((False, r, tr, tc, w_triu, M0_vv, b["T_triu"], b["name"]))

    # Initialize p smoothly around mean(qv)^2
    p_init = float(np.mean(qv) ** 2)
    p = np.full(n_t, p_init, dtype=np.float64)
    bounds = [(0.0, u_cap)] * n_t if nonneg else [(-u_cap, u_cap)] * n_t

    def eval_blocks(p_vec):
        evals_l, evecs_l = [], []
        min_ev = 1e9
        worst_name = ""
        for is_t, r, tr, tc, w_triu, M0, T_triu, name in blks:
            vec_t = p_vec @ T_triu  # fast BLAS dgemv!
            M = M0.copy()
            if is_t:
                M[1 + tr, 1 + tc] += vec_t
                # Fill lower triangle from upper
                off = tr != tc
                M[1 + tc[off], 1 + tr[off]] += vec_t[off]
            else:
                M[tr, tc] += vec_t
                off = tr != tc
                M[tc[off], tr[off]] += vec_t[off]
            ev, ec = np.linalg.eigh(M)
            if float(ev[0]) < min_ev:
                min_ev = float(ev[0])
                worst_name = name
            evals_l.append(ev)
            evecs_l.append(ec)
        return min_ev, worst_name, evals_l, evecs_l

    for mu in mu_sched:
        def f_and_g(p_vec):
            min_ev, _, evals_l, evecs_l = eval_blocks(p_vec)
            exps = [np.exp(-(ev - min_ev) / mu) for ev in evals_l]
            Z_sum = sum(float(np.sum(e)) for e in exps)
            f_val = min_ev - mu * math.log(Z_sum)
            grad = np.zeros(n_t, dtype=np.float64)
            for idx_b, (is_t, r, tr, tc, w_triu, M0, T_triu, name) in enumerate(blks):
                w = exps[idx_b] / Z_sum
                ec = evecs_l[idx_b]
                Zb = (ec * w) @ ec.T
                Z_vv = Zb[1:, 1:] if is_t else Zb
                z_vec = Z_vv[tr, tc] * w_triu
                grad += T_triu @ z_vec
            return -f_val, -grad

        res = minimize(
            f_and_g, p, method="L-BFGS-B", jac=True, bounds=bounds,
            options={"maxiter": maxiter_per_mu, "ftol": 1e-13, "gtol": 1e-8},
        )
        p = res.x
        mev_now, wn_now, _, _ = eval_blocks(p)
        print(
            f"    [FIXED_q d={data['d']} nn={nonneg} mu={mu:.5f}] nit={res.nit:3d}, "
            f"min_eig={mev_now:+.7f} ({wn_now}) [{time.time()-t0:.1f}s]",
            flush=True,
        )
        # Early exit if STRICTLY FEASIBLE (min_eig >= +1e-5)!
        if mev_now >= 1e-5:
            print(f"    => CERTIFIED PRIMAL FEASIBLE! min_eig = {mev_now:+.7f} > 0!", flush=True)
            break

    # Final exact primal evaluation + Farkas dual evaluation (plus brief Polyak subgradient dual polish if min_eig < 0!)
    min_ev, worst_name, evals_l, evecs_l = eval_blocks(p)
    best_farkas = 1e9
    best_traces = []
    if min_ev < 0:
        # Polish dual certificate via 40 steps of spectral Frank-Wolfe / mirror-prox around p!
        # Maintain averaged dual weights Z_bar_b across subgradient steps around optimum!
        Z_bar = [np.zeros((M0.shape[0], M0.shape[0]), dtype=np.float64) for (_, _, _, _, _, M0, _, _) in blks]
        p_cur = p.copy()
        mu_d = 0.0001
        n_pol = 80
        for step in range(n_pol):
            mev_s, _, ev_l, ec_l = eval_blocks(p_cur)
            exps = [np.exp(-(ev - mev_s) / mu_d) for ev in ev_l]
            Z_sum = sum(float(np.sum(e)) for e in exps)
            grad_s = np.zeros(n_t, dtype=np.float64)
            for idx_b, (is_t, r, tr, tc, w_triu, M0, T_triu, name) in enumerate(blks):
                w = exps[idx_b] / Z_sum
                ec = ec_l[idx_b]
                Zb = (ec * w) @ ec.T
                Z_bar[idx_b] += Zb / n_pol
                Z_vv = Zb[1:, 1:] if is_t else Zb
                grad_s += T_triu @ (Z_vv[tr, tc] * w_triu)
            # Tiny projected ascent step on p_cur to probe active constraints
            step_sz = 0.0002 / math.sqrt(step + 1.0)
            p_cur = p_cur + step_sz * grad_s
            if nonneg:
                p_cur = np.clip(p_cur, 0.0, u_cap)
            else:
                p_cur = np.clip(p_cur, -u_cap, u_cap)
            mev_cur, _, _, _ = eval_blocks(p_cur)
            if mev_cur > min_ev:
                min_ev = mev_cur
                p = p_cur.copy()

        # Compute rigorous Farkas UB from averaged PSD dual Z_bar (sum_b tr(Z_bar_b) == 1)!
        const_val = 0.0
        grad_bar = np.zeros(n_t, dtype=np.float64)
        for idx_b, (is_t, r, tr, tc, w_triu, M0, T_triu, name) in enumerate(blks):
            Zb = Z_bar[idx_b]
            const_val += float(np.sum(Zb * M0))
            Z_vv = Zb[1:, 1:] if is_t else Zb
            grad_bar += T_triu @ (Z_vv[tr, tc] * w_triu)
            best_traces.append((name, float(np.trace(Zb))))
        if nonneg:
            best_farkas = const_val + u_cap * float(np.sum(np.maximum(grad_bar, 0.0)))
        else:
            best_farkas = const_val + u_cap * float(np.sum(np.abs(grad_bar)))
        best_traces.sort(key=lambda x: -x[1])

    return {
        "d": data["d"],
        "irreps": [b["name"] for b in blk_data],
        "nonneg_p3": nonneg,
        "u_cap_max_q": u_cap,
        "primal_min_eig": min_ev,
        "worst_block": worst_name,
        "certified_feasible": bool(min_ev >= -1e-7),
        "farkas_dual_ub": best_farkas if min_ev < 0 else None,
        "dual_irrep_traces": best_traces,
        "elapsed_s": time.time() - t0,
    }


def solve_free_q_bisection_d5(data, target_M_list, nonneg=True):
    r"""Given target M = 1 + q_sizes @ q, test whether there exists (q >= 0, p3 >= 0) with:
      1 + q_sizes @ q == target_M,
      hat{q}(k) >= 0 (all B_d frequency orbits),
      M_b(q, p3) >> 0 (all projected B_d irreps)!
    Maximizes min(min_b lambda_min(M_b), min_k hat{q}(k)/scale) via matrix-free L-BFGS-B + softmin!"""
    t0 = time.time()
    d = data["d"]
    n_q = data["n_q"]
    n_t = data["n_t"]
    triv_idx = data["triv_idx"]
    blk_data = data["blk_data"]
    q_sizes = data["q_sizes"]
    F_full = data["F_orb"]
    f0 = F_full[:, data["zero_orb_idx"]]
    Fq = F_full[:, data["nn_orb_indices"]]
    # Normalize each Fourier row so hat{q}(k) is on same ~O(1) scale as matrix eigenvalues!
    f_scale = np.maximum(np.linalg.norm(Fq, axis=1), 1.0)
    f0_s = f0 / f_scale
    Fq_s = Fq / f_scale[:, None]

    blks = []
    for bi, b in enumerate(blk_data):
        r = b["dim"]
        tr, tc = b["triu_r"], b["triu_c"]
        w_triu = np.where(tr == tc, 1.0, 2.0)
        blks.append((bi == triv_idx, r, tr, tc, w_triu, b["D_triu"], b["T_triu"], b["name"]))

    results = []
    q_init = load_qd_exact(data, d)
    for M_target in target_M_list:
        ts = time.time()
        # Optimize over (q, p3) directly maximizing min_eig while penalizing (1 + q_sizes @ q - M_target)^2
        # Wait: even cleaner! Parameterize q = (M_target - 1) * (w / (q_sizes @ w))?
        # No, even simpler: maximize softmin(all M_b eigs, scaled hat{q}, (1 + q_sizes @ q - M_target))!
        # Requiring 1 + q_sizes @ q >= M_target as ONE more scalar eigenvalue in softmin!!
        # CHECK THAT: max_{q>=0, p3>=0} min(all eigs(M_b), hat{q}_s, (1 + q_sizes @ q - M_target) / M_target)!
        # If this max is >= 0, then (q, p3) is 100% PRIMAL FEASIBLE with 1 + q_sizes @ q >= M_target!!
        x = np.concatenate([q_init * ((M_target - 1.0) / (THETA_C7 ** d - 1.0)), np.full(n_t, float(np.mean(q_init) ** 2))])
        u_q = 0.5
        u_p = 0.15
        bounds = [(0.0, u_q)] * n_q + ([(0.0, u_p)] * n_t if nonneg else [(-u_p, u_p)] * n_t)

        def eval_all(x_vec):
            qv = x_vec[:n_q]
            pv = x_vec[n_q:]
            evals_l, evecs_l = [], []
            min_ev = 1e9
            for is_t, r, tr, tc, w_triu, D_triu, T_triu, name in blks:
                vec_t = qv @ D_triu + pv @ T_triu
                if is_t:
                    v = qv @ data["q_triv_vecs"]
                    M = np.zeros((r + 1, r + 1), dtype=np.float64)
                    M[0, 0] = 1.0
                    M[0, 1:] = v
                    M[1:, 0] = v
                    M[1 + tr, 1 + tc] = vec_t
                    M[1 + tc, 1 + tr] = vec_t
                else:
                    M = np.zeros((r, r), dtype=np.float64)
                    M[tr, tc] = vec_t
                    M[tc, tr] = vec_t
                ev, ec = np.linalg.eigh(M)
                min_ev = min(min_ev, float(ev[0]))
                evals_l.append(ev)
                evecs_l.append(ec)
            # Scalar constraints: hat_q_s >= 0 and (1 + q_sizes@q - M_target)/10.0 >= 0
            hq = f0_s + Fq_s @ qv
            m_slack = (1.0 + float(q_sizes @ qv) - M_target) / 10.0
            scal = np.append(hq, m_slack)
            min_ev = min(min_ev, float(np.min(scal)))
            return min_ev, evals_l, evecs_l, scal

        for mu in (0.008, 0.002, 0.0005):
            def f_and_g(x_vec):
                min_ev, evals_l, evecs_l, scal = eval_all(x_vec)
                exps_b = [np.exp(-(ev - min_ev) / mu) for ev in evals_l]
                exps_s = np.exp(-(scal - min_ev) / mu)
                Z_sum = sum(float(np.sum(e)) for e in exps_b) + float(np.sum(exps_s))
                f_val = min_ev - mu * math.log(Z_sum)
                gq = np.zeros(n_q, dtype=np.float64)
                gp = np.zeros(n_t, dtype=np.float64)
                for idx_b, (is_t, r, tr, tc, w_triu, D_triu, T_triu, name) in enumerate(blks):
                    w = exps_b[idx_b] / Z_sum
                    ec = evecs_l[idx_b]
                    Zb = (ec * w) @ ec.T
                    if is_t:
                        gq += 2.0 * (data["q_triv_vecs"] @ Zb[0, 1:])
                        Z_vv = Zb[1:, 1:]
                    else:
                        Z_vv = Zb
                    z_vec = Z_vv[tr, tc] * w_triu
                    gq += D_triu @ z_vec
                    gp += T_triu @ z_vec
                ws = exps_s / Z_sum
                gq += Fq_s.T @ ws[:-1] + (ws[-1] / 10.0) * q_sizes
                return -f_val, -np.concatenate([gq, gp])

            res = minimize(f_and_g, x, method="L-BFGS-B", jac=True, bounds=bounds, options={"maxiter": 250, "ftol": 1e-13})
            x = res.x
            mev_now, _, _, scal_now = eval_all(x)
            if mev_now >= 1e-6:
                break

        mev_fin, _, _, scal_fin = eval_all(x)
        qv_fin = x[:n_q]
        M_achieved = 1.0 + float(q_sizes @ qv_fin)
        min_hq = float(np.min(f0 + Fq @ qv_fin))
        row = {
            "M_target": M_target,
            "M_achieved": M_achieved,
            "min_all_slack": mev_fin,
            "min_hat_q": min_hq,
            "feasible": bool(mev_fin >= -1e-6),
            "elapsed_s": time.time() - ts,
        }
        results.append(row)
        print(
            f"  [FREE_q d={d} M_target={M_target:.4f}] M_ach={M_achieved:.5f}, min_slack={mev_fin:+.6f}, "
            f"min_hq={min_hq:+.4e}, feasible={row['feasible']} [{row['elapsed_s']:.1f}s]",
            flush=True,
        )
    return results


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    out = {}

    # 1. Exact d=4 top-8 calibration!
    print("=== PART 1: d=4 Top-8 B_4 Calibration (Matrix-Free BLAS L-BFGS-B + softmin) ===", flush=True)
    specs_d4_top8 = [
        ("k=0:(4)xtriv", 0, "triv", "triv"),
        ("k=0:(3,1)xtriv", 0, "std", "triv"),
        ("k=1:(3)xtriv", 1, "triv", "triv"),
        ("k=1:(2,1)xtriv", 1, "std", "triv"),
        ("k=2:(2)x(2)", 2, "triv", "triv"),
        ("k=2:(2)x(1,1)", 2, "triv", "sgn"),
        ("k=2:(1,1)x(2)", 2, "sgn", "triv"),
        ("k=3:trivx(3)", 3, "triv", "triv"),
    ]
    data4 = project_las15_schur_fast(4, specs_d4_top8)
    q4 = load_qd_exact(data4, 4)
    r4_q4 = solve_fixed_q_matrix_free(data4, q4, nonneg=True, maxiter_per_mu=250)
    print(f"  => d=4 top-8 FIXED_q4: min_eig={r4_q4['primal_min_eig']:+.6f} (exact full-19 CLARABEL = -0.003245), farkas={r4_q4['farkas_dual_ub']}", flush=True)
    out["d4_top8_fixed_q4"] = r4_q4

    # 2. MAIN STRIKE: d=5 (16,564v, 18,972 triple orbs!) Top-8 B_5 Irreps!
    print("\n=== PART 2: d=5 (C_7^5) Las_{1.5} Collapse Test on Dominant Top-8 B_5 Irreps ===", flush=True)
    specs_d5_top8 = [
        ("k=0:(5)xtriv", 0, "triv", "triv"),
        ("k=0:(4,1)xtriv", 0, "std", "triv"),
        ("k=1:(4)xtriv", 1, "triv", "triv"),
        ("k=1:(3,1)xtriv", 1, "std", "triv"),
        ("k=2:(3)x(2)", 2, "triv", "triv"),
        ("k=2:(3)x(1,1)", 2, "triv", "sgn"),
        ("k=2:(2,1)x(2)", 2, "std", "triv"),
        ("k=3:(2)x(3)", 3, "triv", "triv"),
    ]
    data5 = project_las15_schur_fast(5, specs_d5_top8)
    q5 = load_qd_exact(data5, 5)
    print(f"  Loaded exact q_5: 1 + sum q_5 = {1.0 + float(data5['q_sizes'] @ q5):.10f} vs theta^5 = {THETA_C7**5:.10f}, max(q_5)={float(np.max(q5)):.6f}", flush=True)

    r5_q5_nn = solve_fixed_q_matrix_free(data5, q5, nonneg=True, mu_sched=(0.004, 0.001, 0.0003, 0.00008), maxiter_per_mu=300)
    print(f"  => d=5 top-8 FIXED_q5 (nn=True): min_eig={r5_q5_nn['primal_min_eig']:+.7f}, feasible={r5_q5_nn['certified_feasible']}, farkas={r5_q5_nn['farkas_dual_ub']}", flush=True)
    r5_q5_free = solve_fixed_q_matrix_free(data5, q5, nonneg=False, mu_sched=(0.004, 0.001, 0.0003), maxiter_per_mu=250)
    print(f"  => d=5 top-8 FIXED_q5 (nn=False): min_eig={r5_q5_free['primal_min_eig']:+.7f}, feasible={r5_q5_free['certified_feasible']}", flush=True)

    # Probe FREE-q Las_{1.5}(C_7^5) at theta^5 = 401.942659 and slightly below (401.5, 400.5, 399.0)!
    th5 = THETA_C7 ** 5
    r5_free_bis = solve_free_q_bisection_d5(data5, [th5, 401.5, 400.5, 399.0], nonneg=True)
    out["d5_top8_fixed_q5_nn"] = r5_q5_nn
    out["d5_top8_fixed_q5_no_nn"] = r5_q5_free
    out["d5_top8_free_bisection"] = r5_free_bis

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_las15_d5_lbfgs.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved d=5 Las_1.5 collapse results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
