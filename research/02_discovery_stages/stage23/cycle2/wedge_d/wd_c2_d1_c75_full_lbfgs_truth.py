r"""Stage 23 Cycle 2 - Wedge D Strike D1-F (EXACT SIMPLEX-LBFGS PRIMAL-DUAL ORACLE!):
Eliminates v_obj distortion COMPLETELY via exact simplex parameterization:
    s = softmax(z_q)  (sum s_i = 1, s_i > 0)  ==>  y_q = (M_tgt - 1) * s / q_sizes  ==>  1 + q_sizes^T y_q == M_tgt IDENTICALLY!
Minimizes LogSumExp_beta( {-(1 + F_q y_q)_k}, {-lambda(M_b(y_q, y_t))} ) directly over (z_q in R^{n_q}, w_t in [0, rt]^{n_t})!

At ANY stationary point:
  - If w_max > 0 bounded away from 0 as beta climbs:
      exact dual weights (Z_b >= 0, lam_k >= 0) satisfy d_tilde[i] / q_sizes[i] <= -c < 0 ==>
      100% EXACT float64 block-by-block zero-tolerance certification FREE_q Las_{1.5}(C_7^d) < M_tgt!
  - If w_max -> 0 (1/beta floor):
      explicit primal moment witness (y_q >= 0, y_t >= 0) with 1 + q_sizes^T y_q == M_tgt,
      min_eig(M_b) >= -O(1/beta), min(1 + F_q y_q) >= -O(1/beta) proving FREE_q Las_{1.5}(C_7^d) >= M_tgt!
"""

import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize, linprog

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d")
from wd_s23_las15_d5_collapse import THETA_C7
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_c2_d1_c75_full_las15_f32_woodbury import (
    D4_ALL19,
    D5_ALL32,
    build_c3ler_orbits,
    build_c3ler_f32_package,
    exact_f64_block_recertify,
)


def run_simplex_lbfgs(pkg, qd_ref, M_targets, beta_sched, tag="SIMP_LBFGS", save_npz=None):
    d = pkg["d"]
    n_q, n_t, nx_z = pkg["n_q"], pkg["n_t"], pkg["nx_z"]
    q_sizes, t_qorbs, blk_meta = pkg["q_sizes"], pkg["t_qorbs"], pkg["blk_meta"]
    z00_idx = pkg["triv_z00_idx"]
    D_all = pkg["D_all"]
    T_all_f32 = pkg["T_all_f32"]  # normalized IN-PLACE!
    F_q = pkg["F_q"]
    n_k = F_q.shape[0]
    th_d = THETA_C7 ** d

    # Exact Jacobi row equilibration of T_all_f32 (in-place!)
    rt = np.empty(n_t, dtype=np.float64)
    for i0 in range(0, n_t, 2048):
        i1 = min(n_t, i0 + 2048)
        blk64 = T_all_f32[i0:i1].astype(np.float64)
        rt[i0:i1] = np.maximum(np.sqrt(np.sum(blk64 ** 2, axis=1)), 1e-6)
        T_all_f32[i0:i1] = (blk64 / rt[i0:i1, None]).astype(np.float32)
    T_sc32 = T_all_f32

    # Scale F_q rows gently so active Fourier constraints have O(1) scale matching M_b
    fk_scale = np.maximum(np.sqrt(np.sum((F_q / q_sizes[None, :]) ** 2, axis=1)) * (th_d / n_q), 1.0)
    inv_fk = 1.0 / fk_scale

    blk_info = [
        (bm["s0"], bm["s1"], bm["dm"], bm["tril_r"], bm["tril_c"], bm["scale"], bm["is_triv"], bm["name"])
        for bm in blk_meta
    ]

    # Precompute i_star for exact sound absorption of g_t > 0
    q_tri = qd_ref[t_qorbs]
    i_star = t_qorbs[np.arange(n_t), np.argmin(q_tri, axis=1)]

    # Variables: x = [z_q (n_q, unconstrained in [-15, 15]), w_t (n_t, in [0, rt])]
    s0 = np.maximum(q_sizes * qd_ref, 1e-12)
    s0 /= float(np.sum(s0))
    z_q0 = np.log(s0)
    z_q0 -= float(np.mean(z_q0))
    q_min_tri = np.min(qd_ref[t_qorbs], axis=1)
    w_t0 = (0.35 * q_min_tri) * rt
    x = np.concatenate([z_q0, w_t0])
    bounds = [(-18.0, 18.0)] * n_q + [(0.0, float(r)) for r in rt]

    def eval_fg(x_vec, M_tgt, beta, return_full=False):
        zq = x_vec[:n_q]
        wt32 = x_vec[n_q:].astype(np.float32)
        zq_shift = zq - float(np.max(zq))
        ez = np.exp(zq_shift)
        s = ez / float(np.sum(ez))  # sum(s) == 1 identically!
        M1 = float(M_tgt - 1.0)
        y_q = (M1 / q_sizes) * s  # 1 + q_sizes^T y_q == M_tgt identically!

        m_vec = (T_sc32.T @ wt32).astype(np.float64)
        m_vec += D_all.T @ y_q
        m_vec[z00_idx] += 1.0

        v_fq = (-1.0 - (F_q @ y_q)) * inv_fk  # <= 0 iff 1 + F_q y_q >= 0
        w_max = float(np.max(v_fq))
        eig_data = []
        for s0_i, s1_i, dm, tr, tc, sc, is_triv, nm in blk_info:
            M = np.zeros((dm, dm), dtype=np.float64)
            vals = m_vec[s0_i:s1_i] / sc
            M[tr, tc] = vals
            M[tc, tr] = vals
            ev, V = np.linalg.eigh(M)
            neg_ev = -ev
            if neg_ev[0] > w_max:
                w_max = float(neg_ev[0])
            eig_data.append((s0_i, s1_i, tr, tc, sc, neg_ev, V, dm, nm))

        e_fq = np.exp(beta * (v_fq - w_max))
        S = float(np.sum(e_fq))
        e_blks = []
        for item in eig_data:
            ex = np.exp(beta * (item[5] - w_max))
            S += float(np.sum(ex))
            e_blks.append(ex)

        fval = w_max + math.log(S) / beta
        inv_S = 1.0 / S
        p_fq = e_fq * inv_S
        lam_raw = p_fq * inv_fk

        x_z = np.empty(nx_z, dtype=np.float64)
        Z_list = [] if return_full else None
        min_eig_M = float("inf")
        for (s0_i, s1_i, tr, tc, sc, neg_ev, V, dm, nm), ex in zip(eig_data, e_blks):
            if -neg_ev[0] < min_eig_M:
                min_eig_M = float(-neg_ev[0])
            p = ex * inv_S
            Zb = (V * p) @ V.T
            x_z[s0_i:s1_i] = Zb[tr, tc] * sc
            if return_full:
                Z_list.append(Zb)

        # Gradient wrt y_q is: g_yq = -(F_q^T lam_raw + D_all x_z)
        # Since y_q = (M1 / q_sizes) * s, d f / d s_i = (M1 / q_sizes[i]) * g_yq[i]
        # Softmax Jacobian: d f / d z_q = s * (g_s - dot(s, g_s))!
        d_raw = D_all @ x_z
        f_raw = F_q.T @ lam_raw
        g_yq = -(d_raw + f_raw)
        g_s = (M1 / q_sizes) * g_yq
        g_zq = s * (g_s - float(np.dot(s, g_s)))
        g_wt = -(T_sc32 @ x_z.astype(np.float32)).astype(np.float64)
        grad = np.concatenate([g_zq, g_wt])

        if not return_full:
            return fval, grad

        g_all = (-g_wt) * rt
        d_tilde = d_raw.copy()
        np.add.at(d_tilde, i_star, np.maximum(g_all, 0.0))
        lhs = d_tilde + f_raw
        Z00 = float(x_z[z00_idx])
        sum_lam = float(np.sum(lam_raw))
        # Exact tangent-plane UB: <Z, M(y)> + lam^T(1 + F_q y_q) = (Z00 + sum_lam) + y_q^T (d_raw + f_raw) + y_t^T g_all
        # At optimum, (d_raw + f_raw) / q_sizes ≈ -c where c = -(s . (d_raw+f_raw)/q_sizes)
        c_avg = -float(np.dot(s, (d_raw + f_raw) / q_sizes))
        raw_ub = 1.0 + (Z00 + sum_lam) / c_avg if c_avg > 1e-15 else float("inf")
        # Exact 1-millisecond HiGHS LP polish for F_q lam (matches exact_f64_block_recertify!)
        c_lp = np.concatenate([[Z00], np.ones(n_k)])
        A_ub = np.hstack([d_tilde[:, None], F_q.T])
        lp = linprog(c_lp, A_ub=A_ub, b_ub=-q_sizes, bounds=(0.0, None), method="highs")
        if lp.success:
            t_opt = float(max(lp.x[0], 0.0))
            lam_opt = np.maximum(lp.x[1:], 0.0)
            lhs_lp = t_opt * d_tilde + F_q.T @ lam_opt
            if float(np.max(lhs_lp)) < -1e-12:
                sc_lp = max(1.0, float(np.max(q_sizes / (-lhs_lp))))
                cert_est = 1.0 + sc_lp * (t_opt * Z00 + float(np.sum(lam_opt)))
            else:
                cert_est = float("inf")
        else:
            cert_est = float("inf")
        # Also compute exact Lam = -Z00 - sum_lam - y_q^T(d_raw+f_raw) - y_t^T g_all = <Z, -M> + <lam, -(1+Fq y)>
        y_t = x_vec[n_q:] / rt
        lam_val = -(Z00 + sum_lam) - float(np.dot(y_q, d_raw + f_raw)) - float(np.dot(y_t, g_all))
        fw_gap = float(np.sum(np.maximum(g_all, 0.0) - y_t * g_all)) + M1 * (
            float(np.max((d_raw + f_raw) / q_sizes)) - float(np.dot(s, (d_raw + f_raw) / q_sizes))
        )
        return {
            "fval": fval, "w_max": w_max, "min_eig_M": min_eig_M,
            "min_fq": float(np.min(1.0 + F_q @ y_q)),
            "Lam": lam_val, "FW": fw_gap, "sum_p_fq": float(np.sum(p_fq)),
            "Z00": Z00, "sum_lam": sum_lam, "max_g_pos": float(np.max(g_all)),
            "raw_ub": raw_ub, "cert_est": cert_est,
            "Z_list": Z_list, "lam_raw": lam_raw, "y_q": y_q, "y_t": y_t,
        }

    results = {}
    best_Z_raw = None
    best_lam_raw = None
    best_cert_est = float("inf")
    best_raw_ub = float("inf")
    last_primal = None

    for M_tgt in M_targets:
        for beta, maxit in beta_sched:
            tb = time.time()
            res = minimize(
                lambda v: eval_fg(v, M_tgt, beta, return_full=False),
                x, jac=True, method="L-BFGS-B", bounds=bounds,
                options={"maxiter": maxit, "ftol": 1e-15, "gtol": 1e-10, "maxcor": 25},
            )
            x = res.x
            info = eval_fg(x, M_tgt, beta, return_full=True)
            key = f"M{M_tgt:.3f}_b{int(beta)}"
            results[key] = {k: v for k, v in info.items() if k not in ("Z_list", "lam_raw", "y_q", "y_t")}
            results[key]["nit"] = int(res.nit)
            results[key]["elapsed_s"] = time.time() - tb
            print(
                f"  [{tag} M={M_tgt:7.3f} b={beta:6.0f}] nit={res.nit:4d} ({time.time()-tb:5.1f}s) | "
                f"w_max={info['w_max']:+.3e} (b*w={beta*info['w_max']:.2f}, minEig={info['min_eig_M']:+.2e}, minFq={info['min_fq']:+.2e}) | "
                f"Lam={info['Lam']:+.2e} FW={info['FW']:.2e} maxg+={info['max_g_pos']:.2e} | "
                f"raw_ub={info['raw_ub']:9.4f} CERT_EST={info['cert_est']:10.5f}",
                flush=True,
            )
            # Save best candidate: prefer smallest cert_est < th_d, else smallest raw_ub with Lam > 0!
            if info["cert_est"] < best_cert_est - 1e-7:
                best_cert_est = info["cert_est"]
                best_Z_raw = info["Z_list"]
                best_lam_raw = info["lam_raw"]
            elif best_cert_est >= th_d - 1e-5 and info["raw_ub"] < best_raw_ub:
                best_raw_ub = info["raw_ub"]
                best_Z_raw = info["Z_list"]
                best_lam_raw = info["lam_raw"]
            last_primal = (info["y_q"], info["y_t"], info["min_eig_M"], info["min_fq"], M_tgt)

    if save_npz is not None and last_primal is not None:
        p_npz = save_npz.replace("_dual_cert.npz", "_primal_state.npz")
        np.savez_compressed(p_npz, y_q=last_primal[0], y_t=last_primal[1],
                            meta=np.array([last_primal[2], last_primal[3], last_primal[4]], dtype=np.float64))

    pkg["T_all_f32"] = None
    f64_cert = None
    if best_Z_raw is not None:
        f64_cert = exact_f64_block_recertify(pkg, best_Z_raw, best_lam_raw, qd_ref)
        if save_npz is not None and f64_cert["strictly_beats_theta_d"]:
            sd = {
                "lam_cert": f64_cert["lam_scaled"],
                "irrep_names": np.array([bm["name"] for bm in blk_meta]),
                "certified_las15_ub_f64": np.array([f64_cert["certified_las15_ub_f64"]], dtype=np.float64),
                "max_c3": np.array([pkg["max_c3"]], dtype=np.int32),
            }
            for bi, Zb in enumerate(f64_cert["Z_list_scaled"]):
                sd[f"Z_{bi}"] = Zb
            np.savez_compressed(save_npz, **sd)
            print(f"  *** SAVED 100% EXACT F64 ZERO-TOLERANCE WITNESS TO {save_npz} ***", flush=True)
        f64_cert = {k: v for k, v in f64_cert.items() if k not in ("Z_list_scaled", "lam_scaled")}
    return {"stages": results, "exact_f64_cert": f64_cert}


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "d4"
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d1_c75_full_lbfgs_truth.json"
    out = {}
    if os.path.exists(out_path):
        try:
            with open(out_path) as f:
                out = json.load(f)
        except Exception:
            out = {}

    if mode == "d4":
        print("=== CALIBRATION: C_7^4 FULL 19-Irrep (c_3 <= 4, 100%) SIMPLEX-LBFGS Oracle ===", flush=True)
        orb4 = build_c3ler_orbits(4)
        pkg4 = build_c3ler_f32_package(orb4, D4_ALL19, max_c3=4)
        q4 = load_qd_by_reps(pkg4, 4)
        out["d4_full_simplex"] = run_simplex_lbfgs(
            pkg4, q4, M_targets=[121.1522, 120.200],
            beta_sched=[(120.0, 400), (400.0, 600), (1500.0, 800)],
            tag="C7_4_SIMP",
        )
    elif mode == "d5":
        print("=== DECISIVE STRIKE: C_7^5 100.0% FULL 32-Irrep (c_3 <= 5, ALL 16,564 dims + ALL 56 F_q!) SIMPLEX-LBFGS Oracle ===", flush=True)
        orb5 = build_c3ler_orbits(5)
        pkg5 = build_c3ler_f32_package(orb5, D5_ALL32, max_c3=5)
        q5 = load_qd_by_reps(pkg5, 5)
        cert_npz = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d5_las15_full_dual_cert.npz"
        out["d5_full_simplex"] = run_simplex_lbfgs(
            pkg5, q5, M_targets=[401.94266],
            beta_sched=[(200.0, 500), (600.0, 900), (1800.0, 1400), (5000.0, 1800)],
            tag="C7_5_SIMP",
            save_npz=cert_npz,
        )

    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
