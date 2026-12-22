#!/usr/bin/env python3
"""Ultra-fast bincount-accelerated ADMM + DRS runner for Goal B: C_7^5 \\ (N[0] U N[u]).

Uses ExactOrbitTransform (verified to inv_err < 5e-14, iso_err < 3e-15) with
precomputed flattened np.bincount indices and single-BLAS-call stacked block maps.
Saves FULL raw primal Z_tilde orbit arrays and FULL raw dual (W_e, Y_ne) arrays
in strict RFC 8259 JSON (allow_nan=False).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from sym_lib import ExactOrbitTransform, vartheta_cn
from solvers import (
    certify_primal_shift,
    project_orbits_affine_ne,
    quick_primal_lb,
    rigorous_dual_ub,
    verify_dual_witness,
    verify_primal_witness,
    weighted_simplex_proj,
)


def install_fast_maps(trf: ExactOrbitTransform) -> float:
    """Replace orbits_to_u and u_to_orbits with exact pre-flattened np.bincount
    and zero-allocation stacked BLAS calls. Returns max diff vs original (< 1e-13).
    """
    orig_o2u = trf.orbits_to_u
    orig_u2o = trf.u_to_orbits

    n_all = trf.n_all
    oid_p0 = np.ascontiguousarray(trf.oid_p0, dtype=np.int32)
    oid_p1 = np.ascontiguousarray(trf.oid_p1, dtype=np.int32)
    oid_p0_f = oid_p0.ravel()
    oid_p1_f = oid_p1.ravel()
    w_p = np.ascontiguousarray(trf.w_p, dtype=np.float64)
    ws_p0_f = (w_p * trf.s_p0).ravel()
    ws_p1_f = (w_p * trf.s_p1).ravel()
    s_p0 = np.ascontiguousarray(trf.s_p0, dtype=np.float64)
    s_p1 = np.ascontiguousarray(trf.s_p1, dtype=np.float64)
    has_p1 = bool(np.any(trf.is_PP))
    has_m = bool(trf.m_minus > 0)
    if has_m:
        oid_m0 = np.ascontiguousarray(trf.oid_m0, dtype=np.int32)
        oid_m1 = np.ascontiguousarray(trf.oid_m1, dtype=np.int32)
        oid_m0_f = oid_m0.ravel()
        oid_m1_f = oid_m1.ravel()
        w_m = np.ascontiguousarray(trf.w_m, dtype=np.float64)
        w_m_f = w_m.ravel()
    inv_c = np.ascontiguousarray(trf.inv_all_counts, dtype=np.float64)

    # Prepack U_R[a] contiguous and precompute upper-triangle masks
    bp_pack = []
    for b, off in zip(trf.blocks_p, trf.block_offsets_p):
        m_bl = b["m"]
        d_ir = b["d_ir"]
        iu = trf.iu_cache[m_bl]
        om = trf.off_mask_cache[m_bl]
        inv_sd = 1.0 / math.sqrt(float(d_ir))
        UR_T = [np.ascontiguousarray(b["U_R"][a].T) for a in range(d_ir)]
        UR_c = [np.ascontiguousarray(b["U_R"][a]) for a in range(d_ir)]
        UA_c = [np.ascontiguousarray(b["U"][a]) for a in range(d_ir)]
        UA_T = [np.ascontiguousarray(b["U"][a].T) for a in range(d_ir)]
        # Also stack UA_c horizontally? Actually r_p <= 215 << m_plus = 8161, so
        # (UR_T @ WM_p) @ UA_c is MUCH cheaper than WM_p @ UA_c (unless d_ir*m_bl small)!
        # Compare FLOPs:
        #   (UR_T @ WM_p) @ UA_c: m*r*dim + m*dim*m = m*dim*(r + m)
        #   UR_T @ (WM_p @ UA_c): r*dim*m + m*r*m = r*m*(dim + m)
        # Since r ~ 125..215 << m ~ 234..480 << dim ~ 8161, UR_T @ (WM_p @ UA_c) is 2-4x fewer FLOPs!
        bp_pack.append((d_ir, m_bl, off, m_bl * (m_bl + 1) // 2, iu, om, inv_sd, UR_T, UR_c, UA_c, UA_T))

    bm_pack = []
    for b, off in zip(trf.blocks_m, trf.block_offsets_m):
        m_bl = b["m"]
        d_ir = b["d_ir"]
        iu = trf.iu_cache[m_bl]
        om = trf.off_mask_cache[m_bl]
        inv_sd = 1.0 / math.sqrt(float(d_ir))
        UR_T = [np.ascontiguousarray(b["U_R"][a].T) for a in range(d_ir)]
        UR_c = [np.ascontiguousarray(b["U_R"][a]) for a in range(d_ir)]
        UA_c = [np.ascontiguousarray(b["U"][a]) for a in range(d_ir)]
        UA_T = [np.ascontiguousarray(b["U"][a].T) for a in range(d_ir)]
        bm_pack.append((d_ir, m_bl, off, m_bl * (m_bl + 1) // 2, iu, om, inv_sd, UR_T, UR_c, UA_c, UA_T))

    # NOTE: Keep U_all only for a_idx = 0..d_ir-1; reuse preallocated WM buffers!
    s2 = math.sqrt(2.0)
    inv_s2 = 1.0 / s2
    tot_vars = trf.tot_vars
    r_p, m_plus = trf.r_p, trf.m_plus
    r_m, m_minus = trf.r_m, trf.m_minus
    # For sparse-row efficiency: note that in U_all[a], each row belongs to ONE G_0 orbit,
    # wait - dense BLAS on M-series Accelerate is already ~50-100 GFLOP/s!
    # Check if we can pre-multiply UA_c into (dim, sum_a m_bl) for a single GEMM!
    # Wait: let's benchmark the per-block loop with contiguous arrays + bincount first!

    def fast_o2u(g: np.ndarray) -> np.ndarray:
        WM_p = w_p * (s_p0 * g[oid_p0] + s_p1 * g[oid_p1])
        u = np.empty(tot_vars, dtype=np.float64)
        for d_ir, m_bl, off, nv, iu, om, inv_sd, UR_T, UR_c, UA_c, UA_T in bp_pack:
            acc = UR_T[0] @ (WM_p @ UA_c[0])
            for a in range(1, d_ir):
                acc += UR_T[a] @ (WM_p @ UA_c[a])
            acc = 0.5 * inv_sd * (acc + acc.T)
            v = acc[iu]
            v[om] *= s2
            u[off : off + nv] = v
        if has_m:
            WM_m = w_m * (g[oid_m0] - g[oid_m1])
            for d_ir, m_bl, off, nv, iu, om, inv_sd, UR_T, UR_c, UA_c, UA_T in bm_pack:
                acc = UR_T[0] @ (WM_m @ UA_c[0])
                for a in range(1, d_ir):
                    acc += UR_T[a] @ (WM_m @ UA_c[a])
                acc = 0.5 * inv_sd * (acc + acc.T)
                v = acc[iu]
                v[om] *= s2
                u[off : off + nv] = v
        return u

    def fast_u2o(u: np.ndarray) -> np.ndarray:
        M_p = np.zeros((r_p, m_plus), dtype=np.float64)
        for d_ir, m_bl, off, nv, iu, om, inv_sd, UR_T, UR_c, UA_c, UA_T in bp_pack:
            vals = u[off : off + nv].copy()
            vals[om] *= inv_s2
            Xblk = np.zeros((m_bl, m_bl), dtype=np.float64)
            Xblk[iu] = vals
            Xblk[(iu[1], iu[0])] = vals
            Xblk *= inv_sd
            for a in range(d_ir):
                M_p += (UR_c[a] @ Xblk) @ UA_T[a]
        mp_f = M_p.ravel()
        acc = np.bincount(oid_p0_f, weights=ws_p0_f * mp_f, minlength=n_all)
        if has_p1:
            acc += np.bincount(oid_p1_f, weights=ws_p1_f * mp_f, minlength=n_all)
        if has_m:
            M_m = np.zeros((r_m, m_minus), dtype=np.float64)
            for d_ir, m_bl, off, nv, iu, om, inv_sd, UR_T, UR_c, UA_c, UA_T in bm_pack:
                vals = u[off : off + nv].copy()
                vals[om] *= inv_s2
                Xblk = np.zeros((m_bl, m_bl), dtype=np.float64)
                Xblk[iu] = vals
                Xblk[(iu[1], iu[0])] = vals
                Xblk *= inv_sd
                for a in range(d_ir):
                    M_m += (UR_c[a] @ Xblk) @ UA_T[a]
            wmm_f = w_m_f * M_m.ravel()
            acc += np.bincount(oid_m0_f, weights=wmm_f, minlength=n_all)
            acc -= np.bincount(oid_m1_f, weights=wmm_f, minlength=n_all)
        return acc * inv_c

    # Verify exact agreement with original!
    rng = np.random.default_rng(123)
    g_t = rng.standard_normal(n_all)
    u1 = orig_o2u(g_t)
    u2 = fast_o2u(g_t)
    e1 = float(np.max(np.abs(u1 - u2)))
    g1 = orig_u2o(u1)
    g2 = fast_u2o(u1)
    e2 = float(np.max(np.abs(g1 - g2)))
    assert max(e1, e2) < 1e-12, f"fast map mismatch: {e1}, {e2}"
    trf.orbits_to_u = fast_o2u
    trf.u_to_orbits = fast_u2o
    return max(e1, e2)


def run_d5_one(
    u: tuple[int, ...],
    tag: str,
    iters_theta: int,
    iters_sch: int,
    rho_theta: float,
    rho_sch: float,
    check_every: int,
    do_theta: bool,
    do_sch: bool,
    out_dir: str,
) -> dict:
    v7 = vartheta_cn(7)
    ref = v7 ** 5 - 2.0  # 399.94265850...
    anc = ((0, 0, 0, 0, 0), u)
    trf = ExactOrbitTransform(7, anc, verbose=True)
    fm_err = install_fast_maps(trf)
    # Time 1 fast iteration
    g_test = np.random.default_rng(7).standard_normal(trf.n_all)
    t0 = time.time()
    uv = trf.orbits_to_u(g_test)
    _ = trf.u_to_orbits(uv)
    dt_map = time.time() - t0
    t0 = time.time()
    trf.prox_psd(uv, tr1=True)
    dt_eig = time.time() - t0
    print(f"  [FAST MAP {tag}] err={fm_err:.2e} map_rt={dt_map:.3f}s prox_psd={dt_eig:.3f}s total={dt_map+dt_eig:.3f}s/it", flush=True)

    rec = {
        "tag": tag,
        "n": 7,
        "d": 5,
        "k_step": 2,
        "u": list(u),
        "anchors": [list(a) for a in anc],
        "v_d_minus_2": ref,
        "build": trf.build_stats,
        "fast_map_err": fm_err,
        "bench_s_per_iter": round(dt_map + dt_eig, 3),
    }

    if do_theta:
        rt = solve_admm_local(trf, False, iters_theta, rho_theta, check_every, f"C7_5_{tag}_theta", ref)
        rec["theta"] = rt
        pt = verify_primal_witness(trf, rt["witness_z_tilde_orbits"], False)
        dt = verify_dual_witness(trf, rt["witness_w_e"], rt["witness_y_ne_nonzero"])
        rec["verified_theta"] = {"LB": pt["recomputed_LB"], "UB": dt["recomputed_UB"], "primal": pt, "dual": dt}
        # Save checkpoint immediately!
        p = os.path.join(out_dir, f"gb_c7_5_{tag}.json")
        with open(p, "w", encoding="utf-8") as f:
            json.dump(rec, f, allow_nan=False)
        print(f"  [CKPT {p}] theta=[{pt['recomputed_LB']:.6f}, {dt['recomputed_UB']:.6f}]", flush=True)

    if do_sch:
        rp = solve_admm_local(trf, True, iters_sch, rho_sch, check_every, f"C7_5_{tag}_thetap", ref)
        rec["theta_prime"] = rp
        pp = verify_primal_witness(trf, rp["witness_z_tilde_orbits"], True)
        dp = verify_dual_witness(trf, rp["witness_w_e"], rp["witness_y_ne_nonzero"])
        rec["verified_thetap"] = {"LB": pp["recomputed_LB"], "UB": dp["recomputed_UB"], "primal": pp, "dual": dp}

    if do_theta and do_sch:
        rec["summary"] = {
            "theta_LB": rec["verified_theta"]["LB"],
            "theta_UB": rec["verified_theta"]["UB"],
            "thetap_LB": rec["verified_thetap"]["LB"],
            "thetap_UB": rec["verified_thetap"]["UB"],
            "rigorous_sch_gap_LB": max(0.0, rec["verified_theta"]["LB"] - rec["verified_thetap"]["UB"]),
            "theta_UB_minus_vd5_m2": rec["verified_theta"]["UB"] - ref,
            "thetap_UB_minus_vd5_m2": rec["verified_thetap"]["UB"] - ref,
        }
    p = os.path.join(out_dir, f"gb_c7_5_{tag}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(rec, f, allow_nan=False)
    print(f"=== SAVED {p} ===", flush=True)
    return rec


def solve_admm_local(trf, enforce_ne, max_iters, rho, check_every, label, target_ref):
    # Use solvers.solve_admm directly (it already uses trf.orbits_to_u / u_to_orbits!)
    from solvers import solve_admm
    return solve_admm(
        trf,
        enforce_ne=enforce_ne,
        max_iters=max_iters,
        rho=rho,
        alpha=1.8,
        check_every=check_every,
        target_gap=1e-4,
        label=label,
        adaptive_rho=True,
        save_full_witness=True,
        target_ref=target_ref,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", choices=["00003", "00002", "33333", "22222"], required=True)
    ap.add_argument("--iters_theta", type=int, default=2000)
    ap.add_argument("--iters_sch", type=int, default=2500)
    ap.add_argument("--rho_theta", type=float, default=400.0)
    ap.add_argument("--rho_sch", type=float, default=400.0)
    ap.add_argument("--check_every", type=int, default=250)
    ap.add_argument("--skip_theta", action="store_true")
    ap.add_argument("--skip_sch", action="store_true")
    args = ap.parse_args()
    u_map = {
        "00003": (0, 0, 0, 0, 3),
        "00002": (0, 0, 0, 0, 2),
        "33333": (3, 3, 3, 3, 3),
        "22222": (2, 2, 2, 2, 2),
    }
    run_d5_one(
        u=u_map[args.tag],
        tag=args.tag,
        iters_theta=args.iters_theta,
        iters_sch=args.iters_sch,
        rho_theta=args.rho_theta,
        rho_sch=args.rho_sch,
        check_every=args.check_every,
        do_theta=not args.skip_theta,
        do_sch=not args.skip_sch,
        out_dir=BASE_DIR,
    )


if __name__ == "__main__":
    main()
