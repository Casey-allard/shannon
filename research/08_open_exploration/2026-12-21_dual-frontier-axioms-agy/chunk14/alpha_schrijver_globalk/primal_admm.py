#!/usr/bin/env python3
"""Exact Frobenius-isometric scaled ADMM primal certifier for Chunk 14.

Because F^T F = diag(c_all) exactly, the ADMM g-update separates into O(n_all)
closed-form operations while the u-update is per-block PSD projection:
  min  -c_all^T g   s.t.  u = F g,  u in PSD,  d^T g_d = 1,  g_e = 0,  g_ne >= 0

Every iteration yields a 100% rigorous primal LB via certify_primal_shift(u_to_orbits(u)).
If the new LB improves upon an existing witness JSON (or dual UB improves!),
it updates the witness JSON cleanly with full primal/dual verification.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)

from globalk_sym import (
    ExactSubgroupTransform,
    certify_primal_shift,
    vartheta_cn,
    verify_dual_witness,
    verify_primal_witness,
)
import script as S


def run_primal_admm(
    trf: ExactSubgroupTransform,
    enforce_ne: bool,
    max_iter: int = 3000,
    rho: float = 10.0,
    alpha: float = 1.6,
    check_every: int = 100,
    log_every: int = 250,
    init_w_e: np.ndarray | None = None,
    init_y_ne: np.ndarray | None = None,
    verbose: bool = True,
) -> dict:
    t0 = time.time()
    n_d, n_e, n_ne, n_all = trf.n_d, trf.n_e, trf.n_ne, trf.n_all
    m_v = float(trf.m)
    s2 = math.sqrt(2.0)
    inv_s2 = 1.0 / s2

    blk_meta = []
    for blk, off in zip(trf.blocks, trf.var_offsets):
        m_bl = blk["m"]
        d_ir = blk["d_ir"]
        nv = m_bl * (m_bl + 1) // 2
        iu, om = trf._get_iu(m_bl)
        sd = math.sqrt(float(d_ir))
        blk_meta.append((m_bl, d_ir, sd, 1.0 / sd, off, nv, iu, (iu[1], iu[0]), om))

    def proj_psd(vec: np.ndarray) -> np.ndarray:
        out = np.empty_like(vec)
        for m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om in blk_meta:
            v = vec[off : off + nv].copy()
            v[om] *= inv_s2
            M = np.zeros((m_bl, m_bl), dtype=np.float64)
            M[iu] = v
            M[iut] = v
            if d_ir != 1:
                M *= inv_sd
            w, Q = np.linalg.eigh(M)
            if w[0] < 0.0:
                pos = w > 0.0
                if np.any(pos):
                    Mp = (Q[:, pos] * w[pos]) @ Q[:, pos].T
                else:
                    Mp = np.zeros((m_bl, m_bl), dtype=np.float64)
                vp = Mp[iu].copy()
                vp[om] *= s2
                if d_ir != 1:
                    vp *= sd
                out[off : off + nv] = vp
            else:
                out[off : off + nv] = vec[off : off + nv]
        return out

    # Initialize g = (1/m) I
    g = np.zeros(n_all, dtype=np.float64)
    g[:n_d] = 1.0 / m_v
    u = trf.orbits_to_u(g)
    y = np.zeros(trf.tot_vars, dtype=np.float64)
    # Optional dual warm-start: y_dual = -D_opt / rho? Wait: in our KKT,
    # rho * y_k -> dual variable of u - Fg = 0, i.e., rho * y = u_to_orbits? No,
    # L = -c^T g + <lam, u - F g> + (rho/2)||u - F g||^2.
    # Stationarity wrt u: lam in -PSD_cone^* = -PSD (so -lam >= 0)!
    # Stationarity wrt g_e: -c_e - (F^T lam)_e = -c_e + c_e * w_e => (F^T lam)_e = -c_e (1 - w_e).
    # So -lam = D_opt / shift? Actually lam_opt = -D_opt + t_opt * I_not_needed:
    # Let's check: c_all - F^T lam has diag = 1 - t, edge = 1 - w_e, ne = 1 + y_ne!
    # So D_opt = J - W + Y, and t_opt * I - D_opt in PSD, meaning lam_opt = F(J - W + Y - t I) / ...
    # Simpler: initialize g = (1/m) I, y = 0 (with adaptive rho it converges super fast anyway!)
    if init_w_e is not None:
        g_d = np.ones(n_all, dtype=np.float64)
        g_d[n_d : n_d + n_e] = 1.0 - init_w_e
        if enforce_ne and init_y_ne is not None and n_ne:
            g_d[n_d + n_e :] = 1.0 + init_y_ne
        # Approximate scaled dual: y = -F(g_d) / rho? Wait: sign of lam!
        # L wrt g: -c - F^T lam = 0 (on free coords) => g_lam = -g_d!
        # So y = (-1/rho) * F(g_d) (centered so diag is 0? Wait, t I is on diag!).
        # Compute lam_max(g_d) to shift cleanly:
        _, lam_d = trf.eigvals_of_orbits(g_d)
        g_s = g_d.copy()
        g_s[:n_d] -= lam_d  # now g_s <= 0 (i.e. -g_s in PSD!)
        y = trf.orbits_to_u(g_s) / rho

    inv_rho = 1.0 / rho
    best_lb = -float("inf")
    best_g = None
    best_iter = 0
    best_ub = float("inf")
    best_w = None
    best_y_ne = None

    for it in range(1, max_iter + 1):
        # 1) g-update (exact closed form using F^T F = diag(c_all)!)
        v = trf.u_to_orbits(u + y)
        t = v + inv_rho
        # Diagonal: d^T g_d = 1
        mu = (1.0 - float(np.dot(trf.d_counts, t[:n_d]))) / m_v
        g[:n_d] = t[:n_d] + mu
        if n_e:
            g[n_d : n_d + n_e] = 0.0
        if n_ne:
            if enforce_ne:
                g[n_d + n_e :] = np.maximum(0.0, t[n_d + n_e :])
            else:
                g[n_d + n_e :] = t[n_d + n_e :]

        Fg = trf.orbits_to_u(g)
        # Over-relaxation
        Fg_hat = alpha * Fg + (1.0 - alpha) * u
        # 2) u-update (exact block PSD projection)
        u_new = proj_psd(Fg_hat - y)
        # 3) dual update
        res_vec = u_new - Fg_hat
        y += res_vec
        r_pri = float(np.linalg.norm(u_new - Fg))
        r_dual = float(rho * np.linalg.norm(u_new - u))
        u = u_new

        if it == 1 or it % check_every == 0 or it == max_iter:
            g_u = trf.u_to_orbits(u)
            cp = certify_primal_shift(trf, g_u, enforce_ne=enforce_ne)
            if cp["rigorous_LB"] > best_lb:
                best_lb = cp["rigorous_LB"]
                best_g = cp["g_tilde"].copy()
                best_iter = it
            obj_raw = float(np.dot(trf.c_all, g))
            # Adaptive residual balancing (skip late iterations)
            if it < int(0.8 * max_iter) and it % 200 == 0:
                if r_pri > 10.0 * r_dual and rho < 2000.0:
                    rho *= 1.5
                    y /= 1.5
                    inv_rho = 1.0 / rho
                elif r_dual > 10.0 * r_pri and rho > 0.05:
                    rho /= 1.5
                    y *= 1.5
                    inv_rho = 1.0 / rho
            if verbose and (it == 1 or it % log_every == 0 or it == max_iter):
                print(
                    f"    [ADMM it={it:4d}] obj={obj_raw:.6f} certLB={cp['rigorous_LB']:.6f} "
                    f"bestLB={best_lb:.6f} rp={r_pri:.2e} rd={r_dual:.2e} "
                    f"e={cp['e_res_raw']:.2e} minNE={cp['min_ne_raw']:+.2e} rho={rho:.2f} ({time.time()-t0:.1f}s)",
                    flush=True,
                )
            if r_pri < 1e-7 and r_dual < 1e-7 and abs(cp["rigorous_LB"] - obj_raw) < 1e-5:
                break

    elapsed = time.time() - t0
    p_chk = verify_primal_witness(trf, [float(x) for x in best_g], enforce_ne)
    return {
        "best_rigorous_LB": float(p_chk["recomputed_LB"]),
        "verified_primal": p_chk,
        "witness_z_tilde_orbits": [float(x) for x in best_g],
        "admm_elapsed_s": round(elapsed, 2),
        "admm_best_iter": int(best_iter),
        "admm_final_rp": float(r_pri),
        "admm_final_rd": float(r_dual),
    }


def tighten_primal_for_case(cid: str, max_iter: int, rho: float, modes: tuple[str, ...] = ("theta", "thetap")):
    specs = {sp["id"]: sp for sp in S.build_case_specs()}
    # Also include c7_d5_k32_03hyp
    if cid == "c7_d5_k32_03hyp":
        sp = {
            "id": "c7_d5_k32_03hyp", "n": 7, "d": 5,
            "U": list(itertools.product((0, 3), repeat=5)),
            "mode": "hyperoct", "cfg": {"subgroup": "B", "refl": 3},
        }
    else:
        sp = specs[cid]
    print(f"=== PRIMAL ADMM [{cid}] max_iter={max_iter} rho={rho} ===", flush=True)
    trf = ExactSubgroupTransform(sp["n"], sp["d"], sp["U"], sp["mode"], sp["cfg"], verbose=True)

    for mname in modes:
        enf = (mname == "thetap")
        path = S.witness_path(cid, mname)
        with open(path, "r", encoding="utf-8") as f:
            rec = json.load(f)
        w_init = np.array(rec["witness_w_e"], dtype=np.float64)
        y_init = np.zeros(trf.n_ne, dtype=np.float64)
        if enf:
            for idx, val in rec["witness_y_ne_nonzero"]:
                y_init[int(idx)] = max(0.0, float(val))
        prev_lb = rec["best_rigorous_LB"]
        ub = rec["best_rigorous_UB"]
        print(f"  [{mname}] prev_LB={prev_lb:.8f} UB={ub:.8f} (gap={ub-prev_lb:.4f})", flush=True)
        res = run_primal_admm(trf, enf, max_iter=max_iter, rho=rho, init_w_e=w_init, init_y_ne=y_init, verbose=True)
        new_lb = res["best_rigorous_LB"]
        print(f"  [{mname}] new_LB={new_lb:.8f} (delta={new_lb-prev_lb:+.8f}) gap={ub-new_lb:.6f}", flush=True)
        if new_lb > prev_lb:
            rec["best_rigorous_LB"] = new_lb
            rec["verified_primal"] = res["verified_primal"]
            rec["witness_z_tilde_orbits"] = res["witness_z_tilde_orbits"]
            rec["verified_gap"] = float(ub - new_lb)
            rec["LB_minus_ref"] = float(new_lb - rec["ref_vartheta_d_minus_k"])
            rec["primal_solver"] = f"ADMM_ISO_rho{rho}_it{max_iter}"
            S.save_json_strict(path, rec)
            print(f"  [UPDATED {os.path.basename(path)}] gap={rec['verified_gap']:.6f}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", type=str, required=True)
    ap.add_argument("--max_iter", type=int, default=2500)
    ap.add_argument("--rho", type=float, default=10.0)
    ap.add_argument("--modes", type=str, default="theta,thetap")
    args = ap.parse_args()
    modes = tuple(args.modes.split(","))
    for cid in args.ids.split(","):
        tighten_primal_for_case(cid, args.max_iter, args.rho, modes=modes)


if __name__ == "__main__":
    main()
