#!/usr/bin/env python3
"""Exact Spectraplex-Projected ADMM (tr(X) = 1 inside PSD prox) for Chunk 14.

Enforcing sum_b d_ir * tr(X_b) = 1 inside prox_psd eliminates the unit-trace
drift that slowed unconstrained primal ADMM at |V| = 1,000..9,000.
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
    verify_primal_witness,
)
import script as S


def weighted_simplex_proj(g: np.ndarray, c: np.ndarray, target: float = 1.0) -> np.ndarray:
    order = np.argsort(-g)
    gs = g[order]
    cs = c[order]
    cum_c = np.cumsum(cs)
    cum_cg = np.cumsum(cs * gs)
    taus = (cum_cg - target) / cum_c
    valid = np.nonzero(gs > taus)[0]
    tau = float(taus[valid[-1]]) if len(valid) else 0.0
    return np.maximum(0.0, g - tau)


def run_spectraplex_admm(
    trf: ExactSubgroupTransform,
    enforce_ne: bool,
    max_iter: int = 4000,
    rho: float = 120.0,
    alpha: float = 1.8,
    check_every: int = 250,
    log_every: int = 500,
    verbose: bool = True,
) -> dict:
    t0 = time.time()
    n_d, n_e, n_ne, n_all = trf.n_d, trf.n_e, trf.n_ne, trf.n_all
    m_v = float(trf.m)
    s2 = math.sqrt(2.0)
    inv_s2 = 1.0 / s2
    j_hat = trf.J_hat

    blk_meta = []
    eig_weights_list = []
    for blk, off in zip(trf.blocks, trf.var_offsets):
        m_bl = blk["m"]
        d_ir = blk["d_ir"]
        nv = m_bl * (m_bl + 1) // 2
        iu, om = trf._get_iu(m_bl)
        sd = math.sqrt(float(d_ir))
        blk_meta.append((m_bl, d_ir, sd, 1.0 / sd, off, nv, iu, (iu[1], iu[0]), om))
        eig_weights_list.append(np.full(m_bl, float(d_ir), dtype=np.float64))
    eig_weights = np.concatenate(eig_weights_list)

    def prox_spectraplex(vec: np.ndarray) -> np.ndarray:
        eigs_l, vecs_l = [], []
        for m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om in blk_meta:
            v = vec[off : off + nv].copy()
            v[om] *= inv_s2
            M = np.zeros((m_bl, m_bl), dtype=np.float64)
            M[iu] = v
            M[iut] = v
            if d_ir != 1:
                M *= inv_sd
            w, Q = np.linalg.eigh(M)
            eigs_l.append(w)
            vecs_l.append(Q)
        all_w = np.concatenate(eigs_l)
        proj_w = weighted_simplex_proj(all_w, eig_weights, 1.0)
        out = np.empty_like(vec)
        pos = 0
        for (m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om), Q in zip(blk_meta, vecs_l):
            pw = proj_w[pos : pos + m_bl]
            pos += m_bl
            nz = pw > 0.0
            if np.any(nz):
                Mp = (Q[:, nz] * pw[nz]) @ Q[:, nz].T
                vp = Mp[iu].copy()
                vp[om] *= s2
                if d_ir != 1:
                    vp *= sd
                out[off : off + nv] = vp
            else:
                out[off : off + nv] = 0.0
        return out

    g0 = np.zeros(n_all, dtype=np.float64)
    g0[:n_d] = 1.0 / m_v
    z = trf.orbits_to_u(g0)
    w = np.zeros(trf.tot_vars, dtype=np.float64)

    best_lb = -float("inf")
    best_g = None
    best_ub_seen = float("inf")

    for it in range(1, max_iter + 1):
        x = prox_spectraplex(z - w + j_hat / rho)
        x_hat = alpha * x + (1.0 - alpha) * z
        z_prev = z
        g_in = trf.u_to_orbits(x_hat + w)
        # Affine projection: tr = 1, E = 0, NE >= 0 (if enforce_ne)
        tr_in = float(np.dot(trf.d_counts, g_in[:n_d]))
        g_z = g_in.copy()
        g_z[:n_d] += (1.0 - tr_in) / m_v
        if n_e:
            g_z[n_d : n_d + n_e] = 0.0
        if enforce_ne and n_ne:
            g_z[n_d + n_e :] = np.maximum(0.0, g_z[n_d + n_e :])
        z = trf.orbits_to_u(g_z)
        w += x_hat - z

        if it == 1 or it % check_every == 0 or it == max_iter:
            lmin_z, _ = trf.eigvals_of_orbits(g_z)
            if lmin_z >= 0.0:
                lb = float(np.dot(trf.c_all, g_z))
                g_cand = g_z
            else:
                cp = certify_primal_shift(trf, g_z, enforce_ne=enforce_ne)
                lb = cp["rigorous_LB"]
                g_cand = cp["g_tilde"]
            if lb > best_lb:
                best_lb = lb
                best_g = g_cand.copy()
            # Also track dual UB for residual balancing
            rp = float(np.linalg.norm(x - z))
            rd = float(rho * np.linalg.norm(z - z_prev))
            obj_z = float(np.dot(trf.c_all, g_z))
            if it < int(0.8 * max_iter) and it % 500 == 0:
                if rp > 10.0 * rd and rho < 5000.0:
                    rho *= 1.5
                    w /= 1.5
                elif rd > 10.0 * rp and rho > 10.0:
                    rho /= 1.5
                    w *= 1.5
            if verbose and (it == 1 or it % log_every == 0 or it == max_iter):
                g_x = trf.u_to_orbits(x)
                e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e]))) if n_e else 0.0
                min_ne = float(np.min(g_x[n_d + n_e :])) if n_ne else 0.0
                print(
                    f"    [SPX it={it:4d}] obj={obj_z:.6f} certLB={lb:.6f} bestLB={best_lb:.6f} "
                    f"lminZ={lmin_z:+.2e} rp={rp:.2e} rd={rd:.2e} e={e_res:.2e} minNE={min_ne:+.2e} "
                    f"rho={rho:.1f} ({time.time()-t0:.1f}s)",
                    flush=True,
                )
            if rp < 1e-7 and rd < 1e-7 and abs(lb - obj_z) < 1e-4:
                break

    p_chk = verify_primal_witness(trf, [float(x) for x in best_g], enforce_ne)
    return {
        "best_rigorous_LB": float(p_chk["recomputed_LB"]),
        "verified_primal": p_chk,
        "witness_z_tilde_orbits": [float(x) for x in best_g],
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", type=str, required=True)
    ap.add_argument("--max_iter", type=int, default=4000)
    ap.add_argument("--rho", type=float, default=150.0)
    ap.add_argument("--modes", type=str, default="theta,thetap")
    args = ap.parse_args()
    specs = {sp["id"]: sp for sp in S.build_case_specs()}
    specs["c7_d5_k32_03hyp"] = {
        "id": "c7_d5_k32_03hyp", "n": 7, "d": 5,
        "U": list(itertools.product((0, 3), repeat=5)),
        "mode": "hyperoct", "cfg": {"subgroup": "B", "refl": 3},
    }
    modes = tuple(args.modes.split(","))
    for cid in args.ids.split(","):
        sp = specs[cid]
        print(f"=== SPECTRAPLEX ADMM [{cid}] mi={args.max_iter} rho={args.rho} ===", flush=True)
        trf = ExactSubgroupTransform(sp["n"], sp["d"], sp["U"], sp["mode"], sp["cfg"], verbose=False)
        for mname in modes:
            enf = (mname == "thetap")
            path = S.witness_path(cid, mname)
            with open(path, "r", encoding="utf-8") as f:
                rec = json.load(f)
            prev_lb = rec["best_rigorous_LB"]
            ub = rec["best_rigorous_UB"]
            res = run_spectraplex_admm(trf, enf, max_iter=args.max_iter, rho=args.rho, verbose=True)
            new_lb = res["best_rigorous_LB"]
            print(f"  [{cid} {mname}] prevLB={prev_lb:.6f} newLB={new_lb:.6f} UB={ub:.6f} gap={ub-max(prev_lb,new_lb):.6f}", flush=True)
            if new_lb > prev_lb:
                rec["best_rigorous_LB"] = new_lb
                rec["verified_primal"] = res["verified_primal"]
                rec["witness_z_tilde_orbits"] = res["witness_z_tilde_orbits"]
                rec["verified_gap"] = float(ub - new_lb)
                rec["LB_minus_ref"] = float(new_lb - rec["ref_vartheta_d_minus_k"])
                rec["primal_solver"] = f"SPECTRAPLEX_ADMM_rho{int(args.rho)}_it{args.max_iter}"
                S.save_json_strict(path, rec)
                print(f"  [UPDATED {os.path.basename(path)}] gap={rec['verified_gap']:.6f}", flush=True)


if __name__ == "__main__":
    main()
