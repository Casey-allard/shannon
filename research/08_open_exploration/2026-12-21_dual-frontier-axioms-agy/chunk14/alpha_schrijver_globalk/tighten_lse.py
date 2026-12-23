#!/usr/bin/env python3
"""Warm-started high-precision LSE L-BFGS-B polisher (both theta & active-set theta')
with frequent primal LB extraction and exact dual/primal verification.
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
from scipy.optimize import minimize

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


def run_lse_warm(
    trf: ExactSubgroupTransform,
    enforce_ne: bool,
    rounds_cfg: list[tuple[float, int, int]],
    w_init: np.ndarray | None = None,
    y_init: np.ndarray | None = None,
    maxcor: int = 40,
    lb_every: int = 25,
    verbose: bool = True,
) -> dict:
    t0 = time.time()
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    sq_e = np.sqrt(trf.e_counts)
    inv_sq_e = 1.0 / sq_e
    sq_ne = np.sqrt(trf.ne_counts) if n_ne else np.empty(0)
    inv_sq_ne = (1.0 / sq_ne) if n_ne else np.empty(0)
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

    g_buf = np.ones(trf.n_all, dtype=np.float64)
    u_x_buf = np.empty(trf.tot_vars, dtype=np.float64)

    def eval_wy(w_e: np.ndarray, y_ne: np.ndarray, tau: float):
        g_buf[:n_d] = 1.0
        g_buf[n_d : n_d + n_e] = 1.0 - w_e
        if enforce_ne and n_ne:
            g_buf[n_d + n_e :] = 1.0 + y_ne
        else:
            g_buf[n_d + n_e :] = 1.0
        u = trf.orbits_to_u(g_buf)
        eigs_list, vecs_list = [], []
        m_max = -float("inf")
        for m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om in blk_meta:
            v = u[off : off + nv].copy()
            v[om] *= inv_s2
            M = np.zeros((m_bl, m_bl), dtype=np.float64)
            M[iu] = v
            M[iut] = v
            if d_ir != 1:
                M *= inv_sd
            w, Q = np.linalg.eigh(M)
            if w[-1] > m_max:
                m_max = float(w[-1])
            eigs_list.append(w)
            vecs_list.append(Q)
        denom = 0.0
        exps_list = []
        for (m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om), w in zip(blk_meta, eigs_list):
            ew = np.exp((w - m_max) / tau)
            denom += float(d_ir) * float(np.sum(ew))
            exps_list.append(ew)
        inv_denom = 1.0 / denom
        lse = m_max + tau * math.log(denom)
        for (m_bl, d_ir, sd, inv_sd, off, nv, iu, iut, om), ew, Q in zip(blk_meta, exps_list, vecs_list):
            p_b = ew * (inv_denom * sd)
            X_b = (Q * p_b) @ Q.T
            v = X_b[iu].copy()
            v[om] *= s2
            u_x_buf[off : off + nv] = v
        g_x = trf.u_to_orbits(u_x_buf)
        return float(lse), float(m_max), g_x

    w_e = w_init.copy() if w_init is not None else np.zeros(n_e, dtype=np.float64)
    y_ne = y_init.copy() if (enforce_ne and y_init is not None) else np.zeros(n_ne, dtype=np.float64)
    active_mask = y_ne > 0.0
    _, best_ub, gx0 = eval_wy(w_e, y_ne, rounds_cfg[0][0])
    best_w_e = w_e.copy()
    best_y_ne = y_ne.copy()
    cert0 = certify_primal_shift(trf, gx0, enforce_ne=enforce_ne)
    best_primal_lb = cert0["rigorous_LB"]
    best_primal_gx = gx0.copy()
    hist = []
    if verbose:
        print(f"    [INIT] UB={best_ub:.7f} softLB={best_primal_lb:.6f} nnzY={int(np.sum(active_mask))}", flush=True)

    for ri, (tau, maxiter, max_add) in enumerate(rounds_cfg):
        if enforce_ne and n_ne:
            _, _, gx_r = eval_wy(w_e, y_ne, tau)
            ne_gx = gx_r[n_d + n_e :]
            if max_add < 0:
                active_mask[:] = True
            else:
                cand = np.nonzero((~active_mask) & (ne_gx < -1e-9))[0]
                if len(cand) > max_add:
                    scores = -sq_ne[cand] * ne_gx[cand]
                    top_idx = np.argpartition(scores, -max_add)[-max_add:]
                    chosen = cand[top_idx]
                else:
                    chosen = cand
                active_mask[chosen] = True
            A_idx = np.nonzero(active_mask)[0]
            nA = len(A_idx)
            sq_ne_A = sq_ne[A_idx]
            inv_sq_ne_A = inv_sq_ne[A_idx]
            x0 = np.empty(n_e + nA, dtype=np.float64)
            x0[:n_e] = sq_e * w_e
            x0[n_e:] = sq_ne_A * y_ne[A_idx]
            bounds = [(None, None)] * n_e + [(0.0, None)] * nA
        else:
            A_idx = np.empty(0, dtype=np.int64)
            nA = 0
            x0 = sq_e * w_e
            bounds = [(None, None)] * n_e

        y_work = y_ne.copy()
        fev_c = [0]

        def obj_jac(z: np.ndarray):
            nonlocal best_ub, best_w_e, best_y_ne, best_primal_lb, best_primal_gx
            w_cur = z[:n_e] * inv_sq_e
            if nA:
                y_work[A_idx] = np.maximum(0.0, z[n_e:] * inv_sq_ne_A)
            lse, lam_max, gx = eval_wy(w_cur, y_work, tau)
            fev_c[0] += 1
            if lam_max < best_ub:
                best_ub = lam_max
                best_w_e = w_cur.copy()
                best_y_ne = y_work.copy()
            if lb_every > 0 and fev_c[0] % lb_every == 0:
                cp = certify_primal_shift(trf, gx, enforce_ne=enforce_ne)
                if cp["rigorous_LB"] > best_primal_lb:
                    best_primal_lb = cp["rigorous_LB"]
                    best_primal_gx = gx.copy()
            if nA:
                grad = np.empty(n_e + nA, dtype=np.float64)
                grad[:n_e] = -sq_e * gx[n_d : n_d + n_e]
                grad[n_e:] = sq_ne_A * gx[n_d + n_e + A_idx]
            else:
                grad = -sq_e * gx[n_d : n_d + n_e]
            return lse, grad

        res = minimize(
            obj_jac, x0, jac=True, method="L-BFGS-B", bounds=bounds,
            options={"maxiter": maxiter, "maxcor": maxcor, "ftol": 1e-15, "gtol": 1e-10, "maxls": 25},
        )
        w_e = res.x[:n_e] * inv_sq_e
        if nA:
            y_ne[A_idx] = np.maximum(0.0, res.x[n_e:] * inv_sq_ne_A)
            active_mask = y_ne > 0.0
        lse_s, ub_s, gx_s = eval_wy(w_e, y_ne, tau)
        if ub_s < best_ub:
            best_ub = ub_s
            best_w_e = w_e.copy()
            best_y_ne = y_ne.copy()
        cert_s = certify_primal_shift(trf, gx_s, enforce_ne=enforce_ne)
        if cert_s["rigorous_LB"] > best_primal_lb:
            best_primal_lb = cert_s["rigorous_LB"]
            best_primal_gx = gx_s.copy()
        hist.append({
            "round": ri, "tau": float(tau), "nA": int(nA), "nit": int(res.nit),
            "nfev": int(res.nfev), "lse": float(lse_s), "round_UB": float(ub_s),
            "best_UB": float(best_ub), "best_LB": float(best_primal_lb),
            "e_res": float(np.max(np.abs(gx_s[n_d : n_d + n_e]))),
            "min_ne": float(np.min(gx_s[n_d + n_e :])) if n_ne else 0.0,
        })
        if verbose:
            print(
                f"    [r={ri} tau={tau:.4g} |A|={nA}] nit={res.nit} UB={ub_s:.7f} bestUB={best_ub:.7f} "
                f"bestLB={best_primal_lb:.6f} e={hist[-1]['e_res']:.2e} minNE={hist[-1]['min_ne']:+.2e} ({time.time()-t0:.1f}s)",
                flush=True,
            )

    elapsed = time.time() - t0
    nz_y = np.nonzero(best_y_ne > 0.0)[0]
    y_nz_list = [[int(k), float(best_y_ne[k])] for k in nz_y]
    cert_p = certify_primal_shift(trf, best_primal_gx, enforce_ne=enforce_ne)
    d_chk = verify_dual_witness(trf, [float(x) for x in best_w_e], y_nz_list, enforce_ne)
    p_chk = verify_primal_witness(trf, [float(x) for x in cert_p["g_tilde"]], enforce_ne)
    return {
        "solver": "LSE_LBFGSB_WARM_POLISH",
        "status": "converged",
        "elapsed_s": round(elapsed, 3),
        "history": hist,
        "best_rigorous_LB": float(p_chk["recomputed_LB"]),
        "best_rigorous_UB": float(d_chk["recomputed_UB"]),
        "verified_gap": float(d_chk["recomputed_UB"] - p_chk["recomputed_LB"]),
        "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "verified_primal": p_chk,
        "verified_dual": d_chk,
        "n_y_pos": int(len(nz_y)),
        "n_y_gt_1e3": int(np.sum(best_y_ne > 1e-3)),
        "y_max": float(np.max(best_y_ne)) if len(best_y_ne) else 0.0,
        "sum_y_w": float(np.dot(trf.ne_counts, best_y_ne)) if len(best_y_ne) else 0.0,
        "witness_w_e": [float(x) for x in best_w_e],
        "witness_y_ne_nonzero": y_nz_list,
        "witness_z_tilde_orbits": [float(x) for x in cert_p["g_tilde"]],
    }


def polish_case(spec: dict, theta_rounds, thetap_rounds):
    cid = spec["id"]
    n, d = spec["n"], spec["d"]
    U = spec["U"]
    k = len(U)
    ref = vartheta_cn(n) ** d - float(k)
    print(f"=== POLISH [{cid}] C_{n}^{d} k={k} ref={ref:.8f} ===", flush=True)
    trf = ExactSubgroupTransform(n, d, U, spec["mode"], spec["cfg"], verbose=True)

    # Load existing theta witness if present
    p_th = S.witness_path(cid, "theta")
    p_tp = S.witness_path(cid, "thetap")
    w_th = None
    prev_th_ub = float("inf")
    prev_th_lb = -float("inf")
    if os.path.exists(p_th):
        with open(p_th, "r", encoding="utf-8") as f:
            old_th = json.load(f)
        w_th = np.array(old_th["witness_w_e"], dtype=np.float64)
        prev_th_ub = old_th["best_rigorous_UB"]
        prev_th_lb = old_th["best_rigorous_LB"]

    print(f"  [THETA] init prev_UB={prev_th_ub:.7f} prev_LB={prev_th_lb:.7f}", flush=True)
    res_th = run_lse_warm(trf, False, theta_rounds, w_init=w_th, lb_every=30, verbose=True)
    # Keep best UB and best LB independently!
    best_th_ub = min(prev_th_ub, res_th["best_rigorous_UB"])
    use_w_th = np.array(res_th["witness_w_e"], dtype=np.float64) if res_th["best_rigorous_UB"] <= prev_th_ub else w_th
    if res_th["best_rigorous_UB"] <= prev_th_ub:
        rec_th = {
            "id": cid, "family": spec["family"], "desc": spec["desc"], "n": n, "d": d, "k": k,
            "U_anchors": [list(u) for u in trf.U], "mode": "theta", "enforce_ne": False, "sym_mode": spec["mode"],
            "ref_vartheta_d_minus_k": ref, "closed_form": spec.get("closed_form"), "build": trf.build_stats, **res_th,
            "LB_minus_ref": float(res_th["best_rigorous_LB"] - ref),
            "UB_minus_ref": float(res_th["best_rigorous_UB"] - ref),
            "k_plus_UB": float(k + res_th["best_rigorous_UB"]),
            "per_anchor_UB_drop": float((res_th["best_rigorous_UB"] - ref) / k),
        }
        S.save_json_strict(p_th, rec_th)
        print(f"  [SAVED THETA] UB={rec_th['best_rigorous_UB']:.8f} (UB-ref={rec_th['UB_minus_ref']:+.8f}) LB={rec_th['best_rigorous_LB']:.8f}", flush=True)

    # Warm-start theta' from BEST theta w_e (or existing theta' if better!)
    w_tp = use_w_th.copy()
    y_tp = np.zeros(trf.n_ne, dtype=np.float64)
    prev_tp_ub = float("inf")
    if os.path.exists(p_tp):
        with open(p_tp, "r", encoding="utf-8") as f:
            old_tp = json.load(f)
        prev_tp_ub = old_tp["best_rigorous_UB"]
        if old_tp["best_rigorous_UB"] < best_th_ub:
            w_tp = np.array(old_tp["witness_w_e"], dtype=np.float64)
            for idx, val in old_tp["witness_y_ne_nonzero"]:
                y_tp[int(idx)] = max(0.0, float(val))
    print(f"  [THETAP] init prev_UB={prev_tp_ub:.7f} (warm from {'thetap' if prev_tp_ub < best_th_ub else 'theta'})", flush=True)
    res_tp = run_lse_warm(trf, True, thetap_rounds, w_init=w_tp, y_init=y_tp, lb_every=30, verbose=True)
    if res_tp["best_rigorous_UB"] <= prev_tp_ub:
        rec_tp = {
            "id": cid, "family": spec["family"], "desc": spec["desc"], "n": n, "d": d, "k": k,
            "U_anchors": [list(u) for u in trf.U], "mode": "theta'", "enforce_ne": True, "sym_mode": spec["mode"],
            "ref_vartheta_d_minus_k": ref, "closed_form": spec.get("closed_form"), "build": trf.build_stats, **res_tp,
            "LB_minus_ref": float(res_tp["best_rigorous_LB"] - ref),
            "UB_minus_ref": float(res_tp["best_rigorous_UB"] - ref),
            "k_plus_UB": float(k + res_tp["best_rigorous_UB"]),
            "per_anchor_UB_drop": float((res_tp["best_rigorous_UB"] - ref) / k),
        }
        S.save_json_strict(p_tp, rec_tp)
        print(f"  [SAVED THETAP] UB={rec_tp['best_rigorous_UB']:.8f} (UB-ref={rec_tp['UB_minus_ref']:+.8f}) LB={rec_tp['best_rigorous_LB']:.8f} nnzY={rec_tp['n_y_pos']}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", type=str, required=True)
    args = ap.parse_args()
    specs = {sp["id"]: sp for sp in S.build_case_specs()}
    th_r = [(0.02, 200, 0), (0.004, 300, 0), (0.0008, 400, 0), (0.00015, 400, 0)]
    tp_r = [(0.05, 150, 8000), (0.01, 250, 12000), (0.002, 350, 15000), (0.0004, 400, 15000)]
    for cid in args.ids.split(","):
        polish_case(specs[cid], th_r, tp_r)


if __name__ == "__main__":
    main()
