#!/usr/bin/env python3
"""Active-Set Exact Multiplicity-Weighted LSE L-BFGS-B Dual Solver for Schrijver theta'.

Every outer round optimizes:
  x_e    = sqrt(e_counts)     * w_e        in R^{n_e}
  x_ne_A = sqrt(ne_counts[A]) * y_ne[A]    in R_{>=0}^{|A|}
with y_ne[k] = 0 for all k not in A.

Because setting inactive y_ne = 0 keeps Y >= 0 everywhere, EVERY iterate is a
100% rigorous dual upper bound:  lambda_max(J - W(w_e) + Y(y_ne)) >= vartheta'(H).
Outer rounds add the most violated non-edge orbits (where g_x[NE] < 0) while
dropping tau geometrically, avoiding active-set thrashing across 230k-660k zero
non-edge variables. Final optional full-space polish unlocks all n_ne orbits.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CHUNK12_DIR = os.path.normpath(
    os.path.join(BASE_DIR, "..", "..", "chunk12", "alpha_schrijver_scaling")
)
sys.path.insert(0, CHUNK12_DIR)

from run_goal_b_d5 import install_fast_maps
from solvers import (
    certify_primal_shift,
    verify_dual_witness,
    verify_primal_witness,
)
from sym_lib import ExactOrbitTransform, vartheta_cn


def make_activeset_eval(trf: ExactOrbitTransform):
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    sq_e = np.sqrt(trf.e_counts)
    inv_sq_e = 1.0 / sq_e
    sq_ne = np.sqrt(trf.ne_counts)
    inv_sq_ne = 1.0 / sq_ne
    s2 = math.sqrt(2.0)
    inv_s2 = 1.0 / s2

    blk_meta = []
    for blk, off in zip(trf.blocks, trf.var_offsets):
        m_bl = blk["m"]
        d_ir = blk["d_ir"]
        nv = m_bl * (m_bl + 1) // 2
        iu = trf.iu_cache[m_bl]
        om = trf.off_mask_cache[m_bl]
        sd = math.sqrt(float(d_ir))
        blk_meta.append((m_bl, d_ir, sd, 1.0 / sd, off, nv, iu, (iu[1], iu[0]), om))

    g_buf = np.ones(trf.n_all, dtype=np.float64)
    u_x_buf = np.empty(trf.tot_vars, dtype=np.float64)

    def eval_wy(w_e: np.ndarray, y_ne: np.ndarray, tau: float):
        g_buf[:n_d] = 1.0
        g_buf[n_d : n_d + n_e] = 1.0 - w_e
        g_buf[n_d + n_e :] = 1.0 + y_ne
        u = trf.orbits_to_u(g_buf)

        eigs_list = []
        vecs_list = []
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

    return eval_wy, sq_e, inv_sq_e, sq_ne, inv_sq_ne


def save_ckpt(
    out_path: str,
    trf: ExactOrbitTransform,
    tag: str,
    n: int,
    d: int,
    k_step: int,
    anchors: tuple[tuple[int, ...], ...],
    ref: float,
    fm_err: float,
    best_ub: float,
    best_w_e: np.ndarray,
    best_y_ne: np.ndarray,
    best_primal_gx: np.ndarray | None,
    hist: list[dict],
    elapsed_s: float,
    init_source: str | None,
    final_verify: bool = False,
):
    nz_y = np.nonzero(best_y_ne > 0.0)[0]
    out = {
        "tag": tag,
        "n": n,
        "d": d,
        "k_step": k_step,
        "anchors": [list(a) for a in anchors],
        "mode": "theta'",
        "enforce_ne": True,
        "solver": "ACTIVESET_LSE_LBFGSB_FROB_PRECOND",
        "init_source": init_source,
        "ref": ref,
        "build": trf.build_stats,
        "fast_map_err": fm_err,
        "best_rigorous_UB": float(best_ub),
        "UB_minus_ref": float(best_ub - ref),
        "elapsed_s": round(elapsed_s, 2),
        "history": hist,
        "n_y_pos": int(len(nz_y)),
        "n_y_gt_1e3": int(np.sum(best_y_ne > 1e-3)),
        "y_max": float(np.max(best_y_ne)) if len(best_y_ne) else 0.0,
        "sum_y_w": float(np.dot(trf.ne_counts, best_y_ne)) if len(best_y_ne) else 0.0,
        "witness_w_e": [float(v) for v in best_w_e],
        "witness_y_ne_nonzero": [[int(k), float(best_y_ne[k])] for k in nz_y],
    }
    if best_primal_gx is not None:
        cert_p = certify_primal_shift(trf, best_primal_gx, enforce_ne=True)
        out["best_rigorous_LB"] = float(cert_p["rigorous_LB"])
        out["certified_primal_residuals"] = {k: v for k, v in cert_p.items() if k != "g_tilde"}
        out["witness_z_tilde_orbits"] = [float(v) for v in cert_p["g_tilde"]]
    if final_verify:
        d_chk = verify_dual_witness(trf, out["witness_w_e"], out["witness_y_ne_nonzero"])
        out["verified_dual"] = d_chk
        if "witness_z_tilde_orbits" in out:
            p_chk = verify_primal_witness(trf, out["witness_z_tilde_orbits"], True)
            out["verified_primal"] = p_chk
            out["verified_gap"] = float(d_chk["recomputed_UB"] - p_chk["recomputed_LB"])
    tmp = out_path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(out, f, allow_nan=False)
    os.replace(tmp, out_path)
    return out


def run_activeset_thetap(
    tag: str,
    n: int,
    anchors: tuple[tuple[int, ...], ...],
    ref: float,
    out_path: str,
    rounds_cfg: list[tuple[float, int, int]],
    init_json: str | None = None,
    init_section: str = "",
    init_y_json: str | None = None,
    init_y_section: str = "admm",
    maxcor: int = 35,
    log_every: int = 15,
    save_delta: float = 0.05,
):
    """rounds_cfg: list of (tau, maxiter, max_add_ne) where max_add_ne < 0 unlocks ALL n_ne."""
    t0 = time.time()
    d = len(anchors[0])
    k_step = len(anchors)
    print(f"=== ACTIVESET LSE L-BFGS-B [{tag}] theta' C_{n}^{d} k={k_step} ref={ref:.10f} ===", flush=True)
    trf = ExactOrbitTransform(n, anchors, verbose=True)
    fm_err = install_fast_maps(trf) if trf.m >= 2000 else 0.0
    print(f"  [FAST MAP {tag}] err={fm_err:.2e}", flush=True)

    eval_wy, sq_e, inv_sq_e, sq_ne, inv_sq_ne = make_activeset_eval(trf)
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne

    w_e = np.zeros(n_e, dtype=np.float64)
    y_ne = np.zeros(n_ne, dtype=np.float64)
    if init_json:
        with open(init_json, "r", encoding="utf-8") as f:
            ck = json.load(f)
        sec = ck[init_section] if init_section and init_section in ck else ck
        w_e = np.array(sec["witness_w_e"], dtype=np.float64)
        for k, val in sec.get("witness_y_ne_nonzero", []):
            y_ne[int(k)] = max(0.0, float(val))
        print(f"  [WARM W] {os.path.basename(init_json)}#{init_section} ||w||={np.linalg.norm(w_e):.2f} nnz(y)={np.sum(y_ne>0)}", flush=True)
    if init_y_json:
        with open(init_y_json, "r", encoding="utf-8") as f:
            cy = json.load(f)
        sy = cy[init_y_section] if init_y_section and init_y_section in cy else cy
        # Keep existing w_e; seed y_ne only if nonzero
        for k, val in sy.get("witness_y_ne_nonzero", []):
            kv = max(0.0, float(val))
            if kv > 1e-6:
                y_ne[int(k)] = kv
        print(f"  [SEED Y] {os.path.basename(init_y_json)}#{init_y_section} nnz(y>1e-6)={np.sum(y_ne>0)}", flush=True)

    lse0, ub0, gx0 = eval_wy(w_e, y_ne, rounds_cfg[0][0])
    best_ub = ub0
    best_w_e = w_e.copy()
    best_y_ne = y_ne.copy()
    best_primal_gx = None
    best_primal_lb = -float("inf")
    last_saved_ub = ub0
    print(f"  [INIT] tau={rounds_cfg[0][0]:.4g} lse={lse0:.7f} RIG_UB={ub0:.7f} (UB-ref={ub0-ref:+.6f})", flush=True)

    active_mask = y_ne > 0.0
    hist = []
    tot_fev = 0

    for ri, (tau, maxiter, max_add) in enumerate(rounds_cfg):
        lse_r, ub_r, gx_r = eval_wy(w_e, y_ne, tau)
        ne_gx = gx_r[n_d + n_e :]
        min_ne = float(np.min(ne_gx))
        n_viol = int(np.sum(ne_gx < -1e-7))
        if max_add < 0:
            active_mask[:] = True
            n_added = n_ne
        else:
            cand = np.nonzero((~active_mask) & (ne_gx < -1e-8))[0]
            if len(cand) > max_add:
                # Score by Frobenius-weighted violation -sqrt(c_k) * g_x[k]
                scores = -sq_ne[cand] * ne_gx[cand]
                top_idx = np.argpartition(scores, -max_add)[-max_add:]
                chosen = cand[top_idx]
            else:
                chosen = cand
            active_mask[chosen] = True
            n_added = len(chosen)

        A_idx = np.nonzero(active_mask)[0]
        nA = len(A_idx)
        print(
            f"  [ROUND {ri} tau={tau:.4g}] |A|={nA}/{n_ne} (+{n_added}) "
            f"init_UB={ub_r:.7f} minNE={min_ne:+.2e} n_viol={n_viol}",
            flush=True,
        )

        # Build packed optimization vector
        x = np.empty(n_e + nA, dtype=np.float64)
        x[:n_e] = sq_e * w_e
        x[n_e:] = sq_ne[A_idx] * y_ne[A_idx]
        bounds = [(None, None)] * n_e + [(0.0, None)] * nA
        sq_ne_A = sq_ne[A_idx]
        inv_sq_ne_A = inv_sq_ne[A_idx]
        y_work = y_ne.copy()
        stage_fev = [0]
        last_log = [0]
        rt0 = time.time()

        def obj_jac(z: np.ndarray):
            nonlocal best_ub, best_w_e, best_y_ne, tot_fev, last_saved_ub
            w_cur = z[:n_e] * inv_sq_e
            y_work[A_idx] = np.maximum(0.0, z[n_e:] * inv_sq_ne_A)
            lse, lam_max, gx = eval_wy(w_cur, y_work, tau)
            grad = np.empty(n_e + nA, dtype=np.float64)
            grad[:n_e] = -sq_e * gx[n_d : n_d + n_e]
            grad[n_e:] = sq_ne_A * gx[n_d + n_e + A_idx]
            stage_fev[0] += 1
            tot_fev += 1
            if lam_max < best_ub:
                best_ub = lam_max
                best_w_e = w_cur.copy()
                best_y_ne = y_work.copy()
            if stage_fev[0] == 1 or stage_fev[0] - last_log[0] >= log_every:
                last_log[0] = stage_fev[0]
                el = time.time() - t0
                gnorm = float(np.linalg.norm(grad[:n_e]))
                nnz_a = int(np.sum(y_work[A_idx] > 1e-6))
                print(
                    f"    [r={ri} tau={tau:.4g} fev={stage_fev[0]:3d}/{tot_fev:4d}] "
                    f"lse={lse:.7f} UB={lam_max:.7f} bestUB={best_ub:.7f} "
                    f"(UB-ref={best_ub-ref:+.6f}) |ge|={gnorm:.2e} nnzY={nnz_a} ({el:.1f}s)",
                    flush=True,
                )
                if best_ub < last_saved_ub - save_delta:
                    save_ckpt(
                        out_path, trf, tag, n, d, k_step, anchors, ref, fm_err,
                        best_ub, best_w_e, best_y_ne, best_primal_gx, hist, el, init_json, False,
                    )
                    last_saved_ub = best_ub
                    print(f"      [CKPT saved {os.path.basename(out_path)} bestUB={best_ub:.7f}]", flush=True)
            return lse, grad

        res = minimize(
            obj_jac,
            x,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": maxiter, "maxcor": maxcor, "ftol": 1e-14, "gtol": 1e-9, "maxls": 25},
        )
        w_e = res.x[:n_e] * inv_sq_e
        y_ne[A_idx] = np.maximum(0.0, res.x[n_e:] * inv_sq_ne_A)
        # Drop strictly zero entries from active mask for next round (keeps |A| lean!)
        active_mask = y_ne > 0.0
        lse_s, ub_s, gx_s = eval_wy(w_e, y_ne, tau)
        if ub_s < best_ub:
            best_ub = ub_s
            best_w_e = w_e.copy()
            best_y_ne = y_ne.copy()
        cert_s = certify_primal_shift(trf, gx_s, enforce_ne=True)
        lb_s = cert_s["rigorous_LB"]
        if lb_s > best_primal_lb:
            best_primal_lb = lb_s
            best_primal_gx = gx_s.copy()
        el = time.time() - t0
        rec = {
            "round": ri,
            "tau": float(tau),
            "active_size_start": int(nA),
            "active_size_end": int(np.sum(active_mask)),
            "nit": int(res.nit),
            "nfev": int(res.nfev),
            "tot_fev": int(tot_fev),
            "lse": float(lse_s),
            "round_UB": float(ub_s),
            "best_UB": float(best_ub),
            "UB_minus_ref": float(best_ub - ref),
            "primal_LB_from_softmax": float(lb_s),
            "best_primal_LB": float(best_primal_lb),
            "e_res_x": float(np.max(np.abs(gx_s[n_d : n_d + n_e]))),
            "min_ne_x": float(np.min(gx_s[n_d + n_e :])),
            "sum_y_w": float(np.dot(trf.ne_counts, best_y_ne)),
            "status": str(res.message),
            "round_s": round(time.time() - rt0, 2),
            "elapsed_s": round(el, 2),
        }
        hist.append(rec)
        print(
            f"  [END r={ri} tau={tau:.4g}] nit={res.nit} nfev={res.nfev} nnzY={rec['active_size_end']} "
            f"UB={ub_s:.7f} bestUB={best_ub:.7f} (UB-ref={best_ub-ref:+.6f}) "
            f"softLB={lb_s:.5f} e={rec['e_res_x']:.2e} minNE={rec['min_ne_x']:+.2e} ({el:.1f}s)",
            flush=True,
        )
        save_ckpt(
            out_path, trf, tag, n, d, k_step, anchors, ref, fm_err,
            best_ub, best_w_e, best_y_ne, best_primal_gx, hist, el, init_json, False,
        )
        last_saved_ub = best_ub

    el = time.time() - t0
    out = save_ckpt(
        out_path, trf, tag, n, d, k_step, anchors, ref, fm_err,
        best_ub, best_w_e, best_y_ne, best_primal_gx, hist, el, init_json, True,
    )
    vub = out["verified_dual"]["recomputed_UB"]
    vlb = out.get("verified_primal", {}).get("recomputed_LB", float("nan"))
    print(
        f"=== DONE [{tag}] theta': VERIFIED UB={vub:.8f} (UB-ref={vub-ref:+.8f}) "
        f"LB={vlb:.8f} nnzY={out['n_y_pos']} elapsed={el:.1f}s -> {out_path} ===",
        flush=True,
    )
    return out


def parse_rounds(s: str) -> list[tuple[float, int, int]]:
    out = []
    for part in s.split(","):
        t, it, ma = part.split(":")
        out.append((float(t), int(it), int(ma)))
    return out


def parse_anchors(s: str) -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(int(x) for x in grp.split(",")) for grp in s.split(";"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", type=str, required=True)
    ap.add_argument("--n", type=int, default=7)
    ap.add_argument("--anchors", type=str, required=True)
    ap.add_argument("--rounds", type=str, default="0.02:120:20000,0.005:120:20000,0.001:120:25000")
    ap.add_argument("--init_json", type=str, default=None)
    ap.add_argument("--init_section", type=str, default="")
    ap.add_argument("--init_y_json", type=str, default=None)
    ap.add_argument("--init_y_section", type=str, default="admm")
    ap.add_argument("--maxcor", type=int, default=35)
    ap.add_argument("--log_every", type=int, default=15)
    ap.add_argument("--save_delta", type=float, default=0.05)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    anc = parse_anchors(args.anchors)
    d = len(anc[0])
    k = len(anc)
    ref = vartheta_cn(args.n) ** d - float(k)
    run_activeset_thetap(
        tag=args.tag,
        n=args.n,
        anchors=anc,
        ref=ref,
        out_path=args.out,
        rounds_cfg=parse_rounds(args.rounds),
        init_json=args.init_json,
        init_section=args.init_section,
        init_y_json=args.init_y_json,
        init_y_section=args.init_y_section,
        maxcor=args.maxcor,
        log_every=args.log_every,
        save_delta=args.save_delta,
    )


if __name__ == "__main__":
    main()
