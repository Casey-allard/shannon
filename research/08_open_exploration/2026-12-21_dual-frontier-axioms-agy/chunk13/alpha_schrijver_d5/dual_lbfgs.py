#!/usr/bin/env python3
"""Exact multiplicity-weighted Log-Sum-Exp (LSE) L-BFGS-B dual solver
for Lovasz theta and Schrijver theta' on C_7^d \\ (N[0] U N[u]) (and k=3).

Mathematical formulation (exact Frobenius preconditioning):
  Dual variables:
    x_e  = sqrt(e_counts)  * w_e     in R^{n_e}
    x_ne = sqrt(ne_counts) * y_ne    in R_{>=0}^{n_ne}     (for theta')
  Orbit vector of dual matrix D(w, y) = J - W(w) + Y(y):
    g_d = 1,  g_e = 1 - w_e,  g_ne = 1 + y_ne
  Smooth upper bound (strictly >= lambda_max(D) for every tau > 0):
    f_tau(x) = tau * log( sum_b d_ir(b) * sum_{j=1}^{m_b} exp(lambda_{b,j}(D) / tau) )
             = m_max + tau * log( sum_b d_ir(b) * sum_j exp((lambda_{b,j} - m_max) / tau) )
  Exact gradient:
    Let p_{b,j} = exp((lambda_{b,j} - m_max) / tau) / Z  (so sum_b d_ir sum_j p_{b,j} = 1).
    Let X_b = sqrt(d_ir) * Q_b diag(p_b) Q_b^T in packed symmetric u-space,
    and g_x = u_to_orbits(u_x) (which satisfies tr(X) = sum d_counts * g_x[diag] == 1).
    Then:
      d f_tau / d x_e  = -sqrt(e_counts)  * g_x[E]
      d f_tau / d x_ne = +sqrt(ne_counts) * g_x[NE]
  Every iterate yields a 100% rigorous dual UB = max_b lambda_max(D_b), AND
  the softmax matrix X(x) is PSD with tr(X) = 1 so certify_primal_shift(g_x)
  extracts a rigorous primal LB at zero extra cost!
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


def make_lse_evaluator(trf: ExactOrbitTransform, enforce_ne: bool):
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    sq_e = np.sqrt(trf.e_counts)
    inv_sq_e = 1.0 / sq_e
    sq_ne = np.sqrt(trf.ne_counts) if n_ne else np.empty(0, dtype=np.float64)
    inv_sq_ne = (1.0 / sq_ne) if n_ne else np.empty(0, dtype=np.float64)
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

    # Precompute constant base vector g_base = ones(n_all)
    g_buf = np.ones(trf.n_all, dtype=np.float64)
    u_x_buf = np.empty(trf.tot_vars, dtype=np.float64)

    def eval_fn(x: np.ndarray, tau: float, need_gx: bool = False):
        g_buf[:n_d] = 1.0
        g_buf[n_d : n_d + n_e] = 1.0 - x[:n_e] * inv_sq_e
        if enforce_ne and n_ne:
            g_buf[n_d + n_e :] = 1.0 + x[n_e:] * inv_sq_ne
        else:
            g_buf[n_d + n_e :] = 1.0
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
        if enforce_ne and n_ne:
            grad = np.empty(n_e + n_ne, dtype=np.float64)
            grad[:n_e] = -sq_e * g_x[n_d : n_d + n_e]
            grad[n_e:] = sq_ne * g_x[n_d + n_e :]
        else:
            grad = -sq_e * g_x[n_d : n_d + n_e]
        if need_gx:
            return float(lse), grad, float(m_max), g_x
        return float(lse), grad, float(m_max)

    def unpack_x(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        w_e = x[:n_e] * inv_sq_e
        if enforce_ne and n_ne:
            y_ne = np.maximum(0.0, x[n_e:] * inv_sq_ne)
        else:
            y_ne = np.zeros(n_ne, dtype=np.float64)
        return w_e, y_ne

    def pack_wy(w_e: np.ndarray, y_ne: np.ndarray | None) -> np.ndarray:
        if enforce_ne and n_ne:
            x = np.empty(n_e + n_ne, dtype=np.float64)
            x[:n_e] = sq_e * w_e
            if y_ne is not None:
                x[n_e:] = sq_ne * np.maximum(0.0, y_ne)
            else:
                x[n_e:] = 0.0
            return x
        return sq_e * w_e

    return eval_fn, unpack_x, pack_wy


def save_checkpoint(
    out_path: str,
    trf: ExactOrbitTransform,
    tag: str,
    n: int,
    d: int,
    k_step: int,
    anchors: tuple[tuple[int, ...], ...],
    enforce_ne: bool,
    ref: float,
    fm_err: float,
    best_ub: float,
    best_w_e: np.ndarray,
    best_y_ne: np.ndarray,
    best_gx: np.ndarray | None,
    hist: list[dict],
    elapsed_s: float,
    init_source: str | None,
    final_verify: bool = False,
):
    nz_y = np.nonzero(best_y_ne > 0.0)[0]
    mode = "theta'" if enforce_ne else "theta"
    out = {
        "tag": tag,
        "n": n,
        "d": d,
        "k_step": k_step,
        "anchors": [list(a) for a in anchors],
        "mode": mode,
        "enforce_ne": enforce_ne,
        "solver": "LSE_LBFGSB_FROB_PRECOND",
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
    if best_gx is not None:
        cert_p = certify_primal_shift(trf, best_gx, enforce_ne=enforce_ne)
        out["best_rigorous_LB"] = float(cert_p["rigorous_LB"])
        out["certified_primal_residuals"] = {k: v for k, v in cert_p.items() if k != "g_tilde"}
        out["witness_z_tilde_orbits"] = [float(v) for v in cert_p["g_tilde"]]
    if final_verify:
        d_chk = verify_dual_witness(trf, out["witness_w_e"], out["witness_y_ne_nonzero"])
        out["verified_dual"] = d_chk
        if "witness_z_tilde_orbits" in out:
            p_chk = verify_primal_witness(trf, out["witness_z_tilde_orbits"], enforce_ne)
            out["verified_primal"] = p_chk
            out["verified_gap"] = float(d_chk["recomputed_UB"] - p_chk["recomputed_LB"])
    tmp_path = out_path + ".tmp"
    with open(tmp_path, "w", encoding="utf-8") as f:
        json.dump(out, f, allow_nan=False)
    os.replace(tmp_path, out_path)
    return out


def run_lse_lbfgsb(
    tag: str,
    n: int,
    anchors: tuple[tuple[int, ...], ...],
    enforce_ne: bool,
    ref: float,
    out_path: str,
    tau_schedule: list[tuple[float, int]],
    init_json: str | None = None,
    init_section: str = "admm",
    maxcor: int = 20,
    log_every: int = 10,
    save_delta: float = 0.25,
    use_fast_maps: bool = True,
):
    t0 = time.time()
    d = len(anchors[0])
    k_step = len(anchors)
    mode = "theta'" if enforce_ne else "theta"
    print(f"=== LSE L-BFGS-B [{tag}] {mode} C_{n}^{d} k={k_step} ref={ref:.10f} ===", flush=True)
    trf = ExactOrbitTransform(n, anchors, verbose=True)
    fm_err = 0.0
    if use_fast_maps and trf.m >= 2000:
        fm_err = install_fast_maps(trf)
        print(f"  [FAST MAP {tag}] err={fm_err:.2e}", flush=True)

    eval_fn, unpack_x, pack_wy = make_lse_evaluator(trf, enforce_ne)
    n_e, n_ne = trf.n_e, trf.n_ne

    # Warm start
    w0 = np.zeros(n_e, dtype=np.float64)
    y0 = np.zeros(n_ne, dtype=np.float64)
    if init_json:
        with open(init_json, "r", encoding="utf-8") as f:
            ck = json.load(f)
        sec = ck[init_section] if init_section and init_section in ck else ck
        w0 = np.array(sec["witness_w_e"], dtype=np.float64)
        assert len(w0) == n_e, f"w_e length mismatch {len(w0)} != {n_e}"
        if enforce_ne and n_ne:
            for k, val in sec.get("witness_y_ne_nonzero", []):
                y0[int(k)] = max(0.0, float(val))
        print(f"  [WARM START] {os.path.basename(init_json)}#{init_section} ||w||={np.linalg.norm(w0):.2f} nnz(y)={np.sum(y0>0)}", flush=True)

    x = pack_wy(w0, y0)
    bounds = [(None, None)] * n_e + ([(0.0, None)] * n_ne if enforce_ne else [])

    # Initial check
    lse0, _, ub0, gx0 = eval_fn(x, tau_schedule[0][0], need_gx=True)
    best_ub = ub0
    best_x = x.copy()
    best_gx = gx0.copy()
    last_saved_ub = ub0
    print(f"  [INIT] tau={tau_schedule[0][0]:.4g} lse={lse0:.8f} RIG_UB={ub0:.8f} (UB-ref={ub0-ref:+.8f})", flush=True)

    hist = []
    tot_fev = 0
    best_primal_lb = -float("inf")
    best_primal_gx = None

    for stage_i, (tau, maxiter) in enumerate(tau_schedule):
        stage_fev = [0]
        stage_t0 = time.time()
        last_log = [0]
        state = {"lse": float("inf"), "ub": float("inf"), "gnorm": float("inf")}

        def obj_jac(z: np.ndarray):
            nonlocal best_ub, best_x, tot_fev, last_saved_ub
            lse, grad, lam_max = eval_fn(z, tau, need_gx=False)
            stage_fev[0] += 1
            tot_fev += 1
            gnorm = float(np.linalg.norm(grad))
            state["lse"] = lse
            state["ub"] = lam_max
            state["gnorm"] = gnorm
            if lam_max < best_ub:
                best_ub = lam_max
                best_x = z.copy()
            if stage_fev[0] == 1 or stage_fev[0] - last_log[0] >= log_every:
                last_log[0] = stage_fev[0]
                el = time.time() - t0
                print(
                    f"  [st={stage_i} tau={tau:.4g} fev={stage_fev[0]:3d}/{tot_fev:4d}] "
                    f"lse={lse:.7f} UB={lam_max:.7f} bestUB={best_ub:.7f} "
                    f"(UB-ref={best_ub-ref:+.6f}) |g|={gnorm:.3e} ({el:.1f}s)",
                    flush=True,
                )
                if best_ub < last_saved_ub - save_delta:
                    bw, by = unpack_x(best_x)
                    save_checkpoint(
                        out_path, trf, tag, n, d, k_step, anchors, enforce_ne, ref, fm_err,
                        best_ub, bw, by, best_primal_gx, hist, el, init_json, final_verify=False,
                    )
                    last_saved_ub = best_ub
                    print(f"    [CKPT saved {os.path.basename(out_path)} bestUB={best_ub:.7f}]", flush=True)
            return lse, grad

        res = minimize(
            obj_jac,
            x,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={
                "maxiter": maxiter,
                "maxcor": maxcor,
                "ftol": 1e-14,
                "gtol": 1e-9,
                "maxls": 25,
            },
        )
        x = res.x
        lse_s, gr_s, ub_s, gx_s = eval_fn(x, tau, need_gx=True)
        if ub_s < best_ub:
            best_ub = ub_s
            best_x = x.copy()
            best_gx = gx_s.copy()
        cert_s = certify_primal_shift(trf, gx_s, enforce_ne=enforce_ne)
        lb_s = cert_s["rigorous_LB"]
        if lb_s > best_primal_lb:
            best_primal_lb = lb_s
            best_primal_gx = gx_s.copy()
        el = time.time() - t0
        rec = {
            "stage": stage_i,
            "tau": float(tau),
            "maxiter": int(maxiter),
            "nit": int(res.nit),
            "nfev": int(res.nfev),
            "tot_fev": int(tot_fev),
            "lse": float(lse_s),
            "stage_UB": float(ub_s),
            "best_UB": float(best_ub),
            "UB_minus_ref": float(best_ub - ref),
            "primal_LB_from_softmax": float(lb_s),
            "best_primal_LB": float(best_primal_lb),
            "grad_norm": float(np.linalg.norm(gr_s)),
            "e_res_x": float(np.max(np.abs(gx_s[trf.n_d : trf.n_d + n_e]))),
            "min_ne_x": float(np.min(gx_s[trf.n_d + n_e :])) if n_ne else 0.0,
            "status": str(res.message),
            "stage_s": round(time.time() - stage_t0, 2),
            "elapsed_s": round(el, 2),
        }
        hist.append(rec)
        print(
            f"  [END st={stage_i} tau={tau:.4g}] nit={res.nit} nfev={res.nfev} "
            f"lse={lse_s:.7f} UB={ub_s:.7f} bestUB={best_ub:.7f} "
            f"softLB={lb_s:.6f} e={rec['e_res_x']:.2e} minNE={rec['min_ne_x']:+.2e} "
            f"msg={res.message} ({el:.1f}s)",
            flush=True,
        )
        bw, by = unpack_x(best_x)
        save_checkpoint(
            out_path, trf, tag, n, d, k_step, anchors, enforce_ne, ref, fm_err,
            best_ub, bw, by, best_primal_gx, hist, el, init_json, final_verify=False,
        )
        last_saved_ub = best_ub

    # Final full verification
    bw, by = unpack_x(best_x)
    el = time.time() - t0
    out = save_checkpoint(
        out_path, trf, tag, n, d, k_step, anchors, enforce_ne, ref, fm_err,
        best_ub, bw, by, best_primal_gx, hist, el, init_json, final_verify=True,
    )
    vub = out["verified_dual"]["recomputed_UB"]
    vlb = out.get("verified_primal", {}).get("recomputed_LB", float("nan"))
    print(
        f"=== DONE [{tag}] {mode}: VERIFIED UB={vub:.8f} (UB-ref={vub-ref:+.8f}) "
        f"LB={vlb:.8f} elapsed={el:.1f}s -> {out_path} ===",
        flush=True,
    )
    return out


def parse_schedule(s: str) -> list[tuple[float, int]]:
    out = []
    for part in s.split(","):
        t, it = part.split(":")
        out.append((float(t), int(it)))
    return out


def parse_anchors(s: str) -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(int(x) for x in grp.split(",")) for grp in s.split(";"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", type=str, required=True)
    ap.add_argument("--n", type=int, default=7)
    ap.add_argument("--anchors", type=str, required=True, help="e.g. 0,0,0,0,0;0,0,0,0,3")
    ap.add_argument("--enforce_ne", action="store_true")
    ap.add_argument("--schedule", type=str, default="0.5:80,0.1:80,0.02:80,0.005:80")
    ap.add_argument("--init_json", type=str, default=None)
    ap.add_argument("--init_section", type=str, default="admm")
    ap.add_argument("--maxcor", type=int, default=20)
    ap.add_argument("--log_every", type=int, default=10)
    ap.add_argument("--save_delta", type=float, default=0.5)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    anc = parse_anchors(args.anchors)
    d = len(anc[0])
    k = len(anc)
    ref = vartheta_cn(args.n) ** d - float(k)
    sched = parse_schedule(args.schedule)
    run_lse_lbfgsb(
        tag=args.tag,
        n=args.n,
        anchors=anc,
        enforce_ne=args.enforce_ne,
        ref=ref,
        out_path=args.out,
        tau_schedule=sched,
        init_json=args.init_json,
        init_section=args.init_section,
        maxcor=args.maxcor,
        log_every=args.log_every,
        save_delta=args.save_delta,
    )


if __name__ == "__main__":
    main()
