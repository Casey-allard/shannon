#!/usr/bin/env python3
"""Riemannian L-BFGS on the PSD-factor manifold of feasible m=11 ensembles.

Manifold M = S(||L||_F=1) x St(49r,r)^11  (see engine.py)
    beta_i^u = L V_i^{u*} V_i^u L^dag ,   rho = L L^dag .
PSD and equal message sums hold by construction.

Objective: F = sum_{i<j} sum_{conf (u,v)} ||beta_i^u beta_j^v||_F^2.
Gradient: analytic (engine.obj_grad), verified by finite differences.
Steps: Riemannian L-BFGS two-loop recursion with orthogonal-projection vector
transport, polar retraction on each Stiefel factor and radial retraction on L,
Armijo backtracking line search.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

import common_paths as CP
import engine as E


def inner(L1, V1, L2, V2):
    return float(np.real(np.vdot(L1, L2)) + np.real(np.vdot(V1, V2)))


def transport(L, Vs, Lto, Vto, dL, dVs):
    """Orthogonal projection of ambient (dL,dVs) to tangent at (Lto,Vto)."""
    pL = E.project_L_tangent(Lto, dL)
    pV = np.empty_like(dVs)
    for i in range(Vto.shape[0]):
        pV[i] = E.project_v_tangent(Vto[i], dVs[i])
    return pL, pV


def save_best(tag, L, Vs, rec, best_kind="mc"):
    rho = E.rho_of(L)
    F, mc, gL, gVs, b = E.obj_grad(L, Vs, need_mc=True)
    dg = E.diagnostics_from_betas(b, rho)
    d = rec["d"]
    path = CP.OUT / "best" / f"{tag}_best.npz"
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, rho=rho, betas=b, L=L, Vs=Vs)
    # also standalone seed-style arrays
    arrpath = CP.OUT / "best" / f"{tag}_best_arrays.npz"
    np.savez_compressed(arrpath, rho=rho, betas=b)
    rec["best_saved"] = {
        "at_iter": rec.get("best_iter"),
        "F": F, "mc": mc, "diag": dg,
        "npz": str(path.relative_to(CP.AGENT)),
        "npz_sha256": CP.sha_file(path),
        "arrays_npz": str(arrpath.relative_to(CP.AGENT)),
        "arrays_sha256": CP.sha_file(arrpath),
        "rho_hash": CP.c7sq.hash_array(rho),
        "betas_hash": CP.c7sq.hash_array(b),
    }
    return path


def run(d, maxiter=200, m_mem=15, mc_every=5, tag=None, out_json=None,
        alpha0=1.0, c1=1e-4, tol_g=1e-16):
    tag = tag or f"rlbfgs_d{d}"
    z = np.load(CP.OUT / "init" / f"gc_state_d{d}.npz")
    L = z["L"].astype(np.complex128)
    Vs = z["Vs"].astype(np.complex128)
    r = L.shape[0]
    t0 = time.time()
    F, mc, gL, gVs, b = E.obj_grad(L, Vs, need_mc=True)
    dg = E.diagnostics_from_betas(b, E.rho_of(L))
    gnorm = float(np.sqrt(np.linalg.norm(gL) ** 2 + np.linalg.norm(gVs) ** 2))
    rec = {
        "agent": "qd-p2-w02",
        "method": "Riemannian L-BFGS on PSD-factor manifold (Stiefel^11 x sphere) with equal sums by construction",
        "d": int(d), "r": int(r),
        "maxiter": int(maxiter), "memory": int(m_mem),
        "init": {"F": F, "mc": mc, "grad_norm": gnorm, "diag": dg,
                 "gL_norm": float(np.linalg.norm(gL)),
                 "gV_norm": float(np.linalg.norm(gVs))},
        "history": [],
    }
    best = {"mc": mc, "F": F, "L": L.copy(), "Vs": Vs.copy(), "iter": 0}
    best_mc = {"mc": mc, "F": F, "L": L.copy(), "Vs": Vs.copy(), "iter": 0,
               "betas": b.copy()}
    ckdir = CP.OUT / "checkpoints"
    ckdir.mkdir(parents=True, exist_ok=True)
    latest_state_path = ckdir / f"{tag}_latest_state.npz"
    best_state_path = CP.OUT / "best" / f"{tag}_best.npz"
    best_arrays_path = CP.OUT / "best" / f"{tag}_best_arrays.npz"
    (CP.OUT / "best").mkdir(parents=True, exist_ok=True)
    memory = []
    alpha_prev = float(alpha0)
    stop_reason = "maxiter"
    mc_out = None
    it = 0
    for it in range(1, maxiter + 1):
        gnorm = float(np.sqrt(np.linalg.norm(gL) ** 2 + np.linalg.norm(gVs) ** 2))
        if gnorm < tol_g:
            stop_reason = "grad_tol"
            break
        # --- two-loop L-BFGS on tangent space ---
        if len(memory) == 0:
            dL = -gL
            dVs = -gVs
        else:
            qL = gL.copy()
            qV = gVs.copy()
            alphas = []
            for (sL, sV, yL, yV) in reversed(memory):
                sy = inner(sL, sV, yL, yV)
                a = inner(sL, sV, qL, qV) / sy
                qL = qL - a * yL
                qV = qV - a * yV
                alphas.append(a)
            sL, sV, yL, yV = memory[-1]
            yy = inner(yL, yV, yL, yV)
            gamma = inner(sL, sV, yL, yV) / max(yy, 1e-300)
            rL = gamma * qL
            rV = gamma * qV
            for (sL, sV, yL, yV), a in zip(memory, reversed(alphas)):
                sy = inner(sL, sV, yL, yV)
                bb = inner(yL, yV, rL, rV) / sy
                rL = rL + (a - bb) * sL
                rV = rV + (a - bb) * sV
            dL = -rL
            dVs = -rV
        gd = inner(gL, gVs, dL, dVs)
        if not np.isfinite(gd) or gd >= 0:
            memory = []
            dL = -gL
            dVs = -gVs
            gd = inner(gL, gVs, dL, dVs)
        # --- backtracking line search ---
        alpha = alpha_prev if it > 1 else float(alpha0)
        accepted = False
        ls_trials = 0
        Fn = mc_n = None
        for ls_trials in range(1, 61):
            Ln, Vn = E.retract(L, Vs, dL, dVs, alpha)
            Fn, _, gLn, gVn, bn = E.obj_grad(Ln, Vn, need_mc=False)
            ls_trials = ls_trials
            if np.isfinite(Fn) and Fn <= F + c1 * alpha * gd:
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            stop_reason = "line_search_failed"
            rec["line_search_fail_alpha"] = float(alpha)
            break
        # transported memory update
        sL, sV = transport(L, Vs, Ln, Vn, alpha * dL, alpha * dVs)
        gL_old_t, gVs_old_t = transport(L, Vs, Ln, Vn, gL, gVs)
        yL = gLn - gL_old_t
        yV = gVn - gVs_old_t
        # re-project y to tangent (both terms tangent already, numerical drift tiny)
        sy = inner(sL, sV, yL, yV)
        if sy > 1e-30 and np.isfinite(sy):
            memory.append((sL, sV, yL, yV))
            if len(memory) > m_mem:
                memory.pop(0)
        else:
            memory = []
        # accept
        F_old = F
        L, Vs, F, gL, gVs, b = Ln, Vn, Fn, gLn, gVn, bn
        # checkpoint EVERY accepted improvement (overwrite latest state)
        np.savez(latest_state_path, L=L, Vs=Vs, rho=E.rho_of(L), iter=np.int64(it),
                 F=np.float64(F))
        alpha_prev = min(1.0, alpha * 2.0)
        will_mc = (it % mc_every == 0) or (it == 1) or (it == maxiter)
        mc_out = None
        if will_mc:
            mc_out = E.obj_grad(L, Vs, need_mc=True)
            mc = mc_out[1]
            b_mc = mc_out[4]
            if mc < best_mc["mc"]:
                best_mc = {"mc": float(mc), "F": float(F), "L": L.copy(),
                           "Vs": Vs.copy(), "iter": int(it), "betas": b_mc.copy()}
                np.savez(best_state_path, L=best_mc["L"], Vs=best_mc["Vs"],
                         rho=E.rho_of(best_mc["L"]), betas=best_mc["betas"],
                         F=np.float64(best_mc["F"]), mc=np.float64(best_mc["mc"]),
                         iter=np.int64(it))
                np.savez(best_arrays_path, rho=E.rho_of(best_mc["L"]),
                         betas=best_mc["betas"])
        else:
            mc = float("nan")
        gnorm = float(np.sqrt(np.linalg.norm(gL) ** 2 + np.linalg.norm(gVs) ** 2))
        h = {
            "iter": it, "F": float(F), "dF": float(F - F_old),
            "mc": float(mc) if np.isfinite(mc) else None,
            "grad_norm": gnorm,
            "gL_norm": float(np.linalg.norm(gL)),
            "gV_norm": float(np.linalg.norm(gVs)),
            "alpha": float(alpha), "ls_trials": int(ls_trials),
            "directional_derivative": float(gd),
            "mem": len(memory),
            "elapsed_s": round(time.time() - t0, 2),
        }
        rec["history"].append(h)
        if it % 5 == 0 or it == 1 or it == maxiter:
            print(f"d={d} it={it} F={F:.6e} dF={F-F_old:.2e} mc={h['mc']} "
                  f"gnorm={gnorm:.3e} alpha={alpha:.3g} ls={ls_trials} mem={len(memory)} "
                  f"t={h['elapsed_s']:.1f}s", flush=True)
        # track best by F (and save occasionally)
        if F < best["F"]:
            best.update({"F": F, "L": L.copy(), "Vs": Vs.copy(), "iter": it,
                         "mc": mc if np.isfinite(mc) else best["mc"]})
        if it % 25 == 0:
            rec["interim_seconds"] = round(time.time() - t0, 2)
            rec["current_F"] = float(F)
            rec["current_mc"] = float(mc) if np.isfinite(mc) else None
            rec["best_mc_so_far"] = float(best_mc["mc"])
            rec["best_mc_iter"] = int(best_mc["iter"])
            rec["latest_state_npz"] = str(latest_state_path.relative_to(CP.AGENT))
            if out_json:
                CP.write_json(out_json, rec)
        if it % 5 == 0:
            rec["interim_seconds"] = round(time.time() - t0, 2)
            rec["current_F"] = float(F)
            rec["current_mc"] = float(mc) if np.isfinite(mc) else None
            rec["best_mc_so_far"] = float(best_mc["mc"])
            rec["best_mc_iter"] = int(best_mc["iter"])
            if out_json:
                CP.write_json(out_json, rec)
    # final: evaluate mc of the last iterate and save whichever has smallest mc
    if not np.isfinite(mc) or mc_out is None:
        mc_out = E.obj_grad(L, Vs, need_mc=True)
        mc = mc_out[1]
        b_mc = mc_out[4]
    if mc < best_mc["mc"]:
        best_mc = {"mc": float(mc), "F": float(F), "L": L.copy(),
                   "Vs": Vs.copy(), "iter": int(it), "betas": b_mc.copy()}
    np.savez(best_state_path, L=best_mc["L"], Vs=best_mc["Vs"],
             rho=E.rho_of(best_mc["L"]), betas=best_mc["betas"],
             F=np.float64(best_mc["F"]), mc=np.float64(best_mc["mc"]),
             iter=np.int64(best_mc["iter"]))
    np.savez(best_arrays_path, rho=E.rho_of(best_mc["L"]),
             betas=best_mc["betas"])
    rec["best_iter"] = int(best_mc["iter"])
    rec["best_mc_iter"] = int(best_mc["iter"])
    rec["best_F_at_best_mc"] = float(best_mc["F"])
    rec["best_mc"] = float(best_mc["mc"])
    rec["best_saved"] = {
        "at_iter": int(best_mc["iter"]),
        "F": float(best_mc["F"]),
        "mc": float(best_mc["mc"]),
        "diag": E.diagnostics_from_betas(best_mc["betas"], E.rho_of(best_mc["L"])),
        "npz": str(best_state_path.relative_to(CP.AGENT)),
        "npz_sha256": CP.sha_file(best_state_path),
        "arrays_npz": str(best_arrays_path.relative_to(CP.AGENT)),
        "arrays_sha256": CP.sha_file(best_arrays_path),
        "rho_hash": CP.c7sq.hash_array(E.rho_of(best_mc["L"])),
        "betas_hash": CP.c7sq.hash_array(best_mc["betas"]),
        "latest_state_npz": str(latest_state_path.relative_to(CP.AGENT)),
        "latest_state_sha256": CP.sha_file(latest_state_path),
    }
    # final diagnostics at last iterate
    rho_f = E.rho_of(L)
    dgf = E.diagnostics_from_betas(b, rho_f)
    rec["final_iterate"] = {"F": float(F), "mc": float(mc), "grad_norm": float(gnorm), "diag": dgf}
    rec["stop_reason"] = stop_reason
    rec["elapsed_s"] = round(time.time() - t0, 2)
    # independent verifier on best arrays
    ver = CP.c7sq.verify_ensemble(E.rho_of(best_mc["L"]), best_mc["betas"])
    rec["verify_ensemble_best"] = ver
    if out_json:
        CP.write_json(out_json, rec)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--maxiter", type=int, default=200)
    ap.add_argument("--m", type=int, default=15)
    ap.add_argument("--mc_every", type=int, default=5)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    tag = args.tag or f"rlbfgs_d{args.d}"
    out_json = CP.OUT / "runs" / f"{tag}.json"
    rec = run(args.d, args.maxiter, args.m, args.mc_every, tag, out_json)
    print(f"SUMMARY d={args.d} stop={rec['stop_reason']} best_iter={rec['best_iter']} "
          f"F={rec['best_saved']['F']:.6e} mc={rec['best_saved']['mc']:.6e} "
          f"verify_res={rec['verify_ensemble_best']['residual_metric']:.6e} "
          f"mineigb={rec['best_saved']['diag']['min_eig_betas']:.2e} "
          f"sumres={rec['best_saved']['diag']['sum_residual_max_abs']:.2e} "
          f"elapsed={rec['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
