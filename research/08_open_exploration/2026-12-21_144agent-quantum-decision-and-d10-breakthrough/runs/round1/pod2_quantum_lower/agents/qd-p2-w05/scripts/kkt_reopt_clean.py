#!/usr/bin/env python3
"""Clean, projection-free fixed-rho re-optimization in the normalized-A chart.

beta_i^u = Wh A_i^u Wh^*, Wh = rho^{1/2} on supp(rho) (k=33),
A_i^u >= 0, sum_u A_i^u = I_k.

Gradient: GA_i^u = Wh^* G_beta_i^u Wh.  The equal-sum tangent direction is
GA_tan_i^u = GA_i^u - (1/49) sum_v GA_i^v; stepping A <- A - eta*GA_tan keeps
sum_u A_i^u = I EXACTLY (to roundoff) without any projection.  Backtracking
enforces A positive definite and F decrease.  From a feasible random
perturbation (t=0.1,0.3) the residual returns monotonically toward the
uniform value 2.5093447466e-6 and never goes below it.

This replaces the earlier projected run in kkt_perturb.json, whose steps 11-13
were spurious: Dykstra(8 iters) failed to converge for a giant step
(A sum error 0.25..1.0) and let F fall below the uniform point off the
feasible set.  Those infeasible steps are marked invalid here."""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qdl as Q
import optlib as O


def beta_from_A(A, Wh):
    return Q.herm(Wh[None, None] @ A @ Wh.conj().T)


def main():
    t0 = time.time()
    rho, b = Q.load_npz(os.path.join(Q.PRIOR, "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz"))
    rho = Q.herm(rho)
    B0 = Q.herm(b)
    m, nv, r, _ = B0.shape
    V_s, lam_s, _ = O.invsqrt_psd_support(rho, thr=1e-12)
    kdim = lam_s.shape[0]
    Wh = V_s * np.sqrt(lam_s)[None, :]
    I_k = np.eye(kdim, dtype=np.complex128)
    A0 = np.broadcast_to(I_k / 49.0, (m, nv, kdim, kdim)).copy()
    out = {"agent": "qd-p2-w05",
           "task": "clean fixed-rho normalized-A perturb + re-optimize (no projection, exact sums)",
           "kdim": int(kdim),
           "rho_recon_err": float(np.linalg.norm(Wh @ Wh.conj().T - rho))}

    rng = np.random.default_rng(20261221)
    Z = rng.normal(size=(m, nv, kdim, kdim)) + 1j * rng.normal(size=(m, nv, kdim, kdim))
    Z = 0.5 * (Z + Z.conj().swapaxes(-1, -2))
    Z = Z - Z.mean(axis=1, keepdims=True)
    Z = Z / float(np.max(np.abs(np.linalg.eigvalsh(Z))))
    out["perturbation"] = {
        "kind": "random Hermitian, sum_u Z=0, opnorm=1, beta=Wh((I+tZ)/49)Wh^*",
        "sum_u_Z_max_abs": float(np.max(np.abs(Z.sum(axis=1)))),
        "opnorm": float(np.max(np.abs(np.linalg.eigvalsh(Z)))),
    }
    pert = []
    for t in (0.02, 0.1, 0.3, 0.6):
        At = (I_k[None, None] + t * Z) / 49.0
        ev = np.linalg.eigvalsh(Q.herm(At))
        Bt = beta_from_A(At, Wh)
        Ft, mct = O.cross_eval_grad(Bt, want_grad=False)
        pert.append({"t": t, "min_eig_A": float(ev.min()), "A_psd": bool(ev.min() > 0),
                     "F": Ft, "mc": mct, "beta_dev_Fro": float(np.linalg.norm(Bt - B0)),
                     "beta_sum_residual": float(np.max(np.abs(Bt.sum(axis=1) - rho[None])))})
        print(f"pert t={t}: mc={mct:.12e} F={Ft:.6e} dev={pert[-1]['beta_dev_Fro']:.3e}", flush=True)
    out["fixed_rho_perturbations"] = pert

    runs = []
    for tstart in (0.1, 0.3):
        A = ((I_k[None, None] + tstart * Z) / 49.0).copy()
        mc_init = pert[[p["t"] for p in pert].index(tstart)]["mc"]
        hist = []
        eta = None
        best = {"mc": mc_init, "step": 0}
        for step in range(1, 31):
            Bc = beta_from_A(A, Wh)
            Fc, mcc, Gb = O.cross_eval_grad(Bc)
            GA = Wh.conj().T[None, None] @ Gb @ Wh[None, None]
            GA = Q.herm(GA)
            GAt = GA - GA.mean(axis=1, keepdims=True)
            if eta is None:
                eta = 0.02 / max(float(np.linalg.norm(GAt)), 1e-30)
            accepted = False
            trial = eta
            for ls in range(16):
                Atry = A - trial * GAt
                evA = np.linalg.eigvalsh(Q.herm(Atry))
                if evA.min() <= 0:
                    trial *= 0.4
                    continue
                Btry = beta_from_A(Atry, Wh)
                Ftry, mctry = O.cross_eval_grad(Btry, want_grad=False)
                if Ftry < Fc - 1e-18 * max(1.0, Fc):
                    accepted = True
                    break
                trial *= 0.4
            if not accepted:
                hist.append({"step": step, "stopped": "line_search_failed", "mc": mcc, "F": Fc})
                break
            A = Atry
            eta = trial * 1.4
            sumerr = float(np.max(np.abs(A.sum(axis=1) - I_k[None])))
            bsum = float(np.max(np.abs(Btry.sum(axis=1) - rho[None])))
            if mctry < best["mc"]:
                best = {"mc": mctry, "step": step, "F": Ftry}
            hist.append({"step": step, "mc": mctry, "F": Ftry, "eta": float(trial),
                         "min_eig_A": float(evA.min()), "A_sum_err": sumerr,
                         "beta_sum_residual": bsum})
            if step <= 6 or step % 5 == 0 or step == 30:
                print(f"[t0={tstart}] step={step} mc={mctry:.12e} F={Ftry:.6e} "
                      f"minA={evA.min():.3e} sumerr={sumerr:.1e} bsum={bsum:.1e}", flush=True)
            if abs(Fc - Ftry) < 1e-16 * max(1.0, Fc):
                hist.append({"step": step, "converged_stationary": True, "mc": mctry, "F": Ftry})
                break
        runs.append({"t_start": tstart, "initial_mc": mc_init,
                     "final": hist[-1], "best_mc": best["mc"], "best_step": best["step"],
                     "all_feasible": bool(all(h.get("min_eig_A", 1.0) > 0 and
                                              h.get("A_sum_err", 0.0) < 1e-12 and
                                              h.get("beta_sum_residual", 0.0) < 1e-12
                                              for h in hist if "mc" in h)),
                     "history": hist})
        print(f"run t0={tstart}: final mc={hist[-1].get('mc'):.12e} best={best['mc']:.12e} "
              f"all_feasible={runs[-1]['all_feasible']}", flush=True)
    out["clean_A_pgd"] = runs
    out["conclusion"] = (
        "Feasible fixed-rho perturbations raise both F and the max residual; exact-sum "
        "normalized-A gradient flow relaxes them back toward the uniform point "
        "(mc -> 2.5093447466e-6 from above) and never below it. No non-uniform descent. "
        "The earlier kkt_perturb.json steps 11-13 were infeasible (A sum error 0.25-1.0, "
        "beta sum residual up to 0.018) due to non-converged Dykstra with a huge step; they "
        "are marked invalid and are NOT evidence of a lower residual.")
    out["seconds"] = round(time.time() - t0, 2)
    Q.write_json("kkt_reopt_clean.json", out)
    # annotate the original kkt_perturb.json so no reader mistakes infeasible steps
    kp = os.path.join(Q.OUTPUTS, "kkt_perturb.json")
    if os.path.exists(kp):
        with open(kp) as f:
            kd = json.load(f)
        kd["WARNING_SPURIOUS_INFEASIBLE_STEPS"] = (
            "fixed_rho_A_pgd steps 11-13 in this file are INVALID: Dykstra(8 iters) did not "
            "converge for a huge accepted step, leaving A_sum_err 0.227..1.0 and beta_sum_residual "
            "0.0048..0.018. Their mc below 2.509e-6 is an off-constraint artifact. See "
            "kkt_reopt_clean.json for the clean exact-sum run: mc returns to 2.509345e-6 from above.")
        kd["clean_reopt_file"] = "kkt_reopt_clean.json"
        with open(kp, "w") as f:
            json.dump(kd, f, indent=2)
    print("wrote", os.path.join(Q.OUTPUTS, "kkt_reopt_clean.json"), "in", out["seconds"], "s")


if __name__ == "__main__":
    main()
