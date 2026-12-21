#!/usr/bin/env python3
"""Round-2 W11: short high-precision L-BFGS-B polish of round1 W05 r=5 best
and W02 r=3 PGD candidates in the exact-sum general-POVM parametrisation.

Objectives (analytic gradients; validated in r2lib):
  A     : W05 O_A = 2 sum_{i<j,u~v} ||A_i^u rho A_j^v||_F^2
  beta2 : sum_{i<j,u~v} ||beta_i^u beta_j^v||_F^2  (matches verifier cross residual)
  trace : 2 sum_{i<j,u~v} Tr(beta_i^u beta_j^v)    (block-frame Fo)
Writes outputs/lbfgs_results.json incrementally and saves improved candidates
under outputs/arrays/ with manifests + independent common.verify_ensemble.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r2lib as RT
import w11lib as WL
import w05_searchlib as SL

OUT = WL.OUT_DIR
LOG = WL.LOG_DIR
SOURCES = [
    ("w05_r5_best", RT.R1_LOWER / "lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz"),
    ("w02_r3_uniform", RT.R1_LOWER / "lq-p4l-w02/outputs/ap_dr/pgd_r3_uniform_s0_final.npz"),
    ("w02_r3_free", RT.R1_LOWER / "lq-p4l-w02/outputs/ap_dr/pgd_r3_free_s0_final.npz"),
    ("w05_r4_real", RT.R1_LOWER / "lq-p4l-w05/outputs/candidates/povm_4_real_best.npz"),
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ARRAY_DIR = WL.ARRAY_DIR
    ARRAY_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT / "lbfgs_results.json"
    logf = open(LOG / "polish_lbfgs.log", "w")
    results = []

    def emit():
        with open(out_path, "w") as fh:
            json.dump(WL.jsonable({
                "description": "R2 W11 L-BFGS-B exact-sum POVM polish from round1 candidates",
                "runs": results, "updated": time.time()}), fh, indent=2)
        logf.flush()

    for name, path in SOURCES:
        z = np.load(path)
        rho = z["rho"]
        beta = z["betas"]
        bm0 = WL.beta_metrics(beta, rho)
        vc0 = RT.c7sq.verify_ensemble(0.5 * (rho + rho.conj().T), beta, tol=1e-12)
        base = {
            "source": name, "path": str(path),
            "baseline_common_metric": vc0["residual_metric"],
            "baseline_cross": vc0["cross_product_fro_max"],
            "baseline_sum": vc0["sum_residual"],
            "baseline_Fo_trace": bm0["Fo_trace"],
            "r": int(beta.shape[2]),
        }
        print(f"=== {name} r={base['r']} base cross={base['baseline_cross']:.4e} "
              f"sum={base['baseline_sum']:.2e} Fo={base['baseline_Fo_trace']:.5g}", flush=True)
        logf.write(f"=== {name} r={base['r']} base cross={base['baseline_cross']:.4e} "
                   f"sum={base['baseline_sum']:.2e} Fo={base['baseline_Fo_trace']:.5g}\n")
        try:
            params, p0, lam, A0, brot, vals, serr = RT.povm_pack_from_candidate(beta, rho)
        except Exception as e:
            print(" pack failed", e, flush=True)
            base["pack_error"] = str(e)
            results.append(base)
            emit()
            continue
        best = dict(base)
        best["prefix"] = None
        p_best = None
        for kind in ("A", "beta2", "trace"):
            pstart = p0 if kind == "A" else params.from_A(A0, lam)
            # for non-A kinds start from best previous solution if available
            if p_best is not None and kind != "A":
                pstart = p_best
            t0 = time.time()

            def fun(p):
                return RT.povm_objective_grad(p, params, kind=kind, W4=None)

            O0, _ = fun(pstart)
            maxit = {"A": 70, "beta2": 70, "trace": 25}[kind]
            maxfun = {"A": 260, "beta2": 260, "trace": 100}[kind]
            if base["r"] >= 4:
                maxit = max(20, maxit // 2)
                maxfun = max(80, maxfun // 2)
            res = minimize(fun, pstart, jac=True, method="L-BFGS-B",
                           options={"maxiter": maxit, "maxfun": maxfun, "ftol": 1e-16,
                                    "gtol": 1e-11, "maxcor": 30, "maxls": 30})
            p = res.x
            L, lam_f, X, Ys, eigs, Af = RT._forward(p, params)
            s = np.sqrt(lam_f).astype(np.float64)
            betaf = Af * s[None, None, :, None] * s[None, None, None, :]
            rhof = np.diag(lam_f.astype(np.complex128))
            vc = RT.c7sq.verify_ensemble(rhof, betaf, tol=1e-12)
            bm = WL.beta_metrics(betaf, rhof)
            rec = {
                "source": name, "kind": kind, "r": base["r"],
                "O_start": float(O0), "O_end": float(res.fun),
                "nit": int(getattr(res, "nit", -1)), "nfev": int(getattr(res, "nfev", -1)),
                "status": int(res.status), "message": str(res.message)[:120],
                "elapsed_sec": float(time.time() - t0),
                "cross_product_fro_max": vc["cross_product_fro_max"],
                "sum_residual": vc["sum_residual"],
                "min_eig_beta": vc["min_eig_beta"],
                "min_eig_rho": vc["min_eig_rho"],
                "residual_metric": vc["residual_metric"],
                "feasible_numeric_1e-12": vc["feasible_numeric_1e-12"],
                "Fo_trace": bm["Fo_trace"],
                "normalized_cross_max": float(RT.WL and np.nan),
                "lam": [float(x) for x in lam_f],
            }
            # normalized cross residual
            norms = np.sqrt(np.sum(np.abs(betaf) ** 2, axis=(2, 3)))
            worst = 0.0
            for i in range(11):
                for j in range(i + 1, 11):
                    Z = np.einsum("pac,pcb->pab", betaf[i][WL.CONF_U], betaf[j][WL.CONF_V], optimize=True)
                    nz = np.sqrt(np.sum(np.abs(Z) ** 2, axis=(1, 2)))
                    den = norms[i][WL.CONF_U] * norms[j][WL.CONF_V]
                    ok = den > 0
                    if np.any(ok):
                        worst = max(worst, float(np.max(nz[ok] / den[ok])))
            rec["normalized_cross_max"] = worst
            print(f"  kind={kind} O {rec['O_start']:.4e}->{rec['O_end']:.4e} "
                  f"cross={rec['cross_product_fro_max']:.4e} sum={rec['sum_residual']:.2e} "
                  f"Fo={rec['Fo_trace']:.5g} nit={rec['nit']} t={rec['elapsed_sec']:.1f}s", flush=True)
            logf.write(f"  kind={kind} O {rec['O_start']:.4e}->{rec['O_end']:.4e} "
                       f"cross={rec['cross_product_fro_max']:.4e} sum={rec['sum_residual']:.2e} "
                       f"Fo={rec['Fo_trace']:.5g} norm={worst:.4g} nit={rec['nit']}\n")
            if rec["cross_product_fro_max"] < best["baseline_cross"]:
                prefix = f"r2_lbfgs_{name}_{kind}"
                meta = {"method": f"exact-sum POVM L-BFGS-B polish kind={kind}",
                        "source": str(path), "r": base["r"], "kind": kind,
                        "O_start": rec["O_start"], "O_end": rec["O_end"],
                        "common_verify": {k: vc[k] for k in (
                            "sum_residual", "cross_product_fro_max", "residual_metric",
                            "min_eig_rho", "min_eig_beta", "feasible_numeric_1e-12")},
                        "Fo_trace": bm["Fo_trace"], "lam": rec["lam"]}
                man = RT.save_candidate(prefix, rhof, betaf, meta)
                rec["prefix"] = prefix
                rec["manifest"] = man["npz"].replace(".npz", ".manifest.json")
                best = dict(base)
                best.update({k: rec[k] for k in ("cross_product_fro_max", "sum_residual",
                                                 "residual_metric", "Fo_trace", "feasible_numeric_1e-12")})
                best["baseline_common_metric"] = base["baseline_common_metric"]
                best["baseline_cross"] = base["baseline_cross"]
                best["prefix"] = prefix
                best["best_kind"] = kind
                best["manifest"] = rec["manifest"]
                p_best = p.copy()
            results.append(rec)
            emit()
        # summary record for source
        summary = dict(base)
        if best.get("prefix"):
            summary.update({"improved": True,
                            "best_cross": best["cross_product_fro_max"],
                            "best_sum": best["sum_residual"],
                            "best_Fo_trace": best["Fo_trace"],
                            "best_kind": best["best_kind"],
                            "best_prefix": best["prefix"],
                            "best_manifest": best["manifest"]})
        else:
            summary["improved"] = False
        results.append(summary)
        emit()
        logf.write(f"summary {json.dumps(WL.jsonable(summary))}\n")
        logf.flush()
        print("SUMMARY", summary.get("improved"), summary.get("best_cross"), flush=True)
    logf.close()


if __name__ == "__main__":
    main()
