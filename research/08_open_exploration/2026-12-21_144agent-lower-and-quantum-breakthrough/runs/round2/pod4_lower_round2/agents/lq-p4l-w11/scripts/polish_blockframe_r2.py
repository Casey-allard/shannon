#!/usr/bin/env python3
"""Round-2 W11: block-frame K=r continuation polish from round1 W11 best
arrays (r=3..8), plus beta->blockframe warm starts from round1 W05 r5 and
W02 r3 candidates.  Also checks conversions of W07 s=2 r=9..12 and runs
short high-rank warm continuations r=9,10 where cheap.
Writes outputs/blockframe_results.json incrementally; saves improved
candidates+manifests and runs common.verify_ensemble.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r2lib as RT
import w11lib as WL

R1W11 = RT.R1_LOWER / "lq-p4l-w11/outputs/arrays"
SOURCES = {
    3: R1W11 / "blockframe_r3_K3_warm_seed20265021.npz",
    4: R1W11 / "blockframe_r4_K2_warm_seed20265921.npz",
    5: R1W11 / "blockframe_r5_K5_warm_seed20267221.npz",
    6: R1W11 / "blockframe_r6_K2_warm_seed20267921.npz",
    7: R1W11 / "blockframe_r7_K7_warm_seed20269421.npz",
    8: R1W11 / "blockframe_r8_K4_warm_seed20270121.npz",
}


def Q_from_A(A):
    m, nv, r, _ = A.shape
    Q = np.zeros_like(A, dtype=np.complex128)
    for i in range(m):
        for u in range(nv):
            B = 0.5 * (A[i, u] + A[i, u].conj().T)
            mu, V = np.linalg.eigh(B)
            mu = np.clip(mu, 0.0, None)
            Q[i, u] = (V * np.sqrt(mu)[None, :]) @ V.conj().T
    return Q


def metrics_from_Q(Q, theta):
    m, nv, K, r = Q.shape
    beta, rho, A, lam = RT.blockframe_to_beta(Q, theta)
    rho = 0.5 * (rho + rho.conj().T)
    vc = RT.c7sq.verify_ensemble(rho, beta, tol=1e-12)
    bm = WL.beta_metrics(beta, rho)
    return beta, rho, A, lam, vc, bm


def main():
    OUT = WL.OUT_DIR
    ARRAY_DIR = WL.ARRAY_DIR
    LOG = WL.LOG_DIR
    OUT.mkdir(parents=True, exist_ok=True)
    ARRAY_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT / "blockframe_results.json"
    logf = open(LOG / "polish_blockframe.log", "w")
    recs = []
    summaries = []

    def emit():
        with open(out_path, "w") as fh:
            json.dump(WL.jsonable({
                "description": "R2 W11 block-frame K=r continuation polish",
                "runs": recs, "summaries": summaries, "updated": time.time()}), fh, indent=2)
        logf.flush()

    for r, path in SOURCES.items():
        z = np.load(path)
        A = z["A"]; rho = z["rho"]
        Q0 = Q_from_A(A)
        lam0 = np.real(np.diag(rho)).astype(np.float64)
        th0 = np.log(np.maximum(lam0, 1e-300)); th0 -= th0.max()
        # check Q orthonormal and Fo
        Qf = Q0.reshape(11, WL.NV * r, r)
        qerr = float(np.max(np.abs(np.einsum("mki,mkj->mij", Qf.conj(), Qf) - np.eye(r)[None])))
        Fo0, _, _, _ = WL.blockframe_Fo_grad(Q0, th0)
        beta0, rho0, A0, lam00, vc0, bm0 = metrics_from_Q(Q0, th0)
        print(f"=== r={r} source Fo={Fo0:.6g} cross={vc0['cross_product_fro_max']:.4e} qerr={qerr:.2e}", flush=True)
        logf.write(f"=== r={r} source Fo={Fo0:.6g} cross={vc0['cross_product_fro_max']:.4e} qerr={qerr:.2e}\n")
        steps = 260 if r <= 5 else (180 if r <= 7 else 140)
        res = WL.blockframe_adam(Q0, th0, steps=steps, lr=0.003, lr_final=1e-6,
                                 beta1=0.9, beta2=0.999, eps=1e-12,
                                 track_every=max(steps // 4, 1))
        Q1, th1 = res["Q"], res["theta"]
        beta1f, rho1f, A1f, lam1f, vc1, bm1 = metrics_from_Q(Q1, th1)
        rec = {
            "tag": f"w11_r{r}_blockframe_polish", "r": r,
            "source": str(path),
            "steps": steps, "lr_start": 0.003, "lr_final": 1e-6,
            "Fo_before": float(Fo0), "Fo_after": float(res["best_Fo"]),
            "elapsed_sec": float(res["elapsed_sec"]),
            "q_orth_err_before": qerr,
            "cross_before": vc0["cross_product_fro_max"],
            "cross_after": vc1["cross_product_fro_max"],
            "sum_after": vc1["sum_residual"],
            "min_eig_beta_after": vc1["min_eig_beta"],
            "Fo_trace_after": bm1["Fo_trace"],
            "feasible_numeric_1e-12_after": vc1["feasible_numeric_1e-12"],
            "lam_after": [float(x) for x in lam1f],
        }
        improved = rec["Fo_after"] < rec["Fo_before"] or rec["cross_after"] < rec["cross_before"]
        if improved:
            prefix = f"r2_blockframe_r{r}_best"
            meta = {"method": "block-frame K=r Adam continuation from round1 W11 best",
                    "r": r, "source": str(path), "steps": steps,
                    "lr_start": 0.003, "lr_final": 1e-6,
                    "Fo_before": rec["Fo_before"], "Fo_after": rec["Fo_after"],
                    "Fo_trace_after": bm1["Fo_trace"], "lam": rec["lam_after"]}
            man = RT.save_candidate(prefix, rho1f, beta1f, meta)
            rec["prefix"] = prefix
            rec["manifest"] = man["npz"].replace(".npz", ".manifest.json")
        recs.append(rec)
        summaries.append(rec)
        emit()
        msg = (f"  r={r} Fo {rec['Fo_before']:.6g}->{rec['Fo_after']:.6g} "
               f"cross {rec['cross_before']:.4e}->{rec['cross_after']:.4e} "
               f"sum={rec['sum_after']:.2e} t={rec['elapsed_sec']:.1f}s saved={rec.get('prefix')}")
        print(msg, flush=True); logf.write(msg + "\n"); logf.flush()

    # warm starts from W05 r5 and W02 r3 general-beta candidates via exact-sum conversion
    extra = [
        ("w05_r5_best", RT.R1_LOWER / "lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz"),
        ("w02_r3_uniform", RT.R1_LOWER / "lq-p4l-w02/outputs/ap_dr/pgd_r3_uniform_s0_final.npz"),
    ]
    for tag, path in extra:
        z = np.load(path); beta = z["betas"]; rho = z["rho"]
        r = beta.shape[2]
        try:
            Q0, th0, vals, U, brot = RT.beta_to_blockframe(beta, rho)
        except Exception as e:
            print("convert failed", tag, e, flush=True)
            recs.append({"tag": tag, "error": str(e)}); emit(); continue
        Qf = Q0.reshape(11, WL.NV * r, r)
        qerr = float(np.max(np.abs(np.einsum("mki,mkj->mij", Qf.conj(), Qf) - np.eye(r)[None])))
        Fo0, _, _, _ = WL.blockframe_Fo_grad(Q0, th0)
        beta0, rho0, A0, lam00, vc0, bm0 = metrics_from_Q(Q0, th0)
        steps = 120 if r <= 4 else 100
        res = WL.blockframe_adam(Q0, th0, steps=steps, lr=0.002, lr_final=1e-6,
                                 track_every=max(steps // 4, 1))
        Q1, th1 = res["Q"], res["theta"]
        beta1f, rho1f, A1f, lam1f, vc1, bm1 = metrics_from_Q(Q1, th1)
        rec = {"tag": tag + "_blockframe_polish", "r": r, "source": str(path),
               "steps": steps, "q_orth_err_from_beta": qerr,
               "Fo_before": float(Fo0), "Fo_after": float(res["best_Fo"]),
               "cross_before": vc0["cross_product_fro_max"],
               "cross_after": vc1["cross_product_fro_max"],
               "sum_after": vc1["sum_residual"],
               "Fo_trace_after": bm1["Fo_trace"],
               "feasible_numeric_1e-12_after": vc1["feasible_numeric_1e-12"],
               "elapsed_sec": float(res["elapsed_sec"]),
               "lam_after": [float(x) for x in lam1f]}
        if rec["Fo_after"] < rec["Fo_before"]:
            prefix = f"r2_blockframe_{tag}_best"
            meta = {"method": "block-frame K=r Adam continuation from round1 general-beta candidate",
                    "r": r, "source": str(path), "steps": steps,
                    "Fo_before": rec["Fo_before"], "Fo_after": rec["Fo_after"],
                    "lam": rec["lam_after"]}
            man = RT.save_candidate(prefix, rho1f, beta1f, meta)
            rec["prefix"] = prefix
            rec["manifest"] = man["npz"].replace(".npz", ".manifest.json")
        recs.append(rec); summaries.append(rec); emit()
        msg = (f"  {tag}: r={r} Fo {rec['Fo_before']:.5g}->{rec['Fo_after']:.5g} "
               f"cross {rec['cross_before']:.3e}->{rec['cross_after']:.3e} t={rec['elapsed_sec']:.1f}s")
        print(msg, flush=True); logf.write(msg + "\n"); logf.flush()

    # report conversions of W07 r=9..12 s=2 arrays (not full polish due wrap-up)
    w07 = RT.R1_LOWER / "lq-p4l-w07/outputs/psd_best"
    for r in (9, 10, 11, 12):
        p = w07 / f"best_psd_r{r}_s2.npz"
        if not p.exists():
            continue
        z = np.load(p)
        Y = z["Y"]; rho = z["rho"]
        beta = np.einsum("iuka,iula->iuak? " if False else "iuka,iulb->iukab", Y, Y.conj())
        # correct beta: Y_i^u (r x s) @ Y_i^u^* -> (r,r)
        beta = np.einsum("iuka,iula->iu kl".replace(" ", ""), Y, Y.conj()) if False else np.einsum("iuka,iula->iukl", Y, Y.conj())
        beta = np.einsum("iuka,iulb->iuab? ".replace(" ", "")+"x"*0, Y, Y.conj()) if False else beta
        # robust: matrix product Y Y^*
        beta = np.matmul(Y, Y.conj().swapaxes(2, 3))
        # rename axes: Y shape (m,49,r,s) -> beta (m,49,r,r)
        try:
            Q0, th0, vals, U, brot = RT.beta_to_blockframe(beta, rho)
            Fo0, _, _, _ = WL.blockframe_Fo_grad(Q0, th0)
            bm0 = WL.beta_metrics(beta, rho)
            recs.append({"tag": f"w07_r{r}_s2_conversion", "r": r, "source": str(p),
                         "sum_residual_raw": bm0["sum_residual_max_abs"],
                         "cross_raw": bm0["cross_prod_fro_max"],
                         "Fo_blockframe": float(Fo0),
                         "rho_min_eig": float(np.min(vals))})
            print(f"  w07 r={r}: converted to blockframe Fo={Fo0:.5g} cross_raw={bm0['cross_prod_fro_max']:.3e} sum_raw={bm0['sum_residual_max_abs']:.2e}", flush=True)
        except Exception as e:
            recs.append({"tag": f"w07_r{r}_s2_conversion", "r": r, "error": str(e)})
            print(f"  w07 r={r}: conversion error {e}", flush=True)
        emit()
    logf.close()


if __name__ == "__main__":
    main()
