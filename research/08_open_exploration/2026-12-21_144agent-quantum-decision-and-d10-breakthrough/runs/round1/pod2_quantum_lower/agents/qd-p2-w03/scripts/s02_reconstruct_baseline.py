#!/usr/bin/env python3
"""qd-p2-w03 step 2: reconstruct Gc d=4,5,6, audit baselines, save arrays."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w03lib as L


def full_verify(rho, betas):
    t0 = time.time()
    out = L.c7sq.verify_ensemble(rho, betas)
    out["verify_seconds"] = round(time.time() - t0, 2)
    return out


def main():
    t0 = time.time()
    report = {"agent": "qd-p2-w03", "step": "reconstruct_gc_and_baseline_audit"}
    report["inputs"] = {
        "pseudo_moment": str(L.PSEUDO_JSON),
        "pseudo_moment_sha256": L.sha256_file(L.PSEUDO_JSON),
        "npa2_sdp": str(L.OLD_SDP),
        "npa2_sdp_sha256": L.sha256_file(L.OLD_SDP),
        "c7sq": str(L.PRIOR_COMMON / "c7sq.py"),
        "c7sq_sha256": L.sha256_file(L.PRIOR_COMMON / "c7sq.py"),
    }
    gc = L.reconstruct_gc((4, 5, 6))
    report["gc"] = {}
    for d in (4, 5, 6):
        r = d * d
        rec = gc[d]
        rho = rec["rho"]
        betas = rec["betas"]
        # save raw + normalized arrays
        npz = L.ARRAYS / f"gc_d{d}_r{r}.npz"
        np.savez_compressed(npz, rho=rho.astype(np.complex128),
                            betas=betas.astype(np.complex128))
        fm = L.fast_metrics(betas)
        dm = L.diag_metrics(betas, rho)
        ver = full_verify(rho, betas)
        rec_d = {
            "d": d, "r": r, "npz": str(npz),
            "npz_sha256": L.sha256_file(npz),
            "seconds_extract": rec["seconds"],
            "Tr_H0_raw": rec["Tr_H0_raw"],
            "H_diff_raw": rec["H_diff_raw"],
            "lam_min": float(rec["lam"].min()),
            "lam_max": float(rec["lam"].max()),
            "fast": fm,
            "diag": dm,
            "verify_ensemble": ver,
            "rho_eig": np.linalg.eigvalsh(rho).astype(float).tolist(),
            "F": fm["F"],
        }
        report["gc"][str(d)] = rec_d
        print(f"Gc d={d} r={r}: cross={ver['cross_product_fro_max']:.12e} "
              f"sum={ver['sum_residual']:.3e} mineig_beta={ver['min_eig_beta']:.3e} "
              f"mineig_rho={ver['min_eig_rho']:.3e} F={fm['F']:.6e} "
              f"extract={rec['seconds']}s verify={ver['verify_seconds']}s", flush=True)

    # ---- compare Gc r16 against prior W07 direct / lead saved arrays
    z = np.load(L.W07_OUT / "gns_r16.npz")
    Gdir = z["G_direct"]
    Hs = Gdir.sum(axis=1)
    H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
    tr = float(np.trace(H0).real)
    rho_w07 = H0 / tr
    betas_w07 = Gdir / tr
    # W07's G_direct was based on E[newidx].T @ L0 @ E[newidx] with E full-columns? verify.
    ours_rho = gc[4]["rho"]
    ours_betas = gc[4]["betas"]
    comp = {
        "w07_trH0": tr,
        "w07_rho_vs_ours_maxabs": float(np.max(np.abs(rho_w07 - ours_rho))),
        "w07_betas_vs_ours_maxabs": float(np.max(np.abs(betas_w07 - ours_betas))),
    }
    # lead saved gns_r16_correct
    lead_npz = L.LEAD_OUT / "gns_r16_correct/gns_r16_correct_candidate.npz"
    if lead_npz.exists():
        zl = np.load(lead_npz)
        comp["lead_rho_vs_ours_maxabs"] = float(np.max(np.abs(zl["rho"] - ours_rho)))
        comp["lead_betas_vs_ours_maxabs"] = float(np.max(np.abs(zl["betas"] - ours_betas)))
    report["gc_r16_cross_check"] = comp
    print("Gc r16 cross-check:", json.dumps(comp), flush=True)

    # ---- baselines: W06 polished d4,d5,d6 (d6 = lead polished_d6)
    report["polished_w06"] = {}
    for d in (4, 5, 6):
        r = d * d
        zp = np.load(L.W06_ARRAYS / f"polished_d{d}.npz")
        rho = np.asarray(zp["rho"], dtype=np.complex128)
        betas = np.asarray(zp["betas"], dtype=np.complex128)
        fm = L.fast_metrics(betas)
        dm = L.diag_metrics(betas, rho)
        ver = full_verify(rho, betas)
        rec_d = {
            "d": d, "r": r, "source": str(L.W06_ARRAYS / f"polished_d{d}.npz"),
            "sha256": L.sha256_file(L.W06_ARRAYS / f"polished_d{d}.npz"),
            "fast": fm, "diag": dm, "verify_ensemble": ver,
            "rho_eig_min5": np.linalg.eigvalsh(rho)[:5].astype(float).tolist(),
            "rho_eig_max5": np.linalg.eigvalsh(rho)[-5:].astype(float).tolist(),
            "beta_eig_min5": sv[:5].astype(float).tolist() if False else
                np.linalg.eigvalsh(L.herm(betas))[:, :5].min(axis=1).astype(float).tolist()[:5],
            "F": fm["F"],
        }
        report["polished_w06"][str(d)] = rec_d
        print(f"polished d={d} r={r}: cross={ver['cross_product_fro_max']:.12e} "
              f"sum={ver['sum_residual']:.3e} mineig_beta={ver['min_eig_beta']:.3e} "
              f"mineig_rho={ver['min_eig_rho']:.3e} F={fm['F']:.6e} "
              f"verify={ver['verify_seconds']}s", flush=True)

    # eigenvalues of beta for polished_d6 (spectrum compression diagnostic)
    zp = np.load(L.W06_ARRAYS / "polished_d6.npz")
    ev = np.linalg.eigvalsh(L.herm(zp["betas"]))
    report["polished_d6_beta_eig_summary"] = {
        "min": float(ev.min()), "max": float(ev.max()),
        "median": float(np.median(ev)),
        "count_gt_1e-6": int(np.sum(ev > 1e-6)),
        "count_gt_1e-9": int(np.sum(ev > 1e-9)),
        "count_gt_1e-12": int(np.sum(ev > 1e-12)),
        "total_entries": int(ev.size),
    }
    rho = np.asarray(zp["rho"], dtype=np.complex128)
    er = np.linalg.eigvalsh(L.herm(rho))
    report["polished_d6_rho_eig_all"] = er.astype(float).tolist()

    report["elapsed_seconds"] = round(time.time() - t0, 2)
    L.write_json(L.REPORTS / "s02_reconstruct_baseline.json", report)
    print("elapsed", report["elapsed_seconds"], flush=True)


if __name__ == "__main__":
    main()
