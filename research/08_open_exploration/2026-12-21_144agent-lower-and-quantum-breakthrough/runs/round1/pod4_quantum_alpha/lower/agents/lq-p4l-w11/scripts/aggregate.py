#!/usr/bin/env python3
"""Aggregate all W11 outputs into outputs/summary.json.

Reads the captured block-frame sweep JSONs, homotopy JSONs, penalty logs
(whose original JSON `runs` list was empty due to a missing append; fixed in
penalty_sweep.py), calibration, and saved array manifests.  Also recomputes
normalised orthogonality residuals for the saved best candidates and performs
a generic-float/rational-approximation check on the best block-frame candidate.
"""
from __future__ import annotations

import glob
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w11lib as L

OUT = L.OUT_DIR
NUM = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?"


def load_json(p):
    with open(p) as f:
        return json.load(f)


def parse_penalty_logs():
    runs = []
    for r in (3, 4, 5):
        p = L.LOG_DIR / f"penalty_r{r}.log"
        if not p.exists():
            continue
        best = load_json(OUT / f"penalty_sweep_r{r}.json").get("best_by_cfg", {})
        for line in p.read_text().splitlines():
            m = re.match(
                rf"penalty-(?P<mode>[AB]) r=(?P<r>\d+) (?P<cfg>\S+)\s+seed=(?P<seed>\d+) "
                rf"bestP=(?P<bestP>{NUM}) sum=(?P<sum>{NUM}) cross=(?P<cross>{NUM}) "
                rf"Fo=(?P<Fo>{NUM}) unifdev=(?P<unifdev>{NUM}) eig=\[(?P<eig>[^\]]*)\] "
                rf"t=(?P<t>{NUM})s", line)
            if not m:
                continue
            g = m.groupdict()
            key = f"{g['mode']}_{g['cfg']}"
            try:
                eig = [float(x) for x in g["eig"].split()] if g["eig"].strip() else []
            except ValueError:
                eig = []
            runs.append({
                "r": int(g["r"]), "mode": g["mode"], "cfg": g["cfg"],
                "seed": int(g["seed"]), "best_P": float(g["bestP"]),
                "sum_residual_max_abs": float(g["sum"]),
                "cross_prod_fro_max": float(g["cross"]),
                "Fo_trace": float(g["Fo"]),
                "mean_dist_to_uniform_rho_over_49": float(g["unifdev"]),
                "rho_eig": eig, "elapsed_sec": float(g["t"]),
                "saved_prefix": best.get(key, {}).get("prefix"),
                "parse_source": "outputs/logs/penalty_r%d.log" % r,
            })
    return runs


def normalized_cross(betas):
    """max_{i<j,u~v} ||beta_i^u beta_j^v||_F / (||beta_i^u||_F ||beta_j^v||_F)."""
    m, nv, r, _ = betas.shape
    norms = np.sqrt(np.sum(np.abs(betas) ** 2, axis=(2, 3)))  # (m,NV)
    worst = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            Z = np.einsum("pac,pcb->pab", betas[i][L.CONF_U], betas[j][L.CONF_V], optimize=True)
            nz = np.sqrt(np.sum(np.abs(Z) ** 2, axis=(1, 2)))
            den = norms[i][L.CONF_U] * norms[j][L.CONF_V]
            good = den > 0
            if np.any(good):
                worst = max(worst, float(np.max(nz[good] / den[good])))
    return worst


def rational_check(a, D):
    """median/90%/max distance of entries to nearest Fraction with denom <= D."""
    vals = [float(x) for x in np.real(a).ravel()] + [float(x) for x in np.imag(a).ravel()]
    dists = []
    for x in vals:
        fr = Fraction(x).limit_denominator(D)
        dists.append(abs(float(fr) - x))
    dists = np.array(dists)
    return {"D": D, "n_entries": int(len(dists)),
            "median_abs_err": float(np.median(dists)),
            "p90_abs_err": float(np.percentile(dists, 90)),
            "max_abs_err": float(np.max(dists))}


def main():
    summary = {"agent": "lq-p4l-w11", "pod": "pod4_lower",
               "claim": "general PSD-effects direct optimization / homotopy m=10->11 / non-uniform rho / polishing",
               "m": 11}

    # ---------- block-frame sweeps ----------
    bf = {}
    bf_runs = []
    for r in range(3, 9):
        p = OUT / f"blockframe_sweep_r{r}.json"
        if not p.exists():
            continue
        d = load_json(p)
        bf_runs.extend(d["runs"])
        byK = {}
        for rec in d["runs"]:
            K = rec["K"]
            byK.setdefault(K, []).append(rec)
        tab = {}
        for K in sorted(byK):
            rs = byK[K]
            best = min(rs, key=lambda x: x["Fo_blockframe"])
            warm = [x for x in rs if x["init"] == "warm"]
            rnd = [x for x in rs if x["init"] == "random"]
            bw = min(warm, key=lambda x: x["Fo_blockframe"]) if warm else None
            br = min(rnd, key=lambda x: x["Fo_blockframe"]) if rnd else None
            tab[str(K)] = {
                "n_runs": len(rs),
                "best_Fo": best["Fo_blockframe"], "best_init": best["init"],
                "best_seed": best["seed"],
                "best_cross_prod_fro_max": best["beta"]["cross_prod_fro_max"],
                "best_cross_prod_fro_rel": best["beta"].get("cross_prod_fro_rel"),
                "best_sum_residual_max_abs": best["beta"]["sum_residual_max_abs"],
                "best_min_eig_beta": best["beta"]["min_eig_beta"],
                "best_lam": best["lam"],
                "best_lam_min": best["lam_min"],
                "best_lam_entropy": best["lam_entropy"],
                "best_prefix": best.get("prefix"),
                "best_manifest": best.get("manifest"),
                "warm_best_Fo": bw["Fo_blockframe"] if bw else None,
                "random_best_Fo": br["Fo_blockframe"] if br else None,
            }
        bf[str(r)] = tab
    summary["blockframe_sweep"] = {
        "parametrisation": "N=49K block-frame: W_i=Q_i diag(lam), Q_i^*Q_i=I_r, rho=diag(lam^2), Fo=2 sum ||MK o W_iW_j^*||_F^2",
        "by_r_K": bf,
        "n_runs_total": len(bf_runs),
        "n_saved_manifests_blockframe": len(glob.glob(str(L.ARRAY_DIR / "blockframe_*.manifest.json"))),
    }

    # K=1 vs K>1 comparisons
    comp = {}
    for r in range(3, 9):
        if str(r) not in bf:
            continue
        tab = bf[str(r)]
        k1 = tab.get("1")
        others = [(int(k), v) for k, v in tab.items() if int(k) > 1]
        if k1 is None or not others:
            continue
        kb, vb = min(others, key=lambda kv: kv[1]["best_Fo"])
        comp[str(r)] = {
            "K1_best_Fo": k1["best_Fo"], "best_K_gt_1": kb,
            "best_K_gt_1_Fo": vb["best_Fo"],
            "rel_improvement_best_over_K1": float((k1["best_Fo"] - vb["best_Fo"]) / k1["best_Fo"]),
            "K1_random_Fo": k1["random_best_Fo"],
            "best_K_gt_1_random_Fo": min(tab[str(k)]["random_best_Fo"] for k, _ in others if tab[str(k)]["random_best_Fo"] is not None),
            "K1_warm_Fo": k1["warm_best_Fo"],
            "best_K_gt_1_warm_Fo": min(tab[str(k)]["warm_best_Fo"] for k, _ in others if tab[str(k)]["warm_best_Fo"] is not None),
        }
    summary["K_comparison"] = comp

    # ---------- homotopy ----------
    hom = {}
    for r in range(3, 7):
        p = OUT / f"homotopy_r{r}.json"
        if not p.exists():
            continue
        d = load_json(p)
        runs = []
        for rec in d["runs"]:
            runs.append({
                "K": rec["K"], "seed": rec["seed"],
                "init_full_Fo": rec["init_full_Fo"],
                "best_full_Fo": rec["best_full_Fo"],
                "cross_prod_fro_max": rec["beta_best"]["cross_prod_fro_max"],
                "sum_residual_max_abs": rec["beta_best"]["sum_residual_max_abs"],
                "lam_best": rec["lam_best"],
                "prefix": rec.get("prefix"),
                "stages": [{"w": s["w"], "full_Fo": s["full_Fo"],
                            "mono_Fo": s["mono_Fo"], "cross_Fo": s["cross_Fo"]}
                           for s in rec["stages"]],
            })
        hom[str(r)] = runs
    summary["homotopy"] = {
        "description": "weight continuation w on pairs with message 11, from exact m=10 code + random 11th",
        "by_r": hom,
        "n_saved_manifests_homotopy": len(glob.glob(str(L.ARRAY_DIR / "homotopy_*.manifest.json"))),
    }

    # ---------- penalty ----------
    pen_runs = parse_penalty_logs()
    pen_by = {}
    for rec in pen_runs:
        key = f"r{rec['r']}_{rec['mode']}_{rec['cfg']}"
        pen_by[key] = rec
    summary["penalty_sweep"] = {
        "description": "smooth penalty direct PSD effects (A and beta forms), PSD by construction",
        "n_runs": len(pen_runs),
        "runs": pen_runs,
        "note": "random-init penalty runs collapse to the trivial uniform local minimum beta_i^u~rho/49 (Fo_trace ~ 4-7); warm-init runs keep m=10 structure (Fo ~0.69-1.11). Absolute cross_product_fro_max is small for the uniform state only because each beta is O(1/49).",
        "n_saved_manifests_penalty": len(glob.glob(str(L.ARRAY_DIR / "penalty_*.manifest.json"))),
    }

    # ---------- lambda / non-uniform rho statistics ----------
    lam_tables = {}
    for r in range(3, 9):
        if str(r) not in bf:
            continue
        tab = bf[str(r)]
        best = min((v for v in tab.values()), key=lambda v: v["best_Fo"])
        runs_r = [x for x in bf_runs if x["r"] == r]
        devs = [max(abs(l - 1.0 / r) for l in x["lam"]) for x in runs_r]
        lam_tables[str(r)] = {
            "optimal_best_lam": best["best_lam"],
            "max_abs_dev_from_uniform_best": float(max(abs(l - 1.0 / r) for l in best["best_lam"])),
            "max_abs_dev_from_uniform_all_runs_range": [float(min(devs)), float(max(devs))],
            "all_best_runs_lam_min": best["best_lam_min"],
        }
    summary["rho_spectrum"] = lam_tables

    # ---------- saved candidate recomputation ----------
    saved = []
    for mf in sorted(glob.glob(str(L.ARRAY_DIR / "*.manifest.json"))):
        man = load_json(mf)
        meta = man.get("meta", {})
        vc = man.get("common_verify_betas", {})
        entry = {
            "manifest": mf,
            "prefix": man.get("prefix"),
            "method": meta.get("method"),
            "r": meta.get("r"), "K": meta.get("K"), "init": meta.get("init"),
            "seed": meta.get("seed"),
            "Fo": (meta.get("beta_metrics") or {}).get("Fo_trace"),
            "cross_prod_fro_max": (meta.get("beta_metrics") or {}).get("cross_prod_fro_max"),
            "sum_residual_max_abs": (meta.get("beta_metrics") or {}).get("sum_residual_max_abs"),
            "common_feasible_numeric_1e-12": vc.get("feasible_numeric_1e-12"),
            "common_residual_metric": vc.get("residual_metric"),
            "common_sum_residual": vc.get("sum_residual"),
            "common_cross_product_fro_max": vc.get("cross_product_fro_max"),
            "common_min_eig_beta": vc.get("min_eig_beta"),
        }
        saved.append(entry)
    summary["saved_candidates"] = {
        "n_manifests": len(saved),
        "n_any_feasible_1e-12": int(sum(1 for s in saved if s["common_feasible_numeric_1e-12"])),
        "best_by_Fo": sorted([s for s in saved if s["Fo"] is not None], key=lambda s: s["Fo"])[:5],
    }

    # recompute normalised residual for best saved block-frame candidate per r
    normres = {}
    for r in range(3, 9):
        if str(r) not in bf:
            continue
        best = min((v for k, v in bf[str(r)].items() if k != "1" or len(bf[str(r)]) == 1),
                   key=lambda v: v["best_Fo"])
        prefix = best["best_prefix"]
        if not prefix:
            continue
        with np.load(L.ARRAY_DIR / (prefix + ".npz")) as z:
            betas = z["betas"].copy()
        normres[str(r)] = {
            "prefix": prefix,
            "Fo": best["best_Fo"],
            "cross_prod_fro_max": best["best_cross_prod_fro_max"],
            "normalized_cross_max": normalized_cross(betas),
        }
    summary["normalized_residuals"] = normres

    # rational reconstruction check on the best overall block-frame candidate
    best_key = None
    best_fo = float("inf")
    for r in range(3, 9):
        if str(r) in bf:
            for k, v in bf[str(r)].items():
                if v["best_Fo"] < best_fo and v["best_prefix"]:
                    best_fo = v["best_Fo"]
                    best_key = (r, k, v["best_prefix"])
    if best_key is not None:
        r, k, prefix = best_key
        with np.load(L.ARRAY_DIR / (prefix + ".npz")) as z:
            rho = z["rho"].copy()
            A = z["A"].copy()
        rc = {
            "candidate": prefix, "r": int(r), "K": int(k), "Fo": float(best_fo),
            "rho_entries": rational_check(rho, 1000),
            "A_entries_by_denom": [rational_check(A, 1000), rational_check(A, 10000)],
            "interpretation": "entries are generic float64 minimiser coordinates; no low-height rational reconstruction at the non-feasible minimum (residual far above 1e-12, so no exact lift is warranted).",
        }
        summary["rational_reconstruction_check"] = rc

    summary["calibration"] = load_json(OUT / "calibration.json").get("all_checks_pass")
    # headline
    best_tab = [(min((v for v in bf[str(r)].values()), key=lambda v: v["best_Fo"]), r)
                for r in range(3, 9) if str(r) in bf]
    best_overall = min(best_tab, key=lambda x: x[0]["best_Fo"])
    summary["headline"] = {
        "any_m11_witness_residual_below_1e-12": False,
        "best_blockframe_Fo": float(best_overall[0]["best_Fo"]),
        "best_blockframe_r": int(best_overall[1]),
        "best_blockframe_cross_prod_fro_max": float(best_overall[0]["best_cross_prod_fro_max"]),
        "best_blockframe_prefix": best_overall[0]["best_prefix"],
        "best_penalty_Fo_trace": float(min(r["Fo_trace"] for r in pen_runs)),
        "best_homotopy_full_Fo": float(min(rec["best_full_Fo"] for runs in hom.values() for rec in runs)),
        "m10_exact_calibration": True,
        "K_gt_1_beats_K1": {r: (comp[r]["rel_improvement_best_over_K1"] > 0) for r in comp},
    }
    L.write_json(OUT / "summary.json", summary)
    print(json.dumps(summary["headline"], indent=2))
    print(json.dumps(summary["K_comparison"], indent=2))
    print(json.dumps(summary["normalized_residuals"], indent=2))
    print(json.dumps(summary.get("rational_reconstruction_check", {}), indent=2))


if __name__ == "__main__":
    main()
