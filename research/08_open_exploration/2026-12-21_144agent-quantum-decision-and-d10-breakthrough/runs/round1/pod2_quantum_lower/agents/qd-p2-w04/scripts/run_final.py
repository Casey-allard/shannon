#!/usr/bin/env python3
"""Final consolidated AP / Dykstra / DR / frame-AP experiments for qd-p2-w04.

Methods (all deterministic, CPU only):
  * ap_z    : cyclic relaxed projection  B <- P_Q(B); B <- (1-eta)B + eta T_Z(B)
  * dr_z    : Douglas-Rachford between Q (PSD + equal-sum + trace-1) and T_Z
  * dykstra : Dykstra-like three-set corrections for PSD, affine, T_Z
  * frame_ap: pairwise vector orthogonality projection + polar equal-Gram
  * orth_kill: full-support range projector (collapses on dense seeds)

Every saved array is a numerical near-candidate only.  No <1e-12 claim.
"""
from __future__ import annotations

import json
import os
import sys
import time

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ARRAYS = os.path.join(OUT, "arrays")
LOGS = os.path.join(OUT, "logs")
sys.path.insert(0, HERE)
import apdr_lib as L  # noqa: E402
import c7sq  # noqa: E402

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
R1 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents")
R2 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents")


def load_rho_betas(path):
    z = np.load(path)
    if "rho" in z.files and "betas" in z.files:
        return z["rho"].astype(np.complex128), z["betas"].astype(np.complex128)
    if "A" in z.files and "lam" in z.files:
        lam = z["lam"].astype(np.float64)
        A = z["A"].astype(np.complex128)
        D = np.diag(np.sqrt(lam).astype(np.complex128))
        betas = np.einsum("ab,iubc,cd->iuad", D, A, D)
        rho = np.diag(lam.astype(np.complex128))
        return rho, betas
    if "Y" in z.files:
        Y = z["Y"].astype(np.complex128)
        betas = np.einsum("iuka,iulb->iukl", Y, Y.conj())
        rho = betas[0].sum(axis=0)
        return rho, betas
    raise ValueError("unknown seed format " + path)


def build_seeds():
    seeds = {}
    for d, r in ((4, 16), (5, 25), (6, 36)):
        p = os.path.join(OUT, "seeds", "gc_r%d_d%d.npz" % (r, d))
        seeds["gc_r%d" % r] = {"path": p, "type": "GNS_Gc"}
    seeds["d6lead_r36"] = {"path": os.path.join(R2, "lq-p4l-w06/outputs/arrays/polished_d6.npz"), "type": "prior_polished_Gu"}
    seeds["d5lead_r25"] = {"path": os.path.join(R2, "lq-p4l-w06/outputs/arrays/polished_d5.npz"), "type": "prior_polished_Gu"}
    seeds["d4lead_r16"] = {"path": os.path.join(R2, "lq-p4l-w06/outputs/arrays/polished_d4.npz"), "type": "prior_polished_Gu"}
    seeds["low_r3"] = {"path": os.path.join(R2, "lq-p4l-w08/outputs/improved/w02_r3_uniform.npz"), "type": "prior_W08"}
    seeds["low_r4"] = {"path": os.path.join(R2, "lq-p4l-w05/outputs/arrays/r2_best_4_cplx_povm4_cplx.npz"), "type": "prior_W05"}
    seeds["low_r5"] = {"path": os.path.join(R2, "lq-p4l-w08/outputs/improved/w05_r5_cplx.npz"), "type": "prior_W08"}
    seeds["low_r6"] = {"path": os.path.join(R2, "lq-p4l-w05/outputs/arrays/r2_best_6_cplx_r6_w11_r6_K4_warm_seed20268121.npz"), "type": "prior_W05"}
    seeds["low_r7"] = {"path": os.path.join(R2, "lq-p4l-w05/outputs/arrays/r2_best_7_cplx_r7_w11_r7_K7_warm_seed20269421.npz"), "type": "prior_W05"}
    seeds["low_r8"] = {"path": os.path.join(R2, "lq-p4l-w05/outputs/arrays/r2_best_8_cplx_r8_w11_r8_K8_warm_seed20270521.npz"), "type": "prior_W05"}
    seeds["low_r9"] = {"path": os.path.join(R2, "lq-p4l-w08/outputs/improved/w07_r9_s2.npz"), "type": "prior_W08"}
    seeds["low_r10"] = {"path": os.path.join(R2, "lq-p4l-w08/outputs/improved/w07_r10_s2.npz"), "type": "prior_W08"}
    seeds["low_r11"] = {"path": os.path.join(R2, "lq-p4l-w08/outputs/improved/w07_r11_s2.npz"), "type": "prior_W08"}
    seeds["low_r12"] = {"path": os.path.join(R2, "lq-p4l-w08/outputs/improved/w07_r12_s2.npz"), "type": "prior_W08"}
    return seeds


def state_eval(B, cleanup=2):
    """Clean state onto PSD+equal-sum+trace-1 and compute exact residual data."""
    B = L.herm(B)
    if not np.all(np.isfinite(B)):
        return None
    try:
        Bc, rho = L.proj_Q(B, iters=cleanup, affine="scale")
    except Exception:
        return None
    tr = float(np.trace(rho).real)
    if not np.isfinite(tr) or tr <= 1e-20:
        return None
    cross = L.fast_cross(Bc)
    S = Bc.sum(axis=1)
    sumres = float(np.max(np.abs(S - rho[None])))
    meig = float(np.min(np.linalg.eigvalsh(L.herm(Bc))))
    mrho = float(np.min(np.linalg.eigvalsh(L.herm(rho))))
    return {"metric": float(max(cross, sumres)), "cross": float(cross),
            "sum_residual": float(sumres), "min_eig_beta": meig,
            "min_eig_rho": mrho, "B": Bc, "rho": rho}


def final_verify(rho, betas):
    v = c7sq.verify_ensemble(rho, betas)
    return v


def run_ap_z(name, B0, steps, q_iters=2, ztop=1, eta=1.0, rank_cap=None, cleanup=2, log=print):
    B = B0.copy()
    hist = []
    best = None
    t0 = time.time()
    for it in range(steps):
        B, _ = L.proj_Q(B, iters=q_iters, affine="scale", rank_cap=rank_cap)
        B = L.zmap(B, top=ztop, eta=eta)
        ev = state_eval(B, cleanup=cleanup)
        if ev is None:
            hist.append({"it": it, "invalid": True})
            break
        rec = {"it": it, "raw_cross": float(L.fast_cross(B)),
               "clean_metric": ev["metric"], "cross": ev["cross"],
               "min_eig_beta": ev["min_eig_beta"], "min_eig_rho": ev["min_eig_rho"]}
        hist.append(rec)
        if best is None or ev["metric"] < best["metric"]:
            best = {"it": it, **{k: ev[k] for k in ("metric", "cross", "sum_residual", "min_eig_beta", "min_eig_rho", "rho", "B")}}
        if it in (0, 1, 2, 4, 7, steps - 1):
            log("  %s ap_z it=%2d raw=%.4e clean=%.4e mineig=%+.2e (%.1fs)" % (
                name, it, rec["raw_cross"], ev["metric"], ev["min_eig_beta"], time.time() - t0))
    return hist, best


def run_dr_z(name, B0, steps, q_iters=3, ztop=1, eta=1.0, lam=0.7, cleanup=2, log=print):
    x = B0.copy()
    hist = []
    best = None
    t0 = time.time()
    for it in range(steps):
        z = L.zmap(x, top=ztop, eta=eta)
        w, _ = L.proj_Q(2.0 * z - x, iters=q_iters, affine="scale")
        x = x + lam * (w - z)
        if not np.all(np.isfinite(x)):
            hist.append({"it": it, "invalid": True})
            break
        ev = state_eval(z, cleanup=cleanup)
        if ev is None:
            hist.append({"it": it, "invalid": True})
            break
        rec = {"it": it, "raw_cross": float(L.fast_cross(z)),
               "clean_metric": ev["metric"], "cross": ev["cross"],
               "min_eig_beta": ev["min_eig_beta"], "min_eig_rho": ev["min_eig_rho"]}
        hist.append(rec)
        if best is None or ev["metric"] < best["metric"]:
            best = {"it": it, **{k: ev[k] for k in ("metric", "cross", "sum_residual", "min_eig_beta", "min_eig_rho", "rho", "B")}}
        if it in (0, 1, 2, 4, 7, steps - 1):
            log("  %s dr_z it=%2d raw=%.4e clean=%.4e mineig=%+.2e (%.1fs)" % (
                name, it, rec["raw_cross"], ev["metric"], ev["min_eig_beta"], time.time() - t0))
    return hist, best


def run_dykstra(name, B0, steps, ztop=1, eta=1.0, cleanup=2, log=print):
    """Dykstra-like alternating corrections for C1 (PSD), E (affine), T_Z."""
    x = B0.copy()
    p1 = np.zeros_like(x)
    p2 = np.zeros_like(x)
    p3 = np.zeros_like(x)
    hist = []
    best = None
    t0 = time.time()
    for it in range(steps):
        y = x + p1
        z1 = L.proj_psd(y)
        p1 = y - z1
        y = z1 + p2
        z2, _ = L.affine_scale(y)
        p2 = y - z2
        y = z2 + p3
        z3 = L.zmap(y, top=ztop, eta=eta)
        p3 = y - z3
        # damp nonconvex correction to prevent runaway
        n3 = float(np.linalg.norm(p3))
        if n3 > 10.0:
            p3 *= 10.0 / n3
        x = z3
        ev = state_eval(x, cleanup=cleanup)
        if ev is None:
            hist.append({"it": it, "invalid": True})
            break
        rec = {"it": it, "raw_cross": float(L.fast_cross(x)),
               "clean_metric": ev["metric"], "cross": ev["cross"],
               "min_eig_beta": ev["min_eig_beta"], "min_eig_rho": ev["min_eig_rho"],
               "p1_norm": float(np.linalg.norm(p1)), "p2_norm": float(np.linalg.norm(p2)),
               "p3_norm": float(np.linalg.norm(p3))}
        hist.append(rec)
        if best is None or ev["metric"] < best["metric"]:
            best = {"it": it, **{k: ev[k] for k in ("metric", "cross", "sum_residual", "min_eig_beta", "min_eig_rho", "rho", "B")}}
        if it in (0, 1, 2, 4, 7, steps - 1):
            log("  %s dykstra it=%2d raw=%.4e clean=%.4e mineig=%+.2e p3=%.2e (%.1fs)" % (
                name, it, rec["raw_cross"], ev["metric"], ev["min_eig_beta"], rec["p3_norm"], time.time() - t0))
    return hist, best


def run_frame_ap(name, W0, steps, eta=1.0, cleanup=3, log=print):
    W = W0.astype(np.complex128)
    hist = []
    best = None
    t0 = time.time()
    for it in range(steps):
        W = L.frame_orth_sweep(W, eta=eta)
        W = L.frame_gram_project(W)
        rho, betas = c7sq.frame_to_betas(W)
        tr = float(np.trace(rho).real)
        if not np.isfinite(tr) or tr <= 1e-20:
            hist.append({"it": it, "invalid": True})
            break
        rho = L.herm(rho / tr)
        betas = betas / tr
        # cleanup on the PSD beta side (frames are already PSD)
        Bc, rhoc = L.proj_Q(betas, iters=cleanup, affine="scale")
        cross = L.fast_cross(Bc)
        sumres = float(np.max(np.abs(Bc.sum(axis=1) - rhoc[None])))
        metric = max(cross, sumres)
        mbeta = float(np.min(np.linalg.eigvalsh(L.herm(Bc))))
        mrho = float(np.min(np.linalg.eigvalsh(L.herm(rhoc))))
        rec = {"it": it, "frame_metric": float(max(L.fast_cross(betas),
                                                   float(np.max(np.abs(betas.sum(axis=1) - rho[None]))))),
               "clean_metric": metric, "cross": cross, "min_eig_beta": mbeta, "min_eig_rho": mrho}
        hist.append(rec)
        if best is None or metric < best["metric"]:
            best = {"it": it, "metric": metric, "cross": cross, "sum_residual": sumres,
                    "min_eig_beta": mbeta, "min_eig_rho": mrho, "rho": rhoc, "B": Bc, "W": W.copy()}
        if it in (0, 1, 2, 4, 7, steps - 1):
            log("  %s frame_ap it=%2d metric=%.4e cross=%.4e mineig=%+.2e (%.1fs)" % (
                name, it, metric, cross, mbeta, time.time() - t0))
    return hist, best


def main():
    os.makedirs(ARRAYS, exist_ok=True)
    log_path = os.path.join(LOGS, "run_final.log")
    lf = open(log_path, "w")

    def log(msg):
        print(msg, flush=True)
        lf.write(msg + "\n")
        lf.flush()

    seeds = build_seeds()
    results = {"methods": {}, "seeds": {}, "arrays": {}, "elapsed": {}}
    tstart = time.time()

    # ---- baseline verification of all seeds ----
    log("== baseline seed verification ==")
    for name, info in seeds.items():
        try:
            rho, B = load_rho_betas(info["path"])
            rho = L.herm(rho)
            B = L.herm(B)
            v = final_verify(rho, B)
            results["seeds"][name] = {
                "path": info["path"], "type": info["type"], "r": int(B.shape[-1]),
                "verify": {k: v[k] for k in ("residual_metric", "cross_product_fro_max",
                                             "sum_residual", "min_eig_beta", "min_eig_rho",
                                             "hermiticity_beta_max", "feasible_numeric_1e-12")},
            }
            log("  %-12s r=%2d metric=%.6e mineig_beta=%+.2e mineig_rho=%+.2e" % (
                name, B.shape[-1], v["residual_metric"], v["min_eig_beta"], v["min_eig_rho"]))
        except Exception as e:
            results["seeds"][name] = {"path": info["path"], "error": repr(e)}
            log("  %-12s ERROR %r" % (name, e))

    # ---- main AP/DR runs on GNS Gc seeds ----
    log("== GNS Gc seeds AP-z / DR-z ==")
    for seedname, steps_ap, steps_dr in (("gc_r16", 12, 15), ("gc_r25", 8, 10), ("gc_r36", 6, 8)):
        rho0, B0 = load_rho_betas(seeds[seedname]["path"])
        base = results["seeds"][seedname]["verify"]["residual_metric"]
        for tag, kw in (("ap_z_eta10", dict(steps=steps_ap, eta=1.0, ztop=1)),
                        ("ap_z_eta03", dict(steps=steps_ap, eta=0.3, ztop=1)),
                        ("dr_z_lam07", dict(steps=steps_dr, eta=1.0, ztop=1, lam=0.7))):
            key = seedname + "_" + tag
            log("-- " + key)
            if tag.startswith("dr"):
                hist, best = run_dr_z(key, B0, log=log, **kw)
            else:
                hist, best = run_ap_z(key, B0, log=log, **kw)
            results["methods"][key] = {"seed": seedname, "params": kw, "baseline": base,
                                       "history": hist,
                                       "best_metric": None if best is None else best["metric"]}
            if best is not None:
                ap = os.path.join(ARRAYS, "final_%s_best.npz" % key)
                L.save_arrays(ap, best["rho"], best["B"])
                v = final_verify(best["rho"], best["B"])
                results["methods"][key]["best_verify"] = v
                results["methods"][key]["best_iteration"] = best["it"]
                results["arrays"][key] = {"path": ap, "sha256": c7sq.hash_array(best["B"])["sha256"],
                                          "verify": {k: v[k] for k in ("residual_metric", "min_eig_beta",
                                                                        "min_eig_rho", "sum_residual")}}
                log("  BEST %s metric=%.6e (seed %.6e) at it=%d mineig_beta=%+.2e" % (
                    key, v["residual_metric"], base, best["it"], v["min_eig_beta"]))

    # ---- d6 lead short refinement ----
    log("== prior d6 lead r36 AP-z short ==")
    rho0, B0 = load_rho_betas(seeds["d6lead_r36"]["path"])
    base = results["seeds"]["d6lead_r36"]["verify"]["residual_metric"]
    hist, best = run_ap_z("d6lead_r36_ap_z_eta05", B0, steps=6, q_iters=2, ztop=1, eta=0.5, log=log)
    results["methods"]["d6lead_r36_ap_z_eta05"] = {"seed": "d6lead_r36", "baseline": base,
                                                   "params": {"steps": 6, "q_iters": 2, "ztop": 1, "eta": 0.5},
                                                   "history": hist, "best_metric": None if best is None else best["metric"]}
    if best is not None:
        ap = os.path.join(ARRAYS, "final_d6lead_r36_ap_z_eta05_best.npz")
        L.save_arrays(ap, best["rho"], best["B"])
        v = final_verify(best["rho"], best["B"])
        results["methods"]["d6lead_r36_ap_z_eta05"]["best_verify"] = v
        results["methods"]["d6lead_r36_ap_z_eta05"]["best_iteration"] = best["it"]
        results["arrays"]["d6lead_r36_ap_z_eta05"] = {"path": ap, "verify": {
            k: v[k] for k in ("residual_metric", "min_eig_beta", "min_eig_rho", "sum_residual")}}
        log("  BEST d6lead_r36_ap_z_eta05 metric=%.6e (seed %.6e) it=%d" % (v["residual_metric"], base, best["it"]))

    # ---- Dykstra runs ----
    log("== Dykstra-like runs ==")
    for seedname, steps in (("low_r5", 12), ("gc_r16", 8)):
        rho0, B0 = load_rho_betas(seeds[seedname]["path"])
        base = results["seeds"][seedname]["verify"]["residual_metric"]
        key = seedname + "_dykstra_z1"
        log("-- " + key)
        hist, best = run_dykstra(key, B0, steps=steps, ztop=1, eta=1.0, log=log)
        results["methods"][key] = {"seed": seedname, "params": {"steps": steps, "ztop": 1, "eta": 1.0},
                                   "baseline": base, "history": hist,
                                   "best_metric": None if best is None else best["metric"]}
        if best is not None:
            ap = os.path.join(ARRAYS, "final_%s_best.npz" % key)
            L.save_arrays(ap, best["rho"], best["B"])
            v = final_verify(best["rho"], best["B"])
            results["methods"][key]["best_verify"] = v
            results["methods"][key]["best_iteration"] = best["it"]
            results["arrays"][key] = {"path": ap, "verify": {k: v[k] for k in (
                "residual_metric", "min_eig_beta", "min_eig_rho", "sum_residual")}}
            log("  BEST %s metric=%.6e (seed %.6e) it=%d" % (key, v["residual_metric"], base, best["it"]))

    # ---- low-rank r=3..12 short AP-z / DR-z ----
    log("== low ranks r=3..12 AP-z / DR-z (8 steps each) ==")
    for rnk in range(3, 13):
        seedname = "low_r%d" % rnk
        rho0, B0 = load_rho_betas(seeds[seedname]["path"])
        base = results["seeds"][seedname]["verify"]["residual_metric"]
        for tag, kw in (("ap_z_eta05", dict(steps=8, eta=0.5, ztop=1)),
                        ("dr_z_lam07", dict(steps=8, eta=1.0, ztop=1, lam=0.7))):
            key = seedname + "_" + tag
            if tag.startswith("dr"):
                hist, best = run_dr_z(key, B0, log=lambda m: None, **kw)
            else:
                hist, best = run_ap_z(key, B0, log=lambda m: None, **kw)
            results["methods"][key] = {"seed": seedname, "params": kw, "baseline": base,
                                       "history": hist,
                                       "best_metric": None if best is None else best["metric"]}
            if best is not None:
                ap = os.path.join(ARRAYS, "final_%s_best.npz" % key)
                L.save_arrays(ap, best["rho"], best["B"])
                v = final_verify(best["rho"], best["B"])
                results["methods"][key]["best_verify"] = v
                results["methods"][key]["best_iteration"] = best["it"]
                results["arrays"][key] = {"path": ap, "verify": {k: v[k] for k in (
                    "residual_metric", "min_eig_beta", "min_eig_rho", "sum_residual")}}
                log("  %-22s r=%2d seed=%.4e best=%.4e mineig_beta=%+.2e it=%d" % (
                    key, rnk, base, v["residual_metric"], v["min_eig_beta"], best["it"]))

    # ---- frame-based AP ----
    log("== frame-based AP (W rows, equal Gram) ==")
    frame_inputs = {}
    for rnk in (5, 12):
        z = np.load(os.path.join(R1, "lq-p4l-w01/outputs/best_frames/r%02d_best.npz" % rnk))
        frame_inputs["W01_r%d" % rnk] = z["W"].astype(np.complex128)
    for seedname in ("gc_r16", "gc_r25"):
        z = np.load(seeds[seedname]["path"])
        frame_inputs["top1_" + seedname] = L.frame_initial_from_psd(z["betas"], top=1)
    rng = np.random.default_rng(20261221)
    frame_inputs["random_r12"] = rng.normal(size=(11, 49, 12)) + 1j * rng.normal(size=(11, 49, 12))
    frame_inputs["random_r16"] = rng.normal(size=(11, 49, 16)) + 1j * rng.normal(size=(11, 49, 16))
    for fname, W0 in frame_inputs.items():
        S = W0.shape[-1]
        steps = 10 if S <= 12 else 8
        key = "frame_" + fname
        log("-- " + key + " (r=%d, steps=%d)" % (S, steps))
        hist, best = run_frame_ap(key, W0, steps=steps, eta=1.0, log=log)
        results["methods"][key] = {"frame_input": fname, "r": int(S), "params": {"steps": steps, "eta": 1.0},
                                   "history": hist, "best_metric": None if best is None else best["metric"]}
        if best is not None:
            ap = os.path.join(ARRAYS, "final_%s_best.npz" % key)
            L.save_arrays(ap, best["rho"], best["B"])
            v = final_verify(best["rho"], best["B"])
            results["methods"][key]["best_verify"] = v
            results["methods"][key]["best_iteration"] = best["it"]
            results["arrays"][key] = {"path": ap, "verify": {k: v[k] for k in (
                "residual_metric", "min_eig_beta", "min_eig_rho", "sum_residual")}}
            log("  BEST %s metric=%.6e at it=%d mineig_beta=%+.2e" % (key, v["residual_metric"], best["it"], v["min_eig_beta"]))

    results["elapsed_seconds"] = round(time.time() - tstart, 2)
    with open(os.path.join(OUT, "final_results.json"), "w") as fh:
        json.dump(results, fh, indent=2)
    log("wrote outputs/final_results.json in %.1fs" % results["elapsed_seconds"])
    lf.close()


if __name__ == "__main__":
    main()
