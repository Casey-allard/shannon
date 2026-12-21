#!/usr/bin/env python3
"""qd-p2-w10 bounded multi-start d=9 search on C7^2 (m=11).

Groups:
  k1        rank-one-per-site projective frames W_i (49x9), complex & real
  k2        factor-rank s=2, complex & real
  k35       factor-rank s=3,4,5, complex & real
  k69       factor-rank s=6,7,8,9, complex & real
  rpolish   residual-aligned R objective runs (K=9/1/2)
  lbfgsb    scipy L-BFGS-B penalty runs
Records every run to outputs/results.jsonl; saves best arrays per (K,real,obj)
by Fo and by residual metric; writes outputs/summary.json.

Usage: python -B run_search.py --group k1
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import frame9 as f9  # noqa: E402

AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ARRAYS = os.path.join(OUT, "arrays")
RESULTS = os.path.join(OUT, "results.jsonl")
SUMMARY = os.path.join(OUT, "summary.json")
BEST = os.path.join(OUT, "best_by_config.json")
PRIOR = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
         "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
         "runs/round2/pod4_lower_round2")
PRIOR_COMMON = os.path.join(PRIOR, "common")
sys.path.insert(0, PRIOR_COMMON)
import c7sq  # noqa: E402

for d in (OUT, ARRAYS):
    os.makedirs(d, exist_ok=True)


def _load_json(path, default):
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh)
    return default


def _save_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True)
    os.replace(tmp, path)


def metrics_from_Q(Q, lam, objective="Fo"):
    """Full verification metrics using PRIOR common/c7sq.py verify_ensemble."""
    rho, betas, Y = f9.frame_to_betas(Q, lam)
    v = c7sq.verify_ensemble(rho, betas)
    Fo = float(f9.objective_grad(Q, lam, need_grad=False)[0])
    R = float(f9.objective_grad_R(Q, lam, need_grad=False)[0])
    keep = ["sum_residual", "cross_product_fro_max", "residual_metric",
            "min_eig_rho", "min_eig_beta", "hermiticity_rho",
            "hermiticity_beta_max", "feasible_numeric_1e-12"]
    out = {k: (bool(v[k]) if isinstance(v[k], bool) else float(v[k])) for k in keep}
    out.update({"Fo": Fo, "R": R, "r": int(Q.shape[-1]), "K": int(Q.shape[2]),
                "m": int(Q.shape[0])})
    return out, rho, betas, Y


def save_arrays(tag, Q, lam, meta, rho=None, betas=None, Y=None):
    if rho is None:
        rho, betas, Y = f9.frame_to_betas(Q, lam)
    npz = os.path.join(ARRAYS, tag + ".npz")
    np.savez(npz, Q=np.asarray(Q), lam=np.asarray(lam),
             rho=np.asarray(rho), betas=np.asarray(betas), Y=np.asarray(Y))
    man = {
        "file": os.path.basename(npz),
        "meta": meta,
        "hashes": {
            "Q": c7sq.hash_array(Q), "lam": c7sq.hash_array(lam),
            "rho": c7sq.hash_array(rho), "betas": c7sq.hash_array(betas),
        },
    }
    _save_json(os.path.join(ARRAYS, tag + ".manifest.json"), man)
    return npz


def build_seed(spec):
    fam = spec["family"]
    K = spec["K"]
    real = spec["real"]
    seed = spec.get("seed", 0)
    variant = spec.get("variant", 0)
    dtype = np.float64 if real else np.complex128
    if fam == "random":
        return f9.seed_random(11, K, 9, seed, real=real)
    if fam == "dft":
        return f9.seed_dft(11, K, 9, seed, real=real, variant=variant)
    if fam == "clock":
        return f9.seed_clock_shift(11, K, 9, seed, real=real)
    if fam == "lovasz":
        return f9.seed_lovasz(11, K, 9, seed, real=real, mode=variant)
    if fam == "m10":
        return f9.seed_m10_classical(11, K, 9, seed, real=real)
    if fam == "warm_w03":
        z = np.load(os.path.join(PRIOR, "agents/lq-p4l-w03/outputs/best/best_r9_s2.npz"))
        Qraw = np.asarray(z["Q"])
        if real:
            Q = f9.orthonormalize_Q(np.ascontiguousarray(Qraw.real, dtype=np.float64),
                                    dtype=np.float64)
        else:
            Q = np.ascontiguousarray(Qraw, dtype=np.complex128)
        lam = np.asarray(z["lam"], dtype=np.float64)
        if K == 2:
            return Q, lam
        # zero-pad extra K-2 blocks then exact-sum project
        W = (Q * lam[None, None, None, :]).reshape(11, 49 * 2, 9)
        W2 = np.zeros((11, 49 * K, 9), dtype=dtype)
        W2[:, :98, :] = W
        Qf, lamf = f9.frame_project(W2, dtype=dtype)
        return Qf.reshape(11, 49, K, 9), lamf
    if fam == "prior":
        r = int(spec["prior_r"])
        scan = _load_json(os.path.join(OUT, "prior_scan.json"), {})
        rel = scan["best_by_rank"][str(r)]["path"]
        z = np.load(os.path.join(PRIOR, rel))
        betas = np.asarray(z["betas"], dtype=np.complex128)
        Q, lam = f9.seed_from_betas(betas, K, 9, dtype=dtype, seed=seed,
                                    perturb=float(spec.get("perturb", 0.0)))
        return Q, lam
    raise ValueError(fam)


def run_adam(spec):
    t0 = time.time()
    K, real = spec["K"], spec["real"]
    obj = spec.get("objective", "Fo")
    Q0, lam0 = build_seed(spec)
    met0, _, _, _ = metrics_from_Q(Q0, lam0)
    res = f9.adam_run(Q0, lam0, steps=int(spec.get("steps", 300)),
                      lr=float(spec.get("lr", 0.03)), lr_decay="cosine",
                      min_lr_ratio=float(spec.get("min_lr_ratio", 0.05)),
                      objective=obj)
    Q, lam = res["Q"], res["lam"]
    met, rho, betas, Y = metrics_from_Q(Q, lam)
    rec = {
        "ts": time.strftime("%Y-%m-%dT%H:%M:%S"), "kind": "adam",
        "group": spec.get("group", ""), "K": K, "real": bool(real),
        "objective": obj, "family": spec["family"], "seed": spec.get("seed", 0),
        "variant": spec.get("variant", 0), "prior_r": spec.get("prior_r"),
        "steps": int(spec.get("steps", 300)), "lr": float(spec.get("lr", 0.03)),
        "Fo_init": met0["Fo"], "R_init": met0["R"],
        "residual_init": met0["residual_metric"],
        "Fo_final": met["Fo"], "R_final": met["R"],
        "best_Fo": float(res.get("best_Fo", met["Fo"])),
        "best_R": float(res.get("best_R", met["R"])),
        "metrics": met, "elapsed": float(time.time() - t0),
    }
    tag = f"adam_K{K}_{'R' if real else 'C'}_{obj}_{spec['family']}_s{spec.get('seed',0)}_v{spec.get('variant',0)}"
    if spec.get("prior_r") is not None:
        tag += f"_p{spec['prior_r']}"
    rec["tag"] = tag
    return rec, Q, lam, rho, betas, Y, tag


def run_lbfgsb(spec):
    t0 = time.time()
    K, real = spec["K"], spec["real"]
    dtype = np.float64 if real else np.complex128
    Q0, lam0 = build_seed(spec)
    X0 = (Q0 * lam0[None, None, None, :]).reshape(11, 49 * K, 9)
    met0, _, _, _ = metrics_from_Q(Q0, lam0)
    r = f9.lbfgsb_raw(X0, mu_sum=float(spec.get("mu_sum", 20.0)),
                      mu_trace=float(spec.get("mu_trace", 20.0)),
                      maxiter=int(spec.get("maxiter", 80)), dtype=dtype,
                      ftol=1e-14, gtol=1e-9)
    Q, lam = f9.frame_project(r["W"], dtype=dtype)
    Q = Q.reshape(11, 49, K, 9)
    met, rho, betas, Y = metrics_from_Q(Q, lam)
    rec = {
        "ts": time.strftime("%Y-%m-%dT%H:%M:%S"), "kind": "lbfgsb",
        "group": spec.get("group", ""), "K": K, "real": bool(real),
        "objective": "Fo_penalty", "family": spec["family"],
        "seed": spec.get("seed", 0), "variant": spec.get("variant", 0),
        "prior_r": spec.get("prior_r"),
        "maxiter": int(spec.get("maxiter", 80)),
        "Fo_init": met0["Fo"], "R_init": met0["R"],
        "residual_init": met0["residual_metric"],
        "Fo_final": met["Fo"], "R_final": met["R"],
        "nit": r["nit"], "nfev": r["nfev"], "success": r["success"],
        "message": r["message"], "lbfgsb_info": r["info"],
        "metrics": met, "elapsed": float(time.time() - t0),
    }
    tag = f"lbfgsb_K{K}_{'R' if real else 'C'}_{spec['family']}_s{spec.get('seed',0)}"
    rec["tag"] = tag
    return rec, Q, lam, rho, betas, Y, tag


def update_best(rec, Q, lam, rho, betas, Y, tag):
    best = _load_json(BEST, {"by_Fo": {}, "by_residual": {}, "overall_Fo": None,
                             "overall_residual": None, "saved_tags": []})
    met = rec["metrics"]
    keyF = f"K{rec['K']}_{'R' if rec['real'] else 'C'}_{rec.get('objective','Fo')}"
    candF = {"tag": tag, "Fo": met["Fo"], "R": met["R"],
             "residual_metric": met["residual_metric"],
             "min_eig_beta": met["min_eig_beta"]}
    saveF = False
    if keyF not in best["by_Fo"] or candF["Fo"] < best["by_Fo"][keyF]["Fo"]:
        best["by_Fo"][keyF] = candF
        saveF = True
    if best["overall_Fo"] is None or candF["Fo"] < best["overall_Fo"].get("Fo", float("inf")):
        best["overall_Fo"] = candF
    # residual best keyed by K,real
    keyR = f"K{rec['K']}_{'R' if rec['real'] else 'C'}"
    candR = {"tag": tag, "Fo": met["Fo"], "R": met["R"],
             "residual_metric": met["residual_metric"],
             "cross": met["cross_product_fro_max"],
             "sum": met["sum_residual"], "min_eig_beta": met["min_eig_beta"],
             "min_eig_rho": met["min_eig_rho"], "feasible": met["feasible_numeric_1e-12"]}
    saveR = False
    if keyR not in best["by_residual"] or candR["residual_metric"] < best["by_residual"][keyR]["residual_metric"]:
        best["by_residual"][keyR] = candR
        saveR = True
    if best["overall_residual"] is None or candR["residual_metric"] < best["overall_residual"].get("residual_metric", float("inf")):
        best["overall_residual"] = candR
    saved = []
    if saveF:
        save_arrays("bestFo_" + tag, Q, lam, {"record": rec}, rho, betas, Y)
        saved.append("bestFo_" + tag)
    if saveR:
        save_arrays("bestRes_" + tag, Q, lam, {"record": rec}, rho, betas, Y)
        saved.append("bestRes_" + tag)
    if saved:
        best["saved_tags"].extend(saved)
    _save_json(BEST, best)
    return best


def trivial_baseline():
    """Exact completely depolarising POVM beta_i^u = I_9/441, rho=I_9/9."""
    Q = np.zeros((11, 49, 9, 9), dtype=np.complex128)
    for u in range(49):
        for k in range(9):
            Q[:, u, k, k] = 1.0 / 7.0
    lam = np.ones(9) / 3.0
    met, rho, betas, Y = metrics_from_Q(Q, lam)
    rec = {"ts": time.strftime("%Y-%m-%dT%H:%M:%S"), "kind": "analytic_baseline",
           "group": "baseline", "K": 9, "real": False, "objective": "control",
           "family": "trivial_uniform", "seed": 0, "variant": 0,
           "prior_r": None, "Fo_init": met["Fo"], "R_init": met["R"],
           "residual_init": met["residual_metric"], "Fo_final": met["Fo"],
           "R_final": met["R"], "best_Fo": met["Fo"], "best_R": met["R"],
           "metrics": met, "elapsed": 0.0, "tag": "trivial_uniform_K9"}
    save_arrays("trivial_uniform_K9", Q, lam, {"record": rec}, rho, betas, Y)
    return rec, Q, lam, rho, betas, Y


# ---------------------------------------------------------------------------
# group definitions
# ---------------------------------------------------------------------------
def specs_k1():
    out = []
    for real in (False, True):
        R = "R" if real else "C"
        for s in (0, 1, 2):
            out.append(dict(group="k1", K=1, real=real, family="random", seed=s, steps=220, lr=0.05))
        for v in (0, 1):
            out.append(dict(group="k1", K=1, real=real, family="dft", seed=v, variant=v, steps=220, lr=0.05))
        for s in (0, 1):
            out.append(dict(group="k1", K=1, real=real, family="clock", seed=s, steps=220, lr=0.05))
        for s in (0, 1):
            out.append(dict(group="k1", K=1, real=real, family="lovasz", seed=s, steps=220, lr=0.05))
        for s in (0, 1):
            out.append(dict(group="k1", K=1, real=real, family="m10", seed=s, steps=220, lr=0.05))
        # residual-aligned R objective on a few K=1 starts
        for fam in ("m10", "random"):
            out.append(dict(group="k1", K=1, real=real, family=fam, seed=7, steps=180, lr=0.03, objective="R"))
    return out


def specs_k2():
    out = []
    for real in (False, True):
        out.append(dict(group="k2", K=2, real=real, family="warm_w03", seed=0, steps=190, lr=0.03))
        for s in (0, 1):
            out.append(dict(group="k2", K=2, real=real, family="random", seed=s, steps=190, lr=0.03))
        out.append(dict(group="k2", K=2, real=real, family="dft", seed=0, variant=0, steps=190, lr=0.03))
        out.append(dict(group="k2", K=2, real=real, family="dft", seed=1, variant=1, steps=190, lr=0.03))
        out.append(dict(group="k2", K=2, real=real, family="clock", seed=0, steps=190, lr=0.03))
        out.append(dict(group="k2", K=2, real=real, family="lovasz", seed=0, steps=190, lr=0.03))
        out.append(dict(group="k2", K=2, real=real, family="m10", seed=0, steps=190, lr=0.03))
        for r in range(3, 9):
            out.append(dict(group="k2", K=2, real=real, family="prior", prior_r=r, seed=r, steps=170, lr=0.03))
        out.append(dict(group="k2", K=2, real=real, family="m10", seed=7, steps=170, lr=0.03, objective="R"))
        out.append(dict(group="k2", K=2, real=real, family="warm_w03", seed=7, steps=170, lr=0.03, objective="R"))
    return out


def specs_k35():
    out = []
    for K in (3, 4, 5):
        for real in (False, True):
            out.append(dict(group="k35", K=K, real=real, family="warm_w03", seed=0, steps=150, lr=0.03))
            for s in (0, 1):
                out.append(dict(group="k35", K=K, real=real, family="random", seed=s, steps=150, lr=0.03))
            out.append(dict(group="k35", K=K, real=real, family="dft", seed=0, variant=0, steps=150, lr=0.03))
            out.append(dict(group="k35", K=K, real=real, family="m10", seed=0, steps=150, lr=0.03))
            out.append(dict(group="k35", K=K, real=real, family="prior", prior_r=K, seed=K, steps=140, lr=0.03))
            if not real:
                out.append(dict(group="k35", K=K, real=real, family="clock", seed=0, steps=150, lr=0.03))
                out.append(dict(group="k35", K=K, real=real, family="lovasz", seed=0, steps=150, lr=0.03))
    return out


def specs_k69():
    out = []
    for K in (6, 7, 8, 9):
        for real in (False, True):
            out.append(dict(group="k69", K=K, real=real, family="warm_w03", seed=0, steps=130, lr=0.02))
            out.append(dict(group="k69", K=K, real=real, family="random", seed=0, steps=130, lr=0.02))
            out.append(dict(group="k69", K=K, real=real, family="dft", seed=0, variant=0, steps=130, lr=0.02))
            out.append(dict(group="k69", K=K, real=real, family="m10", seed=0, steps=130, lr=0.02))
            if not real:
                out.append(dict(group="k69", K=K, real=real, family="clock", seed=0, steps=130, lr=0.02))
                out.append(dict(group="k69", K=K, real=real, family="lovasz", seed=0, steps=130, lr=0.02))
        # prior d=3..8 embeddings into K=9 (primary assignment); subset for K=6..8
        if K == 9:
            for r in range(3, 9):
                out.append(dict(group="k69", K=K, real=False, family="prior", prior_r=r, seed=r, steps=130, lr=0.02))
                out.append(dict(group="k69", K=K, real=True, family="prior", prior_r=r, seed=r, steps=110, lr=0.02))
        else:
            for r in (K - 2, K):
                if 3 <= r <= 8:
                    out.append(dict(group="k69", K=K, real=False, family="prior", prior_r=r, seed=r, steps=110, lr=0.02))
    return out


def specs_rpolish():
    out = []
    for K in (1, 2, 5, 9):
        for fam, seed in (("random", 0), ("m10", 0)):
            out.append(dict(group="rpolish", K=K, real=False, family=fam, seed=seed,
                            steps=170 if K <= 5 else 110, lr=0.02, objective="R"))
        out.append(dict(group="rpolish", K=K, real=True, family="random", seed=0,
                        steps=170 if K <= 5 else 110, lr=0.02, objective="R"))
    return out


def specs_lbfgsb():
    out = []
    for K, fam, seed, mit in [(1, "m10", 0, 80), (1, "random", 0, 60),
                              (2, "warm_w03", 0, 80), (2, "m10", 0, 60),
                              (5, "m10", 0, 60), (9, "m10", 0, 60),
                              (9, "random", 0, 50)]:
        out.append(dict(group="lbfgsb", K=K, real=False, family=fam, seed=seed,
                        variant=0, maxiter=mit))
    out.append(dict(group="lbfgsb", K=1, real=True, family="m10", seed=0, variant=0, maxiter=60))
    out.append(dict(group="lbfgsb", K=9, real=True, family="m10", seed=0, variant=0, maxiter=50))
    return out


GROUPS = {"k1": specs_k1, "k2": specs_k2, "k35": specs_k35, "k69": specs_k69,
          "rpolish": specs_rpolish, "lbfgsb": specs_lbfgsb}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, choices=list(GROUPS) + ["baseline"])
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    t0 = time.time()
    if args.group == "baseline":
        rec, Q, lam, rho, betas, Y = trivial_baseline()
        with open(RESULTS, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        update_best(rec, Q, lam, rho, betas, Y, "trivial_uniform_K9")
        print("baseline", rec["metrics"])
        return
    specs = GROUPS[args.group]()
    if args.limit:
        specs = specs[:args.limit]
    print(f"group {args.group}: {len(specs)} runs")
    for i, spec in enumerate(specs):
        try:
            if spec["family"] == "lbfgsb" or args.group == "lbfgsb":
                rec, Q, lam, rho, betas, Y, tag = run_lbfgsb(spec)
            else:
                rec, Q, lam, rho, betas, Y, tag = run_adam(spec)
            with open(RESULTS, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            best = update_best(rec, Q, lam, rho, betas, Y, tag)
            print(f"[{i+1}/{len(specs)}] {tag}: Fo {rec['Fo_init']:.3e}->{rec['Fo_final']:.3e} "
                  f"R {rec['R_init']:.3e}->{rec['R_final']:.3e} "
                  f"res {rec['residual_init']:.3e}->{rec['metrics']['residual_metric']:.3e} "
                  f"({rec['elapsed']:.1f}s)", flush=True)
        except Exception as e:  # noqa: BLE001
            print(f"[{i+1}/{len(specs)}] ERROR {spec}: {type(e).__name__}: {e}", flush=True)
            with open(os.path.join(OUT, "errors.log"), "a") as fh:
                fh.write(json.dumps({"spec": spec, "error": repr(e)}) + "\n")
    # refresh summary
    best = _load_json(BEST, {})
    summary = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "group": args.group,
               "n_runs_group": len(specs), "elapsed_group_s": time.time() - t0,
               "overall_Fo": best.get("overall_Fo"),
               "overall_residual": best.get("overall_residual"),
               "by_residual": best.get("by_residual", {}),
               "by_Fo": best.get("by_Fo", {})}
    _save_json(SUMMARY, summary)
    print("group elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
