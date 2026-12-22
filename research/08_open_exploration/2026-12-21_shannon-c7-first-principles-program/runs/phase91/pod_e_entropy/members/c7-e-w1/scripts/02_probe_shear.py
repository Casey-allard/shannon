#!/usr/bin/env python3
"""Phase 91 w1: landscape probe of the two hitting-preserving triangular shear
families around CURRENT n27 (LowerShear P in F7^{3x12}, UpperShear P in
F7^{6x6}; P=0 is block-diagonal baseline).  Fresh seed 910211.

Steps:
  A. exhaustive single-entry shears (P has one nonzero entry), both families.
  B. random sparse/dense P samples for sparsity k.
  C. coordinate-descent from best single-entry and best random starts.
Outputs outputs/02_probe_shear.json (+ log).
"""
from __future__ import annotations
import json
import multiprocessing as mp
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
import n27_lib as L
import shear_worker as SW

BASE = 1.2391139908767391442627418413599328882043636893666661
SEED = 910211


def flat(P):
    return [int(x) for x in np.asarray(P, dtype=np.int64).ravel()]


def main():
    t0 = time.time()
    rng = random.Random(SEED)
    nprng = np.random.default_rng(SEED)
    pool = mp.Pool(processes=6, initializer=SW.init_worker)
    res = {"phase": 91, "worker": "c7-pod-e/p91-w1", "probe": "shear_landscape",
           "seed": SEED, "baseline_Rphi": BASE, "steps": {}}

    def batch(payloads):
        return pool.map(SW.eval_payload, payloads, chunksize=1)

    # ---------- A: exhaustive single-entry, all 6 values
    t = time.time()
    payloads = []
    meta = []
    for kind, shp in (("lower", (3, 12)), ("upper", (6, 6))):
        for i in range(shp[0]):
            for j in range(shp[1]):
                for a in range(1, 7):
                    P = np.zeros(shp, dtype=np.int64)
                    P[i, j] = a
                    payloads.append((kind, flat(P)))
                    meta.append((kind, i, j, a))
    out = batch(payloads)
    for r, m in zip(out, meta):
        r["meta"] = m
    by_kind = {}
    for kind in ("lower", "upper"):
        rr = [r for r in out if r["kind"] == kind]
        rr.sort(key=lambda x: x["R_phi"])
        by_kind[kind] = {"n": len(rr), "best": rr[:8], "worst": rr[-3:],
                         "n_below_base": sum(1 for x in rr if x["R_phi"] < BASE - 1e-12)}
    res["steps"]["single_entry"] = {"seconds": round(time.time() - t, 1),
                                     "details": by_kind}
    print("A single entry sec", res["steps"]["single_entry"]["seconds"],
          "lower best", by_kind["lower"]["best"][0]["R_phi"],
          "upper best", by_kind["upper"]["best"][0]["R_phi"], flush=True)

    # ---------- B: random sparse/dense samples
    t = time.time()
    payloads = []
    meta = []
    samples_by_sparsity = {}
    for kind, shp in (("lower", (3, 12)), ("upper", (6, 6))):
        npar = shp[0] * shp[1]
        ks = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, npar]
        for k in ks:
            n_samp = 90 if kind == "lower" else 45
            for _ in range(n_samp):
                P = np.zeros(npar, dtype=np.int64)
                idx = nprng.choice(npar, size=k, replace=False)
                P[idx] = nprng.integers(1, 7, size=k)
                P = P.reshape(shp)
                payloads.append((kind, flat(P)))
                meta.append((kind, k))
    out = batch(payloads)
    best_by_k = {}
    best_rand_by_kind = {}
    rand_out = list(out)
    for r, (kind, k) in zip(out, meta):
        key = f"{kind}_k{k}"
        rec = best_by_k.get(key)
        if rec is None or r["R_phi"] < rec["R_phi"]:
            best_by_k[key] = r
        if kind not in best_rand_by_kind or r["R_phi"] < best_rand_by_kind[kind]["R_phi"]:
            best_rand_by_kind[kind] = r
        if kind.endswith("x"):
            pass
    res["steps"]["random_sparsity"] = {
        "seconds": round(time.time() - t, 1), "n_evals": len(out),
        "best_by_sparsity": {k: {"R_phi": v["R_phi"], "R2": v["R2"], "D": v["D"],
                                  "flat": v["flat"], "kind": v["kind"]} for k, v in best_by_k.items()},
        "n_below_base": sum(1 for r in out if r["R_phi"] < BASE - 1e-12),
        "best_by_kind": {k: {"R_phi": v["R_phi"], "R2": v["R2"], "D": v["D"],
                              "flat": v["flat"]} for k, v in best_rand_by_kind.items()},
    }
    random_best_all = min(rand_out, key=lambda x: x["R_phi"])
    print("B random", res["steps"]["random_sparsity"]["seconds"], "evals", len(out),
          "best", res["steps"]["random_sparsity"]["global_best"]["R_phi"], flush=True)

    # ---------- C: coordinate descent from selected starts
    starts = []
    # best single-entry and random starts for both families
    for kind, shp in (("lower", (3, 12)), ("upper", (6, 6))):
        starts.append((f"{kind}_single_best", kind,
                       flat(np.array(by_kind[kind]["best"][0]["flat"]).reshape(shp))))
        starts.append((f"{kind}_random_best", kind,
                       flat(np.array(best_rand_by_kind[kind]["flat"]).reshape(shp))))
    # add 2 fresh random sparse lower starts
    for tag in ("r1", "r2"):
        P = np.zeros((3, 12), dtype=np.int64)
        idx = nprng.choice(36, size=4, replace=False)
        P.ravel()[idx] = nprng.integers(1, 7, size=4)
        starts.append((f"lower_rand4_{tag}", "lower", flat(P)))
    cd_results = []
    for tag, kind, f0 in starts:
        P = np.array(f0, dtype=np.int64)
        cur = batch([(kind, flat(P))])[0]
        hist = [{"R_phi": cur["R_phi"], "D": cur["D"], "P": flat(P)}]
        t = time.time()
        for sweep in range(8):
            if time.time() - t0 > 600:
                break
            payloads = []
            metas = []
            for i in range(3 if kind == "lower" else 6):
                for j in range(12 if kind == "lower" else 6):
                    for a in range(7):
                        if a == P[i * (12 if kind == "lower" else 6) + j]:
                            continue
                        Q = P.copy()
                        Q[i * (12 if kind == "lower" else 6) + j] = a
                        payloads.append((kind, flat(Q.reshape(3, 12) if kind == "lower" else Q.reshape(6, 6))))
                        metas.append((i * (12 if kind == "lower" else 6) + j, a))
            out = batch(payloads)
            bi = min(range(len(out)), key=lambda z: out[z]["R_phi"])
            b = out[bi]
            if b["R_phi"] < cur["R_phi"] - 1e-14:
                P[metas[bi][0]] = metas[bi][1]
                cur = b
                hist.append({"R_phi": cur["R_phi"], "D": cur["D"], "P": flat(P),
                             "move": metas[bi]})
                print("  CD", tag, "sweep", sweep, "Rphi", cur["R_phi"],
                      "D", cur["D"], "move", metas[bi], flush=True)
            else:
                break
        cd_results.append({"tag": tag, "kind": kind, "start": f0,
                           "final_R_phi": cur["R_phi"], "final_D": cur["D"],
                           "final_P": flat(P), "history": hist,
                           "seconds": round(time.time() - t, 1)})
        res["steps"]["coordinate_descent"] = cd_results
        (OUT / "02_probe_shear.json").write_text(json.dumps(res, indent=1))
    pool.close()
    pool.join()
    res["seconds_total"] = round(time.time() - t0, 1)
    lows = ([r["R_phi"] for r in by_kind["lower"]["best"] + by_kind["upper"]["best"]])
    lows += [r["R_phi"] for r in rand_out]
    lows += [h["R_phi"] for v in cd_results for h in v["history"]]
    res["found_below_baseline"] = bool(min(lows) < BASE - 1e-12)
    res["overall_min_Rphi"] = min(lows)
    res["n_evals_total"] = len(payloads)  # last step count only; see steps
    (OUT / "02_probe_shear.json").write_text(json.dumps(res, indent=1))
    print("DONE probe best", res["overall_min_Rphi"], "below", res["found_below_baseline"],
          "sec", res["seconds_total"], flush=True)


if __name__ == "__main__":
    main()
