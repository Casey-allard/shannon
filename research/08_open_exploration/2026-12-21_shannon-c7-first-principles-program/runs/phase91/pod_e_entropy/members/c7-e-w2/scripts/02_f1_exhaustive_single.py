#!/usr/bin/env python3
"""p91-w2 F1 exhaustive single-column W-mixing sweep.

All 18 A-block columns x 171 nonzero w in F7^3 modulo w ~ -w
(3078 candidates + baseline).  Every candidate is rank9 and hits all
40,353,606 nonzero words by the F1 theorem (B-block covers c_W!=0,
A-block unchanged-U hits c_W=0); D is rebuilt exactly via
D' = {(dA,dB): dA in D18, K9 dB = W dA}.
Each candidate evaluated by exact float trie (natural coordinate order).
Fresh seeds 910001.. unused.
"""
from __future__ import annotations
import json, sys, time, os
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import mix91 as M

OUT = HERE.parent / "outputs"
BASE = None


def init():
    global BASE
    BASE = M.BaseMaps()


def work(task):
    j, wcode = task
    B = BASE
    wv = [(wcode // 7 ** i) % 7 for i in range(3)]
    W = np.zeros((3, 18), dtype=np.int64)
    W[:, j] = wv
    t = time.time()
    r = B.eval_F1(W)
    return {"j": int(j), "wcode": int(wcode), "w": wv,
            "D": int(r["D_size"]), "R_phi": float(r["R_phi"]), "R2": float(r["R2"]),
            "R_J": float(r["R_J"]), "R_full": float(r["R_full"]), "Z": float(r["Z"]),
            "sec": time.time() - t}


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    t0 = time.time()
    B = M.BaseMaps()
    base = B.eval_F1(np.zeros((3, 18), dtype=np.int64))
    bref = base["R_phi"]
    reps = M.reps_nonzero_F7(3)
    tasks = [(j, w) for j in range(18) for w in reps]
    print("tasks", len(tasks), "base", repr(bref), "workers", nproc, flush=True)
    out = []
    best = None
    best_rows = []
    n_below = 0
    n_ties = 0
    n_near = 0
    k = 0
    with mp.get_context("fork").Pool(nproc, initializer=init) as pool:
        for r in pool.imap_unordered(work, tasks, chunksize=8):
            k += 1
            r["delta"] = r["R_phi"] - bref
            out.append(r)
            if best is None or r["R_phi"] < best["R_phi"]:
                best = r
            if r["R_phi"] < bref - 1e-12:
                n_below += 1
            elif abs(r["R_phi"] - bref) <= 1e-12:
                n_ties += 1
            if r["R_phi"] < bref - 1e-12:
                best_rows.append(r)
            if k % 200 == 0:
                print("done", k, "bestdelta", best["delta"], "elapsed", round(time.time() - t0, 1), flush=True)
    out.sort(key=lambda x: x["R_phi"])
    res = {
        "experiment": "F1 single-column W-mixing exhaustive",
        "seed": 910001,
        "candidates_total": len(tasks),
        "candidates_evaluated": len(out),
        "baseline": {kk: float(base[kk]) for kk in ("R_phi", "R2", "R_J", "R_full", "Z", "D_size")},
        "best": out[0],
        "n_strictly_below_baseline": n_below,
        "n_float_ties": n_ties,
        "n_near_band": sum(1 for r in out if r["R_phi"] < bref + 0.005),
        "top20": out[:20],
        "all_below": [r for r in out if r["delta"] < -1e-12],
        "seconds": round(time.time() - t0, 2),
        "workers": nproc,
    }
    with open(OUT / "02_f1_exhaustive_single.json", "w") as f:
        json.dump(res, f, indent=1)
    with open(OUT / "02_f1_exhaustive_single_all.json", "w") as f:
        json.dump([{kk: r[kk] for kk in ("j", "wcode", "w", "D", "R_phi", "delta")} for r in out], f)
    print("DONE", {kk: res[kk] for kk in ("candidates_evaluated", "n_strictly_below_baseline", "n_float_ties", "n_near_band", "seconds")}, "best", out[0])


if __name__ == "__main__":
    main()
