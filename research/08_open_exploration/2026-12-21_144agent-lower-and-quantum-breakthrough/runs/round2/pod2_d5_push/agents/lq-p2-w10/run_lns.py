#!/usr/bin/env python3
"""Driver for the probe batches reported by lq-p2-w10 (Round 2, pod2_d5_push).

Stopped at lead hard stop before the full multi-family sweep was launched.
The three probe batches below are the computations that were actually run;
results are transcribed in results/probe_summary.json and were produced by
these code paths.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from lns_core import D5LNS

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEED = CAMPAIGN / "seeds" / "d5_M367.txt"
OUT = HERE / "results"


def probe_void_c2(L, limit=10):
    c2 = [t for t, m in enumerate(L.outside_mask) if m.bit_count() == 2]
    rows = []
    for t in c2[:limit]:
        m = L.outside_mask[t]
        R = [i for i in range(L.M) if (m >> i) & 1]
        rec = L.solve_window(R, time_limit=30.0, kind="void_c2",
                             params={"void": int(L.outside[t])})
        rows.append({"R": R, "n_F": rec["n_F"], "n_W": rec["n_W"],
                     "alpha": rec["alpha"], "gain": rec["gain"],
                     "status": rec["milp"]["status"],
                     "seconds": rec["milp"]["seconds"]})
    return {"c2_total": len(c2), "rows": rows,
            "max_gain": max(r["gain"] for r in rows),
            "all_optimal": all(L.cache[tuple(r["R"])]["optimal"] for r in rows)}


def probe_random(L, sizes=(5, 10, 20, 30, 40, 60, 80, 120, 200),
                 trials=5, seed=0):
    rng = np.random.default_rng(seed)
    out = {}
    for k in sizes:
        rows = []
        Fs = []
        for _ in range(trials):
            R = sorted(rng.choice(L.M, k, replace=False).tolist())
            t0 = time.time()
            rec = L.solve_window(R, time_limit=60.0, kind="random_probe")
            dt = time.time() - t0
            Fs.append(rec["n_F"])
            rows.append([round(dt, 2), round(float(rec["milp"]["seconds"]), 2),
                         rec["milp"]["status"], rec["alpha"], rec["gain"]])
        out[str(k)] = {"F": Fs, "results": rows}
    return out


def probe_seven(L):
    c1 = []
    for t, m in enumerate(L.outside_mask):
        if m.bit_count() == 1:
            i = (m & -m).bit_length() - 1
            c1.append((int(L.outside[t]), i))
    R = sorted(set(i for v, i in c1))
    full = L.solve_window(R, time_limit=120.0, kind="seven_single_conflict",
                          store_solution=True)
    prefixes = []
    for k in range(1, 8):
        r = L.solve_window(R[:k], time_limit=30.0, kind="seven_prefix")
        prefixes.append({"k": k, "n_F": r["n_F"], "alpha": r["alpha"],
                         "gain": r["gain"]})
    return {"c1": [{"void": list(v), "seed_index": i} for v, i in c1],
            "union": {"R": R, "n_F": full["n_F"], "alpha": full["alpha"],
                      "gain": full["gain"], "optimal": full["optimal"],
                      "seconds": full["milp"]["seconds"]},
            "prefixes": prefixes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe", default="all",
                    choices=["all", "void_c2", "random", "seven"])
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    t0 = time.time()
    L = D5LNS(SEED)
    print(f"build {time.time()-t0:.2f}s M={L.M} c_count={L.c_count[:6]}",
          flush=True)
    res = {}
    if a.probe in ("all", "void_c2"):
        res["void_c2"] = probe_void_c2(L)
        print("void_c2 max_gain", res["void_c2"]["max_gain"],
              "c2_total", res["void_c2"]["c2_total"], flush=True)
    if a.probe in ("all", "random"):
        res["random"] = probe_random(L)
        mx = max(r[4] for v in res["random"].values() for r in v["results"])
        print("random max_gain", mx, flush=True)
    if a.probe in ("all", "seven"):
        res["seven"] = probe_seven(L)
        print("seven gain", res["seven"]["union"]["gain"], flush=True)
    (OUT / f"probe_{a.probe}.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
