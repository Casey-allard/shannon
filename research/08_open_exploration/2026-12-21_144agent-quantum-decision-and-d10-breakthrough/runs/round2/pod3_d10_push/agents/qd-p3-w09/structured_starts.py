#!/usr/bin/env python3
"""Round 2: generate fresh maximal d=5 independent sets by grafting from
structured cores:
  (A) d4 M=108 code x maximal d1 independent triple (324 pts) in Z7^5;
  (B) largest slices of the d6 M=1120 seed (5D independent sets) greedily extended;
  (C) random greedy independent sets from structured lower-d codes.
For each maximal code found we record |I| and private-pair count t; any |I|=367
code is a fresh gadget candidate.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error structured_starts.py [seconds]
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
EXPLORE_ROOT = CAMPAIGN_ROOT.parent
PRIOR_ROOT = EXPLORE_ROOT / "2026-12-21_144agent-lower-and-quantum-breakthrough"
D4_WIT = PRIOR_ROOT / "runs/round1/pod3_blowup/agents/lq-p3-w18/witnesses/lq-p3-w18-discrete_z7-d4-M108-v1.json"
D6_SEED = CAMPAIGN_ROOT / "seeds/d6_M1120.json"
D = 5
N = 7 ** D
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
WEIGHTS = np.array([7 ** (D - 1 - k) for k in range(D)], dtype=np.int64)
COORDS = np.array([[(i // 7 ** (D - 1 - k)) % 7 for k in range(D)] for i in range(N)], dtype=np.int64)
NIDX = (((COORDS[:, None, :] + OFFS5[None, :, :]) % 7) @ WEIGHTS).astype(np.int32)


def enc(p):
    i = 0
    for x in p:
        i = i * 7 + int(x)
    return i


def make_state(points):
    Sb = np.zeros(N, dtype=bool)
    cnt = np.zeros(N, dtype=np.int16)
    for p in points:
        v = enc(p) if not isinstance(p, (int, np.integer)) else int(p)
        assert not Sb[v]
        Sb[v] = True
        cnt[NIDX[v]] += 1
    return Sb, cnt


def greedy_fill(Sb, cnt, rng):
    added = 0
    while True:
        add = np.flatnonzero((cnt == 0) & (~Sb))
        if len(add) == 0:
            break
        y = int(add[rng.integers(len(add))])
        Sb[y] = True
        cnt[NIDX[y]] += 1
        added += 1
    return added


def tcount(Sb, cnt):
    return int(np.sum((cnt == 1) & (~Sb)))


def main():
    seconds = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
    rng = np.random.default_rng(20261221)
    d4 = json.loads(D4_WIT.read_text())
    D4 = [tuple(p) for p in d4["points"]]
    assert len(D4) == 108
    # all independent triples in C7 (cyclic no adjacency)
    triples = []
    for a, b, c in itertools.combinations(range(7), 3):
        t = (a, b, c)
        ok = all(min((t[i] - t[j]) % 7, (t[j] - t[i]) % 7) > 1 for i in range(3) for j in range(i + 1, 3))
        if ok:
            triples.append(t)
    print("independent triples in C7:", len(triples), triples, flush=True)
    results = {"product_d4_d1": [], "d6_slices": [], "best_M": 0, "best_t": 0}
    t0 = time.time()
    best_code = None
    # A: product with each triple; greedy fill many random trials
    for triple in triples:
        core = [tuple(list(p) + [x]) for p in D4 for x in triple]
        for trial in range(30):
            Sb, cnt = make_state(core)
            greedy_fill(Sb, cnt, rng)
            size = int(Sb.sum())
            t = tcount(Sb, cnt)
            results["product_d4_d1"].append({"triple": list(triple), "trial": trial,
                                             "size": size, "t": t})
            if size > results["best_M"] or (size == results["best_M"] and t > results["best_t"]):
                if size >= results["best_M"]:
                    results["best_M"] = max(results["best_M"], size)
                    if size == 367 and t > 0:
                        results["best_t"] = max(results["best_t"], t)
                        best_code = [tuple(int(x) for x in COORDS[p]) for p in np.flatnonzero(Sb)]
            if time.time() - t0 > 0.6 * seconds:
                break
        if time.time() - t0 > 0.6 * seconds:
            break
    sizes = [r["size"] for r in results["product_d4_d1"]]
    print("A product d4xd1 trials", len(sizes), "max size", max(sizes) if sizes else None,
          "size hist", {s: sizes.count(s) for s in sorted(set(sizes))}, flush=True)
    # B: d6 slices
    d6 = json.loads(D6_SEED.read_text())
    P6 = [tuple(p) for p in d6["points"]]
    slice_best = []
    for coord in range(6):
        for val in range(7):
            pts = [tuple(p[k] for k in range(6) if k != coord) for p in P6 if p[coord] == val]
            # sample if too many slices
            for trial in range(5):
                Sb, cnt = make_state(pts)
                greedy_fill(Sb, cnt, rng)
                size = int(Sb.sum())
                t = tcount(Sb, cnt)
                rec = {"coord": coord, "val": val, "slice_size": len(pts),
                       "trial": trial, "size": size, "t": t}
                results["d6_slices"].append(rec)
                if size > results["best_M"]:
                    results["best_M"] = size
                if size == 367 and t > results["best_t"]:
                    results["best_t"] = t
                    best_code = [tuple(int(x) for x in COORDS[p]) for p in np.flatnonzero(Sb)]
            if time.time() - t0 > seconds:
                break
        if time.time() - t0 > seconds:
            break
    if results["d6_slices"]:
        ss = [r["size"] for r in results["d6_slices"]]
        print("B d6 slices trials", len(ss), "max size", max(ss), flush=True)
    results["seconds"] = round(time.time() - t0, 2)
    results["best_size"] = results["best_M"]
    if best_code:
        results["best_code"] = [list(p) for p in best_code]
    # summarize only histograms to keep file small
    out = {
        "product_d4_d1_max_size": max(sizes) if sizes else None,
        "product_d4_d1_size_hist": {str(s): sizes.count(s) for s in sorted(set(sizes))},
        "d6_slices_max_size": max([r["size"] for r in results["d6_slices"]]) if results["d6_slices"] else None,
        "d6_slices_size_hist": {str(s): [r["size"] for r in results["d6_slices"]].count(s)
                                for s in sorted(set(r["size"] for r in results["d6_slices"]))},
        "best_367_code_t": results["best_t"] if results["best_M"] == 367 else None,
        "seconds": results["seconds"],
        "all_product_trials": results["product_d4_d1"],
        "all_d6_slice_trials": results["d6_slices"],
    }
    if best_code:
        # save the fresh code in same format as other t files
        Sb, cnt = make_state(best_code)
        out["best_367"] = {"size": len(best_code), "t": tcount(Sb, cnt),
                           "points": [list(p) for p in best_code]}
    (AGENT_DIR / "structured_starts_output.json").write_text(json.dumps(out, indent=1) + "\n")
    print("saved structured_starts_output.json", flush=True)


if __name__ == "__main__":
    main()
