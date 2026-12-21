#!/usr/bin/env python3
"""Search H-invariant codes for an explicit list of H (from a JSON file).

JSON format: {"H_list": [[[row...],...], ...]}  (each H is r x d integer).
Usage: python3 search_H_list.py d r target Hfile seconds [seed] [max_H]
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

from coset_common import (all_box, decode_rows, encode_rows, valid_subspace)
from search_periodic import QuotientGraph, lift_code


def main():
    d = int(sys.argv[1]); r = int(sys.argv[2])
    target = int(sys.argv[3]); Hfile = sys.argv[4]
    seconds = float(sys.argv[5]) if len(sys.argv) > 5 else 20.0
    seed0 = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    maxH = int(sys.argv[7]) if len(sys.argv) > 7 else 20
    m = d - r
    B = all_box(d)
    rng = np.random.default_rng(seed0)
    Hlist = json.loads(Path(Hfile).read_text())["H_list"]
    print(f"d={d} r={r} m={m} target_k={target} loaded_H={len(Hlist)}", flush=True)
    results = []; best = None
    for hi, H in enumerate(Hlist[:maxH]):
        ok, data = valid_subspace(np.array(H), d, B)
        if not ok:
            continue
        R, pivs, free, D = data
        D_enc = np.unique(encode_rows(D, m))
        G = QuotientGraph(m, decode_rows(D_enc, m))
        t0 = time.time()
        S, it = G.improve(rng, target, seconds=seconds, log=False)
        results.append({"H_index": hi, "Dsize": int(len(D_enc)),
                        "best_k": len(S), "iters": it,
                        "secs": round(time.time() - t0, 2)})
        print(f"  H{hi} D={len(D_enc)}: best_k={len(S)} ({it} iters, {time.time()-t0:.1f}s)", flush=True)
        if best is None or len(S) > best[0]:
            best = (len(S), hi, S, R, pivs, free, len(D_enc))
        if best[0] >= target:
            break
    if best is not None:
        k, hi, S, R, pivs, free, ds = best
        pts = lift_code(R, pivs, free, S, m)
        print(f"BEST d={d} r={r}: k={k} M={len(pts)} Dsize={ds}", flush=True)
        outdir = Path("candidates"); outdir.mkdir(exist_ok=True)
        tag = f"candidate_d{d}_r{r}_k{k}_D{ds}"
        np.save(outdir / f"{tag}_points.npy", pts)
        meta = {"d": d, "r": r, "m": m, "k": k, "M": int(len(pts)),
                "Dsize": ds, "H_index": hi, "R": R.tolist(),
                "pivots": list(map(int, pivs)), "free": list(map(int, free)),
                "quotient_selected_enc": list(map(int, S)),
                "results": results, "seed": seed0, "Hfile": Hfile}
        (outdir / f"{tag}_meta.json").write_text(json.dumps(meta, indent=1))
        print("saved", tag, flush=True)
    out = {"d": d, "r": r, "target_k": target, "results": results,
           "best_k": best[0] if best else 0}
    Path("candidates").mkdir(exist_ok=True)
    Path(f"candidates/summaryH_d{d}_r{r}_seed{seed0}.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
