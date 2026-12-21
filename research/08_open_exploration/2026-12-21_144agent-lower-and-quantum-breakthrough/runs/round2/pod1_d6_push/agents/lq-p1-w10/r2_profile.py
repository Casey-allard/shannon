"""Round-2 profile of START d6 M=1120 + exact full allowed-pool sizes for release sets.

Writes r2_profile_output.json next to this script.
Invocation:
  TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_profile.py
"""
from __future__ import annotations

import itertools
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import r2lib
import verify_lib

HERE = Path(__file__).resolve().parent
Q = 7
D = 6


def main() -> None:
    t0 = time.time()
    pts = r2lib.load_start_pts()
    M = len(pts)
    arr = np.zeros((Q,) * D, dtype=np.uint8)
    for p in pts:
        arr[tuple(int(x) for x in p)] = 1
    neigh = r2lib.build_neigh(pts)
    mult = r2lib.coverage(neigh)
    uncovered = int((mult == 0).sum())
    shap = tuple(range(D))

    # two-method exact verification of START
    v = verify_lib.verify_both([tuple(int(x) for x in p) for p in pts], D)
    out: dict = {
        "start": str(r2lib.START),
        "d": D, "M": M,
        "verify_two_methods": v,
        "uncovered_cells": uncovered,
        "maximal": uncovered == 0,
        "conflict_multiplicity_histogram": {str(k): int(vv) for k, vv in zip(*np.unique(mult, return_counts=True))},
        "mean_conflict_multiplicity_on_covered": float(mult[mult > 0].mean()),
    }

    # fibers
    fib = {}
    for j in range(D):
        counts = [int(x) for x in arr.sum(axis=tuple(k for k in range(D) if k != j))]
        fib[f"j{j}"] = {"counts": counts, "min": min(counts), "max": max(counts),
                        "min_slices": [a for a in range(Q) if counts[a] == min(counts)],
                        "max_slices": [a for a in range(Q) if counts[a] == max(counts)]}
    out["one_d_fibers"] = fib

    # 2D slices
    sl = {}
    for j, k in itertools.combinations(range(D), 2):
        axes = tuple(x for x in range(D) if x not in (j, k))
        mat = np.asarray(arr.sum(axis=axes), dtype=np.int64)
        vals = mat.reshape(-1)
        sl[f"j{j}_k{k}"] = {"matrix": mat.tolist(), "min": int(vals.min()), "max": int(vals.max()),
                            "zeros": int((vals == 0).sum()), "nonzero": int((vals > 0).sum()),
                            "sum": int(vals.sum())}
    out["two_d_slices"] = sl

    # tail patterns for prefix0123/tail45 etc.
    def pattern_stats(prefix_axes, tail_axes):
        by_prefix = defaultdict(list)
        for row in pts.tolist():
            by_prefix[tuple(row[a] for a in prefix_axes)].append(tuple(row[a] for a in tail_axes))
        patterns = Counter(tuple(sorted(vv)) for vv in by_prefix.values())
        return {"distinct_prefixes": len(by_prefix), "num_types": len(patterns),
                "weight_histogram": {str(w): int(c) for w, c in Counter(len(p) for p in by_prefix.values()).items()},
                "top_types": [{"tail_set": [list(x) for x in pat], "weight": len(pat), "num_prefixes": int(fr)}
                              for pat, fr in sorted(patterns.items(), key=lambda kv: (-len(kv[0]), -kv[1]))[:20]]}
    out["tail_patterns"] = {
        "prefix0123_tail45": pattern_stats([0, 1, 2, 3], [4, 5]),
        "prefix01234_tail5": pattern_stats([0, 1, 2, 3, 4], [5]),
        "prefix012_tail345": pattern_stats([0, 1, 2], [3, 4, 5]),
    }

    # single-coordinate cyclic stabilizers
    stab = {}
    for j in range(D):
        good = []
        for a in range(1, Q):
            shifted = pts.copy()
            shifted[:, j] = (shifted[:, j] + a) % Q
            if np.array_equal(np.sort(shifted, axis=0), np.sort(pts, axis=0)):
                good.append(a)
        stab[str(j)] = good
    out["single_coord_cyclic_stabilizers"] = stab

    # ---------- release-pool sizes ----------
    def rec_for(sel_idx, meta):
        pool, coords = r2lib.pool_for_release(neigh, mult, sel_idx)
        nR = int(len(sel_idx))
        rec = dict(meta)
        rec.update({"n_removed": nR, "n_pool": int(len(pool)), "free_pool": int(len(pool) - nR)})
        return rec

    # single-point exact check: private cells (mult==1) per owner
    owner = np.full(r2lib.NC, -1, dtype=np.int32)
    for i in range(M):
        cc = neigh[i]
        mm = mult[cc] == 1
        owner[cc[mm]] = i
    pflat = np.ravel_multi_index(pts.T, (Q,) * D).astype(np.int32)
    private_cells = [[] for _ in range(M)]
    for f in np.flatnonzero(mult == 1):
        private_cells[int(owner[f])].append(int(f))
    hist = Counter()
    gain1 = 0
    for i in range(M):
        repl = [f for f in private_cells[i] if f != int(pflat[i])]
        hist[len(repl)] += 1
        if len(repl) >= 2:
            coords = np.array([np.unravel_index(f, (Q,) * D) for f in repl], dtype=np.int64)
            diff = np.abs(coords[:, None, :] - coords[None, :, :])
            cd = np.minimum(diff, Q - diff)
            conf = np.all(cd <= 1, axis=2)
            np.fill_diagonal(conf, False)
            if np.any(~conf[np.triu_indices(len(repl), 1)]):
                gain1 += 1
    out["single_point"] = {"hist_n_replacements": {str(k): int(vv) for k, vv in sorted(hist.items())},
                           "num_gain1_possible": int(gain1)}
    print("verify ok:", v["ok"], "M:", M, "uncovered:", uncovered, "max mult:", int(mult.max()))
    print("single point gain1:", gain1, "hist:", dict(hist))

    # 1D fibers full pool
    fibers = []
    for j in range(D):
        for a in range(Q):
            sel = np.flatnonzero(pts[:, j] == a)
            rec = rec_for(sel, {"coord": j, "value": a})
            # split pool by layer of coordinate j relative to a
            pool, coords = r2lib.pool_for_release(neigh, mult, sel)
            lj = coords[:, j]
            rec["pool_in_layer"] = int((lj == a).sum())
            rec["pool_outside_layer"] = int((lj != a).sum())
            fibers.append(rec)
    fibers.sort(key=lambda r: -r["free_pool"])
    out["fiber_pools"] = fibers
    print("fiber pools top:")
    for r in fibers[:12]:
        print(" ", r)
    out["fiber_pool_free_range"] = [min(r["free_pool"] for r in fibers), max(r["free_pool"] for r in fibers)]

    # all 2D slices
    slices = []
    for j, k in itertools.combinations(range(D), 2):
        for a in range(Q):
            for b in range(Q):
                sel = np.flatnonzero((pts[:, j] == a) & (pts[:, k] == b))
                slices.append(rec_for(sel, {"coords": [j, k], "values": [a, b]}))
    slices.sort(key=lambda r: -r["free_pool"])
    out["slice_pools_top"] = slices[:80]
    out["slice_pools_with_free_gt20"] = [r for r in slices if r["free_pool"] > 20][:200]
    out["slice_pool_free_range"] = [min(r["free_pool"] for r in slices), max(r["free_pool"] for r in slices)]
    out["num_slices_free_gt0"] = int(sum(1 for r in slices if r["free_pool"] > 0))
    print("slice pools: num free>0", out["num_slices_free_gt0"], "top:")
    for r in slices[:10]:
        print(" ", r)

    # 2-layer and 3-layer cyclic bands per coordinate
    bands2 = []
    bands3 = []
    for j in range(D):
        for a in range(Q):
            sel2 = np.flatnonzero((pts[:, j] == a) | (pts[:, j] == (a + 1) % Q))
            bands2.append(rec_for(sel2, {"coord": j, "values": [a, (a + 1) % Q]}))
            sel3 = np.flatnonzero(np.isin(pts[:, j], [a, (a + 1) % Q, (a + 2) % Q]))
            bands3.append(rec_for(sel3, {"coord": j, "values": [a, (a + 1) % Q, (a + 2) % Q]}))
    bands2.sort(key=lambda r: -r["free_pool"])
    bands3.sort(key=lambda r: -r["free_pool"])
    out["band2_pools"] = bands2
    out["band3_pools_top"] = bands3[:25]
    print("2-layer bands top:")
    for r in bands2[:8]:
        print(" ", r)
    print("3-layer bands top:")
    for r in bands3[:8]:
        print(" ", r)

    # radius-1 balls around top-multiplicity cells (limit 400 centers)
    balls = []
    order = np.argsort(mult.reshape(-1))[::-1][:400]
    for fi in order:
        c = np.unravel_index(int(fi), (Q,) * D)
        cvec = np.array(c, dtype=np.int64)
        cd_pts = np.minimum(np.abs(pts - cvec[None, :]), Q - np.abs(pts - cvec[None, :]))
        sel = np.flatnonzero(np.all(cd_pts <= 1, axis=1))
        balls.append(rec_for(sel, {"center": [int(x) for x in c]}))
    balls.sort(key=lambda r: -r["free_pool"])
    out["ball_pools_top400"] = balls[:60]

    out["elapsed_s"] = round(time.time() - t0, 3)
    (HERE / "r2_profile_output.json").write_text(json.dumps(out, indent=1) + "\n")
    print("elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
