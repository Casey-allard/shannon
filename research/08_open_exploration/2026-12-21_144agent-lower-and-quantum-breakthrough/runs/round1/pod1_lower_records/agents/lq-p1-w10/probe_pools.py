"""Fast release-pool probe for the d=6 M=1118 seed (sparse neighbour bincount).

For a release set R (subset of seed points) let K = I \\ R.  A cell c is
"allowed" (compatible with K) iff every seed point whose closed Chebyshev
neighbourhood B_1(c) contains c lies in R, i.e. mult_R(c) == mult(c), where
mult(c) = |I cap B_1(c)|.  The local repacking problem is exactly maximum
independent set on the allowed pool (conflict = all cyclic coordinate
distances <= 1).  Since the seed is maximal, mult(c) >= 1 everywhere.

Outputs pool statistics for single points, 42 1-D fibers, low 2-D slices and
radius-1 balls; tests single-point gain exactly.
"""
from __future__ import annotations

import itertools
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

from witness_lib import load_points

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEED = ROOT / "seeds" / "d6_M1118.txt"
D = 6
Q = 7
NC = Q**D
SHIFTS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)  # (729,6)


def conflict_adj(coords: np.ndarray) -> np.ndarray:
    """Boolean adjacency (n,n) among coords (n,D) under cyclic Chebyshev <=1."""
    n = len(coords)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cd = np.minimum(diff, Q - diff)
    adj = np.all(cd <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def main() -> None:
    t0 = time.time()
    pts = np.asarray(load_points(SEED, D), dtype=np.int64)
    M = len(pts)

    # neighbor flat indices for each point: (M, 729)
    neigh = np.empty((M, 729), dtype=np.int32)
    for si, s in enumerate(SHIFTS):
        coords = (pts + s[None, :]) % Q
        neigh[:, si] = np.ravel_multi_index(coords.T, (Q,) * D)
    mult = np.bincount(neigh.ravel(), minlength=NC).astype(np.int32)
    assert mult.min() >= 1

    flat = np.arange(NC, dtype=np.int64).reshape((Q,) * D)
    pflat = np.ravel_multi_index(pts.T, (Q,) * D).astype(np.int32)

    # private cells (mult == 1) per owner point
    owner = np.full(NC, -1, dtype=np.int32)
    for i in range(M):
        cc = neigh[i]
        mm = mult[cc] == 1
        owner[cc[mm]] = i
    assert owner[mult == 1].min() >= 0
    private_cells = [[] for _ in range(M)]
    for f in np.flatnonzero(mult == 1):
        private_cells[int(owner[f])].append(int(f))

    report: dict = {"M": M, "d": D}

    # ---------- single-point releases ----------
    single = []
    gain1 = []
    for i in range(M):
        repl = [f for f in private_cells[i] if f != int(pflat[i])]
        indep_pair = False
        n_edges = 0
        if len(repl) >= 2:
            coords = np.array([np.unravel_index(f, (Q,) * D) for f in repl], dtype=np.int64)
            adj = conflict_adj(coords)
            n_edges = int(adj.sum() // 2)
            indep_pair = bool(np.any(~adj[np.triu_indices(len(repl), 1)]))
        rec = {"i": i, "point": [int(x) for x in pts[i]], "n_private_cells": len(private_cells[i]),
               "n_replacements": len(repl), "edges_among_replacements": n_edges,
               "gain1_possible": indep_pair}
        single.append(rec)
        if indep_pair:
            gain1.append(rec)
    report["single_point"] = {
        "num_with_private_cells_gt1": int(sum(1 for r in single if r["n_private_cells"] > 1)),
        "hist_n_replacements": {str(k): int(sum(1 for r in single if r["n_replacements"] == k))
                                for k in sorted(set(r["n_replacements"] for r in single))},
        "num_gain1_possible": len(gain1),
        "gain1_examples": gain1[:20],
        "top_by_private": sorted(single, key=lambda r: -r["n_private_cells"])[:15],
    }
    print("single-point probe done", round(time.time() - t0, 2), "gain1 count", len(gain1))
    print("  hist n_replacements", report["single_point"]["hist_n_replacements"])
    print("  top private", [(r["i"], r["n_private_cells"], r["n_replacements"]) for r in report["single_point"]["top_by_private"][:8]])

    def pool_for_sel(sel_mask: np.ndarray) -> tuple[int, int]:
        R = np.flatnonzero(sel_mask).astype(np.int32)
        mr = np.bincount(neigh[R].ravel(), minlength=NC)
        pool = np.flatnonzero(mr == mult)
        return int(len(R)), int(len(pool))

    # ---------- 1-D fibers ----------
    fibers = []
    for j in range(D):
        for a in range(Q):
            sel = pts[:, j] == a
            nR, npool = pool_for_sel(sel)
            fibers.append({"coord": j, "value": a, "n_removed": nR, "n_pool": npool,
                           "free_pool": npool - nR})
    report["one_d_fibers"] = sorted(fibers, key=lambda r: -r["free_pool"])
    print("fiber pools (top free_pool):")
    for r in report["one_d_fibers"][:12]:
        print(" ", r)
    print("  fiber free_pool min/max", min(r["free_pool"] for r in fibers), max(r["free_pool"] for r in fibers))
    print("  elapsed", round(time.time() - t0, 2))

    # ---------- low-occupancy 2-D slices ----------
    slices = []
    for j, k in itertools.combinations(range(D), 2):
        for a in range(Q):
            for b in range(Q):
                sel = (pts[:, j] == a) & (pts[:, k] == b)
                nR = int(sel.sum())
                if nR < 1 or nR > 25:
                    continue
                nR2, npool = pool_for_sel(sel)
                slices.append({"coords": [j, k], "values": [a, b], "n_removed": nR2,
                               "n_pool": npool, "free_pool": npool - nR2})
    report["two_d_low_slices"] = sorted(slices, key=lambda r: -r["free_pool"])
    print("low 2D slices:", len(slices), "elapsed", round(time.time() - t0, 2))
    for r in report["two_d_low_slices"][:12]:
        print(" ", r)

    # ---------- radius-1 balls B_1(c) ----------
    balls = []
    # evaluate cells with mult>=2; take top 500 by mult plus all mult>=4
    for fi in np.flatnonzero(mult >= 2):
        c = np.array(np.unravel_index(int(fi), (Q,) * D), dtype=np.int64)
        cd_pts = np.minimum(np.abs(pts - c[None, :]), Q - np.abs(pts - c[None, :]))
        sel = np.all(cd_pts <= 1, axis=1)
        nR = int(sel.sum())
        if nR != int(mult[fi]):
            raise RuntimeError("ball multiplicity mismatch")
        nR2, npool = pool_for_sel(sel)
        balls.append({"center": [int(x) for x in c], "n_removed": nR, "n_pool": npool,
                      "free_pool": npool - nR})
    report["radius1_balls"] = sorted(balls, key=lambda r: -r["free_pool"])
    print("radius-1 balls:", len(balls), "elapsed", round(time.time() - t0, 2))
    for r in report["radius1_balls"][:12]:
        print(" ", r)

    report["elapsed_s"] = round(time.time() - t0, 3)
    (HERE / "probe_pools_output.json").write_text(json.dumps(report, indent=1) + "\n")
    print("elapsed", report["elapsed_s"])


if __name__ == "__main__":
    main()
