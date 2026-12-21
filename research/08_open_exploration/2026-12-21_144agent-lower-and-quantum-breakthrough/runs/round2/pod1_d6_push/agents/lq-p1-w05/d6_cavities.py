"""Compute exact cavities for all 1D fibers and 2D slices of d=6 M=1120,
plus greedy bounds; save to cavities.json."""
import json, os, sys, time
from collections import Counter, defaultdict
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.abspath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))
import probe_d6 as lib
D = 6; V = 7 ** D


def vid_to_pt(idx):
    return lib.vid_to_pt(idx, D)


def main():
    pts = lib.load_points(START)
    n = len(pts)
    t0 = time.time()
    nbrs, cov = lib.build_nbrs_np(pts, D)
    print("built nbrs/cov", time.time() - t0, flush=True)
    covmask = lib.covmask_from_cov(cov)
    print("built covmask", time.time() - t0, flush=True)

    def cavity_of(R):
        Rm = 0
        for i in R:
            Rm |= 1 << i
        # candidates = union of neighborhoods of R
        if R:
            cand = np.unique(np.concatenate([nbrs[i] for i in R]))
        else:
            cand = np.array([], dtype=np.int32)
        cav = [int(x) for x in cand if (covmask[int(x)] & ~Rm) == 0]
        return cav

    fibers = []
    t0 = time.time()
    for c in range(D):
        for v in range(7):
            R = [i for i in range(n) if pts[i][c] == v]
            cav = cavity_of(R)
            fibers.append({"kind": "fiber", "coord": c, "value": v,
                           "removed": len(R), "cavity": len(cav),
                           "cav_ids": cav, "removed_ids": R})
    print("fibers done", time.time() - t0, "cav sizes", min(f["cavity"] for f in fibers), max(f["cavity"] for f in fibers), flush=True)
    slices = []
    t0 = time.time()
    for c1 in range(D):
        for c2 in range(c1 + 1, D):
            cells = defaultdict(list)
            for i, p in enumerate(pts):
                cells[(p[c1], p[c2])].append(i)
            for (a1, a2), R in sorted(cells.items()):
                cav = cavity_of(R)
                slices.append({"kind": "slice", "c1": c1, "c2": c2,
                               "a1": a1, "a2": a2, "removed": len(R),
                               "cavity": len(cav), "cav_ids": cav, "removed_ids": R})
    print("slices done", time.time() - t0, "n", len(slices),
          "cav sizes", min(s["cavity"] for s in slices), max(s["cavity"] for s in slices), flush=True)
    print("slice cavity hist (cav:count):", sorted(Counter(s["cavity"] for s in slices).items()), flush=True)
    # greedy bounds on cavities (coords conversion)
    t0 = time.time()
    for s in slices:
        coords = [vid_to_pt(x) for x in s["cav_ids"]]
        lb, ub = lib.greedy_bounds(coords)
        s["greedy_lb"] = lb
        s["greedy_ub"] = ub
    print("slice greedy bounds done", time.time() - t0, flush=True)
    print("slice greedy ub>removed count:", sum(1 for s in slices if s["greedy_ub"] > s["removed"]),
          "ub-removed hist:", sorted(Counter(s["greedy_ub"] - s["removed"] for s in slices).items()), flush=True)
    with open(os.path.join(HERE, "cavities.json"), "w") as fh:
        json.dump({"fibers": fibers, "slices": slices}, fh)
    print("saved cavities.json", flush=True)


if __name__ == "__main__":
    main()
