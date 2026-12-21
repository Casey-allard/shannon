"""Profile START_d6_M1120.json: exact 3-method verification, 1D line occupancy
and exact single-line release (all 6 axes), 2D fiber occupancy for all 15
coordinate pairs, conflict-count histogram, 2D-indexed 4D slices.
"""
import json
import os
import time
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

import common6 as C

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))


def conflict_counts(pts):
    P = np.asarray(pts, dtype=np.int64)
    counts = np.zeros(C.NVERT, dtype=np.int32)
    w = np.asarray(C.POW7[:6], dtype=np.int64)
    for o in C.OFFSETS6:
        oa = np.asarray(o, dtype=np.int64)
        Q = (P + oa) % 7
        idx = Q @ w
        np.add.at(counts, idx, 1)
    return counts


def main():
    t0 = time.time()
    obj, pts = C.load_witness_json(START)
    M = len(pts)
    out = {}
    out["start_path"] = os.path.relpath(START, HERE)
    out["start_file_sha256"] = C.sha256_file(START)
    out["start_json_sha256_field"] = obj.get("sha256")
    out["canonical_sha256"] = C.sha256_points(pts)
    out["M"] = M
    out["claimed_M"] = obj.get("claimed_M")
    out["witness_id"] = obj.get("witness_id")
    v = C.verify_all(pts)
    out["verify"] = v
    assert v["all_ok"], v

    counts = conflict_counts(pts)
    occ_idx = np.asarray([C.point_index(p) for p in pts], dtype=np.int64)
    occupied = np.zeros(C.NVERT, dtype=bool)
    occupied[occ_idx] = True
    cf = counts[~occupied]
    ch = Counter(int(x) for x in cf)
    out["free_vertex_count"] = int(cf.size)
    out["free_conflict_min"] = int(cf.min())
    out["free_conflict_max"] = int(cf.max())
    out["free_conflict_mean"] = float(cf.mean())
    out["free_conflict_hist"] = {str(k): int(vv) for k, vv in sorted(ch.items())}
    out["free_vertices_with_0_conflicts"] = int(np.sum(cf == 0))
    out["free_vertices_with_1_conflict"] = int(np.sum(cf == 1))
    out["occupied_counts_min"] = int(counts[occupied].min())
    out["occupied_counts_max"] = int(counts[occupied].max())

    # 1D lines: vary axis, fix other 5
    out["line_occupancy"] = {}
    indep_masks = []
    for m in range(128):
        if all(not (((m >> i) & 1) and ((m >> ((i + 1) % 7)) & 1)) for i in range(7)):
            indep_masks.append(m)
    indep_masks.sort(key=lambda m: -bin(m).count("1"))
    out["c7_independent_masks"] = len(indep_masks)
    out["single_line_release"] = {}
    total_improv = 0
    for ax in range(6):
        occ_by_line = defaultdict(set)
        for p in pts:
            key = p[:ax] + p[ax + 1:]
            occ_by_line[key].add(p[ax])
        hist = Counter(len(s) for s in occ_by_line.values())
        n_imp = 0
        examples = []
        for key, occ_axes in occ_by_line.items():
            cur = len(occ_axes)
            allowed = 0
            for k in range(7):
                p = tuple(list(key[:ax]) + [k] + list(key[ax:]))
                c = int(counts[C.point_index(p)])
                in_line = sum(1 for j in occ_axes if min((k - j) % 7, (j - k) % 7) <= 1)
                if c - in_line == 0:
                    allowed |= 1 << k
            best = 0
            for m in indep_masks:
                if (m & ~allowed) == 0:
                    best = bin(m).count("1")
                    break
            if best > cur:
                n_imp += 1
                if len(examples) < 10:
                    examples.append({"line_key": list(key), "current": cur,
                                     "exact_best": best, "allowed_mask": allowed,
                                     "occ_axes": sorted(occ_axes)})
        pop = sum(len(s) for s in occ_by_line.values())
        out["single_line_release"][str(ax)] = {
            "lines_with_points": len(occ_by_line),
            "points_in_lines": pop,
            "occupancy_hist": {str(k): int(hist.get(k, 0)) for k in range(4)},
            "lines_improvable": n_imp,
            "examples": examples,
        }
        total_improv += n_imp
    out["single_line_total_improvable"] = total_improv

    # 2D fibers for all 15 coordinate pairs
    out["fiber2_occupancy"] = {}
    out["slices_fix2"] = {}
    for a, b in combinations(range(6), 2):
        # true 2D fibers: vary coords (a,b), fix the other 4 coordinates
        cnt = defaultdict(set)
        for p in pts:
            key = p[:a] + p[a + 1:b] + p[b + 1:]
            cnt[key].add((p[a], p[b]))
        h = Counter(len(s) for s in cnt.values())
        out["fiber2_occupancy"]["%d%d" % (a, b)] = {
            "hist": {str(k): int(h.get(k, 0)) for k in range(11)},
            "occupied_cells": len(cnt),
            "total_cells": 7 ** 4,
        }
        # 2D-indexed slices: fix (a,b) -> 49 slices over Z7^4
        sc = Counter()
        for p in pts:
            sc[(p[a], p[b])] += 1
        sizes = sorted((int(sc.get((i, j), 0)) for i in range(7) for j in range(7)), reverse=True)
        nz = [s for s in sizes if s > 0]
        out["slices_fix2"]["%d%d" % (a, b)] = {
            "nonzero_slices": len(nz), "max": max(sizes), "min_positive": min(nz) if nz else 0,
            "sizes_sorted": sizes,
        }

    out["elapsed_s"] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, "outputs", "profile_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: vv for k, vv in out.items()
                      if k not in ("slices_fix2", "free_conflict_hist")}, indent=1))
    print("free_conflict_hist:", out["free_conflict_hist"])


if __name__ == "__main__":
    main()
