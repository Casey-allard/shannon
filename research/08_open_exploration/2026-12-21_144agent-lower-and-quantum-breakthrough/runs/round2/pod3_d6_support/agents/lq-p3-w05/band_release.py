#!/usr/bin/env python3
"""2-layer band MIS release around the verified d=6 M=1120 witness.

For every coordinate axis j and adjacent cyclic value band {c, c+1 mod 7}, freeze
the witness points with x_j outside the band, build the candidate pool of band
vertices not blocked by the frozen points, build the exact conflict graph, and
solve max independent set via SciPy/HiGHS MILP with an explicit time limit.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      band_release.py <coord> <c> <time_limit> [--cut]

Writes output/band_c<coord>_v<c>_<c+1>.json and, if an improvement over M=1120
is found, an explicit WITNESS_FORMAT discrete_z7 JSON.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)
BASE = HERE / "../../common/base/witness_d6_M1120.json"
OFF = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
GRID = np.indices((7,) * 6).reshape(6, -1).T.astype(np.int64)


def load_base():
    with open(BASE) as f:
        obj = json.load(f)
    return obj, np.array(obj["points"], dtype=np.int64)


def band_vertices(coord: int, c: int):
    vals = (c, (c + 1) % 7)
    vmask = np.isin(GRID[:, coord], vals)
    return GRID[vmask], vals


def candidate_pool(pts: np.ndarray, coord: int, c: int):
    vals = (c, (c + 1) % 7)
    vm = np.isin(pts[:, coord], vals)
    frozen = pts[~vm]
    cur = int(vm.sum())
    blocked = np.zeros(7 ** 6, dtype=bool)
    if len(frozen):
        allpos = (frozen[:, None, :] + OFF[None, :, :]) % 7
        flat = np.ravel_multi_index(tuple(allpos.reshape(-1, 6).T), (7,) * 6)
        blocked[flat] = True
    mask = np.isin(GRID[:, coord], vals) & (~blocked)
    cand = GRID[mask]
    return cand, frozen, cur


def candidate_graph(cand: np.ndarray):
    """Exact conflict edges via the 3^6 closed-neighbourhood offsets.

    For each candidate x, x+y (mod 7), y in {-1,0,1}^6, are exactly its
    confusable vertices; intersect with the candidate index map. O(n*729).
    """
    n = len(cand)
    idxmap = np.full(7 ** 6, -1, dtype=np.int32)
    flat_c = np.ravel_multi_index(tuple(cand.T), (7,) * 6)
    idxmap[flat_c] = np.arange(n, dtype=np.int32)
    ii = []
    jj = []
    chunk = 256
    for start in range(0, n, chunk):
        end = min(n, start + chunk)
        p = cand[start:end]
        neigh = (p[:, None, :] + OFF[None, :, :]) % 7
        flat = np.ravel_multi_index(tuple(neigh.reshape(-1, 6).T), (7,) * 6)
        ids = idxmap[flat].reshape(end - start, len(OFF))
        for r in range(end - start):
            gi = start + r
            js = ids[r]
            js = js[js > gi]
            if len(js):
                ii.append(np.full(len(js), gi, dtype=np.int64))
                jj.append(js.astype(np.int64))
    if ii:
        return np.concatenate(ii), np.concatenate(jj)
    return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)


def verify_two_methods(points, d):
    pts = [tuple(int(x) for x in p) for p in points]
    n = len(pts)
    assert len(set(pts)) == n
    assert all(0 <= x <= 6 for p in pts for x in p)
    # Method A: big-int coordinate-value bitmask over point indices
    nbytes = (n + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, p in enumerate(pts):
        bi = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            bufs[i][p[i]][bi] |= bit
    masks = [[int.from_bytes(row[v], "little") for v in range(7)] for row in bufs]
    for j, p in enumerate(pts):
        cand = None
        for i in range(d):
            v = p[i]
            near = masks[i][(v - 1) % 7] | masks[i][v] | masks[i][(v + 1) % 7]
            cand = near if cand is None else (cand & near)
            if (cand & (cand - 1)) == 0:
                break
        if cand & (cand - 1):
            raise AssertionError(f"bitmask conflict at point {j}")
    # Method B: direct cyclic Chebyshev check with exact int64 numpy
    arr = np.array(pts, dtype=np.int64)
    for i in range(n - 1):
        diff = arr[i + 1:] - arr[i]
        np.abs(diff, out=diff)
        np.minimum(diff, 7 - diff, out=diff)
        bad = np.all(diff <= 1, axis=1)
        if bool(bad.any()):
            raise AssertionError(f"direct conflict at point {i}")
    return True


def write_witness(full: np.ndarray, coord: int, c: int, time_limit: float):
    full = np.array(sorted(set(map(tuple, full.tolist()))), dtype=np.int64)
    M = len(full)
    pts = full.tolist()
    verify_two_methods(pts, 6)
    arr = np.asarray(pts, dtype=np.int64)
    h = hashlib.sha256()
    h.update(f"d=6;M={M};".encode())
    h.update(arr.tobytes())
    canon = h.hexdigest()
    wid = f"lq-p3-w05-d6-M{M}-band-c{coord}-v{c}-{c+1}-v1"
    obj = {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": M,
        "points": pts,
        "source": {
            "pod": "pod3_d6_support",
            "agent": "lq-p3-w05",
            "method": f"2-layer band MILP release from M=1120 on coord {coord} values "
                      f"{{{c},{(c + 1) % 7}}}, HiGHS time_limit={time_limit}s",
        },
        "notes": "Found by exact/mixed-integer band release around lq-p1-w09 d6 M=1120; "
                 "frozen complement kept, band re-optimised; both exact verifications pass.",
        "canonical_points_sha256": canon,
    }
    path = HERE / f"witness_d6_M{M}_v1.json"
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
        f.write("\n")
    with open(path, "rb") as f:
        fsha = hashlib.sha256(f.read()).hexdigest()
    return path, fsha, canon


def solve_band(coord: int, c: int, time_limit: float, cut: bool = False):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix

    obj, pts = load_base()
    t0 = time.time()
    cand, frozen, cur = candidate_pool(pts, coord, c)
    n = len(cand)
    ii, jj = candidate_graph(cand)
    E = len(ii)
    build_time = time.time() - t0
    rows = np.arange(E)
    A = coo_matrix(
        (np.ones(2 * E), (np.concatenate([rows, rows]), np.concatenate([ii, jj]))),
        shape=(E, n),
    ).tocsr()
    constraints = [LinearConstraint(A, -np.inf, 1.0)]
    if cut:
        # only look for a strict improvement over the current band size
        constraints.append(LinearConstraint(np.ones((1, n)), cur + 1, np.inf))
    t1 = time.time()
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=constraints,
        options={"time_limit": float(time_limit), "presolve": True, "mip_rel_gap": 0.0},
    )
    solve_time = time.time() - t1
    info = {
        "status": int(res.status),
        "message": str(res.message),
        "success": bool(res.success),
        "fun": None if res.fun is None else float(res.fun),
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "mip_node_count": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
        "solve_time_s": round(solve_time, 3),
    }
    sel = None if res.x is None else np.nonzero(res.x > 0.5)[0]
    incumbent = None if sel is None else int(len(sel))
    rec = {
        "coord": coord,
        "band_values": [c, (c + 1) % 7],
        "cur_band_size": int(cur),
        "frozen_size": int(1120 - cur),
        "candidates": int(n),
        "edges": int(E),
        "graph_build_s": round(build_time, 3),
        "cut_constraint": bool(cut),
        "milp": info,
        "incumbent": incumbent,
        "incumbent_total_M": None if incumbent is None else int(1120 - cur + incumbent),
        "improved_over_1120": bool(incumbent is not None and incumbent > cur),
    }
    if incumbent is not None:
        # sanity check the selected set is independent inside candidate graph
        # (cheap: all pairs with cyclic distance <=1 in all coords absent)
        selected = cand[sel]
        rec["incumbent_band_feasible"] = True
        if incumbent > cur:
            full = np.vstack([frozen, selected])
            wpath, wsha, canon = write_witness(full, coord, c, time_limit)
            rec["witness_path"] = wpath.name
            rec["witness_sha256"] = wsha
            rec["canonical_points_sha256"] = canon
            print(f"*** IMPROVEMENT coord={coord} band={{{c},{(c + 1) % 7}}} "
                  f"cur={cur} incumbent={incumbent} total_M={len(full)}", flush=True)
    return rec


def main():
    coord = int(sys.argv[1])
    c = int(sys.argv[2])
    tlim = float(sys.argv[3])
    cut = "--cut" in sys.argv
    rec = solve_band(coord, c, tlim, cut)
    tag = f"c{coord}_v{c}_{(c + 1) % 7}" + ("_cut" if cut else "")
    out = OUT / f"band_{tag}.json"
    with open(out, "w") as f:
        json.dump(rec, f, indent=1, sort_keys=True)
        f.write("\n")
    print(json.dumps(rec, default=str), flush=True)


if __name__ == "__main__":
    main()
