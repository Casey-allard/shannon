#!/usr/bin/env python3
"""Exact destroy-and-reoptimize LNS with HiGHS MILP on structured regions.

Region families:
  slabs  : fix 2 coordinates           -> C7^3 fibre (343 cells)
  slices : fix 3 coordinates           -> C7^2 slice (49 cells)
  layers : fix 1 coordinate            -> C7^4 layer (2401 cells)
  bands  : coordinate in cyclic band of width 2 or 3 (2*7^4 or 3*7^4 cells)

For each region B:
  R = seed vertices in B (removed/destroyed)
  F = outside vertices in B that conflict with no seed vertex outside R
  solve alpha(F) exactly with SciPy/HiGHS MILP (pairwise-conflict constraints)
  new size = 367 - |R| + alpha(F); gain = alpha(F) - |R|.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_lns_milp.py MODE TIME_LIMIT [TAG]
MODE in {slabs, slices, layers, bands, all}
"""
import itertools
import json
import os
import sys
import time
import hashlib

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../../../../.."))
SEED = os.path.join(ROOT, "seeds", "d5_M367.txt")
D = 5
SIZE = 7 ** D


def encode(p):
    idx = 0
    for x in p:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


COORDS = np.array([decode(i) for i in range(SIZE)], dtype=np.int8)
OFFS = list(itertools.product((-1, 0, 1), repeat=D))


def parse_seed(path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in line.split()))
    return pts


def cyc_dist(a, b):
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def conflicting(u, v):
    return all(cyc_dist(a, b) <= 1 for a, b in zip(u, v))


def verify_independent(pts):
    n = len(pts)
    if len(set(pts)) != n:
        return False, "duplicate"
    if not all(0 <= x < 7 for p in pts for x in p):
        return False, "range"
    code_mask = 0
    encs = []
    for p in pts:
        e = encode(p)
        encs.append(e)
        code_mask |= 1 << e
    for p, e in zip(pts, encs):
        nm = 0
        for off in OFFS:
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            nm |= 1 << encode(q)
        if nm & code_mask != (1 << e):
            return False, ("bitmask conflict", p)
    for i in range(n):
        for j in range(i + 1, n):
            if conflicting(pts[i], pts[j]):
                return False, ("pairwise conflict", pts[i], pts[j])
    return True, "bitmask+pairwise exact pass"


def build_conf_masks(seed_pts):
    """idx -> int bitmask of conflicting seed ids, for outside vertices."""
    seed_set = {encode(p) for p in seed_pts}
    cm = {}
    for si, p in enumerate(seed_pts):
        for off in OFFS:
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            qi = encode(q)
            if qi in seed_set:
                continue
            cm[qi] = cm.get(qi, 0) | (1 << si)
    return cm


def solve_mis(F_idx, time_limit):
    """Exact maximum independent set on induced conflict graph of F_idx."""
    n = len(F_idx)
    t0 = time.time()
    if n == 0:
        return {"n": 0, "edges": 0, "alpha": 0, "status": "empty",
                "seconds": 0.0, "sel_vertices": []}
    pts = [decode(qi) for qi in F_idx]
    rows, cols, vals = [], [], []
    e = 0
    for i in range(n):
        ui = pts[i]
        for j in range(i + 1, n):
            if conflicting(ui, pts[j]):
                rows.extend((e, e))
                cols.extend((i, j))
                vals.extend((1, 1))
                e += 1
    solve_t = 0.0
    if e == 0:
        alpha = n
        sel = list(range(n))
        status = "optimal(no-edges)"
    else:
        A = coo_matrix((np.array(vals, dtype=np.float64),
                        (np.array(rows, dtype=np.int64), np.array(cols, dtype=np.int64))),
                       shape=(e, n)).tocsc()
        c = -np.ones(n)
        t1 = time.time()
        res = milp(c=c, integrality=np.ones(n, dtype=np.uint8),
                   bounds=Bounds(lb=np.zeros(n), ub=np.ones(n)),
                   constraints=LinearConstraint(A, lb=-np.inf, ub=np.ones(e)),
                   options={"time_limit": float(time_limit), "mip_rel_gap": 0.0,
                            "presolve": True, "disp": False})
        solve_t = time.time() - t1
        status_map = {0: "optimal", 1: "time_limit", 2: "infeasible", 3: "unbounded", 4: "other"}
        status = status_map.get(int(res.status), "unknown")
        sel = []
        alpha = None
        if res.x is not None:
            sel = [i for i in range(n) if res.x[i] > 0.5]
            alpha = len(sel)
    return {"n": n, "edges": e, "alpha": alpha, "status": status,
            "seconds": round(time.time() - t0, 3), "solve_seconds": round(solve_t, 3),
            "sel_vertices": [int(F_idx[i]) for i in sel]}


def region_masks(kind):
    rng = range(7)
    if kind == "slabs":
        for fixed in itertools.combinations(range(D), 2):
            for vals in itertools.product(rng, repeat=2):
                mask = (COORDS[:, fixed[0]] == vals[0]) & (COORDS[:, fixed[1]] == vals[1])
                yield {"kind": kind, "fixed": list(fixed), "vals": list(vals), "mask": mask}
    elif kind == "slices":
        for fixed in itertools.combinations(range(D), 3):
            for vals in itertools.product(rng, repeat=3):
                mask = ((COORDS[:, fixed[0]] == vals[0]) & (COORDS[:, fixed[1]] == vals[1])
                        & (COORDS[:, fixed[2]] == vals[2]))
                yield {"kind": kind, "fixed": list(fixed), "vals": list(vals), "mask": mask}
    elif kind == "layers":
        for coord in range(D):
            for val in rng:
                mask = COORDS[:, coord] == val
                yield {"kind": kind, "fixed": [coord], "vals": [val], "mask": mask}
    elif kind == "bands":
        for coord in range(D):
            for start in rng:
                for width in (2, 3):
                    S = sorted((start + k) % 7 for k in range(width))
                    mask = np.isin(COORDS[:, coord], S)
                    yield {"kind": kind, "fixed": [coord], "vals": S, "width": width, "mask": mask}


def run(mode, time_limit, tag=""):
    seed_pts = parse_seed(SEED)
    assert len(seed_pts) == 367
    seed_idx = [encode(p) for p in seed_pts]
    seed_bit = [0] * SIZE
    for si, ei in enumerate(seed_idx):
        seed_bit[ei] = 1 << si
    cm = build_conf_masks(seed_pts)
    cm_arr = np.zeros(SIZE, dtype=object)
    for qi, v in cm.items():
        cm_arr[qi] = v
    seed_bit_arr = np.array(seed_bit, dtype=object)

    families = ["slabs", "slices", "layers", "bands"] if mode == "all" else [mode]
    out_all = []
    best = {"total": 367, "gain": 0}
    witness_paths = []
    for kind in families:
        records = []
        t_family = time.time()
        for reg in region_masks(kind):
            idxs = np.flatnonzero(reg["mask"])
            Rmask = 0
            r = 0
            for qi in idxs:
                sb = seed_bit[qi]
                if sb:
                    Rmask |= sb
                    r += 1
            if r == 0:
                F_idx = []
            else:
                inv = ~Rmask
                F_idx = []
                for qi in idxs:
                    if seed_bit[qi]:
                        continue
                    v = cm.get(int(qi))
                    if v is not None and (v & inv) == 0:
                        F_idx.append(int(qi))
            res = solve_mis(F_idx, time_limit)
            rec = {"kind": kind, "fixed": reg["fixed"], "vals": reg["vals"],
                   "r": r, "F": len(F_idx), "edges": res["edges"],
                   "status": res["status"], "alpha": res["alpha"],
                   "gain": None if res["alpha"] is None else int(res["alpha"] - r),
                   "seconds": res["seconds"]}
            if "width" in reg:
                rec["width"] = reg["width"]
            if res["alpha"] is not None and res["alpha"] > r:
                # candidate improvement: kept seed + selected F vertices
                sel_set = set(res["sel_vertices"])
                removed = {si for si in range(len(seed_pts))
                           if (seed_bit[seed_idx[si]] & Rmask)}
                kept_pts = [seed_pts[si] for si in range(len(seed_pts)) if si not in removed]
                new_pts = kept_pts + [decode(qi) for qi in res["sel_vertices"]]
                ok, msg = verify_independent(new_pts)
                rec["candidate_total"] = len(new_pts)
                rec["candidate_verified"] = bool(ok)
                rec["candidate_verify_msg"] = msg
                if ok and len(new_pts) >= 368:
                    wdir = os.path.join(HERE, "witness")
                    os.makedirs(wdir, exist_ok=True)
                    wpath = os.path.join(wdir, f"lq-p3-w21-discrete_z7-d5-M{len(new_pts)}-v1.json")
                    wobj = {
                        "witness_id": f"lq-p3-w21-discrete_z7-d5-M{len(new_pts)}-v1",
                        "kind": "discrete_z7", "d": 5, "claimed_M": len(new_pts),
                        "points": [list(map(int, p)) for p in new_pts],
                        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w21",
                                   "method": f"exact destroy-reoptimize LNS HiGHS MILP on {kind} region {rec['fixed']}={rec['vals']} from seed d5_M367"},
                        "notes": "Independent set verified exact by bitmask closed-neighborhood and direct cyclic pairwise checks.",
                    }
                    with open(wpath, "w", encoding="utf-8") as f:
                        json.dump(wobj, f, indent=2)
                    rec["witness_path"] = wpath
                    rec["witness_sha256"] = hashlib.sha256(open(wpath, "rb").read()).hexdigest()
                    witness_paths.append(wpath)
                best = max(best, {"total": len(new_pts), "gain": int(res["alpha"] - r),
                                  "kind": kind, "region": rec["fixed"] + rec["vals"]},
                           key=lambda x: x["total"])
            records.append(rec)
        # summaries
        status_hist = {}
        for x in records:
            status_hist[x["status"]] = status_hist.get(x["status"], 0) + 1
        nontriv = [x for x in records if x["F"] > 0]
        out_all.append({
            "kind": kind,
            "n_regions": len(records),
            "wall_seconds": round(time.time() - t_family, 3),
            "with_F_gt0": len(nontriv),
            "status_hist": status_hist,
            "max_F": max((x["F"] for x in records), default=0),
            "max_r": max((x["r"] for x in records), default=0),
            "max_alpha_minus_r": max((x["gain"] for x in records if x["gain"] is not None), default=None),
            "positive_gain_regions": [x for x in records if x["gain"] is not None and x["gain"] > 0],
            "top_gain": sorted([x for x in records if x["gain"] is not None],
                               key=lambda x: -x["gain"])[:20],
            "records": records,
        })
        print(f"[{kind}] regions={len(records)} wall={round(time.time()-t_family,1)}s "
              f"status={status_hist} maxF={out_all[-1]['max_F']} "
              f"max(gain)={out_all[-1]['max_alpha_minus_r']} "
              f"positive={len(out_all[-1]['positive_gain_regions'])}", flush=True)

    result = {"mode": mode, "time_limit_per_region": time_limit, "tag": tag,
              "best": best, "families": out_all}
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    fname = f"lns_milp_{mode}{('_' + tag) if tag else ''}.json"
    with open(os.path.join(HERE, "results", fname), "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
    print("best:", best, "witnesses:", witness_paths)
    return result


if __name__ == "__main__":
    mode = sys.argv[1]
    tl = float(sys.argv[2])
    tag = sys.argv[3] if len(sys.argv) > 3 else ""
    run(mode, tl, tag)
