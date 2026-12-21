#!/usr/bin/env python3
"""Exact exchange MILP around seed d5_M367.

Candidate pool = seed vertices (367) + all outside vertices having <= K
conflicts with the seed.  Maximize independent-set size inside this induced
subgraph with SciPy/HiGHS.  If optimum > 367 a baseline-beating witness exists.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_exchange_milp.py K TIME_LIMIT [tag]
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


def cyc_dist(a, b):
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def conflicting(u, v):
    return all(cyc_dist(a, b) <= 1 for a, b in zip(u, v))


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


def parse_seed(path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in line.split()))
    return pts


def all_neighbor_offsets():
    # includes the center (0,...,0)
    return list(itertools.product((-1, 0, 1), repeat=D))


def verify_independent(pts):
    """Two independent exact checks.  pts: list of 5-tuples."""
    n = len(pts)
    if len(set(pts)) != n:
        return False, "duplicate points"
    if not all(0 <= x < 7 for p in pts for x in p):
        return False, "coordinate out of range"
    # Method A: big-int bitmask closed neighborhoods.  N[p] & S == {p}.
    code_mask = 0
    encs = []
    for p in pts:
        e = encode(p)
        encs.append(e)
        code_mask |= 1 << e
    for p, e in zip(pts, encs):
        nm = 0
        for off in all_neighbor_offsets():
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            nm |= 1 << encode(q)
        if nm & code_mask != (1 << e):
            return False, ("bitmask conflict at", p)
    # Method B: direct cyclic pairwise Chebyshev
    for i in range(n):
        for j in range(i + 1, n):
            if conflicting(pts[i], pts[j]):
                return False, ("direct cyclic conflict", pts[i], pts[j])
    return True, "bitmask+pairwise exact pass"


def build_conflict_sets(seed_pts, Kmax):
    """For each outside vertex with <=Kmax conflicts, list conflicting seed ids.
    Uses exact closed neighborhoods of seed points."""
    seed_idx = [encode(p) for p in seed_pts]
    seed_set = set(seed_idx)
    conf = {}  # vertex idx -> list of seed vertex ids
    for si, p in enumerate(seed_pts):
        for off in itertools.product((-1, 0, 1), repeat=D):
            q = tuple((x + o) % 7 for x, o in zip(p, off))
            qi = encode(q)
            if qi in seed_set:
                continue
            lst = conf.get(qi)
            if lst is None:
                conf[qi] = [si]
            else:
                lst.append(si)
    # prune to <= Kmax
    out = {qi: lst for qi, lst in conf.items() if len(lst) <= Kmax}
    return seed_idx, out


def solve_K(K, time_limit, tag=""):
    t0 = time.time()
    seed_pts = parse_seed(SEED)
    assert len(seed_pts) == 367
    seed_idx, conf = build_conflict_sets(seed_pts, K)
    pool_idx = sorted(conf.keys())
    pool_set = set(pool_idx)
    npool = len(pool_idx)
    nvar = 367 + npool

    # vertices list: seed points then pool points
    coords = list(seed_pts) + [decode(qi) for qi in pool_idx]

    rows = []
    cols = []
    vals = []
    ecount = 0

    # seed-candidate conflicts
    for pi, qi in enumerate(pool_idx):
        for si in conf[qi]:
            rows.append(ecount)
            cols.append(si)
            vals.append(1)
            rows.append(ecount)
            cols.append(367 + pi)
            vals.append(1)
            ecount += 1

    # candidate-candidate conflicts: enumerate 3^5 neighborhood of each pool vertex
    offs = list(itertools.product((-1, 0, 1), repeat=D))
    pos = {qi: pi for pi, qi in enumerate(pool_idx)}
    seen = set()
    for pi, qi in enumerate(pool_idx):
        q = decode(qi)
        for off in offs:
            r = tuple((x + o) % 7 for x, o in zip(q, off))
            ri = encode(r)
            pj = pos.get(ri)
            if pj is not None and pj > pi:
                key = (pi, pj)
                if key in seen:
                    continue
                seen.add(key)
                rows.append(ecount)
                cols.append(367 + pi)
                vals.append(1)
                rows.append(ecount)
                cols.append(367 + pj)
                vals.append(1)
                ecount += 1
    A = coo_matrix((np.array(vals, dtype=np.float64),
                    (np.array(rows, dtype=np.int64), np.array(cols, dtype=np.int64))),
                   shape=(ecount, nvar)).tocsc()
    c = -np.ones(nvar)
    integrality = np.ones(nvar, dtype=np.uint8)
    bounds = Bounds(lb=np.zeros(nvar), ub=np.ones(nvar))
    constraints = LinearConstraint(A, lb=-np.inf, ub=np.ones(ecount))
    build_time = time.time() - t0
    t1 = time.time()
    res = milp(c=c, integrality=integrality, bounds=bounds, constraints=constraints,
               options={"time_limit": float(time_limit), "mip_rel_gap": 0.0,
                        "presolve": True, "disp": False})
    solve_time = time.time() - t1
    status_map = {0: "optimal", 1: "time_limit", 2: "infeasible", 3: "unbounded", 4: "other"}
    out = {
        "K": K,
        "tag": tag,
        "pool_size_outside": npool,
        "nvar": nvar,
        "conflict_edge_constraints": ecount,
        "build_seconds": round(build_time, 3),
        "solve_seconds": round(solve_time, 3),
        "status_code": int(res.status),
        "status": status_map.get(int(res.status), "unknown"),
        "message": str(res.message),
        "fun": None if res.fun is None else float(res.fun),
        "objective_max_size": None if res.fun is None else int(round(-res.fun)),
        "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "mip_node_count": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
    }
    if res.x is not None:
        sel = [i for i in range(nvar) if res.x[i] > 0.5]
        nseed_selected = sum(1 for i in sel if i < 367)
        ncand_selected = sum(1 for i in sel if i >= 367)
        sel_pts = [coords[i] for i in sel]
        ok, msg = verify_independent(sel_pts)
        out.update({
            "selected_total": len(sel),
            "selected_seed": nseed_selected,
            "selected_outside": ncand_selected,
            "selected_verified_independent": bool(ok),
            "verify_message": msg,
            "max_selected_fraction": float(res.x.max()),
        })
        # Objective check: reported objective may be rounded
        assert len(sel) == int(round(-res.fun)), (len(sel), res.fun)
        if ok and len(sel) >= 368:
            wdir = os.path.join(HERE, "witness")
            os.makedirs(wdir, exist_ok=True)
            wpath = os.path.join(wdir, f"lq-p3-w21-discrete_z7-d5-M{len(sel)}-v1.json")
            wid = f"lq-p3-w21-discrete_z7-d5-M{len(sel)}-v1"
            wobj = {
                "witness_id": wid,
                "kind": "discrete_z7",
                "d": 5,
                "claimed_M": len(sel),
                "points": [list(map(int, p)) for p in sel_pts],
                "source": {
                    "pod": "pod3_blowup",
                    "agent": "lq-p3-w21",
                    "method": f"exact HiGHS MILP exchange on seed d5_M367, candidate pool K<={K} conflicts",
                },
                "notes": f"Found by 02_exchange_milp.py K={K}; independent set verified exact by bitmask and direct cyclic pairwise.",
            }
            with open(wpath, "w", encoding="utf-8") as f:
                json.dump(wobj, f, indent=2)
            out["witness_path"] = wpath
            out["witness_sha256"] = hashlib.sha256(open(wpath, "rb").read()).hexdigest()
        # also record selected seed ids for diagnostics
        out["removed_seed_ids"] = [i for i in range(367) if i not in set(sel)]
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    rpath = os.path.join(HERE, "results", f"exchange_K{K}{('_' + tag) if tag else ''}.json")
    with open(rpath, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(json.dumps(out, indent=2, sort_keys=True))
    return out


if __name__ == "__main__":
    K = int(sys.argv[1])
    tl = float(sys.argv[2])
    tag = sys.argv[3] if len(sys.argv) > 3 else ""
    solve_K(K, tl, tag)
