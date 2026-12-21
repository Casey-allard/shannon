#!/usr/bin/env python3
"""Exact destroy-reoptimize LNS MILP on d=6 M=1120 base witness.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R03_lns_milp.py FAMILY TIME_LIMIT LIMIT [TAG]
FAMILY in {fix2, fix3, fix1, band, all}; LIMIT = max number of regions to
solve (sorted by F-r descending; 0 = all with F>r).  TIME_LIMIT seconds per
region.  Writes results/lns_milp_<family>_<tag>.json and witness JSON if any
independent set of size >1120 is found.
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
BASE = os.path.join(ROOT, "runs", "round2", "pod3_d6_support", "common", "base", "witness_d6_M1120.json")
D = 6
SIZE = 7 ** D
W = 7 ** np.arange(D - 1, -1, -1, dtype=np.int64)


def encode(p):
    idx = 0
    for x in p:
        idx = idx * 7 + int(x)
    return idx


def load_points(path=BASE):
    with open(path, "r", encoding="utf-8") as f:
        w = json.load(f)
    return [tuple(int(x) for x in p) for p in w["points"]]


def build_all(pts):
    M = len(pts)
    pts_arr = np.array(pts, dtype=np.int16)
    idx = np.arange(SIZE, dtype=np.int64)
    coords = np.empty((SIZE, D), dtype=np.int8)
    tmp = idx.copy()
    for j in range(D - 1, -1, -1):
        coords[:, j] = (tmp % 7).astype(np.int8)
        tmp //= 7
    encs = [encode(p) for p in pts]
    seed_bit = [0] * SIZE
    for si, e in enumerate(encs):
        seed_bit[e] = 1 << si
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)
    nb_idx = ((pts_arr[:, None, :].astype(np.int16) + offs[None, :, :]) % 7).astype(np.int64)
    nb_idx = (nb_idx * W[None, None, :]).sum(axis=2)
    cm = [0] * SIZE
    for si in range(M):
        bit = 1 << si
        for q in nb_idx[si]:
            cm[int(q)] |= bit
    return pts, pts_arr, coords, encs, seed_bit, cm


def region_indices(coords, reg):
    kind = reg["kind"]
    if kind == "fix2":
        a, b = reg["fixed"]; vals = reg["vals"]
        return np.flatnonzero((coords[:, a] == vals[0]) & (coords[:, b] == vals[1]))
    if kind == "fix1":
        j = reg["fixed"][0]
        return np.flatnonzero(coords[:, j] == reg["vals"][0])
    if kind == "fix3":
        a, b, c = reg["fixed"]; vals = reg["vals"]
        return np.flatnonzero((coords[:, a] == vals[0]) & (coords[:, b] == vals[1]) & (coords[:, c] == vals[2]))
    if kind == "band":
        j = reg["fixed"][0]
        return np.flatnonzero(np.isin(coords[:, j], reg["vals"]))
    raise ValueError(kind)


def free_set(reg, coords, seed_bit, cm):
    idxs = region_indices(coords, reg)
    Rmask = 0
    r = 0
    for qi in idxs:
        sb = seed_bit[int(qi)]
        if sb:
            Rmask |= sb
            r += 1
    F = []
    if r > 0:
        inv = ~Rmask
        for qi in idxs:
            qi = int(qi)
            if seed_bit[qi]:
                continue
            if (cm[qi] & inv) == 0:
                F.append(qi)
    return r, F, Rmask


BIT_CACHE = {}


def verify_d6(pts):
    """Two independent exact checks: big-int bitmask closed neighborhoods and
    direct numpy integer cyclic pairwise."""
    n = len(pts)
    if len(set(pts)) != n:
        return False, "duplicate"
    if n == 0 or not all(0 <= x < 7 for p in pts for x in p):
        return False, "range"
    if "BIT" not in BIT_CACHE:
        idx = np.arange(SIZE, dtype=np.int64)
        coords = np.empty((SIZE, D), dtype=np.int8)
        tmp = idx.copy()
        for j in range(D - 1, -1, -1):
            coords[:, j] = (tmp % 7).astype(np.int8)
            tmp //= 7
        BM = [[0] * 7 for _ in range(D)]
        for j in range(D):
            for v in range(7):
                bits = np.zeros(SIZE, dtype=np.uint8)
                bits[np.flatnonzero(coords[:, j] == v)] = 1
                BM[j][v] = int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")
        BIT_CACHE["BIT"] = [[BM[j][(x - 1) % 7] | BM[j][x] | BM[j][(x + 1) % 7] for x in range(7)] for j in range(D)]
    BIT = BIT_CACHE["BIT"]
    encs = [encode(p) for p in pts]
    code_mask = 0
    for e in encs:
        code_mask |= 1 << e
    for p, e in zip(pts, encs):
        nm = BIT[0][p[0]]
        for j in range(1, D):
            nm &= BIT[j][p[j]]
        if (nm & code_mask) != (1 << e):
            return False, ("bitmask conflict", p)
    pa = np.array(pts, dtype=np.int32)
    maxd = np.zeros((n, n), dtype=np.int8)
    for j in range(D):
        diff = np.abs(pa[:, j][:, None] - pa[:, j][None, :])
        diff = np.minimum(diff, 7 - diff)
        np.maximum(maxd, diff.astype(np.int8), out=maxd)
    offd = ~np.eye(n, dtype=bool)
    if int(maxd[offd].min()) < 2:
        return False, ("direct cyclic conflict",)
    return True, "bitmask+pairwise exact pass"


def solve_mis(F_idx, coords, time_limit):
    n = len(F_idx)
    if n == 0:
        return {"n": 0, "edges": 0, "alpha": 0, "status": "empty", "seconds": 0.0, "sel": []}
    pf = coords[np.array(F_idx, dtype=np.int64)].astype(np.int32)
    maxd = np.zeros((n, n), dtype=np.int8)
    for j in range(D):
        diff = np.abs(pf[:, j][:, None] - pf[:, j][None, :])
        diff = np.minimum(diff, 7 - diff)
        np.maximum(maxd, diff.astype(np.int8), out=maxd)
    iu = np.triu_indices(n, k=1)
    conf = maxd[iu] <= 1
    ei = iu[0][conf]
    ej = iu[1][conf]
    e = int(ei.size)
    t0 = time.time()
    if e == 0:
        return {"n": n, "edges": 0, "alpha": n, "status": "optimal(no-edges)", "seconds": 0.0,
                "sel": F_idx[:]}
    rows = np.concatenate([np.arange(e), np.arange(e)])
    cols = np.concatenate([ei, ej])
    vals = np.ones(2 * e, dtype=np.float64)
    A = coo_matrix((vals, (rows, cols)), shape=(e, n)).tocsc()
    res = milp(c=-np.ones(n), integrality=np.ones(n, dtype=np.uint8),
               bounds=Bounds(lb=np.zeros(n), ub=np.ones(n)),
               constraints=LinearConstraint(A, lb=-np.inf, ub=np.ones(e)),
               options={"time_limit": float(time_limit), "mip_rel_gap": 0.0,
                        "presolve": True, "disp": False})
    status_map = {0: "optimal", 1: "time_limit", 2: "infeasible", 3: "unbounded", 4: "other"}
    sel = []
    alpha = None
    if res.x is not None:
        sel_local = [i for i in range(n) if res.x[i] > 0.5]
        sel = [int(F_idx[i]) for i in sel_local]
        alpha = len(sel)
    return {
        "n": n, "edges": e, "alpha": alpha,
        "status": status_map.get(int(res.status), "unknown"),
        "dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "nodes": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
        "seconds": round(time.time() - t0, 3),
        "sel": sel,
    }


def save_witness(new_pts, method):
    n = len(new_pts)
    wdir = os.path.join(HERE, "witness")
    os.makedirs(wdir, exist_ok=True)
    wpath = os.path.join(wdir, f"lq-p3-w21-discrete_z7-d6-M{n}-v1.json")
    wobj = {
        "witness_id": f"lq-p3-w21-discrete_z7-d6-M{n}-v1",
        "kind": "discrete_z7", "d": 6, "claimed_M": n,
        "points": [list(map(int, p)) for p in new_pts],
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w21", "method": method},
        "notes": "Independent set verified by two exact methods in this directory; checked against shared campaign verifier when feasible.",
    }
    with open(wpath, "w", encoding="utf-8") as f:
        json.dump(wobj, f, indent=2)
    with open(wpath, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    return wpath, sha


def main():
    family = sys.argv[1]
    time_limit = float(sys.argv[2])
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    tag = sys.argv[4] if len(sys.argv) > 4 else ""
    t_start = time.time()
    pts = load_points()
    assert len(pts) == 1120
    pts, pts_arr, coords, encs, seed_bit, cm = build_all(pts)
    seed_set = set(encs)
    print("built data", round(time.time() - t_start, 2), "s", flush=True)

    with open(os.path.join(HERE, "results", "lns_scan.json"), "r", encoding="utf-8") as f:
        scan = json.load(f)
    fams = ["fix3", "fix2", "fix1", "band"] if family == "all" else [family]
    out_all = {"family": family, "time_limit": time_limit, "limit": limit, "tag": tag,
               "base_M": 1120, "families": []}
    best_total = 1120
    for fam in fams:
        recs = scan["families"][fam]["records"]
        cand = [x for x in recs if x["F"] > x["r"]]
        cand.sort(key=lambda x: -(x["F"] - x["r"]))
        if limit > 0:
            cand = cand[:limit]
        records = []
        t_fam = time.time()
        print(f"[{fam}] solving {len(cand)} regions with F>r (time_limit {time_limit}s)", flush=True)
        for k, sc in enumerate(cand):
            reg = {"kind": fam, "fixed": sc["fixed"], "vals": sc["vals"]}
            r, F, Rmask = free_set(reg, coords, seed_bit, cm)
            assert r == sc["r"] and len(F) == sc["F"], (sc, r, len(F))
            res = solve_mis(F, coords, time_limit)
            rec = {"fixed": sc["fixed"], "vals": sc["vals"], "r": r, "F": len(F), "edges": res["edges"],
                   "status": res["status"], "alpha": res["alpha"], "gain": None if res["alpha"] is None else int(res["alpha"] - r),
                   "dual_bound": res.get("dual_bound"), "gap": res.get("gap"), "nodes": res.get("nodes"),
                   "seconds": res["seconds"]}
            if "width" in sc:
                rec["width"] = sc["width"]
            if res["alpha"] is not None and res["alpha"] > r:
                removed = {si for si in range(1120) if (Rmask >> si) & 1}
                kept = [pts[si] for si in range(1120) if si not in removed]
                new_pts = kept + [tuple(int(x) for x in coords[q]) for q in res["sel"]]
                ok, msg = verify_d6(new_pts)
                rec["candidate_total"] = len(new_pts)
                rec["candidate_verified"] = bool(ok)
                rec["candidate_verify_msg"] = msg
                if ok and len(new_pts) > 1120:
                    wpath, sha = save_witness(new_pts, f"exact destroy-reoptimize LNS MILP on d6 {fam} region {sc['fixed']}={sc['vals']} from base M=1120")
                    rec["witness_path"] = wpath
                    rec["witness_sha256"] = sha
                    best_total = max(best_total, len(new_pts))
                    print("*** NEW WITNESS M=", len(new_pts), wpath, sha, flush=True)
            records.append(rec)
            if k < 15 or k % 25 == 0 or rec["gain"] is not None and rec["gain"] > 0:
                print(f"  [{fam} {k+1}/{len(cand)}] r={r} F={len(F)} edges={res['edges']} "
                      f"status={res['status']} alpha={res['alpha']} gain={rec['gain']} t={res['seconds']}s", flush=True)
        status_hist = {}
        for x in records:
            status_hist[x["status"]] = status_hist.get(x["status"], 0) + 1
        out_all["families"].append({
            "kind": fam, "n_solved": len(records),
            "wall_seconds": round(time.time() - t_fam, 2),
            "status_hist": status_hist,
            "max_alpha_minus_r_known": max((x["gain"] for x in records if x["gain"] is not None), default=None),
            "positive_gain": [x for x in records if x["gain"] is not None and x["gain"] > 0],
            "best_known_gain_examples": sorted([x for x in records if x["gain"] is not None], key=lambda x: -x["gain"])[:10],
            "records": records,
        })
        print(f"[{fam}] done wall={out_all['families'][-1]['wall_seconds']}s status={status_hist} "
              f"positive={len(out_all['families'][-1]['positive_gain'])}", flush=True)
    out_all["best_total"] = best_total
    out_all["wall_seconds_total"] = round(time.time() - t_start, 2)
    fname = f"lns_milp_{family}{('_' + tag) if tag else ''}.json"
    with open(os.path.join(HERE, "results", fname), "w", encoding="utf-8") as f:
        json.dump(out_all, f, indent=2, sort_keys=True)
    print("wrote", fname, "best_total=", best_total)


if __name__ == "__main__":
    main()
