#!/usr/bin/env python3
"""Exhaustively test signature-seeded LNS moves F = sig(v) (conflict set in I of
an outside vertex v) for small |F|, solving the exact allowed-pool MILP."""
import argparse
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import d6common as C  # noqa: E402
import pool_milp as PM  # noqa: E402


def build_signatures(pts, idx):
    M = len(pts)
    in_set = np.zeros(C.N, dtype=bool)
    in_set[idx] = True
    cover = np.zeros(C.N, dtype=np.int16)
    sig = [[] for _ in range(C.N)]
    for i in range(M):
        nb = C.neigh_indices(pts[i])
        cover[nb] += 1
        for v in nb.tolist():
            sig[v].append(i)
    return in_set, cover, sig


def pool_for_F(cover, F_idx):
    cf = np.zeros(C.N, dtype=np.int16)
    for v in F_idx.tolist():
        cf[C.neigh_indices(C.decode(int(v)))] += 1
    return np.flatnonzero(cf == cover)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-c", type=int, default=3)
    ap.add_argument("--time-per-pool", type=float, default=5.0)
    ap.add_argument("--cuts", default="1,2,3,4")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--stop-on-improvement", type=int, default=1)
    args = ap.parse_args()
    cuts = tuple(int(t) for t in args.cuts.split(",") if t.strip())
    t0 = time.perf_counter()
    obj, pts = C.load_points_json(args.start)
    M = len(pts)
    idx = np.array([C.encode(p) for p in pts], dtype=np.int64)
    in_set, cover, sig = build_signatures(pts, idx)
    groups = defaultdict(list)
    for v in np.flatnonzero((~in_set) & (cover > 0)).tolist():
        groups[tuple(sig[v])].append(v)
    bysize = defaultdict(list)
    for kk, vs in groups.items():
        if 1 <= len(kk) <= args.max_c:
            bysize[len(kk)].append((kk, vs))
    for s in bysize:
        bysize[s].sort(key=lambda x: (-len(x[1]), x[0]))
    summary = {"start": args.start, "M_start": M, "max_c": args.max_c,
               "signatures_by_size": {str(s): len(bysize[s]) for s in sorted(bysize)},
               "tested": 0, "skipped_small_pool": 0, "improvements": [],
               "status_counts": {}, "max_pool": 0, "elapsed": None}
    records = []
    stop = False
    if args.limit is not None:
        # limit total signatures tested
        flat = [(s, kk, vs) for s in sorted(bysize) for kk, vs in bysize[s]][: args.limit]
    else:
        flat = [(s, kk, vs) for s in sorted(bysize) for kk, vs in bysize[s]]
    for (s, kk, vs) in flat:
        if time.perf_counter() - t0 > 3600 * 4:
            summary["time_guard"] = True
            break
        F_idx = idx[list(kk)]
        pool = pool_for_F(cover, F_idx)
        summary["max_pool"] = max(summary["max_pool"], int(len(pool)))
        if len(pool) - len(F_idx) <= 1:
            summary["skipped_small_pool"] += 1
            continue
        r, adj, pos = PM.solve_pool(pool, len(F_idx), time_limit=args.time_per_pool,
                                    cuts=cuts, disp=False)
        summary["tested"] += 1
        key = f"status_{r['status']}"
        summary["status_counts"][key] = summary["status_counts"].get(key, 0) + 1
        rec = {"sig_size": s, "sig": list(kk), "F_size": len(F_idx),
               "group_outside_count": len(vs), "pool_size": int(len(pool)),
               "status": r["status"], "message": r["message"],
               "selected_M": r["selected_M"], "improvement": r["improvement"],
               "dual_bound": r["mip_dual_bound"], "gap": r["mip_gap"],
               "nodes": r["mip_node_count"], "solve_seconds": r["solve_seconds"]}
        records.append(rec)
        if r["improvement"] is not None and r["improvement"] > 0:
            summary["improvements"].append(rec)
            with open(args.out + ".improvement.json", "w", encoding="utf-8") as f:
                json.dump({"record": rec, "pool_idx": pool.tolist(),
                           "selected_pool_positions": r["selected_pool_positions"],
                           "F_idx": [int(x) for x in F_idx.tolist()],
                           "current_points": [list(p) for p in pts]}, f)
            if args.stop_on_improvement:
                stop = True
                break
    summary["elapsed"] = time.perf_counter() - t0
    summary["records_written"] = len(records)
    with open(args.out, "w", encoding="utf-8") as f:
        for rec in records:
            f.write(json.dumps(rec, sort_keys=True) + "\n")
    with open(args.out + ".summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
