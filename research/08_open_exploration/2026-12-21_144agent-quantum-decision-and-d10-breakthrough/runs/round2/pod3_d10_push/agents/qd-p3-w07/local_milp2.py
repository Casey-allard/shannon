#!/usr/bin/env python3
"""Exact restricted per-coset MILPs around the canonical-PS M=134753 witness
using the rich 4878-column inner-slice pool.

For a window W of cosets in the giant component, fix all cosets outside W to
their witness slices and allow every coset in W to choose any pool option
whose mask fits in the allowed region left by its fixed outside neighbours
(empty included).  Solve the exact set-packing MILP with HiGHS.
"""
from __future__ import annotations

import argparse
import collections
import json
import time
from collections import deque
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

from outerlib import (
    NVERT, OFFS5, bitmask, closed_neighborhood_mask, is_independent_bits,
    popcount, points_from_mask, baseline_report,
)
import pool_scan as ps

HERE = Path(__file__).resolve().parent
CAMP = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius", type=int, default=1)
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--seed", type=int, default=20261222)
    ap.add_argument("--time-per-window", type=float, default=30.0)
    ap.add_argument("--max-window-options", type=int, default=4000)
    ap.add_argument("--write-witness", action="store_true")
    ap.add_argument("--out-tag", default="")
    args = ap.parse_args()
    t0 = time.time()
    pool, hsizes = ps.build_pool()
    pm = list(pool.keys())
    pl = [pool[m] for m in pm]
    pw = np.array([popcount(m) for m in pm], dtype=np.int64)
    print("pool", len(pm), "max weight", int(pw.max()), flush=True)
    with open(HERE / "ps135473_analysis.json") as f:
        a = json.load(f)
    cos = a["cosets"]
    isolated = [x for x in cos if x["degree"] == 0 and x["fiber_size"] == 367]
    giant = [x for x in cos if not (x["degree"] == 0 and x["fiber_size"] == 367)]
    ncos = len(giant)
    cidx = {tuple(x["c"]): i for i, x in enumerate(giant)}
    adj = [[] for _ in range(ncos)]
    edges = []
    for i, x in enumerate(giant):
        for nb in x["neighbors"]:
            j = cidx[tuple(nb)]
            adj[i].append(j)
            if j > i:
                edges.append((i, j))
    # current slice mask/option index (label)
    cur_mask = [bitmask(x["slice"]) for x in giant]
    cur_size = [x["fiber_size"] for x in giant]
    # find pool index for current slice
    mask_to_idx = {m: i for i, m in enumerate(pm)}
    cur_idx = [mask_to_idx.get(m) for m in cur_mask]
    assert all(x is not None for x in cur_idx)
    is_const = len(isolated) * 367

    def solve_window(W):
        W = list(W)
        Wset = set(W)
        Wlist = sorted(W)
        wi = {c: k for k, c in enumerate(Wlist)}
        # fixed outside contribution
        fixed = sum(cur_size[c] for c in range(ncos) if c not in Wset)
        # allowed pool options per window coset from fixed outside neighbours
        allowed = []
        for c in Wlist:
            reg = (1 << NVERT) - 1
            for nb in adj[c]:
                if nb not in Wset:
                    reg &= ~closed_neighborhood_mask(cur_mask[nb])
            opts = [j for j, m in enumerate(pm) if (m & ~reg) == 0]
            allowed.append(opts)
        # variables
        varlist = []
        varc = {}
        for k, c in enumerate(Wlist):
            for j in allowed[k]:
                varc[(k, j)] = len(varlist)
                varlist.append((k, j))
        nv = len(varlist)
        if nv > args.max_window_options:
            return None, None, None, nv
        # internal edges map
        Wadj = [[wi[u] for u in adj[c] if u in Wset] for c in Wlist]
        rows = []; cols = []; data = []; ub = []; row = 0
        for k in range(len(Wlist)):
            for j in allowed[k]:
                rows.append(row); cols.append(varc[(k, j)]); data.append(1.0)
            ub.append(1.0); row += 1
        # precompute compat cache? direct bitset checks
        # closed neighbourhood masks for option masks needed
        Ncache = {}
        def N(j):
            if j not in Ncache:
                Ncache[j] = closed_neighborhood_mask(pm[j])
            return Ncache[j]
        for k in range(len(Wlist)):
            for kk in Wadj[k]:
                if kk <= k:
                    continue
                for j in allowed[k]:
                    nj = N(j)
                    for jp in allowed[kk]:
                        if nj & pm[jp]:
                            rows.append(row); cols.append(varc[(k, j)]); data.append(1.0)
                            rows.append(row); cols.append(varc[(kk, jp)]); data.append(1.0)
                            ub.append(1.0); row += 1
        cvec = np.zeros(nv)
        for v, (k, j) in enumerate(varlist):
            cvec[v] = -float(pw[j])
        res = milp(cvec, integrality=np.ones(nv, dtype=np.uint8),
                   bounds=Bounds(np.zeros(nv), np.ones(nv)),
                   constraints=LinearConstraint(csc_matrix((np.array(data), (rows, cols)),
                                                           shape=(row, nv)), -np.inf, np.array(ub)),
                   options={"time_limit": args.time_per_window, "disp": False,
                            "mip_rel_gap": 0.0})
        if res.x is None:
            return None, None, res, nv
        x = res.x
        new_idx = list(cur_idx)
        for v, (k, j) in enumerate(varlist):
            if x[v] > 0.5:
                new_idx[Wlist[k]] = j
        total = is_const + fixed + sum(int(pw[new_idx[c]]) for c in Wlist)
        return total, new_idx, res, nv

    # quick option-count probe on the first few singletons
    rng = np.random.default_rng(args.seed)
    centers = list(range(ncos)) if args.sample == 0 else list(rng.choice(ncos, size=min(args.sample, ncos), replace=False))
    best_total = 134753
    best_new = None
    stats = {"windows": 0, "improved": 0, "skipped_large": 0,
             "status_counts": {}, "window_sizes": {}, "max_total": 134753,
             "max_window_options": 0}
    t1 = time.time()
    for wi0, c0 in enumerate(centers):
        dist = {c0: 0}
        dq = deque([c0])
        while dq:
            v = dq.popleft()
            if dist[v] >= args.radius:
                continue
            for u in adj[v]:
                if u not in dist:
                    dist[u] = dist[v] + 1
                    dq.append(u)
        W = set(dist)
        total, new_idx, res, nv = solve_window(W)
        stats["windows"] += 1
        stats["max_window_options"] = max(stats["max_window_options"], int(nv or 0))
        if total is None and res is None:
            stats["skipped_large"] += 1
            continue
        stats["window_sizes"][len(W)] = stats["window_sizes"].get(len(W), 0) + 1
        st = str(res.status)
        stats["status_counts"][st] = stats["status_counts"].get(st, 0) + 1
        if total is not None and total > best_total:
            best_total = total
            best_new = new_idx
            stats["improved"] += 1
            print(f"IMPROVEMENT center {c0} window {len(W)} nv {nv} total {total}", flush=True)
        if total is not None and total > stats["max_total"]:
            stats["max_total"] = total
        if (wi0 + 1) % 50 == 0:
            print(f"status {wi0+1}/{len(centers)} best {best_total} "
                  f"elapsed {time.time()-t1:.1f}s maxopt {stats['max_window_options']}", flush=True)
    stats["best_total"] = best_total
    stats["seconds"] = round(time.time() - t1, 2)
    stats["radius"] = args.radius
    out = {"stats": stats}
    print(json.dumps(stats, indent=1))
    if best_new is not None and best_total > 134753:
        pts = []
        for ci, xcos in enumerate(giant):
            c = tuple(xcos["c"])
            for y in points_from_mask(pm[best_new[ci]]):
                pts.append(list(c) + list(y))
        out["candidate_M"] = len(pts)
        assert len(pts) == len(set(map(tuple, pts))) == best_total
        ns = collections.defaultdict(set)
        for p in pts:
            ns[tuple(p[:5])].add(tuple(p[5:]))
        for cc, S in ns.items():
            assert is_independent_bits(bitmask(S)), cc
        for ci in list(ns):
            nb = closed_neighborhood_mask(bitmask(ns[ci]))
            for d in OFFS5:
                cj = tuple((ci[k] + d[k]) % 7 for k in range(5))
                if cj in ns and cj > ci:
                    assert (nb & bitmask(ns[cj])) == 0, (ci, cj)
        out["materialized_exact_slice_check"] = True
        out["candidate_beats_baseline"] = bool(baseline_report(best_total)["beats_baseline"])
        if args.write_witness:
            import hashlib
            wname = f"qd-p3-w07-local2-milp-d10-M{best_total}.json"
            wit = {"witness_id": f"qd-p3-w07-local2-milp-d10-M{best_total}",
                   "kind": "discrete_z7", "d": 10, "claimed_M": best_total,
                   "points": pts, "representation": "outer_local_milp_rich_pool"}
            s = json.dumps(wit, separators=(",", ":")) + "\n"
            with open(HERE / wname, "w") as f:
                f.write(s)
            out["witness_file"] = wname
            out["witness_sha256"] = hashlib.sha256(s.encode()).hexdigest()
            print("WROTE WITNESS", wname, out["witness_sha256"], flush=True)
    tag = args.out_tag or f"r{args.radius}"
    with open(HERE / f"local_milp2_{tag}_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", f"local_milp2_{tag}_results.json", "total", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
