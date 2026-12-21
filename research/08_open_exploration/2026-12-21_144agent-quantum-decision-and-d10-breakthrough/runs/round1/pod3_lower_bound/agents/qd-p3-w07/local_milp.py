#!/usr/bin/env python3
"""Exact restricted MILPs around the M=134705 seed on the outer coset graph.

For a window W of first-layer cosets, all cosets outside W are fixed to their
seed slices, and every coset in W may re-choose its inner slice from the pool
(the empty slice is allowed, so cosets may be dropped).  The resulting
set-packing MILP is solved exactly with HiGHS (scipy.optimize.milp).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error local_milp.py --radius 1 --preset seed5
"""
from __future__ import annotations

import argparse
import json
import time
from collections import defaultdict, deque
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

from outerlib import closed_neighborhood_mask, popcount, bitmask, points_from_mask, baseline_report
import outer_milp as om

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preset", default="seed5", choices=["seed5", "named"])
    ap.add_argument("--radius", type=int, default=1)
    ap.add_argument("--sample", type=int, default=0,
                    help="if >0 sample this many centers instead of all")
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--time-per-window", type=float, default=30.0)
    ap.add_argument("--write-witness", action="store_true")
    ap.add_argument("--out-tag", default="")
    args = ap.parse_args()
    t0 = time.time()
    pts, slices, L, Lidx, edges, g, namedbits = om.load_data()
    lib = om.build_library(args.preset, g, namedbits)
    K = len(lib)
    masks = [m for _, m in lib]
    labels = [lab for lab, _ in lib]
    weights = [popcount(m) for m in masks]
    Nm = [closed_neighborhood_mask(m) for m in masks]
    comp = [[(Nm[i] & masks[j]) == 0 for j in range(K)] for i in range(K)]
    ncos = len(L)
    # seed option per coset
    mask_to_opt = {}
    for o, m in enumerate(masks):
        mask_to_opt.setdefault(m, o)
    seed_opt = []
    for c in L:
        sb = bitmask(slices[c])
        if sb not in mask_to_opt:
            raise RuntimeError(f"seed slice for {c} not in library {args.preset}")
        seed_opt.append(mask_to_opt[sb])
    assert sum(weights[o] for o in seed_opt) == 134705
    # adjacency
    adj = [[] for _ in range(ncos)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    # edge lookup list
    edge_set = set(edges) | {(j, i) for i, j in edges}

    def solve_window(W):
        W = sorted(W)
        Widx = {c: k for k, c in enumerate(W)}
        nW = len(W)
        # allowed options per W coset after fixed outside neighbours
        allowed = {}
        for c in W:
            bad = set()
            for nb in adj[c]:
                if nb not in Widx:
                    so = seed_opt[nb]
                    for o in range(K):
                        if not comp[o][so]:
                            bad.add(o)
            allowed[c] = [o for o in range(K) if o not in bad]
        # variables
        varc = {}
        nv = 0
        for c in W:
            for o in allowed[c]:
                varc[(c, o)] = nv
                nv += 1
        rows = []
        cols = []
        data = []
        ub = []
        row = 0
        for c in W:
            for o in allowed[c]:
                rows.append(row); cols.append(varc[(c, o)]); data.append(1.0)
            ub.append(1.0); row += 1
        for c in W:
            for nb in adj[c]:
                if nb in Widx and nb > c:
                    for o in allowed[c]:
                        for op in allowed[nb]:
                            if not comp[o][op]:
                                rows.append(row); cols.append(varc[(c, o)]); data.append(1.0)
                                rows.append(row); cols.append(varc[(nb, op)]); data.append(1.0)
                                ub.append(1.0); row += 1
        cvec = np.zeros(nv)
        for (c, o), v in varc.items():
            cvec[v] = -float(weights[o])
        res = milp(cvec, integrality=np.ones(nv, dtype=np.uint8),
                   bounds=Bounds(np.zeros(nv), np.ones(nv)),
                   constraints=LinearConstraint(csc_matrix((np.array(data), (rows, cols)),
                                                           shape=(row, nv)),
                                                -np.inf, np.array(ub)),
                   options={"time_limit": args.time_per_window, "disp": False,
                            "mip_rel_gap": 0.0})
        # fixed outside contribution
        fixed_total = sum(weights[seed_opt[c]] for c in range(ncos) if c not in Widx)
        if res.x is None:
            return None, None, res
        x = res.x
        new_opt = list(seed_opt)
        for c in W:
            for o in allowed[c]:
                if x[varc[(c, o)]] > 0.5:
                    new_opt[c] = o
        total = sum(weights[o] for o in new_opt)
        return total, new_opt, res

    rng = np.random.default_rng(args.seed)
    centers = list(range(ncos)) if args.sample == 0 else list(rng.choice(ncos, size=min(args.sample, ncos), replace=False))
    best_total = 134705
    best_new = None
    best_window = None
    stats = {"windows": 0, "improved": 0,
             "status_counts": {}, "window_sizes": {}, "max_total": 134705}
    t1 = time.time()
    for wi, c0 in enumerate(centers):
        # BFS ball radius r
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
        total, new_opt, res = solve_window(W)
        stats["windows"] += 1
        stats["window_sizes"][len(W)] = stats["window_sizes"].get(len(W), 0) + 1
        st = str(res.status)
        stats["status_counts"][st] = stats["status_counts"].get(st, 0) + 1
        if total is not None and total > best_total:
            best_total = total
            best_new = new_opt
            best_window = sorted(W)
            stats["improved"] += 1
            print(f"IMPROVEMENT window center {c0} size {len(W)} total {total}", flush=True)
        if total is not None and total > stats["max_total"]:
            stats["max_total"] = total
        if (wi + 1) % 100 == 0:
            print(f"status {wi+1}/{len(centers)} best {best_total} "
                  f"elapsed {time.time()-t1:.1f}s", flush=True)
    stats["best_total"] = best_total
    stats["best_window"] = best_window
    stats["seconds"] = round(time.time() - t1, 2)
    stats["preset"] = args.preset
    stats["radius"] = args.radius
    out = {"stats": stats}
    if best_new is not None and best_total > 134705:
        # materialize and verify
        cand_pts = []
        usage = {}
        for ci, o in enumerate(best_new):
            if masks[o] != 0:
                usage[labels[o]] = usage.get(labels[o], 0) + 1
                c = L[ci]
                for y in points_from_mask(masks[o]):
                    cand_pts.append(list(c) + list(y))
        out["option_usage"] = usage
        out["candidate_M"] = len(cand_pts)
        assert len(set(map(tuple, cand_pts))) == len(cand_pts) == best_total
        from outerlib import is_independent_bits, OFFS5
        ns = defaultdict(set)
        for p in cand_pts:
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
            wname = f"qd-p3-w07-local-milp-d10-M{best_total}.json"
            wit = {"witness_id": f"qd-p3-w07-local-milp-d10-M{best_total}",
                   "kind": "discrete_z7", "d": 10, "claimed_M": best_total,
                   "points": cand_pts,
                   "representation": "outer_layer_local_milp_coset_slices"}
            s = json.dumps(wit, separators=(",", ":")) + "\n"
            with open(HERE / wname, "w") as f:
                f.write(s)
            out["witness_file"] = wname
            out["witness_sha256"] = hashlib.sha256(s.encode()).hexdigest()
            print("WROTE WITNESS", wname, out["witness_sha256"], flush=True)
    tag = args.out_tag or f"r{args.radius}_{args.preset}"
    with open(HERE / f"local_milp_{tag}_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(stats, indent=1))
    print("wrote", f"local_milp_{tag}_results.json", "total elapsed", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
