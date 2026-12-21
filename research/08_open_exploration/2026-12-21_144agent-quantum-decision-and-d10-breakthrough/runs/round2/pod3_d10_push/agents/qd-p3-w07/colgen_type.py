#!/usr/bin/env python3
"""Column-generation / pricing at the type-uniform level for the canonical-PS
M=134753 support, using the rich 4878-column pool of inner slices.

Master: type-uniform set-packing MILP (8 type groups) over the currently
generated option columns per group.  Pricing: for every type group compute the
allowed region left by the chosen neighbour slices and find the maximum-weight
pool option fitting inside; add improving / best columns and re-solve.
"""
from __future__ import annotations

import collections
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

from outerlib import NVERT, OFFS5, bitmask, closed_neighborhood_mask, is_independent_bits, popcount, points_from_mask, baseline_report
import type_milp as tm
import pool_scan as ps

HERE = Path(__file__).resolve().parent
CAMP = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")


def solve_master(groups, ecount, domains, pm, pw, Nm, comp_cache, time_limit=30.0):
    G = len(groups)
    var = {}
    offs = []
    nv = 0
    for t in range(G):
        offs.append(nv)
        for j in domains[t]:
            var[(t, j)] = nv
            nv += 1
    rows = []; cols = []; data = []; ub = []; row = 0
    for t in range(G):
        for j in domains[t]:
            rows.append(row); cols.append(var[(t, j)]); data.append(1.0)
        ub.append(1.0); row += 1
    for (ti, tj), ec in ecount.items():
        for o in domains[ti]:
            for op in domains[tj]:
                key = (o, op)
                ok = comp_cache.get(key)
                if ok is None:
                    if o not in Nm:
                        Nm[o] = closed_neighborhood_mask(pm[o])
                    ok = (Nm[o] & pm[op]) == 0
                    comp_cache[key] = ok
                if not ok:
                    rows.append(row); cols.append(var[(ti, o)]); data.append(1.0)
                    rows.append(row); cols.append(var[(tj, op)]); data.append(1.0)
                    ub.append(1.0); row += 1
    A = csc_matrix((np.array(data), (rows, cols)), shape=(row, nv))
    cvec = np.zeros(nv)
    for t, g in enumerate(groups):
        for j in domains[t]:
            cvec[var[(t, j)]] = -float(len(g["cosets"]) * pw[j])
    res = milp(cvec, integrality=np.ones(nv, dtype=np.uint8),
               bounds=Bounds(np.zeros(nv), np.ones(nv)),
               constraints=LinearConstraint(A, -np.inf, np.array(ub)),
               options={"time_limit": time_limit, "disp": False, "mip_rel_gap": 0.0})
    chosen = None
    if res.x is not None:
        chosen = []
        for t in range(G):
            opts = [j for j in domains[t] if res.x[var[(t, j)]] > 0.5]
            if not opts:
                chosen.append(next(j for j in domains[t] if pm[j] == 0))
            else:
                chosen.append(opts[0])
    return res, chosen, nv, row


def main():
    t0 = time.time()
    with open(HERE / "pool_scan_results.json") as f:
        pass
    pool, hsizes = ps.build_pool()
    pm = list(pool.keys())
    pl = [pool[m] for m in pm]
    pw = np.array([popcount(m) for m in pm], dtype=np.int64)
    mask_to_pool = {m: i for i, m in enumerate(pm)}
    groups, ecount, isolated, c_to_group = tm.load_groups()
    G = len(groups)
    named = tm.build_library(rich=False)
    domains = []
    for t in range(G):
        dom = []
        for lab, m in named:
            j = mask_to_pool.get(m)
            if j is not None and j not in dom:
                dom.append(j)
        domains.append(dom)
    Ncache = {}
    def Nm_of(j):
        if j not in Ncache:
            Ncache[j] = closed_neighborhood_mask(pm[j])
        return Ncache[j]
    comp_cache = {}
    def compat(i, j):
        key = (i, j)
        if key not in comp_cache:
            comp_cache[key] = (Nm_of(i) & pm[j]) == 0
        return comp_cache[key]
    # ensure current seed slices are in domains
    for t, g in enumerate(groups):
        cm = g["mask"]
        j = mask_to_pool.get(cm)
        if j is not None and j not in domains[t]:
            domains[t].append(j)
    out = {"rounds": [], "pool_size": len(pm), "isolated_constant": len(isolated) * 367,
           "seed_total": 134753}
    best_total = 134753
    best_chosen = None
    fixed_mask = 0
    for rnd in range(25):
        t1 = time.time()
        res, chosen, nv, nrow = solve_master(groups, ecount, domains, pm, pw, Ncache, comp_cache, 60.0)
        if chosen is None:
            print("master failed", res.status, res.message, flush=True)
            out["rounds"].append({"round": rnd, "status": int(res.status), "message": str(res.message)})
            break
        total = len(isolated) * 367 + sum(len(groups[t]["cosets"]) * int(pw[chosen[t]]) for t in range(G))
        rec = {"round": rnd, "status": int(res.status), "message": str(res.message),
               "nvars": nv, "nrows": nrow, "total": int(total),
               "domains": [len(d) for d in domains],
               "choices": [pl[chosen[t]] for t in range(G)],
               "weights": [int(pw[chosen[t]]) for t in range(G)],
               "seconds": round(time.time() - t1, 2)}
        print("round", rnd, "status", res.status, "total", total, "domains", rec["domains"],
              "weights", rec["weights"], "choices", rec["choices"], "time", rec["seconds"], flush=True)
        # pricing: allowed region per group from chosen slices of its neighbours
        added = 0
        for t in range(G):
            reg = (1 << NVERT) - 1
            for (ti, tj) in ecount:
                if ti == t:
                    reg &= ~Nm_of(chosen[tj])
                elif tj == t:
                    reg &= ~Nm_of(chosen[ti])
            # find best options inside reg
            cand = []
            for j, m in enumerate(pm):
                if (m & ~reg) == 0:
                    cand.append((int(pw[j]), j))
            cand.sort(reverse=True)
            cur_w = int(pw[chosen[t]])
            # add top options not yet in domain: all strictly better, plus
            # up to 4 best (equal-weight alternatives may enable joint moves)
            addlist = [j for w, j in cand if w > cur_w][:8]
            if not addlist:
                addlist = [j for w, j in cand[:4]]
            for j in addlist:
                if j not in domains[t]:
                    domains[t].append(j)
                    added += 1
        rec["pricing_added"] = added
        out["rounds"].append(rec)
        if total > best_total:
            best_total = int(total)
            best_chosen = chosen
            print("NEW BEST type total", best_total, flush=True)
        if added == 0:
            break
    out["best_total"] = int(best_total)
    out["best_chosen_labels"] = [pl[j] for j in best_chosen] if best_chosen else None
    out["seconds"] = round(time.time() - t0, 1)
    print(json.dumps({k: v for k, v in out.items() if k != "rounds"}, indent=1))
    with open(HERE / "colgen_type_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote colgen_type_results.json", out["seconds"])


if __name__ == "__main__":
    main()
