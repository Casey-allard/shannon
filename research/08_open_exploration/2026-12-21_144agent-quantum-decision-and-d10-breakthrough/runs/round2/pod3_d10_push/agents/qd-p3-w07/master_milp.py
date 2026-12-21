#!/usr/bin/env python3
"""Per-coset outer-layer set-packing MILP / LP with clique (maximal-biclique)
strengthening on the canonical-PS M=134753 support.

Master model:
  variables z_{c,o} binary for coset c in giant component (678 cosets;
  32 isolated full-I cosets are fixed at 367 each = 11744 constant).
  constraints: sum_o z_{c,o} <= 1, and for every outer confusable pair
  (c,c') every incompatible option pair (o,o') has z_{c,o}+z_{c',o'}<=1.
  With --cuts biclique we replace the pairwise conflicts on each edge by the
  maximal-biclique clique inequalities sum_{o in A} z_{c,o}+sum_{o' in B}
  z_{c',o'} <= 1 (these subsume the pairwise inequalities and tighten the LP).
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

from outerlib import (
    NVERT, OFFS5, bitmask, closed_neighborhood_mask, is_independent_bits,
    popcount, points_from_mask, baseline_report,
)
import type_milp as tm

HERE = Path(__file__).resolve().parent
CAMP = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
PSWIT = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"


def maximal_bicliques(comp):
    K = len(comp)
    Bsets = []
    for o in range(K):
        B = 0
        for op in range(K):
            if not comp[o][op]:
                B |= 1 << op
        Bsets.append(B)
    masks = set(B for B in Bsets if B)
    queue = list(masks)
    while queue:
        B = queue.pop()
        for Bo in Bsets:
            nb = B & Bo
            if nb and nb not in masks:
                masks.add(nb)
                queue.append(nb)
    # every closed concept (A,B) with B = cap_{o in A} B_o and
    # A = {o : B subset B_o} is a maximal biclique; keep all of them.
    bics = []
    seen = set()
    for B in masks:
        A = 0
        for o, Bo in enumerate(Bsets):
            if (B & ~Bo) == 0:
                A |= 1 << o
        inter = (1 << K) - 1
        for o in range(K):
            if (A >> o) & 1:
                inter &= Bsets[o]
        if A and inter == B and (A, B) not in seen:
            seen.add((A, B))
            bics.append((A, B))
    return bics


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cuts", default="biclique", choices=["none", "biclique"])
    ap.add_argument("--lp-only", action="store_true")
    ap.add_argument("--time-limit", type=float, default=180.0)
    ap.add_argument("--write-witness", action="store_true")
    ap.add_argument("--tag", default="ps_named")
    args = ap.parse_args()
    t0 = time.time()
    with open(HERE / "ps135473_analysis.json") as f:
        a = json.load(f)
    cos = a["cosets"]
    # split isolated (degree 0, fiber 367) from giant component
    isolated = [x for x in cos if x["degree"] == 0 and x["fiber_size"] == 367]
    giant = [x for x in cos if not (x["degree"] == 0 and x["fiber_size"] == 367)]
    is_const = len(isolated) * 367
    cidx = {tuple(x["c"]): i for i, x in enumerate(giant)}
    edges = []
    for x in giant:
        ci = cidx[tuple(x["c"])]
        for nb in x["neighbors"]:
            cj = cidx[tuple(nb)]
            if cj > ci:
                edges.append((ci, cj))
    with open(tm.BASE) as f:
        bd = json.load(f)
    lib = tm.build_library(rich=False)
    K = len(lib)
    masks = [m for _, m in lib]
    labels = [l for l, _ in lib]
    weights = [popcount(m) for m in masks]
    Nm = [closed_neighborhood_mask(m) for m in masks]
    comp = [[(Nm[i] & masks[j]) == 0 for j in range(K)] for i in range(K)]
    print(f"giant={len(giant)} isolated={len(isolated)} edges={len(edges)} K={K} "
          f"weights={dict(sorted(collections.Counter(weights).items()))}", flush=True)
    bics = maximal_bicliques(comp) if args.cuts == "biclique" else None
    if bics is not None:
        print("maximal bicliques per edge:", len(bics), flush=True)
        for Ai, Bi in bics:
            print("  biclique |A|", Ai.bit_count(), "|B|", Bi.bit_count(), flush=True)
    ncos = len(giant)
    nvar = ncos * K
    def var(c, o): return c * K + o
    rows = []; cols = []; data = []; ub = []; row = 0
    for c in range(ncos):
        for o in range(K):
            rows.append(row); cols.append(var(c, o)); data.append(1.0)
        ub.append(1.0); row += 1
    inc = [(i, j) for i in range(K) for j in range(K) if not comp[i][j]]
    for (ci, cj) in edges:
        if bics is None:
            for o, op in inc:
                rows.append(row); cols.append(var(ci, o)); data.append(1.0)
                rows.append(row); cols.append(var(cj, op)); data.append(1.0)
                ub.append(1.0); row += 1
        else:
            for Ai, Bi in bics:
                mm = Ai
                while mm:
                    lsb = mm & -mm
                    o = lsb.bit_length() - 1
                    rows.append(row); cols.append(var(ci, o)); data.append(1.0)
                    mm ^= lsb
                mm = Bi
                while mm:
                    lsb = mm & -mm
                    o = lsb.bit_length() - 1
                    rows.append(row); cols.append(var(cj, o)); data.append(1.0)
                    mm ^= lsb
                ub.append(1.0); row += 1
    A = csc_matrix((np.array(data, dtype=np.float64), (rows, cols)), shape=(row, nvar))
    cvec = np.zeros(nvar)
    for c in range(ncos):
        for o in range(K):
            cvec[var(c, o)] = -float(weights[o])
    print(f"model vars={nvar} rows={row} nnz={len(data)} build={time.time()-t0:.1f}s", flush=True)
    # LP relaxation
    t1 = time.time()
    res_lp = milp(cvec, integrality=np.zeros(nvar), bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
                  constraints=LinearConstraint(A, -np.inf, np.array(ub)),
                  options={"time_limit": 300.0, "disp": False})
    lp_obj = None if res_lp.fun is None else -float(res_lp.fun)
    out = {"tag": args.tag, "cuts": args.cuts, "giant_cosets": ncos,
           "isolated_constant": is_const, "edges": len(edges), "library_size": K,
           "variables": nvar, "constraints": row, "nnz": len(data),
           "lp_status": int(res_lp.status), "lp_message": str(res_lp.message),
           "lp_objective_giant": lp_obj,
           "lp_upper_bound_total": None if lp_obj is None else lp_obj + is_const,
           "lp_seconds": round(time.time() - t1, 2), "seed_total": 134753,
           "weight_hist": {str(k): v for k, v in sorted(collections.Counter(weights).items())}}
    print("LP:", {k: out[k] for k in ["lp_status", "lp_message", "lp_objective_giant", "lp_upper_bound_total", "lp_seconds"]}, flush=True)
    if args.lp_only:
        with open(HERE / f"master_milp_{args.tag}_results.json", "w") as f:
            json.dump(out, f, indent=1)
        return
    t2 = time.time()
    res = milp(cvec, integrality=np.ones(nvar, dtype=np.uint8),
               bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               constraints=LinearConstraint(A, -np.inf, np.array(ub)),
               options={"time_limit": args.time_limit, "disp": False, "mip_rel_gap": 0.0})
    out.update({"mip_status": int(res.status), "mip_message": str(res.message),
                "mip_fun": None if res.fun is None else float(res.fun),
                "mip_seconds": round(time.time() - t2, 2),
                "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
                "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap)})
    print("MIP:", {k: out[k] for k in ["mip_status", "mip_message", "mip_fun", "mip_seconds", "mip_dual_bound", "mip_gap"]}, flush=True)
    if res.x is not None:
        x = res.x
        chosen = []
        total = is_const
        usage = {}
        for ci, xcos in enumerate(giant):
            opts = [o for o in range(K) if x[var(ci, o)] > 0.5]
            assert len(opts) <= 1
            if opts:
                o = opts[0]
                chosen.append((ci, o))
                total += weights[o]
                if masks[o] != 0:
                    usage[labels[o]] = usage.get(labels[o], 0) + 1
        out["incumbent_total"] = int(total)
        out["option_usage"] = usage
        print("incumbent total", total, "usage", usage, flush=True)
        if total > 134753:
            pts = []
            for ci, o in chosen:
                c = tuple(giant[ci]["c"])
                for y in points_from_mask(masks[o]):
                    pts.append(list(c) + list(y))
            with open(tm.BASE) as f:
                bd2 = json.load(f)
            Im = bitmask(bd2["canonical_PS_I5"])
            for xcos in isolated:
                c = tuple(xcos["c"])
                for y in points_from_mask(Im):
                    pts.append(list(c) + list(y))
            assert len(pts) == len(set(map(tuple, pts))) == total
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
            out["candidate_beats_baseline"] = bool(baseline_report(total)["beats_baseline"])
            if args.write_witness:
                wname = f"qd-p3-w07-master-{args.tag}-d10-M{total}.json"
                wit = {"witness_id": f"qd-p3-w07-master-{args.tag}-d10-M{total}",
                       "kind": "discrete_z7", "d": 10, "claimed_M": total,
                       "points": pts, "representation": "outer_master_milp_coset_slices"}
                s = json.dumps(wit, separators=(",", ":")) + "\n"
                with open(HERE / wname, "w") as f:
                    f.write(s)
                out["witness_file"] = wname
                out["witness_sha256"] = hashlib.sha256(s.encode()).hexdigest()
                print("WROTE WITNESS", wname, out["witness_sha256"], flush=True)
    out["total_seconds"] = round(time.time() - t0, 1)
    with open(HERE / f"master_milp_{args.tag}_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", f"master_milp_{args.tag}_results.json", out["total_seconds"], "s")


if __name__ == "__main__":
    main()
