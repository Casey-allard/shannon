#!/usr/bin/env python3
"""Exact outer-layer maximum-weight independent-set / set-packing MILP for
d=10 extensions of the M=134705 Gao seed.

Variables: z_{c,o} in {0,1} for every first-layer coset c in the fixed support
L (738 seed cosets) and every inner slice option o from a finite library O
(independent sets of Z7^5; the empty option is always included).

Constraints:
  (1) sum_o z_{c,o} <= 1                      for every c in L
  (2) z_{c,o} + z_{c',o'} <= 1                for every confusable outer pair
      (c,c') and every inner option pair (o,o') that is NOT cross-independent
      (i.e. N[o] intersect o' != empty).
Objective: maximize sum_{c,o} |o| z_{c,o}.

Any feasible 0/1 solution yields an exact zero-conflict Z7^10 code
{(c, y): y in the selected slice of c}, and conversely a block-constant
assignment on L feasible for the outer problem corresponds to a solution.
HiGHS (scipy.optimize.milp) solves the MILPs.

Library presets (--preset):
  seed5      : empty + the five slice types actually used by the seed
               {B, R, Q, XV, X0|XH}
  named      : empty + all named gadget sets {I,X,B,R,Q,X0,XH,XV,X0|XH,
               X0|XV, XH|XV}
  hole       : named + I\\A for selected subsets A of the 7 private centres
               + maximal transversals of H(A) for the same A

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error outer_milp.py --preset seed5 --time-limit 300
"""
from __future__ import annotations

import argparse
import itertools
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

from outerlib import (
    NVERT, OFFS5, OMASK, bitmask, closed_neighborhood_mask, is_independent_bits,
    points_from_mask, popcount, vidx, baseline_report,
)

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
PRIOR = CAMP.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SEED = CAMP / "seeds" / "d10_M134705.json"


def load_data():
    with open(SEED) as f:
        w = json.load(f)
    pts = [tuple(p) for p in w["points"]]
    slices = defaultdict(set)
    for p in pts:
        slices[p[:5]].add(tuple(p[5:]))
    L = sorted(slices)
    Lidx = {c: i for i, c in enumerate(L)}
    edges = []
    for i, ci in enumerate(L):
        for d in OFFS5:
            cj = tuple((ci[k] + d[k]) % 7 for k in range(5))
            j = Lidx.get(cj)
            if j is not None and j > i:
                edges.append((i, j))
    with open(PRIOR / "runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json") as f:
        g = json.load(f)
    namedbits = {k: bitmask(g[k]) for k in ["I", "X", "R", "Q", "X0", "XH", "XV"]}
    namedbits["B"] = namedbits["I"] & ~namedbits["R"]
    namedbits["X0|XH"] = namedbits["X0"] | namedbits["XH"]
    namedbits["X0|XV"] = namedbits["X0"] | namedbits["XV"]
    namedbits["XH|XV"] = namedbits["XH"] | namedbits["XV"]
    return pts, slices, L, Lidx, edges, g, namedbits


def build_library(preset, g, namedbits):
    """Return list of (label, mask)."""
    lib = [("empty", 0)]
    if preset == "seed5":
        for k in ["B", "R", "Q", "XV", "X0|XH"]:
            lib.append((k, namedbits[k]))
        return lib
    if preset in ("named", "hole"):
        for k in ["I", "X", "B", "R", "Q", "X0", "XH", "XV", "X0|XH", "X0|XV", "XH|XV"]:
            lib.append((k, namedbits[k]))
    if preset == "hole":
        I = namedbits["I"]
        all_centers = [tuple(r) for r, q in g["private_pairs_all"]]
        ALLB = (1 << NVERT) - 1
        # all I\A for A a subset of the 7 private centres
        for k in range(0, 8):
            for comb in itertools.combinations(range(7), k):
                A = bitmask([all_centers[i] for i in comb])
                lib.append((f"Iminus_{comb}", I & ~A))
        # maximal independent transversals of H(A) for selected A
        Rset = {tuple(r) for r in g["R"]}
        R_idx = tuple(i for i, c in enumerate(all_centers) if c in Rset)
        A_list = [R_idx]
        for k in range(5, 8):
            for comb in itertools.combinations(range(7), k):
                if set(R_idx) <= set(comb):
                    A_list.append(comb)
        seen = set()
        for comb in A_list:
            if comb in seen:
                continue
            seen.add(comb)
            A = bitmask([all_centers[i] for i in comb])
            base = I & ~A
            H = ALLB & ~closed_neighborhood_mask(base)
            verts = [i for i in range(NVERT) if (H >> i) & 1]
            n = len(verts)
            idxmap = {v: i for i, v in enumerate(verts)}
            adj = [0] * n
            for i, v in enumerate(verts):
                m = OMASK[v] & H
                a = 0
                while m:
                    lsb = m & -m
                    a |= 1 << idxmap[lsb.bit_length() - 1]
                    m ^= lsb
                adj[i] = a
            best = 0
            max_ind = []
            for mi in range(1 << n):
                pc = mi.bit_count()
                if pc < best:
                    continue
                ok = True
                mm = mi
                while mm:
                    lsb = mm & -mm
                    i = lsb.bit_length() - 1
                    if adj[i] & mi:
                        ok = False
                        break
                    mm ^= lsb
                if ok:
                    if pc > best:
                        best = pc
                        max_ind = []
                    if pc == best:
                        max_ind.append(mi)
            for mi in max_ind:
                pts = [verts[i] for i in range(n) if (mi >> i) & 1]
                m = 0
                for p in pts:
                    m |= 1 << p
                lib.append((f"trans_{comb}_{tuple(pts)}", m))
    # dedupe by mask, keep first label
    out = []
    seen = set()
    for label, m in lib:
        if m in seen:
            continue
        seen.add(m)
        assert m == 0 or is_independent_bits(m), label
        out.append((label, m))
    return out


def solve_model(args):
    t0 = time.time()
    pts_seed, slices, L, Lidx, edges, g, namedbits = load_data()
    lib = build_library(args.preset, g, namedbits)
    K = len(lib)
    masks = [m for _, m in lib]
    labels = [lab for lab, _ in lib]
    weights = [popcount(m) for m in masks]
    Nm = [closed_neighborhood_mask(m) for m in masks]
    comp = [[((Nm[i] & masks[j]) == 0) for j in range(K)] for i in range(K)]
    incompat_pairs = [(i, j) for i in range(K) for j in range(K) if not comp[i][j]]
    print(f"preset={args.preset} L={len(L)} edges={len(edges)} library={K} "
          f"incompat_pairs={len(incompat_pairs)}", flush=True)

    # variables: z[(c_index, o)]
    ncos = len(L)
    nvar = ncos * K
    def var(c, o):
        return c * K + o

    rows = []
    cols = []
    data = []
    ub = []
    row = 0
    # constraint (1): at most one option per coset
    for c in range(ncos):
        for o in range(K):
            rows.append(row); cols.append(var(c, o)); data.append(1.0)
        ub.append(1.0)
        row += 1
    # constraint (2): conflict constraints for every outer edge and incompatible pair
    for (ci, cj) in edges:
        for (o, op) in incompat_pairs:
            rows.append(row); cols.append(var(ci, o)); data.append(1.0)
            rows.append(row); cols.append(var(cj, op)); data.append(1.0)
            ub.append(1.0)
            row += 1
    A = csc_matrix((np.array(data, dtype=np.float64), (rows, cols)), shape=(row, nvar))
    cvec = np.zeros(nvar, dtype=np.float64)
    for ci in range(ncos):
        for o in range(K):
            cvec[var(ci, o)] = -float(weights[o])
    integrality = np.ones(nvar, dtype=np.uint8)
    bounds = Bounds(np.zeros(nvar), np.ones(nvar))

    print(f"MILP built in {time.time()-t0:.1f}s: vars={nvar} rows={row} "
          f"nnz={len(data)}", flush=True)
    t1 = time.time()
    res = milp(
        cvec, integrality=integrality, bounds=bounds,
        constraints=LinearConstraint(A, -np.inf, np.array(ub)),
        options={"time_limit": args.time_limit, "disp": args.disp,
                 "mip_rel_gap": 0.0, "presolve": True},
    )
    sol_time = time.time() - t1
    print(f"HiGHS status={res.status} message={res.message} fun={res.fun} "
          f"time={sol_time:.1f}s", flush=True)
    out = {
        "preset": args.preset,
        "time_limit": args.time_limit,
        "n_cosets": ncos,
        "outer_edges": len(edges),
        "library_size": K,
        "variables": nvar,
        "constraints": row,
        "nnz": len(data),
        "solve_seconds": round(sol_time, 2),
        "status_code": int(res.status),
        "message": str(res.message),
        "fun": None if res.fun is None else float(res.fun),
        "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "mip_node_count": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
        "library_labels": labels,
        "library_weights": weights,
        "seed_total": 134705,
        "baseline_d10": baseline_report(134705),
    }
    best = None
    if res.x is not None:
        x = res.x
        chosen = []
        total = 0
        for ci in range(ncos):
            opts = [o for o in range(K) if x[var(ci, o)] > 0.5]
            if len(opts) > 1:
                raise RuntimeError(f"coset {ci} has multiple options {opts}")
            if opts:
                o = opts[0]
                chosen.append((ci, o))
                total += weights[o]
        out["incumbent_total"] = int(total)
        out["incumbent_selected_nonempty"] = len([1 for ci, o in chosen if masks[o] != 0])
        out["option_usage"] = {}
        for ci, o in chosen:
            if masks[o] != 0:
                out["option_usage"][labels[o]] = out["option_usage"].get(labels[o], 0) + 1
        print("incumbent total", total, "nonempty cosets", out["incumbent_selected_nonempty"],
              "usage", out["option_usage"], flush=True)
        if total > 134705:
            # materialize
            cand_pts = []
            for ci, o in chosen:
                c = L[ci]
                for y in points_from_mask(masks[o]):
                    cand_pts.append(list(c) + list(y))
            out["candidate_M"] = len(cand_pts)
            out["candidate_unique"] = len(set(map(tuple, cand_pts)))
            # exact slice verification
            new_slices = defaultdict(set)
            for p in cand_pts:
                new_slices[tuple(p[:5])].add(tuple(p[5:]))
            for cc, S in new_slices.items():
                sb = bitmask(S)
                assert is_independent_bits(sb), cc
            NL = sorted(new_slices)
            for i in range(len(NL)):
                ci = NL[i]
                nb = closed_neighborhood_mask(bitmask(new_slices[ci]))
                for d in OFFS5:
                    cj = tuple((ci[k] + d[k]) % 7 for k in range(5))
                    if cj in new_slices and cj > ci:
                        assert (nb & bitmask(new_slices[cj])) == 0, (ci, cj)
            out["materialized_exact_slice_check"] = True
            out["candidate_beats_baseline"] = bool(baseline_report(total)["beats_baseline"])
            if args.write_witness:
                wname = f"qd-p3-w07-outer-milp-{args.preset}-d10-M{total}.json"
                wit = {
                    "witness_id": f"qd-p3-w07-outer-milp-{args.preset}-d10-M{total}",
                    "kind": "discrete_z7",
                    "d": 10,
                    "claimed_M": total,
                    "points": cand_pts,
                    "representation": "outer_layer_milp_coset_slices",
                    "source": {
                        "agent": "qd-p3-w07",
                        "preset": args.preset,
                        "seed": "seeds/d10_M134705.json",
                        "method": "exact set-packing MILP over (coset, inner-slice option)",
                    },
                }
                with open(HERE / wname, "w") as f:
                    json.dump(wit, f, separators=(",", ":"))
                    f.write("\n")
                out["witness_file"] = wname
                out["witness_sha256"] = __import__("hashlib").sha256(
                    (json.dumps(wit, separators=(",", ":")) + "\n").encode()
                ).hexdigest()
                print("WROTE WITNESS", wname, out["witness_sha256"], flush=True)
        else:
            out["materialized_exact_slice_check"] = None
    out["total_seconds"] = round(time.time() - t0, 2)
    outfile = HERE / f"outer_milp_{args.preset}_results.json"
    with open(outfile, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", outfile.name, out["total_seconds"], "s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preset", default="seed5",
                    choices=["seed5", "named", "hole"])
    ap.add_argument("--time-limit", type=float, default=300.0)
    ap.add_argument("--disp", action="store_true")
    ap.add_argument("--write-witness", action="store_true")
    args = ap.parse_args()
    solve_model(args)


if __name__ == "__main__":
    main()
