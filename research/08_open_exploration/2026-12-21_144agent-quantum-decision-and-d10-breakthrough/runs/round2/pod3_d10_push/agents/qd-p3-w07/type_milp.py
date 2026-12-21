#!/usr/bin/env python3
"""Type-uniform outer-layer set-packing MILP on the canonical-PS M=134753
support (8 non-isolated outer slice types + 32 isolated full-I cosets).

Variables y_{t,o} choose one inner slice option o for type group t.
Conflicts: for each pair of adjacent outer types (t,t') and incompatible
inner options (o,o'), y_{t,o}+y_{t',o'} <= 1.
Objective: sum_t |type_t| * |o| y_{t,o}.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

from outerlib import (
    NVERT, OFFS5, OMASK, bitmask, closed_neighborhood_mask, is_independent_bits,
    popcount, points_from_mask, baseline_report,
)

HERE = Path(__file__).resolve().parent
CAMP = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
WIT = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
BASE = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/input_w09_base_data.json"


def load_groups():
    with open(HERE / "ps135473_analysis.json") as f:
        a = json.load(f)
    cos = a["cosets"]
    by_slice = collections.defaultdict(list)
    for x in cos:
        key = tuple(sorted(map(tuple, x["slice"])))
        by_slice[key].append(x)
    groups = []
    for key, xs in by_slice.items():
        if xs[0]["fiber_size"] == 367 and all(x["degree"] == 0 for x in xs):
            continue  # isolated handled as constant
        groups.append({"slice": key, "cosets": xs, "mask": bitmask(key)})
    # sort by size desc then key for determinism
    groups.sort(key=lambda g: (-len(g["cosets"]), g["slice"]))
    for gi, g in enumerate(groups):
        g["id"] = gi
        g["name"] = f"G{gi}_slice{len(g['slice'])}_n{len(g['cosets'])}"
    c_to_group = {}
    for g in groups:
        for x in g["cosets"]:
            c_to_group[tuple(x["c"])] = g["id"]
    # type-level adjacency (existence/count)
    ecount = collections.Counter()
    for g in groups:
        for x in g["cosets"]:
            c = tuple(x["c"])
            for nb in x["neighbors"]:
                nb = tuple(nb)
                gi, gj = c_to_group[c], c_to_group[nb]
                if gi < gj:
                    ecount[(gi, gj)] += 1
    isolated = [x for x in cos if x["fiber_size"] == 367 and x["degree"] == 0]
    return groups, ecount, isolated, c_to_group


def build_library(rich=False):
    with open(BASE) as f:
        bd = json.load(f)
    raw = {k: bitmask(bd[k]) for k in ["canonical_PS_I5", "B5", "R5_centers", "PH5", "PV5", "X05", "XH5", "XV5", "X5"]}
    pairs = [(tuple(p["center"]), tuple(p["private_neighbor"])) for p in bd["private_pairs"]]
    raw["Q"] = bitmask([q for r, q in pairs])
    lib = [("empty", 0)]
    names = ["I", "B", "R", "PH", "PV", "Q", "X", "X0", "XH", "XV"]
    aliases = {"I": "canonical_PS_I5", "B": "B5", "R": "R5_centers", "PH": "PH5",
               "PV": "PV5", "X": "X5", "X0": "X05", "XH": "XH5", "XV": "XV5"}
    bits = {n: raw[aliases[n]] for n in names if n in aliases}
    bits["Q"] = raw["Q"]
    for n in names:
        if is_independent_bits(bits[n]):
            lib.append((n, bits[n]))
    for n1, n2 in itertools.combinations(names, 2):
        m = bits[n1] | bits[n2]
        if is_independent_bits(m):
            lib.append((f"{n1}|{n2}", m))
    if rich:
        I = bits["I"]
        centers = [r for r, q in pairs]
        ALL = (1 << NVERT) - 1
        # all I\A for A subset of the 8 private centres
        for k in range(0, 9):
            for comb in itertools.combinations(range(8), k):
                A = bitmask([centers[i] for i in comb])
                lib.append((f"Iminus_{comb}", I & ~A))
        # maximal transversals of H(A) for A=R and size-5..8 supersets of R
        for k in range(8, 9):
            for comb in itertools.combinations(range(8), k):
                A = bitmask([centers[i] for i in comb])
                base = I & ~A
                H = ALL & ~closed_neighborhood_mask(base)
                verts = [i for i in range(NVERT) if (H >> i) & 1]
                n = len(verts)
                idxm = {v: i for i, v in enumerate(verts)}
                adj = [0] * n
                for i, v in enumerate(verts):
                    m = OMASK[v] & H
                    a = 0
                    while m:
                        lsb = m & -m
                        a |= 1 << idxm[lsb.bit_length() - 1]
                        m ^= lsb
                    adj[i] = a
                best = 0
                maxind = []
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
                            maxind = []
                        if pc == best:
                            maxind.append(mi)
                for mi in maxind:
                    pts = [verts[i] for i in range(n) if (mi >> i) & 1]
                    mm = 0
                    for p in pts:
                        mm |= 1 << p
                    lib.append((f"Htrans_{comb}_{tuple(pts)}", mm))
    # dedupe by mask
    out = []
    seen = set()
    for lab, m in lib:
        if m in seen:
            continue
        seen.add(m)
        if m != 0:
            assert is_independent_bits(m), lab
        out.append((lab, m))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rich", action="store_true")
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--write-witness", action="store_true")
    ap.add_argument("--tag", default="named")
    args = ap.parse_args()
    t0 = time.time()
    groups, ecount, isolated, c_to_group = load_groups()
    lib = build_library(args.rich)
    K = len(lib)
    masks = [m for _, m in lib]
    labels = [l for l, _ in lib]
    weights = [popcount(m) for m in masks]
    Nm = [closed_neighborhood_mask(m) for m in masks]
    comp = [[(Nm[i] & masks[j]) == 0 for j in range(K)] for i in range(K)]
    print("groups:", [(g["name"], len(g["cosets"])) for g in groups])
    print("type edges:", sorted(ecount.items()), "K", K, "library weights",
          collections.Counter(weights), flush=True)
    G = len(groups)
    nvar = G * K
    def var(t, o): return t * K + o
    rows = []; cols = []; data = []; ub = []; row = 0
    # exactly one option per type
    for t in range(G):
        for o in range(K):
            rows.append(row); cols.append(var(t, o)); data.append(1.0)
        ub.append(1.0); row += 1
    inc = [(i, j) for i in range(K) for j in range(K) if not comp[i][j]]
    for (ti, tj) in ecount:
        for o, op in inc:
            rows.append(row); cols.append(var(ti, o)); data.append(1.0)
            rows.append(row); cols.append(var(tj, op)); data.append(1.0)
            ub.append(1.0); row += 1
    A = csc_matrix((np.array(data), (rows, cols)), shape=(row, nvar))
    cvec = np.zeros(nvar)
    for t, g in enumerate(groups):
        for o in range(K):
            cvec[var(t, o)] = -float(len(g["cosets"]) * weights[o])
    print(f"type MILP vars={nvar} rows={row} nnz={len(data)}", flush=True)
    t1 = time.time()
    res = milp(cvec, integrality=np.ones(nvar, dtype=np.uint8),
               bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               constraints=LinearConstraint(A, -np.inf, np.array(ub)),
               options={"time_limit": args.time_limit, "disp": False, "mip_rel_gap": 0.0})
    print("status", res.status, res.message, "fun", res.fun, "time", time.time() - t1, flush=True)
    out = {"tag": args.tag, "groups": [{"name": g["name"], "n": len(g["cosets"])} for g in groups],
           "type_edges": {str(k): v for k, v in sorted(ecount.items())},
           "library_size": K, "variables": nvar, "constraints": row,
           "status": int(res.status), "message": str(res.message),
           "fun": None if res.fun is None else float(res.fun),
           "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
           "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
           "seed_total": 134753, "isolated_constant": len(isolated) * 367,
           "seconds": round(time.time() - t1, 2)}
    if res.x is not None:
        x = res.x
        chosen = []
        total = len(isolated) * 367
        for t, g in enumerate(groups):
            opts = [o for o in range(K) if x[var(t, o)] > 0.5]
            assert len(opts) == 1, (t, opts)
            o = opts[0]
            chosen.append(o)
            total += len(g["cosets"]) * weights[o]
        out["incumbent_total"] = int(total)
        out["type_choices"] = {groups[t]["name"]: {"option": labels[chosen[t]],
                                                   "weight": weights[chosen[t]],
                                                   "group_size": len(groups[t]["cosets"])}
                               for t in range(G)}
        print("incumbent total", total, "choices", out["type_choices"], flush=True)
        if total > 134753:
            # materialize all cosets (isolated get I=367)
            pts = []
            # build group coset lists
            with open(HERE / "ps135473_analysis.json") as f:
                a = json.load(f)
            # map each coset to group option
            c_opt = {}
            for g in groups:
                for xcos in g["cosets"]:
                    c_opt[tuple(xcos["c"])] = masks[chosen[g["id"]]]
            # isolated: use canonical I
            with open(BASE) as f:
                bd = json.load(f)
            Im = bitmask(bd["canonical_PS_I5"])
            for xcos in a["cosets"]:
                c = tuple(xcos["c"])
                m = Im if c not in c_opt else c_opt[c]
                for y in points_from_mask(m):
                    pts.append(list(c) + list(y))
            assert len(pts) == total and len(set(map(tuple, pts))) == total
            # exact slice checks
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
                wname = f"qd-p3-w07-type-milp-d10-M{total}.json"
                wit = {"witness_id": f"qd-p3-w07-type-milp-d10-M{total}",
                       "kind": "discrete_z7", "d": 10, "claimed_M": total,
                       "points": pts, "representation": "outer_type_uniform_milp_coset_slices"}
                s = json.dumps(wit, separators=(",", ":")) + "\n"
                with open(HERE / wname, "w") as f:
                    f.write(s)
                out["witness_file"] = wname
                out["witness_sha256"] = hashlib.sha256(s.encode()).hexdigest()
                print("WROTE WITNESS", wname, out["witness_sha256"], flush=True)
    with open(HERE / f"type_milp_{args.tag}_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "groups"}, indent=1)[:3000])
    print("wrote", f"type_milp_{args.tag}_results.json", "total", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
