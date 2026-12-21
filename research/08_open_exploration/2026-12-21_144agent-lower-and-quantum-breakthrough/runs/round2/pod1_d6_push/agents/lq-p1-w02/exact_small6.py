"""Exact single-cover-set LNS on a d=6 witness, restricted to cover sets of
size <= max_c.  For every R=cover(v) we build F_R = {u : cover(u) subset R}
by submask enumeration and solve MIS(F_R) exactly with bitset B&B.

If MIS(F_R) > |R| for some R, assemble the improved state (S - R + MIS) and
write it as a candidate witness JSON; it is then checked by verify_witness.py
and the shared Pod-6 verifier.
"""
import argparse
import json
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d6lib as L


def build_state(pts):
    ids = sorted(L.encode(tuple(int(x) for x in p)) for p in pts)
    dt, _ = L.get_dt()
    covers = L.build_covers(ids)
    by_cover = {}
    cw = covers
    for v in range(L.N):
        row = cw[v]
        key = 0
        for w in range(cw.shape[1]):
            key |= int(row[w]) << (64 * w)
        lst = by_cover.get(key)
        if lst is None:
            by_cover[key] = [v]
        else:
            lst.append(v)
    return ids, covers, by_cover


def freed_vertices(by_cover, Rint):
    F = []
    sub = Rint
    while sub:
        lst = by_cover.get(sub)
        if lst is not None:
            F.extend(lst)
        sub = (sub - 1) & Rint
    return F


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True)
    ap.add_argument("--max-c", type=int, default=4)
    ap.add_argument("--min-c", type=int, default=1)
    ap.add_argument("--out-prefix", required=True, help="path prefix for improved witness")
    ap.add_argument("--result", required=True)
    ap.add_argument("--node-budget", type=int, default=500000)
    ap.add_argument("--alg-id", default="exact-small-cover-set-LNS")
    args = ap.parse_args()

    t0 = time.time()
    pts, obj, sha = L.load_witness_points(args.witness)
    pts = [tuple(int(x) for x in p) for p in pts]
    M = len(pts)
    ids, covers, by_cover = build_state(pts)
    print(f"state M={M} sha={sha} distinct_cover_sets={len(by_cover)} elapsed={time.time()-t0:.1f}s", flush=True)

    dist = {}
    aborted = 0
    improvements = []
    n_solved = 0
    total_candidates = 0
    for Rint, vs in by_cover.items():
        c = Rint.bit_count()
        if c < args.min_c or c > args.max_c:
            continue
        total_candidates += 1
        F = freed_vertices(by_cover, Rint)
        if len(F) <= c:
            dist.setdefault(c, Counter())[0] += 1
            continue
        loc, conflict = L.freed_structure(F)
        size, choice_mask, nodes, ab = L.max_indep(conflict, len(F), node_limit=args.node_budget)
        n_solved += 1
        if ab:
            aborted += 1
        dist.setdefault(c, Counter())[size - c] += 1
        if size > c:
            choice = [F[i] for i in range(len(F)) if choice_mask >> i & 1]
            Rmembers = [ids[i] for i in range(M) if Rint >> i & 1]
            new_ids = sorted(set(ids) - set(Rmembers) + set(choice))
            improvements.append({"c": c, "size": size, "delta": size - c, "R_local": [i for i in range(M) if Rint >> i & 1], "removed_ids": Rmembers, "choice_ids": choice, "new_M": len(new_ids), "new_ids": new_ids})
        if total_candidates % 2000 == 0:
            print(f"  progress candidates={total_candidates} solved={n_solved} improvements={len(improvements)} elapsed={time.time()-t0:.1f}s", flush=True)
    print(f"done: candidates={total_candidates} solved={n_solved} aborted={aborted} improvements={len(improvements)}", flush=True)
    for c in sorted(dist):
        print(f"  c={c}: MIS-|R| distribution {dict(sorted(dist[c].items()))}", flush=True)

    res = {
        "witness_in": os.path.abspath(args.witness),
        "witness_in_sha256": sha,
        "M_in": M,
        "max_c": args.max_c,
        "min_c": args.min_c,
        "candidates": total_candidates,
        "solved_nontrivial": n_solved,
        "aborted": aborted,
        "node_budget": args.node_budget,
        "MIS_minus_c_by_c": {str(c): {str(k): int(v) for k, v in sorted(dist[c].items())} for c in sorted(dist)},
        "improvements_found": len(improvements),
        "best_delta": max((im["delta"] for im in improvements), default=0),
        "elapsed_sec": time.time() - t0,
    }
    if improvements:
        best = max(improvements, key=lambda im: (im["new_M"], -im["c"]))
        res["best_improvement"] = {k: best[k] for k in ("c", "size", "delta", "new_M", "removed_ids", "choice_ids")}
        res["all_improvements_summary"] = [{"c": im["c"], "size": im["size"], "delta": im["delta"], "new_M": im["new_M"]} for im in improvements[:50]]
        new_pts = [L.decode(v) for v in best["new_ids"]]
        outpath = args.out_prefix + f"_M{len(new_pts)}.json"
        L.save_witness(outpath, new_pts, f"lq-p1-w02-d6-M{len(new_pts)}-{args.alg_id}", f"{args.alg_id} from {os.path.basename(args.witness)} (M={M})",
                       f"Destroy cover set R of size {best['c']}, exact MIS(F_R) size {best['size']}; delta +{best['delta']}. Candidate to be checked by two-method verifier.")
        res["candidate_witness"] = os.path.abspath(outpath)
        print(f"IMPROVEMENT! new M={len(new_pts)} saved {outpath}", flush=True)
    with open(args.result, "w") as f:
        json.dump(res, f, indent=1)
    print(f"elapsed {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
