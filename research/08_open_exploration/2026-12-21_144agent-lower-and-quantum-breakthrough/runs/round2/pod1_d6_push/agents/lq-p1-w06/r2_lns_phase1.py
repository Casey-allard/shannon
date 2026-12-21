#!/usr/bin/env python3
"""Round-2 exact single-coverer-hyperedge LNS destroy scan, r=1..RMAX, from M=1120.

For every non-seed point x with Phi(x)=r, R=C(x) is the set of seed points
covering x.  V_R = {z : C(z) subseteq R} is computed exactly (submask lookup in
by_mask; all indices are flat Z_7^6 indices, never seed-array indices).  The
maximum independent subset of V_R is found by exact bitset max-clique
branch-and-bound in the compatibility graph.  If its size is >= r+1 an
improved 0-conflict set is built, saved as witness_d6_M*.json and verified.

Usage: r2_lns_phase1.py [rmax] [start_json]
Writes output_lns_phase1_r1to<rmax>.json / .txt.
"""
import json
import os
import sys
import time

import numpy as np

import r2_common as C
import verify_witness as V
import r2_witness_io as WIO

HERE = os.path.dirname(os.path.abspath(__file__))


def subsets_masks(Rmask):
    subs = []
    s = Rmask
    while s:
        subs.append(s)
        s = (s - 1) & Rmask
    return subs


def candidate_V(st, Rmask):
    parts = []
    bm = st["by_mask"]
    for s in subsets_masks(Rmask):
        lst = bm.get(s)
        if lst:
            parts.extend(lst)
    Ridx = []
    m = Rmask
    while m:
        b = m & -m
        p = b.bit_length() - 1
        Ridx.append(int(st["seed_flat"][p]))
        m ^= b
    return Ridx, parts


def conflict_matrix(coords, idx):
    c = coords[np.array(idx, dtype=np.int64)]
    diff = (c[:, None, :] - c[None, :, :]) % 7
    return np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)


def max_clique_bitset(adj, target, initial=None):
    n = len(adj)
    best = list(initial) if initial else []
    if target is not None and len(best) >= target:
        return best
    if not best:
        cand = (1 << n) - 1
        while cand:
            v = (cand & -cand).bit_length() - 1
            best.append(v)
            cand &= adj[v]
    found_target = [False]
    sys.setrecursionlimit(10000)

    def color_sort(P):
        order = []
        bounds = []
        color = 0
        while P:
            color += 1
            Q = P
            while Q:
                b = Q & -Q
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(color)
                P &= ~b
                Q &= ~b
                Q &= ~adj[v]
        return order, bounds

    def expand(R, P):
        nonlocal best
        if found_target[0]:
            return
        if not P:
            if len(R) > len(best):
                best = R[:]
            return
        order, bounds = color_sort(P)
        for ii in range(len(order) - 1, -1, -1):
            if found_target[0]:
                return
            if len(R) + bounds[ii] <= len(best):
                return
            v = order[ii]
            if not ((P >> v) & 1):
                continue
            R.append(v)
            P2 = P & adj[v]
            if not P2:
                if len(R) > len(best):
                    best = R[:]
                R.pop()
            else:
                expand(R, P2)
                R.pop()
            P &= ~(1 << v)
            if target is not None and len(best) >= target:
                found_target[0] = True
                return

    expand([], (1 << n) - 1)
    return best


def solve_V_R(st, Rmask, r):
    Ridx, extras = candidate_V(st, Rmask)
    idx = sorted(set(Ridx) | set(int(e) for e in extras))
    k = len(idx)
    if k <= r:
        return None, k, idx, Ridx
    conf = conflict_matrix(st["coords"], idx)
    adj = []
    for i in range(k):
        row = ~conf[i]
        row[i] = False
        bits = 0
        for j in np.flatnonzero(row).tolist():
            bits |= 1 << int(j)
        adj.append(bits)
    pos = {v: i for i, v in enumerate(idx)}
    init = [pos[p] for p in Ridx]
    best = max_clique_bitset(adj, target=r + 1, initial=init)
    return best, k, idx, Ridx


def main():
    rmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    start_json = sys.argv[2] if len(sys.argv) > 2 else C.START_JSON
    t0 = time.time()
    pts, w = C.load_points_json(start_json)
    st = C.build(pts)
    M = st["M"]
    phi = st["phi"]
    cov = st["cov_mask"]
    seed_set = st["seed_set"]
    print("start M=%d rmax=%d start_json=%s" % (M, rmax, start_json), flush=True)

    # r=1 diagnostics: T_p histogram
    tsize = [0] * M
    for x in np.flatnonzero(phi == 1).tolist():
        if x not in seed_set:
            m = cov[x]
            p = m.bit_length() - 1
            tsize[p] += 1
    hist_T = {}
    for v in tsize:
        hist_T[str(v)] = hist_T.get(str(v), 0) + 1
    print("T_p size histogram over all M coverers:", hist_T, flush=True)
    print("non-seed Phi=1 points:", sum(tsize), "coverers with T_p nonempty:", sum(1 for v in tsize if v), flush=True)

    summary = {"M_start": M, "rmax": rmax, "Tp_size_histogram": hist_T,
               "non_seed_phi1": int(sum(tsize)), "by_r": {}, "improvements": []}
    for r in range(1, rmax + 1):
        t1 = time.time()
        masks = set()
        for x in np.flatnonzero(phi == r).tolist():
            if x not in seed_set:
                masks.add(cov[x])
        tested = 0
        max_k = 0
        best_gain = 0
        improved = None
        for Rmask in masks:
            tested += 1
            best, k, idx, Ridx = solve_V_R(st, Rmask, r)
            max_k = max(max_k, k)
            if best is not None:
                gain = len(best) - r
                if gain > best_gain:
                    best_gain = gain
                if gain >= 1:
                    improved = (Rmask, best, idx, Ridx, k)
                    break
        print("r=%d: unique masks=%d tested=%d max|V_R|=%d best_gain=%d time=%.2fs"
              % (r, len(masks), tested, max_k, best_gain, time.time() - t1), flush=True)
        summary["by_r"][str(r)] = {"unique_coverer_masks": len(masks), "tested": tested,
                                   "max_VR_size": max_k, "best_gain": best_gain,
                                   "time_s": time.time() - t1}
        if improved is not None:
            Rmask, best, idx, Ridx, k = improved
            Rbits = C.mask_bits(Rmask)
            remove_flat = set(int(st["seed_flat"][p]) for p in Rbits)
            new_pts = [tuple(int(c) for c in q) for i, q in enumerate(pts)
                       if int(st["seed_flat"][i]) not in remove_flat]
            for v in best:
                new_pts.append(tuple(C.decode_flat(int(idx[v]))))
            assert len(new_pts) == M - r + len(best)
            path, sha = WIO.write_witness(
                new_pts,
                method="exact single-coverer-hyperedge LNS destroy r=%d + bitset exact MIS on V_R (seed M=%d)" % (r, M),
                extra_notes="Removed %d seed points, added %d points from V_R (size %d)." % (r, len(best), k),
            )
            fin = WIO.finalize_witness(path)
            print("IMPROVEMENT r=%d new_M=%d path=%s sha256=%s own_ok=%s shared_ok=%s"
                  % (r, len(new_pts), path, sha, fin["own_verifier_ok"], fin["shared_verifier_ok"]), flush=True)
            summary["improvements"].append({"r": r, "new_M": len(new_pts), "witness": path,
                                            "sha256": sha, "finalize": fin})
            with open(os.path.join(HERE, "improvement_lns_phase1.json"), "w") as f:
                json.dump(summary["improvements"], f, indent=2)
            break
    out = os.path.join(HERE, "output_lns_phase1_r1to%d.json" % rmax)
    with open(out, "w") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
    print("wrote", out, "total %.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
