#!/usr/bin/env python3
"""Exact local-search (LNS) phase 1 on d=6 seed M=1118.

For every 'coverer hyperedge' R = C(x) of a non-seed point x (i.e. the set of
seed points at cyclic L-infinity distance <=1 from x), remove R from the seed
and compute exactly the candidate set

    V_R = { z in Z_7^6 : C(z) subseteq R } = R union {non-seed z : C(z) subseteq R}

where C(z) = { y in I : z in y + {-1,0,1}^6 }.  Any independent subset of V_R
can replace R while staying compatible with I \\ R.  We compute the exact
maximum independent subset of V_R (maximum clique in the compatibility graph)
with a bitset branch-and-bound; if its size >= |R|+1 we have a strictly larger
0-conflict set.

Phase 1 tests R = C(x) for all non-seed x with Phi(x) <= RMAX (all distinct
coverer masks).  Deterministic.  Writes output_lns_phase1.json and, if an
improvement is found, witness_d6_M*.json.
"""
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
N = 7 ** D
SEED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d6_M1118.txt"))
OUT = os.path.join(HERE, "output_lns_phase1.json")
RMAX = 8
POW7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def build(pts=None):
    if pts is None:
        pts = load_seed(SEED)
    M = len(pts)
    pts_arr = np.array(pts, dtype=np.int64)
    seed_flat = (pts_arr @ POW7).astype(np.int64)
    coords = np.moveaxis(np.indices((7,) * D, dtype=np.int8), 0, -1).reshape(N, D).astype(np.int64)
    vals = np.array([6, 0, 1], dtype=np.int64)
    meshes = np.meshgrid(*([vals] * D), indexing="ij")
    offs = np.stack([m.ravel() for m in meshes], axis=1)
    x_all = (((pts_arr[:, None, :] + offs[None, :, :]) % 7) @ POW7).reshape(-1).astype(np.int32)
    y_all = np.repeat(np.arange(M, dtype=np.int32), offs.shape[0])
    order = np.argsort(x_all, kind="stable")
    xs = x_all[order]
    ys = y_all[order]
    phi = np.bincount(xs, minlength=N).astype(np.int64)
    csr = np.zeros(N + 1, dtype=np.int64)
    np.cumsum(phi, out=csr[1:])
    # coverer bitmask for every grid point
    cov_mask = [0] * N
    for x in range(N):
        m = 0
        for y in ys[csr[x]:csr[x + 1]]:
            m |= 1 << int(y)
        cov_mask[x] = m
    seed_set = set(int(v) for v in seed_flat)
    # dict mask -> nonseed points
    by_mask = defaultdict(list)
    for x in range(N):
        if x not in seed_set:
            by_mask[cov_mask[x]].append(x)

    # per-seed incidence: x_by_y[p] = flat indices covered by seed point p
    vals2 = np.array([6, 0, 1], dtype=np.int64)
    meshes2 = np.meshgrid(*([vals2] * D), indexing="ij")
    offs2 = np.stack([m.ravel() for m in meshes2], axis=1)
    x_by_y = (((pts_arr[:, None, :] + offs2[None, :, :]) % 7) @ POW7).astype(np.int32)
    return {
        "pts": pts, "M": M, "pts_arr": pts_arr, "seed_flat": seed_flat,
        "coords": coords, "phi": phi, "cov_mask": cov_mask, "by_mask": by_mask,
        "seed_set": seed_set, "x_by_y": x_by_y,
    }


def subsets_masks(Rmask):
    """All nonempty submasks of Rmask."""
    subs = []
    s = Rmask
    while s:
        subs.append(s)
        s = (s - 1) & Rmask
    return subs


def candidate_V(st, Rmask):
    parts = []
    for s in subsets_masks(Rmask):
        parts.extend(st["by_mask"].get(s, ()))
    # R seed points themselves are in by_mask[mask of singleton]? seed points are excluded
    # from by_mask, so add them explicitly.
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
    conf = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    return conf


def max_clique_bitset(adj, target, initial=None):
    """Exact maximum clique in graph given by adj bitmasks (list of Python ints).
    Returns list of vertices of a maximum clique.  Stops early only if a clique
    of size >= target is found when target is not None? We return best found;
    to prove >=target we can set target and stop after finding target."""
    n = len(adj)
    best = list(initial) if initial else []
    if target is not None and len(best) >= target:
        return best
    # initial quick greedy clique to seed lower bound
    # (use initial R if provided, else greedy over vertices)
    if not best:
        cand = (1 << n) - 1
        while cand:
            v = (cand & -cand).bit_length() - 1
            best.append(v)
            cand &= adj[v]
    found_target = [False]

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

    sys.setrecursionlimit(10000)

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


def solve_V_R(st, Rmask, r, want_witness=False):
    Ridx, extras = candidate_V(st, Rmask)
    idx = sorted(set(Ridx) | set(int(e) for e in extras))
    k = len(idx)
    if k <= r:
        return None, k
    conf = conflict_matrix(st["coords"], idx)
    # compatibility adjacency bitmasks
    adj = []
    for i in range(k):
        bits = 0
        row = ~conf[i]
        row[i] = False
        for j in np.flatnonzero(row):
            bits |= 1 << int(j)
        adj.append(bits)
    # initial clique = positions of R in idx
    pos = {v: i for i, v in enumerate(idx)}
    init = [pos[p] for p in Ridx]
    best = max_clique_bitset(adj, target=r + 1, initial=init)
    return best, k


def main():
    t0 = time.time()
    st = build()
    print("built structures in %.2fs; M=%d" % (time.time() - t0, st["M"]))
    pts = st["pts"]
    phi = st["phi"]
    cov = st["cov_mask"]
    seed_set = st["seed_set"]
    summary = {"M_seed": st["M"], "RMAX": RMAX, "by_r": {}, "improvements": []}
    for r in range(1, RMAX + 1):
        t1 = time.time()
        # unique coverer masks of nonseed points with phi==r
        masks = set()
        for x in np.flatnonzero(phi == r).tolist():
            if x not in seed_set:
                masks.add(cov[x])
        tested = 0
        improved = []
        max_k = 0
        best_extra = -10
        for Rmask in masks:
            tested += 1
            best, k = solve_V_R(st, Rmask, r)
            max_k = max(max_k, k)
            if best is not None:
                gain = len(best) - r
                if gain > best_extra:
                    best_extra = gain
                if gain >= 1:
                    improved.append((Rmask, len(best), k))
                    print("  IMPROVEMENT at r=%d: new size M-r+best = %d (V_R size=%d)" % (r, st["M"] - r + len(best), k))
                    break
        print("r=%d: unique coverer-masks tested=%d, max |V_R|=%d, best gain=%d, time=%.2fs"
              % (r, tested, max_k, best_extra, time.time() - t1))
        summary["by_r"][str(r)] = {
            "unique_coverer_masks": len(masks), "tested": tested,
            "max_VR_size": max_k, "best_gain": best_extra,
            "improvements_found": len(improved), "time_s": time.time() - t1,
        }
        if improved:
            summary["improvements"].append({"r": r, "count": len(improved)})
            with open(os.path.join(HERE, "lns_phase1_first_improvement.json"), "w") as f:
                json.dump({"r": r, "new_M": st["M"] - r + improved[0][1],
                           "V_R_size": improved[0][2]}, f)
            break
    with open(OUT, "w") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
    print("wrote", OUT, "total %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
