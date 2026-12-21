#!/usr/bin/env python3
"""Exploration: box restrictions, product-box sphere intersections, exact MIS on small shells."""
from __future__ import annotations
import itertools, json, math, sys, time
import numpy as np
from explore import SQ, sumsq_labels, sphere_stats


def box_stats(d, m):
    # count shells inside box [0,m-1]^d and forbidden pairs (mod 7 differences)
    labels = sumsq_labels(d)
    maxr = 36 * d
    sl = tuple(slice(0, m) for _ in range(d))
    sub = labels[sl]
    sizes = np.bincount(sub.ravel(), minlength=maxr + 1)
    M = np.zeros((7,) * d, dtype=bool)
    M[sl] = True
    ordered = np.zeros(maxr + 1, dtype=np.int64)
    from explore import type_mult
    for (p, n, z, mult) in type_mult(d):
        rolled = labels
        rolledM = M
        for ax in range(p):
            rolled = np.roll(rolled, 1, axis=ax)
            rolledM = np.roll(rolledM, 1, axis=ax)
        for ax in range(p, p + n):
            rolled = np.roll(rolled, -1, axis=ax)
            rolledM = np.roll(rolledM, -1, axis=ax)
        mask = M & rolledM & (labels == rolled)
        cnt = np.bincount(labels[mask].ravel(), minlength=maxr + 1)
        ordered += mult * cnt
    assert np.all(ordered % 2 == 0)
    unord = ordered // 2
    indep = [int(r) for r in range(len(sizes)) if sizes[r] > 0 and unord[r] == 0]
    best_ind = max((int(sizes[r]), r) for r in indep) if indep else (0, None)
    best_any = int(np.argmax(sizes))
    return {
        "m": m, "d": d,
        "num_nonempty_shells": int((sizes > 0).sum()),
        "max_shell_size": int(sizes[best_any]), "argmax_r": int(best_any),
        "num_independent_shells": len(indep),
        "best_independent_shell_size": best_ind[0], "best_independent_r": best_ind[1],
        "total_forbidden_pairs": int(unord.sum()),
    }


def product_D_layers(d):
    # independent 3-sets of C7 are the 7 rotations of {0,2,4}
    best = (0, None, None)
    rows = []
    for a in range(7):
        D = tuple(sorted(((a + 2 * j) % 7) for j in range(3)))
        arr = np.array(D, dtype=np.int16) ** 2
        # DP convolution of sumsq counts
        cnt = np.array([1], dtype=np.int64)
        for _ in range(d):
            cnt = np.convolve(cnt, np.bincount(arr, minlength=37)[:37])
        mx = int(cnt.max()); arg = int(cnt.argmax())
        rows.append({"rotation": a, "D": D, "max_layer": mx, "argmax_r": arg,
                     "total": int(cnt.sum())})
        if mx > best[0]:
            best = (mx, D, arg)
    return {"d": d, "best_layer_size": best[0], "best_D": best[1], "best_r": best[2], "all": rows}


def sphere_points(d, r):
    labels = sumsq_labels(d)
    flat = labels.ravel()
    idx = np.nonzero(flat == r)[0]
    # decode base 7
    pts = np.empty((len(idx), d), dtype=np.int16)
    x = idx.copy()
    for j in range(d - 1, -1, -1):
        pts[:, j] = x % 7
        x //= 7
    return pts


def mis_exact(pts, d):
    n = len(pts)
    if n == 0:
        return 0, []
    pts_tuple = [tuple(int(v) for v in p) for p in pts]
    idx_of = {p: i for i, p in enumerate(pts_tuple)}
    offsets = [b for b in itertools.product((-1, 0, 1), repeat=d) if any(b)]
    adj = [0] * n
    for i, p in enumerate(pts_tuple):
        mask = 0
        for b in offsets:
            q = tuple((p[j] + b[j]) % 7 for j in range(d))
            j = idx_of.get(q)
            if j is not None and j != i:
                mask |= 1 << j
        adj[i] = mask
    best = 0
    best_set = 0
    # simple coloring-ish upper bound: use greedy coloring of candidate induced subgraph
    def greedy_colors(cand):
        # returns number of cliques? simple lower bound via greedy packing: count of vertices with ... skip
        return 0
    sys.setrecursionlimit(10000)
    def expand(cand, cur, curset):
        nonlocal best, best_set
        if cur + cand.bit_count() <= best:
            return
        if cand == 0:
            if cur > best:
                best = cur
                best_set = curset
            return
        # choose pivot vertex with max degree in cand (for clique-like branching on independent set)
        # simple lowest bit
        lb = cand & -cand
        v = lb.bit_length() - 1
        # include v
        expand(cand & ~adj[v] & ~lb, cur + 1, curset | lb)
        # exclude v
        expand(cand & ~lb, cur, curset)
    expand((1 << n) - 1, 0, 0)
    verts = [i for i in range(n) if (best_set >> i) & 1]
    return best, verts


def main_box_product():
    t0 = time.time()
    print("=== BOXES", flush=True)
    for d in range(2, 7):
        for m in range(2, 8):
            print(json.dumps(box_stats(d, m)))
    print("=== PRODUCT D")
    for d in range(1, 8):
        print(json.dumps(product_D_layers(d)))
    print("elapsed", time.time() - t0)

def main_mis():
    t0 = time.time()
    print("=== EXACT MIS SMALL SPHERES", flush=True)
    for d in [2, 3]:
        labels = sumsq_labels(d)
        maxr = 36 * d
        sizes = np.bincount(labels.ravel(), minlength=maxr + 1)
        best = (0, None, None)
        total_mis = 0
        for r in range(maxr + 1):
            if sizes[r] == 0:
                continue
            pts = sphere_points(d, r)
            val, vs = mis_exact(pts, d)
            # verify no conflicts in returned set
            s = set(map(tuple, pts[vs].tolist()))
            for p in s:
                for b in itertools.product((-1, 0, 1), repeat=d):
                    if any(b):
                        assert tuple((p[j] + b[j]) % 7 for j in range(d)) not in s
            if val > best[0]:
                best = (val, int(r), int(sizes[r]))
        print(json.dumps({"d": d, "max_sphere_size": int(sizes.max()), "best_exact_MIS": best}))
    print("elapsed", time.time() - t0)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "mis":
        main_mis()
    else:
        main_box_product()
