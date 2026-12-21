#!/usr/bin/env python3
"""Block-uniform outer-layer optimisation on the seed's 5-cycle of groups.

The d=10 M=134705 seed's 738 used first-layer cosets partition into five
outer-independent groups

  G_B      (363 cosets, subset of B)          confusable with G_X0XV, G_XH
  G_X0XV   (358 cosets, subset of X0 U XV)   confusable with G_B, G_Q
  G_Q      (  4 cosets, = Q)                 confusable with G_X0XV, G_R
  G_R      (  4 cosets, = R)                 confusable with G_Q, G_XH
  G_XH     (  9 cosets, subset of XH)        confusable with G_R, G_B

forming a C5 (verified exactly in outer_seed_analysis.json).  Here we allow
every group to choose a (possibly different) inner independent slice from a
rich library, exactly maximising

  sum_i |G_i| * |slice_i|   subject to slice_i cross-independent slice_{i+1}

by exact dynamic programming on the cycle.  The library contains named gadget
sets, all hole slices I\\A for A a subset of the 7 private centres, and maximal
transversals of the hole H(A) for A = R and all size 5..7 supersets of R.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error block_cycle.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

from outerlib import (
    NVERT, OMASK, bitmask, closed_neighborhood_mask, is_independent_bits,
    popcount, points_from_mask, vidx,
)

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
PRIOR = CAMP.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
NEG = -1.0e300


def main():
    t0 = time.time()
    with open(PRIOR / "runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json") as f:
        g = json.load(f)
    named = {k: bitmask(g[k]) for k in ["I", "X", "R", "Q", "X0", "XH", "XV"]}
    named["B"] = named["I"] & ~named["R"]
    named["X0|XH"] = named["X0"] | named["XH"]
    named["X0|XV"] = named["X0"] | named["XV"]
    named["XH|XV"] = named["XH"] | named["XV"]
    I = named["I"]
    Rm = named["R"]
    Qm = named["Q"]
    centers = [tuple(r) for r in g["R"]]
    all_centers = [tuple(r) for r, q in g["private_pairs_all"]]
    all_q = [tuple(q) for r, q in g["private_pairs_all"]]

    # options: list of (label, mask, weight)
    F = []
    def add(label, mask):
        if mask == 0:
            F.append((label, 0, 0))
        else:
            assert is_independent_bits(mask), label
            F.append((label, mask, popcount(mask)))

    add(("empty",), 0)
    for k, v in named.items():
        add(("named", k), v)

    # all hole big slices I \ A for A subset of the 7 private centres
    ALL7 = set(range(7))
    R_idx = tuple(i for i, c in enumerate(all_centers) if c in set(centers))
    for k in range(0, 8):
        for comb in itertools.combinations(range(7), k):
            A = bitmask([all_centers[i] for i in comb])
            big = I & ~A
            add(("Iminus", comb), big)

    # maximal independent transversals of H(A) = Z7^5 \ N[I \ A] for selected A
    ALLB = (1 << NVERT) - 1
    A_list = [R_idx]
    for k in range(5, 8):
        for comb in itertools.combinations(range(7), k):
            if set(R_idx) <= set(comb):
                A_list.append(comb)
    A_seen = set()
    for comb in A_list:
        if comb in A_seen:
            continue
        A_seen.add(comb)
        Abits = bitmask([all_centers[i] for i in comb])
        base = I & ~Abits
        H = ALLB & ~closed_neighborhood_mask(base)
        verts = [i for i in range(NVERT) if (H >> i) & 1]
        # enumerate all independent subsets of H, keep only maximal ones
        # H is small (2|A| vertices) with |A|<=7.
        best_size = [0]
        max_ind = []
        n = len(verts)
        adj = [0] * n
        for i, v in enumerate(verts):
            m = OMASK[v] & H
            a = 0
            while m:
                lsb = m & -m
                a |= 1 << verts.index(lsb.bit_length() - 1)
                m ^= lsb
            adj[i] = a
        for maski in range(1 << n):
            if maski.bit_count() < best_size[0]:
                continue
            ok = True
            mm = maski
            while mm:
                lsb = mm & -mm
                i = lsb.bit_length() - 1
                if adj[i] & maski:
                    ok = False
                    break
                mm ^= lsb
            if ok:
                if maski.bit_count() > best_size[0]:
                    best_size[0] = maski.bit_count()
                    max_ind = []
                if maski.bit_count() == best_size[0]:
                    max_ind.append(maski)
        for mi in max_ind:
            pts = [verts[i] for i in range(n) if (mi >> i) & 1]
            m = 0
            for p in pts:
                m |= 1 << p
            add(("trans", comb, tuple(pts)), m)
    print("library size", len(F), "seconds", round(time.time() - t0, 1), flush=True)

    # deduplicate by mask: keep first label (weights are determined by mask)
    uniq = {}
    for lab, m, w in F:
        if m not in uniq:
            uniq[m] = lab
    masks = list(uniq.keys())
    labels = [uniq[m] for m in masks]
    weights = np.array([popcount(m) for m in masks], dtype=np.float64)
    nmask = len(masks)
    print("unique masks", nmask, flush=True)

    # compatibility matrix (symmetric bool)
    Nm = [closed_neighborhood_mask(m) for m in masks]
    compat = np.zeros((nmask, nmask), dtype=bool)
    for i in range(nmask):
        ci = Nm[i]
        # vectorised bit test: loop j
        for j in range(i, nmask):
            ok = (ci & masks[j]) == 0
            compat[i, j] = ok
            compat[j, i] = ok
    print("compat computed", compat.sum(), "true /", nmask * nmask,
          "seconds", round(time.time() - t0, 1), flush=True)

    # cycle order and group sizes
    order = ["G_B", "G_X0XV", "G_Q", "G_R", "G_XH"]
    sizes = np.array([363, 358, 4, 4, 9], dtype=np.float64)
    # objective contribution matrix per position
    W = weights[None, :] * sizes[:, None]  # (5, nmask)

    # exact DP over the cycle: fix option s0 at position 0
    best_total = -1.0
    best_path = None
    for s0 in range(nmask):
        dp = np.where(compat[s0], W[1], NEG)
        parents = []
        for pos in range(2, 5):
            cand = np.where(compat, dp[:, None], NEG)  # (nmask_prev, nmask_next)
            par = np.argmax(cand, axis=0)
            mx = cand[par, np.arange(nmask)]
            dp = W[pos] + mx
            dp = np.where(np.isfinite(mx) & (mx > NEG / 2), dp, NEG)
            parents.append(par)
        # close cycle
        closed = np.where(compat[:, s0], dp, NEG)
        j = int(np.argmax(closed))
        tot = float(closed[j] + W[0, s0])
        if tot > best_total:
            best_total = tot
            # reconstruct
            path = [None] * 5
            path[0] = s0
            path[4] = j
            cur = j
            for pos in range(4, 1, -1):
                cur = int(parents[pos - 2][cur])
                path[pos - 1] = cur
            best_path = path
    print("best total", best_total, "path indices", best_path, flush=True)
    sol = []
    for pos, idx in enumerate(best_path):
        sol.append({
            "group": order[pos],
            "group_size": int(sizes[pos]),
            "slice_size": int(weights[idx]),
            "label": str(labels[idx]),
            "contribution": int(sizes[pos] * weights[idx]),
        })
    print(json.dumps(sol, indent=1))

    out = {
        "library_size": len(F),
        "unique_masks": int(nmask),
        "compat_true_pairs": int(compat.sum()),
        "best_total": best_total,
        "best_integer": int(round(best_total)),
        "seed_total": 134705,
        "beats_seed": bool(best_total > 134705),
        "solution": sol,
        "seconds": round(time.time() - t0, 1),
    }
    if best_total > 134705:
        # store selected slice point sets for materialization
        out["selected_slices"] = {
            order[pos]: [list(p) for p in points_from_mask(masks[idx])]
            for pos, idx in enumerate(best_path)
        }
    with open(HERE / "block_cycle_results.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote block_cycle_results.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
