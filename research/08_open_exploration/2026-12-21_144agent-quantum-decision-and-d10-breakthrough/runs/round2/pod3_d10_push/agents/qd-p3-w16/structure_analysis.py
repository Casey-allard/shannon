#!/usr/bin/env python3
"""Structure of the canonical d=10 M=134753 witness in the first-layer coset view.

Z7^10 = Z7^5 (coset c) x Z7^5 (inner y).  Fibers S_c are independent subsets
of C7^5.  Two points (c,y),(c',y') conflict iff c~c' and y~y' (cyclic
Chebyshev <=1 in both blocks).

Computes used cosets, fiber sizes, first-layer conflict graph among used
cosets (components, degrees), per-coset external allowed mask (points in Z7^5
nonconfusable with every point of every *other* used confusable coset), and
saves exact bit arrays for the next optimization stage.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error structure_analysis.py
"""
from pathlib import Path
import itertools
import json
import sys
import time

import numpy as np

RD = Path(__file__).resolve().parent
INPUTS = RD / "inputs"
N = 16807
POW = np.array([7 ** k for k in range(5)], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)


def dec(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7 ** k)) % 7 for k in range(5)], axis=-1)


def enc(digits):
    return (np.asarray(digits, dtype=np.int64) * POW).sum(axis=-1)


def load_witness():
    with open(INPUTS / "witness_d10_M134753_canonicalPS.json") as f:
        doc = json.load(f)
    pts = np.asarray(doc["points"], dtype=np.int64)
    return doc, pts


def main():
    t0 = time.time()
    doc, pts = load_witness()
    M = len(pts)
    c_idx = enc(pts[:, :5])
    y_idx = enc(pts[:, 5:])
    used, inv = np.unique(c_idx, return_inverse=True)
    counts = np.bincount(inv, minlength=len(used))
    hist = {}
    for v in counts.tolist():
        hist[v] = hist.get(v, 0) + 1
    print("M", M, "used cosets", len(used), "fiber hist", dict(sorted(hist.items())),
          "seconds", round(time.time() - t0, 2))

    # group fibers (indices into 0..16806)
    fibers = [np.sort(y_idx[inv == i]) for i in range(len(used))]
    used_set = {int(c): i for i, c in enumerate(used)}

    # first-layer graph: c~c' iff c'-c in {-1,0,1}^5
    # edges among used cosets (no self)
    used_digits = dec(used)
    adj = [[] for _ in range(len(used))]
    edge_count = 0
    for i, c in enumerate(used):
        # all offsets; lookup in used_set (decode c to digits first!)
        cand_idx = enc((used_digits[i][None, :] + OFFS5) % 7)
        for cc in cand_idx.tolist():
            j = used_set.get(cc)
            if j is not None and j != i:
                adj[i].append(j)
                edge_count += 1
    deg = np.array([len(a) for a in adj])
    print("coset graph edges directed", edge_count, "undirected", edge_count // 2,
          "degree hist", {int(k): int(v) for k, v in zip(*np.unique(deg, return_counts=True))})

    # connected components
    seen = [False] * len(used)
    comps = []
    for i in range(len(used)):
        if seen[i]:
            continue
        stack = [i]
        seen[i] = True
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
        comps.append(sorted(comp))
    comps.sort(key=len, reverse=True)
    print("components:", [len(c) for c in comps][:20], "count", len(comps))
    comp_sizes = {}
    for comp in comps:
        sz = tuple(sorted(counts[comp].tolist()))
        key = str(len(comp)) + ":" + ",".join(map(str, sz))
        comp_sizes[key] = comp_sizes.get(key, 0) + 1
    print("component profiles (first 20):", list(comp_sizes.items())[:20])

    # For each fiber compute closed-neighborhood indicator on Z7^5 as bool array
    t1 = time.time()
    Nfib = np.zeros((len(used), N), dtype=bool)
    for i, ys in enumerate(fibers):
        occ = np.zeros(N, dtype=bool)
        occ[ys] = True
        # separable cyclic box dilation to 3^5
        arr = occ.reshape((7,) * 5)
        for ax in range(5):
            arr = arr | np.roll(arr, 1, axis=ax) | np.roll(arr, -1, axis=ax)
        Nfib[i] = arr.reshape(-1)
    print("built neighborhood masks", round(time.time() - t1, 2), "mean cov",
          float(Nfib.mean()))

    # per-coset allowed_external = Z7^5 minus union of Nfib[j] for j in adj[i]
    t2 = time.time()
    allowed = np.ones((len(used), N), dtype=bool)
    for i in range(len(used)):
        if adj[i]:
            # OR row subset
            forbidden = Nfib[adj[i]].any(axis=0)
            allowed[i] = ~forbidden
    print("built allowed masks", round(time.time() - t2, 2))

    # save compact npz: used cosets, counts, fibers as concatenated arrays with offsets,
    # allowed masks packed bits, neighborhood coverage and adjacency offsets
    offs = np.zeros(len(used) + 1, dtype=np.int64)
    offs[1:] = np.cumsum(counts)
    allowed_packed = np.packbits(allowed, axis=1)
    np.savez_compressed(RD / "structure_data.npz",
                        used=used, counts=counts, fiber_flat=np.concatenate(fibers),
                        fiber_offs=offs, allowed_packed=allowed_packed,
                        Nfib_packed=np.packbits(Nfib, axis=1))
    # stats
    allowed_sizes = allowed.sum(axis=1).astype(int)
    result = {
        "M": M, "witness_sha256": "661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94",
        "used_cosets": len(used), "fiber_histogram": dict(sorted(hist.items())),
        "coset_graph_edges_undirected": edge_count // 2,
        "degree_histogram": {int(k): int(v) for k, v in zip(*np.unique(deg, return_counts=True))},
        "num_components": len(comps),
        "component_sizes_top20": [len(c) for c in comps[:20]],
        "component_profiles_first20": list(comp_sizes.items())[:20],
        "allowed_size_by_fiber_size": {},
        "neighborhood_coverage_mean": float(Nfib.mean()),
    }
    for k in sorted(hist):
        idxs = np.where(counts == k)[0]
        vals = sorted(allowed_sizes[idxs].tolist())
        result["allowed_size_by_fiber_size"][str(k)] = {
            "n": len(vals), "min": int(vals[0]), "median": int(vals[len(vals)//2]),
            "max": int(vals[-1]),
            "current_fits_all": bool(all(allowed[i, fibers[i]].all() for i in idxs)),
            "addable_outside_own_neighborhood": None,
        }
        # check whether allowed_external has any point addable to current fiber
        # (must be allowed_external and nonconfusable with own fiber)
        occ = np.zeros(N, dtype=bool)
        for i in idxs[:1]:
            occ[fibers[i]] = True
            arr = occ.reshape((7,)*5)
            for ax in range(5):
                arr = arr | np.roll(arr,1,axis=ax) | np.roll(arr,-1,axis=ax)
        result["allowed_size_by_fiber_size"][str(k)]["example_allowed"] = int(allowed_sizes[idxs[0]])
    # exact total addable = points y not in N(S_c) and allowed_external
    total_addable = 0
    for i in range(len(used)):
        ownN = Nfib[i]
        add = allowed[i] & (~ownN)
        total_addable += int(add.sum())
    result["total_single_addable_check"] = total_addable
    print("allowed by fiber size:", {k: (v["n"], v["min"], v["median"], v["max"]) for k, v in result["allowed_size_by_fiber_size"].items()})
    print("total single addable (allowed_external & ~ownN):", total_addable)
    print("component sizes:", [len(c) for c in comps])
    # save adjacency list too
    adj_flat = []
    for i in range(len(used)):
        for j in adj[i]:
            adj_flat.append([i, j])
    with open(RD / "structure_analysis_results.json", "w") as f:
        json.dump(result, f, indent=1)
    np.savez_compressed(RD / "coset_graph.npz",
                        edges=np.asarray(adj_flat, dtype=np.int32),
                        component_id=np.concatenate(
                            [np.full(len(comp), ci, dtype=np.int32) for ci, comp in enumerate(comps)]))
    print("wrote structure_data.npz, coset_graph.npz, structure_analysis_results.json",
          "total seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
