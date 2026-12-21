#!/usr/bin/env python3
"""Probe the Z7^5 seed (M=367): outside-neighbour distribution and direct
augmentation checks (add-one / remove-one-add-two around the seed)."""
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
sys.path.insert(0, str(HERE))
import z7lib as z  # noqa: E402

SEED = CAMP / "seeds" / "d5_M367.txt"


def main():
    t0 = time.time()
    nbr = z.build_nbr()
    print(f"nbr table built {nbr.shape} in {time.time()-t0:.2f}s")
    Sidx, P = z.load_seed_indices(SEED)
    assert len(Sidx) == 367 and len(set(Sidx.tolist())) == 367
    inS = np.zeros(z.N, dtype=bool)
    inS[Sidx] = True
    conf = z.conf_counts(Sidx, nbr)
    print("seed vertices conf max:", int(conf[Sidx].max()), "(must be 0)")
    outvals = conf[~inS]
    hist = np.bincount(outvals.astype(np.int64))
    print("outside conf histogram (conf: count):")
    for c in range(len(hist)):
        if hist[c]:
            print(f"   conf={c}: {hist[c]}")
    out_idx = np.nonzero(~inS)[0]
    minc = int(outvals.min())
    print("min outside conf:", minc, " #at min:", int((outvals == minc).sum()))
    if minc == 0:
        print("!!! seed not maximal: add vertex with 0 conflicts -> M=368 independent set")
    # groups W_u for outside vertices with conf==1
    groups = defaultdict(list)
    for v in out_idx:
        if conf[v] == 1:
            u = int(nbr[v][inS[nbr[v]]][0])  # unique seed neighbour
            groups[u].append(int(v))
    sizes = sorted((len(w) for w in groups.values()), reverse=True)
    print(f"groups W_u (outside w with conf=1, unique seed-neighbour u): "
          f"num_u={len(groups)} total={sum(sizes)} max_size={sizes[:5]}")
    # adjacency check via neighbor sets: v ~ w iff w in nbr[v]
    found = None
    nbrset = {int(u): None for u in groups}
    for u, W in groups.items():
        if len(W) < 2:
            continue
        # build set for fast adjacency
        for ii in range(len(W)):
            v = W[ii]
            nv = set(nbr[v].tolist())
            for jj in range(ii + 1, len(W)):
                w = W[jj]
                if w not in nv:
                    found = (u, v, w)
                    break
            if found:
                break
        if found:
            break
    if found:
        u, v, w = found
        print(f"!!! FOUND 2-for-1 augmentation: remove u={u}, add v={v}, w={w} -> M=368")
        New = np.array([x for x in Sidx.tolist() if x != u] + [v, w], dtype=np.int64)
        c2 = z.conf_counts(New, nbr)
        print("new set size", len(New), "distinct", len(set(New.tolist())),
              "internal conflicts", int(c2[New].sum() // 2))
        np.save(HERE / "augmentation_M368.npy", New)
    else:
        print("no direct 2-for-1 augmentation around seed found in W_u groups")
    print(f"elapsed {time.time()-t0:.2f}s")
    return groups


if __name__ == "__main__":
    main()
