#!/usr/bin/env python3
"""Exhaustive remove-r / add-(r+1) augmentation checks around the 367 seed for r=2.

An independent 368-set at symmetric-difference distance 2r+1 from the seed has the
form (seed \\ P) union A with |P|=r, |A|=r+1, every a in A having N(a)∩seed ⊆ P,
A pairwise non-adjacent.  For r=2 only outside vertices with conf<=2 (238 total)
can participate.  Also checks the more general r=1 (already done in probe_seed).
"""
import sys
import time
from collections import defaultdict
from itertools import combinations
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
    Sidx, P = z.load_seed_indices(SEED)
    inS = np.zeros(z.N, dtype=bool)
    inS[Sidx] = True
    conf = z.conf_counts(Sidx, nbr)
    # key(w) = frozenset of seed neighbours of w, for outside w with conf<=2
    key = defaultdict(list)
    for w in np.nonzero(~inS)[0]:
        cw = int(conf[w])
        if cw <= 2:
            ns = nbr[w][inS[nbr[w]]]
            key[frozenset(int(x) for x in ns)].append(int(w))
    print("candidate outside vertices with conf<=2:", sum(len(v) for v in key.values()))
    # map pair -> pool
    # pool(P) = union over keys K subseteq P of key[K]
    # enumerate all P={u1,u2} that could have pool>=3: must contain keys of >=3 candidates.
    # Strategy: collect all candidate keys K (size 1 or 2). For pairs P, pool nonzero only
    # if P contains some K. Build: for each size1 key {u}: singleton pool; size2 key {u,v}.
    # P must be one of the size2 keys, or {u,v} where u,v belong to size1 keys etc.
    # General: pool(P) = key[{u1}] + key[{u2}] + key[{u1,u2}] (+ keys size<=2).
    singles = {next(iter(k)): v for k, v in key.items() if len(k) == 1}
    doubles = {tuple(sorted(k)): v for k, v in key.items() if len(k) == 2}
    # Any P with pool>=3 must have P equal to a double key, OR have singles for both
    # plus a double key, OR two double keys with same... impossible: pool(P) for |P|=2
    # is singles[u1]+singles[u2]+doubles[(u1,u2)].  If P not a double key, pool is just
    # singles[u1]+singles[u2] <=2. So P must be a key in doubles.
    print("num single keys:", len(singles), "num double keys:", len(doubles))
    candidates_P = set(doubles.keys())
    # also if both singles exist and some double... only doubles keys have pool beyond singles.
    found = None
    n_checked = 0
    for u1, u2 in candidates_P:
        pool = list(doubles[(u1, u2)]) + singles.get(u1, []) + singles.get(u2, [])
        if len(pool) < 3:
            continue
        n_checked += 1
        # adjacency sets
        for a, b, c in combinations(pool, 3):
            nbh_a = set(nbr[a].tolist())
            if b in nbh_a or c in nbh_a:
                continue
            if c in set(nbr[b].tolist()):
                continue
            found = (u1, u2, a, b, c)
            break
        if found:
            break
    print("pairs P with pool>=3:", n_checked, " of", len(candidates_P))
    if found:
        u1, u2, a, b, c = found
        print(f"!!! FOUND r=2 augmentation: remove {u1},{u2}; add {a},{b},{c} -> M=368")
        New = np.array([int(x) for x in Sidx if x not in (u1, u2)] + [a, b, c], dtype=np.int64)
        c2 = z.conf_counts(New, nbr)
        print("new size", len(New), "conflicts", int(c2[New].sum() // 2))
        np.save(HERE / "augmentation_r2_M368.npy", New)
    else:
        print("no r=2 augmentation found around seed")
    print("elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
