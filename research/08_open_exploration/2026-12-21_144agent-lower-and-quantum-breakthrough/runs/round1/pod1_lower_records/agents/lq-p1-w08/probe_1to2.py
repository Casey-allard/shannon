"""Exact exhaustive 1->2 exchange probe on the d=6 seed.

For every occupied blocker p, collect free sites x whose occupied-neighbour box
x+B contains exactly {p}; if two such sites are pairwise non-conflicting, then
(S \\ {p}) union {x, y} is a zero-conflict independent set of size M+1.
"""
import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED = CAMP / "seeds" / "d6_M1118.txt"
d = 6
N = 7 ** d


def load_seed():
    pts = []
    with open(SEED, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(x) for x in s.split()])
    a = np.array(sorted(pts), dtype=np.int64)
    flat = a @ (7 ** np.arange(d, dtype=np.int64))
    return a, flat


def main():
    t0 = time.time()
    digits, flat = load_seed()
    M = len(flat)
    nbr = np.load(HERE / "tmp" / "nbr_d6.npy", mmap_mode="r")
    occ = np.zeros(N, dtype=bool)
    occ[flat] = True
    F = np.zeros(N, dtype=np.int16)
    CH = 4096
    for s in range(0, N, CH):
        e = min(s + CH, N)
        # count occupancy in box of each cell using nbr? expensive. use convolution instead
    occ6 = occ.astype(np.int16).reshape((7,) * d)
    F6 = occ6.copy()
    for ax in range(d):
        F6 = np.roll(F6, 1, axis=ax) + F6 + np.roll(F6, -1, axis=ax)
    F = F6.reshape(-1)
    print(f"loaded M={M}, F at occupied all 1: {bool((F[flat]==1).all())}, elapsed {time.time()-t0:.2f}s")

    free_idx = np.flatnonzero(~occ)
    Ffree = F[free_idx]
    X1 = free_idx[Ffree == 1]
    X2 = free_idx[Ffree == 2]
    print(f"free F==1: {len(X1)}, F==2: {len(X2)}")

    # blockers of each x in X1
    blockers = np.empty(len(X1), dtype=np.int64)
    for i, x in enumerate(X1.tolist()):
        nb = np.asarray(nbr[x])
        b = nb[occ[nb]]
        assert len(b) == 1, (x, b)
        blockers[i] = b[0]
    uniq, counts = np.unique(blockers, return_counts=True)
    print("blockers with >=1 dependent F=1 site:", len(uniq),
          "max dependents:", int(counts.max()),
          "distribution:", dict(zip(*[a.tolist() for a in np.unique(counts, return_counts=True)])))
    multi = uniq[counts >= 2]
    print("blockers with >=2 dependent F=1 sites:", len(multi))

    def compatible(a, b):
        diff = np.abs(a - b)
        cyc = np.minimum(diff, 7 - diff)
        return bool(cyc.max() >= 2)

    found = []
    n_groups_ge2 = 0
    n_pairs = 0
    for p in multi.tolist():
        deps = X1[blockers == p]
        if len(deps) < 2:
            continue
        n_groups_ge2 += 1
        pw = 7 ** np.arange(d, dtype=np.int64)
        dd = (deps[:, None] // pw[None, :]) % 7
        for i in range(len(deps)):
            for j in range(i + 1, len(deps)):
                n_pairs += 1
                # cyclic dist
                diff = np.abs(dd[i] - dd[j])
                cyc = np.minimum(diff, 7 - diff)
                if cyc.max() >= 2:
                    pc = (p // pw) % 7
                    found.append({"blocker": pc.tolist(),
                                  "x": dd[i].tolist(), "y": dd[j].tolist(),
                                  "blocker_flat": int(p)})
    print(f"groups>=2: {n_groups_ge2}, pairs checked: {n_pairs}, compatible 1->2 exchanges: {len(found)}")

    # Also check F==2 sites: remove both blockers, candidates are free sites with
    # F<=2 adjacent to removed blockers; test whether the freed region admits >=3
    # mutually compatible sites (probe only, greedy exact enumeration is in engine).
    res = {
        "M_seed": M,
        "free_F1": int(len(X1)),
        "free_F2": int(len(X2)),
        "blockers_with_dependent_F1": int(len(uniq)),
        "max_dependents_per_blocker": int(counts.max()),
        "one_to_two_groups": int(n_groups_ge2),
        "one_to_two_pairs_checked": int(n_pairs),
        "compatible_1to2_exchanges": len(found),
        "examples": found[:10],
    }
    (HERE / "logs" / "probe_1to2.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
