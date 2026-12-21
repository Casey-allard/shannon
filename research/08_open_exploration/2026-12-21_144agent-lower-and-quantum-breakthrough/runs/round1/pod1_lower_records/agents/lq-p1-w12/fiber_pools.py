"""For every (x5,x6) cell, compute the pool of Z7^5 points compatible with all
neighbouring-cell fibers; test whether small fibers can be enlarged with big fibers fixed."""
import json
from itertools import product
from pathlib import Path

import numpy as np

import d7lib

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
pts = np.array(d7lib.load_points_txt(ROOT / "seeds" / "d7_M3686.txt"), dtype=np.int32)
M = len(pts)
N5 = 7 ** 5
STR5 = np.array([7 ** j for j in range(5)], dtype=np.int64)

def flat5(u):
    # C-order flat index of reshape((7,)*5): coord 4 is the fastest axis
    return int(sum(int(u[j]) * (7 ** (4 - j)) for j in range(5)))

def digits5(x):
    d = [0] * 5
    for j in range(4, -1, -1):
        d[j] = x % 7
        x //= 7
    return d

cells = {}
for p in pts:
    cells.setdefault((int(p[5]), int(p[6])), []).append(tuple(int(c) for c in p[:5]))

# adjacency in base Z7^2: b,b' adjacent if BOTH cyclic coord distances <= 1 (basis of conflict)
def bdist(a, b):
    return max(min(abs(a[i] - b[i]), 7 - abs(a[i] - b[i])) for i in range(2))

keys = sorted(cells)
print("cell adjacency graph (base distance <=1):")
adj = {k: [k2 for k2 in keys if k2 != k and bdist(k, k2) <= 1] for k in keys}
for k in keys:
    print("  %s size %3d adj:%s" % (str(k), len(cells[k]), [str(x) for x in adj[k]]))

# helpers to build cover in Z7^5
offs5 = np.array(np.meshgrid(*([[-1, 0, 1]] * 5), indexing="ij")).reshape(5, -1).T.astype(np.int8)  # 243 x 5

def cover5(points5):
    occ = np.zeros(N5, dtype=np.int32)
    arr = occ.reshape((7,) * 5)
    for u in points5:
        digs = u
        sl = []
        for j in range(5):
            sl.append([(int(digs[j]) + t) % 7 for t in (-1, 0, 1)])
        arr[np.ix_(*sl)] += 1
    return arr.reshape(-1)

def greedy_mis_pool(avail, rng, tries=20):
    """Greedy independent set in Z7^5 restricted to boolean avail (flat 7^5)."""
    best = []
    for _ in range(tries):
        covered = np.zeros(N5, dtype=bool)
        chosen = []
        # iterative: candidates not covered and avail
        for _step in range(1000):
            cand = np.nonzero(avail & ~covered)[0]
            if len(cand) == 0:
                break
            x = int(cand[rng.integers(len(cand))])
            chosen.append(x)
            digs = digits5(x)
            sl = []
            for j in range(5):
                sl.append([(digs[j] + t) % 7 for t in (-1, 0, 1)])
            sub = covered.reshape((7,) * 5)
            sub[np.ix_(*sl)] = True
        if len(chosen) > len(best):
            best = chosen
    return best

# For each cell compute pool: vertices in Z7^5 not within box of any neighbouring cell fiber
print("\ncell pool sizes:")
info = {}
for k in keys:
    Nset = set()
    for k2 in adj[k]:
        for u in cells[k2]:
            Nset.add(u)
    near = np.zeros(N5, dtype=bool)
    for u in Nset:
        digs = u
        sl = [[(int(digs[j]) + t) % 7 for t in (-1, 0, 1)] for j in range(5)]
        near.reshape((7,) * 5)[np.ix_(*sl)] = True
    pool = ~near
    own = np.zeros(N5, dtype=bool)
    for u in cells[k]:
        own[flat5(u)] = True
    assert bool((own & ~pool).sum()) == 0, k
    info[k] = (int(pool.sum()), int(own.sum()))
    print("  %s size %3d pool %5d" % (str(k), len(cells[k]), int(pool.sum())))

# Try greedy MIS on the pool for the cells where pool > cellsize, using only vertices
# that are ALSO compatible with all points in other same-cell? (pool already excludes own? no own is subset pool)
rng = np.random.default_rng(12345)
avail = {}
print("\ntry enlarge small fibers (big fibers fixed):")
for k in keys:
    # available within-cell-independent candidates: pool minus forbidden to itself. greedy handles self.
    # Exclude points conflicting with own fiber? No: we may replace own fiber entirely; pool only constrained by OTHER cells.
    pool = np.zeros(N5, dtype=bool)
    near = np.zeros(N5, dtype=bool)
    for k2 in adj[k]:
        for u in cells[k2]:
            digs = u
            sl = [[(int(digs[j]) + t) % 7 for t in (-1, 0, 1)] for j in range(5)]
            near.reshape((7,) * 5)[np.ix_(*sl)] = True
    pool = ~near
    if int(pool.sum()) == 0:
        print("  %s: empty pool" % str(k))
        continue
    best = greedy_mis_pool(pool, rng, tries=15)
    print("  %s current %3d pool %5d greedy_MIS_in_pool %3d  %s" % (
        str(k), len(cells[k]), int(pool.sum()), len(best),
        "<<< IMPROVE" if len(best) > len(cells[k]) else ""))
    avail[str(k)] = {"current": len(cells[k]), "pool": int(pool.sum()), "greedy": len(best)}

(HERE / "fiber_pools_output.json").write_text(json.dumps({"avail": avail}, indent=1) + "\n")
