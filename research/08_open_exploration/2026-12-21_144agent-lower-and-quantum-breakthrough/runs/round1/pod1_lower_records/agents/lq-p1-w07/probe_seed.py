"""Probe the d=6 M=1118 seed: occupancy, slices, free vertices, 1-for-2 moves."""
import json
import time
import numpy as np
from z7core import Core, load_points, SEED_D6, flatten, unflatten

t0 = time.time()
pts = load_points(SEED_D6, 6)
print("seed points", len(pts))
core = Core(6)
core.populate(pts)
print("cnt stats: min", int(core.cnt.min()), "max", int(core.cnt.max()),
      "sum", int(core.cnt.sum()), "expected", len(pts) * core.K)
print("free vertices:", len(core.free_vertices()), "elapsed", round(time.time() - t0, 3))

# 1D slice histogram over coordinate 0 (and all coordinates)
for j in range(6):
    h = [0] * 7
    for p in pts:
        h[p[j]] += 1
    print(f"coord {j} slice hist: {h} min={min(h)} max={max(h)}")

# free-after-removing-one pool sizes and whether a 1-for-2 exists
gains = []
sizes = []
for v in list(core.S):
    p = unflatten(v, 6)
    idx = core.nbr_indices(p)
    core.cnt[idx] -= 1
    cand = idx[core.cnt[idx] == 0]
    core.cnt[idx] += 1
    sizes.append(len(cand))
    if len(cand) >= 2:
        # conflict check among cand: difference in {-1,0,1}^6
        cps = [unflatten(int(u), 6) for u in cand]
        found = None
        for i in range(len(cps)):
            for j in range(i + 1, len(cps)):
                ok = False
                for a, b in zip(cps[i], cps[j]):
                    z = (a - b) % 7
                    if z >= 2 and z <= 5:
                        ok = True
                        break
                if ok:
                    found = (cand[i], cand[j])
                    break
            if found:
                break
        if found:
            gains.append((v, [int(x) for x in cand], [int(found[0]), int(found[1])]))
print("pool-after-removal-1 sizes: min", min(sizes), "max", max(sizes),
      "mean", float(np.mean(sizes)), "hist", np.bincount(sizes).tolist())
print("1-for-2 opportunities:", len(gains))
for g in gains[:5]:
    print("  remove", g[0], "free pool", len(g[1]), "pair", g[2])
print("elapsed", round(time.time() - t0, 3))
