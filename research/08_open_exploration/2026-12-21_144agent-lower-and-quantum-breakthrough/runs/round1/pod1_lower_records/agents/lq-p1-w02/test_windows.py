"""Probe radius-2 window LNS: for sample centers, rebuild the freed pool F_R
and search for an independent set larger than |R| (which would give M>=368)."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d5lib as L

SEED = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt"))


def load_state():
    pts = sorted(L.load_points_txt(SEED))
    ids = L.points_to_ids(pts)
    balls = L.build_ball_table()
    digits = np.empty((L.N, L.D), dtype=np.int8)
    t = np.arange(L.N, dtype=np.int32)
    for j in range(L.D - 1, -1, -1):
        digits[:, j] = t % 7
        t //= 7
    cnt = np.zeros(L.N, dtype=np.int16)
    for p in ids:
        cnt[balls[p]] += 1
    sel = np.array(ids, dtype=np.int32)
    return ids, balls, digits, cnt, sel


def window_R(center, digits, sel, radius=2):
    cd = digits[center].astype(np.int16)
    d = np.abs(digits[sel].astype(np.int16) - cd[None, :])
    d = np.minimum(d, 7 - d)
    return np.flatnonzero(d.max(axis=1) <= radius).astype(np.int32)


def freed_pool(R, ids, balls, cnt):
    cnt2 = cnt.copy()
    for j in R:
        cnt2[balls[ids[j]]] -= 1
    F = np.flatnonzero(cnt2 == 0).astype(np.int32)
    return F


def build_adj(F, balls):
    """local conflict adjacency bitmasks for vertices in F."""
    n = len(F)
    loc = {int(v): i for i, v in enumerate(F)}
    adj = [0] * n
    for i, v in enumerate(F):
        mask = 0
        for u in balls[v]:
            j = loc.get(int(u))
            if j is not None and j != i:
                mask |= 1 << j
        adj[i] = mask
    return adj


def randomized_greedy(adj, n, rng, mode="random", iters=500):
    best = 0
    best_mask = 0
    for it in range(iters):
        if mode == "random":
            order = rng.permutation(n).tolist()
            avail = (1 << n) - 1
            sol = 0
            cntsol = 0
            for v in order:
                if avail >> v & 1:
                    sol |= 1 << v
                    cntsol += 1
                    avail &= ~((1 << v) | adj[v])
        else:
            # dynamic min available-degree greedy with random tie-break
            avail = (1 << n) - 1
            sol = 0
            cntsol = 0
            prio = rng.random(n)
            while avail:
                # collect avail vertices
                bestv = -1
                bestdeg = 10**9
                bestp = 2.0
                m = avail
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    m ^= lsb
                    deg = (adj[v] & avail).bit_count()
                    p = prio[v]
                    if deg < bestdeg or (deg == bestdeg and p < bestp):
                        bestdeg = deg
                        bestp = p
                        bestv = v
                sol |= 1 << bestv
                cntsol += 1
                avail &= ~((1 << bestv) | adj[bestv])
        if cntsol > best:
            best = cntsol
            best_mask = sol
    return best, best_mask


def main():
    t0 = time.time()
    ids, balls, digits, cnt, sel = load_state()
    rng = np.random.default_rng(2024)
    centers = [0]
    # sample a spread of centers
    centers = list(rng.choice(L.N, size=int(sys.argv[1]) if len(sys.argv) > 1 else 20, replace=False))
    results = []
    for c in centers:
        c = int(c)
        R = window_R(c, digits, sel)
        F = freed_pool(R, ids, balls, cnt)
        adj = build_adj(F, balls)
        n = len(F)
        b1, _ = randomized_greedy(adj, n, rng, "random", iters=300)
        b2, _ = randomized_greedy(adj, n, rng, "mindeg", iters=30)
        results.append({"center": c, "R": len(R), "F": n, "bis_rand": b1, "bis_mindeg": b2})
        print(f"center={c} |R|={len(R)} |F|={n} rand_greedy={b1} mindeg={b2} {'<<< IMPROVE' if max(b1,b2)>len(R) else ''}", flush=True)
    print(f"elapsed {time.time()-t0:.1f}s")
    with open(os.path.join(HERE, "outputs", "test_windows_sample.json"), "w") as f:
        json.dump({"results": results}, f, indent=1)


if __name__ == "__main__":
    main()
