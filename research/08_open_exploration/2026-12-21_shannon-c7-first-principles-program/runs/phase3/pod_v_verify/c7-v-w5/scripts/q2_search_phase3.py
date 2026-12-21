#!/usr/bin/env python3
"""Phase-3 independent search for large independent sets in Q_H^2.

Q=Q_H for H=<(1,2,3)>, S0=S union {(0,0)} (27 elements).
Q^2 has vertices (x,y) in Z7^2 x Z7^2; (x,y)~(x',y') iff
x-x' in S0 and y-y' in S0 and not equal.  Translation symmetry: any
independent set can be translated so it contains (0,0).  All other members
must lie in G_allowed = {(x,y)!=(0,0): x notin S0 or y notin S0}, |G|=1672.
Thus alpha(Q^2)=1+alpha(G_allowed); target 27 <=> independent 26-set in G.
Heuristics: vectorised random greedy + iterated local search (remove/refill).
"""
from __future__ import annotations
import argparse, itertools, json, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
LINES = [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5) if (b * c) % 7 in (1, 6)]
D3 = [x for x in itertools.product((6, 0, 1), repeat=3) if any(x)]


def pi(x, B):
    return ((x[1] - x[0] * B[1]) % 7, (x[2] - x[0] * B[2]) % 7)


def get_S0(B=(1, 2, 3)):
    return set(sorted({pi(d, B) for d in D3})) | {(0, 0)}


def build_allowed(S0):
    allowed = []
    for x in itertools.product(range(7), repeat=2):
        for y in itertools.product(range(7), repeat=2):
            if x == (0, 0) and y == (0, 0):
                continue
            if x not in S0 or y not in S0:
                allowed.append((x, y))
    n = len(allowed)
    C = np.zeros((n, n), dtype=bool)  # conflict incl diagonal
    for i, (x, y) in enumerate(allowed):
        C[i, i] = True
        for j in range(i + 1, n):
            x2, y2 = allowed[j]
            dx = tuple((x2[k] - x[k]) % 7 for k in range(2))
            dy = tuple((y2[k] - y[k]) % 7 for k in range(2))
            if dx in S0 and dy in S0:
                C[i, j] = C[j, i] = True
    return allowed, C


def greedy(rng, C, order=None):
    n = C.shape[0]
    blocked = np.zeros(n, dtype=bool)
    chosen = []
    while True:
        avail = np.flatnonzero(~blocked)
        if len(avail) == 0:
            break
        v = int(avail[rng.integers(len(avail))])
        chosen.append(v)
        blocked |= C[v]
    return chosen


def refill(rng, C, chosen):
    n = C.shape[0]
    blocked = np.zeros(n, dtype=bool)
    for v in chosen:
        blocked |= C[v]
    out = list(chosen)
    while True:
        avail = np.flatnonzero(~blocked)
        if len(avail) == 0:
            break
        v = int(avail[rng.integers(len(avail))])
        out.append(v)
        blocked |= C[v]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trials", type=int, default=3000)
    ap.add_argument("--ils", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    S0 = get_S0()
    allowed, C = build_allowed(S0)
    n = len(allowed)
    deg = C.sum(1) - 1
    print(f"allowed={n} avg_degree={deg.mean():.2f} target independent in G_allowed=26 (total alpha Q^2=27)", flush=True)
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    best = []
    best_size = 0
    sizes = {}
    # random greedy phase
    for t in range(args.trials):
        s = greedy(rng, C)
        sizes[len(s)] = sizes.get(len(s), 0) + 1
        if len(s) > best_size:
            best_size = len(s); best = s[:]
            print(f"  greedy trial {t}: best {best_size} total={1+best_size} time={time.time()-t0:.2f}", flush=True)
    print(f"greedy done trials={args.trials} size_distribution={sizes} best={best_size} total={1+best_size} time={time.time()-t0:.2f}", flush=True)
    # iterated local search: perturb best/current, refill, accept >= current
    cur = best[:]
    cur_size = best_size
    for it in range(args.ils):
        k = int(rng.integers(1, max(2, min(6, len(cur) + 1))))
        if len(cur) <= k:
            base = []
        else:
            keep = rng.choice(len(cur), size=len(cur) - k, replace=False)
            base = [cur[int(i)] for i in keep]
        cand = refill(rng, C, base)
        if len(cand) >= cur_size:
            cur = cand; cur_size = len(cand)
        if len(cand) > best_size:
            best_size = len(cand); best = cand[:]
            print(f"  ILS iter {it}: best {best_size} total={1+best_size} time={time.time()-t0:.2f}", flush=True)
        # occasional restart
        if it % 5000 == 4999:
            cur = best[:]; cur_size = best_size
    print(f"ILS done best={best_size} total={1+best_size} time={time.time()-t0:.2f}", flush=True)
    # verify best in Q^2 directly: points = (0,0,0,0) plus allowed points
    pts = [((0, 0), (0, 0))] + [allowed[i] for i in best]
    assert len({(p[0], p[1]) for p in pts}) == len(pts)
    bad = []
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            dx = tuple((pts[i][0][k] - pts[j][0][k]) % 7 for k in range(2))
            dy = tuple((pts[i][1][k] - pts[j][1][k]) % 7 for k in range(2))
            if dx in S0 and dy in S0:
                bad.append((i, j))
    print(f"direct Q^2 verification: size={len(pts)} bad_pairs={len(bad)}", flush=True)
    out = {"seed": args.seed, "trials": args.trials, "ils": args.ils, "target": 26,
           "best_G_size": int(best_size), "best_Q2_total": int(1 + best_size),
           "witness_allowed_indices": [int(x) for x in best],
           "witness_Q2_points": [[list(p[0]), list(p[1])] for p in pts],
           "bad_pairs": bad, "size_distribution_greedy": {str(k): v for k, v in sorted(sizes.items())},
           "seconds": time.time() - t0,
           "allowed": [[list(p[0]), list(p[1])] for p in allowed]}
    with open(os.path.join(W5, "outputs", f"q2_search_phase3_seed{args.seed}.json"), "w") as f:
        json.dump(out, f)
    print("saved q2_search_phase3_seed%d.json" % args.seed)


if __name__ == "__main__":
    main()
