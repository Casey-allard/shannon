#!/usr/bin/env python3
"""Independent-set local search on the 6550-vertex addable cavity (coset 262)
of the d10 M=134753 canonical-PS witness.

Methods: many randomized greedy maximal independent sets + iterated local
search (destroy-refill / force-add moves with plateau acceptance) + exact
1-for-2 improvement sweeps.  All conflict data from cavity262.npz.

Usage: python3 -B -W error cavity_mis_ls.py [--seconds 60] [--rng 1] [--out cavity_mis_ls.json]
"""
import argparse
import json
import time
from pathlib import Path
import numpy as np

AGENT_DIR = Path(__file__).resolve().parent


def load_graph():
    data = np.load(AGENT_DIR / "cavity262.npz")
    n = len(data["add0"])
    edges = data["edges"]
    adj = [[] for _ in range(n)]
    for a, b in edges.tolist():
        adj[a].append(b)
        adj[b].append(a)
    closed = [[i] + adj[i] for i in range(n)]
    offs = np.zeros(n + 1, dtype=np.int64)
    for i in range(n):
        offs[i + 1] = offs[i] + len(closed[i])
    flat = np.empty(int(offs[-1]), dtype=np.int32)
    for i in range(n):
        flat[offs[i]:offs[i + 1]] = closed[i]
    return n, adj, closed, offs, flat, data


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--rng", type=int, default=1)
    ap.add_argument("--out", default="cavity_mis_ls.json")
    args = ap.parse_args()
    rng = np.random.default_rng(args.rng)
    t0 = time.time()
    n, adj, closed, offs, flat, data = load_graph()
    print("n", n, "closed entries", len(flat), "seconds", round(time.time() - t0, 2))

    def new_state():
        return np.zeros(n, dtype=bool), np.zeros(n, dtype=np.int16)

    def add_v(S, cnt, v):
        S[v] = True
        cnt[flat[offs[v]:offs[v + 1]]] += 1

    def remove_v(S, cnt, v):
        S[v] = False
        cnt[flat[offs[v]:offs[v + 1]]] -= 1

    def refill(S, cnt, rng, max_add=None):
        added = []
        while True:
            cand = np.flatnonzero((cnt == 0) & (~S))
            if len(cand) == 0:
                break
            v = int(cand[rng.integers(len(cand))])
            add_v(S, cnt, v)
            added.append(v)
        return added

    # ---- phase 1: random greedy constructions ----
    best = np.zeros(n, dtype=bool)
    best_sz = 0
    n_greedy = 0
    t1 = time.time()
    while time.time() - t1 < min(args.seconds * 0.25, 15.0):
        S, cnt = new_state()
        refill(S, cnt, rng)
        sz = int(S.sum())
        n_greedy += 1
        if sz > best_sz:
            best_sz = sz
            best = S.copy()
            print(f"greedy {n_greedy}: best {best_sz} t={time.time()-t0:.1f}")
    print("random greedy done:", n_greedy, "constructions; best", best_sz)

    # ---- phase 2: ILS on incumbent ----
    S = best.copy()
    cnt = np.zeros(n, dtype=np.int16)
    for v in np.flatnonzero(S).tolist():
        add_v(S, cnt, v)
    cur_sz = best_sz
    it = 0
    t2 = time.time()
    while time.time() - t2 < args.seconds:
        it += 1
        mode = it % 3
        if mode == 0:
            # destroy k random selected vertices
            k = int(rng.integers(2, 40))
            sel = np.flatnonzero(S)
            if cur_sz < 2:
                continue
            rem = rng.choice(sel, size=min(k, cur_sz), replace=False)
            for v in rem.tolist():
                remove_v(S, cnt, v)
            added = refill(S, cnt, rng)
            newsz = cur_sz - len(rem) + len(added)
            if newsz >= cur_sz:
                if newsz > best_sz:
                    best_sz = newsz
                    best = S.copy()
                    print(f"ILS it {it}: NEW BEST {best_sz} t={time.time()-t0:.1f}")
                cur_sz = newsz
            else:
                for v in added:
                    remove_v(S, cnt, v)
                for v in rem.tolist():
                    add_v(S, cnt, v)
        else:
            # force-add a random non-selected, low-conflict vertex
            free = np.flatnonzero(~S)
            c = cnt[free]
            if len(free) == 0:
                continue
            # prefer w with small cnt (1 or 2)
            w = int(free[rng.integers(len(free))])
            if cnt[w] > 6 and rng.random() < 0.8:
                continue
            conflicts = [v for v in adj[w] if S[v]]
            for v in conflicts:
                remove_v(S, cnt, v)
            add_v(S, cnt, w)
            added = refill(S, cnt, rng)
            newsz = cur_sz - len(conflicts) + 1 + len(added)
            if newsz >= cur_sz:
                if newsz > best_sz:
                    best_sz = newsz
                    best = S.copy()
                    print(f"ILS force it {it}: NEW BEST {best_sz} t={time.time()-t0:.1f}")
                cur_sz = newsz
            else:
                for v in added:
                    remove_v(S, cnt, v)
                remove_v(S, cnt, w)
                for v in conflicts:
                    add_v(S, cnt, v)
    print("ILS done iters", it, "best", best_sz)

    # ---- phase 3: exact 1-for-2 sweep on best ----
    S = best.copy()
    cnt = np.zeros(n, dtype=np.int16)
    for v in np.flatnonzero(S).tolist():
        add_v(S, cnt, v)
    improved = True
    sweeps = 0
    while improved and time.time() - t0 < args.seconds * 3:
        improved = False
        sweeps += 1
        for s in np.flatnonzero(S).tolist():
            remove_v(S, cnt, s)
            cand = np.flatnonzero((cnt == 0) & (~S))
            # find a nonadjacent pair among cand
            found = None
            if len(cand) >= 2:
                # adjacency check: use closed sets? build candidate adjacency via flat
                candset = set(cand.tolist())
                for a in cand.tolist():
                    nbrs_a = set(closed[a].tolist())
                    others = [b for b in cand.tolist() if b > a]
                    if others:
                        # vectorized: check none in closed[a]
                        oa = np.array(others, dtype=np.int32)
                        ok = ~np.isin(oa, list(nbrs_a)) if False else None
                        # np.isin with list works
                        poss = oa[~np.isin(oa, np.fromiter(nbrs_a, dtype=np.int32))]
                        if len(poss):
                            found = (a, int(poss[0]))
                            break
            if found is not None:
                a, b = found
                add_v(S, cnt, a)
                add_v(S, cnt, b)
                best_sz += 1
                improved = True
                print(f"1-for-2 improved to {best_sz} t={time.time()-t0:.1f}")
                break
            else:
                add_v(S, cnt, s)
    best = S.copy()
    print("1-for-2 sweeps", sweeps, "final best", int(best.sum()),
          "seconds", round(time.time() - t0, 1))

    sel = np.flatnonzero(best)
    # verify independence
    selset = set(sel.tolist())
    bad = 0
    for a, b in data["edges"].tolist():
        if a in selset and b in selset:
            bad += 1
    print("verification: selected", len(sel), "internal conflicts", bad)
    out = {
        "rng": args.rng, "seconds": args.seconds,
        "greedy_constructions": n_greedy, "ils_iters": it,
        "best": int(best.sum()), "internal_conflicts": bad,
        "selected_local_indices": sel.tolist(),
        "selected_5d": data["digits"][sel].tolist(),
        "selected_add0": data["add0"][sel].tolist(),
    }
    (AGENT_DIR / args.out).write_text(json.dumps(out, separators=(",", ":")))
    print("wrote", args.out)


if __name__ == "__main__":
    main()
