#!/usr/bin/env python3
"""Hill-climb / simulated annealing for squarefree-modulus lattice packings."""
from __future__ import annotations
import itertools
import json
import sys
import time
import numpy as np
from lattice_search import crt_table, subspace_elements, bad_count_multi

TAB_CACHE = {}


def eval_state(Gs, primes, dims, n, q_need):
    E_list = []
    ok = True
    for p, k, G in zip(primes, dims, Gs):
        if k == 0:
            E_list.append(np.zeros((1, 7), dtype=np.int16))
        else:
            E = subspace_elements(G, p)
            if np.unique(E, axis=0).shape[0] != p ** k:
                return None, None
            E_list.append(E)
    b, nz = bad_count_multi(E_list, primes, n, q_need)
    return b, E_list


def run(primes, dims, n, q_need, seed=0, iters=30000, T0=0.0, target_size=None,
        init_Gs=None, verbose_every=1000):
    global TAB_CACHE
    TAB_CACHE[(primes)] = crt_table(primes)
    # bad_count_multi uses lattice_search.TAB_CACHE
    import lattice_search as ls
    ls.TAB_CACHE[tuple(primes)] = crt_table(primes)
    rng = np.random.default_rng(seed)
    while True:
        Gs = []
        for p, k in zip(primes, dims):
            if k == 0:
                Gs.append(np.zeros((0, 7), dtype=np.int16))
            else:
                while True:
                    G = rng.integers(0, p, size=(k, 7), dtype=np.int16)
                    E = subspace_elements(G, p)
                    if np.unique(E, axis=0).shape[0] == p ** k:
                        Gs.append(G)
                        break
        cur, _ = eval_state(Gs, primes, dims, n, q_need)
        if cur is not None:
            break
    best = (cur, [g.copy() for g in Gs])
    t0 = time.time()
    for it in range(iters):
        temp = T0 * (1.0 - it / max(1, iters)) if T0 > 0 else 0.0
        comp = [t for t in range(len(primes)) if dims[t] > 0]
        t = int(rng.choice(comp))
        G2 = Gs[t].copy()
        r = int(rng.integers(dims[t]))
        c = int(rng.integers(7))
        v = int(rng.integers(primes[t]))
        if v == G2[r, c]:
            continue
        G2[r, c] = v
        cand = Gs[:]
        cand[t] = G2
        b, _ = eval_state(cand, primes, dims, n, q_need)
        if b is None:
            continue
        if b <= cur or (temp > 0 and rng.random() < np.exp(-(b - cur) / temp)):
            Gs, cur = cand, b
            if b < best[0]:
                best = (b, [g.copy() for g in Gs])
                print(f"  it={it} best bad={b} t={time.time()-t0:.1f}", flush=True)
                if b == 0:
                    return best, Gs
        if verbose_every and it % verbose_every == 0:
            print(f"  it={it} cur={cur} best={best[0]} t={time.time()-t0:.1f}", flush=True)
        if T0 > 0 and it % 2000 == 1999:
            # reheating
            pass
    return best, Gs


if __name__ == "__main__":
    cands = {
        "c0": ((2, 3, 7), (0, 4, 2), 42, 12),   # M=3969
        "c1": ((2, 3, 7), (6, 2, 1), 42, 12),   # M=4032
        "c2": ((2, 3, 7), (2, 1, 3), 42, 12),   # M=4116
    }
    name = sys.argv[1] if len(sys.argv) > 1 else "c0"
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
    T0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5
    primes, dims, n, q_need = cands[name]
    best, Gs = run(primes, dims, n, q_need, seed=seed, iters=iters, T0=T0)
    print("DONE", name, "seed", seed, "best bad", best[0], flush=True)
    out = {"name": name, "seed": seed, "best_bad": int(best[0]),
           "primes": list(primes), "dims": list(dims), "n": n, "q": q_need,
           "Gs": [g.tolist() for g in best[1]]}
    with open(f"lat_local_{name}_{seed}.json", "w") as f:
        json.dump(out, f)
