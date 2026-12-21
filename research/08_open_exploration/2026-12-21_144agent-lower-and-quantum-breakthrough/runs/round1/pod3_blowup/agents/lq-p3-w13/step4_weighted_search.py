#!/usr/bin/env python3
"""Step 3b: local search / simulated annealing for the weighted independent
set problem on C5 x C7^d with baseR5 catalyst weights.

State: independent set U in C5 x C7^d.  c[v] = number of selected vertices in
the closed neighbourhood N[v] of v (in C5 x C7^d); v is addable iff c[v] == 0.

Usage:
  python step4_weighted_search.py --d 4 --iters 40000 --seed 1 --out run.json
"""
import argparse
import itertools
import json
import os
import time
import numpy as np
import c5lib

HERE = os.path.dirname(os.path.abspath(__file__))
W_BASE = {0: 359, 1: 8, 2: 341, 3: 26, 4: 8}
ROOT = HERE
for _ in range(8):
    ROOT = os.path.dirname(ROOT)
SEED_DIR = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds")


def load_seed(d):
    names = {4: "d4_M108.txt", 5: "d5_M367.txt", 6: "d6_M1118.txt", 7: "d7_M3686.txt", 8: "d8_M12143.txt"}
    if d not in names:
        return None
    pts = []
    with open(os.path.join(SEED_DIR, names[d])) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in line.split()))
    return pts


class WeightedIS:
    def __init__(self, d, tau):
        self.d = d
        self.S7 = 7 ** d
        self.N = 5 * self.S7
        self.tau = tau
        self.weight = [W_BASE[tau[x]] for x in range(5)]
        self.D3 = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)
        self.pw = np.array([7 ** i for i in range(d)], dtype=np.int64)
        self.sel = np.zeros(self.N, dtype=np.uint8)
        self.c = np.zeros(self.N, dtype=np.int16)
        self.S = []
        self.obj = 0

    def decode(self, p):
        x = int(p) // self.S7
        r = int(p) % self.S7
        v = np.empty(self.d, dtype=np.int16)
        for i in range(self.d):
            v[i] = (r // (7 ** i)) % 7
        return x, v

    def nb(self, p):
        """closed-neighbourhood linear indices of vertex p in C5 x C7^d"""
        x, v = self.decode(p)
        nb = (v[None, :] + self.D3) % 7
        loc = nb @ self.pw
        return np.concatenate([loc + ((x - 1) % 5) * self.S7, loc + x * self.S7,
                               loc + ((x + 1) % 5) * self.S7])

    def add(self, p):
        idx = self.nb(p)
        self.c[idx] += 1
        self.sel[p] = 1
        self.S.append(int(p))
        self.obj += self.weight[int(p) // self.S7]

    def remove(self, p):
        idx = self.nb(p)
        self.c[idx] -= 1
        self.sel[p] = 0
        # lazy list deletion
        self.S.remove(int(p))
        self.obj -= self.weight[int(p) // self.S7]

    def greedy_fill(self, order):
        added = 0
        c = self.c
        sel = self.sel
        for p in order:
            p = int(p)
            if sel[p] == 0 and c[p] == 0:
                self.add(p)
                added += 1
        return added

    def force_add_delta(self, p):
        """return (delta, qs) for removing all selected q in N[p] and adding p"""
        idx = self.nb(p)
        qs = idx[self.sel[idx] == 1]
        if len(qs) == 0:
            return self.weight[p // self.S7], qs
        w = self.weight[p // self.S7]
        for q in qs:
            w -= self.weight[int(q) // self.S7]
        return w, qs

    def force_add(self, p, qs):
        for q in list(map(int, qs)):
            self.remove(q)
        self.add(int(p))

    def state_dict(self):
        F = {x: [] for x in range(5)}
        for p in self.S:
            x, v = self.decode(p)
            F[x].append(tuple(int(z) for z in v))
        return F


def search(d, iters, seed, init="seed_multi", T0=120.0, T1=0.5, verbose=True):
    rng = np.random.default_rng(seed)
    tau = c5lib.tau_affine(2, 0)
    st = WeightedIS(d, tau)
    t_start = time.time()

    # initialization: place a known / greedy independent set in the heavy fiber(s)
    seedpts = load_seed(d) if d >= 4 else None
    if init == "empty":
        pass
    elif seedpts is not None and init == "seed_multi":
        # try placing the seed in fiber 0 (weight 359) or fiber 1 (weight 341)
        # here: put seed in fiber 0
        for v in seedpts:
            p = 0 * st.S7 + int(np.array(v, dtype=np.int64) @ st.pw)
            if st.c[p] == 0 and st.sel[p] == 0:
                st.add(p)
    st.greedy_fill(rng.permutation(st.N))
    best_S = list(st.S)
    best_obj = st.obj
    if verbose:
        print(f"d={d} init obj={st.obj} |S|={len(st.S)} fibers={[sum(1 for p in st.S if p//st.S7==x) for x in range(5)]} t={time.time()-t_start:.1f}s", flush=True)

    # simulated annealing with force-add (1-removal+add) moves and random add/remove
    T = T0
    cool = (T1 / T0) ** (1.0 / max(1, iters))
    accepted = 0
    addable = None
    for it in range(iters):
        r = rng.random()
        if r < 0.15 and len(st.S) > 0:
            # random removal
            p = st.S[int(rng.integers(len(st.S)))]
            delta = -st.weight[p // st.S7]
            if delta >= 0 or rng.random() < np.exp(delta / max(T, 1e-9)):
                st.remove(p)
                accepted += 1
        else:
            # target-biased force add
            if rng.random() < 0.5:
                # bias to heavy fibers 0,1
                x = 0 if rng.random() < 0.5 else 1
                u = int(rng.integers(st.S7))
                p = x * st.S7 + u
            else:
                p = int(rng.integers(st.N))
            if st.sel[p] == 1:
                continue
            delta, qs = st.force_add_delta(p)
            if delta > 0 or (delta == 0 and rng.random() < 0.5) or rng.random() < np.exp(delta / max(T, 1e-9)):
                st.force_add(p, qs)
                accepted += 1
        T *= cool
        if st.obj > best_obj:
            best_obj = st.obj
            best_S = list(st.S)
            if verbose:
                print(f"d={d} it={it} NEW BEST obj={best_obj} |S|={len(st.S)} t={time.time()-t_start:.1f}s", flush=True)
        if (it + 1) % max(1, iters // 10) == 0 and verbose:
            print(f"d={d} it={it+1} obj={st.obj} best={best_obj} T={T:.2f} t={time.time()-t_start:.1f}s", flush=True)

    F = {x: [] for x in range(5)}
    for p in best_S:
        x, v = st.decode(p)
        F[x].append(tuple(int(z) for z in v))
    return {"d": d, "tau": [tau[x] for x in range(5)],
            "weights": [W_BASE[tau[x]] for x in range(5)],
            "best_objective": int(best_obj), "fiber_sizes": [len(F[x]) for x in range(5)],
            "F": {str(x): [list(v) for v in F[x]] for x in range(5)},
            "iters": iters, "seed": seed, "init": init,
            "seconds": round(time.time() - t_start, 1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--iters", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--T0", type=float, default=120.0)
    ap.add_argument("--T1", type=float, default=0.5)
    ap.add_argument("--init", default="seed_multi")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    res = search(a.d, a.iters, a.seed, init=a.init, T0=a.T0, T1=a.T1)
    out = a.out or os.path.join(HERE, f"search_d{a.d}_seed{a.seed}.json")
    with open(out, "w") as f:
        json.dump(res, f)
    print(f"d={a.d} best_objective={res['best_objective']} fiber_sizes={res['fiber_sizes']} -> {out}")


if __name__ == "__main__":
    main()
