#!/usr/bin/env python3
"""Fast product-subgroup bad-element counter + simulated annealing."""
from __future__ import annotations
import json
import sys
import time
import numpy as np
from lattice_search import crt_table, subspace_elements


class FastCounter:
    def __init__(self, primes, n, q_need):
        self.primes = tuple(primes)
        self.n = n
        self.q = q_need
        T, n2 = crt_table(self.primes)
        assert n2 == n
        self.Q = np.minimum(T, n - T).astype(np.int16)  # cyc value per CRT residue
        self.R = T.astype(np.int16)  # raw values (to detect zero)
        m = len(self.primes)

    def eval(self, E_list):
        """E_list: list of (N_p,7) residue arrays. Return bad count, size."""
        Ns = [e.shape[0] for e in E_list]
        M = int(np.prod(Ns))
        # build per-coordinate max cyclic via broadcasting over component axes
        cmax = None
        zero_all = None
        for i in range(7):
            idxs = []
            for t, e in enumerate(E_list):
                shp = [1] * len(Ns)
                shp[t] = Ns[t]
                idxs.append(e[:, i].astype(np.intp).reshape(shp))
            idxs = tuple(idxs)
            Qv = self.Q[idxs]  # shape N1 x N2 x ...
            Rv = self.R[idxs]
            # reshape Qv to (M,)
            qv = Qv.reshape(M)
            if cmax is None:
                cmax = qv.copy()
                zero_all = (Rv.reshape(M) == 0)
            else:
                np.maximum(cmax, qv, out=cmax)
                zero_all &= (Rv.reshape(M) == 0)
        good = cmax >= self.q
        bad = int((~good & ~zero_all).sum())
        return bad, M - int(zero_all.sum())


def full_rank_E(G, p, k):
    if k == 0:
        return np.zeros((1, 7), dtype=np.int16)
    E = subspace_elements(G, p)
    if np.unique(E, axis=0).shape[0] != p ** k:
        return None
    return E


def run_anneal(primes, dims, n, q_need, seed=0, iters=100000, T0=0.6, T1=0.02,
               init_Gs=None, print_every=5000):
    rng = np.random.default_rng(seed)
    F = FastCounter(primes, n, q_need)
    m = len(primes)
    if init_Gs is not None:
        Gs = [np.array(g, dtype=np.int16) for g in init_Gs]
        Es = [full_rank_E(Gs[t], primes[t], dims[t]) for t in range(m)]
        cur = F.eval(Es)[0]
    else:
        while True:
            Gs = []
            Es = []
            badok = True
            for p, k in zip(primes, dims):
                if k == 0:
                    Gs.append(np.zeros((0, 7), dtype=np.int16))
                    Es.append(np.zeros((1, 7), dtype=np.int16))
                else:
                    for _ in range(1000):
                        G = rng.integers(0, p, size=(k, 7), dtype=np.int16)
                        E = full_rank_E(G, p, k)
                        if E is not None:
                            Gs.append(G)
                            Es.append(E)
                            break
                    else:
                        badok = False
            if badok:
                break
        cur = F.eval(Es)[0]
    best = (cur, [g.copy() for g in Gs], [e.copy() for e in Es])
    active = [t for t in range(m) if dims[t] > 0]
    t0 = time.time()
    for it in range(iters):
        frac = it / max(1, iters - 1)
        temp = T0 * (T1 / T0) ** frac if T0 > 0 else 0.0
        t = int(rng.choice(active))
        k = dims[t]
        p = primes[t]
        G2 = Gs[t].copy()
        # move: single entry, or row swap, or row addition
        u = rng.random()
        if u < 0.75:
            r = int(rng.integers(k)); c = int(rng.integers(7))
            G2[r, c] = (G2[r, c] + int(rng.integers(1, p))) % p
        elif u < 0.9 and k >= 2:
            r1, r2 = rng.choice(k, size=2, replace=False)
            G2[r2] = (G2[r2] + int(rng.integers(1, p)) * G2[r1]) % p
        else:
            r1, r2 = rng.choice(k, size=2, replace=False) if k >= 2 else (0, 0)
            G2[[r1, r2]] = G2[[r2, r1]]
        E2 = full_rank_E(G2, p, k)
        if E2 is None:
            continue
        Es2 = list(Es)
        Es2[t] = E2
        b = F.eval(Es2)[0]
        if b <= cur or (temp > 0 and rng.random() < np.exp(-(b - cur) / temp)):
            Gs[t] = G2
            Es[t] = E2
            cur = b
            if b < best[0]:
                best = (b, [g.copy() for g in Gs], [e.copy() for e in Es])
                print(f"  it={it} best bad={b} t={time.time()-t0:.1f} temp={temp:.3f}", flush=True)
                if b == 0:
                    return best
    return best


CANDS = {
    "c0": ((2, 3, 7), (0, 4, 2), 42, 12),   # M=3969
    "c1": ((2, 3, 7), (6, 2, 1), 42, 12),   # M=4032
    "c2": ((2, 3, 7), (2, 1, 3), 42, 12),   # M=4116
    "c3": ((2, 3, 7), (1, 7, 0), 42, 12),   # M=4374
    "d35": ((5, 7), (4, 1), 35, 10),          # M=4375
    "d70a": ((2, 5), (5, 3), 70, 20),         # M=4000
    "d70b": ((2, 5, 7), (4, 1, 2), 70, 20),   # M=3920
}

if __name__ == "__main__":
    name = sys.argv[1] if len(sys.argv) > 1 else "c0"
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 100000
    T0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.6
    init = sys.argv[5] if len(sys.argv) > 5 else None
    primes, dims, n, q_need = CANDS[name]
    init_Gs = None
    if init:
        d = json.load(open(init))
        init_Gs = d["Gs"]
    t0 = time.time()
    best = run_anneal(primes, dims, n, q_need, seed=seed, iters=iters, T0=T0, init_Gs=init_Gs)
    print("DONE", name, "seed", seed, "best", best[0], "time", round(time.time() - t0, 1), flush=True)
    out = {"name": name, "seed": seed, "best_bad": int(best[0]),
           "primes": list(primes), "dims": list(dims), "n": n, "q": q_need,
           "Gs": [g.tolist() for g in best[1]]}
    with open(f"latfast_{name}_{seed}.json", "w") as f:
        json.dump(out, f)
