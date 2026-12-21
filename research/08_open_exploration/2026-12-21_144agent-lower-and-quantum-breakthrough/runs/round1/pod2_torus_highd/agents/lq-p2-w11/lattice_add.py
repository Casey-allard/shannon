#!/usr/bin/env python3
"""Generic additive-product subgroup counter and annealer.

H <= Z_n^7 is a product of components; component t is the F_p-rowspace of a
generator matrix G_t (k_t x 7), embedded into Z_n by multiplying by m_t.
Combined element coordinate: sum_t m_t * r_t  (mod n).
"""
from __future__ import annotations
import json
import sys
import time
import numpy as np
from lattice_search import subspace_elements


class AddCounter:
    def __init__(self, n, q_need, mults):
        self.n = n
        self.q = q_need
        self.mults = [int(m) % n for m in mults]

    def eval(self, E_list):
        Ns = [e.shape[0] for e in E_list]
        M = int(np.prod(Ns))
        X = None
        for t, e in enumerate(E_list):
            shp = [1] * len(Ns)
            shp[t] = Ns[t]
            arr = (e.astype(np.int32) * self.mults[t]).reshape(shp + [7])
            X = arr if X is None else X + arr
        X = np.mod(X, self.n).reshape(M, 7).astype(np.int16)
        cyc = np.minimum(X, self.n - X).astype(np.int16)
        good = (cyc >= self.q).any(axis=1)
        iszero = (X == 0).all(axis=1)
        bad = int((~good & ~iszero).sum())
        return bad, M - int(iszero.sum())


def full_rank_E(G, p, k):
    if k == 0:
        return np.zeros((1, 7), dtype=np.int16)
    E = subspace_elements(G, p)
    if np.unique(E, axis=0).shape[0] != p ** k:
        return None
    return E


def anneal(n, q_need, mults, ps, dims, seed=0, iters=60000, T0=0.8, T1=0.02,
           init_Gs=None):
    rng = np.random.default_rng(seed)
    F = AddCounter(n, q_need, mults)
    m = len(ps)
    while True:
        Gs = []
        Es = []
        ok = True
        for p, k in zip(ps, dims):
            if k == 0:
                Gs.append(np.zeros((0, 7), dtype=np.int16))
                Es.append(np.zeros((1, 7), dtype=np.int16))
            else:
                placed = False
                for _ in range(1000):
                    G = rng.integers(0, p, size=(k, 7), dtype=np.int16)
                    E = full_rank_E(G, p, k)
                    if E is not None:
                        Gs.append(G); Es.append(E); placed = True; break
                if not placed:
                    ok = False
                    break
        if ok:
            break
    cur = F.eval(Es)[0]
    best = (cur, [g.copy() for g in Gs])
    active = [t for t in range(m) if dims[t] > 0]
    t0 = time.time()
    for it in range(iters):
        frac = it / max(1, iters - 1)
        temp = T0 * (T1 / T0) ** frac if T0 > 0 else 0.0
        t = int(rng.choice(active))
        k = dims[t]
        p = ps[t]
        G2 = Gs[t].copy()
        u = rng.random()
        if u < 0.75:
            r = int(rng.integers(k)); c = int(rng.integers(7))
            G2[r, c] = (G2[r, c] + int(rng.integers(1, p))) % p
        elif u < 0.9 and k >= 2:
            r1, r2 = rng.choice(k, size=2, replace=False)
            G2[r2] = (G2[r2] + int(rng.integers(1, p)) * G2[r1]) % p
        elif k >= 2:
            r1, r2 = rng.choice(k, size=2, replace=False)
            G2[[r1, r2]] = G2[[r2, r1]]
        E2 = full_rank_E(G2, p, k)
        if E2 is None:
            continue
        Es2 = list(Es); Es2[t] = E2
        b = F.eval(Es2)[0]
        if b <= cur or (temp > 0 and rng.random() < np.exp(-(b - cur) / temp)):
            Gs[t] = G2; Es[t] = E2; cur = b
            if b < best[0]:
                best = (b, [g.copy() for g in Gs])
                print(f"  it={it} best bad={b} t={time.time()-t0:.1f} temp={temp:.3f}", flush=True)
                if b == 0:
                    return best
    return best


# candidate definitions: (n, q_need, mults, ps, dims)
CANDS = {
    "d70a": (70, 20, [35, 14], (2, 5), (5, 3)),      # M=4000, n=70=2*5*7, H7=0
    "d70b": (70, 20, [35, 14, 50], (2, 5, 7), (4, 1, 2)),  # M=3920
    "e63": (63, 18, [21, 36], (3, 7), (4, 2)),       # M=3969, H9 elementary order81
    "e63b": (63, 18, [21, 36], (3, 7), (2, 4)),      # M=3^2*7^4=21609 too big -> skip
}

if __name__ == "__main__":
    name = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 50000
    T0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.8
    n, q_need, mults, ps, dims = CANDS[name]
    if name == "e63b":
        sys.exit(0)
    t0 = time.time()
    best = anneal(n, q_need, mults, ps, dims, seed=seed, iters=iters, T0=T0)
    print("DONE", name, "seed", seed, "best", best[0], "time", round(time.time() - t0, 1), flush=True)
    with open(f"latadd_{name}_{seed}.json", "w") as f:
        json.dump({"name": name, "seed": seed, "best_bad": int(best[0]), "n": n,
                   "q": q_need, "mults": mults, "ps": list(ps), "dims": list(dims),
                   "Gs": [g.tolist() for g in best[1]]}, f)
