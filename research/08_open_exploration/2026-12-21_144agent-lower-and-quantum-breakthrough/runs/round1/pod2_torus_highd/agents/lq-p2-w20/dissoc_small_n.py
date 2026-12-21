#!/usr/bin/env python3
"""Greedy + beam search for large dissociated sets in F_7^n (n=3,4)."""
import numpy as np, json, time, sys

def setup(n):
    G = 7**n
    POW = 7**np.arange(n, dtype=np.int64)
    t = np.arange(G, dtype=np.int64)
    DIG = np.zeros((G, n), dtype=np.int16)
    for j in range(n):
        DIG[:, j] = t % 7; t //= 7
    return G, POW, DIG

def search(n, target, seed=0, beam_width=200, cap=400):
    G, POW, DIG = setup(n)
    def enc(Y): return Y @ POW
    rng = np.random.default_rng(seed)
    def shift(D, cd):
        idx = np.flatnonzero(D)
        out = np.zeros(G, dtype=bool)
        out[enc((DIG[idx] + cd) % 7)] = True
        return out
    def expand(D, c):
        cd = DIG[c].astype(np.int16)
        return D | shift(D, cd) | shift(D, (-cd) % 7)
    # random greedy to some level, then beam
    states = []
    seen = set()
    t0 = time.time()
    for s in range(2000):
        D = np.zeros(G, dtype=bool); D[0] = True
        cols = []
        while len(cols) < target - 3 and True:
            miss = np.flatnonzero(~D)
            if miss.size == 0: break
            c = int(miss[rng.integers(miss.size)])
            D = expand(D, c); cols.append(c)
        if len(cols) < target - 3: continue
        key = D.tobytes()
        if key in seen: continue
        seen.add(key); states.append((D, tuple(cols)))
    print("n", n, "target", target, "initial states", len(states), flush=True)
    states = states[:beam_width]
    while True:
        lvl = len(states[0][1]) if states else 0
        if lvl >= target:
            break
        new = {}
        for D, cols in states:
            miss = np.flatnonzero(~D)
            if miss.size == 0: continue
            cand = miss if miss.size <= cap else miss[rng.choice(miss.size, size=cap, replace=False)]
            for c in cand:
                Dn = expand(D, int(c))
                key = Dn.tobytes()
                if key in new: continue
                new[key] = (Dn, cols + (int(c),))
        if not new:
            print("n", n, "stuck at", lvl, flush=True); break
        items = sorted(new.values(), key=lambda x: -int((~x[0]).sum()))[:beam_width]
        states = items
        print("n", n, "lvl", lvl+1, "states", len(new), "missing max", int((~states[0][0]).sum()),
              "min", int((~states[-1][0]).sum()), "elapsed", round(time.time()-t0,1), flush=True)
        if lvl + 1 >= target:
            cols = list(states[0][1])
            # verify dissociated
            S = np.zeros(1, dtype=np.int64)
            for c in cols:
                S = np.concatenate([S, enc((DIG[S] + DIG[c]) % 7)])
            ok = np.unique(S).size == S.size
            return {"n": n, "cols": cols, "ok": bool(ok), "size": len(cols), "elapsed": round(time.time()-t0,2)}
    return {"n": n, "cols": None, "size": 0, "elapsed": round(time.time()-t0,2)}

if __name__ == "__main__":
    n = int(sys.argv[1]); target = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv)>3 else 0
    res = search(n, target, seed=seed)
    print(json.dumps(res))
    with open(f"dissoc_small_n{n}_out.json", "w") as f: json.dump(res, f, indent=1)
