#!/usr/bin/env python3
"""Find 10-column dissociated sets in F7^4 (rare); record |T|."""
import json, sys, time
import numpy as np

N4 = 7 ** 4; POW4 = (7 ** np.arange(4, dtype=np.int64))
CO4 = np.zeros((N4, 4), dtype=np.int64)
_t = np.arange(N4, dtype=np.int64)
for _j in range(4):
    CO4[:, _j] = _t % 7; _t //= 7

def build(rng, ncols=10):
    S = np.zeros(N4, dtype=bool); S[0] = True
    vs = []
    for step in range(ncols):
        comp = np.nonzero(~S)[0]
        if len(comp) == 0:
            return None, S
        Sidx = np.nonzero(S)[0]; Sco = CO4[Sidx]
        v = int(rng.choice(comp)); vco = CO4[v]
        S[((Sco + vco) % 7) @ POW4] = True
        S[((Sco - vco) % 7) @ POW4] = True
        vs.append(v)
    return vs, S

if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    ntries = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    t0 = time.time()
    found = []
    hist = {}
    for t in range(ntries):
        vs, S = build(rng, 10)
        if vs is None:
            continue
        Tsize = int(S.sum())
        hist[Tsize] = hist.get(Tsize, 0) + 1
        found.append({"trial": t, "Tsize": Tsize, "vs": vs})
        print(json.dumps({"trial": t, "Tsize": Tsize, "vs": vs}), flush=True)
        if len(found) >= 10:
            break
    print("tries", ntries, "found", len(found), "elapsed", round(time.time()-t0,1))
    print("hist", hist)
    with open("k6_found10.json", "w") as f:
        json.dump({"found": found, "hist": {str(k): v for k, v in hist.items()},
                   "ntries": ntries, "seed": int(sys.argv[1]) if len(sys.argv) > 1 else 1}, f)
