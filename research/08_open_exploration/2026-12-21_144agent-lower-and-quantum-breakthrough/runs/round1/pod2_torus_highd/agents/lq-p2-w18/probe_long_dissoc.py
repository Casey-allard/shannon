#!/usr/bin/env python3
"""How long can a dissociated set in F7^5 grow? Record S_i sizes at each step."""
import json, sys, time
import numpy as np

N5 = 7 ** 5; POW5 = (7 ** np.arange(5, dtype=np.int64))
CO5 = np.zeros((N5, 5), dtype=np.int64)
_t = np.arange(N5, dtype=np.int64)
for _j in range(5):
    CO5[:, _j] = _t % 7; _t //= 7

def grow(rng, maxcols=15, C=1):
    S = np.zeros(N5, dtype=bool); S[0] = True
    vs = []; sizes = [1]
    for step in range(maxcols):
        comp = np.nonzero(~S)[0]
        if len(comp) == 0:
            break
        Sidx = np.nonzero(S)[0]; Sco = CO5[Sidx]
        if C == 1:
            v = int(rng.choice(comp))
        else:
            cand = comp[rng.choice(len(comp), size=min(len(comp), C), replace=False)]
            best = None; bestv = None
            for vv in cand:
                vv = int(vv); vco = CO5[vv]
                add = ((Sco + vco) % 7) @ POW5
                sub = ((Sco - vco) % 7) @ POW5
                val = int(S.sum() + (~S[add]).sum() + (~S[sub]).sum())
                if best is None or val < best:
                    best = val; bestv = vv
            v = bestv
        vco = CO5[v]
        S[((Sco + vco) % 7) @ POW5] = True
        S[((Sco - vco) % 7) @ POW5] = True
        vs.append(v); sizes.append(int(S.sum()))
    return vs, sizes

if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 42
    ntries = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    C = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = np.random.default_rng(seed)
    best = None
    for t in range(ntries):
        t0 = time.time()
        vs, sizes = grow(rng, 15, C=C)
        rec = {"t": t, "len": len(vs), "sizes": sizes, "elapsed": round(time.time()-t0,2)}
        print(json.dumps(rec), flush=True)
        if best is None or len(vs) > len(best[0]) or (len(vs)==len(best[0]) and sizes[-1] < best[1][-1]):
            best = (vs, sizes)
        if len(vs) >= 14:
            break
    print("BEST len", len(best[0]), "sizes", best[1], "vs", best[0])
    with open("long_dissoc_best.json", "w") as f:
        json.dump({"vs": best[0], "sizes": best[1], "seed": seed, "C": C}, f)
