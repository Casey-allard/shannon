#!/usr/bin/env python3
"""Can we build 11 columns in F7^n with no nontrivial {-1,0,1} relation?
Greedy ternary-sum-set growth: S_0={0}; add v not in S; S <- S u (S+v) u (S-v).
Zero has unique representation iff all chosen v avoid S. Success at n_columns=11."""
import itertools, sys, time, json
import numpy as np

def attempt(n, ncols, rng, choose="random"):
    N = 7 ** n
    POW = (7 ** np.arange(n, dtype=np.int64))
    idx = np.arange(N, dtype=np.int64)
    coords = np.zeros((N, n), dtype=np.int64)
    tmp = idx.copy()
    for j in range(n):
        coords[:, j] = tmp % 7
        tmp //= 7
    S = np.zeros(N, dtype=bool); S[0] = True
    vs = []
    for step in range(ncols):
        comp = np.nonzero(~S)[0]
        if len(comp) == 0:
            return False, vs
        Sidx = np.nonzero(S)[0]
        Sco = coords[Sidx]
        if choose == "random":
            v = int(rng.choice(comp))
        elif choose == "best":
            cand = comp[rng.choice(len(comp), size=min(len(comp), 12), replace=False)]
            best = None; bestv = None
            for vv in cand:
                vv = int(vv)
                vco = coords[vv]
                add = ((Sco + vco) % 7) @ POW
                sub = ((Sco - vco) % 7) @ POW
                val = int(S.sum() + (~S[add]).sum() + (~S[sub]).sum())
                if best is None or val < best:
                    best = val; bestv = vv
            v = bestv
        vco = coords[v]
        S[((Sco + vco) % 7) @ POW] = True
        S[((Sco - vco) % 7) @ POW] = True
        vs.append(v)
    return True, vs

if __name__ == "__main__":
    for n in [4, 5]:
        rng = np.random.default_rng(100 + n)
        t0 = time.time()
        best = 0; found = None; cnt = 0
        trials = 200 if n == 5 else 400
        for t in range(trials):
            ok, vs = attempt(n, 11, rng, choose="best" if n == 5 else "random")
            best = max(best, len(vs))
            if ok:
                found = vs
                break
            cnt += 1
        print(json.dumps({"n": n, "trials": cnt + 1, "best_len": best, "found": found,
                          "elapsed": round(time.time() - t0, 2)}), flush=True)
