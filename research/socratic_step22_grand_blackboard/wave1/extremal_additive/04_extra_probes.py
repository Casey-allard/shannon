#!/usr/bin/env python3
"""Extra sum-product probes: h-fold sumsets/products, hyperplane concentration, S+B coverage, decomposition."""
import json, time, collections, math
import numpy as np
import sp_common as C

OUT = C.SIT + '/04_extra_probes_result.json'

def factor(n):
    f = []; d = 2
    while d*d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: f.append(n)
    return f

def build_logs(F):
    N = F.N; order = N-1
    pf = factor(order)
    def mul(a, b):
        c = C.pmul(list(F.T[a]), list(F.T[b]))
        r = C.pmod(c, F.mod) if any(c) else [0]
        r = r + [0]*(F.d-len(r))
        return F.idx(r)
    for g in range(1, N):
        ok = True
        for p in pf:
            x = g; e = order // p; v = 1
            # v = g^e mod f
            # use binary exponent via mul
            v = 1; b = g; ee = e
            while ee:
                if ee & 1: v = mul(v, b)
                b = mul(b, b); ee >>= 1
            if v == 1: ok = False; break
        if ok:
            gen = g; break
    exp = [0]*order; log = [0]*N
    x = 1
    for i in range(order):
        exp[i] = x; log[x] = i; x = mul(x, gen)
    return exp, log, gen

def main():
    out = {}
    for d in [2,3,4,5]:
        S = C.word_indices(d); F = C.Field(d).build(); N = F.N; k = len(S)
        t0 = time.time()
        exp, log, gen = build_logs(F)
        def fmul(a, b):
            if a == 0 or b == 0: return 0
            return exp[(log[a] + log[b]) % (N-1)]
        # 2S, 3S
        S2 = set(); P2 = set()
        for a in S:
            for b in S:
                S2.add(F.add(a, b)); P2.add(fmul(a, b))
        S3 = set(); P3 = set()
        for a in S2:
            for b in S: S3.add(F.add(a, b))
        for a in P2:
            for b in S: P3.add(fmul(a, b))
        # S+B coverage: B = {0,1,6}^d
        import itertools
        cov = set()
        for a in S:
            ta = F.T[a]
            for b in itertools.product([0,1,6], repeat=d):
                cov.add(F.idx([(ta[i]+b[i]) % 7 for i in range(d)]))
        # hyperplane concentration via numpy: for all u in F7^d\{0}: max_c #{s: u.s = c}
        # do via dot products: use F7 dot. iterate u, vectorize over S
        T = np.array(F.T, dtype=np.int8)[S]  # k x d
        best = 0; bestu = None
        # all u in F7^d; small enough for d<=5? 16807*367 operations vectorized per u => 6M ok in numpy loop ~ maybe 1-2s
        import itertools as it
        us = list(it.product(range(7), repeat=d))
        U = np.array(us, dtype=np.int8)
        # batches to avoid memory blow: for d=5 U is 16807 x 5
        for i in range(0, len(U), 1024):
            Ub = U[i:i+1024]
            vals = (Ub.astype(np.int16) @ T.T.astype(np.int16)) % 7
            for r in range(vals.shape[0]):
                c = np.bincount(vals[r], minlength=7).max()
                if c > best: best = int(c); bestu = Ub[r].tolist()
        rec = dict(d=d, k=k, N=N, S2=len(S2), S3=len(S3), P2=len(P2), P3=len(P3),
                   cov_S_plus_B=len(cov), cov_frac=len(cov)/N,
                   max_hyperplane=best, max_hyperplane_frac=best/k, maxu=bestu,
                   exp_hyper=7.0**(1) if False else None,
                   secs=round(time.time()-t0,1))
        out[str(d)] = rec
        print(json.dumps(rec), flush=True)
    json.dump(out, open(OUT, 'w'), indent=1)

if __name__ == '__main__': main()
