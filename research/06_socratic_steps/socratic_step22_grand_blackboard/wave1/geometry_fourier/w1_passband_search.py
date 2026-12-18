#!/usr/bin/env python3
"""Local search for max null-cone Fourier mass P_null over independent sets of C7^d (d=3,4).
Also gauges whether the BCK pass-band criterion (P_null < 1-(theta/7)^d for large codes) survives."""
import json, os, math, random, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
THETA = 3.3176672073940954

def cls(v): return min(v % 7, (-v) % 7)

def make_tables(d):
    n = 7**d
    coords = [tuple((i//(7**k))%7 for k in range(d)) for i in range(n)]
    # adjacency: all coords differ <=1, not all equal
    adj = [0]*n
    for i in range(n):
        ci=coords[i]; m=0
        for j in range(n):
            if i==j: continue
            cj=coords[j]
            if all(cls(ci[k]-cj[k])<=1 for k in range(d)): m |= 1<<j
        adj[i]=m
    # null-cone mask (some coord |.|=3)
    isnull = np.array([any(cls(c)==3 for c in coords[i]) for i in range(n)], dtype=bool)
    return n, coords, adj, isnull

def pnull_from_set(S, n, isnull):
    f = np.zeros(n); f[list(S)] = 1.0
    F = np.fft.fftn(f.reshape([7]*max(1,1)))  # placeholder replaced below
    return f

def fast_pnull(S, d, n, isnull):
    f = np.zeros(n); f[list(S)] = 1.0
    F = np.fft.fftn(f.reshape([7]*d)).ravel()
    P = np.abs(F)**2
    return float(P[isnull].sum()/(n*len(S)))

def greedy_independent(n, adj, rng, target=None):
    order = list(range(n)); rng.shuffle(order)
    S = set(); blocked = 0
    for v in order:
        if not (blocked >> v) & 1:
            S.add(v); blocked |= (1<<v) | adj[v]
            if target and len(S)>=target: break
    return S

def local_search(d, iters=20000, restarts=6, seed=0):
    n, coords, adj, isnull = make_tables(d)
    rng = random.Random(seed)
    best = (0.0, None)
    thresh = 1.0 - (THETA/7)**d
    for r in range(restarts):
        if r == 0:
            S = set()  # start empty; add greedily by P_null gain
        elif r == 1:
            import json as J
            # start from exact optimum if available
            fn = {3:'witness_k3_33.json',4:'witness_k4_108.json',5:'witness_k5_367.json'}.get(d)
            if fn:
                w = J.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/'+fn))['words']
                S = set(sum(int(w[i][k])*7**k for k in range(d)) for i in range(len(w)))
            else: S = greedy_independent(n, adj, rng)
        else:
            S = greedy_independent(n, adj, rng)
        cur = fast_pnull(S, d, n, isnull) if S else 0.0
        T0 = 0.01
        for it in range(iters):
            T = T0 * (1 - it/iters) + 1e-6
            # propose: remove a random element then add random allowed, or add
            mode = rng.random()
            if mode < 0.4 and S:
                v = rng.choice(tuple(S)); S2 = set(S); S2.remove(v)
            else:
                S2 = set(S)
            # add a random vertex not adjacent to S2
            cand = [u for u in range(n) if u not in S2 and not any(((adj[u]>>x)&1) for x in S2)] if len(S2) < 40 else []
            if cand:
                u = rng.choice(cand); S2.add(u)
            if not S2: continue
            new = fast_pnull(S2, d, n, isnull)
            if new >= cur or rng.random() < math.exp((new-cur)/T):
                S, cur = S2, new
                if cur > best[0]:
                    best = (cur, sorted(S))
        print(f'  d={d} restart {r}: cur={cur:.5f} best={best[0]:.5f} |S|={len(best[1]) if best[1] else 0} thresh={thresh:.5f}', flush=True)
    return best, thresh

if __name__ == '__main__':
    out = {}
    for d in [3]:
        best, thresh = local_search(d, iters=8000, restarts=6, seed=1)
        out[d] = {'best_Pnull': best[0], 'best_set': best[1], 'thresh': thresh,
                  'exceeds_thresh': best[0] >= thresh}
        print('d', d, 'BEST', best[0], 'thresh', thresh, 'exceeds', best[0]>=thresh)
    json.dump(out, open(os.path.join(HERE, 'w1_passband_search.json'), 'w'), indent=1)
    print('saved')