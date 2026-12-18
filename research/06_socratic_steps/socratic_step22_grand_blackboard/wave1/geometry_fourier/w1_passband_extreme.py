#!/usr/bin/env python3
"""Pass-band leakage extremes: (A) the 343 linear code in C7^5;
(B) exhaustive P_null distribution over all independent sets of C7^2;
(C) local-search max P_null for d=3,4,5."""
import json, os, math, itertools, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
THETA = 3.3176672073940954

def cls(v): return min(v % 7, (-v) % 7)

def pass_null_mass(S, d):
    n = 7**d
    f = np.zeros(n)
    for w in S: f[sum(int(w[i])*7**i for i in range(d))] = 1.0
    F = np.fft.fftn(f.reshape([7]*d)).ravel()
    P = np.abs(F)**2 / (n * len(S))
    # has3 mask
    h3 = np.zeros(n, dtype=bool)
    for idx in range(n):
        z = idx
        for _ in range(d):
            v = z % 7; z //= 7
            if cls(v) == 3: h3[idx] = True; break
    Ppass = float(P[~h3].sum()); Pnull = float(P[h3].sum())
    return Ppass, Pnull

def linear343():
    G = [[1,0,0,2,1],[0,1,0,-1,2],[0,0,1,3,-3]]
    S = set()
    for c in itertools.product(range(7), repeat=3):
        w = tuple(sum(c[i]*G[i][j] for i in range(3)) % 7 for j in range(5))
        S.add(w)
    return sorted(S)

def indep(S, d):
    bad = 0
    for i in range(len(S)):
        for j in range(i+1,len(S)):
            if all(cls(S[i][k]-S[j][k]) <= 1 for k in range(d)): bad += 1
    return bad

def enumerate_d2():
    d = 2; V = 49
    # adjacency bitmasks
    adj = [0]*V
    for x in range(49):
        a = x//7; b = x%7
        m = 0
        for y in range(49):
            c = y//7; e = y%7
            if x != y and cls(a-c) <= 1 and cls(b-e) <= 1: m |= 1<<y
        adj[x] = m
    # null-cone character vectors for a null-cone frequency set:
    # N = all freq (u1,u2) with u1 or u2 == 3 or 4 (i.e. |.|=3)
    Nfreq = [(u1,u2) for u1 in range(7) for u2 in range(7) if cls(u1)==3 or cls(u2)==3]
    assert len(Nfreq) == 24
    w = np.exp(2j*np.pi/7)
    # v[x] = vector of characters (omega^{u.x})_{u in Nfreq}
    vch = np.array([[w**((u1*(x//7)+u2*(x%7)) % 7) for (u1,u2) in Nfreq] for x in range(49)])
    # incremental DFS: maintain complex sum vector (24 dims, python list of complex)
    res = {}   # size -> max Pnull
    arg = {}
    cnt = {}
    t0 = time.time()
    # We enumerate all independent sets (nonempty) via canonical order.
    stack = []
    # use recursive function (should be fine to depth 10)
    import sys; sys.setrecursionlimit(10000)
    def rec(start, allowed, chosen, ssum, sz):
        # process current set (if nonempty)
        if sz:
            pn = (abs(sum(ssum))**2) if False else sum(abs(z)**2 for z in ssum)
            pn = pn / (49.0*sz)
            cnt[sz] = cnt.get(sz,0)+1
            if sz not in res or pn > res[sz]:
                res[sz] = pn; arg[sz] = list(chosen)
        # iterate candidate vertices > last (allowed contains vertices > last)
        m = allowed
        while m:
            b = m & -m; v = b.bit_length()-1; m ^= b
            newallowed = m & ~adj[v]   # only vertices > v remain in m
            newsum = [ssum[i] + vch[v][i] for i in range(24)]
            chosen.append(v)
            rec(v+1, newallowed, chosen, newsum, sz+1)
            chosen.pop()
    rec(0, (1<<49)-1, [], [0j]*24, 0)
    el = time.time()-t0
    out = {}
    for k in sorted(res):
        out[k] = {'count': cnt[k], 'max_Pnull': float(res[k]), 'argmax': arg[k]}
    return out, el

if __name__ == '__main__':
    out = {}
    S = linear343()
    bad = indep(S, 5)
    Ppass, Pnull = pass_null_mass(S, 5)
    out['linear343'] = {'size': len(S), 'bad': bad, 'P_pass': Ppass, 'P_null': Pnull,
                        'threshold_(theta/7)^5': (THETA/7)**5}
    print('linear343 d=5: size', len(S), 'bad', bad, 'P_pass', Ppass, 'P_null', Pnull, 'thr', (THETA/7)**5)
    print('  P_pass^(1/5)=', Ppass**0.2)
    # the exact 367-witness for comparison
    J = json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json'))['words']
    print('367 witness: ', pass_null_mass(J, 5))
    t0=time.time(); en, el = enumerate_d2(); print('enumerated d=2 in %.1fs'%el)
    out['d2_enum'] = en
    for k in sorted(en):
        print(f"  k={k}: count={en[k]['count']} max_Pnull={en[k]['max_Pnull']:.6f} argmax={en[k]['argmax']}")
    json.dump(out, open(os.path.join(HERE,'w1_passband_extreme.json'),'w'), indent=1)
    print('saved')