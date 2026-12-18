#!/usr/bin/env python3
"""Keyed coset-union probe (Branch A mechanism M1): S = L + K, d=4 exhaustive + d=5 sampled."""
import itertools, json, math, sys, time
import numpy as np
from ortools.sat.python import cp_model

Q = 7; THETA = 3.3176672073940954

def E_arr(d):
    return np.array([v for v in itertools.product((0,1,6), repeat=d) if any(v)], dtype=np.int64)

def code7(a):
    v = np.zeros(a.shape[0], dtype=np.int64)
    for j in range(a.shape[1]): v = v*Q + a[:,j]
    return v

def all_rref(d, k):
    for P in itertools.combinations(range(d), k):
        free = []
        for i in range(k):
            for c in range(P[i]+1, d):
                if c not in P: free.append((i,c))
        for vals in itertools.product(range(Q), repeat=len(free)):
            rows = np.zeros((k,d), dtype=np.int64)
            for i,p in enumerate(P): rows[i,p] = 1
            for (i,c),v in zip(free, vals): rows[i,c] = v
            yield P, rows

def valid_and_quotient(P, rows, d, Ecode, E):
    k = rows.shape[0]
    combos = np.array(list(itertools.product(range(Q), repeat=k)), dtype=np.int64)
    L = (combos @ rows) % Q
    if np.isin(code7(L), Ecode).any(): return None
    nonp = [c for c in range(d) if c not in P]
    M = rows[:, nonp]
    Bv = (E[:, nonp] - (E[:, P] @ M)) % Q
    Bset = set(map(tuple, Bv.tolist()))
    if (0,)*(d-k) in Bset: return None
    return k, nonp, Bset

def build_adj(nq, Bset, h):
    adj = [0]*nq
    Benc = [sum(b[i]*Q**i for i in range(h)) for b in Bset]
    for z in range(nq):
        digs = [(z // (Q**i)) % Q for i in range(h)]
        m = 0
        for b in Benc:
            bb = b; w = 0; mul = 1
            for i in range(h):
                w += ((digs[i] + bb % Q) % Q)*mul; bb //= Q; mul *= Q
            m |= 1 << w
        adj[z] = m
    return adj

def alpha_cpsat(adj, n, tlim=90.0, workers=8):
    m = cp_model.CpModel()
    x = [m.NewBoolVar('x%d'%i) for i in range(n)]
    for v in range(n):
        mask = adj[v]
        while mask:
            lsb = mask & -mask; j = lsb.bit_length()-1; mask ^= lsb
            if j > v: m.Add(x[v] + x[j] <= 1)
    m.Add(x[0] == 1)  # vertex-transitive graph: an optimum contains 0
    m.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = workers
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return int(round(s.ObjectiveValue())), s.StatusName(st)
    return None, s.StatusName(st)

def rref_small(mat, d):
    m = mat.copy() % Q; k = m.shape[0]; P=[]; r=0
    for c in range(d):
        piv = None
        for i in range(r, k):
            if m[i,c] % Q: piv = i; break
        if piv is None: continue
        m[[r,piv]] = m[[piv,r]]
        inv = pow(int(m[r,c]), -1, Q)
        m[r] = (m[r]*inv) % Q
        for i in range(k):
            if i != r and m[i,c] % Q: m[i] = (m[i] - m[i,c]*m[r]) % Q
        P.append(c); r += 1
        if r == k: break
    return tuple(map(tuple, m[:r].tolist()))

def subspace_canon(rows, d):
    best = None
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1,6), repeat=d):
            A = rows[:, perm] * np.array(signs)[None,:] % Q
            key = rref_small(A, d)
            if best is None or key < best: best = key
    return best

def main():
    t0=time.time(); d=4
    E = E_arr(d); Ecode = code7(E)
    print('d=4 |E|=', len(E), flush=True)
    out = {'d4': {}, 'd5': {}}
    hist = {}; best=0; bestrec=None; nvalid=0; ntot_orbits=0
    for k in range(1,5):
        ntot=0; nv=0; orbits={}
        for P, rows in all_rref(d, k):
            ntot += 1
            got = valid_and_quotient(P, rows, d, Ecode, E)
            if got is None: continue
            nv += 1; nvalid += 1
            key = subspace_canon(rows, d)
            orbits.setdefault(key, [0, P, rows])[0] += 1
        print('dim',k,'total',ntot,'valid',nv,'orbits',len(orbits),'t=%.1f'%(time.time()-t0), flush=True)
        for key,(cnt,P,rows) in orbits.items():
            ntot_orbits += 1
            got = valid_and_quotient(P, rows, d, Ecode, E)
            kk, nonp, Bset = got
            h = d-kk; nq = Q**h
            adj = build_adj(nq, Bset, h)
            a, st = alpha_cpsat(adj, nq, tlim=90, workers=8)
            sz = (Q**kk)*a
            hist[sz] = hist.get(sz,0)+cnt
            if sz > best: best=sz; bestrec=dict(k=kk, alpha=a, size=sz, P=list(P), rows=rows.tolist(), B=len(Bset), orbit_count=cnt, status=st)
            print('  k=%d orbitcnt=%d alpha=%d size=%d status=%s t=%.1f'%(kk,cnt,a,sz,st,time.time()-t0), flush=True)
    out['d4'] = {'best':best,'bestrec':bestrec,'hist':{str(k):v for k,v in sorted(hist.items())}, 'nvalid':nvalid, 'norbits':ntot_orbits}
    print('d=4 BEST KEYED SIZE', best, bestrec, flush=True)
    with open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/construct_synth/probe_keyed_out.json','w') as f: json.dump(out,f,indent=1)
    print('d4 done t=%.1f'%(time.time()-t0), flush=True)

if __name__ == '__main__': main()