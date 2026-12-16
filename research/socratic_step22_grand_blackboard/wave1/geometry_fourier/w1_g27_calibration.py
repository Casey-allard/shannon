#!/usr/bin/env python3
"""G27 calibration of the pass-band / BCK relaxation (SRG(27,10,1,5), alpha=6, theta=9, Haemers 7)."""
import json, os, math, itertools
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))

def build_g27():
    verts = ([('a', i) for i in range(6)] + [('b', i) for i in range(6)]
             + [('c', i, j) for i in range(6) for j in range(i + 1, 6)])
    N = 27; A = np.zeros((N, N))
    for p, u in enumerate(verts):
        for q, v in enumerate(verts):
            if p == q: continue
            t1, t2 = u[0], v[0]
            adj = False
            if (t1, t2) in (('a', 'b'), ('b', 'a')): adj = u[1] != v[1]
            elif t1 in ('a', 'b') and t2 == 'c': adj = u[1] in (v[1], v[2])
            elif t1 == 'c' and t2 in ('a', 'b'): adj = v[1] in (u[1], u[2])
            elif t1 == 'c' and t2 == 'c': adj = len({u[1], u[2], v[1], v[2]}) == 4
            if adj: A[p, q] = 1
    return A

def enum_is(A):
    N = A.shape[0]
    adj = [set(np.nonzero(A[i])[0].tolist()) for i in range(N)]
    out = []
    def rec(start, cur):
        out.append(tuple(cur))
        allowed = set(range(start, N))
        for u in cur: allowed -= adj[u]
        for v in sorted(allowed): rec(v+1, cur+[v])
    rec(0, [])
    return out

if __name__ == '__main__':
    A = build_g27(); N = 27
    print('degrees', set(A.sum(1).astype(int).tolist()))
    evals, evecs = np.linalg.eigh(A)
    # group eigenspaces
    groups = {}
    for i,ev in enumerate(evals):
        groups.setdefault(round(float(ev),6), []).append(i)
    print('eigenvalues/mults', {k:len(v) for k,v in groups.items()})
    E = {}
    for k, inds in groups.items():
        V = evecs[:, inds]; E[k] = V @ V.T
    # find passband/null: null = eigenspace of lambda=-5 (where Hoffman dual vanishes)
    nullev = min(groups)
    Ppass = sum(E[k] for k in groups if k != nullev)
    Pnull = E[nullev]
    IS = enum_is(A)
    print('num indep sets', len(IS))
    bysize = {}
    for S in IS:
        v = np.zeros(N); v[list(S)] = 1.0
        M = len(S)
        pnull = float(v @ Pnull @ v / M) if M else 0.0
        k = bysize.setdefault(M, [0, 0.0, None])
        k[0] += 1
        if pnull > k[1]: k[1] = pnull; k[2] = S
    for k in sorted(bysize): print('  |S|=',k,'count',bysize[k][0],'max P_null',round(bysize[k][1],6))
    pmax = max(bysize[k][1] for k in bysize if k >= 2)
    print('P_max (>=2) =', pmax, ' threshold 2/3 =', 2/3)
    # BCK LP in association-scheme space
    # f = delta0 + f1 A + f2 (J-I-A); f0=1, f2<=0
    # eigenvalues: mu0=1+10 f1+16 f2 ; mu1=1+f1-2f2 ; mu2=1-5f1+4f2
    def M_eps(eps):
        # maximize mu0 subject to f2<=0, mu1>=0, mu2>=-eps, f1 free
        # variables [f1, f2]
        c = np.array([-10.0, -16.0])
        A_ub = [[0,1],[-1,2],[5,-4],[1,-2]]
        b_ub = [0.0, 1.0, 1.0+eps, 1.0]
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(None,None),(None,None)], method='highs')
        assert res.success
        return 1.0 - res.fun  # mu0 = 1 - (c.x) ; c minimized -10 f1-16 f2
    M0 = M_eps(0.0); Me = M_eps(1e-5)
    slope = (Me-M0)/(1e-5*M0)
    print('M0',M0,'theta',27/M0,'slope',slope,'1-1/h0=2/3',1-1/M0)
    # V(eps,P) = 27(1+eps P)/M(eps)
    best = (9.0, 0.0)
    for ep in [0,1e-5,1e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.2,0.3,0.5,0.7,1.0,2.0,3.0,5.0,10.0,20.0,50.0]:
        M = M0 if ep==0 else M_eps(ep)
        V = 27*(1+ep*pmax)/M
        if V < best[0]: best = (V, ep)
    print('BCK relaxed best bound on G27 (with exact P_max) =', best, 'theta=9, Haemers=7')
    out = {'eigenvalues': {str(k): len(v) for k,v in groups.items()},
           'Pmax_ge2': pmax, 'threshold': 2/3,
           'slope': float(slope), 'M0': float(M0),
           'bck_best': [float(best[0]), float(best[1])],
           'bysize': {str(k): [bysize[k][0], bysize[k][1]] for k in bysize}}
    json.dump(out, open(os.path.join(HERE,'w1_g27_calibration.json'),'w'), indent=1)
    print('saved')