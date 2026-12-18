#!/usr/bin/env python3
"""BCK relaxed bound with exact P_max (q=7 d=1,2) and the corrected C5 calibration."""
import json, os, math
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))

def types_q(q, d):
    h = (q-1)//2 if q % 2 == 1 else q//2
    # distance classes 0..h; for odd q all h classes are orbits of size 2; q=5: 0,1,2
    def rec(i, left, cur):
        if i == h: return [tuple(cur + [left])]
        out = []
        for a in range(left+1): out += rec(i+1, left-a, cur+[a])
        return out
    return rec(0, d, [])

def kraw_q(q, d):
    ty = types_q(q, d)
    h = len(ty[0]) - 1
    idx = {t:i for i,t in enumerate(ty)}
    A = np.zeros((len(ty), len(ty)))
    for si, s in enumerate(ty):
        freq = [1]*s[1] + [2]*s[2] + ([3]*s[3] if h >= 3 else []) + [0]*s[0]
        poly = {tuple([0]*h): 1.0}
        for a in freq:
            c = [1.0] + [2*math.cos(2*math.pi*j*a/q) for j in range(1,h+1)]
            nxt = {}
            for key,v in poly.items():
                nxt[key] = nxt.get(key, 0.0) + v*c[0]
                for j in range(1, h+1):
                    k2 = list(key); k2[j-1] += 1; k2 = tuple(k2)
                    nxt[k2] = nxt.get(k2, 0.0) + v*c[j]
            poly = nxt
        for key,v in poly.items():
            # key = (n1,..,nh); t = (d-sum, n1,...)
            t = (d - sum(key),) + key
            A[si, idx[t]] = v
    from math import factorial
    N = np.array([factorial(d)/np.prod([factorial(x) for x in t]) * 2**(d-t[0]) for t in ty])
    return ty, A, N

def max_fhat0(q, d, eps):
    ty, A, N = kraw_q(q, d)
    T = len(ty); z0 = ty.index((d,)+(0,)*(len(ty[0])-1))
    h = len(ty[0]) - 1
    c = -N.copy()
    A_ub = []; b_ub = []
    for ti,t in enumerate(ty):
        if sum(t[2:]) >= 1:   # non-edge types: some coord at distance >=2
            row = np.zeros(T); row[ti] = 1.0; A_ub.append(row); b_ub.append(0.0)
    for si,s in enumerate(ty):
        row = -A[si,:].copy(); row[z0] = 0.0
        inK = (s[-1] >= 1) if h >= 2 else False   # null cone: some coordinate at max distance h
        rhs = (eps if inK else 0.0) + A[si, z0]
        A_ub.append(row); b_ub.append(rhs)
    A_eq = np.zeros((1,T)); A_eq[0,z0] = 1.0
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=A_eq, b_eq=np.array([1.0]),
                  bounds=[(None,None)]*T, method='highs')
    assert res.success, res.message
    return float(-res.fun)

def theta(q):
    return q*math.cos(math.pi/q)/(1+math.cos(math.pi/q)) if q % 2 else q/2

def scan(q, d, P):
    M0 = max_fhat0(q, d, 0.0)
    th = theta(q)**d
    best = (th, 0.0)
    for ep in [0,1e-5,1e-4,3e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3.0,5.0,10.0]:
        M = M0 if ep==0 else max_fhat0(q,d,ep)
        V = q**d * (1+ep*P) / M
        if V < best[0]: best = (V, ep)
    return best, th, M0

if __name__ == '__main__':
    out = {'q7': {}, 'q5': {}}
    # d=1 Pmax = 0.480849 (max over all IS); d=2 Pmax = 0.730483 (exhaustive over all IS)
    P = {1: 0.48084927043069636, 2: 0.730483}
    for d in (1,2):
        best, th, M0 = scan(7, d, P[d])
        print(f'q7 d={d}: Pmax={P[d]:.6f} best V={best[0]:.6f} at eps={best[1]}  theta^d={th:.6f}  alpha_target={[None,3,10][d]}')
        out['q7'][d] = {'Pmax': P[d], 'best_V': best[0], 'eps': best[1], 'theta_d': th}
    # C5: P_null for the optimal sets d=1:0.6 (any 2-set); d=2: 0.8 (linear 5-code)
    P5 = {1: 0.6, 2: 0.8}
    for d in (1,2):
        best, th, M0 = scan(5, d, P5[d])
        print(f'q5 d={d}: P={P5[d]:.6f} best V={best[0]:.6f} at eps={best[1]}  theta^d={th:.6f}')
        out['q5'][d] = {'P': P5[d], 'best_V': best[0], 'eps': best[1], 'theta_d': th}
    # also slope check for q=5 (corrected null cone)
    for d in (1,2):
        M0 = max_fhat0(5, d, 0.0); Me = max_fhat0(5, d, 1e-5)
        slope = (Me-M0)/(1e-5*M0)
        print(f'q5 d={d}: slope={slope:.6f}  1-(theta/5)^d={1-(theta(5)/5)**d:.6f}')
        out['q5'][d]['slope'] = slope
    json.dump(out, open(os.path.join(HERE,'w1_bck_pmax.json'),'w'), indent=1)
    print('saved')