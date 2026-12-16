#!/usr/bin/env python3
"""LP test: can linear (power-spectrum) constraints alone bound P_pass above threshold?
Also evaluate the BCK V(eps,P) at P=1 and at P=1-(theta/7)^d."""
import json, os, math
import numpy as np
from scipy.optimize import linprog
import importlib.util, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('bp', os.path.join(HERE,'w1_bck_pmax.py'))
bp = importlib.util.module_from_spec(spec); spec.loader.exec_module(bp)

def passband_lp(q, d, rho):
    ty, A, N = bp.kraw_q(q, d)
    h = len(ty[0]) - 1
    T = len(ty); z0 = ty.index((d,)+(0,)*h)
    # reconstruct h_hat values: row for freq type s: sum_t A[s,t] f_t with f = optimal dual? 
    # We need h_hat(s) for the optimal (product) dual. Compute it directly from 1D values.
    # 1D dual h1 = delta_0 + c * 1_{+-1}, c = 1/(2 cos(pi/q)) for odd q (d=1 theta dual)
    import cmath
    theta = bp.theta(q)
    if q % 2 == 1:
        c = 1.0/(2*math.cos(math.pi/q))
        # h1(k) = 1 + c*(omega^k + omega^-k) = 1 + 2c cos(2pi k/q)
        hh1 = [1.0 + 2*c*math.cos(2*math.pi*k/q) for k in range(q)]
    else:
        # even q: theta = q/2, dual h1 = delta_0 (h=0 elsewhere) -> h_hat=1
        hh1 = [1.0]*q
    # product h_hat for type s: product of hh1(freq values) ; representative freq of type s
    hs = []
    for s in ty:
        freq = [1]*s[1] + [2]*s[2] + ([3]*s[3] if h>=3 else []) + [0]*s[0]
        v = 1.0
        for a in freq: v *= hh1[a]
        hs.append(v)
    hs = np.array(hs)
    # constraints: sum N p =1 ; sum N hs p = 1 ; p_z0 = rho*(theta/q)^d ; p>=0 ; minimize P_pass = sum_{s[-1]==0} N p
    cvec = np.array([N[i] if ty[i][-1]==0 else 0.0 for i in range(T)])  # passband types: last count (max-distance) == 0
    Aeq = np.vstack([N, N*hs])
    Aeq = np.vstack([Aeq, np.eye(T)[z0]])
    beq = np.array([1.0, 1.0, rho*(theta/q)**d])
    res = linprog(cvec, A_eq=Aeq, b_eq=beq, bounds=[(0,None)]*T, method='highs')
    return res, ty, hs, N, theta

if __name__ == '__main__':
    out = {}
    for d in range(1,6):
        rho = {1:0.9045,2:0.9085,3:0.9037,4:0.8914,5:0.9131}[d]
        res, ty, hs, N, th = passband_lp(7, d, rho)
        thr = (th/7)**d
        print(f'd={d}: LP min P_pass = {res.fun:.6e}  threshold={thr:.6e} ratio={res.fun/thr:.3f}', 'status', res.status, res.message[:60])
        out[d] = {'min_Ppass': float(res.fun), 'threshold': thr, 'ratio': float(res.fun/thr)}
    json.dump(out, open(os.path.join(HERE,'w1_passband_linear_lp.json'),'w'), indent=1)
    print('saved')