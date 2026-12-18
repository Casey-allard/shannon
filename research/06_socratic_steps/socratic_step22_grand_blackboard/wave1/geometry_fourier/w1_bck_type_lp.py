#!/usr/bin/env python3
"""BCK/signed-Fourier relaxation on the C_q type LP.

Dual: maximize fhat(0) over type-symmetric f with f(0)=1, f(t)<=0 for
non-edge types (t2+t3>=1), fhat(s)>=0 off the null cone K={s: s3>=1}
and fhat(s)>=-eps on K.   Then  N <= q^d (1 + eps P)/fhat(0).
This script: computes M(eps), the slope M'(0)/M(0), and the best relaxed bound
V(eps,P)=q^d(1+eps P)/M(eps) for P = measured null-cone mass of exact optima,
and compares the slope with 1-(theta/q)^d.
"""
import json, os, math
import numpy as np
from scipy.optimize import linprog
from numpy.polynomial import polynomial as Pn

HERE = os.path.dirname(os.path.abspath(__file__))
Q = 7

def types(d):
    out = []
    for a in range(d+1):
        for b in range(d-a+1):
            for c in range(d-a-b+1):
                out.append((a,b,c,d-a-b-c))
    return out

def krawtchouk(d):
    """A[s,t] = sum_{x: type t} omega^{xi_s . x} for a rep freq xi_s of type s."""
    ty = types(d)
    idx = {t:i for i,t in enumerate(ty)}
    A = np.zeros((len(ty), len(ty)), dtype=float)
    for si, s in enumerate(ty):
        # representative frequency coordinates: s1 ones, s2 twos, s3 threes, rest zero
        freq = [1]*s[1] + [2]*s[2] + [3]*s[3] + [0]*s[0]
        # product polynomial over coordinates; dict from (n1,n2,n3) -> coeff
        poly = {(0,0,0): 1.0}
        for a in freq:
            c = [1.0] + [2*math.cos(2*math.pi*j*a/Q) for j in (1,2,3)]
            nxt = {}
            for (i1,i2,i3),v in poly.items():
                for j in range(4):
                    key = (i1+(j==1), i2+(j==2), i3+(j==3))
                    nxt[key] = nxt.get(key,0.0) + v*c[j]
            poly = nxt
        for (i1,i2,i3),v in poly.items():
            t = (d-i1-i2-i3, i1, i2, i3)
            A[si, idx[t]] = v
    return ty, A

def type_multiplicity(ty, d):
    from math import factorial
    return np.array([factorial(d)/(factorial(t[0])*factorial(t[1])*factorial(t[2])*factorial(t[3])) * 2**(t[1]+t[2]+t[3]) for t in ty], dtype=float)

def max_fhat0(d, eps, Q=7, nonedge_slack=0.0):
    ty, A = krawtchouk(d)
    T = len(ty)
    N = type_multiplicity(ty, d)
    # variables f_t; f(0-type)=1; maximize fhat(0) = sum_t N_t f_t
    # we use variables f_1..f_{T-1} (index of zero-type = 0? find)
    z0 = ty.index((d,0,0,0))
    c = -N.copy()   # maximize N.f
    A_ub = []; b_ub = []
    # f_t <= 0 for nonedge types t  (t2+t3>=1)
    for ti,t in enumerate(ty):
        if t[2] + t[3] >= 1:
            row = np.zeros(T); row[ti] = 1.0; A_ub.append(row); b_ub.append(0.0)
    # fhat(s) >= 0 or >= -eps :  -A[s,:] f <= eps (for s in K) or 0
    for si,s in enumerate(ty):
        row = -A[si,:].copy(); row[z0] = 0.0  # account f_z0=1 on RHS
        rhs = (eps if s[3] >= 1 else 0.0) + A[si, z0]
        A_ub.append(row); b_ub.append(rhs)
    A_eq = np.zeros((1,T)); A_eq[0, z0] = 1.0
    b_eq = np.array([1.0])
    bounds = [(None,None)]*T
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=A_eq, b_eq=b_eq,
                  bounds=bounds, method='highs')
    assert res.success, res.message
    return float(-res.fun), ty, A

def theta_q(q):
    return q*math.cos(math.pi/q)/(1.0+math.cos(math.pi/q)) if q%2==1 else q/2.0

def run_q(q, dmax, measured_PK):
    global Q
    Q = q
    out = {'q': q, 'theta': theta_q(q), 'd': []}
    for d in range(1, dmax+1):
        th = theta_q(q)**d
        M0, ty, A = max_fhat0(d, 0.0, Q=q)
        V0 = q**d / M0
        eps = 1e-5
        Me, _, _ = max_fhat0(d, eps, Q=q)
        slope = (Me - M0)/(eps*M0)
        pred = 1.0 - (theta_q(q)/q)**d
        rec = {'d': d, 'V0': V0, 'theta_d': th, 'M0': M0, 'slope': slope,
               'pred_1_minus_theta_over_q_d': pred, 'slope_minus_pred': slope-pred}
        PK = measured_PK.get(str(d))
        if PK is not None:
            rec['P_K'] = PK
            # scan eps and record best bound
            best = (th, 0.0)
            for ep in [0, 1e-6, 1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0]:
                if ep == 0: Me = M0
                else: Me, _, _ = max_fhat0(d, ep, Q=q)
                V = q**d * (1.0 + ep*PK) / Me
                if V < best[0]: best = (V, ep)
            rec['best_V_at_measured_PK'] = best[0]
            rec['best_eps'] = best[1]
            rec['best_V_over_theta_d'] = best[0]/th
        out['d'].append(rec)
        print(f"q={q} d={d}: V0={V0:.6f} theta^d={th:.6f} slope={slope:.6f} pred={pred:.6f} diff={slope-pred:+.3e}", flush=True)
        if PK is not None:
            print(f"   P_K={PK:.6e}  best relaxed V={rec['best_V_at_measured_PK']:.6f} (eps={rec['best_eps']})  /theta^d={rec['best_V_over_theta_d']:.6f}", flush=True)
    return out

if __name__ == '__main__':
    stats = json.load(open(os.path.join(HERE, 'w1_fourier_stats.json')))['results']
    pk7 = {str(r['d']): r['P_nullcone'] for r in stats}
    res7 = run_q(7, 5, pk7)
    json.dump({'q7': res7}, open(os.path.join(HERE, 'w1_bck_type_lp.json'), 'w'), indent=1)
    print('saved')