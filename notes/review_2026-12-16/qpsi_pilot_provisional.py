#!/usr/bin/env python3
"""Q-Psi pilot: D7 wr S_d symmetrised Delsarte type-LP with OA-strength constraints on C7^d.

Run (from the shannon repo root):
    /tmp/qpsi_venv/bin/python /tmp/qpsi_pilot.py --lo 1 --hi 12
Needs numpy + scipy (installed in /tmp/qpsi_venv). Writes /tmp/qpsi_pilot_results.json
(incremental; merges with an existing file).

LP (per d): types t=(n0,n1,n2,n3), sum=d. One-dimensional eigenvalues
    lam(i,j)=1 (i=0), =2 (i>=1,j=0), =2cos(2pi i j/7) (i,j>=1).
    K_m(t) = [y^m x^t] (sum_{i,j} lam_i(j) y_i x_j)^d / Mult(d;t).
Variables a_t: a_t>=0; a_t=0 for edge types (n2=n3=0,n1>0); a_(d,0,0,0)=1;
Delsarte: sum_t a_t K_m(t) >= 0 for all m; OA strength T: sum_t a_t K_m(t)=0
for all m!=0 with m1+m2+m3 <= T. Objective: max sum_t a_t.
"""
import sys, os, json, math, subprocess, argparse
import numpy as np
from scipy.optimize import linprog

THETA = 3.3176672073940954
OUT = '/tmp/qpsi_pilot_results.json'

def comps(k):
    return [(a,b,c,k-a-b-c) for a in range(k+1) for b in range(k-a+1) for c in range(k-a-b+1)]

def lam(i,j):
    if i == 0: return 1.0
    if j == 0: return 2.0
    return 2.0*math.cos(2.0*math.pi*i*j/7.0)

def build_K(d):
    by_sum = {k: comps(k) for k in range(d+1)}
    idxsum = {k: {t:i for i,t in enumerate(by_sum[k])} for k in range(d+1)}
    C = np.zeros((1,1)); C[0,0] = 1.0
    for k in range(d):
        ct = by_sum[k]; nt = by_sum[k+1]; ni = idxsum[k+1]
        newC = np.zeros((len(nt), len(nt)))
        for i in range(4):
            for j in range(4):
                mi = np.array([ni[(t[0]+(i==0), t[1]+(i==1), t[2]+(i==2), t[3]+(i==3))] for t in ct], dtype=int)
                tj = np.array([ni[(t[0]+(j==0), t[1]+(j==1), t[2]+(j==2), t[3]+(j==3))] for t in ct], dtype=int)
                np.add.at(newC, (mi[:,None], tj[None,:]), C*lam(i,j))
        C = newC
    ty = by_sum[d]
    mult = np.array([math.factorial(d)//math.prod(math.factorial(x) for x in t) for t in ty], dtype=float)
    return ty, C/mult[None,:]

def cls(v): return min(v % 7, (-v) % 7)

def brute_check(d, ty, K):
    # direct sum: K[m,t] = sum_{omega in type m} exp(2pi i omega.x/7), x representative of type t
    import itertools, cmath
    tyidx = {t:i for i,t in enumerate(ty)}
    err = 0.0
    for mi, m in enumerate(ty):
        for ti, t in enumerate(ty):
            x = []
            for cl, c in [(0,t[0]),(1,t[1]),(2,t[2]),(3,t[3])]: x += [0 if cl==0 else cl]*c
            s = 0.0
            for om in itertools.product(range(7), repeat=d):
                oc = [0,0,0,0]
                for z in om: oc[cls(z)] += 1
                if tuple(oc) != m: continue
                s += cmath.exp(2j*math.pi*sum(a*b for a,b in zip(om,x))/7.0).real
            err = max(err, abs(s - K[mi,ti]))
    return err

def validate(d, ty, K):
    mult = np.array([math.factorial(d)//math.prod(math.factorial(x) for x in t) for t in ty], dtype=float)
    # 1. sum_m K_m(t) = 7^d delta_{t,0type}
    sm = K.sum(axis=0)
    tgt = np.zeros(len(ty)); tgt[ty.index((d,0,0,0))] = 7.0**d
    e_sum = float(np.max(np.abs(sm - tgt)))
    # 2. mult(m) K_t(m) = mult(t) K_m(t)
    e_sym = float(np.max(np.abs(K.T*mult[:,None] - K*mult[None,:])))
    # 3. K_{m=0type}(t) = 1
    e_zero = float(np.max(np.abs(K[ty.index((d,0,0,0))] - 1.0)))
    out = {'sum_m_K_7d_delta': e_sum, 'sym_mult': e_sym, 'K_zero_row_is_one': e_zero}
    if d <= 2:
        out['brute_direct_maxerr'] = brute_check(d, ty, K)
    return out

def solve_d(d, T, scaled=True):
    ty, K = build_K(d); n = len(ty)
    A0 = ty.index((d,0,0,0))
    bounds = [(0, None)]*n
    for i,t in enumerate(ty):
        if t[2]==0 and t[3]==0 and t[1]>0: bounds[i] = (0,0)
    mask = np.ones(n, bool); mask[A0] = False
    Ksub = K[mask]; bsub = np.zeros(Ksub.shape[0])
    if scaled:
        rs0 = np.maximum(np.max(np.abs(Ksub), axis=1), 1e-300)
        Ksub = Ksub/rs0[:,None]
    rows = [np.eye(n)[A0]]; rhs = [1.0]
    sel = [i for i in range(n) if i!=A0 and (ty[i][1]+ty[i][2]+ty[i][3]) <= T]
    if sel:
        R = K[sel]
        if scaled:
            rs = np.maximum(np.max(np.abs(R), axis=1), 1e-300)
            for rr,ss in zip(R,rs): rows.append(rr/ss); rhs.append(0.0)
        else:
            for rr in R: rows.append(rr); rhs.append(0.0)
    res = linprog(-np.ones(n), A_ub=-Ksub, b_ub=bsub, A_eq=np.array(rows), b_eq=np.array(rhs), bounds=bounds, method='highs')
    val = float(-res.fun) if res.fun is not None else None
    return {'d': d, 'T': T, 'status': int(res.status), 'message': res.message,
            'val': val, 'ratio': (val/THETA**d if val is not None else None),
            'drop': (-(math.log(val)-d*math.log(THETA))/d if val is not None else None)}

def check_witness_10(ty, K):
    raw = subprocess.check_output(['git','show','origin/main:external/c7_proof_bundle/certificates/witness_k2_10.json'])
    W = json.loads(raw)['words']; d = 2; n = len(W)
    import itertools
    cnt = {}
    for i in range(n):
        for j in range(n):
            t = [0,0,0,0]
            for a,b in zip(W[i], W[j]): t[cls(b-a)] += 1
            t = tuple(t); cnt[t] = cnt.get(t,0)+1
    tyidx = {t:i for i,t in enumerate(ty)}
    A = np.zeros(len(ty))
    for t,c in cnt.items(): A[tyidx[t]] = c/n
    Ksum = K @ A
    # also direct FFT check of Delsarte sums
    return {'A_backbone': float(A[tyidx[(2,0,0,0)]]), 'min_Ksum': float(Ksum.min()),
            'T1_max_abs': float(np.max(np.abs(Ksum[[i for i,t in enumerate(ty) if i!=tyidx[(2,0,0,0)] and t[1]+t[2]+t[3]<=1]]))),
            'edge_types_A': {str(t): float(A[tyidx[t]]) for t in ty if t[2]==0 and t[3]==0 and t[1]>0}}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lo', type=int, default=1); ap.add_argument('--hi', type=int, default=12)
    a = ap.parse_args()
    data = {'meta': {'solver':'scipy.optimize.linprog(method=highs), row-scaled', 'theta':THETA,
                      'formulation':'type-Delsarte + spectral OA-strength equalities',
                      'date':'2026-12-16'}, 'validation':{}, 'grid':[], 'tmax':{}}
    if os.path.exists(OUT):
        try: data = json.load(open(OUT))
        except Exception: pass
    if 'grid' not in data: data['grid'] = []
    if 'validation' not in data: data['validation'] = {}
    for d in range(a.lo, a.hi+1):
        ty, K = build_K(d)
        data['validation'][str(d)] = validate(d, ty, K)
        print('d',d,'validation',data['validation'][str(d)], flush=True)
        Tmax = 0
        for T in range(0, min(d, int(math.floor(0.64*d))+2)+1):
            r = solve_d(d, T, scaled=True)
            data['grid'] = [x for x in data['grid'] if not (x['d']==d and x['T']==T)] + [r]
            print('d',d,'T',T,'status',r['status'],'val',r['val'],'ratio',r['ratio'],'drop',r['drop'], flush=True)
            if r['status'] == 0: Tmax = T
            if r['status'] == 2: break
        data['tmax'][str(d)] = Tmax
        json.dump(data, open(OUT,'w'))
    # witness check only once, at d=2
    if a.lo <= 2 <= a.hi:
        ty, K = build_K(2)
        try: data['witness_k2_10_check'] = check_witness_10(ty, K)
        except Exception as e: data['witness_k2_10_check'] = {'error': str(e)}
        print('witness', data.get('witness_k2_10_check'), flush=True)
    json.dump(data, open(OUT,'w'))

if __name__ == '__main__':
    main()