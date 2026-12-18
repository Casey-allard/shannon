#!/usr/bin/env python3
"""Q-Psi LP structure probe: is strength-blindness only block-product (hence product-fake)?"""
import math, json, sys, itertools, time
import numpy as np
from scipy.optimize import linprog

THETA = 3.3176672073940954

def comps(k):
    return [(a,b,c,k-a-b-c) for a in range(k+1) for b in range(k-a+1) for c in range(k-a-b+1)]

def lam(i,j):
    if i==0: return 1.0
    if j==0: return 2.0
    return 2.0*math.cos(2.0*math.pi*i*j/7.0)

def build_K(d):
    by = {k: comps(k) for k in range(d+1)}
    idxs = {k: {t:i for i,t in enumerate(by[k])} for k in range(d+1)}
    C = np.ones((1,1))
    for k in range(d):
        ct = by[k]; nt = by[k+1]; ni = idxs[k+1]
        newC = np.zeros((len(nt), len(nt)))
        for i in range(4):
            for j in range(4):
                mi = np.array([ni[(t[0]+(i==0), t[1]+(i==1), t[2]+(i==2), t[3]+(i==3))] for t in ct], dtype=int)
                tj = np.array([ni[(t[0]+(j==0), t[1]+(j==1), t[2]+(j==2), t[3]+(j==3))] for t in ct], dtype=int)
                np.add.at(newC, (mi[:,None], tj[None,:]), C*lam(i,j))
        C = newC
    ty = by[d]
    mult = np.array([math.factorial(d)//math.prod(math.factorial(x) for x in t) for t in ty], dtype=float)
    return ty, C/mult[None,:]

def solve_lp(d, T, ty=None, K=None):
    if ty is None: ty, K = build_K(d)
    n = len(ty)
    A0 = ty.index((d,0,0,0))
    bounds = [(0,None)]*n
    for i,t in enumerate(ty):
        if t[2]==0 and t[3]==0 and t[1]>0: bounds[i]=(0,0)
    mask = np.ones(n, bool); mask[A0]=False
    Ksub = K[mask]
    rs0 = np.maximum(np.max(np.abs(Ksub), axis=1), 1e-300)
    Ksub = Ksub/rs0[:,None]
    rows = [np.eye(n)[A0]]; rhs=[1.0]
    sel = [i for i in range(n) if i!=A0 and (ty[i][1]+ty[i][2]+ty[i][3])<=T]
    if sel:
        R = K[sel]
        rs = np.maximum(np.max(np.abs(R), axis=1), 1e-300)
        for rr,ss in zip(R,rs): rows.append(rr/ss); rhs.append(0.0)
    res = linprog(-np.ones(n), A_ub=-Ksub, b_ub=np.zeros(Ksub.shape[0]), A_eq=np.array(rows), b_eq=np.array(rhs), bounds=bounds, method='highs')
    if res.status != 0 or res.fun is None: return None, res.status
    return float(-res.fun), 0

def partitions(n, maxpart=None):
    if maxpart is None: maxpart=n
    if n==0: yield (); return
    for p in range(min(n,maxpart),0,-1):
        for rest in partitions(n-p, p): yield (p,)+rest

def main():
    t0=time.time()
    DMAX=12
    ty = {}; K = {}
    for d in range(1,DMAX+1):
        ty[d], K[d] = build_K(d)
    V={}
    for d in range(1,DMAX+1):
        Tmax = int(0.64*d)+2
        row={}
        for T in range(0, min(d,Tmax)+1):
            val, st = solve_lp(d,T,ty[d],K[d])
            row[T]=val
            print('V(%d,%d)=%s ratio=%s'%(d,T,val, (val/THETA**d if val else None)), flush=True)
        V[d]=row
        print('d=%d done t=%.1f'%(d,time.time()-t0), flush=True)
    # block-product value
    out={'V':{str(d):{str(T):(None if V[d][T] is None else V[d][T]) for T in V[d]} for d in V}, 'BP':{}}
    for d in range(1,DMAX+1):
        for T in range(0, min(d,int(0.64*d)+2)+1):
            if V[d].get(T) is None: continue
            bestlog = -1e99; bestpart=None
            for part in partitions(d):
                lg = 0.0; ok=True
                for b in part:
                    v = V[b].get(T)
                    if v is None or v<=0: ok=False; break
                    lg += math.log(v)
                if ok and lg>bestlog: bestlog=lg; bestpart=part
            bp = math.exp(bestlog) if bestpart is not None else 0.0
            out['BP'].setdefault(str(d),{})[str(T)] = dict(bp=bp, part=bestpart, ratio=bp/THETA**d)
            print('d=%d T=%d V=%.6e BP=%.6e  BP/theta^d=%.6f part=%s'%(d,T,V[d][T],bp,bp/THETA**d,bestpart), flush=True)
    out['elapsed']=time.time()-t0
    with open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/construct_synth/probe_lp_blockproduct_out.json','w') as f: json.dump(out,f,indent=1)
    print('saved', time.time()-t0)

if __name__=='__main__': main()