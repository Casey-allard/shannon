#!/usr/bin/env python3
"""Affine-hull LP bias capacity beta_n for n=2,3 and defect re-normalisation."""
import numpy as np, json
from scipy.optimize import linprog
from itertools import product

TH = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))

def huilp(d):
    """Build equalities for affine hull: p>=0, sum p=1, p-hat(k)=0 for k not in W_d (k!=0)."""
    N=7**d
    idx=np.indices((7,)*d).reshape(d,-1).T  # N x d
    idx=np.array([np.unravel_index(i,(7,)*d) for i in range(N)])
    ab=np.minimum(idx,7-idx)
    nz=(ab>0).sum(1); has3=(ab==3).any(1)
    inW=(nz>=2)&has3
    # representatives of +- pairs among ~inW and k!=0
    seen=set(); reps=[]
    for i in range(N):
        if inW[i]: continue
        k=tuple(idx[i]); neg=tuple((7-x)%7 for x in k)
        if any(x!=0 for x in k): reps.append(k)
        # add constraints for all k not in W (both k and -k) minus dedupe
    rows=[]; rhs=[]
    rows.append(np.ones(N)); rhs.append(1.0)
    for k in reps:
        ph=2*np.pi*(idx@np.array(k))/7.0
        rows.append(np.cos(ph)); rhs.append(0.0)
        rows.append(np.sin(ph)); rhs.append(0.0)
    A=np.array(rows); b=np.array(rhs)
    # dedupe rows roughly (cos and sin for k and -k duplicate)
    return A,b,idx,ab,inW

def beta_types(d, A,b,idx,ab,inW):
    N=7**d
    # all canon types in W
    types=set()
    for i in range(N):
        if inW[i]: types.add(tuple(sorted(ab[i].tolist(),reverse=True)))
    out={}
    for t in sorted(types):
        if t[0]==0: continue
        k=np.array(t)  # a representative with these absolute values (positive coords)
        ph=2*np.pi*(idx@k)/7.0
        c=np.cos(ph)
        r=linprog(-c, A_eq=A, b_eq=b, bounds=(0,1), method='highs')
        if not r.success:
            out[t]=None; continue
        out[t]=dict(beta=float(-r.fun), status=r.status)
    return out

def main():
    res={}
    for d in [2,3]:
        A,b,idx,ab,inW=huilp(d)
        print('d',d,'constraints',A.shape, 'rank', np.linalg.matrix_rank(A))
        bt=beta_types(d,A,b,idx,ab,inW)
        res[d]=bt
        print('d',d,'beta:')
        for t,v in bt.items(): print('  ',t, None if v is None else round(v['beta'],5))
    json.dump({str(k):{str(t):v for t,v in kv.items()} for k,kv in res.items()},
              open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase2/rigidity-mechanism/probe_affine_lp.json','w'))
    print('saved')

if __name__=='__main__': main()
