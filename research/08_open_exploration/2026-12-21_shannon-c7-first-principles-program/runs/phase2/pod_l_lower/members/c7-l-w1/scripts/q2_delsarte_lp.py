"""Delsarte LP (translation scheme) upper bound for alpha(Q_H^n), n=1,2.
Variables B_k symmetric nonnegative, B_0=1, B_k=0 for forbidden differences,
sum_k B_k = w, Fourier constraints sum_k B_k chi(k) >= 0 for all characters chi.
Bound: w (the LP optimum).
"""
import itertools, math, json, time, sys, numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from qh_common import *
def delsarte_bound(n, Bline=None, verbose=True):
    Bline=Bline or B_LINES[0]
    S0set=S0(Bline)
    Dn=set()
    for tup in itertools.product(S0set, repeat=n):
        if any(t != (0,0) for t in tup):
            Dn.add(tuple(v for t in tup for v in t))
    # group G=(Z7)^(2n); represent tuple flattened length2n
    dim=2*n
    allx=list(itertools.product(range(7),repeat=dim))
    idx={x:i for i,x in enumerate(allx)}
    zero=(0,)*dim
    allowed=[x for x in allx if x!=zero and x not in Dn]
    # B symmetric: pick reps under k~-k (no nonzero self-inverse since odd 7)
    reps=[]; used=set()
    for x in allowed:
        if x in used: continue
        nx=tuple((-a)%7 for a in x)
        reps.append((x,nx)); used.add(x); used.add(nx)
    m=len(reps)
    if verbose: print("n",n,"forbidden",len(Dn),"allowed",len(allowed),"reps",m,flush=True)
    # variables b_r = B_{x_r}=B_{-x_r}
    c=-np.ones(m)  # maximize sum B_k = 1 + sum_r 2 b_r ; constant ignored
    # equality: sum_k B_k - w =0, we maximize w=1+2sum b_r -> c=-2? We minimize -(1+2sum) => c=-2
    c=-2*np.ones(m)
    # Fourier constraints: for each character y in G: sum_k B_k chi_y(k) >=0
    # sum over reps: b_r [cos(2pi<x,y>/7)+cos(2pi<-x,y>/7)] = 2 cos * b_r
    # also B_0=1 contributes 1. constraint: 1 + sum_r 2 cos(2pi<x_r,y>/7) b_r >=0
    chars=allx  # all characters indexed by y
    rows=[]; cols=[]; vals=[]
    for yi,y in enumerate(chars):
        for r,(x,nx) in enumerate(reps):
            dot=sum(x[t]*y[t] for t in range(dim))%7
            ang=2*math.pi*dot/7
            coef=-2*math.cos(ang)
            if abs(coef)>1e-12:
                rows.append(yi); cols.append(r); vals.append(coef)
    A_ub=coo_matrix((vals,(rows,cols)),shape=(len(chars),m)).tocsr()
    b_ub=np.ones(len(chars))
    res=linprog(c=c, A_ub=A_ub, b_ub=b_ub, bounds=(0,None), method='highs')
    if verbose: print("status",res.status,res.message,"bound",1+2*res.x.sum() if res.x is not None else None,flush=True)
    return {'n':n,'bound':None if res.fun is None else 1-res.fun, 'status':int(res.status),'message':res.message,'m':m,'chars':len(chars)}
if __name__=='__main__':
    ns=[int(a) for a in sys.argv[1:]] if len(sys.argv)>1 else [1]
    out=[]
    for n in ns:
        t=time.time(); r=delsarte_bound(n); r['time']=round(time.time()-t,2); out.append(r); print("time",r['time'],flush=True)
    with open('outputs/q2_delsarte_lp_n%s.json'%('_'.join(map(str,ns)),),'w') as f: json.dump(out,f,indent=1)
