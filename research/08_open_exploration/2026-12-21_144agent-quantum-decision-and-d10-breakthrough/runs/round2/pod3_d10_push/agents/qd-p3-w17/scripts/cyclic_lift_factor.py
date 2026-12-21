#!/usr/bin/env python3
r"""Exact ceiling search for the cyclic layer-phase lift over a d9 block
C = U x B where U is a subset of a factor seed A_d (d=4 or d=5) and B is the
other factor seed (d=5 or d=4).

Undirected conflict graph K_t on A_d: edge {a,a'} iff a-a' lies in
(t + box_d) union (-t + box_d).  An independent set U of K_t gives
C' = U x B and S = {(s, c + s*(t,delta_other)) : s in Z7, c in C'} of size
7*|U|*|B|, an exact independent set in Z7^10 for ANY delta_other.

Needs: d4 factor (|B|=367): |U| >= 53  -> M >= 136157 > 135093.
       d5 factor (|B|=108): |U| >= 179 -> M >= 135324 > 135093.
"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc

MY=HERE.parent; OUT=MY/'outputs'; INPUTS=MY/'inputs'

def build_graph(P,d,t,box):
    n=len(P)
    offs=np.concatenate([(t[None,:]+box)%7,((-t)[None,:]+box)%7],axis=0)
    offs=np.unique(offs,axis=0)
    idxmap=np.full(7**d,-1,dtype=np.int32); idxmap[wc.encode(P)]=np.arange(n,dtype=np.int32)
    ei=[];ej=[]
    for i in range(n):
        q=(P[i][None,:]-offs)%7
        j=idxmap[wc.encode(q)]
        js=j[j>=0]; js=js[js!=i]
        if len(js):
            ei.append(np.full(len(js),i,dtype=np.int32)); ej.append(js.astype(np.int32))
    if not ei: return np.zeros(0,np.int32),np.zeros(0,np.int32)
    r=np.concatenate(ei); c=np.concatenate(ej)
    a=np.minimum(r,c).astype(np.int64); b=np.maximum(r,c).astype(np.int64)
    key=np.unique(a*n+b)
    return (key//n).astype(np.int32),(key%n).astype(np.int32)

def mis_milp(n,ei,ej,tlim=10.0):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    m=len(ei)
    if m==0:
        return np.arange(n), 0, 0.0, n, 0.0
    A=coo_matrix((np.ones(2*m),(np.concatenate([np.arange(m),np.arange(m)]),np.concatenate([ei,ej]))),shape=(m,n)).tocsc()
    t0=time.time()
    r=milp(c=-np.ones(n),constraints=LinearConstraint(A,-np.inf*np.ones(m),np.ones(m)),
           integrality=np.ones(n),bounds=Bounds(0,1),
           options={'time_limit':tlim,'mip_rel_gap':0.0,'disp':False})
    dt=time.time()-t0
    sel=np.flatnonzero(r.x>0.5) if r.x is not None else np.array([],dtype=np.int64)
    ub=None
    if r.status==0: ub=float(len(sel))
    elif hasattr(r,'mip_dual_bound') and r.mip_dual_bound is not None: ub=float(-r.mip_dual_bound)
    return sel, int(r.status), float(-r.fun) if r.fun is not None else None, ub, dt

def greedy_mis(n,ei,ej,rng,trials=12):
    adj=[[] for _ in range(n)]
    for i,j in zip(ei,ej):
        adj[i].append(j); adj[j].append(i)
    best=[]
    for tr in range(trials):
        order=np.argsort([len(x) for x in adj]) if tr==0 else rng.permutation(n)
        banned=np.zeros(n,dtype=bool); sel=[]
        for v in order:
            if not banned[v]:
                sel.append(int(v)); banned[v]=True
                for w in adj[v]: banned[w]=True
        if len(sel)>len(best): best=sel
    return best

def main():
    which=sys.argv[1]
    LIMIT=int(sys.argv[2]); TLIM=float(sys.argv[3])
    t0=time.time()
    if which=='d4':
        d=4; P=wc.load_txt(INPUTS/'d4_M108.txt',4); Bsize=367; need=53
    elif which=='d5':
        d=5; P=wc.load_txt(INPUTS/'d5_M367.txt',5); Bsize=108; need=179
    else: raise SystemExit
    box=wc.offsets_box(d); N=7**d
    H=wc.difference_hist(P,d)
    C=wc.conflict_counts_from_hist(H,d).astype(np.int64)
    allp=wc.decode(np.arange(N),d)
    inbox=np.all(np.abs(((allp+3)%7)-3)<=1,axis=1)
    outside=np.flatnonzero(~inbox)
    order=outside[np.argsort(C[outside])]
    rng=np.random.default_rng(123)
    results=[]; best_u=0; best_t=None; best_U=None
    for k,ti in enumerate(order[:LIMIT]):
        t=wc.decode(np.array([int(ti)]),d)[0]
        ei,ej=build_graph(P,d,t,box)
        sel,status,fun,ub,dt=mis_milp(len(P),ei,ej,tlim=TLIM)
        u=len(sel)
        rec={'k':int(k),'t':t.tolist(),'conflicts_C':int(C[ti]),'edges':int(len(ei)),
             'milp_u':int(u),'status':status,'upper_bound':ub,'seconds':round(dt,2),
             'M_lift':int(7*u*Bsize),'beats_baseline':bool(7*u*Bsize>135093)}
        results.append(rec)
        if u>best_u:
            best_u=u; best_t=t; best_U=P[sel].copy()
            print(which,'NEW BEST k',k,'t',t.tolist(),'edges',len(ei),'u',u,'status',status,'M_lift',7*u*Bsize,flush=True)
            np.save(OUT/('best_U_%s.npy'%which),best_U); np.save(OUT/('best_t_%s.npy'%which),t)
        if status==0 and u>=need:
            print('*** THRESHOLD HIT ***',which,'k',k,'t',t.tolist(),'u',u,'M',7*u*Bsize,flush=True)
            break
        if k%25==24:
            (OUT/('cyclic_lift_factor_%s_results.json'%which)).write_text(json.dumps({'results':results,'best_u':best_u,'best_t':best_t.tolist()},indent=1))
            print(which,'progress',k+1,'elapsed',round(time.time()-t0,1),'best_u',best_u,flush=True)
    summary={'which':which,'d':d,'factor_M':len(P),'other_M':Bsize,'need_u':need,'tested':len(results),'limit':LIMIT,
             'best_u':int(best_u),'best_t':best_t.tolist() if best_t is not None else None,
             'best_M_lift':int(7*best_u*Bsize),'elapsed_s':round(time.time()-t0,1),'results':results}
    (OUT/('cyclic_lift_factor_%s_results.json'%which)).write_text(json.dumps(summary,indent=1))
    print('SUMMARY',which,'best_u',best_u,'M_lift',7*best_u*Bsize,'elapsed',round(time.time()-t0,1))

if __name__=='__main__': main()
