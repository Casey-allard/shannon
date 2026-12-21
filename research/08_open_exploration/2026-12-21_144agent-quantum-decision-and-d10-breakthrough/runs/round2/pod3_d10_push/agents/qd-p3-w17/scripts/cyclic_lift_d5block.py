#!/usr/bin/env python3
"""Cyclic layer-phase lift at d=10 over the d9 block C = U x A4.

Construction:
  d5 seed A5 (367 pts in Z7^5), d4 seed A4 (108 pts in Z7^4).
  For a shift t in Z7^5 minus box5 let K_t be the graph on A5 with edge {a,a'}
  iff (a-a') in (t + box5) union (-t + box5).
  For any independent set U of K_t (|U|=u):
     C' = U x A4  (subset of Z7^9, |C'|=108u)  is independent and
     (C'-C') cap ( (t,delta4) + box9 ) = empty for EVERY delta4, because the
     first-half difference u-u' never lies in t + box5.
  Therefore  S = {(s, c + s*(t,delta4)) : s in Z7, c in C'}  is an exact
  independent set in Z7^10 of size 7*108*u.
Thresholds: u >= 179  => M = 7*108*u >= 135324 > 135093 (baseline beat);
            u >= 178  => M >= 134568 (still below seed 134753 at u=178? 7*108*178=134568 <134753);
            u >= 179 is the first u beating both seed 134705 and PS 134753? 134568<134689; u=179 ->135324.
We compute max independent set of K_t exactly with HiGHS MILP.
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

def mis_milp(n,ei,ej,tlim=20.0):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    m=len(ei)
    if m==0: return np.arange(n), 0.0, 0
    A=coo_matrix((np.ones(2*m),(np.concatenate([np.arange(m),np.arange(m)]),np.concatenate([ei,ej]))),shape=(m,n)).tocsc()
    r=milp(c=-np.ones(n),constraints=LinearConstraint(A,-np.inf*np.ones(m),np.ones(m)),
           integrality=np.ones(n),bounds=Bounds(0,1),
           options={'time_limit':tlim,'mip_rel_gap':0.0,'disp':False})
    sel=np.flatnonzero(r.x>0.5) if r.x is not None else np.array([],dtype=np.int64)
    return sel, r.status, r.fun

def greedy_mis(n,ei,ej,rng,trials=8):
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
    t0=time.time()
    P5=wc.load_txt(INPUTS/'d5_M367.txt',5)
    P4=wc.load_txt(INPUTS/'d4_M108.txt',4)
    d=5; box=wc.offsets_box(5); N=7**5
    H=wc.difference_hist(P5,5)
    C=wc.conflict_counts_from_hist(H,5).astype(np.int64)
    allp=wc.decode(np.arange(N),5)
    inbox=np.all(np.abs(((allp+3)%7)-3)<=1,axis=1)
    outside=np.flatnonzero(~inbox)
    order=outside[np.argsort(C[outside])]
    rng=np.random.default_rng(11)
    results=[]; best_u=0; best_t=None; best_U=None
    # test a generous prefix of lowest-conflict shifts (fast exact MILP each)
    LIMIT=int(sys.argv[1]) if len(sys.argv)>1 else 80
    TLIM=float(sys.argv[2]) if len(sys.argv)>2 else 10.0
    for k,ti in enumerate(order[:LIMIT]):
        t=wc.decode(np.array([int(ti)]),5)[0]
        ei,ej=build_graph(P5,5,t,box)
        g=greedy_mis(len(P5),ei,ej,rng)
        sel,status,fun=mis_milp(len(P5),ei,ej,tlim=TLIM)
        u=len(sel)
        rec={'k':int(k),'t':t.tolist(),'conflicts_C':int(C[ti]),'edges':int(len(ei)),
             'greedy':len(g),'milp_u':int(u),'status':int(status),
             'M_lift':int(7*u*len(P4))}
        results.append(rec)
        if u>best_u:
            best_u=u; best_t=t; best_U=P5[sel].copy()
            print('NEW BEST k',k,'t',t.tolist(),'edges',len(ei),'alpha',u,'M_lift',7*u*len(P4),flush=True)
            np.save(OUT/'best_U_d5.npy',best_U); np.save(OUT/'best_t_d5.npy',t)
        if u>=179:
            print('*** THRESHOLD REACHED *** u',u,'M',7*u*len(P4),flush=True)
            break
        if u>=178:
            print('near: u',u,'M',7*u*len(P4))
        if k%10==9:
            print('progress',k+1,'elapsed',round(time.time()-t0,1),'best_u',best_u,flush=True)
            (OUT/'cyclic_lift_d5block_results.json').write_text(json.dumps({'results':results,'best_u':best_u,'best_t':None if best_t is None else best_t.tolist()},indent=1))
    summary={'tested':len(results),'limit':LIMIT,'best_u':int(best_u),'best_t':None if best_t is None else best_t.tolist(),
             'best_M_lift':int(7*best_u*len(P4)),'threshold_u':179,'threshold_M':135093,
             'elapsed_s':round(time.time()-t0,1),'results':results}
    (OUT/'cyclic_lift_d5block_results.json').write_text(json.dumps(summary,indent=1))
    print('SUMMARY best_u',best_u,'best_M_lift',7*best_u*len(P4),'elapsed',round(time.time()-t0,1))
    if best_U is not None:
        print('best_U shape',best_U.shape)

if __name__=='__main__':
    main()
