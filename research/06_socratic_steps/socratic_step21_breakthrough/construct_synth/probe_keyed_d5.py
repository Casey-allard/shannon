#!/usr/bin/env python3
"""d=5 sampled keyed probe: random parity checks H (h=2,3) with kernel edge-free."""
import itertools, json, math, sys, time
import numpy as np
from ortools.sat.python import cp_model

Q=7
def E_arr(d):
    return np.array([v for v in itertools.product((0,1,6), repeat=d) if any(v)], dtype=np.int64)

def build_adj_from_B(nq, Benc, h):
    adj=[0]*nq
    for z in range(nq):
        digs=[(z//(Q**i))%Q for i in range(h)]
        m=0
        for b in Benc:
            bb=b; w=0; mul=1
            for i in range(h):
                w += ((digs[i]+bb%Q)%Q)*mul; bb//=Q; mul*=Q
            m |= 1<<w
        adj[z]=m
    return adj

def alpha_cpsat(adj, n, tlim=30.0, workers=8, fix0=True):
    m=cp_model.CpModel()
    x=[m.NewBoolVar('x%d'%i) for i in range(n)]
    for v in range(n):
        mask=adj[v]
        while mask:
            lsb=mask&-mask; j=lsb.bit_length()-1; mask^=lsb
            if j>v: m.Add(x[v]+x[j]<=1)
    if fix0: m.Add(x[0]==1)
    m.Maximize(sum(x))
    s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=tlim; s.parameters.num_search_workers=workers
    st=s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE): return int(round(s.ObjectiveValue())), s.StatusName(st)
    return None, s.StatusName(st)

def main():
    t0=time.time(); d=5; E=E_arr(d)
    rng=np.random.default_rng(20261216)
    out={'d5':{}, 't0':t0}
    for h,target,tlim in [(2,25,20.0),(3,6,20.0)]:
        found=[]; tries=0
        while len(found)<target and tries<30000:
            tries+=1
            H=rng.integers(0,Q,size=(h,d)).astype(np.int64)
            HE=(E@H.T)%Q
            if np.any(np.all(HE==0,axis=1)): continue
            found.append(H.copy())
        print('h=%d tried %d found %d t=%.1f'%(h,tries,len(found),time.time()-t0), flush=True)
        res=[]
        for i,H in enumerate(found):
            HE=(E@H.T)%Q
            Benc=sorted(set(int(HE[j,0]+Q*HE[j,1]*(1 if h>=2 else 0)) for j in range(len(E)))) if h==2 else sorted(set(int(sum(int(HE[j,k])*(Q**k) for k in range(h))) for j in range(len(E))))
            nq=Q**h
            adj=build_adj_from_B(nq,Benc,h)
            a,st=alpha_cpsat(adj,nq,tlim=tlim,workers=8,fix0=True)
            sz=(Q**(d-h))*a
            res.append(dict(H=H.tolist(), alpha=a, status=st, size=sz, B=len(Benc)))
            print('  h=%d #%d |B|=%d alpha=%s size=%s status=%s t=%.1f'%(h,i,len(Benc),a,sz,st,time.time()-t0), flush=True)
        out['d5'][str(h)]=dict(tries=tries, found=len(found), res=res, best=max([r['size'] for r in res]) if res else None)
    out['elapsed']=time.time()-t0
    with open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/construct_synth/probe_keyed_d5_out.json','w') as f: json.dump(out,f,indent=1)
    print('done', time.time()-t0, flush=True)

if __name__=='__main__': main()