#!/usr/bin/env python3
"""p100-w1: search H_W=max_{w!=0 on W} P(w.y=0) for B=n21,n24new,n30new.
W=span(D_B), eff coords z = D[:,piv] in F7^d, z spans F7^d.
Exact exhaustive support<=2 in effective coords; exact steepest ascent / ILS / SA."""
import sys, json, time, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent
RUNS=MEM.parents[3]
sys.path.insert(0,str(RUNS/'phase97/pod_e_entropy/members/c7-e-w1/scripts'))
import lib96 as L
U=float(L.U)
OUT=MEM/'outputs'
rep=json.load(open(OUT/'01_build_B.json'))
rng=np.random.default_rng(100001)
report={}
for tag in ('n21','n24new','n30new'):
    t0=time.time()
    D=np.load(OUT/f'D_{tag}.npy').astype(np.int64)%7
    wt=np.load(OUT/f'wt_{tag}.npy').astype(np.int64)
    p=U**wt.astype(np.float64); Z=p.sum(); p=p/Z
    n=D.shape[1]; piv=rep[tag]['pivW']; d=rep[tag]['dimW']
    z=D[:,piv].astype(np.int64)%7
    # verify z has full rank and every row is determined by z: rows in W => the map
    # a on W determined by values on dual basis; any w gives functional w.z.
    rr,_=L.rank_rows(z); assert rr==d
    # masses
    psum=1.0
    def q0_of(w):
        s=(z@np.asarray(w,dtype=np.int64))%7
        return float(p[s==0].sum()), float(p[s!=0].sum())
    def support_mass(w):
        s=(z@np.asarray(w,dtype=np.int64))%7
        return float(p[s!=0].sum())
    # T[j,c,v]
    T=np.zeros((d,7,7),dtype=np.float64)
    for j in range(d):
        idx=z[:,j]*7
        # will add s per w later; store conditional by v at current w
        pass
    # exact support<=2 via joint tables for each coordinate (z_j weights) and pair
    # single coordinate: for a=1..6
    best=(-1,None); singles=[]
    for j in range(d):
        vals=np.bincount(z[:,j],weights=p,minlength=7)
        for a in range(1,7):
            q=sum(vals[c] for c in range(7) if (a*c)%7==0)
            singles.append((q,j,a))
    singles.sort(reverse=True)
    best=max(best,singles[0])
    # pairs: joint table (7x7) per (j,k)
    pair_best=(-1,None)
    for j in range(d):
        for k in range(j+1,d):
            idx=z[:,j]*7+z[:,k]
            M=np.bincount(idx,weights=p,minlength=49).reshape(7,7)
            for a in range(1,7):
                for b in range(1,7):
                    q=0.0
                    for cj in range(7):
                        for ck in range(7):
                            if (a*cj+b*ck)%7==0: q+=M[cj,ck]
                    if q>pair_best[0]: pair_best=(float(q),dict(j=j,k=k,a=a,b=b))
    if pair_best[0]>best[0]: best=pair_best
    print(tag,'single best',singles[0],'pair best',pair_best,'time',round(time.time()-t0,2),flush=True)
    # steepest ascent on -outside mass, exact incremental
    def build_T(w):
        s=(z@w)%7
        Tj=np.zeros((d,7,7))
        for j in range(d):
            idx=z[:,j]*7+s
            Tj[j]=np.bincount(idx,weights=p,minlength=49).reshape(7,7)
        return s,Tj
    def ascend(w,max_steps=500):
        w=np.asarray(w,dtype=np.int64)%7
        w=w.copy()
        if not w.any(): w[0]=1
        s,Tj=build_T(w)
        out=float(p[s!=0].sum()); steps=0
        while steps<max_steps:
            bestd=1e-18; bj=None; bn=None
            for j in range(d):
                if not Tj[j].any(): continue
                # rows grouped by (c,v)
                cc=np.arange(7)[:,None]*np.ones((1,7),dtype=np.int64); vv=np.arange(7)[None,:]*np.ones((7,1),dtype=np.int64)
                old=int(w[j])
                for new in range(7):
                    if new==old: continue
                    if new==0 and not (w[:j].any() or w[j+1:].any()): continue
                    sn=(vv+(new-old)*cc)%7
                    newout=float(Tj[j][sn!=0].sum())
                    curout=float(Tj[j][vv!=0].sum())
                    # delta total outside = newout-curout
                    dlt=newout-curout
                    if dlt < bestd-1e-18:
                        bestd=dlt; bj=j; bn=new
            if bj is None: break
            old=int(w[bj]); w[bj]=bn
            s=(s+(bn-old)*z[:,bj])%7
            # update T for changed coord? rebuild (cheap d*N) but do incremental:
            for j in range(d):
                idx=z[:,j]*7+s
                Tj[j]=np.bincount(idx,weights=p,minlength=49).reshape(7,7)
            out=float(p[s!=0].sum()); steps+=1
        return float(p[(z@w)%7==0].sum()), w.copy()
    # starts: all single coordinates, pair best, random
    starts=[]
    for j in range(d):
        w=np.zeros(d,dtype=np.int64); w[j]=1; starts.append(w)
    if pair_best[1] is not None:
        w=np.zeros(d,dtype=np.int64); w[pair_best[1]['j']]=pair_best[1]['a']; w[pair_best[1]['k']]=pair_best[1]['b']; starts.append(w)
    nrand=30
    for _ in range(nrand):
        w=rng.integers(0,7,size=d); starts.append(w)
    # best sparse support<=3 sampling
    besthill=(-1,None,None)
    vals=[None]*len(starts)
    for st,w in enumerate(starts):
        q,w2=ascend(w)
        vals[st]=q
        if q>besthill[0]: besthill=(q,w2.copy(),st)
    print(tag,'hill best',besthill[0],'w',besthill[1].tolist(),'start',besthill[2],flush=True)
    # ILS: perturb best and ascend
    cur_q,cur_w=besthill[0],besthill[1].copy()
    best_ils=(cur_q,cur_w.copy())
    for it in range(120):
        w=cur_w.copy()
        npert=1 if it<60 else int(rng.integers(2,4))
        for _ in range(npert):
            j=int(rng.integers(0,d)); w[j]=(w[j]+int(rng.integers(1,7)))%7
        if not w.any(): w[int(rng.integers(0,d))]=1
        q,w2=ascend(w)
        if q>best_ils[0]-0: best_ils=(q,w2.copy())
        if q>cur_q: cur_q,cur_w=q,w2.copy()
        # restart occasionally
        if it%20==19:
            ww=rng.integers(0,7,size=d)
            while not ww.any(): ww=rng.integers(0,7,size=d)
            cur_q,cur_w=ascend(ww)
    print(tag,'ILS best',best_ils[0],'w',best_ils[1].tolist(),'sec',round(time.time()-t0,2),flush=True)
    # SA on outside mass: random single-coordinate moves with Metropolis
    bestsa=(-1,None)
    for restart in range(12):
        w=rng.integers(0,7,size=d)
        while not w.any(): w=rng.integers(0,7,size=d)
        s=(z@w)%7; out=float(p[s!=0].sum())
        T0=0.02; T1=0.0002; iters=1500
        for it in range(iters):
            T=T0*(T1/T0)**(it/(iters-1))
            j=int(rng.integers(0,d)); old=int(w[j]); new=int(rng.integers(0,7))
            if new==old: continue
            if new==0 and not (w[:j].any() or w[j+1:].any()): continue
            sn=(s+(new-old)*z[:,j])%7
            outn=float(p[sn!=0].sum())
            if outn<=out or rng.random()<math.exp((out-outn)/max(T,1e-30)):
                w[j]=new; s=sn; out=outn
                q=1-out
                if q>bestsa[0]: bestsa=(q,w.copy())
    print(tag,'SA best',bestsa[0],'w',bestsa[1].tolist(),'sec',round(time.time()-t0,2),flush=True)
    bestq=max(best[0],besthill[0],best_ils[0],bestsa[0])
    report[tag]=dict(d=d,single_best=dict(q=singles[0][0],j=singles[0][1],a=singles[0][2]),
                     pair_best=pair_best[0],pair_w=pair_best[1],
                     hill_best=besthill[0],hill_w=besthill[1].tolist(),
                     ils_best=best_ils[0],ils_w=best_ils[1].tolist(),
                     sa_best=bestsa[0],sa_w=bestsa[1].tolist(),
                     best_q=float(bestq),best_out=float(1-bestq),
                     Z=float(Z),sec=round(time.time()-t0,2))
    (OUT/'02_hw_search.json').write_text(json.dumps(report,indent=1))
print('done')
