#!/usr/bin/env python3
"""Multi-coset / general maps and effective p beyond p*.
Independent search (rank1 collinear U=a (x) t* functionals on B=n21 zero coset)
for outer A=n21 and A=n63; exhaustive over functionals supported on <=4 ambient
coordinates via FFT on F7^k (all a for each subset), plus random dense + hill climb
on effective span coordinates.  Hyperplane zero-mass search for rank>=2 bound.
"""
import json, time, itertools
from pathlib import Path
import numpy as np
import lib99 as P
OUT=P.OUT
t0=time.time()
# ---------- exact-ish floats for tables ----------
R21=P.R21_array(); t21=P.L.TSTAR["n21"]
span=[P.code_of_vec((c*t21)%7) for c in range(7)]
R21s=np.array([float(R21[span[c]]) for c in range(7)])
mu10=np.load(OUT/"mu10_n21.npy"); mu13=np.load(OUT/"mu13_n21.npy")
q21=np.array(json.loads((OUT/"03_q_and_rate.json").read_text())["q21"],dtype=np.float64)
def build_q63(qD):
    mu=mu10[span[qD]]
    qy=q21[qD]
    qx=sum(mu[c]*q21[(c)%7] for c in range(7))
    nu=sum(mu[c]*mu13[span[(c)%7]] for c in range(7))
    qlast=sum(nu[v]*q21[(v)%7] for v in range(7))
    return np.concatenate([qy,qx,qlast]),nu
R63s=[]; q63s=[]
for qD in range(7):
    mu=mu10[span[qD]]
    A1=float(sum(mu[c]*R21s[c] for c in range(7)))
    G=float(sum((sum(mu[c]*mu13[span[(c)%7]][v] for c in range(7)))*R21s[v] for v in range(7)))
    R63s.append(float(R21s[qD])+A1+G)
    qq,_=build_q63(qD); q63s.append(qq)
R63s=np.array(R63s); q63s=np.array(q63s)
qmax21=q21.max(axis=1); qmax63=q63s.max(axis=1)
print("R21 scalar",R21s,flush=True)
print("R63 scalar",R63s,flush=True)
print("qmax21",qmax21,flush=True)
print("qmax63",qmax63,flush=True)
print("R63 low table deltas",R63s-R63s[0],flush=True)
loss21=R21s-R21s[0]; loss63=R63s-R63s[0]
pstar=0.526047541800843515323827385989659804076866996857
# candidate baseline coordinate j=10 on B=n21 zero coset
E=P.L.L.N21CosetEngine(); rows,wt=E.coset(span[0]); rows=(rows.astype(np.int64)%7)
w=P.U**wt.astype(np.float64); w/=w.sum()
print("D_B n21 shape",rows.shape,"weights sum",w.sum(),flush=True)
# coordinate distribution for j=10 baseline
def dist_of_a_ambient(S,avals):
    cols=rows[:,S]  # values in 0,1,6
    c=(cols@np.asarray(avals,dtype=np.int64))%7
    pi=np.bincount(c,weights=w,minlength=7)
    return pi
base_a=np.zeros(21,dtype=np.int64); base_a[10]=1
pi_base=dist_of_a_ambient([10],[1])
def metrics(pi):
    gain21=float(pi@loss21); q21ub=float(pi@qmax21)
    gain63=float(pi@loss63); q63ub=float(pi@qmax63)
    return gain21,q21ub,gain63,q63ub
print("baseline coordinate j10 pi",pi_base,"metrics(gain21,q21ub,gain63,q63ub)",metrics(pi_base),flush=True)
# q63 mixture at baseline
mix21=pi_base@q21; mix63=pi_base@q63s
print("baseline pmax21 exact mixture",float(mix21.max()),"pmax63 mix",float(mix63.max()),flush=True)
# exact pmax for a pi given mixture coordinate: compute mixtures per A coset
def exact_pmax(pi):
    mix21=pi@q21; mix63=pi@q63s
    return float(mix21.max()),float(mix63.max())
# ---------- FFT enumeration over subsets ----------
# index permutation tables for lambda multiplication on F7^k
def make_perm(k):
    N=7**k
    dig=np.array(list(itertools.product(range(7),repeat=k)),dtype=np.int64)  # order last varies fastest; index = sum dig_j 7^j reversed
    # build index little endian matching np.fft reshape? fftn on shape (7,)*k uses C order: last axis fastest.
    # We'll index directly by tuple digit arrays using ravel_multi_index with axes in order (most significant first).
    # simpler: construct mapping idx for each lambda via digits array from 0..N-1 in C-order (last digit fastest)
    idx=np.arange(N)
    digs=np.empty((N,k),dtype=np.int64)
    tmp=idx.copy()
    for j in range(k-1,-1,-1):
        digs[:,j]=tmp%7; tmp//=7
    perm=[]
    for lam in range(7):
        nd=(lam*digs)%7
        newidx=np.zeros(N,dtype=np.int64)
        for j in range(k):
            newidx=newidx*7+nd[:,j]
        perm.append(newidx)
    return perm,digs
def ghat(g):
    # Ghat(lam)=sum_c g(c) w^{-lam c}
    c=np.arange(7); return np.fft.fft(g)
def enumerate_subsets(k):
    N=7**k; perm,digs=make_perm(k)
    G21=ghat(loss21); GQ21=ghat(qmax21); G63=ghat(loss63); GQ63=ghat(qmax63)
    g0=np.zeros(7); g0[0]=1.0; G0=ghat(g0)
    Q21hats=np.stack([ghat(q21[:,kk]) for kk in range(21)])   # (21,7)
    Q63hats=np.stack([ghat(q63s[:,kk]) for kk in range(63)])  # (63,7)
    best={nm:(-1e9,None) for nm in ['gain21','q21ub','gain63','q63ub','hyper']}
    counts=dict(subsets=0,evals=0)
    best_pm21=(-1e9,None); best_pm63=(-1e9,None)
    pBmax=float(q21[0].max())
    for S in itertools.combinations(range(21),k):
        S=list(S)
        idxr=np.zeros(len(rows),dtype=np.int64)
        for c in S:
            idxr=idxr*7+rows[:,c]
        h=np.bincount(idxr,weights=w,minlength=N).reshape((7,)*k)
        Phi=(N*np.fft.ifftn(h)).ravel()
        PhiP=np.stack([Phi[perm[lam]] for lam in range(7)])  # (7,N)
        def ev(G):
            return (G@PhiP).real/7.0
        e21=ev(G21); eq21=ev(GQ21); e63=ev(G63); eq63=ev(GQ63); e0=ev(G0)
        # exact coordinate mixtures for all a: (ncoord,7)@(7,N)
        E21=(Q21hats@PhiP).real/7.0  # (21,N)
        E63=(Q63hats@PhiP).real/7.0  # (63,N)
        pm21=np.maximum(E21.max(axis=0),pBmax)
        pm63=np.maximum(E63.max(axis=0),pBmax)
        for nm,arr in (('gain21',e21),('q21ub',eq21),('gain63',e63),('q63ub',eq63),('hyper',e0)):
            arr2=arr.copy(); arr2[0]=-1e9
            i=int(np.argmax(arr2)); v=float(arr2[i])
            if v>best[nm][0]:
                best[nm]=(v,dict(S=S,a=[int(x) for x in digs[i]]))
        for arr,which in ((pm21,'pmax21'),(pm63,'pmax63')):
            arr2=arr.copy(); arr2[0]=-1e9
            i=int(np.argmax(arr2)); v=float(arr2[i])
            if which=='pmax21' and v>best_pm21[0]:
                best_pm21=(v,dict(S=S,a=[int(x) for x in digs[i]],q21ub=float(eq21[i]),gain21=float(e21[i])))
            if which=='pmax63' and v>best_pm63[0]:
                best_pm63=(v,dict(S=S,a=[int(x) for x in digs[i]],q63ub=float(eq63[i]),gain63=float(e63[i])))
        counts['subsets']+=1; counts['evals']+=N-1
    print("k",k,"subsets",counts['subsets'],"evals",counts['evals'],"best",best,"best_pm21",best_pm21,"best_pm63",best_pm63,"sec",round(time.time()-t0,1),flush=True)
    return best,counts,best_pm21,best_pm63
# ---------- random dense + hill climb on effective span ----------
d_eff,piv=__import__('lib96',fromlist=['']).rank_rows(rows) if False else (None,None)
# compute rank/pivots ourselves using lib96 helper
d_eff,piv=P.L.rank_rows(rows)
print("B=n21 span rank d_eff",d_eff,"piv",piv,flush=True)
z=rows[:,piv]  # (m,d_eff) values mod7 in {0,1,6}
rng=np.random.default_rng(990501)
def pi_from_z(vec):
    c=(z@vec)%7
    return np.bincount(c,weights=w,minlength=7)
def eval_vec(vec):
    pi=pi_from_z(vec)
    g21=float(pi@loss21); q21u=float(pi@qmax21); g63=float(pi@loss63); q63u=float(pi@qmax63)
    h=float(pi[0])
    return g21,q21u,g63,q63u,h
rnd_best={nm:(-1e9,None) for nm in ('gain21','q21ub','gain63','q63ub','hyper')}
# include coordinate basis vectors in z? pivot coords restrict to original coordinates? z columns are D rows at piv columns; a functional on z corresponds to ambient functional supported on piv positions only, not same as original coordinates? Wait original coordinate rows[:,j] can be expressed as linear combo of pivot columns over F7 because row space; so any coordinate functional is some vec in z.
# random dense
for _ in range(4000):
    vec=rng.integers(0,7,d_eff,dtype=np.int64)
    if not vec.any(): continue
    vals=eval_vec(vec)
    for nm,v in zip(('gain21','q21ub','gain63','q63ub','hyper'),vals):
        if v>rnd_best[nm][0]: rnd_best[nm]=(float(v),vec.tolist())
print("random dense best",rnd_best,"sec",round(time.time()-t0,1),flush=True)
# hill climb for each objective from best random + coordinates + sparse winners
def hill(obj_idx, start, iters=200):
    vec=np.array(start,dtype=np.int64); val=eval_vec(vec)[obj_idx]; improved=True; steps=0
    while improved and steps<iters:
        improved=False; steps+=1
        for j in range(d_eff):
            old=int(vec[j]); bestv=val; bestx=old
            for nv in range(7):
                if nv==old: continue
                vec[j]=nv
                v=eval_vec(vec)[obj_idx]
                if v>bestv+1e-16: bestv=v; bestx=nv
            vec[j]=bestx
            if bestv>val+1e-16: val=bestv; improved=True
    return float(val),vec.tolist()
hc={}
for nm,idx in (('gain21',0),('q21ub',1),('gain63',2),('q63ub',3),('hyper',4)):
    starts=[rnd_best[nm][1]]
    # add best sparse digit vectors mapped to z basis? any ambient a gives vec solving a^T rows? We can compute by least squares mod7: find vec s.t. z@vec = rows@a. Since rows[:,piv]=z, and rows[:,j]=z@coeff_j; so rows@a=z@(sum a_j coeff_j). Compute coefficients for each original coord.
    # Build coeff matrix C (d_eff x21) with rows[:,j]=z@C[:,j] mod7 via solving z^T? do Gaussian; easier derive using pivot cols: C[:,piv[l]]=e_l. For other j solve z@c=rows[:,j].
    # skip for now; hill from random & from vectors representing coords via brute solve
    val,vec=hill(idx,starts[0])
    hc[nm]=(val,vec)
print("hill climb best",hc,"sec",round(time.time()-t0,1),flush=True)
# Exact pmax for random/hc candidates exceeding p*: compute via pi and exact mixture
extra={}
for nm,vec in [(k,v[1]) for k,v in hc.items()]:
    pi=pi_from_z(np.array(vec,dtype=np.int64)); pm21,pm63=exact_pmax(pi)
    extra[nm+'_pmax']=[pm21,pm63]
print("hc exact pmax",extra,flush=True)
# Also compute pmax for top sparse candidates from best dicts
def pi_ambient_from_best(nm):
    v,d=allbest_best[nm]
# compute exact pmax for best sparse winners
sparse_exact={}
for k in (2,3,4):
    for nm in ('q21ub','q63ub'):
        v,dct=allbest[str(k)][nm]
        pi=dist_of_a_ambient(dct['S'],dct['a'])
        sparse_exact[f"{nm}_k{k}"]=[list(exact_pmax(pi)),dct['S'],dct['a']]
print("sparse exact pmax winners",sparse_exact,flush=True)
# compile rec
rec=dict(R21_scalar=R21s.tolist(),R63_scalar=R63s.tolist(),qmax21=qmax21.tolist(),qmax63=qmax63.tolist(),
         loss21=loss21.tolist(),loss63=loss63.tolist(),pstar=pstar,
         baseline=dict(S=[10],a=[1],pi=pi_base.tolist(),metrics=list(metrics(pi_base)),
                       pmax21=float((pi_base@q21).max()),pmax63=float((pi_base@q63s).max())),
         exhaustive=allbest,counts=counts_all,random_dense=rnd_best,hillclimb=hc,hc_exact_pmax=extra,
         sparse_exact_pmax=sparse_exact,d_eff=int(d_eff),piv=[int(x) for x in piv],
         elapsed=round(time.time()-t0,2))
(OUT/"05_general_search.json").write_text(json.dumps(rec,indent=1,default=str))
print("elapsed",rec["elapsed"],flush=True)
