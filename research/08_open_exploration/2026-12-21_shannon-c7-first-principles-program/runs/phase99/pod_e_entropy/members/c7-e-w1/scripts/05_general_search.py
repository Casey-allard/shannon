#!/usr/bin/env python3
"""Multi-coset / general maps and effective p beyond p*.  Corrected benefit convention.
Rank1 collinear U = a (x) t* on B=n21 zero coset for outer A=n21 and A=n63.
Exhaustive over functionals supported on <=4 ambient coordinates via FFT on F7^k,
plus random dense + hill climb on full effective span (d_eff=13).
Hyperplane zero-mass search for rank>=2 bound.
"""
import json, time, itertools
import numpy as np
import lib99 as P
OUT=P.OUT
t0=time.time()
R21=P.R21_array(); t21=P.L.TSTAR["n21"]
span=[P.code_of_vec((c*t21)%7) for c in range(7)]
R21s=np.array([float(R21[span[c]]) for c in range(7)])
mu10=np.load(OUT/"mu10_n21.npy"); mu13=np.load(OUT/"mu13_n21.npy")
q21=np.array(json.loads((OUT/"03_q_and_rate.json").read_text())["q21"],dtype=np.float64)
E=P.L.L.N21CosetEngine(); rows,wt=E.coset(span[0]); rows=(rows.astype(np.int64)%7)
w=P.U**wt.astype(np.float64); w/=w.sum()
pBmax=float(q21[0].max())
def build_q63(qD):
    mu=mu10[span[qD]]
    qy=q21[qD]
    qx=sum(mu[c]*q21[c%7] for c in range(7))
    nu=sum(mu[c]*mu13[span[c%7]] for c in range(7))
    qlast=sum(nu[v]*q21[v%7] for v in range(7))
    return np.concatenate([qy,qx,qlast])
R63s=[]; q63s=[]
for qD in range(7):
    mu=mu10[span[qD]]
    A1=float(sum(mu[c]*R21s[c] for c in range(7)))
    G=float(sum((sum(mu[c]*mu13[span[c%7]][v] for c in range(7)))*R21s[v] for v in range(7)))
    R63s.append(float(R21s[qD])+A1+G); q63s.append(build_q63(qD))
R63s=np.array(R63s); q63s=np.array(q63s)
qmax21=q21.max(axis=1); qmax63=q63s.max(axis=1)
ben21=R21s[0]-R21s; ben63=R63s[0]-R63s
loss21=-ben21; loss63=-ben63
pstar=0.526047541800843515323827385989659804076866996857
print("R63 scalar",R63s,flush=True)
print("ben21",ben21,"ben63",ben63,flush=True)
print("qmax21",qmax21,"qmax63",qmax63,flush=True)
print("D_B",rows.shape,"rank",P.L.rank_rows(rows)[0],flush=True)
def pi_amb(S,a):
    c=(rows[:,S]@np.asarray(a,dtype=np.int64))%7
    return np.bincount(c,weights=w,minlength=7)
pi_base=pi_amb([10],[1])
mix21=pi_base@q21; mix63=pi_base@q63s
print("baseline pi",pi_base,"benefit21",float(pi_base@ben21),"benefit63",float(pi_base@ben63),
      "q_ub21",float(pi_base@qmax21),"q_ub63",float(pi_base@qmax63),
      "pmax21",float(max(pBmax,mix21.max())),"pmax63",float(max(pBmax,mix63.max())),flush=True)
d_eff,piv=P.L.rank_rows(rows)
print("d_eff",d_eff,"piv",piv,flush=True)
z=rows[:,piv]
# Build coefficient matrix C (d_eff x 21) with rows[:,j] = z @ C[:,j] over F7.
INV7=[0,1,4,5,2,3,6]
def rref_piv(A):
    A=(np.asarray(A,dtype=np.int64)%7).copy(); r=0; pivs=[]
    for c in range(A.shape[1]):
        idx=np.flatnonzero(A[r:,c])
        if len(idx)==0: continue
        pr=r+int(idx[0])
        if pr!=r: A[[r,pr]]=A[[pr,r]]
        A[r]=(A[r]*INV7[int(A[r,c])])%7
        for i in range(A.shape[0]):
            if i!=r and A[i,c]: A[i]=(A[i]-int(A[i,c])*A[r])%7
        pivs.append(c); r+=1
        if r==A.shape[0]: break
    return A,pivs
# find invertible row subset of z
r=0; sel=[]; basis=[]
for i in range(len(z)):
    ww=z[i].copy()
    for b,pc in basis:
        if ww[pc]: ww=(ww-int(ww[pc])*b)%7
    nz=np.flatnonzero(ww)
    if len(nz):
        pc=int(nz[0]); ww=(ww*INV7[int(ww[pc])])%7
        basis.append((ww,pc)); sel.append(i)
        if len(sel)==d_eff: break
assert len(sel)==d_eff
Zs=z[sel].astype(np.int64)%7  # invertible
# invert Zs mod7
aug=np.hstack([Zs,np.eye(d_eff,dtype=np.int64)])
R,pivs=rref_piv(aug)
# rref_piv loops columns up to 2d but stops when r==d_eff, pivs should include first d columns if invertible
assert pivs[:d_eff]==list(range(d_eff)), pivs
Zs_inv=R[:,d_eff:]
C=(Zs_inv@(rows[sel].astype(np.int64)%7))%7  # (d_eff,21)
assert np.array_equal((z@C)%7, rows%7)
print("C shape",C.shape,"verified rows[:,j]=z@C[:,j]",flush=True)

def make_perm(k):
    N=7**k; idx=np.arange(N); digs=np.empty((N,k),dtype=np.int64); tmp=idx.copy()
    for j in range(k-1,-1,-1):
        digs[:,j]=tmp%7; tmp//=7
    perm=[]
    for lam in range(7):
        nd=(lam*digs)%7; newidx=np.zeros(N,dtype=np.int64)
        for j in range(k): newidx=newidx*7+nd[:,j]
        perm.append(newidx)
    return perm,digs
def ghat(g): return np.fft.fft(np.asarray(g,dtype=np.float64))
G21=ghat(ben21); GQ21=ghat(qmax21); G63=ghat(ben63); GQ63=ghat(qmax63)
g0=np.zeros(7); g0[0]=1.0; G0=ghat(g0)
GALL=np.stack([G21,G63,GQ21,GQ63,G0])  # (5,7)
Q21h=np.stack([ghat(q21[:,kk]) for kk in range(21)])
Q63h=np.stack([ghat(q63s[:,kk]) for kk in range(63)])
def enumerate_subsets(k):
    N=7**k; perm,digs=make_perm(k)
    # N x k matrix of a digits (C order last digit fastest, matches groups)
    A_dig=np.zeros((N,21),dtype=np.int64)
    # precompute ambient a for each index for each S inside loop is cheap via C[:,S]@a
    best={nm:(-1e18,None) for nm in ('ben21','ben63','q21ub','q63ub','hyper')}
    best_pm21=(-1e18,None); best_pm63=(-1e18,None)
    counts=dict(subsets=0,evals=0)
    nams=('ben21','ben63','q21ub','q63ub','hyper')
    for S in itertools.combinations(range(21),k):
        S=list(S)
        # exclude annihilator functionals: z-vec = C[:,S] @ a_digits (mod7) nonzero
        CS=C[:,S]  # (d_eff,k)
        # vec per group index = digits @ CS.T mod7 using per-axis digits
        vv=np.zeros((N,d_eff),dtype=np.int64)
        for j in range(k):
            dj=np.array([(ii//(7**(k-1-j)))%7 for ii in range(N)],dtype=np.int64)
            vv=(vv+dj[:,None]*CS[:,j][None,:])%7
        valid=np.any(vv!=0,axis=1)
        idxr=np.zeros(len(rows),dtype=np.int64)
        for c in S: idxr=idxr*7+rows[:,c]
        h=np.bincount(idxr,weights=w,minlength=N).reshape((7,)*k)
        Phi=(N*np.fft.ifftn(h)).ravel()
        PhiP=np.stack([Phi[perm[lam]] for lam in range(7)])  # (7,N)
        E=(GALL@PhiP).real/7.0  # (5,N)
        E21=(Q21h@PhiP).real/7.0
        E63=(Q63h@PhiP).real/7.0
        pm21=np.maximum(E21.max(axis=0),pBmax); pm21=np.where(valid,pm21,-1e18)
        pm63=np.maximum(E63.max(axis=0),pBmax); pm63=np.where(valid,pm63,-1e18)
        for ri,nm in enumerate(nams):
            arr=E[ri]; mask=(np.arange(N)!=0)&valid; i=int(np.argmax(np.where(mask,arr,-1e18))); v=float(arr[i])
            if v>best[nm][0]: best[nm]=(v,dict(S=S,a=[int(x) for x in digs[i]]))
        for arr,which in ((pm21,'pmax21'),(pm63,'pmax63')):
            i=int(np.argmax(np.where((np.arange(N)!=0)&valid,arr,-1e18))); v=float(arr[i])
            if which=='pmax21' and v>best_pm21[0]:
                best_pm21=(v,dict(S=S,a=[int(x) for x in digs[i]],q21ub=float(E[2,i]),ben21=float(E[0,i])))
            if which=='pmax63' and v>best_pm63[0]:
                best_pm63=(v,dict(S=S,a=[int(x) for x in digs[i]],q63ub=float(E[3,i]),ben63=float(E[1,i])))
        counts['subsets']+=1; counts['evals']+=N-1
    print("k",k,"subsets",counts['subsets'],"evals",counts['evals'],"sec",round(time.time()-t0,1),flush=True)
    for nm in nams: print("  best",nm,best[nm],flush=True)
    print("  best_pm21",best_pm21,"best_pm63",best_pm63,flush=True)
    return best,counts,best_pm21,best_pm63
allbest={}; counts_all={}
for k in (2,3,4):
    b,c,pm21,pm63=enumerate_subsets(k)
    allbest[str(k)]=b; counts_all[str(k)]=c
    allbest[str(k)]['best_pmax21_exact']=pm21; allbest[str(k)]['best_pmax63_exact']=pm63
# ---------- random dense + hill climb on effective span ----------
rng=np.random.default_rng(990501)
def pi_z(vec): return np.bincount((z@vec)%7,weights=w,minlength=7)
def eval_vec(vec):
    pi=pi_z(vec)
    return (float(pi@ben21),float(pi@ben63),float(pi@qmax21),float(pi@qmax63),float(pi[0]),
            float(max(pBmax,(pi@q21).max())),float(max(pBmax,(pi@q63s).max())))
names=('ben21','ben63','q21ub','q63ub','hyper','pmax21','pmax63')
rnd={nm:(-1e18,None) for nm in names}
for _ in range(8000):
    vec=rng.integers(0,7,d_eff,dtype=np.int64)
    if not vec.any(): continue
    vals=eval_vec(vec)
    for nm,v in zip(names,vals):
        if v>rnd[nm][0]: rnd[nm]=(float(v),vec.tolist())
print("random dense best",rnd,flush=True)
def hill(obj_idx,start,iters=100):
    vec=np.array(start,dtype=np.int64); val=eval_vec(vec)[obj_idx]; improved=True; steps=0
    while improved and steps<iters:
        improved=False; steps+=1
        for j in range(d_eff):
            old=int(vec[j]); bestv=val; bestx=old
            for nv in range(7):
                if nv==old: continue
                vec[j]=nv
                if not vec.any(): continue
                v=eval_vec(vec)[obj_idx]
                if v>bestv+1e-16: bestv=v; bestx=nv
            vec[j]=bestx
            if bestv>val+1e-16: val=bestv; improved=True
    return float(val),vec.tolist()
# starts: random best + coordinate vectors for coordinates 0..12 (in span piv) + baseline coord10
starts=[rnd['ben21'][1]]
coord_starts=[]
for j in range(d_eff):
    v=np.zeros(d_eff,dtype=np.int64); v[j]=1; coord_starts.append(v.tolist())
hc={}
for nm_idx,nm in enumerate(names):
    bestv=-1e18; bestvec=None
    for st in [rnd[nm][1]]+coord_starts:
        v,vec=hill(nm_idx,st)
        if v>bestv: bestv=v; bestvec=vec
    hc[nm]=(bestv,bestvec)
    if nm in ('pmax21','pmax63','ben21','ben63','hyper'):
        print("hc",nm,bestv,bestvec,flush=True)
# exact pmax for hc benefit/hyper candidates
hc_exact={}
for nm in ('ben21','ben63','q21ub','q63ub','hyper','pmax21','pmax63'):
    vec=np.array(hc[nm][1],dtype=np.int64); pi=pi_z(vec)
    hc_exact[nm]=dict(pi=pi.tolist(),ben21=float(pi@ben21),ben63=float(pi@ben63),
                      q21ub=float(pi@qmax21),q63ub=float(pi@qmax63),
                      pmax21=float(max(pBmax,(pi@q21).max())),pmax63=float(max(pBmax,(pi@q63s).max())),hyper=float(pi[0]))
# baseline exact pmax
baseline=dict(S=[10],a=[1],pi=pi_base.tolist(),ben21=float(pi_base@ben21),ben63=float(pi_base@ben63),
              q21ub=float(pi_base@qmax21),q63ub=float(pi_base@qmax63),
              pmax21=float(max(pBmax,mix21.max())),pmax63=float(max(pBmax,mix63.max())))
rec=dict(R21_scalar=R21s.tolist(),R63_scalar=R63s.tolist(),qmax21=qmax21.tolist(),qmax63=qmax63.tolist(),
         ben21=ben21.tolist(),ben63=ben63.tolist(),pstar=pstar,pBmax=pBmax,baseline=baseline,
         exhaustive=allbest,counts=counts_all,random_dense=rnd,hillclimb=hc,hc_exact=hc_exact,
         d_eff=int(d_eff),piv=[int(x) for x in piv],elapsed=round(time.time()-t0,2))
(OUT/"05_general_search.json").write_text(json.dumps(rec,indent=1,default=str))
print("elapsed",rec["elapsed"],flush=True)
