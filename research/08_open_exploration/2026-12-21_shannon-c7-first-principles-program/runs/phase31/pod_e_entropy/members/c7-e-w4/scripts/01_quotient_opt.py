#!/usr/bin/env python3
"""Phase-31: full-simplex H-periodic coset q on n9 best K. Correct evaluator
averages collision chains over starting syndrome s~q (row depends on s);
vertices q=delta_s reproduce uniform-H; q=uniform gives uniform F7^9.
Random Dirichlet + vertex perturbations + coordinate hillclimb for R2/Rphi."""
import json, math, itertools, time, functools
import numpy as np
from scipy.optimize import minimize
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
@functools.lru_cache(maxsize=None)
def phi(C):
    if C>=1: return 0.0
    if C<=1/7: return math.log(7)
    best=1e9
    for m in range(1,8):
        mu=1.0/m; V=C-1.0/m
        if V<-1e-14: continue
        V=max(0.0,V)
        for k in range(1,m):
            db=math.sqrt(V*(m-k)/(k*m)); da=math.sqrt(V*k/((m-k)*m)); b=mu+db; a=mu-da
            if a<-1e-12: continue
            a=max(0.0,a); ent=-k*(b*math.log(b) if b>0 else 0.0)-(m-k)*(a*math.log(a) if a>0 else 0.0)
            if ent<best: best=ent
    return best
K=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
B=np.array(K,dtype=int)%7
# enumerate D9 offsets: values 0,1,6; digits 0,1,2
T=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); wt=np.sum((T==1)|(T==6),axis=1).astype(np.int16)
syn=(T@B.T)%7; code=(syn[:,0].astype(int)*49+syn[:,1].astype(int)*7+syn[:,2].astype(int))
W=np.array([u1**int(w) for w in wt]); Wwt=W*wt
# prefix level arrays
levels=[]; dig=np.where(T==6,2,T).astype(np.int32) # digits 0,1,2
for i in range(9):
    npref=3**i
    pid=np.zeros(len(T),dtype=np.int64)
    for j in range(i): pid=pid*3+dig[:,j] if False else pid
    # prefix code digits 0..i-1 base3; use iterative
    pid=np.zeros(len(T),dtype=np.int64)
    for j in range(i): pid=pid*3+dig[:,j]
    sym=dig[:,i].astype(np.int64)
    levels.append((i,npref,pid,sym))
# syndrome addition lookup idx[s,c]
coords=np.array([(c//49,(c//7)%7,c%7) for c in range(343)],dtype=np.int16)
addidx=np.zeros((343,343),dtype=np.int32)
for s in range(343):
    s0,s1,s2=(s//49,(s//7)%7,s%7)
    addidx[s]=((coords[:,0]+s0)%7)*49+((coords[:,1]+s1)%7)*7+((coords[:,2]+s2)%7)
# vectorized phi on grid for fast R_phi evaluations
_CG=np.linspace(1/7,1,200001)
_best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1.0/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1.0/_m+_db; _a=1.0/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None)
        _ent=-_k*(_b*np.log(_b) if False else _b*np.log(_b))-(_m-_k)*_a*np.log(_a)
        _cand=np.where(_good,_ent,np.inf); _best=np.minimum(_best,_cand)
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,np.log(7),_best))
def phi_arr(C):
    return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
def eval_q(q, timing=False):
    q=np.asarray(q,float); q=q/q.sum(); active=np.where(q>1e-13)[0]
    accR2=0.0; accRphi=0.0; accE=0.0
    for s in active:
        qt=q[addidx[s][code]]
        Z=float(W@qt)
        if Z<=1e-300: continue
        E=float(Wwt@qt)/Z
        r2=0.0; rp=0.0
        for i,npref,pid,sym in levels:
            w=W*qt
            pref=np.bincount(pid,weights=w,minlength=npref)
            symm=np.bincount(pid*3+sym,weights=w,minlength=npref*3).reshape(npref,3)
            C=np.zeros(npref); nz=pref>1e-300
            C[nz]=np.sum(symm[nz]**2,axis=1)/(pref[nz]**2)
            prob=pref[nz]/Z
            r2-=float(np.sum(prob*np.log(C[nz])))
            rp+=float(np.sum(prob*phi_arr(C[nz])))
        qs=float(q[s]); accR2+=qs*r2; accRphi+=qs*rp; accE+=qs*E
    target=accE*math.log(1/u1)
    return {"R2":accR2-target,"R_phi":accRphi-target,"E":accE,"target":target}

if __name__=="__main__":
    import time
    t0=time.time(); rows=[]
    vvals=[]
    for s in [0,1,2,3,4,5,6,7,49,342]:
        q=np.zeros(343); q[s]=1; v=eval_q(q); v["label"]="vertex%d"%s; vvals.append(v); rows.append(v)
    print("vertex subset done",round(time.time()-t0,2),"R2 range",min(v["R2"] for v in vvals),max(v["R2"] for v in vvals),"Rphi",min(v["R_phi"] for v in vvals),max(v["R_phi"] for v in vvals),flush=True)
    qu=np.ones(343)/343; vu=eval_q(qu); vu["label"]="uniform_q"; rows.append(vu); print("uniform_q",vu,"time",round(time.time()-t0,1),flush=True)
    rng=np.random.default_rng(20270201)
    for it in range(8):
        alpha=[0.1,0.3,1.0,3.0][it%4]; q=rng.dirichlet(np.ones(343)*alpha); v=eval_q(q); v["label"]="dirichlet%d_a%s"%(it,alpha); rows.append(v); print("dir",it,alpha,"R2",v["R2"],"Rphi",v["R_phi"],"time",round(time.time()-t0,1),flush=True)
    for it,eps in enumerate([.02,.05,.1,.2,.5]):
        q=rng.dirichlet(np.ones(343)); q=(1-eps)*np.eye(343)[0]+eps*q; v=eval_q(q); v["label"]="perturb_eps%s"%eps; rows.append(v); print("perturb",eps,"R2",v["R2"],"Rphi",v["R_phi"],"time",round(time.time()-t0,1),flush=True)
    out={"rows":rows,"n_samples":len(rows),"elapsed":time.time()-t0,
      "correct_evaluator":"R2/Rphi averaged over starting syndrome s~q with row weights q(s+Kd)W_d/Z_s; single-trie q(Kd) only s=0.",
      "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),
      "negative_R2":[r["label"] for r in rows if r["R2"]<=0],"negative_Rphi":[r["label"] for r in rows if r["R_phi"]<=0],
      "note":"partial full-simplex point evaluations: vertices subset, uniform,8 dense Dirichlet,5 dense vertex perturbations."}
    with open(OUT/"quotient_results.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
    print("MIN R2",out["min_R2"]["label"],out["min_R2"]["R2"],"MIN Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"],"neg",out["negative_R2"],out["negative_Rphi"],flush=True)
