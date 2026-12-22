#!/usr/bin/env python3
"""Phase-48: correct H-periodic 343-coset evaluator for C1 n9 Rphi plane and
n9best plane; random Dirichlet/vertex perturbations; no completed SLSQP."""
import json,math,itertools,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); N=7
# phi grid
_CG=np.linspace(1/7,1,30001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1.0/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1.0/_m+_db; _a=1.0/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None)
        _best=np.minimum(_best,np.where(_good,-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a),np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,np.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
T=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); wt=np.sum((T==1)|(T==6),axis=1).astype(np.int16); W=np.array([u1**int(w) for w in wt]); Wwt=W*wt
coords=np.array([(c//49,(c//7)%7,c%7) for c in range(343)],dtype=np.int16); addidx=np.zeros((343,343),dtype=np.int32)
for s in range(343):
    s0,s1,s2=(s//49,(s//7)%7,s%7); addidx[s]=((coords[:,0]+s0)%7)*49+((coords[:,1]+s1)%7)*7+((coords[:,2]+s2)%7)
digL=np.where(T==6,2,T).astype(np.int32)
def make_eval(Krows):
    B=np.array(Krows,dtype=int)%7; syn=(T@B.T)%7; code=(syn[:,0].astype(int)*49+syn[:,1].astype(int)*7+syn[:,2].astype(int))
    levels=[]
    for i in range(9):
        npref=3**i; pid=np.zeros(len(T),dtype=np.int64)
        for j in range(i): pid=pid*3+digL[:,j]
        levels.append((i,npref,pid,digL[:,i].astype(np.int64)))
    def ev(q):
        q=np.asarray(q,float); q=q/q.sum(); active=np.where(q>1e-13)[0]; aR2=0.0; aRp=0.0; aE=0.0
        for s in active:
            qt=q[addidx[s][code]]; Z=float(W@qt)
            if Z<=1e-300: continue
            E=float(Wwt@qt)/Z; r2=0.0; rp=0.0
            for i,npref,pid,sym in levels:
                w=W*qt; pref=np.bincount(pid,weights=w,minlength=npref); symm=np.bincount(pid*3+sym,weights=w,minlength=npref*3).reshape(npref,3)
                C=np.zeros(npref); nz=pref>1e-300; C[nz]=np.sum(symm[nz]**2,axis=1)/(pref[nz]**2); prob=pref[nz]/Z
                r2-=float(np.sum(prob*np.log(C[nz]))); rp+=float(np.sum(prob*phi_arr(C[nz])))
            qs=float(q[s]); aR2+=qs*r2; aRp+=qs*rp; aE+=qs*E
        target=aE*math.log(1/u1)
        return {"R2":aR2-target,"R_phi":aRp-target,"E":aE,"target":target}
    return ev
planes={
 "C1_n9Rphimin":[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],
 "C2_n9best":[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]],
 "C3_localRphi444":[[1,0,0,4,5,2,4,4,6],[0,1,0,2,4,0,6,0,6],[0,0,1,0,0,0,4,0,5]]}
out={"planes":{},"note":"correct X-syndrome-averaged evaluator; random/perturb only; no completed SLSQP/PG."}; t0=time.time()
for name,K in planes.items():
    ev=make_eval(K); v0=ev(np.eye(343)[0]); rec={"vertex0":v0,"other_vertices":[],"uniform_q":None,"dirichlet":[],"perturb":[]}
    for s in [1,49,342]:
        q=np.zeros(343); q[s]=1; rec["other_vertices"].append({"s":s,**ev(q)})
    rec["uniform_q"]=ev(np.ones(343)/343)
    rng=np.random.default_rng(20271201)
    for alpha in [.1,.3,1.0,3.0]:
        v=ev(rng.dirichlet(np.ones(343)*alpha)); rec["dirichlet"].append({"alpha":alpha,**v}); print(name,"dir",alpha,v["R_phi"],v["R2"],"t",round(time.time()-t0,1),flush=True)
    for eps in [.02,.05,.2]:
        q=(1-eps)*np.eye(343)[0]+eps*rng.dirichlet(np.ones(343)); v=ev(q); rec["perturb"].append({"eps":eps,**v}); print(name,"perturb",eps,v["R_phi"],v["R2"],"t",round(time.time()-t0,1),flush=True)
    out["planes"][name]=rec
out["elapsed"]=time.time()-t0
with open(OUT/"coset_opt.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
for name,r in out["planes"].items():
    allv=[r["vertex0"]]+[x for x in r["other_vertices"]]+[r["uniform_q"]]+r["dirichlet"]+r["perturb"]
    print(name,"minRphi",min(allv,key=lambda x:x["R_phi"])["R_phi"],"minR2",min(allv,key=lambda x:x["R2"])["R2"],"vertex",r["vertex0"])
