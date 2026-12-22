#!/usr/bin/env python3
"""Phase-58: correct coset evaluator C1; all342 ray 1st/2nd finite diff,
ray profiles; random-direction second derivatives at sparse mixtures; exact Rphi."""
import json,math,itertools,time,random
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); N=7
_CG=np.linspace(1/7,1,10001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1/_m+_db; _a=1/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None); _best=np.minimum(_best,np.where(_good,-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a),np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,np.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
T=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); wt=np.sum((T==1)|(T==6),axis=1).astype(np.int16); W=np.array([u1**int(w) for w in wt]); Wwt=W*wt
coords=np.array([(c//49,(c//7)%7,c%7) for c in range(343)],dtype=np.int16); addidx=np.zeros((343,343),dtype=np.int32)
for s in range(343):
    s0,s1,s2=(s//49,(s//7)%7,s%7); addidx[s]=((coords[:,0]+s0)%7)*49+((coords[:,1]+s1)%7)*7+((coords[:,2]+s2)%7)
K=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]; B=np.array(K,dtype=int)%7; syn=(T@B.T)%7; code=(syn[:,0].astype(int)*49+syn[:,1].astype(int)*7+syn[:,2].astype(int))
digL=np.where(T==6,2,T).astype(np.int32); levels=[]
for i in range(9):
    npref=3**i; pid=np.zeros(len(T),dtype=np.int64)
    for j in range(i): pid=pid*3+digL[:,j]
    levels.append((npref,pid,digL[:,i].astype(np.int64)))
def ev(q):
    q=np.asarray(q,float); q=q/q.sum(); active=np.where(q>1e-13)[0]; aR2=0.0; aRp=0.0; aE=0.0
    for s in active:
        qt=q[addidx[s][code]]; Z=float(W@qt)
        if Z<=1e-300: continue
        E=float(Wwt@qt)/Z; r2=0.0; rp=0.0
        for npref,pid,sym in levels:
            w=W*qt; pref=np.bincount(pid,weights=w,minlength=npref); symm=np.bincount(pid*3+sym,weights=w,minlength=npref*3).reshape(npref,3)
            C=np.zeros(npref); nz=pref>1e-300; C[nz]=np.sum(symm[nz]**2,axis=1)/(pref[nz]**2); prob=pref[nz]/Z
            r2-=float(np.sum(prob*np.log(C[nz]))); rp+=float(np.sum(prob*phi_arr(C[nz])))
        qs=float(q[s]); aR2+=qs*r2; aRp+=qs*rp; aE+=qs*E
    target=aE*math.log(1/u1); return {"R2":aR2-target,"R_phi":aRp-target,"E":aE,"target":target}
t0=time.time(); q0=np.zeros(343); q0[0]=1; b0=ev(q0); print("baseline",b0,flush=True)
out={"baseline":b0,"rays":[],"ray_profiles":[],"sparse_hessian":[],"random_dirs":[],"notes":"correct X-syndrome evaluator; boundary ray one-sided finite diff h=1e-3 mainly; φ grid10001"}
# all342 rays: values at t = h,2h,4h for one-sided derivatives; and profile grid
ts_prof=[.01,.02,.05,.1,.2,.35,.5,.75,1.0]
for g in range(1,343):
    eg=np.zeros(343); eg[g]=1
    vals=[]
    for h in [5e-4,1e-3,2e-3]:
        v0=b0["R_phi"]; v1=ev((1-h)*q0+h*eg)["R_phi"]; v2=ev((1-2*h)*q0+2*h*eg)["R_phi"]
        d1=( -3*v0+4*v1-v2)/(2*h); d2=(v0-2*v1+v2)/(h*h); vals.append((h,d1,d2))
    d1,d2=vals[1][1],vals[1][2]; rec={"g":g,"d1_h1e-3":d1,"d2_h1e-3":d2,"d2_h5e-4":vals[0][2],"d2_h2e-3":vals[2][2],"Rphi_t0.5":None,"min_profile":1e9,"t_min":None}
    for t in ts_prof:
        q=(1-t)*q0+t*eg; rp=ev(q)["R_phi"]
        if rp<rec["min_profile"]: rec["min_profile"]=rp; rec["t_min"]=t
    out["rays"].append(rec)
    if g%50==0: print("ray",g,"t",round(time.time()-t0,1),flush=True)
neg=[r for r in out["rays"] if r["d2_h1e-3"]< -1e-4]; neg.sort(key=lambda r:r["d2_h1e-3"])
out["negative_curvature"]={"count":len(neg),"most_negative":neg[:10]}
best_ray=min(out["rays"],key=lambda r:r["min_profile"]); out["best_ray"]=best_ray
print("rays done",round(time.time()-t0,1),"negD2",len(neg),"best_ray",best_ray,"mostneg",neg[:3],flush=True)
# random directions at sparse mixtures q=(1-eps)delta0+eps e_g
rng=random.Random(20271801)
for g,eps in [(1,.2),(1,.5),(100,.3),(200,.5)]:
    qm=np.zeros(343); qm[0]=1-eps; qm[g]=eps; base=ev(qm)["R_phi"]
    dirs=[]
    for it in range(15):
        v=np.zeros(343)
        # random sparse direction among 2-4 cosets including support; sum zero via pairs
        idx=rng.sample(range(343),4); cs=[rng.uniform(-1,1) for _ in idx]; cs[-1]=-sum(cs[:-1]); 
        for j,c in zip(idx,cs): v[j]+=c
        # only direction along support zeros outside; small t feasible? use direction in full coords with zero at unsupported? must preserve nonneg outside=0 so v outside support must be >=0 for t>0 unless return; restrict v to support {0,g} sum0 = +/-1
        v=np.zeros(343); v[0]=1; v[g]=-1; # feasible for small t positive/negative if interior both positive
        h=1e-3; rp=ev(qm+h*v)["R_phi"]; rm=ev(qm-h*v)["R_phi"]; d2=(rp-2*base+rm)/(h*h); dirs.append({"it":it,"d2":d2,"R_plus":rp,"R_minus":rm})
    out["sparse_hessian"].append({"g":g,"eps":eps,"base":base,"dirs":dirs,"min_d2":min(d["d2"] for d in dirs)})
    print("sparse",g,eps,"base",base,"min_d2",min(d["d2"] for d in dirs),flush=True)
# random directions at qmix=(.9 delta0+.1 uniform on 3 random cosets?) sum zero tangent; sample directions in support & line search negative direction
for eps in [.1,.3]:
    for it in range(5):
        idx=rng.sample(range(1,343),6); qm=np.zeros(343); qm[0]=1-eps
        for j in idx: qm[j]=eps/len(idx)
        base=ev(qm)["R_phi"]
        v=np.zeros(343)
        vals=[rng.uniform(-1,1) for _ in range(len(idx)+1)]; vals[-1]=-sum(vals[:-1]); v[0]=vals[0]; 
        for j,val in zip(idx,vals[1:]): v[j]=val
        h=2e-3; rp=ev(qm+h*v)["R_phi"]; rm=ev(qm-h*v)["R_phi"]; d1=(rp-rm)/(2*h); d2=(rp-2*base+rm)/(h*h)
        # line search t only feasible while qm+t v>=0; sample positive/negative t
        best=base; bt=0.0
        for t in [-.05,-.02,-.01,.01,.02,.05,.1,.2]:
            qn=qm+t*v
            if np.min(qn)>=-1e-12:
                rn=ev(np.clip(qn,0,None))["R_phi"]
                if rn<best: best=rn; bt=t
        out["random_dirs"].append({"eps":eps,"it":it,"base":base,"d1":d1,"d2":d2,"best_line":best,"t_best":bt})
print("random dirs done",round(time.time()-t0,1),flush=True)
out["elapsed"]=time.time()-t0
out["targets"]={"n9_Rphi":0.429682791149131}
with open(OUT/"c1_curvature.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("DONE",out["elapsed"],flush=True)
