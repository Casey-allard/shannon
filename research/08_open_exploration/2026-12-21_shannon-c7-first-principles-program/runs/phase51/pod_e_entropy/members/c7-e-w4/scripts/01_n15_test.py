#!/usr/bin/env python3
"""Phase-51: n15 extension of D141 Rphi record by line; random shear/order samples; n18 record checks."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); LN=math.log(1/u1)
# phi grid
_CG=np.linspace(1/7,1,10001); _best=np.full_like(_CG,np.inf)
for _m in range(2,8):
    _V=_CG-1/_m; _ok=_V>=-1e-14
    for _k in range(1,_m):
        _db=np.sqrt(np.maximum(0,_V)*(_m-_k)/(_k*_m)); _da=np.sqrt(np.maximum(0,_V)*_k/((_m-_k)*_m)); _b=1/_m+_db; _a=1/_m-_da
        _good=_ok&(_a>=-1e-9); _a=np.clip(_a,1e-300,None); _b=np.clip(_b,1e-300,None); _best=np.minimum(_best,np.where(_good,-_k*_b*np.log(_b)-(_m-_k)*_a*np.log(_a),np.inf))
_PHIG=np.where(_CG>=1,0.0,np.where(_CG<=1/7+1e-15,math.log(7),_best))
def phi_arr(C): return np.interp(C,_CG,_PHIG,left=math.log(7),right=0.0)
def enumd(k):
    T=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int16); w=np.sum((T==1)|(T==6),axis=1).astype(np.int16); return T,w
L7,wl=enumd(7); R8,wr=enumd(8)
def D_mitm15(K):
    K=np.array(K,dtype=int)%7; sL=(L7@K[:,:7].T)%7; sR=(R8@K[:,7:].T)%7; idx={}
    for j in range(len(R8)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(L7)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]): outD.append(np.concatenate([L7[i],R8[j]])); outw.append(int(wl[i]+wr[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
P5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int16); P5=P5[np.any(P5!=0,axis=1)]
def hitting(K): K=np.array(K,dtype=int)%7; return int(np.sum(~np.any(((P5@K)%7==3)|((P5@K)%7==4),axis=1)))
def evalK(K,label):
    Df,wf=D_mitm15(K); n=15; Kp=7**(15-len(K)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; Cfull=Z2/(Z*Z); target=E*LN
    R2=0; Rp=0; EC=[]
    for i in range(n):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0; erp=0; ec=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z; er-=p*math.log(C); erp+=p*float(phi_arr(np.array([round(C,15)]))[0]); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    return {"label":label,"D":len(Df),"E":E,"C_full":Cfull,"target":target,"R2":R2-target,"R_phi":Rp-target,"R_J":sum(-math.log(x) for x in EC)-target,"R_full":-math.log(Cfull)-target}
K141=[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]]
K141=np.array(K141,dtype=int)%7; L=[1,2,3]; w=[1,1,6]
def build(S=None,perm=None):
    if S is None: S=np.zeros((4,3),dtype=int)
    K=np.zeros((5,15),dtype=int); K[:4,:12]=K141; K[:4,12:]=(np.array(S,dtype=int)%7); K[4,12:]=L
    K=(K.astype(int)%7)
    if perm is not None: K=K[:,perm]
    return K
t0=time.time(); out={"records":{},"candidates":[],"shear_samples":[],"perm_samples":[]}
# product direct base
Kprod=build(); rp=evalK(Kprod,"D141+L direct"); rp["hitting_bad"]=hitting(Kprod); out["records"]["D141_plus_line"]=rp; print("PROD",rp,flush=True)
# verify product additive expected
# random coordinate permutations of product (line coords can move)
rng=random.Random(20271301); best_r2=rp; best_rp=rp
for it in range(60):
    perm=list(range(15)); rng.shuffle(perm); K=Kprod[:,perm]; rr=evalK(K,"perm%d"%it); out["perm_samples"].append({"perm":perm,"R_phi":rr["R_phi"],"R2":rr["R2"],"D":rr["D"]})
    if rr["R_phi"]<best_rp["R_phi"]: best_rp=rr; print("NEW perm Rphi",it,rr["R_phi"],"R2",rr["R2"],flush=True)
    if rr["R2"]<best_r2["R2"]: best_r2=rr
print("perms done",len(out["perm_samples"]),"bestRphi",best_rp["R_phi"],"t",round(time.time()-t0,1),flush=True)
# shear samples S rows s_i w, s∈F7^4; random plus structured s all zero/unit combos
seen=set(); samples=[]
for s in [[0,0,0,0]]+[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,1],[6,6,6,6],[1,2,3,4]]:
    seen.add(tuple(s)); samples.append(list(s))
for _ in range(40):
    s=[rng.randrange(7) for _ in range(4)]; samples.append(s)
for s in samples:
    S=np.array([[si*wi for wi in w] for si in s],dtype=int)%7; K=build(S=S); rr=evalK(K,"shear"+str(s)); out["shear_samples"].append({"s":s,"R_phi":rr["R_phi"],"R2":rr["R2"],"D":rr["D"]})
    if rr["R_phi"]<best_rp["R_phi"]: best_rp=rr; print("NEW shear Rphi",s,rr["R_phi"],"R2",rr["R2"],flush=True)
    if rr["R2"]<best_r2["R2"]: best_r2=rr
print("shears done",len(out["shear_samples"]),"bestRphi",best_rp["R_phi"],"bestR2",best_r2["R2"],"t",round(time.time()-t0,1),flush=True)
out["best_Rphi"]=best_rp; out["best_R2"]=best_r2
out["targets"]={"n15_record_Rphi":0.72638980658,"n9_Rphi":0.429682791149,"n18_record_Rphi":0.859365582298}
out["elapsed"]=time.time()-t0
out["note"]="n15 D141+line product/shear/permutation samples; n18 not evaluated."
with open(OUT/"n15_tests.json","w") as f: f.write(json.dumps(out,indent=2,default=lambda o: bool(o) if isinstance(o,np.bool_) else (int(o) if isinstance(o,np.integer) else float(o)))+"\n")
print("DONE",out["elapsed"],"best",best_rp["R_phi"],best_r2["R2"])
