#!/usr/bin/env python3
"""Phase-52: n18 shears from K15=n12D141⊕line; MITM9+9 D-trie; sample s∈F7^5
product/unit/random; full16807 not completed."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); LN=math.log(1/u1)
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
L9,wl=enumd(9)
def D_mitm18(K):
    K=np.array(K,dtype=int)%7; sL=(L9@K[:,:9].T)%7; sR=(L9@K[:,9:].T)%7; idx={}
    for j in range(len(L9)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(L9)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]): outD.append(np.concatenate([L9[i],L9[j]])); outw.append(int(wl[i]+wl[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def evalK(K,label):
    Df,wf=D_mitm18(K); n=18; Kp=7**(18-len(K)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; Cfull=Z2/(Z*Z); target=E*LN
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
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
K15=np.array(K15,dtype=int)%7; w=np.array([5,5,2],dtype=int); L=np.array([1,2,3],dtype=int)
def build(s):
    s=np.array(s,dtype=int)%7; K=np.zeros((6,18),dtype=int); K[:5,:15]=K15; K[:5,15:]=(np.outer(s,w))%7; K[5,15:]=L; return K%7
out={"candidates":[],"note":"sample s; full16807 not completed"}; t0=time.time(); rng=random.Random(20271401)
samples=[[0,0,0,0,0]]+[[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1],[1,1,1,1,1],[6,6,6,6,6],[1,2,3,4,5]]
for _ in range(15): samples.append([rng.randrange(7) for _ in range(5)])
for s in samples:
    K=build(s); r=evalK(K,"s"+str(s)); r["s"]=s; out["candidates"].append(r); print(r["label"],"D",r["D"],"R2",r["R2"],"Rphi",r["R_phi"],"t",round(time.time()-t0,1),flush=True)
out["n_eval"]=len(out["candidates"]); out["elapsed"]=time.time()-t0
out["best_Rphi"]=min(out["candidates"],key=lambda r:r["R_phi"]); out["best_R2"]=min(out["candidates"],key=lambda r:r["R2"])
out["targets"]={"n18_Rphi":0.859365582298,"n9_Rphi":0.429682791149,"n15_Rphi":0.721743971163}
print("BEST Rphi",out["best_Rphi"]["label"],out["best_Rphi"]["R_phi"],"R2",out["best_Rphi"]["R2"],"BEST R2",out["best_R2"]["label"],out["best_R2"]["R2"],flush=True)
with open(OUT/"n18_shear.json","w") as f: f.write(json.dumps(out,indent=2,default=lambda o: bool(o) if isinstance(o,np.bool_) else (int(o) if isinstance(o,np.integer) else float(o)))+"\n")
