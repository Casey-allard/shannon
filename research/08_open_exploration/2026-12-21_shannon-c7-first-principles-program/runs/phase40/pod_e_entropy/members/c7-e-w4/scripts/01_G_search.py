#!/usr/bin/env python3
"""Phase-40: verify n21 general G=[I7|C14]; fast hitting on 78124 bad systematic
vectors; MITM10+11 D-trie R2/Rphi; limited random multi-entry C edits/permutations."""
import json,math,itertools,random,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P40=HERE.parents[4]; Gfile=P40/"phase39/pod_s_spectral/lead/outputs/w1_new_G.json"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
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
def enumd(k):
    T=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int16); w=np.sum((T==1)|(T==6),axis=1).astype(np.int16); return T,w
_L,_wl=enumd(10); _R,_wr=enumd(11)
def D_mitm(basis):
    B=np.array(basis,dtype=int)%7; sL=(_L@B[:,:10].T)%7; sR=(_R@B[:,10:].T)%7
    idx={}
    for j in range(len(_R)):
        key=tuple(int(x) for x in ((-sR[j])%7)); idx.setdefault(key,[]).append(j)
    outD=[]; outw=[]
    for i in range(len(_L)):
        key=tuple(int(x) for x in sL[i])
        for j in idx.get(key,[]): outD.append(np.concatenate([_L[i],_R[j]])); outw.append(int(_wl[i]+_wr[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def eval_basis(basis,label):
    Df,wf=D_mitm(basis); Kp=7**(21-len(basis)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); Z2=float(np.sum((u1*u1)**wf)); E=float(np.sum(wf*Wf))/Z; m=Z/Kp; Cfull=Z2/(Kp*Kp*m*m); target=E*math.log(1/u1); Rfull=-math.log(Cfull)-target
    R2=0; Rp=0
    for i in range(21):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0; erp=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z; er-=p*math.log(C); erp+=p*float(phi_arr(np.array([round(C,15)]))[0])
        R2+=er; Rp+=erp
    return {"label":label,"basis":[list(map(int,b)) for b in basis],"D_size":len(Df),"E":E,"target":target,"C_full":Cfull,"R2":R2-target,"R_phi":Rp-target,"R_J":-math.log(Cfull)*0-0,"R_full":Rfull}
# bad systematic points: a in {0,±1,±2}^7 \ {0}
B=np.array(list(itertools.product((0,1,6,2,5),repeat=7)),dtype=np.int16); B=B[np.any(B!=0,axis=1)]
print("B",B.shape,flush=True)
def residual(G):
    K=np.array(G,dtype=int)%7
    # systematic verify first7 I
    is_sys=np.array_equal(K[:,:7],np.eye(7,dtype=int)%7)
    if is_sys:
        V=(B@K[:,7:])%7; bad=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
    else:
        # full nonzero coeffs for general; expensive but chunked
        bad=0
        for start in range(1,7**7,50000):
            idx=np.arange(start,min(start+50000,7**7)); X=np.zeros((len(idx),7),dtype=np.int16); t=idx.copy()
            for j in range(7): X[:,j]=(t%7).astype(np.int16); t//=7
            V=(X@K)%7; bad+=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
    return bad,is_sys
d=json.loads(Gfile.read_text()); G0=np.array(d["G"],dtype=int)%7; C0=G0[:,7:].copy()
print("G shape",G0.shape,"rank",np.linalg.matrix_rank(G0.astype(float)),"res",residual(G0)[0],flush=True)
t0=time.time(); r0=eval_basis(G0,"G_original"); print("EVAL original D",r0["D_size"],"E",r0["E"],"R2",r0["R2"],"Rphi",r0["R_phi"],"Rfull",r0["R_full"],"t",round(time.time()-t0,1),flush=True)
rows=[r0]; rng=random.Random(20270701); trials=0; hits=0; evaluated=1; t1=time.time()
# limited random multi-entry edits in C14; keep systematic form; hit test B only
while trials<400 and evaluated<4 and time.time()-t0<35:
    trials+=1; C=C0.copy(); nops=rng.choice([1,1,2,3])
    for _ in range(nops):
        i=rng.randrange(7); j=rng.randrange(14); C[i,j]=(C[i,j]+rng.choice([-2,-1,1,2]))%7
    G=np.hstack([np.eye(7,dtype=int),C]); bad,_=residual(G)
    if bad!=0: continue
    hits+=1
    r=eval_basis(G,"edit_t%d"%trials); r["trials"]=trials; rows.append(r); evaluated+=1
    print("EVAL edit",trials,"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"],"t",round(time.time()-t0,1),flush=True)
out={"original_verified":{"rank":int(np.linalg.matrix_rank(G0.astype(float))),"hitting_bad_78124":residual(G0)[0],"D_size":r0["D_size"],"E":r0["E"],"target":r0["target"],"C_full":r0["C_full"],"R2":r0["R2"],"R_phi":r0["R_phi"],"R_full":r0["R_full"]},
     "rows":rows,"trials":trials,"hitting_hits":hits,"n_evaluated":len(rows),"elapsed":time.time()-t0,
     "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),
     "negative_R2":[r["label"] for r in rows if r["R2"]<=0],"negative_Rphi":[r["label"] for r in rows if r["R_phi"]<=0],
     "below_n9_R2":[r["label"] for r in rows if r["R2"]<0.006290758767103943],"below_n9_Rphi":[r["label"] for r in rows if r["R_phi"]<0.429682791149131],
     "note":"systematic C14 edits only; fast hitting on78124 bad systematic vectors; MITM10+11 D-trie; limited search; no permutations/shears done."}
with open(OUT/"G_search.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("DONE",out["n_evaluated"],out["trials"],out["hitting_hits"],"min",out["min_R2"]["label"],out["min_R2"]["R2"],out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"])
