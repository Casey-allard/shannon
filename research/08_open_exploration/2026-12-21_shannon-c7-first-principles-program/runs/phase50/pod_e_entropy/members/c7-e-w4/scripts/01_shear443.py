#!/usr/bin/env python3
"""Phase-50: read prior all343 shear scans, independently scan C1 n9 base all343
rank1 shear extensions K12=(v_i|phi_i)+row(0|L), exact D-trie R2/Rphi."""
import json,math,itertools,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P44=HERE.parents[4]/"phase44/pod_s_spectral/w1_n12_nonsemigroup/outputs/01_n12_shear_scan.json"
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
def stats(D,w,n=12):
    W=np.asarray(w,float); Z=float(W.sum()); prob=W/Z; aa=np.sum(D!=0,axis=1).astype(float); E=float(np.sum(prob*aa)); target=E*LN
    Cfull=float(np.sum(prob*prob)); R2=0.0; Rp=0.0; EC=np.zeros(n)
    for i in range(n):
        groups={}
        for dd,ww in zip(D,prob):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=ww
        er=0.0; erp=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); er-=mm*math.log(C); erp+=mm*float(phi_arr(np.array([round(C,15)]))[0]); EC[i]+=mm*C
        R2+=er; Rp+=erp
    return {"D":len(D),"R2":R2-target,"R_phi":Rp-target,"R_J":float(-np.sum(np.log(EC))-target),"R_full":-math.log(Cfull)-target,"E":E,"C_full":Cfull,"target":target}
D9=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); wt9=np.sum(D9!=0,axis=1); V=np.array([1,1,6],dtype=int)
def scan(K9):
    syn=(D9.astype(np.int16)@K9.T)%7; by={}
    for idx,row in enumerate(syn): by.setdefault(tuple(int(x) for x in row),[]).append(idx)
    idx0=np.array(by.get((0,0,0),[]),dtype=int); rows=[]; t0=time.time(); best={k:(1e9,None) for k in ['R2','R_phi','R_J','R_full']}; Ds=[]
    for s in itertools.product(range(7),repeat=3):
        dneg=np.array(by.get(tuple((-x)%7 for x in s),[]),dtype=int); dpos=np.array(by.get(s,[]),dtype=int)
        ds=np.vstack([np.hstack([D9[idx0],np.zeros((len(idx0),3),dtype=np.int8)]),np.hstack([D9[dneg],np.tile(V,(len(dneg),1)).astype(np.int8)]),np.hstack([D9[dpos],np.tile((-V)%7,(len(dpos),1)).astype(np.int8)])])
        wt=np.sum(ds!=0,axis=1); w=np.array([u1**int(x) for x in wt]); st=stats(ds,w); Ds.append(len(ds))
        row={"s":list(s),"D":len(ds),**{k:st[k] for k in ["R2","R_phi","R_J","R_full"]}}; rows.append(row)
        for k in best:
            if st[k]<best[k][0]: best[k]=(st[k],list(s))
    return rows,best,Ds,round(time.time()-t0,2)
out={"prior_summary":{},"new_C1_scan":{}}
p=json.loads(P44.read_text())
for name,s in p["scans"].items():
    out["prior_summary"][name]={"best":{k:{"value":v["value"],"s":v["s"]} for k,v in s["best"].items()},"D_min":s["D_min"],"D_max":s["D_max"],"seconds":s["seconds"],"n_shears":len(s["rows"])}
    print("prior",name,"minRphi",s["best"]["R_phi"]["value"],"s",s["best"]["R_phi"]["s"],flush=True)
# independent C1 base (RREF n9 Rphi-min rows) all343 shears
C1=np.array([[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],dtype=int)
rows,best,Ds,sec=scan(C1); out["new_C1_scan"]={"best":{k:{"value":v[0],"s":v[1]} for k,v in best.items()},"rows":rows,"D_min":min(Ds),"D_max":max(Ds),"seconds":sec}
print("C1 scan sec",sec,"D",min(Ds),max(Ds),"bestRphi",best["R_phi"],"bestR2",best["R2"],flush=True)
out["targets"]={"n9_Rphi":0.429682791149131,"n12_record_Rphi":0.569253308209}
bestRm=min(out["new_C1_scan"]["rows"],key=lambda r:r["R_phi"]); bestR2=min(out["new_C1_scan"]["rows"],key=lambda r:r["R2"])
print("BEST C1",bestRm,bestR2)
(OUT/"shear_scan.json").write_text(json.dumps(out,indent=2)+"\n")
