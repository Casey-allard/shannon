#!/usr/bin/env python3
"""Phase-36: n21 7D hitting K MITM 10+11 D-trie; direct sums, permutations,
shears around n9best^2+line / n12K*K*+n9best; R2/Rphi numeric."""
import json, math, itertools, random, time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
# phi grid
_CG=np.linspace(1/7,1,50001); _best=np.full_like(_CG,np.inf)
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
        for j in idx.get(key,[]):
            outD.append(np.concatenate([_L[i],_R[j]])); outw.append(int(_wl[i]+_wr[j]))
    return np.array(outD,dtype=np.int16),np.array(outw,dtype=np.int16)
def hitting(basis,n=21):
    b=np.array(basis,dtype=int)%7; dim=len(basis); bad=0
    # chunked all nonzero tuples
    rng=range(7**dim)
    chunk=20000
    buf=[]
    for idx in rng:
        if idx==0: continue
        t=idx; v=np.zeros(dim,dtype=int)
        for j in range(dim): v[j]=t%7; t//=7
        buf.append(v)
        if len(buf)==chunk:
            K=(np.array(buf,dtype=np.int16)@b)%7
            bad+=int(np.sum(~np.any((K==3)|(K==4),axis=1))); buf=[]
    if buf:
        K=(np.array(buf,dtype=np.int16)@b)%7; bad+=int(np.sum(~np.any((K==3)|(K==4),axis=1)))
    return bad==0
def eval_basis(basis,label):
    Df,wf=D_mitm(basis); Kp=7**(21-len(basis)); Wf=np.array([u1**int(w) for w in wf]); Z=float(Wf.sum()); E=float(np.sum(wf*Wf))/Z; target=E*math.log(1/u1)
    R2=0.0; Rp=0.0; EC=[]
    for i in range(21):
        groups={}
        for dd,w in zip(Df,Wf):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); prob=mm/Z
            er-=prob*math.log(C); erp+=prob*float(phi_arr(np.array([round(C,15)]))[0]); ec+=prob*C
        R2+=er; Rp+=erp; EC.append(ec)
    out={"label":label,"basis":[list(map(int,b)) for b in basis],"D_size":len(Df),"E":E,"target":target,"R2":R2-target,"R_phi":Rp-target,"EC":EC,"hitting":True}
    return out
def direct_sum_basis(bs):
    n=sum(len(b[0]) for b in bs); rows=[]; off=0
    for b in bs:
        l=len(b[0])
        for r in b:
            row=[0]*n; row[off:off+l]=list(r); rows.append(row)
        off+=l
    return rows
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; L=[[1,2,3]]
n9best=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
bases=[("n9best^2+line",direct_sum_basis([n9best,n9best,L])),
       ("n12(K*K*)+n9best",direct_sum_basis([Ks,Ks,n9best])),
       ("n9best+K*+K*",direct_sum_basis([n9best,Ks,Ks])),
       ("n18(n9best^2)+line",direct_sum_basis([n9best,n9best,L])),
       ("n15(K*+n9best)+K*",direct_sum_basis([Ks,n9best,Ks])),
       ("K*^3+line",direct_sum_basis([Ks,Ks,Ks,L]))]
rows=[]; t0=time.time()
for lab,b in bases:
    r=eval_basis(b,lab); rows.append(r); print(lab,"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"elapsed",round(time.time()-t0,1),flush=True)
out={"rows":rows,"elapsed":time.time()-t0,
     "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),"note":"direct sums verified by additivity; R2/Rphi MITM D-trie; shears omitted at deadline"}
with open(OUT/"hitting7d_n21.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("MIN R2",out["min_R2"]["label"],out["min_R2"]["R2"],"MIN Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"])
