#!/usr/bin/env python3
"""Exact exhaustive rank1 linear-functional pmax scan on atom sources via FFT."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
MEMBER=HERE.parent
P97=MEMBER.parents[3]/"phase97"/"pod_e_entropy"/"members"/"c7-e-w1"/"scripts"
sys.path.insert(0,str(P97))
import lib96 as L
OUT=MEMBER/"resume_outputs"; OUT.mkdir(exist_ok=True)

def d_all(N,d):
    x=np.arange(N,dtype=np.int64); out=np.empty((N,d),dtype=np.int64)
    for i in range(d): out[:,i]=x%7; x//=7
    return out

def scan(B):
    D=B["D"].astype(np.int64)%7; p=B["p"]; d=B["d_eff"]; piv=B["piv"]
    z=D[:,piv]
    N=7**d
    codes=np.zeros(len(z),dtype=np.int64)
    for i in range(d): codes+=z[:,i]*(7**i)
    h=np.zeros(N); np.add.at(h,codes,p)
    H=np.fft.fftn(h.reshape((7,)*d)).ravel()
    allc=np.arange(N,dtype=np.int64)
    digs=d_all(N,d)
    # P0(a) = (1/7) sum_{c=0}^6 H[c*a]
    P0=np.zeros(N,dtype=np.complex128)
    for c in range(7):
        cc=(digs*c%7)@(7**np.arange(d))
        P0+=H[cc]
    P0=(P0.real/7.0)
    pnz=1.0-P0
    pnz[0]=0.0
    idx=np.argsort(-pnz)
    best=idx[:10]
    rows=[]
    a=0; a=np.zeros(d,dtype=np.int64)
    def vec_to_code(v):
        return int(v@(7**np.arange(d)))
    for code in best:
        v=digs[code].copy()
        rows.append(dict(code=int(code),vec=v.tolist(),pnz=float(pnz[code])))
    # coordinate pnz
    coords=[]
    for j in range(d):
        v=np.zeros(d,dtype=np.int64); v[j]=1
        coords.append(dict(j=int(piv[j]),pnz=float(pnz[vec_to_code(v)])))
    return dict(n=B["name"],d=d,pmax=float(pnz[idx[0]]),best=rows,coords=coords,
                coord_max=max(r["pnz"] for r in coords))

if __name__=="__main__":
    t0=time.time(); res={}
    for nm in ("n3","n6","n9","n12","n15","n18","n21"):
        B=L.build_B(nm)
        r=scan(B); res[nm]=r
        print(nm,"d",r["d"],"pmax_lin",r["pmax"],"coord_max",r["coord_max"],"best",r["best"][:3],flush=True)
    (OUT/"02_func_scan.json").write_text(json.dumps(res,indent=1))
    print("elapsed",round(time.time()-t0,2))
