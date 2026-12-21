#!/usr/bin/env python3
"""Identify explicit operator-cyclicity identities behind the 7 new rows."""
from __future__ import annotations
import sys, json, time
from fractions import Fraction
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import round2_common as RC
N=4957

def main():
    CL,orb,layout=RC.build_model()
    orbX=orb["orbX"]; orbTE=orb["orbTE"]
    offX=layout["offset_X"]; E_param=layout["E_param"]; T_param=layout["T_param"]
    Q0=[CL.VERT_INDEX[q] for q in CL.QVERTS]
    def full(a): return [a*49+u for u in range(49)]
    def q0(a): return [a*49+u for u in Q0]
    def Xval(b,c): return {offX+int(orbX[b,c]):1+0j}
    def Eval(b,c):
        o=int(orbTE[b,c]); out={}
        for p,co in E_param.get(o,[]): out[p]=out.get(p,0)+co
        return out
    def Tval(b,c):
        o=int(orbTE[b,c]); out={}
        for p,co in T_param.get(o,[]): out[p]=out.get(p,0)+co
        return out
    def sumrow(val,S1,S2):
        out={}
        for b in S1:
            for c in S2:
                for k,v in val(b,c).items(): out[k]=out.get(k,0)+v
        return {k:v for k,v in out.items() if v!=0}
    def sub(a,b): return {k:a.get(k,0)-b.get(k,0) for k in set(a)|set(b) if a.get(k,0)-b.get(k,0)!=0}
    def split(d):
        r={int(k):int(round(v.real)) for k,v in d.items() if int(round(v.real))!=0}
        im={int(k):int(round(v.imag)) for k,v in d.items() if int(round(v.imag))!=0}
        return r,im
    # explicit aggregate rows
    X_BB=sumrow(Xval,q0(0),q0(0))
    T_H0B0=sumrow(Tval,full(0),q0(0))
    E_HB=sumrow(Eval,full(0),q0(0))
    E_BH=sumrow(Eval,q0(0),full(0))
    T_B0B0=sumrow(Tval,q0(0),q0(0))
    T_B0H=sumrow(Tval,q0(0),full(0))
    T_B1H=sumrow(Tval,q0(1),full(0))
    named=[]
    for nm,d in [("X(B0,B0)-T(H0,B0)",sub(X_BB,T_H0B0)),
                 ("E(H0,B0)-E(B0,H0)",sub(E_HB,E_BH)),
                 ("E(H0,B0)-T(B0,B0)",sub(E_HB,T_B0B0)),
                 ("T(B0,H0)",T_B0H),
                 ("T(B1,H0)",T_B1H)]:
        r,im=split(d)
        if r: named.append((nm+" [Re]",r))
        if im: named.append((nm+" [Im]",im))
    print("explicit candidate rows:",[n for n,_ in named])
    # known rows
    r1=RC.ROUND1_W04/"outputs"
    meta=json.loads((r1/"sumrule_candidates_meta.json").read_text())
    zc=set(meta["zero_columns_info"]["zero_columns_sorted"])
    sr=np.load(r1/"sumrule_candidates.npz")
    known=[{} for _ in range(int(sr["shape"][0]))]
    for i,c,v in zip(sr["row"],sr["col"],sr["val"]): known[int(i)][int(c)]=int(v)
    zero=[{int(c):1} for c in zc]
    piv=RC.sparse_rref(known+zero,N)
    base=len(piv); print("base rank known+zeros",base)
    added=[]
    for nm,row in named:
        cur=RC.reduce_against(piv,row)
        if not cur:
            print("dependent:",nm); continue
        # insert this row into piv properly
        c=min(cur); pv=cur[c]
        cur={k:v/pv for k,v in cur.items()}
        for pc in list(piv):
            qr=piv[pc]
            if c in qr:
                f=qr[c]
                for k,v in cur.items():
                    nv=qr.get(k,0)-f*v
                    if nv==0: qr.pop(k,None)
                    else: qr[k]=nv
        piv[c]=cur
        added.append(nm); print("INDEPENDENT ADD:",nm,"rank",len(piv))
    print("total added",len(added),"final rank",len(piv),"free",N-len(piv))
    # save named new rows
    out={"base_rank":base,"added_labels":added,"final_rank":len(piv),"free_dim":N-len(piv),
         "rows":[{"label":nm,"row":row} for nm,row in named]}
    (RC.OUT/"explicit_new_identities.json").write_text(json.dumps(out,indent=1))

if __name__=="__main__":
    main()
