#!/usr/bin/env python3
"""Check whether single-square (all 49 translated Q0 cliques) subset sums of
X/E/T add any identities beyond known 188+552 + explicit 7 valid rows."""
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
    t0=time.time()
    CL,orb,layout=RC.build_model()
    orbX=orb["orbX"]; orbTE=orb["orbTE"]; offX=layout["offset_X"]
    E_param=layout["E_param"]; T_param=layout["T_param"]
    Q0=[CL.VERT_INDEX[q] for q in CL.QVERTS]
    # translate vertices: vertex index to coords
    coords=[tuple(v) for v in CL.VERTICES]
    vidx={v:i for i,v in enumerate(coords)}
    def q0_trans(t):
        tx,ty=t
        return [vidx[((coords[Q0[j]][0]+tx)%7,(coords[Q0[j]][1]+ty)%7)] for j in range(4)]
    def full(a): return list(range(a*49,(a+1)*49))
    def Xval(b,c): return {offX+int(orbX[b,c]):1+0j}
    def Eval(b,c):
        o=int(orbTE[b,c]); out={}
        for p,co in E_param.get(o,[]): out[p]=out.get(p,0)+co
        return out
    def Tval(b,c):
        o=int(orbTE[b,c]); out={}
        for p,co in T_param.get(o,[]): out[p]=out.get(p,0)+co
        return out
    def rows_from_val(val,S1,S2):
        out={}
        for b in S1:
            for c in S2:
                for k,v in val(b,c).items(): out[k]=out.get(k,0)+v
        return {k:v for k,v in out.items() if v!=0}
    # base rows
    r1=RC.ROUND1_W04/"outputs"
    meta=json.loads((r1/"sumrule_candidates_meta.json").read_text())
    zc=set(meta["zero_columns_info"]["zero_columns_sorted"])
    sr=np.load(r1/"sumrule_candidates.npz")
    known=[{} for _ in range(int(sr["shape"][0]))]
    for i,c,v in zip(sr["row"],sr["col"],sr["val"]): known[int(i)][int(c)]=int(v)
    zero=[{int(c):1} for c in zc]
    exp=json.loads((RC.OUT/"explicit_new_identities.json").read_text())
    good_labels=['X(B0,B0)-T(H0,B0) [Re]','X(B0,B0)-T(H0,B0) [Im]',
                 'E(H0,B0)-E(B0,H0) [Im]',
                 'E(H0,B0)-T(B0,B0) [Re]','E(H0,B0)-T(B0,B0) [Im]',
                 'T(B0,H0) [Im]','T(B1,H0) [Im]']
    good=[r["row"] for r in exp["rows"] if r["label"] in good_labels]
    assert len(good)==7
    # build true RREF base
    piv=RC.sparse_rref(known+zero+good,N)
    base=len(piv); print("base rank",base,"t",time.time()-t0,flush=True)
    good_set=set(good_labels)
    # sanity: each good row is independent of known+zero
    piv_known=RC.sparse_rref(known+zero,N)
    for r in exp["rows"]:
        if r["label"] in good_set:
            assert RC.reduce_against(piv_known, r["row"])
    print("all 7 good rows independent of known+zero",flush=True)
    # test single-square sums
    tests=[]
    # squares t=(tx,ty) mod7
    t1=time.time()
    for tx in range(7):
        for ty in range(7):
            Sq=q0_trans((tx,ty))
            for F,val in (("X",Xval),("E",Eval),("T",Tval)):
                # Q_t x full(msg 0), full(msg0) x Q_t, Q_t x Q_t
                for nm,S1,S2 in [("Qt,H0",Sq,full(0)),("H0,Qt",full(0),Sq),("Qt,Qt",Sq,Sq)]:
                    d=rows_from_val(val,S1,S2)
                    # split real/imag and test membership
                    for part in ("re","im"):
                        if part=="re":
                            row={k:int(round(v.real)) for k,v in d.items() if int(round(v.real))!=0}
                        else:
                            row={k:int(round(v.imag)) for k,v in d.items() if int(round(v.imag))!=0}
                        if not row: continue
                        cur=RC.reduce_against(piv,row)
                        if cur:
                            tests.append((F,nm,tx,ty,part,len(cur)))
    print("independent single-square rows:",len(tests),"examples",tests[:10],"t",time.time()-t1)
    (RC.OUT/"square_search_summary.json").write_text(json.dumps({
        "base_rank":base,"n_independent_single_square_rows":len(tests),
        "examples":tests[:20],"elapsed_s":round(time.time()-t0,2)},indent=1))
    print("done",time.time()-t0)

if __name__=="__main__":
    main()
