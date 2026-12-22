#!/usr/bin/env python3
"""Phase97 w1 task2 part A: full-spectrum coset loss tables for all factor
records n9,n12,n15,n18,n21, alternate A-coset statements, rank2 bound inputs."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import lib97eval as V
import lib96 as L
OUT=HERE.parent/"outputs"

def enc(v): return int(L.L.encode_mod7(np.asarray(v,dtype=np.int64)[None,:])[0])

def main():
    t0=time.time(); data=V.Data(); res={}
    for n in (9,12,15,18,21):
        R=data.spec[n]; R0=float(R[0]); idx=np.argsort(R)
        below=[int(i) for i in idx if R[i]<R0-1e-13]
        above=[int(i) for i in idx if R[i]>R0+1e-13]
        rec=dict(size=int(R.size),R0=R0,n_below=len(below),n_above=len(above),
                 below=[(int(i),float(R0-R[i])) for i in below[:10]],
                 loss_min=float(R[idx][idx.size-len(above)]-R0) if above else None,
                 above_min=[(int(i),float(R[i]-R0)) for i in above[:10]])
        if n in (12,21):
            rA=4 if n==12 else 7; A="n%d"%n; t=L.TSTAR[A]
            span={enc((c*t)%7):c for c in range(7)}
            rec["span"]=[dict(c=c,code=span.get(enc((c*t)%7)),loss=R[span[enc((c*t)%7)]]-R0 if enc((c*t)%7) in span else None) for c in range(7)]
            outside=[int(i) for i in above if int(i) not in span]
            outs=sorted(outside,key=lambda i:R[i])
            rec["outside_span_min"]=[dict(code=int(i),loss=float(R[i]-R0),vec=L.code_to_vec(int(i),rA).tolist()) for i in outs[:10]]
            rec["loss_min_outside_span"]=float(R[outs[0]]-R0)
            rec["delta"]=float(R[span[enc(t)]]-R0)*-1.0
        res[str(n)]=rec
        print("n",n,"R0",R0,"below",len(below),"losss_min",rec["loss_min"],
              "outside_span_min",rec.get("loss_min_outside_span"),flush=True)
    # rank2 / rank1 gain formulas and threshold table
    # gain(rank>=2) <= delta-(delta+loss_min_outside)*L, L=min_{a!=0}P(a.y!=0)
    formulas={}
    for A in ("n21","n12"):
        n=int(A[1:]); R=data.spec[n]; R0=float(R[0]); delta=float(data.tabs[A][0]-data.tabs[A][1])
        loss=res[str(n)]["loss_min_outside_span"]; lm=res[str(n)]["loss_min"]
        # thresholds: to beat doing nothing (gain>0): L < delta/(delta+lm)
        # to beat best single-column gain delta*p at source pmax p: L < delta*(1-p)/(delta+lm)
        for p in (0.5101904411334427,0.522738904256,0.5260475418008436):
            formulas.setdefault(A,{})[f"p_{p:.10f}"]=dict(
                L_beat_zero=float(delta/(delta+lm)),
                L_beat_coord=float(delta*(1-p)/(delta+lm)),
                coord_gain=float(delta*p),
                bound_if_L_equals_Pcoord=float(delta-(delta+lm)*p))
    res["rank2_thresholds"]=formulas
    # Exact statements on alternate single-coset targets: scalar table and losses
    alt={}
    for A in ("n21","n12"):
        tab=data.tabs[A].tolist(); R0=tab[0]
        alt[A]=dict(table=[float(x) for x in tab],loss_vs_R0=[float(x-R0) for x in tab],
            gain_coordinate_into_coset_c=[float(R0-tab[c])*1.0 for c in range(7)])
    res["alternate_coset_statement"]=alt
    res["elapsed"]=round(time.time()-t0,2)
    (OUT/"05_alt_cosets_spectra.json").write_text(json.dumps(res,indent=1))
    print("elapsed",res["elapsed"])

if __name__=="__main__": main()
