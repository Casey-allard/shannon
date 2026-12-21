#!/usr/bin/env python3
"""Exact rational enumeration of ALL KKT points at n=1, C7, for s in
{14/25, 57/100, 29/50, 59/100, 3/5}: enumerate all 2^7 supports, solve
W_SS p=m1 rationally, accept p>0 on S and (Wp)_x>=m off S (KKT; not necessarily
local/global minima).  Test TRMI(1/8), RENYI(3/2), RENYI-LP on every KKT point.
"""
import json, math, runpy
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
mod=runpy.run_path(str(PH0.parent/"scripts"/"01_n1_exact.py"))
kkt_candidates=mod["kkt_candidates"]; Arow=mod["Arow"]
N=7
rows=[]; allpts=[]
for sv in [F(14,25),F(57,100),F(29,50),F(59,100),F(3,5)]:
    s=float(sv); W,cands=kkt_candidates(sv)
    minm=min(m for m,S,p,sl in cands)
    for m,S,p,sl in cands:
        # exact stats
        E=sum(p[x]*p[y]*W[x][y]*Arow(x,y) for x in S for y in S)/m
        H=-sum(float(v)*math.log(float(v)) for v in p.values())
        mf=float(m); Delta=H+math.log(mf); Lam=float(E)
        I=float(E)*math.log(s)+math.log(1/mf)
        beta=Delta/I if I>0 else None
        qx=sum(v*v for v in p.values())/m
        eta=1-float(qx)
        # RENYI3/2
        r=s**1.5; fr=sum(float(p[x])*float(p[y])*(r**Arow(x,y)) for x in S for y in S if Arow(x,y) is not None) if False else None
        # sum over all pairs x,y in V with W_s positive: use support? p zero outside; Arow=0/1 and compatible if equal or adjacent
        fr=0.0
        for x in S:
            for y in S:
                d=(x-y)%N
                if d==0: a=0
                elif d in (1,6): a=1
                else: continue
                fr+=float(p[x])*float(p[y])*(r**a)
        D=2*math.log(fr/(mf**1.5)) if fr>0 else None
        ren=8*Delta/D if D and D>0 else None
        # LP bound
        Ln=-math.log(mf); Fn=float(qx)+eta*math.sqrt(s)  # n=1 exact F_1=q_x+eta sqrt(s)
        B=Ln+2*math.log(Fn) if Fn>0 else None
        lpm=(8*Delta-B) if B is not None else None
        row={"s":[sv.numerator,sv.denominator],"s_float":s,"support":S,"m":str(m),"m_float":mf,
             "is_global":bool(m==minm),"off_min_slack":(str(sl) if sl is not None else None),
             "Delta":Delta,"Lambda":Lam,"I_q":I,"beta":beta,"TRMI_pass":bool(beta is not None and beta>=0.125),
             "D32":D,"RENYI32_ratio":ren,"RENYI32_pass":bool(ren is not None and ren>=1),
             "LP_margin":lpm,"RENYI_LP_pass":bool(lpm is not None and lpm>=0)}
        allpts.append(row)
    sub=[r for r in allpts if r["s"]==[sv.numerator,sv.denominator]]
    print("s=%s n_KKT=%d n_global=%d min_beta=%.6f min_RENYI=%.6f min_LP_margin=%.6f violations=%d/%d/%d"%(
        sv,len(sub),sum(1 for r in sub if r["is_global"]),
        min(r["beta"] for r in sub if r["beta"] is not None),
        min(r["RENYI32_ratio"] for r in sub if r["RENYI32_ratio"] is not None),
        min(r["LP_margin"] for r in sub if r["LP_margin"] is not None),
        sum(1 for r in sub if not r["TRMI_pass"]),sum(1 for r in sub if not r["RENYI32_pass"]),sum(1 for r in sub if not r["RENYI_LP_pass"])),flush=True)
with open(OUT/"n1_all_kkt.json","w") as f: f.write(json.dumps({"rows":allpts},indent=2)+"\n")
