#!/usr/bin/env python3
"""Proved convexity upper bound on D_{3/2} using only (q_x, Lambda, n, s, m).

D_{3/2}=2 ln(E_q[s^{a/2}]/sqrt(m)).  Under q, Pr(a=0)=q_x,
E[a]=n Lambda, and a in {0} U {1,...,n}.  Since g(a)=s^{a/2} is convex on
[0,n], E_q[g(a)] is maximized (for fixed q_x and mean) by mass q_x at a=0 and
the remaining mass M=1-q_x put on the endpoints a=1 and a=n:
   w_n = (n Lambda - M)/(n-1)   (mass at n),   w_1 = M-w_n,
   U := q_x + w_1 s^{1/2} + w_n s^{n/2}  >= E_q[s^{a/2}],
   D_conv := 2 ln(U/sqrt(m)) >= D_{3/2}.
Hence the RENYI upper bound  D_conv <= 8 n Delta  is a sufficient (weaker,
provable-by-convexity) sublemma.  We test it at the key points.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH0=RUNS/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
PH1=RUNS/"phase1"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
rows=[]
def add(label,n,s,m,Delta,Lambda,qx):
    if isinstance(m,str): m=F(m)
    m=float(m); Delta=float(Delta); Lam=float(Lambda); qx=float(qx)
    M=1-qx; mu=n*Lam
    if mu<M-1e-12 or n==1:
        # n=1: a in {0,1}; w_n = mu-M? endpoints are 0 and1 -> direct
        U=qx+(1-qx)*(s**0.5) if n==1 else float('nan')
    elif mu>n*M+1e-12:
        U=float('nan')
    else:
        w_n=(mu-M)/(n-1.0); w_1=M-w_n
        U=qx+w_1*(s**0.5)+w_n*(s**(n/2.0))
    Dconv=2*math.log(U/math.sqrt(m)) if U>0 else None
    ratio=(8*n*Delta/Dconv) if (Dconv is not None and Dconv>0) else None
    rows.append({"label":label,"n":n,"s":s,"m":m,"Delta":Delta,"Lambda":Lam,"qx":qx,
                 "U":U,"D_conv":Dconv,"ratio_8nDelta_over_Dconv":ratio,
                 "D_conv_le_8nDelta":bool(Dconv is not None and Dconv<=8*n*Delta)})
    print("%-28s U=%.8f Dconv=%.6f ratio=%s %s"%(label,U,Dconv,"%.6f"%ratio if ratio else None,"PASS" if ratio and ratio>=1 else "FAIL"))
# p*
with open(PH0/"n3_pstar_exact.json") as f: d=json.load(f)
add("n3 p* s=3/5",3,.6,d["m"],d["Delta"],d["Lambda_float"],d["qx_float"])
# n2 phase0 s=.6
with open(PH0/"n2_exact.json") as f: d=json.load(f)
for o in d["results"]:
    if o["name"]=="n2_s_3over5": add("n2 s=3/5",2,.6,o["m"],o["Delta"],o["Lambda_float"],o["qx_float"])
# S62/S65
with open(PH1/"qx_renyi.json") as f: d=json.load(f)
with open(PH0/"kkt_counterexample_eoh.json") as f: dk=json.load(f)
for r in d["rows"]:
    if "S62" in r["label"]: add("S62",3,.6,dk["S62"]["m_float"],r["Delta"],r["Lambda"],r["qx"])
    if "S65" in r["label"]: add("S65",3,.6,dk["S65"]["m_float"],r["Delta"],r["Lambda"],r["qx"])
# crystals
with open(PH1/"n2_crystal_exact.json") as f: dc=json.load(f)
for r in dc["results"]:
    m=r["m_float"]; qx=sum(w*w for w in r["weights_float"])/m
    add("crystal s=%.2f"%r["s_float"],2,r["s_float"],m,r["Delta"],r["Lambda"],qx)
with open(OUT/"renyi_convexity_bound.json","w") as f: f.write(json.dumps({"rows":rows,"note":"D_conv is a proved upper bound on D_{3/2}; its ratio to 8nDelta is a sufficient test."},indent=2)+"\n")
