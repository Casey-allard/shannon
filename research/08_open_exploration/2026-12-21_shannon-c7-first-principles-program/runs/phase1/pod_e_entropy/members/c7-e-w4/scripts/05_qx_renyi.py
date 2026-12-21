#!/usr/bin/env python3
"""Collect q_x=||p||^2/m, eta=1-q_x, and the Rényi-only ratio
   r2 = (-ln q_x / n) / sqrt(Lambda) = -ln q_x / sqrt(n E[a])
at exact global/KKT points from phase 0 and at the two local-KKT witnesses S62/S65.
(Delta >= -ln q_x / n is the proved Rényi/EM-1 bound; this table probes how far a
purely Rényi-2 proof could go.)
"""
import json, math, re, itertools
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
PH0=HERE.parents[4]/"phase0"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
def find_root(p):
    for par in [p]+list(p.parents):
        if (par/'PLAN.md').exists() and (par/'research/07_mechanism_campaigns').exists(): return par
ROOT=find_root(HERE)
rows=[]
def add(label,n,qx,Lam,Delta=None):
    qx=float(qx); Lam=float(Lam)
    r2=(-math.log(qx)/n)/math.sqrt(Lam) if (0<qx<1 and Lam>0) else None
    rows.append({"label":label,"n":n,"qx":qx,"Lambda":Lam,"Delta":Delta,"renyi_Delta_lower":(-math.log(qx)/n if qx>0 else None),"renyi_ratio":r2})
# n=1
with open(PH0/"n1_exact.json") as f: d1=json.load(f)
for r in d1["results"]:
    o=r["minimizers"][0]; H=o["H"]; D=H+math.log(float(F(r["m"])))
    add("n1 s=%s"%r["s"],1,o["qd"],o["Lambda"],D)
# n=2
with open(PH0/"n2_exact.json") as f: d2=json.load(f)
for o in d2["results"]:
    add(o["name"],2,o["qx_float"],o["Lambda_float"],o["Delta"])
# n=3 p*
with open(PH0/"n3_pstar_exact.json") as f: d3=json.load(f)
add("n3 p* s=3/5",3,d3["qx_float"],d3["Lambda_float"],d3["Delta"])
# n=2 crystal exact
with open(OUT/"n2_crystal_exact.json") if (OUT/"n2_crystal_exact.json").exists() else open(PH0/"n2_exact.json") as f: pass
try:
    with open(OUT/"n2_crystal_exact.json") as f: dc=json.load(f)
    for r in dc["results"]:
        # qx from support weights: recompute qx = sum p^2/m
        m=r["m_float"]; weights=r["weights_float"]
        # p only support; qx=sum p_x^2/m
        qx=sum(w*w for w in weights)/m
        add("n2 crystal s=%s"%r["s"],2,qx,r["Lambda"],r["Delta"])
except FileNotFoundError: pass
# S62/S65 exact KKT from W6_C1 supports
txt=(ROOT/'research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md').read_text()
S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',txt,re.S).group(1))
N=7; STATES=list(itertools.product(range(7),repeat=3))
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
NBR=[[(j,a_of(x,y)) for j,y in enumerate(STATES) if a_of(x,y) is not None] for x in STATES]
s=F(3,5)
def solve_lin(M,b):
    n=len(M); A=[row[:]+[b[i]] for i,row in enumerate(M)]
    for c in range(n):
        piv=next((r for r in range(c,n) if A[r][c]!=0),None)
        if piv is None:return None
        A[c],A[piv]=A[piv],A[c]; pv=A[c][c]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]/pv
                for k in range(c,n+1): A[r][k]-=fac*A[c][k]
    return [A[i][n]/A[i][i] for i in range(n)]
for name,S in [("S62",S62),("S65",S65)]:
    k=len(S); pos={v:t for t,v in enumerate(S)}; M=[];b=[]
    for i in S:
        row=[F(0)]*k
        for j,a in NBR[i]:
            if j in pos: row[pos[j]]=s**a
        M.append(row+[F(-1)]); b.append(F(0))
    M.append([F(1)]*k+[F(0)]); b.append(F(1))
    sol=solve_lin(M,b); p={S[t]:sol[t] for t in range(k)}; m=sol[k]
    E=sum(p[x]*p[y]*(s**a)*a for x in S for y,a in NBR[x] if y in p)/m
    qx=sum(v*v for v in p.values())/m
    H=-sum(float(v)*math.log(float(v)) for v in p.values())
    add("n3 local KKT %s s=3/5"%name,3,float(qx),float(E)/3,(H+math.log(float(m)))/3)
for r in rows: print(r)
mn=min((r for r in rows if r["renyi_ratio"] is not None),key=lambda r:r["renyi_ratio"])
print("min Rényi ratio",mn)
with open(OUT/"qx_renyi.json","w") as f: f.write(json.dumps({"rows":rows,"min_renyi_ratio":mn},indent=2)+"\n")
