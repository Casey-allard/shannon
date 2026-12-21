#!/usr/bin/env python3
"""Evaluate EOH at the two exact local KKT minimizer witnesses of W6_C1
(n=3, s=3/5, supports S62 (C1<0) and S65 (Theta<0, C1>0)).
Both are strict local KKT minima but not global.  EOH with c=9/20 FAILS at both:
their Delta/sqrt(Lambda) are 0.34054 and 0.35836 < 0.45.  Hence EOH is not a
consequence of KKT / local second-order optimality; it is a genuinely global-
minimality inequality (or at least fails at these KKT points).
"""
import re, json, math, itertools
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def find_root(p):
    for par in [p]+list(p.parents):
        if (par/'PLAN.md').exists() and (par/'research/07_mechanism_campaigns').exists(): return par
ROOT=find_root(HERE)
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
NBR=[]
for x in STATES:
    NBR.append([(j,a) for j,y in enumerate(STATES) for a in (a_of(x,y),) if a is not None])
s=F(3,5)
def solve_lin(M,b):
    n=len(M); A=[row[:]+[b[i]] for i,row in enumerate(M)]
    for c in range(n):
        piv=next((r for r in range(c,n) if A[r][c]!=0),None)
        if piv is None: return None
        A[c],A[piv]=A[piv],A[c]; pv=A[c][c]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]/pv
                for kk in range(c,n+1): A[r][kk]-=fac*A[c][kk]
    return [A[i][n]/A[i][i] for i in range(n)]
def kkt(S):
    k=len(S); pos={v:t for t,v in enumerate(S)}
    M=[]; b=[]
    for i in S:
        row=[F(0)]*k
        for j,a in NBR[i]:
            if j in pos: row[pos[j]]=s**a
        M.append(row+[F(-1)]); b.append(F(0))
    M.append([F(1)]*k+[F(0)]); b.append(F(1))
    sol=solve_lin(M,b); return {S[t]:sol[t] for t in range(k)}, sol[k]
out={}
for name,S in [("S62",S62),("S65",S65)]:
    p,m=kkt(S); assert all(v>0 for v in p.values())
    E=sum(p[x]*p[y]*(s**a)*a for x in S for y,a in NBR[x] if y in p)/m
    H=-sum(float(v)*math.log(float(v)) for v in p.values())
    Delta=(H+math.log(float(m)))/3; Lam=float(E)/3
    out[name]={"support_size":len(S),"m":str(m),"m_float":float(m),"H":H,"Delta":Delta,"Lambda":Lam,
        "ratio_Delta_over_sqrtLambda":Delta/math.sqrt(Lam),
        "EOH_c045":bool(Delta>=0.45*math.sqrt(Lam))}
    print(name,out[name])
with open(OUT/"kkt_counterexample_eoh.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
