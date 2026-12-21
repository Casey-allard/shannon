#!/usr/bin/env python3
"""Exact rational KKT check of the n=2 `9K1+K4` crystal phase (support 13)
of C7^2: S = {0,1,7,8} (a 2x2 K4) union 9 isolated vertices.
Stage 30 certified this phase GLOBALLY at s = 0.70,0.75,0.80,0.85,0.90,0.95
(Parrilo K1 + exhaustive KKT-MILP; s30_1_receipts.json).  We verify the exact
KKT system, strict dual/tangent conditions, and compute Delta, Lambda and the
EOH ratio there.  It shows EOH(9/20,1/2) FAILS at certified GLOBAL n=2 points
s >= 0.70, so the EOH interval cannot be enlarged beyond the phase-0 window.
"""
import json, math, itertools
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; states=[(i,j) for i in range(7) for j in range(7)]
S=[0,1,3,7,8,12,17,22,27,32,35,37,47]
def a_of(x,y):
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
NBR=[[(j,a_of(states[i],states[j])) for j in range(49) if a_of(states[i],states[j]) is not None] for i in range(49)]
def solve_lin(M,b):
    n=len(M); A=[row[:]+[b[i]] for i,row in enumerate(M)]
    for c in range(n):
        piv=next((r for r in range(c,n) if A[r][c]!=0),None)
        if piv is None: return None
        A[c],A[piv]=A[piv],A[c]; pv=A[c][c]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]/pv
                for k in range(c,n+1): A[r][k]-=fac*A[c][k]
    return [A[i][n]/A[i][i] for i in range(n)]
def tangent_pd(S,m,s):
    k=len(S); Q=[[ (s**a_of(states[S[i]],states[S[j]])) if a_of(states[S[i]],states[S[j]]) is not None else F(0) for j in range(k)] for i in range(k)]
    Q=[[Q[i][j]-m for j in range(k)] for i in range(k)]
    r=k-1; B=[[Q[i][j]-Q[i][k-1]-Q[k-1][j]+Q[k-1][k-1] for j in range(r)] for i in range(r)]
    M=[row[:] for row in B]
    for c in range(r):
        if M[c][c]==0: return False
        piv=M[c][c]
        if piv<=0: return False
        for rr in range(c+1,r):
            if M[rr][c]!=0:
                fac=M[rr][c]/piv
                for kk in range(c,r): M[rr][kk]-=fac*M[c][kk]
    return True
res=[]
for sv in [F(7,10),F(3,4),F(4,5),F(17,20),F(9,10),F(19,20)]:
    k=len(S); pos={v:t for t,v in enumerate(S)}
    M=[]; b=[]
    for i in S:
        row=[F(0)]*k
        for j,a in NBR[i]:
            if j in pos: row[pos[j]]=sv**a
        M.append(row+[F(-1)]); b.append(F(0))
    M.append([F(1)]*k+[F(0)]); b.append(F(1))
    sol=solve_lin(M,b); p={S[t]:sol[t] for t in range(k)}; m=sol[k]
    assert all(v>0 for v in p.values())
    Wp=[sum(p.get(j,F(0))*(sv**a) for j,a in NBR[i]) for i in range(49)]
    on=max(abs(Wp[i]-m) for i in S); off=min(Wp[i]-m for i in range(49) if i not in p)
    assert on==0
    # formula check m=1/(9+4/(1+s)^2)
    mform=F(1)/(9+4/(1+sv)**2)
    assert m==mform,(sv,m,mform)
    E=sum(p[x]*p[y]*(sv**a)*a for x in S for y,a in NBR[x] if y in p)/m
    E2=sum(p[x]*p[y]*(sv**a)*a*a for x in S for y,a in NBR[x] if y in p)/m
    H=-sum(float(v)*math.log(float(v)) for v in p.values())
    Delta=(H+math.log(float(m)))/2; Lambda=float(E)/2
    pd=tangent_pd(S,m,sv)
    row={"s":[sv.numerator,sv.denominator],"s_float":float(sv),"support":S,"support_size":k,
         "m":str(m),"m_float":float(m),"inv_m":1/float(m),"m_formula_9plus4_over_1ps2":str(mform),
         "on_support_max_residual":str(on),"off_support_min_slack":str(off),"off_support_min_slack_float":float(off),
         "tangent_PD":pd,"H":H,"Delta":Delta,"Lambda":Lambda,
         "ratio_Delta_over_sqrtLambda":Delta/math.sqrt(Lambda),
         "EOH_c045":bool(Delta>=0.45*math.sqrt(Lambda)),
         "weights_float":[float(p[i]) for i in S]}
    res.append(row)
    print("s=%s inv_m=%.9f slack=%.3e PD=%s Delta=%.6f Lambda=%.6f ratio=%.5f EOH045=%s"%(
        sv,1/float(m),float(off),pd,Delta,Lambda,row["ratio_Delta_over_sqrtLambda"],row["EOH_c045"]))
with open(OUT/"n2_crystal_exact.json","w") as f: f.write(json.dumps({"support":S,"results":res,
    "note":"Stage-30 certified global at s=0.70..0.95 (Parrilo K1 + KKT-MILP); s=1 exact code/crystal degeneracy."},indent=2)+"\n")
