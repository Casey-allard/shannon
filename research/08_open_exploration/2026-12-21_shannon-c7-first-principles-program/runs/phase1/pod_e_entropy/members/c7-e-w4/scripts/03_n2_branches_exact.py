#!/usr/bin/env python3
"""Exact rational KKT check of the n=2 FISTA branches at s=0.61..0.67
(phase 2 H8+2H6, phase 3 4K1+2H6, phase 4 6K1+2K4 per Stage-30 phase diagram).
Global status: Stage-30 continuation grid / phase diagram (not a global SDP
certificate for these interior points; the s>=0.70 crystal points are certified).
Shows EOH(0.45,1/2) ratio already drops below 0.45 on the phase-3 branch at
s=0.62:  Delta/sqrt(Lambda) ~ 0.433.
"""
import json, math, itertools
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; states=[(i,j) for i in range(7) for j in range(7)]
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
with open(OUT/"phase1_explore.json") as f: expl=json.load(f)
rows=[]
for row in expl["n2_branch"]:
    s=row["s"]
    if not (0.6001<s<0.68): continue
    sv=F(round(s*100),100) if abs(s*100-round(s*100))<1e-9 else F(s).limit_denominator(1000)
    S=row["support"]; k=len(S); pos={v:t for t,v in enumerate(S)}
    M=[]; b=[]
    for i in S:
        rr=[F(0)]*k
        for j,a in NBR[i]:
            if j in pos: rr[pos[j]]=sv**a
        M.append(rr+[F(-1)]); b.append(F(0))
    M.append([F(1)]*k+[F(0)]); b.append(F(1))
    sol=solve_lin(M,b)
    if sol is None:
        print("singular at",s); continue
    p={S[t]:sol[t] for t in range(k)}; m=sol[k]
    ok_pos=all(v>0 for v in p.values())
    Wp=[sum(p.get(j,F(0))*(sv**a) for j,a in NBR[i]) for i in range(49)]
    on=max(abs(Wp[i]-m) for i in S); off=min(Wp[i]-m for i in range(49) if i not in p)
    E=sum(p[x]*p[y]*(sv**a)*a for x in S for y,a in NBR[x] if y in p)/m
    H=-sum(float(v)*math.log(float(v)) for v in p.values())
    Delta=(H+math.log(float(m)))/2; Lam=float(E)/2
    pd=tangent_pd(S,m,sv)
    rr={"s":[sv.numerator,sv.denominator],"s_float":float(sv),"support":S,"support_size":k,
        "p_positive":ok_pos,"on_residual":str(on),"off_min_slack":str(off),
        "tangent_PD":pd,"m":str(m),"m_float":float(m),"inv_m":1/float(m),
        "Delta":Delta,"Lambda":Lam,"ratio_Delta_over_sqrtLambda":Delta/math.sqrt(Lam),
        "EOH_c045":bool(Delta>=0.45*math.sqrt(Lam))}
    rows.append(rr)
    print("s=%.2f supp=%d pos=%s slack=%.2e PD=%s inv_m=%.6f Delta=%.6f Lam=%.6f ratio=%.5f pass=%s"%(
        float(sv),k,ok_pos,float(off),pd,1/float(m),Delta,Lam,rr["ratio_Delta_over_sqrtLambda"],rr["EOH_c045"]))
with open(OUT/"n2_branches_exact.json","w") as f: f.write(json.dumps({"rows":rows},indent=2)+"\n")
