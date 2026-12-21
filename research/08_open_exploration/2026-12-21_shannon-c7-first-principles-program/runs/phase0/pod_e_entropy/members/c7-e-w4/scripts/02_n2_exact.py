#!/usr/bin/env python3
"""Exact rational KKT certificates and Gibbs/entropy statistics for n=2.

Supports: S21 (near u1, s=14/25=0.56), S20=S21\\{48} (s=3/5), and a maximum
independent set of C7^2 (s=1, from 00_alpha_n2.py; 980 codes, alpha=10).

All energies, weights, overlap moments, tangent forms are exact Fractions;
entropies are high-precision floats computed from exact rational weights.
"""
import json, math, sys, itertools
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7
STATES=[(i,j) for i in range(7) for j in range(7)]
def a_of(x,y):
    # number of adjacent coordinates; None if invalid (neither equal nor adjacent)
    a=0
    for u,v in zip(x,y):
        d=(u-v)%N
        if d in (1,6): a+=1
        elif d==0: pass
        else: return None
    return a
NBR=[]
for x in STATES:
    row=[]
    for j,y in enumerate(STATES):
        a=a_of(x,y)
        if a is not None: row.append((j,a))
    assert len(row)==9, len(row)
    NBR.append(row)

def Wentry(i,j,s,a=None):
    if a is None:
        a=a_of(STATES[i],STATES[j])
        if a is None: return F(0)
    return s**a

def solve_lin(M,b):
    n=len(M); A=[row[:] + [b[i]] for i,row in enumerate(M)]
    for c in range(n):
        piv=next((r for r in range(c,n) if A[r][c]!=0),None)
        if piv is None: return None
        A[c],A[piv]=A[piv],A[c]; pv=A[c][c]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]/pv
                for k in range(c,n+1): A[r][k]-=fac*A[c][k]
    return [A[i][n]/A[i][i] for i in range(n)]

def kkt(S,s):
    k=len(S); pos={v:t for t,v in enumerate(S)}
    M=[]; b=[]
    for t,i in enumerate(S):
        row=[F(0)]*k
        for j,a in NBR[i]:
            if j in pos: row[pos[j]]=s**a
        M.append(row+[F(-1)]); b.append(F(0))
    M.append([F(1)]*k+[F(0)]); b.append(F(1))
    sol=solve_lin(M,b)
    if sol is None: return None
    p={S[t]:sol[t] for t in range(k)}; m=sol[k]
    Wp=[sum(p.get(j,F(0))*(s**a) for j,a in NBR[i]) for i in range(49)]
    slacks=[Wp[i]-m for i in range(49) if i not in p]
    return p,m,slacks

def tangent_pd(S,p,m,s):
    """Exact positive-definiteness of B_ij = K_SS form Q=W_SS-m 11^T on sum-zero basis
       e_i-e_last. Equivalent to K_T>0; Fraction LDL pivots without pivoting not
       valid if leading minors vanish; do exact Gaussian-LDL with symmetric pivoting."""
    k=len(S); pos={v:t for t,v in enumerate(S)}
    WSS=[[ (s**a_of(STATES[S[i]],STATES[S[j]])) if a_of(STATES[S[i]],STATES[S[j]]) is not None else F(0) for j in range(k)] for i in range(k)]
    # reduced basis: columns b_i=e_i-e_{k-1}, i=0..k-2. B_ij = Q_ij - Q_i,last - Q_last,j + Q_last,last
    Q=[[WSS[i][j]-m for j in range(k)] for i in range(k)]
    r=k-1
    B=[[Q[i][j]-Q[i][k-1]-Q[k-1][j]+Q[k-1][k-1] for j in range(r)] for i in range(r)]
    # exact LDL^T with symmetric pivoting to check inertia
    A=[row[:] for row in B]; n=r; pivots=[]; pos_piv=0
    # compute signs of pivots of leading principal minors only valid if all nonzero; instead
    # do exact congruence Gaussian elimination on diagonal pivots, swapping a nonzero diagonal in.
    M=[row[:] for row in A]
    for c in range(n):
        if M[c][c]==0:
            sw=next((r2 for r2 in range(c+1,n) if M[r2][r2]!=0),None)
            if sw is None: return False, "zero diag (degenerate)"
            M[c],M[sw]=M[sw],M[c]
            for row in M: row[c],row[sw]=row[sw],row[c]
        piv=M[c][c]; pivots.append(piv)
        if piv<=0: return False, "nonpositive pivot"
        for r2 in range(c+1,n):
            if M[r2][c]!=0:
                fac=M[r2][c]/piv
                for k2 in range(c,n): M[r2][k2]-=fac*M[c][k2]
    return True, "all %d pivots positive (min %s)"%(len(pivots),min(float(x) for x in pivots))

def analyze(name,S,s,basis_support_note=""):
    res=kkt(S,s)
    assert res is not None, name
    p,m,slacks=res
    assert all(v>0 for v in p.values()), (name,"not interior",min(p.values()))
    assert min(slacks)>=0, (name,"slack",min(slacks))
    # exact overlap statistics
    E=sum(p[x]*p[y]*(s**a)*a for x in S for y,a in NBR[x] if y in p)/m
    E2=sum(p[x]*p[y]*(s**a)*a*a for x in S for y,a in NBR[x] if y in p)/m
    VarA=E2-E*E
    h={x: sum(p[y]*(s**a)*a for y,a in NBR[x] if y in p)/m for x in S}
    Vh=sum(p[x]*(h[x]-E)**2 for x in S)
    Vr=sum(p[x]*p[y]*(s**a)*(a-h[x]-h[y]+E)**2 for x in S for y,a in NBR[x] if y in p)/m
    C1=2*Vh+E-Vr
    Th=2*Vh-(VarA-E)
    Gamma=Vh-sum(p[x]*h[x]*h[x] for x in S)+E*E  # Vh - <u,Ku>
    # note <u,Ku>_p = sum_x p_x h_x? Actually u=h-E; <u,K u>_p = sum_x p_x u_x (K u)_x; (Ku)_x=sum_y K_xy u_y.
    # compute directly
    Ku={x: sum(p[y]*(s**a)*h[y] for y,a in NBR[x] if y in p)/m for x in S}
    uK=sum(p[x]*(h[x]-E)*(Ku[x]-E) for x in S)
    Gamma2=Vh-uK
    H=-sum(float(v)*math.log(float(v)) for v in p.values())
    mf=float(m); lns=math.log(float(s))
    Delta=H+math.log(mf)
    qx=sum(v*v for v in p.values())/m
    eta=1-qx
    Hq=2*H-float(E)*lns+math.log(mf)
    I=-math.log(mf)+float(E)*lns
    out={"name":name,"s":[s.numerator,s.denominator],"s_float":float(s),"support_size":len(S),
         "support":S,"m":str(m),"m_float":mf,"inv_m":1/mf,
         "weights":[str(p[i]) for i in S],"weights_float":[float(p[i]) for i in S],
         "min_off_support_slack":str(min(slacks)),"min_off_support_slack_float":float(min(slacks)),"n_zero_off_slacks":sum(1 for v in slacks if v==0),
         "E":str(E),"E_float":float(E),"Lambda":str(E/2),"Lambda_float":float(E/2),
         "E2":str(E2),"VarA":str(VarA),"VarA_float":float(VarA),"Vh":str(Vh),"Vh_float":float(Vh),
         "Vr":str(Vr),"Vr_float":float(Vr),"C1":str(C1),"C1_float":float(C1),"Theta":str(Th),"Theta_float":float(Th),
         "Gamma":str(Gamma2),"Gamma_float":float(Gamma2),
         "H":H,"H_per_n":H/2,"Delta":Delta/2,"Delta_times_n":Delta,
         "qx":str(qx),"qx_float":float(qx),"eta_float":float(eta),
         "Hq":Hq,"I":I,"H_Y_given_X":Hq-H,"Lambda_over_eta":(float(E/2)/float(eta) if eta!=0 else None)}
    return out

if __name__=="__main__":
    S21=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
    S20=[x for x in S21 if x!=48]
    alpha=json.loads((OUT/"alpha_n2.json").read_text())
    Scode=alpha["one_code_indices"]
    tasks=[("n2_s_1_code",Scode,F(1)),
           ("n2_s_3over5",S20,F(3,5)),
           ("n2_s_14over25_near_u1",S21,F(14,25)),
           ("n2_s_57over100",S20,F(57,100)),
           ("n2_s_29over50",S20,F(29,50)),
           ("n2_s_23over40",S20,F(23,40))]
    outs=[]
    for name,S,s in tasks:
        o=analyze(name,S,s); outs.append(o)
        ok,msg=tangent_pd(S,{i:F(0) for i in S},F(0),s) if False else (None,None)
        print(name, "supp",len(S),"m",o["m"],"%.10f"%o["m_float"],"Lambda=%.7f"%o["Lambda_float"],"Delta=%.7f"%o["Delta"],
              "qx=%.7f"%o["qx_float"],"E=%.7f"%o["E_float"])
    # tangent PD exact checks
    for name,S,s in tasks:
        r=kkt(S,s); p,m,sl=r
        ok,msg=tangent_pd(S,p,m,s)
        for o in outs:
            if o["name"]==name: o["tangent_PD"]=bool(ok); o["tangent_PD_msg"]=msg
        print("  tangent_PD",name,ok,msg)
    with open(OUT/"n2_exact.json","w") as f: f.write(json.dumps({"u1":1/(2*math.cos(math.pi/7)),
        "theta":7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)),"results":outs},indent=2)+"\n")
