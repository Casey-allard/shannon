#!/usr/bin/env python3
"""C5 calibration of the EOH candidate (Delta >= c Lambda^alpha).

C5: u1=1/(2cos(pi/5))=(sqrt5-1)/2, theta=sqrt5, alpha_n(C5^{2k})=5^k.
n=1: exact global KKT enumeration over all 32 supports at rational s in (u1,1].
n=2: explicit uniform 5-code { (i,2i) } has m=1/5, Delta=0, Lambda=0 for all s
     in [u1,1] (since m_2(u1)=5^-1 and m_2(s)<=1/5, monotonicity gives equality).
     So EOH holds as 0 >= c*0 for every c>0; it is the degenerate C5 even-power branch.
"""
import itertools, json, math
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=5
def Arow(x,y):
    d=(x-y)%N; return 1 if d in (1,N-1) else 0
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
def kkt_candidates(s):
    W=[[ (F(1) if i==j else 0)+s*Arow(i,j) for j in range(N)] for i in range(N)]
    cands=[]
    for mask in range(1,1<<N):
        S=[i for i in range(N) if mask>>i&1]; k=len(S)
        M=[]; b=[]
        for i in S:
            M.append([W[i][j] for j in S]+[F(-1)]); b.append(F(0))
        M.append([F(1)]*k+[F(0)]); b.append(F(1))
        sol=solve_lin(M,b)
        if sol is None: continue
        p={S[t]:sol[t] for t in range(k)}; m=sol[k]
        if any(v<=0 for v in p.values()): continue
        Wp=[sum(W[i][j]*p.get(j,F(0)) for j in range(N)) for i in range(N)]
        sl=[Wp[i]-m for i in range(N) if i not in p]
        if sl and min(sl)<0: continue
        cands.append((m,S,p))
    return W,cands
def stats(W,S,p,m,s):
    E=sum(p[x]*p[y]*W[x][y]*Arow(x,y) for x in S for y in S)/m
    H=-sum(float(v)*math.log(float(v)) for v in p.values())
    mf=float(m); lns=math.log(float(s))
    Delta=(H+math.log(mf))  # n=1
    qx=sum(v*v for v in p.values())/m
    return {"H":H,"Delta":Delta,"Lambda":float(E),"qx":float(qx)}
if __name__=="__main__":
    u1=(math.sqrt(5)-1)/2; theta=math.sqrt(5)
    ss=[F(5,8),F(7,10),F(3,4),F(4,5),F(9,10),F(1,1),F(13,20),F(17,25)]  # all > u1(C5)=0.618034
    res=[]
    for s in ss:
        W,cands=kkt_candidates(s)
        mmin=min(x[0] for x in cands)
        mins=[x for x in cands if x[0]==mmin]
        m,S,p=mins[0]
        st=stats(W,S,p,m,s)
        row={"s":[s.numerator,s.denominator],"s_float":float(s),"m":str(m),"m_float":float(m),
             "inv_m":1/float(m),"support":S,"n_minimizers":len(mins),**st,
             "Delta_over_sqrtLambda": st["Delta"]/math.sqrt(st["Lambda"]) if st["Lambda"]>0 else None}
        res.append(row)
        print("C5 n1 s=%.4f m=%s 1/m=%.6f supp=%s Delta=%.6f Lam=%.6f D/sqrtL=%s"%(
            float(s),m,1/float(m),S,st["Delta"],st["Lambda"],
            ("%.5f"%row["Delta_over_sqrtLambda"]) if row["Delta_over_sqrtLambda"] is not None else "0/0"))
    # C5 n=2 explicit 5-code
    code=[(i,(2*i)%5) for i in range(5)]
    row2={"n":2,"code":code,"m":"1/5","Delta":0.0,"Lambda":0.0,"qx":1.0,
          "note":"uniform on exact 5-code; m_2(s)=1/5 for all s in [u1,1]; Delta=Lambda=0"}
    out={"u1_C5":u1,"theta_C5":theta,"n1_results":res,"n2_degenerate":row2,
         "min_Delta_over_sqrtLambda_n1":min(r["Delta_over_sqrtLambda"] for r in res if r["Delta_over_sqrtLambda"] is not None)}
    with open(OUT/"c5_calibration.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
    print("min ratio C5 n1:",out["min_Delta_over_sqrtLambda_n1"])
