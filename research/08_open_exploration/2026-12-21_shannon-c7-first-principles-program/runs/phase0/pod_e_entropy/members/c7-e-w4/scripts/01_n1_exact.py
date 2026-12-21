#!/usr/bin/env python3
"""Exact n=1 global minimizers of m_1(s)=min_{p in Delta_7} p^T (I+sA(C7)) p over Q.

Global minimizer enumeration: every global minimizer has support S equal to the set of
positive coordinates, and on S it solves (W_SS) p = m 1, 1^T p = 1.  We enumerate all
2^7 subsets, solve the rational KKT system exactly (Fraction Gaussian elimination), and
keep feasible stationary points (p>0 on S, off-support slack (Wp)_z - m >= 0).
The global minimum is the minimum energy over the feasible KKT list.
"""
import itertools, json, math
from fractions import Fraction as F
from pathlib import Path

HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
N=7

def Arow(x,y):
    d=(x-y)%N
    return 1 if d in (1,N-1) else 0

def solve_lin(M,b):
    """exact Gaussian elimination over Q; M n x n, b n; returns x or None if singular."""
    n=len(M); A=[row[:] + [b[i]] for i,row in enumerate(M)]
    for c in range(n):
        piv=next((r for r in range(c,n) if A[r][c]!=0),None)
        if piv is None: return None
        A[c],A[piv]=A[piv],A[c]
        pv=A[c][c]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]/pv
                for k in range(c,n+1):
                    A[r][k]-=fac*A[c][k]
    return [A[i][n]/A[i][i] for i in range(n)]

def kkt_candidates(s):
    W=[[ (F(1) if i==j else 0) + s*Arow(i,j) for j in range(N)] for i in range(N)]
    cands=[]
    for mask in range(1,1<<N):
        S=[i for i in range(N) if mask>>i&1]
        k=len(S)
        # unknowns p_1..p_k, m : W_SS p - m 1 =0 ; sum p=1
        M=[]; b=[]
        for r,i in enumerate(S):
            M.append([W[i][j] for j in S]+[F(-1)]); b.append(F(0))
        M.append([F(1)]*k+[F(0)]); b.append(F(1))
        sol=solve_lin(M,b)
        if sol is None: continue
        p={S[t]:sol[t] for t in range(k)}; m=sol[k]
        if any(p[i]<=0 for i in S): continue
        Wp=[sum(W[i][j]*p.get(j,F(0)) for j in range(N)) for i in range(N)]
        slacks=[Wp[i]-m for i in range(N) if i not in S]
        if slacks and min(slacks)<0: continue
        # strict local / tangent: not required; record
        cands.append((m,S,p,min(slacks) if slacks else None))
    return W,cands

def entropy(p):
    # H(p) = -sum p ln p, high precision float via math.log of Fraction
    return -sum(float(v)*math.log(float(v)) for v in p.values() if v>0)

def stats(W,S,p,m):
    # overlap a=# adjacent coordinates (n=1: 0 or 1)
    E=sum(p[x]*p[y]*W[x][y]*(1 if Arow(x,y) else 0) for x in S for y in S)/m
    Ea2=sum(p[x]*p[y]*W[x][y]*((1 if Arow(x,y) else 0)**2) for x in S for y in S)/m
    VarA=Ea2-E*E
    h={x: sum(p[y]*W[x][y]*(1 if Arow(x,y) else 0) for y in S)/m for x in S}
    Vh=sum(p[x]*(h[x]-E)**2 for x in S)
    qx=sum(p[x]*p[x] for x in S)/m   # ||p||_2^2 / m = Pr_q[X=Y]
    H=entropy(p)
    # H(q)=2H(p)-E*ln s+ln m for n=1 ; I=-ln m + E ln s
    Hq=2*H-float(E)*math.log(float(s))+math.log(float(m))
    I=Hq-2*H if False else float(E)*math.log(float(s))-math.log(float(m))
    return dict(E=float(E),Ea2=float(Ea2),VarA=float(VarA),Lambda=float(E),Vh=float(Vh),
                qd=float(qx), eta=float(1-qx), Delta=(H+math.log(float(m))),
                H=H,Hq=Hq,I=I)

def run(s):
    W,cands=kkt_candidates(s)
    mmin=min(m for m,S,p,sl in cands)
    minim=[(m,S,p,sl) for m,S,p,sl in cands if m==mmin]
    out={"s":[s.numerator,s.denominator],"s_float":float(s),"m":str(mmin),"m_float":float(mmin),
         "inv_m":float(1/mmin),"one_minus_m_invtheta": float(1/mmin - 1/(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))),
         "n_kkt":len(cands),"minimizers":[]}
    for m,S,p,sl in minim:
        st=stats(W,S,p,m)
        out["minimizers"].append({"support":S,"weights":[str(p[i]) for i in S],
            "weights_float":[float(p[i]) for i in S],
            "min_off_support_slack":str(sl) if sl is not None else None,
            "min_off_support_slack_float":float(sl) if sl is not None else None,
            **{k:(v if isinstance(v,(int,float)) else float(v)) for k,v in st.items()}})
    return out

if __name__=="__main__":
    u1=1/(2*math.cos(math.pi/7))
    theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    ss=[F(3,5),F(1,1),F(7,10),F(3,4),F(4,5),F(9,10),F(14,25),F(57,100),F(65,100),F(62,100),F(59,100),F(58,100)]
    res=[]
    for s in ss:
        r=run(s); r["u1"]=u1; r["theta"]=theta; res.append(r)
        print("s=%-8s m=%-24s 1/m=%.10f  n_min=%d  supp=%s" % (str(s),str(F(r['m'])),1/float(F(r['m'])),len(r['minimizers']),[x['support'] for x in r['minimizers'][:4]]))
    (OUT/"n1_exact.json").write_text(json.dumps({"u1":u1,"theta":theta,"results":res},indent=2)+"\n")
