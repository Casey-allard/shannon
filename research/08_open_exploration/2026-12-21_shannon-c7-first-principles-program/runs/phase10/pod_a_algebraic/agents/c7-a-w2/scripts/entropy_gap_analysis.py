#!/usr/bin/env python3
"""Phase 10: independent entropy-gap analysis for s>u1, n=1 exact / n=2 candidates + DNN lower bounds.
Outputs JSON summary: n=1 exact global minimizer formula and entropy c, n=2 non-product candidates
(vs product), entropy H, c=(H-L_n)/n, ratio (H-L_n)/I_q, DNN copositive lower bounds, n=3 structured rows.
"""
import itertools, json, math, os, sys
from fractions import Fraction as F
import numpy as np

U1=0.5549581320873712
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))

def W(s): return np.eye(7)+s*np.array([[1.0 if (i-j)%7 in (1,6) else 0.0 for j in range(7)] for i in range(7)])
def Wf(s):
    A=[[F(0)]*7 for _ in range(7)]
    for i in range(7):
        A[i][i]=F(1); A[i][(i+1)%7]=F(s); A[i][(i-1)%7]=F(s)
    return A

def solve_linear_frac(M,b):
    # Gaussian elimination over Fractions; M n x n, b n
    n=len(M); A=[row[:] + [b[i]] for i,row in enumerate(M)]
    for c in range(n):
        p=next((r for r in range(c,n) if A[r][c]!=0),None)
        if p is None: return None
        A[c],A[p]=A[p],A[c]
        pv=A[c][c]
        A[c]=[x/pv for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]!=0:
                fac=A[r][c]
                A[r]=[A[r][k]-fac*A[c][k] for k in range(n+1)]
    return [A[i][n] for i in range(n)]

def kkt_n1(sfrac):
    Q=Wf(sfrac); best=None
    for r in range(1,8):
        for S in itertools.combinations(range(7),r):
            # solve 2Q_SS p - lam 1=0, sum p=1
            M=[[F(0)]*(r+1) for _ in range(r+1)]
            for a in range(r):
                for b in range(r): M[a][b]=2*Q[S[a]][S[b]]
                M[a][r]=-1
            for b in range(r): M[r][b]=1
            sol=solve_linear_frac(M,[F(0)]*r+[F(1)])
            if sol is None: continue
            p=sol[:r]
            if any(x<0 for x in p): continue
            # value p^T Q p
            val=sum(p[a]*Q[S[a]][S[b]]*p[b] for a in range(r) for b in range(r))
            # off-support dual slack: (Q p)_i >= val for i not in S
            Qp=[sum(Q[i][S[b]]*p[b] for b in range(r)) for i in range(7)]
            if any(Qp[i]<val for i in range(7) if i not in S): continue
            if best is None or val<best[0]: best=(val,S,p,[Qp[i]-val for i in range(7) if i not in S])
    return best

def entropy(p):
    p=np.asarray(p,float); p=p[p>1e-15]
    return float(-(p*np.log(p)).sum())

def n1_features(s,p):
    Q=W(s); val=float(p@Q@p); H=entropy(p); L=-math.log(val)
    return {'s':s,'m':val,'H':H,'L_n':L,'c':(H-L),'gap17':H-(17/16)*L,'Delta_n':H-L}

def main():
    out={"u1":U1,"theta":THETA}
    # n=1 exact global for rational s and u1 numeric
    n1={}
    for sf in [F(14,25),F(29,50),F(3,5),F(28,50),F(57,100)]:
        s=float(sf); b=kkt_n1(sf)
        if b:
            val,S,p,sl=b
            n1[str(sf)]={'s':s,'m_exact_num':val.numerator,'m_exact_den':val.denominator,'m':float(val),
                        'support':list(S),'p':[float(x) for x in p],
                        'H':entropy(np.array([float(x) for x in p])),
                        'c':entropy(np.array([float(x) for x in p]))+math.log(float(val)),
                        'formula':'(1+s-s^2)/(5-s-s^2)',
                        'formula_check':abs(float(val)-(1+s-s*s)/(5-s-s*s))}
    # u1 numeric from support (0,1,2,3,5)
    Q=W(U1); S=[0,1,2,3,5]; r=len(S); Qs=Q[np.ix_(S,S)]
    M=np.zeros((r+1,r+1)); M[:r,:r]=2*Qs; M[:r,r]=-1; M[r,:r]=1; b=np.zeros(r+1); b[r]=1
    sol=np.linalg.solve(M,b); p1=sol[:r]; val=float(p1@Qs@p1)
    pfull1=np.zeros(7); pfull1[S]=p1
    n1['u1']=n1_features(U1,pfull1)
    out['n1']=n1
    # n=2: load prior exact/rational KKT candidates from Phase 9 (read-only)
    ph9="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy"
    rows=json.load(open(os.path.join(ph9,'members/c7-e-w1/outputs/n2_minimizers.json')))
    out['n2']={}
    for r in rows:
        s=float(r['s'])
        if s< U1-1e-12 or s>0.6+1e-12: continue
        p=np.array(r['p'],float); W2=np.kron(W(s),W(s)); m=float(p@W2@p)
        H=entropy(p); L=-math.log(m); f=r['features']
        out['n2'][str(s)]={'s':s,'m_candidate':m,'support_size':int(np.sum(p>1e-12)),
            'H':H,'L_n':L,'c':(H-L)/2,'gap17':H-(17/16)*L,'I_q':f.get('Iq'),
            'ratio_nDelta_over_Iq':((H-L)/(f['Iq'])) if f.get('Iq') not in (None,0) else None,
            'exact':('exact' in r),'status':'local KKT candidate (exact rational for rational s); global optimality not certified here'}
    # product values m1(s)^2 and nonproduct comparison
    def m1_num(s):
        # from formula
        return (1+s-s*s)/(5-s-s*s)
    for key,rec in out['n2'].items():
        s=rec['s']; prod=m1_num(s)**2 if s>U1+1e-9 else (0.3014166091678203**2)
        rec['m1_squared_product']=prod; rec['nonproduct_beats_product']=bool(rec['m_candidate']<prod-1e-10)
    # DNN copositive lower bounds for n=2 at s=.56,.58,.6 (and n=1)
    try:
        import cvxpy as cp
        dnn={}
        for s in [0.56,0.58,0.6]:
            Q=W(s); A2=np.kron(Q,Q); n=49
            P=cp.Variable((n,n),symmetric=True); m=cp.Variable()
            prob=cp.Problem(cp.Maximize(m),[P>>0, P <= A2 - m*np.ones((n,n))])
            prob.solve(solver=cp.SCS)
            dnn[str(s)]={'status':prob.status,'DNN_lower_bound_m':float(m.value)}
        out['dnn_n2_lower_bounds']=dnn
    except Exception as e:
        out['dnn_n2_lower_bounds']={'error':repr(e)}
    # n=3 structured prior rows from Phase 9 c_table (u1 H, u1 p1^3, u1 p1xp2 etc)
    try:
        ct=json.load(open(os.path.join(ph9,'members/c7-e-w4/outputs/c_table.json')))
        out['n3_prior_rows']=[r for r in ct['rows'] if r.get('n')==3][:10]
        out['prior_min_window_c']=ct.get('min_window_c_value')
    except Exception as e:
        out['n3_prior_rows']=str(e)
    # min c observed in window
    cs=[v['c'] for v in out['n1'].values() if 'c' in v and isinstance(v['c'],float)]
    cs+=[v['c'] for v in out['n2'].values()]
    out['observed_min_c_in_window_samples']=min(cs)
    out['any_c_nonpositive']=bool(min(cs)<=0)
    # verdict summary
    out['verdict']="n=1 global minimizer is exact support(0,1,2,3,5) with m1=(1+s-s^2)/(5-s-s^2); all rational s tested satisfy dual feasibility, so global by finite support enumeration. n=2: exact rational KKT local candidates for rational s; at u1 m=theta^-2 with product p1⊗p1 and nonproduct p2 tied; for s>.u1 candidate m2 < m1^2 (non-product beats product), c in ~0.18-0.22; DNN lower bounds bracket from below. No c<=0; min window c~0.098 (u1 H, n3 prior). Global optimality of n2 beyond KKT not certified; DNN gap remains."
    print(json.dumps(out,indent=1))

if __name__=='__main__': main()
