#!/usr/bin/env python3
"""Parrilo K_1 SOS lower bound for m_2(s)=min p^T(W_s⊗W_s)p on simplex, with full
D7 wr S2 symmetry reduction of the Gram matrix.

K_1: (x^T B x)(sum_i x_i)^2 is a sum of squares of quadratic forms, B=A-m J.
We parameterize a G-invariant symmetric Gram matrix Q on the 1225-dimensional space of
degree-2 monomials by its orbits on unordered pairs of monomials (G order 392).
Maximize m subject to v(x)^T Q v(x) = (x^T(A-mJ)x)(1^T x)^2 and Q>>0.
Writes JSON status/values to argv[1].
"""
import itertools, json, sys, time, math
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

S=float(sys.argv[1]) if len(sys.argv)>1 else 0.56
OUT=sys.argv[2] if len(sys.argv)>2 else 'outputs/sos_k1.json'

# group G = D7 x D7 x S2 on indices (a,b) in Z7^2
idx=[(a,b) for a in range(7) for b in range(7)]
def act_perm(g):
    s0,s1,t0,t1,swap=g; perm=[]
    for (a,b) in idx:
        if swap: a,b=b,a
        a=(s0*a+t0)%7; b=(s1*b+t1)%7
        perm.append(7*a+b)
    return tuple(perm)
G=[]
for swap in (0,1):
    for s0 in (1,6):
        for s1 in (1,6):
            for t0 in range(7):
                for t1 in range(7):
                    G.append(act_perm((s0,s1,t0,t1,swap)))
G=list(set(G)); assert len(G)==392
# monomials degree2
mons=[(i,j) for i in range(49) for j in range(i,49)]
midx={m:k for k,m in enumerate(mons)}; M=len(mons); assert M==1225
def act_mono(perm,m):
    a,b=perm[m[0]],perm[m[1]]
    return (a,b) if a<=b else (b,a)
Gmono=[[midx[act_mono(perm,m)] for m in mons] for perm in G]  # 392 x1225
# orbits on unordered pairs of monomials {a,b}
orb_id={}; orbit_reps=[]; orbit_members=[]
for a in range(M):
    for b in range(a,M):
        key=(a,b)
        if key in orb_id: continue
        oid=len(orbit_reps); orbit_reps.append(key)
        members=set()
        for gi in range(len(G)):
            gm=Gmono[gi]
            aa,bb=gm[a],gm[b]
            if aa>bb: aa,bb=bb,aa
            members.add((aa,bb))
        for mm in members: orb_id[mm]=oid
        orbit_members.append(list(members))
NV=len(orbit_reps); print('orbit vars',NV,flush=True)
# quartic monomial orbits (sorted tuples of 4 indices)
def quartics(n=49):
    for a in range(n):
        for b in range(a,n):
            for c in range(b,n):
                for d in range(c,n): yield (a,b,c,d)
# build orbits mapping lazily: canonical representative min over G of sorted image
qorbit={}; qreps=[]
def apply_perm4(perm,q):
    return tuple(sorted((perm[q[0]],perm[q[1]],perm[q[2]],perm[q[3]])))
# Only need orbits touched by pair sums; build full mapping via reps
for q in quartics():
    if q in qorbit: continue
    oid=len(qreps); qreps.append(q)
    members=set()
    for gi in range(len(G)):
        perm=G[gi]
        members.add(apply_perm4(perm,q))
    for mm in members: qorbit[mm]=oid
NQ=len(qreps); print('quartic orbits',NQ,flush=True)
# Build columns: for each orbit var, sum over ordered monomial pairs in orbit -> quartic orbit contributions
rows=[]; cols=[]; vals=[]
for oid,members in enumerate(orbit_members):
    col={}
    for (a,b) in members:
        ma=mons[a]; mb=mons[b]
        q=tuple(sorted(ma+mb))
        qo=qorbit[q]
        mult=1 if a==b else 2
        col[qo]=col.get(qo,0.0)+mult
    for qo,v in col.items():
        rows.append(qo); cols.append(oid); vals.append(float(v))
Aeq=sp.csr_matrix((vals,(rows,cols)),shape=(NQ,NV))
print('Aeq nonzeros',Aeq.nnz,flush=True)
# rhs for P_A=(x^T A x)(sum x)^2 and P_J=(sum x)^4, A=W_S⊗W_S
def Wmat(s):
    return np.eye(7)+s*np.array([[1.0 if (i-j)%7 in (1,6) else 0.0 for j in range(7)] for i in range(7)])
A=np.kron(Wmat(S),Wmat(S))
def quad_coeff_matrix(B):
    # coefficient of unordered monomial (i<=j) in x^T B x
    C=np.zeros((49,49))
    for i in range(49):
        C[i,i]=B[i,i]
        for j in range(i+1,49): C[i,j]=2*B[i,j]
    return C
CA=quad_coeff_matrix(A); CJ=quad_coeff_matrix(np.ones((49,49)))
def quartic_coeff(C,q):
    # coefficient of sorted monomial q in (quadratic with coeff C) * (sum x)^2
    # (sum x)^2 coeff: diag1, offdiag2
    total=0.0
    # split multiset q (4 elems) into unordered quadratic alpha and beta
    # iterate positions for alpha: subsets of 4 indices size2 with multiplicities; use all pairs of indices in q counts
    from collections import Counter
    cnt=Counter(q)
    items=list(cnt.items())
    # choose alpha counts a_i<=cnt_i, sum a=2; beta=cnt-a
    def rec(pos,rem,alpha,beta):
        nonlocal total
        if pos==len(items):
            if rem==0:
            # alpha sorted, beta sorted
                al=sorted(alpha); be=sorted(beta)
                ca=C[al[0],al[1]] if al[0]!=al[1] else C[al[0],al[0]]
                # (sum x)^2 coeff
                cb=1.0 if len(be)==0 else (1.0 if be[0]==be[1] else 2.0)
                total+=ca*cb
            return
        idxv,c=items[pos]
        for take in range(0,min(rem,c)+1):
            a2=alpha+[idxv]*take; b2=beta+[idxv]*(c-take)
            rec(pos+1,rem-take,a2,b2)
    rec(0,2,[],[])
    return total
rhsA=np.zeros(NQ); rhsJ=np.zeros(NQ)
for qo,q in enumerate(qreps):
    rhsA[qo]=quartic_coeff(CA,q); rhsJ[qo]=quartic_coeff(CJ,q)
print('rhs built',flush=True)
# cvxpy: variables x (NV), m
x=cp.Variable(NV); m=cp.Variable()
# Q expression via sparse basis: build Q = sum_i x_i E_i using sparse data; cvxpy sparse matrix multiply trick
# create sparse (M*M x NV) matrix Bmat columns basis entries; Q_vec = Bmat @ x
brows=[];bcols=[];bvals=[]
for oid,members in enumerate(orbit_members):
    for (a,b) in members:
        brows.append(a*M+b); bcols.append(oid); bvals.append(1.0)
        if a!=b:
            brows.append(b*M+a); bcols.append(oid); bvals.append(1.0)
Bmat=sp.csr_matrix((bvals,(brows,bcols)),shape=(M*M,NV))
print('Bmat nnz',Bmat.nnz,flush=True)
# Q expression as cp.reshape(Bmat@x,(M,M)) not allowed sparse cvxpy? use Bmat @ x then reshape
qv=Bmat@x
Q=cp.reshape(qv,(M,M),order='C')
constraints=[cp.reshape(qv,(M,M),order='C') >> 0, Aeq@x - m*rhsJ == rhsA]
prob=cp.Problem(cp.Maximize(m),constraints)
t=time.time()
try:
    prob.solve(solver=cp.SCS, verbose=False, eps_abs=1e-5, eps_rel=1e-5, max_iters=5000)
    out={'s':S,'status':prob.status,'m_K1_lower_bound':(float(m.value) if m.value is not None else None),'time':time.time()-t}
except Exception as e:
    out={'s':S,'error':repr(e),'time':time.time()-t}
print(json.dumps(out,indent=1))
json.dump(out,open(OUT,'w'),indent=1)
