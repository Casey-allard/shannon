#!/usr/bin/env python3
# C1(s) n=2 modular evaluator / degree probe for S21,S20.
import json, pathlib, random, sys, time
from fractions import Fraction
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ST = json.loads((HERE/'c1_exact_attempt_status.json').read_text())
S21 = ST['phase_structure_from_phase2_entropy_mechanism']['S21']
S20 = ST['phase_structure_from_phase2_entropy_mechanism']['S20']
PRIME = 1000000007

def adj7():
    A = np.zeros((7,7), dtype=np.int64)
    for i in range(7):
        A[i,(i+1)%7]=A[i,(i-1)%7]=1
    return A
AM = adj7()

def precomp(S):
    coords=[divmod(x,7) for x in S]
    N=len(S)
    # coefficients W_ab(s)=c0+c1 s+c2 s^2 for the restricted W_s^{tensor 2}
    # and adjacency count a_ab.
    a=np.zeros((N,N),dtype=np.int64)
    c0=np.zeros((N,N),dtype=np.int64); c1=np.zeros_like(c0); c2=np.zeros_like(c0)
    for u,(i,j) in enumerate(coords):
        for v,(k,l) in enumerate(coords):
            e1=1 if i==k else 0; e2=1 if j==l else 0
            a1=int(AM[i,k]) if i!=k else 0; a2=int(AM[j,l]) if j!=l else 0
            a[u,v]=a1+a2
            c0[u,v]=e1*e2
            c1[u,v]=e1*a2+a1*e2
            c2[u,v]=a1*a2
    return coords,a,c0,c1,c2

def Wmat_mod(S,s,p):
    coords,a,c0,c1,c2=precomp(S)
    return (c0+(c1*s)%p+(c2*(s*s%p))%p)%p, a

def solve_mod(A,b,p):
    n=len(A); M=[list(map(int,A[i]))+[int(b[i])%p] for i in range(n)]
    for c in range(n):
        piv=next((r for r in range(c,n) if M[r][c]%p), None)
        if piv is None: return None
        M[c],M[piv]=M[piv],M[c]
        inv=pow(M[c][c],p-2,p)
        row=M[c]
        for j in range(c,n+1): row[j]=row[j]*inv%p
        for r in range(n):
            if r==c: continue
            f=M[r][c]%p
            if f:
                rr=M[r]
                for j in range(c,n+1): rr[j]=(rr[j]-f*row[j])%p
    return [M[i][n] for i in range(n)]

def c1_mod(S,s,p):
    W,a=Wmat_mod(S,s,p); n=len(S)
    u=solve_mod(W,[1]*n,p)
    if u is None: return None
    D=sum(u)%p
    if D==0: return None
    invD=pow(D,p-2,p)
    pv=[x*invD%p for x in u]
    h=[sum(u[j]*W[i,j]%p*int(a[i,j]) for j in range(n))%p for i in range(n)]
    E=sum((pv[i]*h[i])%p for i in range(n))%p
    A2=sum((pv[i]*h[i]%p*h[i])%p for i in range(n))%p
    B2=(D*(sum((pv[i]*pv[j]%p*W[i,j]%p*int(a[i,j])*int(a[i,j]))%p for i in range(n) for j in range(n))%p))%p
    Hxy=(D*(sum((pv[i]*pv[j]%p*W[i,j]%p*h[i]%p*h[j])%p for i in range(n) for j in range(n))%p))%p
    return (4*A2 - E*E + E - B2 - 2*Hxy)%p

def solve_frac(A,b):
    n=len(A); M=[[Fraction(int(A[i][j])) for j in range(n)]+[Fraction(int(b[i]))] for i in range(n)]
    for c in range(n):
        piv=next(r for r in range(c,n) if M[r][c]!=0)
        M[c],M[piv]=M[piv],M[c]
        q=M[c][c]
        M[c]=[x/q for x in M[c]]
        for r in range(n):
            if r==c: continue
            f=M[r][c]
            if f: M[r]=[M[r][j]-f*M[c][j] for j in range(n+1)]
    return [M[i][n] for i in range(n)]

def c1_frac(S,s):
    coords,a,c0,c1,c2=precomp(S); n=len(S)
    W=[[Fraction(int(c0[i,j]))+s*int(c1[i,j])+s*s*int(c2[i,j]) for j in range(n)] for i in range(n)]
    u=solve_frac(W,[1]*n); D=sum(u); pv=[x/D for x in u]
    h=[sum(u[j]*W[i][j]*int(a[i,j]) for j in range(n)) for i in range(n)]
    E=sum(pv[i]*h[i] for i in range(n)); A2=sum(pv[i]*h[i]*h[i] for i in range(n))
    B2=D*sum(pv[i]*pv[j]*W[i][j]*int(a[i,j])**2 for i in range(n) for j in range(n))
    Hxy=D*sum(pv[i]*pv[j]*W[i][j]*h[i]*h[j] for i in range(n) for j in range(n))
    return 4*A2-E*E+E-B2-2*Hxy

if __name__=='__main__':
    t0=time.time()
    for nm,S in [('S21',S21),('S20',S20)]:
        if nm=='S21': s=Fraction(56,100); y=c1_frac(S,s); ym=c1_mod(S,(s.numerator*pow(s.denominator,PRIME-2,PRIME))%PRIME,PRIME)
        else: s=Fraction(3,5); y=c1_frac(S,s); ym=c1_mod(S,(s.numerator*pow(s.denominator,PRIME-2,PRIME))%PRIME,PRIME)
        print(nm,s,float(y),'modmatch', (y.numerator*pow(y.denominator,PRIME-2,PRIME))%PRIME==ym, 'time',time.time()-t0,flush=True)
    # sample mod values
    for nm,S in [('S21',S21),('S20',S20)]:
        ys=[]; xs=[]
        for sx in range(1,201):
            y=c1_mod(S,sx,PRIME)
            if y is not None: xs.append(sx); ys.append(y)
        print(nm,'samples',len(xs),'first',ys[:3],flush=True)
        np.save(HERE/f'c1_mod_samples_{nm}.npy', np.array([xs,ys],dtype=np.int64))