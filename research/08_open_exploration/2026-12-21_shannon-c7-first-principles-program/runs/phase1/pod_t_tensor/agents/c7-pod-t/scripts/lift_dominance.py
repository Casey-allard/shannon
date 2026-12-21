import sys, os, json, itertools, time
sys.dont_write_bytecode=True
from fractions import Fraction
import numpy as np
N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def F77(t): return adj(t[0],t[1]) and (adj(t[0],t[2]) or adj(t[1],t[2]))
SUP=[t for t in itertools.product(range(N),repeat=3) if F77(t)]
d=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','dominance_fast.json')))
A=np.array(d['A'],dtype=np.int64); B=np.array(d['B'],dtype=np.int64); C=np.array(d['C'],dtype=np.int64)
n=len(SUP)
# L (64 x n) integers
L=np.zeros((64,n),dtype=np.int64)
for col,(a,b,c) in enumerate(SUP):
    L[:,col]=np.einsum('i,j,k->ijk',A[:,a],B[:,b],C[:,c]).reshape(-1)
bvec=[1 if i==j==k else 0 for i in range(4) for j in range(4) for k in range(4)]
# rational solve
t0=time.time()
m=64
aug=[[Fraction(int(L[i][j])) for j in range(n)]+[Fraction(bvec[i])] for i in range(m)]
piv=[]; r=0
for c in range(n):
    pv=None
    for i in range(r,m):
        if aug[i][c]!=0: pv=i;break
    if pv is None: continue
    aug[r],aug[pv]=aug[pv],aug[r]
    f=aug[r][c]; aug[r]=[v/f for v in aug[r]]
    for i in range(m):
        if i!=r and aug[i][c]!=0:
            g=aug[i][c]; aug[i]=[aug[i][j]-g*aug[r][j] for j in range(n+1)]
    piv.append(c); r+=1
    if r==m: break
print('solve time',round(time.time()-t0,1),'rank',r)
consistent=all(aug[i][n]==0 for i in range(r,m))
print('consistent over Q:',consistent)
if not consistent:
    print('INCONSISTENT over Q - mod p solvability does not lift')
    sys.exit(0)
x=[Fraction(0)]*n
for ri,c in enumerate(piv): x[c]=aug[ri][n]
# diag entries: find indices of (v,v,v)
diag=[]
for v in range(N):
    idx=SUP.index((v,v,v)); diag.append(x[idx])
print('diag nonzero:',all(v!=0 for v in diag),'max denom',max(v.denominator for v in x))
# denominators lcm?
from math import gcd
def lcm(a,b): return a//gcd(a,b)*b
D=1
for v in x: D=lcm(D,v.denominator)
print('LCM denominator',D, 'bit length',D.bit_length())
# verify equation exactly and Jacobian rank mod P at this rational solution
P=1000003
def fmod(f): return (f.numerator%P)*pow(f.denominator%P,P-2,P)%P
T=np.zeros((N,N,N),dtype=np.int64)
for t,v in zip(SUP,x): T[t]=fmod(v)
# verify Phi
Phi=np.zeros((4,4,4),dtype=np.int64)
for a in range(N):
  for b in range(N):
    for c in range(N):
      if T[a,b,c]:
        Phi+=T[a,b,c]*np.einsum('i,j,k->ijk',A[:,a],B[:,b],C[:,c])
print('Phi mod P diag',[int(Phi[i,i,i]) for i in range(4)],'offdiag max',int(np.max(np.abs(Phi-np.array([[[1 if i==j==k else 0 for k in range(4)] for j in range(4)] for i in range(4)])))))
# Jacobian mod P
def rank_mod(M,p=P):
    M=np.array(M,dtype=np.int64)%p
    rows,cols=M.shape; r=0
    for c in range(cols):
        piv=None
        for i in range(r,rows):
            if M[i,c]%p: piv=i;break
        if piv is None: continue
        M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c])%p,p-2,p); M[r]=(M[r]*inv)%p
        for i in range(rows):
            if i!=r and M[i,c]%p: M[i]=(M[i]-M[i,c]*M[r])%p
        r+=1
        if r==rows: break
    return r
J=np.zeros((64,n+84),dtype=np.int64)
for col in range(n): J[:,col]=L[:,col]%P
for row in range(4):
    for aa in range(N):
        R=np.einsum('jb,kc,bc->jk',B,C,T[aa]); col=n+row*N+aa
        for j in range(4):
            for k in range(4): J[row*16+j*4+k,col]=R[j,k]%P
for row in range(4):
    for bb in range(N):
        R=np.einsum('ia,kc,ac->ik',A,C,T[:,bb,:]); col=n+28+row*N+bb
        for i in range(4):
            for k in range(4): J[i*16+row*4+k,col]=R[i,k]%P
for row in range(4):
    for cc in range(N):
        R=np.einsum('ia,jb,ab->ij',A,B,T[:,:,cc]); col=n+56+row*N+cc
        for i in range(4):
            for j in range(4): J[i*16+j*4+row,col]=R[i,j]%P
print('Jacobian rank mod P at exact rational T1:',rank_mod(J,P))
# save rational solution as strings
out={'A':A.tolist(),'B':B.tolist(),'C':C.tolist(),'diag':[str(v) for v in diag],'lcm_denominator':str(D),
     'T_entries':[[list(t),str(v)] for t,v in zip(SUP,x) if v!=0],
     'jac_rank_modP':int(rank_mod(J,P)),'consistent_Q':True}
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','dominance_lift.json'),'w'))
print('saved')
