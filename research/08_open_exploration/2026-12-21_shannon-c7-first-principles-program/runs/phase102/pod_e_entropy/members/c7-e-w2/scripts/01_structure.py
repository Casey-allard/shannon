#!/usr/bin/env python3
"""p102-w2: structure of W30 from D9 x D21 factor blocks."""
import json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
P100=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs')
INV7={1:1,2:4,3:5,4:2,5:3,6:6}
def rref(M):
    A=np.array(M,dtype=np.int64)%7; m,n=A.shape; r=0; piv=[]
    for c in range(n):
        idx=np.flatnonzero(A[r:,c])
        if not len(idx): continue
        pr=r+int(idx[0]); A[[r,pr]]=A[[pr,r]]
        A[r]=(A[r]*INV7[int(A[r,c])])%7
        rows=np.flatnonzero(A[r+1:,c])+r+1
        if len(rows): A[rows]=(A[rows]-A[rows,c,None]*A[r][None,:])%7
        piv.append(int(c)); r+=1
        if r==m: break
    return A[:r],piv
def basis(M):
    R,piv=rref(M); return R,piv
def span_dim(M): return len(rref(M)[0])
D30=np.load(P100/'D_n30new.npz')['D'].astype(np.int64)%7
D21=np.load(P100/'D_n21.npz')['D'].astype(np.int64)%7
wt30=np.load(P100/'D_n30new.npz')['wt'].astype(np.int64)
Y=D30[:,:9]; X=D30[:,9:]
# D9 from rows' y
D9=np.unique(Y,axis=0)
print('D30',D30.shape,'D9',D9.shape,'unique Y',len(D9))
y5=(Y[:,5]%7); c=(y5==1).astype(int)-(y5==6).astype(int)
print('class counts rows', {v:int((c==v).sum()) for v in [-1,0,1]})
# distinct y per class
for v in [-1,0,1]:
    ys=np.unique(Y[c==v],axis=0); print('class',v,'y rows',len(ys))
# W30 basis
R30,piv30=rref(D30); print('dim W30',len(R30),'pivots',piv30)
# Y projection dimension
RY,pivY=rref(Y); print('dim Yproj',len(RY),'pivots',pivY)
# kernel of projection to Y = {(0,x) in W30}
# compute x-space intersection: rows of W30 with Y=0. Use basis R30, express Y coordinates
# build matrix of basis rows B30 (19 x 30): find combinations with Y part zero
# rref of B30 reshaped
# Actually Xspan = projection of W30 to X:
RX,pivX=rref(X); print('dim Xproj(span all x in D30)',len(RX),'pivots',pivX)
# D21 span dim
RD21,_=rref(D21); print('dim span D21',len(RD21))
# D21p = X for y with y5=1, unique
Xp=np.unique(X[c==1],axis=0); Xm=np.unique(X[c==-1],axis=0)
print('X coset sizes',len(Xp),len(Xm),'zero/± sets equal?')
print('D21 shape',D21.shape,'Xp',Xp.shape,'Xm',Xm.shape)
print('span D21 cup Xp',span_dim(np.vstack([D21,Xp])))
print('span D21p',span_dim(Xp),'span XOR across classes0/1',span_dim(np.vstack([D21[np.ix_(np.arange(0),np.arange(0))],X[:500]])) if False else '')
# determine kernel of x-projection within W30: dimension = dimW30 - dim Xproj
print('dim W30 - dim Xproj =',len(R30)-len(RX),' (kernel of projection to X)')
# check whether W30 is direct sum of Xproj and something? Find minimal y-space K = {y:(y,0) in W30}
# Using basis: for each basis row b=(by,bx), find linear combos of bx=0 via rref on bx parts?
# rows: 19 basis rows of W30 (R30). Stack X parts (19x21); nullspace of those coefficient vectors gives combos with X=0.
Mx=R30[:,9:]
# compute nullspace of Mx over F7: vectors coeff w (len19) with w @ Mx = 0
A=np.hstack([Mx.T%7,np.eye(21,dtype=np.int64)])
# do rref to solve
Rr,pivs=rref(Mx.T)  # 21 x19
print('rank of X parts of basis rows',len(Rr))
# better: direct linear equations; use sympy-free
def nullspace(M):
    # M: m x n over F7, return basis of {w in F7^n: M w=0}
    A=np.array(M,dtype=np.int64)%7; m,n=A.shape; r=0; piv=[]
    for col in range(n):
        idx=np.flatnonzero(A[r:,col])
        if not len(idx): continue
        pr=r+int(idx[0]); A[[r,pr]]=A[[pr,r]]
        A[r]=(A[r]*INV7[int(A[r,col])])%7
        rows=np.flatnonzero(A[:,col]); rows=rows[rows!=r]
        if len(rows): A[rows]=(A[rows]-A[rows,col,None]*A[r][None,:])%7
        piv.append(int(col)); r+=1
        if r==m: break
    free=[j for j in range(n) if j not in piv]
    out=[]
    for f in free:
        v=np.zeros(n,dtype=np.int64); v[f]=1
        for i,col in enumerate(piv): v[col]=(-A[i,f])%7
        out.append(v)
    return np.array(out,dtype=np.int64)
Nx=nullspace(Mx.T)  # left nullspace: coeffs len19
print('nullspace dim of X-parts',len(Nx))
if len(Nx):
    KY=(Nx@R30[:,:9])%7
    RKY,_=rref(KY); print('kernel Y-space dim',len(RKY))
    # canonical invariant: map y-proj -> x-proj is well-defined up to kernel Y
# The functionals on W30: ambient (s,m) with constraints from W30 orthogonal complement.
# Equivalently dual map: ℓ on W30. An ambient (s,m) induces ℓ; equivalence (s,m)~(s',m') iff difference kills Xproj and Yproj constraints... actually kills W30.
# For our distribution, only values on rows matter: (y,x) -> s.y + m.x. It factors through W30*, i.e. ambient quotient W30^perp dim = 30-19=11.
# Compute W30^perp basis
Wperp=nullspace(R30)  # vectors a in F7^30 with a.R30^T=0
print('W30 perp dim',len(Wperp))
# Split constraints: a=(s9,m21) in Wperp. Project to s and m parts; identify which m restrictions matter.
Spart=Wperp[:,:9]; Mpart=Wperp[:,9:]
print('rank of s-parts of Wperp',span_dim(Spart),'rank of m-parts',span_dim(Mpart))
# Equivalence: (s,m) and (s',m') same ℓ iff diff in Wperp. So we can gauge-fix m in a complement.
# Need dim of space of functionals on X-coordinates induced by m: m restricted to Xspan: dim Xproj=?
print('dim Xproj',len(RX),' dim Yproj',len(RY))
# Gauge: W30 as subspace of Ydirect+ Xdirect: dim19 vs Yproj+? check intersection etc.
# projection map W30 -> Yproj has kernel = {(0,x) in W30}, dim = 19-len(RY)
print('kernel of Yproj projection dim',len(R30)-len(RY))
# X parts of {(0,x)}: nullspace of Y parts of basis
Ny=nullspace(R30[:,:9].T)  # coeffs len19
print('nullspace dim Y-parts',len(Ny))
if len(Ny):
    KX=(Ny@R30[:,9:])%7
    RKX,_=rref(KX); print('KX = {(0,x) in W30} x-space dim',len(RKX))
# Determine if all x in Xspan appear paired; maybe fine.
# Also dim of span of D9
RD9,_=rref(D9); print('dim span D9',len(RD9),'D9',D9.tolist())
print('D9 class rows counts', {v:int((D9[:,5]%7==(v%7)).sum()) for v in [-1,0,1]})
# compute W21 dim and relation to K21
print('D21 count',len(D21),'span',span_dim(D21))
# t* and find v with K21 v=t*?
K21=np.load(P100/'K_n21.npy').astype(np.int64)%7
TSTAR=np.array([0,0,3,0,0,6,0],dtype=np.int64)
# solve K21 v = t*
A=np.hstack([K21,TSTAR[:,None]])
# rref
def solve(M,b):
    A=np.hstack([M%7,np.array(b,dtype=np.int64).reshape(-1,1)%7])
    R,piv=rref(A); m,n=M.shape
    # check inconsistent
    for i in range(len(R)):
        if np.all(R[i,:n]%7==0) and R[i,n]%7!=0: return None
    out=np.zeros(n,dtype=np.int64)
    for i,c in enumerate(piv):
        if c<n: out[c]=R[i,n]%7
    return out
v=solve(K21,TSTAR); print('v solving K21v=t*',v)
if v is not None:
    print('v in ker?',np.all((K21@v)%7==0),'v norm', (v!=0).sum())
    # check D21p vs v + D21: find matching
    # Is D21p = something like {x in signed ternary: K21x=t*} obviously.
# save essentials
np.savez_compressed(OUT/'structure.npz',R30=R30,piv30=piv30,RX=RX,pivX=pivX,RY=RY,pivY=pivY,Wperp=Wperp,KX=RKX if len(Ny) else np.zeros((0,21),dtype=np.int64),KY=RKY if len(Nx) else np.zeros((0,9),dtype=np.int64))
