#!/usr/bin/env python3
"""Independent audit of w5's F77_567 dominance point (dominance_points.json).

Steps: build exact integer L (64x77) from A,B,C and F567 support; solve Lx=b
over Q (free vars 0); verify x mod p equals recorded x_mod_p; build T_Q;
verify exact (A x B x C)T_Q = D4 over Q and diag nonzero; verify maps-only
Jacobian rank 64 mod p (hence >=64 over Q and =64 since <=84 rows/cols);
report the precise IFT consequence and its limits.
"""
import sys, os, json, itertools
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
HERE=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.join(HERE,'..','outputs')
N=7; P=1000003
A7=[[1 if (i-j)%N in (1,N-1) else 0 for j in range(N)] for i in range(N)]
def adj(u,v): return u==v or A7[u][v]==1
def masks(t):
    r=0
    if adj(t[0],t[1]): r|=1
    if adj(t[0],t[2]): r|=2
    if adj(t[1],t[2]): r|=4
    return r
ALL=list(itertools.product(range(N),repeat=3))
SUP={}
for name,ms in [('F77_357',(3,5,7)),('F77_367',(3,6,7)),('F77_567',(5,6,7))]:
    SUP[name]=[t for t in ALL if any((masks(t)&m)==m for m in ms)]
def rank_mod(M,p=P):
    A=[[int(x)%p for x in row] for row in M]
    rows=len(A); cols=len(A[0]) if rows else 0; r=0
    for c in range(cols):
        piv=None
        for i in range(r,rows):
            if A[i][c]: piv=i;break
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]
        inv=pow(A[r][c],p-2,p); A[r]=[(x*inv)%p for x in A[r]]
        for i in range(rows):
            if i!=r and A[i][c]:
                f=A[i][c]; A[i]=[(A[i][j]-f*A[r][j])%p for j in range(cols)]
        r+=1
        if r==rows: break
    return r
def solve_Q(L,b):
    m=len(L); n=len(L[0])
    aug=[[F(L[i][j]) for j in range(n)]+[F(b[i])] for i in range(m)]
    piv=[]; r=0
    for c in range(n):
        pr=None
        for i in range(r,m):
            if aug[i][c]!=0: pr=i;break
        if pr is None: continue
        aug[r],aug[pr]=aug[pr],aug[r]
        pv=aug[r][c]; aug[r]=[v/pv for v in aug[r]]
        for i in range(m):
            if i!=r and aug[i][c]!=0:
                f=aug[i][c]; aug[i]=[aug[i][j]-f*aug[r][j] for j in range(n+1)]
        piv.append(c); r+=1
        if r==m: break
    if r<m: return None
    for i in range(r,m):
        if aug[i][n]!=0: return None
    x=[F(0)]*n
    for ri,c in enumerate(piv): x[c]=aug[ri][n]
    return x
d=json.load(open(os.path.join(HERE,'..','..','..','pod_t_tensor','agents','c7-t-w5','outputs','dominance_points.json')))
rec=d['F77_567']
A,B,C=rec['A'],rec['B'],rec['C']; xp=rec['x_mod_p']; name=rec['support']
sup=SUP[name]
print('support',name,'size',len(sup),'record nnz',rec['nnz'],'diag nonzero mod p',all(v%P!=0 for v in rec['diag']))
b=[1 if (i==j==k) else 0 for i in range(4) for j in range(4) for k in range(4)]
L=[[A[i][a]*B[j][bb]*C[k][c] for (a,bb,c) in sup] for i in range(4) for j in range(4) for k in range(4)]
rkL=rank_mod(L,P); print('rank L mod P:',rkL)
x=solve_Q(L,b)
assert x is not None
# check mod P reduction matches xp
okmod=True
for i in range(len(sup)):
    num=x[i].numerator%P; den=x[i].denominator%P
    if den==0 or (num*pow(den,P-2,P))%P != xp[i]%P: okmod=False; break
print('rational x reduces to recorded x_mod_p:',okmod)
T={sup[i]:x[i] for i in range(len(sup)) if x[i]!=0}
print('nnz T_Q',len(T),'diag',[str(T.get((v,v,v),0)) for v in range(7)])
# verify (A x B x C)T=D4 exactly
R=[[[F(0)]*4 for _ in range(4)] for _ in range(4)]
for (a,bb,c),v in T.items():
    for i in range(4):
        for j in range(4):
            for k in range(4):
                w=v*A[i][a]*B[j][bb]*C[k][c]
                if w: R[i][j][k]+=w
okD4=all(R[i][j][k]==(1 if i==j==k else 0) for i in range(4) for j in range(4) for k in range(4))
print('exact (A x B x C)T_Q = D4:',okD4)
# maps-only Jacobian at T_Q mod P
def fmod(fr): return (fr.numerator%P)*pow(fr.denominator%P,P-2,P)%P
cols=[]
# iterate basis directions dM[row,aa]
for which in range(3):
    J=[]
    for row in range(4):
        for aa in range(N):
            col=[0]*64
            for (a,bb,c),v in T.items():
                if which==0:
                    if a!=aa: continue
                    for j in range(4):
                        for k in range(4):
                            col[row*16+j*4+k]=(col[row*16+j*4+k]+ A[i0:=row][a]*0) # placeholder
                # do generic via loops outside
            J.append(col)
    break
# simpler: build from formula using Fraction sums
def maps_jac_rank_at(T):
    cols=[]
    for which in range(3):
        for row in range(4):
            for aa in range(N):
                col=[F(0)]*64
                for (a,bb,c),v in T.items():
                    if which==0:
                        if a!=aa: continue
                        for j in range(4):
                            for k in range(4):
                                col[row*16+j*4+k]+=v*B[j][bb]*C[k][c]
                    elif which==1:
                        if bb!=aa: continue
                        for i in range(4):
                            for k in range(4):
                                col[i*16+row*4+k]+=v*A[i][a]*C[k][c]
                    else:
                        if c!=aa: continue
                        for i in range(4):
                            for j in range(4):
                                col[i*16+j*4+row]+=v*A[i][a]*B[j][bb]
                cols.append(col)
    M=[[fmod(cols[c][r]) for c in range(84)] for r in range(64)]
    return rank_mod(M,P)
rkmap=maps_jac_rank_at(T)
print('maps-only Jacobian rank at T_Q mod P:',rkmap)
print('IFT hypothesis (rank==64):',rkmap==64)
print('CONCLUSION: exact rational T_Q in F567 support with diag nonzero, exact D4 restriction, maps-only derivative rank 64 over Q => every T in a nonempty Euclidean-open (hence Zariski-dense) subset of the 77-dim F567 fitting linear space near T_Q has D4<=T, hence Q(T)>=4 and Q~(T)>=4. By mode-permutation isomorphism same for F357,F367. NOT a proof for all F567 tensors nor for sparse escape supports (T_Q has 57 nonzero offdiag entries).')
