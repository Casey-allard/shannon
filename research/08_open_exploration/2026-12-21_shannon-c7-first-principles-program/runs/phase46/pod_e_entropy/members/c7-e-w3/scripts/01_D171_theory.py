#!/usr/bin/env python3
"""Phase 46 (c7-e-w3): D171 n12 witness invariants, single-entry edit action, target-order/separating-prefix theory."""
import itertools,json,math
from pathlib import Path
import numpy as np
from collections import Counter
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
K=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=np.int64)
def rank7(A):
    A=[list(map(int,row)) for row in A]; rows,cols=len(A),len(A[0]); r=0
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if A[i][c]%7:p=i;break
        if p is None:continue
        A[r],A[p]=A[p],A[r]; inv=pow(A[r][c]%7,-1,7); A[r]=[(x*inv)%7 for x in A[r]]
        for i in range(rows):
            if i!=r and A[i][c]%7:
                fac=A[i][c]%7; A[i]=[(A[i][j]-fac*A[r][j])%7 for j in range(cols)]
        r+=1
    return r
r=rank7(K)
# hitting all2400 nonzero codewords
V=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64); V=V[np.any(V!=0,axis=1)]; C=(V@K)%7
hit_bad=int(np.sum(~np.any((C==3)|(C==4),axis=1)))
box=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int64); S=box[np.all((box@K.T)%7==0,axis=1)]
wt=np.array([sum(1 for x in row if x!=0) for row in S]); u=1/(2*math.cos(math.pi/7)); W=u**wt; Z=float(W.sum()); hist=dict(sorted((int(k),int(v)) for k,v in Counter(wt.tolist()).items()))
print("rank",r,"hitting bad",hit_bad,"D",len(S),"Z",Z,"hist",hist)
# separating prefix subsets
sep={}
for kk in [4,5,6,7,8]:
    good=[]
    for SS in itertools.combinations(range(12),kk):
        uniq=len(set(map(tuple,S[:,SS].tolist())))
        if uniq==len(S): good.append(SS)
    sep[kk]=dict(count=len(good),examples=[list(t) for t in good[:8]])
    print("k",kk,"count",len(good),good[:2])
# single-entry edit classification by rank/hitting/D (all 4*12*6) -- enumerate D each with 3^12 filter (~288* big but vectorized maybe slow); do rank+hitting only here, D/drop representative first
edits=[]
rankdrops=0; hitfail=0
for i in range(4):
    for j in range(12):
        for delta in range(1,7):
            A=K.copy(); A[i,j]=(A[i,j]+delta)%7
            rr=rank7(A); hitbad=int(np.sum(~np.any(((V@A)%7==3)|((V@A)%7==4),axis=1)))
            if rr<4: rankdrops+=1
            if hitbad>0: hitfail+=1
print("edits rankdrops",rankdrops,"hitfail",hitfail,"of",288)
out=dict(witness=dict(K=K.tolist(),rank=r,hitting_bad=hit_bad,hitting_total=2400,D_size=int(len(S)),Z=Z,weight_hist=hist,
                       values=dict(R2=.0132830642853,Rphi=.638258822395,RJ=-.059821711058,Rfull=-.200704186987,Ea=None,HminusL=1.176138541482,n9R2=.006290758767,n9Rphi=.429682791149)),
         separating_prefix=sep,
         theory=dict(invariants="Coordinate permutation pi: K_pi=K P_pi; Kperp_pi=P_pi^T Kperp; D_pi=P_pi^T D. Box/weights invariant => |D|,Z,weight hist,Ea,target,Cfull,Rfull,H-L,rank,hitting invariant; R2/Rphi/RJ order-dependent. Only full-row/H order-invariant. D=171 vs D=149 vs D=39: D is not monotone with R2: D171 witness R2=.013283 < D149 .040429 (larger D better), while n9best D39 R2=.006291 < D171 (smaller D best); no D-size lower bound on R2. Weight distribution/tails/order structure matter, not just |D|.",
                  edits="Single-entry edit K[i,j]->K[i,j]+delta (delta1..6) replaces one row by row+delta e_j. Rank may stay4 or drop to<=3 (rank test); hitting may fail: K cap{0,+-1,+-2}^12 must be {0}; test all2400 nonzero codewords (or342 for rank3/area). Even if rank4/hitting, K changes to non-block subspace, D=Kperp cap box and weight hist can jump (e.g. Phase45 D149->D171 via row4 col6 0->5 edit after swap); D size can increase or decrease; R2/Rphi can drop or rise. No monotonicity/edit locality theorem; need full enumeration of288 candidates + evaluation; rank drops/hitting failures count from this run.",
                  lower="Permutation/order invariants give no sharp lower bound; trivial R2>=RJ>=-target; R_J<=R2<=Rphi; R2<=H-L. Single-entry edit changes D/Ea/target/Cfull too, so order-only invariants not apply. To reach n9 .006290758767/.429682791149 requires big drop; no obstruction theorem and no proof possible; edits might produce smaller D/deterministic tails but may break hitting/rank; local search w1/w2/w4. No new best/negative in this theory member."))
with open(OUT/"01_D171_theory.json","w") as f:json.dump(out,f,indent=1)
