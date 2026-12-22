#!/usr/bin/env python3
"""Phase 61 (c7-e-w3): D153 invariance under coordinate swaps/single-entry edits; order/permutation landscape theory."""
import itertools,json,math
from pathlib import Path
import numpy as np
from collections import Counter
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
K=np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=np.int64)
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
V=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64); V=V[np.any(V!=0,axis=1)]; C=(V@K)%7; hitbad=int(np.sum(~np.any((C==3)|(C==4),axis=1)))
box=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int64); S=box[np.all((box@K.T)%7==0,axis=1)]
wt=np.array([sum(1 for x in row if x!=0) for row in S]); u=1/(2*math.cos(math.pi/7)); W=u**wt; Z=float(W.sum()); hist=dict(sorted((int(k),int(v)) for k,v in Counter(wt.tolist()).items()))
print("baseline rank",rank7(K),"hitbad",hitbad,"D",len(S),"Z",Z,"hist",hist)
# separating prefix counts k=5..8 (small subsets)
sep={}
for kk in [4,5,6,7,8]:
    good=0; examples=[]
    for SS in itertools.combinations(range(12),kk):
        if len(set(map(tuple,S[:,SS].tolist())))==len(S):
            good+=1
            if len(examples)<5:examples.append(list(SS))
    sep[kk]=dict(count=good,examples=examples); print("sep",kk,good,examples[:2])
# all288 edits rank/hitting classification (D evaluation not here)
rankdrops=0; hitfails=0; feas=0
for i in range(4):
    for j in range(12):
        for d in range(1,7):
            A=K.copy(); A[i,j]=(A[i,j]+d)%7
            rr=rank7(A); bad=int(np.sum(~np.any(((V@A)%7==3)|((V@A)%7==4),axis=1)))
            if rr<4:rankdrops+=1
            if bad>0:hitfails+=1
            if rr==4 and bad==0:feas+=1
print("edits rankdrops",rankdrops,"hitfails",hitfails,"feasible",feas)
out=dict(witness=dict(K=K.tolist(),rank=rank7(K),hitting_bad=hitbad,hitting_total=2400,D_size=int(len(S)),Z=Z,weight_hist=hist,
                       values=dict(Rphi=.565016543052,Rphi2=.565016543059,R2=.343297148991,RJ=.257369186786,Rfull=-.147573449896),D_old_records=dict(D141_optimized=.569253308209,D149negR2=.658238,D171negR2=.631184)),
         separating_prefix=sep,
         edits=dict(total=288,rank_drops=rankdrops,hitting_failures=hitfails,feasible_rank4_hitting=feas),
         theory=dict(swap_invariance="Column swap/permutation pi: K_pi=K P_pi; rank and hitting invariant (box symmetric); D_pi=P_pi^T D as set relabeled, so |D|153,Z,weight multiset,Ea,target,Cfull,Rfull,H-L invariant. Sequential C_i/R2/Rphi/RJ are order-dependent: coordinate order changes prefix conditionals; D153 baseline order record .565016543052 may improve/degrade under 66 swaps/12! perms. All66 swaps hitting/rank automatic; evaluate exact Rphi; no D change. Order optimization is legitimate independent lever (D141 optimized vs identity order drop .004646).",
                   edit_action="Single-entry edit K[i,j]->K[i,j]+delta (delta1..6) changes one row by delta e_j: subspace may change; rank can stay4 or drop; hitting can fail (bad codewords). D=Kperp cap box and weight profile change nonlocally; feasible edits can lower/higher Rphi/R2 and alter D (D149/D171/D153 records all different D). No edit-locality/monotonicity theorem; must classify rank4/hitting and evaluate exact D-trie. Counts above for D153 raw288 (no dedup; some edits may be GL4-equivalent/same space).",
                   order_landscape="Rphi(pi) for pi in S12 with fixed D/K space: D/weights invariant, so variation purely from sequential collision order. Landscape is nonconvex permutation optimization: local swap minima can exist; greedy hillclimb/SA/multi-restart required. Reversal/insertion moves can escape swap-local minima; symmetry stabilizers of K yield equal values (ties) and should not be mistaken for improvement. Record order0..11 not guaranteed optimal; all66 swap/hillclimb/SA w1/w2/w4 test. Random permutation Rphi distribution centered high; best likely near low-collision-tail orders; exact eval needed; no closed-form optimal order/rearrangement inequality (Phase45).",
                   guidance="1) Verify rank4/hitting2400,D153 baseline exact. 2) Exhaust all66 swaps cheap (D fixed); exact Rphi best swap. 3) All288 single edits: dedup RREF/spaces, count rankfail/hitfail, exact D/Rphi for feasible; likely most infeasible so targeted hitting-repair/structured edits better. 4) Permutation hillclimb/SA with swap moves, multiple restarts, insertion/reversal/2-opt; track exact Rphi, best pi, tie-invariant permutations. 5) D-size alone not monotone: D153 gives .565017, D141 .569253(old), D149negR2 .658, D171 .631; lower D or larger D not automatically better. 6) Only bounds Rphi>=R2>=RJ,Rphi>=−target,Rphi<=H−L; no global proof; stochastic search cannot prove minimum. No new best/negative/Theta claim in theory member."))
with open(OUT/"01_D153_theory.json","w") as f:json.dump(out,f,indent=1)
