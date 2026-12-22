#!/usr/bin/env python3
"""Phase 53 (c7-e-w3): n21 F7^6 shear family theory; Base1 n9C1^2 exact D/Z enumeration over117649 shears via n9 syndrome convolution; symmetry."""
import itertools,json,math
from pathlib import Path
from collections import Counter
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
K9=np.array([[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],dtype=int)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16); wt9=np.sum(D9!=0,axis=1); W9=u**wt9
syn=(D9.astype(int)@K9.T)%7
code=((syn[:,0]*7+syn[:,1])*7+syn[:,2]).astype(int)
A=np.bincount(code,minlength=343).astype(np.int64); Q=np.bincount(code,weights=W9,minlength=343)
print("A0",A[0],"Q0",Q[0],"sumA",A.sum(),"A range",A.min(),A.max(),"Q range",Q.min(),Q.max())
# neg map on s1,s2: code digits neg
neg=np.zeros(343,dtype=int)
for c in range(343):
    d0=c//49; d1=(c//7)%7; d2=c%7; neg[c]=((-d0)%7)*49+((-d1)%7)*7+((-d2)%7)
A0=A[0]; Q0=Q[0]; D0=A0*A0; Z0=Q0*Q0
print("D18zero",D0,"Z18zero",Z0,"u^3",u**3)
Ds=[]; Zs=[]; best=None; worst=None; hist=Counter()
for s1 in range(343):
    for s2 in range(343):
        ns=A[s1]*A[s2]; nneg=A[neg[s1]]*A[neg[s2]]
        qs=Q[s1]*Q[s2]; qneg=Q[neg[s1]]*Q[neg[s2]]
        D=D0+int(ns)+int(nneg); Z=Z0+(u**3)*float(qs+qneg)
        Ds.append(D); Zs.append(Z); hist[D]+=1
        if best is None or D<best[0]: best=(D,(s1,s2))
        if worst is None or D>worst[0]: worst=(D,(s1,s2))
print("D range",min(Ds),max(Ds),"best",best,"worst",worst,"Z range",min(Zs),max(Zs),"unique D",len(hist))
# decode best/worst syndromes
def dec(code):
    d0=code//49; d1=(code//7)%7; d2=code%7; return [d0,d1,d2]
print("best s",dec(best[1][0]),dec(best[1][1]),"worst s",dec(worst[1][0]),dec(worst[1][1]))
out=dict(base1=dict(K9=K9.tolist(),D9zero=int(A0),Z9zero=float(Q0),D18zero=int(D0),Z18zero=float(Z0),R18=.859365582298,R18_R2=.522902975303,D18=1681,line_Rphi=.152490662954,line_R2=.081251211089,line_D=3),
         D21=dict(min=int(min(Ds)),max=int(max(Ds)),hist={int(k):int(v) for k,v in sorted(hist.items())},min_s=[dec(int(best[1][0])),dec(int(best[1][1]))],max_s=[dec(int(worst[1][0])),dec(int(worst[1][1]))],Zmin=float(min(Zs)),Zmax=float(max(Zs)),n=117649,unique_D=int(len(hist))),
         theory=dict(construction="K21={(v,phi(v)):v in K18}+{(0,tL)}, L=(1,2,3) hitting, V=(1,1,6),D3={0,+-V}; phi linear K18->F7^3. K18 hitting rank6 => any nonzero v hits first18 independent of phi; tL hits all nonzero t; every linear phi gives rank7 hitting K21. D/trie depends on6 syndrome evaluations s=(phi_i(V)) in F7^6 =>7^6=117649 effective shear classes. D21(s)=D18zero+N_s+N_-s, Z21(s)=Z18zero+u^3(Q_s+Q_-s), with N_s,Q_s syndrome counts/weights over box3^18 for K18. s=0 gives direct product K18+line.",
                     base1_enum="For Base1 K18=n9C1^2 block direct square, box syndromes factor: N_{(s1,s2)}=A_{s1}A_{s2}, Q_{(s1,s2)}=Q_{s1}Q_{s2}, where A_t=#{d9 in{0,+-1}^9:K9d9=t},Q_t=sum u^wt; computed A0=41,Q0=2.415977352616; D18zero=41^2=1681,Z18zero=Q0^2=5.836946568; thus every one of117649 s enumerated exactly by convolution without enumerating3^21 box. s=0 product D=3*1681=5043, Rphi=R18+line=.859365582298+.152490662954=1.011856245252 (current n21 record), R2=.522902975303+.081251211089=.604154186392. Base2 n18 shear D1551 rows not enumerated here (would need its K18 syndrome counts over3^18); flagged; its s=0 product Rphi=.866100712550+.152490662954=1.018591375505 > record.",
                     symmetry="Map s<->-s: D21(-s) offset set is D21(s) with last3 coordinates d3=+-V sign-flipped (syndrome conditions swap); W/box and coordinate-sign flip preserve weights and every prefix collision, so R2/Rphi/RJ/Rfull(s)=Rphi(-s) exactly (assuming last block sign flip bijection). D/Z formula is symmetric: N_s+N_-s, Q_s+Q_-s. s=0 fixed; nonzero canonical pairs =>(117649-1)/2+1=58825 classes. This halves scan but no Rphi eval in this theory member (w1/w2/w4).",
                     order="Permutations preserve D relabeled,Z,weight multiset,Ea,target,Cfull,Rfull,H-L but sequential R2/Rphi/RJ order-dependent. s=0 product is contiguous additive Rphi1.011856245252; interleaving/shear nonadditive. D/Z profile from Base1 enumerated; D range and Z constancy reported; shear changes D profile,target,kernel; D size no monotonic Rphi bound. No n21 shear/order Rphi evaluation in this theory member (w1/w2/w4).",
                     bounds="Only Rphi>=R2>=RJ,Rphi>=-target,Rphi<=H-L; no sharp lower bound/obstruction. Current n21 record1.011856245252 (=n9C1^2+line), n9 .429682791149 lower; n18 Rphi .859365582298 lower than n21. Base2 s=0 product1.018591375505 above record. D minimum/product etc does not prove Rphi minimum; possible lowering via shear tails/target/order heuristic only; no proof any of117649 shears/orders beats record or n9 or zero; all tested positive; no new best/negative claimed."))
with open(OUT/"01_n21_shear_theory.json","w") as f:json.dump(out,f,indent=1)
