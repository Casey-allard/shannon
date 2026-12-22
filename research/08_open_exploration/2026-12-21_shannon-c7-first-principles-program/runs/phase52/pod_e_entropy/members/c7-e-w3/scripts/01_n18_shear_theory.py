#!/usr/bin/env python3
"""Phase 52 (c7-e-w3): n18 F7^5 shear-family theory; syndrome group counts for all16807 shears from K15 D141+line; D range/order/additivity/bounds."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
K15=np.array([[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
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
r=rank7(K15)
V=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int64); V=V[np.any(V!=0,axis=1)]; C=(V@K15)%7; hitbad=int(np.sum(~np.any((C==3)|(C==4),axis=1)))
print("rank",r,"hitting bad",hitbad,"total",len(V))
# chunked syndrome counts over 3^15 box
S=7**5; counts=np.zeros(S,dtype=np.int64); Q=np.zeros(S,dtype=float); wt_sum=np.zeros(S,dtype=float)
pow3=np.array([3**i for i in range(15)],dtype=np.int64)
t0=time.time()
for start in range(0,3**15,400000):
    idx=np.arange(start,min(start+400000,3**15),dtype=np.int64)
    ds=np.empty((len(idx),15),dtype=np.int16); tmp=idx.copy()
    for j in range(15):
        dd=(tmp%3).astype(np.int16); tmp//=3
        ds[:,j]=np.where(dd==0,0,np.where(dd==1,1,6))
    syn=(ds.astype(np.int64)@K15.T)%7
    code=(syn[:,0]*S//7*7//7*0) # dummy
    code=((syn[:,0]*7+syn[:,1])*7+syn[:,2])*7*7+syn[:,3]*7+syn[:,4]
    counts+=np.bincount(code,minlength=S)
    aa=np.sum(ds!=0,axis=1); Q+=np.bincount(code,weights=u**aa,minlength=S); wt_sum+=np.bincount(code,weights=aa,minlength=S)
print("chunk done sec",round(time.time()-t0,1),"sum counts",counts.sum(),"N0",counts[0],"Q0",Q[0],"Z0",Q[0])
# map negation syndrome
rev=np.zeros(S,dtype=np.int64)
for code in range(S):
    s=code; digits=[]
    for k in range(5): digits.append(s%7); s//=7
    neg=tuple((-x)%7 for x in digits)
    code2=0
    for x in neg: code2=code2*7+x
    rev[code]=code2
D18=423+counts+counts[rev]
Z18=Q[0]+(u**3)*(Q+Q[rev])
# summary
mn=int(D18.min());mx=int(D18.max());hist=np.bincount(D18-min(D18.min(),0))
# hist dict for values existing
vals,cnts=np.unique(D18,return_counts=True); histd={int(v):int(c) for v,c in zip(vals,cnts)}
print("D18 min/max",mn,mx,"hist",histd,"Z18 min/max",float(Z18.min()),float(Z18.max()))
best=np.where(D18==mn)[0][:5]; worst=np.where(D18==mx)[0][:5]
def dec(code):
    s=code; d=[]
    for k in range(5): d.append(s%7); s//=7
    return list(reversed(d))
print("min s",dec(int(best[0])),"max s",dec(int(worst[0])))
out=dict(K15=K15.tolist(),rank=r,hitting_bad=hitbad,hitting_total=int(len(V)),D15zero=int(counts[0]),Z15zero=float(Q[0]),Ea15zero=float(wt_sum[0]/counts[0]) if counts[0] else None,
         D18=dict(min=mn,max=mx,hist=histd,min_s=dec(int(best[0])),max_s=dec(int(worst[0])),Zmin=float(Z18.min()),Zmax=float(Z18.max()),n=16807),
         theory=dict(construction="K18={(v,phi(v)):v in K15}+{(0,tL)}, L=(1,2,3) hitting line, V=(1,1,6) in Lperp cap box, phi linear K15->F7^3 represented phi_i=s_i w with w=3^{-1}V=(5,5,2) (check w=5*V=(5,5,30=2) mod7). K15 hitting rank5 => any nonzero v in K15 hits first15 independent of phi; tL hits nonzero multiples; every linear phi (or its effective evaluations) gives rank6 hitting K18. D3={0,+-V}; D18(s) offsets: d3=0 with K15 d15=0 (D15zero423) plus d3=+-V with K15 syndrome -+s; D18 size=423+N_s+N_{-s}, Z=Z15zero+u^3(Q_s+Q_{-s}). phi has 3*5=15 parameters, but D/R depends only on 5 syndrome evaluations s in F7^5 =>7^5=16807 effective shear classes (fix phi_i=s_i w representative); s=0 product D=423+423+423=1269, Z=Z15zero(1+2u^3), Rphi=.721743971163+.152490662954=.874234634117 (above current n18 record).",
                     order="Coordinate permutations preserve D relabeled,Z,weight multiset,Ea,target,Cfull,Rfull,H-L but sequential R2/Rphi/RJ order-dependent. Direct product n15record⊕line at s=0 is block contiguous additive .874234634117; order optimization of n18 product/shear can change Rphi (as n12 optimized order lowered .00465); shear and order independent. No n18 shear/order evaluation in this theory member (w1/w2/w4); current record .859365582298 is n9C1^2 direct square R2 .522902975303,D1681.",
                     drop="Shears change D profile/target/kernel; D18 range computed (min/max/hist above) around product1269; smaller D or structured tails could lower Rphi but no monotonic D-size bound (Phase50). Possible lower mechanism; no proof any of16807 shears/orders beats .859365582298 or n9 .429682791149 or zero; all tested prior positive. Known inequalities Rphi>=R2>=RJ,Rphi>=-target,Rphi<=H-L; no sharp lower bound/obstruction. Rphi is sole live positive relaxation; n9 lowest tested. No new measured best/negative here; no overclaim."))
with open(OUT/"01_n18_shear_theory.json","w") as f:json.dump(out,f,indent=1)
