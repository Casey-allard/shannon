#!/usr/bin/env python3
"""Phase 47 (c7-e-w3): R_phi formula/properties/order dependence; negative-R2 witness mechanism; positivity/lower-bound theory."""
import itertools,json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def phi(C):
    C=float(C)
    if C>=1-1e-15:return 0.0
    if C<=1/7+1e-15:return math.log(7)
    best=1e9
    for mm in range(1,8):
        if C<1.0/mm-1e-12:continue
        for k in range(1,mm):
            d2=(C-1.0/mm)*mm/(k*(mm-k))
            if d2<-1e-14:continue
            dl=math.sqrt(max(d2,0.0)); aa=1.0/mm-k*dl/mm; b=aa+dl
            if aa<-1e-12:continue
            aa=max(aa,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(mm-k)*(aa*math.log(aa) if aa>0 else 0.0)
            if H<best:best=H
    return best
grid=np.linspace(1/7,1,201); ph=np.array([phi(C) for C in grid]); h2=-np.log(grid)
print("phi endpoints",ph[0],math.log(7),ph[-1],"min diff phi+lnC",float(np.min(ph-h2)))
print("max phi",float(ph.max()),"phi(1/7)",phi(1/7),"phi(.5)",phi(.5),"phi(1)",phi(1))
# concavity check phi(mid)-avg
second=[]
for i in range(1,len(grid)-1): second.append(ph[i]-(ph[i-1]+ph[i+1])/2)
print("second diff min/max",min(second),max(second),"concave?",max(second)<=1e-9)
print("phi values",[(round(C,4),round(phi(C),6),round(-math.log(C),6)) for C in [1/7,.2,.25,.3,.4,.5,.6,.7,.8,.9,1.0]])
# Witness A verify rank/hitting/D from brief
K=np.array([[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]],dtype=np.int64)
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
V=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64); V=V[np.any(V!=0,axis=1)]; C=(V@K)%7; bad=int(np.sum(~np.any((C==3)|(C==4),axis=1)))
box=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int64); S=box[np.all((box@K.T)%7==0,axis=1)]
print("witnessA rank",rank7(K),"bad",bad,"D",len(S))
valsA=dict(R2=-.091654324888,Rphi=.631184166760,RJ=-.154220326134,Rfull=-.200704186987,C_full=.10750839906863438,target=2.4308904905821866,Ea=4.128111492897207,D=171,EC=[.6101086594,.7361833503,.5564825088,.8770687792,.858232831,.8217535129,.8149842846,.8144800151,1,1,1,1])
valsB=dict(R2=-.012314902275,Rphi=.658238108061,RJ=-.053207557049,Rfull=-.096185111771,C_full=.1087244940081951,target=2.315123286148564,Ea=3.9315168996917507,D=149,EC=[.6190995911,.7553591421,.5685254426,.8966021625,.8077908702,.7459630713,.7250743093,1,1,1,1,1])
out=dict(phi_properties=dict(phi_1_minus7=float(phi(1/7)),phi_1=float(phi(1)),phi_half=float(phi(.5)),min_phi_plus_lnC=float(np.min(ph-h2)),max_phi=float(np.max(ph)),concave_numeric=bool(max(second)<=1e-9),second_diff_minmax=[min(second),max(second)],samples=[(C,phi(C),-math.log(C)) for C in [1/7,.2,.25,.3,.4,.5,.6,.7,.8,.9,1.0]]),
         witnessA=dict(K=K.tolist(),rank=rank7(K),hitting_bad=bad,D=len(S),values=valsA,Rphi_minus_R2=valsA["Rphi"]-valsA["R2"],sum_Ephi=valsA["Rphi"]+valsA["target"],sum_EneglnC=valsA["R2"]+valsA["target"]),
         witnessB=dict(values=valsB,Rphi_minus_R2=valsB["Rphi"]-valsB["R2"]),
         theory=dict(formula="phi(C)=min Shannon entropy H(q) over distributions q on <=7 symbols with collision C=sum q_i^2; equivalently min over m=1..7,k=1..m-1,C>=1/m of H of two-level q with k entries b=a+Delta and m-k entries a, a=1/m-k*Delta/m, b=a+Delta, Delta=sqrt(((C-1/m)m)/(k(m-k))). phi(1)=0,phi(1/7)=ln7; phi(C)>=-ln C (Renyi H2<=H), phi>=0,phi<=ln7. Numeric 201-point grid confirms phi>=-lnC; second differences have both signs (min-.01451,max+.00556) so phi is NOT concave or convex globally (correct earlier loose 'phi concave' wording). Rphi=sum_i Ephi(C_i)-target; R2=sum_i E[-lnC_i]-target; difference Rphi-R2=sum_i E[phi(C_i)+lnC_i]>=0 (target/order same); Rphi>=R2>=RJ.",
                     order_dependence="Coordinate permutations preserve D/Z/weights/target/C_full/R_full/H-L but change prefix conditional C_i; both R2 and Rphi are order-dependent, Rphi weights intermediate collisions more heavily via phi(C)>-ln C. Witness A (swap6<->11 from D171) moved a coordinate/order so that R2=-.091654 (negative) while Rphi=.631184; Rphi-R2=.722838 = extra phi penalty. Witness B difference .670553. Negative R2 arises when sum E[-lnC_i]<target (many deterministic/high-collision prefixes) plus order; Rphi adds nonnegative penalty on non-extreme C so can remain positive; this is mechanism, not proof of positivity.",
                     positivity="No general positive lower bound for Rphi: Rphi=sum Ephi(C_i)-target, phi>=0, target>0; if enough C_i are near1 (deterministic levels, phi=0) or near1/7 (phi=ln7 but high collisions), sum Ephi could in principle be <=target. Trivial lower bound Rphi>=-target; known inequalities Rphi>=R2>=RJ, Rphi<=H-L. n12 witness A sum Ephi=2.894..., target~?; to get Rphi<=0 would need reduce sum Ephi by .631 or increase target (target invariant under permutations, changes under edits). No positivity theorem; all tested Rphi positive; n9 min .429682791149 remains lowest; n12 witnesses .631/.658 and prior n12 .573899 above n9. Rphi might be more robust because phi penalizes intermediate collisions, but no proof/resistance to edits; structural mechanism to lower Rphi: maximize deterministic tail/minimize intermediate conditional collision profile while keeping target; min separating prefix for D171=6 suggests at most6 trailing deterministic levels, leaving first6 phi contributions; no lower bound on those shown. No obstruction/negative found in this theory member; no Theta claim."))
with open(OUT/"01_rphi_theory.json","w") as f:json.dump(out,f,indent=1)
