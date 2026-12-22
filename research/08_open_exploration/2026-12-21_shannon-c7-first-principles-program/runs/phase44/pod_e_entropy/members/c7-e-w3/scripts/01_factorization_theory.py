#!/usr/bin/env python3
"""Phase 44 (c7-e-w3): tensor factorization theory, semigroup arithmetic, flattening/MI small examples, KKT obstruction."""
import json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
a=.021955432225; b=.006290758767; phi6=.327422050195; phi9=.516431574789
def entropy(p):
    p=np.asarray(p,float); p=p[p>1e-15]; return float(-np.sum(p*np.log(p)))
def flatten_metrics(p,n,n1):
    M=np.asarray(p).reshape(7**n1,7**(n-n1)); sv=np.linalg.svd(M,compute_uv=False)
    p1m=M.sum(axis=1); p2m=M.sum(axis=0); MI=entropy(p1m)+entropy(p2m)-entropy(p)
    nz=M>1e-14; rows=np.where(nz.any(axis=1))[0]; cols=np.where(nz.any(axis=0))[0]
    rect=bool(np.all(nz[np.ix_(rows,cols)]))
    return dict(singular_values_top5=[float(x) for x in sv[:5]],rank_positive=int(np.sum(sv>1e-10)),MI=float(MI),support_rectangle=rect,support_size=int(np.sum(np.asarray(p)>1e-14)))
u=1/(2*math.cos(math.pi/7)); su=u; den=5-su-su*su; aa=1/den;bb=(1-su)/den;cc=(1+su-su*su)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[aa,bb,bb,aa,cc]
with open(HERE.parents[5]/"runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f: n2=json.load(f)
p2=np.array([r for r in n2 if abs(r["s"]-u)<1e-12][0]["p"],float);p2/=p2.sum()
H=np.zeros(343); H[[x0*49+x1*7+x2 for x0 in range(7) for x1 in range(7) for x2 in range(7) if (x0+2*x1+3*x2)%7==0]]=1/49
examples={"p1xp2_n3":(np.kron(p1,p2),3,1),"p1^3_n3":(np.kron(np.kron(p1,p1),p1),3,1),"H_n3":(H,3,1)}
exout={}
for nm,(p,n,n1) in examples.items():
    exout[nm]=flatten_metrics(p,n,n1); print(nm,exout[nm])
exout["p1^3_2+1"]=flatten_metrics(np.kron(np.kron(p1,p1),p1),3,2)
exout["H_n3_2+1"]=flatten_metrics(H,3,2)
semigroup=dict(a=a,b=b,a_phi=phi6,b_phi=phi9,n12_2a=2*a,n12_2a_phi=2*phi6,n15_a_b=a+b,n15_a_b_phi=phi6+phi9,n18_2b=2*b,n18_2b_phi=2*phi9,n21_2a_b=2*a+b,n21_2a_b_phi=2*phi6+phi9,
               known=dict(n12_R2=.043910864451,n12_Rphi=.654844100,n15_R2=.028246190993,n15_Rphi=.843853625,n18_R2=.012581517534,n18_Rphi=1.032863149578,n21_R2=.050201623218,n21_Rphi=1.171275675))
theory=dict(
 factorization="Direct sum K=K1+direct sum K2 on blocks n1,n2 => Kperp=K1perp x K2perp; uniform p=p1 tensor p2 literal product; density flattening rank1 across cut, MI=H(p1)+H(p2)-H(p)=0, marginals uniform, product residual0. Conversely bipartite density rank1/MI0 factorizes across that cut. But rank1/MI0 for one cut does not imply full product over all coordinates; must check factorizations (H n3 split1|2 flattening rank7, MI=ln7>0).",
 additivity="For product p=p1 tensor p2 contiguous blocks: sequential conditional collision sequence concatenates; R2=sum E[-lnC_i]-target, Rphi=sum Ephi-target, RJ=sum -ln(EC_i)-target, Rfull=-ln C_full-target additive. C_full(p1 tensor p2)=C_full(p1)C_full(p2); target=Ea ln1/u additive; H additive; H-L additive. R2/Rphi/RJ sequential order-dependent; tensor prediction assumes block contiguous, permuted order can lower (n12 order-min).",
 semigroup="a=n6 R2-min orbit .021955432225 (Rphi .327422050195; different orbit from n6 Rphi-min .296847404346), b=n9best .006290758767 (Rphi .516431574789). Predictions 2a=.04391086445 (n12 known best .043910864451), a+b=.028246190992 (n15 .028246190993), 2b=.012581517534 (n18 .012581517534), 2a+b=.050201623218 (n21 .050201623218); Rphi 2a .65484410039 (n12 .654844100), a+b .843853625 (n15),2b1.032863149578(n18),2a+b1.171275675(n21). Matches known minima; direct sums with n6 R2-min orbit and n9best; values additive.",
 kkt="No proof optimality forces product. P_n linear face invariant under tensor decomposition, but many non-product face vertices/minimizers exist: n9best shear K rows share line/sheared not direct sum (dim3 indecomposable); H n3 non-product hitting hyperplane; random vertices non-product. KKT minimizing nonlinear R2/Rphi over face high-dimensional; derivatives involve all prefix conditionals/collisions, do not decouple unless p product; no block-factorization theorem. Known n12/n15/n18/n21 minima happen to be direct sums but non-product equal/lower candidate not excluded. R2/Rphi not convex; mixtures/interior could in principle equal/lower. Missing proof: block-factorization/KKT rigidity.",
 flattening_test="Reshape p length7^n to M 7^n1 x7^n2; literal product across cut iff rank(M)=1 (one nonzero singular value; SVD gap) iff MI=0; check support rectangle. Uniform Kperp: p=1/|Kperp| on support; rank1 iff support=K1perp x K2perp rectangle. n12 best p6 tensor p6 rank1 at6+6; n15 p6 tensor p9 rank1 at6+9; n18 p9 tensor p9 rank1 at9+9; n21 p6 tensor p6 tensor p9 rank1 at6+15 or9+12 contiguous. Non-product crystals H n3 rank7/MI ln7. Testing all splits diagnostic, not global proof.")
out=dict(semigroup=semigroup,theory=theory,small_examples=exout)
with open(OUT/"01_factorization_theory.json","w") as f: json.dump(out,f,indent=1)
