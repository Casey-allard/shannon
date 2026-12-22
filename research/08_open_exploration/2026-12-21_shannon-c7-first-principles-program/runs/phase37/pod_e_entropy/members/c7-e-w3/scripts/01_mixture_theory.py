#!/usr/bin/env python3
"""Phase 37 (c7-e-w3): theory of convex mixtures of uniform n9 hitting-plane crystals; exact row law/symmetry/identity checks."""
import itertools,json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P=7; n=9; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln1u=math.log(1/u)
N=7**6; Z0=N*theta**(-9)
K1=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
K2=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int)
def rank7(M):
    A=np.array(M,dtype=object)%7; rows,cols=A.shape; r=0
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if A[i,c]%7:p=i;break
        if p is None:continue
        A[[r,p]]=A[[p,r]]; inv=pow(int(A[r,c]),-1,7); A[r]=(A[r]*inv)%7
        for i in range(rows):
            if i!=r and A[i,c]%7:A[i]=(A[i]-A[i,c]*A[r])%7
        r+=1
    return r
r1=rank7(K1);r2=rank7(K2);r12=rank7(np.vstack([K1,K2]))
print("ranks",r1,r2,r12,"intersection dim",9-r12,"dim sum",r12,"|intersection|",7**(9-r12),"N",N,"Z0",Z0,"N*m",N*theta**(-9))
# box offsets
box=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int64)
wt=np.array([sum(1 for x in row if x!=0) for row in box]); W=u**wt
# identity: for any x in F7^9, sum_{d in box, x+d in H_k} W_d = Z0 for hitting K_k
rng=np.random.default_rng(7); checks={}
for nm,K in [("K1",K1),("K2",K2)]:
    vals=[]
    for _ in range(8):
        x=rng.integers(0,7,size=9)
        # x+d in H=Kperp iff K(x+d)=0 mod7; residues box 6=-1 numeric mod7
        y=(x[None,:]+box)%7
        cond=np.all((y@K.T)%7==0,axis=1)
        vals.append(float(W[cond].sum()))
    checks[nm]=dict(samples=vals,min=min(vals),max=max(vals),Z0=Z0)
    print(nm,"shift weights min/max",min(vals),max(vals),"Z0",Z0)
out=dict(N=N,u1=u,theta=theta,Z0=Z0,theta_minus9=theta**(-9),ranks=dict(r1=r1,r2=r2,r_sum=r12,intersection_dim=9-r12,intersection_size=7**(9-r12)),shift_weight_checks=checks,
         endpoints=dict(n9bestR2=dict(R2=.00629075876710283,Rphi=.516431574789006,RJ=-.0208225700997304,Rfull=.00317578486879433,D=39),n9Rphimin=dict(R2=.26145148765148174,Rphi=.429682791149131,RJ=.20262957313767194,Rfull=-.047144442520557606,D=41),uniform_H_face=dict(H_minus_L=.8821039061113574)),
         theory=dict(convex_face="p=Σλ_j p_j with p_j uniform H_j/N; each p_j∈P9; P9 convex (Wp_j=θ^-9 1); so p∈P9 exact face point, m=p^T W p=θ^-9 (constant), H−L=H(p)−9lnθ ≥Σλ_j H(p_j)−9lnθ=.882103906111 (entropy concavity), equality only if same H/cosets; actual gap concave along mixtures.",
                     row_law="p_y=Σ_k λ_k 1_{y∈H_k}/N; m=θ^-9; N m=Z0=N θ^-9=2.4159773526. For every x and crystal k, μ_{k,x}(d)=W_d 1_{x+d∈H_k}/Z0 (d∈box) is a probability on offsets: total weight Σ_{x+d∈H_k}W_d=Z0 for every x because Wp_k=θ^-9 1 (each crystal is hitting plane face). Mixture row law K_x(x+d)=Σ_k λ_k μ_{k,x}(d); p_x=Σ_k λ_k 1_{x∈H_k}/N. Hence mixture evaluation can average over union x of each component's offset distribution; no W_ij intersection formula needed for m (m=θ^-9).",
                     W_ij="If desired m=Σ_{ij}λ_iλ_j p_i^T W p_j; p_i^T W p_j=θ^-9 for all hitting crystals (since Wp_i=θ^-9 1), so m=θ^-9 Σλ_iλ_j=θ^-9 constant. Pair intersection H_i∩H_j size7^{9−rank(K_i+K_j)} (for K1,K2 rank6=>343); generic overlaps small relative N.",
                     convexity="No general convexity/concavity theorem for R2/Rphi along distinct-crystal mixtures: R2=Σ_i E[-ln C_i]-target, C_i nonlinear collision of convex-combined offset rows μ_{k,x}; Rphi uses concave phi(C) but C nonlinear; target=E[a]ln1/u rational in p. R_J=Σ-ln(E C_i)-target, Rfull=-ln E[C_full]-target; both can be negative at crystals; H−L concave and exact gap positive. Empirical same-K coset mixtures (Phase31) interiors above vertex R2/Rphi; distinct-K mixtures not evaluated here (w1/w2/w4). Candidate mechanisms for lowering: mixing crystals lowers Jensen gaps E[-lnC]-(-ln EC) / C-tail variance, or lowers target relative to E[-lnC]; but mixing typically raises entropy/gap and R_J; no proof mixtures cannot beat vertices; no vertex/min proof.",
                     symmetry="Endpoints invariant under coordinate permutations/signs/GL3 row changes of each K separately; mixture depends on relative orientation and coordinate order (R2/Rphi order-dependent). If K_i,K_j in same automorphism orbit still R2/Rphi of p_i equal but row distributions μ_{k,x} differ; pair mixtures have no simple coset translation symmetry unless H_i=H_j (same subspace). H_i=H_j mixture=p_i (λ-sum1) endpoint. All314? distinct n9 crystals; no general symmetry classification."))
with open(OUT/"01_mixture_theory.json","w") as f:json.dump(out,f,indent=1)
