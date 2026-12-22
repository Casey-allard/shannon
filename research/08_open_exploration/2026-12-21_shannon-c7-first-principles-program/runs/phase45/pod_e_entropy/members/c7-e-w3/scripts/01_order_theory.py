#!/usr/bin/env python3
"""Phase 45 (c7-e-w3): coordinate permutation invariants/order-dependence theory; n12 witness invariant checks."""
import itertools,json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
base=HERE.parents[4]  # phase45/pod_e_entropy/members/c7-e-w3 -> campaign root? compute robust below
CAMPAIGN=HERE.parents[5]
print("campaign",CAMPAIGN)
with open(CAMPAIGN/"runs/phase44/pod_s_spectral/w1_n12_nonsemigroup/outputs/02_verify_witness.json") as f: w=json.load(f)
K=np.array(w["K12"],dtype=np.int64); print("K shape",K.shape)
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
# enumerate D=Kperp cap {0,+-1}^12 via 3^12 filter
box=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int64)
mask=np.all((box@K.T)%7==0,axis=1); S=box[mask]
wt=np.array([sum(1 for x in row if x!=0) for row in S]); u=1/(2*math.cos(math.pi/7)); W=u**wt; Z=float(W.sum())
from collections import Counter
hist=dict(sorted((int(k),int(v)) for k,v in Counter(wt.tolist()).items()))
print("rank",r,"D",len(S),"Z",Z,"hist",hist)
print("witness stats",w["stats"]); print("witness Z",w["Z"],"D",w["D_size"])
a=.021955432225

# minimal coordinate prefix that separates D (deterministic tail criterion)
sep={}
for kk in [4,5,6,7]:
    good=[]
    for SS in itertools.combinations(range(12),kk):
        proj=S[:,SS]; uniq=len(set(map(tuple,proj.tolist())))
        if uniq==len(S): good.append(SS)
    sep[kk]=dict(count=len(good),examples=[list(t) for t in good[:8]])
print("separation",{k:(v["count"],v["examples"][:2]) for k,v in sep.items()})
out=dict(witness=dict(K=K.tolist(),rank=r,D_size=int(len(S)),Z=Z,weight_hist=hist,reported_D=w["D_size"],reported_Z=w["Z"],stats=w["stats"],semigroup_n12_2a=2*a,R2_drop_fraction=(2*a-w["stats"]["R2"])/(2*a)),separating_prefix=sep,
         theory=dict(permutation_action="Coordinate permutation pi acts on columns K_pi=K P_pi (rows reordered coordinates), Kperp_pi=P_pi^T Kperp, D_pi=P_pi^T D. Box {0,+-1}^12 and weights W_d=u1^wt(d) are permutation-invariant, so |D|, Z, weight histogram, E[a], target, C_full, R_full, H-L, rank, hitting are invariant. K_pi is still a hitting 4D plane (2400 nonzero words hit) with same D149 and weight multiset.",
                     order_dependence="Only full-row C_full/R_full, weight enumerator, H and H-L are order-invariant. R2=sum_i E[-lnC_i]-target, Rphi=sum_i Ephi(C_i)-target, R_J=sum_i -ln(E C_i)-target depend on prefix order: conditional C_i is collision of Y_i given prefix, and -ln C_i (and to a degree EC terms) changes with which coordinates are revealed early. R2/Rphi/RJ are NOT permutation-invariant; coordinate permutations are legitimate optimizers of these sequential functionals.",
                     monotonicity="For a fixed order, conditional collision C_i is nonincreasing in i (refining partition decreases expected collision: E[C(Y|prefix,Z)|prefix]<=C(Y|prefix)); -lnC_i nondecreasing in i, so E[-lnC_i] nondecreasing and R2 order is sum of an increasing collision-information sequence. To minimize R2 one wants delay collision reduction (keep prefix conditional collisions high across many levels), while target is fixed. No rearrangement inequality tells which coordinate order does this; optimal ordering is combinatorial (12! for n12), local search needed. Rphi uses concave phi(C) (larger penalty at low C? phi decreasing convex/concave behavior) so Rphi-preferred order differs from R2 order; R_J uses Jensen-before-log of EC_i and also order-dependent.",
                     averaging_bounds="For uniform random permutation of coordinates, E_pi[R2(pi)]=sum_i average over size-i prefix subsets S of E[-ln C(S)] -target; average over ordered prefixes. Since min_pi<=average<=max_pi; no closed form, but gives a permutation-averaged order benchmark. Universal trivial bounds: C_i<=1 => -lnC_i>=0 => R2>=-target; E C_i<=1 => R_J>=-target; known inequality R_J<=R2<=Rphi; H-L upper bound; Rfull invariant but not a lower bound on R2 (witness Rfull=-.065<R2). No sharp order-independent lower bound near n9 known. Average over all pi can be estimated by sampling; min<=average, so average cannot prove drop/absence below average.",
                     witness="n12 witness K12 (rows: K9_bestgap first9 + line tail rows [0..,1,2,3] with phi cols s=[4,2,2]) rank4, D149, Z3.241831803, E[a]=3.843092806, C_full=.1110230223, R2=.040428933614828<R2 literal 2a=.04391086445084 by7.93%, Rphi=.661998980405>prior n12 Rphi .573899, R_J=-.003234735524, R_full=-.065035952278. It is non-product (K9_bestgap shear? plus line tail, non-block) and refutes semigroup as lower bound; not a Theta counterexample. Its D/weight invariants fixed under all coordinate permutations; order optimization may lower R2 further, n9 b=.006290758767/.429682791 far below; no proof/obstruction order can reach or go below; no claimed drop in this theory member (w1/w2/w4 search). Deterministic-tail/separating-prefix: witness EC levels8..12=1 means first7 coordinates determine D so trailing5 levels contribute0 to R2. Exhaustive subsets show no 4- or5-coordinate prefix separates D (149 patterns); minimum separating prefix size is6 (144 six-subsets, e.g. [0,1,2,3,7,9]); a 6-coordinate ordering therefore gives at most6 trailing deterministic levels (levels7..12) vs witness trailing5 (levels8..12). Thus order optimization can target a separating 6-prefix and save the level7 conditional cost, though early-level collision costs also change. This gives a concrete mechanism/candidate for R2 drop below witness; no jump to n9 proved; local/global search w1/w2/w4."))
with open(OUT/"01_order_theory.json","w") as f:json.dump(out,f,indent=1)
