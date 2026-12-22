#!/usr/bin/env python3
"""Phase 38 (c7-e-w3): M>=3 convex hull geometry of 12 n9 crystals: rank sums, L dim, coset-class counts, row law, Caratheodory/obstruction."""
import json,math,itertools
from pathlib import Path
from collections import Counter,defaultdict
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; CAMPAIGN=HERE.parents[5]
with open(CAMPAIGN/"runs/phase37/pod_e_entropy/members/c7-e-w2/outputs/01_mix_search.json") as f:
    w2=json.load(f)
crystals=w2["crystals"]; names=list(crystals.keys()); M=len(names)
def rank7(Mx):
    A=[list(map(int,row)) for row in Mx]; rows,cols=len(A),len(A[0]); r=0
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
ranks={}
for i,j in itertools.combinations(range(M),2):
    R=rank7(crystals[names[i]]["rows"]+crystals[names[j]]["rows"]); ranks[(i,j)]=R
# single ranks
print("M crystals",M,"pair rank histogram",Counter(ranks.values()),"pair intersections",Counter(7**(9-r) for r in ranks.values()))
# triple geometry
triple_stats=[]; histR=Counter(); histCos=Counter()
for tri in itertools.combinations(range(M),3):
    rows=sum((crystals[names[i]]["rows"] for i in tri),[]); rS=rank7(rows)
    rp=[ranks[tuple(sorted((tri[a],tri[b])))] for a,b in [(0,1),(0,2),(1,2)]]
    dimL=9-rS; Lsize=7**dimL
    # each H_k/L size 7^{rS-3}; pairwise intersection quotient size 7^{rS-rp}
    union=3*7**(rS-3)-sum(7**(rS-r) for r in rp)+1
    histR[rS]+=1; histCos[union]+=1
    triple_stats.append(dict(tri=[names[i] for i in tri],rS=rS,dimL=dimL,Lsize=Lsize,rpairs=rp,coset_classes=union))
print("triples",len(triple_stats),"rS hist",dict(histR),"coset class hist",dict(histCos))
mn=min(triple_stats,key=lambda z:z["coset_classes"]); mx=max(triple_stats,key=lambda z:z["coset_classes"])
print("min coset classes",mn); print("max coset classes",mx)
# quadruple geometry class counts via inclusion-exclusion over ranks of subsets
def rank_subset(S):
    rows=sum((crystals[names[i]]["rows"] for i in S),[]); return rank7(rows)
quad_stats=[]; histQ=Counter(); histQR=Counter()
for quad in itertools.combinations(range(M),4):
    rS=rank_subset(quad); rT={}
    for k in range(1,4):
        for T in itertools.combinations(quad,k): rT[T]=rank_subset(T)
    union=0
    for k in range(1,5):
        for T in itertools.combinations(quad,k):
            rTv=rank_subset(T); term=7**(rS-rTv)
            union += (-1)**(k+1)*term
    histQ[union]+=1; histQR[rS]+=1
    quad_stats.append(dict(quad=[names[i] for i in quad],rS=rS,coset_classes=union))
print("quadruples",len(quad_stats),"rS hist",dict(histQR),"coset hist",dict(histQ))
print("quad min",min(quad_stats,key=lambda z:z["coset_classes"]),"max",max(quad_stats,key=lambda z:z["coset_classes"]))
out=dict(M=M,names=names,ranks={f"{names[i]}__{names[j]}":ranks[(i,j)] for i,j in ranks},pair_rank_hist=dict(Counter(ranks.values())),
         triple_rS_hist=dict(histR),triple_coset_hist=dict(histCos),triples=triple_stats,min_triple=mn,max_triple=mx,
         quadruple_rS_hist=dict(histQR),quadruple_coset_hist=dict(histQ),quad_min=min(quad_stats,key=lambda z:z["coset_classes"]),quad_max=max(quad_stats,key=lambda z:z["coset_classes"]),
         theory=dict(geometry="For subset S of crystals, L_S=cap_{k in S}H_k=(sum_{k in S}K_k)perp has dimension9-r_S, r_S=rank(stacked K rows), size7^{9-r_S}. In quotient Q=G/L_S (dimension r_S), H_k/L_S are subspaces of dimension r_S-3; intersection of T cosets size7^{r_S-rank(sum_{k in T}K_k)}. Coset classes in union of H_k/L_S counted by inclusion-exclusion Σ_{∅≠T⊆S}(-1)^{|T|+1}7^{r_S-rank(K_T)}. Pair rank5 gives H_i/L size7^{2}=49 classes; triple ranks/hist computed; quadruple inclusion-exclusion computed. Row law is invariant on L_S cosets: x class determines membership x+d∈H_k, and K_x(x+d)=Σ_kλ_k W_d1_{x+d∈H_k}/Z0; p_x=(Σ_kλ_k1_{x∈H_k})/N; exact evaluation groups x by these coset classes (plus offset conditions).",
                     caratheodory="The mixture weight simplex has dimension M-1; points p_j are distinct vertices. Caratheodory gives representation by at most affine_dim+1 but here M weights already; it does not imply minimum at a vertex for a non-concave/non-quasiconcave objective. If R2/Rphi were quasiconcave on the full hull (all sublevel sets convex), minimum would be attained at an extreme point by iterated inequality; testing only pair edges (Phase37 all pairs interiors above endpoints) does not prove quasiconcavity on M>=3 hull. Local minimum interior could exist in principle; no stationarity/convexity theorem; no lower-envelope proof. Actual entropy gap H-L is concave (min at vertices of hull), but R2/Rphi are lower bounds not equal to it.",
                     obstruction="No theoretical obstruction to a multi-weight interior point beating all vertices; pairwise curvature is empirical only; Caratheodory/convexity not applicable without quasiconcavity. No negative/drop found in theory; M>=3 continuous search w1/w2/w4. Geometry shows exact evaluation reduces to coset classes (small for shared-line crystals; up to hist values)."))
with open(OUT/"01_hull_geometry.json","w") as f:json.dump(out,f,indent=1)
