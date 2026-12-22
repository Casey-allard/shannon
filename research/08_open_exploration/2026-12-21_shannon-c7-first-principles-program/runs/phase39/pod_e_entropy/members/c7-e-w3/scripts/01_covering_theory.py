#!/usr/bin/env python3
"""Phase 39 (c7-e-w3): n21 7D random/greedy double-hyperplane covering theory; expected uncovered, thresholds, move classes."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P=7;r=7;n=21
vectors=P**r-1; points=vectors//(P-1); hyp_per_coord=2; total_hyp=2*n; hyp_size=P**(r-1); incidences=total_hyp*hyp_size
qcov=2/P; qunc=5/P
Eun=vectors*qunc**n
# threshold m where expected uncovered<1
mstar=math.log(vectors)/math.log(P/5)
# approximate probability no uncovered under independent-vector model exp(-Eun); log10
log10P=-Eun/math.log(10)
# union bound P(any uncovered)<=Eun (not useful); fixed-vector coverage
pcover=1-qunc**n
out=dict(P=P,r=r,n=n,nonzero_vectors=vectors,PG_points=points,double_hyperplanes=total_hyp,hyperplane_size=hyp_size,total_incidences=incidences,avg_multiplicity=incidences/vectors,
         q_cover=qcov,q_uncovered=qunc,expected_uncovered=Eun,log10_independent_no_uncovered=log10P,m_star_expected_lt1=mstar,
         fixed_vector_covered_prob=pcover,
         theory=dict(covering="K dim7 hitting{3,4}: 21 columns l_i∈(F7^7)*; 42 affine hyperplanes {l_i=3},{l_i=4} in K=F7^7 cover all823542 nonzero vectors. Each hyperplane has7^6=117649 vectors; 42*117649=4,941,258 incidences, average multiplicity≈6.0 over nonzero vectors. Equivalent K cap {0,+-1,+-2}^21={0}; Kperp size7^14 uniform P21 face.",
                     random="For fixed nonzero k, random column l_i gives l_i(k) uniform in F7; cover prob2/7, uncovered5/7; 21 iid columns per-vector uncovered prob(5/7)^21≈.000283; expected uncovered U=823542*(5/7)^21≈703.07 (NOT233—lead arithmetic typo; (5/7)^21=.0008537117). Independent-vector Poisson heuristic P(U=0)≈e^{-703.07}~10^-305.34; union bound P(U>=1)<=703.07 (useless); correlations/algebraic structure can raise hitting probability vs independence (n9 random hitting observed ~2e-4 vs independent-vector heuristic e^-16.5~7e-8), but random 21 columns remain far from covering; E<1 requires m*=ln823542/ln(7/5)≈40.55 columns, about2x21. Greedy/repair/block-structured constructions needed.",
                     greedy="Greedy set cover: each column covers weight/prob ~2/7 of all vectors; choose columns maximizing newly covered; set-cover lower/upper bounds; 21 columns must cover avg multiplicity6; repair uncovered by replacing columns; hitting test over all823542 nonzero words via bitsets or F7 rank/syndrome. No greedy run in this theory member (w1/w2/w4).",
                     moves="GL(7,7) row operations leave K unchanged; RREF unique; RREF free-entry edits may break hitting; column permutations preserve hitting but not R2/Rphi (order-dependent); triangular upper-block shears preserve hitting if diagonal blocks hitting; general shears/generator replacements need full823542-vector or box test. Sparse/block-circulant constructions have small D; general random cover columns likely generic rank7, thin intersections L=0, huge coset classes, potentially larger D=Kperp cap{0,+-1}^21 (expected~3^21/7^7≈12700), changing collision/target.",
                     why="Direct-sum dim7 minima R2 .050201623/Rphi1.062086 are positive additive from factors; shear/order coupling lowers R2 in n9 (direct .111998 -> .006291), so general K could in principle lower below n9 or negative via altered D-trie/collision tails/target. No obstruction theorem; also no evidence a general greedy K improves; evaluation MITM10+11 needed (w1/w2/w4). No Theta(C7) claim; corridor unchanged."))
with open(OUT/"01_covering_theory.json","w") as f:json.dump(out,f,indent=1)
print("vectors",vectors,"points",points,"hyp incidences",incidences,"avg mult",incidences/vectors)
print("expected uncovered",Eun,"qcov",qcov,"(5/7)^21",qunc**n,"log10 approx",log10P,"mstar",mstar)
