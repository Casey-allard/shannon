#!/usr/bin/env python3
"""Phase 41 (c7-e-w3): P6 polytope/vertex theory: rank, dimension, BFS support bound, known crystals, random-objective sampling caveats."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
N=7**6; r=5**6; rankA=r; vars=N; dim=N-rankA
# single W eigenvalues; rank5
lam=[1+2*u*math.cos(2*math.pi*k/7) for k in range(7)]
out=dict(u1=u,theta=theta,n=6,variables=N,rankA=rankA,affine_dim=dim,nonneg_constraints=N,
         single_W_eigenvalues=lam,single_W_rank=5,tensor_rank=5**6,
         BFS_support_bound=rankA,support_fraction=rankA/N,
         known_support_n6_crystals=7**4,
         known_values=dict(Kstar=dict(R2=.0307471079749511,Rphi=.328194578472768,RJ=-.0203981199596945,D=11,support=2401),
                           leadK=dict(R2=.190253473026168,Rphi=.328820050559286,RJ=.105648766899412,D=13,support=2401),
                           n6minR2_orbit=dict(R2=.021955432225,Rphi=.327422050195,D=None),n6minRphi_orbit=dict(R2=None,Rphi=.296847404346,D=None),
                           warning="lead baseline .030747107975/.296847404346 pairs K* R2 with n6 Rphi-min from another orbit; specific K* Rphi=.328194578; specific n6 R2-min orbit Rphi=.327422050"),
         theory=dict(face="P6={p in R^{7^6}: W^{tensor6}p=theta^{-6}1, p>=0}, W=W_{u1}; W1 eigen zero iff k=3,4, rank5; W^{tensor6} rank5^6=15625. Equality matrix A=W^{tensor6} has shape15625x117649 full row rank15625; RHS consistent (uniform p in P6); sum p=1 is implied by multiplying equations by 1^T: 1^TW=(7/theta)^6 1^T, 1^T A p=(7/theta)^6 sum p=theta^{-6}7^6=(7/theta)^6. Affine dimension variables-rank=102024.",
                     vertices="Basic feasible vertices: support size <= rank(A)=15625 (nondegenerate =15625, degenerate smaller). Known n6 crystals uniform Kperp have support7^4=2401 <<15625 (S=Kperp dim4); sparse enough to potentially be BFS vertices; vertex status requires columns A_S linearly independent (W restricted to S full column rank); w1/w2 LP must verify. H-periodic q with full quotient support343*2401=823543>rank cannot be a vertex (support>rank); mixtures with support<=15625 may be vertices if independent. Number of vertices huge/unknown; no simple formula.",
                     random_objectives="Sampling vertex by maximizing random c·p draws from normal-cone distribution, NOT uniform over vertices; vertices with larger normal cones/near objective directions more likely; degeneracy/ties and solver basis choice affect sample; no closed form for R2/Rphi expectation. Random sparse/dense objectives may target generic high-support vertices (support up to15625) rather than special hitting-plane crystals (support2401); analogous Phase39 general K had high R2 1.0823/Rphi1.5946 vs direct sparse crystals, so random vertices likely higher than .021955/.296847 but no theorem/monotonicity. Random LP vertex sampling is heuristic coverage, not proof of minimum; nonlinear R2/Rphi need not be minimized at LP vertices (nonconcave objective; interior/mixture points could in principle be lower, though pairwise/M>=3 mixtures tested higher).",
                     restrictions="Any LP vertex p is in P6 face: Wp=theta^{-6}1, p>=0, sum1; R2/Rphi/RJ/Rfull valid lower bounds. Support<=15625 and generic matrix structure imply D=Kperp cap box may be large/nonblock; no shared line/block algebra unless objective/face structure enforces it. No obstruction to vertex sampling finding lower R2/Rphi; no proof random vertices cannot; no overclaim."))
with open(OUT/"01_P6_theory.json","w") as f:json.dump(out,f,indent=1)
print("vars",vars,"rank",rankA,"dim",dim,"BFS bound",rankA,"known support",2401,"fraction",rankA/N)
print("single W eig",lam)
