#!/usr/bin/env python3
"""Phase 42 (c7-e-w3): P4/P5 polytope theory: rank/dim/support bounds, known product crystals/vertex status, random-objective caveats."""
import json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u)
W1=np.zeros((7,7))
for i in range(7): W1[i,i]=1; W1[i,(i+1)%7]=u; W1[i,(i-1)%7]=u
lam=np.linalg.eigvalsh(W1); print("W1 eig",lam,"rank",np.sum(np.abs(lam)>1e-9))
# p1 support coefficients n1
su=u; den=5-su-su*su; a=1/den;b=(1-su)/den;c=(1+su-su*su)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]; supp=np.where(p1>1e-14)[0]
Wsub=W1[np.ix_(supp,supp)]; ev=np.linalg.eigvalsh(Wsub)
print("p1 support",supp,"Wsub min/max eig",ev.min(),ev.max(),"det",np.linalg.det(Wsub))
out=dict(u1=u,theta=theta,W1_eigenvalues=lam.tolist(),W1_rank=int(np.sum(np.abs(lam)>1e-9)),
         p1_support=supp.tolist(),p1_weights=p1[supp].tolist(),p1_Wsub_eigs=ev.tolist(),p1_Wsub_det=float(np.linalg.det(Wsub)),
         polytopes={f"P{n}":dict(vars=7**n,rank=5**n,dim=7**n-5**n,A_shape=[5**n,7**n],A_nnz=(15**n),CSR_MB_est=15**n*12/1e6,BFS_support_bound=5**n,support_fraction=(5/7)**n) for n in [4,5,6]},
         known=dict(p1=dict(R2=.2049999034,RJ=.2049999034,Rfull=.2049999034,support=5),p1pow4=dict(R2=4*.2049999034,support=625,vertex_nondegenerate_if_p1_vertex=True),p1pow5=dict(R2=5*.2049999034,support=3125),Hn3=dict(R2=.0812512111,Rphi=.15249066,support=49)),
         theory=dict(polytope="P_n={p>=0: W1^{tensor n}p=theta^{-n}1}. R=W1[:5,:] rank5; A=R^{tensor n} shape5^n x7^n full row rank5^n; equivalent constraints (S pinv); b=theta^{-n}1; sum p=1 implied by 1^T W=(7/theta)^n 1^T. P4 vars2401,rank625,dim1776,A nnz15^4=50625; P5 vars16807,rank3125,dim13682,nnz15^5=759375 (matches brief).",
                     vertices="BFS support<=rank=5^n: P4<=625,P5<=3125 (nondegenerate exact). Known product p1^4 support5^4=625=rank; if W1 principal submatrix on supp(p1) is positive definite (eigenvalues computed all>0,det>, p1 is nonsingular support5 vertex P1 with columns W1[:,S] independent? Wsub=W1[S,S] nonsingular), then p1^{tensor4} support625 has W^{tensor4} restricted =Wsub^{tensor4} invertible => nondegenerate vertex P4; similarly p1^5 support3125=rank5 vertex P5. H n3 support49 (rank125) / H×p1 support245 etc sparse possibly degenerate vertices requiring column independence; line hitting crystals support7^{n-r}; full-support H-periodic mixtures may exceed rank.",
                     sampling="Random-objective LP selects optimal vertex by normal-cone Gaussian measure, not uniform; generic objectives favor large normal cones/high-support (up to625/3125) vertices without line/block algebra; analogous P6/general G high R2 (Phase39 R2 1.0823/Rphi1.5946) vs sparse tensor crystal values (p1^4 R2=.81999961,p1^5=1.02499952; H n3 R2.08125). Nonlinear R2/Rphi need not be minimized at LP vertices; random vertex sampling is heuristic coverage, not proof. P4/P5 small (nnz50625/759375) so w1/w2/w4 can sample many; no LP runs in this theory member.",
                     drop="No theorem random vertices cannot have low R2/Rphi; high-support generic vertices likely higher but could in principle differ; known sparse tensor/product crystals have R2>=.081 (H) or .82 (p1^4); n9 minima .00629 is lower than n4/n5 known? no n4/n5 values below n9 known. No new values/negative here; no overclaim."))
with open(OUT/"01_P4P5_theory.json","w") as f:json.dump(out,f,indent=1)
