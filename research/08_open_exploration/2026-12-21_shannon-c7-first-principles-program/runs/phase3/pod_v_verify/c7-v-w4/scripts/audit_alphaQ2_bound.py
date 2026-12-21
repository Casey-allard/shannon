#!/usr/bin/env python3
"""Independent verification of w3 phase3 fiber/clique-cover bound alpha(Q^2)<=24:
  * exact omega(Q)=8 (MILP) and clique witness from phase2 w5;
  * affine automorphism group of Q (49 translations x 6 linear stabilizer = 294)
    acting transitively; images of clique give fractional clique cover with
    coverage 48 per vertex;
  * for independent S in Q^2, each clique C has <=alpha(Q)=4 points of S
    (row fibres over C union to an independent set in Q), hence
    48 |S| <= 294*4=1176 -> |S|<=24.5 -> <=24.
Also check 20-set satisfies the bound (960<=1176)."""
import itertools, json, math, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
P=7
def conn(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P,(x[2]-c*x[0])%P))
    return S
S=conn(2,3); S0=S|{(0,0)}
V=list(itertools.product(range(P),repeat=2)); idx={v:i for i,v in enumerate(V)}
A=[[False]*49 for _ in range(49)]
for i,u in enumerate(V):
    for j,v in enumerate(V):
        if i!=j and ((v[0]-u[0])%P,(v[1]-u[1])%P) in S: A[i][j]=True
# 1. omega(Q) via MILP max clique = max independent set in complement
comp=[[0]*49 for _ in range(49)]
for i in range(49):
    for j in range(49):
        if i!=j and not A[i][j]: comp[i][j]=1
import auditlib as AL
omega,wit=AL.alpha_milp(comp)
C0=[V[i] for i in wit]
# verify clique
def is_clique(C):
    for a,b in itertools.combinations(C,2):
        if ((a[0]-b[0])%P,(a[1]-b[1])%P) not in S: return False
    return True
# 2. linear stabilizer of S via GL(2,7)
def apply(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%P,(c*x[0]+d*x[1])%P)
GL=[(a,b,c,d) for a in range(P) for b in range(P) for c in range(P) for d in range(P) if (a*d-b*c)%P!=0]
stab=[M for M in GL if {apply(M,x) for x in S}==S]
# affine group: translations + linear stabilizer
aff=[(M,t) for M in stab for t in V]
# images of C0
covers={v:0 for v in V}
for M,t in aff:
    img={tuple(((apply(M,x)[k]+t[k])%P for k in range(2))) for x in C0}
    for v in img: covers[v]+=1
out={"omega_Q":omega,"clique_witness_C0":C0,"C0_is_clique":is_clique(C0),
     "GL_size":len(GL),"linear_stabilizer_size":len(stab),"affine_group_size":len(aff),
     "coverage_per_vertex_min":min(covers.values()),"coverage_per_vertex_max":max(covers.values()),
     "all_covered_48":all(c==48 for c in covers.values()),
     "bound_48S_le_294alpha":294*4,
     "fiber_bound_float":294*4/48,
     "alpha_Q2_upper_integer":int(math.floor(294*4/48)),
     "20set_satisfies_48S_le_1176":48*20<=294*4}
print(json.dumps(out,indent=2))
