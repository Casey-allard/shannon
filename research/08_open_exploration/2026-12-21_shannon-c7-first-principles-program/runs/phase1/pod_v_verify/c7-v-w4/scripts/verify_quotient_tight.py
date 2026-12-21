#!/usr/bin/env python3
"""Independent verification of Pod L w5 phase-1 quotient candidate H=<(1,2,3)>.
Canonical quotient Z7^3/H -> Z7^2 via (x0,x1,x2) -> (x1-2x0, x2-3x0).
"""
import itertools, json, math
import numpy as np
import auditlib as AL
P=7
def S_H(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P, (x[2]-c*x[0])%P))
    return S
def graph(S):
    V=list(itertools.product(range(P),repeat=2)); idx={v:i for i,v in enumerate(V)}
    A=[[0]*49 for _ in range(49)]
    for i,v in enumerate(V):
        for s in S:
            j=idx[((v[0]+s[0])%P,(v[1]+s[1])%P)]
            A[i][j]=1; A[j][i]=1
    for i in range(49): A[i][i]=0
    return V,A
S=S_H(2,3)
V,A=graph(S)
out={"H_generator":[1,2,3],"S_size":len(S),"degree":sum(A[0])}
alpha,sel=AL.alpha_milp(A)
out["alpha_Q"]=alpha
# independent theta SDP (CLARABEL)
import cvxpy as cp
X=cp.Variable((49,49),symmetric=True)
cons=[X>>0,cp.trace(X)==1]
for i in range(49):
    for j in range(i+1,49):
        if A[i][j]: cons.append(X[i,j]==0)
prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
val=prob.solve(solver="CLARABEL",tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,verbose=False)
out["theta_Q_sdp"]=float(prob.value); out["sdp_status"]=prob.status
th=AL.theta_c7_float(); out["theta_cubed_over_7"]=th**3/7
out["theta_Q_minus_theory"]=float(prob.value)-th**3/7
out["theta_root_Q_49_relation"]= (7*float(prob.value))**(1/3)
print(json.dumps(out,indent=2))
