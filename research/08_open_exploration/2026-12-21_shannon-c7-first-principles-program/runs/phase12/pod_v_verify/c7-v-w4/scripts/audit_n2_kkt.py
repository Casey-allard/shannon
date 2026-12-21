#!/usr/bin/env python3
"""Audit w1 phase11 exact KKT candidates: exact rational feasibility/dual slacks and tangent Hessian spectrum.
Note w1 JSON residual_max ~.16-.18 is bogus (script uses Mv(i,j) on support index positions instead of support[i],support[j]); actual exact residual is 0."""
import json, math, numpy as np
from fractions import Fraction as F
p="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase11/pod_a_algebraic/agents/c7-a-w1/outputs/01_exact_kkt_candidates.json"
with open(p) as fh: d=json.load(fh)
out={}
for s,row in d.items():
    sf=F(row["s_fraction"]); ps=[F(x) for x in row["p"]]; mu=F(row["m_exact"]); S=row["support"]; n=len(ps)
    W=[[F(0)]*7 for _ in range(7)]
    for i in range(7):
        W[i][i]=F(1); W[i][(i+1)%7]=sf; W[i][(i-1)%7]=sf
    def M(i,j):
        a,b=divmod(i,7); c,e=divmod(j,7); return W[a][c]*W[b][e]
    Mp=[sum(M(v,S[j])*ps[j] for j in range(n)) for v in range(49)]
    resid=max(abs(Mp[v]-mu) for v in S); energy=sum(ps[i]*Mp[S[i]] for i in range(n))
    slacks=[Mp[v]-mu for v in range(49) if v not in set(S)]
    # numeric Hessian restricted to tangent sum delta=0
    Mf=np.array([[float(M(i,j)) for j in range(49)] for i in range(49)])
    H=Mf[np.ix_(S,S)]
    # orthonormal basis of tangent: columns from QR of matrix with rows: ones and identity? use nullspace of ones^T
    u=np.ones(n)/math.sqrt(n)
    # basis via QR of [u, e1..], easiest project Q=I-uuT eigenvalues: zero on u; H tangent eigenvalues = generalized? Q H Q has zero on u and tangent eigenvalues equal H restricted tangent.
    Q=np.eye(n)-np.outer(u,u)
    ev=np.linalg.eigvalsh(Q@H@Q)
    # identify eigenvector u eigenvalue ~0; other eigenvalues are tangent (if H has nonzero uH u, QHQ zero exactly on u and equals H restricted on tangent)
    tangent_ev=np.sort(ev)[1:]  # drop the zero from u (smallest should be ~0; if negatives this fails)
    # more robust: build basis B (n x n-1) orthogonal to ones, B^T H B
    A=np.ones((n,n)); Qb,_=np.linalg.qr(A); B=Qb[:,1:]  # n x (n-1), orthonormal tangent
    te=np.linalg.eigvalsh(B.T@H@B)
    out[s]={"sum_p":str(sum(ps)),"min_p":float(min(ps)),"max_p":float(max(ps)),"all_positive":all(x>0 for x in ps),
      "m_exact":str(mu),"m_float":float(mu),"actual_support_KKT_residual_max":str(resid),"residual_zero":resid==0,
      "energy_minus_m":str(energy-mu),"full_Mp_min":float(min(Mp)),"full_Mp_max":float(max(Mp)),
      "dual_slack_min":float(min(slacks)) if slacks else None,"dual_feasible":all(x>=0 for x in slacks) if slacks else True,
      "w1_reported_bogus_residual_max":float(F(row["residual_max"])),
      "tangent_Hessian_eig_min":float(te.min()),"tangent_Hessian_eig_2nd":float(np.sort(te)[1]) if len(te)>1 else None,"tangent_Hessian_eig_max":float(te.max()),
      "second_order_strict_pos":bool(te.min()>0),"w1_tangent_eig_min":row["tangent_eig_min"],"w1_tangent_eig_max":row["tangent_eig_max"]}
print(json.dumps(out,indent=2))
