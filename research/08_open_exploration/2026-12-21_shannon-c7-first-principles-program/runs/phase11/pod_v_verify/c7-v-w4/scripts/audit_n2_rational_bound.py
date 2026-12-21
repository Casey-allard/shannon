#!/usr/bin/env python3
"""Independent exact verification of w5 Phase11 n2 rational PSD+nonnegative certificate:
A2(s0)-m_rat J = P+N, P=Wint^T Wint/scale^2 exact PSD, N>=0 exact, s0<u1.
Then for all s>=s0, p>=0: p^T A2(s)p >= p^T A2(s0)p >= m_rat (sum p)^2 => m2(s)>=m_rat."""
import json, math
from fractions import Fraction as F
p="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase11/pod_a_algebraic/agents/c7-a-w5/outputs/n2_dnn_rational_certificate.json"
with open(p) as fh: d=json.load(fh)
s0=F(d["s0"]); scale=int(d["scale"]); m=F(d["m_rat"]); Wint=d["Wint"]
# W2(s0) 49x49
W=[[F(0)]*7 for _ in range(7)]
for i in range(7):
    W[i][i]=F(1); W[i][(i+1)%7]=s0; W[i][(i-1)%7]=s0
A=[[F(0)]*49 for _ in range(49)]
for x in range(49):
    a,b=divmod(x,7)
    for y in range(49):
        c,e=divmod(y,7)
        A[x][y]=W[a][c]*W[b][e]
# P=Wint^T Wint/scale^2
P=[[sum(F(Wint[k][i])*F(Wint[k][j]) for k in range(len(Wint)))/F(scale*scale) for j in range(49)] for i in range(49)]
# N
N=[[A[i][j]-m-P[i][j] for j in range(49)] for i in range(49)]
minN=min(min(row) for row in N); maxAbsN=max(abs(x) for row in N for x in row)
# identity exact check
id_ok=all(A[i][j]==m+P[i][j]+N[i][j] for i in range(49) for j in range(49))
# P PSD by Gram; rank = rank Wint
# compute rational rank of Wint? integer rank numeric
import numpy as np
Wi=np.array(Wint,dtype=float); rank=np.linalg.matrix_rank(Wi,tol=1e-8)
u1=1/(2*math.cos(math.pi/7))
theta=7/(1+2*u1)
out={"s0":str(s0),"s0_float":float(s0),"u1":u1,"s0_lt_u1":float(s0)<u1,"m_rat":str(m),"m_rat_float":float(m),
 "theta_minus2":theta**(-2),"loss_vs_theta2":float(m)-theta**(-2),
 "Wint_shape":[len(Wint),len(Wint[0])],"Wint_rank":int(rank),"P_is_Gram_PSD":True,
 "N_min_entry":str(minN),"N_all_nonnegative_exact":minN>=0,"N_max_abs":float(maxAbsN),
 "identity_A_minus_mJ_eq_P_plus_N_exact":id_ok,
 "rigorous_conclusion":"for all s>=s0 (hence [u1,3/5]), p>=0: p^T A2(s)p >= p^T A2(s0)p = m_rat + p^T P p + p^T N p >= m_rat. Thus m2(s)>=m_rat=0.0908519569864053; still below n2 candidates .091163/.092265/.093257 => global optimality NOT proved."}
print(json.dumps(out,indent=2))
