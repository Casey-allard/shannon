#!/usr/bin/env python3
"""Light deterministic checks for qd-p1-w22 operator/Gap strip notes.

Checks, with explicit matrices:
  A. A valid projection support family in d=2 with sum Q_i^b = 4 I_2 > 3 I_2
     (operator projection-sum lemma fails), while sum dim V_i = 6 = 3 d.
  B. The C7 orthogonal representation in d=3:
     u_b = (a cos(6 pi b/7), a sin(6 pi b/7), c), a^2 = 1/(1-cos(6pi/7)),
     c^2 = -cos(6pi/7)/(1-cos(6pi/7)); adjacent u_b are orthogonal;
     P_b = |u_b><u_b|; sum_b P_b has top eigenvalue exactly theta(C7)
     = 7 cos(pi/7)/(1+cos(pi/7)) > 3 (so S <= 3H fails), while
     Tr sum_b P_b = 7 <= 3*3 = 9 (no trace violation).
  C. Exact equality construction for every d (split d=d1+d2, U dim d1):
     messages A at columns {0,3}, B at {1,2}, C at {4,6}, with ranges
     U/Uperp as specified; all cross-message adjacent products vanish,
     sum_b X_i^b = I_d per message, total T = 3d.
Each projection family is for the uniform-H unnormalised convention H=I_d
(target T <= 3 Tr H = 3d).  No SDP / no floats beyond ordinary float64.
"""
import json, math
from pathlib import Path
import numpy as np

def proj(basis, d=None):
    if len(basis) == 0:
        if d is None:
            raise ValueError('dimension required for empty basis')
        return np.zeros((d,d), dtype=complex)
    B = np.stack(basis, axis=1)
    return B @ B.conj().T

def check_orth(Q, m):
    # Q: dict (i,b) -> dxd matrix, zero for absent
    d = next(iter(Q.values())).shape[0]
    max_orth = 0.0
    for (i,b), A in Q.items():
        for (j,bp), B in Q.items():
            if i == j: continue
            dist = min((b-bp) % 7, (bp-b) % 7)
            if dist <= 1:
                max_orth = max(max_orth, float(np.linalg.norm(A @ B)))
    return max_orth

out = {}

# ---- A: d=2 projection support family with sum Q = 4 I ------------------
d=2
e1=np.array([1.0,0.0]); e2=np.array([0.0,1.0])
P1=proj([e1]); P2=proj([e2])
Q={}
# message A: e1 at cols 0,1; e2 at col 2
Q[(0,0)]=P1; Q[(0,1)]=P1; Q[(0,2)]=P2
# message B: e2 at cols 0,6
Q[(1,0)]=P2; Q[(1,6)]=P2
# message C: e1 at col 3; e2 at col 4
Q[(2,3)]=P1; Q[(2,4)]=P2
# message D: e1 at col 5
Q[(3,5)]=P1
sumQ=sum(Q.values(), np.zeros((d,d)))
spans={0:proj([e1,e2]),1:proj([e2]),2:proj([e1,e2]),3:proj([e1])}
dims=[int(round(float(np.trace(P).real))) for P in spans.values()]
out['A_projection_sum_failure']={
 'd':d,'m':4,'orthogonality_max_norm':check_orth(Q,4),
 'sum_Q_eigenvalues':[float(x) for x in np.linalg.eigvalsh(sumQ)],
 'sum_Q_trace':float(np.trace(sumQ).real),
 'sum_dim_V_i':int(sum(dims)),'dim_V_i':dims,'3d':6,
 'note':'sum Q = 4 I_2 > 3I_2; sum dim V_i = 6 = 3d (trace/dimension bound not refuted).'
}

# ---- B: C7 orthogonal representation in d=3, top eig = theta(C7) --------
d=3
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
cosadj=math.cos(6*math.pi/7)      # = -cos(pi/7)
a2=1.0/(1.0-cosadj); a=math.sqrt(a2)
c2=-cosadj/(1.0-cosadj); c=math.sqrt(c2)
us=[]
for b in range(7):
    th=6*math.pi*b/7
    us.append(np.array([a*math.cos(th), a*math.sin(th), c], dtype=float))
Plist=[np.outer(u,u) for u in us]
S=sum(Plist, np.zeros((d,d)))
adj_dots=[float(us[b]@us[(b+1)%7]) for b in range(7)]
eigs=[float(x) for x in np.linalg.eigvalsh(S)]
out['B_theta_operator_failure']={
 'd':d,'theta_C7_formula':theta,'theta_C7_7c2':7*c2,
 'adjacent_dot_max_abs':max(abs(x) for x in adj_dots),
 'sum_P_eigenvalues':eigs,
 'top_eigenvalue':max(eigs),'top_minus_3':max(eigs)-3.0,
 'trace_sum_P':float(np.trace(S).real),'target_3TrH':9.0,
 'note':'S=sum P_b has top eigenvalue theta(C7)=3.317667...>3 so S<=3H fails; trace 7<=9 still satisfies the trace strip inequality.'
}

# ---- C: equality construction for d=1..6 --------------------------------
eq=[]
for d in range(1,7):
    d1=d//2; d2=d-d1
    if d1==0: d1=1; d2=d-1
    basis=np.eye(d)
    U=[basis[:,k] for k in range(d1)]
    W=[basis[:,k] for k in range(d1,d)]
    PU=proj(U,d); PW=proj(W,d)
    E={}
    E[(0,0)]=PU; E[(0,3)]=PW
    E[(1,1)]=PW; E[(1,2)]=PU
    E[(2,4)]=PU; E[(2,6)]=PW
    max_orth=check_orth(E,3)
    budget_err=max(float(np.linalg.norm(sum((E[(i,b)] for b in range(7) if (i,b) in E), np.zeros((d,d)))-np.eye(d))) for i in range(3))
    T=float(sum(np.trace(A).real for A in E.values()))
    col_dims=[int(round(float(np.trace(sum((E[(i,b)] for i in range(3) if (i,b) in E),np.zeros((d,d))).real)))) for b in range(7)]
    eq.append({'d':d,'d1':d1,'d2':d2,'max_cross_orth_norm':max_orth,
               'max_budget_error':budget_err,'T_TrVP':T,'target_3d':3*d,
               'column_ranks':col_dims})
out['C_sharp_equality_construction']=eq

p=Path(__file__).resolve().parent.parent/'outputs'/'obstructions_check.json'
p.write_text(json.dumps(out,indent=1)+'\n')
print(json.dumps(out,indent=1))
