import json, math
import numpy as np, cvxpy as cp
PENT=[(0,1),(1,2),(2,3),(3,4),(4,0)]
def H(q):
    q=np.asarray(q,float); q=q[q>0]; return float(-np.sum(q*np.log(q)))
def lam_th(q):
    q=np.asarray(q,float); idx=[i for i in range(5) if q[i]>0]; m=len(idx)
    if m<=1: return 0.0
    qq=q[idx]; Y=cp.Variable((m+1,m+1),symmetric=True); x=cp.hstack([Y[i+1,i+1] for i in range(m)])
    cons=[Y>>0,Y[0,0]==1]+[Y[0,i+1]==Y[i+1,i+1] for i in range(m)]
    for i in range(m):
        for j in range(i+1,m):
            if (idx[i],idx[j]) in PENT or (idx[j],idx[i]) in PENT: cons.append(Y[i+1,j+1]==0)
    pr=cp.Problem(cp.Maximize(qq@cp.log(x)),cons); pr.solve(solver="CLARABEL")
    return H(qq)+float(pr.value) if pr.value is not None else None
d=json.load(open("results/05_nearest_types.json"))
prev=0
for r in d["rows"]:
    c=r["counts"]; q=np.array(c,float)/r["n"]
    if sum(1 for x in c if x>0)>=3:
        l=lam_th(q); print(r["n"],c,"L1 %.4f"%r["L1"],"lambda %.5f"%l)
        break
