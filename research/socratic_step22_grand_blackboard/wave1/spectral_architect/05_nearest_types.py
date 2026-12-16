"""05: how far are rational types from p*? nearest type by L1, n=2..64; lambda of them."""
import itertools, json, math
import numpy as np
import cvxpy as cp

PENT=[(0,1),(1,2),(2,3),(3,4),(4,0)]
pstar=np.array([0.7009033385133604,0.013183724032965688,0.010227557944627553,0.008450370846843754,0.26723500866220257])

def H(q):
    q=np.asarray(q,float); q=q[q>0]; return float(-np.sum(q*np.log(q)))

def lam_th(q):
    q=np.asarray(q,float); idx=[i for i in range(5) if q[i]>0]; m=len(idx)
    if m<=1: return 0.0
    qq=q[idx]
    Y=cp.Variable((m+1,m+1), symmetric=True)
    x=cp.hstack([Y[i+1,i+1] for i in range(m)])
    cons=[Y>>0, Y[0,0]==1]+[Y[0,i+1]==Y[i+1,i+1] for i in range(m)]
    for i in range(m):
        for j in range(i+1,m):
            if (idx[i],idx[j]) in PENT or (idx[j],idx[i]) in PENT: cons.append(Y[i+1,j+1]==0)
    pr=cp.Problem(cp.Maximize(qq@cp.log(x)), cons); pr.solve(solver="CLARABEL")
    if pr.value is None: return None
    return H(qq)+float(pr.value)

def nearest(n):
    # nearest integer count vector to n*pstar in L1: use rounding candidates
    base=np.floor(n*pstar).astype(int); rem=n-base.sum()
    order=np.argsort(-(n*pstar-base))
    c=base.copy()
    for i in order[:rem]: c[i]+=1
    return c

rows=[]
for n in range(2,65):
    c=nearest(n); q=c/n
    L1=float(np.abs(q-pstar).sum())
    full = bool((c>0).all())
    rows.append(dict(n=n, counts=c.tolist(), L1=L1, full=full))
    if n<=12 or n in (16,20,24,30,36,38,40,45,50,60,64):
        print(n,c,"L1=%.4f"%L1, "full",full, "lambda=%.6f"%lam_th(q))

out=dict(rows=rows, pstar=pstar.tolist())
json.dump(out, open("results/05_nearest_types.json","w"), indent=1)
# summarize where full support first appears
for r in rows:
    if r["full"]:
        print("first full-support nearest type at n=",r["n"],r["counts"]); break
# L1 values at selected n
print("n, L1 at selected:", [(r["n"],round(r["L1"],4)) for r in rows if r["n"] in (2,3,4,5,10,20,30,40,50,64)])
