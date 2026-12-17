import numpy as np, itertools
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def make(n):
    vs=list(itertools.product(range(7),repeat=n)); idx={v:i for i,v in enumerate(vs)}
    diffs=[d for d in itertools.product([0,2,3,4,5],repeat=n) if any(d)]
    rows=[];cols=[]
    for i,v in enumerate(vs):
        for d in diffs:
            u=tuple((v[j]+d[j])%7 for j in range(n)); j=idx[u]
            if j>i: rows.append(i);cols.append(j)
    return vs,rows,cols

# brute force alpha for n=2 on C7bar^2
n=2; vs,rows,cols=make(n); N=len(vs)
adj=[set() for _ in range(N)]
for i,j in zip(rows,cols): adj[i].add(j); adj[j].add(i)
# DFS max independent (simple branch and bound)
best=[]
def dfs(cand, cur):
    global best
    if len(cur)+len(cand)<=len(best): return
    if not cand:
        if len(cur)>len(best): best=list(cur)
        return
    v=cand[0]
    dfs([u for u in cand if u not in adj[v] and u!=v], cur+[v])
    dfs(cand[1:], cur)
dfs(list(range(N)), [])
print("brute alpha(C7bar^2) =", len(best), [vs[i] for i in best])

# n=3 ILP with printed witness
n=3; vs,rows,cols=make(n); N=len(vs)
A=lil_matrix((len(rows),N))
for k in range(len(rows)): A[k,rows[k]]=1; A[k,cols[k]]=1
res=milp(c=-np.ones(N), constraints=LinearConstraint(A.tocsr(),-np.inf,1), integrality=np.ones(N), bounds=Bounds(0,1), options={'time_limit':120})
x=(res.x>0.5)
print("ILP alpha(C7bar^3)=", int(x.sum()), "witness:", [vs[i] for i in np.where(x)[0]])
# verify witness is independent
W=[vs[i] for i in np.where(x)[0]]
for a,b in itertools.combinations(W,2):
    if all((a[j]-b[j])%7 in (0,2,3,4,5) for j in range(3)): print("BAD",a,b)
print("verified")
