import numpy as np, collections, itertools
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def verts(n): return list(itertools.product(range(7), repeat=n))

def strong_edges(n, D):
    vs = verts(n); idx = {v:i for i,v in enumerate(vs)}
    N=len(vs); edges=[]
    diffs = [d for d in itertools.product(*[sorted(D)+[0] for _ in range(n)]) if any(d)]
    # dedupe
    diffs = list(set(tuple(x%7 for x in d) for d in diffs))
    for i,v in enumerate(vs):
        for d in diffs:
            u=tuple((v[j]+d[j])%7 for j in range(n))
            j=idx[u]
            if j>i: edges.append((i,j))
    return N, edges

def alpha_ilp(N, edges, tl=120):
    A = lil_matrix((len(edges), N))
    for k,(i,j) in enumerate(edges):
        A[k,i]=1; A[k,j]=1
    res = milp(c=-np.ones(N), constraints=LinearConstraint(A.tocsr(), -np.inf, 1), integrality=np.ones(N), bounds=Bounds(0,1), options={'time_limit': tl})
    return round(-res.fun), res.status

for name,D in [("C7", {1,6}), ("C7bar", {2,3,4,5}), ("C5",{1,4}),("C5bar",{2,3})]:
    for n in [1,2]:
        N,e = strong_edges(n,D)
        a,st = alpha_ilp(N,e, 60)
        print(name,n,"N",N,"edges",len(e),"alpha",a,"status",st, flush=True)
