import numpy as np, itertools, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def strong_edges(n, D):
    vs=list(itertools.product(range(7),repeat=n)); idx={v:i for i,v in enumerate(vs)}; N=len(vs)
    allowed=[ [0]+list(D) for _ in range(n)]
    diffs=[d for d in itertools.product(*allowed) if any(d)]
    diffs=list(set(tuple(x%7 for x in d) for d in diffs))
    rows=[];cols=[]
    for i,v in enumerate(vs):
        for d in diffs:
            u=tuple((v[j]+d[j])%7 for j in range(n)); j=idx[u]
            if j>i: rows.append(i);cols.append(j)
    return N, rows, cols

def ilp_alpha(N, rows, cols, tl):
    A=lil_matrix((len(rows),N))
    for k in range(len(rows)):
        A[k,rows[k]]=1; A[k,cols[k]]=1
    t=time.time()
    res=milp(c=-np.ones(N), constraints=LinearConstraint(A.tocsr(),-np.inf,1), integrality=np.ones(N), bounds=Bounds(0,1), options={'time_limit':tl, 'mip_rel_gap':0.0,'presolve':True})
    print('ILP time', round(time.time()-t,1), 'status', res.status, res.message[:80] if res.message else '', flush=True)
    return None if res.x is None else res.x

for n in [2,3]:
    N,rows,cols=strong_edges(n,[2,3,4,5])
    print('n',n,'N',N,'edges',len(rows), flush=True)
    x=ilp_alpha(N,rows,cols, 240 if n==3 else 60)
    if x is not None:
        print('alpha =', round(x.sum()), flush=True)
        print('support size after rounding', (x>0.5).sum())
