import itertools, numpy as np, cvxpy as cp, warnings
from collections import Counter

def adj_word(a,b):
    if a==b: return False
    for x,y in zip(a,b):
        d=(x-y)%5
        if d not in (0,1,4): return False
    return True

def type_graph(counts):
    n=sum(counts)
    V=[]
    for v in itertools.product(range(5),repeat=n):
        if tuple(Counter(v)[i] for i in range(5))==tuple(counts):
            V.append(v)
    N=len(V)
    edges=[]
    for i in range(N):
        for j in range(i+1,N):
            if adj_word(V[i],V[j]): edges.append((i,j))
    return V,edges

def theta(V,edges,nonneg=False,solver='CLARABEL'):
    N=len(V)
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    for i,j in edges: cons.append(X[i,j]==0)
    if nonneg: cons.append(X>=0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        try:
            cp.Problem(cp.Maximize(cp.sum(X)),cons).solve(solver=solver)
        except Exception as e:
            return ('err',str(e))
    return (cp.Problem(cp.Maximize(cp.sum(X)),cons).status, X.value, cp.Problem(cp.Maximize(cp.sum(X)),cons).value)

def test(counts):
    V,E=type_graph(counts)
    N=len(V)
    # symmetrize over S_n: average X over coordinate permutations
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    for i,j in E: cons.append(X[i,j]==0)
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        p.solve(solver='CLARABEL')
    th=p.value
    cons2=cons+[X>=0]
    p2=cp.Problem(cp.Maximize(cp.sum(X)),cons2)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        p2.solve(solver='CLARABEL')
    return N,len(E),th,p2.status,p2.value

for n in [2,3,4]:
    for counts in itertools.product(range(n+1),repeat=5):
        if sum(counts)!=n: continue
        # skip those with isolated/uninteresting large? all small except n=4 max 12 words
        N,E,th,st,thp=test(counts)
        print(n,counts,'N',N,'E',E,'theta',round(th,8),'theta_prime',round(thp,8) if thp else thp,'diff',None if thp is None else round(th-thp,10))
