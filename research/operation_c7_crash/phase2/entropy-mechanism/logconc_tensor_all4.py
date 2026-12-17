import numpy as np, math, itertools, json
from logconc_tensor_test import minquad, proj_simplex

def graph_adj(n,bits):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    G=np.zeros((n,n))
    for k,(i,j) in enumerate(pairs):
        if bits>>k&1: G[i,j]=G[j,i]=1
    return G

def build_W(G,s,n):
    W=np.eye(G.shape[0])+s*G
    out=W
    for _ in range(n-1): out=np.kron(out,W)
    return out

def m_vals(G,n,sg,nstarts=6,seed=0):
    rng=np.random.default_rng(seed); d=G.shape[0]**n
    starts=[np.ones(d)/d]+[rng.dirichlet(np.ones(d)) for _ in range(nstarts)]
    out=[]; prev=None
    for s in sg:
        W=build_W(G,s,n)
        cand=[starts[0]]+starts[1:3]+([prev] if prev is not None else [])
        best=None
        for p0 in cand:
            p,it=minquad(W,p0.copy(),iters=8000)
            v=float(p@(W@p))
            if best is None or v<best[0]: best=(v,p)
        out.append(best[0]); prev=best[1]
    return np.array(out)

sg=np.linspace(0.05,0.95,13)
bad=0; none=0
for bits in range(64):
    G=graph_adj(4,bits)
    vals=m_vals(G,2,sg,seed=bits)
    lv=np.log(vals); dv=np.diff(lv)/np.diff(sg); inc=np.diff(dv)
    if inc.max()>1e-6:
        bad+=1; print('BAD n2 4-vertex bits',bits,'maxinc',inc.max(),flush=True)
    if bits%16==0: print('done',bits,flush=True)
print('n2 4-vertex graphs: bad',bad,'of 64')

# random 5-vertex graphs n=2 (dim 25)
rng=np.random.default_rng(7)
bad5=0
for it in range(15):
    G=np.zeros((5,5))
    for i in range(5):
        for j in range(i+1,5):
            if rng.random()<0.5: G[i,j]=G[j,i]=1
    vals=m_vals(G,2,sg,seed=100+it)
    lv=np.log(vals); dv=np.diff(lv)/np.diff(sg); inc=np.diff(dv)
    if inc.max()>1e-6: bad5+=1; print('BAD 5v',it,inc.max(),flush=True)
print('n2 random 5-vertex: bad',bad5,'of 15')

