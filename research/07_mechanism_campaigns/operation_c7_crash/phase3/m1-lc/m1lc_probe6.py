import numpy as np, itertools, math
rng=np.random.default_rng(12345)

def kronpow(M,n):
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,M)
    return R

def pg(Wn, restarts=3, iters=800, seed=0):
    rng=np.random.default_rng(seed)
    N=Wn.shape[0]
    best=None
    starts=[np.ones(N)/N]
    for _ in range(restarts):
        starts.append(rng.dirichlet(np.ones(N)*2))
    for p in starts:
        p=p.copy()
        # projected gradient via simplex projection (Euclidean)
        lr=0.5/max(1.0,np.linalg.norm(Wn,2))
        for it in range(iters):
            g=2*Wn@p
            pnew=p-lr*g
            # project onto simplex
            u=np.sort(pnew)[::-1]
            css=np.cumsum(u)
            cond=u*np.arange(1,N+1)>css-1
            rho=np.nonzero(cond)[0][-1]
            th=(css[rho]-1)/(rho+1)
            pnew=np.maximum(pnew-th,0)
            pnew/=pnew.sum()
            if np.linalg.norm(pnew-p)<1e-14: p=pnew; break
            p=pnew
        val=float(p@Wn@p)
        if best is None or val<best[0]: best=(val,p.copy())
    return best

def edges_to_A(nv,edgelist):
    A=np.zeros((nv,nv))
    for (i,j) in edgelist:
        A[i,j]=1; A[j,i]=1
    return A

graphs={}
# C4
graphs['C4']=(4,[(0,1),(1,2),(2,3),(3,0)])
graphs['P4']=(4,[(0,1),(1,2),(2,3)])
graphs['K13']=(4,[(0,1),(0,2),(0,3)])
graphs['K4']=(4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)])
graphs['P5']=(5,[(0,1),(1,2),(2,3),(3,4)])
graphs['C5']=(5,[(0,1),(1,2),(2,3),(3,4),(4,0)])
graphs['K14']=(5,[(0,1),(0,2),(0,3),(0,4)])
graphs['C4+edge']=(5,[(0,1),(1,2),(2,3),(3,0),(0,4)])  # C4 with pendant
graphs['K23']=(5,[(0,2),(0,3),(0,4),(1,2),(1,3),(1,4)])

print('graph s m1 m2 m3 m1*m2 ratio m1^3 m1*m2/m1^3')
for name,(nv,el) in graphs.items():
    A=edges_to_A(nv,el)
    for s in [0.5,0.8]:
        W=np.eye(nv)+s*A
        W1=W
        W2=kronpow(W,2); W3=kronpow(W,3)
        m1=pg(W1,restarts=2,seed=1)[0]
        m2=pg(W2,restarts=2,seed=2)[0]
        m3=pg(W3,restarts=2,seed=3)[0]
        print('%s %.1f %.8f %.8f %.8f %.8f %.6f %.8f'%(name,s,m1,m2,m3,m1*m2,m3/(m1*m2),m1**3))