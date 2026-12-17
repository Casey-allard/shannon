import numpy as np, math
from scipy.sparse.linalg import eigsh, LinearOperator
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')

def tensor_apply(vec, W, n):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()

for n,s in [(2,0.6),(3,0.6),(4,0.6),(4,u1)]:
    p=z['p%d_%.6f'%(n,s)].copy()
    S=np.where(p>1e-12)[0]; k=len(S)
    W=np.eye(7)+s*A
    # dense restricted
    Wfull=None
    if n<=4:
        Wf=W
        for _ in range(n-1): Wf=np.kron(Wf,W)
        WS=Wf[np.ix_(S,S)]
        # tangent projector: subtract mean
        P=np.eye(k)-np.ones((k,k))/k
        H=P@WS@P
        ev=np.linalg.eigvalsh(H)
        print('n',n,'s',round(s,4),'k',k,'eig min/max',ev[0],ev[-1],'neg count',(ev<-1e-10).sum())
    if n==6:
        p2=z['p2_%.6f'%s].reshape(7,7); p6=np.kron(np.kron(p2,p2).ravel(),p2).ravel()
        S6=np.where(p6>1e-12)[0]; k6=len(S6); print('n6 k',k6)
        def mv(v):
            x=np.zeros(7**6); x[S6]=v; y=tensor_apply(x,W,6)[S6]
            return y
        L=LinearOperator((k6,k6),matvec=mv,dtype=float)
        # restrict to sum-zero subspace: rather compute largest and compare: we want min of W on sum-zero.
        # use eigsh for smallest algebraic on full space; then project out mean.
        evs,vecs=eigsh(L,k=3,which='SA',maxiter=200,tol=1e-8)
        print('n6 smallest eigs (full support space):',evs)
        # check Rayleigh on random zero-sum directions
        rng=np.random.default_rng(0); mmin=1e9
        for t in range(5):
            d=rng.normal(size=k6); d-=d.mean(); d/=np.linalg.norm(d)
            mmin=min(mmin,float(d@mv(d)))
        print('n6 random zero-sum Rayleigh min',mmin)

