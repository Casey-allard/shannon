import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
def tensor_apply(vec, W, n):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
for s in [0.6, u1]:
    p2=z['p2_%.6f'%s].reshape(7,7); p6=np.kron(np.kron(p2,p2).ravel(),p2).ravel()
    S6=np.where(p6>1e-12)[0]; k6=len(S6); W=np.eye(7)+s*A
    def mv(v):
        x=np.zeros(7**6); x[S6]=v; return tensor_apply(x,W,6)[S6]
    rng=np.random.default_rng(0); mmin=1e9; mmax=-1e9
    for t in range(8):
        d=rng.normal(size=k6); d-=d.mean(); d/=np.linalg.norm(d)
        v=float(d@mv(d)); mmin=min(mmin,v); mmax=max(mmax,v)
    # also check directions supported on a small subset / blocks
    print('n6 s',s,'k',k6,'random zero-sum Rayleigh min/max',mmin,mmax,flush=True)
    # block-constant direction: change mass between the 3 blocks
    for t in range(3):
        d=np.zeros(k6)
        q=p6[S6].reshape(20,20,20)
        # use block along axis t
        pass

