import numpy as np, math, time
u1=1/(2*math.cos(math.pi/7)); sv=0.60
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W=Wmat=None
def Wmat(s): return np.eye(7)+s*A
def tapply(vec,W,n=5):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz'); key='%.6f'%sv
p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float); p5=np.kron(np.kron(p1,p2),p2)
W=Wmat(sv); m5=float(p5@tapply(p5,W,5)); eta=1/(2*(1+2*sv)**5)
# null space of M at u1
Wu=Wmat(u1); M=Wu-(1/(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))))*np.ones((7,7))
ev,V=np.linalg.eigh(M); print('M eig u1:',np.round(ev,6)); N0=V[:,:3]
print('N0 columns: const?', np.round(N0[:,0],3))
rng=np.random.default_rng(7)
def sample_q(rng):
    # random direction in null(M) nonneg: q = 1/7 + r*(cos,sin) combos from last two null vectors
    w=rng.normal(size=2); w/=np.linalg.norm(w); d=N0[:,1:]@w
    scale=0.9* (1/7) / max(1e-9, -d.min()) if d.min()<0 else 9
    scale=min(scale, (1/7)/max(1e-9,d.max())) if d.max()>0 else scale
    t=rng.uniform(0,1)*scale
    q=1/7+t*d; q=np.maximum(q,0); q/=q.sum(); return q
# verify sampled q is u1 minimizer: q^T W q = 1/theta
th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print('check sample:'); qs=[sample_q(rng) for _ in range(5)]
print([float(q@Wu@q) for q in qs], 'theta^-1', 1/th)
# 1) u1-face product continuation at .60
for j in range(5):
    qs=[sample_q(rng) for _ in range(5)]
    pp=qs[0]
    for q in qs[1:]: pp=np.kron(pp,q)
    val0=float(pp@tapply(pp,W,5)); p=pp.copy()
    for it in range(20000): p=proj(p-eta*2*tapply(p,W,5))
    mf=float(p@tapply(p,W,5))
    print('faceproduct %d val_at_.60 %.8f  afterPG %.8f diff %.3e'%(j,val0,mf,mf-m5),flush=True)
# 2) basin hopping from .60 local maxima? use saved dir1/sparse500 polished points
for nm in ['dir1','sparse500']:
    x=np.load('sp5_locmin_%s.npy'%nm); S=np.load('sp5_locmin_%s_S.npy'%nm); q=np.zeros(7**5); q[S]=x; q/=q.sum()
    for sig in [0.1,0.3]:
        p=q*(1+sig*rng.normal(size=7**5)); p=np.maximum(p,0); p/=p.sum()
        for it in range(20000): p=proj(p-eta*2*tapply(p,W,5))
        mf=float(p@tapply(p,W,5))
        print('basinhop %s sig %.1f -> m %.8f diff %.3e supp %d'%(nm,sig,mf,mf-m5,(p>1e-12).sum()),flush=True)