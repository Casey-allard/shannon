import numpy as np, math, time, os
u1=1/(2*math.cos(math.pi/7)); sv=0.60
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(s): return np.eye(7)+s*A
def tapply(vec,W,n=5):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz'); key='%.6f'%sv; W=Wmat(sv)
p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float); p5=np.kron(np.kron(p1,p2),p2)
m5=float(p5@tapply(p5,W,5)); eta=1/(2*(1+2*sv)**5)
rng=np.random.default_rng(42)
starts={}
starts['dir1.00']=rng.dirichlet(np.ones(7**5)*1.0)
q=np.zeros(7**5); idx=rng.choice(7**5,500,replace=False); q[idx]=1.0/500; starts['sparse500']=q
for nm,p in starts.items():
    t0=time.time()
    for it in range(1,100001):
        p=proj(p-eta*2*tapply(p,W,5))
        if it in (20000,40000,60000,80000,100000):
            m=float(p@tapply(p,W,5)); S=p>1e-12; Wp=tapply(p,W,5)
            print('%s it %d m %.10f diff %.3e supp %d kkt_on %.2e'%(nm,it,m,m-m5,S.sum(),np.abs(Wp[S]-m).max()),flush=True)
    print('time',time.time()-t0)
    print('top10 p',np.sort(p)[-10:]); print('min positive',p[p>1e-12].min(),'sum',p.sum())