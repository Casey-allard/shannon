import numpy as np, math, time, os
u1=1/(2*math.cos(math.pi/7))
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
s=0.6; W=Wmat(s); rng=np.random.default_rng(0); p=rng.dirichlet(np.ones(7**5))
t0=time.time()
for _ in range(100): y=tapply(p,W,5)
print('matvec ms',(time.time()-t0)/100*1000)
t0=time.time();
for _ in range(100): p=proj(p)
print('proj ms',(time.time()-t0)/100*1000)
# pg iterations timing
p=rng.dirichlet(np.ones(7**5)); eta=1/(2*(1+2*s)**5); t0=time.time()
for it in range(200):
    p=proj(p-eta*2*tapply(p,W,5))
print('200 PG iters %.2fs'%(time.time()-t0), 'm=%.6f'%(p@tapply(p,W,5)))