import numpy as np, math, time, os, json
u1=1/(2*math.cos(math.pi/7)); S_LIST=[u1,0.56,0.58,0.60]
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
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
sv=0.60; key='%.6f'%sv; W=Wmat(sv)
p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float); p5=np.kron(np.kron(p1,p2),p2)
m5=float(p5@tapply(p5,W,5)); print('m5',m5,'m1m2sq',0.0)
rng=np.random.default_rng(42)
starts=[]
starts.append(('uniform',np.ones(7**5)/7**5))
for a in [1.0,0.2,0.05]:
    starts.append(('dir%.2f'%a,rng.dirichlet(np.ones(7**5)*a)))
for k in [500,3000]:
    q=np.zeros(7**5); idx=rng.choice(7**5,k,replace=False); q[idx]=1.0/k; starts.append(('sparse%d'%k,q))
for sig in [0.05,0.2]:
    q=p5*(1+sig*rng.normal(size=7**5)); q=np.maximum(q,0); q/=q.sum(); starts.append(('pert%.2f'%sig,q))
eta=1/(2*(1+2*sv)**5)
for nm,p in starts:
    t0=time.time(); vals=[]
    for it in range(1,20001):
        p=proj(p-eta*2*tapply(p,W,5))
        if it in (500,2000,5000,10000,20000):
            vals.append((it,float(p@tapply(p,W,5))))
    print('%-10s time %.1fs vals'%(nm,time.time()-t0), [('%.0e'%v) for _,v in vals], 'best diff %.3e'%(min(v for _,v in vals)-m5))