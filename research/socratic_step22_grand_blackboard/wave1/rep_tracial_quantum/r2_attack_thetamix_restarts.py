
import numpy as np, math, time

def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u)
    idx=np.nonzero(u*np.arange(1,len(v)+1)>(css-1))[0][-1]
    t=(css[idx]-1)/(idx+1); return np.maximum(v-t,0)

def pgd(M, v, step, iters=4000, tol=1e-24):
    for it in range(iters):
        nv=proj_simplex(v-step*(M@v))
        if (nv-v)@(nv-v)<tol: v=nv; break
        v=nv
    return float(v@M@v), v

def make(d,k):
    u1=1/(2*math.cos(math.pi/7))
    L=np.eye(7); A=np.zeros((7,7))
    for i in range(7): A[i,(i-1)%7]=1; A[i,(i+1)%7]=1
    L=L+u1*A; Q=np.eye(7)+A
    M=np.array([[1.0]])
    # tensor in order: first d-k coords L, last k coords Q
    for i in range(d):
        M=np.kron(M, L if i<d-k else Q)
    return M

rng=np.random.default_rng(0)
for (d,k,target) in [(3,2,3.217794),(3,1,3.262473),(4,2,3.251156)]:
    t0=time.time(); M=make(d,k); N=7**d
    lam=np.linalg.eigvalsh(M).max(); step=0.9/(2*lam)
    best=(1e9,None); vals=[]
    # start uniform + 13 random
    for s in range(14):
        v=np.ones(N)/N if s==0 else rng.dirichlet(np.ones(N))
        f,vv=pgd(M,v,step,3000)
        vals.append(f)
        if f<best[0]: best=(f,vv)
    root=(1/best[0])**(1/d)
    print('d,k',d,k,'our best root',root,'(their',target,')','Psi',1/best[0],'time',round(time.time()-t0,1), flush=True)
    print('  energies first few',np.sort(vals)[:5], 'uniform E',1/N + 0)
