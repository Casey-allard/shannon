import numpy as np, math, time
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
z=np.load('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz')
print('keys', [k for k in z.keys()][:20])

def applyW(p,s,n):
    q=p.reshape((7,)*n); W=np.eye(7)+s*A
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()

def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>css-1)[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)

def fista(p0,s,n,iters=1500):
    p=p0.copy(); y=p.copy(); t=1.0
    eta=1.0/(2*(1+2*s)**n)
    best=float(p@applyW(p,s,n)); bestp=p.copy()
    for it in range(iters):
        gy=applyW(y,s,n); pn=proj_simplex(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-15:
            p=pn; break
        p=pn; y=yn; t=tn
        if it%20==0:
            v=float(p@applyW(p,s,n))
            if v<best: best=v; bestp=p.copy()
    return p,best

for n in [3,4]:
    for s in [u1,0.56,0.58,0.60]:
        p1=z['p1_%.6f'%s].copy(); p2=z['p2_%.6f'%s].copy()
        # construct product: if n odd use p1 first then p2
        if n%2==0: prod=np.kron(p2,p2).ravel()
        else: prod=np.kron(p1,p2).ravel()
        # for n also need n=3 etc
        if n==3: prod=np.kron(p1,p2).ravel()
        if n==4: prod=np.kron(np.kron(p2,p2).ravel(),np.kron(p2,p2).ravel()).ravel() if False else np.kron(np.kron(p2,p2).ravel(),np.kron(p2,p2).ravel()).ravel()
        mprod=float(prod@applyW(prod,s,n))
        rng=np.random.default_rng(777+n*100+int(s*1000))
        starts=[prod, np.ones(7**n)/7**n]
        for _ in range(12):
            # random dirichlet alpha varying
            if rng.random()<0.5:
                starts.append(rng.dirichlet(np.ones(7**n)*0.5))
            else:
                q=rng.dirichlet(np.ones(7**n)*1.0); starts.append(q)
        for _ in range(6):
            v=np.zeros(7**n); idx=rng.choice(7**n, size=min(20,7**n), replace=False); v[idx]=1; starts.append(v/ v.sum())
        best=1e9; beststart=-1
        t0=time.time()
        for si,ps in enumerate(starts):
            p,b=fista(ps,s,n,iters=800 if n==4 else 1200)
            v=float(p@applyW(p,s,n))
            if v<best: best=v; beststart=si
        print('n=%d s=%.4f mprod=%.10f best_found=%.10f diff=%.3e start=%d time=%.1fs'%(n,s,mprod,best,best-mprod,beststart,time.time()-t0),flush=True)
