import numpy as np, math, time
u1=1/(2*math.cos(math.pi/7))
z=np.load('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz')

def applyW(p,s,n):
    q=p.reshape((7,)*n)
    for ax in range(n):
        q=q+s*(np.roll(q,1,axis=ax)+np.roll(q,-1,axis=ax))
    return q.ravel()

def proj(v):
    uu=np.sort(v)[::-1]; css=np.cumsum(uu); rho=np.nonzero(uu*np.arange(1,len(uu)+1)>css-1)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)

def fista(p0,s,n,iters=150):
    lam=(1+2*s)**n; eta=1/(2*lam)
    p=p0.copy(); y=p.copy(); t=1.0
    best=float(p@applyW(p,s,n))
    for it in range(iters):
        gy=applyW(y,s,n); pn=proj(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
        if it%25==0:
            v=float(p@applyW(p,s,n)); best=min(best,v)
    return p,best

rng=np.random.default_rng(7)
for s in [u1,0.60]:
    p1=z['p1_%.6f'%s].copy(); p2=z['p2_%.6f'%s].copy()
    prod=np.kron(np.kron(np.kron(p1,p2),p2),p2).ravel(); mprod=float(prod@applyW(prod,s,7))
    for t in range(2):
        p0=rng.dirichlet(np.ones(7**7)*(0.5 if t==0 else 1.0))
        t0=time.time(); p,best=fista(p0,s,7,iters=120)
        print('s=%.4f random%d: best=%.12f diff=%.3e time=%.1fs'%(s,t,best,best-mprod,time.time()-t0),flush=True)
