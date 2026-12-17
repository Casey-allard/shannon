import numpy as np, math, time
u1=1/(2*math.cos(math.pi/7)); sv=0.60
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W=np.eye(7)+sv*A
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
m5=float(p5@tapply(p5,W,5))
eta=1/(2*(1+2*sv)**5)
rng=np.random.default_rng(42); p0=rng.dirichlet(np.ones(7**5)*1.0)
def run_pg(p0, iters):
    p=p0.copy()
    for it in range(1,iters+1): p=proj(p-eta*2*tapply(p,W,5))
    return p
# 1) baseline 20k
t0=time.time(); p=run_pg(p0,20000); print('PG20k  m %.10f  t %.1fs'%(p@tapply(p,W,5),time.time()-t0),flush=True)
# 2) FISTA restart
def fista(p0, iters):
    p=p0.copy(); y=p.copy(); t=1.0
    for it in range(1,iters+1):
        gy=tapply(y,W,5); pn=proj(y-eta*2*gy)
        tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        # restart criterion: gradient alignment
        if float((y-pn)@(pn-p))>0:
            yn=pn.copy(); tn=1.0
        p=pn; y=yn; t=tn
    return p
for iters in [2000,5000,10000,20000]:
    t0=time.time(); p=fista(p0,iters); print('FISTA %d m %.10f t %.1fs'%(iters,p@tapply(p,W,5),time.time()-t0),flush=True)
# 3) BB projected gradient (alternating BB1/BB2 with monotone safeguard via projection)
def bbpg(p0, iters):
    p=p0.copy(); g=2*tapply(p,W,5); alpha=eta
    hist=[p.copy()]; best=1e9
    for it in range(1,iters+1):
        pn=proj(p-alpha*g)
        gn=2*tapply(pn,W,5)
        s=pn-p; yv=gn-g
        sy=float(s@yv)
        if sy>0:
            if it%2==0: alpha=float(s@s)/sy
            else: alpha=float(sy)/float(yv@yv)
            alpha=max(1e-12,min(alpha,1e6*eta))
        else: alpha=eta
        p=pn; g=gn
        if it%1000==0: hist.append(p.copy())
    return p
t0=time.time(); p=bbpg(p0,20000); print('BBPG20k m %.10f t %.1fs'%(p@tapply(p,W,5),time.time()-t0),flush=True)
print('target-ish 0.0027158973')