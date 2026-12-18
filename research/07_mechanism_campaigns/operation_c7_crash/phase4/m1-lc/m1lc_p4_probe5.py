import numpy as np, math
rng=np.random.default_rng(5)
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
N=343
digs=np.array(np.unravel_index(np.arange(N),(7,7,7))).T
a=np.zeros((N,N),dtype=np.int8)
for i in range(N):
    d=np.abs(digs-digs[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)

def proj(v):
    uu=np.sort(v)[::-1]; css=np.cumsum(uu); rho=np.nonzero(uu*np.arange(1,len(uu)+1)>css-1)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)

def tensor_apply(p,s):
    q=p.reshape(7,7,7); W=np.eye(7)+s*A
    for ax in range(3):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()

def fista(s,p0,iters=1000):
    # estimate lam max: (1+2s)^3
    lam=(1+2*s)**3; eta=1/(2*lam)
    p=p0.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        gy=tensor_apply(y,s); pn=proj(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p

for s in [u1,0.56,0.58,0.60]:
    rows=[]; nk=0
    for t in range(20):
        p0=rng.dirichlet(np.ones(N)*(0.3 if t%2 else 1.0))
        p=fista(s,p0); Wp=tensor_apply(p,s); m=float(p@Wp); supp=p>1e-11
        kkt=max(np.abs(Wp[supp]-m).max(), max(0.0,(m-Wp).max()))
        if kkt<1e-8:
            nk+=1
            # stats
            Q=(p[:,None]*p[None,:]*0)  # avoid; compute E via tensor
            # h = (1/m) sum_i operator... easier dense: W^tensor3 matrix too big (343^2=117k okay!)
            # build W3 dense via kron
            W3=np.kron(np.kron(np.eye(7)+s*A,np.eye(7)+s*A),np.eye(7)+s*A)
            Q=(p[:,None]*p[None,:]*W3)/m
            E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
            h=(W3*a)@p/m; varh=float(p@((h-E)**2)); cond=E2-float(p@(h*h))
            rows.append((E,cond,varh,VE,2*varh-VE,E-cond))
    r=np.array(rows) if rows else np.zeros((0,6))
    if len(r): print('s=%.4f #KKT %d  min E-cond %.5f  min Theta %.5f  min cond/E %.4f'%(s,nk,r[:,5].min(),r[:,4].min(),(r[:,1]/r[:,0]).min()))
    else: print('s=%.4f no KKT'%s)