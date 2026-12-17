import numpy as np, math
rng=np.random.default_rng(11)
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)

def qstats(W,p):
    m=float(p@W@p); Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum())
    h=(W*a).dot(p)/m
    cond=E2-float(np.sum(p*h*h))
    varh=float(np.sum(p*(h-E)**2))
    return E,cond,varh,E2

print('--- arbitrary p, n=2, s=.58: E[Var(a|X)] vs E ---')
bad=0
for t in range(500):
    p=rng.dirichlet(np.ones(49)*(0.3 if t%2 else 1.0))
    W=np.kron(np.eye(7)+.58*A,np.eye(7)+.58*A)
    E,cond,varh,E2=qstats(W,p)
    if cond>E: bad+=1
print('random dirichlet: cond>E count',bad,'/500')
bad=0
for t in range(500):
    p=np.zeros(49); idx=rng.choice(49,size=rng.integers(2,10),replace=False); p[idx]=rng.random(len(idx)); p/=p.sum()
    W=np.kron(np.eye(7)+.58*A,np.eye(7)+.58*A)
    E,cond,varh,E2=qstats(W,p)
    if cond>E: bad+=1
print('sparse random: cond>E count',bad,'/500')

# KKT points from probe21 procedure
def proj(v):
    uu=np.sort(v)[::-1]; css=np.cumsum(uu); rho=np.nonzero(uu*np.arange(1,len(uu)+1)>css-1)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def fista(W,p0,iters=3000):
    lam=np.linalg.eigvalsh(W)[-1]; eta=1/(2*lam)
    p=p0.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        gy=W@y; pn=proj(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-15: p=pn; break
        p=pn; y=yn; t=tn
    return p
for s in [u1,0.58,0.60]:
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A)
    rows=[]
    for t in range(40):
        p0=rng.dirichlet(np.ones(49)*(0.3 if t%2 else 1.0))
        p=fista(W,p0); Wp=W@p; m=float(p@Wp); supp=p>1e-11
        kkt=max(np.abs(Wp[supp]-m).max(), max(0.0,(m-Wp).max()))
        if kkt<1e-8:
            E,cond,varh,E2=qstats(W,p); rows.append((E,cond,varh,E-cond,2*varh-(E2-E*E-E)))
    r=np.array(rows)
    print('s=%.4f #KKT=%d  min(E-cond)=%.5f  min cond/E=%.4f  min Theta=%.5f'%(s,len(r),r[:,3].min(),(r[:,1]/r[:,0]).min(),r[:,4].min()))
