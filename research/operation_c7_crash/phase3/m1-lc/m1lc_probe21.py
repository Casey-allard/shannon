import numpy as np, math
rng=np.random.default_rng(3)
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    for j in range(49):
        d=np.abs(digits[i]-digits[j]); d=np.minimum(d,7-d); a[i,j]=np.sum(d==1)

def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>css-1)[0][-1]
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

def stats(W,p):
    m=float(p@W@p); Wp=W@p; supp=p>1e-11
    kkt=max(np.abs(Wp[supp]-m).max(), max(0.0,(m-Wp).max()))
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(W*a).dot(p)/m; u=h-E
    varh=float(np.sum(p*u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    return m,kkt,VE,varh,Kuu

for s in [u1,0.58,0.60]:
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A)
    out=[]
    for t in range(40):
        p0=rng.dirichlet(np.ones(49)*(0.3 if t%2 else 1.0))
        p=fista(W,p0)
        m,kkt,VE,varh,Kuu=stats(W,p)
        if kkt<1e-8 and p.min()>=0:
            out.append((m,VE,2*varh-VE,2*varh*varh/Kuu-VE))
    out=np.array(out)
    print('s=%.4f  #KKT %d ; min 2varh-VE %.4f ; min CS %.4f ; any fail %s'%(s,len(out),out[:,2].min(),out[:,3].min(), (out[:,2]<0).any() or (out[:,3]<0).any()))
    print('  values:',np.round(out[:20],4))
