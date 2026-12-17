import numpy as np, math
u1=1/(2*math.cos(math.pi/7)); sstar=0.5635461759667169
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
mxr=0; mne=1e9
for s in np.linspace(u1+1e-6,0.6,400):
    S=S56 if s<sstar else S58
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=W[np.ix_(S,S)]; ones=np.ones(len(S))
    uu=np.linalg.solve(WS,ones); m=1/uu.sum(); p=np.zeros(49); p[S]=m*uu
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E
    h=(W*a).dot(p)/m; u=h-E
    varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    rr=Var-2*varh-2*Kuu; rho=Kuu/varh
    mxr=max(mxr,rho); mne=min(mne,E-rr)
print('n2 dense grid: max rho %.5f   min E-Var(r) %.5f'%(mxr,mne))

# n=3 u1 random KKT: check (I),(II)
rng=np.random.default_rng(5)
N=343
dg=np.array(np.unravel_index(np.arange(N),(7,7,7))).T
a3=np.zeros((N,N),dtype=np.int8)
for i in range(N):
    d=np.abs(dg-dg[i]); d=np.minimum(d,7-d); a3[i]=np.sum(d==1,axis=1)
def apply3(p,s):
    q=p.reshape(7,7,7); W=np.eye(7)+s*A
    for ax in range(3):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def proj(v):
    uu=np.sort(v)[::-1]; css=np.cumsum(uu); rho=np.nonzero(uu*np.arange(1,len(uu)+1)>css-1)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def fista(s,p0,iters=1000):
    lam=(1+2*s)**3; eta=1/(2*lam); p=p0.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        gy=apply3(y,s); pn=proj(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p
cnt=0; mxrho3=0; mne3=1e9
for t in range(20):
    p0=rng.dirichlet(np.ones(343)*(0.3 if t%2 else 1.0))
    p=fista(u1,p0); Wp=apply3(p,u1); m=float(p@Wp); supp=p>1e-11
    kkt=max(np.abs(Wp[supp]-m).max(), max(0.0,(m-Wp).max()))
    if kkt<1e-8:
        cnt+=1
        Q=(p[:,None]*p[None,:]*0)
        # need W3 dense; build once outside loop? build now
        W3=np.kron(np.kron(np.eye(7)+u1*A,np.eye(7)+u1*A),np.eye(7)+u1*A)
        Q=(p[:,None]*p[None,:]*W3)/m
        E=float((Q*a3).sum()); E2=float((Q*a3*a3).sum()); Var=E2-E*E
        h=(W3*a3)@p/m; u=h-E; varh=float(p@(u*u)); Kuu=float((p*u)@(W3@(p*u)))/m
        rr=Var-2*varh-2*Kuu
        mxrho3=max(mxrho3,Kuu/varh); mne3=min(mne3,E-rr)
print('n3 u1 KKT count',cnt,'max rho %.5f min E-Var(r) %.5f'%(mxrho3,mne3))
