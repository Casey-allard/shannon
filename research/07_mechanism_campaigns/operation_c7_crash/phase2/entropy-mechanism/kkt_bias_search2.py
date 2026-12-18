import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def applyW(p,s):
    q=p.reshape(7,7); W=np.eye(7)+s*A; return (W@q@W.T).ravel()
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def minquad(p,s,iters=30000):
    eta=1.0/(2*(1+2*s)**2); y=p.copy(); t=1.0; p=p.copy()
    for it in range(iters):
        gy=applyW(y,s); pn=proj_simplex(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p); p=pn; y=yn; t=tn
        if np.abs(pn-y).max()<1e-14: break
    return p
def kkt_by_support(p,s):
    S=np.where(p>1e-9)[0]
    if len(S)==0: return None
    W=np.eye(7)+s*A; W2=np.kron(W,W); WS=W2[np.ix_(S,S)]
    try: u=np.linalg.solve(WS,np.ones(len(S)))
    except np.linalg.LinAlgError: return None
    if u.sum()<=0: return None
    m=1.0/u.sum(); q=np.zeros(49); q[S]=m*u
    if q[S].min()< -1e-12: return None
    Wq=W2@q
    if Wq.min() < m-1e-9: return None
    H=float(-(q[q>0]*np.log(q[q>0])).sum()); D=(H+math.log(m))/2
    F=np.fft.fftn(q.reshape(7,7)).ravel(); ab=np.abs(F); ab[0]=0
    return m,D,float(ab.max()),len(S),float(Wq.min()-m)
rng=np.random.default_rng(42)
for s in [0.6,0.58,0.56,u1]:
    got=[]; raw=[]
    for tr in range(25):
        p0=rng.dirichlet(np.ones(49)); p=minquad(p0,s)
        Wp=applyW(p,s); m=float(p@Wp); m2=float(p@applyW(p,s))
        kkt=max(np.abs(Wp[p>1e-12]-m).max(),max(0.0,(m-Wp).max()))
        raw.append((kkt,m))
        kk=kkt_by_support(p,s)
        if kk is not None: got.append(kk)
    print('s',s,'raw kkt median',np.median([x[0] for x in raw]),'max',max(x[0] for x in raw),'support-kkt found',len(got),flush=True)
    got.sort()
    for g in got[:6]: print('   D %.5f bias %.4f m %.6f supp %d dualgap %.2e'%g,flush=True)
    low=[g for g in got if g[1]<0.1416 and g[2]<0.5]
    print('   LOW',low[:5],flush=True)

