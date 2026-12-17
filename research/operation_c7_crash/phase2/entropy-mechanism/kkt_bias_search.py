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
def stats(p,s):
    Wp=applyW(p,s); m=float(p@Wp); supp=p>1e-12
    kkt=max(np.abs(Wp[supp]-m).max(),max(0.0,(m-Wp).max()))
    H=float(-(p[p>0]*np.log(p[p>0])).sum()); D=(H+math.log(m))/2
    F=np.fft.fftn(p.reshape(7,7)).ravel(); ab=np.abs(F); ab[0]=0
    return m,D,kkt,float(ab.max()),int(supp.sum())
rng=np.random.default_rng(42)
for s in [0.6,0.58,0.56,u1]:
    low=[]; allr=[]
    for tr in range(40):
        p0=rng.dirichlet(np.ones(49))
        p=minquad(p0,s)
        m,D,kkt,bias,ns=stats(p,s)
        if kkt<1e-7:
            allr.append((D,bias,m,ns)); 
            if D<0.1416 and bias<0.5: low.append((D,bias,m,ns))
    print('s %.4f npts %d  low(D<.1416,bias<.5) %d'%(s,len(allr),len(low)),flush=True)
    allr.sort()
    print('   min D',allr[:3],' min bias', sorted(allr,key=lambda x:x[1])[:3])
    if low: print('   LOW',low[:5])

