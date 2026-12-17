import numpy as np, math
rng=np.random.default_rng(3)
def proj_simplex(v):
    v=np.asarray(v,float); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def minquad(W,p,iters=30000):
    L=2*np.linalg.eigvalsh(W)[-1]; eta=1.0/L; p=p.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        pn=proj_simplex(y-eta*(2*W@y)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-15: p=pn; break
        p=pn; y=yn; t=tn
    return p
A=np.array([[0,0,0,0],[0,0,1,1],[0,1,0,1],[0,1,1,0]],float)
ss=np.linspace(0.0,1.0,11); ms=[]
for s in ss:
    W=np.kron(np.eye(4)+s*A, np.eye(4)+s*A); best=1e9
    for t in range(15):
        p=proj_simplex(rng.normal(size=16)) if t>0 else np.ones(16)/16
        p=minquad(W,p); m=float(p@W@p)
        if m<best: best=m
    ms.append(best); print('%.3f %.10f'%(s,best))
ms=np.array(ms); sl=np.diff(ms)/np.diff(ss); print('slopes',np.round(sl,8)); print('diffs',np.round(np.diff(sl),8))