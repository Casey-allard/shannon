import numpy as np, math
rng=np.random.default_rng(9)
def proj_simplex(v):
    v=np.asarray(v,float); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def minquad(W,p,iters=3000):
    L=2*np.linalg.eigvalsh(W)[-1]; eta=1.0/L; p=p.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        pn=proj_simplex(y-eta*(2*W@y)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-15: p=pn; break
        p=pn; y=yn; t=tn
    return p
edges=[(i,j) for i in range(4) for j in range(i+1,4)]
bad=0; tot=0; ex=[]
ss=np.linspace(0.0,1.0,11)
for mask in range(1,1<<6):
    A=np.zeros((4,4))
    for e,(i,j) in enumerate(edges):
        if mask>>e & 1: A[i,j]=A[j,i]=1
    ms=[]
    for s in ss:
        W=np.kron(np.eye(4)+s*A,np.eye(4)+s*A); best=1e9
        for t in range(5):
            p=np.ones(16)/16 if t==0 else proj_simplex(rng.normal(size=16))
            p=minquad(W,p); best=min(best,float(p@W@p))
        ms.append(best)
    lm=np.log(np.array(ms)); sl=np.diff(lm)/np.diff(ss); d=np.diff(sl)
    tot+=1
    if d.max()>1e-8: bad+=1; ex.append((mask,float(d.max())))
print('logconcave on [0,1]: total',tot,'bad',bad,ex[:10])