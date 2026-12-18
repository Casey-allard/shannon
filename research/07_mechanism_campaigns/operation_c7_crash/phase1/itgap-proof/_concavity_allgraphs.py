import numpy as np, math
rng=np.random.default_rng(7)
def proj_simplex(v):
    v=np.asarray(v,float); u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def minquad(W,p,iters=4000):
    L=2*np.linalg.eigvalsh(W)[-1]; eta=1.0/L; p=p.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        pn=proj_simplex(y-eta*(2*W@y)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-15: p=pn; break
        p=pn; y=yn; t=tn
    return p
def robust_m2(A,ss):
    n=len(A); N=n*n; ms=[]
    for s in ss:
        W=np.kron(np.eye(n)+s*A, np.eye(n)+s*A)
        best=1e9
        for t in range(6):
            if t==0: p=np.ones(N)/N
            else: p=proj_simplex(rng.normal(size=N))
            p=minquad(W,p); m=float(p@W@p)
            if m<best: best=m
        ms.append(best)
    return np.array(ms)
edges=[(i,j) for i in range(4) for j in range(i+1,4)]
bad=0; tot=0; ex=[]
for mask in range(1,1<<6):
    A=np.zeros((4,4))
    for e,(i,j) in enumerate(edges):
        if mask>>e & 1: A[i,j]=A[j,i]=1
    ev=np.linalg.eigvalsh(A); s0=1.0/max(1e-9,-ev[0]) if ev[0]<0 else 0.0
    if s0>=1: continue
    ss=np.linspace(s0,1.0,11); ms=robust_m2(A,ss)
    sl=np.diff(ms)/np.diff(ss); viol=float(np.diff(sl).max()); tot+=1
    if viol>1e-7:
        bad+=1; ex.append((mask,round(viol,6),str(A.astype(int).tolist())))
        if bad<=8: print('NONCONCAVE',mask,round(viol,6),A.astype(int).tolist(),flush=True)
print('total',tot,'bad',bad,'examples',ex[:20])