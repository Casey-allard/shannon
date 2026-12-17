import numpy as np, itertools, math, time

def canon(nv, mask):
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    best=None
    for perm in itertools.permutations(range(nv)):
        m=0
        for k,(i,j) in enumerate(pairs):
            a,b=perm[i],perm[j]
            if a>b: a,b=b,a
            if mask>>k & 1: m|=1<<pairs.index((a,b))
        if best is None or m<best: best=m
    return best

def all_graphs(nv):
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    reps={}
    for mask in range(1<<len(pairs)):
        c=canon(nv,mask); reps.setdefault(c,mask)
    return list(reps.values())

def make_A(nv,mask):
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    A=np.zeros((nv,nv))
    for k,(i,j) in enumerate(pairs):
        if mask>>k & 1: A[i,j]=A[j,i]=1
    return A

def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>css-1)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)

def fista_solve(Wn, p0, iters=800):
    lam=np.linalg.eigvalsh(Wn)[-1]
    eta=1.0/(2*lam+1e-30)
    N=Wn.shape[0]; p=p0.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        gy=Wn@y; pn=proj(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p, float(p@Wn@p)

def kronpow(W,n):
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,W)
    return R

def scan_graph(nv,mask,n,sgrid,rng,nev=4):
    A=make_A(nv,mask)
    logs=[]; prev=None
    for s in sgrid:
        W=np.eye(nv)+s*A; Wn=kronpow(W,n); N=Wn.shape[0]
        starts=[]
        if prev is not None: starts.append(prev)
        starts.append(np.ones(N)/N)
        for _ in range(nev):
            starts.append(rng.dirichlet(np.ones(N)*0.7))
        best=1e9; bp=None
        for p0 in starts:
            p,v=fista_solve(Wn,p0,iters=600 if N<=64 else 400)
            if v<best: best=v; bp=p
        logs.append(math.log(best)); prev=bp
    logs=np.array(logs); sec=np.diff(logs,2)
    return sec.max(), sgrid[int(np.argmax(sec))+1] if sec.max()>0 else None, logs

sgrid=np.linspace(0.15,0.95,9)
rng=np.random.default_rng(42)

print('=== nv=4, n=3 (64 states) ===')
gr4=all_graphs(4); t0=time.time(); viol=0
for mask in gr4:
    mx,at,logs=scan_graph(4,mask,3,sgrid,rng,nev=3)
    if mx>1e-7:
        viol+=1; print('VIOL nv4 mask',mask,'secmax',mx,'at',at,'logs',logs)
print('done',time.time()-t0,'viol',viol)

print('=== nv=5, n=2 (25 states) ===')
gr5=all_graphs(5); print('num classes',len(gr5)); t0=time.time(); viol=0
for gi,mask in enumerate(gr5):
    mx,at,logs=scan_graph(5,mask,2,sgrid,rng,nev=4)
    if mx>1e-7:
        viol+=1; print('VIOL nv5 mask',mask,'secmax',mx,'at',at,'logs',logs)
print('done',time.time()-t0,'viol',viol)
