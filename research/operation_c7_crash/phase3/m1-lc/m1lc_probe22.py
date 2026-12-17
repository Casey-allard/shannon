import numpy as np, itertools, math, time
rng=np.random.default_rng(2026)

def make_A(nv,mask):
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    A=np.zeros((nv,nv))
    for k,(i,j) in enumerate(pairs):
        if mask>>k & 1: A[i,j]=A[j,i]=1
    return A

def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>css-1)[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)

def fista_solve(Wn,p0,iters=500):
    lam=np.linalg.eigvalsh(Wn)[-1]; eta=1.0/(2*lam+1e-30)
    N=Wn.shape[0]; p=p0.copy(); y=p.copy(); t=1.0
    for it in range(iters):
        gy=Wn@y; pn=proj(y-eta*2*gy); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-14: p=pn; break
        p=pn; y=yn; t=tn
    return p,float(p@Wn@p)

def kronpow(W,n):
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,W)
    return R

def m1_exact(W):
    # enumerate supports for nv<=4: 2^nv
    nv=W.shape[0]; best=1e9
    for mask in range(1,1<<nv):
        S=[i for i in range(nv) if mask>>i&1]
        WS=W[np.ix_(S,S)]
        try: u=np.linalg.solve(WS,np.ones(len(S)))
        except: continue
        if u.sum()<=0: continue
        m=1/u.sum(); p=m*u
        if p.min()<-1e-12: continue
        if (W[:,S]@p).min()<m-1e-9: continue
        best=min(best,m)
    return best

# (a) exhaustive 4-vertex: m2<m1^2?
pairs4=[(i,j) for i in range(4) for j in range(i+1,4)]
def canon4(mask):
    bs=None
    for perm in itertools.permutations(range(4)):
        m=0
        for k,(i,j) in enumerate(pairs4):
            a,b=perm[i],perm[j]
            if a>b:a,b=b,a
            idx=pairs4.index((a,b))
            if mask>>k&1: m|=1<<idx
        if bs is None or m<bs: bs=m
    return bs
reps={}
for mask in range(64): reps.setdefault(canon4(mask),mask)
sgrid=np.linspace(0.15,0.95,9)
print('=== 4-vertex: how often m2<m1^2 ===')
cnt=0
for mask in reps.values():
    A=make_A(4,mask); ratios=[]
    for s in sgrid:
        W=np.eye(4)+s*A; W2=np.kron(W,W)
        m1=m1_exact(W)
        # use exhaustive m2 from prior script? recompute local fista multistart instead? do exact by enumerate all 16 supports via small loop (65536)
        # use local fista from many starts for speed; but earlier exhaustive gave exact. Here just for ratio.
        best=1e9
        for _ in range(4):
            p0=rng.dirichlet(np.ones(16))
            p,v=fista_solve(W2,p0,500); best=min(best,v)
        ratios.append(best/(m1*m1))
    ratios=np.array(ratios)
    if ratios.min()<1-1e-7:
        cnt+=1; print('  mask',mask,'min ratio',ratios.min(),'at',sgrid[ratios.argmin()])
print('graphs with m2<m1^2:',cnt,'of',len(reps))

# (b) random 6-vertex n=2 LC
print('=== random 6-vertex n=2 LC scan ===')
t0=time.time(); viol=0
for gi in range(30):
    # random gnp graph
    A=np.zeros((6,6))
    for i in range(6):
        for j in range(i+1,6):
            if rng.random()<0.5: A[i,j]=A[j,i]=1
    logs=[]; prev=None
    for s in sgrid:
        W=np.eye(6)+s*A; W2=np.kron(W,W); N=36
        starts=[np.ones(N)/N]
        if prev is not None: starts.append(prev)
        for _ in range(3): starts.append(rng.dirichlet(np.ones(N)*0.7))
        best=1e9; bp=None
        for p0 in starts:
            p,v=fista_solve(W2,p0,500)
            if v<best: best=v; bp=p
        logs.append(math.log(best)); prev=bp
    logs=np.array(logs); sec=np.diff(logs,2)
    if sec.max()>1e-7:
        viol+=1; print('VIOL graph',gi,'secmax',sec.max(),'at',sgrid[int(np.argmax(sec))+1])
print('viol',viol,'time',time.time()-t0)
