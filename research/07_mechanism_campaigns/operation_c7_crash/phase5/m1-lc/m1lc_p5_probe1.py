import numpy as np, math
rng=np.random.default_rng(123)
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)

def stats(W,p):
    m=float(p@W@p); Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(W*a).dot(p)/m; u=h-E
    varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    return E,VE,varh,Kuu

for s in [0.555,0.58,0.60]:
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A)
    for typ in ['dirichlet','sparse']:
        fails=0; worst=1e9; N=1000
        for t in range(N):
            if typ=='dirichlet': p=rng.dirichlet(np.ones(49)*(0.3 if t%2 else 1.0))
            else:
                p=np.zeros(49); idx=rng.choice(49,size=rng.integers(2,12),replace=False); p[idx]=rng.random(len(idx)); p/=p.sum()
            E,VE,varh,Kuu=stats(W,p)
            ratio=2*varh*varh/(VE*Kuu) if VE>0 else float('inf')
            worst=min(worst,ratio)
            if VE>0 and ratio<1: fails+=1
        print('s=%.3f %s: CS fails %d/%d worst ratio %.4f'%(s,typ,fails,N,worst))
