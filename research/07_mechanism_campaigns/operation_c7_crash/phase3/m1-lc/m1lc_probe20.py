import numpy as np, math
rng=np.random.default_rng(0)
u1=1/(2*math.cos(math.pi/7)); s=0.58
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W1=np.eye(7)+s*A
WW=np.kron(W1,W1)
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    for j in range(49):
        d=np.abs(digits[i]-digits[j]); d=np.minimum(d,7-d); a[i,j]=np.sum(d==1)

def st(p):
    m=float(p@WW@p)
    Q=(p[:,None]*p[None,:]*WW)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(WW*a).dot(p)/m
    varh=float(np.sum(p*(h-E)**2))
    return VE,varh

for typ in ['dirichlet','uniform','sparse']:
    fails=0; worst=1e9; N=2000
    for t in range(N):
        if typ=='dirichlet': p=rng.dirichlet(np.ones(49)*0.3)
        elif typ=='uniform': p=np.ones(49)/49; p=p+0.0*rng.normal(size=49); p=np.maximum(p,0); p/=p.sum()
        else:
            p=np.zeros(49); idx=rng.choice(49,size=rng.integers(2,10),replace=False); p[idx]=rng.random(len(idx)); p/=p.sum()
        VE,varh=st(p)
        R=2*varh-VE
        worst=min(worst,R)
        if R<0: fails+=1
    print(typ,'fails',fails,'of',N,'worst 2varh-VE',worst)
