import numpy as np, math
rng=np.random.default_rng(42)
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
W=np.kron(np.eye(7)+0.58*A,np.eye(7)+0.58*A)

def stats(p):
    m=float(p@W@p); Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(W*a).dot(p)/m; u=h-E
    varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    return E,VE,varh,Kuu

print('sparse + eps uniform: CS ratio')
for t in range(20):
    p=np.zeros(49); idx=rng.choice(49,size=rng.integers(2,10),replace=False); p[idx]=rng.random(len(idx)); p/=p.sum()
    row=[]
    for eps in [0,1e-8,1e-6,1e-4,1e-2,0.05,0.1,1.0]:
        q=(1-eps)*p+eps*np.ones(49)/49
        E,VE,varh,Kuu=stats(q)
        row.append(2*varh*varh/(VE*Kuu) if VE>0 else float('inf'))
    print(' '.join('%.3f'%x if x<1e6 else 'inf' for x in row))

print()
print('full-support adversarial: p = uniform*(1+delta*r)')
for delta in [0.1,0.5,0.9,0.999]:
    worst=1e9; fails=0
    for t in range(500):
        r=rng.random(49); p=r*rng.choice([1,1],49); p=p/p.sum()
        p=(1-delta)*p+delta*np.ones(49)/49
        E,VE,varh,Kuu=stats(p)
        cs=2*varh*varh/(VE*Kuu) if VE>0 else float('inf')
        worst=min(worst,cs); fails+= cs<1
    print('delta',delta,'fails',fails,'worst',worst)
