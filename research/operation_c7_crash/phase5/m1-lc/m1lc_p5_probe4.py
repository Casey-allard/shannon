import numpy as np, math
rng=np.random.default_rng(77)
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
W=np.kron(np.eye(7)+0.58*A,np.eye(7)+0.58*A)
fails=0; worst=1e9
for t in range(1000):
    p=np.zeros(49); idx=rng.choice(49,size=rng.integers(2,12),replace=False); p[idx]=rng.random(len(idx)); p/=p.sum()
    m=float(p@W@p); Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E
    h=(W*a).dot(p)/m; u=h-E
    varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    rr=Var-2*varh-2*Kuu
    if rr>E: fails+=1
    worst=min(worst,E-rr)
print('sparse random: Var(r)>E fails',fails,'/1000, min(E-Var(r))=',worst)
