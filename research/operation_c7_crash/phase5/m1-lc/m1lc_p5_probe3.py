import numpy as np, math
rng=np.random.default_rng(7)
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
for s in [0.555,0.58,0.60]:
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A)
    worst=1e9; fails=0; worstrho=0
    for t in range(500):
        p=rng.dirichlet(np.ones(49)*(0.3 if t%2 else 1.0))
        m=float(p@W@p); Q=(p[:,None]*p[None,:]*W)/m
        E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E
        h=(W*a).dot(p)/m; u=h-E
        varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
        rr=Var-2*varh-2*Kuu
        rho=Kuu/varh
        worst=min(worst,E-rr); fails+= rr>E; worstrho=max(worstrho,rho)
    print('s=%.3f dense dirichlet: Var(r)>E fails %d/500; min(E-Var(r))=%.4f ; max rho=%.4f'%(s,fails,worst,worstrho))
