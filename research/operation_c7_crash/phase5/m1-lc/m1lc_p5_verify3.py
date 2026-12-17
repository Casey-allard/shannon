import numpy as np, math
u1=1/(2*math.cos(math.pi/7)); sstar=0.5635461759667169
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
mn_e=1e9; mn_m=1e9; mxr=0
for s in np.linspace(u1+1e-6,0.6,400):
    S=S56 if s<sstar else S58
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=W[np.ix_(S,S)]; ones=np.ones(len(S))
    uu=np.linalg.solve(WS,ones); m=1/uu.sum(); p=np.zeros(49); p[S]=m*uu
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E
    h=(W*a).dot(p)/m; u=h-E; varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    vr=Var-2*varh+2*Kuu; delta=vr-E
    mn_e=min(mn_e,E-vr); mn_m=min(mn_m,2*varh-delta); mxr=max(mxr,Kuu/varh)
print('dense n=2: min(E-vr)=%.5f, min(2varh-delta)=%.5f, max rho=%.5f'%(mn_e,mn_m,mxr))
