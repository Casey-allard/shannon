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
print('n=2 grid: s, Var(r), E, Var(r)-E, rho=Kuu/varh, 1-rho-rho^2, sqrt5-1)/2=.618034')
mxrho=0; minE=1e9
for s in [u1,0.56,0.565,0.57,0.58,0.59,0.60]:
    S=S56 if s<sstar else S58
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=W[np.ix_(S,S)]; ones=np.ones(len(S))
    uu=np.linalg.solve(WS,ones); m=1/uu.sum(); p=np.zeros(49); p[S]=m*uu
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E
    h=(W*a).dot(p)/m; u=h-E
    varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    rr=Var-2*varh-2*Kuu; rho=Kuu/varh
    mxrho=max(mxrho,rho); minE=min(minE,E-rr)
    print('%.4f %.5f %.5f %+.5f %.4f %+.4f'%(s,rr,E,rr-E,rho,1-rho-rho*rho))
print('max rho',mxrho,' min(E-Var(r))',minE)

base='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5/'
for name in ['dir1','sparse500']:
    S=np.load(base+'sp5_locmin_%s_S.npy'%name); v=np.load(base+'sp5_locmin_%s.npy'%name); p=v/v.sum()
    dg=np.array(np.unravel_index(S,(7,)*5)).T
    d=np.abs(dg[:,None,:]-dg[None,:,:]); d=np.minimum(d,7-d)
    mask=(d<=1).all(2); a5=(d==1).sum(2); W=np.where(mask,0.6**a5,0.0)
    m=float(p@W@p); Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a5).sum()); E2=float((Q*a5*a5).sum()); Var=E2-E*E
    h=(W*a5)@p/m; u=h-E; varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    rr=Var-2*varh-2*Kuu; rho=Kuu/varh
    print(name,'Var(r) %.5f E %.5f diff %+.5f rho %.4f 1-rho-rho2 %+.4f'%(rr,E,rr-E,rho,1-rho-rho*rho))
