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
def calc(s,S):
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=W[np.ix_(S,S)]; ones=np.ones(len(S))
    uu=np.linalg.solve(WS,ones); m=1/uu.sum(); p=np.zeros(49); p[S]=m*uu
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); Var=E2-E*E
    h=(W*a).dot(p)/m; u=h-E
    varh=float(p@(u*u)); Kuu=float((p*u)@(W@(p*u)))/m
    r=a-h[:,None]-h[None,:]+E
    vr=float((Q*r*r).sum())
    covx=float((Q*(h[:,None]-E)*r).sum())
    K=(p[None,:]*W)/m   # K_xy = p_y W_xy / m
    Kh=K@h
    print('s=%.4f Var %.5f 2varh-2Kuu+vr %.5f vr %.5f (=Var-2varh+2Kuu %.5f) cov(hX,r) %.5f -Kuu %.5f Kh range %.4f %.4f max|Kh-E| %.4f E-vr %.5f'%(
        s,Var,2*varh-2*Kuu+vr,vr,Var-2*varh+2*Kuu,covx,-Kuu,Kh.min(),Kh.max(),np.abs(Kh-E).max(),E-vr))
for s,S in [(u1,S56),(0.58,S58),(0.60,S58)]:
    calc(s,S)
