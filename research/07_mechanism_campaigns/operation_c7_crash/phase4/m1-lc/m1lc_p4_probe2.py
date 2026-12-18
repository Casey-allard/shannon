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
for s,S in [(u1,S56),(0.58,S58),(0.6,S58)]:
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=W[np.ix_(S,S)]; ones=np.ones(len(S))
    u=np.linalg.solve(WS,ones); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); h=(W*a).dot(p)/m
    h2=(W*a*a).dot(p)/m
    varh_cond=h2-h*h  # conditional second moment - h^2
    print('\ns=%.4f E=%.5f'%(s,E))
    print('x, p_x, h, Var(a|x), Var-h:')
    bad=0
    for i in S:
        v=varh_cond[i]
        flag='' if v<=h[i]+1e-12 else '  <-- Var>h'
        if v>h[i]+1e-12: bad+=1
        print('%2d p=%.4f h=%.4f var=%.4f diff=%+.4f%s'%(i,p[i],h[i],v,h[i]-v,flag))
    print('bad count',bad,'of',len(S))
