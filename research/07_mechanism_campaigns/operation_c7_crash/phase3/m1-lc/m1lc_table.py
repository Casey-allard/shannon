import numpy as np, math
u1=1/(2*math.cos(math.pi/7)); sstar=0.5635461759667169
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
def row(s):
    S=S56 if s<sstar else S58
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); WS=W[np.ix_(S,S)]; ones=np.ones(len(S))
    u=np.linalg.solve(WS,ones); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(W*a).dot(p)/m; uu=h-E; ps=p[S]; us=uu[S]
    varh=float(ps@(us*us)); K=(ps[None,:]*WS)/m; Kuu=float((ps*us)@(K@us))
    M=np.block([[K,np.ones((len(S),1))],[ps[None,:],np.zeros((1,1))]])
    v=np.linalg.solve(M,np.concatenate([us,[0.0]]))[:-1]
    Rinner=float(ps@(us*v))
    f2=(VE-2*Rinner)/s**2
    return E,E2,VE,varh,Kuu,Rinner,f2,2*varh-VE,2*varh**2/Kuu/VE
for s in [u1,0.56,0.58,0.60]:
    r=row(s)
    print('| %.4f | %.5f | %.5f | %+.5f | %.5f | %.5f | %.5f | %+.4f | %.5f | %.1f |'%(s,r[0],r[2],r[2],r[3],r[4],r[5],r[6],r[7],r[8]))
    print('E=%.5f E2=%.5f'%(r[0],r[1]))
