import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
s=u1
S=[0,1,2,3,5]
W=np.eye(7)+s*A; WS=W[np.ix_(S,S)]; ones=np.ones(5)
u=np.linalg.solve(WS,ones); m=1/u.sum(); p=np.zeros(7); p[S]=m*u
a=np.zeros((7,7))
for i in range(7): a[i,(i+1)%7]=1; a[i,(i-1)%7]=1
Q=(p[:,None]*p[None,:]*W)/m
E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
h=(W*a).dot(p)/m; uu=h-E
varh=float(p@(uu*uu)); K=(p[:,None]*W)/m
Kt=K[np.ix_(S,S)]; us=uu[S]; ps=p[S]; nu=len(S)
M=np.block([[Kt,np.ones((nu,1))],[ps[None,:],np.zeros((1,1))]])
v=np.linalg.solve(M,np.concatenate([us,[0.0]]))[:-1]
Rinner=float(ps@(us*v))
print('E',E,'VE',VE,'varh',varh,'Kuu',float(np.sum(ps*us*(Kt@us))),'Rinner',Rinner,'f2',(VE-2*Rinner)/s**2)
print('Kt',Kt)
print('us',us,'v',v)
# direct formula via H^-1
Hinv=np.linalg.inv(WS); o=np.ones(5)
MM=Hinv-np.outer(Hinv@o,Hinv@o)/(o@Hinv@o)
Wp=(a*W/s)@p; mp=p@Wp; g=Wp[S]-mp
print('g',g,'R',g@MM@g, 'm/s2 Rinner', m/s**2*Rinner)
print('W',W)
