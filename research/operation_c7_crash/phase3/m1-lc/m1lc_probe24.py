import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
S=[0,1,2,3,5]
for s in [u1,0.56,0.565,0.57,0.58,0.59,0.60]:
    W=np.eye(7)+s*A; WS=W[np.ix_(S,S)]; ones=np.ones(5)
    u=np.linalg.solve(WS,ones); m=1/u.sum(); p=np.zeros(7); p[S]=m*u
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*A).sum()); E2=float((Q*A*A).sum()); VE=E2-E*E-E
    h=(W*A).dot(p)/m; uu=h-E
    ps=p[S]; us=uu[S]; varh=float(ps@(us*us)); Kuu=float((ps*us)@(WS@us))
    K=(ps[None,:]*WS)/m
    evK=np.linalg.eigvalsh((np.sqrt(ps)[:,None]*K/np.sqrt(ps)[None,:]+(np.sqrt(ps)[:,None]*K/np.sqrt(ps)[None,:]).T)/2)
    M=np.block([[K,np.ones((5,1))],[ps[None,:],np.zeros((1,1))]])
    v=np.linalg.solve(M,np.concatenate([us,[0.0]]))[:-1]
    Rinner=float(ps@(us*v))
    print('%.4f E %.5f VE %+.5f varh %.5f Kuu %.5f Rinner %.5f f2 %+.5f 2varh-VE %.5f evK [%.4f, %.4f] evWmin %.4f'%(
        s,E,VE,varh,Kuu,Rinner,(VE-2*Rinner)/s**2,2*varh-VE,evK.min(),evK.max(),np.linalg.eigvalsh(WS)[0]))
