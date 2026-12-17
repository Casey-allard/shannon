import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
S=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
W=np.kron(np.eye(7)+u1*A,np.eye(7)+u1*A); WS=W[np.ix_(S,S)]; ones=np.ones(21)
u=np.linalg.solve(WS,ones); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
a=np.zeros((49,49),dtype=np.int8)
for i in range(49):
    d=np.abs(digits-digits[i]); d=np.minimum(d,7-d); a[i]=np.sum(d==1,axis=1)
E=float((p[:,None]*p[None,:]*W*a).sum()/m); E2=float((p[:,None]*p[None,:]*W*a*a).sum()/m)
h=(W*a).dot(p)/m; uu=h-E
ps=p[S]; us=uu[S]
K=(ps[None,:]*WS)/m
print('K row sums',K.sum(1).min(),K.sum(1).max())
print('Kuu via K:', ps@(us*(K@us)))
print('Kuu via (pu)W(pu)/m:', ((ps*us)@WS@(ps*us))/m)
print('Kuu probe23 (pu)W(pu):', (ps*us)@WS@(us))
print('varh',ps@(us*us))
