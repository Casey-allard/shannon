import numpy as np, math
np.set_printoptions(precision=8, suppress=True)
u1=1/(2*math.cos(math.pi/7)); s=u1
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W=np.eye(7)+s*A
S=[0,1,2,3,5]
WS=W[np.ix_(S,S)]; u=np.linalg.solve(WS,np.ones(5)); m=1/u.sum(); p=np.zeros(7); p[S]=m*u
print('p',p,'m',m)
a=A
h=(W*a).dot(p)/m; uu=h-np.dot(p,h)
print('h',h,'uu',uu)
ps=p[S]; us=uu[S]; K=(ps[None,:]*WS)/m
print('rowsums K',K.sum(1))
M=np.block([[K,np.ones((5,1))],[ps[None,:],np.zeros((1,1))]])
v=np.linalg.solve(M,np.concatenate([us,[0.0]]))[:-1]
print('v',v,'Kv-u',K@v-us)
Rinner=ps@(us*v)
print('Rinner',Rinner,'m/s2*Rinner',m/s**2*Rinner)
# alternative via H inverse formula
H=WS; Hinv=np.linalg.inv(H); ones=np.ones(5)
MM=Hinv-np.outer(Hinv@ones,Hinv@ones)/(ones@Hinv@ones)
Wp=(a*W/s)@p; mp=p@Wp; g=Wp[S]-mp
R=g@MM@g
print('g',g,'R',R, 'equiv',m/s**2*Rinner)
# check h via Monte: h_x = sum_y a_xy W_xy p_y / m
print('hcheck', (A*W)@p/m)
# compare npz p1
z=np.load('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz')
p1npz=z['p1_0.554958']
print('npz p1',p1npz,'supp',np.where(p1npz>1e-12)[0])
print('diff',np.abs(p1npz-p).max())
