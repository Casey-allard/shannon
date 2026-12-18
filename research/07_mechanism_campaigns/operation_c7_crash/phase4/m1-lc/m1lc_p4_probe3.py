import numpy as np, math
np.set_printoptions(precision=8, suppress=True)
u1=1/(2*math.cos(math.pi/7))
base='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5/'

def load_plateau(name,s):
    S=np.load(base+'sp5_locmin_%s_S.npy'%name); v=np.load(base+'sp5_locmin_%s.npy'%name)
    digs=np.array(np.unravel_index(S,(7,)*5)).T
    d=np.abs(digs[:,None,:]-digs[None,:,:]); d=np.minimum(d,7-d)
    mask=(d<=1).all(axis=2)
    a=(d==1).sum(axis=2)
    W=np.where(mask, s**a, 0.0)
    p=v/ v.sum()
    m=float(p@W@p); Wp=W@p
    Q=(p[:,None]*p[None,:]*W)/m
    E=float((Q*a).sum()); E2=float((Q*a*a).sum()); VE=E2-E*E-E
    h=(W*a)@p/m; uu=h-E
    varh=float(p@(uu*uu)); K=(p[None,:]*W)/m
    evK=np.linalg.eigvalsh(np.sqrt(p)[:,None]*K/np.sqrt(p)[None,:])
    M=np.block([[K,np.ones((len(S),1))],[p[None,:],np.zeros((1,1))]])
    sol=np.linalg.solve(M,np.concatenate([uu,[0.0]]))[:-1]
    Rinner=float(p@(uu*sol))
    Phi=2*Rinner-VE; Theta=2*varh-VE
    return dict(m=m,kkt=float(max(np.abs(Wp[p>1e-14]-m).max(), max(0.0,(m-Wp).max()))),E=E,VE=VE,varh=varh,Rinner=Rinner,Phi=Phi,Theta=Theta,evmin=float(evK.min()),ev1=float(evK.max()))

for name,s in [('dir1',0.60),('sparse500',0.60)]:
    t=load_plateau(name,s)
    print(name,t)

# product p5 at .60 from phase1 npz for comparison via block sums: Theta5 = Theta1+2Theta2; Phi5=Phi1+2Phi2
print('use prior block sums: at .60 Theta5=.50795, Phi5=2.93037')
