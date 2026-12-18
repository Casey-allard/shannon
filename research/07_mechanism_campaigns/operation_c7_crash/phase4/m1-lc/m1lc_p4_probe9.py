import numpy as np, math
from scipy.sparse.csgraph import connected_components
u1=1/(2*math.cos(math.pi/7))
base='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5/'
# n=2 from before
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def comp2(s,S):
    dg=np.array([np.unravel_index(i,(7,7)) for i in S])
    d=np.abs(dg[:,None,:]-dg[None,:,:]); d=np.minimum(d,7-d); mask=(d<=1).all(2)
    W=np.kron(np.eye(7)+s*A,np.eye(7)+s*A)[np.ix_(S,S)]; ones=np.ones(len(S))
    u=np.linalg.solve(W,ones); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
    h=(np.kron(np.eye(7)+s*A,np.eye(7)+s*A)*0)  # skip
    digs=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
    aa=np.zeros((49,49),dtype=np.int8)
    for i in range(49):
        dd=np.abs(digs-digs[i]); dd=np.minimum(dd,7-dd); aa[i]=np.sum(dd==1,axis=1)
    Wfull=np.kron(np.eye(7)+s*A,np.eye(7)+s*A); h=(Wfull*aa)@p/m; E=float(p@h); uu=h-E
    ps=p[S]; us=uu[S]; varh=float(ps@(us*us)); VE=float((p[:,None]*p[None,:]*Wfull*aa*aa).sum()/m)-E*E-E
    nc,lab=connected_components(mask.astype(int),directed=False)
    means=np.array([np.sum(ps[lab==c]*us[lab==c])/ps[lab==c].sum() for c in range(nc)])
    var_comp=float(np.sum(np.array([ps[lab==c].sum() for c in range(nc)])*means**2))
    return dict(varh=varh,VE=VE,var_comp=var_comp,nc=nc,ratio=2*var_comp/VE)

for s,S in [(u1,S56),(0.58,S58),(0.60,S58)]:
    print('n2 s=%.4f'%s, comp2(s,S))

for name in ['dir1','sparse500']:
    S=np.load(base+'sp5_locmin_%s_S.npy'%name); v=np.load(base+'sp5_locmin_%s.npy'%name); p=v/v.sum()
    digs=np.array(np.unravel_index(S,(7,)*5)).T
    d=np.abs(digs[:,None,:]-digs[None,:,:]); d=np.minimum(d,7-d)
    mask=(d<=1).all(2); a=(d==1).sum(2); W=np.where(mask,0.6**a,0.0)
    m=float(p@W@p); h=(W*a)@p/m; E=float(p@h); uu=h-E
    varh=float(p@(uu*uu)); VE=float((p[:,None]*p[None,:]*W*a*a).sum()/m)-E*E-E
    nc,lab=connected_components(mask.astype(int),directed=False)
    psums=np.array([p[lab==c].sum() for c in range(nc)])
    means=np.array([np.sum(p[lab==c]*uu[lab==c])/psums[c] for c in range(nc)])
    var_comp=float(np.sum(psums*means**2))
    print(name,'nc',nc,'sizes',np.bincount(lab),'varh',varh,'VE',VE,'var_comp',var_comp,'2var_comp/VE',2*var_comp/VE)
