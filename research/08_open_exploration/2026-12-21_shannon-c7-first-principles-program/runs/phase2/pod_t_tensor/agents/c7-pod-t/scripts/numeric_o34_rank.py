import sys,os,json
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
d=json.load(open(os.path.join(CAMP,'runs/phase1/pod_t_tensor/agents/c7-t-w4/outputs/sparse77_tensors.json')))
O=[tuple(t) for t in d['O34']]
N=7; m=4
T=np.zeros((N,N,N))
for v in range(N): T[v,v,v]=1.0
for t in O: T[t]=1.0
def res(p):
    A=p[:28].reshape(4,N); B=p[28:56].reshape(4,N); C=p[56:84].reshape(4,N)
    R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)
    for i in range(4): R[i,i,i]-=1.0
    return R.ravel()
def jac(p):
    A=p[:28].reshape(4,N); B=p[28:56].reshape(4,N); C=p[56:84].reshape(4,N)
    J=np.zeros((64,84))
    for row in range(4):
        for aa in range(N):
            R=np.einsum('jb,kc,bc->jk',B,C,T[aa]); col=row*N+aa
            for j in range(4):
                for k in range(4): J[row*16+j*4+k,col]=R[j,k]
    for row in range(4):
        for bb in range(N):
            R=np.einsum('ia,kc,ac->ik',A,C,T[:,bb,:]); col=28+row*N+bb
            for i in range(4):
                for k in range(4): J[i*16+row*4+k,col]=R[i,k]
    for row in range(4):
        for cc in range(N):
            R=np.einsum('ia,jb,ab->ij',A,B,T[:,:,cc]); col=56+row*N+cc
            for i in range(4):
                for j in range(4): J[i*16+j*4+row,col]=R[i,j]
    return J
rng=np.random.default_rng(42)
best=(1e9,None)
for s in range(25):
    p0=rng.normal(size=84)
    sol=least_squares(res,p0,method='trf',max_nfev=3000,xtol=1e-15,ftol=1e-15,gtol=1e-15)
    val=np.max(np.abs(sol.fun))
    if val<best[0]: best=(val,sol.x)
    sv=np.linalg.svd(jac(sol.x),compute_uv=False)
    r=int(np.sum(sv>1e-8))
    print('start',s,'res',val,'maps-only rank',r,'min sv',sv[55] if len(sv)>55 else None, 'sv tail',sv[-8:],flush=True)
    if val<1e-13 and r==64:
        print('FOUND full rank'); np.save(os.path.join(HERE,'..','outputs','o34_fullrank_sol.npy'),sol.x); break
print('best residual',best[0])
