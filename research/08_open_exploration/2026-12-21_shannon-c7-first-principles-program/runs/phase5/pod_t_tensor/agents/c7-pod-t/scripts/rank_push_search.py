import sys,os,json,time
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
N=7; m=4
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
W4=os.path.join(CAMP,'runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs')
E77=json.load(open(os.path.join(W4,'escape77_milp.json')))['supports']
P3=json.load(open(os.path.join(W4,'escape_search_p3.json')))['rank_drop_records']
TARGET=np.zeros((4,4,4))
for i in range(4): TARGET[i,i,i]=1.0
def getT(name):
    T=np.zeros((N,N,N))
    for v in range(N): T[v,v,v]=1.0
    if name.startswith('E77_'):
        idx=int(name[4:]); O=[tuple(t) for t in E77[idx]['O']]
    else:
        idx=int(name[5:]); O=[tuple(t) for t in P3[idx]['O']]
    for t in O: T[t]=1.0
    return T
def res(p,T):
    A=p[:28].reshape(4,N); B=p[28:56].reshape(4,N); C=p[56:84].reshape(4,N)
    R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)
    return (R-TARGET).ravel()
def jac(p,T):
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
names=['E77_17','E77_2','E77_7','E77_11','P3rec15','E77_13','E77_16','E77_6','E77_0','E77_10','E77_24','E77_28']
out={}
rng=np.random.default_rng(20261221)
for nm in names:
    T=getT(nm); best=(1e9,-1,None); maxrank=0; t0=time.time(); hit=False
    for s in range(30):
        p0=rng.normal(size=84)
        sol=least_squares(res,p0,args=(T,),method='trf',max_nfev=1200,ftol=1e-14,xtol=1e-14,gtol=1e-14)
        val=float(np.max(np.abs(sol.fun)))
        sv=np.linalg.svd(jac(sol.x,T),compute_uv=False)
        r=int(np.sum(sv>1e-8))
        if r>maxrank: maxrank=r
        if val<best[0]: best=(val,r,sol.x)
        if val<1e-12 and r==64:
            np.save(os.path.join(HERE,'..','outputs',f'rank64_{nm}.npy'),sol.x)
            print('FOUND64',nm,'seed',s,'res',val,flush=True); hit=True; break
    out[nm]={'max_rank':maxrank,'best_res':best[0],'best_rank':best[1],'seconds':round(time.time()-t0,1),'found64':hit}
    print(nm,out[nm],flush=True)
    json.dump(out,open(os.path.join(HERE,'..','outputs','rank_push_search.json'),'w'),indent=1)
