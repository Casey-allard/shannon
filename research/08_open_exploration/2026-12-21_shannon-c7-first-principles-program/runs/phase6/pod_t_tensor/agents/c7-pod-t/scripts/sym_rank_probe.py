import sys,os,json,time
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
N=7
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
W4=os.path.join(CAMP,'runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/escape77_milp.json')
INV=os.path.join(CAMP,'runs/phase1/pod_t_tensor/agents/c7-t-w2/outputs/phase1_invariants.json')
E77=json.load(open(W4))['supports']
INVS=json.load(open(INV))
TARGET=np.zeros((4,4,4))
for i in range(4): TARGET[i,i,i]=1.0
def getT(name):
    T=np.zeros((N,N,N))
    for v in range(N): T[v,v,v]=1.0
    if name.startswith('E77_'):
        idx=int(name[4:]); O=[tuple(t) for t in E77[idx]['O']]; swap=(0,1)
    else:
        O=[tuple(int(x) for x in t) for t in INVS['567']['O34']]; swap=(1,2)
    for t in O: T[t]=1.0
    return T,swap
def phi(x,T,swap):
    M=x[:28].reshape(4,N); C=x[28:].reshape(4,N)
    maps=[None,None,None]; maps[swap[0]]=M; maps[swap[1]]=M
    rem=[k for k in range(3) if k not in swap][0]; maps[rem]=C
    return np.einsum('ia,jb,kc,abc->ijk',maps[0],maps[1],maps[2],T)
def res(x,T,swap):
    return (phi(x,T,swap)-TARGET).ravel()
# numerical Jacobian via finite differences with analytic-free central differences
def jac(x,T,swap,eps=1e-6):
    f0=phi(x,T,swap); J=np.zeros((64,56))
    for j in range(56):
        xp=x.copy(); xp[j]+=eps; xm=x.copy(); xm[j]-=eps
        J[:,j]=((phi(xp,T,swap)-phi(xm,T,swap)).ravel())/(2*eps)
    return J
rng=np.random.default_rng(20261221)
names=['E77_0','E77_6','E77_10','E77_11','E77_13','E77_16','E77_24','E77_28','F567_O34']
out={}
for nm in names:
    T,swap=getT(nm); best=(1e9,-1,None); maxrank=0; t0=time.time(); rankhist={}
    for s in range(12):
        p0=rng.normal(scale=0.8,size=56)
        sol=least_squares(res,p0,args=(T,swap),method='trf',max_nfev=2000,ftol=1e-15,xtol=1e-15,gtol=1e-15)
        val=float(np.max(np.abs(sol.fun)))
        sv=np.linalg.svd(jac(sol.x,T,swap),compute_uv=False)
        r=int(np.sum(sv>1e-7))
        rankhist[r]=rankhist.get(r,0)+1; maxrank=max(maxrank,r)
        if val<best[0]: best=(val,r,sol.x.copy())
        if val<1e-12 and r>=40:
            np.savez_compressed if False else None
            out.setdefault(nm+'_xstar',None)
            print('HIT',nm,'start',s,'res',val,'rank',r,flush=True); break
    out[nm]={'best_res':best[0],'best_rank':best[1],'maxrank':maxrank,'rankhist':{str(k):v for k,v in rankhist.items()},'seconds':round(time.time()-t0,1)}
    print(nm,out[nm],flush=True)
    json.dump(out,open(os.path.join(HERE,'..','outputs','sym_rank_probe.json'),'w'),indent=1)
