import sys,os,json,time
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
N=7; m=4
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
INV=json.load(open(os.path.join(CAMP,'runs/phase1/pod_t_tensor/agents/c7-t-w2/outputs/phase1_invariants.json')))
TARGET=np.zeros((4,4,4))
for i in range(4): TARGET[i,i,i]=1.0
def getT(fam):
    T=np.zeros((N,N,N))
    for v in range(N): T[v,v,v]=1.0
    for (u,a,b) in INV[fam]['O34']: T[int(u)][int(a)][int(b)]=1.0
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
rng=np.random.default_rng(20261221)
results={}
for fam,nstarts in [('567',36),('357',12),('367',12)]:
    T=getT(fam); best=(1e9,None,None); maxrank=0; rank_hist={}
    for s in range(nstarts):
        p0=rng.normal(size=84)
        sol=least_squares(res,p0,args=(T,),method='trf',max_nfev=2500,ftol=1e-15,xtol=1e-15,gtol=1e-15)
        val=float(np.max(np.abs(sol.fun)))
        sv=np.linalg.svd(jac(sol.x,T),compute_uv=False)
        r=int(np.sum(sv>1e-8)); rank_hist[r]=rank_hist.get(r,0)+1; maxrank=max(maxrank,r)
        if val<best[0]: best=(val,sol.x.copy(),r)
        print(fam,'start',s,'res',val,'rank',r,'tail',sv[-6:],flush=True)
        if val<1e-13 and r==64:
            np.save(os.path.join(HERE,'..','outputs',f'fullrank_sol_{fam}.npy'),sol.x)
            print('SAVED FULLRANK',fam,flush=True); break
    results[fam]={'best_res':best[0],'best_rank':best[2],'max_rank':maxrank,'rank_hist':{str(k):v for k,v in sorted(rank_hist.items())}}
    json.dump(results,open(os.path.join(HERE,'..','outputs','fullrank_o34_search.json'),'w'),indent=1)
    print('SUMMARY',fam,results[fam],flush=True)
