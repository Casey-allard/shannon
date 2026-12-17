import numpy as np, math, json, os, time
from scipy.sparse.linalg import eigsh, LinearOperator

BASE=os.path.dirname(os.path.abspath(__file__))
u1=1/(2*math.cos(math.pi/7))
S_LIST=[u1,0.56,0.58,0.60]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(s): return np.eye(7)+s*A
def tapply(vec,W,n):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
z=np.load(os.path.join(BASE,'../../phase1/itgap-proof/minimizers_grid.npz'))

out=[]
for s in S_LIST:
    key='%.6f'%s
    p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float)
    p5=np.kron(np.kron(p1,p2),p2)
    W=Wmat(s); Wp=tapply(p5,W,5); m=float(p5@Wp)
    S=np.where(p5>1e-13)[0]; Z=np.where(p5<=1e-13)[0]; k=len(S)
    sl=Wp[Z]-m
    def mv(v):
        v=v-v.mean()
        x=np.zeros(7**5); x[S]=v
        y=tapply(x,W,5)[S]
        return y-y.mean()
    op=LinearOperator((k,k),matvec=mv,dtype=float)
    # symmetry sanity
    rng=np.random.default_rng(7); a=rng.normal(size=k); b=rng.normal(size=k)
    sym=abs(float(a@op.matvec(b))-float(b@op.matvec(a)))
    ev=eigsh(op,k=4,which='SA',tol=1e-12,maxiter=5000,return_eigenvectors=False)
    ev=np.sort(ev); evmax=eigsh(op,k=1,which='LA',tol=1e-11,maxiter=5000,return_eigenvectors=False)[0]
    print('s %.6f k %d sym %.1e mind %.2e'%(s,k,sym,sl.min()),'eigSA',ev,'LA %.3f'%evmax,flush=True)
    out.append(dict(s=float(s),k=k,sym=float(sym),ev=list(map(float,ev)),evmax=float(evmax),
                    slack_min=float(sl.min()), nzero=int((sl<1e-12).sum())))
with open(os.path.join(BASE,'sp5_hessian.json'),'w') as f: json.dump(out,f,indent=1)
print('DONE')