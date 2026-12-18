import numpy as np, math
from scipy.sparse.linalg import eigsh, LinearOperator
sv=0.60
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W=np.eye(7)+sv*A
def tapply(vec,W,n=5):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def ent(p):
    q=p[p>0]; return float(-(q*np.log(q)).sum())
for nm in ['dir1','sparse500']:
    x=np.load('sp5_locmin_%s.npy'%nm); S=np.load('sp5_locmin_%s_S.npy'%nm)
    p=np.zeros(7**5); p[S]=x; Wp=tapply(p,W,5); m=float(p@Wp); k=len(S)
    Z=np.setdiff1d(np.arange(7**5),S); slack=(Wp[Z]-m).min()
    print(nm,'k',k,'m %.10f'%m,'on %.2e'%np.abs(Wp[S]-m).max(),'slack %.3e'%slack,'H %.4f'%ent(p),'Delta %.4f'%((ent(p)+math.log(m))/5))
    def mv(v):
        v=v-v.mean(); y=np.zeros(7**5); y[S]=v; zz=tapply(y,W,5)[S]; return zz-zz.mean()
    op=LinearOperator((k,k),matvec=mv,dtype=float)
    ev=np.sort(eigsh(op,k=3,which='SA',tol=1e-10,maxiter=5000,return_eigenvectors=False))
    print('  ev',ev)
    print('  support marginal? top p', np.sort(x)[-5:], 'min p',x.min())