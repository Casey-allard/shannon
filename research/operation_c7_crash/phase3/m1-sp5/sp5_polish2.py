import numpy as np, math, os, time
from scipy.sparse.linalg import eigsh, LinearOperator
u1=1/(2*math.cos(math.pi/7)); sv=0.60
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(s): return np.eye(7)+s*A
def tapply(vec,W,n=5):
    q=vec.reshape((7,)*n)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
def proj(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    return np.maximum(v-(css[rho]-1)/(rho+1),0)
def ent(p):
    q=p[p>0]; return float(-(q*np.log(q)).sum())
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz'); key='%.6f'%sv; W=Wmat(sv)
p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float); p5=np.kron(np.kron(p1,p2),p2)
m5=float(p5@tapply(p5,W,5)); eta=1/(2*(1+2*sv)**5)

def build_WSS(S):
    k=len(S); M=np.empty((k,k))
    for j in range(k):
        x=np.zeros(7**5); x[S[j]]=1.0
        M[:,j]=tapply(x,W,5)[S]
    return M

def polish(p):
    S=np.where(p>1e-13)[0]; k=len(S)
    M=build_WSS(S)
    # augmented KKT solve
    K=np.zeros((k+1,k+1)); K[:k,:k]=M; K[:k,k]=-1.0; K[k,:k]=1.0
    rhs=np.zeros(k+1); rhs[k]=1.0
    sol=np.linalg.solve(K,rhs); x=sol[:k]; m=sol[k]
    if x.min()<=0:
        # active set: drop negatives until positive
        keep=np.ones(k,bool)
        for _ in range(20):
            M2=M[np.ix_(keep,keep)]; k2=len(M2)
            K2=np.zeros((k2+1,k2+1)); K2[:k2,:k2]=M2; K2[:k2,k2]=-1.0; K2[k2,:k2]=1.0
            rhs2=np.zeros(k2+1); rhs2[k2]=1.0
            sol2=np.linalg.solve(K2,rhs2); x2=sol2[:k2]; m2=sol2[k2]
            if x2.min()>0: break
            idx=np.where(keep)[0]; keep[idx[x2<0]]=False
        S=S[keep]; x=x2; m=m2; k=len(S)
    pfull=np.zeros(7**5); pfull[S]=x
    Wp=tapply(pfull,W,5); Sbox=S; Z=np.setdiff1d(np.arange(7**5),S)
    on=np.abs(Wp[S]-m).max(); sd=Wp[Z]-m; slack=sd.min()
    # tangent Hessian smallest eig
    def mv(v):
        v=v-v.mean(); y=np.zeros(7**5); y[S]=v; zz=tapply(y,W,5)[S]; return zz-zz.mean()
    op=LinearOperator((k,k),matvec=mv,dtype=float)
    ev=eigsh(op,k=3,which='SA',tol=1e-10,maxiter=5000,return_eigenvectors=False)
    ev=np.sort(ev)
    return dict(S=S,x=x,m=float(m),on=float(on),slack=float(slack),k=k,ev=ev,H=ent(pfull),Delta=(ent(pfull)+math.log(m))/5)

# reproduce the two endpoints from pilot2
rng=np.random.default_rng(42)
p=rng.dirichlet(np.ones(7**5)*1.0)
for it in range(100000): p=proj(p-eta*2*tapply(p,W,5))
q=np.zeros(7**5); idx=rng.choice(7**5,500,replace=False); q[idx]=1.0/500
for it in range(100000): q=proj(q-eta*2*tapply(q,W,5))
for nm,pp in [('dir1',p),('sparse500',q)]:
    t0=time.time(); r=polish(pp)
    print(nm,'k',r['k'],'m %.10f'%r['m'],'m-m5 %.3e'%(r['m']-m5),'on %.2e'%r['on'],'slack %.3e'%r['slack'],'H %.4f'%r['H'],'Delta %.4f'%r['Delta'],'time %.1fs'%(time.time()-t0))
    print('  hess eig lowest 3:',r['ev'])
    np.save('sp5_locmin_%s.npy'%nm, r['x']); np.save('sp5_locmin_%s_S.npy'%nm, r['S'])