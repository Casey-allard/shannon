import numpy as np, math, time, random, itertools
T=4.0/7.0

def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A

def proj_simplex(Y):
    U=np.sort(Y,axis=0)[::-1]; css=np.cumsum(U,axis=0)
    r=np.arange(1,Y.shape[0]+1)[:,None]
    cond=U>(css-1.0)/r
    rho=np.maximum(cond.sum(axis=0)-1,0)
    theta=(css[rho,np.arange(Y.shape[1])]-1.0)/(rho+1.0)
    return np.maximum(Y-theta[None,:],0.0)

def q_multi(M,n_starts=256,iters=8000,seed=0,sparse_frac=0.5):
    n=M.shape[0]; rng=np.random.default_rng(seed)
    cols=[]
    # uniform + vertices + pairwise uniform on edges/nonedges maybe
    cols.append(np.full(n,1.0/n))
    for i in range(min(n,20)):
        v=np.zeros(n); v[i]=1.0; cols.append(v)
    while len(cols)<n_starts:
        if rng.random()<sparse_frac:
            k=int(rng.integers(2,max(2,min(n,8))))
            S=rng.choice(n,size=k,replace=False)
            v=np.zeros(n); v[S]=rng.dirichlet(np.ones(k)); cols.append(v)
        else:
            cols.append(rng.dirichlet(np.ones(n)))
    X=np.stack(cols[:n_starts],axis=1)
    L=float(np.linalg.eigvalsh(M)[-1])+1e-12
    if L<=0: L=1.0
    prev=None
    for it in range(iters):
        Xn=proj_simplex(X-(M@X)/L)
        if it%100==0:
            if prev is not None and np.max(np.abs(Xn-X))<1e-14:
                X=Xn; break
            prev=X.copy()
        X=Xn
    vals=np.einsum('ij,ij->j',X,M@X)
    j=int(np.argmin(vals))
    return float(vals[j]),X[:,j]

def q_val(A):
    n=A.shape[0]; M=np.eye(n)+T*A.astype(float)
    v,x=q_multi(M)
    return v,x

if __name__=="__main__":
    C5=cycle(5); C7=cycle(7); Cb7=complement(C7); Pet=petersen()
    for name,A in [("C5",C5),("C7",C7),("Cbar7",Cb7),("Pet",Pet),("C9",cycle(9))]:
        t0=time.time(); v,x=q_val(A)
        print(name,"q=",v,"phi=",1/v,"time",round(time.time()-t0,2),"supp",(x>1e-6).sum())
    # product checks
    for (n1,A),(n2,B) in [(("C5",C5),("C5",C5)),(("C7",C7),("C7",C7)),(("C7",C7),("Cbar7",Cb7)),(("C5",C5),("C7",C7)),(("C7",C7),("Pet",Pet))]:
        qg,_=q_val(A); qh,_=q_val(B)
        t0=time.time(); P=strong(A,B); qp,xp=q_val(P)
        print(f"{n1} x {n2}: qG={qg:.12f} qH={qh:.12f} qprod={qp:.12f} qGqH={qg*qh:.12f} ratio={qp/(qg*qh):.9f} time={time.time()-t0:.2f}")
