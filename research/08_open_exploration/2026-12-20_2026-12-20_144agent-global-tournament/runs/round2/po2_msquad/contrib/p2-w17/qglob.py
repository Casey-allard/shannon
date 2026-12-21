import numpy as np, itertools, math
T=4/7
def cyc(n):
    A=np.zeros((n,n))
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=1
    return A
def comp(A): C=1-A; np.fill_diagonal(C,0); return C
def strong(A,B):
    n=A.shape[0]; m=B.shape[0]
    C=np.kron((A+np.eye(n))>0,(B+np.eye(m))>0); np.fill_diagonal(C,False); return C.astype(float)
def M_of(A,t=T): return np.eye(len(A))+t*A
def proj(Y):
    U=np.sort(Y,axis=0)[::-1]; css=np.cumsum(U,axis=0)
    r=np.arange(1,Y.shape[0]+1)[:,None]
    rho=np.maximum((U>(css-1.0)/r).sum(axis=0)-1,0)
    th=(css[rho,np.arange(Y.shape[1])]-1.0)/(rho+1.0)
    return np.maximum(Y-th[None,:],0)
def q_multistart(M,seed=0,n_dense=80,n_sparse=400,iters=1500):
    n=len(M); rng=np.random.default_rng(seed)
    cols=[]
    cols.append(np.ones(n)/n)
    for i in range(n):
        e=np.zeros(n); e[i]=1; cols.append(e)
    for _ in range(n_dense):
        a=rng.choice([0.15,0.3,0.7,1.5,4.0])
        cols.append(rng.dirichlet(np.ones(n)*a))
    for _ in range(n_sparse):
        k=int(rng.integers(2,min(n,10)+1))
        S=rng.choice(n,k,replace=False)
        v=np.zeros(n); w=rng.dirichlet(np.ones(k)*rng.choice([0.3,1.0,3.0])); v[S]=w; cols.append(v)
    X=np.array(cols).T
    L=float(np.linalg.eigvalsh(M)[-1])+1e-9
    for _ in range(iters):
        X=proj(X-(M@X)/L)
    vals=np.einsum('ij,ij->j',X,M@X)
    return float(vals.min()), X[:,np.argmin(vals)], vals
def polish(M,x):
    # active set Newton/KKT polish: solve on support where x>tiny
    n=len(M); best=float(x@M@x); bx=x.copy()
    for _ in range(10):
        S=np.where(x>1e-10)[0]
        if len(S)==0: break
        MS=M[np.ix_(S,S)]
        try: y=np.linalg.solve(MS,np.ones(len(S)))
        except: break
        if np.any(y<=0):
            # floor negative, renormalize, stop
            break
        xn=np.zeros(n); xn[S]=y/np.sum(y)
        q=float(xn@M@xn); g=M@xn
        if np.min(g) < q-1e-7:
            # dual violated; keep projected solution
            break
        if q < best-1e-14:
            best=q; bx=xn; x=xn
        else: x=xn; break
    return best,bx
