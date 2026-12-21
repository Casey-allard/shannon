import numpy as np, itertools
from scipy.optimize import minimize
t=4/7

def strong_product(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A.astype(int)|np.eye(n,dtype=int), B.astype(int)|np.eye(m,dtype=int))
    np.fill_diagonal(M,0)
    return M.astype(bool)

def q_min(A, nstarts=40, seed=0, maxiter=800):
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float)
    rng=np.random.RandomState(seed)
    starts=[np.eye(n)[i] for i in range(n)]+[np.ones(n)/n]
    for _ in range(nstarts):
        starts.append(rng.dirichlet(np.ones(n)*0.5))
    best=np.inf; bestx=None
    for x0 in starts:
        x=x0.copy()
        for it in range(maxiter):
            g=2*M@x
            j=int(np.argmin(g))
            d=-x.copy(); d[j]+=1.0
            den=float(d@M@d)
            if den>1e-18:
                tt=min(1.0,max(0.0,-float(x@M@d)/den))
            else:
                tt=1.0 if g@d<0 else 0.0
            x=x+tt*d
            if tt<1e-13: break
        val=float(x@M@x)
        if val<best: best=val; bestx=x
    return best,bestx

def q_by_support(A):
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float)
    best=np.inf; bestS=None; bestx=None
    for r in range(1,n+1):
        for S in itertools.combinations(range(n),r):
            S=list(S); MS=M[np.ix_(S,S)]
            try: sol=np.linalg.solve(MS,np.ones(r))
            except np.linalg.LinAlgError: continue
            den=sol.sum()
            if abs(den)<1e-13: continue
            x=sol/den
            if np.any(x<-1e-9): continue
            x=np.maximum(x,0); x/=x.sum()
            val=float(x@MS@x)
            if val<best: best=val; bestS=S; bestx=x
    return best,bestS,bestx

def cyc(n):
    A=np.zeros((n,n),bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def comp(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C

if __name__=='__main__':
    C5=cyc(5); C7=cyc(7); Cb=comp(C7)
    for nm,A in [('C5',C5),('C7',C7),('Cbar7',Cb)]:
        q,S,x=q_by_support(A); print(nm,q,S)
    q5,_,_=q_by_support(C5); q7,_,_=q_by_support(C7); qb,_,_=q_by_support(Cb)
    gmap={'C5':C5,'C7':C7,'Cbar7':Cb}
    qmap={'C5':q5,'C7':q7,'Cbar7':qb}
    pairs=[('C5','C5'),('C5','C7'),('C5','Cbar7'),('C7','C7'),('C7','Cbar7'),('Cbar7','Cbar7')]
    for i,(nmA,nmB) in enumerate(pairs):
        A=gmap[nmA]; B=gmap[nmB]; prodq=qmap[nmA]*qmap[nmB]
        P=strong_product(A,B)
        qP,xP=q_min(P,nstarts=60,seed=i)
        print(nmA,'x',nmB,'n=',P.shape[0],'qP=',qP,'qGqH=',prodq,'ratio=',qP/prodq,'violation' if qP<prodq-1e-9 else 'ok')
