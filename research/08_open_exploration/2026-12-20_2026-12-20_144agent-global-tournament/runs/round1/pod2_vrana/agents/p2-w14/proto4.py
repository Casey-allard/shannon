import numpy as np, itertools
from scipy.optimize import linprog, minimize

def cycle(n):
    A=np.zeros((n,n),bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def dist_classes(n,A):
    return [(k,bool(A[0,k])) for k in range(1,n//2+1)]

def min_quartic(coefs_terms, N, nstarts=10, seed=0):
    """min over simplex x>=0 of sum_t coefs_terms[t]* basis_t(x); basis built externally.
       Here generic: pass function f(x)."""
    f=coefs_terms
    rng=np.random.RandomState(seed); best=np.inf; bestx=None
    starts=[np.eye(N)[i] for i in range(N)]+[np.ones(N)/N]
    for _ in range(nstarts): starts.append(rng.dirichlet(np.ones(N)))
    for x0 in starts:
        def obj(z):
            zz=z-np.max(z); x=np.exp(zz); x/=x.sum(); return f(x)
        r=minimize(obj, np.log(x0+1e-8), method='L-BFGS-B', options={'maxiter':300,'ftol':1e-14})
        zz=r.x-np.max(r.x); x=np.exp(zz); x/=x.sum()
        val=f(x)
        if val<best: best=val; bestx=x.copy()
    return best,bestx

def solve_mixed(n,A,u,v,w00=1.0,wd=1.0,w0=None,verbose=False,maxit=60):
    """Q_M(x)= w00*M00*x0^4 + wd*sum_i Mii xi^4
       + sum_{i} [u*(x0^3 xi + x0 xi^3) + v*x0^2 xi^2] * M0i   (weights w0 default u,v)
       + sum_{edges ij} [u*(xi^3 xj + xi xj^3) + v*xi^2 xj^2] * Mij
       theta pattern: M00=1, M0i=a, Mii=d, Mij free on edges, zero nonedges. c=-(2a+d).
       w0: scaling of row0 coefficients (default same as u,v).
       """
    classes=dist_classes(n,A); p=len(classes)
    bfree=[i for i,(k,isedge) in enumerate(classes) if isedge]
    nv=2+len(bfree)
    if w0 is None: w0=1.0
    def basis(x):
        # coefficient vector of Q in variables [a,d,b_free], plus constant term from M00=1
        coef=np.zeros(nv)
        coef[0]+= w0*sum(u*(x[0]**3*x[i]+x[0]*x[i]**3)+v*x[0]**2*x[i]**2 for i in range(1,n+1))
        coef[1]+= wd*sum(x[i]**4 for i in range(1,n+1))
        for t,idx in enumerate(bfree):
            k=classes[idx][0]; s=0.0
            for i in range(1,n+1):
                for j in range(i+1,n+1):
                    kk=min((j-i)%n,(i-j)%n); kk=kk if kk<=n//2 else n-kk
                    if kk==k: s+= u*(x[i]**3*x[j]+x[i]*x[j]**3)+v*x[i]**2*x[j]**2
            coef[2+t]+=s
        const=w00*x[0]**4
        return const,coef
    cuts=[]
    for it in range(maxit):
        A_ub=[];b_ub=[]
        for x in cuts:
            const,coef=basis(x); A_ub.append(-coef); b_ub.append(const)
        res=linprog(np.array([2.0,1.0]+[0.0]*len(bfree)), A_ub=np.array(A_ub) if A_ub else None, b_ub=np.array(b_ub) if b_ub else None,
                    bounds=[(-10,10)]*nv, method='highs')
        if not res.success: return None
        vv=res.x; c=-(2*vv[0]+vv[1])
        def f(x):
            const,coef=basis(x); return const+coef@vv
        minval,mx=min_quartic(f,n+1,nstarts=12,seed=it)
        if verbose and it%5==0: print(' it',it,'c',c,'min',minval)
        if minval>=-1e-7:
            return float(c),vv,it+1,minval
        cuts.append(mx)
    return None

if __name__=='__main__':
    for nm,A in [('C5',cycle(5)),('C7',cycle(7)),('C7b',complement(cycle(7)))]:
        for (u,v) in [(1,1),(1,-3),(1,3),(1,-5),(-1,2)]:
            r=solve_mixed(A.shape[0],A,u,v)
            if r: print(nm,f'u={u},v={v}: c={r[0]:.6f} phi={1/r[0]:.6f} it={r[2]}',flush=True)
            else: print(nm,f'u={u},v={v}: FAIL',flush=True)
