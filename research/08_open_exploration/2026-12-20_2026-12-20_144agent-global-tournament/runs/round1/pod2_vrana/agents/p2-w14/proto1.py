import numpy as np, itertools, math
from scipy.optimize import linprog, minimize

def cycle(n):
    A=np.zeros((n,n),bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def complement(A):
    n=A.shape[0]; C=~A.copy(); np.fill_diagonal(C,False); return C

def dist_orbit_rep(n, A):
    """for cyclic graph: return list of distance classes k=1..floor(n/2) with adjacency flag"""
    out=[]
    for k in range(1,n//2+1):
        out.append((k,bool(A[0,k])))
    return out

def copos_min(M, nstarts=8, seed=0):
    """min x^T M x over simplex x>=0; multistart projected gradient/Frank-Wolfe + vertices/edges."""
    n=M.shape[0]
    best=np.inf; bestx=None
    # Frank-Wolfe from starts
    rng=np.random.RandomState(seed)
    starts=[np.eye(n)[i] for i in range(n)]
    starts += [np.ones(n)/n]
    for _ in range(nstarts):
        starts.append(rng.dirichlet(np.ones(n)))
    for x0 in starts:
        x=x0.copy(); step=1.0
        for it in range(500):
            g=2*M@x
            j=int(np.argmin(g))
            d=np.eye(n)[j]-x
            # exact line search on segment
            den=float(d@M@d)
            if den>1e-18:
                t=min(1.0,max(0.0,-float(x@M@d)/den))
            else:
                t=1.0 if g@d<0 else 0.0
            x=x+t*d
            if t<1e-12: break
        val=float(x@M@x)
        if val<best: best=val; bestx=x.copy()
    return best,bestx

def solve_copos_corner(n, A, weights, name='', verbose=False):
    """weights: dict with 'd','0','edge','nonedge' (multiplicative weights on M entries by slot type)
       translation/circulant invariant M on {0}..{n}: M00=1, M0i=a, Mii=d, Mij=b_k by distance k.
       theta pattern hard zeros on nonedges of A.
    """
    classes=dist_orbit_rep(n,A)
    # variables: [a,d,b_1..b_p]
    p=len(classes)
    # zero b_k for nonedges (theta pattern)
    bfree=[i for i,(k,isedge) in enumerate(classes) if isedge]
    # index map: full b vector expressed via free vars
    # vars: a,d,bfree...
    nv=2+len(bfree)
    def build_M(v):
        a,d=v[0],v[1]; bs=np.zeros(p)
        for t,idx in enumerate(bfree): bs[idx]=v[2+t]
        M=np.zeros((n+1,n+1))
        M[0,0]=1.0
        for i in range(1,n+1):
            M[0,i]=M[i,0]=weights.get('0',1.0)*a
            M[i,i]=weights.get('d',1.0)*d
            for j in range(i+1,n+1):
                k=min((j-i)%n,(i-j)%n)
                k=k if k<=n//2 else n-k
                if k==0: continue
                idx=k-1
                w=weights.get('edge',1.0) if classes[idx][1] else weights.get('nonedge',1.0)
                M[i,j]=M[j,i]=w*bs[idx]
        return M
    # relation for theta constraints: 2a+d=-c  (C is objective = -(2a+d))
    # x^T M x >=0 cuts
    cuts=[]
    rng=np.random.RandomState(1)
    for it in range(200):
        # LP: max c = -(2a+d)  => min 2a+d
        A_ub=[]; b_ub=[]
        for x in cuts:
            coef=np.zeros(nv)
            # x^T (W o M(x)) x linear in vars
            # compute via build_M basis to be safe
            # skip: build directly
            # contribution of a: sum_i w0*a*(x0*xi*2)
            w0=weights.get('0',1.0); wd=weights.get('d',1.0); we=weights.get('edge',1.0); wn=weights.get('nonedge',1.0)
            coef[0]+= w0*a_coeff(x,n)
            coef[1]+= wd*d_coeff(x,n)
            for t,idx in enumerate(bfree):
                k=classes[idx][0]; w=we if classes[idx][1] else wn
                s=0.0
                for i in range(1,n+1):
                    for j in range(i+1,n+1):
                        kk=min((j-i)%n,(i-j)%n); kk=kk if kk<=n//2 else n-kk
                        if kk==k: s+=2*x[i]*x[j]
                coef[2+t]+=w*s
            A_ub.append(-coef); b_ub.append(x[0]*x[0])  # x0^2 + coef.v >= 0
        # constraint M00=1 already fixed; no other linear
        res=linprog(np.array([2.0,1.0]+[0.0]*len(bfree)), A_ub=np.array(A_ub) if A_ub else None, b_ub=np.array(b_ub) if b_ub else None,
                    bounds=[(-10,10)]*2+[(-10,10)]*len(bfree), method='highs')
        if not res.success:
            print(name,'LP fail',res.message); return None
        v=res.x; c=-(2*v[0]+v[1])
        M=build_M(v)
        minval,mx=copos_min(M, nstarts=10, seed=it)
        if minval>=-1e-9:
            if verbose: print(name,'conv c=',c,'phi=',1/c,'params',v)
            return c, v, M, it+1
        # add cut at mx
        cuts.append(mx.copy())
        if verbose and it%20==0: print(name,'it',it,'c',c,'minval',minval)
    print(name,'no convergence'); return None

def a_coeff(x,n):
    # coefficient of a in x^T M x where M0i=a (weighted w0): sum_i 2*x0*xi
    return 2*x[0]*sum(x[1:])
def d_coeff(x,n):
    return sum(x[i]*x[i] for i in range(1,n+1))

if __name__=='__main__':
    for name,A in [('C5',cycle(5)),('C7',cycle(7)),('C7b',complement(cycle(7)))]:
        for tag,w in [('all1',{}),('edge2',{'edge':2.0}),('edge0.5',{'edge':0.5}),('row0=0.5',{'0':0.5}),('row0=2',{'0':2.0})]:
            r=solve_copos_corner(A.shape[0],A,w)
            if r:
                c=r[0]; print(f'{name} {tag}: c={c:.6f} phi={1/c:.6f} iters={r[3]}')
