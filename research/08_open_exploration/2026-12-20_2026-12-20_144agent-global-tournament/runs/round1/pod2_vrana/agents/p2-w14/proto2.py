import numpy as np, itertools, math
from scipy.optimize import linprog

def cycle(n):
    A=np.zeros((n,n),bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def complement(A):
    n=A.shape[0]; C=~A.copy(); np.fill_diagonal(C,False); return C

def dist_classes(n,A):
    out=[]
    for k in range(1,n//2+1):
        out.append((k,bool(A[0,k])))
    return out

def exact_min_simplex(M, tol=1e-12):
    """Global min of x^T M x over {x>=0, sum x=1} by enumerating KKT supports (n<=10)."""
    N=M.shape[0]; best=np.inf; bestx=None
    for r in range(1,N+1):
        for S in itertools.combinations(range(N),r):
            S=list(S)
            MS=M[np.ix_(S,S)]
            ones=np.ones(r)
            try:
                sol=np.linalg.solve(MS,ones)
            except np.linalg.LinAlgError:
                continue
            den=ones@sol
            if abs(den)<1e-14: continue
            xS=sol/den
            if np.any(xS < -1e-9): continue
            xS=np.maximum(xS,0); xS/=xS.sum()
            x=np.zeros(N); x[S]=xS
            val=float(x@M@x)
            if val<best: best=val; bestx=x.copy()
    return best,bestx

def solve_copos_corner(n, A, weights, verbose=False):
    classes=dist_classes(n,A); p=len(classes)
    bfree=[i for i,(k,isedge) in enumerate(classes) if isedge]
    nv=2+len(bfree)
    w0=weights.get('0',1.0); wd=weights.get('d',1.0); we=weights.get('edge',1.0); wn=weights.get('nonedge',1.0)
    def build_M(v):
        a,d=v[0],v[1]; bs=np.zeros(p)
        for t,idx in enumerate(bfree): bs[idx]=v[2+t]
        M=np.zeros((n+1,n+1)); M[0,0]=1.0
        for i in range(1,n+1):
            M[0,i]=M[i,0]=w0*a; M[i,i]=wd*d
            for j in range(i+1,n+1):
                k=min((j-i)%n,(i-j)%n); k=k if k<=n//2 else n-k
                idx=k-1
                w=we if classes[idx][1] else wn
                M[i,j]=M[j,i]=w*bs[idx]
        return M
    def cut_coef(x):
        coef=np.zeros(nv)
        coef[0]+= w0*2*x[0]*x[1:].sum()
        coef[1]+= wd*float((x[1:]**2).sum())
        for t,idx in enumerate(bfree):
            k=classes[idx][0]; w=we if classes[idx][1] else wn
            s=0.0
            for i in range(1,n+1):
                for j in range(i+1,n+1):
                    kk=min((j-i)%n,(i-j)%n); kk=kk if kk<=n//2 else n-kk
                    if kk==k: s+=2*x[i]*x[j]
            coef[2+t]+=w*s
        return coef
    cuts=[]
    for it in range(300):
        A_ub=np.array([-cut_coef(x) for x in cuts]) if cuts else None
        b_ub=np.array([x[0]*x[0] for x in cuts]) if cuts else None
        res=linprog(np.array([2.0,1.0]+[0.0]*len(bfree)), A_ub=A_ub, b_ub=b_ub,
                    bounds=[(-20,20)]*nv, method='highs')
        if not res.success:
            return None
        v=res.x; c=-(2*v[0]+v[1]); M=build_M(v)
        minval,mx=exact_min_simplex(M)
        if minval>=-1e-9:
            return float(c), v, M, it+1
        cuts.append(mx)
    return None

if __name__=='__main__':
    for name,A in [('C5',cycle(5)),('C7',cycle(7)),('C7b',complement(cycle(7)))]:
        for tag,w in [('all1',{}),('edge2',{'edge':2.0}),('edge0.5',{'edge':0.5}),('row0=0.5',{'0':0.5}),('row0=2',{'0':2.0}),('diag2',{'d':2.0}),('diag0.5',{'d':0.5})]:
            r=solve_copos_corner(A.shape[0],A,w)
            if r:
                c=r[0]; print(f'{name} {tag}: c={c:.6f} phi={1/c:.6f} iters={r[3]}')
            else: print(name,tag,'FAIL')
