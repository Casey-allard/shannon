import numpy as np, itertools
from scipy.optimize import linprog

def cycle(n):
    A=np.zeros((n,n),bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def complement(A):
    n=A.shape[0]; C=~A.copy(); np.fill_diagonal(C,False); return C
def dist_classes(n,A):
    return [(k,bool(A[0,k])) for k in range(1,n//2+1)]

def exact_min_simplex(M, tol=1e-11):
    N=M.shape[0]; best=np.inf; bestx=None
    for r in range(1,N+1):
        for S in itertools.combinations(range(N),r):
            S=list(S); MS=M[np.ix_(S,S)]; ones=np.ones(r)
            try: sol=np.linalg.solve(MS,ones)
            except np.linalg.LinAlgError: continue
            den=ones@sol
            if abs(den)<1e-14: continue
            xS=sol/den
            if np.any(xS < -1e-9): continue
            xS=np.maximum(xS,0); xS/=xS.sum()
            x=np.zeros(N); x[S]=xS; val=float(x@M@x)
            if val<best: best=val; bestx=x.copy()
    return best,bestx

def solve(n,A,weights,free_nonedge=True,verbose=False,maxit=80):
    classes=dist_classes(n,A); p=len(classes)
    bfree=[i for i,(k,isedge) in enumerate(classes) if (isedge or free_nonedge)]
    nv=2+len(bfree)
    w0=weights.get('0',1.0); wd=weights.get('d',1.0); we=weights.get('edge',1.0); wn=weights.get('nonedge',1.0)
    def build(v):
        a,d=v[0],v[1]; bs=np.zeros(p)
        for t,idx in enumerate(bfree): bs[idx]=v[2+t]
        M=np.zeros((n+1,n+1)); M[0,0]=1.0
        for i in range(1,n+1):
            M[0,i]=M[i,0]=a; M[i,i]=d
            for j in range(i+1,n+1):
                k=min((j-i)%n,(i-j)%n); k=k if k<=n//2 else n-k
                idx=k-1; M[i,j]=M[j,i]=bs[idx]
        W=np.zeros_like(M); W[0,0]=1.0
        for i in range(1,n+1):
            W[0,i]=W[i,0]=w0; W[i,i]=wd
            for j in range(i+1,n+1):
                k=min((j-i)%n,(i-j)%n); k=k if k<=n//2 else n-k
                W[i,j]=W[j,i]=we if classes[k-1][1] else wn
        return M, W*M
    def cut_coef(x):
        coef=np.zeros(nv)
        # linear coeff of x^T (W o M) x in v, with M00=1 constant term w00*x0^2= x0^2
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
    for it in range(maxit):
        A_ub=np.array([-cut_coef(x) for x in cuts]) if cuts else None
        b_ub=np.array([x[0]*x[0] for x in cuts]) if cuts else None
        res=linprog(np.array([2.0,1.0]+[0.0]*len(bfree)), A_ub=A_ub,b_ub=b_ub,bounds=[(-30,30)]*nv,method='highs')
        if not res.success: return None
        v=res.x; c=-(2*v[0]+v[1]); M,Mw=build(v)
        minval,mx=exact_min_simplex(Mw)
        if minval>=-1e-6:
            return float(c),v,it+1,M,Mw,minval
        cuts.append(mx)
    return None

if __name__=='__main__':
    import sys
    patterns=[('all1',{}),('w0=1,wd=1,we=1,wn=1',{'0':1,'d':1,'edge':1,'nonedge':1}),
              ('wn=0.2',{'nonedge':0.2}),('wn=3',{'nonedge':3.0}),('wn=-1',{'nonedge':-1.0}),
              ('w0=0.7',{'0':0.7}),('we=2',{'edge':2.0}),('we=-1',{'edge':-1.0})]
    for name,A in [('C5',cycle(5)),('C7',cycle(7)),('C7b',complement(cycle(7)))]:
        for tag,w in patterns:
            r=solve(A.shape[0],A,w)
            if r:
                c=r[0]; print(f'{name} {tag}: c={c:.6f} phi={1/c:.6f} iters={r[2]} M00={r[4][0,0]:.3f}',flush=True)
            else: print(name,tag,'FAIL',flush=True)
