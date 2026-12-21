import numpy as np, itertools, time
T=4/7
def q_support(M):
    n=len(M); best=(1e9,None,None)
    for r in range(1,n+1):
        for S in itertools.combinations(range(n),r):
            MS=M[np.ix_(S,S)]
            try: x=np.linalg.solve(MS,np.ones(r))
            except np.linalg.LinAlgError: continue
            if np.any(x<=1e-11): continue
            q=1.0/np.sum(x); g=M[:,S]@x
            if np.min(g)<q-1e-8: continue
            if q<best[0]: best=(q,S,x/np.sum(x))
    return best
def q_proj(M,starts=40,iters=1000,seed=1):
    n=len(M); rng=np.random.default_rng(seed)
    cols=[np.ones(n)/n]
    for i in range(min(n,8)):
        e=np.zeros(n); e[i]=1; cols.append(e)
    while len(cols)<starts:
        a=rng.choice([0.2,0.5,1.0,2.0]); cols.append(rng.dirichlet(np.ones(n)*a))
    X=np.array(cols).T
    L=float(np.linalg.eigvalsh(M)[-1])+1e-9
    def proj(Y):
        U=np.sort(Y,axis=0)[::-1]; css=np.cumsum(U,axis=0)
        r=np.arange(1,Y.shape[0]+1)[:,None]
        rho=np.maximum((U>(css-1.0)/r).sum(axis=0)-1,0)
        th=(css[rho,np.arange(Y.shape[1])]-1.0)/(rho+1.0)
        return np.maximum(Y-th[None,:],0)
    for _ in range(iters):
        X=proj(X-(M@X)/L)
    vals=np.einsum('ij,ij->j',X,M@X)
    return float(vals.min()), X[:,np.argmin(vals)]
def strong(A,B):
    n=A.shape[0]; m=B.shape[0]
    Aa=(A+np.eye(n))>0; Bb=(B+np.eye(m))>0
    C=np.kron(Aa,Bb); np.fill_diagonal(C,False); return C.astype(float)
def M_of(A): return np.eye(len(A))+T*A
def cyc(n):
    A=np.zeros((n,n))
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=1
    return A
def comp(A): C=1-A; np.fill_diagonal(C,0); return C
def path(n):
    A=np.zeros((n,n))
    for i in range(n-1): A[i,i+1]=A[i+1,i]=1
    return A
def petersen():
    A=np.zeros((10,10)); 
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=1
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=1
        A[i,5+i]=A[5+i,i]=1
    return A
rng=np.random.default_rng(999)
named=[('C5',cyc(5)),('C7',cyc(7)),('Cbar7',comp(cyc(7))),('K4',np.ones((4,4))-np.eye(4)),('P6',path(6)),('C9',cyc(9)),('Pet',petersen()),('C4',cyc(4)),('K2',np.ones((2,2))-np.eye(2)),('P3',path(3))]
singles={}
for name,A in named:
    q,S,x=q_support(M_of(A))
    singles[name]=(q,A)
    print('single',name,'q',q,'phi',1/q,flush=True)
# random graphs n=4..8
for n in [4,5,6]:
    for i in range(8):
        p=rng.choice([0.2,0.35,0.5,0.65,0.8])
        A=np.zeros((n,n))
        for a in range(n):
            for b in range(a+1,n):
                if rng.random()<p: A[a,b]=A[b,a]=1
        q,S,x=q_support(M_of(A))
        singles[f'R{n}_{i}']=(q,A)
print('computed',len(singles),'singles',flush=True)
# search pairs among named + random smaller n<=6, product optimize with proj
viol=[]
items=list(singles.items())
# prioritize named with all random <=6 and named pairs
for i,(na,(qa,A)) in enumerate(items):
    for nb,(qb,B) in items[i:]:
        n=A.shape[0]*B.shape[0]
        if n>36: continue
        C=M_of(strong(A,B))
        qp,xp=q_proj(C,starts=8,iters=250,seed=7)
        ratio=qp/(qa*qb)
        if ratio<1-1e-9:
            print('VIOLATION?',na,nb,'qp',qp,'prod',qa*qb,'ratio',ratio)
            viol.append((na,nb,qp,qa*qb,ratio,xp))
print('viol count',len(viol))
if viol:
    v=viol[0]; print('best',v[:5])
