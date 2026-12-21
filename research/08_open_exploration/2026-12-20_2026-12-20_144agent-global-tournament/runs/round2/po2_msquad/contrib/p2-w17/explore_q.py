import numpy as np, itertools, math, sys
from scipy.optimize import minimize
T=4/7
def q_support(M):
    n=len(M); best=(1e9,None,None)
    for r in range(1,n+1):
        for S in itertools.combinations(range(n),r):
            MS=M[np.ix_(S,S)]
            try:
                x=np.linalg.solve(MS,np.ones(r))
            except np.linalg.LinAlgError:
                continue
            if np.any(x<=1e-10): continue
            q=1.0/np.sum(x)
            g=M[:,S]@x
            if np.min(g)<q-1e-8: continue
            if q<best[0]: best=(q,S,x/np.sum(x))
    return best
def q_proj(M,starts=80,iters=3000,seed=1):
    n=len(M)
    rng=np.random.default_rng(seed)
    X=[]
    X.append(np.ones(n)/n)
    for i in range(n):
        e=np.zeros(n); e[i]=1; X.append(e)
    for _ in range(starts):
        X.append(rng.dirichlet(np.ones(n)*rng.choice([0.3,1.0,3.0])))
    X=np.array(X).T
    L=float(np.linalg.eigvalsh(M)[-1])+1e-9
    def proj(Y):
        U=np.sort(Y,axis=0)[::-1]; css=np.cumsum(U,axis=0)
        r=np.arange(1,Y.shape[0]+1)[:,None]
        cond=U>(css-1.0)/r
        rho=np.maximum(cond.sum(axis=0)-1,0)
        th=(css[rho,np.arange(Y.shape[1])]-1.0)/(rho+1.0)
        return np.maximum(Y-th[None,:],0)
    for it in range(iters):
        X=proj(X-(M@X)/L)
    vals=np.einsum('ij,ij->j',X,M@X)
    i=int(np.argmin(vals))
    return float(vals[i]), X[:,i]
def strong(A,B):
    n=A.shape[0]; m=B.shape[0]
    Aa=(A+np.eye(n))>0; Bb=(B+np.eye(m))>0
    M=np.kron(Aa,Bb); np.fill_diagonal(M,False); return M.astype(float)
def M_of(A): return np.eye(len(A))+T*A
def rand_graph(n,rng,p=None):
    A=np.zeros((n,n))
    for i in range(n):
        for j in range(i+1,n):
            if rng.random() < (p if p is not None else rng.random()):
                A[i,j]=A[j,i]=1
    return A
rng=np.random.default_rng(123)
graphs=[]
# named small graphs
def cyc(n):
    A=np.zeros((n,n))
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=1
    return A
def complete(n): return np.ones((n,n))-np.eye(n)
def empty(n): return np.zeros((n,n))
graphs += [('K2',complete(2)),('Kbar2',empty(2)),('K3',complete(3)),('P3',np.array([[0,1,0],[1,0,1],[0,1,0]],float)),('Kbar3',empty(3)),('C4',cyc(4)),('C5',cyc(5)),('Kbar4',empty(4))]
for n in [4,5]:
    for i in range(12):
        graphs.append((f'R{n}_{i}',rand_graph(n,rng)))
# compute q single
qs={}
for name,A in graphs:
    if len(A)<=10:
        q,S,x=q_support(M_of(A))
    else:
        q,x=q_proj(M_of(A)); S=None
    qs[name]=(q,A)
print('singles:')
for name,(q,A) in qs.items(): print(name,round(q,6),'phi',round(1/q,6))
# test pairs with product size <= 12 exact
print('pairs:')
viol=[]
names=[n for n,A in graphs if len(A)<=5]
for i,a in enumerate(names):
    for b in names[i:]:
        A=qs[a][1]; B=qs[b][1]
        C=strong(A,B); n=len(C)
        if n<=12:
            qab,S,x=q_support(M_of(C))
        else:
            continue
        ratio=qab/(qs[a][0]*qs[b][0])
        if ratio < 1-1e-8:
            viol.append((a,b,qab,qs[a][0],qs[b][0],ratio,S))
print('violations exact <=12:',viol[:20], 'count',len(viol))
