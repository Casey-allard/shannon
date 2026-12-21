import numpy as np, itertools, time, sys
from qglob import *
rng=np.random.default_rng(2026)
def rand_graph(n,rng,p=None):
    A=np.zeros((n,n))
    for i in range(n):
        for j in range(i+1,n):
            if rng.random() < (p if p is not None else rng.random()): A[i,j]=A[j,i]=1
    return A
def exact_q(A,t=T):
    M=M_of(A,t); n=len(M); best=1e9; bx=None
    for r in range(1,n+1):
        for S in itertools.combinations(range(n),r):
            MS=M[np.ix_(S,S)]
            try: y=np.linalg.solve(MS,np.ones(r))
            except: continue
            if np.any(y<=1e-10): continue
            q=1/np.sum(y); g=M[:,S]@y
            if np.min(g)<q-1e-8: continue
            if q<best: best=q; bx=y/np.sum(y)
    return best
def optimize(M,n_starts=100,iters=500,seed=3):
    n=len(M); rng=np.random.default_rng(seed)
    cols=[np.ones(n)/n]
    for i in range(min(n,10)):
        e=np.zeros(n); e[i]=1; cols.append(e)
    for _ in range(n_starts):
        mode=rng.integers(4)
        if mode==0: cols.append(rng.dirichlet(np.ones(n)*rng.choice([.1,.3,1.0,3.0])))
        else:
            k=int(rng.integers(2,min(n,12)+1)); S=rng.choice(n,k,replace=False)
            v=np.zeros(n); v[S]=rng.dirichlet(np.ones(k)*rng.choice([.2,.7,2.0])); cols.append(v)
    X=np.array(cols).T; L=float(np.linalg.eigvalsh(M)[-1])+1e-9
    for _ in range(iters): X=proj(X-(M@X)/L)
    vals=np.einsum('ij,ij->j',X,M@X); i=int(np.argmin(vals))
    return float(vals[i]), X[:,i]
# graph set
named={}
def add(name,A): named[name]=A.astype(float)
for n in range(2,10):
    if n in (2,3,4,5,6,7,8,9): add(f'C{n}',cyc(n))
for n in range(2,8): add(f'P{n}',np.array([[0,0]+[0]*0],float) if n==1 else np.array([[1 if abs(i-j)==1 else 0 for j in range(n)] for i in range(n)],float))
for n in range(2,6): add(f'K{n}',np.ones((n,n))-np.eye(n))
add('Cbar7',comp(cyc(7))); add('Pet',np.array([[int((0<i<5 and abs(i-j)%5 in (1,4) and (i<5)==(j<5)) or (i<5 and j==i+5) or (j<5 and i==j+5)) for j in range(10)] for i in range(10)],float))
# fix petersen simple
def pet():
    A=np.zeros((10,10))
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=1; A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=1; A[i,5+i]=A[5+i,i]=1
    return A
named['Pet']=pet()
singles={}
t0=time.time()
for name,A in named.items():
    if len(A)<=10: singles[name]=exact_q(A)
print('singles',len(singles),'time',round(time.time()-t0,2),flush=True)
viol=[]
keys=list(named)
seen=set()
for i,na in enumerate(keys):
    for nb in keys[i:]:
        A,B=named[na],named[nb]
        if len(A)*len(B)>64: continue
        key=tuple(sorted((na,nb)))
        C=M_of(strong(A,B))
        q,x=optimize(C,n_starts=70,iters=450,seed=11+i*len(keys)+keys.index(nb))
        qa,qb=singles[na],singles[nb]
        if q < qa*qb*(1-1e-9):
            print('VIOLATION',na,nb,'q',q,'qGqH',qa*qb,'ratio',q/(qa*qb),flush=True)
            viol.append((na,nb,q,qa*qb,x))
print('done named pairs, violations',len(viol),'time',round(time.time()-t0,2),flush=True)
# random graphs n=4,5,6: 10 each, pairs within same size and with named C5,C7,Cbar7
rnd=[]
for n in [4,5,6]:
    for k in range(10):
        A=rand_graph(n,rng); name=f'R{n}_{k}'; named[name]=A; singles[name]=exact_q(A); rnd.append(name)
print('random singles done',time.time()-t0,flush=True)
for a in rnd:
    for b in keys+[r for r in rnd if r>=a]:
        A,B=named[a],named[b]
        if len(A)*len(B)>49: continue
        C=M_of(strong(A,B)); q,x=optimize(C,n_starts=60,iters=400,seed=99)
        qa,qb=singles[a],singles[b]
        if q < qa*qb*(1-1e-9):
            print('VIOLATION',a,b,'q',q,'qGqH',qa*qb,'ratio',q/(qa*qb),flush=True)
            viol.append((a,b,q,qa*qb,x))
            sys.exit(0)
print('done all, violations',len(viol),'time',round(time.time()-t0,2),flush=True)
