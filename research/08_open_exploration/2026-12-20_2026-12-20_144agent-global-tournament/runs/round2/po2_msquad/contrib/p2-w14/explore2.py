import numpy as np, itertools, time
from fractions import Fraction as F

t=4/7

def graph_from_edges(n,edges):
    A=np.zeros((n,n),bool)
    for i,j in edges: A[i,j]=A[j,i]=True
    return A

def canon(A):
    n=A.shape[0]; best=None
    for perm in itertools.permutations(range(n)):
        idx=list(perm)
        B=A[np.ix_(idx,idx)]
        key=tuple(int(B[i,j]) for i in range(n) for j in range(i+1,n))
        if best is None or key<best: best=key
    return best

def all_graphs(n):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    seen={}
    for mask in range(1<<len(pairs)):
        ed=[pairs[k] for k in range(len(pairs)) if mask>>k&1]
        A=graph_from_edges(n,ed)
        c=canon(A)
        if c not in seen: seen[c]=A
    return list(seen.values())

def is_connected(A):
    n=A.shape[0]; 
    if n<=1: return True
    seen={0}; st=[0]
    while st:
        v=st.pop()
        for u in range(n):
            if A[v,u] and u not in seen: seen.add(u); st.append(u)
    return len(seen)==n

def strong_product(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A.astype(int)|np.eye(n,dtype=int), B.astype(int)|np.eye(m,dtype=int))
    np.fill_diagonal(M,0)
    return M.astype(bool)

def q_support(A):
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float)
    best=np.inf; bestS=None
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
            if val<best: best=val; bestS=S
    return best,bestS

def q_fw(A, starts=None, nstarts=25, seed=0, maxiter=500):
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float)
    rng=np.random.RandomState(seed)
    if starts is None:
        starts=[np.eye(n)[i] for i in range(n)]+[np.ones(n)/n]
        for _ in range(nstarts): starts.append(rng.dirichlet(np.ones(n)*0.4))
    best=np.inf; bestx=None
    for x0 in starts:
        x=np.asarray(x0,float).copy()
        for it in range(maxiter):
            g=M@x
            j=int(np.argmin(g))
            d=-x.copy(); d[j]+=1.0
            den=float(d@M@d)
            if den>1e-18: step=min(1.0,max(0.0,-float(x@M@d)/den))
            else: step=1.0 if g@d<0 else 0.0
            x=x+step*d
            if step<1e-13: break
        val=float(x@M@x)
        if val<best: best=val; bestx=x.copy()
    return best,bestx

if __name__=='__main__':
    graphs=[]
    for n in range(1,5):
        for A in all_graphs(n):
            if is_connected(A):
                q,S=q_support(A)
                graphs.append((n,A,q,S))
                print('n',n,'edges',int(A.sum()//2),'q',round(q,6),'support',S)
    print('total connected graphs n<=4:',len(graphs))
    # pair screen
    t0=time.time()
    viol=[]
    for i in range(len(graphs)):
        for j in range(i,len(graphs)):
            n1,A,q1,_=graphs[i]; n2,B,q2,_=graphs[j]
            if n1*n2>18: continue
            P=strong_product(A,B)
            # starts: uniform, vertices, products of optimal supports obtained by q_fw on factors
            qP,xP=q_fw(P,nstarts=15,seed=i*100+j,maxiter=300)
            if qP < q1*q2 - 1e-10:
                viol.append((i,j,qP,q1*q2,qP/(q1*q2)))
                print('VIOLATION?',n1,int(A.sum()//2),n2,int(B.sum()//2),'qP',qP,'prod',q1*q2,'ratio',qP/(q1*q2))
    print('pairs checked, violations:',len(viol),'time',time.time()-t0)
