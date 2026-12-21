import itertools, math, time
from fractions import Fraction as F
import numpy as np
from probe_exact import q_exact_support, strong

def canon(n, mask):
    # mask over upper triangle pairs (i<j) in order
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    best=None
    for p in itertools.permutations(range(n)):
        # new edge (p[i],p[j]) from old (i,j) if i<j
        m=0
        for idx,(i,j) in enumerate(pairs):
            if (mask>>idx)&1:
                a,b=sorted((p[i],p[j]))
                # find index in pairs
                m |= 1<<pairs.index((a,b))
        if best is None or m<best: best=m
    return best

def all_unlabeled(n):
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    seen={}
    for mask in range(1<<len(pairs)):
        c=canon(n,mask)
        if c not in seen:
            A=[[False]*n for _ in range(n)]
            for idx,(i,j) in enumerate(pairs):
                if (c>>idx)&1:
                    A[i][j]=A[j][i]=True
            seen[c]=A
    return list(seen.values())

def proj_simplex_batch(Y):
    U=np.sort(Y,axis=0)[::-1]; css=np.cumsum(U,axis=0)
    r=np.arange(1,Y.shape[0]+1)[:,None]
    cond=U>(css-1.0)/r
    rho=np.maximum(cond.sum(axis=0)-1,0)
    theta=(css[rho,np.arange(Y.shape[1])]-1.0)/(rho+1.0)
    return np.maximum(Y-theta[None,:],0.0)

def q_float(A, starts=12, iters=800, seed=1, extra_starts=None):
    n=len(A); t=4/7
    M=np.eye(n)+t*np.array(A,dtype=float)
    rng=np.random.default_rng(seed)
    cols=[np.ones(n)/n]
    for i in range(min(n,5)):
        v=np.zeros(n); v[i]=1.0; cols.append(v)
    if extra_starts is not None:
        cols.extend(extra_starts)
    while len(cols)<starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X=np.stack(cols[:max(starts,len(cols))],axis=1)
    L=float(np.linalg.eigvalsh(M)[-1])+1e-12
    prev=None
    for it in range(iters):
        Xn=proj_simplex_batch(X-(M@X)/L)
        if it%25==0:
            if prev is not None and np.max(np.abs(Xn-X))<1e-13:
                X=Xn; break
            prev=X.copy()
        X=Xn
    vals=np.einsum('ij,ij->j',X,M@X)
    j=int(np.argmin(vals))
    return float(vals[j]),X[:,j]

if __name__=="__main__":
    t0=time.time()
    graphs={}
    for n in range(1,6):
        gs=all_unlabeled(n); graphs[n]=gs
        print("n",n,"unlabeled",len(gs))
    # exact q for all <=5 graphs
    data={}
    sing=0
    for n in range(1,6):
        for gi,A in enumerate(graphs[n]):
            q,x,S,s=q_exact_support(A)
            if s: sing+=1
            data[(n,gi)]={"A":A,"q":q,"x":x,"S":S}
    print("exact q computed; singular supports total",sing,"time",time.time()-t0)
    # tight graphs q=1/alpha (compute alpha brute force)
    def alpha(A):
        n=len(A); best=0
        for m in range(1<<n):
            ok=True
            for i in range(n):
                if (m>>i)&1:
                    for j in range(i+1,n):
                        if (m>>j)&1 and A[i][j]: ok=False; break
                if not ok: break
            if ok: best=max(best,bin(m).count("1"))
        return best
    tight=[]
    for key,d in data.items():
        al=alpha(d["A"]); d["alpha"]=al; d["tight"]=(d["q"]==F(1,al))
        if d["tight"] and key[0]>=2: tight.append(key)
        if key[0]>=2 and not d["tight"]:
            pass
    print("tight graphs q=1/alpha:",[(k,data[k]['alpha']) for k in tight])
    # print q values for n=5 non-tight
    # pairwise screen: use all graphs n=2..5 => 2+4+11+34=51; pairs 2601
    keys=[k for k in data if k[0]>=2]
    pairs=[(keys[i],keys[j]) for i in range(len(keys)) for j in range(i,len(keys))]
    worst=[]
    t0=time.time()
    for idx,(k1,k2) in enumerate(pairs):
        A=data[k1]["A"]; q1=float(data[k1]["q"])
        B=data[k2]["A"]; q2=float(data[k2]["q"])
        P=strong(A,B)
        qp,xp=q_float(P,starts=6,iters=150,seed=42)
        ratio=qp/(q1*q2)
        worst.append((ratio,k1,k2,qp,q1*q2))
        if (idx+1)%100==0:
            print("progress",idx+1,"/",len(pairs),"elapsed",round(time.time()-t0,1),flush=True)
    worst.sort(key=lambda z:z[0])
    print("pairs tested",len(worst),"screen time",time.time()-t0)
    for row in worst[:25]: print(row)
    viol=[r for r in worst if r[0]<1-1e-7]
    print("num violations below 1-1e-7",len(viol))
