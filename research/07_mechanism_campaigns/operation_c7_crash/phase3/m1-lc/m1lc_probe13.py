import numpy as np, itertools, math, time

def canon(nv, edges):
    # edges: list ints bitmask over all pairs
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    best=None
    for perm in itertools.permutations(range(nv)):
        m=0
        for k,(i,j) in enumerate(pairs):
            a,b=perm[i],perm[j]
            if a>b: a,b=b,a
            idx=pairs.index((a,b))
            if edges>>k & 1: m|=1<<idx
        if best is None or m<best: best=m
    return best

def all_graphs(nv):
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    reps={}
    for mask in range(1<<len(pairs)):
        c=canon(nv,mask)
        reps.setdefault(c,mask)
    return reps

def make_W(nv,mask,s):
    pairs=[(i,j) for i in range(nv) for j in range(i+1,nv)]
    A=np.zeros((nv,nv))
    for k,(i,j) in enumerate(pairs):
        if mask>>k & 1: A[i,j]=A[j,i]=1
    return np.eye(nv)+s*A

def exhaustive_m2(W2):
    N=W2.shape[0]
    best=1e9; bestmask=0
    for k in range(1,N+1):
        combs=np.array(list(itertools.combinations(range(N),k)),dtype=np.int16) # could be huge: C(16,8)=12870
        Ws=W2[combs[:,:,None],combs[:,None,:]]
        try:
            us=np.linalg.solve(Ws,np.ones((len(combs),k,1)))[:,:,0]
        except np.linalg.LinAlgError:
            # fallback loop
            continue
        ss=us.sum(1)
        ok=(ss>0)
        ms=np.where(ok,1.0/np.where(ok,ss,1),np.inf)
        ps=ms[:,None]*us
        pos=np.all(ps>-1e-11,axis=1)
        # KKT: W2[:,S] @ p >= m ; do for candidates where m is below best (only)
        cand=np.where(ok&pos&(ms<best))[0]
        for ci in cand:
            S=combs[ci]; p=ps[ci]; mm=ms[ci]
            if (W2[:,S]@p).min() < mm-1e-9: continue
            if mm<best: best=mm; bestmask=S.tolist()
    return best,bestmask

# check timing/accuracy on a graph
reps=all_graphs(4)
print('num iso classes nv=4:',len(reps))
t0=time.time()
sgrid=np.linspace(0.15,0.95,9)
viol=0
for ci,mask in enumerate(reps.values()):
    logs=[]
    for s in sgrid:
        W=make_W(4,mask,s); W2=np.kron(W,W)
        b,bm=exhaustive_m2(W2)
        logs.append(math.log(b))
    logs=np.array(logs)
    # concavity: second differences <=0
    sec=np.diff(logs,2)
    if sec.max()>1e-8:
        viol+=1
        print('VIOL? class',ci,'mask',mask,'secmax',sec.max(),'sgrid',sgrid[np.argmax(sec)+1])
print('nv4 exhaustive done',time.time()-t0,'viol',viol)
