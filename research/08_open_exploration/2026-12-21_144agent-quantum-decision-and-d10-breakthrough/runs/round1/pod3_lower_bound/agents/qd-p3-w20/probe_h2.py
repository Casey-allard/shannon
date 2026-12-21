import numpy as np, random, time, json, sys
N=7**5
offs=[o for o in np.ndindex(3,3,3,3,3)]
coords=np.indices((7,7,7,7,7)).reshape(5,-1).T.astype(np.int8)  # (16807,5)
# neighborhood index arrays: for each v, list 243 neighbor indices
neigh=np.zeros((N,243),dtype=np.int32)
for i,o in enumerate(offs):
    delta=np.array(o)-1
    c=(coords+delta)%7
    idx=np.zeros(N,dtype=np.int64)
    for k in range(5): idx=idx*7+c[:,k]
    neigh[:,i]=idx
def greedy(seed):
    rng=np.random.default_rng(seed)
    order=rng.permutation(N)
    forb=np.zeros(N,dtype=bool)
    sel0=[]; sel1=[]
    # alternate: fill layer0 then layer1? general greedy over pair vertices where adding forbids both.
    # choose layer randomly weight?
    for v in order:
        if not forb[v]:
            sel0.append(int(v))
            forb[neigh[v]]=True
    # layer1: points not forbidden
    cand=np.flatnonzero(~forb)
    rng.shuffle(cand)
    forb2=np.zeros(N,dtype=bool)
    for v in cand:
        if not forb2[v]:
            sel1.append(int(v)); forb2[neigh[v]]=True
    return sel0,sel1
best=(0,None)
t0=time.time()
for s in range(30):
    a,b=greedy(s)
    if len(a)+len(b)>best[0]: best=(len(a)+len(b),(len(a),len(b))); print("seed",s,"best",best,flush=True)
print("done",time.time()-t0,best)
