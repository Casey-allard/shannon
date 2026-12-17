import numpy as np, itertools
rng=np.random.default_rng(7)
def proj(d):
    U=[]
    for v in itertools.product(range(7),repeat=d):
        if all(x==0 for x in v): continue
        if next(x for x in v if x!=0)!=1: continue
        U.append(v)
    return np.array(U,dtype=np.int32)
def maxhyp(V,U):
    best=0; n=len(V)
    for i in range(0,len(U),1024):
        Ub=U[i:i+1024]; mm=len(Ub)
        vals=(Ub @ V.T)%7
        idx=vals + 7*np.arange(mm,dtype=np.int32)[:,None]
        cnt=np.bincount(idx.ravel(),minlength=7*mm).reshape(mm,7)
        m=int(cnt.max()); best=max(best,m)
    return best
for d,k in [(6,1109),(7,3686)]:
    U=proj(d); print('d',d,'nfun',len(U),flush=True)
    vals=[]
    for t in range(4):
        idx=rng.choice(7**d,k,replace=False)
        V=np.array([[(int(x)//7**j)%7 for j in range(d)] for x in idx],dtype=np.int32)
        vals.append(maxhyp(V,U)); print(' draw',t,vals[-1],flush=True)
    print(' random maxhyp means',np.mean(vals))
