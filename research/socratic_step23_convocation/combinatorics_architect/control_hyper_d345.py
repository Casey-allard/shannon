import numpy as np, itertools, collections
rng=np.random.default_rng(1)
def proj_points(d):
    pts=[]
    for v in itertools.product(range(7),repeat=d):
        if all(x==0 for x in v): continue
        if next(x for x in v if x!=0)!=1: continue
        pts.append(v)
    return np.array(pts,dtype=np.int16)
def maxhyp(V, U):
    best=0
    for i in range(0,len(U),512):
        vals=(U[i:i+512] @ V.T) % 7
        for r in range(vals.shape[0]):
            m=int(np.bincount(vals[r],minlength=7).max())
            if m>best: best=m
    return best
for d,k in [(3,33),(4,108),(5,367)]:
    U=proj_points(d); print('d',d,'nfun',len(U))
    mins=[]
    for t in range(8):
        V=np.array(rng.choice(7**d, k, replace=False))
        V=np.array([[(x//7**j)%7 for j in range(d)][::-1] for x in V],dtype=np.int16)
        mins.append(maxhyp(V,U))
    print(' random k-subset maxhyp', mins, 'mean',np.mean(mins))
