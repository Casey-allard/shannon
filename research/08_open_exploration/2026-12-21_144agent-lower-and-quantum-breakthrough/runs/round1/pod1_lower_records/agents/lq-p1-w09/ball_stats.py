import itertools, numpy as np, common
D6=6; N=7**6; W=(7**np.arange(D6)).astype(np.int64)
OFFS=np.array(list(itertools.product((-1,0,1),repeat=D6)),dtype=np.int64)
DIG=np.empty((N,D6),dtype=np.int8)
for j in range(D6): DIG[:,j]=(np.arange(N)//(7**j))%7
def nbrs(v): return (((DIG[v].astype(np.int64)+OFFS)%7)@W)
pts=common.load_seed(6); idx=[int(v) for v in common.point_index(pts,6)]
count=np.zeros(N,dtype=np.int16)
for v in idx: count[nbrs(v)]+=1
rng=np.random.default_rng(0)
# pick random vertices with various counts
for maxc in [2,3,4,5,6,8,10,15,20]:
    cands=np.nonzero(count==maxc)[0]
    if len(cands)==0: continue
    sizes=[]
    sample=rng.choice(cands,size=min(30,len(cands)),replace=False)
    for v in sample:
        nb=nbrs(v)
        R=[int(x) for x in nb if count[x]>0 and x in set(idx)]
        # decrement
        for r in R: count[nbrs(r)]-=1
        free=int((count==0).sum())
        sizes.append((len(R),free))
        for r in R: count[nbrs(r)]+=1
    print("count==",maxc,"n=",len(cands)," (|R|,free): min/median/max", min(s[1] for s in sizes), sorted(s[1] for s in sizes)[len(sizes)//2], max(s[1] for s in sizes), " examples",sizes[:5])
