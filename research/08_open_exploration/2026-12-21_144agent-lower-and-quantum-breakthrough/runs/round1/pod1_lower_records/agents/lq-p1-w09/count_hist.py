import itertools, numpy as np, common
D6=6; N=7**6; W=(7**np.arange(D6)).astype(np.int64)
OFFS=np.array(list(itertools.product((-1,0,1),repeat=D6)),dtype=np.int64)
DIG=np.empty((N,D6),dtype=np.int8)
for j in range(D6): DIG[:,j]=(np.arange(N)//(7**j))%7
def nbrs(v): return (((DIG[v].astype(np.int64)+OFFS)%7)@W)
pts=common.load_seed(6); idx=[int(v) for v in common.point_index(pts,6)]
count=np.zeros(N,dtype=np.int16)
for v in idx: count[nbrs(v)]+=1
hist=np.bincount(count.astype(np.int64))
print("count histogram 0..30:", hist[:31].tolist())
print("min count excluding S:", count[count>1].min() if (count>1).any() else None, "num count==0",hist[0])
print("N",N,"M",len(idx),"sumcount",int(count.sum()),"=M*729?",len(idx)*729)
np.save("output/count_seed.npy", count)
