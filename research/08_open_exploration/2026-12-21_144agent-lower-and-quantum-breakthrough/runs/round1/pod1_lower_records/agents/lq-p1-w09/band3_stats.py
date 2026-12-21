import itertools
import numpy as np
import common
OFFS=np.array(list(itertools.product((-1,0,1),repeat=6)),dtype=np.int64)
pts=common.load_seed(6)
count=np.zeros((7,)*6,dtype=np.int16)
allpos=(pts[:,None,:]+OFFS[None,:,:])%7
flat=np.ravel_multi_index(tuple(allpos.reshape(-1,6).T),(7,)*6)
np.add.at(count.reshape(-1),flat,1)
for j in range(6):
    row=[]
    for c in range(7):
        vals=[c,(c+1)%7,(c+2)%7]
        vm=np.isin(pts[:,j],vals); cpts=pts[vm]; cur=int(vm.sum())
        pos=(cpts[:,None,:]+OFFS[None,:,:])%7
        fl=np.ravel_multi_index(tuple(pos.reshape(-1,6).T),(7,)*6)
        np.add.at(count.reshape(-1),fl,-1)
        sub=count[np.ix_(*([np.array(vals)] if j==0 else [np.arange(7)])+[np.arange(7)]*5)] if False else None
        idx=[np.array(vals) if k==j else np.arange(7) for k in range(6)]
        cc=int((count[np.ix_(*idx)]==0).sum())
        np.add.at(count.reshape(-1),fl,1)
        row.append((cur,cc))
    print("coord",j,":", " ".join(f"{a}/{b}" for a,b in row))
