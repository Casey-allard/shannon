"""Candidate counts for two-adjacent-5D-layer bands along each coordinate."""
import itertools
import numpy as np
import common
OFFS = np.array(list(itertools.product((-1,0,1), repeat=6)), dtype=np.int64)
pts = common.load_seed(6)
count = np.zeros((7,)*6, dtype=np.int16)
allpos = (pts[:,None,:] + OFFS[None,:,:]) % 7
flat = np.ravel_multi_index(tuple(allpos.reshape(-1,6).T), (7,)*6)
np.add.at(count.reshape(-1), flat, 1)
for j in range(6):
    for c in range(7):
        c2=(c+1)%7
        mask = (pts[:,j]==c)|(pts[:,j]==c2)
        cpts=pts[mask]; cur=int(mask.sum())
        if len(cpts):
            pos=(cpts[:,None,:]+OFFS[None,:,:])%7
            fl=np.ravel_multi_index(tuple(pos.reshape(-1,6).T),(7,)*6)
            np.add.at(count.reshape(-1),fl,-1)
        idx=[np.array([c,c2]) if k==j else np.arange(7) for k in range(6)]
        sub=count[np.ix_(*idx)]
        cand=int((sub==0).sum())
        if len(cpts):
            np.add.at(count.reshape(-1),fl,1)
        print(f"coord {j} pair ({c},{c2}): cur {cur:4d} cand {cand:5d}")
