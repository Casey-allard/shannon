"""Exact Z7^6 code utilities for fiber/projection release around M=1120."""
import itertools, pathlib, json, time
import numpy as np
D=6
N=7**D
OFFSETS=list(itertools.product((-1,0,1), repeat=D))
HERE=pathlib.Path(__file__).resolve().parent
BASE=HERE.parents[1]/"common"/"base"/"witness_d6_M1120.json"

def encode(p):
    idx=0
    for x in p: idx=idx*7+x
    return idx

def decode(idx):
    out=[0]*D
    for i in range(D-1,-1,-1):
        out[i]=idx%7; idx//=7
    return tuple(out)

def load_base():
    w=json.loads(BASE.read_text())
    pts=[tuple(p) for p in w["points"]]
    return w,pts

def conflict(p,q):
    # True iff confusable: every coord cyclic dist <=1
    for a,b in zip(p,q):
        d=abs(a-b)%7
        if d not in (0,1,6):
            return False
    return True

def verify_independent(pts):
    """Two exact methods: (a) center bitset closed-neighborhood intersection,
    (b) direct pairwise cyclic Chebyshev."""
    idxs=[encode(p) for p in pts]
    assert len(set(idxs))==len(idxs)
    # method (b) direct vectorized pairwise in chunks
    arr=np.array(pts,dtype=np.int16)
    M=len(pts)
    for st in range(0,M,256):
        blk=arr[st:st+256]
        diff=np.abs(blk[:,None,:].astype(np.int16)-arr[None,:,:].astype(np.int16))
        diff=np.minimum(diff,7-diff)
        cheb=diff.max(axis=2)
        conf=cheb<=1
        rows=np.arange(st,min(st+256,M))
        conf[np.arange(len(rows)),rows]=False
        if conf.any():
            ii,jj=np.nonzero(conf)
            return False,{"method":"direct","conflict":[int(rows[ii[0]]),int(jj[0])]}
    # method (a) box-count on grid 7^6 int32
    arr2=np.zeros((7,)*D,dtype=np.int32)
    idxm=np.ravel_multi_index(tuple(arr[:,j] for j in range(D)),(7,)*D)
    arr2.flat[idxm]=1
    for ax in range(D):
        arr2=arr2+np.roll(arr2,1,axis=ax)+np.roll(arr2,-1,axis=ax)
    vals=arr2.flat[idxm]
    ok=bool(np.all(vals==1))
    return ok,{"method":"box_count","min":int(vals.min()),"max":int(vals.max()),"conflicts":int((vals>1).sum())}
