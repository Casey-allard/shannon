"""Full blocker-set maps for all outside vertices of factor seeds d4..d7."""
import json, pickle, time, sys
from pathlib import Path
from collections import defaultdict
import numpy as np
from common import load_seeds
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"

def offsets(d):
    return np.array(np.meshgrid(*([np.array([-1,0,1],dtype=np.int8)]*d),indexing='ij')).reshape(d,-1).T.astype(np.int8)

def box_sum(occ):
    out=occ.astype(np.int32)
    for ax in range(occ.ndim):
        out=out+np.roll(out,1,axis=ax)+np.roll(out,-1,axis=ax)
    return out

def build(d,pts):
    t0=time.time()
    occ=np.zeros((7,)*d,dtype=np.int8)
    for p in pts: occ[p]=1
    cnt=box_sum(occ)
    off=offsets(d)
    powers=(7**np.arange(d-1,-1,-1,dtype=np.int64))
    outside=(occ==0).reshape(-1)
    cb=defaultdict(list)
    arr=np.array(pts,dtype=np.int16)
    for s in range(len(pts)):
        nb=((arr[s][None,:]+off)%7)
        flat=nb@powers
        vals=flat[outside[flat]]
        for v in vals.tolist():
            cb[int(v)].append(s)
    groups=defaultdict(list)
    # precompute coords for flat index via unravel? vectorized:
    for v,ls in cb.items():
        coords=tuple(int((v//int(7**(d-1-i)))%7) for i in range(d))
        # verify coordinate recover
        groups[tuple(sorted(ls))].append(coords)
    res={"d":d,"M":len(pts),"num_outside":int(outside.sum()),"num_groups":len(groups),
         "num_incidence":sum(len(ls) for ls in cb.values()),"time_s":round(time.time()-t0,1)}
    print(json.dumps(res),flush=True)
    with open(OUT/f"factor_fullpools_d{d}.pkl","wb") as f:
        pickle.dump({"d":d,"M":len(pts),"pts":[list(p) for p in pts],"groups":dict(groups)},f)
    return res

if __name__=="__main__":
    seeds=load_seeds()
    ds=[int(x) for x in sys.argv[1:]] or [4,5,6,7]
    for d in ds:
        build(d,seeds[d])
