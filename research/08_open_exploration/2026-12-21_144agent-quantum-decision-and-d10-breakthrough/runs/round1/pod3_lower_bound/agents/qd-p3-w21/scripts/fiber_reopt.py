"""Exact 1D-fiber (fix d-1 coordinates) re-optimization and maximality/cavity
audit for every factor seed d=2..8. All arithmetic exact int."""
import json, time, itertools
from pathlib import Path
import numpy as np
from common import load_seeds, ROOT, PRIOR
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"

def box_sum(occ):
    out=occ.astype(np.int32)
    for ax in range(occ.ndim):
        out=out+np.roll(out,1,axis=ax)+np.roll(out,-1,axis=ax)
    return out

def max_ind_c7(allowed_mask):
    # allowed_mask 7-bit; max subset with pairwise cyclic distance >=2
    best=0; bestmask=0
    for sub in range(128):
        if sub & ~allowed_mask: continue
        ok=True; cnt=0
        for a in range(7):
            if (sub>>a)&1:
                cnt+=1
                if (sub>>((a+1)%7))&1: ok=False; break
        if ok and cnt>best:
            best=cnt; bestmask=sub
    return best,bestmask

def fiber_gain(d, pts):
    occ=np.zeros((7,)*d,dtype=np.int8)
    for p in pts: occ[p]=1
    cnt=box_sum(occ)
    cavities=int(np.sum(cnt==0))
    cells=np.argwhere(occ==1)
    # group selected cells by fiber key (all coords except axis)
    gains={}
    fibers_checked=0; total_gain=0; pos_fibers=0
    for axis in range(d):
        key_axes=[a for a in range(d) if a!=axis]
        fib={}
        for p in cells:
            key=tuple(int(p[a]) for a in key_axes)
            fib.setdefault(key,[]).append(int(p[axis]))
        maxg=-10
        for key,ts in fib.items():
            fibers_checked+=1
            # full coords for fiber cells
            allowed=0
            for t in range(7):
                x=list(key); x.insert(axis,t); x=tuple(x)
                c=int(cnt[x])
                # subtract same-fiber selected blockers within cyclic dist<=1
                same=sum(1 for tt in ts if min((tt-t)%7,(t-tt)%7)<=1)
                if c-same==0:
                    allowed |= (1<<t)
            # current selection must be within allowed
            curmask=sum(1<<t for t in ts)
            assert (curmask & ~allowed)==0, (d,axis,key,ts,bin(allowed))
            opt,optmask=max_ind_c7(allowed)
            g=opt-len(ts)
            if g>maxg: maxg=g
            if g>0:
                total_gain+=g; pos_fibers+=1
                gains.setdefault(axis,[]).append({"fiber":key,"current":ts,"opt":opt,"gain":g})
        gains[f"axis{axis}_max_gain"]=maxg
    return {"d":d,"M":len(pts),"min_cnt":int(cnt.min()),"cavities_addable":cavities,
            "maximal":bool(cavities==0),"fibers_checked":fibers_checked,
            "total_fiber_gain":total_gain,"positive_fiber_groups":pos_fibers,"detail":gains}

def main():
    seeds=load_seeds()
    # d8 separately
    res={}
    for d in (2,3,4,5,6,7,8):
        t0=time.time()
        r=fiber_gain(d,seeds[d])
        r["time_s"]=round(time.time()-t0,2)
        res[str(d)]=r
        print(json.dumps({k:v for k,v in r.items() if k!="detail"}),flush=True)
    (OUT/"fiber_reopt.json").write_text(json.dumps(res,indent=1))
if __name__=="__main__":
    main()
