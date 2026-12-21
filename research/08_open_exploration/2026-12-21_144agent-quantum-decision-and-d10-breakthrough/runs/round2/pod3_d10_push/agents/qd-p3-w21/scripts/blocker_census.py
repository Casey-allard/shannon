"""Exact full blocker census over Z7^10 for the d10 witness via 5+5 fibers."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
sys.path.insert(0,str(HERE))
from d10lib import Fibers, build_nb5, N5CELLS, key_to_coords, coord_to_key, load_witness
CAMP=HERE.parents[5]
WITNESS=CAMP/'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json'

def boxcnt5(ys):
    arr=np.zeros((7,)*5,dtype=np.int16)
    coords=key_to_coords(np.array(ys,dtype=np.int64)) if False else key_to_coords(np.asarray(ys,dtype=np.int64))
    # arr indexing with tuple advanced: use flat index directly; reshape (16807,) view
    flat=arr.reshape(-1)
    flat[np.asarray(ys,dtype=np.int64)]=1
    for ax in range(5):
        arr=arr+np.roll(arr,1,axis=ax)+np.roll(arr,-1,axis=ax)
    return arr.reshape(-1).astype(np.int16)

def main():
    t0=time.time()
    pts,obj=load_witness(WITNESS)
    nb=build_nb5()
    fb=Fibers(pts,nb)
    print("fibers built",time.time()-t0,flush=True)
    bc=np.zeros((fb.nrows,N5CELLS),dtype=np.int16)
    for r in range(fb.nrows):
        bc[r]=boxcnt5(fb.fiber_ys[r])
    print("boxcnt rows built",time.time()-t0,flush=True)
    # verify boxcnt matches DIL
    assert ((bc>0)==fb.dil).all()
    C=np.zeros((N5CELLS,N5CELLS),dtype=np.int16)
    for r in range(fb.nrows):
        p=int(fb.prefixes[r]); row=bc[r]
        for t in nb[p]:
            C[int(t)] += row
        if r%100==0: print("accum",r,time.time()-t0,flush=True)
    # point values must be 1
    pv=C[fb.pref,fb.suff]
    print("point blocker value hist",{int(k):int(v) for k,v in zip(*np.unique(pv,return_counts=True))},flush=True)
    # outside histogram
    hist={}
    maxv=int(C.max())
    print("max blockers",maxv,"time",time.time()-t0,flush=True)
    for k in range(0,maxv+1):
        c=int((C==k).sum())
        if k<=30 or c>0: hist[str(k)]=c
    # check total = M*3^10
    tot=int(C.astype(np.int64).sum())
    print("sum",tot,"expected",fb.M*(3**10),"M",fb.M,"time",time.time()-t0,flush=True)
    # save low-blocker cells (k<=4) coordinates/keys for cavity search (bounded)
    low={}
    for k in range(0,5):
        idx=np.argwhere(C==k)
        low[str(k)]={"count":int(len(idx))}
        keep=idx[:5000]
        low[str(k)]["sample"]=[[int(x),int(y)] for x,y in keep]
    rep={"M":fb.M,"max_blockers":maxv,"outside_hist":hist,"sum_blockers":tot,"expected_sum":fb.M*(3**10),"time_s":round(time.time()-t0,1),"low_blocker":low}
    (OUT/"blocker_census.json").write_text(json.dumps(rep,indent=1))
    print("saved census",time.time()-t0,flush=True)
    del C
if __name__=='__main__': main()
