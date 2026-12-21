"""Build exact blocker-set maps for seeds d4..d7 (outside vertices with <=CMAX blockers)."""
import json, pickle, time
from pathlib import Path
from collections import defaultdict
import numpy as np
from common import load_seeds

HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"
OUT.mkdir(exist_ok=True)

def offsets(d):
    return np.array(np.meshgrid(*([np.array([-1,0,1],dtype=np.int8)]*d),indexing='ij')).reshape(d,-1).T.astype(np.int8)

def box_sum(occ):
    out=occ.astype(np.int32)
    for ax in range(occ.ndim):
        out=out+np.roll(out,1,axis=ax)+np.roll(out,-1,axis=ax)
    return out

def build(d, pts, cmax):
    t0=time.time()
    shape=(7,)*d
    occ=np.zeros(shape,dtype=np.int8)
    for p in pts: occ[p]=1
    cnt=box_sum(occ)
    off=offsets(d)
    powers=(7**np.arange(d-1,-1,-1,dtype=np.int64))
    is_cand=((cnt>=1)&(cnt<=cmax)&(occ==0)).reshape(-1)
    cand_cells=np.flatnonzero(is_cand)
    # cell_blockers: dict flat -> list of s indices
    cb=defaultdict(list)
    arr=np.array(pts,dtype=np.int16)
    for s in range(len(pts)):
        nb=((arr[s][None,:]+off)%7)
        flat=nb@powers
        vals=flat[is_cand[flat]]
        for v in vals.tolist():
            cb[int(v)].append(s)
    # validate counts and convert cells to coords
    for v,ls in cb.items():
        assert len(ls)==int(cnt.reshape(-1)[v]), (v,len(ls),int(cnt.reshape(-1)[v]))
    groups=defaultdict(list) # tuple blockers -> list of coords
    for v,ls in cb.items():
        coords=tuple(int((v//int(7**(d-1-i)))%7) for i in range(d))
        groups[tuple(sorted(ls))].append(coords)
    # stats
    bysize=defaultdict(int)
    verts_bysize=defaultdict(int)
    for k,vs in groups.items():
        bysize[len(k)]+=1
        verts_bysize[len(k)]+=len(vs)
    # verify total matches hist
    tot=sum(len(vs) for vs in groups.values())
    res={"d":d,"M":len(pts),"cmax":cmax,"num_lowblocker_vertices":tot,
         "distinct_blocker_sets_by_size":dict(sorted(bysize.items())),
         "vertices_by_size":dict(sorted(verts_bysize.items())),
         "time_s":round(time.time()-t0,2)}
    print(json.dumps(res),flush=True)
    with open(OUT/f"factor_pools_d{d}_c{cmax}.pkl","wb") as f:
        pickle.dump({"d":d,"M":len(pts),"pts":[list(p) for p in pts],"cmax":cmax,
                     "groups":{k:vs for k,vs in groups.items()}},f)
    return res

def main():
    seeds=load_seeds()
    allres={}
    for d,cmax in ((4,5),(5,5),(6,5),(7,4)):
        allres[str(d)]=build(d,seeds[d],cmax)
    (OUT/"factor_pools_stats.json").write_text(json.dumps(allres,indent=1))
if __name__=="__main__":
    main()
