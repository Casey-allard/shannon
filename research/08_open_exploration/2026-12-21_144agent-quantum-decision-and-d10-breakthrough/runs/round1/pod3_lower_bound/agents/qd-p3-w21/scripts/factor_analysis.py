"""Exact factor analysis for seeds d4,d5,d6,d7: independence via box sums,
blocker-count histogram, private neighbors, distinct low-blocker sets."""
import json, time
from pathlib import Path
import numpy as np
from common import load_seeds, ROOT

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

OFFS_CACHE = {}
def offsets(d):
    if d not in OFFS_CACHE:
        arr = np.array(np.meshgrid(*([np.array([-1,0,1],dtype=np.int8)]*d), indexing='ij')).reshape(d,-1).T.astype(np.int8)
        OFFS_CACHE[d] = arr
    return OFFS_CACHE[d]

def box_sum(occ):
    out = occ.astype(np.int32)
    for ax in range(occ.ndim):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out

def analyze(d, pts):
    t0=time.time()
    shape=(7,)*d
    occ=np.zeros(shape,dtype=np.int8)
    for p in pts: occ[p]=1
    assert int(occ.sum())==len(pts)
    cnt=box_sum(occ)
    onS=occ.astype(bool)
    total_onS=int(cnt[onS].sum())
    independent = (total_onS==len(pts))
    outside=~onS
    counts=cnt[outside]
    hist={int(k):int(np.sum(counts==k)) for k in range(1, int(counts.max())+1)}
    priv=int(hist.get(1,0))
    # centers for private neighbors: get coordinates
    priv_cells=np.argwhere(outside & (cnt==1))
    # find unique center: for each private cell, look at its +/-1 box intersect S
    # use direct offsets lookup vectorized
    off=offsets(d)
    centers={}
    pairs=[]
    # map point tuple -> index
    idx={tuple(p):i for i,p in enumerate(pts)}
    for q in map(tuple, priv_cells.tolist()):
        # iterate points? use offsets and check membership in pts set
        pass
    # faster: for each s, mark its private neighbor cells; build from cells via neighbor lookup
    ptset=set(pts)
    for q in map(tuple, priv_cells.tolist()):
        qa=np.array(q,dtype=np.int8)
        cand=(qa[None,:]+off)%7
        found=[tuple(map(int,cand[t])) for t in range(off.shape[0]) if tuple(map(int,cand[t])) in ptset]
        assert len(found)==1, (q, len(found))
        r=found[0]
        pairs.append((idx[r], r, q))
        centers[idx[r]] = centers.get(idx[r],0)+1
    center_multi={str(k):int(v) for k,v in sorted({m:list(centers.values()).count(m) for m in set(centers.values())}.items())}
    # check mutual conflict among private neighbors of same center
    multi_nonconf=0
    multi_groups=0
    bycenter={}
    for ri,r,q in pairs: bycenter.setdefault(ri,[]).append(q)
    for ri,qs in bycenter.items():
        if len(qs)>1:
            multi_groups+=1
            for i in range(len(qs)):
                for j in range(i+1,len(qs)):
                    if not all(min((qs[i][k]-qs[j][k])%7,(qs[j][k]-qs[i][k])%7)<=1 for k in range(d)):
                        multi_nonconf+=1
    res={
        "d":d,"M":len(pts),"independent":bool(independent),
        "sum_cnt_on_S":total_onS,
        "outside_blk_hist":hist,
        "private_count":priv,"private_centers":len(centers),
        "center_multiplicity_hist":center_multi,
        "multi_private_groups":multi_groups,
        "multi_private_nonconflicting_pairs":multi_nonconf,
        "max_blockers":int(counts.max()),
        "time_s":round(time.time()-t0,2),
    }
    print(json.dumps(res), flush=True)
    return res

def main():
    seeds=load_seeds()
    allres={}
    for d in (4,5,6,7):
        allres[str(d)]=analyze(d,seeds[d])
    (OUT/"factor_stats.json").write_text(json.dumps(allres,indent=1))
if __name__=="__main__":
    main()
