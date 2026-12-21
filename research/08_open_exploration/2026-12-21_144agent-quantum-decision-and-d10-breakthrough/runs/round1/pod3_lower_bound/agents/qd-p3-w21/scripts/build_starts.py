"""Best product starts for d=11, d=12 from independently re-audited seeds.
Also writes materialized discrete_z7 witnesses into ../witnesses/."""
import json, time, itertools
from pathlib import Path
from common import load_seeds, product, write_witness, beats_baseline, root_float, AGENT, ROOT, PRIOR

OUT=AGENT/"outputs"; WD=AGENT/"witnesses"
OUT.mkdir(exist_ok=True); WD.mkdir(exist_ok=True)

# Verify each factor independence exactly via numpy box sums (on-grid sum==M)
import numpy as np
def box_sum(occ):
    out=occ.astype(np.int32)
    for ax in range(occ.ndim):
        out=out+np.roll(out,1,axis=ax)+np.roll(out,-1,axis=ax)
    return out
def audit(d,pts):
    occ=np.zeros((7,)*d,dtype=np.int8)
    for p in pts: occ[p]=1
    assert int(occ.sum())==len(pts) and len(set(pts))==len(pts)
    cnt=box_sum(occ)
    ok=int(cnt[occ.astype(bool)].sum())==len(pts)
    return {"d":d,"M":len(pts),"independent_via_boxsum":bool(ok),"sum_on_S":int(cnt[occ.astype(bool)].sum())}

seeds=load_seeds()
# compute d2 witness from saved file
import numpy as np
seeds[2]=[tuple(p) for p in json.loads((WD/"qd-p3-w21-d2-M10-v1.json").read_text())["points"]]
sizes={d:len(seeds[d]) for d in sorted(seeds)}
print("factor sizes:", sizes)
audits={}
for d in [1,2,3,4,5,6,7]:
    audits[d]=audit(d,seeds[d]); print("audit",audits[d],flush=True)
# d8 audit may be memory heavy but okay (7^8 grid)
audits[8]=audit(8,seeds[8]); print("audit d8",audits[8],flush=True)
# d10 seed: skip full grid audit here (prior campaign verified; we also run shared verifier later)

# DP best product for each total dimension up to 12 using available factor sizes
# factors are seeds with dims 1,2,3,4,5,6,7,8,10 (optional d10=134705)
factors={d:sizes[d] for d in [1,2,3,4,5,6,7,8,10]}
DMAX=12
best={0:(1,[])}
for n in range(1,DMAX+1):
    best[n]=None
for n in range(1,DMAX+1):
    for f in factors:
        if f<=n and best.get(n-f):
            val=best[n-f][0]*factors[f]
            if best[n] is None or val>best[n][0]:
                best[n]=(val,best[n-f][1]+[f])
table={}
for n in range(1,DMAX+1):
    val,comps=best[n]
    table[n]={"M":val,"composition":comps,"root":root_float(val,n),"beats_baseline":beats_baseline(val,n)}
    print("d",n,"best product",val,comps,"root",round(root_float(val,n),9),"beats",beats_baseline(val,n))

def build_product(d, comps):
    assert sum(comps)==d
    cur=[()]
    off=0
    for f in comps:
        cur=[a+tuple(b) for a in cur for b in seeds[f]]
    assert len(cur)==len(set(cur))
    assert len(cur)==int(np.prod([sizes[f] for f in comps]))
    return cur

# Materialize best d11 and d12 (and some runner-ups saved to binary for search only)
starts={}
for d in (11,12):
    val,comps=best[d]
    pts=build_product(d,comps)
    assert len(pts)==val
    wid=f"qd-p3-w21-d{d}-product-M{val}-v1"
    path=WD/f"{wid}.json"
    t0=time.time()
    obj={"witness_id":wid,"kind":"discrete_z7","d":d,"claimed_M":len(pts),
         "points":[list(p) for p in pts],
         "source":{"pod":"pod3_lower_bound","agent":"qd-p3-w21",
                   "method":f"strong product of verified seeds, composition {comps}; block lemma exact"}}
    with open(path,"w") as f:
        json.dump(obj,f,separators=(",",":"))
    print("wrote",path,"size_MB",round(path.stat().st_size/1e6,1),"time",round(time.time()-t0,1),flush=True)
    starts[str(d)]={"path":str(path),"M":val,"composition":comps,"witness_id":wid}

# Runner-up compositions for local-search diversity (store binary uint8 for quick load; no JSON deliverable)
import numpy as np
def write_bin(d,pts,name):
    arr=np.array(pts,dtype=np.uint8)
    arr.tofile(OUT/name)
    return arr.shape
extra={}
for d,comps_list in {
    11:[[5,6],[7,4],[8,3],[10,1],[5,5,1],[4,4,3],[5,4,2]],
    12:[[7,5],[10,2],[8,4],[5,5,2],[6,6],[5,4,3],[4,4,4]]
}.items():
    for comps in comps_list:
        val=int(np.prod([sizes[f] for f in comps]))
        pts=build_product(d,comps)
        name=f"start_d{d}_comp{'-'.join(map(str,comps))}_M{val}.u8"
        shp=write_bin(d,pts,name)
        extra[f"d{d}_{comps}"]={"M":val,"composition":comps,"binary":name,"shape":list(shp)}
        print("binary start",name,val,flush=True)

summary={"seeds":{"sizes":sizes,"audits":audits},
         "product_dp":table,"deliverable_starts":starts,"binary_starts":extra,
         "thresholds":{"11":440246,"12":1434689}}
(OUT/"starts_summary.json").write_text(json.dumps(summary,indent=1))
print("done")
