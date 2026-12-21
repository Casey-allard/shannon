#!/usr/bin/env python3
"""Run the cyclic phase-lift MIS MILP on the d6 M=1120 seed for the best
outside-box shifts delta.  |C| >= 527 gives a d7 code of size 7|C| >= 3689
(above the d7 seed 3686, though far below the d=7 baseline threshold 3904)."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc, solve_seed_subset_milp as sm
MY=HERE.parent; OUT=MY/"outputs"; CAMP=MY.parents[4]
P6doc=json.loads((CAMP/"seeds"/"d6_M1120.json").read_text())
P6=np.array(P6doc["points"],dtype=np.int64)
C6=np.load(OUT/"conflict_d6.npy").astype(np.int64)
allpts=wc.decode(np.arange(7**6),6)
inbox=np.all(np.abs(((allpts+3)%7)-3)<=1,axis=1)
C2=C6.copy(); C2[inbox]=10**18; C2[0]=10**18
order=np.argsort(C2)
# unique shifts up to sign
seen=set(); deltas=[]
for i in order:
    d=wc.decode(np.array([int(i)]),6)[0]
    key=tuple(int(x) for x in d.tolist())
    if key in seen: continue
    neg=tuple(int(x) for x in ((-d)%7).tolist())
    if neg in seen: continue
    seen.add(key); deltas.append(d)
    if len(deltas)>=10: break
results=[]
for k,d in enumerate(deltas):
    t0=time.time()
    ei,ej=sm.build_edges(P6,6,d)
    res=sm.solve_mis(len(P6),ei,ej,time_limit=45.0)
    rec={"k":k,"delta":d.tolist(),"edges":int(len(ei)),"status":res["status"],
         "size":res.get("size"),"mip_gap":res.get("mip_gap"),"time_s":round(time.time()-t0,1)}
    if "sel" in res:
        C=P6[np.array(res["sel"])]
        rec["C"]=C.tolist()
        Pext=np.concatenate([np.repeat(np.arange(7)[:,None],len(C),0).reshape(-1,1),
            ((C[None,:,:]+np.arange(7)[:,None,None]*d[None,None,:])%7).reshape(-1,6)],axis=1)
        ok,info=wc.is_independent_exact(Pext,7)
        rec["lifted_M"]=int(len(Pext)); rec["lifted_indep"]=bool(ok)
        rec["beats_d7_seed"]=bool(len(Pext)>3686)
        print(f"k={k} delta={d.tolist()} edges={len(ei)} size={res.get('size')} lifted_M={len(Pext)} indep={ok} time={time.time()-t0:.1f}",flush=True)
        if ok and len(Pext)>3686:
            np.save(OUT/"d7_cycliclift_C.npy",C)
            np.save(OUT/"d7_cycliclift_delta.npy",d)
    else:
        print(f"k={k} delta={d.tolist()} edges={len(ei)} NO INCUMBENT time={time.time()-t0:.1f}",flush=True)
    results.append(rec)
    (OUT/"d6_cyclic_milp_results.json").write_text(json.dumps(results,indent=1))
print("DONE best sizes", [(r["k"],r["size"],r.get("lifted_M")) for r in results])
