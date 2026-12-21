#!/usr/bin/env python3
"""Materialize the valid witnesses produced/re-verified by qd-p3-w17."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import wd_common as wc
MY=HERE.parent; INPUTS=MY/"inputs"; OUT=MY/"outputs"; WIT=MY/"witnesses"; WIT.mkdir(exist_ok=True)
summary={}
t0=time.time()
# 1. d7 baseline seed re-materialized (not a new record)
P7=wc.load_txt(INPUTS/"d7_M3686.txt",7)
ok,info=wc.is_independent_exact(P7,7)
assert ok
wc.write_witness_json(WIT/"witness_d7_seed_M3686.json","qd-p3-w17-d7-seed-M3686",7,P7,
    method="read-only d7 seed d7_M3686.txt re-materialized; exact dense boxsum verification",
    notes="baseline reproduction of prior d7 record; NOT a new record; NOT baseline-beating",agent="qd-p3-w17")
summary["d7_seed_M3686"]={"M":3686,"independent":ok,"beats_baseline":wc.beats_baseline(3686,7),"threshold":wc.THRESHOLDS[7]}
# 2. d8 baseline seed
P8=wc.load_txt(INPUTS/"d8_M12143.txt",8)
ok8,info8=wc.is_independent_exact(P8,8)
assert ok8
wc.write_witness_json(WIT/"witness_d8_seed_M12143.json","qd-p3-w17-d8-seed-M12143",8,P8,
    method="read-only d8 seed d8_M12143.txt re-materialized; exact dense boxsum verification",
    notes="baseline reproduction of campaign d8 seed; NOT a new record; NOT baseline-beating")
summary["d8_seed_M12143"]={"M":12143,"independent":ok8,"beats_baseline":wc.beats_baseline(12143,8),"threshold":wc.THRESHOLDS[8]}
# 3. d8 cyclic layer-phase lift from the d7-seed conflict-graph MIS (M=8631)
C=np.load(OUT/"cycMILP_d7_seed_C.npy").astype(np.int64)
delta=np.array([2,0,0,6,1,0,0],dtype=np.int64)
print("cyclic-lift C size",len(C),"delta",delta.tolist())
assert len(C)==1233
S=[]
for t in range(7):
    block=(C + (t*delta)[None,:])%7
    S.append(np.concatenate([np.full((len(block),1),t,dtype=np.int64),block],axis=1))
S=np.concatenate(S,axis=0)
assert len(S)==7*len(C)==8631
okc,infoc=wc.is_independent_exact(S,8)
print("cyclic-lift d8 M",len(S),"independent",okc,infoc)
assert okc
wc.write_witness_json(WIT/"witness_d8_cycliclift_M8631.json","qd-p3-w17-d8-cycliclift-M8631",8,S,
    method="cyclic layer-phase lift S={(t,c+t*delta)} from 1233-point subset C of d7 seed found by HiGHS MIS on shift conflict graph (delta=[2,0,0,6,1,0,0])",
    notes="exact valid non-lattice layered code; M=8631 < d8 seed 12143; NOT a new record; NOT baseline-beating")
summary["d8_cycliclift_M8631"]={"M":8631,"independent":okc,"beats_baseline":wc.beats_baseline(8631,8),"threshold":wc.THRESHOLDS[8]}
# also note best d6->d7 cyclic lift found (M=2800) from the MILP log; verify reconstructable entries
res6=json.loads((OUT/"d6_cyclic_milp_results.json").read_text())
best6=max([r for r in res6 if r.get("lifted_indep")], key=lambda r:r.get("lifted_M",0))
summary["d6_cycliclift_best"]={"delta":best6["delta"],"C_size":best6["size"],"lifted_M":best6["lifted_M"],
    "independent":best6["lifted_indep"],"beats_d7_seed":best6.get("beats_d7_seed"),"note":"below d7 seed 3686"}
summary["elapsed_s"]=round(time.time()-t0,2)
(OUT/"materialize_witnesses_summary.json").write_text(json.dumps(summary,indent=1))
print(json.dumps(summary,indent=1))
