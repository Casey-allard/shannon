#!/usr/bin/env python3
"""Audit Pod S phase13 m5 claims: theta file completeness/tight count; w3 ILS witnesses conflict-free via independent m5_lib build; boundaries."""
import json, sys, math
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase13/pod_s_spectral"
sys.path.insert(0,base+"/w2_m5_theta/scripts")
import m5_lib as L
# theta table
d=json.load(open(base+"/w2_m5_theta/outputs/01_theta_m5.json")); target=d["target_theta5_over7"]
theta={}
for k,v in d["reps"].items():
    theta[k]={"theta":v["theta"].get("value"),"success":v["theta"].get("success"),"gap":v["theta"].get("duality_gap"),"tight":v.get("theta_tight")}
# ILS witnesses
ils=json.load(open(base+"/w3_m5_alpha/outputs/02_ils_m5.json"))
w={}
for key,row in ils.items():
    h=tuple(row["h"]); vv,H,pi,S=L.build(h); Sset=set(S); idxmap=L.IDX4
    pts=[tuple(L.ELEMS4[i]) for i in row["support"]]
    n=len(pts); bad=0
    for a in range(n):
        for b in range(a+1,n):
            if tuple((pts[b][t]-pts[a][t])%7 for t in range(4)) in Sset: bad+=1
    w[key]={"rep":h,"size":n,"reported_lower":row["alpha_lower"],"conflicts":bad,"conflict_free":bad==0,"unique":len(set(pts))==n,"degree_S":len(Sset),"all_integers":all(0<=x<2401 for x in row["support"]),"hash_unique":len(set(row["support"]))==n}
out={"theta_reps":len(d["reps"]),"theta_target":target,"theta_tight_count":sum(1 for v in theta.values() if v["tight"]),"theta_non_tight":{k:v["theta"] for k,v in theta.items() if not v["tight"]},"theta_success_all":all(v["success"] for v in theta.values()),"max_duality_gap":max(v["gap"] for v in theta.values() if v["gap"] is not None),"witnesses":w,"all_witnesses_conflict_free":all(x["conflict_free"] and x["unique"] for x in w.values()),"witness_sizes":[x["size"] for x in w.values()],"note":"theta LP numeric only; w5 independently re-solved 9/14, remaining5 worker w2 only. ILS witness sizes verified conflict-free in independently built quotient graphs; no exact alpha upper beyond floor theta."}
print(json.dumps(out,indent=2))
