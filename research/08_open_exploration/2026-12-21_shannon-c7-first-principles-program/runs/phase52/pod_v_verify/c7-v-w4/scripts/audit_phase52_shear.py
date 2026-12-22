#!/usr/bin/env python3
import json
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase52/"
d=json.load(open(base+"pod_e_entropy/members/c7-e-w2/outputs/01_full_shear_scan.json")); s=d["summary"]
out={"full_scan_count":len(d["results"]),"symmetry_full":s["full_shears_by_symmetry"],"canonical_reps":s["canonical_reps"],"min_Rphi":s["min_Rphi"],"min_R2":s["min_R2"],"s0":s["s0_product"],"flags":{k:s[k] for k in ["any_R2_le_0","any_Rphi_le_0","below_n18_Rphi","below_n9_Rphi","below_n18_R2","D_range"]}}
n15={"R2":0.42284044676981747,"R_phi":0.7217439711627702,"R_J":0.34959444160178377,"R_full":0.03394936174938046}
line={"R2":0.0812512110886575,"R_phi":0.152490662954,"R_J":0.0812512110886575,"R_full":0.0812512110886575}
out["additive_product"]={k:n15[k]+line[k] for k in n15}
out["noise"]={"full_min_Rphi":s["min_Rphi"]["value"],"baseline_D141_K6min":0.8661007125431222,"diff":s["min_Rphi"]["value"]-0.8661007125431222,"minus_current_n18_record":s["min_Rphi"]["value"]-0.859365582298,"note":"full min at s[0,0,0,0,2] Rphi .8661007125504785 differs from canonical D141⊕K6min .8661007125431222 by +7.36e-12 only, ordinary rounding; w5 flags w3 neighbor same; not new record; far above current n18 .859365582298 and n9 .429682791149."}
out["s0_Rfull_discrepancy"]={"w2_s0_Rfull":0.037125146619,"w3_s0_Rfull":0.1152005728380332,"additive_Rfull":n15["R_full"]+line["R_full"],"note":"Rphi/R2/RJ match additive; w2 s0 Rfull .037125 inconsistent with full-depth w3 and product additivity .115200572838; likely compressed-level s0 artifact only in Rfull, does not affect Rphi/R2/RJ or minima; flag do not cite w2 s0 Rfull."}
print(json.dumps(out,indent=2))
