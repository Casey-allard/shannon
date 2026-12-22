#!/usr/bin/env python3
"""Phase-38: inventory Phase37 w2 12-crystal set; exact endpoint values; status.
M>=3 exact mixture evaluator/weight search not completed before deadline."""
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P37=HERE.parents[4]/"phase37/pod_e_entropy/members/c7-e-w2/outputs/01_mix_search.json"
d=json.loads(P37.read_text()); rows=[]
for nm,v in d["crystals"].items():
    rows.append({"name":nm,"rows":v["rows"],"D":v["D"],"R2":v["R2"],"R_phi":v["R_phi"],"R_J":v.get("R_J"),"R_full":v.get("R_full")})
out={"crystals":rows,"n":len(rows),"min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),
     "M3_status":"M>=3 exact mixture evaluator and Dirichlet/grid/SLSQP/projected optimization NOT completed; endpoints only from Phase37 w2 JSON",
     "note":"No M>=3 mixture minima or counterexample claims; Phase37 pair scans all interiors above endpoints."}
with open(OUT/"crystal_set.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("n",out["n"],"minR2",out["min_R2"]["name"],out["min_R2"]["R2"],"minRphi",out["min_Rphi"]["name"],out["min_Rphi"]["R_phi"])
