#!/usr/bin/env python3
"""Phase-9 task 2: c_i=(H_i-L_i)/n=Delta_i for all known window candidates and
outside crystals; minimum known c; any c<=0 would refute weak entropy gap."""
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]
PH8=RUNS/"phase8"/"pod_e_entropy"/"members"/"c7-e-w4"/"outputs"
with open(PH8/"entropy_gap_table.json") as f: d=json.load(f)
rows=[]
for r in d["rows"]:
    c=(r["H"]-r["L_n"])/r["n"]
    rows.append({"label":r["label"],"n":r["n"],"s":r["s"],"status":r["status"],"H":r["H"],"L_n":r["L_n"],"c_Delta":c,
                 "c_positive":bool(c>0),"gap17":r["H_minus_17over16_L"],"gap23":r["H_minus_2over3_nln7"]})
window=[r for r in rows if not ("crystal" in r["label"].lower() or "s=1" in r["label"] or "s=1.0" in str(r["s"]))]
# explicit outside crystals from phase8 candidate table
with open(RUNS/"phase8/pod_e_entropy/members/c7-e-w4/outputs/entropy_gap_table.json") as f: d8=json.load(f)
# outside crystals not in entropy_gap_table? use phase7 candidate table
with open(RUNS/"phase7/pod_e_entropy/members/c7-e-w4/outputs/candidate_table.json") as f: d7=json.load(f)
out=[]
for r in rows: out.append(r)
for r in d7["rows"]:
    if "crystal" in r["status"].lower() or "crystal" in r["label"].lower() or "s=1" in r["label"] or "s=1" in str(r["s"]) or r["status"]=="certified global, crystal":
        c=(r["H"]-r["H"]+(r["Delta"])) # candidate table has H, Delta
        # Actually c=(H-L)/n; recompute from H and Delta? L=H-n*Delta from Delta definition
        out.append({"label":r["label"]+" (outside window)","n":r["n"],"s":r["s"],"status":r["status"],"H":r["H"],"L_n":r["H"]-r["n"]*r["Delta"],"c_Delta":r["Delta"],"c_positive":bool(r["Delta"]>0),"gap17":None,"gap23":None})
window=[r for r in out if "outside window" not in r["label"] and not ("s=1" in r["label"] or "s=1.0" in str(r["s"]))]
crystals=[r for r in out if "outside window" in r["label"]]
minwin=min(window,key=lambda r:r["c_Delta"]); mincrys=min([r for r in crystals if abs(float(r["s"]))<0.999],key=lambda r:r["c_Delta"])
res={"rows":out,"n_window":len(window),"min_window_c":minwin,"min_outside_crystal_c":mincrys,
     "any_c_le_zero_window":any(r["c_Delta"]<=0 for r in window),
     "min_window_c_value":minwin["c_Delta"],
     "note":"c_i=(H_i-L_i)/n=Delta_n. All known window candidates c>=.0980115451 (u1 H and HxH); outside crystals c down to .069889 at s=.95; s=1 code c=0."}
with open(OUT/"c_table.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
print("n_window",len(window),"min c",minwin["label"],minwin["c_Delta"],"crystals min",mincrys["label"],mincrys["c_Delta"],"any<=0",res["any_c_le_zero_window"])
for r in sorted(out,key=lambda r:r["c_Delta"])[:12]: print("%-32s n=%d s=%-4s c=%.9f"%(r["label"],r["n"],str(r["s"]),r["c_Delta"]))
