#!/usr/bin/env python3
"""Phase-10 task 2: PZ/E2 margins for structured n=4/n=5 K^perp and n=6 direct
sum HxH at u1 (global minimizers)."""
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P7=RUNS/"phase7/pod_e_entropy/members/c7-e-w4/outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
with open(P7/"structured_subgroups.json") as f: d=json.load(f)
rows=[]
for r in d["subgroups"]:
    if r["n"] not in (4,5): continue
    K=r["K"]; m=r["m"]; K2=K*K; E=r["E"]; E2=0.0
    for a,cnt in r["counts_a"].items():
        aa=int(a); cnt=int(cnt)
        if cnt: qi=(u1**aa)/(K2*m); E2+=cnt*qi*(aa*aa)
    target=m**(1/16); E2max=E*E/(1-target)
    rows.append({"label":"u1 K^perp n=%d"%r["n"],"n":r["n"],"K":K,"H":r["H"],"m":m,"norm_sq":1/K,"qx":r["qx"],
                 "E":E,"E2":E2,"D":r["n"]*E-E2,"target":target,"PZ_qx_bound":1-E*E/E2,"PZ_margin":target-(1-E*E/E2),
                 "E2max_PZ":E2max,"E2_deficit":E2max-E2,"trivial_nE":r["n"]*E,"trivial_margin":target-(1-E/r["n"]),
                 "H_gap17":r["H"]-(17/16)*(-math.log(m)),"c_Delta":r["Delta"]})
for x in rows: print(x["label"],"E",x["E"],"E2",x["E2"],"D",x["D"],"PZmargin",x["PZ_margin"],"E2def",x["E2_deficit"])
with open(OUT/"structured_pz.json","w") as f: f.write(json.dumps({"rows":rows},indent=2)+"\n")
