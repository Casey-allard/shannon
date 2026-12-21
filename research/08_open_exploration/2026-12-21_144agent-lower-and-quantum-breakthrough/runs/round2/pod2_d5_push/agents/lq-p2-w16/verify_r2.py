#!/usr/bin/env python3
"""Verify best from-scratch d5 set and seed control; write verification outputs."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, "../../tools")
import pod2_exact
D=5; POW=[7**i for i in range(D)]
def coords_from_indices(path):
    out=[]
    with open(path) as f:
        for line in f:
            s=line.strip()
            if s:
                u=int(s); out.append([(u//POW[j])%7 for j in range(D)])
    return out
def coords_from_txt(path):
    out=[]
    with open(path) as f:
        for line in f:
            s=line.strip()
            if s and not s.startswith("#"):
                out.append([int(x) for x in s.split()])
    return out
res={}
for name,pts in [("fromscratch_best_s2_M331",coords_from_indices("runs/s2_order0.txt")),
                 ("seed_control_M367",coords_from_txt("seed_d5_M367.txt"))]:
    t0=time.time(); v=pod2_exact.verify_discrete(pts,D)
    res[name]={"n":len(pts),"verify":v,"elapsed":round(time.time()-t0,2),"bound":pod2_exact.check_bound(len(pts),D)}
    print(name,len(pts),v["ok"],v.get("methods_passed"),flush=True)
Path("verification_r2.json").write_text(json.dumps(res,indent=1))
print("bound331",res["fromscratch_best_s2_M331"]["bound"])
print("bound367",res["seed_control_M367"]["bound"])
