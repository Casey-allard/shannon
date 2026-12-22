#!/usr/bin/env python3
"""04_collect_pool.py -- collect distinct 7x21 rank-7 generator candidates
from phase73/phase74 peer archive/state JSON files into a deduped RREF pool."""
import json, sys, glob, os
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/"outputs"; POOL=OUT/"pool"; POOL.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(HERE))
import n21_lib as L

ROOT = HERE.parents[4]  # runs dir
PATTERNS = [
  str(ROOT/"phase73/pod_e_entropy/members/*/outputs/**/*.json"),
  str(ROOT/"phase73/pod_e_entropy/members/*/outputs/*.json"),
  str(ROOT/"phase73/pod_s_spectral/*/outputs/**/*.json"),
  str(ROOT/"phase73/pod_v_verify/*/outputs/**/*.json"),
  str(ROOT/"phase74/pod_e_entropy/members/*/outputs/**/*.json"),
  str(ROOT/"phase74/pod_s_spectral/**/outputs/**/*.json"),
  str(ROOT/"phase74/pod_v_verify/**/outputs/**/*.json"),
]

def find_mats(obj, out, depth=0, maxdepth=12):
    if depth>maxdepth: return
    if isinstance(obj,dict):
        for v in obj.values(): find_mats(v,out,depth+1,maxdepth)
    elif isinstance(obj,list):
        if len(obj)==7 and all(isinstance(r,list) and len(r)==21 and all(isinstance(x,(int,float)) and float(x).is_integer() for x in r) for r in obj):
            M=np.array(obj,dtype=np.int64)
            if M.min()>=0 and M.max()<=6:
                out.append([[int(x) for x in r] for r in obj]); return
        for v in obj:
            if isinstance(v,(dict,list)): find_mats(v,out,depth+1,maxdepth)

def main():
    seen={}; nfiles=0
    paths=set()
    for pat in PATTERNS:
        for p in glob.glob(pat,recursive=True):
            if p.endswith(".json"): paths.add(p)
    for p in sorted(paths):
        try:
            if os.path.getsize(p)>6_000_000: continue
            obj=json.load(open(p))
        except Exception: continue
        nfiles+=1
        mats=[]; find_mats(obj,mats)
        for M in mats:
            rr=L.rref_mod7(np.array(M,dtype=np.int64))
            if rr is None: continue
            R,piv=rr
            key=R.astype(np.uint8).tobytes()
            if key not in seen:
                seen[key]={"K":[[int(x) for x in row] for row in R.tolist()],"pivots":list(map(int,piv)),
                          "sources":[],"n_raw":0}
            seen[key]["n_raw"]+=1
            src=os.path.relpath(p,ROOT)
            if src not in seen[key]["sources"] and len(seen[key]["sources"])<6:
                seen[key]["sources"].append(src)
    codes=list(seen.values())
    out={"n_files_scanned":nfiles,"n_unique_rref":len(codes),"codes":codes}
    L.save_json(POOL/"codes.json",out)
    print("files",nfiles,"unique rref codes",len(codes),flush=True)
    return 0
if __name__=="__main__": sys.exit(main())
