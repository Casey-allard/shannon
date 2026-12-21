#!/usr/bin/env python3
"""Round2 stage 01: inventory and exact audit of available d10 and d5 codes."""
import sys, json, hashlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

def main():
    out={"agent":"qd-p3-w15","round":2,"d10_codes":{},"d5_codes":{}}
    # d10 codes
    specs={
      "canonical_PS_134753": C.R1/"qd-p3-w02/witness_d10_M134753_canonicalPS.json",
      "seed_w07_134705": C.SEEDS/"d10_M134705.json",
      "alternate_w09_134714": C.R1/"qd-p3-w09/qd-p3-w09-discrete-d10-M134714-v1.json",
      "w03_canonical_134753": C.R1/"qd-p3-w03/qd-p3-w03-discrete-d10-M134753-v1.json",
      "pure_RS_134689": C.R1/"qd-p3-w04/witness_rs_outer_d10_M134689.json",
    }
    for name,p in specs.items():
        with open(p) as f: obj=json.load(f)
        pts=[tuple(int(x) for x in q) for q in obj["points"]]
        h=C.canonical_hash(pts)
        ok,det=C.check_independent_fast(pts,10)
        out["d10_codes"][name]={"path":str(p),"M":len(pts),"claimed_M":obj.get("claimed_M"),
            "file_sha256":C.sha256_file(p),"points_canonical_sha256":h,"independent":ok,
            "beats_134753":len(pts)>134753,"beats_baseline":C.beats_baseline(len(pts),10)}
        print(name,len(pts),ok,h[:16],flush=True)
    # d5 codes census from read-only round1 w09 artifact (21 distinct valid M367 codes)
    w9=json.loads((C.R1/"qd-p3-w09/prior_codes_census.json").read_text())
    out["d5_source"]="round1 qd-p3-w09/prior_codes_census.json (21 distinct exact M367 codes, points included)"
    for c in w9["codes"]:
        pts=[tuple(int(x) for x in q) for q in c["points"]]
        out["d5_codes"][c["hash"][:12]]={"hash":c["hash"],"M":len(pts),"t_private_pairs":c["t_private_pairs"],"sources":c["sources"][:3]}
    with open(C.HERE/"outputs"/"inventory.json","w") as f: json.dump(out,f,indent=1)
    print("wrote outputs/inventory.json")

if __name__=="__main__": main()
