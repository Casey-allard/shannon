#!/usr/bin/env python3
"""Round2 stage 04: heterogeneous Gao pairs of different d5 gadgets/codes.

Input: read-only round1 qd-p3-w09 exhaustive gadget catalogue for the 21
distinct exact d5 M367 codes (all valid partial orientations x all own-code
translations; per-type minimum overlap and profile), plus the non-translate
canonical PS profile (367,8,367,322,26,19) using auxiliary X5.  For any
ordered pair of profiles (a=367):
  M = (367-t1)(367-t2) + t1*s2 + s1*t2.
We recompute the exact best over all catalogued gadget types, the best pair
using two DIFFERENT d5 codes, and the trivial exact ceiling
367^2 + t_max^2 = 134833 (t_max=12 private pairs over all 21 codes, s<=367).
No new search is run here; this is an exact audit/ceiling of the family.
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

def M(t1,s1,t2,s2):
    return (367-t1)*(367-t2)+t1*s2+s1*t2

def main():
    ga=json.loads((C.R1/"qd-p3-w09/code_gadget_analysis.json").read_text())
    types=[dict(g) for g in ga["gadget_types"]]
    # add the canonical non-translate strong gadget profile (X5 auxiliary)
    types.append({"code_hash":"canonical_PS_X5_special","t":8,"s":367,"minr":0,"full_s367":True,"state":None,"c":None,"h":26,"v":19})
    # deduplicate by (code_hash,t,s) keeping one representative
    uniq={}
    for g in types:
        key=(g["code_hash"],int(g["t"]),int(g["s"]))
        uniq.setdefault(key,g)
    types=list(uniq.values())
    best=None; best_diff=None; top=[]
    for g1 in types:
        for g2 in types:
            val=M(g1["t"],g1["s"],g2["t"],g2["s"])
            rec={"M":int(val),"code1":g1["code_hash"][:12],"t1":g1["t"],"s1":g1["s"],
                 "code2":g2["code_hash"][:12],"t2":g2["t"],"s2":g2["s"]}
            top.append(rec)
            if best is None or val>best["M"]: best=rec
            if g1["code_hash"]!=g2["code_hash"] and (best_diff is None or val>best_diff["M"]): best_diff=rec
    top.sort(key=lambda r:-r["M"])
    # exact ceiling with t<=12, s<=367
    tmax=max(int(g["t"]) for g in ga["gadget_types"])
    n_codes=len(set(g["code_hash"] for g in ga["gadget_types"]))
    out={"agent":"qd-p3-w15","stage":"hetero_gao_pairs",
         "distinct_d5_codes":n_codes,
         "catalogued_gadget_types":len(types),
         "max_private_pairs_t_in_catalog":int(tmax),
         "exact_best_pair":best,
         "exact_best_pair_different_codes":best_diff,
         "top10_pairs":top[:10],
         "trivial_ceiling_using_all_known_d5_codes":{"formula":"367^2 + t1*t2 with t_i<=12, s_i<=367",
              "t_max":12,"ceiling":134689+144,"ceiling_value":134833,
              "below_baseline_threshold":134833<135093,"shortfall_to_threshold":135093-134833},
         "baseline_threshold":135093,
         "note":"Canonical PS self-pair with X5 profile gives 134753; all heterogeneous pairs of the 21 catalogued codes plus canonical X5 are <= best; even the loose t<=12,s<=367 ceiling is 134833 < 135093."}
    with open(C.HERE/"outputs"/"hetero_pairs.json","w") as f: json.dump(out,f,indent=1)
    print("types",len(types),"best",best,"different",best_diff,"tmax",tmax,"ceiling",134833)

if __name__=="__main__": main()
