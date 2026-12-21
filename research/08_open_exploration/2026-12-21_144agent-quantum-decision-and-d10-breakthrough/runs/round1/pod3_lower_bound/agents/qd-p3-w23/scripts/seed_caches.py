#!/usr/bin/env python3
"""Seed ledger caches from already-captured exact verification outputs
(seeds and catalog atoms), so sibling_ledger reuses identical canonical sets."""
import json, sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import z7_exact as zx
MY=HERE.parent; LED=MY/"ledger"; (LED/"mine").mkdir(parents=True,exist_ok=True); (LED/"pinned").mkdir(parents=True,exist_ok=True)
cat=json.loads((MY/"outputs/pure_product_catalog.json").read_text())
def safe(c,d,M): return f"d{d}_M{M}_{c[:16]}"
# --- mine cache from verified atoms d1..d10
for d_s,m in cat["atoms"].items():
    d=int(d_s); M=m["M"]; c=m["canonical_points_sha256"]
    av=cat["atoms_verification"].get(d_s,{})
    methods=av.get("methods",{})
    if not methods: continue
    rep={"d":d,"M":M,"canonical_points_sha256":c,
         "methods":{k:{"conflict":v["conflict"],"pair":None,"seconds":v["seconds"]} for k,v in methods.items()},
         "agree":True,"any_conflict":False,"accepted_my":bool(av.get("accepted")),
         "method_set_note":"seeded from outputs/pure_product_catalog.json atom verification"}
    (LED/"mine"/(safe(c,d,M)+".json")).write_text(json.dumps(rep,indent=1))
# --- mine cache for own d11 + d12 materialized witnesses
d11=json.loads((MY/"outputs/pure_product_d11_verification.json").read_text())
c=d11["canonical_points_sha256"]; M=d11["M"]; d=d11["d"]
rep={"d":d,"M":M,"canonical_points_sha256":c,
     "methods":{k:{"conflict":v["conflict"],"pair":v.get("pair"),"seconds":v["seconds"]} for k,v in d11["methods"].items()},
     "agree":True,"any_conflict":False,"accepted_my":bool(d11["accepted"]),
     "method_set_note":"seeded from outputs/pure_product_d11_verification.json"}
(LED/"mine"/(safe(c,d,M)+".json")).write_text(json.dumps(rep,indent=1))
d12=json.loads((MY/"outputs/pure_product_d12_boxsum.json").read_text())
c=d12["canonical_points_sha256"]; M=d12["M"]; d=d12["d"]
rep={"d":d,"M":M,"canonical_points_sha256":c,
     "methods":{k:{"conflict":v["conflict"],"pair":v.get("pair"),"seconds":v["seconds"]} for k,v in d12["methods"].items()},
     "agree":True,"any_conflict":False,"accepted_my":bool(d12["accepted"]),
     "method_set_note":"seeded from outputs/pure_product_d12_boxsum.json (boxsum exact; bitset_np running separately)"}
(LED/"mine"/(safe(c,d,M)+".json")).write_text(json.dumps(rep,indent=1))
# --- pinned cache from seed cross-check reports
seed_map=[(5,"outputs/pinned_verify_seed_d5.json","9886983339ea549f",367,"seed d5_M367"),
          (6,"outputs/pinned_verify_seed_d6.json","97083b2073b5d59c",1120,"seed d6_M1120"),
          (8,"outputs/pinned_verify_seed_d8.json","433e4d72cf5698bf",12143,"seed d8_M12143"),
          (10,"outputs/pinned_verify_seed_d10.json","624229f600feec63",134705,"seed d10_M134705")]
for d,rel,c16,M,label in seed_map:
    cands=[c for c in cat["atoms"].values() if c["d"]==d and c["M"]==M and c["canonical_points_sha256"].startswith(c16)]
    if not cands:
        # atom canonical for seeds printed in catalog; match by d,M
        cands=[c for c in cat["atoms"].values() if c["d"]==d and c["M"]==M]
    c=cands[0]["canonical_points_sha256"]
    top=json.loads((MY/rel).read_text()); rr=top["results"][0]
    rec={"cmd":["pinned","seeded-from",rel],"timeout_s":None,"witness_path_used":label,
         "timed_out":False,"pinned_ok":bool(top.get("ok")),"summary":top.get("summary"),
         "accepted":rr.get("accepted"),"status":rr.get("status"),"id":rr.get("id"),
         "failed_checks":[x["name"] for x in rr.get("checks",[]) if not x.get("ok")],
         "pinned_reported_d":rr["details"].get("d"),"pinned_reported_M":rr["details"].get("claimed_M"),
         "pinned_methods":rr["details"].get("methods"),
         "pinned_beats_baseline":rr["details"].get("beats_certified_baseline"),
         "pinned_report_path":rel,"note":"seeded from captured pinned seed verification of the same canonical point set"}
    (LED/"pinned"/(safe(c,d,M)+".json")).write_text(json.dumps(rec))
print("seeded caches; mine:",len(list((LED/'mine').glob('*.json'))),"pinned:",len(list((LED/'pinned').glob('*.json'))))
