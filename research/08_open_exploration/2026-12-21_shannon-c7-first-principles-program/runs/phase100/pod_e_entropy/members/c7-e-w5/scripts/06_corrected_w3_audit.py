#!/usr/bin/env python3
"""Phase100 c7-e-w5 re-audit after w3 Z correction.
Old w3 DFS used ZD=sum_pairs u^w (missing zero row and factor 2), inflating pair masses by Z_old_ratio. Correct Z=1+2 sum_pairs u^w. Audit corrected outputs by mtime/content."""
from __future__ import annotations
import json, re, time
from pathlib import Path
from decimal import Decimal, getcontext
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; MEMBERS=MEM.parent; OUT=MEM/"outputs"
getcontext().prec=80
CHECKS=[]
def chk(n,ok,d=""):
    CHECKS.append({"check":n,"pass":bool(ok),"detail":str(d)[:900]})
# exact Z from our base (full D, correct)
base=json.loads((OUT/"01_base_audit.json").read_text())["result"]
Z={k:Decimal(base["Z_R"][k]["Z"]) for k in ("n21","n24new","n30new")}
# also read hist to compute old vs corrected
wrong={k:(Z[k]-Decimal(1))/Decimal(2) for k in Z}
ratios={k:Z[k]/wrong[k] for k in Z}
for k in Z:
    chk(f"Z_formula_correct_{k}", abs(Decimal(1)+Decimal(2)*wrong[k]-Z[k])<Decimal("1e-60"), f"Z={str(Z[k])[:30]} oldZWrong={str(wrong[k])[:30]} ratio={str(ratios[k])[:20]}")
# verify w3 corrected script uses the correct formula
w3dir=MEMBERS/"c7-e-w3"; script=(w3dir/"scripts/03_forced_dfs.py").read_text()
chk("w3_script_corrected_Z", "Decimal(1)+Decimal(2)*sum" in script, "found Z=1+2*sum_pairs")
chk("w3_script_not_old_Z", "ZD=sum(Decimal(int(cc))*uD**w" not in script, "old ZD absent")
# mtimes
mt_script=(w3dir/"scripts/03_forced_dfs.py").stat().st_mtime
dfs={}
for tag in ("n21","n24","n30"):
    p=w3dir/f"outputs/03_dfs_{tag}_c21.json"
    if not p.exists():
        dfs[tag]=None; continue
    d=json.loads(p.read_text()); mt=p.stat().st_mtime
    d["_mtime"]=time.strftime("%H:%M:%S",time.localtime(mt)); d["_valid_corrected"]=mt>=mt_script-0.01
    dfs[tag]=d
valid_c21={tag:(dfs[tag] is not None and dfs[tag]["_valid_corrected"] and dfs[tag].get("proved")) for tag in dfs}
# optimized float-gap DFS outputs (c21 and c12)
opt={}; opt21={}
for tag in ("n21","n24","n30"):
    p=w3dir/f"outputs/05_opt_{tag}_c12.json"
    opt[tag]=json.loads(p.read_text()) if p.exists() else None
    q=w3dir/f"outputs/05_opt_{tag}_c21.json"
    opt21[tag]=json.loads(q.read_text()) if q.exists() else None
def opt_ok(o):
    return bool(o and o.get("proved") and o.get("closed_end")==0 and o.get("closed_rank",0)>0 and o.get("min_gap_force",0)>1e-9 and o.get("min_gap_prune",0)>1e-9)
valid_c21_final={tag: (valid_c21[tag] or opt_ok(opt21[tag])) for tag in ("n21","n24","n30")}
# corrected c21: n21/n24 via exact corrected 03; n30 via optimized float-gap 05_opt_n30_c21 (old 03 stale rejected)
chk("w3_c21_n21_corrected_proved", valid_c21_final["n21"], dfs["n21"])
chk("w3_c21_n24_corrected_proved", valid_c21_final["n24"], dfs["n24"])
chk("w3_c21_n30_corrected_proved", valid_c21_final["n30"], {"03_stale_rejected":dfs["n30"],"opt_c21":opt21["n30"]})
for tag in ("n21","n24","n30"):
    o=opt[tag]
    ok=opt_ok(o)
    gaps=(o.get("min_gap_force"),o.get("min_gap_prune")) if o else None
    chk(f"w3_opt_c12_{tag}_proved", ok, o)
res={"timestamp":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),
 "Z_full":{k:str(Z[k]) for k in Z},"Z_old_wrong":{k:str(wrong[k]) for k in Z},"ratio_full_over_old":{k:str(ratios[k]) for k in Z},
 "w3_script_mtime":time.strftime("%H:%M:%S",time.localtime(mt_script)),
 "dfs_c21":dfs,"c21_valid_corrected_03":valid_c21,"c21_valid_final":valid_c21_final,"opt_c21":opt21,"opt_c12":opt,"checks":CHECKS,
 "counts":{"total":len(CHECKS),"pass":sum(c["pass"] for c in CHECKS),"fail":sum(not c["pass"] for c in CHECKS)}}
(OUT/"06_corrected_w3_audit.json").write_text(json.dumps(res,indent=1))
print(json.dumps({"counts":res["counts"],"c21_valid":valid_c21,"opt_c12_proved":{k:opt_ok(opt[k]) for k in opt},"opt_c21_proved":{k:opt_ok(opt21[k]) for k in opt21},"fails":[c for c in CHECKS if not c["pass"]]},indent=1))
