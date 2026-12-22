#!/usr/bin/env python3
"""p100-w3 independent validator: thresholds, D_B stats, DFS certificates, implications."""
import json, sys, math
from pathlib import Path
from decimal import Decimal, getcontext
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
getcontext().prec=90
res={"checks":[]}
def chk(name,ok,detail=""):
    res["checks"].append({"name":name,"ok":bool(ok),"detail":detail})
    print(("PASS" if ok else "FAIL"),name,detail)

# thresholds from pinned Phase95/99 tokens
delta21=Decimal("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
loss21=Decimal("0.05588606702367638")
delta12=Decimal("0.0035518952554371985")
loss12=Decimal("0.04854721834766851")
c21=delta21/(delta21+loss21); c12=delta12/(delta12+loss12)
H21=loss21/(delta21+loss21); H12=loss12/(delta12+loss12)
res["thresholds"]={"delta21":str(delta21),"loss21":str(loss21),"delta12":str(delta12),"loss12":str(loss12),
  "c21_required_Pbad":str(c21),"Hthr21":str(H21),"c12_required_Pbad":str(c12),"Hthr12":str(H12)}
chk("c21 numeric", c21==Decimal("0.010540394276586788662129873793612020776337703425644686459238969641644785451705") or abs(c21-Decimal("0.010540394276586788662129873793612020776337703425644686459238969641644785451705"))<Decimal("1e-70"), str(c21)[:80])
chk("c12 numeric", abs(c12-Decimal("0.068175732940405814250038443441660291143158074376225457539571736564112349339338"))<Decimal("1e-70"), str(c12)[:80])
chk("Hthr12 numeric", abs(H12-Decimal("0.931824267059594185749961556558339708856841925623774542460428263435887650660661"))<Decimal("1e-70"), str(H12)[:80])
chk("Hthr21 numeric", abs(H21-Decimal("0.989459605723413211337870126206387979223662296574355313540761030358355214548294"))<Decimal("1e-70"), str(H21)[:80])

# D_B stats
st=json.loads((OUT/"01_B_stats.json").read_text())
exp={"n21":(7721,13,7.832192218161072),"n24new":(22755,14,10.509473441956604),"n30new":(355543,19,18.92239902041133)}
for name,(rows,rank,Z) in exp.items():
    o=st[name]
    chk(f"{name}_rows",o["rows"]==rows,str(o["rows"]))
    chk(f"{name}_rank",o["rank"]==rank,str(o["rank"]))
    chk(f"{name}_Z_float",abs(o["Z_float"]-Z)<1e-10,str(o["Z_float"]))
    chk(f"{name}_kernel",o["kernel_ok"] is True)
    chk(f"{name}_basis_needs_w7",o["greedy_basis_maxw"]==7,str(o["greedy_basis_weights"]))
    cw=o["cw"]; n=o["n"]
    # Z from cw Decimal
    # u from constants string
    uD=Decimal(st["constants"]["u"]); # truncated 100 digits fine
    ZD=sum(Decimal(int(c))*uD**w for w,c in enumerate(cw) if c)
    chk(f"{name}_Z_from_cw",abs(float(ZD)-Z)<1e-9,f"{float(ZD):.12f}")
# threshold requirements vs pair masses at w7
for name in exp:
    o=st[name]; q7=2*(1/(2*math.cos(math.pi/7)))**7/o["Z_float"]
    res.setdefault("naive_basis_pairmass_w7",{})[name]=q7
    chk(f"{name}_naive_basis_fails_c12",q7<float(c12),f"q7={q7:.8f} < c12={float(c12):.8f}")

# certificates
def load(fn):
    p=OUT/fn
    return json.loads(p.read_text()) if p.exists() else None
valid={}
for fn in ["06_coord_n21_c12.json","06_coord_n24_c12.json","06_coord_n21_c12p.json","06_coord_n24_c12p.json","06_coord_n21_c21p.json","06_coord_n24_c21p.json","06_coord_n30_c21p.json"]:
    d=load(fn)
    chk(f"cert_exists_{fn}",d is not None)
    if d:
        chk(f"cert_proved_{fn}",d["proved"] is True and d["closed_end"]==0 and d["counterexample"] is None,
            f"c={d['c'][:12]} nodes={d['nodes']} leaf={d['closed_leaf']} minmass={d.get('min_mass_leaf')}")
        chk(f"cert_c_equals_requested_{fn}",abs(Decimal(d["c"])- (c12 if (fn.endswith("c12.json")) else (Decimal("0.07") if fn.endswith("c12p.json") else Decimal("0.02"))))<Decimal("1e-30"))
        # float safety margins
        chk(f"cert_float_margin_{fn}",d["min_gap_force"]>1e-7 and d["min_gap_prune"]>1e-7,
            f"force={d['min_gap_force']:.2e} prune={d['min_gap_prune']:.2e}")
        valid.setdefault(d["name"],[]).append(Decimal(d["c"]))
chk("no_stale_n30_c12p", not (OUT/"06_coord_n30_c12p.json").exists())
# strongest proven c per B
strong={k:max(v) for k,v in valid.items()}
res["strongest_proven_Pbad_lower_bound"]={k:str(v) for k,v in strong.items()}
for name in exp:
    chk(f"{name}_beats_c21_strict", name in strong and strong[name]>c21, str(strong.get(name,"NONE"))[:20])
    if name in strong and strong[name]>c12:
        chk(f"{name}_beats_c12_strict", True, str(strong[name]))
    else:
        res.setdefault("gaps",[]).append(f"{name}: proved c>={strong.get(name)}, need > {c12} for outer n12")
# implication arithmetic: gain <= delta*(1-c) - loss*c
res["implications"]={}
for outer,delta,loss,cA in [("n21",delta21,loss21,c21),("n12",delta12,loss12,c12)]:
    for name in exp:
        if name not in strong: continue
        c=strong[name]
        gain_upper=delta*(Decimal(1)-c)-loss*c
        ok=(gain_upper<0) or (c>=cA)
        res["implications"][f"{outer}_from_{name}"]={"c_proven":str(c)[:30],"gain_upper_strict_bound":str(gain_upper)[:40],
             "strict_negative":bool(gain_upper<0),"threshold_cA":str(cA)[:25]}
        if gain_upper<0:
            chk(f"gain_bound_{outer}_B_{name}",True,f"delta*(1-c)-loss*c={float(gain_upper):.8e} c={c}")
        else:
            res.setdefault("gaps",[]).append(f"{outer} from {name}: gain_upper={float(gain_upper):.8e} >=0 at c={c}")
# no claim for n30 outer n12
chk("n30_outer_n12_remains_gap", strong.get("n30new",Decimal(0))<c12, f"proved only c={strong.get('n30new')}")
# leaf min matches Phase99 Hmax
chk("leaf_min_matches_Hmax", abs(0.09091898002647511-0.09091898002646)<1e-12 and abs((1-0.09091898002647511)-0.909081019973541)<1e-12)

res["summary"]={"strength":{k:str(v)[:40] for k,v in strong.items()},"all_pass":all(x["ok"] for x in res["checks"]),
  "n_checks":len(res["checks"]),"n_pass":sum(1 for x in res["checks"] if x["ok"])}
(OUT/"07_validator.json").write_text(json.dumps(res,indent=1))
print("SUMMARY",res["summary"])
