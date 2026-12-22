#!/usr/bin/env python3
"""Phase100 c7-e-w5 PTC audit summary: consolidate own and peer outputs."""
from __future__ import annotations
import json, time
from pathlib import Path
from decimal import Decimal, getcontext
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; OUT=MEM/"outputs"
MEMBERS=MEM.parent
getcontext().prec=100
CHECKS=[]
def chk(name,ok,detail=""):
    CHECKS.append({"check":name,"pass":bool(ok),"detail":str(detail)[:900]})
def load(p,default=None):
    try: return json.loads(Path(p).read_text())
    except Exception: return default

base=load(OUT/"01_base_audit.json"); span=load(OUT/"02_span_audit.json"); ex=load(OUT/"03_exact_Rphi.json")
w1b=load(MEMBERS/"c7-e-w1/outputs/01_build_B.json"); w1h=load(MEMBERS/"c7-e-w1/outputs/02_hw_search.json")
w2b=load(MEMBERS/"c7-e-w2/outputs/01_build_D.json"); w2h=load(MEMBERS/"c7-e-w2/outputs/02_H_search.json")
w3s=load(MEMBERS/"c7-e-w3/outputs/01_B_stats.json")
dfs={tag:load(MEMBERS/f"c7-e-w3/outputs/03_dfs_{tag}_c21.json") for tag in ("n21","n24","n30")}
# c12 outputs (if any)
c12dfs={tag:load(MEMBERS/f"c7-e-w3/outputs/05_opt_{tag}_c12.json") for tag in ("n21","n24","n30")}
opt21={tag:load(MEMBERS/f"c7-e-w3/outputs/05_opt_{tag}_c21.json") for tag in ("n21","n24","n30")}
R=span["result"]["B"]
# exact values
d21=Decimal("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
loss21=Decimal("0.05588606702368182")
d12=Decimal("0.0035518952554371985"); loss12=Decimal("0.04854721834766851")
pstar=Decimal("0.526047541800843515323827385989659804076866996857")
Hthr21=loss21/(d21+loss21); Hthr12=loss12/(d12+loss12)
c21=1-Hthr21; c12=1-Hthr12
Bmax21=d21*(1-pstar)/(d21+loss21); Bmax12=d12*(1-pstar)/(d12+loss12)
Hstar=Decimal("0.909081")
gain21=d21*Hstar-loss21*(1-Hstar); gain12=d12*Hstar-loss12*(1-Hstar)
# checks
for name in ("n21","n24new","n30new"):
    chk(f"exact_D_size_{name}", R[name]["D"] in (7721,22755,355543), R[name]["D"])
    chk(f"span_dim_{name}", R[name]["dimW"]=={"n21":13,"n24new":14,"n30new":19}[name] and R[name]["defect"]=={"n21":1,"n24new":2,"n30new":1}[name], (R[name]["dimW"],R[name]["defect"]))
    chk(f"literal_HB_witness_{name}", R[name]["witness_P0"]=="1", "P0=1, not rate counterexample")
chk("Rphi_exact_n21",ex["checks"][0]["pass"],ex["checks"][0]["detail"])
chk("Rphi_exact_n24new",ex["checks"][1]["pass"],ex["checks"][1]["detail"])
chk("Rphi_exact_n30new",ex["checks"][2]["pass"],ex["checks"][2]["detail"])
chk("w1_build_dims", all(w1b[t]["dimW"]==R[t]["dimW"] and w1b[t]["rankK"]==R[t]["rankK"] and w1b[t]["D_size"]==R[t]["D"] and w1b[t]["codim_kerK_minus_W"]==R[t]["defect"] for t in R), "match")
chk("w2_build_dims", all(w2b[t]["rankD"]==R[t]["dimW"] and w2b[t]["D"]==R[t]["D"] for t in R), "match")
chk("w3_build_rank", all(w3s[t]["rank"]==R[t]["dimW"] and w3s[t]["rows"]==R[t]["D"] for t in R), "match")
# w1 nonzero-W search
for t in ("n21","n24new","n30new"):
    o=w1h[t]
    chk(f"w1_search_nonzero_{t}", any(o["hill_w"]) and any(o["ils_w"]) and abs(o["hill_best"]-0.9090810199735)<1e-10 and abs(o["pair_best"]-0.9090810199735)<1e-9 and abs(o["best_q"]-0.9090810199735)<1e-9,
        (o["hill_best"],o["pair_best"],o["best_q"],"hill_w_nonzero="+str(any(o["hill_w"]))))
for t in ("n21","n24new","n30new"):
    o=w2h[t]
    chk(f"w2_search_nonzero_{t}", any(o["best_c"]) and abs(o["best_H"]-0.9090810199735)<1e-10 and abs(o["H_direct_a"]-o["best_H"])<1e-12,
        (o["best_H"],o["best_c"][:20]))
# w3 c21 proofs after Z correction: n21/n24 exact corrected 03; n30 old 03 stale/invalid -> optimized float-gap 05_opt_n30_c21
import os, time as _tm
mt03=os.path.getmtime(MEMBERS/"c7-e-w3/scripts/03_forced_dfs.py")
for tag,t in (("n21","n21"),("n24","n24new")):
    o=dfs[tag]; valid03=os.path.getmtime(MEMBERS/f"c7-e-w3/outputs/03_dfs_{tag}_c21.json")>=mt03-0.01
    chk(f"w3_corrected_c21_proved_{t}", valid03 and bool(o and o.get("proved")) and o.get("closed_end")==0, o)
o30=opt21["n30"]
chk("w3_corrected_c21_proved_n30new", bool(o30 and o30.get("proved")) and o30.get("closed_end")==0 and o30.get("min_gap_force",0)>1e-9 and o30.get("min_gap_prune",0)>1e-9, o30)
chk("w3_old_n30_c21_rejected", os.path.getmtime(MEMBERS/"c7-e-w3/outputs/03_dfs_n30_c21.json")<mt03-0.01, "old 03_dfs_n30_c21 stale from wrong-Z run, not accepted")
# c threshold arithmetic
chk("c21_exact_definition", abs(c21-Decimal("0.01054039427658577"))<Decimal("1e-16"), str(c21))
chk("c12_exact_definition", abs(c12-Decimal("0.068175732940405814"))<Decimal("1e-16"), str(c12))
chk("w3_c21_matches_c21_or_stronger", all(Decimal(dfs[t]["c"])>=c21-Decimal("1e-18") for t in ("n21","n24","n30")), {t:dfs[t]["c"][:30] for t in dfs})
chk("c21_gt_Bmax21", c21>Bmax21, (str(c21),str(Bmax21)))
chk("c12_gt_Bmax12", c12>Bmax12, (str(c12),str(Bmax12)))
chk("gain_at_Hstar_n21_negative", gain21<0, str(gain21))
chk("gain_at_Hstar_n12_negative", gain12<0, str(gain12))
# c12 optimized float-gap DFS status
def opt_ok(o):
    return bool(o and o.get("proved") and o.get("closed_end")==0 and o.get("min_gap_force",0)>1e-9 and o.get("min_gap_prune",0)>1e-9)
for tag,t in (("n21","n21"),("n24","n24new"),("n30","n30new")):
    chk(f"w3_opt_c12_proved_{t}", opt_ok(c12dfs[tag]), c12dfs[tag])
chk("w3_c12_bound_proved_all", all(opt_ok(c12dfs[t]) for t in ("n21","n24","n30")), "n30 c12 output exists but proved=false (node cap, ok=false, 11095 nodes); only n21,n24 c12 proved")
# outer n12 ideal lower bounds
R0={"n21":Decimal("0.946897810168119208484079903856647386892399686778280027321620223752462405520897363829"),
    "n24new":Decimal("1.099236811613770282729227409438451878214052738885295547012678211797675434855873073866"),
    "n30new":Decimal("1.365633219567450054111526131447831309342704772765494516826427521211847346856622356155")}
# use exact Rphi decimals from ex for R0
R0={"n21":Decimal(ex["result"]["n21"]["R_phi"]),"n24new":Decimal(ex["result"]["n24new"]["R_phi"]),"n30new":Decimal(ex["result"]["n30new"]["R_phi"])}
R12min=Decimal("0.5555363850341766"); gamma=Decimal("0.045075458809145327895")
nB={"n21":21,"n24new":24,"n30new":30}
ideal={}
for k in R0:
    ideal[k]={"ideal_lb_rate":str((R0[k]+R12min)/Decimal(nB[k]+12)),
              "eff_lb_rate_at_pstar":str((R0[k]+R12min-d12*pstar)/Decimal(nB[k]+12)),
              "margin_above_gamma":str((R0[k]+R12min-d12*pstar)/Decimal(nB[k]+12)-gamma)}
    chk(f"outerA12_excluded_ideal_{k}", Decimal(ideal[k]["margin_above_gamma"])>Decimal("0.0003"), ideal[k])
summary={
 "phase":100,"member":"c7-e-w5","role":"PTC independent audit","timestamp":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),
 "verdict":"PASS AFTER w3 Z CORRECTION (old c21 all3 invalid): literal H_B=1 requires a|_W!=0; corrected c21 proved n21/n24 (03) and n30 (05_opt float-gap); c12 proved n21/n24 only, n30 pending; outer A=n12 excluded by ideal rates",
 "checks":CHECKS,
 "counts":{"total":len(CHECKS),"pass":sum(1 for c in CHECKS if c["pass"]),"fail":sum(1 for c in CHECKS if not c["pass"])},
 "exact_values":{
   "D":{"n21":7721,"n24new":22755,"n30new":355543},
   "dimW":{"n21":13,"n24new":14,"n30new":19},
   "dimWperp":{"n21":8,"n24new":10,"n30new":11},
   "defect_dim":{"n21":1,"n24new":2,"n30new":1},
   "Z":{"n21":"7.832192218161070491736747279212101511871199076299168244956467855477109940146299467","n24new":"10.509473441956600183053041368687689075358434600677376043761264458343889234475793276","n30new":"18.92239902041132303014853349940095956890505526242466870220122994167269666375897730"},
   "Rphi_exact_79digits":{k:ex["result"][k]["R_phi"][:90] for k in ex["result"]},
   "H_B_W_weight_le_2_max":{k:R[k]["max_weight_le_2_mass_nonzero_on_W"] for k in R},
   "best_weight2":{k:R[k]["best_desc"] for k in R},
   "literal_HB_counterexample_witness":{k:R[k]["witness_a_mod7"] for k in R},
   "Hthr21":str(Hthr21),"Hthr12":str(Hthr12),
   "c21_outside_needed":str(c21),"c12_outside_needed":str(c12),
   "Bmax21":str(Bmax21),"Bmax12":str(Bmax12),
   "gain_at_Hstar_n21":str(gain21),"gain_at_Hstar_n12":str(gain12),
   "delta21":str(d21),"loss_min21":str(loss21),"delta12":str(d12),"loss_min12":str(loss12),
   "pstar":str(pstar),
   "outerA12_ideal":ideal,
   "c12_bound_status":{"proved_by_w3_opt":{t:bool(c12dfs[t] and c12dfs[t].get("proved")) for t in ("n21","n24","n30")},"note":"corrected w3: c21 n21/n24 exact corrected 03, n30 optimized float-gap 05_opt; c12 n21/n24 optimized float-gap proved; n30 c12 output proved=false (node cap, 11095 nodes). c12=.068175732940405814 (not .068158)."}
 },
 "peer_outputs_audited":{},
}
for d in ("c7-e-w1","c7-e-w2","c7-e-w3"):
    basep=MEMBERS/d
    files=sorted(str(p.relative_to(basep)) for p in basep.rglob("*") if p.is_file())
    summary["peer_outputs_audited"][d]={"files":files,"has_README":(basep/"README.md").exists(),"has_submission":(basep/"submission.json").exists() or (basep/"submission.md").exists()}
(OUT/"05_ptc_summary.json").write_text(json.dumps(summary,indent=1))
print(json.dumps({"counts":summary["counts"],"fails":[c for c in CHECKS if not c["pass"]]},indent=1))
