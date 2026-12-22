#!/usr/bin/env python3
"""05_finalize.py -- merge all w2 search outputs, exact-recompute the best
candidates, high-precision Decimal80 stats, write outputs/final_summary.json."""
from __future__ import annotations
import glob, json, os, sys, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/"outputs"
sys.path.insert(0,str(HERE))
import n21_lib as L
import p74_order as O

BASE_RPHI_STATS = 0.9677050396321487
def rj(p):
    try:
        with open(p) as f: return json.load(f)
    except Exception: return None

def main():
    t0=time.time()
    base=rj(OUT/"01_baseline_verification.json")
    peer_val=rj(OUT/"02_peer_D7633_validation.json")
    new_val=rj(OUT/"03_newbest_validation.json")
    new_cand=rj(OUT/"02_order_improved_D7633_candidate.json")
    peer_cand=rj(OUT/"peer_best_D7633_candidate.json")
    struct_cand=rj(OUT/"03_struct_improved_D7633_candidate.json")
    struct_val=rj(OUT/"05_struct_improved_validation.json")
    xcheck=rj(OUT/"04_independent_crosscheck.json")
    # ---- order worker states ----
    order_workers=[]
    for p in sorted(glob.glob(str(OUT/"states"/"order_*.json"))):
        d=rj(p)
        if not d: continue
        b=d.get("best") or {}
        c=d.get("counts") or {}
        order_workers.append({"tag":d.get("tag",Path(p).stem),"role":d.get("role"),"code":d.get("code"),
            "elapsed_sec":d.get("elapsed_sec"),"complete":d.get("complete"),
            "order_evals":int(c.get("order_evals",0)),"improvements":int(c.get("improvements",0)),
            "beam_expansions":int(c.get("beam_expansions",0)),"beam_levels":int(c.get("beam_levels",0)),
            "best_R_phi_fast":b.get("R_phi"),"best_order":b.get("order")})
    order_totals={"workers":len(order_workers),
        "order_evals":sum(w["order_evals"] for w in order_workers),
        "beam_expansions":sum(w["beam_expansions"] for w in order_workers),
        "beam_levels":sum(w["beam_levels"] for w in order_workers),
        "improvements":sum(w["improvements"] for w in order_workers)}
    # ---- structural worker outputs ----
    struct_workers=[]; struct_totals={"proposals":0,"feasible":0,"rank_fail":0,"infeasible":0,"hit_checks":0,"workers":0}
    best_struct=None; all_top_nat=[]
    for p in sorted(glob.glob(str(OUT/"struct"/"struct_*.json"))):
        d=rj(p)
        if not d: continue
        c=d.get("counts") or {}
        struct_workers.append({"tag":d.get("tag"),"elapsed_sec":d.get("elapsed_sec"),
            "proposals":c.get("proposals",0),"feasible":c.get("feasible",0),
            "rank_fail":c.get("rank_fail",0),"infeasible":c.get("infeasible",0)})
        struct_totals["workers"]+=1
        for k in ["proposals","feasible","rank_fail","infeasible","hit_checks"]:
            struct_totals[k]+=int(c.get(k,0))
        for r in (d.get("top") or []):
            if "best_R_phi" not in r: continue
            rec={"tag":d.get("tag"),"source":r.get("source"),"D":r.get("D"),
                 "natural_R_phi":r.get("natural_R_phi"),"best_R_phi":r.get("best_R_phi"),
                 "K":r.get("K")}
            all_top_nat.append(rec)
            if best_struct is None or r.get("best_R_phi",9)<best_struct.get("best_R_phi",9):
                best_struct=rec
    all_top_nat.sort(key=lambda r:r.get("best_R_phi",9))
    own_struct_best_nat=min([r["natural_R_phi"] for r in all_top_nat], default=None)
    # ---- order best across states (FastOrder values) ----
    order_best=None
    for w in order_workers:
        if w["best_R_phi_fast"] is None: continue
        if order_best is None or w["best_R_phi_fast"]<order_best["R_phi"]:
            order_best={"R_phi":w["best_R_phi_fast"],"order":w["best_order"],"tag":w["tag"],"code":w["code"]}
    # ---- exact recomputation of best validated candidate ----
    def recompute(K):
        R,piv=L.rref_mod7(np.array(K,dtype=np.int64))
        bad=L.hitting_bad(R)
        D,wt=L.buildD(R); st=L.stats_from_D(D,wt)
        return {"K":[[int(x) for x in row] for row in R.tolist()],"pivots":[int(x) for x in piv],
                "rank":7,"hit_bad":int(bad),"D":int(st["D"]),
                "R_phi":float(st["R_phi"]),"R2":float(st["R2"]),"R_J":float(st["R_J"]),
                "R_full":float(st["R_full"]),"E_a":float(st["E_a"]),"target":float(st["target"]),
                "C_full":float(st["C_full"]),"Z":float(st["Z"])}
    cands=[]
    if struct_cand: cands.append(("struct_improved_D7633",struct_cand,struct_val,
        "own single-entry edit of order-improved D7633 candidate -> new best"))
    if new_cand: cands.append(("order_improved_D7633",new_cand,new_val,
        "own wide order descent on peer D7633 candidate -> new best"))
    if peer_cand: cands.append(("peer_D7633",peer_cand,peer_val,
        "peer Pod S w1 D7633 candidate, independent validation"))
    best=None; best_label=None
    for label,cand,val,prov in cands:
        if not (val and val.get("all_pass")): continue
        rec=recompute(cand["K"]); rec["provenance"]=prov
        if best is None or rec["R_phi"]<best["R_phi"]-1e-15:
            best=rec; best_label=label
    # baseline record info
    base_info={"R_phi_float":BASE_RPHI_STATS,"source":"outputs/01_baseline_verification.json",
               "all_pass":bool(base and base.get("all_pass")),
               "n_pass":base.get("n_pass") if base else None,"n_checks":base.get("n_checks") if base else None,
               "stats_decimal80":base.get("stats_decimal80") if base else None}
    # Decimal80 for the best candidate via independent w3-style own_lib
    dec=None
    if best is not None:
        try:
            getcontext().prec=80
            import audit.own_lib as OL
            Kbest=np.array(best["K"],dtype=np.int64)
            D,wt=L.buildD(Kbest)
            DS=np.where(D==6,-1,D).astype(np.int8)
            td=OL.trie_decimal(DS, order=list(range(21)), prec=80)
            def ds(x,digits=70): return format(x,"."+str(digits)+"g")
            dec={k:ds(td[k],70) for k in ["R_phi","R2","R_J","R_full","Ea","target","Z","C_full"]}
        except Exception as e:
            dec={"error":repr(e)}
    summary={
      "phase":74,"member":"c7-e-w2","pod":"pod_e_entropy","generated":time.strftime("%Y-%m-%d %H:%M:%S"),
      "task":"independent verification of ordered n21 record + deep multi-start order/structural search",
      "baseline_verification":base_info,
      "peer_D7633_validation":({"all_pass":peer_val.get("all_pass"),"n_pass":peer_val.get("n_pass"),"n_checks":peer_val.get("n_checks"),
          "R_phi":peer_val.get("candidate",{}).get("R_phi"),"R2":peer_val.get("candidate",{}).get("R2"),
          "D":peer_val.get("candidate",{}).get("D")} if peer_val else None),
      "newbest_validation":({"all_pass":new_val.get("all_pass"),"n_pass":new_val.get("n_pass"),"n_checks":new_val.get("n_checks"),
          "R_phi":new_val.get("candidate",{}).get("R_phi"),"R2":new_val.get("candidate",{}).get("R2"),
          "D":new_val.get("candidate",{}).get("D")} if new_val else None),
      "struct_improved_validation":({"all_pass":struct_val.get("all_pass"),"n_pass":struct_val.get("n_pass"),"n_checks":struct_val.get("n_checks"),
          "R_phi":struct_val.get("candidate",{}).get("R_phi"),"R2":struct_val.get("candidate",{}).get("R2"),
          "D":struct_val.get("candidate",{}).get("D")} if struct_val else None),
      "independent_crosscheck":({"all_pass":xcheck.get("all_pass"),"n_pass":xcheck.get("n_pass"),"n_checks":xcheck.get("n_checks")} if xcheck else None),
      "order_search":{"totals":order_totals,"workers":order_workers,"best_order_found":order_best},
      "struct_search":{"totals":struct_totals,"workers":struct_workers,
          "own_best_natural_R_phi":own_struct_best_nat,"top_records":all_top_nat[:15]},
      "best_overall":best,"best_label":best_label,"best_decimal80":dec,
      "best_vs_baseline":{"delta_R_phi":(best["R_phi"]-BASE_RPHI_STATS) if best else None,
          "improved":(best["R_phi"]<BASE_RPHI_STATS-1e-12) if best else False},
      "corridor_unchanged":True,"elapsed_sec":round(time.time()-t0,2)}
    L.save_json(OUT/"final_summary.json",summary)
    print("best label",best_label)
    if best:
        print("best R_phi",repr(best["R_phi"]),"R2",repr(best["R2"]),"D",best["D"],"hit_bad",best["hit_bad"])
        print("delta vs baseline",best["R_phi"]-BASE_RPHI_STATS)
    print("order totals",order_totals); print("struct totals",struct_totals)
    if dec and "R_phi" in dec: print("decimal80 R_phi",dec["R_phi"])
    return 0
if __name__=="__main__": sys.exit(main())
