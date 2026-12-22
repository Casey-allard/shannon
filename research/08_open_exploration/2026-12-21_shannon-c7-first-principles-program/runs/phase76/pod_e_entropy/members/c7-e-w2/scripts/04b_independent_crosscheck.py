#!/usr/bin/env python3
"""04b_independent_crosscheck.py -- zero-shared-code crosscheck of the best
candidate using the copied Phase73 w3 independent library (own_lib.py,
different RREF/MITM/trie/Decimal implementations from n21_lib/tensor_lib)."""
import json, sys, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
sys.path.insert(0,str(HERE)); sys.path.insert(0,str(HERE/"audit"))
import n21_lib as L
import own_lib as OL

def main():
    target=OUT/"03_struct_improved_D7633_candidate.json"
    if not target.exists(): target=OUT/"02_order_improved_D7633_candidate.json"
    with open(target) as f: obj=json.load(f)
    K=np.array(obj["K"],dtype=np.int64)%7
    checks=[]
    def chk(name,ok,detail=""):
        checks.append({"name":name,"ok":bool(ok),"detail":str(detail)})
        print(("PASS " if ok else "FAIL ")+name,detail,flush=True)
    t0=time.time()
    rr=OL.rref_gf7(K); chk("w3_rref_rank7_and_is_rref",rr is not None and OL.is_rref(K),str(rr[1] if isinstance(rr,tuple) else rr))
    # w3 brute hitting (different vectorized implementation, includes 6x multiples)
    hb=OL.hitting_brute(K)
    chk("w3_hitting_brute_bad0_of_823542",hb["bad"]==0 and hb["n_nonzero_codewords"]==823542,json.dumps({k:hb[k] for k in ["n_nonzero_codewords","bad","hit_min","hit_max"]}))
    hp=OL.hitting_projective(K)
    chk("w3_hitting_projective_all_lines_cover",hp["lines_missing_a_class"]==0 and hp["formula_matches_brute_per_line"],json.dumps(hp)[:200])
    t=time.time(); Dold,wtold=OL.mitm_D(K,return_weights=True); t_old=time.time()-t
    Dn,wtn=L.buildD(K)
    # convert old to 0/1/6 symbols
    Do=np.where(Dold==-1,6,Dold).astype(np.int8)
    set_o=set(map(tuple,Do.tolist())); set_n=set(map(tuple,Dn.tolist()))
    chk("w3_mitm_D_set_equals_n21_mitm",set_o==set_n,f"|w3|={len(set_o)} |n21|={len(set_n)} symdiff={len(set_o^set_n)}")
    chk("w3_mitm_weights_match",{tuple(d):int(w) for d,w in zip(Do.tolist(),wtold.tolist())}=={tuple(d):int(w) for d,w in zip(Dn.tolist(),wtn.tolist())},"")
    chk("D_size_7633",len(set_o)==7633,str(len(set_o)))
    tf=OL.trie_float(Dold)
    Ds=np.where(Dn==6,-1,Dn).astype(np.int8)
    stn=L.stats_from_D(Dn,wtn)
    md=max(abs(tf["R_phi"]-stn["R_phi"]),abs(tf["R2"]-stn["R2"]),abs(tf["R_J"]-stn["R_J"]),abs(tf["R_full"]-stn["R_full"]))
    chk("w3_trie_float_equals_n21_stats_within_1e-10",md<1e-10,f"maxdiff={md:.3e} w3_Rphi={tf['R_phi']!r}")
    getcontext().prec=80
    td=OL.trie_decimal(Dold,order=list(range(21)),prec=80)
    def ds(x,digits=70): return format(x,"."+str(digits)+"g")
    dec={k:ds(td[k],70) for k in ["R_phi","R2","R_J","R_full","Ea","target","Z","C_full"]}
    chk("w3_decimal80_Rphi_consistent_with_float",abs(float(td["R_phi"])-stn["R_phi"])<1e-12,f"{dec['R_phi']} vs {stn['R_phi']!r}")
    ok=all(c["ok"] for c in checks)
    out={"candidate":str(target),"checks":checks,"all_pass":ok,"n_checks":len(checks),"n_pass":sum(c["ok"] for c in checks),
         "stats_decimal80":dec,"elapsed_sec":round(time.time()-t0,2)}
    L.save_json(OUT/"04_independent_crosscheck.json",out)
    print("ALL",ok,out["n_pass"],"/",out["n_checks"])
    return 0 if ok else 1
if __name__=="__main__": sys.exit(main())
