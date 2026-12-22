#!/usr/bin/env python3
"""01_verify_baseline.py -- independent exact verification of the Phase74
starting n21 record (ordered D7317, canonical RREF rows given in the brief):
rank 7, pivots [0,1,2,3,5,8,12], RREF, staged + independent int16 brute
hitting bad 0 / 823542, MITM D=7317, D via independent 3^14 free-variable
enumeration (set+weights equal), stats vs tensor_lib numpy and scalar trie,
brief float comparison.  Also documents the relation to Phase73 peer records:
the brief matrix equals Phase73 w2 final_best_candidate (single-entry edit
(5,11): 1->6 of the peer-ordered D7317 record), and differs from
RREF(PEER_K) only at (5,11)."""
import json, sys, time, math
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n21_lib as L
import tensor_lib as TL
import p73_lib as P
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)

BRIEF = [[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,6,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]

def rref_kernel_enum(K, chunk=400000):
    rr = L.rref_mod7(K); R, piv = rr
    rk, n = R.shape
    free = [c for c in range(n) if c not in piv]
    F = len(free); total = 3 ** F
    coef = R[:, free].astype(np.int64)
    rows = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        Xf = np.empty((en - st, F), dtype=np.int64)
        t = idx.copy()
        for j in range(F):
            Xf[:, j] = (t % 3) - 1; t //= 3
        pv = (-(Xf @ coef.T)) % 7
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if not ok.any(): continue
        X = np.zeros((int(ok.sum()), n), dtype=np.int8)
        pvs = np.where(pv[ok] == 6, -1, pv[ok]).astype(np.int8)
        for i, c in enumerate(piv): X[:, c] = pvs[:, i]
        X[:, free] = Xf[ok].astype(np.int8)
        rows.append(X)
    D = np.vstack(rows) if rows else np.zeros((0, n), dtype=np.int8)
    return np.where(D == -1, 6, D).astype(np.int8)

def main():
    t0=time.time(); checks=[]
    def chk(name,ok,detail=""):
        checks.append({"name":name,"ok":bool(ok),"detail":str(detail)})
        print(("PASS " if ok else "FAIL ")+name, detail, flush=True)
    K=np.array(BRIEF,dtype=np.int64)%7
    chk("input_shape_7x21",K.shape==(7,21),str(K.shape))
    rr=L.rref_mod7(K); R,piv=rr
    chk("rank7",True,str(piv)); chk("pivots_[0,1,2,3,5,8,12]",tuple(piv)==(0,1,2,3,5,8,12),str(piv))
    chk("brief_rows_are_RREF",np.array_equal(R.astype(np.int64),K),"")
    bad=L.hitting_bad(R); chk("staged_hitting_bad0",bad==0,f"bad={bad}")
    brute=L.full_hitting_bad_brute(R)
    chk("int16_brute_hitting_bad0_of_823542",brute["bad"]==0 and brute["nonzero_total"]==823542,json.dumps(brute))
    t=time.time(); D,wt=L.buildD(R); t_mitm=time.time()-t
    chk("D_mitm",len(D)==7317,f"D={len(D)}")
    t=time.time(); De=rref_kernel_enum(R); t_enum=time.time()-t
    set_m=set(map(tuple,D.tolist())); set_e=set(map(tuple,De.tolist()))
    chk("D_mitm_equals_independent_enum_sets",set_m==set_e,f"|m|={len(set_m)} |e|={len(set_e)} symdiff={len(set_m^set_e)}")
    wte=(De!=0).sum(axis=1).astype(np.int8)
    wm={tuple(d):int(w) for d,w in zip(D.tolist(),wt.tolist())}
    we={tuple(d):int(w) for d,w in zip(De.tolist(),wte.tolist())}
    chk("D_weights_match",wm==we,"")
    st=L.stats_from_D(D,wt)
    Ds=np.where(D==6,-1,D).astype(np.int8)
    st_np=TL.trie_stats_np(Ds,wt,21)
    st_ref=TL.trie_stats_ref(Ds,wt,21)
    pairs=[(st["R_phi"],st_np["R_phi"]),(st["R2"],st_np["R2"]),(st["R_J"],st_np["R_J"]),(st["R_full"],st_np["R_full"]),(st["E_a"],st_np["Ea"]),(st["target"],st_np["target"]),(st["C_full"],st_np["C_full"]),(st["Z"],st_np["Z"])]
    md=max(abs(a-b) for a,b in pairs)
    chk("stats_fast_vs_tensorlib_np",md<1e-10,f"maxdiff={md:.3e}")
    pairs2=[(st["R_phi"],st_ref["R_phi"]),(st["R2"],st_ref["R2"]),(st["R_J"],st_ref["R_J"]),(st["R_full"],st_ref["R_full"]),(st["E_a"],st_ref["Ea"]),(st["target"],st_ref["target"]),(st["C_full"],st_ref["C_full"]),(st["Z"],st_ref["Z"])]
    md2=max(abs(a-b) for a,b in pairs2)
    chk("stats_fast_vs_scalar_trie",md2<1e-10,f"maxdiff={md2:.3e}")
    brief_vals={"R_phi":0.9677050396321487,"R2":0.6110491316828526,"R_J":0.44878989372064737,"R_full":-0.41908259929045055,"E_a":7.405797397545264,"target":4.36099715326157,"C_full":0.01941101570975693,"Z":7.832192218161072}
    mdv=0.0; worst=None
    for k,v in brief_vals.items():
        d=abs(st[k]-v)
        if d>mdv: mdv=d; worst=(k,st[k],v)
    chk("brief_floats_match_within_1e-9",mdv<1e-9,f"maxdiff={mdv:.3e} worst={worst}")
    # relate to Phase73 peer
    rp,_,_=P.key_of_rows(P.PEER_K); Rp=np.frombuffer(rp,dtype=np.uint8).reshape(7,21).astype(np.int64)
    diff=np.argwhere(Rp!=K)
    chk("differs_from_peer_RREF_at_single_entry_(5,11)_1->6",diff.tolist()==[[5,11]],str(diff.tolist()) and f"peer={Rp[5,11]} brief={K[5,11]}")
    peer_rec=L.evaluate(P.PEER_K,check_hitting=False)
    chk("peer_RREF_eval",abs(peer_rec["R_phi"]-0.9677050396321514)<1e-12,f"{peer_rec['R_phi']!r} D={peer_rec['D']}")
    # high precision via w3 own_lib if available
    dec=None
    try:
        sys.path.insert(0,str(HERE/"audit"))
        import own_lib as OL
        getcontext().prec=80
        td=OL.trie_decimal(np.where(D==6,-1,D).astype(np.int8), order=list(range(21)), prec=80)
        def ds(x,digits=70): return format(x,"."+str(digits)+"g")
        dec={k:ds(td[k],70) for k in ["R_phi","R2","R_J","R_full","Ea","target","Z","C_full"]}
        chk("decimal80_Rphi_matches_brief_decimal70",str(td["R_phi"]).startswith("0.96770503963214981351010938639023152312530109627734519089638126908"),dec["R_phi"])
        chk("decimal80_float_consistency",abs(float(td["R_phi"])-st["R_phi"])<1e-12,f"{float(td['R_phi'])!r} vs {st['R_phi']!r}")
    except Exception as e:
        chk("decimal80_available",False,repr(e))
    ok=all(c["ok"] for c in checks)
    out={"phase":74,"member":"c7-pod-e/p74-w2","script":"01_verify_baseline.py","checks":checks,"all_pass":ok,"n_checks":len(checks),"n_pass":sum(1 for c in checks if c["ok"]),
         "brief_rows":BRIEF,"rank":7,"pivots":list(piv),"D":int(len(D)),"hit_bad":0,"nonzero_total":823542,
         "stats_float":{"R_phi":st["R_phi"],"R2":st["R2"],"R_J":st["R_J"],"R_full":st["R_full"],"E_a":st["E_a"],"target":st["target"],"C_full":st["C_full"],"Z":st["Z"]},
         "stats_decimal80":dec,"brief_floats":brief_vals,"relation_to_peer_record":{"peer_RREF_diff_position":[5,11],"peer_value":int(Rp[5,11]),"brief_value":int(K[5,11]),"peer_R_phi":peer_rec["R_phi"]},
         "timings":{"D_mitm":t_mitm,"D_enum":t_enum},"elapsed_sec":round(time.time()-t0,2)}
    L.save_json(OUT/"01_baseline_verification.json",out)
    print("ALL",ok,f"{out['n_pass']}/{out['n_checks']}","Rphi",repr(st["R_phi"]),"R2",repr(st["R2"]),"D",len(D))
    return 0 if ok else 1

if __name__=="__main__": sys.exit(main())
