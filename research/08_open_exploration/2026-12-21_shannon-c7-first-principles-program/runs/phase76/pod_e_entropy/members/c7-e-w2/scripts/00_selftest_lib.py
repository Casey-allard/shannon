#!/usr/bin/env python3
"""00_selftest_lib.py -- cross-checks of FastOrder / CodeState / Overlay against
n21_lib.stats_from_D and n21_lib.hitting_bad on the baseline record."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n21_lib as L
import p73_lib as P
import p74_order as O

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

BRIEF = np.array([
 [1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],
 [0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],
 [0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],
 [0,0,0,0,0,0,0,0,1,0,2,6,0,0,0,0,4,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]], dtype=np.int64)

def main():
    checks=[]
    def chk(name,ok,detail=""):
        checks.append({"name":name,"ok":bool(ok),"detail":str(detail)})
        print(("PASS " if ok else "FAIL ")+name, detail, flush=True)
    K=BRIEF.copy()
    rr=L.rref_mod7(K); chk("brief is RREF",rr is not None and np.array_equal(rr[0],K),str(rr[1]))
    D,wt=L.buildD(K)
    fo=O.FastOrder(D,wt)
    rng=np.random.default_rng(12345)
    perms=[list(range(21))]+[rng.permutation(21).tolist() for _ in range(12)]
    max_diff=0.0
    for p in perms:
        ref=L.stats_from_D(np.asarray(D)[:,p],wt)["R_phi"]
        v=fo.rphi(p)
        max_diff=max(max_diff,abs(ref-v))
    chk("FastOrder.rphi == stats_from_D (13 perms)",max_diff<1e-12,f"maxdiff={max_diff:.3e}")
    max_chain=0.0
    for p in perms[:6]:
        ref=L.stats_from_D(np.asarray(D)[:,p],wt)["R_phi"]
        v=fo.rphi_chain(p); max_chain=max(max_chain,abs(ref-v))
    chk("FastOrder.rphi_chain == stats_from_D",max_chain<1e-11,f"maxdiff={max_chain:.3e}")
    # levels sum vs rphi
    tot,lv=fo.ephi_levels(fo.keys_from_perm(perms[0]))
    chk("levels sum",abs(tot-fo.target-fo.rphi(perms[0]))<1e-12,str(tot))
    # ephi_at_depth equals level contribution
    keys=fo.keys_from_perm(perms[1]); tot2,lv2=fo.ephi_levels(keys)
    md=max(abs(fo.ephi_at_depth(keys,d)-lv2[d-1]) for d in range(1,22))
    chk("ephi_at_depth == level",md<1e-12,f"maxdiff={md:.3e}")
    # adjacent swap delta formula
    p=perms[1]; keys=fo.keys_from_perm(p); tot,lv=fo.ephi_levels(keys); base=tot-fo.target
    maxdel=0.0
    for a in range(20):
        pp=list(p); pp[a],pp[a+1]=pp[a+1],pp[a]
        nk=keys+ (6*(fo.D[:,pp[a]]-fo.D[:,p[a]]))* (7**(19-a))
        pred=base-fo.target
        pred=base + fo.ephi_at_depth(nk,a+1)+fo.ephi_at_depth(nk,a+2)-lv[a]-lv[a+1]
        ref=fo.rphi(pp)
        maxdel=max(maxdel,abs(pred-ref))
    chk("adjacent swap delta exact",maxdel<1e-11,f"maxdiff={maxdel:.3e}")
    # CodeState / Overlay vs fresh
    st=P.CodeState(K)
    chk("CodeState.bad==0",st.bad==0,str(st.bad))
    fp=st.full_check(); chk("CodeState full_check",fp.get("match") and fp.get("bad")==0,str(fp))
    ov=st.overlay()
    v=rng.integers(1,7,size=7,dtype=np.int64)
    tr=ov.trial_col(0,v)
    if tr is not None:
        ov.commit(tr)
        fresh=P.CodeState(ov.Kmod)
        chk("Overlay col mutation matches fresh",fresh.bad==ov.bad_count() and np.array_equal(fresh.K,ov.Kmod%7),
            f"bad={fresh.bad}")
    ok=all(c["ok"] for c in checks)
    L.save_json(OUT/"00_selftest.json",{"checks":checks,"all_pass":ok,"n":len(checks)})
    print("ALL",ok,len([c for c in checks if c['ok']]),"/",len(checks))
    return 0 if ok else 1

if __name__=="__main__":
    sys.exit(main())
