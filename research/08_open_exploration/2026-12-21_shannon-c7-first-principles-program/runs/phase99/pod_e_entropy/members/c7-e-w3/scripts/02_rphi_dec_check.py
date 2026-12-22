#!/usr/bin/env python3
import sys, time, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import w3_lib as L
from decimal import Decimal, getcontext
prec = 100
getcontext().prec = prec + 25
c = L.dec_consts(prec)
t0=time.time()
out={}
cache_path = Path(__file__).resolve().parents[5]/"phase98/pod_e_entropy/members/c7-e-w5/resume_outputs/ptc_phase97_coset_cache.json"
cache = json.loads(cache_path.read_text())
for cc in (0,1):
    D,wt = L.coset_rows(cc)
    r,z,ea,tg = L.rphi_dec(D,wt,c['u'],c['ln1u'],c['ln7'],prec=prec)
    out[str(cc)] = dict(R_phi=str(r), Z=str(z), Ea=str(ea), target=str(tg), size=int(len(D)))
    key = f"n21:{L.COSET_CODES[cc]}:330"
    ref = cache[key]["R_phi"]
    # compare first digits
    print(f"c={cc} size={len(D)} R={str(r)[:70]} sec={time.time()-t0:.1f}", flush=True)
    print("   cache", ref[:70], flush=True)
    pref = next((i for i,(a,b) in enumerate(zip(str(r),ref)) if a!=b), min(len(str(r)),len(ref)))
    print("   prefix match chars:", pref, flush=True)
Path(L.OUT/"02_rphi_dec.json").write_text(json.dumps(out, indent=1))
print("elapsed", time.time()-t0)
