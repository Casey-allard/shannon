#!/usr/bin/env python3
"""Refine symmetric LS rank-40 points for E77_6,13,16,28,F567 O34 to exact
solutions (least_squares with analytic sym Jacobian, high max_nfev) and certify
via Krawczyk40. Merges into outputs/p6_krawczyk40_all.json."""
import sys, os, json, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathlib import Path
import numpy as np
import w3p6_lib as L
import p6_krawczyk40_all as P
import p6_fast_rem as F
from scipy.optimize import least_squares

HERE=Path(__file__).resolve().parent.parent; OUT=HERE/"outputs"
path=OUT/"p6_krawczyk40_all.json"
out=json.loads(path.read_text()) if path.exists() else {"meta":{},"families":{}}

# check if F567_O34 tensor equals E77_28 tensor
T28=P.build_T("E77_28"); TF=P.build_T("F567_O34")
print("F567_O34 == E77_28 tensor?", T28==TF, flush=True)

names=["E77_6","E77_13","E77_16","E77_28","F567_O34"]
seen_rank40={}
for name in names:
    T=P.build_T(name); swap=(1,2) if name=="F567_O34" else (0,1)
    Tn=np.asarray(L.T_to_numpy(T)); rows=P.distinct_rows(swap)
    rng=np.random.default_rng(4242)
    best={"rank":0,"res":1e9}
    passed=False; t=time.time()
    for tr in range(40):
        x0=rng.normal(scale=0.8,size=56)
        try:
            res=least_squares(lambda x:(L.apply_ABC(T,*[np.asarray(m,dtype=float) for m in P.unpack_sym(x,swap)])-L.TARGET_D4).ravel(),
                              x0,jac=lambda x:P.sym_jac_numeric(x,swap,Tn),method='trf',max_nfev=300,
                              ftol=1e-15,xtol=1e-15,gtol=1e-15)
        except Exception: continue
        xs=res.x; v=float(np.linalg.norm(res.fun)/4.0)
        Js=P.sym_jac_numeric(xs,swap,Tn)[rows,:]; sv=np.linalg.svd(Js,compute_uv=False); rk=int((sv>1e-7).sum())
        if rk==40:
            seen_rank40[name]=seen_rank40.get(name,0)+1
            # refine aggressively
            res2=least_squares(lambda x:(L.apply_ABC(T,*[np.asarray(m,dtype=float) for m in P.unpack_sym(x,swap)])-L.TARGET_D4).ravel(),
                               xs,jac=lambda x:P.sym_jac_numeric(x,swap,Tn),method='trf',max_nfev=3000,
                               ftol=1e-15,xtol=1e-15,gtol=1e-15)
            x2=res2.x; v2=float(np.linalg.norm(res2.fun)/4.0)
            Js2=P.sym_jac_numeric(x2,swap,Tn)[rows,:]; sv2=np.linalg.svd(Js2,compute_uv=False); rk2=int((sv2>1e-7).sum())
            if rk2>best["rank"] or (rk2==best["rank"] and v2<best["res"]):
                best={"rank":rk2,"res":v2,"x":x2}
            if rk2==40 and v2<1e-11:
                rec=F.certify_x(T,swap,x2,name)
                rec["seconds"]=round(time.time()-t,1); rec["seed_used"]=tr; rec["refined"]=True
                out["families"][name]=rec
                print(name,"REFINED",rec["status"],"res",v2,"margin",rec.get("min_margin"),flush=True)
                passed=True; break
        if tr%10==0:
            print(name,"trial",tr,"best rank",best["rank"],"best res",best["res"],flush=True)
    if not passed:
        out["families"][name]={"name":name,"swap":list(swap),"max_sym_rank_found":best["rank"],
             "best_sym_residual":best["res"],"status":"NO_REFINED_RANK40_PASS","seconds":round(time.time()-t,1)}
        print(name,"NO PASS best",best["rank"],best["res"],"rank40 hits",seen_rank40.get(name,0),flush=True)
    with open(path,"w") as f: json.dump(out,f,indent=1)
print("DONE refine; rank40 hits",seen_rank40)
