#!/usr/bin/env python3
"""Lead calibration: old degree-3 m=11 feasibility at p fixed near 1/49 (SCS diagnostic)."""
import importlib.util, json, time, sys
from pathlib import Path
import numpy as np, cvxpy as cp
F=Path("research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py")
spec=importlib.util.spec_from_file_location("old",str(F)); O=importlib.util.module_from_spec(spec); spec.loader.exec_module(O)
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
m=11
par=O.build_parameterization(m); blocks=O.build_localizing_blocks(m,par); mblocks=O.build_m_blocks(m,par)
E_sum,rank=O.build_sum_constraints(m,par)
res={}
for pf in (1.0/49.0, 0.0200, 0.01, 0.002):
    prob,x,cons,scale,z=O.assemble_sdp2(m,par,blocks,mblocks,E_sum,p_fixed=pf,maximize_p=False)
    t0=time.time()
    try:
        prob.solve(solver=cp.SCS, eps_abs=1e-5, eps_rel=1e-5, max_iters=8000, verbose=False)
        st=str(prob.status)
    except Exception as e:
        st=f"exc {type(e).__name__}: {str(e)[:120]}"
    xv=None if x.value is None else np.asarray(x.value,dtype=float)
    rec={"m":m,"p_fixed":pf,"status":st,"time_s":time.time()-t0}
    if xv is not None:
        rec["residuals"]=O.residual_summary(xv,blocks,mblocks,E_sum,par)
        rec["p_actual"]=float(xv[par["idx_p"]])
    res[f"p{pf:.6f}"]=rec
    print(pf,st,rec.get("time_s"),({k:v for k,v in (rec.get("residuals") or {}).items() if "min_eig" in k or "max" in k}),flush=True)
(OUT/"deg3_fixedp.json").write_text(json.dumps(res,indent=1,default=str))
