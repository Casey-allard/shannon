#!/usr/bin/env python3
"""Lead calibration: degree-3 old model max-p at m=10,11 via cvxpy+SCS diagnostic."""
import importlib.util, json, time
from pathlib import Path
import numpy as np, cvxpy as cp
F=Path("research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py")
spec=importlib.util.spec_from_file_location("old",str(F)); O=importlib.util.module_from_spec(spec); spec.loader.exec_module(O)
HERE=Path(__file__).resolve().parents[1]; OUT=HERE/"outputs"
res={}
for m in (10,11):
    par=O.build_parameterization(m); blocks=O.build_localizing_blocks(m,par); mblocks=O.build_m_blocks(m,par)
    E_sum,rank=O.build_sum_constraints(m,par)
    prob,x,cons=O.assemble_sdp(m,par,blocks,mblocks,E_sum)
    t0=time.time()
    try:
        prob.solve(solver=cp.SCS, eps_abs=1e-6, eps_rel=1e-6, max_iters=20000, verbose=False)
        st=str(prob.status); val=None if prob.value is None else float(prob.value)
    except Exception as e:
        st=f"exc {e}"; val=None
    xv=None if x.value is None else np.asarray(x.value,dtype=float)
    rec={"m":m,"npar":par["npar"],"status":st,"obj_p":val,"time_s":time.time()-t0}
    if xv is not None:
        rec["p"]=float(xv[par["idx_p"]])
        rec["residuals"]=O.residual_summary(xv,blocks,mblocks,E_sum,par)
        np.save(OUT/f"deg3_m{m}_x.npy",xv)
    res[f"m{m}"]=rec
    print(m,st,val,rec.get("p"),rec.get("time_s"),flush=True)
(OUT/"deg3_maxp.json").write_text(json.dumps(res,indent=1,default=str))
