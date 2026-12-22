#!/usr/bin/env python3
"""Reproduce Pod E w4 P4 Gaussian sample0 (rng seed 20270801+4) with same builder/evaluator; save p and metrics."""
import json,math,time,numpy as np
from scipy.optimize import linprog
src="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_e_entropy/members/c7-e-w4/scripts/01_P4P5_lp.py"
with open(src) as fh: text=fh.read()
prefix=text.split('out={"p4"')[0]
ns={"__name__":"audit_prefix","__file__":src}; exec(prefix,ns)
A,rk=ns["build_A"](4); theta=float(ns["theta"]); b=(theta**(-4))*np.ones(5**4)
rng=np.random.default_rng(20270801+4); c=rng.normal(size=7**4)
t0=time.time(); res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':25}); dt=time.time()-t0
p=res.x; ev=ns["eval_general"](p,4)
out={"n":4,"sample":0,"time":dt,"success":bool(res.success),"status":int(res.status),"message":res.message,"fun":float(res.fun) if res.fun is not None else None,"max_resid_Ap_minus_b":float(np.max(np.abs(A.dot(p)-b))),"min_p":float(np.min(p)),"sum_p":float(np.sum(p)),"support_size":int(np.sum(p>1e-10)),"eval":ev,"w4_reported":{"R2":0.21518875216934985,"R_phi":0.41225443269979967,"R_J":0.07239629392787861,"E":2.9517004243140574,"m":0.008254080867570464,"target":1.7381460032894311,"E_neg":1.953334755458781,"E_phi":2.150400435989231,"support_size":625,"max_resid_Ap_minus_b":1.2660011927678738e-14},"n9_Rphi_current_min":0.429682791149131,"n6_Rphi_min":0.2968474043413578,"n3H_Rphi":0.1524906629536506}
np.save("outputs/p4_vertex0.npy",p)
print(json.dumps(out,indent=2,default=str))
