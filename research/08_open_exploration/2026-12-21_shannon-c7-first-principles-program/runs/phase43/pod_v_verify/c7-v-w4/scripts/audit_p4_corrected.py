#!/usr/bin/env python3
"""Recompute saved Phase42 P4 w4 sample0 p with CORRECT D1=u1*Amat; document Phase42 audit retraction."""
import json,math,numpy as np
src="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_e_entropy/members/c7-e-w4/scripts/01_P4P5_lp.py"
with open(src) as fh: text=fh.read()
prefix=text.split('out={"p4"')[0]
ns={"__name__":"audit_prefix","__file__":src}; exec(prefix,ns)
u1=float(ns["u1"]); ns["D1"]=u1*ns["Amat"].copy()  # CORRECT derivative/weight operator
p=np.load("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_v_verify/c7-v-w4/outputs/p4_vertex0.npy")
ev=ns["eval_general"](p,4)
A,rk=ns["build_A"](4); theta=float(ns["theta"]); b=theta**(-4)*np.ones(5**4)
out={"n":4,"sample":0,"D1_correct":"u1*Amat","u1":u1,"support":int(np.sum(p>1e-10)),"sum_p":float(np.sum(p)),"A_resid":float(np.max(np.abs(A.dot(p)-b))),"corrected_eval":ev,"Phase42_invalid_eval":{"R2":0.21518875216934985,"R_phi":0.41225443269979967,"R_J":0.07239629392787861,"reason":"used D1=Amat missing u1 factor; invalid/retracted"},"targets":{"n9_Rphi":0.429682791149131,"n6_Rphi_min":0.2968474043413578,"n3H_Rphi":0.1524906629536506}}
print(json.dumps(out,indent=2,default=str))
