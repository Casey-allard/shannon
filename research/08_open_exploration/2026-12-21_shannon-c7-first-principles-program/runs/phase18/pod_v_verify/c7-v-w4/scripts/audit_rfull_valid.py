#!/usr/bin/env python3
"""Verify R_full validity: H(Y|X)=sum_x p_x H(K_x) >= sum_x p_x[-ln C_x] >= -ln E_q[C_x]=-ln C_full.
C_x=sum_y K_x(y)^2, C_full=m^-2 sum_xy p_x p_y^2 W_xy^2. Hence R_full=-ln C_full-target <= H-L.
Recompute values from phase16 audit_rrep receipt and arbitrary joint example (sign corrected)."""
import json,math
p="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_v_verify/c7-v-w4/outputs/audit_rrep.out"
s0=open(p).read(); d=json.loads(s0[s0.index("{"):]); rows=d["rows"]
gaps={"p1":0.32837589721522753,"p2":0.4480104879812122,"H n3 u1":0.2940346353704526,"H n3 s=.6":0.3590720685384527,"uniform n1":0.7466482614752553,"uniform n2":1.4932965229505106,"uniform n3":2.239944784425766}
out={"rows":[]}
for r in rows:
    C=r["candidate_m^{-2}sum p_x p_y^2 W^2"]; t=r["target"]; rf=-math.log(C)-t; gap=gaps[r["name"]]
    out["rows"].append({"name":r["name"],"C_full":C,"target":t,"R_full":rf,"R2":r["R2"],"H_minus_L":gap,"R_full_le_gap":bool(rf<=gap+1e-12),"R_full_minus_R2":rf-r["R2"]})
q=[.9,.05,.05]; c=[.9,.5,.5]; C1=sum(v*v for v in q); Cfull=sum(q[i]**2*c[i] for i in range(3)); ElogZ=math.log(C1)+sum(q[i]*math.log(c[i]) for i in range(3)); EminuslogZ=-ElogZ; minuslogCfull=-math.log(Cfull)
out["arbitrary_joint"]={"q":q,"c":c,"C1":C1,"C_full":Cfull,"E_lnZ":ElogZ,"-E_lnZ":EminuslogZ,"ln_C_full":-minuslogCfull,"E_lnZ_minus_lnCfull":ElogZ-(-minuslogCfull),"R2_minus_Rfull_no_target":EminuslogZ-minuslogCfull,"sign":"E lnZ - ln Cfull = -(E[-lnZ]-[-lnCfull])=R_full-R2 (no target). Here difference negative => R2>Rfull. Earlier 'counterexample to R_full<=R2' had sign reversed; it supports R2>=Rfull. R_full valid bound on H-L via Renyi2+Jensen regardless."}
out["proof"]="H(Y|X)=sum_x p_x H(K_x) >= sum_x p_x[-ln C_x] (Shannon>=Renyi2) >= -ln(sum_x p_x C_x) (Jensen) = -ln C_full. Subtract target gives R_full<=H-L. C_full=sum_x p_x sum_y K_x(y)^2 = m^-2 sum_xy p_x p_y^2 W_xy^2."
print(json.dumps(out,indent=2))
