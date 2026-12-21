#!/usr/bin/env python3
"""Independent audit of phase6 Pod S exact rational interval rho2(Q) upper certificates
(w1 and w4) and resulting rigorous lower bounds on any H3 constant C."""
import json, os
from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec=80
CR="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral"
def dec(fr): return Decimal(fr.numerator)/Decimal(fr.denominator)
# theta high precision
lo,hi=Decimal(3),Decimal(4)
for _ in range(220):
    m=(lo+hi)/2
    if m**3+7*m**2-49*m+49<0: lo=m
    else: hi=m
theta=lo; thetaQ=theta**3/7; thetaQ4=thetaQ/4
target=(Decimal(21)/thetaQ4).sqrt()
out={"theta_Q":str(thetaQ),"theta_Q_over_4":str(thetaQ4),"target_U_for_killing_C_below_thetaQ_over_4":str(target)}
# w1
w1p=os.path.join(CR,"w1_rho2_interval_cert","outputs")
c1=json.load(open(os.path.join(w1p,"certificate.json")))
cor1=json.load(open(os.path.join(w1p,"02_corollary.json")))
ver1=json.load(open(os.path.join(w1p,"03_verify_certificate.json")))
U1=F(cor1["U_hi"])
out["w1"]={"U_hi":str(U1),"U_float":float(U1),"verify_ALL_PASS":ver1.get("ALL_PASS"),
  "verify_recomputed_match":ver1.get("recomputed_residuals_match_stored"),
  "exact_PD_reported":c1.get("ldl_exact_PD_all_blocks"),"trig_enclosed":ver1.get("trig_intervals_enclosed"),
  "U_lt_target":dec(U1)<target,"C_lower_exact":str(F(21,1)/(U1*U1)),"C_lower_float":float(F(21,1)/(U1*U1)),
  "five_fourths_U2_lt_21": F(5,4)*U1*U1 < 21,
  "C_lower_gt_5over4": F(21,1)/(U1*U1)>F(5,4),
  "certificate_note":c1.get("theorem")}
# w4
w4p=os.path.join(CR,"w4_independent_cert","outputs")
c4=json.load(open(os.path.join(w4p,"rho2_dual_certificate.json")))
v4=json.load(open(os.path.join(w4p,"verification.json")))
t4=json.load(open(os.path.join(w4p,"theorem_and_calibration.json")))
U4=F(c4["rho2_upper_interval_hi"])
res4=F(c4["residual_abs_sum_upper"])
Dlo,Dhi=c4["dual_objective_interval"]
sumok=F(Dhi)+res4==U4
# verification entries
checks=v4.get("certificate_check",[])
out["w4"]={"D":c4["denominator_D"],"shift":c4["diagonal_shift_integer"],
  "dual_obj_interval":c4["dual_objective_interval"],"residual_abs_sum_upper":str(res4),
  "U_hi_exact":str(U4),"U_float":float(U4),"sum_matches":sumok,
  "n_blocks_checked":len(checks),"all_psd_true":all(x.get("psd") for x in checks),"min_pivot_float":min(x.get("min_pivot_float",1e9) for x in checks) if checks else None,
  "U_lt_target":dec(U4)<target,"margin_target_minus_U":str(target-dec(U4)),
  "C_lower_exact":str(F(21,1)/(U4*U4)),"C_lower_float":float(F(21,1)/(U4*U4)),
  "C_lower_gt_thetaQ_over_4":dec(F(21,1)/(U4*U4))>thetaQ4,
  "C_lower_minus_thetaQ_over_4":str(dec(F(21,1)/(U4*U4))-thetaQ4),
  "C_lower_gt_5over4":F(21,1)/(U4*U4)>F(5,4),
  "five_fourths_U2_lt_21": F(5,4)*U4*U4<21}
# w4 verification keys summary
out["w4_verification_keys"]=list(v4.keys())
# what w4 theorem claims
out["w4_theorem_claims"]= {"U_hi":t4.get("certificate",{}).get("rho2_Q_upper"),"H3_C_le_5_4_contradiction":t4.get("H3_C_le_5_4_contradiction",{}).get("chain")}
print(json.dumps(out,indent=2))
