#!/usr/bin/env python3
"""Record the rigorous inequality reductions for weak TRMI(beta)."""
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); th=7/(1+2*u1); lth=math.log(th)
out={
 "definitions":{
   "nDelta":"H(p)+log m = H(p)-L, L=-log m",
   "Iq":"n*Lambda*log(s)-log m = 2H(p)-H(q)",
   "TRMI_beta":"nDelta >= beta * Iq"
 },
 "proved_inequalities_for_global_minimizers":{
   "1_m_lower_for_s_ge_u1":"m_n(s)>=m_n(u1)=theta^{-n}; hence L<=n log theta",
   "2_KKT_atom_bound":"for global minimizer p, Wp>=m 1 with equality on supp p; since W_xx=1 and W_xy>=0, p_x<=(Wp)_x=m; hence p_max<=m",
   "3_entropy_floor":"H(p)>=H_2(p)=-log sum p_x^2 >= -log m = L (because m=sum p^2+2 sum_{x<y} W_xy p_x p_y >= sum p_x^2)",
   "4_Iq_upper":"I_q = n Lambda log s - log m; s<=1 and Lambda>=0 gives n Lambda log s <=0, so I_q <= L; also I_q<=H(p) (mutual info <= marginal entropy)",
   "5_ratio_reduction":"R = nDelta/Iq >= (H-L)/L = H/L - 1",
   "6_sufficient_entropy_gap":"if H(p)>=(1+beta)L then R>=beta. In particular beta=1/16 follows from H(p)>=(17/16)L; also sufficient p_max<=m^{17/16}",
   "7_uniform_code_u1":"for uniform p on H=K^perp with hit-property code K: Alon-Furedi gives dim K<=n/3, so |H|>=7^{2n/3}; H=log|H|>=(2/3)n log7; L<=n log theta; R>=[(2/3)ln7-ln theta]/ln theta"
 },
 "numbers":{
   "theta":th,"u1":u1,"ln_theta":lth,"ln7":math.log(7),
   "uniform_code_bound":((2/3)*math.log(7)-lth)/lth,
   "target_beta_1_16":1/16,
   "uniform_code_bound_gt_1_16":((2/3)*math.log(7)-lth)/lth > 1/16
 },
 "exact_missing_lemma":(
   "Prove there is a uniform beta>0 (target 1/16) with H(p) >= (1+beta) L(p) for every n, every "
   "s in [u1,3/5], and every global minimizer p of p^T W_s^{tensor n} p; equivalently H(p)+log m "
   ">= beta(-log m). Uniform-code u1 minimizers are proved via Alon-Furedi; direct sums reach "
   "ratio .093411; p* s=.6 has ratio .145288 (H/L-1=.1371); no proved uniform gap for non-uniform "
   "u1 face points or s>u1 global minimizers."
 )
}
json.dump(out,open(OUT/"02_reduction.json","w"),indent=2)
print(json.dumps(out["numbers"],indent=1)); print(out["exact_missing_lemma"])
