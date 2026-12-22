#!/usr/bin/env python3
"""Phase48 receipt: numeric artifact checks, q-simplex/feasibility algebra, cross-report uniform-q discrepancy."""
import json,math
base_exact=0.429682791149131
w2=0.42968279113892316
w4=0.4296827911491268
eps=5.6863858855403986e-15
out={}
out["baseline_exact_w1_C1"]=base_exact
out["w2_value"]=w2; out["w2_minus_exact"]=w2-base_exact
out["w4_zero_weight_value"]=w4; out["w4_minus_exact"]=w4-base_exact; out["w4_eps_weight"]=eps
out["w4_zero_weight_interpretation"]="q=(1-eps)*delta0+eps*delta231 with eps=5.686e-15; Rphi shift=-4.2e-15 is float noise, NOT genuine drop below n9; w5 flags. eps is ~26 machine eps and R2/Rphi magnitude ~.26/.43; differences ~1e-14."
out["w3_claimed_uniform_q_R2_Rphi"]=14.725263805523483
out["w4_w5_corrected_uniform_q"]={"R2":6.332394697064791,"R_phi":6.659396019626088,"Z":2.415977352615773,"active":343}
out["uniform_q_consistency_flag"]="w3 numeric field 14.725 is flagged WRONG by Pod E w5 (ignores W weights in entropy target); w4/w5 corrected uniform-q values 6.3324/6.6594 match each other; neither below baseline .42968. Both >0 and far above n9."
out["feasibility_algebra"]={"q":"q>=0, sum(q)=1 over343 syndromes","p_q(x)":"q[Kx]/|H|, |H|=7^6=117649","sum_x_p":"sum_s |H|*q_s/|H|=sum_s q_s=1","nonneg":"q_s>=0,|H|>0" ,"Wp":"Fourier support of p_q in rowspace(K); K hitting => every nonzero mode killed by W; zero mode gives theta^-9*sum p = theta^-9*1; so Wp_q=theta^-9 1 for all q in simplex","m":"p_q^T Wp_q=theta^-9 constant","crystal":"q=delta0 => p=uniform on H=Kperp size117649 => C1 Rphi .429682791149 (crystal)","q_uniform":"q=1/343 => p=uniform on F7^9; NOT crystal; R2 6.332394697/Rphi6.659396020 (w4/w5 corrected)","scope":"face dimension342 inside P9; not full P9; no unrestricted arbitrary-p claim beyond H-periodic q"}
out["evaluator_artifacts"]={"w4_vertex0_Rphi":0.42968274735329715,"exact_vertex0_Rphi":0.42968279113892316,"diff":0.42968274735329715-0.42968279113892316,"note":"w4 vertex grid interpolation -4.38e-8 below exact crystal; flagged by w5; artifact not improvement"}
out["roles_checks"]={"w1_dense_C1_vertex":{"R2":0.26145148765148174,"R_phi":0.429682791149131},"w1_all342_directions":"all dRphi>0 (min dRphi 8.9645 C1 / 5.5522 C0 reported; near-vertex increases positive)","w1_multi_perturb_C0":104,"w1_multi_perturb_C1":104,"w1_any_below_vertex_C0":False,"w1_any_below_vertex_C1":False,"w1_opt_best_C1_Rphi":0.4296894928939956,"w1_opt_best_R2_C1":0.2614529891210837,"w1_opt_above_vertex":True,"w2_summary_no_below":True,"w2_no_le0":True,"w4_reported_below_flag":True,"w4_genuine_below":False}
print(json.dumps(out,indent=2))
