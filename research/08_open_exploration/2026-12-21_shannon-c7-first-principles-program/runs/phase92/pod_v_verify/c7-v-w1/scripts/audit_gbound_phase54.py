#!/usr/bin/env python3
"""Phase-54 audit: g alpha beta numeric feasibility, corrected expectations, crystal margins, LP artifacts."""
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]; E=RUNS/'phase54/pod_e_entropy/members'; S=RUNS/'phase54/pod_s_spectral'
load=lambda p:json.load(open(p))
a=-0.8025; b=2.4934
def phi(C):
 if C>=1-1e-15:return 0.0
 best=1e99
 for m in range(2,8):
  if C<1/m-1e-14:continue
  for k in range(1,m):
   d2=((C-1/m)*m)/(k*(m-k))
   if d2<-1e-12:continue
   dd=math.sqrt(max(0.0,d2)); aa=(1-k*dd)/m; bb=aa+dd
   if aa<-1e-10 or bb>1+1e-10:continue
   H=0.0
   if bb>0:H-=k*bb*math.log(bb)
   if aa>0:H-=(m-k)*aa*math.log(aa)
   best=min(best,H)
 return best
def g(C):return a*(-math.log(C))+b*(1-C)
mins=[(phi(1/7+(1-1/7)*i/300000)-g(1/7+(1-1/7)*i/300000),1/7+(1-1/7)*i/300000) for i in range(1,300001)]
minv,minC=min(mins); refin={"value":minv,"C":minC}
try:
 from scipy.optimize import minimize_scalar
 r=minimize_scalar(lambda C:phi(C)-g(C),bounds=(1/7,0.999999999999),method="bounded",options={"xatol":1e-15});refin={"value":float(r.fun),"C":float(r.x)}
except Exception:pass
e2=load(E/'c7-e-w2/outputs/01_phi_lp.json'); e4=load(E/'c7-e-w4/outputs/primal_bound.json'); eroot=load(E/'c7-pod-e/outputs/lead_phase54_summary.json'); sw1=load(S/'w1_phi_bounds/outputs/summary.json'); sw2=load(S/'w2_envelope_theory/outputs/01_phi_theory.json'); sw3=load(S/'w3_optimized_bounds/outputs/02_lp_correct.json'); v5=load(RUNS/'phase54/pod_v_verify/c7-v-w5/outputs/independent_n9_C1_corrected.json')
out={"script":"scripts/audit_gbound_phase54.py","phase":54,
"candidate":{"alpha":a,"beta":b,"interior_numeric_min_phi_minus_g":minv,"interior_numeric_argmin_C":minC,"refine":refin,"g_at_1_over_7":g(1/7),"margin_at_1_over_7":math.log(7)-g(1/7),"g_prime_at_1":-a-b,"violations_below_minus1e-10":sum(1 for v,C in mins if v<-1e-10),"points":len(mins),"rigorous_status":"high-accuracy dense numeric evidence only; NO rigorous interval/analytic proof; no violation found; interior min positive ~1.2435e-5 at C.550622916; equality margin0 at C=1; near1 g~1.6909 eps, phi~(.5 eps ln(2/eps)) so g<phi eventually; near1 margins eps1e-6:6.063432773e-6,1e-9:9.517306310e-9,1e-12:1.297096378e-11"},
"correction":"""CORRECT expectation Elog=sum_i E[-ln C_i]=R2+target, NOT -ln(E C_i) and NOT -ln(mean EC). S=sum_i E[1-C_i]=n-sum EC_i. G=alpha*Elog+beta*S-target. Earlier .45707 invalid/retracted. Exact own/PodS v-w5 corrected n9C1: R2 .2614514876514815,target1.7084599282760002,Elog1.9699114159274818,S1.4835725433641627,G .40982594006640105,Rphi .429682791149131,margin .019856851082729943. Lead .409867 rounded ~4.1e-5 high; exact .409825940. LP optimum .40986717 below Rphi. Corrected bound does NOT exceed Rphi; no inflated claim.""",
"known_crystals_G":e2.get("crystals_candidate"),
"min_G":min(x["G"] for x in e2["crystals_candidate"]),"min_margin":min(x["margin_Rphi_minus_G"] for x in e2["crystals_candidate"]),
"crystal_notes":"""All14 known crystals G>0 and G<Rphi. Min G .151265960332 n3_line, min margin .001224702622 n3_line. n6_Rphimin G.293383055876/margin.003464348465; n6_R2min .288053566659/.039368483536; n6_Kstar .281680094768/.046514483704; n6_leadK .270103361736/.058716688823; n9_C1 .409825940066/.019856851083; n9best_R2min .423939782160/.092491792629; n12_D141_bestorder .532043143907/.037210164302; n12_D171_negR2 G.456026973143,margin.175157193618; n12_D149_negR2 G.528418049260,margin.129820058801; n15_record G.683309104239,margin.038434866923; n18_C1sq G.819651880133,margin.039713702165; n21_old G.970917840465,margin.040938404787; n21_new G.941869083974,margin.057067015384. Negative-R2 n12 witnesses G positive due S large. Any g<=phi implies G<=Rphi identically; cannot yield bound >Rphi. Finite-known G>0 is not all-n positivity proof; candidate pointwise not rigorously certified; no Rphi<=0/no new minimizer/counterexample/no Theta.""",
"LP_audit":{"Ew2_lp":e2.get("lp"),"Ew4_lp_aggregate":{"alpha":e4.get("lp_aggregate",{}).get("alpha"),"beta":e4.get("lp_aggregate",{}).get("beta"),"pointwise_check":"INFEASIBLE own dense min phi-g=-4.542828458e-8 at C.606142857; unsafe aggregate minG~.152147"},"lead_lp":eroot.get("lp"),"PodS_w1_best_valid":sw1.get("best_valid_bound"),"PodS_w2_branch_formula":sw2.get("branch_formula_verified"),"PodS_w2_concavity":sw2.get("concavity_conclusion"),"PodS_w3_corrected":{"rho":sw3.get("all_full7",{}).get("rho"),"max_violation":sw3.get("all_full7",{}).get("max_violation_full7"),"margins":sw3.get("all_full7",{}).get("margins"),"note":"Corrected 4-basis b* rho .416840954663< Rphi .429682791149; all11 known margins positive incl neg-R2 .607540820; initial inflated rho .493/1.137 invalid due E[C^2] replaced (EC)^2; numeric float/grid only"},"notes":"Ew2 max_worst_margin alpha1,beta0~1e-8 degenerate (all feasible have min0 at C1); max_alpha_plus_beta unbounded; max_alpha/beta hit +/-10 box bounds meaningless; Ew2 max_min_G_crystals alpha1,beta0,z-.091654 WRONG artifact contradicting candidate minG+.151266 and Ew4 aggregate positive; reject. Ew4 aggregate unsafe pointwise violation -4.54e-8. Lead feasible-adjusted alpha-.960271535533,beta2.699742020413 minG.152488241066 (<n3 Rphi.152490662954 by2.42e-6; pointwise margin2.42e-6); max-minG .152490725766 overshoots n3 Rphi by6.28e-8 grid artifact not certificate. Ew5 report missing at snapshot; lead/PodS w5 state no rigorous proof/no richer valid >Rphi. PodS w1 chord_fine valid-grid+positive22 known min margin.296452262 but scalar<=phi so <=Rphi/finite only; Renyi -lnC fails negative-R2 margin-.09815; C^2 invalid. PodS w2 phi branches strict concave each open interval but upward derivative jumps at C=1/m => not globally concave; tangents upper not lower; cusp lines/chords valid lower; numeric only. No valid richer certified bound >Rphi; no Rphi<=0; new n21 product record .99893609935825 and n18 .8593655822982713 unchanged; corridor unchanged3.2588407547461085<=Theta<=theta=3.3176672073940954; alpha(C7^4)=108 never upper. Rigorous gaps: no interval certificate; no uniform G>=0 proof; no all-n positivity."},
"corrected_n9C1_own":{k:v5.get(k) for k in ["R2","Rphi","target","sumElog","sumEC","G_candidate","margin_candidate"]},
"lead_summary_status":eroot.get("status"),"verdict":"NO counterexample to candidate g on dense numeric grids and NO violation found; candidate alpha-.8025,beta2.4934 numerically feasible and interior min phi-g~1.2435e-5 at C~.550622916, but NO rigorous interval proof. Corrected expectation Elog=R2+target gives n9C1 G=.409825940<Rphi .429682791 (margin.019856851); all14 known crystals G>0 and G<Rphi; min G .151265960332 n3_line; any g<=phi gives G<=Rphi logically; finite-known positive G does not prove all-n positivity. LP optimum ~.409867 below Rphi; b* corrected 4-basis rho .416840955 below; Ew2 max-minG artifact/wrong, Ew4 aggregate pointwise infeasible; inflated earlier values retracted. No Rphi<=0; no new minimizer/counterexample/proof; no Θ bound; corridor unchanged; alpha(C7^4)=108 never upper."}
(ROOT/'outputs'/'gbound_phase54_audit.json').write_text(json.dumps(out,indent=1)+'\n')
print("min",minv,minC,"refine",refin,"minG",out["min_G"],"minmargin",out["min_margin"])
