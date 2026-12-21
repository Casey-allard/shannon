import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); POD=os.path.abspath(os.path.join(HERE,'..','..','..'))
r={
 "pod":"pod_a_algebraic","pod_id":"c7-pod-a","campaign":"2026-12-21_shannon-c7-first-principles-program",
 "round":"phase11","tree":"tree-6be26c8968d658d3","tasks":"solve-p11-a","shared_team_task":"task-102",
 "headcount":6,"lead":"c7-pod-a","roster_file":"ROSTER.json","roster_verified":True,
 "status":"phase11_complete: n=2 exact rational KKT strict-local candidates certified; K1 copositive lower bounds reduce DNN gaps to 8.26e-5(.56)/3.11e-4(.58)/4.92e-4(.60); global optimality still open. Entropy CE bound refuted as uniform mechanism; positive linear gap reduces to exponential collision decay q_x<=e^{-cn}, open; no counterexample.",
 "headline":{
   "n2_exact_candidates":{"s056":{"m":"13190812676266797/144694809804295625","float":0.0911629981345412,"support":21,"tangent_min_eig":0.12427148234207054},"s058":{"m":"60526034141811/655999347571844","float":0.092265387710896,"support":20,"tangent_min_eig":0.10974394141154432},"s060":{"m":"143104/1534511","float":0.09325707016762995,"support":20,"tangent_min_eig":0.09626453510208707},"u1":{"m":0.0908519722822266,"note":"theta^{-2}; product p1⊗p1 and nonproduct p2 tie"}},
   "lower_bounds":{"DNN":{"056":0.090852073974,"058":0.090852205887,"060":0.090851152034},"K1":{"056":0.09108036308336534,"058":0.09195459605406239,"060":0.092765172912,"note":"K1 at .60 exact rational .092765173; .56/.58 numeric SDP"},"gaps_K1":{"056":8.263505117583891e-05,"058":0.00031079165683356447,"060":0.0004918972560762486},"gaps_DNN":{"056":0.00031102585231464197,"058":0.0014134154286694206,"060":0.0024050978854033844},"K1_closes_about":"73% DNN gap at .56"},
   "structure":"support orbits under (D7×D7)⋊S2 order392: size98, stabilizer4 each; .58/.60 same orbit, .56 distinct; P rank6, not symmetric; translation-average energy .091722449 > candidate .091162998 at .56 (translation invariance NOT WLOG); 20 negative eigenvalues of M=W⊗W for s>u1 explains DNN looseness; no higher-order zero modes; 260-start multistart/grid found no lower minimizer (best .56 .09118998096 > candidate).",
   "entropy":{"CE_obstruction":"w3 PROVED Phase-10 CE bound is NOT uniformly positive: uniform p=7^{-n} at u1 is global minimizer; CE RHS n=1 +.3820199, n=2 -0.0868324511, n=3 -0.5902503553; hyperplane n3 +.1174559; actual H-L positive at uniform (not gap violation).","collision_reduction":"H>=H2=L_n+ln(1/q_x); any exponential collision decay q_x=||p||^2/m_n <= e^{-c n} (c>0) proves H>=L_n+c n => TRMI(beta=c/ln theta) => conditional Theta<theta. Uniform qx n2=.2246309,n3=.1064644; hyperplane .74525068; max-atom bound gives only q_x<=1. OPEN.","Renyi2":"conditional row bound H(Y|X)>=-ln(B/m^2), B=sum p_x p_y^2 M_xy^2 <= m||p||^2, dominated by H2; numerics uniform n3 R2 2.1108 vs H2 2.2399, hyperplane .08125 vs .29403.","verdict":"No proof of any positive uniform c/beta or H>=(17/16)L_n; no counterexample H>=L_n+c n. Entropy gap open."},
   "B&B":"coordinatewise monotonicity f(p)>=f(l)+2(Ml)(p-l) valid on boxes but weak in 49D; no adaptive B&B closed gap; exhaustive support exclusion (2^49 supports, order392 symmetry, orbit98) not done."
 },
 "members":[
  {"agent":"c7-pod-a","dir":"agents/lead/","status":"complete","key_outputs":["scripts/phase11_gap_summary.py","outputs/phase11_gap_summary.json"]},
  {"agent":"c7-a-w1","dir":"agents/c7-a-w1/","status":"complete README/submission","key_outputs":["exact Fraction KKT candidates","tangent Hessian positivity","support orbit classification","260-start multistart/grid"]},
  {"agent":"c7-a-w2","dir":"agents/c7-a-w2/","status":"complete README/submission; exact rational KKT certificates; its independent K1 SOS attempt returned infeasible (suspected symmetry-orbit bug, no bound claimed)","key_outputs":["n2_certificates.json exact rational KKT","DNN/copositive SOS K1 attempt"]},
  {"agent":"c7-a-w3","dir":"agents/c7-a-w3/","status":"complete README/submission","key_outputs":["phase11_obstruction.json CE uniform counterexamples","collision/Renyi2 reductions"]},
  {"agent":"c7-a-w4","dir":"agents/c7-a-w4/","status":"complete README/submission","key_outputs":["phase11_summary.json K1 lower bounds/DNN gaps/structure/B&B status"]},
  {"agent":"c7-a-w5","dir":"agents/c7-a-w5/","status":"complete (late) README/submission; exact rational PSD+nonnegative certificate proves m2(s)>=0.0908519569864053 rigorously for all window (1.53e-8 below theta^-2, u1 bracket [.0908519569864,.0908519722822]); supports checks; no better valid KKT by add/remove/swap"}
 ],
 "honesty":{"no_theta_claim":True,"writes_only_under_phase11_pod":True,"n2_global_optimality_open":True,"w5_exact_rational_all_window_lower_bound":0.0908519569864053,"K1_numeric_except_060":True,"CE_not_uniformly_positive":True,"no_counterexample":True},
 "artifacts":["PHASE11_RESULTS.md","PHASE11_BLOCKER.md","PHASE11_LEDGER.md","ROSTER.json","POD_REPORT.md","POD_REPORT.json","STATUS.md","agents/lead/","agents/c7-a-w1/","agents/c7-a-w2/","agents/c7-a-w3/","agents/c7-a-w4/","agents/c7-a-w5/"]
}
with open(os.path.join(POD,"POD_REPORT.json"),"w") as f: json.dump(r,f,indent=2)
print("wrote POD_REPORT.json")
