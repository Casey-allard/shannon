import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); POD=os.path.abspath(os.path.join(HERE,'..','..','..'))
r={
 "pod":"pod_a_algebraic","pod_id":"c7-pod-a","campaign":"2026-12-21_shannon-c7-first-principles-program",
 "round":"phase10","tree":"tree-6be26c8968d658d3","tasks":"solve-p10-a","shared_team_task":"task-98",
 "headcount":6,"lead":"c7-pod-a","roster_file":"ROSTER.json","roster_verified":True,
 "status":"phase10_complete: independent entropy-gap/weak-TRMI attack; NO proof of any positive uniform beta/c and NO certified counterexample; new nonlinear conditional-entropy bound (w3) positive at tightest candidate; n=1 exact minimizer (w2); n=2 non-product KKT candidates; corridor unchanged",
 "theta":3.3176672073940954,"theta_lo":3.2588407547461085,"u1":0.5549581320873712,
 "headline":{
   "verdict":"No proof of H>=L_n+c n (c>0) or H>=(17/16)L_n; no counterexample; all tested window candidates pass. Corridor unchanged; no finite-level Theta claim.",
   "new_nonlinear_bound":"w3 PROVED: q marginals=p; H(p)-L_n=H(Y|X)-n Lambda ln(1/s) >= sum_x p_x h(p_x/m_n) - n Lambda ln(1/s). At tightest candidate u1 hyperplane n=3: RHS=+.11745586>0 (actual gap .29403464, sum p h=.56749291, n Lambda ln(1/s)=.45003705). Uniform positivity OPEN. All Renyi monotonicity bounds <=L_n (obstruction).",
   "n1_exact":"w2: unique global support {0,1,2,3,5}; m1=(1+s-s^2)/(5-s-s^2), D=1+s-s^2, p=[m/D,m(1-s)/D,m(1-s)/D,m/D,m]; m(.6)=31/101, m(.58)=3109/10209, m(.56)=779/2579, m(u1)=.3014166092; c=.328376(u1),.328812(.56),.330064(.58),.330531(.6); gap17=.253422,.253990,.255754,.256710 all positive.",
   "n2_nonproduct":"w2 exact rational KKT candidates: u1 m=.090851972 tied product, c=.224005, gap17=.298103; .56 m=.091162998<m1^2=.09123726, c=.215676, gap17=.281657; .58 m=.092265388<.092742, c=.197340, gap17=.245738; .60 m=.093257070<.094206, c=.181535, gap17=.214796. m_n=m1^n FAILS for s>u1. Global optimality not certified; DNN copositive SDP lower bounds .09085207/.09085221/.09085115 (SCS), gap~3e-4.",
   "u1_face":"w1: no proof/no counterexample for ||p||^2<=7^{-2n/3} (equiv H>=H2>=(2/3)n ln7). F7^2 8 lines none avoids B^2\\{0}; F7^3 57 lines, exactly 8 avoid B^3\\{0}; hyperplanes size49 give norm^2=1/49, H=ln49=2ln7 equality. Tensor Delsarte LP n1 .3014166, n2 .0908520, n3 .0273843 (insufficient). Nonlinear vertex p2 n2 support21: norm^2=.0631731563<=floor .0746797084, H=2.8465342631>=floor2.5945468654>=target17H2.5484315111. Frank-Wolfe/SLSQP no violation; sparse reweighted-L1 n2 norm .05463205 H3.008276; n3 iterate norm .01220214 H4.564556 (partial).",
   "counterexample_search":"w4 multistart n=1..5, s=u1..0.6: 0 violations; all c>0, gap17>0; min window c=.0980115451 at u1 hyperplane n3; max qx ratio .9332; correlated beats product for s>u1. Lead n1/n2 multistart agrees; local n2 s=.6 minimum c≈.173 has m≈.093264>w2 .09325707 (not global, not a counterexample). w5 verified constants, hyperplane n3 W1(u1) PSD / W3 p=m1, 11 candidate rows pass, n1 exact rational intervals, definitions consistent."
 },
 "members":[
  {"agent":"c7-pod-a","dir":"agents/lead/","status":"complete","key_outputs":["scripts/entropy_n1.py","scripts/entropy_n2.py","outputs/entropy_n1.json","outputs/entropy_n2.json"]},
  {"agent":"c7-a-w1","dir":"agents/c7-a-w1/","status":"complete README/submission","key_outputs":["box-line enumeration","tensor Delsarte LP n1-3","n2 nonlinear vertex p2","Frank-Wolfe/SLSQP/sparse-L1 searches"]},
  {"agent":"c7-a-w2","dir":"agents/c7-a-w2/","status":"complete README/submission","key_outputs":["n1 exact global minimizer support enumeration","n2 rational KKT candidates","DNN copositive SDP bounds"]},
  {"agent":"c7-a-w3","dir":"agents/c7-a-w3/","status":"complete README/submission","key_outputs":["Gibbs q marginals; identity H-L=HYX-nLamln1s","new conditional-entropy bound (CE)","Renyi obstruction","hyperplane check"]},
  {"agent":"c7-a-w4","dir":"agents/c7-a-w4/","status":"complete README/submission","key_outputs":["nonconvex multistart n1..5","no violation table c/gap17/qx"]},
  {"agent":"c7-a-w5","dir":"agents/c7-a-w5/","status":"complete README/submission; hyperplane/window candidates/n1 exact rational intervals + rigorous Fraction interval/log certifier over s∈[u1,3/5]; no counterexample; definitions verified","key_outputs":["phase10_results.json/log: constants, hyperplane KKT cert, candidates, n1 rational intervals, definitions"]}
 ],
 "honesty":{"no_theta_claim":True,"writes_only_under_phase10_pod":True,"no_proof_of_positive_beta_or_c":True,"no_counterexample":True,"n2_global_optimality_open":True},
 "artifacts":["PHASE10_RESULTS.md","PHASE10_BLOCKER.md","PHASE10_LEDGER.md","ROSTER.json","POD_REPORT.md","POD_REPORT.json","STATUS.md","agents/lead/","agents/c7-a-w1/","agents/c7-a-w2/","agents/c7-a-w3/","agents/c7-a-w4/","agents/c7-a-w5/"]
}
with open(os.path.join(POD,"POD_REPORT.json"),"w") as f: json.dump(r,f,indent=2)
print("wrote POD_REPORT.json")
