import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); POD=os.path.abspath(os.path.join(HERE,'..','..','..'))
r={
 "pod":"pod_a_algebraic","pod_id":"c7-pod-a","campaign":"2026-12-21_shannon-c7-first-principles-program",
 "round":"phase6","tree":"tree-6be26c8968d658d3","tasks":"solve-p6-a","shared_team_task":"task-81",
 "headcount":6,"lead":"c7-pod-a","roster_file":"ROSTER.json","roster_verified":True,
 "status":"phase6_complete: top-k singular-product conjecture survives all tests but unproved; no counterexample; no certified sub-theta G_p; only p>=p*=0.12381820485186351 closed",
 "p_star":0.12381820485186351,"theta":3.3176672073940954,"theta_lo":3.2588407547461085,
 "headline":{
   "topk_conjecture":"for every d-representation M of C7, prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1; implies G_p(C7)>=7/2=H_f(C7) for all p>0 (AM-GM), so G_p>theta all p, G_p>=H_f, lim G_p=7/2. OPEN: no proof, no counterexample.",
   "weaker_sufficient":"if prod top k sigma_i(M)>=e^{-d} for all d-reps, AM-GM gives G_p(C7)>=(7/2)e^{-2p/7}>=theta for p<=0.18725, closing whole p<p* window. OPEN.",
   "evidence":"all numeric minimizations d=1,2,3,4 and structured families give top-k product >=1 with minimum 1.0 at identity: lead real d2 (56 params) & complex d2 (112 params) 50+ starts min1; w1 d2 112 params/d3 252/d4 28x28 min1, next values 2.55/4.22/51.95, N7 128, identity perturbations all >1 (1.0000457 at eps1e-5), scalar tI family min1 at t=0, rank8/10/12/14 top7 products 71.59/31.61/24.76/219.70; w2 d1,2,3 min1; w4 d1,2,3 71/41/14 starts min1, one-edge t=1.1 top7=4.41; w3 d2/3/4 dense min1.0439/1.0958/1.1531, sparse~1, unitary 15.45/73.66/303.3, tI 1.21/1.331/1.4641, translation-invariant 368/609638/5.25e8, N7 similarity 128; d1 max|4x4 minor|>=1.00004..7.81",
   "partial_proof":"w4 PROVED on d=2 rank-7 stratum: N7-similar => eigenvalues 2^7,0^7 => Weyl multiplicative majorization gives top-7 product >= prod|lambda|=2^7=128>=1; covers rank-7 d=2 only. Single-minor |det|>=1 is false in general (edge-block minor 1-ab<1).","obstruction":"product of ALL nonzero sigma can be <1 (valid d=2 t=1.1 gadget: 0.0441; top7=4.41), so top-k cutoff essential. Standard rank/H_f, trace, Frobenius, Fan, block-identity, pinching do not imply top-k product (abstract profiles). Minor/exterior route incomplete: independent set gives only 3d identity minors, no fixed k-minor=1, Hadamard upper only.",
   "g_p_status":"Proved window max(B(p),3.2588407547461085) <= G_p(C7) <= 3.5*2^p; G_p>=theta for all p>=p*=0.12381820485186351 (Phase5 B(p)=2^{p-1}(5+2^p)). No certified sub-theta d-representation for p<p*. G_p>=H_f open; rank>=8 d=2 open. No strict Theta(C7) bound."
 },
 "members":[
  {"agent":"c7-pod-a","dir":"agents/lead/","status":"complete","key_outputs":["scripts/topk_product_search_d2.py","outputs/topk_product_search_d2.json"]},
  {"agent":"c7-a-w1","dir":"agents/c7-a-w1/","status":"complete README/submission","key_outputs":["01_product_d2.json","01_product_d3.json","02_identity_landscape","03_rank_strata_products.json"]},
  {"agent":"c7-a-w2","dir":"agents/c7-a-w2/","status":"complete README/submission; complex d=1,2,3 L-BFGS min product1.0 at identity; block-circulant d=2..7 min1.0; proof attempts (exterior power, Schur-complement completion fails)","key_outputs":["topk_general.json","topk_general_d3.json"]},
  {"agent":"c7-a-w3","dir":"agents/c7-a-w3/","status":"complete README/submission","key_outputs":["phase6_topk_push.json"]},
  {"agent":"c7-a-w4","dir":"agents/c7-a-w4/","status":"complete README/submission","key_outputs":["topk_product_search.json","topk_rank7_similarity.py"]},
  {"agent":"c7-a-w5","dir":"agents/c7-a-w5/","status":"complete README/submission/outputs; exact certifier + searches + peer rechecks","key_outputs":["search_topk_and_gp.json","verify_conjecture_edges.json","recheck_phase6_peers.json"]}
 ],
 "honesty":{"no_finite_level_theta_bound":True,"topk_conjecture_unproved":True,"no_counterexample_found":True,"writes_only_under_phase6_pod":True},
 "artifacts":["PHASE6_RESULTS.md","PHASE6_BLOCKER.md","PHASE6_LEDGER.md","ROSTER.json","POD_REPORT.md","POD_REPORT.json","STATUS.md","agents/lead/","agents/c7-a-w1/","agents/c7-a-w2/","agents/c7-a-w3/","agents/c7-a-w4/","agents/c7-a-w5/"]
}
with open(os.path.join(POD,"POD_REPORT.json"),"w") as f: json.dump(r,f,indent=2)
print("wrote POD_REPORT.json")
