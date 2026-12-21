import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); POD=os.path.abspath(os.path.join(HERE,'..','..','..'))
r={
 "pod":"pod_a_algebraic","pod_id":"c7-pod-a","campaign":"2026-12-21_shannon-c7-first-principles-program",
 "round":"phase5","tree":"tree-6be26c8968d658d3","tasks":"solve-p5-a","shared_team_task":"task-75",
 "headcount":6,"lead":"c7-pod-a","roster_file":"ROSTER.json","roster_verified":True,
 "status":"phase5_complete: proved G_p(C7)>=theta for all p>=p*=0.12381820485186351 via partition pinching DP; only 0<p<p* open; no sub-theta block matrix found",
 "theta":3.3176672073940954,"theta_lo":3.2588407547461085,"p_star":0.12381820485186351,
 "headline":{
   "new_proved_bound":"G_p(C7) >= B(p)=2^(p-1)*(5+2^p) for all 0<p<=1; B increasing; B(p)=theta iff p>=p*=log2((sqrt(25+8theta)-5)/2)=0.12381820485186351",
   "proof_chain":["Rotfel'd-Thompson singular-value subadditivity (0<p<=1): ||A+B||_p^p<=||A||_p^p+||B||_p^p","Pinching for arbitrary orthogonal projections summing I (unequal ranks): ||sum P_i M P_i||_p^p <= k^{1-p}||M||_p^p (phase averaging Z=sum omega^i P_i unitary + subadditivity)","Component additivity G_p(G disjoint H)=G_p(G)+G_p(H); G_p(independent_m)=m; G_p(K2)=2^p; block identity G_p(H)>=|V(H)|^p (Phase4)","Partition C7={0,2,4,5} U {1,3,6}: A=isolated2+K2 -> norm>=d(2+2^p); B=independent3 ->=3d; k=2 pinching gives ||M||_p^p>=2^(p-1)d(5+2^p), divide d"],
   "closed_ranges":"p>=p*=0.12381820485186351: G_p(C7)>=theta (supersedes Phase4 p>=0.6162986961; B(p)>=7^p). p>=1: G_p=7. Open only 0<p<p*: max(B(p),3.2588407547461085)<=G_p(C7)<=3.5*2^p; no certified sub-theta representation found.",
   "topk_conjecture":"w3 conjecture: prod_{i=1}^{ceil(7d/2)} sigma_i(M)>=1 for every d-representation of C7; numerically supported d=1,2,3 (no product<1); if proved AM-GM gives G_p(C7)>=7/2 for all p>0 => G_p>theta all p, G_p>=H_f, lim G_p=7/2. Note product of ALL nonzero sigma can be <1 (t=1.1 example 0.0441); top cutoff essential.",
   "small_p":"w3: limsup_{p->0+}G_p(C7)<=7/2 via N7; liminf>=7/2 equivalent to open G_p>=H_f. Variational concave tangent formula gives upper bounds on sum sigma^p, not lower. Fixed-matrix S_M(p) log-convex but nonmonotone (t=1.1 d=2 example). No monotonicity/interpolation proof.",
   "rank_and_search":"w1: rank>=8 d=2 lower bound open (no proof/counterexample); fresh small-p general complex d=2 multistart global best=N7 exactly at p=.005,.05,.08,.12 (3.51215112,3.62342723,3.69956314,3.80357202); no rational/integer sub-theta d=2/d=3 representation found. w2 proved exact even paths G_p(P_{2m})=m*2^p; P3 in [2,2^p+1], P5 in [3,2*2^p+1]; path bases leave threshold unchanged. w2: pinching constant k^{1-p} sharp even unequal ranks; rank-sharpened candidate false; Fourier/weighted/two-step screens no improvement; active partition parts exact so no vertex-aligned refinement improves p*.",
   "numerical_caution":"w5 initial untruncated pinching test falsely flagged violations because zero singular values from SVD ~6.6e-16 raised to p=.01 contribute ~0.705 each; with threshold s>1e-9 all valid. All numeric G_p computations must threshold zero singular values."
 },
 "members":[
  {"agent":"c7-pod-a","dir":"agents/lead/","status":"complete","key_outputs":["scripts/gp_pinching_dp2.py","scripts/gp_partition_bound_closed.py","outputs/gp_pinching_dp2.json","outputs/gp_partition_bound_closed.json"]},
  {"agent":"c7-a-w1","dir":"agents/c7-a-w1/","status":"complete README/submission","key_outputs":["01_paths_partial_isometry.json","02_paths_numeric_gp.json","03_general_d2_smallp","04_dp_with_path_values"]},
  {"agent":"c7-a-w2","dir":"agents/c7-a-w2/","status":"complete README/submission","key_outputs":["pinching_dp_verify.json/log","exact even path values","sharpness k^{1-p}"]},
  {"agent":"c7-a-w3","dir":"agents/c7-a-w3/","status":"complete README/submission","key_outputs":["phase5_smallp.json","phase5_product_topk.json"]},
  {"agent":"c7-a-w4","dir":"agents/c7-a-w4/","status":"complete README/submission","key_outputs":["unequal_pinching_test.txt","partition_dp.json","threshold_formula.json"]},
  {"agent":"c7-a-w5","dir":"agents/c7-a-w5/","status":"complete README/submission; pinching corrected all_valid=true; DP match; block-identity verified; search negative","key_outputs":["pinching_dp_verify.json/log","verify_block_identity.json/log","search_smallp.log"]}
 ],
 "honesty":{"no_finite_level_theta_bound":True,"writes_only_under_phase5_pod":True,"pinching_test_zero_singular_artifact_corrected":True,"no_subtheta_matrix_found":True},
 "artifacts":["PHASE5_RESULTS.md","PHASE5_BLOCKER.md","PHASE5_LEDGER.md","ROSTER.json","POD_REPORT.md","POD_REPORT.json","STATUS.md","agents/lead/","agents/c7-a-w1/","agents/c7-a-w2/","agents/c7-a-w3/","agents/c7-a-w4/","agents/c7-a-w5/"]
}
with open(os.path.join(POD,"POD_REPORT.json"),"w") as f: json.dump(r,f,indent=2)
print("wrote POD_REPORT.json")
