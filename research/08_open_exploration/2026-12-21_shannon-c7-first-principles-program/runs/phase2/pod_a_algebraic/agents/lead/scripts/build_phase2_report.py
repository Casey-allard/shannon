import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); POD=os.path.abspath(os.path.join(HERE,'..','..','..'))
r={
 "pod":"pod_a_algebraic","pod_id":"c7-pod-a","campaign":"2026-12-21_shannon-c7-first-principles-program",
 "round":"phase2","tree":"tree-6be26c8968d658d3","tasks":"solve-p2-a","shared_team_task":"task-62",
 "headcount":6,"lead":"c7-pod-a","roster_file":"ROSTER.json","roster_verified":True,
 "scope":"G_p(C7)=inf_{d,M} ||M||_p^p/d ONLY (Theta_box not revisited)",
 "status":"phase2_complete_no_sub_theta_Gp_candidate; no proof of Gp>=theta/Hf; rank-7 d=2 classification proved by w1",
 "corridor":{"lower":3.2588407547461085,"theta_C7":3.3176672073940954},
 "headline":{
   "no_sub_theta_candidate_found":True,"no_Gp_ge_theta_proof":True,
   "rigorous_window":"3.2588407547461085 <= G_p(C7) <= (7/2)*2^p for all p in (0,1); G_p(C7)=7 for p>=1; G_p->H_f=7/2 as p->0+",
   "exact_witness":"N_7 d=2 clique representation: N^2=2N, trace14, rank7, singular values 2 (x7), 0 (x7); G_p(C7)<=(7/2)2^p; exact Fraction/rational interval certificates (theta enclosure width 3.73e-61)",
   "new_proved_theorem":"w1 rank-7 d=2 classification: every rank-7 d=2 representation of C7 over C is block-diagonal similar to N_7; M^2=2M, spec={2^7,0^7}, product of 7 nonzero singular values >=2^7, hence G_p >= (7/2)2^p > theta on the rank-7 stratum. Any counterexample must have rank>=8 (d=2) or d>=3.",
   "other_new_results":[
     "w2 exact Fourier reduction of block-circulant reps S_m=I+d omega^m B+ + omega^-m B-; identities sum S_m=7I_d, sum S_m* S_m=7(I+B+*B+ + B-*B-)",
     "w2 proved block-circulant lower bound L_p(d)=(3d-1+(4d+1)^p)/d (p<1), strictly below witness (p=.5: 4.0,3.8685,3.7165,3.5403,3.4 for d=2,3,5,10,20)",
     "w2 similarity-orbit theorem: G_p(D N_7 D^-1)>=(7/2)2^p for block-diagonal invertible D",
     "w3/w4 proved standard inequalities insufficient: explicit profiles below theta satisfying trace/Fan/rank/Frobenius (d=2 (9,1^5,eps) <theta p<=.22; d=10; d=20 alpha4 hierarchy); relaxation DE 3.0009..3.6195<theta p<=.35; block-circulant rate below witness",
     "w3 PSD/Hermitian subclass bound (7-2/d)3^{p-1} (exceeds theta only p>=0.3204); product nonzerosigma can be 0.0441<1 (t=1.1 edge block); min sigma7=0.617<1",
     "w1 rank-7 manifold structure: 58 corrected random rank7 starts all M^2-2M<=3e-11, pseudodet>=151.3; exact exhaustive matching/clique/signed enumeration (16640/12480/16384) unique best N_7",
     "w4 block-identity Schatten lemma conjecture: sum sigma_i(M)^p >= d n^p for diag blocks I_d, 0<p<=1 (open; numerically unrefuted; would give G_p>=7^p covering p>=log_7 theta=0.6163)",
     "w5 sharp exact Fraction/Sturm certifier; random integer/rational/sparse searches above theta; profile frontier thresholds eps<2.4e-6 at p=.005, eps<.0269 at p=.02, eps<.175 at p=.05 for rank7 d=2",
     "lead bug correction: first rank7 script NONEDGES omitted cyclic diffs 4,5; low-P samples invalid; corrected script confirms w1 theorem"
   ],
   "search_families_no_improvement":["block-circulant Fourier d=1,2,3,4,5,7","general complex/real non-block-circulant d=2 multistart incl eps-homotopy","d=3..6 seeded","Hermitian d=2","reflection B-=B+","rank-deficient alternating projection d=2 r=7..14, d=3 r=11..21","PSD weighted fractional-clique covers d=2,4","D7-symmetric","920 random integer/rational d=2,3","1120 sparse patterns","similarity samples","differential evolution","seeded basins","perfect-matching permutations 16640","symmetric clique partitions 12480","signed matchings 16384 + 2000 phases","0/1 SA 56 bits"],
   "missing_lemmas":["G_p(G)>=H_f(G) for all G,p in (0,1) (would give >=7/2>theta)","direct G_p(C7)>=theta via block-tridiagonal structure beyond trace/Fan/Frobenius/rank","block-identity Schatten lemma sum sigma^p >= d n^p (p>=0.6163 range)","symbol-level block-circulant inequality","explicit certified rational/integer d-representation with sum sigma_i^p/d < theta (none found)"]
 },
 "members":[
  {"agent":"c7-pod-a","dir":"agents/lead/","status":"complete: complex d2 analytic-gradient search (ill-conditioned); rank7 manifold exploration; bug fix + corrected random search; integration","key_outputs":["scripts/gp_d2_complex_search.py","scripts/gp_rank7_manifold.py","scripts/gp_rank7_random_solutions_corrected.py","scripts/gp_rank7_verify_lowP.py","outputs/gp_rank7_random_solutions_corrected.json","outputs/rank7_lowP_verify.json","scripts/build_phase2_report.py"]},
  {"agent":"c7-a-w1","dir":"agents/c7-a-w1/","status":"complete: rank-7 d=2 classification theorem; exhaustive matchings/cliques/signed; rank-r/0-1; general LBFGS; block-circulant; exact certificates","key_outputs":["01_rank7_manifold.json","02_matching_search.json","03_rank_r_and_01_search.json","04_general_lbfgs.json","05_rank7_structure.json","07_signed_phase_and_exact.json"]},
  {"agent":"c7-a-w2","dir":"agents/c7-a-w2/","status":"complete: Fourier reduction, identities, block-circulant lower bound, similarity-orbit theorem, symmetrization failure, structured tests","key_outputs":["gp_blockcirculant_explore.json","gp_symmetry_general.json","gp_exact_and_inequalities.json"]},
  {"agent":"c7-a-w3","dir":"agents/c7-a-w3/","status":"complete: dual/trace/Fan/Frobenius/rank screens; insufficiency profiles; PSD/Hermitian bound; d=2 probe; no proof","key_outputs":["gp_lower_bounds_screen.json","d2_probe.json","d2_probe_analysis.json"]},
  {"agent":"c7-a-w4","dir":"agents/c7-a-w4/","status":"complete: broad d=2/complex/dim/Hermitian/AP searches; block-identity lemma; relaxation insufficiency; gauge twists","key_outputs":["gp_round2_d2.json","gp_round2_dims.json","gp_round2_hermitian.json","gp_rank_targets.json","relaxation_global.json","test_block_np.txt"]},
  {"agent":"c7-a-w5","dir":"agents/c7-a-w5/","status":"complete: sharp exact Fraction/Sturm certifier; independent searches and sibling rechecks all PASS","key_outputs":["certify_clique_N7.json","search_gp_phase2.json","profile_analysis.json","recheck_phase2_peers.json"]}
 ],
 "honesty":{"no_finite_level_theta_bound":True,"writes_only_under_phase2_pod":True,"lead_rank7_bug_corrected":True,"theta_box_not_revisited":True},
 "artifacts":["PHASE2_RESULTS.md","PHASE2_BLOCKER.md","PHASE2_LEDGER.md","ROSTER.json","POD_REPORT.md","POD_REPORT.json","STATUS.md","agents/lead/","agents/c7-a-w1/","agents/c7-a-w2/","agents/c7-a-w3/","agents/c7-a-w4/","agents/c7-a-w5/"]
}
with open(os.path.join(POD,"POD_REPORT.json"),"w") as f: json.dump(r,f,indent=2)
print("wrote POD_REPORT.json")
