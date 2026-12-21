import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); POD=os.path.abspath(os.path.join(HERE,'..','..','..'))
r={
 "pod":"pod_a_algebraic","pod_id":"c7-pod-a","campaign":"2026-12-21_shannon-c7-first-principles-program",
 "round":"phase4","tree":"tree-6be26c8968d658d3","tasks":"solve-p4-a","shared_team_task":"task-67",
 "headcount":6,"lead":"c7-pod-a","roster_file":"ROSTER.json","roster_verified":True,
 "status":"phase4_complete: Q_H theta-tightness NOT refuted; major theorem block-identity Schatten lemma PROVED (G_p>=n^p; G_p(C7)>=theta for p>=0.6162986961)",
 "targets":{
   "Q_H_fractional_Haemers_and_Gp":{
     "Q_H":"49-vertex Cayley graph on Z7^2, |S0|=27, 26-regular, 637 edges, alpha=4, omega=8, theta=5.216754752740535 (exact theta(C7)^3/7), theta'=theta, theta(complement)=9.39281265592, fractional clique cover 6.125, clique cover 7",
     "Theta_Q_lower":"sqrt(21)=4.58257569495584 (prior certified alpha(Q^2)>=21, alpha(Q^3)>=84)",
     "fractional_Haemers":"H_f(Q_H) in [sqrt(21)=4.58257569495584, 49/8=6.125]. Upper: explicit d=1 rank-7 fitting matrix (7-clique partition J7, rank 7 over F2,F3,F5,F7,F11,F13,Q,R,C), fractional clique cover 49/8; F2[Z7^2] group-circulant min rank exactly 7 (actual; rank-formula bug fixed); field/ring screens no rank<=5 (I+cA min F3 30/F7 35; random symmetric min 46-48; Z[i],Z/4,Z/8,Z/6 no drop; Fp[Z7^2] min F7 35); fractional d=2 r=10 AP search 24 trials best residual 4.959 (not converged); no rank<=6 exact certificate.",
     "minrank_numerical":"Lead rank-r fitting M=UV^T over R: r=5 obj19.17, r=6 3.66, r=7 3.13e-16 (max nonedge4.4e-9, diag err2.5e-10), r=8 7.21e-16 -> numerical minrank_R(Q_H)<=7; exact rank-7 field constructions exist; exact Q/R rank-7 rational certificate not extracted.",
     "G_p_QH":"Best certified upper G_p(Q_H)<=6.398402 (d=3 clique partition 19 cliques 14x8+5x7; rational/Sturm intervals [6.39840181,6.39840181] at p=1/200 and1/20). d=2 6.565911; d=1 7*7^p (7.068439 p=.005,7.715302 p=.05). Lower: alpha=4, sqrt21 tensor hierarchy, fixed-d trace 49^p d^{p-1}; NEW w4 theorem G_p(Q_H)>=49^p for p<=1 -> G_p(Q_H)>=theta(Q_H) for p>=log49(theta(Q_H))=0.42443; only p<0.42443 open, window max(sqrt21,49^p)<=G_p(Q_H)<=6.398402 contains theta. No sub-theta candidate.",
     "other_bounds":"Box secant: r_+>=alpha-1=3 proved; numerical r=3 best +0.2170, r=4 best +0.00225 (no strict), r=5 strict witness (rank5, all 539 nonedges negative, max -0.0590997), r=6..9 valid; Phi_box=6>theta; 1+r_+ not submultiplicative so rank4 finite-level only, not a theta-tightness refutation. Schrijver theta'=theta; theta(complement)=9.39281266; fractional clique cover 6.125; weighted theta uniform=theta; no quantum/projective candidate <theta.",
     "verdict":"NO certified bound below theta(Q_H)=5.216754752740535; theta-tightness of Q_H remains OPEN. Nonconic upper bounds: fractional Haemers in [4.5826,6.125], G_p in [max(sqrt21,49^p),6.398402]; both straddle theta."
   },
   "G_p_C7_lower_bound":{
     "proved_theorem":"Block-identity Schatten lemma (w4): for every M in C^{nd x nd} with all d x d diagonal blocks I_d and every 0<p<=1, sum_i sigma_i(M)^p >= d n^p. Proof: Rotfel'd-Thompson singular-value subadditivity for concave f with f(0)=0 (Rotfel'd 1969; Thompson 1976) + phase-averaging pinching ||E(M)||_p^p <= n^{1-p}||M||_p^p (E block-diagonal pinching, Z^k M Z^-k averaging).",
     "consequences":["G_p(G)>=n^p for every n-vertex graph and 0<p<=1","G_p(C7)>=7^p","G_p(C7)>=theta(C7) for p>=log_7(theta)=0.6162986961; at p=1 both equal 7","G_p(Q_H)>=49^p -> G_p(Q_H)>=theta(Q_H) for p>=0.42443"],
     "remaining_window":"For 0<p<0.6162986961: max(7^p,3.2588407547461085) <= G_p(C7) <= 3.5*2^p; theta inside. Still open: G_p(C7)>=theta for p<0.6163, G_p>=H_f, rank>=8 d=2 lower bound. No explicit sub-theta G_p representation found (must have p<0.6163, rank>=8 at d=2 or d>=3).",
     "sanity":"30000 random pairs subadditivity 0 violations; 4000 pinching tests 0 violations."
   }
 },
 "members":[
  {"agent":"c7-pod-a","dir":"agents/lead/","status":"complete","key_outputs":["scripts/qh_basic.py","scripts/qh_gp_d1_fourier_search.py","scripts/qh_minrank_factor_search.py","outputs/qh_basic.json","outputs/qh_simple_fitting_ranks.json","outputs/qh_minrank_factor_search.json"]},
  {"agent":"c7-a-w1","dir":"agents/c7-a-w1/","status":"complete (README/submission written)","key_outputs":["fractional Haemers/minrank Q_H","F2 group-circulant exact min rank 7","d=2 r=10 AP probe","01..07 outputs"]},
  {"agent":"c7-a-w2","dir":"agents/c7-a-w2/","status":"complete (README/submission)","key_outputs":["clique partition 7x7; G_p upper 7*7^p","block-circulant Fourier d=1,2; general d=1,d=2 searches; summary.json"]},
  {"agent":"c7-a-w3","dir":"agents/c7-a-w3/","status":"complete","key_outputs":["box secant r_+=5 numerical witness; rank4 hunt positive; theta variants; fields/rings; lower bounds"]},
  {"agent":"c7-a-w4","dir":"agents/c7-a-w4/","status":"complete","key_outputs":["block-identity Schatten lemma PROOF","phase4_bounds.json","subadditivity/pinching tests","Q_H block-circulant probe"]},
  {"agent":"c7-a-w5","dir":"agents/c7-a-w5/","status":"complete","key_outputs":["verify_qh.json","qh_gp_search.json (G_p(Q_H)<=6.398402)","recheck_phase4_peers.json","verify_rank7_classification.json"]}
 ],
 "honesty":{"no_finite_level_theta_bound":True,"Q_H_theta_tightness_not_refuted":True,"writes_only_under_phase4_pod":True,"lead_f2_rank_bug_corrected":True,"block_identity_theorem_cited_classical_Rotfeld_Thompson":True},
 "artifacts":["PHASE4_RESULTS.md","PHASE4_BLOCKER.md","PHASE4_LEDGER.md","ROSTER.json","POD_REPORT.md","POD_REPORT.json","STATUS.md","agents/lead/","agents/c7-a-w1/","agents/c7-a-w2/","agents/c7-a-w3/","agents/c7-a-w4/","agents/c7-a-w5/"]
}
with open(os.path.join(POD,"POD_REPORT.json"),"w") as f: json.dump(r,f,indent=2)
print("wrote POD_REPORT.json")
