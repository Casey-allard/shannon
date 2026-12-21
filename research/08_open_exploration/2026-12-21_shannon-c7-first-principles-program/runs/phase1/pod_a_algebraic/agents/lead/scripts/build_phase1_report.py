import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); POD=os.path.abspath(os.path.join(HERE,'..','..','..'))
report={
 "pod":"pod_a_algebraic","pod_id":"c7-pod-a","campaign":"2026-12-21_shannon-c7-first-principles-program",
 "round":"phase1","tree":"tree-6be26c8968d658d3","tasks":"solve-p1-a","shared_team_task":"task-54",
 "headcount":6,"lead":"c7-pod-a","roster_file":"ROSTER.json","roster_verified":True,
 "status":"phase1_complete_no_sub_theta_bound; G_p open; Theta_box prior-art + finite C7^4 rank146 (w3 late deliverables integrated)",
 "corridor":{"lower":3.2588407547461085,"theta_C7":3.3176672073940954,"theta_formula":"7*cos(pi/7)/(1+cos(pi/7))"},
 "targets":{
  "target1_psd_box_power_law":{
    "prior_art":"Theta_box closure, sign-rank identity, cohom monotonicity, torus law = Stage-27 spectrum_proposals.md L266-309; block-simplex lift G4B.1 = Stage-18 geometry_r4b.md. Phase-0 framing duplicated prior art (acknowledged).",
    "new_results":[
      "clique-cover number bar_chi(C7^2)=14 exact; bar_chi(C7^3)=49 EXACT (slice counting lower 7*14/2=49 + explicit 49-box cover)",
      "explicit integer strict Gram V in Z^{2401x146} for C7^4: positive diagonal, all 2,785,160 unordered non-edges negative (max -1, min -90,099,952), rank 146 (mod primes + float); proves r_+(C7^4)<=146, Phi_box(C7^4)<=147, root 147^(1/4)=3.482005>theta; target r<=120 NOT reached",
      "lower bound r_+(C7^4)>=alpha(C7^4)-1=107 (prior alpha(C7^4)=108 anchor)",
      "truncations k=145,128,120,115,110,107 all have positive nonedge; k=120 20-iter L-BFGS not feasible (max +5.72e-6); rank<=120 neither constructed nor proved impossible",
      "Aut(C7^n)-symmetric minimal ranks n=2,3,4 = 16,74,448 (exact MILP); explicit wreath-symmetric rank-16 strict Gram refutes recorded D7xD7 floor 24",
      "lift-rate theorem: q_b=bar_chi(C7^b), rho=lim q_b^{1/b} exists, rho in [3.5, 49^{1/3}~3.659]; Phi_box(G boxtimes H)<=bar_chi(H) Phi_box(G) => limsup Phi_box(C7^n)^{1/n}<=rho; factorized clique-cover lift can NEVER certify Theta_box<theta",
      "fractional clique-cover rank bounds: split C7^3 x C7 gives >=127.625, split C7^2 x C7^2 gives >=133.75, both >120",
      "lower-bound audit: only r_+>=alpha-1 proved; no spectral improvement; SDP infeasibility at ranks 107..120 NOT run (w3 missing)"
    ],
    "missing_lemma":"MSL power law: exists c<theta and infinitely many n with 1+r_+(C7^boxtimes n)<=c^n; sharp c=sqrt(11) (r_+(C7^2k)<=11^k-1). Falsifier liminf (1+r_+)^{1/n}>=theta, or prove r_+(C7^4)>=121 / liminf>=theta. Lower-bound screen only alpha-1 (2,9,32,107); Forster/inertia/trace/fractional do not improve; rank-constrained SDP r=107..120 not run."
  },
  "target2_Gp_schatten_block":{
    "definition":"G_p(G)=inf over d>=1 and d-representations M (M_vv=I_d, M_uv=0 ordered nonedges) of ||M||_p^p/d, ||M||_p^p=sum sigma_i(M)^p, 0<p<1.",
    "laws_proved":["alpha(G)<=G_p(G)","induced-subgraph monotone","G_p(G boxtimes H)<=G_p(G)G_p(H)","G_p=n for p>=1","G_p -> H_f as p->0+"],
    "phase0_status":"G_p(G)>=n^p for 0<p<1 is OPEN/unrefuted: w4 first-draft counterexample M=UU* on K_n is arithmetically invalid (Pod V c7-v-w1: U*U=nI_d -> singular values n (mult d) -> value exactly n^p, not n^{p/2}). Only valid trace/nuclear bound: (1/d)sum sigma_i^p >= n^p d^{p-1}. Proved uniform lower bounds for G_p: alpha(G), alpha(G^m)^{1/m}; C7: 3.2588407547461085.",
    "exact_certificate":"N_q on Z_q x {0,1}, P_i={(i,0),(i+1,1)}, N_q=sum 1_{P_i}1_{P_i}^T: symmetric integer, diag blocks I_2, nonedge blocks zero, N_q^2=2N_q, trace=2q -> singular values 2 (q times),0 (q times), rank q. Hence G_p(C_q)<=(q/2)2^p; C7: <=3.5*2^p with rigorous rational intervals width 2.8e-27.",
    "certified_values_p_C7":{"1/200":3.5121511198,"1/100":3.5243444252,"1/50":3.5488581793,"1/20":3.6234272334,"1/10":3.7512071189,"1/5":4.0204442425,"3/10":4.3090054467,"1/2":4.9497474683,"7/10":5.6857667745,"9/10":6.5312309408,"19/20":6.7615543025,"all_above_theta":True},
    "searches":{
      "block_circulant_d1_2_3_4_5_7_best":{"1":5.0632,"2":3.51215,"3":5.8150,"4":6.0236,"5":6.0509,"7":6.0115},
      "global_MC":{"d2_best_min_over_p":3.512637,"d3_best":6.8854,"n_samples":{"d2":7000,"d3":1500}},
      "differential_evolution":{"p.05":7.3032,"p.2":8.1863,"p.5":10.4175},
      "PSD_weighted_clique_cover":{"d2":"best equals 3.5*2^p at every p (301 LP vertices, 40 starts)","d4":"worse (4.0104,4.0419,4.2153,4.4461,5.2426 at p=.005,.02,.1,.2,.5)"},
      "seeded_basin":{"d2_and_d4":"no seed improved clique witness at p=.02,.1,.3,.5"},
      "lead_general_real_d2_multistart":{"p_grid":[0.005,0.01,0.02,0.05,0.1,0.2,0.3,0.5],"values":[3.512151119783259,3.524344425198516,3.548858179265102,3.6234272334448216,3.751207118877026,4.02044424248959,4.309005446707207,4.94974858209067],"note":"exactly 3.5*2^p; no dip below"},
      "spectral_relaxation_diagnostic":"trace+Fan(top 3d product>=1)+rank>=7d/2+sigma>=0 admits sum sigma^p/d<theta at d=2 for p in [.05,.2] numerically; naive spectral inequalities insufficient"
    },
    "rigorous_window":"3.2588407547461085 <= G_p(C7) <= 3.5*2^p for all p in (0,1)",
    "missing_lemma":"prove G_p(G)>=H_f(G) for all G,p in (0,1) (gives G_p(C7)>=7/2>theta), or G_p(C7)>=theta; or exhibit explicit d-representation with sum sigma_i^p/d<theta certified. No candidate below theta found."
  }
 },
 "members":[
  {"agent":"c7-pod-a","dir":"agents/lead/","status":"deliverables written","key_outputs":["PHASE1_RESULTS.md","PHASE1_BLOCKER.md","PHASE1_LEDGER.md","POD_REPORT.md/json","scripts/gp_d2_search.py","outputs/gp_d2_general_search.json","scripts/gp_spectral_relax.py","outputs/gp_spectral_relax.json","scripts/clique_cover_search.py","outputs/clique_cover_c73_heuristic.json"]},
  {"agent":"c7-a-w1","dir":"agents/c7-a-w1/","status":"final README/submission/outputs","key_outputs":["m3=49 exact cover","witness_C7_4_rank146.npy","02_lift_C7_4.json","03_truncation_probe.json","04_optimize_k120.log (script final-stats logging bug; numerical results captured)"]},
  {"agent":"c7-a-w2","dir":"agents/c7-a-w2/","status":"final README/submission/outputs","key_outputs":["prior_art_audit.json","symmetric_bounds_c7_4.json","verify_wreath_rank16.py","lower_bounds_and_lift_rate.json"]},
  {"agent":"c7-a-w3","dir":"agents/c7-a-w3/","status":"late deliverables complete: lower-bound screen (only alpha-1; Forster/inertia/trace/fractional useless or collapse), V41/rank10 reconstruction, lift DP roots n=1..6, SDP at r=107..120 NOT RUN; w3 m3 bound 49<=m3<=56 superseded by w1/w5 exact 49"},
  {"agent":"c7-a-w4","dir":"agents/c7-a-w4/","status":"final README/submission/outputs validated","key_outputs":["clique_rep_certificate.json","gp_blockcirculant.json","gp_global_scan.json","gp_weighted_cliques*.json","gp_seeded_basin.json","gp_lower_bounds.json"]},
  {"agent":"c7-a-w5","dir":"agents/c7-a-w5/","status":"final README/submission/outputs","key_outputs":["clique_cover_c73.json","block_simplex_lift_c74.json","gp_verify_and_search.json","recheck_phase1_peers.json"]}
 ],
 "honesty":{"no_finite_level_theta_bound":True,"theta_box_prior_art_acknowledged":True,"w3_late_deliverables_integrated":True,"writes_only_under_phase1_pod":True},
 "artifacts":["PHASE1_RESULTS.md","PHASE1_BLOCKER.md","PHASE1_LEDGER.md","ROSTER.json","POD_REPORT.md","POD_REPORT.json","STATUS.md","agents/lead/","agents/c7-a-w1/","agents/c7-a-w2/","agents/c7-a-w3/","agents/c7-a-w4/","agents/c7-a-w5/"]
}
with open(os.path.join(POD,"POD_REPORT.json"),"w") as f: json.dump(report,f,indent=2)
print("wrote POD_REPORT.json")
