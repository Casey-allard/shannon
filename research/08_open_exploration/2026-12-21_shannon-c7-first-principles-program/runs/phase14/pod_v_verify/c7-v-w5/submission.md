# c7-v-w5 Phase-14 submission — sequential Rphi audit, m4 Q_H² codes/upper bounds, carried alpha state

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207 and Theta(C7) open. Sequential scalar collision bound Rphi: identity valid; all known tested points positive, no counterexample. Pod E w4 21 rows min Rphi+.15249066 at H n3 u1 (Ephi.60252771,target.45003705); Pod E w2 76 points any_R_le0 False min same+.152490663; Pod V w2 independent pilot matches lead, Pod V w4 audit; my independent check uniform n1 Rphi.7399328911,p1 n1 .3279569322 matches; product scaling additive Rphi(H×H)=2Rphi(H)=.30498133; no negative/Rphi≤0; no uniform c>0 proof; no TRMI proof. m4 Q_H² rep(1,1,2,3): alphaG=15 exact thetaG=17.307456172184565; thetaG²=299.548039152 => alpha(G²)<=299; product A×A225 zero conflicts lift11025 words C7^8 rate3.201085873 same below carried lower3.258840745; Pod S w2 search best225 no gain>225 (partial110s heuristic); w3 structural no>225; w1 rowfibre clique LP all14798 max cliques upper321.5625, MILP120s incumbent310 solver dual upper320 gap.03226; upper320 too weak far above225/299 and m-values not realizable row fibres; exact alpha(G²) open[225,299]; target≥300 impossible because theta²<300; w4 theta'=theta no Schrijver improvement (initial S_size81/theta'6797.59 bug rejected by w5, corrected). theta-tightness no proof. Carried alpha(Q_H²)=21; m4 exact state:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10,0112 in{14,15}; alpha(C7^4) only108≤alpha≤112(Lean114), never108 upper. No Pod T phase14. Hygiene: Pod V w1 initial row audit broken later fixed; w4 initial theta_prime bug corrected; Pod S .npy binaries flagged; root docs absent at poll. No complete proof. ROOT CORRECTIONS: Pod E root PHASE14_RESULTS17:27:58 flags w4 S65 .42944103 as outlier wrong support/weights; w1/w2/w5 exact S65 Rphi+.43965000 (m.02876547253323668,Ephi.70813756,target.26848756); all-positive/min unaffected; phi>=1−C too weak at H (−.037884); Rényi2 R2 min+.081251 H u1 still unproved. Pod S root17:27:28 present: no code≥226; product225 best; exact α(G²) open[225,299]; w4 θ'=θ accepted; current S_size field81 typo should80; earlier θ'6797.59 draft retracted; G² degree6400.


## P14-SEQUENTIAL-PHI — OPEN/PARTIAL: sequential scalar Rphi positive all tested known points, no counterexample; no uniform proof, no TRMI proof; S65 w4 outlier corrected to+.43965000; φ≥1−C fails at H

**Pod:** Pod E w1-w5, Pod V w2/w4/w1 + my independent check  
**Claim:** Wildcard sequential full-row entropy/scalar collision bound: C_i collision of 7-symbol conditional row q_i; φ(C)=minimum entropy at collision C; Rphi=Σ_i Eφ(C_i)−nΛ_n ln(1/s); any known/window point Rphi≤0 kills wildcard; any uniform c>0 gives TRMI(c/lnθ) conditional Theta<theta.

**Checks:**
- `identity`: H(p)-L_n=H(Y|X)-nΛln(1/s)=Σ_i E H(q_i)-nΛln(1/s); H(q_i)≥φ(C_i)≥−ln C_i (Rényi2) and ≥1−C_i; φ enumeration two-value Lagrange over m=1..7,k. Lead pilot and Pod E w4 21 rows all positive: min Rphi=+.15249066 at H n3 u1 (Ephi.60252771,target.45003705,EH.74407168,gap.29403464); H n3 s=.6+.19729846; p1+.32795693;p2+.43168535;p1²+.65591386;p1³+.98387080;p1⊗p2+.75964228;uniform n1+.73993289,n2+1.47986578,n3+2.21979867;p1⁴+1.31182773;p2²+.86337070;p1²⊗p2+1.08759922;H×H n6+.30498133;S62+.40748063;S65+.42944103;p*+.48309750;n2 S20+.35922273;n4 S20²+.71844545;n1 branchA+.32912720;Kperp n4+.94504581. All positive.
- `searches`: Pod E w2 01_rphi_search.json 76 points total any_R_le0 False; min_overall H n3 u1 Rphi+.152490663,Rphi/n .050830221; min u1 same; other min n2 p? positive; s=.6 min positive; no negative. Pod E w3 01_sequential_phi confirms pilot/R2=E[−ln C]−target positive; Eneg values; w4 21 rows any<=0 []; Pod V w2 independent script 150_seq_phi_indep outputs 151 pilot matches lead values (p1 .3279569322,p2 .4316853509,p1².6559138644,p1³.9838707966,p1⊗p2.7596422831,H u1 .1524906630,H s=.6 .1972984574,uniform n1 .7399328911,n2 1.4798657822,n3 2.2197986732); Pod V w4 audit sequential head matches p1 etc; Pod V w1 audit initial buggy Ephi=inf,target mismatch at17:26:11, later fixed17:26:59 and matches pilot values. My independent check outputs/sequential_phi_check.txt: uniform n1 C.36299394075,phi1.0497026173,H1.0564179877,target.3097697262,Rphi.7399328911; p1 n1 m.30141660917,E.2341131806,target.1378604976,EH.4662363948,Ephi.4658174298,Rphi.3279569322, matches lead.
- `product scaling`: Pod E w1 product_scaling: Rphi additive under products: p1²=2p1,p1³=3p1,p1⁴=4p1,p1⊗p2=p1+p2,p2²=2p2,p1²⊗p2=2p1+p2, perm; diffs≤8e−15; H×H=2Rphi(H)=.30498133; EC levels; loss additive. φ(C) not additive but Rphi evaluated decomposes per coordinate; product H×H positive.
- `scope`: Wildcard survives all tested known points n≤6/window; no Rphi≤0 found; no counterexample to Rphi positivity. But no proof of uniform positive c>0 for all global minimizers/all n; min .15249 at H n3; φ≥1−C/Rényi2 alone not uniform; true entropy gap remains open. This is numerical evidence/fragment, not proof/TRMI.
- `root_corrections`: Pod E root PHASE14_RESULTS17:27:58: w4 S65 row Rphi=.42944103/m=.028770445614 is OUTLIER using different/wrong support/weights; w1/w2/w5 exact KKT values agree S65 Rphi=+.43965000,Ephi .70813756,target .26848756,m=.02876547253323668; min remains H n3 u1+.15249066; w4 all-positive/min unaffected but do not cite w4 S65. phi>=1−C too weak at H: sum(1−EC_i)=.412153<target.450037 => would give Rphi−.037884 negative despite true +.152491. Rényi2 phi>=-ln C passes all rows; R2 min at H u1+.081251 (c2=.0270837); cleaner sufficient analytic target ΣE[-ln C_i]>=nΛln+c n unproved. Root E reproduced pilot; w5 within6e−6.

**Exact checks/outcomes:**
- independent uniform n1 Rphi.7399328911,p1 n1 .3279569322 verify pilot; w4 21 rows/Ew2 76 points all positive min.152490663 H n3 u1
- no negative/counterexample; product Rphi additive; no uniform proof
- Pod V w1 initial audit bug later fixed; no effect

**Verdict:** OPEN/PARTIAL: sequential scalar Rphi positive all tested known points, no counterexample; no uniform proof, no TRMI proof; S65 w4 outlier corrected to+.43965000; φ≥1−C fails at H
**Proof gaps:** uniform positivity Rphi≥c n all n/s/global minimizers unproved; φ scalar loss at H .1415; no all-n bound; true gap open
**Prior art:** sequential entropy/chain rule info theory standard
**Receipts:** outputs/sequential_phi_check.txt; .../pod_e_entropy/members/c7-e-w4/outputs/sequential_phi.log; .../pod_e_entropy/members/c7-e-w2/outputs/01_rphi_search.json; .../pod_v_verify/c7-v-w2/outputs/151_seq_phi_pilot.txt

## P14-QH2-M4-CODES — OPEN/PARTIAL/NEGATIVE: no new code>225; exact alpha(Q_H²) open[225,299]; theta upper299 no improvement; rowfibre weak; no theta-tightness proof

**Pod:** Pod S w1/w2/w3/w4/w5 + my audit  
**Claim:** Phase14 m4 Q_H² code claims: new independent sets >225? theta' upper? exact alpha? theta-tightness/full proof?

**Checks:**
- `baseline`: G=Q_H rep(1,1,2,3) 343 vertices deg80 edges27440; alpha(G)=15 exact (phase12 w3 kOptimal15 78.3s); theta(G)=17.307456172184565; theta(G²)=theta(G)²=299.548039152 → alpha(G²)≤floor299; product A×A size225 zero conflicts (w5/w2 verify); lift under C7^8→Q_H² order49 gives11025=105² words, same rate3.201085873, below carried lower3.258840745; no corridor movement.
- `searches`: Pod S w2 02_search_result.json: best_size225, found_gain_over_product False, witness_type full product A×A, best_pairs225; row_fibre_state baseline saturated; single_removal_greedy_refill removals225 no size>225; ILS random destroy/repair destroy_k1..8 repair random/min/max time_limit110s observed no improved incumbent file; targets226/248 not reached; stopped at lead wrap; partial heuristic not proof α=225. Pod S w3 structural_analysis: row full size15 forces all neighbor rows empty (max independent set maximal); single-row private-neighbor reduction gain≤0; 46 sampled max sets private independent subset max1; product225 lifts11025; no >225 construction found; exact α(G²) open; upper theta²299.548. Pod S w1 rowfibre clique LP:14798 maximal cliques distribution{7:4851,8:2058,9:3430,10:1715,11:1029,12:686,13:686,16:343}, max clique16; row-fibre m_x∈[0,15], Σ_{x∈C}m_x≤15 valid for independent S in G⊠G (union of selected columns in clique rows independent in G); LP upper321.5625; MILP120s time limit incumbent m-sum310 counts0:52,1:272,2:19, solver dual upper320,gap.03226; best rowfibre upper320 far above225 and299; relaxation too weak, m-values not realizable row fibres; no alpha≤225/299 proof.
- `theta upper`: Pod S root PHASE14_RESULTS17:27:28: w4 current corrected theta/theta'=17.30745617218...; current w4 JSON S_size field still typo81 should be80 (only D4 distinct images including0=81); flagged typo not used; earlier buggy draft theta'6797.59 retracted/removed. theta(G²)=299.548039152 floor299; θ'(G²)=θ(G²) no Schrijver improvement; inertia43705/Hoffman20048 useless. G² 117649 vertices degree6400.
- `scope`: No new Q_H² independent set >225 found; no claim new bigger code certified; best upper299 from theta² (integer299), exact alpha(G²) OPEN [225,299]; target≥300 impossible since theta²<300; rowfibre upper320 useless; theta-tightness Θ(Q_H)=θ(Q_H)/all-n proof OPEN; no new C7 lower beyond3.201 below carried; no Θ(C7) proof.

**Exact checks/outcomes:**
- product225 zero conflicts lift11025 rate3.201085873 same; no >225 found (heuristic partial)
- theta²=299.548→alpha≤299; exact open[225,299]; target≥300 impossible
- rowfibre upper320 far too weak; theta'=theta no Schrijver; initial w4 bug corrected

**Verdict:** OPEN/PARTIAL/NEGATIVE: no new code>225; exact alpha(Q_H²) open[225,299]; theta upper299 no improvement; rowfibre weak; no theta-tightness proof
**Proof gaps:** exact alpha(G²) unknown (heuristic only, upper299); theta-tightness all-n open; no new C7 rate; no corridor movement
**Prior art:** Pod S phase14; theta/tensor product classic; wildcard m4 Q_H²
**Receipts:** .../pod_s_spectral/w2_code_search/outputs/02_search_result.json; .../pod_s_spectral/w1_rowfibre_cover/outputs/01_rowfibre_cliques_lp.json; .../pod_s_spectral/w3_structural_codes/outputs/01_structural_analysis.json; .../pod_s_spectral/w4_upper_bounds/outputs/01_theta_prime.json

## P14-CARRIED-ALPHA-M4 — VALID CARRIED FINITE THEOREM/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(Q_H²)=21, m4 alpha exact state, alpha(C7^4) record, theta status.

**Checks:**
- `alpha`: alpha(Q_H²)=21 exact finite Phase9 carried (my independent binary normalized MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. Phase13 m4 exact: (1,1,2,3)=15,(1,1,1,3)=15,(1,1,1,2)=15,(0,1,2,3)=14,(1,1,2,2)=14,(0,1,1,3)=14,(0,0,1,2)=10; (0,1,1,2) 14<=alpha<=15. 1122 exact via w3 kOptimal14 347.4s; my no16_0112 independent confirmed alpha0112<=15 with lower14.
- `records`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); 108 NEVER upper; Phase12 stale upper15 via108 retracted. theta(Q)=5.216754752740535 open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound.
- `podT`: No Pod T phase14 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaQH2=21 carried; m4 state as Phase13 exact; alphaC74 only[108,112] never108 upper
- theta(Q),theta-tightness,Theta(C7) open; no Pod T

**Verdict:** VALID CARRIED FINITE THEOREM/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE13_SYNTHESIS.md

## P14-PRIOR-ART-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior art/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Sequential chain-rule conditional entropy and min-entropy with fixed collision φ(C) standard information theory; Q_H² product/row-fibre relaxation/search internal; Lovasz/Schrijver theta classical; no new external prior hit found.
- `hygiene`: Pod V w1 row_entropy_phase14_audit initial broken Ephi=inf and wrong target at17:26:11; later fixed17:26:59 matches pilot (Ephi .46581743 etc); cite fixed output. Pod S w4 first 01_theta_prime.json had S_size81=degree+1 and theta_prime6797.59 inconsistent; w5 audit rejected; corrected current theta=theta'=17.307456; initial bug do not use. Pod S w3 wrote maxsets_sample.npy binary phase14; Pod S w2 likely .npy witnesses; binary hygiene flags (no .npy from me). Pod E w1 transient sequential_chain weird m=1.80 early, later corrected file/read w4 proper .3014; final values reliable. Pod E w5 harness / Pod V w2/w4 audits agree. Phase14 root results docs absent at final poll; worker outputs present; no Pod A/T phase14 dirs; no pycache from me. ROOT CORRECTIONS 17:27-28: Pod E root flags w4 S65 outlier wrong weights; cite w1/w2/w5 .43965000 not .42944103. Pod S root: w4 current theta corrected but S_size field81 typo should80; earlier theta'6797.59 draft retracted. Pod E root phi>=1−C negative at H (−.037884) so cannot prove. Root docs both present at17:27:28/17:27:58; Pod V root not polled.

**Exact checks/outcomes:**
- prior standard/internal
- hygiene flags: w1 initial audit bug fixed; w4 theta_prime initial bug corrected; .npy binaries; root docs absent at poll
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase14.txt

## Summary JSON
```json
{
 "n_candidates": 4,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207 and Theta(C7) open. Sequential scalar collision bound Rphi: identity valid; all known tested points positive, no counterexample. Pod E w4 21 rows min Rphi+.15249066 at H n3 u1 (Ephi.60252771,target.45003705); Pod E w2 76 points any_R_le0 False min same+.152490663; Pod V w2 independent pilot matches lead, Pod V w4 audit; my independent check uniform n1 Rphi.7399328911,p1 n1 .3279569322 matches; product scaling additive Rphi(H\u00d7H)=2Rphi(H)=.30498133; no negative/Rphi\u22640; no uniform c>0 proof; no TRMI proof. m4 Q_H\u00b2 rep(1,1,2,3): alphaG=15 exact thetaG=17.307456172184565; thetaG\u00b2=299.548039152 => alpha(G\u00b2)<=299; product A\u00d7A225 zero conflicts lift11025 words C7^8 rate3.201085873 same below carried lower3.258840745; Pod S w2 search best225 no gain>225 (partial110s heuristic); w3 structural no>225; w1 rowfibre clique LP all14798 max cliques upper321.5625, MILP120s incumbent310 solver dual upper320 gap.03226; upper320 too weak far above225/299 and m-values not realizable row fibres; exact alpha(G\u00b2) open[225,299]; target\u2265300 impossible because theta\u00b2<300; w4 theta'=theta no Schrijver improvement (initial S_size81/theta'6797.59 bug rejected by w5, corrected). theta-tightness no proof. Carried alpha(Q_H\u00b2)=21; m4 exact state:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10,0112 in{14,15}; alpha(C7^4) only108\u2264alpha\u2264112(Lean114), never108 upper. No Pod T phase14. Hygiene: Pod V w1 initial row audit broken later fixed; w4 initial theta_prime bug corrected; Pod S .npy binaries flagged; root docs absent at poll. No complete proof. ROOT CORRECTIONS: Pod E root PHASE14_RESULTS17:27:58 flags w4 S65 .42944103 as outlier wrong support/weights; w1/w2/w5 exact S65 Rphi+.43965000 (m.02876547253323668,Ephi.70813756,target.26848756); all-positive/min unaffected; phi>=1\u2212C too weak at H (\u2212.037884); R\u00e9nyi2 R2 min+.081251 H u1 still unproved. Pod S root17:27:28 present: no code\u2265226; product225 best; exact \u03b1(G\u00b2) open[225,299]; w4 \u03b8'=\u03b8 accepted; current S_size field81 typo should80; earlier \u03b8'6797.59 draft retracted; G\u00b2 degree6400.",
 "key_findings": [
  "sequential Rphi positive all known points (min+.15249066 H n3 u1), no counterexample; no uniform proof",
  "m4 Q_H\u00b2 no code>225 found; product225/lift11025 rate3.201085873; upper theta\u00b2299.548 floor299; exact alpha open[225,299]",
  "rowfibre clique LP321.56/MILP time-limited upper320 too weak; theta'=theta no Schrijver improvement",
  "alpha(Q_H\u00b2)=21 carried; m4 exact phase13 state; alphaC74 only[108,112], never108 upper; theta open",
  "hygiene w1 audit fixed, w4 theta bug corrected, .npy flags; no Pod T",
  "ROOT CORRECTIONS: w4 S65 outlier\u2192true .43965000; phi\u22651\u2212C fails at H (\u2212.037884); R2 min+.081251 unproved; Pod S root confirms no code\u2265226, \u03b1G\u00b2 open[225,299], S_size81 typo, earlier \u03b8' bug retracted"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/sequential_phi_check.txt",
  "outputs/prior_art_phase14.txt"
 ]
}
```
