# c7-v-w5 Phase-37 submission — P9 mixtures m=θ^-9 constant, no convexity theorem; only2/66 pair scans interiors above endpoints; no drop below n9/≤0; w1 mixture endpoints invalid artifact; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Convex mixture of n9 face crystals p=Σλ_jp_j stays in P9; Wp_j=θ^-9 1 ⇒ m=p^TWp=θ^-9 constant and p_i^TWp_j=θ^-9 all pairs (Z0=Nθ^-9=2.41597735261586); exact row μ_kx(d)=W_d1_{x+d∈H_k}/Z0 probability all x, mixture row Σλμ, X dist p_x=Σλ1/N; H−L≥.882103906111; four support types≤3 remain. No convexity/concavity theorem for R2/Rphi: C_i nonlinear, target rational, R_J/Rfull negative at endpoints; same-H coset interiors above not proof distinct-K. Completed valid distinct-crystal mixture evaluations find NO value below n9 R2 .006290758767 or Rphi .429682791149 and NO R2/Rphi≤0: w2 12 crystals but only2/66 pairs dense t-grid: n9best–n9Rphimin interiors strongly above endpoints t.1 .304424/.774439,t.5 .939978/1.256520,t.9 .577470/.793072; min R2 t0 .006290758767,min Rphi t1 .429682791149; n9best–greedy interiors above min both t0; any_pair_R2≤0 False,any_pair_Rphi≤0 False,any_below_n9 False. w4 endpoints only4 crystals. Pod S w4 single-coset3078 tested: bestR2 .006311023>baseline,bestRphi .516487097>baseline,lower_R2_count0,lower_phi_count0,improvement[]; Pod S w2 same-H cosets343 evals bestI baseline. Full simplex/SLSQP/projected/multiweight NOT completed;10/12 crystals unscanned; no proof mixtures cannot beat vertices; no counterexample. Pod E w1 mixture_n9 endpoint values INVALID artifact: R_J−23.03,R2 8.294,Rphi11.523,HminusL12.37 (endpoint0) and R_J−24.708,R2 14.010,Rphi15.058(endpoint1) impossible vs true baselines .006291/.516432/.882104 and .261451/.429683; root E confirms w1 evaluator missing; updated script no corrected JSON; discard. Pod S w3 'm may include cross terms' misleading—cross terms fixedθ^-9,m constant; Pod E w3 correct. R_J/Rfull positivity already refuted; noΘ; alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T; root E20:16:05 present,root S absent poll.


## P37-MIXTURE-FACE-THEORY — VALID THEORY: convex face closure/m=θ^-9 constant/row law/entropy gap valid; no Jensen convexity theorem either way; Pod S 'cross terms may' should be read as fixed θ^-9

**Pod:** Pod E w3, Pod S w3, Pod V + my audit  
**Claim:** Convex mixtures of distinct n9 crystals: P9 closure, m/cross identities, row law, Jensen/convexity direction.

**Checks:**
- `identities`: P9={p≥0,sum1,Wp=θ^-9 1} convex; every uniform coset crystal p_j=1/N on H_j=K_j⊥,N=117649,lies in P9 with Wp_j=θ^-9 1. For p=Σλ_jp_j: Wp=θ^-9 1, m=p^TWp=θ^-9 CONSTANT; cross p_i^TWp_j=θ^-9 for all pairs (not free cross terms); Z0=Nθ^-9=2.41597735261586. Exact shift-weight row for every x and component k: μ_{k,x}(d)=W_d 1_{x+d∈H_k}/Z0 over d∈D9 is a probability (sum=Z0/Z0=1); mixture K_x(x+d)=Σλ_kμ_{k,x}(d); X distribution p_x=Σλ_k1_{x∈H_k}/N. Entropy concavity H(p)≥ΣλH(p_j)=lnN ⇒ H−L≥.882103906111 (equality only same H/coset). Support next symbols still{−1,0,1},size≤3; four centered types remain.
- `convexity`: C_i(x)=Σ_sym P_i(sym|x)^2 nonlinear quadratic/rational inλ and prefix conditionals depend on mixed rows; target rational; φ concave but C nonlinear. NO general convexity/concavity theorem for R2 or Rphi along distinct-crystal mixtures; same-H coset Phase31 interiors above vertices is empirical not theorem. R_J (Jensen-before-log) and Rfull fail positivity at endpoints (n9best RJ−.020822570,Rfull+.003175785; n9Rphimin RJ+.202629573,Rfull−.047144443); mixing could in principle reduce Jensen gaps/lower R2 or raise target; no proof either way; no monotonicity.
- `notes`: Pod S w3 phrase 'energy m may include cross terms' is misleading: cross terms p_i^TWp_j are fixed θ^-9 so m=θ^-9 identically; no free cross coefficient. Pod E w3 derivation is correct.

**Exact checks/outcomes:**
- P9 convex; Wp=θ^-9 1 for all mixture ⇒ m=p^TWp=θ^-9 and p_i^TWp_j=θ^-9 all pairs; Z0=Nθ^-9=2.415977352616
- row μ_kx(d)=W_d1_{x+d∈Hk}/Z0 probability all x; mixture row Σλμ, X dist p_x=Σλ1/N; H−L≥.882103911
- C_i nonlinear; no convexity/concavity theorem for R2/Rphi; R_J/Rfull endpoints fail; same-H coset interiors above not proof for distinct K

**Verdict:** VALID THEORY: convex face closure/m=θ^-9 constant/row law/entropy gap valid; no Jensen convexity theorem either way; Pod S 'cross terms may' should be read as fixed θ^-9
**Proof gaps:** no convexity/concavity proof; no mixture minimum proof; no Θ
**Prior art:** convex face/row-mixture/Jensen standard; internal Phase37
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_s_spectral/w3_mixture_theory/README.md

## P37-MIXTURE-SEARCH-NEG — VALID NEGATIVE/PARTIAL: completed distinct-crystal mixture evaluations find no drop below n9 or ≤0; 2/66 pairs only, full simplex incomplete; no counterexample; no proof

**Pod:** Pod E w2/w4, Pod S w2/w4, Pod V + my audit  
**Claim:** Distinct n9 crystal mixture evaluator/scans: any value below n9 R2 .006290758767/Rphi .429682791149 or ≤0.

**Checks:**
- `w2`: Pod E w2 assembled12 n9 crystals but pair_scans ONLY2/66 pairs, t grid0..1 step.1 (no multiweight/SLSQP/projected): (a) n9best–n9Rphimin: t0 R2.006290758767,Rphi.516431574789,RJ−.0208225700997; t.1 .304424063467/.774439266506; t.2 .549098964373/.960169?; t.5 .939978/.1.256520; t.9 .577470/.793072; t1 R2.261451487651,Rphi.429682791149,RJ.202629573138; interiors strongly ABOVE endpoints; min R2 at t0, min Rphi at t1. (b) n9best–n9scan_greedy_1 (R2.424640/Rphi.680415): interiors above; t.1 .303102/.776831; t.5 .988372/1.299495; t.9 .688088/1.002556; t1 .424640/.680415; min both at t0 n9best. Summary any_pair_R2_le_0 False,any_pair_Rphi_le_0 False,any_below_n9_R2 False,any_below_n9_Rphi False. Other10 crystals unscanned.
- `w4`: Pod E w4 only endpoints verified4 crystals: n9best R2.006290758767/Rphi.516431574789; n9Rphimin .261451487651/.429682791149; n9_phi_local_444148 .266929029979/.444148282248; n9_R2_improved_118952 .118952243392/.529604242087; hitting true; no mixture evaluator/search/minima claim.
- `podS`: Pod S w4 single-coset scan3078 tested: best_R2 support[0,154] weights[.99999,1e−5]: R2.006311023178,Rphi.516542618228,RJ−.020803743136,Rfull.003184166329; best_Rphi support[0,193]: R2.006325159338,Rphi.516487096770; lower_R2_count0,lower_phi_count0,improvement_candidates[]; all above n9best baselines. Pod S w2 cosets_search log 343 evals bestI R2.006290758767102167,Rphi.5164315747914952 weights{0:1.0}; no improve (same-H coset scan). Pod S w2/w4 more searches pending at poll.
- `scope`: Completed valid mixture evaluations (2/66 w2 edge scans, single-coset scans, w4 endpoints) find NO value below n9 R2 .006290758767 or Rphi .429682791149 and NO R2/Rphi≤0. Full simplex/SLSQP/projected optimization NOT completed;12 crystals mostly unscanned; no proof mixtures cannot beat vertices; no R2/Rphi counterexample; noΘ.

**Exact checks/outcomes:**
- w2 2/66 pairs dense t-grid: interiors strongly above; min R2 t0 .006290758767,min Rphi t1 .429682791149; any_pair/below n9 all False; other10 crystals unscanned
- w4 endpoints only4 crystals; Pod S w4 single-coset3078 best R2.006311023>baseline,bestRphi.516487097>baseline,lower counts0
- Pod S w2 same-H cosets343 evals bestI baseline; no below/negative found; full simplex/SLSQP incomplete/no proof

**Verdict:** VALID NEGATIVE/PARTIAL: completed distinct-crystal mixture evaluations find no drop below n9 or ≤0; 2/66 pairs only, full simplex incomplete; no counterexample; no proof
**Proof gaps:** coverage partial2/66 pairs,multiweight/SLSQP missing;Pod S pending;float64;no convexity theorem;noΘ
**Prior art:** convex mixture/trie evaluator standard; internal Phase37
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_mix_search.json; .../pod_s_spectral/w4_other_P9/outputs/02_single_coset_scan.json

## P37-W1-ENDPOINT-ARTIFACT — REFUTED/INVALID ARTIFACT: w1 mixture_n9 endpoint values grossly wrong (impossible above true baselines); do not use; no valid w1 mixture claim

**Pod:** Pod E w1, Pod V + my audit  
**Claim:** Pod E w1 mixture_n9 exact evaluator endpoint/pair values.

**Checks:**
- `observed`: pod_e_entropy/members/c7-e-w1/outputs/mixture_n9.json endpoint0(t=0 n9best): total_mass1.0000000000000007,R_J=−23.03231159822515,R2=8.294240258503153,R_phi=11.523184591487272,HminusL=12.366911572419992,C_full.1915275531742884,Ea2.8012439555457207,target1.6495478150368077; endpoint1(t=1 n9Rphimin): R_J−24.70759628988341,R2=14.010305686899427,R_phi=15.05785041789803. These are impossible for uniform Kperp baseline: true n9best R_J−.0208225700997,R2.006290758767,Rphi.516431574789,H−L.882103906111; true n9Rphimin R2.261451488,Rphi.429682791,RJ.202629573. w1 values exceed possible entropy sums (e.g. sum E[−lnC_i] ~ Rphi+target ~11.5 vs true ~2.2) — normalization/conditional weighting bug in w1 evaluator.
- `status`: Root E PHASE37_RESULTS explicitly says w1 exact mixture evaluator/2-way scans missing/incomplete; w1 script timestamp updated20:16:06 after old output but no corrected mixture_n9 JSON at poll; do not use w1 endpoint/pair numbers; w2/Pod S/w4 valid endpoint values supersede.

**Exact checks/outcomes:**
- w1 endpoint0 R_J−23.03,R2 8.294,Rphi11.523,H−L12.37 vs true .00629,.516,.882 — invalid artifact
- w1 endpoint1 R2 14.010,Rphi15.058 vs true .261,.4297; root E confirms w1 evaluator missing
- script updated after output but no corrected JSON; discard w1 mixture values; valid w2/w4/PodS values used

**Verdict:** REFUTED/INVALID ARTIFACT: w1 mixture_n9 endpoint values grossly wrong (impossible above true baselines); do not use; no valid w1 mixture claim
**Proof gaps:** w1 evaluator bug unlocatable/fix no corrected output poll; only invalid old output
**Prior art:** trie mixture evaluator standard but implementation artifact; internal Phase37
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/mixture_n9.json; .../pod_e_entropy/PHASE37_RESULTS.md

## P37-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P21;R2/Rphi positive tested incl n21;n21 min R2 synthesis .050201623218 at n12bestR2⊕n9bestR2,minRphi1.011856245252; n9 bestR2 .006290758767 and global Rphi .429682791149 unchanged. Mixtures tested2/66 pairs/single-coset no drop;w1 invalid artifact;no full simplex; Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 not uniform. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested incl n21;mixtures no drop;n9 minima unchanged;G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no convexity/mixture proof;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE36_SYNTHESIS.md

## P37-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Convex P9 face mixtures, row mixture law/Jensen, same-H coset simplex Phase31, distinct-K mixture optimization standard; internal Phase37; no external prior hit.
- `hygiene`: Pod E w1 mixture_n9 endpoints invalid gross artifact (R2 8.294/14.010 vs true .00629/.26145); root E confirms w1 evaluator missing; script updated after output no corrected JSON; discard. Pod E w2 only2/66 pairs scanned; other10 crystals not scanned; no multiweight/SLSQP/projected; root E states full simplex incomplete. Pod E w4 endpoints only4 crystals. Pod S w4 single-coset scan bestR2 .006311023>baseline, bestRphi .516487097>baseline,lower counts0; Pod S w2 cosets343 evals baseline/no improve. Pod S w3 phrase m may include cross terms misleading: cross terms fixed p_i^TWp_j=θ^-9 ⇒ m=θ^-9 constant (Pod E w3 correct); not a free cross parameter or extra degree. Root E20:16:05 present,root S absent poll; Pod S w2/w4 more pending;no Pod T;binary npys prior flagged;no npy from me;no pycache.

**Exact checks/outcomes:**
- prior standard/internal;w1 invalid artifact;w2 only2/66 pairs;w4 endpoints only;Pod S pending;m constant cross fixed;roots E present,S absent
- no R2/Rphi≤0;no mixture drop found;no convexity proof;no all-n proof;no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase37.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Convex mixture of n9 face crystals p=\u03a3\u03bb_jp_j stays in P9; Wp_j=\u03b8^-9 1 \u21d2 m=p^TWp=\u03b8^-9 constant and p_i^TWp_j=\u03b8^-9 all pairs (Z0=N\u03b8^-9=2.41597735261586); exact row \u03bc_kx(d)=W_d1_{x+d\u2208H_k}/Z0 probability all x, mixture row \u03a3\u03bb\u03bc, X dist p_x=\u03a3\u03bb1/N; H\u2212L\u2265.882103906111; four support types\u22643 remain. No convexity/concavity theorem for R2/Rphi: C_i nonlinear, target rational, R_J/Rfull negative at endpoints; same-H coset interiors above not proof distinct-K. Completed valid distinct-crystal mixture evaluations find NO value below n9 R2 .006290758767 or Rphi .429682791149 and NO R2/Rphi\u22640: w2 12 crystals but only2/66 pairs dense t-grid: n9best\u2013n9Rphimin interiors strongly above endpoints t.1 .304424/.774439,t.5 .939978/1.256520,t.9 .577470/.793072; min R2 t0 .006290758767,min Rphi t1 .429682791149; n9best\u2013greedy interiors above min both t0; any_pair_R2\u22640 False,any_pair_Rphi\u22640 False,any_below_n9 False. w4 endpoints only4 crystals. Pod S w4 single-coset3078 tested: bestR2 .006311023>baseline,bestRphi .516487097>baseline,lower_R2_count0,lower_phi_count0,improvement[]; Pod S w2 same-H cosets343 evals bestI baseline. Full simplex/SLSQP/projected/multiweight NOT completed;10/12 crystals unscanned; no proof mixtures cannot beat vertices; no counterexample. Pod E w1 mixture_n9 endpoint values INVALID artifact: R_J\u221223.03,R2 8.294,Rphi11.523,HminusL12.37 (endpoint0) and R_J\u221224.708,R2 14.010,Rphi15.058(endpoint1) impossible vs true baselines .006291/.516432/.882104 and .261451/.429683; root E confirms w1 evaluator missing; updated script no corrected JSON; discard. Pod S w3 'm may include cross terms' misleading\u2014cross terms fixed\u03b8^-9,m constant; Pod E w3 correct. R_J/Rfull positivity already refuted; no\u0398; alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T; root E20:16:05 present,root S absent poll.",
 "key_findings": [
  "P9 convex;m=\u03b8^-9 constant,p_i^TWp_j=\u03b8^-9 all pairs;exact row \u03bc=W_d1/Z0 probability all x;H\u2212L\u2265.882103911;support\u22643/four types",
  "no convexity/concavity theorem for R2/Rphi;C_i nonlinear,target rational,R_J/Rfull fail endpoints;same-H evidence not theorem",
  "w2 only2/66 pairs dense grid interiors above endpoints;min R2 t0.006290758767,minRphi t1.429682791149;no below n9/no\u22640;full simplex incomplete",
  "Pod S w4 single-coset3078 bestR2.006311023,bestRphi.516487097 above baseline,lower counts0;Pod S w2 cosets343 baseline;no drop",
  "w1 mixture_n9 endpoints impossible R2 8.294/14.010,Rphi11.52/15.06 \u2192 invalid artifact discard;root E confirms;no uniform proof/counterexample;no\u0398;alphaC74 only[108,112]never108 upper;no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase37.txt"
 ]
}
```
