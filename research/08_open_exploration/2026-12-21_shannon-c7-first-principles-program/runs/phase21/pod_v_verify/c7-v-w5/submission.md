# c7-v-w5 Phase-21 submission — full586 Handelman sample Farkas verified (numerical obstruction only); no SOS/global certificate; Q>0 sampled; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase21 actual full586 degree≤3 Handelman orbit-sum sample LP on140 positive P3 points: rank137; HiGHS primal infeasible status2/model8; Farkas y q.y=-.001307884884198529,min A^Ty=-8.673617379884035e-19,max .0059368; rounded y/1000 q.y=-.0012239837042946622,min A^Ty=+1.1843951790732696e-09; my independent np.load audit reproduces; primal still infeasible rhs+1e−6; Pod V w2/w4 agree. w1 independent180 samples infeasible rank137 Farkas min_bTy−.00283555,minATy−1.73e−18; w2 degree2 22-var39 samples infeasible Farkas−.869527,minMTy−3.9e−18. Meaning: assuming accurate A/q floats, finite-sample Farkas rules out any global degree≤3 Handelman representation of Q_C0* by nonnegative orbit-sum monomial coefficients at C0*=.40488175 (would have to match these actual positive P3 samples). It is NOT proof Q<0/no global positivity and NOT an exact rational/PSD/SOS certificate; no degree4/higher or denominator/multiplier variants; no global primal/dual SDP gap. Solver artifacts: lead300 LP status4 HiGHS15 model Unknown/primal Infeasible not certificate; w1 restricted41-var LP infeasible on300+150 off-simplex random affine hull points (rank21<41) is not a P3 Handelman test/Q<0 evidence. w2 README q stale[.0022247,~.85] vs actual full586 q[1.2514463,1.2658223]. Q known values positive; SLSQP H .002224761133 stationary, uniform .856718 stationary, random vertex1 .492947→.270833254>H; random2/mix not completed; no Q<0; H first-order tangent min+2.5146266578 only; no full Hessian/global/B&B. c_H=.027083737/mixture corrections carried (Rfull.40320162>c_H; c_cap.01915 retracted); Bellman finite-DAG roots≤1 at c_H, H/HxH saturation1; four bounds positive tested; Rfull valid/not ordered R2. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; theta open; no Pod T. Root S absent poll; only Pod S/V dirs. No complete proof.


## P21-HANDELMAN-LP — VALID NEGATIVE/NUMERICAL OBSTRUCTION: degree≤3 Handelman orbit-sum sample LP infeasible with robust Farkas dual (independently verified); does NOT prove Q<0 or rule out SOS/higher degree; no certificate/global proof

**Pod:** Pod S lead/w1/w2/w4/w5 + Pod V w2/w4 + my independent Farkas audit  
**Claim:** Actual degree≤3 Handelman/SOS LP/certificate/dual claims for Q_C0*≥0 on P3: primal feasibility, Farkas dual validity, solver artifacts, interpretation.

**Checks:**
- `sample_Farkas`: Full586 orbit-sum basis on140 sampled positive P3 points: A 140x586 rank137; q=L(p) range[1.2514463017588375,1.2658222974420497]; HiGHS primal infeasible status2 model8; Farkas y q.y=-.001307884884198529,min A^Ty=-8.673617379884035e-19,max A^Ty=.0059368; rounded y_num/1000 q.y=-.0012239837042946622,min A^Ty=+1.1843951790732696e-09 robust. My independent np.load audit outputs/handelman_farkas_audit.txt: q.y/min and infeasibility reproduced; rhs+1e-10/1e−8/1e−6 still infeasible; rank A137=rank[A q]. Pod V w2 260 check same. w1 independent180 samples full586 LP infeasible rank137 Farkas min_bTy=-.00283555482684505,minATy=-1.734723475976807e-18,y_norm11.8259 (42.38s). Degree2 22 vars39 samples LP infeasible Farkas q.y=-.8695269575618346,minMTy≈-3.9e−18 |y|≤1.
- `interpretation`: Any global c≥0 degree≤3 orbit-sum representation of Q_C0* on P3 would have to match all sampled positive P3 points; hence assuming A/q accurate, Farkas on samples is a robust numerical obstruction to existence of such degree≤3 Handelman monomial/orbit-sum certificate at C0*=.40488175. It is NOT a counterexample Q<0 (q values >0 sampled) and NOT a proof of global nonnegativity; it does not rule out SOS/Gram, degree4+, rational/interval refinements, non-orbit-sum/denominator or other C0 variants. No PSD/SOS SDP run, no PSD matrices, no exact rational certificate, no global primal/dual gap.
- `artifact_caveats`: Lead300 sample LP returned status4 HiGHS15 model_status Unknown/primal Infeasible -> solver artifact not certificate; ignore as proof. w1 restricted41-var LP (const+deg2+diag p_i^3+ordered p_j^2p_i; rank21<41) infeasible on300 train/150 test random affine hull pH+Bz points that are not constrained p>=0 (off-simplex); not a valid Handelman test on P3 and not evidence Q<0; only full586 Farkas on actual positive P3 points is meaningful. w2 README q range [.0022247,~.85] is stale (actual sample q1.2514-1.2658); q positive. w2 full586 files .npy binary; w4 orbit member gz JSON22.9MB; hygiene flag.
- `scope`: Degree≤3 orbit-sum sample obstruction only; Q_C0* exact identity/known values positive; H first-order tangent min+2.5146266578 not global proof; no Q<0; no SOS/Handelman proof/counterexample; no Theta claim.

**Exact checks/outcomes:**
- 140-sample full586 Farkas independently reproduced q.y-.0013078849,minA^Ty-8.67e−19; rounded y robust+1.18e−9; primal infeasible incl rhs+1e−6
- w1 180 samples Farkas-.00283555; degree2 Farkas-.869527; lead300 status4 unknown ignored; w1 restricted41 off-face not evidence
- interpretation: numerical sampled obstruction to degree3 orbit-sum Handelman, not positivity/Q<0 proof; no exact rational/PSD/SOS/global dual gap

**Verdict:** VALID NEGATIVE/NUMERICAL OBSTRUCTION: degree≤3 Handelman orbit-sum sample LP infeasible with robust Farkas dual (independently verified); does NOT prove Q<0 or rule out SOS/higher degree; no certificate/global proof
**Proof gaps:** no exact rational/interval certificate; sample floats; restricted41 off-simplex; lead300 solver artifact; no PSD/SOS/dual gap; degree4/higher not tested; no counterexample Q<0
**Prior art:** Handelman/SOS classical; Burnside orbits; HiGHS Farkas standard; internal
**Receipts:** outputs/handelman_farkas_audit.txt; .../pod_s_spectral/w2_gram_or_dual/outputs/02_handelman586.json; .../pod_s_spectral/w2_gram_or_dual/outputs/03_farkas_round.json; .../pod_s_spectral/w1_handelman_assemble/outputs/02_full586_lp.json

## P21-Q-SEARCH — VALID NEGATIVE/NUMERIC: no Q<0 found; H first-order only and sampled min; global Q>=0 OPEN; no counterexample

**Pod:** Pod S w3 + Pod V audits + my audit  
**Claim:** Counterexample/separating direction/first-order/global Q_C0*<0 search on P3/n6.

**Checks:**
- `results`: Known Q at C0*: H .002224761133,p_outer .002224761133,HxH .150591718695,uniform3 .85671836349,p1 .013350214758,p2 .161684483225,p1³ .607570691353,p1⊗p2 .463269210799,uniform6 .03989162; all positive. H first-order tangent LP min∇Q·d=+2.514626657775>0 HiGHS optimal residual~7e−13 (Phase20/w3). w3 SLSQP at C0*: H start stays H .002224761133 success nit5 minp0 Rfull.08125121; uniform stationary .85671836349 nit1 minp.002915; random vertex1 start .492947→.2708332542 nit20 minp0 Ares2.5e−13 Rfull.276956279; random vertex2/mix not completed. No Q<0 found; no separating direction; H remains sampled min; one infeasible diverged SLSQP ignored in Phase20. No full Hessian/global B&B/SOS certificate; first-order/local/random evidence only. No p_outer/n6 negative; C_full for n6 mix nonproduct Phase20 corrected .1998856 etc; not relevant Q negative.
- `scope`: No counterexample Q_C0*<0; no global proof Q>=0; w3/Qsearch not claim proof. R_full positivity separate; Q tangent lower bound valid. No Theta.

**Exact checks/outcomes:**
- Q known positive min H/p_outer .00222476; SLSQP H stationary, uniform stationary, random vertex descends .492947→.270833>H; no negative
- first-order H min+2.51462666; no full Hessian/global/B&B; no Q<0 separating direction

**Verdict:** VALID NEGATIVE/NUMERIC: no Q<0 found; H first-order only and sampled min; global Q>=0 OPEN; no counterexample
**Proof gaps:** no global second-order/B&B/SOS proof; no separating direction; n6/nonproduct full scan absent
**Prior art:** -ln tangent/H local optimization internal
**Receipts:** .../pod_s_spectral/w3_counterexample_check/outputs/01_phase21_summary.json; .../pod_s_spectral/w3_counterexample_check/outputs/02_slsqp.json

## P21-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status, four bounds and corrected c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `bounds`: Rphi/R2/RJ/Rfull positive tested; H u1 Rphi.15249066,R2=RJ=Rfull.08125121; HxH .30498133/.16250242. Correct mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H; c_H=.027083737 remains tightest tested; c_cap=.01914983 retracted; H/HxH Bellman roots saturate1; Rfull valid, not ordered vs R2 in general; normalized Phase18 example valid; raw4.439 invalid.
- `podT`: No Pod T phase21 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- four bounds positive; c_H stands, c_cap retracted; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE20_SYNTHESIS.md

## P21-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Handelman/SOS representation theorems, Farkas lemma, orbit/Burnside counts, HiGHS LP solver standard; internal Phase21 full586 orbit data; no external prior hit; no complete proof.
- `hygiene`: w4 orbit counts verified [1,1,20,564], size sums raw degree0..3 [1,343,58996,6784540] cumulative6843880; gz member file22.9MB binary-ish; w2 full586 saved handel586_A140.npy/q140.npy/c maybe binary .npy; w3 saved slsqp_best.npy and d_H.npy earlier; binary hygiene flags (no npy from me; read only). w2 README q range stale [.0022247,~.85] vs actual[1.2514463,1.2658223] for full586 sample. w1 restricted41-var infeasible on off-simplex random affine hull points; not evidence Q<0/P3; lead300 LP status4 HiGHS15 solver artifact, not certificate. Full586 Farkas robust and independently verified by me and Pod V w2/w4. w5 audit earlier incomplete (before outputs) and Phase21 w5 may not rerun; check final. Pod S root absent at poll; only Pod S/V dirs (no Pod E/T). No pycache from me.
- `correction`: No overclaim: full586 sample Farkas is numerical sampled obstruction to degree3 orbit-sum Handelman certificate; NOT Q<0 or global nonnegativity proof; no PSD/SOS/dual gap. w2 README updated caveats; root should not call it proof/counterexample. c_H/mixture corrections carried.

**Exact checks/outcomes:**
- prior standard/internal; binary npy/gz hygiene; w2 q range stale; restricted41/lead300 artifacts; full586 Farkas robust independent
- no certificate/global proof/counterexample Q<0; no Pod E/T; roots absent poll
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase21.txt

## Summary JSON
```json
{
 "n_candidates": 4,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase21 actual full586 degree\u22643 Handelman orbit-sum sample LP on140 positive P3 points: rank137; HiGHS primal infeasible status2/model8; Farkas y q.y=-.001307884884198529,min A^Ty=-8.673617379884035e-19,max .0059368; rounded y/1000 q.y=-.0012239837042946622,min A^Ty=+1.1843951790732696e-09; my independent np.load audit reproduces; primal still infeasible rhs+1e\u22126; Pod V w2/w4 agree. w1 independent180 samples infeasible rank137 Farkas min_bTy\u2212.00283555,minATy\u22121.73e\u221218; w2 degree2 22-var39 samples infeasible Farkas\u2212.869527,minMTy\u22123.9e\u221218. Meaning: assuming accurate A/q floats, finite-sample Farkas rules out any global degree\u22643 Handelman representation of Q_C0* by nonnegative orbit-sum monomial coefficients at C0*=.40488175 (would have to match these actual positive P3 samples). It is NOT proof Q<0/no global positivity and NOT an exact rational/PSD/SOS certificate; no degree4/higher or denominator/multiplier variants; no global primal/dual SDP gap. Solver artifacts: lead300 LP status4 HiGHS15 model Unknown/primal Infeasible not certificate; w1 restricted41-var LP infeasible on300+150 off-simplex random affine hull points (rank21<41) is not a P3 Handelman test/Q<0 evidence. w2 README q stale[.0022247,~.85] vs actual full586 q[1.2514463,1.2658223]. Q known values positive; SLSQP H .002224761133 stationary, uniform .856718 stationary, random vertex1 .492947\u2192.270833254>H; random2/mix not completed; no Q<0; H first-order tangent min+2.5146266578 only; no full Hessian/global/B&B. c_H=.027083737/mixture corrections carried (Rfull.40320162>c_H; c_cap.01915 retracted); Bellman finite-DAG roots\u22641 at c_H, H/HxH saturation1; four bounds positive tested; Rfull valid/not ordered R2. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; theta open; no Pod T. Root S absent poll; only Pod S/V dirs. No complete proof.",
 "key_findings": [
  "full586 586-orbit degree3 Handelman sample LP infeasible; Farkas q.y\u2212.001307884884,minA^Ty\u22128.67e\u221219; rounded robust+1.18e\u22129; independent verified; w1 180 infeasible; degree2\u2212.869527",
  "interpretation: sampled numerical obstruction to degree3 orbit-sum Handelman at C0*, NOT Q<0/global nonnegativity proof/exact rational/PSD/SOS; no degree4/higher",
  "w1 restricted41 off-simplex not evidence; lead300 status4 solver artifact; w2 README q range stale; no PSD/SOS/dual gap",
  "Q no negative; H first-order min+2.51462666 only; SLSQP random vertex>H; no counterexample/global proof",
  "c_H stands; mixture corrected .40320162; c_cap retracted; four bounds positive; alpha only[108,112] never108 upper; theta open; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/handelman_farkas_audit.txt",
  "outputs/prior_art_phase21.txt"
 ]
}
```
