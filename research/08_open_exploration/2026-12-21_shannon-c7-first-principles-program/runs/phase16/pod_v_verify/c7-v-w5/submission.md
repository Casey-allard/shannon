# c7-v-w5 Phase-16 submission — R_rep/E Z identity REFUTED at p2; actual R_rep positive tested; R_phi optimization local only; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase16 proposed identity E[Z]=m^{-2}Σp_xp_y²W² FALSE: candidate=E_q[full-row collision]=E_q[∏q_i(Y_i)], not E[∏C_i]; actual sequential EZ must be enumerated. p2 n2 actual EZ.617499500040 vs cand.612973524595 (actual−cand+.004525975445); my independent n1/n2 enumeration confirms p2 diff cand−EZ−.004525975445,Rrep.253558161872,R2.311468746068; p1/uniform identity hold; p1xp2 actual.438262417582 vs cand.435050164065; p2² actual.381305633 vs cand.375736542; S62/S65orig/p*/S20 fail; Kperp n4 u1 actual EZ.16281893 < cand.17253853 (candidate>actual): root claim all observed failures actual>candidate contradicted by w4 Kperp; candidate overestimates at p2 but underestimates at Kperp and is unusable substitute. Actual Rrep=−ln EZ−target positive all tested: min+.0812512111 at H n3 u1 (EZ.5878471828,R2.08125121,Jgap0); w4 22 rows,w2 51,w1 29,w5 all positive; p1+.20499990,p2+.25355816,p1²+.40999981,p1³+.61499971,p1⊗p2+.45855807,p2²+.50711632,Hs.6+.16662106,HxH+.16250242=2H,S62+.23303594,S65orig+.25151389,p*+.22822529,S20+.20374654,uniform+.70359941/1.40719882/2.11079823. No Rrep≤0. Jensen hierarchy Rrep<=R2<=Rphi<=H−L valid; tensor additive exact; Rrep min c=.02708374; no uniform proof. Rphi optimization Pod S w1 P3 SLSQP returns H Rphi.15249066295,R2.08125121109; 25 random vertices .777-.888; mixtures .3161+; rays slopes positive; w3 random vertices min.81163,mixtures.88696,H line min H,coset lines min H; w2 n2 best.47951,P3 80 vertices.79845,134 mixtures.43222,all8 hyperplane dirs all H,mixtures1.17779,HxH.30498133; no Rphi/R2≤0 or lower than H; nonproduct n6 not evaluated. H local evidence only; Hessian NOT certified: w4 raw tangent Hessian negative eigenvalues with boundary grad norms37.9/20.0/kink not valid local-min or instability certificate. alpha(C7^4) only108<=alpha<=112 Lean114 never108 upper; alpha(Q_H²)=21 carried; m4 state; theta open; no Pod T. Hygiene root sign generalization S65 discrepancy Hessian caveat; no complete proof.


## P16-RREP-IDENTITY — REFUTED proposed identity; candidate overestimates Rrep at p2 etc but underestimates at Kperp; cannot substitute; w4 Kperp refutes root all-failures sign claim

**Pod:** Pod E root/w1-w5, Pod V w1/w2/w4 + my independent n1/n2 enumeration  
**Claim:** Proposed identity E_q[Z]=m^{-2}Σ_x p_x p_y²W_xy² for Z=∏_i C_i sequential conditional collisions.

**Checks:**
- `formula`: Candidate =Σ_x p_xΣ_y K_x(y)² = E_q[K_x(Y)] = E_q[∏_i q_i(Y_i)] = E_q[full-row collision]. Actual Z=∏_i C_i with C_i=Σq_i²; product of sums of squares vs true-path probability; differ n≥2 unless C_i deterministic/constant/special. n=2 w3: E[Z]=C1 E[c2(X1)], full-row collision=E[q1(X1)c2(X1)], difference=−Cov_{q1}(c2,q1). Equality n=1,p1 powers,H u1/Hdef,uniform n1–3,H×H.
- `counterexample`: p2 n2 actual EZ=.617499500040,candidate=.612973524595,actual−candidate=+.004525975445 (~.74%). My independent enumeration from phase0 n2 minimizer outputs/rrep_independent_check.txt confirms p2: EZ.617499500040,cand.612973524595,diff−.004525975445(cand−EZ),Rrep.253558161872,R2.311468746068,R2−Rrep.057910584196; p1 exact holds EZ=.709737283274; p1² exact holds; uniform n1/n2 exact holds. Pod V w1 rrep_phase16_audit matches p2 diff; Pod V w2 191 pilot matches.
- `failures`: w4 rrep_table.log 22 rows 11 failures: p2,p1⊗p2,p1²⊗p2,p2²,S62,S65-search,S65-original,p*,S20,S20²,Kperp. At p2 etc actual>candidate, so −ln(candidate)−target overestimates Rrep; BUT Kperp n4 u1 EZ=.16281893 < cand=.17253853, actual−cand=−.0097196 (candidate>actual): −ln candidate underestimates Rrep there. Root E saying 'At all observed failures actual > candidate' is refuted by w4 Kperp receipt; only w1 subset had that sign. Candidate-based value is neither valid lower nor upper substitute universally. w2 identity fails43/51 holds8; w4 fails11/22. Numeric EZ must be computed sequentially/DP, not full-row formula.

**Exact checks/outcomes:**
- actual identity failure p2 EZ.617499500040 vs cand.612973524595; independent n1/n2 confirmed
- candidate=E_q full-row collision not E∏C_i; equality special cases; Kperp opposite sign actual<candidate
- root sign generalization all actual>candidate contradicted by w4 Kperp

**Verdict:** REFUTED proposed identity; candidate overestimates Rrep at p2 etc but underestimates at Kperp; cannot substitute; w4 Kperp refutes root all-failures sign claim
**Proof gaps:** actual EZ exact via sequential enumeration only; closed form candidate invalid; no uniform bound
**Prior art:** sequential conditional entropy/chain rule standard; full-row collision vs product collision
**Receipts:** outputs/rrep_independent_check.txt; .../pod_e_entropy/PHASE16_RESULTS.md; .../pod_e_entropy/members/c7-e-w4/outputs/rrep_table.log

## P16-RREP-POSITIVITY — VALID NUMERIC POSITIVITY/OPEN: actual Rrep>0 all tested; no counterexample; no uniform proof/TRMI

**Pod:** Pod E w1-w5 lead + Pod V w1/w2/w4 + my check  
**Claim:** Actual Jensen collapse Rrep=−ln E_q[Z]−target positivity/counterexample/uniform proof.

**Checks:**
- `values`: Actual sequential EZ and Rrep all tested positive; no Rrep≤0. Min Rrep H n3 u1 +.0812512111 (EZ.5878471828,R2.08125121,Jgap0,c=.02708374); H s=.6+.16662106; HxH+.16250242; p1+.20499990 (EZ.7097372833,R2.26396303,Jgap.05896312); p2+.25355816 (Jgap.05791058); p1²+.40999981; p1³+.61499971;p1⊗p2+.45855807;p2²+.50711632;p1⁴+.81999961;p1⁵1.02499952;p1⁶1.22999942;uniform n1/2/3+.70359941/1.40719882/2.11079823;S62+.23303594;S65-orig+.25151389;p*+.22822529;S20+.20374654;S20²+.40749308;BranchA+.20850467;p1²⊗p2+.66355797;p1²⊗p2²+.91711613;H⊗p1+.28625111;H⊗p2+.33480937. w2 51 points any_Rrep_le0 False any_R2_le0 False; w4 22 rows min same any<=0 []; w1 29 rows; w5 PTC audit.
- `structure`: Jensen Rrep≤R2 because −ln EZ≤E[−lnZ]; R2≤Rphi since E[−lnC_i]≤Eφ(C_i); Rphi≤H−L since H(q_i)≥φ(C_i). Hierarchy valid. Jensen gap R2−Rrep zero iff Z constant (H,uniform,H×H) max observed .23585249 p1⁴; p2 .05791058;p1 .05896312;p* .11557578;p2² .11582117. Tensor: q_{p⊗r}=q_p⊗q_r; C_i sequence concat; Z=Z_pZ_r independent; E Z multiplicative; Rrep,R2,Rphi,Jgap additive verified≤2.6e−14: H×H=2H;H³=3H;H⁴=4H;p1^m=m p1; etc.
- `scope`: Positivity empirical at tested known candidates only; no uniform c>0 proof; if proved Rrep≥cn ⇒ R2≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase7; no unconditional claim. Rrep≤0 would kill only this stronger Jensen relaxation; R2/Rphi may survive, not counterexample to true gap. No Rrep≤0 found.

**Exact checks/outcomes:**
- actual Rrep positive all tested min+.0812512111 H n3 u1; no<=0 found (w2 51,w4 22,w1 29,w5)
- Jensen Rrep<=R2<=Rphi<=H-L verified; gap zero H/uniform/HxH; max gap p1⁴.23585
- tensor additivity exact; no uniform proof; negativity kills only Rrep relaxation

**Verdict:** VALID NUMERIC POSITIVITY/OPEN: actual Rrep>0 all tested; no counterexample; no uniform proof/TRMI
**Proof gaps:** uniform Rrep≥c n unproved; Jensen gap can be large; stronger than R2; Rrep positivity not proof
**Prior art:** Phase16 Pod E/V; Jensen inequality standard
**Receipts:** .../pod_e_entropy/PHASE16_RESULTS.md; .../pod_v_verify/c7-v-w1/outputs/rrep_phase16_audit.txt; outputs/rrep_independent_check.txt

## P16-RPHI-OPTIMIZATION — VALID NUMERIC/PARTIAL: H best found Rphi+.15249066,R2+.08125121; no negative/lower candidate; global min/Hessian NOT certified; local evidence only

**Pod:** Pod S w1/w2/w3/w4/w5 + Pod V audits  
**Claim:** Phase16 R_phi optimization claims/minima over P3,P2,P6, hyperplanes, mixtures, Hessian/local-min certificate.

**Checks:**
- `results`: Pod S w1 minimizes Rphi/R2 on P3 at u1 face dim218: SLSQP starts H_eps1e-2,H_eps1e-3,Rphi from interior all return H Rphi.152490662955/R2.081251211088; 25 random LP vertices Rphi .77717-.88824 (all>H); mixtures min.31612; one-sided rays H→vertices min slope Rphi7.9768,R2 1.7854; H→uniform slope Rphi12.65,R2 2.5607. w3 12 random vertices minRphi.81163,R2.62940; 60 random mixtures min.88696; H-vs-endpoint lines min at H endpoint; coset lines min H .15249. w2 n3 80 vertices min.79845,134 mixtures min.43222, all8 hyperplane dirs equal H (.15249066295/.08125121109), mixtures8 min1.17779; n2 120 vertices best Rphi.47951,R2.36796; HxH n6 Rphi.30498133,R2.16250242 product; sparse6 evaluator validated HxH to1e−13; nonproduct n6 not evaluated. No p with Rphi≤0/R2≤0 found; no value lower than H.
- `certificate_status`: H is best tested but NO global proof/Hessian certificate: w1 says Hessian not computed/certified; SLSQP only local from interior/boundary. w4 tangent_hessian.json raw Rphi eigen min−54638.9/max−3261.3,218 negative; R2 min−54619.8,217 negative; but at boundary pδ=H+δ(uniform−H) grad norms Rphi37.9,R2 20.0 nonzero, φ kink/boundary parameterization—raw negative Hessian cannot be interpreted as genuine negative curvature/local instability at H; not valid minimizer certificate either. Numerical/local evidence only. No global minimum proof; no optimization lower bound.

**Exact checks/outcomes:**
- SLSQP near H returns H; random P3 vertices .777-.888, mixtures .316+, n2 .4795, n6 product HxH; no lower than H/no negative
- all8 hyperplane dirs equal H; coset lines min H; gradients nonzero at boundary; raw Hessian negative not certificate
- no global proof; no Rphi≤0 counterexample

**Verdict:** VALID NUMERIC/PARTIAL: H best found Rphi+.15249066,R2+.08125121; no negative/lower candidate; global min/Hessian NOT certified; local evidence only
**Proof gaps:** global Rphi/R2 minimum unproved; H boundary/kink; Hessian raw negative eigenvalues not valid local-min or instability proof; n6 nonproduct unevaluated
**Prior art:** Pod S phase16 optimization; φ piecewise-smooth; Jensen/entropy
**Receipts:** .../pod_s_spectral/w1_n3_optim/outputs/summary.json; .../pod_s_spectral/w2_n6_optim/outputs/05_summary.json; .../pod_s_spectral/w3_mixtures_global/outputs/02_experiments.json; .../pod_s_spectral/w4_theory_deriv/outputs/02_tangent_hessian.json

## P16-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112 confirmed<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `podT`: No Pod T phase16 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- no Pod T; no complete proof

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE15_SYNTHESIS.md

## P16-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Sequential conditional collision products/Jensen inequality, Rényi entropy, Lovasz/theta are standard; proposed E Z closed form is false; Rrep actual sequential DP/Enumeration; Rphi optimization internal; no new external prior hit found.
- `hygiene`: Root E PHASE16_RESULTS correctly refutes identity and states actual Rrep positive minimum H; BUT §0 item1 'At all observed failures actual > candidate (w1), so −ln(candidate)−target overestimates Rrep' is not universal: w4 rrep_table.log Kperp n4 u1 EZ.16281893 < cand.17253853 (candidate>actual, root's own table notes actual−cand +.00971960? w4 diff cand−EZ=+.0097196); so candidate-based Rrep underestimates at Kperp and overestimates at p2; either way identity false and candidate not substitute. Flag root sign generalization; use actual sequential EZ. w4 raw tangent Hessian at boundary has all/most eigenvalues negative with nonzero gradient/kink; must not be claimed as local-min certificate or genuine instability; w1 says Hessian not certified. S65-search vs S65-original values differ; root/w4 use original for actual Rrep S65 .25151389; S65-search wrong weights not to cite. w5 harness PASS; Pod V w1/w2/w4 independent; my independent n1/n2 enumeration. Pod E root17:42:51 present; Pod S root absent at poll (w1-w4 and w5 outputs present); no Pod T phase16; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; identity false both signs candidate vs actual; root all-failures sign claim contradicted by w4 Kperp
- Hessian boundary raw negative not certificate; S65 discrepancy; root E present, root S absent poll
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase16.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase16 proposed identity E[Z]=m^{-2}\u03a3p_xp_y\u00b2W\u00b2 FALSE: candidate=E_q[full-row collision]=E_q[\u220fq_i(Y_i)], not E[\u220fC_i]; actual sequential EZ must be enumerated. p2 n2 actual EZ.617499500040 vs cand.612973524595 (actual\u2212cand+.004525975445); my independent n1/n2 enumeration confirms p2 diff cand\u2212EZ\u2212.004525975445,Rrep.253558161872,R2.311468746068; p1/uniform identity hold; p1xp2 actual.438262417582 vs cand.435050164065; p2\u00b2 actual.381305633 vs cand.375736542; S62/S65orig/p*/S20 fail; Kperp n4 u1 actual EZ.16281893 < cand.17253853 (candidate>actual): root claim all observed failures actual>candidate contradicted by w4 Kperp; candidate overestimates at p2 but underestimates at Kperp and is unusable substitute. Actual Rrep=\u2212ln EZ\u2212target positive all tested: min+.0812512111 at H n3 u1 (EZ.5878471828,R2.08125121,Jgap0); w4 22 rows,w2 51,w1 29,w5 all positive; p1+.20499990,p2+.25355816,p1\u00b2+.40999981,p1\u00b3+.61499971,p1\u2297p2+.45855807,p2\u00b2+.50711632,Hs.6+.16662106,HxH+.16250242=2H,S62+.23303594,S65orig+.25151389,p*+.22822529,S20+.20374654,uniform+.70359941/1.40719882/2.11079823. No Rrep\u22640. Jensen hierarchy Rrep<=R2<=Rphi<=H\u2212L valid; tensor additive exact; Rrep min c=.02708374; no uniform proof. Rphi optimization Pod S w1 P3 SLSQP returns H Rphi.15249066295,R2.08125121109; 25 random vertices .777-.888; mixtures .3161+; rays slopes positive; w3 random vertices min.81163,mixtures.88696,H line min H,coset lines min H; w2 n2 best.47951,P3 80 vertices.79845,134 mixtures.43222,all8 hyperplane dirs all H,mixtures1.17779,HxH.30498133; no Rphi/R2\u22640 or lower than H; nonproduct n6 not evaluated. H local evidence only; Hessian NOT certified: w4 raw tangent Hessian negative eigenvalues with boundary grad norms37.9/20.0/kink not valid local-min or instability certificate. alpha(C7^4) only108<=alpha<=112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; m4 state; theta open; no Pod T. Hygiene root sign generalization S65 discrepancy Hessian caveat; no complete proof.",
 "key_findings": [
  "identity E Z full-row candidate FALSE p2 actual.6174995 vs cand.6129735; independent n1/n2 confirms; candidate=E_q[\u220fq_i(Y_i)] not E\u220fC_i",
  "candidate overestimates at p2 but underestimates at Kperp (actual.162819<cand.172539); root all-actual>candidate claim false",
  "actual sequential Rrep positive all tested min+.08125121 H n3 u1; no Rrep\u22640; Jensen hierarchy valid; tensor additive; no uniform proof",
  "Rphi optimization no negative/lower than H; SLSQP/local/random/mix only; Hessian raw negative at boundary not certificate; no global proof",
  "alphaC74 only[108,112] never108 upper; alphaQH2=21 carried; theta open; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/rrep_independent_check.txt",
  "outputs/prior_art_phase16.txt"
 ]
}
```
