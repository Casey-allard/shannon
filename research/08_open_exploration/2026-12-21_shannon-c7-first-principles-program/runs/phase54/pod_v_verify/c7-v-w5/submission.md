# c7-v-w5 Phase-54 submission — lead correction confirmed: corrected n9 C1 G `.409825940066` (candidate) / `.40986717` (LP exact), both BELOW Rφ `.429682791`; earlier `.45707` used wrong `−lnE[C]` direction. Pointwise g≤φ holds numerically on dense grids/local refinement (interior margin ≥1.75e−7) but **not rigorously interval-proved**. G>0 all14 tested crystals (min `.151265960332` n3 line) incl negative-R₂ D171 `.456027`/D149 `.528418`; richer b* finite margin `.416840955` on tested11. Finite-crystal conditional margins only; no universal G/M≥0 proof, no all-n Rφ positivity, no Θ proof/counterexample; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** NO complete Θ(C7) proof, NO Θ/H−L counterexample, NO Rphi≤0 counterexample; R2 positivity remains REFUTED. Phase54 lead correction CONFIRMED: correct Elog_sum=ΣE[−lnC_i]=R2+target=1.969911415927482 for n9 C1 (not −Σln EC_i=RJ+target=1.9110895). With g(C)=α(−lnC)+β(1−C), α−.8025,β2.4934: G=αElog_sum+βΣ(1−EC_i)−target=α(R2+target)+β(n−ΣEC)−target=.40982594006640105 for n9 C1; independent full conditional trie EC[.533201218661,.559679248907,.595346567130,.859303956955,.968896464983,1,1,1,1],sumEC7.516427456635836,target1.708459928276,Rphi.429682791149131,R2.2614514876514815,RJ.2026295731376719; margin Rphi−G=.01985685108273. Earlier .45707 used −lnE[C] wrong direction; corrected G BELOW Rphi. Pod E w1/w2/w4 agree .4098259400664; Pod E w3 LP-optimal two-basis α−.80258411,β2.49353947,t=.40986717 slightly above rounded candidate by4.12e−5; lead .409867 is LP optimum; both below Rphi .429682791149 by ~.01982. No inflated claim. Pointwise g≤φ all C∈[1/7,1]: dense grids20046/300029/200k and local refinement find no violation, margins positive C<1, equality only C=1, interior min1.75e−7 at C.999999977988 (w1) /1.07e−9 at C.9999999999 (w3); βmax(α−.8025)≈2.49343 at C≈.55061,candidate β2.4934 below by~2.7e−5; near1 φ~δ/2 ln(4/δ) dominates linear g=(α+β)δ; near1/7 g=.575607<ln7. NOT rigorous: no interval/analytic proof; dense numeric only; Pod S w2 theory script SyntaxError; w3 explicitly says numerical not full rigorous. Candidate G>0 all14 tested: min .151265960332 at n3 line; values n6Rphimin .293383056,n6R2min .288053567,n6Kstar .281680095,n6lead .270103362,n9C1 .409825940,n9best .423939782,n9local .408972852,n12D141 .532043144,D171 negativeR2 .456026973,D149 negativeR2 .528418049,n15 .683309104,n18 .819651880,n21new .941869084,n21old .970917840; all margin Rphi−G>0, min .001224702622 n3. Richer b* 4-term support≤3: β[−.942052342,−.978519909,2.885712484,−1.943660142],original a0=1.943660142,a1=.978519909,a2−2.885712484,a3−1.943660142;LP common margin rho=.416840954663 all11 known incl D149 .607540820372,min n9C1;full7 rho.416840855903,max violation3.38e−8 numeric;stronger than R2 finite. LP objectives: pointwise worst margin degenerate0 at C1 always; α1β0 gives −lnC; max sumG α−.933705 β2.665418 sumG7.513896; max minG14 α−.961840 β2.701770 t.152490726; w3 five-crystal minimax α−.80258411 β2.49353947 t.40986717≈candidate rounded; w4 aggregate α−1.052492 β2.817792;minimax α1β0. Any pointwise b≤φ gives M_b≤Rphi every crystal; finite-crystal G/b* positive margins are conditional on numeric pointwise and do NOT prove G/M≥0 all P_n/all n; no all-n positivity proof, no Θ bound movement, no g counterexample. Rphi remains sole live positive relaxation unproved universally; corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;no pycache from me.


## P54-CORRECTED-JENSEN-G-VALID — VALID CORRECTED JENSEN/G: correct ΣE[−lnC]=R2+target=1.9699114 gives candidate G .40982594 (LP exact .40986717), both BELOW Rphi .429682791; margin positive .01986; earlier .45707 inflated wrong-direction artifact; no proof all-n

**Pod:** Pod E w1/w2/w4, Pod E w3, Pod V + my independent corrected n9 trie  
**Claim:** Audit corrected Jensen direction and G=α(R2+target)+β(n−ΣEC_i)−target for candidate α=−.8025,β=2.4934; compare inflated .45707.

**Checks:**
- `definitions`: g(C)=α(−lnC)+β(1−C) with α−.8025,β2.4934. For any crystal EC_i and Elog_i=E[−ln C_i], Elog_sum=R2+target. Correct G=ΣE[g(C_i)]−target=αΣE[−lnC_i]+βΣ(1−EC_i)−target=α(R2+target)+β(n−ΣEC_i)−target. Earlier .45707 used −ln(E[C_i]) sum = −Σ ln EC_i = RJ+target=1.9110895 instead of E[−lnC_i]=R2+target=1.9699114; that is wrong direction for this G (E[−lnC]≥−ln E[C], strictly for nonuniform conditionals).
- `independent`: My corrected full conditional trie for n9C1 K rows[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]: D41,Z2.41597735261586,Ea2.9012878582537067,target1.7084599282760002,EC[.533201218661176,.559679248906870,.595346567129862,.859303956954537,.968896464983392,1,1,1,1],Elog_sum=1.969911415927482,sumEC=7.516427456635836,R2=.2614514876514815,RJ=.2026295731376719,Rphi=.429682791149131,Rfull−.0471444425205576; **G_candidate=.40982594006640105**,margin Rphi−G=.01985685108273.
- `workers`: Pod E w1 phi_g_eval and w2 phi_lp and w4 primal_bound all independently give candidate n9C1 G=.4098259400664; margin .0198568510827. Pod E w3: LP-optimal two-basis α=−.80258411,β=2.49353947 yields G/t=.40986717, slightly above rounded candidate .40982594; difference4.12e−5 due rounded αβ. Lead .409867 is LP optimum; corrected candidate .40982594; both BELOW n9 Rphi .429682791149, never above. No inflated claim.
- `scope`: VALID correction: correct G .40982594 (candidate)/.40986717 (LP exact), margin positive .01986 but not ≥Rphi; no proof G>0 all crystals/all n.

**Exact checks/outcomes:**
- correct Elog_sum=R2+target=1.969911415927482 vs wrong−ΣlnEC=1.9110895; sumEC7.516427456635836;target1.708459928276
- independent G_candidate=.40982594006640105,margin=.01985685108273;matches Pod E w1/w2/w4 .4098259400664
- LP exact α−.80258411,β2.49353947,t=.40986717 below Rphi .429682791149;lead .409867=LP optimum not candidate;no above-Rphi claim

**Verdict:** VALID CORRECTED JENSEN/G: correct ΣE[−lnC]=R2+target=1.9699114 gives candidate G .40982594 (LP exact .40986717), both BELOW Rphi .429682791; margin positive .01986; earlier .45707 inflated wrong-direction artifact; no proof all-n
**Proof gaps:** pointwise g≤φ numeric not fully rigorous;G positive only known crystals;no universal G≥0;noΘ
**Prior art:** Jensen/lower-bound evaluation standard;internal Phase54
**Receipts:** outputs/independent_n9_C1_corrected.json; .../pod_e_entropy/members/c7-e-w1/outputs/phi_g_eval.json; .../pod_e_entropy/members/c7-e-w3/outputs/01_gphi_theory.json

## P54-CRYSTAL-G-MARGINS — VALID FINITE CRYSTAL EVALUATIONS: candidate G positive all14 known (min .15126596 n3) and Rphi−G positive (min .00122470); b* gives .416840955 common finite-crystal margin incl negative-R2 D149 .607541; no universal proof/Θ

**Pod:** Pod E w1/w2/w4, Pod S w3, Pod V + my audit  
**Claim:** Evaluate G/margins at all known Rphi crystals incl n21 .998936, n18 .859365, n15 .721743, n12 .569253, n9 .429682, n6 .296847, n3 .15249, negative-R2 witnesses; richer basis b*.

**Checks:**
- `candidate`: Candidate α−.8025,β2.4934 G values (Pod E w1/w2/w4 agree): n3 line G=.151265960332,Rphi.152490662954,margin.001224702622 (min G/margin); n6 Rphimin G=.293383055876,Rphi.296847404341,margin.003464348465; n6 R2min G=.288053566659,Rphi.327422050195,margin.039368483536; n6 Kstar G=.281680094768,Rphi.328194578473,margin.046514483704; n6 leadK G=.270103361736,Rphi.328820050559,margin.058716688823; n9 C1 G=.409825940066,Rphi.429682791149,margin.019856851083; n9bestR2 G=.423939782160,Rphi.516431574789,margin.092491792629; n9 localRphi G=.408972851928,Rphi.464076115061,margin.055103263134; n12 D141 record G=.532043143907,Rphi.569253308209,margin.037210164302; n12 D171 negative-R2 G=.456026973143,Rphi.631184166760,margin.175157193618; n12 D149 negative-R2 G=.528418049260,Rphi.658238108061,margin.129820058801; n15 record G=.683309104239,Rphi.721743971163,margin.038434866923; n18 record n9C1² G=.819651880133,Rphi.859365582298,margin.039713702166; n21 new D141⊕n9C1 G=.941869083973,Rphi.998936099358,margin.057067015384; n21 old n9C1²⊕line G=.970917840464,Rphi1.011856245252,margin.040938404787. **All G>0, min G=.151265960332 at n3 line; min margin=.001224702622 at n3 line; all margins Rphi−G>0; candidate G<Rphi on all14 (correct lower bound cannot exceed Rphi).** Even negative-R2 witnesses D171/D149 get positive G .456/.528.
- `richer`: Pod S w3 independent 4-term b*(C)=−.942052342−.978519909 lnC+2.885712484 C−1.943660142 C² (original a0=1.943660142,a1=.978519909,a2−2.885712484,a3−1.943660142) numerically ≤φ; LP common margin ρ=.416840954663>0 all11 known crystals incl D149 margin.607540820372; minimum at n9C1 .416840954663; D141perm .526229924459; n18 .833681909326; n21 .943070879122; full[1/7,1] fit ρ.416840855903. Stronger than R2 on every tested crystal; D149 negative R2 beat by .60754. Finite tested-crystal set only; not universal all-n.
- `scope`: VALID FINITE EVALUATION: all known crystals G>0 and Rphi>G; min G/margin at n3 line; b* common margin .416840955 on11 tested incl negative-R2; not proof all crystals; noΘ.

**Exact checks/outcomes:**
- candidate G min .151265960332 n3 line;n9C1 .409825940066;n12 D141 .532043143907;D171 .456026973143;D149 .528418049260;n15 .683309104239;n18 .819651880133;n21new .941869083973;all G>0 min .151265960332 min margin .001224702622 n3
- all 14 candidate G<Rphi;negative-R2 witnesses G positive .456/.528;Pod E w1/w2/w4 agree
- b* 4-term LP rho .416840954663 all11 known incl D149 .607540820372,min C1;full7 .416840855903;finite tested set only

**Verdict:** VALID FINITE CRYSTAL EVALUATIONS: candidate G positive all14 known (min .15126596 n3) and Rphi−G positive (min .00122470); b* gives .416840955 common finite-crystal margin incl negative-R2 D149 .607541; no universal proof/Θ
**Proof gaps:** finite tested crystals only; pointwise numeric;no all-n G≥0;noΘ
**Prior art:** phi entropy envelope/LP lower-bound standard;internal Phase54
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/phi_g_eval.json; .../pod_s_spectral/w3_optimized_bounds/outputs/02_lp_correct.json

## P54-POINTWISE-G-NUMERICAL — CONDITIONAL NUMERICAL: g≤φ holds on dense grids/local refinement with interior margins 1e−9..1.75e−7, equality only C=1; β gap~2.7e−5; NOT rigorous interval proof; no violation/noΘ

**Pod:** Pod E w1/w2/w3/w4, Pod V + my audit  
**Claim:** Rigorous pointwise inequality g(C)≤φ(C) all C∈[1/7,1] for candidate α−.8025,β2.4934.

**Checks:**
- `evidence`: Pod E w1 dense grid300029 points min margin0.0 at C=1,max margin1.370303043672 at C=1/7 region? n_negative0; breakpoints margins: C1=0,C=1/2 .002697792959,C=1/3 .317981983658,C=1/4 .628745585919,C=1/5 .906291837162,C=1/6 1.151813109950,C=1/7 1.370303043672; endpoints g(1/7)=.575607105383<φ=ln7; g(1)=0=φ. Interior refined min margin1.754721599586e−7 at C=.9999999779875688. Pod E w2 grid20046 and200k min margin0 at C1,feasible no violation. Pod E w3 refined min interior1.06686e−9 at C=.9999999999; β_max(α0) on grid≈2.49343 at C≈.55061, candidate β2.4934 below by~2.7e−5; near1 φ~δ/2 ln(4/δ) dominates linear g=(α+β)δ with α+β=1.6909; near1/7 equality φ=−lnC>g.
- `rigor`: No analytic/interval-certified proof completed; all are dense numerical grids plus local refinement; Pod E w3 explicitly states dense-grid/numerical evidence NOT full rigorous interval proof; rigorous route would interval arithmetic/root isolation per branch/finite constraints. Pod S w2 envelope script failed SyntaxError at poll—no independent analytic proof from it. φ piecewise-smooth vs g analytic; min interior tiny1e−9..1.75e−7 positive numerically; boundary equality at C=1 only.
- `verdict`: CONDITIONAL/NUMERICAL VALID EVIDENCE: candidate feasible on dense grids, no violation found, margins positive for C<1, equality at C=1; NOT a rigorous all-C interval proof; w3 βmax gap2.7e−5 suggests near boundary but within feasibility. No counterexample to candidate; no rigorous proof claim. Rphi−G margin would establish finite-crystal G lower bound only once pointwise valid; no Θ.

**Exact checks/outcomes:**
- dense grids20046/300029/200k no violation,min margin0 at C1,interior min1.75e−7 C.99999997799 /1.07e−9 C.9999999999;breakpoints positive;endpoints g1/7 .575607<1.94591,g1=0
- β_max for α−.8025≈2.49343 at C.55061;candidate β2.4934 below~2.7e−5;near1 φ~δ/2ln(4/δ) dominates linear g α+β1.6909δ
- no interval/analytic proof—w3 says numerical not rigorous;Pod S w2 script SyntaxError;conditional numerical only/no violation/no proof/Θ

**Verdict:** CONDITIONAL NUMERICAL: g≤φ holds on dense grids/local refinement with interior margins 1e−9..1.75e−7, equality only C=1; β gap~2.7e−5; NOT rigorous interval proof; no violation/noΘ
**Proof gaps:** no interval-certified proof;tiny margins near1;Pod S w2 theory failed;pointwise conditional
**Prior art:** two-level entropy envelope/β_max tangent standard;internal Phase54
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/phi_g_eval.json; .../pod_e_entropy/members/c7-e-w3/outputs/01_gphi_theory.json; .../pod_s_spectral/w2_envelope_theory/outputs/run.log

## P54-LP-SYSTEMATIC — VALID CONDITIONAL LP AUDIT: objectives differ; candidate is rounded 5-crystal minimax G optimum; pointwise worst-margin LP degenerates to0 at C1; b* gives finite-test .416840955 margin but no universal/all-n proof/Θ

**Pod:** Pod E w1/w2/w4/w3, Pod S w3 + my audit  
**Claim:** LP objectives/optima; candidate status; b* richer basis; no universal bound.

**Checks:**
- `objectives`: LP g=α(−lnC)+β(1−C) on dense C grid constraints g≤φ. (i) max worst pointwise margin: degenerate because g(1)=φ(1)=0 for every αβ ⇒ worst margin always0 at C=1; w2 w4 return α≈1,β0 (the −lnC baseline), minmargin~0, no positive worst margin possible. (ii) Pod E w1 two_basis max sumG over15 known: α=−.933705029758936,β=2.66541815065492,sumG=7.51389587594178; max minG: α=−.961840160394262,β=2.70177009503833,t=.152490725766335 (binding n3). w4 lp_aggregate α−1.052492499660,β2.817792168593; w4 lp_minimax α1,β0,t≈0. (iii) Pod E w3 LP max min G over5 known: α=−.80258411,β=2.49353947,t=.40986717 binding n9C1; candidate rounded α−.8025,β2.4934 gives .40982594. Candidate is rounded minimax-G optimum for that 5-crystal set, not pointwise worst-margin optimum.
- `richer`: Pod S w3 basis b=β0+β1 lnC+β2 C+β3 C² (dim4) LP over11 known crystals,g=φ grid: support≤3 optimum β=[−.942052341731,−.978519908607,2.885712484042,−1.943660142411], original a0=1.943660142311,a1=.978519908607,a2−2.885712484042,a3−1.943660142411; ρ=.416840954663 (min n9C1); D149 .607540820372; full7 fit ρ.416840855903, max violation3.38e−8 (numeric); per-crystal fits some unbounded; support2 fit ρ.416840832; excluding D149 identical; naive 1−C/lnC margins negative; C,C² invalid because C=1>φ(1)=0.
- `limits`: Any feasible pointwise lower bound b≤φ has M_b=ΣE[b]−target≤Rphi for every crystal; cannot certify G>Rphi. LP only finite known crystal set/grid; no all-n positivity proof; no lower bound beyond finite tested; noΘ. Candidate G positive known; richer b* stronger finite margin; no universal claim.

**Exact checks/outcomes:**
- pointwise worst margin LP degenerate0 at C1 for any αβ;α1β0 −lnC baseline only
- max sumG α−.933705,β2.665418,sumG7.513896;max minG14 α−.96184,β2.70177,t.152490726;w3 5-crystal minimax α−.80258411,β2.49353947,t.40986717≈candidate rounded;w4 aggregate−1.05249/2.81779;minimaxα1β0
- b* 4-term ρ.416840954663 all11;full7 .416840855903;naive C,C² invalid;any b≤φ⇒M_b≤Rphi;finite grid/crystals only/no universal proof/Θ

**Verdict:** VALID CONDITIONAL LP AUDIT: objectives differ; candidate is rounded 5-crystal minimax G optimum; pointwise worst-margin LP degenerates to0 at C1; b* gives finite-test .416840955 margin but no universal/all-n proof/Θ
**Proof gaps:** numeric grids only;finite crystal set;no rigorous pointwise interval proof;no universal G≥0;noΘ
**Prior art:** entropy LP/support-function tangent standard;internal Phase54
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_phi_lp.json; .../pod_s_spectral/w3_optimized_bounds/outputs/02_lp_correct.json; .../pod_e_entropy/members/c7-e-w4/outputs/primal_bound.json

## P54-PROOF-THETA-STATUS — CONDITIONAL: finite-crystal positive G/b* margins only conditional on numeric g≤φ; NOT universal positivity proof or Θ claim; no counterexample/proof/Θ

**Pod:** Pod E w3/w5, Pod S w3/w5, Pod V + my audit  
**Claim:** What do g/G and b* prove about positivity/Theta? any counterexample/proof?

**Checks:**
- `logic`: If g(C)≤φ(C) all C∈[1/7,1], then Rphi=ΣE[φ]−target≥ΣE[g]−target=G for any valid crystal. G_candidate>0 on all14 tested incl negative-R2 n12 D171/D149, so conditional on pointwise inequality it certifies Rphi≥G>0 on those finite crystals. b* likewise certifies Rphi≥M_b*≥.416840955>0 on tested11. Neither proves G≥0/M_b≥0 for all P_n/all n; need universal entropy/collision/trie inequality; not done. No analytic interval proof of g≤φ; numerical only, tiny margins near C=1.
- `status`: Rphi positivity remains unproved universally; no rigorous all-n lower bound; no proof Θ(C7) or lower-bound improvement; corridor unchanged3.258840745<=Theta<=3.317667207. No Rphi≤0/no Rphi counterexample; R2 positivity refuted n12 most-negative−.098152577055 but g recovers positive finite margins on D149 .528418 (candidate)/.607541 (b*). No new counterexample to g candidate; no Θ counterexample. Rphi sole live relaxation; finite G margins not universal proof.
- `conclusion`: No proof of Θ; no counterexample; candidate G finite positive only; pointwise inequality numeric; b* finite numeric certificate; all-n positivity open; alpha(C7^4)=108 never upper.

**Exact checks/outcomes:**
- g≤φ⇒Rphi≥G;G>0 all14 tested incl negative-R2 D171/D149;b* margin≥.416840955>0 on tested11
- no universal G≥0/M_b≥0 all P_n/all n;no interval-certified g≤φ;finite only;tiny near1 margins
- no Θ proof/lower-bound improvement/counterexample;Rphi positivity all-n open;R2 refuted;corridor unchanged

**Verdict:** CONDITIONAL: finite-crystal positive G/b* margins only conditional on numeric g≤φ; NOT universal positivity proof or Θ claim; no counterexample/proof/Θ
**Proof gaps:** no interval proof;no all-P_n G≥0;no all-n;finite LP;noΘ
**Prior art:** entropy lower-envelope/positive finite certificate;internal Phase54
**Receipts:** .../pod_e_entropy/members/c7-e-w3/outputs/01_gphi_theory.json; .../pod_s_spectral/w3_optimized_bounds/README.md

## P54-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; finite G margins; Rphi all-n positivity unproved; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; records updated with g/G.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `records`: Rphi records: n21 .998936099358 additive D141opt⊕n9C1;n18 .859365582298;n15 .7217439711627711;n12 .5692533082091198;n9 .429682791149;n6 .296847404346;n3H .152490662954;all positive tested. Phase54 g-bound candidate α−.8025 β2.4934 pointwise numeric g≤φ; corrected G n9C1 .409825940066 (LP exact .40986717) below Rphi .429682791149; all14 tested G>0 min .151265960332 n3 line;margins Rphi−G>0 min .001224702622 n3; b* finite margin .416840955 tested11. Not universal proof. R2 positivity REFUTED Phase46/47 most-negative−.098152577054815 D149;R_J/Rfull earlier refuted. Rphi sole live relaxation unproved all-n. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- corrected G .40982594 candidate/.40986717 LP below Rphi .42968279;G>0 all14 tested min .15126596;b* finite .416840955 tested11;not universal proof;Rphi all-n unproved;noΘ/no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; finite G margins; Rphi all-n positivity unproved; no Θ proof/counterexample
**Proof gaps:** no universal G≥0;no interval-certified pointwise;no all-n;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-53
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE53_SYNTHESIS.md

## P54-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: phi entropy collision envelope, tangent/LP lower bounds, Jensen direction E[−lnC]≥−lnE[C], two-level parameterization standard;internal Phase54;no external prior hit.
- `hygiene`: Roots absent our poll;no pycache phase54 poll;no npy from me;no Pod T. Lead correction confirmed: earlier .45707 used −ΣlnEC=RJ+target1.91109 wrong; corrected independent full trie gives Elog_sum1.969911415927=R2+target,sumEC7.516427456636, G .4098259400664 (matches Pod E w1/w2/w4), margin .019856851083; w3 LP exact α−.80258411 β2.49353947 t .40986717; both below Rphi .429682791149. Pod S w4 initial laws/candidate margins uncorrected used R_J (−ln EC) not R2? updated w4 file timestamp22:22:13; treated only corrected w1/w2/w4 values. Pod S w2 envelope theory script SyntaxError at poll (no theory output); Pod E w3 theory candidate/grid valid conditional numerical. Pod S w3 b* richer basis numeric grid violation max9.1e−8 full7 (float tolerance), finite-crystal margin .416840955; not rigorous interval. w5 semi-audit early baseline only; no full rigorous proof delivered. LP worst-margin degenerate0 at C1; candidate rounded 5-crystal minimax G optimum. No Rphi≤0/counterexample/Θ proof; R2 positivity refuted.

**Exact checks/outcomes:**
- prior standard/internal;lead correction confirmed corrected G .40982594 vs inflated .45707;LP exact .40986717;w4 initial uncorrected flagged;Pod S w2 syntax error;no interval proof
- no counterexample to g candidate on dense grids;finite G>0 only;no universal positivity/all-n/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase54.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "NO complete \u0398(C7) proof, NO \u0398/H\u2212L counterexample, NO Rphi\u22640 counterexample; R2 positivity remains REFUTED. Phase54 lead correction CONFIRMED: correct Elog_sum=\u03a3E[\u2212lnC_i]=R2+target=1.969911415927482 for n9 C1 (not \u2212\u03a3ln EC_i=RJ+target=1.9110895). With g(C)=\u03b1(\u2212lnC)+\u03b2(1\u2212C), \u03b1\u2212.8025,\u03b22.4934: G=\u03b1Elog_sum+\u03b2\u03a3(1\u2212EC_i)\u2212target=\u03b1(R2+target)+\u03b2(n\u2212\u03a3EC)\u2212target=.40982594006640105 for n9 C1; independent full conditional trie EC[.533201218661,.559679248907,.595346567130,.859303956955,.968896464983,1,1,1,1],sumEC7.516427456635836,target1.708459928276,Rphi.429682791149131,R2.2614514876514815,RJ.2026295731376719; margin Rphi\u2212G=.01985685108273. Earlier .45707 used \u2212lnE[C] wrong direction; corrected G BELOW Rphi. Pod E w1/w2/w4 agree .4098259400664; Pod E w3 LP-optimal two-basis \u03b1\u2212.80258411,\u03b22.49353947,t=.40986717 slightly above rounded candidate by4.12e\u22125; lead .409867 is LP optimum; both below Rphi .429682791149 by ~.01982. No inflated claim. Pointwise g\u2264\u03c6 all C\u2208[1/7,1]: dense grids20046/300029/200k and local refinement find no violation, margins positive C<1, equality only C=1, interior min1.75e\u22127 at C.999999977988 (w1) /1.07e\u22129 at C.9999999999 (w3); \u03b2max(\u03b1\u2212.8025)\u22482.49343 at C\u2248.55061,candidate \u03b22.4934 below by~2.7e\u22125; near1 \u03c6~\u03b4/2 ln(4/\u03b4) dominates linear g=(\u03b1+\u03b2)\u03b4; near1/7 g=.575607<ln7. NOT rigorous: no interval/analytic proof; dense numeric only; Pod S w2 theory script SyntaxError; w3 explicitly says numerical not full rigorous. Candidate G>0 all14 tested: min .151265960332 at n3 line; values n6Rphimin .293383056,n6R2min .288053567,n6Kstar .281680095,n6lead .270103362,n9C1 .409825940,n9best .423939782,n9local .408972852,n12D141 .532043144,D171 negativeR2 .456026973,D149 negativeR2 .528418049,n15 .683309104,n18 .819651880,n21new .941869084,n21old .970917840; all margin Rphi\u2212G>0, min .001224702622 n3. Richer b* 4-term support\u22643: \u03b2[\u2212.942052342,\u2212.978519909,2.885712484,\u22121.943660142],original a0=1.943660142,a1=.978519909,a2\u22122.885712484,a3\u22121.943660142;LP common margin rho=.416840954663 all11 known incl D149 .607540820372,min n9C1;full7 rho.416840855903,max violation3.38e\u22128 numeric;stronger than R2 finite. LP objectives: pointwise worst margin degenerate0 at C1 always; \u03b11\u03b20 gives \u2212lnC; max sumG \u03b1\u2212.933705 \u03b22.665418 sumG7.513896; max minG14 \u03b1\u2212.961840 \u03b22.701770 t.152490726; w3 five-crystal minimax \u03b1\u2212.80258411 \u03b22.49353947 t.40986717\u2248candidate rounded; w4 aggregate \u03b1\u22121.052492 \u03b22.817792;minimax \u03b11\u03b20. Any pointwise b\u2264\u03c6 gives M_b\u2264Rphi every crystal; finite-crystal G/b* positive margins are conditional on numeric pointwise and do NOT prove G/M\u22650 all P_n/all n; no all-n positivity proof, no \u0398 bound movement, no g counterexample. Rphi remains sole live positive relaxation unproved universally; corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;no pycache from me.",
 "key_findings": [
  "lead correction confirmed: correct Elog_sum=1.969911415927=R2+target; corrected candidate G n9C1=.4098259400664,margin .019856851083;LP exact \u03b1\u2212.80258411 \u03b22.49353947 t=.40986717; both BELOW Rphi .429682791149; earlier .45707 wrong \u2212lnE[C] direction",
  "pointwise g\u2264\u03c6 dense grids20046/300029/200k no violation,equality only C1,interior min1.75e\u22127 C.999999978;\u03b2max\u22482.49343,candidate gap2.7e\u22125;near1 \u03c6 dominates;NOT rigorous interval/analytic proof;Pod S w2 syntax error",
  "G>0 all14 tested min .151265960332 n3 line;n9C1 .40982594;D149 negativeR2 .528418;D171 .456027;n12D141 .532043;n15 .683309;n18 .819652;n21new .941869;all margins Rphi\u2212G>0 min .001224702622;G<Rphi always",
  "richer b* four-term rho .416840954663 all11 tested incl D149 .607540820372,min n9C1;full7 .416840855903;LP objectives vary/candidate rounded five-crystal minimax G optimum;pointwise worst-margin degenerate0 C1;any b\u2264\u03c6\u21d2M_b\u2264Rphi;finite only",
  "no all-n proof/\u0398;no Rphi\u22640/no g counterexample;R2 positivity refuted;Rphi sole live relaxation unproved;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase54.txt",
  "outputs/independent_n9_C1_corrected.json",
  "scripts/check_n9_bounds.py"
 ]
}
```
