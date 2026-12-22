# c7-v-w5 Phase-32 submission — L=ln3 envelope short by .000944 (c_env −.0001049); support refinements fail; 3-moment positive certificate invalid (dual slack negative); alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Support bound q_i support≤3 ⇒ C_i=Σq_i²∈[1/3,1],Y=−lnC∈[0,L=ln3=1.0986122886681]. n9 best baseline EC[.650216816902,.819798773254,.610892988374,.818746807189,1,.735823056298,1,1,1],μ[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0],var(Y)[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0],actual gaps[0,.002319436706,.017281463891,.000726528389,0,.006785899881,0,0,0] sum .0271133288668353,RJ−.020822570099732,R2.006290758767103. L=ln3 sharp G per level[0,.001819287419,.012555848653,.000552130479,0,.004951196315,0,0,0],sumG=.01987846286594698 (root .01987846 confirmed; w1–w4 agree). RJ+sumG=−.0009441072337848<0 shortfall .000944107; c_env−.000104900803754 negative: L=ln3 envelope still fails to certify R2≥0 at n9. 13 crystals w4: only n9best RJ+G negative −.000944; others positive n6K*+.02053,n9K6+line+.25855,n12K*+K*+.04106,n15K*+n9best+.019586,Hn3+.08125; no R2/Rphi≤0. Support refinement maxsup[3,3,3,3,1,3,1,1,1]; L_i=ln maxsupport same sumG .019878462865947 short .000944; support-class sumG1.72e−5 far worse RJ+G−.02080537; random647 n6 support positive_shortfall_count0 worst L3 shortfall−.016186,support−.018678; no closure. 3-moment claim: w2 raw G3 sum .027085378886721>−RJ would give RJ+sumG3+.006262809>0; w5 recompute sumG3 .027085146353011,RJ+G+.006262576,cenv3+.000695842; BUT G3>actual gap at l1 (.00231952337>.002319436706 w2; .002319438932>.002319436706 w5) and l3 .00072660651>.000726528389; dual_min_f_minus_q_dense negative −7.8e−8..−1e−7; w5 slack negative l1−1.045e−8,l2−3.354e−8,l3−1.178e−8,l5−8.785e−9; dual polynomial violates exp(-y) somewhere; claimed positive R2 certificate UNVERIFIED/INVALID numerically. Pod S w1 moments_crystals broken baseline Dsize1,EC1,H−L−4.955,baseline all_matchFalse ECmaxdiff.389; discard. No valid higher-moment certificate; no analytic proof; actual n9 R2.00629 positive; no R2/Rphi≤0; noΘ; alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T;roots absent poll.


## P32-LNL3-ENVELOPE — VALID ENVELOPE/BASELINE: L=ln3 sharp G sum .01987846 still short of −RJ .02082257 by .000944; fails positive R2/c certificate at n9; other crystals positive; no proof/counterexample

**Pod:** Pod E w1/w2/w3/w4, Pod S w4/w5, Pod V + my audit  
**Claim:** L=ln3 support-sharpened mean+variance Jensen envelope at n9 baseline/all crystals.

**Checks:**
- `validity`: q_i support≤3 ⇒ C_i=Σq_i²∈[1/3,1],Y_i=−lnC_i∈[0,L=ln3=1.0986122886681098]; g_i=E[Y_i]+ln E[e^{-Y_i}]≥0; R2=RJ+Σg. Sharp two-point envelope G(μ,v)=ln[(d²e^{v/d}+v e^{-d})/(d²+v)],d=L−μ, valid lower bound on g at each level (extremizer two-point {a=μ−v/d,L}); G≥0.
- `baseline`: n9 best K baseline EC=[.650216816902,.819798773254,.610892988374,.818746807189,1,.735823056298,1,1,1]; μ=E[Y]=[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0]; var(Y)=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0]; actual gaps g=[0,.002319436706,.017281463891,.000726528389,0,.006785899881,0,0,0]; sumg=.0271133288668353; RJ=−.020822570099732; R2=.006290758767103. L=ln3 G per levels [0,.001819287419,.012555848653,.000552130479,0,.004951196315,0,0,0]; sumG=.01987846286594698 (root .01987846 confirmed; w1/w2/w3/w4 agree; my independent check level1 .001819287419359). RJ+sumG=−.0009441072337848<0; shortfall to zero=.000944107233785; c_env=(sumG+RJ)/9=−.000104900803754 negative. Envelope with L=ln3 still fails to certify R2≥0 at n9 by .000944.
- `crystal_scan`: Pod E w4 13 crystals: n9best RJ+G=−.00094411 negative (only failing); n9K6+line RJ+G+.25855456,n9K*+line+.10178141,n6K+.17730335,n6K*+.02053020,n9 3lines+.24375363,n12K*+K*+.04106039,n12K6+K6+.35460670,n12K6+K*+.19783355,n15K*+n9best+.01958609,n15K6+n9best+.17635924,n15K*+K*+line+.12231161,Hn3+.08125121 all positive; gap actual vs G: n9best .02711333 vs .01987846 short .007234866. No negative R2/counterexample.

**Exact checks/outcomes:**
- C_i∈[1/3,1],Y∈[0,L=ln3]; sharp G formula; baseline G sum .0198784628659, actual gap .0271133288668,RJ−.0208225700997
- RJ+sumG=−.00094410723<0 shortfall .000944107,c_env−.00010490080 negative: envelope fails positive c at n9
- 13 crystals only n9best RJ+G negative −.000923? exact−.00094411; others positive incl n6K*+.02053,n12K*+K*+.04106,n15K*+n9best+.019586; no R2 counterexample

**Verdict:** VALID ENVELOPE/BASELINE: L=ln3 sharp G sum .01987846 still short of −RJ .02082257 by .000944; fails positive R2/c certificate at n9; other crystals positive; no proof/counterexample
**Proof gaps:** mean+variance envelope insufficient at n9; no higher-moment valid bound; no uniform proof; noΘ
**Prior art:** bounded-variable log-mgf/Jensen envelope standard; internal Phase32
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/envelope_n9.json; .../pod_e_entropy/members/c7-e-w3/outputs/01_run.log; .../pod_e_entropy/members/c7-e-w4/outputs/envelope_all.json

## P32-SUPPORT-REFINEMENT — VALID NEGATIVE: support-sharpened Li/class envelopes do not close n9 gap; Li same .01987846 short .000944; class much worse; random647 all shortfall negative; no certificate

**Pod:** Pod E w1/w3/w4, Pod S w4 + my audit  
**Claim:** Support-aware L_i=ln(max support per level)/support-class/atomic refinement to close n9 gap.

**Checks:**
- `support`: n9 baseline max support per level [3,3,3,3,1,3,1,1,1] (levels with support3 random; levels4,6,7,8 deterministic1). Support masses by level: l1 all3; l2 0/.207041/.792959; l3 .100206/.171278/.728516; l4 0/.464006/.535994; l5 all1; l6 .100206/.145621/.754173; l7-9 all1. Setting L_i=ln(max_support_i): random levels L=ln3, deterministic L=0 → same G sum .01987846286594698 and same shortfall .000944107233785 (w1 sumG_smax equals sumG_Lln3; w3 log sumG_levelmaxs same). Support-class mixture envelope sumG_class=1.72016552398e−05, RJ+sumGclass=−.0208053684445 (far worse shortfall−.02080537). No level max support2-only; no tighter L closes gap.
- `random_scan`: Pod S w4 random n6 scan647 crystals: positive_shortfall_count0; worst shortfall L3=−.0161861693629, support=−.0186779485031 (RJ−.0115689153434,R2.0219554322,gap.033524347569,G_L3.027755084706,G_support.030246863846,maxsup[3,3,3,2,1,1]); support-aware envelope fails even more instances than L3 in this random scan. No proof/certified positivity.

**Exact checks/outcomes:**
- smax per level [3,3,3,3,1,3,1,1,1]; support masses confirm no maxsupport2-only; Li refinement same G sum .019878462865947 shortfall .000944107
- support-class sumG1.720e−05 far worse RJ+G−.02080537; random647 n6 positive_shortfall_count0,worst L3 shortfall−.016186,support−.018678
- no closing support-aware envelope; no proof R2≥0

**Verdict:** VALID NEGATIVE: support-sharpened Li/class envelopes do not close n9 gap; Li same .01987846 short .000944; class much worse; random647 all shortfall negative; no certificate
**Proof gaps:** no valid support-aware lower bound closing gap; no proof all crystals; noΘ
**Prior art:** support-bounded Jensen envelope/atomic distribution standard; internal Phase32
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/envelope_n9.json; .../pod_s_spectral/w4_atomic_envelope/outputs/01_envelopes.json

## P32-THREE-MOMENT — OVERCLAIM/UNVERIFIED NUMERICALLY: 3-moment G3 exceeds actual gaps per-level and dual polynomial violates f (negative slack ~1e−8); its positive R2 certificate is not valid; no proof of R2≥0

**Pod:** Pod S w2/w5, Pod V + my audit  
**Claim:** 3-moment (mean,variance,third moment) envelope G3 and claimed positive R2 certificate.

**Checks:**
- `claim`: Pod S w2 raw G3 per levels: l1 .002319523369806786,l2 .017264810756418836,l3 .000726606510193156,l5 .006774438250302606; sumG3=.027085378886721384; RJ+sumG3=.006262808786989>0. Pod S w5 independent G3 values sumG3=.027085146353011236,RJ+sumG3=.00626257625328>0,cenv3=.0006958418059 positive, pass test True. If valid this would certify R2>0 at n9 baseline.
- `invalidity`: G3 is NOT a verified lower bound: w2 values exceed actual gap at l1 (.00231952337>.002319436706) and l3 (.00072660651>.000726528389); w2 dual_min_f_minus_q_dense negative l1−7.834e−8,l2−4.026e−8,l3−9.956e−8,l5−9.911e−8 (dual polynomial below exp(-y) somewhere ⇒ no lower-bound certificate). w5 recompute also has G3>actual at l1 .002319438932>.002319436706 and l3 .000726526?; reports negative slack −1.045e−8 l1,−3.354e−8 l2,−1.178e−8 l3,−8.785e−9 l5; i.e. G3−g positive. Its 'pass test True' ignores negative dual slack. Moment primal residual3e−15 but dual optimizer violation ~1e−8 and G3>actual per-level; no interval/rigorous error control. Therefore the claimed 3-moment lower bound/positive c is UNVERIFIED/INVALID NUMERICALLY; total sum below actual only2.8e−5 coincidentally while individual levels exceed actual. Cannot use to certify R2≥0.
- `scope`: No valid 3-moment certificate; no counterexample to R2 positivity (actual R2=.006290758767>0); optimizer dual slack/artifact; higher-moment envelope not proved.

**Exact checks/outcomes:**
- w2 G3 sum .027085378887 would imply RJ+sumG3+.006262809>0 but G3>actual l1,l3; dual_min_f_minus_q dense negative −7.8e−8..−1e−7
- w5 G3 sum .027085146353,RJ+sumG3+.006262576 positive cenv3+.00069584 but slack negative l1−1.04e−8,l2−3.35e−8,l3−1.18e−8,l5−8.79e−9; G3>actual
- dual polynomial invalid/non-certified; positive R2 claim artifact; actual R2.006290758767 positive; no proof/counterexample

**Verdict:** OVERCLAIM/UNVERIFIED NUMERICALLY: 3-moment G3 exceeds actual gaps per-level and dual polynomial violates f (negative slack ~1e−8); its positive R2 certificate is not valid; no proof of R2≥0
**Proof gaps:** dual feasibility negative, no rigorous certificate/interval error; optimizer tolerance exceeds slack; no uniform proof; noΘ
**Prior art:** 3-moment log-mgf/SOS optimizer standard; internal Phase32
**Receipts:** .../pod_s_spectral/w2_3moment_envelope/outputs/02_g3_raw.json; .../pod_s_spectral/w5_phase32_audit/outputs/phase32_audit.log

## P32-CRYSTAL-SCAN-THEORY — VALID SCAN/THEORY: C_i≥1/3 valid; only n9best fails L=ln3 envelope; no R2/Rphi≤0; no valid higher-moment certificate; Pod S w1 broken output discarded

**Pod:** Pod E w3/w4, Pod S w4/w1/w5 + my audit  
**Claim:** All-crystal support/moment scan, C_i≥1/3 claim, any R2/Rphi≤0 counterexample or proof.

**Checks:**
- `scan`: w4 13 crystals table above; only n9best RJ+sumG negative −.000944; all others positive. Random n6 support scan647 shortfall negative. Support ≤3 verified at baseline maxsup [3,3,3,3,1,3,1,1,1]; C_i values all in[1/3,1]; EC all≥.5306; C_i≥1/3 claim valid for q_i on≤3 symbols (C=Σq²≥1/s≥1/3). Deterministic levels mass1 at support1.
- `bugs`: Pod S w1_moments_crystals baseline_validation all_match False: EC_maxdiff .389107,mu_maxdiff .510115,var_maxdiff .029922,k3_maxdiff .0129276; it reports n9 baseline D_size1, EC_i=1,RJ0,H−L−4.9556 nonsense; its crystal evaluator broken, not used. Pod S w5 3-moment pass invalid; Pod S w4 support scan valid. Pod S w2 raw moments3 sum_actual_gaps .0271133288668,sum_mu1.655838573803912 consistent; G3 invalid.
- `meaning`: No R2≤0/Rphi≤0 counterexample; actual n9 R2.006290758767 positive but mean+variance L=ln3 envelope fails by.000944; support refinement no closer; valid 3-moment certificate absent; no analytic proof Σg≥−RJ or all-n R2/Rphi positivity; noΘ.

**Exact checks/outcomes:**
- 13 crystals only n9best RJ+G−.000944; others positive; random647 support shortfall negative; no R2/Rphi≤0
- C_i≥1/3,Y≤ln3 valid; support max [3,3,3,3,1,3,1,1,1]; no closer support envelope
- w1 moments_crystals baseline validation False/nonsense EC1,Dsize1,H−L−4.955 discarded; w5 invalid 3moment; no proof/counterexample

**Verdict:** VALID SCAN/THEORY: C_i≥1/3 valid; only n9best fails L=ln3 envelope; no R2/Rphi≤0; no valid higher-moment certificate; Pod S w1 broken output discarded
**Proof gaps:** envelope insufficient; 3moment uncertified; no uniform proof; no counterexample R2/Rphi; noΘ
**Prior art:** Rényi/log-collision/support envelope standard; internal Phase32
**Receipts:** .../pod_e_entropy/members/c7-e-w4/outputs/envelope_all.log; .../pod_s_spectral/w4_atomic_envelope/outputs/01_envelopes.json; .../pod_s_spectral/w2_3moment_envelope/outputs/01_moments3.json

## P32-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P15;R2/Rphi positive tested incl n15;L=ln3 envelope fails positive c at n9;actual n9 R2.006290758767 positive;H−L positive. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H=.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested;Lln3 envelope negative c;R_J/Rfull fail only relaxations;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no valid envelope c;no uniform R2/Rphi proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE31_SYNTHESIS.md

## P32-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Bounded-variable log-mgf/Jensen envelope, moment/SOS dual polynomial, support bounds q_i≤3/C≥1/3 standard; internal Phase31/32; no new external prior hit.
- `hygiene`: Pod S w1_moments_crystals broken baseline: D_size1,EC_i1,RJ0,H−L−4.9556,baseline_validation all_matchFalse ECmaxdiff.3891,mu.5101,var.02992,k3.01293; discard. Pod S w2 G3 raw dual_min_f_minus_q_dense negative (−7.8e−8..−1e−7) and G3>actual at l1,l3; w5 G3 recompute negative slack l1−1.045e−8,l2−3.354e−8,l3−1.178e−8,l5−8.785e−9; its pass test True/RJ+sumG3+.006262576 invalid as certificate. w4 support random scan647 positive_shortfall_count0,worst negative; w4 13 crystals only n9best negative. Pod E w1/w2/w3/w4 agree L=ln3 sumG .019878462865947,RJ+G−.00094410723,cenv−.0001049008. Root E/S absent poll; no Pod T; binary npys prior flagged; no npy from me; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; w1 moments broken; w5 3moment slack negative invalid pass; w4 support scan negative; only n9best Lln3 fails
- no valid higher-moment cert; no R2/Rphi≤0; no proof; no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase32.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Support bound q_i support\u22643 \u21d2 C_i=\u03a3q_i\u00b2\u2208[1/3,1],Y=\u2212lnC\u2208[0,L=ln3=1.0986122886681]. n9 best baseline EC[.650216816902,.819798773254,.610892988374,.818746807189,1,.735823056298,1,1,1],\u03bc[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0],var(Y)[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0],actual gaps[0,.002319436706,.017281463891,.000726528389,0,.006785899881,0,0,0] sum .0271133288668353,RJ\u2212.020822570099732,R2.006290758767103. L=ln3 sharp G per level[0,.001819287419,.012555848653,.000552130479,0,.004951196315,0,0,0],sumG=.01987846286594698 (root .01987846 confirmed; w1\u2013w4 agree). RJ+sumG=\u2212.0009441072337848<0 shortfall .000944107; c_env\u2212.000104900803754 negative: L=ln3 envelope still fails to certify R2\u22650 at n9. 13 crystals w4: only n9best RJ+G negative \u2212.000944; others positive n6K*+.02053,n9K6+line+.25855,n12K*+K*+.04106,n15K*+n9best+.019586,Hn3+.08125; no R2/Rphi\u22640. Support refinement maxsup[3,3,3,3,1,3,1,1,1]; L_i=ln maxsupport same sumG .019878462865947 short .000944; support-class sumG1.72e\u22125 far worse RJ+G\u2212.02080537; random647 n6 support positive_shortfall_count0 worst L3 shortfall\u2212.016186,support\u2212.018678; no closure. 3-moment claim: w2 raw G3 sum .027085378886721>\u2212RJ would give RJ+sumG3+.006262809>0; w5 recompute sumG3 .027085146353011,RJ+G+.006262576,cenv3+.000695842; BUT G3>actual gap at l1 (.00231952337>.002319436706 w2; .002319438932>.002319436706 w5) and l3 .00072660651>.000726528389; dual_min_f_minus_q_dense negative \u22127.8e\u22128..\u22121e\u22127; w5 slack negative l1\u22121.045e\u22128,l2\u22123.354e\u22128,l3\u22121.178e\u22128,l5\u22128.785e\u22129; dual polynomial violates exp(-y) somewhere; claimed positive R2 certificate UNVERIFIED/INVALID numerically. Pod S w1 moments_crystals broken baseline Dsize1,EC1,H\u2212L\u22124.955,baseline all_matchFalse ECmaxdiff.389; discard. No valid higher-moment certificate; no analytic proof; actual n9 R2.00629 positive; no R2/Rphi\u22640; no\u0398; alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots absent poll.",
 "key_findings": [
  "C_i\u2208[1/3,1],Y\u2208[0,ln3];L=ln3 sharp G sum .019878462865947, actual gap .027113328866835,RJ\u2212.020822570099732;RJ+G\u2212.000944107<c0 c_env\u2212.0001049008 negative",
  "13 crystals only n9best fails RJ+G \u2212.000944; others positive; random647 support scan shortfall negative; no R2/Rphi\u22640",
  "support Li refinement same G; class sumG1.72e\u22125 worse; no closure",
  "3moment G3 sum would certify +.0062628 but G3>actual at l1/l3 and dual slack negative ~1e\u22128 \u2192 invalid numeric certificate/overclaim; w1 moments_crystals broken",
  "no valid higher-moment cert;no proof/counterexample;alphaC74 only[108,112]never108 upper;no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase32.txt"
 ]
}
```
