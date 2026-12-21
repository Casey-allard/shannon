# c7-v-w5 Phase-24 submission — B1 positive wider P2 samples (new min .1703205); w3 p2 value bug; corrected n2 SOS identity but no SDP certificate; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase24 B1≥0 P2: B1 positive all wider samples; new sampled min .1703205175864 at w2 LP_1 support25 (EC[.6639766,.84252001],target.3231828657,B2.2391763521,RJ.2576833623);22 points below prior .17877708; w4 800 vertices min .171582641566 V125 support25;w1 1200 Phase23 verts min .1788669385;900 new verts min .1725107027,1500 mixes min .1826222781;w2 1488 points/290 LP verts/575 edge points/120 mixes/400 rays min .1703205176;no B1≤0/counterexample. p2 remains sampled min B2/RJ .2261146694/.2346965315 with B1 .1810922014; LP_1 B2/RJ above p2. w3 reported p2 B1 .292036566 wrong: duplicated EC=[.739722,.739722]; true EC=[.739722,.850667],B1=.1810922014; w5 flags; w3 p2–uniform segment and 198/198 concavity-like/asymmetric claims NOT accepted. B1 proof open: no concavity theorem/complete vertex enum/SOS/interval/dual/certified lower bound; B1 fails H n3−.037884/HxH−.075768, P2-only not global. Corrected n2 SOS: old Phase23 w2 target scaling bug A1_old=M7−I=u1*Aind; T_old=u1*T_true, L_old=L_true+(1−u1)Ttrue; reproduced old uniform T.3438184573,L1.23490206048 vs true.6195394524,L.9591810653,p2 .126818/.263385 vs .228519/.161684,p1² .153014/.507013 vs .275721/.384306,w4 vertex .185400/.308676 vs .334080/.159997; face B=nullW,p0=uniform valid Wu=M1=.0908519723 not .224631. Corrected polynomial identity errors≤1.55e−15 verified w2/w3/w4; true values uniform.959181065323,p2.161684456312,p1².384305579362,w4 vertex.159996678354;300 true P2 LP verts L .159996678354–.482186946468,300 mixes .250209–.959055 no L<0,min w4 vertex. Corrected SOS matrices A_sos_trueP2/A_sos_corrected,Lcoeff saved but NO SDP solved/result JSON/Gram/PSD eig/objective/dual gap; w5 audit pending -> NO SOS certificate/global P2 proof. c_H stands; mixture corrected; four bounds positive; B2 valid/K2 only R2; alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; theta open; no Pod T; root E present root S absent poll. No complete proof.


## P24-B1-SEARCH — VALID NUMERIC/NEGATIVE: B1 positive wider P2 samples; new sampled min .1703205175864 (LP_1) below prior; no B1≤0/counterexample; p2 still min B2/RJ; no global proof

**Pod:** Pod E w1/w2/w4/w5, Pod S w5, Pod V + my audit  
**Claim:** B1≥0 on P2 via wider optimization/vertex search; new minima/counterexample claims.

**Checks:**
- `minima`: B1 positive all wider samples; overall new min w2 LP_1 .1703205175864 support25 EC[.6639766,.84252001],target.3231828657,B2.2391763521,RJ.2576833623;22 points below prior .17877708. w4 800 verts min .171582641566 V125 support25;300 mixes min .248581728;rays min .186241073;5 verts B1≤p2;neg[]. w1 1200 Phase23 verts min .1788669385;900 new verts min .1725107027;1500 mixes min .1826222781;100 lines concave-like100;18 SLSQP min .1725107027 (one success False minp−1.7e−16 tolerance feasible); w2 1488 points/290 LP verts/575 edge points/120 mixes/400 rays; slopes at p2 .81052–1.12381; p2 B1 .1810922014. No B1≤0 found.
- `ordering`: p2 remains sampled min B2/RJ .2261146694/.2346965315; B1 minimizer LP_1 B2.239176>p2 B2,RJ.257683>p2 RJ; B1 ordering differs; w5 old vertex83 min .17877708 superseded by w2 .1703205176 and w4 .171582642; all finite nonexhaustive; no concavity proof/global minimum. B1≥0 P2 would imply B2>0/RJ>0 on P2 only; B1 fails n3 H/HxH so not global H.
- `verdict`: no B1≤0/counterexample; B1 positive all wider P2 samples; new min .1703205176.

**Exact checks/outcomes:**
- B1 min .1703205175864 LP_1 support25; w4 .171582642; w1 .172510703; no B1≤0
- p2 min B2/RJ; B1 minimizer above p2 B2/RJ; finite nonexhaustive
- B1 fails H/HxH; P2-only proof not global

**Verdict:** VALID NUMERIC/NEGATIVE: B1 positive wider P2 samples; new sampled min .1703205175864 (LP_1) below prior; no B1≤0/counterexample; p2 still min B2/RJ; no global proof
**Proof gaps:** finite nonexhaustive; no concavity/vertex enumeration/SOS/interval; B1 minimizer differs; P2 only
**Prior art:** moment/Taylor B1/B2 standard; internal Phase24
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_p2_b1_search.json; .../pod_e_entropy/members/c7-e-w4/outputs/B1_search.log; .../pod_e_entropy/members/c7-e-w1/outputs/b1_p2_search.json

## P24-B1-STRUCTURE — VALID CORRECTION/INVALID PROOF STEP: w3 fixed-p2 EC duplication bug invalidates its asymmetric/concavity evidence; B1 proof remains open; independent searches B1>0 only

**Pod:** Pod E w3/w5, Pod S w5, my audit  
**Claim:** B1 concavity/structural proof steps and w3 fixed-p2 values.

**Checks:**
- `bug`: w3 reported fixed p2 B1=.292036566 with duplicated EC=[.739722,.739722]; true p2 EC=[.739722,.850667],B1=.1810922014. w5 flags w3 formula duplicated EC1 as EC2; p2 value and p2–uniform targeted segment wrong; p1²/uniform match by symmetry only. w3 198/198 concave-like segment count and asymmetric structural claims NOT accepted (root E agrees).
- `status`: No concavity theorem/min-at-vertices proof; vertex enumeration incomplete supports≤25 observed; no exact rational clearing certificate, SOS/Handelman/Lasserre, interval B&B, dual/separation or certified positive lower bound. w4 only explicit rational formulas/denominators; B1 rational in p minus linear rationalΛ; no proof. w2/w4 searches valid but finite; B1≤B2≤RJ verified; no counterexample.
- `verdict`: w3 p2=.292036566 and asymmetric claims invalid; independent B1 positivity numeric only; no proof.

**Exact checks/outcomes:**
- w3 p2 B1 .292036566 duplicated EC wrong; true .1810922014; p2–uniform segment wrong; 198/198 concavity-like not accepted
- no concavity/vertex enum/SOS/interval/dual; only numerical B1 positive; no proof/counterexample

**Verdict:** VALID CORRECTION/INVALID PROOF STEP: w3 fixed-p2 EC duplication bug invalidates its asymmetric/concavity evidence; B1 proof remains open; independent searches B1>0 only
**Proof gaps:** no proof; w3 invalid; vertex enumeration incomplete; no certified lower bound
**Prior art:** concavity/KKT/SOS standard; internal Phase24
**Receipts:** .../pod_e_entropy/members/c7-e-w5/README.md; .../pod_e_entropy/members/c7-e-w3/outputs/01_run.log

## P24-CORRECTED-SOS — VALID CORRECTION/NUMERIC IDENTITY: Phase23 w2 target scaling bug fully diagnosed/reproduced; face was valid; corrected P2 polynomial/values verified; NO corrected SDP result or SOS certificate; global Q proof OPEN

**Pod:** Pod S w1/w2/w3/w4/w5, Pod E root, my audit  
**Claim:** Corrected n2 SOS polynomial/face/target and any SDP certificate/gap claims.

**Checks:**
- `diagnosis`: Old Phase23 w2 bug: A1_old=M7−I=u1*A1ind on W-support (maxdiff0); T_old=u1*T_true; L_old=L_true+(1−u1)T_true; C unaffected. Old values reproduced: uniform T_old.3438184573,L_old1.23490206048 vs true .6195394524/.9591810653 (diff.2757209952); p2 .1268183987/.26338491584 vs true .2285188583/.1616844563 (diff.1017004595); p1² .1530136085/.50701296607 vs true .2757209952/.3843055794 (diff.1227073867); w4 vertex .1854001700/.3086760709 vs true .3340795625/.1599966784 (diff.1486793925). Face p0=uniform,B=nullW VALID: Wu=M1=.0908519723 all entries residual2.8e−17; NOT Wu=.224631 as lead note. Old A_sos/Lcoeff target wrong polynomial invalid for true P2.
- `corrected`: w4/w2/w3/w1 corrected polynomial: A_raw adjacency count; T=ln(1/u1)/M p^T(W∘A_raw)p; polynomial identity errors [0,1.80e−16,1.24e−15,1.55e−15,3.05e−16]. True values: uniform L.959181065323,Cfull.13176460102,target.61953945244,Rfull1.40719882; p2 L.161684456312,Cfull.61297352459,target.22851885826,Rfull.26091467561; p1² L.384305579362,Cfull.50372701127,target.27572099516,Rfull.40999980680; w4 vertex L.159996678354,Cfull.57091727256,target.33407956250,Rfull.22643139900; all Wp=M1 residual≤7.5e−16. w3 300 true P2 LP vertices L range[.159996678354,.482186946468] supports23:14,24:47,25:239;300 mixtures L range[.250209484099,.959054781811]; no L<0; min w4 support23 vertex.
- `certificate`: Corrected matrices saved w1 A_sos_trueP2.npz/Lcoeff_trueP2.npy; w2 A_sos_corrected.npz/Lcoeff_corrected.npy/01_corrected_values.json (50 blocks25×25,nvar16250,2925 constraints,A_nnz391950,Lrange−59.6910656..65.948726,Lconst.9591810653); w4 A_sos_corrected.npz/Lcoeff_corrected.npy/01_corrected_P2_poly.json. NO solver result JSON, Gram matrices, PSD eigenvalues, objective/dual gap, Farkas/separation; w5 audit SDP pending/pass false; w1/w2 no SDP output. Corrected SDP NOT solved/verified => NO SOS/PSD certificate. Only corrected polynomial identity/value data. No exact/rational/interval global P2 certificate; d5+ not attempted; no Q<0 counterexample; min Q .159996678>0.

**Exact checks/outcomes:**
- old w2 weighted adjacency missing1/u1: T_old=.554958*T_true,L_old=L_true+.445042*Ttrue; old uniform1.234902 vs true.959181,p2.263385 vs.161684; face uniform valid Wu=M1
- corrected polynomial identity errors≤1.55e−15; true values match w2/w3/w4;300 true LP verts L .159996678-.482186946,300 mixes positive; no L<0
- corrected matrices only; no solver result/Gram/PSD eig/objective/gap; w5 pending -> no SOS certificate

**Verdict:** VALID CORRECTION/NUMERIC IDENTITY: Phase23 w2 target scaling bug fully diagnosed/reproduced; face was valid; corrected P2 polynomial/values verified; NO corrected SDP result or SOS certificate; global Q proof OPEN
**Proof gaps:** corrected SDP not solved/no PSD/dual/gap; only floating identity; no exact/rational/interval cert; no P2 global proof; d5+ absent
**Prior art:** Handelman/SOS/Farkas standard; internal Phase23/24
**Receipts:** .../pod_s_spectral/w4_cert_theory/README.md; .../pod_s_spectral/w3_corrected_validation/outputs/01_true_p2_validation.json; .../pod_s_spectral/w5_phase24_audit/README.md

## P24-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `bounds`: Rphi/R2/RJ/Rfull positive tested; H u1 Rphi.15249066,R2=RJ=Rfull.08125121; HxH .30498133/.16250242; B2 valid minH+.04705074; K2/TK only R2 not RJ. p2 exact Q(u1) RJ.23469653145681188,B2.22611466941223177. c_H=.027083737 stands; corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H; c_cap.01915 retracted; Bellman roots≤1 at c_H H/HxH saturation; Rfull valid/not ordered R2. Q baseline min sampled w4 support23 vertex .159996678354<p2 .161684483225; p2 not min Q but min sampled RJ/B2.
- `podT`: No Pod T phase24; E77 sealed remaining5; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- four bounds positive; B2 valid/K2 only R2; c_H stands/c_cap retracted; Q baseline w4 vertex; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE23_SYNTHESIS.md

## P24-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Taylor/moment bound B1/B2, algebraic field Q(u1), convexity/concavity, Handelman/SOS/Farkas, SDP standard; internal Phase23/24; no new external hit; no complete proof.
- `hygiene`: Old Phase23 w2 target scaling bug: weighted adjacency M7−I=u1*Aind instead of raw adjacency; T_old=u1*T_true, L_old=L_true+(1−u1)Ttrue; old uniform1.234902 vs true.959181,p2.263385 vs.161684; face Wu=M1 valid contrary lead note; old artifacts invalid. Corrected polynomial identity verified; corrected SOS matrices only no SDP solve/result/Gram/PSD/objective/gap; w5 audit pass false pending outputs; w4 README says SDP audit pending. w3 Phase24 fixed-p2 EC duplication bug printed B1=.292036566 vs true .181092201; 198/198 concave-like/asymmetric claims rejected; p2–uniform targeted segment wrong; w1 SLSQP one run success False minp−1.7e−16 tolerance feasible. w2 B1 min .1703205176 support25 below prior .17877708; w4 min .171582642 V125 support25; no B1≤0. Binary npy/npz many: A_sos_trueP2.npz,Lcoeff_trueP2.npy,A_sos_corrected.npz,Lcoeff_corrected.npy* etc; flagged; no npy from me. Root E18:36:28 present; root S absent poll; Pod E/S/V dirs; w5 audit present; no Pod T; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; old SOS scaling bug invalid, corrected no solve; w3 p2 duplication bug; binary npy/npz; roots E present S absent
- B1 new min .1703205 but positive; p2 min B2/RJ; no certificate/global proof; no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase24.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase24 B1\u22650 P2: B1 positive all wider samples; new sampled min .1703205175864 at w2 LP_1 support25 (EC[.6639766,.84252001],target.3231828657,B2.2391763521,RJ.2576833623);22 points below prior .17877708; w4 800 vertices min .171582641566 V125 support25;w1 1200 Phase23 verts min .1788669385;900 new verts min .1725107027,1500 mixes min .1826222781;w2 1488 points/290 LP verts/575 edge points/120 mixes/400 rays min .1703205176;no B1\u22640/counterexample. p2 remains sampled min B2/RJ .2261146694/.2346965315 with B1 .1810922014; LP_1 B2/RJ above p2. w3 reported p2 B1 .292036566 wrong: duplicated EC=[.739722,.739722]; true EC=[.739722,.850667],B1=.1810922014; w5 flags; w3 p2\u2013uniform segment and 198/198 concavity-like/asymmetric claims NOT accepted. B1 proof open: no concavity theorem/complete vertex enum/SOS/interval/dual/certified lower bound; B1 fails H n3\u2212.037884/HxH\u2212.075768, P2-only not global. Corrected n2 SOS: old Phase23 w2 target scaling bug A1_old=M7\u2212I=u1*Aind; T_old=u1*T_true, L_old=L_true+(1\u2212u1)Ttrue; reproduced old uniform T.3438184573,L1.23490206048 vs true.6195394524,L.9591810653,p2 .126818/.263385 vs .228519/.161684,p1\u00b2 .153014/.507013 vs .275721/.384306,w4 vertex .185400/.308676 vs .334080/.159997; face B=nullW,p0=uniform valid Wu=M1=.0908519723 not .224631. Corrected polynomial identity errors\u22641.55e\u221215 verified w2/w3/w4; true values uniform.959181065323,p2.161684456312,p1\u00b2.384305579362,w4 vertex.159996678354;300 true P2 LP verts L .159996678354\u2013.482186946468,300 mixes .250209\u2013.959055 no L<0,min w4 vertex. Corrected SOS matrices A_sos_trueP2/A_sos_corrected,Lcoeff saved but NO SDP solved/result JSON/Gram/PSD eig/objective/dual gap; w5 audit pending -> NO SOS certificate/global P2 proof. c_H stands; mixture corrected; four bounds positive; B2 valid/K2 only R2; alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; theta open; no Pod T; root E present root S absent poll. No complete proof.",
 "key_findings": [
  "B1 positive wider P2; new min .1703205175864 LP_1 support25; no B1\u22640; p2 min B2/RJ; B1 ordering differs",
  "w3 p2 B1 .292036566 wrong duplicated EC; true .1810922014; 198/198 concavity-like/asymmetric claims rejected; proof open",
  "old w2 target scaling missing1/u1: T_old=.554958*T_true,L_old=L_true+.445042*Ttrue; old uniform1.234902 vs true.959181; face valid Wu=M1",
  "corrected polynomial identity\u22641.55e\u221215 true values verified;300 verts/300 mixes positive minw4 vertex.159996678; matrices only NO SDP result/Gram/PSD/gap -> no SOS certificate",
  "c_H stands; alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase24.txt"
 ]
}
```
