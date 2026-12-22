# c7-v-w5 Phase-30 submission — n15 5D hitting P15 crystals; no R2/Rphi≤0 (n15 minima R2+.03703787,Rphi+.77753265); n9 local no R2 improvement; H−L1.47017318; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n15 5D K≤F7^15 hitting{3,4}: Ksize16807 nonzero16806,K∩D15=0,Kperp282475249 exact P15 u1 minimizer W^{⊗15}p=θ^-15 1; H−L=10ln7−15lnθ=1.4701731768522608 positive; MITM split7+8 total8748 offsets. Direct sums additive R2/Rphi positive: K6+n9shear D507,Ea4.813531144535,Cfull.062515717320,Rfull−.062171215949,RJ.084826196800,R2.196544231793,Rphi.845251625348; K*+n9shear D429,Ea4.571635513152,Cfull.064350402068,Rfull+.051346895947,RJ−.041220690059,R2.037037866742,Rphi.844626153262; K6+K6+line R2.461758157141,Rphi.810130764072; K*+K*+line R2.142745427039,Rphi.808879819899; K6+K*+line R2.302251792090,Rphi.809505291986; line^5 R2.406256055,Rphi.762453300. Pod E w2 updated268 planes: any_R2≤0 False,any_Rphi≤0 False; minR2.03703786674205434=K*+n9shear,minRphi.8088798198991873=K*+K*+line,minRfull−.693963327863 shear_lead_lead_20,R2.635855110650,Rphi.970192372933; R2/Rphi negative examples empty. Pod E w4 final311 shears/335 hits: negative_R2=[],negative_Rphi=[]; minR2+.03703786674205345 at K*+n9best D429; minRphi+.777532645768 at n12(K*+2lines)+line_sh26 D363,Ea4.305031078323,Cfull.066359705478,Rfull+.177593433246,R2.283953109013. Combined n15 tested minima R2+.03703786674205345,Rphi+.777532645768 both positive; n15 worse than n9 minima .006290758767/.429682791149; never crossed below n9. n9 local optimization: all9! orders minR2 .006290758767 at identity, minRphi .4640451913723722 (same K improved),512 sign flips invariant;162 single edits,5184 hillclimb,300 multiedit,13909 strong tests no R2 lower than baseline .006290758767; global n9 Rphi+.429682791149 other K; both positive. n15 R_J/Rfull negative only relaxations; actual H−L positive. No R2/Rphi≤0; nonexhaustive;float64 no cert;no uniform proof;noΘ. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T;root E absent poll;Pod S w5 early passfalse.


## P30-N15-DIRECT-TRIE — VALID TRIE/IDENTITIES: all n15 direct sums R2/Rphi positive; hitting/P15/additivity verified; no certificate/global proof

**Pod:** Pod E w1/w3/w4, Pod S w5, Pod V + my audit  
**Claim:** n15 5D hitting K, exact P15 membership, MITM D-trie, direct-sum R2/Rphi.

**Checks:**
- `values`: 5D K≤F7^15 hitting{3,4}: Ksize16807 nonzero16806,K∩{0,±1,±2}^15=0,K⊂A15,Kperp7^10=282475249 exact P15 u1 minimizer W^{⊗15}p=θ^-15 1; D=Kperp∩{0,±1}^15,W_d=u1^wt/Z; H−L=10ln7−15lnθ=1.4701731768522608>0. MITM split7+8 enumerates2187+6561 signed halves,match5 syndromes,total8748 offsets vs3^15=14348907. Direct sums: K6+n9shear D507,Ea4.813531144535,target2.834508492686,Cfull.062515717320,Rfull−.062171215949,RJ.084826196800,R2.196544231793,Rphi.845251625348. K*+n9shear D429,Ea4.571635513152,target2.692065200867,Cfull.064350402068,Rfull+.051346895947,RJ−.041220690059,R2.037037866742,Rphi.844626153262. K6+K6+line D507,R2.461758157141,Rphi.810130764072,RJ.292548745?,Rfull−.049442790547. K*+K*+line D363,R2.142745427039,Rphi.808879819899,RJ.040454971169,Rfull.177593433246. K6+K*+line D429,R2.302251792090,Rphi.809505291986,RJ.166501858?,Rfull.064075321349. line^5 R2.406256055,Rphi.762453300,RJ.406256055,Rfull.406256055. All R2/Rphi positive; additive matches≤1e−14 (w1 checks). Pod E w1 trie15/w3/w4 agree; Pod V w4 audit n12 direct baseline; no n15 negative.
- `scope`: float64 numeric; MITM D exact filtering; no interval/rational cert; direct sums positive R2/Rphi; R_J/Rfull negative at some; no global proof.

**Exact checks/outcomes:**
- K16807 nonzero16806 hitting,K∩D15=0,Kperp282475249 exact P15 W^{⊗15}p=θ^-15 1;MITM8748 offsets
- K6+n9shear D507,R2.196544231793,Rphi.845251625348,RJ.084826196800,Rfull−.062171215949;K*+n9shear D429,R2.037037866742,Rphi.844626153262,RJ−.041220690059,Rfull+.051346895947
- K6+K6+line R2.461758157141,Rphi.810130764072;K*+K*+line .142745427039,.808879819899;K6+K*+line .302251792090,.809505291986;line^5 .406256055,.762453300; H−L1.470173176852 positive

**Verdict:** VALID TRIE/IDENTITIES: all n15 direct sums R2/Rphi positive; hitting/P15/additivity verified; no certificate/global proof
**Proof gaps:** float64 only; direct sums only; R_J/Rfull positivity fails at some; no Θ
**Prior art:** Fourier/trie DP/MITM/hitting standard
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/trie15.json; .../pod_e_entropy/members/c7-e-w4/outputs/hitting5d_n15.log

## P30-N15-SEARCH-NO-R2-PHI — VALID NUMERIC/NEGATIVE: no R2≤0/Rphi≤0 found in n15 tested planes/shears; R2/Rphi positive; minima +.03703787/+.77753265 positive; no counterexample; open uniform proof

**Pod:** Pod E w2/w4, Pod S w4, Pod V + my audit  
**Claim:** Search n15 5D hitting K for R2≤0/Rphi≤0; minima/coverage.

**Checks:**
- `w2`: Pod E w2 updated268 planes (was56): any_R2≤0 False,any_Rphi≤0 False. minR2=.03703786674205434 at K*+n9shear direct_kstar_n9n6 D429,Ea4.571635513152,Cfull.064350402068,Rfull+.051346895947,RJ−.041220690059,R2.037037866742,Rphi.844626153262. minRphi=.8088798198991873 at K*+K*+line D363,Ea4.305031078323,Cfull.066359705478,Rfull+.177593433246,RJ.040454971169,R2.142745427039,Rphi.808879819899. minRfull=−.693963327863 at shear_lead_lead_20 Hcube795,Ea6.011025437648,Cfull.058093309617,Rfull−.693963327863,RJ.350152094095,R2.635855110650,Rphi.970192372933. R2_negative_examples[],Rphi_negative_examples[].
- `w4`: Pod E w4 hitting5d_n15 final311 shears/335 hits: negative_R2=[],negative_Rphi=[]. minR2=.03703786674205345 at K*+n9best basis[[4,2,1,4,3,0,0,0,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,4,5,0,2,5,1,1,0,0],[0,0,0,0,0,0,5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],D429,Ea4.571635513152,Cfull.064350402068,Rfull+.051346895947,R2.037037866742,Rphi.844626153262. minRphi=.777532645768 at n12(K*+2lines)+line_sh26 basis[[4,2,1,4,3,0,0,0,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,1,2,3,0,0,0,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],D363,Ea4.305031078323,Cfull.066359705478,Rfull+.177593433246,R2.283953109013,Rphi.777532645768.
- `combined`: Combined n15 tested minima R2+.03703786674205345 (w2/w4 K*+n9shear) and Rphi+.777532645768 (w4) both positive; n15 worse than n9 minima .006290758767/.429682791149; n15 worse than n12 best .04391? n15 R2 .03704 lower than n12 .043910864 but still above n9; no crossing below n9. 268 w2 planes+311 shears/335 hits evaluations; nonexhaustive; float64 no exact minima/cert. No R2≤0/Rphi≤0; no Θ.
- `negative_info`: n15 R_J negative K*+n9shear−.041220690059 (same as n6K*−.040796? additive n9 RJ +.0604?); other RJ may negative; Rfull negative K6+n9shear−.062171215949 plus shear min−.693963327863; only relaxations fail; R2/Rphi positive at all tested; H−L1.470173176852 positive.

**Exact checks/outcomes:**
- w2 updated268 planes any_R2≤0 false,any_Rphi≤0 false;minR2.037037866742,minRphi.808879819899,minRfull−.693963327863
- w4 final311 shears/335 hits minR2+.037037866742 positive at K*+n9best;minRphi+.777532645768 positive at n12(K*+2lines)+line_sh26;negative_R2/Rphi empty
- combined n15 minima R2+.037037866742,Rphi+.777532645768 positive; worse than n9 .00629076/.42968279; nonexhaustive;no proof;noΘ

**Verdict:** VALID NUMERIC/NEGATIVE: no R2≤0/Rphi≤0 found in n15 tested planes/shears; R2/Rphi positive; minima +.03703787/+.77753265 positive; no counterexample; open uniform proof
**Proof gaps:** coverage nonexhaustive;float64 no cert;n15 did not beat n9 minima;noΘ
**Prior art:** n15 hitting/trie DP/MITM standard
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_n15_hitting_search.json; .../pod_e_entropy/members/c7-e-w4/outputs/hitting5d_n15.json

## P30-N9-LOCAL-OPT — VALID NEGATIVE/LOCAL: n9 local searches do not lower R2 below +.006290758767; Rphi baseline order improves to+.46404519 but global +.429682791149 remains; no R2/Rphi≤0

**Pod:** Pod S w1/w2/w4/w5, Pod E, Pod V + my audit  
**Claim:** n9 local optimization of R2/Rphi: all-order, row edits, hillclimb, independent strong search; any improvement below .006290758767 or counterexample.

**Checks:**
- `orders`: Pod S w1 all9! orders via512-subset DP for n9 bestR2 K base rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: minR2=.006290758767102833 at identity perm[0..8]; no order lowers R2. minRphi=.4640451913723722 (improved from .516431574789) at perm[6,1,0,2,...] same K; all512 sign flips invariant maxdiff0; Rfull order invariant .003175784868793885. Random5000 orders minR2 same;minRphi same .464045.
- `edits`: Pod S w2 single-entry edits162 all rank3,41 hitting; no R2 improvement (best still .006290758767); rphi best single .47709511504; r2 hillclimb5184 evals best .006290758767 steps0;300 multiedit improvements0; rphi hillclimb8586 evals best .472840297436 (worse than w1 all-order .464045 for same K). Pod S w4 independent strong search13909 tests shear/random/hillclimb/permutations/row-ops/SA: best R2 baseline .006290758767102833, lower_than_baseline_R2_count0, negative_R2_count0; best Rphi .4296827911491303 same prior n9 other K, positive. Pod E w2/w3/w4 n15 also embed n9? no new n9 lower.
- `verdict`: No n9 local optimization lowers R2 below .006290758767; Rphi for baseline K lowered to .46404519 but global n9 Rphi min remains +.429682791149; both positive; no counterexample; local/not exhaustive outside sampled n9 space.

**Exact checks/outcomes:**
- all9! orders minR2 .006290758767 at identity;minRphi .464045191372 for same K;512 sign flips invariant
- 162 edits no R2 improvement;hillclimb5184/multiedit300 no improvement;strong13909 bestR2 baseline,0 lower/0 negative
- bestRphi global n9+.429682791149 positive; no R2 reduction;no counterexample

**Verdict:** VALID NEGATIVE/LOCAL: n9 local searches do not lower R2 below +.006290758767; Rphi baseline order improves to+.46404519 but global +.429682791149 remains; no R2/Rphi≤0
**Proof gaps:** local/random coverage only; no exhaustive n9 space; no uniform proof; noΘ
**Prior art:** Row/order/trie optimization standard; internal Phase30
**Receipts:** .../pod_s_spectral/w1_perm_exhaust/outputs/01_perm_exhaustive_dp.json; .../pod_s_spectral/w2_row_edits/outputs/03_summary.json; .../pod_s_spectral/w4_independent_opt/outputs/01_strong_search.json

## P30-N15-THEORY — VALID THEORY: n15 Kperp crystals exact P15 u1 minimizers; R2/Rphi positive tested/open; R_J/Rfull relaxation positivity fails; noΘ

**Pod:** Pod E w3/w4, Pod S w3/w5 + my audit  
**Claim:** 5D hitting K≤F7^15 theory, exact P15 minimizer, bounds and Θ.

**Checks:**
- `theory`: K≤F7^15 dim5 hitting{3,4} ↔ PG(4,7)2801 projective points/16806 nonzero vectors each has some coordinate±3; cover all three magnitude classes; K∩{0,±1,±2}^15=0; K⊂A15 zero-mode union; uniform p Kperp size7^10=282475249 exact P15 u1 minimizer W^{⊗15}p=θ^-15 1 all vertices; H(p)=10ln7,L=15lnθ,H−L=10ln7−15lnθ=1.4701731768522608>0. D=Kperp∩{0,±1}^15; MITM/trie.
- `meaning`: Tested n15 R2/Rphi positive; minima R2+.03703787,Rphi+.77753265 positive; R_J/Rfull negative only relaxations; actual H−L1.470173176852 positive. No counterexample to R2/Rphi/Θ; uniform R2/Rphi positivity unproved; no all-n proof; no Θ; no invalid support-E L. n15 did not beat n9 minima.

**Exact checks/outcomes:**
- 5D hitting K⊂A15,K∩D15=0⇒uniform Kperp exact P15 W^{⊗15}p=θ^-15 1;H−L1.470173176852
- tested R2/Rphi positive;min+.03703787/.77753265;R_J/Rfull negative only relaxations
- no counterexample R2/Rphi/Θ;no uniform proof;noΘ

**Verdict:** VALID THEORY: n15 Kperp crystals exact P15 u1 minimizers; R2/Rphi positive tested/open; R_J/Rfull relaxation positivity fails; noΘ
**Proof gaps:** no uniform R2/Rphi proof;nonexhaustive;n15 not beat n9;noΘ
**Prior art:** Fourier/hitting/PG(4,7)/trie MITM standard
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_s_spectral/w3_near_min_theory/outputs/01_r2_analysis.json

## P30-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6/P9/P12/P15;R2/Rphi positive tested incl n15;actual H−L positive.H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H=.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested;R_J/Rfull fail only relaxations;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no uniform R2/Rphi proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE29_SYNTHESIS.md

## P30-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fourier support/hitting subspaces/PG(4,7),MITM/trie DP,Rényi/collision/phi convex envelope,row/order optimization standard; internal Phase30; no new external prior hit.
- `hygiene`: Pod E w2 output grew56→268 planes; minR2 stayed K*+n9shear .037037866742; minRphi changed K*+K*+line .808879819899; w4 final311 shears/335 hits minRphi .777532645768 lower at n12(K*+2lines)+line_sh26,minR2 .037037866742 same. Root E absent poll; Pod S w5 early passfalse pending w1/w2/w4; core direct sums maybe verified? n9 w1 all9! orders minRphi .46404519 lower than w2 hillclimb .472840 but global n9 Rphi .429682791149 other K still lower; n9 R2 baseline .006290758767 never lowered (162 edits,5184 hillclimb,300 multiedit,13909 strong tests all no lower). n15 min R2 .03704 above n9 .00629; n15 min Rphi .77753 above n9 .42968. No R2/Rphi≤0; nonexhaustive; float64 no interval/rational cert; binary npys prior flagged;no npy from me. No Pod T; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal;Pod E w2 56→268,w4 final311 shears/335 hits;minR2.03703787,minRphi.77753265 positive
- n9 local all9!orders;R2 never below.006290758767;Rphi baseline .464045 vs global .42968279;no R2/Rphi≤0;no uniform proof;no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase30.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n15 5D K\u2264F7^15 hitting{3,4}: Ksize16807 nonzero16806,K\u2229D15=0,Kperp282475249 exact P15 u1 minimizer W^{\u229715}p=\u03b8^-15 1; H\u2212L=10ln7\u221215ln\u03b8=1.4701731768522608 positive; MITM split7+8 total8748 offsets. Direct sums additive R2/Rphi positive: K6+n9shear D507,Ea4.813531144535,Cfull.062515717320,Rfull\u2212.062171215949,RJ.084826196800,R2.196544231793,Rphi.845251625348; K*+n9shear D429,Ea4.571635513152,Cfull.064350402068,Rfull+.051346895947,RJ\u2212.041220690059,R2.037037866742,Rphi.844626153262; K6+K6+line R2.461758157141,Rphi.810130764072; K*+K*+line R2.142745427039,Rphi.808879819899; K6+K*+line R2.302251792090,Rphi.809505291986; line^5 R2.406256055,Rphi.762453300. Pod E w2 updated268 planes: any_R2\u22640 False,any_Rphi\u22640 False; minR2.03703786674205434=K*+n9shear,minRphi.8088798198991873=K*+K*+line,minRfull\u2212.693963327863 shear_lead_lead_20,R2.635855110650,Rphi.970192372933; R2/Rphi negative examples empty. Pod E w4 final311 shears/335 hits: negative_R2=[],negative_Rphi=[]; minR2+.03703786674205345 at K*+n9best D429; minRphi+.777532645768 at n12(K*+2lines)+line_sh26 D363,Ea4.305031078323,Cfull.066359705478,Rfull+.177593433246,R2.283953109013. Combined n15 tested minima R2+.03703786674205345,Rphi+.777532645768 both positive; n15 worse than n9 minima .006290758767/.429682791149; never crossed below n9. n9 local optimization: all9! orders minR2 .006290758767 at identity, minRphi .4640451913723722 (same K improved),512 sign flips invariant;162 single edits,5184 hillclimb,300 multiedit,13909 strong tests no R2 lower than baseline .006290758767; global n9 Rphi+.429682791149 other K; both positive. n15 R_J/Rfull negative only relaxations; actual H\u2212L positive. No R2/Rphi\u22640; nonexhaustive;float64 no cert;no uniform proof;no\u0398. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;root E absent poll;Pod S w5 early passfalse.",
 "key_findings": [
  "n15 direct sums additive R2/Rphi positive;H\u2212L1.470173176852;MITM8748 offsets",
  "w2 updated268 planes minR2.037037866742,minRphi.808879819899 positive;minRfull\u2212.693963327863;no R2/Rphi\u22640",
  "w4 final311 shears/335 hits minR2+.037037866742 positive,minRphi+.777532645768 positive;negative empty;n15 worse than n9 minima",
  "n9 local all9!orders minR2.006290758767 at identity,minRphi.464045191372; no R2 lower in162 edits/5184 hillclimb/300 multiedit/13909 strong;global n9 Rphi.429682791149 positive",
  "R_J/Rfull negative only relaxations;no R2/Rphi\u22640;no uniform proof;alphaC74 only[108,112]never108 upper;no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase30.txt"
 ]
}
```
