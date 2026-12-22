# c7-v-w5 Phase-28 submission — n9 hitting P9 crystals; no R2/Rphi≤0 found (min R2 +.00629, Rphi +.42968); n9 R_J/Rfull negative; H−L .882103906111; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n9 3D K≤F7^9 hitting{3,4} ⇒ K⊂A9,K∩{0,±1,±2}^9={0},p uniform Kperp(size117649) exact P9 u1 minimizer W^{⊗9}p=θ^-9 1. D=Kperp∩{0,±1}^9; row K_x(x+d)=W_d/Z translation invariant; D-trie computes once. Direct sums verified: K6⊕L3 D39,Ea2.776535152101,target1.634997724655,R2=.271504684115,Rphi=.481310713513,Rfull.01590421027,RJ.18689997809; K*⊕L3 D33,R2=.111998319064,Rphi=.480685241426; three lines D27,R2=.243753633266,Rphi=.457471988861; actual H−L=6ln7−9lnθ=.882103906111 positive. Pod E w2 greedy5000 attempts found5064 n9 hitting K: any_R2≤0 False, any_Rphi≤0 False, any_RJ≤0 True, any_Rfull≤0 True. min R2 +.0168677471799865 at greedy_3113 (Rfull+.003175784869,RJ−.000315681992688,R2+.016867747180,Rphi+.519132699345); min Rphi +.432682737283096 at greedy_430 (R2.187077158211); min Rfull−.077177144824216 at greedy_1 (RJ.309302365807,R2.424640250600,Rphi.680414989889). Pod S w4 shear/local3125 tests: best_R2 +.006290758767102833 positive at K rows base_key[4,5,0,2,5,1,5,3,4,5,5,6],phi[[1,6],[0,1],[0,1]],Rfull+.003175784869,RJ−.020822570099733,R2+.006290758767,Rphi+.516431574789; best_Rphi +.429682791149 at K[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],Rfull−.047144442521,RJ.202629573138,R2.261451487651. No R2≤0/Rphi≤0 found in tested 5064+3125 planes; minima R2+.006290758767,Rphi+.429682791149 positive; lower R2 than w2 but positive. n9 R_J and Rfull positivity fail at some tested P9 crystals, only those relaxations; R2/Rphi survive tested, uniform proof OPEN. Scans nonexhaustive; no general classification; float64 no interval/rational cert; no Theta. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21; theta open; no Pod T; roots absent poll.


## P28-N9-DIRECTSUM-TRIE — VALID TRIE/IDENTITIES + NUMERIC DIRECT-SUM VALUES: translation invariance verified, additivity exact, all positive; no certificate/global proof

**Pod:** Pod E w1/w2/w5, Pod S w1/w4/w5, Pod V + my audit  
**Claim:** Translation-invariant D-trie for n9 uniform K⊥, exact P9 membership and direct-sum R2/Rphi values.

**Checks:**
- `values`: D=Kperp∩{0,±1}^9,W_d=u1^wt,Z=ΣW_d; row K_x(x+d)=W_d/Z independent x; q prefix ∝ΣW_d; C_i=Σq_i²; target=E[a]ln1/u1. Direct sums: K6⊕L3 D39,Ea2.776535152101,target1.634997724655,R2=.271504684115,Rphi=.481310713513,Rfull=.01590421027,RJ=.18689997809; K*⊕L3 D33,Ea2.534639520717,target1.492554432836,R2=.111998319064,Rphi=.480685241426; three lines D27,Ea2.292743889334,target1.350111141017,R2=.243753633266,Rphi=.457471988861; H−L=6ln7−9lnθ=.882103906111>0. Additivity matches exactly: .190253473026+.081251211089=.271504684115; .328820050559+.152490662954=.481310713513; .030747107975+.081251211089=.111998319064; .328194578473+.152490662954=.480685241426. Pod S w1 trie_dp and Pod S w5 audit independent agree; Pod E w2 direct-sum first entries agree. Float64 no interval/rational certificate; hitting exact enumerated.
- `scope`: translation-invariance formula verified on direct sums; R2/Rphi positive; no negative; no order dependence tested fully; no global proof.

**Exact checks/outcomes:**
- D-trie row K_x(x+d)=W_d/Z; direct sums additive exact to printed precision
- K6⊕L3 R2.271504684115,Rphi.481310713513; K*⊕L3 .111998319064,.480685241426; three lines .243753633266,.457471988861
- H−L.882103906111 positive; all direct sums positive; float64 numeric only

**Verdict:** VALID TRIE/IDENTITIES + NUMERIC DIRECT-SUM VALUES: translation invariance verified, additivity exact, all positive; no certificate/global proof
**Proof gaps:** float64 only; verified direct sums only; no exhaustive n9 or uniform bound; no Θ
**Prior art:** uniform linear K⊥ Fourier/hitting translation invariance standard; internal Phase28
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/trie_dp.json; .../pod_s_spectral/w1_n9_split_verify/outputs/01_n9_eval_orders.json; .../pod_s_spectral/w5_phase28_audit/outputs/phase28_audit.log

## P28-N9-SEARCH-NO-R2-PHI — VALID NUMERIC/NEGATIVE: no R2≤0 or Rphi≤0 found in5064+3125 n9 hitting planes; R2/Rphi remain positive; n9 R_J/Rfull can be negative; no counterexample to R2/Rphi; open uniform proof

**Pod:** Pod E w2/w4/w5, Pod S w4/w5, Pod V + my audit  
**Claim:** Search 3D n9 hitting K for R2≤0/Rphi≤0; minima/coverage/artifacts.

**Checks:**
- `greedy`: Pod E w2 updated greedy5000 attempts found5064 n9 hitting K. any_R2_le0 False, any_Rphi_le0 False, any_RJ_le0 True, any_Rfull_le0 True. min R2=+.0168677471799865 at greedy_3113 Hcube39,EA2.80124395554572,Cfull.191527553174288,Rfull+.003175784868794,RJ−.000315681992688,R2+.016867747180,Rphi+.519132699344814; min Rphi=+.432682737283096 at greedy_430 Hcube41,EA2.77653515210056,Cfull.194704671871223,Rfull+.001273647007328,RJ.137854738561,R2.187077158211,Rphi+.432682737283; min Rfull=−.077177144824216 at greedy_1 Hcube43,EA2.956808035627,Rfull−.077177144824,RJ.309302365807,R2.424640250600,Rphi.680414989889. No R2≤0/Rphi≤0 in5064.
- `shear`: Pod S w4 shear/local search101 n6 candidates,3125 coupled/shear K9 tests: best_R2=+.006290758767102833 at K rows base_key[4,5,0,2,5,1,5,3,4,5,5,6],phi[[1,6],[0,1],[0,1]],A_size39,Cfull.191527553174288,E2.80124395554572,Rfull+.003175784868794,RJ−.020822570099733,R2+.006290758767,Rphi+.516431574789; best_Rphi=+.429682791149 at K[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],A41,Cfull.189889019428,E2.901287858254,Rfull−.047144442521,RJ.202629573138,R2.261451487651,Rphi.429682791149. negative_metrics_count1874 includes Rfull/RJ negatives; NO R2/Rphi≤0 found in3125. Tested lower R2+.006290758767 positive.
- `scope`: Combined tested n9: no R2≤0 or Rphi≤0; observed minima R2 +.006290758767 (shear) / Rphi +.429682791149 (shear) / w2 R2+.016867747180,Rphi+.432682737283. n9 R_J negative (−.000315681993 w2,−.020822570100 shear) and Rfull negative (min−.077177144824 w2; shear −.0471444 etc). Searches nonexhaustive (5064 greedy+3125 shear); no general classification; no R2/Rphi counterexample; no proof R2/Rphi≥cn.

**Exact checks/outcomes:**
- Pod E w2 5064 planes any_R2≤0 false,any_Rphi≤0 false; minR2+.01686774718,minRphi+.432682737283; any_RJ≤0 true,any_Rfull≤0 true,minRfull−.077177144824
- Pod S w4 shear3125 bestR2+.006290758767 positive,bestRphi+.429682791149 positive; negatives only Rfull/RJ
- No R2/Rphi≤0; tested lower R2 positive; nonexhaustive/no uniform proof

**Verdict:** VALID NUMERIC/NEGATIVE: no R2≤0 or Rphi≤0 found in5064+3125 n9 hitting planes; R2/Rphi remain positive; n9 R_J/Rfull can be negative; no counterexample to R2/Rphi; open uniform proof
**Proof gaps:** searches nonexhaustive; no full classification; float64; n9 negative RJ/Rfull only relaxation failures; no Θ
**Prior art:** n9 hitting/Fourier/trie DP standard; internal Phase28
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_n9_hitting_scan.json; .../pod_s_spectral/w4_n9_search_opt/outputs/01_shear_search.json

## P28-N9-NEG-RJ-RFULL — VALID NEGATIVE RECORDS: n9 R_J and R_full positivity fail on tested P9 crystals; R2/Rphi positive survive; no R2/Rphi counterexample or Θ

**Pod:** Pod E w2, Pod S w4, Pod V + my audit  
**Claim:** n9 negative R_J/R_full records and scope relative to R2/Rphi/H−L.

**Checks:**
- `negatives`: n9 R_J negative: Pod E w2 greedy_3113 R_J−.000315681992688 (Cfull.191527553174,Rfull+.003175784869,R2+.016867747180,Rphi+.519132699345); Pod S w4 shear bestR2 point R_J−.020822570099733 (Rfull+.003175784869,R2+.006290758767,Rphi+.516431574789). n9 Rfull negative: Pod E w2 min−.077177144824216 at greedy_1 (RJ.309302365807,R2.424640250600,Rphi.680414989889); Pod S w4 bestRphi point Rfull−.047144442521 (RJ.202629573138,R2.261451387651? printed R2.261451487651,Rphi.429682791149); many negative examples. All at R2/Rphi positive; actual H−L n9=.882103906111>0. Rfull/R2/RJ not ordered: e.g shear bestR2 Rfull+.00318<R2+.00629 but R_J−.02082; w2 greedy_1 Rfull−.077<R2.4246.
- `scope`: n9 negative R_J and Rfull only kill those relaxations; R2/Rphi stay positive at tested points; do not contradict H−L or Θ. No negative R2/Rphi counterexample; no uniform proof.

**Exact checks/outcomes:**
- n9 RJ negative −.000315681993 w2 / −.020822570100 shear; Rfull negative min−.077177144824 w2/−.047144442521 shear
- At all negative points R2/Rphi positive; H−L.882103906111 positive; nonordering observed
- No R2/Rphi≤0; no Θ; relaxation-only failures

**Verdict:** VALID NEGATIVE RECORDS: n9 R_J and R_full positivity fail on tested P9 crystals; R2/Rphi positive survive; no R2/Rphi counterexample or Θ
**Proof gaps:** only R_J/Rfull relaxations fail; R2/Rphi uniform positivity open; nonexhaustive; no proof
**Prior art:** Rényi/collision/φ relaxation standard; internal Phase28
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_n9_hitting_scan.json; .../pod_s_spectral/w4_n9_search_opt/outputs/01_shear_search.json

## P28-N9-THEORY — VALID THEORY/IDENTITIES: n9 K⊥ crystals are genuine P9 exact minimizers; R_J/Rfull relaxation positivity fails; R2/Rphi positive tested/open; no Θ bound

**Pod:** Pod E w1/w3, Pod S w3/w5 + my audit  
**Claim:** Why hitting 3D K yields exact P9 u1 minimizer; which bounds fail; relation to Θ.

**Checks:**
- `theory`: K≤F7^9 dim3 hitting{3,4}: every nonzero k has coordinate±3; K⊂A9 zero-mode union; K∩{0,±1,±2}^9={0} (hitting implies K∩D9={0} where D9={0,±1}^9 since any nonzero d with entries0±1 has no coordinate±3; conversely K∩D9={0} means no nonzero K vector all coords in{0,±1,±2}? note D6 used {0,±1} in Phase27; hitting{3,4} excludes nonzero k with all coords in{0,±1,±2}? if k has coord±1 only not hit; yes K∩{0,±1,±2}^9={0}). p=uniform on K⊥ has Fourier support K⊂A9; W^{⊗9}p=θ^-9 1 all vertices ⇒ P9 exact u1 minimizer, energy θ^-9, |K⊥|=7^6=117649, H(p)=ln7^6=6ln7=11.675455; L=9lnθ=10.79335? H−L=6ln7−9lnθ=.882103906111>0.
- `meaning`: R_J/R_full negative at tested crystals only relaxation failures; R2/Rphi positive at every tested n9 point; H−L actual positive. No counterexample to R2/Rphi positivity or Θ. R2/Rphi uniform positivity remains open; no all-n proof. No invalid support-E L; no Θ bound.

**Exact checks/outcomes:**
- hitting K⊂A9 ⇒ p uniform K⊥ Fourier support K⊂A9 and P9 membership W^{⊗9}p=θ^-9 1; exact minimizer
- n9 actual H−L=6ln7−9lnθ=.882103906111 positive; all tested R2/Rphi positive
- negative only R_J/Rfull relaxations; no counterexample to R2/Rphi/Θ; no uniform proof

**Verdict:** VALID THEORY/IDENTITIES: n9 K⊥ crystals are genuine P9 exact minimizers; R_J/Rfull relaxation positivity fails; R2/Rphi positive tested/open; no Θ bound
**Proof gaps:** no uniform R2/Rphi positivity proof; no classification of all hitting K; no Θ; float64 numeric scans
**Prior art:** Fourier/KKT/hitting subspace standard; internal Phase28
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_s_spectral/w3_plane_theory/README.md

## P28-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, bounds, B1/B2, c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9; alpha(C7²)=10,alpha(C7³)=33 exact; alpha(G')=20,no22-set. m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted on P6/P9; R2/Rphi positive tested including n9; actual H−L positive. H u1 Rphi.15249066,R2=RJ=Rfull.08125121; B2 valid minH+.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737 stands; corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted; Bellman roots≤1 at c_H; Rfull valid/not ordered R2; Q baseline w4 vertex.159996678354<p2.161684483225; p2 min sampled P2 RJ/B2; n2 identity≤1.55e−15.
- `podT`: No Pod T phase28; E77 sealed remaining5; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21; alphaC7²=10,alphaC7³=33; theta open
- R2/Rphi positive tested; RJ/Rfull fail only relaxations; c_H stands; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no uniform R2/Rphi proof; no complete proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE27_SYNTHESIS.md

## P28-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fourier support/hitting subspaces/KKT/Gibbs minimizers, D-trie prefix DP, Rényi/collision/φ convex-envelope standard; internal Phase28; no new external prior hit.
- `hygiene`: Pod S w5 Phase28 early audit passfalse pending w2/w4; direct sums verified core; Pod S w1 01_n9_eval_orders base orbit6 reports K9_hitting_bad119 although L9_size39 and baseline values match K6⊕L3; its order search unreliable/do not cite hitting status without audit. Pod S w4 shear bestR2 point R_J−.02082257,R2+.006290758767,Rphi+.516431574789; positive R2 lower than Pod E w2 minR2+.01686774718; combined tested minima R2+.006290758767,Rphi+.429682791149 both positive. Pod E w2 output grew 6.9MB 5064 planes greedy5000 attempts; any_R2/Rphi≤0 false. Pod S w4 negative_metrics_count1874 includes R_J/Rfull negatives, not R2/Rphi. Pod V w1/w2/w4 output? none yet at poll; roots absent poll; Pod E/S/V dirs; no Pod T; no pycache from me. No R2/Rphi≤0 found; scans nonexhaustive; float64 no interval/rational cert.

**Exact checks/outcomes:**
- prior standard/internal; Pod S w5 early passfalse; w1 order hitting_bad suspicious; w4 shear bestR2 positive+.00629076, minRphi+.42968279 positive; no R2/Rphi≤0
- n9 R_J/Rfull negative only relaxations; no uniform proof/counterexample to R2/Rphi; no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase28.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n9 3D K\u2264F7^9 hitting{3,4} \u21d2 K\u2282A9,K\u2229{0,\u00b11,\u00b12}^9={0},p uniform Kperp(size117649) exact P9 u1 minimizer W^{\u22979}p=\u03b8^-9 1. D=Kperp\u2229{0,\u00b11}^9; row K_x(x+d)=W_d/Z translation invariant; D-trie computes once. Direct sums verified: K6\u2295L3 D39,Ea2.776535152101,target1.634997724655,R2=.271504684115,Rphi=.481310713513,Rfull.01590421027,RJ.18689997809; K*\u2295L3 D33,R2=.111998319064,Rphi=.480685241426; three lines D27,R2=.243753633266,Rphi=.457471988861; actual H\u2212L=6ln7\u22129ln\u03b8=.882103906111 positive. Pod E w2 greedy5000 attempts found5064 n9 hitting K: any_R2\u22640 False, any_Rphi\u22640 False, any_RJ\u22640 True, any_Rfull\u22640 True. min R2 +.0168677471799865 at greedy_3113 (Rfull+.003175784869,RJ\u2212.000315681992688,R2+.016867747180,Rphi+.519132699345); min Rphi +.432682737283096 at greedy_430 (R2.187077158211); min Rfull\u2212.077177144824216 at greedy_1 (RJ.309302365807,R2.424640250600,Rphi.680414989889). Pod S w4 shear/local3125 tests: best_R2 +.006290758767102833 positive at K rows base_key[4,5,0,2,5,1,5,3,4,5,5,6],phi[[1,6],[0,1],[0,1]],Rfull+.003175784869,RJ\u2212.020822570099733,R2+.006290758767,Rphi+.516431574789; best_Rphi +.429682791149 at K[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],Rfull\u2212.047144442521,RJ.202629573138,R2.261451487651. No R2\u22640/Rphi\u22640 found in tested 5064+3125 planes; minima R2+.006290758767,Rphi+.429682791149 positive; lower R2 than w2 but positive. n9 R_J and Rfull positivity fail at some tested P9 crystals, only those relaxations; R2/Rphi survive tested, uniform proof OPEN. Scans nonexhaustive; no general classification; float64 no interval/rational cert; no Theta. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21; theta open; no Pod T; roots absent poll.",
 "key_findings": [
  "D-trie translation invariance verified; direct sums additive R2.271504684115/.111998319064/.243753633266,Rphi.481310713513/.480685241426/.457471988861 all positive; H\u2212L.882103906111",
  "Pod E w2 5064 n9 hitting: no R2/Rphi\u22640; minR2+.016867747180,minRphi+.432682737283; n9 RJ/Rfull negative exist minRJ\u2212.000315681993,minRfull\u2212.077177144824",
  "Pod S w4 shear3125: bestR2+.006290758767 positive (lower), bestRphi+.429682791149 positive; no R2/Rphi\u22640; negative only Rfull/RJ",
  "R2/Rphi remain live targets positive tested; n9 R_J/Rfull positivity refuted; no uniform proof/counterexample; no \u0398",
  "alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase28.txt"
 ]
}
```
