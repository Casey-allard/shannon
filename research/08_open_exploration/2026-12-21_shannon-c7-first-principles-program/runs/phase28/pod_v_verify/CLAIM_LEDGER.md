# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-22T00:07:09+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
- **Complete solution claims accepted: 0** (unless explicitly listed in summary; see `solution_claims` field).

## 0. What Pod V checks (the five gates)

| Gate | Requirement for an upper-bound functional/tensor point | Typical failure caught |
| :--- | :--- | :--- |
| V1 well-defined + normalization | Total, finite, deterministic object on its stated domain; F(G) >= alpha(G) (or H(<m>)>=m) | undefined on non-diagonal tensors; normalization off by log/root |
| V2 monotonicity | graph homomorphism / tensor restriction monotone in the correct direction | reversed inequality; monotone only at one level |
| V3 multiplicativity | F(G boxtimes H) <= F(G)F(H) (or H(X otimes Y) <= H(X)H(Y)) | only submultiplicative at fixed d; product norm not multiplicative |
| V4 C7 evaluation | rigorous F(C7) < vartheta(C7) (or H(T) < vartheta) with exact/interval certificate | float-only, one-level SDP, rounding at equality |
| V5 calibration + prior art | C5 (sqrt5), G27 (Theta in [6,7], vartheta=9), alpha(C7^2)=10 respected; finite-level-only overclaim flagged; reduction to closed families flagged | over-kills C5 (F(C5)<sqrt5), under-kills G27 (F(G27)<6), duplicates prior closed mechanism |

### Calibration anchors (lead harness `lead/scripts/pod_v_harness.py`, exact stdlib arithmetic)

- (calibration receipt not yet generated)

## 1. Candidate ledger

Total entries: **28**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=3, `OVERCLAIM`=1, `PRIOR_ART`=2, `PROVED_FRAGMENT`=1, `VALID_FRAGMENT`=20.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P28-CAL-01 — Phase-28 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase28 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase28/pod_v_verify/lead/outputs/pod_v_harness_p28.json
  - runs/phase28/pod_v_verify/lead/outputs/check_pod_l_constants_p28.json
  - runs/phase28/pod_v_verify/lead/outputs/check_msquad47_p28.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P28-STATE — Phase-28 starting state: NO complete proof; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; Phase27 lead n6 hitting-plane K exact P6 u1 minimizer R_full=−.065347000818<0,R_J.105648766899,R2.190253473026,R_phi.328820050559 >0,H−L=.588069270741>0 (brief4.47989 typo wrong=6ln(1+2u)); K* orbit5 random_9858 exact P6 u1 face point R_J=−.0203981199596943<0 while R2+.0307471079749511,R_phi+.3281945784727682,R_full+.04817111107855,H−L+.588069270741 positive. R_full and R_J positivity REFUTED on exact P6 face; only those relaxations killed; R_J≤R2≤R_phi≤H−L and R_full≤H−L valid; no H−L/TRMI/Theta counterexample. Phase27 scan647:96/647 R_full<0,min−.065347 at lead K;13/647 R_J<0,min−.0203981199596943 at K*; R2 negative0,min+.0219554322254203; R_phi negative0,min+.2968474043413580; no R2/R_phi≤0; scan finite/nonexhaustive. n9 limited positive: K6lead⊕K3 C_full.191876770192,R_full+.015904210271,R_J.186899977988,R2.271504684115,R_phi.481310713513,H−L+.882103906111; three direct m3 lines C_full.203139006280,R_full=R_J=R2+.243753633266,R_phi.457471988861; Pod S w4 69 random K6⊕K3 all positive; 0/3000 general random3×9 hit; n9 product R_J/R2/R_phi derived via tensor additivity not chain-evaluated; full3D sweep not completed. w3 n12 K6⊕K6 R_full−.130694 persists via product but R_J.2112975,R2.3805069,R_phi.6576401 positive. Pod S w2 n6 orbit R_J/R2/R_phi inflated invalid; Pod V w2 direct R_J/EC correct but printed R2/Rphi formula bugs not used; authoritative w1/w4/w5/Pod E. E w5 boilerplate no-counterexample-R_J stale/contradicts own PASS negative_RJ; root correct. Crystal/global wording: P6 KKT equality all states/u1 Gibbs fixed point, NOT global minimizer of R_J/R2/R_phi (R_J negative at K*); K⊥ not independent-set crystal (12 short nonzero D6 codewords,E[a]>0). Phase26 universal arbitrary-p superadditivity REFUTED under correct joint q reliable E w3 examples; arbitrary nonface negative R_J valid saved examples H−L positive; w2 phase26 numbers invalid missing r_x; Pod S lead/w1 witnesses suspect/artifacts; face/P_n tested positive/surplus before Phase27; equality partial crystals excluded P_n; iteration only nonnegativity not linear. Phase25 P2 higher degree NO cert; level1 corrected SOS CLARABEL/SCS numeric infeasible no Gram/PSD/dual/Farkas; module2 SCS killed120s no result/Gram/Farkas cert false; w1 d5 LP no output; d5 orbits7639/raw2,869,685,d6est67224/raw25,827,165,cum cols8532/75756 ranks unknown; Hessian negative sampled evidence only; no Q<0 counterexample. Phase24 corrected SOS target bug; B1 positive wider P2 min.1703205175864 no B1≤0; p2 min sampled B2/RJ; Phase23 exact p2; Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/R_phi valid upper bounds but positivity now fails for Rfull at lead K and R_J at K* n6; cH stands corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase27 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. Phase28 focus: audit Phase28 n9 hitting-plane construction, exact P9 membership, R2/R_phi values and any counterexample; refresh ledger.

- **Pod/source:** carried Phase-27 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-28 TARGETS)  |  **Auditor:** lead
- **Claim:** Carried Phase-27 state: NO complete proof; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. Lead n6 K exact P6 u1 minimizer: R_full−.065347000818<0,R_J.105648766899,R2.190253473026,R_phi.328820050559 positive,H−L+.588069270741 positive (brief4.47989 typo=6ln(1+2u)). K* orbit5 random_9858 exact P6 u1 face point: R_J−.0203981199596943<0 while R2+.0307471079749511,R_phi+.3281945784727682,R_full+.04817111107855,H−L+.588069270741 positive. R_full and R_J positivity REFUTED on P6; only relaxations killed; R_J≤R2≤R_phi≤H−L,R_full≤H−L valid; no H−L/TRMI/Theta counterexample. Scan647 96 R_full<0,min−.065347009616 at lead;13 R_J<0,min−.0203981199596943 at K*; R2/R_phi negative0,min+.0219554322254203/+.2968474043413580; nonexhaustive. n9 limited positive products K6lead⊕K3 R_full+.015904210271,R_J.186899977988,R2.271504684115,R_phi.481310713513,H−L+.882103906111; three lines R_full=R_J=R2+.243753633266,R_phi.457471988861; n9 product R_J/R2/R_phi derived via additivity not chain-evaluated; full3D sweep not completed. w3 n12 product R_full−.130694 persists but R_J.2112975,R2.3805069,R_phi.6576401 positive. Pod S w2 n6 orbit R_J/R2/R_phi inflated invalid; Pod V w2 printed R2/Rphi formula bugs (R_J/EC correct); E w5 boilerplate no-counterexample-R_J stale; root correct; crystal/global wording fixed P6 KKT u1 Gibbs fixed point not global minimizer of R_J/R2/R_phi; K⊥ not independent crystal. Phase26 universal arbitrary-p superadditivity REFUTED reliable E w3; arbitrary nonface negative R_J valid examples H−L positive; w2 phase26 numbers invalid missing r_x; Pod S lead/w1 witnesses suspect; equality partial crystals excluded P_n; iteration only nonnegativity not linear. Phase25 P2 higher-degree NO cert; level1 numeric infeasible no Gram/dual; module2 timeout no result; d5 LP no output; d5 orbits7639/raw2,869,685,d6est67224/raw25,827,165,cum cols8532/75756 ranks unknown; Hessian negative evidence only; no Q<0. Phase24 corrected SOS target bug; B1 min.1703205175864 no B1≤0; p2 min sampled B2/RJ; Phase23 exact p2/Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/R_phi valid upper bounds; cH corrected mixture Rfull.403201620267 per-n.067200270>cH old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open; α(Q_H²)=21; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. Phase28 targets: audit n9 hitting-plane construction/exact P9 membership/R2,R_phi values/any counterexample; refresh ledger; report any complete proof.
- **Evidence files:**
  - runs/phase27/pod_v_verify/PHASE27_VERIFICATION.md
  - PHASE27_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase27 open obligations carried; Phase28 n9 hitting-plane construction/R2/R_phi claims untested

### P28-RESULT-N9GEOM — Phase28 n9 hitting-plane geometry verified: 3D K≤F7^9 hitting{3,4} (93 nonzero? dim3 size343, all342 nonzero hit)⇒K∩D9={0},K⊂A9; p uniform K⊥ size7^6=117649 exact P9 u1 minimizer W^⊗9p=θ^-9 1; D=K⊥∩{0,±1}^9 sizes27–43,Z/117649=θ^-9; translation-invariant D-trie DP verified; direct sums positive tensor-additive: K6lead⊕L3 R2.271504684115,Rphi.481310713513; K*⊕L3 R2.111998319064,Rphi.480685241426; three lines R2.243753633266,Rphi.457471988861; H−L=6ln7−9lnθ=.882103906111>0. No all-n proof.

- **Pod/source:** E/S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT (N9 3D HITTING K⇒EXACT P9 U1 MINIMIZER/W^⊗9P=Θ^-9 1 VERIFIED; D-TRIE/ADDITIVITY/DIRECT SUMS POSITIVE R2/RPHI; H−L+.882103906111; NO ALL-N PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase28 n9 hitting-plane geometry/DP audit (w1,w3,w4,w5; Pod E root,Pd S root/w1/w2/w4): K≤F7^9 dim3 size343; hitting{3,4} means every nonzero k∈K has some coordinate in{3,4}; then K∩{0,±1,±2}^9={0},K⊂A9. p=uniform on K⊥ has |K⊥|=7^{9−3}=7^6=117649; Fourier support K⊂A9; W^⊗9 p=θ^{-9}1 all states (Fourier eigenvalues vanish on nonzero K; λ_k=1+2u cos(2πk/7),θ=7/(1+2u),u=u1), energyθ^{-9}; KKT equality ⇒ exact P9 u1 Gibbs minimizer. H=ln117649=6ln7=11.675460894332; L=9lnθ=10.79335698822; actual H−L=6ln7−9lnθ=.882103906111>0. D=K⊥∩{0,±1}^9; for d∈D, W_d=u1^{wt(d)},Z=ΣW_d; row K_x(x+d)=W_d/Z independent of x; m=Z/117649=θ^{-9}; q prefix over d weights W_d/Z; target=E[a]ln(1/u1),E[a]=ΣW_d wt(d)/Z; R2=Σ_i E[−ln C_i]−target; R_phi=Σ_i E[φ(C_i)]−target; R_J=Σ_i−ln E C_i−target; R_full=−ln C_full−target; valid hierarchy R_J≤R2≤R_phi≤H−L,R_full≤H−L,R_full not ordered R2/RJ; negative R_J/Rfull only relaxations. D-trie translation-invariant DP verified independently w1/w5/Pod E/Pod S to≤1e−12; Decimal80/90 for key points. Direct sums D sizes: K6lead⊕L3 D39,Ea2.776535152101,target1.634997724655,Rfull+.015904210271,RJ.186899977988,R2.271504684115,Rphi.481310713513 positive; K*⊕L3 D33,Ea2.534639520717,target1.492554432836,Rfull+.129422322167,RJ.060853091129,R2.111998319064,Rphi.480685241426 positive; three n3 lines L3³ D27,Ea2.292743889334,target1.350111141017,Rfull=RJ=R2+.243753633266,Rphi.457471988861 positive. Tensor additivity exact: .190253473026+.081251211089=.271504684115; .328820050559+.152490662954=.481310713513; .030747107975+.081251211089=.111998319064; .328194578473+.152490662954=.480685241426. All positive; float64 numeric only except key point high precision; no interval/rational cert; no all-n positivity proof. n9 R_J/Rfull can be negative (below) but R2/R_phi positive all tested.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_v_verify/c7-v-w1/submission.json
  - runs/phase28/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - K343 all342 nonzero hit;|K⊥|117649;D sizes39/33/27;Z/117649=θ^-9; direct sums R2 .271504684115/.111998319064/.243753633266,Rphi .481310713513/.480685241426/.457471988861 positive; H−L.882103906111; trie translation invariance; no proof

### P28-RESULT-SEARCH — Phase28 n9 scans: NO R2≤0 or R_phi≤0 found. Combined minima R2=+.006290758767 (Pod S w4 shear bestR2, independently verified w1 Decimal80/w4/w5/Pod S; lower than Pod E w2 .01686774718 and n6 .02195543), R_phi=+.429682791149 (Pod S w4; n9; n6 min+.29684740). Pod E w2 5064 planes: R2≤0 0/5064,min+.01686774718,Rphi≤0 0,min+.43268273728; R_J≤0 5,min−.000315681993 at minR2 greedy_3113; R_full≤0 3604,min−.07717714482. Pod S w4 bestR2 plane R_J−.020822570100 NEGATIVE,R2+.006290758767 positive,Rphi+.516431574789 positive,Rfull+.003175784869 positive,H−L+.882103906111 positive. R_J/Rfull positivity dead at n9 too; R2/Rphi still positive tested only; no counterexample to H−L/TRMI/Theta; searches nonexhaustive/no all-n proof.

- **Pod/source:** E/S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SEARCH + NEW POSITIVE LOWS: NO R2≤0/R_PHI≤0 FOUND; COMBINED N9 MINIMA R2+.006290758767 (POD S W4 SHEAR BESTR2, INDEPENDENTLY VERIFIED W1/W4/W5), R_PHI+.429682791149; POD E W2 5064 PLANES R2≤0 0,RPHI≤0 0,MINR2+.01686774718,MINRPHI+.43268273728,R_J≤0 5 MIN−.000315681993,RFULL≤0 3604 MIN−.07717714482; BESTR2 R_J−.020822570100 NEGATIVE WHILE R2+.006290758767,RPHI+.516431574789 POSITIVE, H−L+.882103906111 POSITIVE. R_J/RFULL POSITIVITY DEAD AT N9 TOO; R2/RPHI STILL OPEN/NO ALL-N PROOF; NO H−L/THETA COUNTEREXAMPLE; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase28 n9 hitting-plane search/R2/R_phi audit (w1,w2,w3,w4,w5; Pod E root,Pd S root/w1/w2/w4/w5): NO R2≤0 or R_phi≤0 found among tested n9 hitting crystals. Pod E w2 updated5064 distinct hitting 3D subspaces K≤F7^9 (64 direct-sum reps+5000 greedy random column covers padded9 rank3; sorted-column keys,not signed-perm orbit quotient): any_R2_le_0=false, any_Rphi_le_0=false. Min R2 +.01686774717999 at greedy_3113 columns[(4,1,1),(2,4,4),(6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)],Hcube39,wt counts{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2},E[a]2.801243955546,Λ.311249328,target1.649547815037,Cfull.191527553174,Rfull+.003175784869,R_J−.000315681993 NEGATIVE at same plane,R2+.016867747180,Rphi+.519132699345 positive. Min R_phi +.432682737283 at greedy_430 columns[(5,3,1),(6,5,4),(3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)],Hcube41,R2.187077158211,R_J.137854738561,Rfull+.001273647007. R_full≤0 on3604/5064,min−.077177144824 at greedy_1 (Hcube43,R2.42464025060,Rphi.68041498989,RJ.309302365807). R_J≤0 on5/5064,min−.000315681993 at greedy_3113. R2 negative0/5064,Rphi negative0/5064. Pod S w4 shear/local search improves both minima but remain positive: 3125 shear evaluations (101 n6 candidates×25 shears +300 hill-climb each R2/Rphi) + local3000 each. BEST R2=+.006290758767102833 at K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] (base_key[4,5,0,2,5,1,5,3,4,5,5,6],phi[[1,6],[0,1],[0,1]]); K343 all342 nonzero hitting true,K∩D9={0},D39,Z2.4159773526158603,Nperp117649,m=Z/Nperp=θ^-9; Ea2.8012439555457234,target1.64954781503681; EC=[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1]; C_full.1915275531742884; R_full+.0031757848687932 POSITIVE; R_J−.020822570099733 NEGATIVE; R2+.006290758767101945 POSITIVE (very near zero, lower than Pod E w2 .0168677 and n6 min .02195543); R_phi+.5164315747890054 POSITIVE; H−L+.8821039061113556 POSITIVE. Independently verified w1 own Decimal80 (R2+.006290758767102979,RJ−.02082257009973336,Rphi+.516431574789006), w4 direct audit to1e−15, w5 and Pod S w5 PASS. BEST R_phi=+.429682791149131 at K rows[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],D41,Ea2.9012878582537,target1.708459928276,Cfull.189889019427542,Rfull−.047144442520558,RJ.202629573137672,R2.261451487651482,Rphi+.429682791149131 positive. negative_metrics_count1874 includes Rfull/R_J negatives, NOT R2/Rphi; R2/Rphi positive every tested plane. Combined tested minima R2+.006290758767,R_phi+.429682791149 (n9; n6 R_phi min+.296847404341 lower across dimensions); both positive, no R2≤0/Rphi≤0 counterexample. Pod E root minR2.0168677/minRphi.4326827 NOT current global n9 minima—superseded by Pod S w4 lower positive values; root conclusion no-R2/Rphi-negative remains; root should cross-update. Pod S w2 fixed-shear family K=K6+span{(u,L)},L=(1,2,3),u over2401 cosets for8 K6 reps=19208 shears,fixed K6-first order: min R_J.1602655203,R2.2437536333,R_phi.4574719889 positive; does not include w4 bestR2 because w4 also shifts last3 entries of first two generators; not global. Pod S w1 593 coordinate orders lead K9 min R_J.1033829897,R2.1409762766,R_phi.4876309600 positive; Pod S w1 01_n9_eval_orders base reports K9_hitting_bad119 suspicious/unreliable while direct-sum baseline values match—do not cite its hitting from order search; w1 own direct audit confirms hitting. w4 independent12 greedy planes R2.2326–.4104,Rphi.5771–.6986 positive; no negative. E w3 one indecomposable hitting K D41 own-verified Ea3.006225642518,target1.770253865360,Cfull.18585805050059,Rfull−.087481799377928 (more negative Rfull),RJ.189332128134,R2.313956611922156,Rphi.650907205547291 positive. Random general3×9 rank3 0/3000 hitting found; r2 not constructed; searches nonexhaustive, no orbit classification/positivity proof/certificate. n9 R_J and Rfull negativity real at genuine P9 crystals (e.g. bestR2 RJ−.020822570100); R_J/Rfull positivity dead as proof routes at n6/n9 too, only relaxations killed; actual H−L+.882103906111>0; R2/Rphi positive tested only; no H−L/TRMI/Theta counterexample; no all-n proof; corridor unchanged.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_s_spectral/PHASE28_RESULTS.md
  - runs/phase28/pod_v_verify/c7-v-w1/submission.json
  - runs/phase28/pod_v_verify/c7-v-w4/submission.json
  - runs/phase28/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - Pod E 5064: R2≤0 0,Rphi≤0 0,minR2+.01686774718 at greedy_3113,minRphi+.43268273728 at greedy_430,RJ≤0 5,min−.000315681993,Rfull≤0 3604,min−.077177144824; Pod S w4 bestR2 K rows verified K343 hitting,D39,m=θ^-9,Ea2.801243955546,target1.649547815037,EC[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1],Cfull.191527553174,Rfull+.003175784869,RJ−.020822570100,R2+.006290758767,Rphi+.516431574789,H−L+.882103906111; bestRphi+.429682791149; no negative R2/Rphi; no proof
- **Proof gaps:**
  - No R2/R_phi≤0 counterexample found; R2/R_phi positivity only empirical on finite nonexhaustive searches (5064 Pod E+3125 shear+local etc); no uniform all-n R2/R_phi≥cn proof/amortized potential; R_J and R_full positivity false at n9 too but only relaxations; H−L positive .882103906111; no H−L/TRMI/Theta counterexample; no all-n linear gap; no Theta(C7) bound

### P28-W1-REPRO — w1 phase28 final141 files manifest6f2ae6ed…137 files: independent n9 P9 geometry/trie/Decimal80 verification; Pod E w2 5064 scan no R2/Rphi negative min+.01686774718/+.43268273728,RJ−.000315681993,Rfull−.077177144824; Pod S w4 bestR2+.006290758767 independently verified to1e−15,RJ−.020822570100; bestRphi+.429682791149; n9 direct sums positive; no R2/Rphi≤0; no proof

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT N9 GEOMETRY/P9/TRIE VERIFICATION; NO R2/RPHI≤0; COMBINED MINIMA R2+.006290758767,RPHI+.429682791149 POSITIVE; POD E W2 MIN+.01686774718/+.43268273728,RJ−.000315681993,RFULL−.077177144824; POD S W4 BESTR2 RJ−.020822570100; NO H−L/THETA COUNTEREXAMPLE; NO PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase28 final:141 files; ALL_PHASE28_SELFTESTS_PASSED, PHASE28_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 6f2ae6ed5671744a2fb392dbf3c20cfeb156044d4d81b2698019203739a39823 (137 files;mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. NO n9 counterexample to R2 or R_phi positivity found; no all-n proof. Own scripts/audit_n9_hitting_phase28.py→outputs/n9_hitting_phase28_audit.json; independent trie evaluators n9_own_audit.json,n9_podS_Ew3_own_audit.json; Decimal80 n9_bestR2_decimal80.json. Every independently evaluated plane (E w2 min R2/Rphi/RJ/Rfull,Pod S w4 bestR2/bestRphi,E w3 indecomposable,direct sums): K dim3 size343,all342 nonzero hit{3,4},K∩D9={0},K⊥ size7^6=117649,D=K⊥∩{−1,0,1}^9 size27–43,Z/117649=θ^-9,H−L=6ln7−9lnθ=.882103906111357. Trie over D weights u1^wt/Z,target=Ea ln1/u1,R2=ΣE[−lnC_i]−target,Rphi=ΣEφ(C_i)−target,RJ=Σ−lnEC_i−target,Rfull=−lnCfull−target; own matches E w2/Pod S w4/w5/E w3. E w2 5064-plane scan target-correct: R2 negative0/5064,min+.01686774717998651 greedy_3113 D39,Ea2.801243955545723,target1.649547815036809,Cfull.1915275531742884,Rfull+.0031757848687941,RJ−.0003156819926886,R2+.0168677471799867,Rphi.5191326993448142; Rphi negative0/5064,min+.4326827372830964 greedy_430 D41,R2.18707715821149,RJ.1378547385606,Rfull.001273647007328; RJ negative5/5064,min−.0003156819926886 same greedy_3113; Rfull negative3604/5064,min−.07717714482421556 greedy_1 D43,Ea2.95680803562726,target1.74115368459654,R2.42464025060,Rphi.68041498989. Pod S w4 shear/local improves both but positive: 3125 shear+6000 local mutations; bestR2=+.006290758767102979 own Decimal80 (reported .006290758767102833) at K rows(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3); own verified K343 hitting,D39,m=θ^-9,Ea2.8012439555457228,target1.6495478150368093,Cfull.19152755317428846,Rfull+.00317578486879363,RJ−.02082257009973336,R2+.006290758767102979,Rphi.516431574789006,H−L.882103906111357; RJ negative at this n9 plane too; bestRphi=+.429682791149131 at K rows(6,4,4,4,2,1,3,6,0),(6,6,1,4,2,2,0,3,4),(0,0,0,0,0,0,1,2,3),D41,Ea2.9012878582537,target1.708459928276,Cfull.189889019427542,Rfull−.047144442520558,RJ.202629573137672,R2.261451487651482,Rphi.429682791149131. No R2≤0/Rphi≤0 in search;1874 negative metrics were RJ/Rfull-type. E w4 12 trials no negatives. E w3 indecomposable D41 own verified: Ea3.006225642518,target1.770253865360,Cfull.18585805050059,Rfull−.087481799377928 more negative,RJ.189332128134,R2.313956611922156,Rphi.650907205547291 positive. Direct sums own verified positive: leadK6+L3 R2.271504684114821,Rphi.481310713512937,Rfull+.015904210270508,RJ.186899977988068; K*+L3 R2.111998319063604,Rphi.480685241426419,Rfull+.1294223221672,RJ.0608530911289606; three_lines R2.243753633265959,Rphi.457471988860951,Rfull+.24375363326596. Conclusion n9 R2 min+.006290758767,Rphi min+.429682791149; no R2/Rphi≤0; RJ/Rfull negative real n9; R2≤Rphi≤H−L valid,H−L positive; no all-n positivity proof/linear gap; no Theta bound. Carried Phase27 lead K Rfull−.065347,RJ.1056488,R2.1902535,Rphi.3288201,H−L.58806927; K* RJ−.02039812,R2.0307471,Rphi.3281946; n6 min R2+.02195543,Rphi+.29684740,no negative. Phase26 superadditivity false; arbitrary nonface RJ/R2 negative; Pod S witnesses unreproduced; crystals not in Pn; iteration no all-n gap. Phase25 higher degree no cert; B1 positive; exact p2; cH corrected mixture; m4 product225 best/α[225,299] open; α(Q_H²)=21; α(C7^4)=108 never upper. Receipts n9_hitting_phase28_audit.json,n9_own_audit.json,n9_podS_Ew3_own_audit.json,n9_bestR2_decimal80.json,phase28_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase28/pod_v_verify/c7-v-w1/submission.json
  - runs/phase28/pod_v_verify/c7-v-w1/README.md
  - runs/phase28/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash6f2ae6ed...137 files; bestR2 K verified K343 hitting,D39,m=θ^-9,Ea2.8012439555457228,target1.6495478150368093,Cfull.19152755317428846,Rfull+.00317578486879363,RJ−.02082257009973336,R2+.006290758767102979,Rphi+.516431574789006,H−L.882103906111357; E w2 minima; direct sums; no R2/Rphi negative

### P28-CORR-REGISTER — Phase-28 corrections register

- **Pod/source:** V (phase28 corrections register)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** CORRECTED/OPEN (N9 3D HITTING CRYSTALS EXACT P9 VERIFIED; R2/RPHI NO≤0 AMONG5064+3125 SHEARS+LOCAL; COMBINED MINIMA R2+.006290758767,RPHI+.429682791149 POSITIVE, POD E ROOT MINIMA .0168677/.4326827 SUPERSEDED BY LOWER POSITIVE W4; R_J−.020822570100/RFULL NEGATIVITY AT N9 TOO ONLY RELAXATIONS; H−L+.882103906111 POSITIVE; NO H−L/TRMI/THETA COUNTEREXAMPLE; R2/RPHI POSITIVITY UNPROVED; NO PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-28 corrections: (a) n9 best-R2/low minima: Pod E w2 5064 plane scan any_R2≤0=false,any_Rphi≤0=false; minR2+.01686774717999 at greedy_3113,minRphi+.432682737283 at greedy_430; R_J negative5/5064,min−.0003156819926886 same greedy_3113; Rfull negative3604/5064,min−.07717714482421556 at greedy_1; R2≤Rphi≤H−L valid; H−L+.882103906111357 positive. Pod S w4 shear/local finds lower positive minima: bestR2+.006290758767102833 at K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] (independently verified w1 Decimal80+.006290758767102979,w4 direct to1e−15,w5,Pod S w5; own w1 geometry K343 all342 nonzero hit,D39,Z2.4159773526158603,Z/117649=θ^-9); at this plane R_J−.020822570099733 NEGATIVE,R2+.006290758767102 POSITIVE,Rphi+.516431574789005 POSITIVE,Rfull+.003175784868793 POSITIVE,H−L+.882103906111356 POSITIVE. bestRphi+.429682791149131 at K rows[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],R2.261451487651482,RJ.202629573137672,Rfull−.047144442520558; both positive R2/Rphi. Pod E root minR2.0168677/minRphi.4326827 are NOT current global n9 minima—superseded by Pod S w4 lower positive values; root conclusion no-R2/Rphi-negative remains; root should cross-update. Combined tested n9 minima R2+.006290758767,R_phi+.429682791149; n6 min R2+.0219554322254203,Rphi+.2968474043413580 (n6 Rphi lower across n). No R2≤0/Rphi≤0 found. (b) Pod E w2 scan details: 5064=64 direct-sum reps+5000 greedy random column covers padded9 rank3; sorted-column keys,not signed-perm orbit quotient; any_R2≤0 false,any_Rphi≤0 false; m.Rfull≤0 counts3604; R_J≤0 5; scans nonexhaustive. w4 independent12 greedy planes R2.2326–.4104,Rphi.5771–.6986 positive. Pod S w2 fixed-shear 19208: minRJ.1602655203,R2.2437536333,Rphi.4574719889 positive; does not include w4 bestR2 (w4 also shifts last3 entries of first two generators); not global. Pod S w1 593 orders lead K9 minRJ.1033829897,R2.1409762766,Rphi.4876309600 positive; but its 01_n9_eval_orders base reports K9_hitting_bad119 despite baseline values—suspicious/unreliable do not cite hitting from order search; w1 own direct audit confirms hitting. E w3 indecomposable D41 own verified Rfull−.087481799377928 more negative,RJ.189332128134,R2.313956611922156,Rphi.650907205547291 positive. (c) negative_metrics_count1874 in Pod S w4 includes ANY nonpositive metric mostly R_J/Rfull—NOT R2/Rphi negatives; do not misread as R2/Rphi counterexamples. Random general3×9 rank3 0/3000 hitting found; r2 not constructed; no orbit classification/exhaustiveness/proof. (d) R_J and Rfull positivity dead at n9 too (bestR2 RJ−.020822570100; Pod E w2 RJ−.000315681993; Rfull min−.077177144824), consistent Phase27; only those relaxations killed; R2/Rphi positive all tested; actual H−L+.882103906111>0; no H−L/TRMI/Theta counterexample; R2/Rphi positivity still empirical/open; no all-n linear-gap proof. (e) Direct sums positive tensor-additive own verified: leadK6+L3 R2.271504684115,Rphi.481310713513,Rfull+.015904210271,RJ.186899977988; K*+L3 R2.111998319064,Rphi.480685241426,Rfull+.129422322167,RJ.060853091129; three_lines R2.243753633266,Rphi.457471988861,Rfull=RJ=R2+.243753633266; D sizes39/33/27; H−L+.882103906111. (f) Status: Pod E root complete PHASE28_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S root complete PHASE28_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER; Pod S w5 updated pass=true,audit_complete=true,discrepancies[]; earlier w5 pass false snapshot stale. Phase28 dirs Pod E/S/V only,no A/L/T. Pod V all five submissions present/integrated: w1 141 files manifest6f2ae6ed5671744a2fb392dbf3c20cfeb156044d4d81b2698019203739a39823 137 files,w2 6,w3 4,w4 6,w5 6; no Pod V pycache; Pod S binary npys flagged not ours. (g) Carried Phase27: lead n6 K exact P6 u1 minimizer Rfull−.065347000818<0,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L+.588069270741>0 (brief4.47989 typo=6ln(1+2u)); K* orbit5 exact P6 R_J−.0203981199596943<0,R2+.0307471079749511,Rphi+.3281945784727682,Rfull+.04817111107855,H−L+.588069270741; R_J/Rfull positivity false on P6/n9 only relaxations; R2/Rphi survive. Phase26 universal arbitrary-p superadditivity REFUTED under correct joint q reliable E w3 examples; arbitrary nonface negative R_J valid saved H−L positive; w2 phase26 numbers invalid missing r_x; Pod S lead/w1 witnesses suspect/artifacts; equality partial crystals excluded P_n; iteration only nonnegativity not linear. Phase25 P2 higher degree NO cert; level1 corrected SOS CLARABEL/SCS numeric infeasible no Gram/PSD/dual/Farkas; module2 SCS killed120s no result/Gram/Farkas cert false; d5 LP no output; orbits d5 7639/raw2,869,685,d6est67224/raw25,827,165,cum cols8532/75756 ranks unknown; Hessian negative sampled evidence only; no Q<0 counterexample. Phase24 corrected SOS target bug; B1 positive wider P2 min.1703205175864 no B1≤0; p2 min sampled B2/RJ; Phase23 exact p2/Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/R_phi valid upper bounds but positivity Rfull/R_J false n6/n9; cH corrected mixture Rfull.403201620267 per-n.067200270>cH old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase28 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_s_spectral/PHASE28_RESULTS.md
  - runs/phase28/pod_v_verify/c7-v-w1/submission.json
  - runs/phase28/pod_v_verify/c7-v-w4/submission.json
  - runs/phase28/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - n9 K343 hitting,W^⊗9p=θ^-9 1,D sizes27–43,H−L.882103906111357; Pod E w2 5064: R2≤0 0,min+.01686774718,Rphi≤0 0,min+.43268273728,RJ≤0 5,min−.000315681993,Rfull≤0 3604,min−.077177144824; w4 bestR2+.006290758767 verified D39,mθ^-9,RJ−.020822570100,Rphi+.516431574789; bestRphi+.429682791149; no R2/Rphi negative; no proof

### P28-W2-N9-MINIMUM-PLANES-INDEPENDENT-DTRIE — w2 n9 minima independently verified by my D-trie receipt500: greedy_3113 hit{3,4},D39,Z2.415977,Ea2.801243956,target1.649547815,EC levels; R2=.01686774718,Rphi=.51913269934,RJ=−.00031568199,Rfull=.003175785; greedy_430 R2=.18707715821,Rphi=.43268273728,RJ=.137854739,Rfull=.001273647; greedy_1 R2=.4246402506,Rphi=.6804149899,RJ=.309302366,Rfull=−.0771771448; H−L=6ln7−9lnθ=.882103906111>0; no R2/Rphi≤0 at tested

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w2 n9 greedy minima independently verified by my own D-trie receipt outputs/500_n9_dtrie_check.txt (direct enumeration K={G a}, 7^3=343 hit test, D=K⊥∩{0,±1}^9, weights W_d=u^wt(d), Z=sum, trie conditional collision DP; probability propagation fixed). **greedy_3113** columns [(4,1,1),(2,4,4),(6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)]: hit{3,4}=True all nonzero, D_size39,Z=2.4159773526,Ea=2.80124395555,target=1.64954781504; EC levels [.553639862,.817306367,.703422309,.832792290,1,.725074309,1,1,1]; **R_J=−.000315681993**, **R2=+.016867747180**, **R_phi=+.519132699345**, **R_full=+.003175784869**; H−L=.882103906111. **greedy_430** columns [(5,3,1),(6,5,4),(3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)]: hit true,D41,Z2.4159773526,Ea2.7765351521,target1.6349977247; R_J=.1378547386,R2=.18707715821,R_phi=**.432682737283**,R_full=.001273647007. **greedy_1** columns [(0,0,3),(0,0,5),(0,0,6),(5,6,2),(1,4,6),(3,5,5),(2,3,6),(2,5,4),(4,3,6)]: hit true,D43,Z2.4159773526,Ea2.95680803563,target1.74115368460; R_J=.3093023658,R2=.4246402506,R_phi=.6804149899,R_full=**−.077177144824**. All H−L=.882103906111>0. My receipt500 values match w2/root to ~1e−12. No R2/Rphi≤0; R_J negative at greedy_3113 with R2 positive tiny; R_full negative possible. w2/w3/w4 finite scans; no proof.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_e_entropy/members/c7-e-w2/outputs/01_n9_hitting_scan.json
  - runs/phase28/pod_e_entropy/members/c7-e-w2/scripts/01_n9_hitting_scan.py
- **Laws checked:**
  - K={G a} dim3 hitting{3,4} all nonzero; K⊥ size7^6=117649; D=K⊥∩{0,±1}^9 weights W_d=u^wt; uniform K⊥ translation invariant trie with leaf weights W/Z yields E C_i,E[−lnC_i],E[phi(C_i)],Ea,target
  - R2=ΣE−lnC_i−target=.01686774718>0; Rphi=ΣEφ(C)−target=.519132699>0; R_J=−.000315682<0; Rfull=.003176>0; H−L=6ln7−9lnθ=.882103906>0
  - R_J≤R2 preserved (−.000316≤.016868); R_J/Rfull negative allowed; no R2/Rphi ≤0 at tested
- **Exact checks / receipts:**
  - MY receipt500 greedy_3113: D39,Z2.41597735261586,Ea2.80124395554572,target1.64954781503681,RJ−.000315681992689,R2 .016867747179987,Rphi .519132699344814,H-L .882103906111357; matches w2/root
  - MY receipt500 greedy_430 R2 .187077158211,Rphi .432682737283,RJ .1378547386,Rfull .001273647; grep root minRphi .43268273728
  - MY receipt500 greedy_1 R2 .4246402506,Rphi .68041498989,RJ .3093023658,Rfull−.077177144824; matches w2 minRfull
- **Proof gaps:**
  - Finite tested n9 planes only; R2/Rphi positive empirical; R_J/Rfull can be negative; no uniform proof/no R2/Rphi counterexample; no Θ.
- **Prior-art note:**
  - Phase28 w2/w1; MY receipt500
- **Notes:**
  - Independent D-trie confirms w2 n9 minima; R2/Rphi positive tested.

### P28-N9-SCAN-5064-NO-R2-RPHI-NEGATIVE — w2 scan 5064 hitting 3D subspaces K≤F7^9 (64 distinct direct-sum reps+5000 greedy random column covers padded9 rank3; sorted-column keys not signed-perm orbit quotient): R2≤0 0, Rphi≤0 0; R_J≤0 5 (min −.000315681993 greedy_3113); R_full≤0 3604 (min −.077177144824 greedy_1); min R2 +.01686774718 greedy_3113, min Rphi +.43268273728 greedy_430; finite nonexhaustive; no R2/Rphi≤0 counterexample

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w2 phase28 scan 5064 hitting 3D subspaces K≤F7^9 (64 distinct direct-sum reps +5000 greedy random column covers padded to9, rank3; sorted-column keys, not signed-permutation orbit quotient). Summary and direct row counts: **R2≤0: 0; R_phi≤0: 0; R_J≤0: 5; R_full≤0: 3604**. Min R2 **+.01686774718** at greedy_3113 (columns as in separate entry; Hcube39,wt counts; Ea2.801243956,Λ.311249328,target1.649547815; R_J−.000315682 negative,Rphi.519132699,Rfull.003175785). Min R_phi **+.43268273728** at greedy_430 (R2.187077158,RJ.137854739,Rfull.001273647). Min R_J −.000315681993 at greedy_3113; min R_full −.077177144824 at greedy_1 (R2.424640251,Rphi.68041499,RJ.309302366). My D-trie receipt500 independently reproduces these three minimum planes. n9 exact P9 membership via hitting K⊂A9; H−L=6ln7−9lnθ=.882103906111>0. R_J/R_full negativity allowed relaxations; R2/Rphi positive all tested; scan finite random/nonexhaustive (no full orbit classification); no R2/Rphi≤0 counterexample; no proof R2/Rphi positivity; no H−L/TRMI counterexample; no Θ.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/members/c7-e-w2/outputs/01_n9_hitting_scan.json
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - Hitting 3D K≤F7^9 ⇒K⊂A9⇒ uniform K⊥ P9 with Wp=θ^-9 1; D-trie computes R2,Rphi,R_J,Rfull
  - Scan 5064: R2≤0 0,Rphi≤0 0,RJ≤0 5 min−.000315682,Rfull≤0 3604 min−.077177145; minR2 .01686774718,minRphi .43268273728; finite nonexhaustive
  - No R2/Rphi≤0; R_J/Rfull negative allowed; no proof/counterexample H−L; no Θ
- **Exact checks / receipts:**
  - w2 summary n_planes5064,greedy_attempts5000,any_R2_le_0 false,any_Rphi_le_0 false,any_RJ_le_0 true,any_Rfull_le_0 true; my count rows R2<=0 0,Rphi<=0 0,RJ<=0 5,Rfull<=0 3604; minima match
  - minR2 greedy_3113 .0168677471799865,RJ−.000315681992688,Rphi .519132699345,Rfull .003175784869; minRphi greedy_430 .432682737283,R2 .187077158211; minRfull greedy_1 −.077177144824,R2 .4246402506
  - MY receipt500 independently matches minima; H−L .882103906111; finite random scan/nonexhaustive
- **Proof gaps:**
  - Finite nonexhaustive scan; R2/Rphi positive tested only; no R2/Rphi≤0 counterexample; no proof R2/Rphi uniform; no Θ.
- **Prior-art note:**
  - Phase28 w2/w1; MY receipt500
- **Notes:**
  - 5064 scan: no R2/Rphi≤0; R_J/Rfull negative; minR2 .0168677.

### P28-DTRIE-THEORY-DIRECT-SUMS-VALID — Translation-invariant D-trie valid: D=K⊥∩{0,±1}^n, W_d=u^wt, Z=sum, row K_x(x+d)=W_d/Z independent x; trie computes R2/Rphi exactly; w1 reproduced n6 K/K* and n9 direct sums K6+L3 R2 .271504684/Rphi .481310714, K*+L3 .111998319/.480685241, L3³ .243753633/.457471989, actual H−L=6ln7−9lnθ=.882103906 all positive; w3 24 indecomp minR2 .1544/minRphi .47068 no violations; w4 12 planes R2 .2326–.4104/Rphi .5771–.6986; no R2/Rphi≤0

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** D-trie translation invariance verified by w1/w2/w4 and my receipt500: for uniform p on K⊥ linear, compatible differences D=K⊥∩{0,±1}^n; W_xy=u^{wt(x−y)} on support; row K_x(x+d)=W_d/Z with Z=Σ_{d∈D}W_d independent of x; m=Z/|K⊥|; conditional prefix tree over D leaf weights W_d/Z gives E C_i,E[−lnC_i],E[φ(C_i)],E[a],target. w1 trie_dp reproduces n6 K R2 .190253473/Rphi .328820051 and K* .030747108/.328194578, n9 direct sums: **K6+L3 R2=.271504684115,Rphi=.481310713513,RJ=.18689998**; **K*+L3 R2=.111998319064,Rphi=.480685241426,RJ=.06085309**; **L3³ R2=.243753633266,Rphi=.457471988861,RJ=.243753633**; D sizes n9 39/33/27, n6 13/11,n3 3; actual H−L=6ln7−9lnθ=.882103906111. w3 covering theory PG(2,7) 57 points; 24 indecomposable hitting K found (119999 trials) minR2 .15440066,minRphi .47068344,no violations; w4 12 random hitting planes R2 .2326–.4104,Rphi .5771–.6986,RJ mostly positive,Rfull negative several; no R2/Rphi negative. R2/Rphi remain positive all tested; R_J/Rfull positivity refuted P6/n9; no proof/uniform R2/Rphi; no H−L/TRMI counterexample; no Θ.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/members/c7-e-w1/outputs/trie_dp.json
  - runs/phase28/pod_e_entropy/members/c7-e-w3/outputs/01_covering_theory.json
  - runs/phase28/pod_e_entropy/members/c7-e-w4/outputs/hitting3d_rtrie.json
- **Laws checked:**
  - K⊥ linear subgroup; uniform p differences D=K⊥∩{0,±1}^n; W_d=u^wt; row conditional K_x(x+d)=W_d/Z independent x; trie exact for R2/Rphi/R_J/Rfull
  - w1 n6 K/K* and n9 direct sums match known/tensor additivity; D sizes; H−L=6ln7−9lnθ .882103906; w3 24 indecomp positive; w4 12 positive
  - No R2/Rphi≤0; only R2/Rphi live; no proof/no H−L counterexample/no Θ
- **Exact checks / receipts:**
  - w1 trie_dp rows K6+L3 R2 .2715046841148202,Rphi .4813107135129363,RJ .18689998; K*+L3 .11199831906360325/.4806852414264179/.06085309; L3^3 .243753633265958/.457471988861; checks match additive sums; D sizes39/33/27
  - MY receipt500 D-trie reproduces w2 n9 min planes; w1 D-trie n6 K/K* matches phase27 direct values; H−L .882103906111
  - w3 24 indecomp minR2 .15440066,minRphi .47068344,no violations; w4 n9 R2 .2326–.4104,Rphi .5771–.6986,no negatives
- **Proof gaps:**
  - D-trie/theory valid; R2/Rphi positive tested only; no uniform proof/counterexample; R_J/Rfull positivity dead; no H−L/TRMI counterexample; no Θ.
- **Prior-art note:**
  - Phase28 w1/w3/w4; MY receipt500
- **Notes:**
  - D-trie valid; direct sums/theory positive; R2/Rphi tested only.

### P28-R2-RPHI-ONLY-LIVE-TARGETS-CONDITIONAL — R_J/R_full positivity dead on P6/n9; R2/R_phi positive all tested 5064 n9 +4228 n6+w3 24+w4 12; minima n9 R2 +.01686774718, Rphi +.43268273728; no R2/Rphi≤0; no uniform R2/Rphi≥cn proof, no H−L/TRMI counterexample; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** After phase27/28 only **R2 and R_phi** remain live positive low-bound targets: R_J and R_full positivity refuted on u1 face P6 (K* R_J−.020398; lead R_full−.065347) and n9 (R_J−.000315682 greedy_3113; R_full min−.077177145); their validity as lower bounds preserved and negative allowed. R2/Rphi positive at all tested: n6 exhaustive4228 hitting multisets/7 orbits min R2 +.0219554322,minRphi +.2968474043 (phase27); n9 scan5064 min R2 +.01686774718,minRphi +.43268273728; w3 24 indecomp minR2 .1544,minRphi .47068; w4 12 random R2 .2326–.4104,Rphi .5771–.6986; direct sums positive. No R2≤0/Rphi≤0 found; R2 margin at greedy3113 tiny .016868 while Rphi .519 robust; no R2/Rphi uniform proof; no H−L/TRMI counterexample; any all-n proof must target R2/Rphi/true gap. Conditional only uniform R2≥c n or Rphi≥c n ⇒H−L≥c n⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; corridor unchanged. No invalid support-E L.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_e_entropy/LEDGER.md
  - runs/phase28/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - R_J/Rfull positivity dead on P6/n9; R2/Rphi positive tested only; no R2/Rphi≤0; no uniform proof
  - Conditional chain uniform R2/Rphi≥cn⇒H−L≥cn⇒TRMI⇒conditional Θ<θ; no unconditional; no Θ
  - No H−L/TRMI counterexample; no invalid support-E L
- **Exact checks / receipts:**
  - n9 scan5064 R2≤0 0,Rphi≤0 0,minR2 .01686774718,minRphi .43268273728; n6 4228 minR2 .0219554322,minRphi .2968474043; w3 24,w4 12 positive; R_J/Rfull negative examples
  - H−L n9 .882103906111>0, n6 .58806927>0; R2 min positive .0168677; no H−L counterexample
  - K1 gap .000491897; conditional β≈.02258; no unconditional Θ; corridor unchanged
- **Proof gaps:**
  - R2/Rphi positive tested only; no uniform proof; no R2/Rphi≤0 counterexample; R_J/Rfull positivity dead; no H−L/TRMI counterexample; no Θ.
- **Prior-art note:**
  - Phase27/28
- **Notes:**
  - Only R2/Rphi live; tested positive; no proof/counterexample; no Θ.

### P28-ROOT-DOCS-AUDIT-W5-MISSING — Root Pod E phase28 honest: 5064 n9 scan no R2/Rphi≤0, minR2 .01686774718 greedy3113, minRphi .432682737 greedy430, R_J/Rfull negative on n9; D-trie/direct sums valid; w3 24 indecomp/w4 12 positive; no R2/Rphi≤0/no proof/no H−L counterexample/no Θ; w5 outputs/scripts only, README/submission/PTC report missing recorded honestly; residual wording 'u1 minimizer' not global min of R2/Rphi; root counts/minima independently verified receipt500; w5 audit not complete

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE28_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON honest: w2 5064 hitting 3D n9 subspaces (64 direct+5000 greedy padded rank3; sorted-column keys not orbit-quotiented): R2≤0 0,Rphi≤0 0,R_J≤0 5,Rfull≤0 3604; min R2+.01686774718 greedy3113 (R_J−.000315682 negative,Rphi.519132699,Rfull.003175785),minRphi+.43268273728 greedy430,minRfull−.077177144824 greedy1; R_J/Rfull positivity dead P6/n9, only R2/Rphi live; w1 D-trie reproduces n6 K/K* and n9 direct sums (K6+L3 R2.271504684/Rphi.481310714; K*+L3 .111998319/.480685241; L3³ .243753633/.457471989; H−L6ln7−9lnθ.882103906); w3 24 indecomp minR2 .15440066,minRphi.47068344,no violations; w4 12 planes R2.2326–.4104,Rphi.5771–.6986; no R2/Rphi≤0; no proof/no H−L counterexample/no Θ; corridor unchanged; w5 outputs/scripts only README/submission/PTC missing recorded honestly. **Residual notes:** (i) w5 PTC audit/README/submission absent at final; root records honestly; no independent w5 audit; my receipt500 independently verifies greedy3113/430/1 minima via D-trie; w1/w4 direct sums consistent. (ii) wording 'uniform p on K⊥ exact P9 u1 minimizer' means P9 KKT/face fixed point, not global minimizer of R2/Rphi (R_J negative at greedy3113); clarify as earlier. (iii) root says w3 24 indecomp/w4 12; current w3 output 24 samples minR2 .1544/minRphi .47068 no violations; w4 n9 range positive; no proof overclaim. (iv) brief H−L6ln7−9lnθ .882103906 correct (n9); no typo. (v) limited finite random scan not exhaustive/orbit quotient; no R2/Rphi counterexample; no H−L/TRMI counterexample; no Θ.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_e_entropy/POD_REPORT.md
  - runs/phase28/pod_e_entropy/members/c7-e-w2/outputs/01_n9_hitting_scan.json
  - runs/phase28/pod_e_entropy/members/c7-e-w5/
- **Laws checked:**
  - Root scan counts/minima/R2-Rphi positive/R_J-Rfull negative/D-trie/w3/w4/no proof/no counterexample/no Θ match w1/w2/w3/w4 and MY receipt500
  - w5 missing recorded honestly; no independent w5 audit; my receipt500 verifies selected n9 min planes; w1/w4 direct sums consistent
  - 'u1 minimizer' wording nuance; finite nonexhaustive scan; no proof overclaim; corridor unchanged
- **Exact checks / receipts:**
  - MY receipt500 matches root minima greedy3113 R2 .01686774718,Rphi .519132699,RJ−.000315682; greedy430 R2 .187077158,Rphi .432682737; greedy1 Rfull−.077177145; root counts R2≤0 0,Rphi≤0 0,RJ≤0 5,Rfull≤0 3604 verified rows
  - w1 trie_dp direct sums match root; w3 24 indecomp current output; w4 12 planes positive; w5 directory only outputs(empty)/scripts, no README/report
  - root honest no R2/Rphi≤0/no proof/no H−L counterexample/no Θ; wording nuance; H−L .882103906 correct
- **Proof gaps:**
  - Root honest; w5 audit/docs missing; wording 'u1 minimizer' nuance; finite nonexhaustive scan; no R2/Rphi≤0 counterexample; no uniform R2/Rphi proof; no Θ.
- **Prior-art note:**
  - Pod E phase28 roots/w1-w4; MY receipt500
- **Notes:**
  - Root honest; w5 missing recorded; receipt500 verifies min planes; R2/Rphi tested positive.

### P28-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R2/Rphi/B2/B1/R_full/Rrep≥cn/true entropy gap/weak TRMI; R_J and R_full positivity both REFUTED on u1 face P6/n9 hitting crystals (K* R_J−.020398; lead R_full−.065347; n9 R_J−.0003157,Rfull−.077177) while R2/Rphi positive all tested; no R2/Rphi≤0; H−L positive; no all-n proof; prior phase27/26/25/24/23/22/21/20/19/18/16/15/14/CE/FW/alpha/K1 unchanged; α(C7⁴)=108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase28; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R2/Rphi/B2/B1/R_full/Rrep uniform positivity, Λ lower bound all unproved; no H−L/TRMI counterexample found. **R_J and R_full positivity both refuted on u1 face P6/n9 hitting crystals**: K* R_J−.020398; lead R_full−.065347; n9 greedy3113 R_J−.000315682,R2+.01686774718,Rphi+.519132699,Rfull+.003175785; n9 greedy1 Rfull−.077177145,R2+.424640251,Rphi+.68041499; H−L n6 .58806927,n9 .882103906 positive. R2/Rphi positive all tested n6 4228+n9 5064+w3 24+w4 12; no R2/Rphi≤0; no uniform R2/Rphi proof; only R2/Rphi/true gap live targets. Prior: phase27 lead K/K* P6 verified; R_J/Rfull positivity refuted P6; R2/Rphi tested positive. Phase26 universal arbitrary-p R_J superadditivity false (w3Δ−.08024065,w1Δ−.118545,w4Δ−.010134); arbitrary off-face R_J negative; w2 phase26 invalid row mass; face-only proof missing. Phase25 slice-face false at H/p2/nonproducts; H line crystals zero-gap; no X-slice identity; naive gaps negative; no amortized. Phase24 B1 positive wider P2 min .1703205/no proof; phase23 exact p2/no below-p2; phase22 B2 valid mean-only min H .04705074; variance K2 only R2 not R_J; phase21 full586 Handelman numeric only/Farkas verified no exact/SOS/Q<0/degree4; phase20 finite-DAG Bellman equivalence/cH stands after ccap double-p_y retraction; phase19 V=1 false; phase18 Rfull valid/RJ valid; phase16 E Z identity false actual Rrep positive; phase15 support refuted global H×H; phase14; CE/FW refuted; finite alpha closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; K1 gap .000491897; never use108 upper.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_e_entropy/LEDGER.md
  - runs/phase28/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No uniform R2/Rphi/B2/B1/Rfull/Rrep proof; R_J/Rfull positivity refuted P6/n9; R2/Rphi positive tested only; no R2/Rphi≤0 counterexample; no H−L/TRMI counterexample; no Θ
  - prior corrections/finite alpha unchanged; alpha108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - n9 5064 R2≤0 0,Rphi≤0 0,minR2 .01686774718,Rphi .519132699,RJ−.000315682; n6 4228 minR2 .0219554,minRphi .2968474; w3 24/w4 12 positive; R_J/Rfull negative examples
  - H−L n9 .882103906,n6 .58806927 positive; R2 min .0168677 positive; no R2/Rphi≤0; no H−L/TRMI counterexample
  - K1 gap .000491897; conditional β≈.02258; no unconditional Θ; alpha authority108..112 Lean114
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/R2/Rphi/B2/B1/Rfull/Rrep unproved; R_J/Rfull positivity dead P6/n9; R2/Rphi tested positive only; no R2/Rphi≤0 counterexample; no H−L/TRMI counterexample; no Θ proof; no unconditional bound.
- **Prior-art note:**
  - Phase7–27; Phase28
- **Notes:**
  - No solution; only R2/Rphi live targets tested positive; no proof/no Θ.

### P28-N1 — n9 hitting-plane K (best R2) exact P9 membership/R_J,R2,R_phi values/counterexample.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID N9 P9 POINT / R_J FAILS, R2/R_PHI SURVIVE  |  **Auditor:** c7-v-w3
- **Claim:** n9 hitting-plane K (best R2) exact P9 membership/R_J,R2,R_phi values/counterexample.

### P28-N2 — Fixed-shear family and coordinate-order scans on n9 direct sums/extensions.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE SCANS / POSITIVE R2,R_PHI  |  **Auditor:** c7-v-w3
- **Claim:** Fixed-shear family and coordinate-order scans on n9 direct sums/extensions.

### P28-N3 — Broader n9 shear hill-climb/random 3D search for R2≤0/R_phi≤0; structure.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID SAMPLED SEARCH / NO R2-R_PHI COUNTEREXAMPLE  |  **Auditor:** c7-v-w3
- **Claim:** Broader n9 shear hill-climb/random 3D search for R2≤0/R_phi≤0; structure.

### P28-T1 — Certificates/global proof for R2/Rphi, Pod S root and Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Certificates/global proof for R2/Rphi, Pod S root and Theta(C7).

### E28-01 — Pod E n9 3D hitting-plane scan finite negative for R2/Rphi: 5064 distinct hitting 3D subspaces K≤F7^9 (64 direct-sum reps+5000 greedy random column covers padded9 rank3; sorted-column keys not signed-perm orbit quotient); every p uniform K⊥ (117649=7^6 points) exact P9 u1 minimizer. any_R2_le_0=false,any_Rphi_le_0=false. Min R2=+.01686774718 at greedy_3113 columns[(4,1,1),(2,4,4),(6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)]; Hcube39,wt counts{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2},Ea2.801243956,Λ.311249328,target1.649547815,RJ=−.000315682<0,Rphi=.519132699,Rfull=.003175785. Min Rphi=+.4326827373 at greedy_430 columns[(5,3,1),(6,5,4),(3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)]; Hcube41,R2 .187077158,RJ .137854739,Rfull .001273647. R_full≤0 on3604/5064, min Rfull−.07717714482 at greedy_1 columns[(0,0,3),(0,0,5),(0,0,6),(5,6,2),(1,4,6),(3,5,5),(2,3,6),(2,5,4),(4,3,6)]; R2 .424640251,RJ .309302366,Rphi .680414990. R_J≤0 on5 planes min−.000315682 at min-R2 plane. Consistent Phase27; R_J/Rfull positivity dead as proof routes not H−L/TRMI. No R2/Rphi≤0 found; scan nonexhaustive; no proof.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE N9 SCAN NEGATIVE FOR R2/RPHI: 5064 HITTING PLANES,NO R2<=0/NO RPHI<=0; MIN R2 +.01686774718,MIN RPHI +.43268273728; RJ NEGATIVE MIN−.000315682 AT MINR2 PLANE; RFULL NEGATIVE3604/5064 MIN−.077177145; NO THETA  |  **Auditor:** c7-v-w4
- **Claim:** Pod E n9 3D hitting-plane scan finite negative for R2/Rphi: 5064 distinct hitting 3D subspaces K≤F7^9 (64 direct-sum reps+5000 greedy random column covers padded9 rank3; sorted-column keys not signed-perm orbit quotient); every p uniform K⊥ (117649=7^6 points) exact P9 u1 minimizer. any_R2_le_0=false,any_Rphi_le_0=false. Min R2=+.01686774718 at greedy_3113 columns[(4,1,1),(2,4,4),(6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)]; Hcube39,wt counts{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2},Ea2.801243956,Λ.311249328,target1.649547815,RJ=−.000315682<0,Rphi=.519132699,Rfull=.003175785. Min Rphi=+.4326827373 at greedy_430 columns[(5,3,1),(6,5,4),(3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)]; Hcube41,R2 .187077158,RJ .137854739,Rfull .001273647. R_full≤0 on3604/5064, min Rfull−.07717714482 at greedy_1 columns[(0,0,3),(0,0,5),(0,0,6),(5,6,2),(1,4,6),(3,5,5),(2,3,6),(2,5,4),(4,3,6)]; R2 .424640251,RJ .309302366,Rphi .680414990. R_J≤0 on5 planes min−.000315682 at min-R2 plane. Consistent Phase27; R_J/Rfull positivity dead as proof routes not H−L/TRMI. No R2/Rphi≤0 found; scan nonexhaustive; no proof.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md §0.1-0.2
  - runs/phase28/pod_e_entropy/members/c7-e-w2/outputs/01_n9_hitting_scan.json
  - runs/phase28/pod_e_entropy/members/c7-e-w2/README.md
- **Laws checked:**
  - K hitting{3,4} 3D => K∩D9={0},K⊂A9 => uniform K⊥∈P9 u1 face global minimizer
  - 5064 planes any R2<=0 false, any Rphi<=0 false; RJ/Rfull can be negative
  - min R2 .016867747>0,min Rphi .432682737>0; finite nonexhaustive
- **Exact checks / receipts:**
  - Read root §0.1-0.2,w2 scan/README; 5064 planes,any_R2_le_0 false,any_Rphi_le_0 false,minR2 .01686774718,minRphi .43268273728; minRJ−.000315682 at minR2; Rfull 3604 negatives min−.077177145. Valid finite negative for R2/Rphi.
- **Proof gaps:**
  - No R2/Rphi counterexample; finite nonexhaustive; no all-n R2/Rphi proof; no Theta.
- **Prior-art note:**
  - Phase27 n6; phase28 Pod E w2.

### E28-02 — D-trie translation-invariance DP verified: D=K⊥∩{0,±1}^n, W_d=u^wt(d),Z=ΣW_d, p uniform K⊥; row K_x(x+d)=W_d/Z independent x, m=Z/|K⊥|=θ^-n; leaf weights W/Z; sequential C_i via trie prefix; R2=ΣE[−lnC_i]−target,Rphi=ΣEφ(C_i)−target,target=Σ(W/Z)wt ln1/u; H−L=ln7^6−9lnθ=.882103906111 for n9. w1 reproduced n6 K/K*, n3 line and n9 direct sums to1e−12. n9 direct sums: K6lead+L3 R2 .271504684115,Rphi .481310713513,Rfull .015904210271,D39; K*+L3 R2 .111998319064,Rphi .480685241426,Rfull .129422322167,D33; L3³ R2 .243753633266,Rphi .457471988861,Rfull .243753633266,D27; all Ea/target positive and H−L .882103906111. w4 independent: 12 additional greedy hitting planes R2 .2326–.4104,Rphi .5771–.6986,RJ mostly positive,Rfull negative several; no R2/Rphi negative; 13 direct-sum constructions positive. Valid DP/positive direct sums; no proof/no counterexample.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID D-TRIE VERIFICATION + FINITE POSITIVE DIRECT SUMS: K6+L3/K*+L3/L3³ ALL R2 .111998–.271505,RPHI .457472–.481311 POSITIVE,H−L .8821039; EXTRA12 PLANES POSITIVE R2/RPHI; NO PROOF/COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** D-trie translation-invariance DP verified: D=K⊥∩{0,±1}^n, W_d=u^wt(d),Z=ΣW_d, p uniform K⊥; row K_x(x+d)=W_d/Z independent x, m=Z/|K⊥|=θ^-n; leaf weights W/Z; sequential C_i via trie prefix; R2=ΣE[−lnC_i]−target,Rphi=ΣEφ(C_i)−target,target=Σ(W/Z)wt ln1/u; H−L=ln7^6−9lnθ=.882103906111 for n9. w1 reproduced n6 K/K*, n3 line and n9 direct sums to1e−12. n9 direct sums: K6lead+L3 R2 .271504684115,Rphi .481310713513,Rfull .015904210271,D39; K*+L3 R2 .111998319064,Rphi .480685241426,Rfull .129422322167,D33; L3³ R2 .243753633266,Rphi .457471988861,Rfull .243753633266,D27; all Ea/target positive and H−L .882103906111. w4 independent: 12 additional greedy hitting planes R2 .2326–.4104,Rphi .5771–.6986,RJ mostly positive,Rfull negative several; no R2/Rphi negative; 13 direct-sum constructions positive. Valid DP/positive direct sums; no proof/no counterexample.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md §0.3
  - runs/phase28/pod_e_entropy/members/c7-e-w1/outputs/trie_dp.json
  - runs/phase28/pod_e_entropy/members/c7-e-w4/outputs/hitting3d_rtrie.log
- **Laws checked:**
  - translation invariance D weights; Z/|Kperp|=theta^-n; trie DP verified n3/n6/n9 direct sums
  - direct sums positive; w4 extra 12 planes positive R2/Rphi; no negative
- **Exact checks / receipts:**
  - Read root §0.3,w1 trie_dp,w4 log; n9 direct sums values; D sizes39/33/27; H−L .882103906111; no R2/Rphi negative. Valid verified DP/direct-sum finite positive.
- **Proof gaps:**
  - D-trie finite sampled; direct sums positive only; no general R2/Rphi proof; no counterexample/Theta.
- **Prior-art note:**
  - Phase27; phase28 Pod E w1/w4.

### S28-01 — Pod S w4 n9 shear/local search finds NEW LOWEST positive R2 .0062907587671, below Pod E root .0168677; no R2/Rphi≤0. 3125 shear candidates from101 n6 candidates used; best_R2 K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]], base_key[4,5,0,2,5,1,5,3,4,5,5,6],phi[[1,6],[0,1],[0,1]]; record A_size39,Z2.41597735261586,Cfull .191527553174288,Rfull .003175784869,RJ−.020822570100,R2 .006290758767,Rphi .516431574789; 3000 local iters no lower. Independent audit_n9_shear_bestR2.out: K size343 nonzero342 hitting true,D size39,Z matches,m=2.0535468662e−5 matches theta^-9,Ea2.801243955546,target1.649547815037,Cfull .191527553174288,Rfull .003175784869,RJ−.020822570100,R2+.006290758767,Rphi+.516431574789,H−L .882103906111; matches w4 to1e−15. best_Rphi .429682791 at another K rows[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] (R2 .261451488,RJ .202629573,Rfull−.047144443) — n9 Rphi min among found .429682791, still positive and > n6 min .296847; negative_metrics_count1874 likely R_J/Rfull negatives, no R2/Rphi negative_metrics reported; best R2 lower than Pod E root/w2 min .0168677 (root not cross-updated). No R2/Rphi≤0; no proof/no Theta. R_J/Rfull negative again (RJ−.02082257 at bestR2).

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID POD S W4 N9 SEARCH/NEW LOWEST R2 +.006290758767 (INDEPENDENTLY VERIFIED TO1E−15), RPHI MIN .429682791 POSITIVE; RJ−.02082257 NEGATIVE AT BESTR2,RFULL+.003175785; NO R2/RPHI≤0; POD E ROOT MIN .0168677 OUTDATED/SUPERSEDED; NO PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S w4 n9 shear/local search finds NEW LOWEST positive R2 .0062907587671, below Pod E root .0168677; no R2/Rphi≤0. 3125 shear candidates from101 n6 candidates used; best_R2 K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]], base_key[4,5,0,2,5,1,5,3,4,5,5,6],phi[[1,6],[0,1],[0,1]]; record A_size39,Z2.41597735261586,Cfull .191527553174288,Rfull .003175784869,RJ−.020822570100,R2 .006290758767,Rphi .516431574789; 3000 local iters no lower. Independent audit_n9_shear_bestR2.out: K size343 nonzero342 hitting true,D size39,Z matches,m=2.0535468662e−5 matches theta^-9,Ea2.801243955546,target1.649547815037,Cfull .191527553174288,Rfull .003175784869,RJ−.020822570100,R2+.006290758767,Rphi+.516431574789,H−L .882103906111; matches w4 to1e−15. best_Rphi .429682791 at another K rows[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] (R2 .261451488,RJ .202629573,Rfull−.047144443) — n9 Rphi min among found .429682791, still positive and > n6 min .296847; negative_metrics_count1874 likely R_J/Rfull negatives, no R2/Rphi negative_metrics reported; best R2 lower than Pod E root/w2 min .0168677 (root not cross-updated). No R2/Rphi≤0; no proof/no Theta. R_J/Rfull negative again (RJ−.02082257 at bestR2).
- **Evidence files:**
  - runs/phase28/pod_s_spectral/w4_n9_search_opt/outputs/01_shear_search.json
  - runs/phase28/pod_v_verify/c7-v-w4/outputs/audit_n9_shear_bestR2.out
- **Laws checked:**
  - K rows hitting343 all nonzero,D=Kperp∩{0,±1}^9 size39,Z match, uniform p∈P9 global u1 minimizer
  - independent R2+.006290758767,Rphi+.516431575,RJ−.02082257,Rfull+.003175785,H−L+.882103906; matches w4
  - new n9 R2 min lower positive; Rphi min .429682791 positive; no R2/Rphi negative
- **Exact checks / receipts:**
  - Independent audit_n9_shear_bestR2.out matches w4 bestR2 to1e−15: Ea2.801243955546,target1.649547815037,RJ−.020822570100,R2.006290758767,Rphi.516431574789,Rfull.003175784869,Cfull.191527553174288,H−L.882103906111. Read w4 01/02; no lower local iters; bestRphi .429682791 positive. Valid independent strong finite negative for R2/Rphi positivity counterexample (none) and new lower min.
- **Proof gaps:**
  - No R2/Rphi≤0 found; min R2 now .00629075877 positive small; search finite/heuristic (shear/local) not exhaustive; no all-n proof/Theta.
- **Prior-art note:**
  - Phase27 n6; phase28 Pod S w4; my independent verification.

### S28-02 — Pod S w2 shear family: K=K6+span{(u,L)},L=(1,2,3), all7^4=2401 cosets for8 K6 reps (7 n6 orbits+lead original)=19208 shears evaluated; every shear hitting (t≠0 third block tL hits{3,4} since L hitting; t=0 K6 hits); fixed coordinate order K6 rows first6,L last3. no_R2_nonpositive true; global min R2 .243753633266 at orbit0/direct u0; min Rphi .457471988858; min RJ in this family .160265520; direct_u0 values listed; no lower than n6 (n6 min R2 .021955432,n6 min Rphi .296847). Caveats only L=(1,2,3) fixed coordinate order; L choices/signs/coordinate perms not exhaustive. This narrower third-row shear family does NOT contain Pod S w4 bestR2 .00629075877 which also shifts last3 entries of first two generators; w2 min .24375 is not global n9 min. w3 n9 structure output present. No R2/Rphi negative; no proof/Theta.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NARROW SHEAR FAMILY NEGATIVE: 19208 SHEARS ALL R2/RPHI POSITIVE MIN R2 .2437536/MINRPHI .457472; NARROWER THAN W4 .00629075877 SO W2 MIN NOT GLOBAL; NO R2/RPHI≤0/NO PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S w2 shear family: K=K6+span{(u,L)},L=(1,2,3), all7^4=2401 cosets for8 K6 reps (7 n6 orbits+lead original)=19208 shears evaluated; every shear hitting (t≠0 third block tL hits{3,4} since L hitting; t=0 K6 hits); fixed coordinate order K6 rows first6,L last3. no_R2_nonpositive true; global min R2 .243753633266 at orbit0/direct u0; min Rphi .457471988858; min RJ in this family .160265520; direct_u0 values listed; no lower than n6 (n6 min R2 .021955432,n6 min Rphi .296847). Caveats only L=(1,2,3) fixed coordinate order; L choices/signs/coordinate perms not exhaustive. This narrower third-row shear family does NOT contain Pod S w4 bestR2 .00629075877 which also shifts last3 entries of first two generators; w2 min .24375 is not global n9 min. w3 n9 structure output present. No R2/Rphi negative; no proof/Theta.
- **Evidence files:**
  - runs/phase28/pod_s_spectral/w2_n9_extensions/outputs/02_summary.json
  - runs/phase28/pod_s_spectral/w2_n9_extensions/outputs/01_shear_scan.json
  - runs/phase28/pod_s_spectral/w3_n9_structure/outputs/01_structure.json
- **Laws checked:**
  - 19208 third-row shears all hitting; no R2/Rphi nonpositive; min R2 .2437536,minRphi .457472
  - narrower than w4 shear; w2 min not global; no R2/Rphi negative
- **Exact checks / receipts:**
  - Read w2 02_summary; total_shears19208,n_K6 8,no_R2_nonpositive true,no_Rphi_nonpositive,global_min R2 .243753633,Rphi .457471989,RJ .1602655; caveats noted; no R2/Rphi negative. Valid narrower-family finite positive.
- **Proof gaps:**
  - Family fixed L=(1,2,3)/ordering; does not cover w4 general shear; no all-n proof/Theta.
- **Prior-art note:**
  - Phase28 Pod S w2,w4.

### S28-03 — Docs/roots coverage: Pod E PHASE28_RESULTS.md present honest: 5064 n9 hitting planes no R2/Rphi≤0; min R2 .01686774718,minRphi .43268273728,RJ min−.000315682 at minR2,Rfull negative3604/5064 min−.077177145; D-trie verified/direct sums positive; R_J/Rfull positivity dead not H−L/TRMI; no all-n proof. But root min R2 .0168677/minRphi .4326827 is NOT current global n9 minimum: Pod S w4 shear search has bestR2 .0062907587671 independently verified,H−L+.882103906,RJ−.02082257,Rphi .516431575,Rfull .003175785; bestRphi .429682791; both positive so root no-R2/Rphi-negative conclusion remains. Pod S PHASE28_RESULTS root absent at cutoff19:05:28; w1 direct-sum audit,w2 19208 shears,w3 structure,w4 shear/local search present; w5 updated pass=true,audit_complete=true,discrepancies[] (earlier pass=false stale pending outputs). No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root except not-yet-cross-updated min R2/Rphi superseded by w4; root honest no R2/Rphi negative.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E ROOT HONEST NO R2/RPHI≤0 BUT ITS MIN R2 .0168677/MINRPHI .4326827 SUPERSEDED BY POD S W4 .00629075877/.429682791 POSITIVE (INDEPENDENTLY VERIFIED); POD S ROOT ABSENT CUTOFF; W5 PASS TRUE; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Docs/roots coverage: Pod E PHASE28_RESULTS.md present honest: 5064 n9 hitting planes no R2/Rphi≤0; min R2 .01686774718,minRphi .43268273728,RJ min−.000315682 at minR2,Rfull negative3604/5064 min−.077177145; D-trie verified/direct sums positive; R_J/Rfull positivity dead not H−L/TRMI; no all-n proof. But root min R2 .0168677/minRphi .4326827 is NOT current global n9 minimum: Pod S w4 shear search has bestR2 .0062907587671 independently verified,H−L+.882103906,RJ−.02082257,Rphi .516431575,Rfull .003175785; bestRphi .429682791; both positive so root no-R2/Rphi-negative conclusion remains. Pod S PHASE28_RESULTS root absent at cutoff19:05:28; w1 direct-sum audit,w2 19208 shears,w3 structure,w4 shear/local search present; w5 updated pass=true,audit_complete=true,discrepancies[] (earlier pass=false stale pending outputs). No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root except not-yet-cross-updated min R2/Rphi superseded by w4; root honest no R2/Rphi negative.
- **Evidence files:**
  - runs/phase28/pod_e_entropy/PHASE28_RESULTS.md
  - runs/phase28/pod_s_spectral/w5_phase28_audit/outputs/verify_phase28_audit.json
- **Laws checked:**
  - root honest/no R2/Rphi negative but min R2/Rphi superseded by Pod S w4 lower positive .00629075877/.429682791
  - Pod S root absent; w5 pass true; no other pods; no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root,Pod S w4/w2/w5; w4 best R2 .00629075877 independently verified; root min .0168677 stale; no R2/Rphi negative; w5 pass true; only E/S/V. Valid doc audit.
- **Proof gaps:**
  - No R2/Rphi≤0 counterexample; min R2 small positive .00629075877; finite heuristic search; no all-n proof; no Theta.
- **Prior-art note:**
  - Phase28 Pod E/S; my independent n9 shear audit.

### ALL28-01 — FINAL ANSWER phase28: NO complete proof or counterexample for Theta(C7) exists in audited phase28 material. n9 3D hitting K≤F7^9: K size343 all342 nonzero hit{3,4},K⊥117649=7^6,p uniform K⊥ exact P9 u1 minimizer W9p=θ^-9 1,m=2.0535468662e-5, H−L=ln7^6−9lnθ=.882103906111. Pod E w2 5064 planes: any_R2_le0 false,any_Rphi_le0 false; min R2 .01686774718 greedy_3113,Hcube39,Ea2.801243956,target1.649547815,RJ−.000315682<0,Rphi .519132699,Rfull .003175785; min Rphi .43268273728 greedy_430,Hcube41,R2 .187077158,RJ .137854739,Rfull .001273647; Rfull≤0 3604/5064 min−.07717714482; RJ≤0 5 planes min−.000315682. Pod S w4 shear/local search3125 candidates/101 n6 reps,3000 local iters: NEW LOWEST positive R2 +.0062907587671 at K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] (A39,Z2.4159773526,Cfull.19152755317,Rfull.00317578487,RJ−.02082257010,R2+.00629075877,Rphi .51643157479); my independent audit_n9_shear_bestR2.out verifies K343 hitting,D39,Z,m theta^-9,Ea2.801243955546,target1.649547815037,RJ−.020822570100,R2+.006290758767,Rphi+.516431574789,Rfull+.003175784869,H−L .882103906111 to1e−15. bestRphi w4 .429682791 at other K,R2 .261451488 positive; n9 Rphi min among found .429682791>0; n6 Rphi min .296847. No R2≤0/Rphi≤0 anywhere; min R2 now +.00629075877 positive smaller than n6 min .021955432 and Pod E root .0168677; R_J/R_full positivity already refuted at global crystals (RJ negative at bestR2; Rfull negative), not H−L/TRMI. Pod E root minR2 .0168677/minRphi .4326827 outdated/superseded by Pod S w4 lower positive values; root no-R2/Rphi-negative conclusion remains. Pod E w1 D-trie direct sums positive; Pod S w2 narrower19208 shear minR2 .2437536 not global; Pod S w5 updated pass=true discrepancies[]; Pod E root present honest; Pod S root absent cutoff19:05:28; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof/counterexample for Theta(C7).

- **Pod/source:** ALL  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OR COUNTEREXAMPLE FOR THETA(C7); N9 HITTING PLANES R2/RPHI ALL POSITIVE; MIN R2 +.006290758767 AT POD S W4 SHEAR (INDEPENDENT VERIFY TO1E−15), MIN RPHI +.429682791 N9 / +.296847 N6; R_J−.02082257 & R_FULL CAN BE NEGATIVE AT GLOBAL CRYSTALS (NOT H−L/TRMI); NO R2/RPHI≤0; POD E ROOT MIN .0168677/.4326827 SUPERSEDED; W5 PASS TRUE; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase28: NO complete proof or counterexample for Theta(C7) exists in audited phase28 material. n9 3D hitting K≤F7^9: K size343 all342 nonzero hit{3,4},K⊥117649=7^6,p uniform K⊥ exact P9 u1 minimizer W9p=θ^-9 1,m=2.0535468662e-5, H−L=ln7^6−9lnθ=.882103906111. Pod E w2 5064 planes: any_R2_le0 false,any_Rphi_le0 false; min R2 .01686774718 greedy_3113,Hcube39,Ea2.801243956,target1.649547815,RJ−.000315682<0,Rphi .519132699,Rfull .003175785; min Rphi .43268273728 greedy_430,Hcube41,R2 .187077158,RJ .137854739,Rfull .001273647; Rfull≤0 3604/5064 min−.07717714482; RJ≤0 5 planes min−.000315682. Pod S w4 shear/local search3125 candidates/101 n6 reps,3000 local iters: NEW LOWEST positive R2 +.0062907587671 at K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] (A39,Z2.4159773526,Cfull.19152755317,Rfull.00317578487,RJ−.02082257010,R2+.00629075877,Rphi .51643157479); my independent audit_n9_shear_bestR2.out verifies K343 hitting,D39,Z,m theta^-9,Ea2.801243955546,target1.649547815037,RJ−.020822570100,R2+.006290758767,Rphi+.516431574789,Rfull+.003175784869,H−L .882103906111 to1e−15. bestRphi w4 .429682791 at other K,R2 .261451488 positive; n9 Rphi min among found .429682791>0; n6 Rphi min .296847. No R2≤0/Rphi≤0 anywhere; min R2 now +.00629075877 positive smaller than n6 min .021955432 and Pod E root .0168677; R_J/R_full positivity already refuted at global crystals (RJ negative at bestR2; Rfull negative), not H−L/TRMI. Pod E root minR2 .0168677/minRphi .4326827 outdated/superseded by Pod S w4 lower positive values; root no-R2/Rphi-negative conclusion remains. Pod E w1 D-trie direct sums positive; Pod S w2 narrower19208 shear minR2 .2437536 not global; Pod S w5 updated pass=true discrepancies[]; Pod E root present honest; Pod S root absent cutoff19:05:28; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof/counterexample for Theta(C7).
- **Evidence files:**
  - runs/phase28/pod_v_verify/c7-v-w4/submission.md
  - runs/phase28/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - n9 hitting K/P9/membership verified independently; R2/Rphi positive all scans incl new lowest R2 +.00629075877
  - R_J/Rfull can be negative at global n9 crystals; not H−L/TRMI; no R2/Rphi≤0; no all-n proof/Theta
  - root min superseded; w5 pass true; no Q_H²/108
- **Exact checks / receipts:**
  - Independent audit_n9_shear_bestR2.out matches w4 to1e−15: K343 hitting,D39,Z2.4159773526,m theta^-9,Ea2.801243955546,target1.649547815037,RJ−.020822570100,R2.006290758767,Rphi.516431574789,Rfull.003175784869,H−L.882103906111. Pod E scan5064 no R2/Rphi negative,minR2.016867747,minRphi.432682737; Pod S w4 bestRphi.429682791; n9 direct sums positive; w5 pass true; no proof/no Theta counterexample.
- **Proof gaps:**
  - No R2≥cn/Rphi≥cn proof; no R2/Rphi≤0 counterexample; min R2 small positive .00629075877; heuristic finite n9 search; R_J/Rfull routes dead; no Q_H² alpha/code/theta-tightness; no Theta.
- **Prior-art note:**
  - Phase27 n6; phase28 Pod E/S; my independent n9 shear verification.

### P28-N9-DIRECTSUM-TRIE — Translation-invariant D-trie for n9 uniform K⊥, exact P9 membership and direct-sum R2/Rphi values.

- **Pod/source:** Pod E w1/w2/w5, Pod S w1/w4/w5, Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID TRIE/IDENTITIES + NUMERIC DIRECT-SUM VALUES: TRANSLATION INVARIANCE VERIFIED, ADDITIVITY EXACT, ALL POSITIVE; NO CERTIFICATE/GLOBAL PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Translation-invariant D-trie for n9 uniform K⊥, exact P9 membership and direct-sum R2/Rphi values.
- **Laws checked:**
  - values
  - scope
- **Exact checks / receipts:**
  - D-trie row K_x(x+d)=W_d/Z; direct sums additive exact to printed precision
  - K6⊕L3 R2.271504684115,Rphi.481310713513; K*⊕L3 .111998319064,.480685241426; three lines .243753633266,.457471988861
  - H−L.882103906111 positive; all direct sums positive; float64 numeric only
- **Proof gaps:**
  - float64 only; verified direct sums only; no exhaustive n9 or uniform bound; no Θ
- **Prior-art note:**
  - uniform linear K⊥ Fourier/hitting translation invariance standard; internal Phase28
- **Notes:**
  - D-trie row K_x(x+d)=W_d/Z; direct sums additive exact to printed precision
  - K6⊕L3 R2.271504684115,Rphi.481310713513; K*⊕L3 .111998319064,.480685241426; three lines .243753633266,.457471988861
  - H−L.882103906111 positive; all direct sums positive; float64 numeric only

### P28-N9-SEARCH-NO-R2-PHI — Search 3D n9 hitting K for R2≤0/Rphi≤0; minima/coverage/artifacts.

- **Pod/source:** Pod E w2/w4/w5, Pod S w4/w5, Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/NEGATIVE: NO R2≤0 OR RPHI≤0 FOUND IN5064+3125 N9 HITTING PLANES; R2/RPHI REMAIN POSITIVE; N9 R_J/RFULL CAN BE NEGATIVE; NO COUNTEREXAMPLE TO R2/RPHI; OPEN UNIFORM PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Search 3D n9 hitting K for R2≤0/Rphi≤0; minima/coverage/artifacts.
- **Laws checked:**
  - greedy
  - shear
  - scope
- **Exact checks / receipts:**
  - Pod E w2 5064 planes any_R2≤0 false,any_Rphi≤0 false; minR2+.01686774718,minRphi+.432682737283; any_RJ≤0 true,any_Rfull≤0 true,minRfull−.077177144824
  - Pod S w4 shear3125 bestR2+.006290758767 positive,bestRphi+.429682791149 positive; negatives only Rfull/RJ
  - No R2/Rphi≤0; tested lower R2 positive; nonexhaustive/no uniform proof
- **Proof gaps:**
  - searches nonexhaustive; no full classification; float64; n9 negative RJ/Rfull only relaxation failures; no Θ
- **Prior-art note:**
  - n9 hitting/Fourier/trie DP standard; internal Phase28
- **Notes:**
  - Pod E w2 5064 planes any_R2≤0 false,any_Rphi≤0 false; minR2+.01686774718,minRphi+.432682737283; any_RJ≤0 true,any_Rfull≤0 true,minRfull−.077177144824
  - Pod S w4 shear3125 bestR2+.006290758767 positive,bestRphi+.429682791149 positive; negatives only Rfull/RJ
  - No R2/Rphi≤0; tested lower R2 positive; nonexhaustive/no uniform proof

### P28-N9-NEG-RJ-RFULL — n9 negative R_J/R_full records and scope relative to R2/Rphi/H−L.

- **Pod/source:** Pod E w2, Pod S w4, Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE RECORDS: N9 R_J AND R_FULL POSITIVITY FAIL ON TESTED P9 CRYSTALS; R2/RPHI POSITIVE SURVIVE; NO R2/RPHI COUNTEREXAMPLE OR Θ  |  **Auditor:** c7-v-w5
- **Claim:** n9 negative R_J/R_full records and scope relative to R2/Rphi/H−L.
- **Laws checked:**
  - negatives
  - scope
- **Exact checks / receipts:**
  - n9 RJ negative −.000315681993 w2 / −.020822570100 shear; Rfull negative min−.077177144824 w2/−.047144442521 shear
  - At all negative points R2/Rphi positive; H−L.882103906111 positive; nonordering observed
  - No R2/Rphi≤0; no Θ; relaxation-only failures
- **Proof gaps:**
  - only R_J/Rfull relaxations fail; R2/Rphi uniform positivity open; nonexhaustive; no proof
- **Prior-art note:**
  - Rényi/collision/φ relaxation standard; internal Phase28
- **Notes:**
  - n9 RJ negative −.000315681993 w2 / −.020822570100 shear; Rfull negative min−.077177144824 w2/−.047144442521 shear
  - At all negative points R2/Rphi positive; H−L.882103906111 positive; nonordering observed
  - No R2/Rphi≤0; no Θ; relaxation-only failures

### P28-N9-THEORY — Why hitting 3D K yields exact P9 u1 minimizer; which bounds fail; relation to Θ.

- **Pod/source:** Pod E w1/w3, Pod S w3/w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID THEORY/IDENTITIES: N9 K⊥ CRYSTALS ARE GENUINE P9 EXACT MINIMIZERS; R_J/RFULL RELAXATION POSITIVITY FAILS; R2/RPHI POSITIVE TESTED/OPEN; NO Θ BOUND  |  **Auditor:** c7-v-w5
- **Claim:** Why hitting 3D K yields exact P9 u1 minimizer; which bounds fail; relation to Θ.
- **Laws checked:**
  - theory
  - meaning
- **Exact checks / receipts:**
  - hitting K⊂A9 ⇒ p uniform K⊥ Fourier support K⊂A9 and P9 membership W^{⊗9}p=θ^-9 1; exact minimizer
  - n9 actual H−L=6ln7−9lnθ=.882103906111 positive; all tested R2/Rphi positive
  - negative only R_J/Rfull relaxations; no counterexample to R2/Rphi/Θ; no uniform proof
- **Proof gaps:**
  - no uniform R2/Rphi positivity proof; no classification of all hitting K; no Θ; float64 numeric scans
- **Prior-art note:**
  - Fourier/KKT/hitting subspace standard; internal Phase28
- **Notes:**
  - hitting K⊂A9 ⇒ p uniform K⊥ Fourier support K⊂A9 and P9 membership W^{⊗9}p=θ^-9 1; exact minimizer
  - n9 actual H−L=6ln7−9lnθ=.882103906111 positive; all tested R2/Rphi positive
  - negative only R_J/Rfull relaxations; no counterexample to R2/Rphi/Θ; no uniform proof

### P28-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, bounds, B1/B2, c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, bounds, B1/B2, c_H.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21; alphaC7²=10,alphaC7³=33; theta open
  - R2/Rphi positive tested; RJ/Rfull fail only relaxations; c_H stands; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no uniform R2/Rphi proof; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21; alphaC7²=10,alphaC7³=33; theta open
  - R2/Rphi positive tested; RJ/Rfull fail only relaxations; c_H stands; no Pod T

### P28-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; Pod S w5 early passfalse; w1 order hitting_bad suspicious; w4 shear bestR2 positive+.00629076, minRphi+.42968279 positive; no R2/Rphi≤0
  - n9 R_J/Rfull negative only relaxations; no uniform proof/counterexample to R2/Rphi; no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; Pod S w5 early passfalse; w1 order hitting_bad suspicious; w4 shear bestR2 positive+.00629076, minRphi+.42968279 positive; no R2/Rphi≤0
  - n9 R_J/Rfull negative only relaxations; no uniform proof/counterexample to R2/Rphi; no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_n9_split_verify/README.md`, `pod_s_spectral/w1_n9_split_verify/outputs/summary.json`, `pod_s_spectral/w1_n9_split_verify/submission.md`, `pod_s_spectral/w2_n9_extensions/README.md`, `pod_s_spectral/w2_n9_extensions/outputs/02_summary.json`, `pod_s_spectral/w2_n9_extensions/submission.md`, `pod_s_spectral/w3_n9_structure/README.md`, `pod_s_spectral/w3_n9_structure/submission.md`, `pod_s_spectral/w4_n9_search_opt/README.md`, `pod_s_spectral/w4_n9_search_opt/submission.md`, `pod_s_spectral/w5_phase28_audit/README.md`, `pod_s_spectral/w5_phase28_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (20 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE28_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase27.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase27.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase28_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

