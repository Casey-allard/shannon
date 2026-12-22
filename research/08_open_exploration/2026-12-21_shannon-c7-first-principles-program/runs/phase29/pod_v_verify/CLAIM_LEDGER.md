# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-22T00:19:45+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **29**. Canonical verdict classes: `CONDITIONAL`=2, `OPEN`=4, `OVERCLAIM`=1, `PRIOR_ART`=2, `VALID_FRAGMENT`=20.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P29-CAL-01 — Phase-29 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase29 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase29/pod_v_verify/lead/outputs/pod_v_harness_p29.json
  - runs/phase29/pod_v_verify/lead/outputs/check_pod_l_constants_p29.json
  - runs/phase29/pod_v_verify/lead/outputs/check_msquad47_p29.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P29-STATE — Phase-29 starting state: NO complete proof; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; Phase28 n9 3D hitting-plane geometry/exact P9 verified: K≤F7^9 dim3 size343 all342 nonzero hit{3,4}; K∩D9={0},K⊂A9; p uniform K⊥ size117649=7^6 exact P9 u1 Gibbs/KKT face W^⊗9p=θ^-9 1; D sizes27–43,Z/117649=θ^-9; H−L=6ln7−9lnθ=.882103906111 positive. NO R2≤0/Rphi≤0 found in n9 5064 Pod E w2 scan+3125 shear+local etc. Combined n9 minima R2+.006290758767102833 (Pod S w4 shear bestR2, verified w1 Decimal80/w4/w5/Pod S w5) at K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] D39,Z/117649=θ^-9,Ea2.801243955546,target1.649547815037,EC[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1],Cfull.191527553174,Rfull+.003175784869,RJ−.020822570100 negative,R2+.006290758767,Rphi+.516431574789; bestRphi+.429682791149 at K rows[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],D41,Ea2.901287858254,target1.708459928276,Cfull.189889019427542,Rfull−.047144442521,RJ.202629573138,R2.261451487651,Rphi+.429682791149. Pod E w2 5064 scan R2≤0 0,Rphi≤0 0,RJ≤0 5 min−.000315681993 greedy_3113,Rfull≤0 3604 min−.077177144824 greedy_1; minR2+.01686774718 greedy_3113,Rphi+.519132699345,Rfull+.003175784869; greedy_430 R2.187077158211,Rphi.432682737283. Pod E root minima .0168677/.4326827 superseded by Pod S w4 lower positive values; root conclusion no R2/Rphi negative remains. Direct sums positive tensor-additive: K6lead⊕L3 R2.271504684115,Rphi.481310713513; K*⊕L3 R2.111998319064,Rphi.480685241426; three lines R2.243753633266,Rphi.457471988861. D-trie translation invariance verified w1/w5/Pod E/Pod S≤1e−12. R_J/Rfull positivity dead n6/n9 only relaxations killed; R2/Rphi positive all tested only empirical/open; H−L+.882103906111 positive; no H−L/TRMI/Theta counterexample; no all-n R2/Rphi≥cn proof. Phase27 lead n6 K exact P6 Rfull−.065347000818<0,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L+.588069270741 positive (brief4.47989 typo=6ln(1+2u)); K* exact P6 R_J−.0203981199596943<0,R2+.0307471079749511,Rphi+.328194578472768 positive,H−L+.588069270741 positive. Phase26 universal arbitrary-p superadditivity REFUTED reliable E w3 examples; arbitrary nonface negative R_J valid saved H−L positive; w2 phase26 numbers invalid missing r_x; Pod S lead/w1 witnesses suspect/artifacts; equality partial crystals excluded P_n; iteration only nonnegativity not linear. Phase25 P2 higher degree NO cert; level1 corrected SOS CLARABEL/SCS numeric infeasible no Gram/PSD/dual/Farkas; module2 SCS killed120s no result/Gram/Farkas cert false; d5 LP no output; orbits d5 7639/raw2,869,685,d6est67224/raw25,827,165,cum cols8532/75756 ranks unknown; Hessian negative sampled evidence only; no Q<0 counterexample. Phase24 corrected SOS target bug; B1 positive wider P2 min.1703205175864 no B1≤0; p2 min sampled B2/RJ; Phase23 exact p2/Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/Rphi valid upper bounds but positivity Rfull/RJ false n6/n9; cH stands corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase28 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. Phase29 focus: audit Phase29 n12 hitting construction, P12 membership, R2/Rphi values, any counterexample; refresh ledger.

- **Pod/source:** carried Phase-28 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-29 TARGETS)  |  **Auditor:** lead
- **Claim:** Carried Phase-28 state: NO complete proof; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. n9 3D hitting K exact P9 verified W^⊗9p=θ^-9 1; D-trie/direct sums positive; NO R2≤0/Rphi≤0 found in n9 5064 scan+shears/local. Combined n9 minima R2+.006290758767102833 (Pod S w4 bestR2, independently verified w1/w4/w5/Pod S w5), R_phi+.429682791149131; both positive. At bestR2 K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],D39,Ea2.801243955546,target1.649547815037,EC[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1],Cfull.191527553174,Rfull+.003175784869,RJ−.020822570100 NEGATIVE,R2+.006290758767,Rphi+.516431574789,H−L+.882103906111 positive. bestRphi+.429682791149 at K rows[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],D41,Rfull−.047144442521,RJ.202629573138,R2.261451487651. Pod E w2 5064 planes R2≤0 0,Rphi≤0 0,RJ≤0 5 min−.000315681993 greedy_3113,Rfull≤0 3604 min−.077177144824 greedy_1; minR2+.01686774718 greedy_3113,Rphi+.519132699345,Rfull+.003175784869; minRphi+.432682737283 greedy_430; Pod E root minima superseded by Pod S w4 lower positive values. Direct sums positive tensor-additive K6lead⊕L3 R2.271504684115,Rphi.481310713513; K*⊕L3 R2.111998319064,Rphi.480685241426; three lines R2.243753633266,Rphi.457471988861. R_J/Rfull positivity dead n6/n9 only relaxations; R2/Rphi positive tested only empirical/open; H−L+.882103906111 positive; no H−L/TRMI/Theta counterexample; no all-n proof. Phase27 n6 K Rfull−.065347000818<0,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L+.588069270741 positive; K* R_J−.0203981199596943<0,R2+.0307471079749511,Rphi+.328194578472768 positive,H−L+.588069270741 positive. Phase26 superadditivity refuted reliable E w3; arbitrary nonface negative RJ valid saved H−L positive; w2 phase26 numbers invalid missing r_x; Pod S witnesses suspect; equality partial crystals excluded P_n; iteration nonnegativity only. Phase25 P2 higher degree NO cert; level1 numeric infeasible no Gram/dual; module2 timeout no result; d5 LP no output; d5 orbits7639/raw2,869,685,d6est67224/raw25,827,165,cum cols8532/75756 ranks unknown; Hessian evidence only; no Q<0. Phase24 corrected SOS bug; B1 min.1703205175864 no B1≤0; p2 min sampled B2/RJ; Phase23 exact p2/Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/Rphi valid upper bounds but positivity Rfull/RJ false n6/n9; cH corrected mixture Rfull.403201620267,per-n.067200270>cH old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open; α(Q_H²)=21; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. Phase29 targets: audit n12 hitting construction/exact P12 membership/R2,Rphi values/any counterexample; refresh ledger; report any complete proof.
- **Evidence files:**
  - runs/phase28/pod_v_verify/PHASE28_VERIFICATION.md
  - PHASE28_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase28 open obligations carried; Phase29 n12 hitting construction/P12 membership/R2,Rphi values untested

### P29-RESULT-N12GEOM — Phase29 n12 4D hitting-plane geometry verified: K≤F7^12 dim4 size2401 all2400 nonzero hit{3,4}; K∩D12={0},K⊂A12; p uniform K⊥ |K⊥|=7^{12−4}=7^8=5,764,801 exact P12 u1 Gibbs/KKT face point W^⊗12p=θ^-12 1; D=K⊥∩{0,±1}^12 sizes99–171,Z/5764801=θ^-12; H−L=8ln7−12lnθ=1.1761385414818104>0. D-trie verified w1/w5/Pod E/Pod S≤1e−12; direct sums positive tensor-additive: K6⊕K6 R2.380506946052,Rphi.657640101119,RJ.211297533798,Rfull−.130694001636,D169; K*⊕K* R2.061494215950,Rphi.656389156946,RJ−.040796239919,Rfull+.096342222157,D121; K6⊕K* R2.221000581001,Rphi.657014629032,RJ.085250646940,Rfull−.017175889740,D143; n9shear⊕L3 R2.087541969856,Rphi.668922237954,RJ.060428641,Rfull+.084426996,D117. R_J/Rfull can be negative n12; R2/Rphi positive tested only; no all-n proof.

- **Pod/source:** E/S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT (N12 4D HITTING K⇒EXACT P12 U1 GIBBS/KKT FACE W^⊗12P=Θ^-12 1; D-TRIE/DIRECT SUMS POSITIVE R2/RPHI; RJ/RFULL NEGATIVE AT GENUINE N12 ONLY RELAXATIONS; H−L+1.176138541482; NO ALL-N PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase29 n12 4D hitting-plane geometry/DP/direct-sum audit (w1 final,w2,w3,w4,w5; Pod E root,Pd S root/w1/w2/w3/w4): K≤F7^12 dim4 size2401; hitting{3,4}=all2400 nonzero codewords have some coordinate in{3,4}; K∩{0,±1,±2}^12={0},K⊂A12. p=uniform on K⊥,|K⊥|=7^{12−4}=7^8=5,764,801; Fourier support K⊂A12 ⇒ W^⊗12 p=θ^{-12}1 all states, energy θ^{-12}; exact P12 u1 Gibbs/KKT-equality face point. D=K⊥∩{0,±1}^12 sizes99–171; weights W_d=u1^{wt(d)},Z=ΣW_d; Z/5764801=θ^{-12}; row K_x(x+d)=W_d/Z independent x; D-trie DP over d weights W_d/Z computes collision sequence/EC/E[−ln C],Eφ,target=E[a]ln1/u; verified independently w1/w5/Pod E/Pod S≤1e−12. H=8ln7=15.566432131860,target L=12lnθ=14.390293590379; actual H−L=8ln7−12lnθ=1.1761385414818104 POSITIVE (=4×.29403463537). Valid hierarchy R_J≤R2≤R_phi≤H−L,R_full≤H−L; Rfull not ordered R2/RJ. Direct sums positive tensor-additive own/w1/w5 verified: K6⊕K6 D169,Ea4.024574377979,target2.369921355298,Cfull.106540790938,Rfull−.130694001636,RJ.211297533798,R2.380506946052,Rphi.657640101119 positive R2/Rphi; K*⊕K* D121,Ea3.540783115212,target2.085034771661,Cfull.112885980272,Rfull+.096342222157,RJ−.040796239919,R2.061494215950,Rphi.656389156946 positive R2/Rphi; K6⊕K* D143,Ea3.782678746595,target2.227478063479,Cfull.109667504868,Rfull−.017175889740,RJ.085250646940,R2.221000581001,Rphi.657014629032 positive; n9shear⊕L3 D117,Ea3.565491918657,target2.099584862043,Cfull.112588932558,Rfull+.084426995957,RJ.060428640989,R2.087541969856,Rphi.668922237743 positive; K*+line+line D99,R2.193249530152,Rphi.633175904380,RJ.142104302218,Rfull+.210673533256. Tensor additivity .190253473026×2=.380506946052; .030747107975×2=.061494215950; etc. n12 R_J negative at K*⊕K* (−.040796239919) and Rfull negative at K6⊕K6 (−.130694001636),K6⊕K* (−.017175889740); only those relaxations fail; R2/Rphi positive all tested; H−L positive; no H−L/TRMI/Theta counterexample; no all-n proof.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_v_verify/c7-v-w1/submission.json
  - runs/phase29/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - K2401 all2400 nonzero hit;|K⊥|5764801,D99–171,Z/5764801=θ^-12; direct sums R2 .380506946052/.061494215950/.221000581001/.087541969856,Rphi .657640101119/.656389156946/.657014629032/.668922237954 positive; RJ−.040796239919 at K*⊕K*; Rfull−.130694001636 K6⊕K6; H−L+1.1761385414818104; no proof

### P29-RESULT-SEARCH — Phase29 n12 searches: NO R2≤0 or R_phi≤0 found. Combined tested minima R2=+.04391086445084013 (w1 own order search permuted K*⊕K*, independently Decimal80/hitting verified), R_phi=+.5738991436263481 (Pod S w4 best searched, independently verified w1). Pod E w2 712 planes R2≤0 0,Rphi≤0 0,minR2+.061494215950 at K*⊕K*,minRphi+.616071422755 greedy_334,RJ≤0 1 min−.040796239919,Rfull≤0 695 min−.274558079785; Pod E w4 shear693 minR2+.05270254020037 verified w1,minRphi+.617144435353; w3 12 random twists minR2.38363356,Rphi.83409822; w4 independent14 random positive. n12 minima > n9 .006290758767/.429682791149; no crossing. R_J/Rfull negative n12 only relaxations; R2/Rphi positive all tested only empirical/open; no counterexample to H−L/TRMI/Theta; nonexhaustive/no all-n proof.

- **Pod/source:** E/S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SEARCH + COMBINED POSITIVE MINIMA: NO R2≤0/R_PHI≤0 FOUND; COMBINED TESTED N12 MINIMA R2+.04391086445084013 (W1 OWN ORDER SEARCH PERMUTED K*⊕K*, INDEPENDENTLY VERIFIED DECIMAL80/HITTING), R_PHI+.5738991436263481 (POD S W4 BEST, INDEPENDENTLY VERIFIED W1); POD E W2 712 R2≤0 0,RPHI≤0 0,MINR2+.061494215950 K*⊕K*,MINRPHI+.616071422755 GREEDY_334,RJ≤0 1 MIN−.040796239919,RFULL≤0 695 MIN−.274558079785; W4 SHEAR MINR2+.05270254020037 VERIFIED W1,MINRPHI+.617144435353; W3 TWISTS POSITIVE. N12 MINIMA WORSE THAN N9 .006290758767/.429682791149; NO CROSSING. RJ/RFULL NEGATIVE N12 ONLY RELAXATIONS; R2/RPHI OPEN/NO ALL-N PROOF; NO H−L/THETA COUNTEREXAMPLE; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase29 n12 search/R2/R_phi audit (w1 final,w2,w3,w4,w5; Pod E root,Pd S w1/w2/w3/w4): NO R2≤0 or R_phi≤0 found among tested n12 4D hitting crystals. Pod E w2 current expanded 712 planes (4 direct n6 sums+8 Pod S n9shear⊕n3-line+700 greedy covers; Hcube103–171): any_R2_le_0=false, any_Rphi_le_0=false. R2≤0 0/712; Rphi≤0 0/712; R_J≤0 1/712,min−.040796239919 at K*⊕K*; Rfull≤0 695/712,min−.274558079785 at greedy_66. Min R2 +.061494215949902 at direct K*⊕K* (D121,Ea3.540783115212,target2.085034771661,Rfull+.096342222157,RJ−.040796239919,Rphi+.656389156946,R2+.061494215950). Min Rphi +.616071422755 at greedy_334 columns[(2,6,2,3),(3,2,3,1),(1,3,1,5),(2,0,6,2),(1,5,2,3),(3,5,1,5),(2,5,1,0),(4,2,5,1),(1,0,1,6),(5,6,6,5),(4,5,5,6),(2,2,6,1)],Hcube123,Ea3.540783115212,target2.085034771661,Cfull.114456592833,Rfull+.082524858096,RJ+.218101080934,R2+.278943577140,Rphi+.616071422755 positive. greedy_66 Hcube171,Ea4.277573002496,target2.518902784585,Cfull.105996976931,Rfull−.274558079785,RJ+.482522570871,R2+.657937525551,Rphi+.982157959791. Pod E w4 initial14 random n12 planes R2.297243–.737303,Rphi.735546–1.042556 positive,Rfull negative13/14 min−.257763332. w4 shear693 evaluated/798 hits: min R2 +.0527025402003707 at K*+K*_shear312 basis[[4,2,1,4,3,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,4,2,1,4,3,0],[0,0,0,0,0,0,4,3,1,3,0,2]] D121,Ea3.540783115212,target2.085034771661,Cfull.112885980272,Rfull+.096342222157,RJ−.031967035303,R2+.052702540200,Rphi+.655616628668; min Rphi +.617144435353 at K6+line+line_shear123 basis[[1,1,2,4,6,1,0,0,0,0,0,0],[5,3,2,1,5,0,0,0,0,0,0],[0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]] D99,Ea3.298887483828,target1.942591479842,Cfull.116104455676,Rfull+.210673533256,R2.333537474830,Rphi+.617144435353; negative lists empty. w1 final independently reproduced both w4 shear minima and all geometry, Decimal80. **w1 own order search gives best n12 R2=+.04391086445084013 (float .0439108644508406) on permuted kstar_plus_kstar order [6,9,7,0,8,3,4,5,2,11,10,1]; K rows[(0,0,0,0,0,1,1,0,3,0,0,2),(0,0,0,1,0,2,0,2,0,0,0,5),(0,1,2,0,3,0,0,0,0,0,1,0),(1,2,5,0,3,0,0,0,0,2,0,0)]; K2401 all2400 nonzero hit,K∩D12={0},D121,m=θ^-12; Ea3.54078311521175662,target2.08503477166055286,Cfull.112885980272146854,Rfull+.09634222215709331,RJ+.00535476391236485,R2+.04391086445084013,Rphi+.654844100390 positive.** w1 other order minima positive R2/Rphi; K*⊕K* base RJmin−.04079624,R2min.0439109,Rphimin.6395852. Pod S w4 5559 evaluations negative_count0 for R2/Rphi; best searched R2+.087541969856; **best searched Rphi +.5738991436263481** at K rows[(6,4,0,3,0,0,1,4,4,2,0,6),(6,6,4,0,0,0,2,4,1,2,0,3),(0,0,3,1,0,0,0,0,0,0,0,2),(2,2,4,2,1,2,1,2,4,0,3,6)]; w1 independently verified K2401 hitting,K∩D12={0},D141,Ea3.81228143159630,target2.24490997770667,Cfull.111068502501680,Rfull−.0473018493392723,RJ.272202479483955,R2.348599872351043,Rphi+.573899143626348 positive. Pod S w2 8725 sampled shears of588245 possible all hitting: minima R2+.087541969856,Rphi+.582173454092 positive. w3 random twists1500 hits,12 evaluated minR2.383633561738,minRphi.834098222187 positive, sample Rfull−.339341561565 more negative. Combined tested n12 minima **R2+.04391086445084013, R_phi+.5738991436263481**, both positive. Both remain WORSE than n9 shear min R2+.006290758767 and n9 Rphi min+.429682791149; no crossing observed; n9 shear remains global tested R2 minimum across n6/n9/n12. R_J negative n12 at K*⊕K*−.04079624, w4 shear−.0319670353; Rfull negative n12 e.g. K6⊕K6−.130694001636,K6⊕K*−.017175889740,K*+line+line_shear−.047144? authoritative w4 random min−.33934156 w3 twist,w2 min−.274558079785; only those relaxations fail; R2/Rphi positive all tested; H−L+1.1761385414818 positive; no H−L/TRMI/Theta counterexample; no R2/Rphi uniform proof; searches nonexhaustive no classification; no complete proof; corridor unchanged.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_s_spectral/PHASE29_RESULTS.md
  - runs/phase29/pod_v_verify/c7-v-w1/submission.json
  - runs/phase29/pod_v_verify/c7-v-w4/submission.json
  - runs/phase29/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - Pod E w2 712 planes R2≤0 0,Rphi≤0 0,minR2+.06149421595 K*⊕K*,minRphi+.616071422755 greedy334,RJ≤0 1 min−.040796239919,Rfull≤0 695 min−.274558079785; w4 shear minR2+.05270254020037,minRphi+.617144435353 verified w1; w1 order minR2+.04391086445084013,Rphi+.65484410039 verified Decimal80; Pod S w4 minRphi+.5738991436263481 verified w1; direct sums; all R2/Rphi positive; n12>n9 minima; no proof
- **Proof gaps:**
  - No R2/R_phi≤0 counterexample found; R2/R_phi positivity only empirical finite nonexhaustive searches; no uniform all-n R2/R_phi≥cn proof/amortized potential; R_J/R_full negative n12 allowed relaxations; H−L positive1.1761385414818; no H−L/TRMI/Theta counterexample; n12 does not beat n9 tested minima; no classification/exact cert; no Theta(C7) bound

### P29-W1-REPRO — w1 phase29 final144 files manifest9138379b…140 files: independent n12 geometry/P12/D-trie/Decimal80; verified Pod E w2 712 planes no R2/Rphi≤0 minR2+.061494215950,minRphi+.616071422755,RJ−.040796239919,Rfull min−.274558079785; w4 shear minR2+.05270254020037 verified; w1 order search best n12 R2+.04391086445084013; Pod S w4 best Rphi+.5738991436263481 verified; n12 minima>n9; no proof

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT N12 GEOMETRY/P12/D-TRIE/DECIMAL80; NO R2/RPHI≤0; COMBINED N12 MINIMA R2+.04391086445084013,RPHI+.5738991436263481 POSITIVE; POD E W2 712 MINR2+.061494215950,MINRPHI+.616071422755,RJ−.040796239919,RFULL−.274558079785; W4 SHEAR MINR2+.05270254020037 VERIFIED; N12>N9 MINIMA; NO H−L/THETA COUNTEREXAMPLE; NO PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase29 final:144 files; ALL_PHASE29_SELFTESTS_PASSED, PHASE29_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 9138379b641447b3c7aad6e757946dc4c7d1f53db064a4cf40ac7e681a87abef (140 files;mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. NO n12 R2≤0/R_phi≤0 counterexample found; no all-n proof. Own scripts/audit_n12_hitting_phase29.py→outputs/n12_hitting_phase29_audit.json; independent D-trie receipts n12_own_E_audit.json,n12_own_best_audit.json; Decimal80 n12_bestR2_decimal80.json. Every independently evaluated n12 plane (E w2 min R2/Rfull;E w4 initial min R2/Rphi+shear minima;Pod S w4 bestRphi;Pod S w1 bestR2 perm;n9shear+line): K dim4 size2401,all2400 nonzero hit{3,4},K∩D12={0},K⊥ size7^8=5,764,801,D=K⊥∩{−1,0,1}^12 size99–171,Z/5,764,801=θ^-12,H−L=8ln7−12lnθ=+1.1761385414818104. D-trie weights u1^wt/Z,target=Ea ln1/u,R2=ΣE[−lnC_i]−target,Rphi=ΣEφ(C_i)−target,RJ=Σ−lnEC_i−target,Rfull=−lnCfull−target; own matches E w2/E w4/Pod S w1/w2/w4/E w5 and Decimal80. E w2 current expanded712 rows: R2≤0 0,Rphi≤0 0; min R2+.0614942159499021 K*⊕K* D121,Ea3.540783115211757,target2.085034771660553,Cfull.1128859802721468,Rfull+.096342222157094,RJ−.040796239919394,R2+.061494215949902,Rphi+.656389156945537; min Rphi+.616071422755 greedy_334 Hcube123,R2.278943577140,RJ.218101080934; R_J negative1/132? expanded actual1/712 min−.040796239919394; Rfull negative695? earlier125/132 snapshot; expanded min−.2745580797852063 greedy_66 D171,Ea4.277573002496,target2.518902784585,Cfull.105996976931,RJ.482522570871,R2.657937525551,Rphi.982157959791. w2 snapshot132 claims superseded by expanded712; receipt600 verifies saved minima. E w4 initial+shear: initial min R2+.061494215950,minRphi+.633175904380 at K*+line+line; shear693 eval/798 hits min R2+.0527025402003707 at K*+K*_shear312 D121,Ea3.54078311521176,target2.08503477166055,Cfull.112885980272147,Rfull+.096342222157094,RJ−.0319670353031,R2+.05270254020037,Rphi+.655616628668; min Rphi+.617144435353290 at K6+line+line_shear123 D99,Ea3.29888748382828,target1.94259147984171,Cfull.11610445567618,Rfull+.210673533256,RJ.274501118043,R2.333537474830,Rphi+.617144435353; negative lists empty; own reproduces geometry. Pod S w2 8725 sampled shears of588245 possible all hitting: minima R2+.087541969856,Rphi+.582173454092 positive. Pod S w4 5559 evals no negatives,best searched R2+.087541969856,best Rphi+.5738991436263481 at K rows(6,4,0,3,0,0,1,4,4,2,0,6),(6,6,4,0,0,0,2,4,1,2,0,3),(0,0,3,1,0,0,0,0,0,0,0,2),(2,2,4,2,1,2,1,2,4,0,3,6); own verified K2401 hitting,K∩D12={0},D141,Ea3.81228143159630,target2.24490997770667,Cfull.111068502501680,Rfull−.0473018493392723,RJ.272202479483955,R2.348599872351043,Rphi+.573899143626348. w1 own order search gives best n12 R2+.04391086445084013 (Decimal80;float.0439108644508406) on permuted kstar_plus_kstar order[6,9,7,0,8,3,4,5,2,11,10,1]; K rows(0,0,0,0,0,1,1,0,3,0,0,2),(0,0,0,1,0,2,0,2,0,0,0,5),(0,1,2,0,3,0,0,0,0,0,1,0),(1,2,5,0,3,0,0,0,0,2,0,0); own verified K2401 hitting,D121,m=θ^-12; Ea3.54078311521175662,target2.08503477166055286,Cfull.112885980272146854,Rfull+.09634222215709331,RJ+.00535476391236485,R2+.04391086445084013,Rphi+.654844100390. Still positive, does not beat n9 R2 min.006290758767. Other order minima positive R2/Rphi; kstar+kstar base RJmin−.04079624 negative,R2min.0439109,Rphimin.6395852; lead⊕lead RJmin.0442636/R2min.1194501; kstar+lead RJmin.00173366/R2min.0816805; n9rphibest+L3 Rphimin.58217345; n9r2best+L3 R2min.087542; four lines.32500484. Direct sums positive R2/Rphi; Rfull negative lead⊕lead−.130694,lead⊕K*−.0171759,positive K*⊕K*. E w3 random twists1500 hits,12 evaluated no negatives,min R2.383633561738,min Rphi.834098222187,sample Rfull−.339341561565 more negative. Conclusion all tested n12 R2/Rphi positive; no R2≤0/Rphi≤0; best n12 R2+.04391086445084/Rphi+.573899143626; minima worse than n9 .006290758767/.429682791149; R_J/Rfull negativity real n12 (RJ min−.04079624 or shear−.0319670;Rfull min−.33934156 twist/−.27455808 E w2), allowed relaxations; R2≤Rphi≤H−L valid,H−L+.1.1761385414818; no all-n positivity proof/exhaustive n12 class; no Theta bound. Pod S w5 early pass false stale before w2/w4; direct sums own verified. w2 final considered w4 partial .0527025 unverified/unsaved; w1 final verified candidate and shear693 final outputs saved; w1 order .0439108645 authoritative combined min. Carried n9 R2+.006290758767/Rphi+.429682791149,n6 K*/K results,Phase26 superadditivity false; Phase25 P2 higher degree no cert; B1 etc; m4 product225 best/α[225,299] open;α(Q_H²)=21;α(C7^4)=108 never upper authority108–112 Lean114. Receipts n12_hitting_phase29_audit.json,n12_own_E_audit.json,n12_own_best_audit.json,n12_bestR2_decimal80.json,phase29_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase29/pod_v_verify/c7-v-w1/submission.json
  - runs/phase29/pod_v_verify/c7-v-w1/README.md
  - runs/phase29/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash9138379b...140 files; n12 K2401 hitting,D99–171,H−L+1.1761385414818104; E w2 712 R2≤0 0,Rphi≤0 0,minR2+.061494215950,minRphi+.616071422755; w4 shear minR2+.05270254020037,minRphi+.617144435353; w1 order minR2+.04391086445084013,RJ+.005354763912,Rphi+.65484410039; Pod S w4 minRphi+.5738991436263481 verified; all R2/Rphi positive; no proof

### P29-CORR-REGISTER — Phase-29 corrections register

- **Pod/source:** V (phase29 corrections register)  |  **Verdict class:** **OPEN**  |  **Raw verdict:** CORRECTED/OPEN (N12 4D HITTING K EXACT P12 VERIFIED; D-TRIE/DIRECT SUMS POSITIVE R2/RPHI; NO R2≤0/RPHI≤0 FOUND; COMBINED N12 MINIMA R2+.04391086445084013,RPHI+.5738991436263481 POSITIVE, BOTH WORSE THAN N9 .006290758767/.429682791149—NO CROSSING; POD E W2 712 MINR2+.061494215950,MINRPHI+.616071422755,RJ≤0 1 MIN−.040796239919,RFULL≤0 695 MIN−.274558079785; W4 SHEAR MINR2+.05270254020037 VERIFIED W1; RJ/RFULL NEGATIVITY N12 ONLY RELAXATIONS; H−L+1.176138541482 POSITIVE; R2/RPHI POSITIVITY OPEN NO PROOF/CERT; NO H−L/THETA COUNTEREXAMPLE; NO COMPLETE PROOF) ; NO Θ(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-29 corrections: (a) n12 4D hitting K≤F7^12 verified: K size2401 all2400 nonzero hit{3,4},K∩D12={0},K⊂A12; |K⊥|=7^8=5,764,801; W^⊗12p=θ^-12 1; D sizes99–171,Z/5764801=θ^-12; H−L=8ln7−12lnθ=1.1761385414818104 POSITIVE. D-trie/direct sums verified; direct sums: K6⊕K6 R2.380506946052,Rphi.657640101119,RJ.211297533798,Rfull−.130694001636,D169; K*⊕K* R2.061494215950,Rphi.656389156946,RJ−.040796239919,Rfull+.096342222157,D121; K6⊕K* R2.221000581001,Rphi.657014629032,RJ.085250646940,Rfull−.017175889740,D143; n9shear⊕L3 R2.087541969856,Rphi.668922237954,D117; K*+line+line R2.193249530152,Rphi.633175904380,D99. R_J/Rfull negative n12 allowed relaxations only; R2/Rphi positive tested only. (b) NO R2≤0/Rphi≤0 among n12 tested. Pod E w2 CURRENT expanded712 planes: R2≤0 0/712,Rphi≤0 0/712,RJ≤0 1/712 min−.040796239919239 at K*⊕K*; Rfull≤0 695/712,min−.274558079785 at greedy_66. min R2+.061494215949902 K*⊕K* (D121,Ea3.540783115212,target2.085034771661,Rfull+.096342222157,RJ−.040796239919,Rphi+.656389156946); min Rphi+.616071422755 greedy_334 columns[(2,6,2,3),(3,2,3,1),(1,3,1,5),(2,0,6,2),(1,5,2,3),(3,5,1,5),(2,5,1,0),(4,2,5,1),(1,0,1,6),(5,6,6,5),(4,5,5,6),(2,2,6,1)] Hcube123,Ea3.540783115212,Cfull.114456592833,Rfull+.082524858096,RJ.218101080934,R2.278943577140. Pod E root title/line still says best Rphi .6331759/K*⊕K* also min Rphi stale—fix title to w2 minRphi .616071422755 greedy334; K*⊕K* is min R2 only. Early w2 132 snapshot superseded by expanded712. (c) Pod E w4 FINAL shear693 evaluated/798 hits: min R2+.05270254020037 at K*+K*_shear312 basis[(4,2,1,4,3,0,0,0,0,0,0,0),(4,3,1,1,0,2,0,0,0,0,0,0),(0,0,0,0,0,0,4,2,1,4,3,0),(0,0,0,0,0,0,4,3,1,3,0,2)] D121,Ea3.540783115212,target2.085034771661,Cfull.112885980272,Rfull+.096342222157,RJ−.031967035303,R2+.052702540200,Rphi+.655616628668; min Rphi+.617144435353 at K6+line+line_shear123; negative lists empty. w1 final independently verified both and confirms candidate saved; w2 earlier snapshot called .0527025 unsaved/unverified—superseded by w1 final and w4 final outputs. Root POD_REPORT/LEDGER/BLOCKER cite .0527025402 as partial/running—now final verified w4 shear693/798; PHASE29_RESULTS item2 best saved .061494 was stale; update. (d) Pod S w4 5559 evaluations negative_count0 for R2/Rphi; best searched R2+.087541969856; best searched Rphi +.5738991436263481 at K rows[(6,4,0,3,0,0,1,4,4,2,0,6),(6,6,4,0,0,0,2,4,1,2,0,3),(0,0,3,1,0,0,0,0,0,0,0,2),(2,2,4,2,1,2,1,2,4,0,3,6)]; independently verified w1: K2401 hitting,K∩D12={0},D141,Ea3.81228143159630,target2.24490997770667,Cfull.111068502501680,Rfull−.0473018493392723,RJ.272202479483955,R2.348599872351043,Rphi+.573899143626348. Pod S w2 8725 sampled shears of588245 possible all hitting minima R2+.087541969856,Rphi+.582173454092 positive; not global. w1 own order search gives best n12 R2+.04391086445084013 (Decimal80;float.0439108644508406) on permuted kstar_plus_kstar order[6,9,7,0,8,3,4,5,2,11,10,1]; K rows[(0,0,0,0,0,1,1,0,3,0,0,2),(0,0,0,1,0,2,0,2,0,0,0,5),(0,1,2,0,3,0,0,0,0,0,1,0),(1,2,5,0,3,0,0,0,0,2,0,0)] verified K2401 hitting,D121,m=θ^-12,Ea3.54078311521175662,target2.08503477166055286,Cfull.112885980272146854,Rfull+.09634222215709331,RJ+.00535476391236485,R2+.04391086445084013,Rphi+.654844100390. Still positive. Combined tested n12 minima R2+.04391086445084013,Rphi+.5738991436263481; both positive; both worse than n9 shear min R2+.006290758767 and n9 Rphi min+.429682791149; no crossing; n9 shear remains global tested R2 min across n6/n9/n12. (e) w3 random twists1500 hits12 evaluated min R2.383633561738,minRphi.834098222187 positive,sample Rfull−.339341561565 more negative; w4 14 random n12 planes positive R2.297243–.737303,Rphi.735546–1.042556,Rfull negative13/14 min−.257763332. R_J negative n12 at K*⊕K*−.040796239919,w4 shear−.031967035303; Rfull negative n12 many e.g. K6⊕K6−.130694001636,K6⊕K*−.017175889740,greedy_66−.274558079785,w3 twist−.339341561565. Only R_J/Rfull relaxations fail; R2/Rphi positive all tested; H−L+1.176138541482 positive; no H−L/TRMI/Theta counterexample; no R2/Rphi uniform proof/all-n linear gap; no classification/exact cert; float64/high precision only. (f) w5 PASS3/3 only direct sums/H−L/w2 initial132 snapshot; did not audit greedy334/expanded712/w3/w4; w2 receipt600 and w1 final independently verify saved minima including greedy334 and w4 shear; Pod S w5 early passfalse pending w2/w4 outputs stale; Pod S root now present PHASE29_RESULTS.md? (check: Pod S listing has PHASE29_RESULTS.md; root docs BLOCKER/LEDGER/POD_REPORT maybe absent). Pod E root complete PHASE29_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S PHASE29_RESULTS.md present; Phase29 dirs Pod E/S/V only,no A/L/T. Pod V all five submissions present/integrated: w1 144 files manifest9138379b641447b3c7aad6e757946dc4c7d1f53db064a4cf40ac7e681a87abef 140 files,w2 7,w3 5,w4 5,w5 6; no Pod V pycache; Pod S binary npys flagged not ours. (g) Carried Phase28 n9 results: R2 min+.006290758767,Rphi min+.429682791149 positive; Pod E w2 5064 R2≤0 0,Rphi≤0 0,RJ≤0 5,min−.000315681993,Rfull≤0 3604,min−.077177144824; n9 bestR2 RJ−.020822570100,R2+.006290758767,Rphi+.516431574789,H−L+.882103906111 positive. Phase27 n6 K Rfull−.065347000818<0,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L+.588069270741 positive; K* exact P6 R_J−.0203981199596943<0,R2+.0307471079749511,Rphi+.328194578472768 positive,H−L+.588069270741. Phase26 universal superadditivity refuted reliable E examples; arbitrary nonface negative RJ valid saved H−L positive; w2 phase26 missing r_x invalid; Pod S witnesses suspect. Phase25 P2 higher degree NO cert; level1 numeric infeasible no Gram/dual; module2 timeout no result; d5 LP no output; d5 orbits7639/raw2,869,685,d6est67224/raw25,827,165,cum cols8532/75756 ranks unknown; Hessian evidence only; no Q<0. Phase24 B1 min.1703205175864 no B1≤0; exact p2; cH corrected mixture Rfull.403201620267 per-n.067200270>cH old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase29 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Θ(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_s_spectral/PHASE29_RESULTS.md
  - runs/phase29/pod_v_verify/c7-v-w1/submission.json
  - runs/phase29/pod_v_verify/c7-v-w2/submission.json
  - runs/phase29/pod_v_verify/c7-v-w3/submission.json
  - runs/phase29/pod_v_verify/c7-v-w4/submission.json
  - runs/phase29/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - n12 K2401 hitting,W^⊗12p=θ^-12 1,D99–171,H−L+1.1761385414818104; Pod E w2 5064→712 planes R2≤0 0,Rphi≤0 0,minR2+.06149421595,minRphi+.616071422755,RJ≤0 1 min−.040796239919,Rfull≤0 695 min−.274558079785; w4 shear minR2+.05270254020037 verified; w1 order minR2+.04391086445084013; Pod S w4 minRphi+.5738991436263481 verified; all R2/Rphi positive; n12>n9 minima; no proof

### P29-W2-712-N12-SCAN-MIN-R2-RPHI — w2 n12 scan 712 hitting 4D subspaces K≤F7^12 (4 direct n6 sums+8 n9shear⊕n3-line+700 greedy covers; Hcube103–171): R2≤0 0,Rphi≤0 0; R_J≤0 1 (min −.040796239919 K*⊕K*); R_full≤0 695 (min −.274558079785 greedy_66); min R2 +.061494215949902 K*⊕K*; min Rphi +.616071422755 greedy_334; w4 14 random R2 .297243–.737303/Rphi .735546–1.042556 positive; w3 12 evaluated twists minR2 .383634/minRphi .834098; finite nonexhaustive; n12 best R2 .061494>n9 .00629076, bestRphi .616071>n9 .429683

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod E n12 4D hitting search. w2 expanded 712 distinct n12 hitting subspaces (4 direct n6 sums+8 n9shear⊕n3-line+700 greedy random column covers of F7^4\{0} by12 columns hitting{3,4}, rank4; Hcube103–171; sorted-column keys not signed-perm orbit quotient). **R2≤0:0; Rphi≤0:0; R_J≤0:1** (min −.040796239919 at direct K*⊕K*); **R_full≤0:695** (min −.274558079785 at greedy_66). **Min R2 +.061494215949902 at K*⊕K*** (D121,Ea3.5407831152,target2.0850347717,R_J−.0407962399,Rphi .6563891569,Rfull .0963422222). **Min Rphi +.616071422755 at greedy_334** (columns[(2,6,2,3),(3,2,3,1),(1,3,1,5),(2,0,6,2),(1,5,2,3),(3,5,1,5),(2,5,1,0),(4,2,5,1),(1,0,1,6),(5,6,6,5),(4,5,5,6),(2,2,6,1)],Hcube123,R2=.27894357714 positive). w4 independent 14 random n12 planes R2 random .297243–.737303,Rphi .735546–1.042556 positive,Rfull negative13/14 min−.257763332,negative_R2/Rphi empty; w4 direct sums K*+line+line R2 .193249530/Rphi .633175904; K6+line+line .352755895/.633801376; w3 random twists 1500 hits,12 evaluated min R2 .38363356/Rphi .83409822; w3 shears K6+K6 1500 all hitting,12 min .383634/.834098; K6+line+line160 min .324598/.734064; all positive. **n12 best saved R2 .061494>n9 shear .00629076; n12 best Rphi .616071>n9 .429683; no n12 beat n9 shear R2 min.** H−L n12=8ln7−12lnθ=1.176138541482>0. Scans finite/nonexhaustive; no R2/Rphi≤0; no uniform proof; no H−L counterexample; no Θ. w4 partial-shear running min .0527025402 unsaved unverified (separate note); not in saved w4 JSON.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json
  - runs/phase29/pod_e_entropy/members/c7-e-w4/outputs/hitting4d_n12.json
  - runs/phase29/pod_e_entropy/members/c7-e-w3/outputs/01_n12_hitting.json
- **Laws checked:**
  - Hitting 4D K≤F7^12⇒K⊂A12⇒uniform K⊥ P12 exact Wp=θ^-12 1 size7^8=5764801; D-trie computes R2/Rphi/RJ/Rfull
  - w2 712 rows: R2≤0 0,Rphi≤0 0,RJ≤0 1,Rfull≤0 695; minR2 .06149421595 K*⊕K*,minRphi .61607142276 greedy334; finite nonexhaustive
  - n12 best R2/Rphi above n9 minima; R_J/Rfull negative allowed; no R2/Rphi≤0; no proof/no Θ
- **Exact checks / receipts:**
  - my row count current w2 712: R2<=0 0,Rphi<=0 0,RJ<=0 1,Rfull<=0 695; summary minR2 .061494215949902,minRphi .616071422755 minRJ−.040796239919,minRfull−.274558079785
  - w2 greedy334 Hcube123 R2 .27894357714,Rphi .616071422755,RJ .2181010809,Rfull .082524858; K*⊕K* R2 .06149421595,Rphi .656389156946,RJ−.040796239919,Rfull .096342222
  - w4 random14 R2 .297243–.737303,Rphi .735546–1.042556; w3 12 twists min .383634/.834098; n12 best > n9 .00629076/.429683
- **Proof gaps:**
  - Finite nonexhaustive n12 search; R2/Rphi positive empirical only; R_J/Rfull can be negative; no R2/Rphi≤0/R2≤0 counterexample; no uniform proof/no Θ.
- **Prior-art note:**
  - Phase29 w2/w3/w4; MY receipt600
- **Notes:**
  - 712 n12 scan no R2/Rphi≤0; minR2 .061494,minRphi .616071; n9 still lower.

### P29-INDEPENDENT-DTRIE-VERIFIES-SAVED-MINIMA — My independent n12 D-trie receipt600 verifies saved minima: greedy_334 hit true,D123,Ea3.54078311521,target2.08503477166,R2=.27894357714,Rphi=.616071422755,RJ=.218101080934; K*⊕K* D121 R2=.0614942159499,Rphi=.656389156946,RJ=−.040796239919; K*+line+line D99 R2=.193249530152,Rphi=.633175904380,RJ=.1421043022; K6⊕K6 D169 R2=.380506946052,Rphi=.657640101119,RJ=.211297533799; n9shear⊕L3 D117 R2=.087541969856,Rphi=.668922237743,RJ=.060428640989; all hit true; H−L=8ln7−12lnθ=1.1761385414818; no R2/Rphi≤0

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** My own independent D-trie receipt outputs/600_n12_dtrie_check.txt (K={G a}, all 7^4−1=2400 hit test, D=K⊥∩{0,±1}^12 from3^12 filter by4 constraints, weights W_d=u^wt,Z,trie DP) verifies saved n12 minima: **greedy_334** columns as in root: hit true,D123,Z3.24183180346,Ea3.54078311521,target2.08503477166,EC [.501543076,.760678263,.721528158,.617637758,1,1,.587847183,1,1,1,1,1]; **R_J=.218101080934,R2=.278943577140,R_phi=.616071422755**,H−L1.17613854148. **K*⊕K***: hit true,D121,Ea3.54078311521,target2.08503477166,EC repeated K*; **R_J=−.040796239919,R2=.061494215950,R_phi=.656389156946**. **K*+line+line** w4: hit true,D99,Ea3.29888748383,target1.94259147984,EC K* + line collisions; R_J=.142104302218,R2=.193249530152,R_phi=.633175904380. **K6⊕K6**: hit true,D169,Ea4.02457437798,target2.36992135530; R_J=.211297533799,R2=.380506946052,R_phi=.657640101119. **n9shear⊕L3**: hit true,D117,Ea3.56549191866,target2.09958486204; R_J=.060428640989,R2=.087541969856,R_phi=.668922237743. All H−L=1.176138541482. Matches w1/w2/w4/w5 to ~1e−12. **No R2/Rphi≤0; R2 min saved .061494>0; Rphi min saved .616071>0.** R_J negative at K*⊕K*, Rfull negative at K6⊕K6 etc allowed; only R2/Rphi live. R_J/Rfull positivity already refuted P6/n9; no proof uniform; no H−L counterexample; no Θ.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json
  - runs/phase29/pod_e_entropy/members/c7-e-w4/outputs/hitting4d_n12.json
  - runs/phase29/pod_e_entropy/members/c7-e-w1/outputs/trie12.json
- **Laws checked:**
  - K dim4 hitting{3,4} all2400 nonzero; D short K⊥; D-trie exact E C,E−lnC,Eφ,Ea,target; H−L=8ln7−12lnθ
  - receipt600 greedy334 R2 .27894357714,Rphi .616071422755,RJ .21810108; K*+K* .06149421595/.656389156946/−.0407962399; K*+line+line .193249530/.633175904; K6+K6 .380506946/.657640101; n9shear+L3 .087541970/.668922238
  - All R2/Rphi positive; R_J/Rfull negative allowed; matches w1/w2/w4/w5; no proof/counterexample; no Θ
- **Exact checks / receipts:**
  - MY receipt600 greedy334 hit true,D123,Z3.241831803464918,Ea3.540783115211757,target2.085034771660553,RJ .218101080933806,R2 .278943577139933,Rphi .616071422755057,HminusL1.1761385414818104
  - MY receipt600 K*+K* R2 .061494215949902,Rphi .656389156946,RJ−.0407962399194; K*+line+line R2 .193249530152,Rphi .633175904380,RJ .142104302218; K6+K6 R2 .380506946052,Rphi .657640101119,RJ .211297533799; n9shear+L3 R2 .087541969856,Rphi .668922237743,RJ .060428640989
  - All hit true; no R2/Rphi≤0; matches w2/w4/w1/w5
- **Proof gaps:**
  - Saved minima/saved n12 values verified; finite tested planes only; R2/Rphi positive empirical; R_J/Rfull negative allowed; no uniform proof/no R2/Rphi≤0 counterexample; no Θ.
- **Prior-art note:**
  - Phase29 w1/w2/w4/w5; MY receipt600
- **Notes:**
  - Receipt600 verifies greedy334/K*+K*/K*+line+line/directs; no R2/Rphi≤0.

### P29-DIRECT-SUMS-THEORY-HL-N9-BASELINE — n12 direct sums verified additive w1/w5: K6⊕K6 R2 .380506946/Rphi .657640101/RJ .211297534/Rfull−.130694002; K*⊕K* .061494216/.656389157/−.040796240/.096342222; K6⊕K* .221000581/.657014629/.085250647/−.017175890; n9shear⊕L3 .087541970/.668922238/.060428641/.084426996; D169/121/143/117; H−L n12=8ln7−12lnθ=1.176138541482; w5 PASS3/3 (direct sums,H−L,w1/w2 snapshot); n9 shear baseline R2 .006290758767/Rphi .516431575/RJ−.020822570/Rfull .003175785; n9 Rphi min .429682791; PG(3,7) theory w3; n12 no beat n9; R_J/Rfull negative allowed; only R2/Rphi live; no proof/counterexample

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** n12 direct sums verified w1/w5: K6⊕K6 R2 .380506946052,Rphi .657640101119,R_J .211297533798,Rfull −.130694001638,D169; K*⊕K* R2 .061494215950,Rphi .656389156946,RJ−.040796239919,Rfull .096342222157,D121; K6⊕K* R2 .221000581001,Rphi .657014629032,R_J .08525064694,Rfull−.017175889739,D143; n9shear⊕L3 R2 .087541969856,Rphi .668922237954,R_J .060428641,Rfull .084426996,D117. All hitting rank4; H−L n12=8ln7−12lnθ=1.176138541482 positive; n9 .882103906111. w5 PTC report PASS3/3 (n12.direct_sums_D_trie; bound.HminusL_n12; audit.phase29_member_claims), docs present; independently verified direct sums and n9 shear baseline R2 .006290758767,Rphi .516431575,RJ−.020822570,Rfull .003175785; n9 Rphi min .429682791 (Phase28 Pod S; not re-evaluated w5 report but root baseline). w3 theory: 4D hitting K≤F7^12↔PG(3,7)400 points/2400 nonzero vectors; hitting iff coordinate values at each projective point cover all3 classes F7*/±; iff K∩{0,±1,±2}^12={0}; iff18 affine hyperplanes ℓ_i=±3 cover K\{0}. w3 random twists 1500 hits,12 evaluated minR2 .383634,minRphi .834098; shears mix columns lower values but no R2/Rphi≤0. n12 best saved R2 .061494>n9 .00629076; best Rphi .616071>n9 .429683; no n12 beat n9 shear R2 min. R_J/Rfull positivity already refuted P6/n9 (here negative at K*⊕K*/K6⊕K6 etc allowed); only R2/Rphi live; no R2/Rphi≤0; no uniform proof; no H−L/TRMI counterexample; no Θ.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/members/c7-e-w1/outputs/trie12.json
  - runs/phase29/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase29_report.txt
  - runs/phase29/pod_e_entropy/members/c7-e-w3/outputs/01_n12_hitting.json
- **Laws checked:**
  - Direct sum tensor additivity: R2/Rphi/RJ/Rfull additive; D Cartesian; D sizes169/121/143/117; H−L n12=8ln7−12lnθ
  - w5 independent direct sums match w1; n9 shear baseline verified; w3 PG(3,7) theory; shears/twists positive
  - n12 no beat n9; R_J/Rfull negative allowed; only R2/Rphi live; no proof/no counterexample/no Θ
- **Exact checks / receipts:**
  - w5 PASS3/3: K6⊕K6 R2 .380506946050/Rphi .657640101118;K*⊕K* .061494215950/.656389156945;K6⊕K* .221000581000/.657014629031;n9shear+L3 .087541969856/.66892223795; n9shear R2 .006290758767/Rphi .516431575/RJ−.020822570/Rfull .003175785; H−L1.1761385414818
  - w1 trie12 direct sums match; D169/121/143/117; my receipt600 independently matches K6+K6,K*+K*,K*+line+line,n9shear+L3
  - w3 PG(3,7)400/2400,1500 twists12 eval min .383634/.834098; w4 shears no negative; no n12 beat n9; no Θ
- **Proof gaps:**
  - Direct sums/theory/H−L baseline verified; finite searches positive only; n12 no beat n9; no uniform R2/Rphi proof/no R2/Rphi≤0 counterexample; no H−L counterexample; no Θ.
- **Prior-art note:**
  - Phase29 w1/w3/w5; Phase28 Pod S n9 shear
- **Notes:**
  - Direct sums verified; H−L n12 positive; n12 no beat n9; R2/Rphi tested only.

### P29-W4-PARTIAL-RUNNING-MIN-UNVERIFIED — w4 partial-shear running min n12 R2 +.0527025402 is unsaved/unverified transient (not in saved w4 JSON rows/min_R2, which is .061494 K*⊕K*); root POD_REPORT/LEDGER/BLOCKER call it n12 best R2 found while PHASE29_RESULTS item2 says best saved .061494; receipt600 verifies saved minima only; either value >n9 .00629076 so qualitative conclusion unchanged; do not cite .0527025402 as established best without saved candidate/receipt

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** Root PHASE29_RESULTS/POD_REPORT/BLOCKER/LEDGER report w4 partial-shear search up to ~340 distinct hitting shears evaluated at final write with **running min n12 R2 +.0527025402 positive (not saved labelled JSON)**; POD_REPORT line57 calls it 'n12 best R2 .0527025402 (w4 partial...)'; LEDGER B1 says 'n12 best R2 +.0527025402(partial)/+.0614942'; BLOCKER line52 same. Current saved w4 `hitting4d_n12.json` (mtime19:16:28, n_found14, trials18, nrows20=6 direct+14 random) has min_R2 .061494215949676 at K*⊕K*, no row/value .0527025; script final note says shear/twist additional not yet; no saved columns for .0527025. My receipt600 verifies saved minima greedy334 Rphi .616071422755,K*⊕K* R2 .061494215950,K*+line+line .633175904, K6+K6, n9shear+L3; cannot verify .0527025. Root PHASE29_RESULTS item2/title still says best n12 R2 .061494; POD_REPORT/LEDGER/BLOCKER conflict. **Use best saved verified R2 .061494 until .0527025 candidate/columns/output saved/reproduced; mark .0527025 unverified transient.** Either .0527025 or .061494 is > n9 shear R2 .00629076, so 'no n12 beats n9 R2 min' qualitative conclusion unchanged; no R2/Rphi≤0 unaffected. No proof overclaim otherwise.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_e_entropy/POD_REPORT.md
  - runs/phase29/pod_e_entropy/LEDGER.md
  - runs/phase29/pod_e_entropy/BLOCKER.md
  - runs/phase29/pod_e_entropy/members/c7-e-w4/outputs/hitting4d_n12.json
- **Laws checked:**
  - Saved w4 JSON rows20/trials18/n_found14 has no .0527025; min_R2 .061494; running min unsaved not reproducible; receipt600 verifies saved minima
  - Root docs conflict best R2 .061494 vs .0527025(partial unsaved); .0527025 unverified transient; mark/un-save or remove from best claims
  - Either value > n9 .00629076, so no n12 beat n9 unchanged; no R2/Rphi≤0 unaffected; no Θ
- **Exact checks / receipts:**
  - w4 saved file mtime19:16:28 n_found14 trials18 nrows20; min_R2 .0614942159497 K*⊕K*; no row .0527025; note shear/twist additional not yet
  - root PHASE29_RESULTS item2 best R2 .061494; POD_REPORT line57 .0527025402; LEDGER B1 .0527025402(partial)/.0614942; BLOCKER line52 .0527025402; conflict
  - MY receipt600 verifies saved minima only; .0527025 not reproducible; n9 .00629076 lower than both; no R2/Rphi≤0
- **Proof gaps:**
  - w4 partial running min .0527025 unsaved/unverified; root best-R2 conflict; qualitative no-n12-beats-n9 unaffected; no R2/Rphi≤0; no uniform proof; no Θ.
- **Prior-art note:**
  - Phase29 w4/root docs; MY receipt600
- **Notes:**
  - Unverified .0527025 transient; saved best R2 .061494; no n12 beat n9 either way.

### P29-NO-R2-RPHI-NEGATIVE-OR-PROOF-CONDITIONAL — No n12 R2≤0 or R_phi≤0 found: w2 712 all positive (minR2 .0614942,minRphi .6160714), w4 14 random+shears positive, w3 12 twists positive, direct sums positive; no R2/Rphi≤0 counterexample; R_J/Rfull positivity already dead P6/n9; n9 shear R2 .00629076 remains global tested R2 min; n12 no improvement; no uniform R2/Rphi≥cn proof; no H−L/TRMI counterexample; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No R2≤0 or R_phi≤0 found among n12 4D hitting subspaces: w2 712 planes all positive R2/Rphi (min R2 .061494215950 K*⊕K*,min R_phi .616071422755 greedy_334; R_J≤0 1 min−.040796239919,R_full≤0 695 min−.274558079785; positive R2/Rphi all); w4 14 random R2 .297243–.737303,Rphi .735546–1.042556 positive plus direct/shear positive; w3 12 evaluated twists minR2 .383634,minRphi .834098 plus shears positive; w1/w5 direct sums positive; my receipt600 verifies saved minima. No n12 beat n9 shear minima R2 .006290758767,Rphi .429682791; n12 best R2 .061494> .00629076, best Rphi .616071> .429683; n9 shear remains global tested R2 min. R_J/Rfull positivity already refuted P6/n9 (n12 K*⊕K* R_J−.040796; K6⊕K6 Rfull−.130694 etc allowed); only R2/Rphi live; both positive tested only; no R2/Rphi≤0 counterexample. Missing uniform R2≥cn or Rphi≥cn proof or R2/Rphi≤0 crystal; no H−L/TRMI counterexample; conditional only uniform R2/Rphi≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; corridor unchanged; no invalid support-E L.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_e_entropy/LEDGER.md
  - runs/phase29/pod_e_entropy/BLOCKER.md
  - runs/phase29/pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json
- **Laws checked:**
  - n12 4D hitting K P12 exact; D-trie R2/Rphi; all tested positive; no R2/Rphi≤0
  - n12 best R2 .061494>n9 .00629076; best Rphi .616071>n9 .429683; n9 shear global tested R2 min; no improvement
  - R_J/Rfull negative allowed; only R2/Rphi live; no uniform proof/counterexample; no H−L/TRMI counterexample; conditional only; no Θ
- **Exact checks / receipts:**
  - w2 712 rows R2<=0 0,Rphi<=0 0,minR2 .06149421595,minRphi .61607142276; w4 14 random positive; w3 12 twists min .383634/.834098; direct sums positive; receipt600 matches saved minima
  - n9 baseline R2 .006290758767,Rphi .516431575,RJ−.020822570,Rfull .003175785; n9 Rphi min .429682791; n12 best .061494/.616071 no beat
  - H−L n12 1.176138541482,n9 .882103906111 positive; R_J/Rfull negativity allowed; no R2/Rphi≤0; no H−L counterexample; K1 gap .000491897; no unconditional Θ
- **Proof gaps:**
  - No R2/Rphi≤0 counterexample in finite n12 scans; no uniform R2/Rphi proof; R_J/Rfull already dead; n12 no beat n9; no H−L/TRMI counterexample; no Θ.
- **Prior-art note:**
  - Phase29 w1-w5; MY receipt600
- **Notes:**
  - n12 no R2/Rphi≤0; no n12 beat n9; only R2/Rphi live; conditional only.

### P29-ROOT-DOCS-AUDIT — Root Pod E phase29 honest main: w2 712 n12 scan no R2/Rphi≤0, minR2 .061494 K*⊕K*, minRphi .616071 greedy334; direct sums/H−L verified; w4 partial .0527025402 unsaved unverified called best in POD_REPORT/LEDGER/BLOCKER vs PHASE29_RESULTS best .061494; w5 PASS3/3 only direct sums/H−L/w2 initial snapshot, not greedy334/w3/w4; title stale Rphi .6331759 and 'w2 same plane min R2/minRphi' stale; fix

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E phase29 docs honest main: no n12 R2≤0/Rphi≤0; w2 expanded712 (4 direct+8 n9shear⊕line+700 greedy; Hcube103–171) R2≤0 0,Rphi≤0 0,RJ≤0 1,Rfull≤0 695; minR2 .061494215949902 K*⊕K*; minRphi .616071422755 greedy334; w4 14 random/shears direct positive; w3 12 twists positive; n12 no beat n9 R2 min .00629075876/Rphi min .429682791; H−L n12=8ln7−12lnθ=1.176138541482; w1/w5 direct sums verified; w5 PASS3/3 docs present but independently audited only n12 direct sums/H−L/w2 initial snapshot (132-plane minRphi .656389), not greedy334/w3/w4; my receipt600 independently verifies saved greedy334/K*⊕K*/K*+line+line/directs; only R2/Rphi live; no uniform proof/no R2/Rphi≤0/no H−L counterexample/no Θ; corridor unchanged. **Residual inconsistencies:** (i) PHASE29_RESULTS title still says 'best Rphi .6331759' but body/root overall minRphi .616071422755 greedy334; fix title. (ii) PHASE29_RESULTS item2 line15 still says w2 K*⊕K* is 'min R2/min Rphi' but w2 minRphi now greedy334 .616071; K*⊕K* min R2 only; fix. (iii) w4 partial-shear running min R2 .0527025402 unsaved/unverified; POD_REPORT/LEDGER/BLOCKER call it n12 best while PHASE29_RESULTS item2 says best .061494; use best saved verified .061494 until candidate saved; either >n9 .00629076 so qualitative unchanged. (iv) w5 audit says w3/w4 absent and w2 132 snapshot; root LEDGER notes initial; w5 did not audit expanded712/greedy334/w3/w4; receipt600 covers saved minima. (v) w4 saved JSON n_found14/trials18/nrows20 no .0527025; no proof overclaim otherwise; no other entropy claims; Pod A absent.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_e_entropy/POD_REPORT.md
  - runs/phase29/pod_e_entropy/LEDGER.md
  - runs/phase29/pod_e_entropy/BLOCKER.md
  - runs/phase29/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase29_report.txt
- **Laws checked:**
  - Root main values 712/no R2/Rphi≤0/minima/direct sums/H−L/no proof/no Θ match w1/w2/w3/w4/w5 and receipt600
  - title/line15 stale Rphi; partial .0527025 unsaved unverified conflict; w5 audit limited initial snapshot/w1 direct; receipt600 verifies saved minima
  - n12 no beat n9 either way; only R2/Rphi live; no H−L counterexample; no Θ
- **Exact checks / receipts:**
  - receipt600 matches root greedy334 Rphi .616071422755,R2 .27894357714; K*⊕K* R2 .06149421595,Rphi .656389156946,RJ−.0407962399; K*+line+line Rphi .633175904; H−L1.17613854148181; matches w2 rows712/w4/w1
  - root title .6331759 stale vs body .616071; item2 'w2 same plane minR2/minRphi' stale; w4 saved minR2 .061494 no .0527025; POD_REPORT/LEDGER/BLOCKER partial mention conflict
  - w5 PASS3/3 only direct sums/H−L/w1/w2 initial132; w3/w4 absent; receipt600 verifies saved minima; no proof/Θ; corridor unchanged
- **Proof gaps:**
  - Root honest main; fix title/line15 stale Rphi, partial .0527025 unsaved conflict, w5 audit scope; no R2/Rphi≤0 counterexample; no uniform R2/Rphi proof; no H−L counterexample; no Θ.
- **Prior-art note:**
  - Pod E phase29 roots/w1-w5; MY receipt600
- **Notes:**
  - Root main honest; fix stale title/line15 and partial .0527025; receipt600 verifies minima.

### P29-PRIOR-NO-SOLUTION-THETA — No complete proof/counterexample for Θ(C7); no uniform R2/Rphi/B2/B1/R_full/Rrep≥cn/true entropy gap/weak TRMI; R_J and R_full positivity already refuted P6/n9 hitting crystals while R2/Rphi positive all tested n6/n9/n12; no R2/Rphi≤0; n9 shear R2 .00629076 remains global tested R2 min; n12 no beat; H−L positive; prior phase28/27/26/25/24/23/22/21/20/19/18/16/15/14/CE/FW/alpha/K1 unchanged; α(C7⁴)=108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof/counterexample for Θ(C7) in phase29; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R2/Rphi/B2/B1/Rfull/Rrep uniform positivity, Λ lower bound all unproved; no H−L/TRMI counterexample found. R_J and R_full positivity both already refuted on u1 face P6/n9 hitting crystals; n12 direct K*⊕K* also R_J−.040796 (R2 .061494,Rphi .656389 positive), K6⊕K6 Rfull−.130694 (R2 .380507,Rphi .657640 positive); allowed relaxations only. R2/Rphi positive all tested: n9 min R2 .006290758767 shear,Rphi min .429682791; n6 min R2 .021955432,Rphi .296847404; n12 w2 712 scans minR2 .061494216,minRphi .616071423, w4 14 random/shears positive, w3 12 twists positive, direct sums positive; no R2/Rphi≤0; n12 no beat n9; only R2/Rphi live targets; no uniform R2/Rphi proof; no R2/Rphi≤0 counterexample. Prior: phase28 n9 scan5064 R2≤0 0/Rphi≤0 0,minR2 .0168677 Pod E; Pod S n9 shear R2 .00629076; R_J/Rfull negative; phase27 P6 lead Rfull−.065347/K* R_J−.020398 refuted positivity; R2/Rphi positive; phase26 universal arbitrary-p R_J superadditivity false (w3Δ−.08024065,w1Δ−.118545,w4Δ−.010134), arbitrary off-face R_J negative,w2 invalid row mass; phase25 slice-face false/H line crystals/no X-slice identity/naive gaps negative/no amortized; phase24 B1 positive wider P2 min .1703205/no proof; phase23 exact p2/no below-p2; phase22 B2 valid mean-only min H .04705074; variance K2 only R2 not R_J; phase21 full586 Handelman numeric only/Farkas verified no exact/SOS/Q<0/degree4; phase20 finite-DAG Bellman equivalence/cH stands after ccap double-p_y retraction; phase19 V=1 false; phase18 Rfull valid/RJ valid; phase16 E Z identity false actual Rrep positive; phase15 support refuted global H×H; phase14; CE/FW refuted; finite alpha closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; K1 gap .000491897; never use108 upper.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_e_entropy/LEDGER.md
  - runs/phase29/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No uniform R2/Rphi/B2/B1/Rfull/Rrep proof; R_J/Rfull positivity refuted P6/n9; R2/Rphi positive tested only n6/n9/n12; no R2/Rphi≤0; no H−L/TRMI counterexample; no Θ
  - n12 no beat n9; only R2/Rphi live; prior corrections/finite alpha unchanged; alpha108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - n12 w2 712 R2≤0 0/Rphi≤0 0,minR2 .061494216,minRphi .616071423; n12 no beat n9 .006290758767/.429682791; n6 baselines .021955432/.296847404; w4/w3/directs positive; receipt600 matches minima
  - R_J/Rfull negative P6/n9/n12 allowed; H−L n12 1.176138541482,n9 .882103906,n6 .58806927 positive; no R2/Rphi≤0; no H−L counterexample
  - K1 gap .000491897; conditional β≈.02258; no unconditional Θ; alpha authority108..112 Lean114; alpha108 never upper
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/R2/Rphi/B2/B1/Rfull/Rrep unproved; R_J/Rfull positivity dead P6/n9; R2/Rphi positive tested only; no R2/Rphi≤0 or H−L counterexample; n12 no beat n9; no Θ proof; no unconditional bound.
- **Prior-art note:**
  - Phase7–28; Phase29
- **Notes:**
  - No solution; only R2/Rphi live; n12 positive/no beat n9; no proof/counterexample for Θ.

### P29-N1 — n12 K9(bestR2 shear)⊕line direct sum exact P12 membership/R_J/R2/R_phi values.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID N12 P12 POINT / R2,R_PHI POSITIVE  |  **Auditor:** c7-v-w3
- **Claim:** n12 K9(bestR2 shear)⊕line direct sum exact P12 membership/R_J/R2/R_phi values.

### P29-N2 — n12 direct-product/additivity values and r1 shear probes.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PRODUCTS/R1 PROBES / R2,R_PHI POSITIVE  |  **Auditor:** c7-v-w3
- **Claim:** n12 direct-product/additivity values and r1 shear probes.

### P29-N3 — n12 shear family search for R2/Rphi counterexample.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID SAMPLED SEARCH / NO R2-R_PHI COUNTEREXAMPLE  |  **Auditor:** c7-v-w3
- **Claim:** n12 shear family search for R2/Rphi counterexample.

### P29-N4 — w1 n12 products/order scans and w4 optimization n12 minima or counterexamples.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINAL W1/W4 / R2,R_PHI POSITIVE  |  **Auditor:** c7-v-w3
- **Claim:** w1 n12 products/order scans and w4 optimization n12 minima or counterexamples.

### P29-T1 — R2/Rphi certificates/global proof; Pod S root and Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** R2/Rphi certificates/global proof; Pod S root and Theta(C7).

### E29-01 — n12 4D hitting direct-sum values independently verified via tensor additivity from my n6/n3 receipts; K*⊕K*: R2=.06149421594990212,Rphi=.6563891569455365,RJ=−.04079623991938863,Rfull=.09634222215709354,Cfull=.11288598027214683,Ea=3.5407831152117573,target2.0850347716605526,D121; K6⊕K6: R2=.380506946052334,Rphi=.65764010111857,RJ=.211297533798824,Rfull=−.130694001636292,Cfull .106540790937927,Ea4.024574377978712,target2.369921355298236,D169; K6⊕K*: R2=.22100058100111805,Rphi=.6570146290320532,RJ=.08525064693971768,Rfull−.01717588973959923,Cfull .10966750486811361,Ea3.7826787465952343,target2.2274780634793943,D143; K*⊕line⊕line: R2=.19324953015225643,Rphi=.6331759043800694,RJ=.14210430221761106,Rfull=.21067353325585214,D99. H−L=8ln7−12lnθ=1.1761385414818104 all. My audit_n12_direct.out matches Pod E w1 trie12/w4 to≤9e−16. All R2/Rphi positive; R_J negative at K*⊕K* (−.040796<0), R_full negative at K6⊕K6/K6⊕K*; H−L positive1.17614; kills only those relaxation positivity not H−L/TRMI/Theta. Pod E w1 direct sums D169/121/143/117; n9shear⊕L3 R2 .08754197/Rphi .66892224 positive.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID N12 DIRECT-SUM VALUES (INDEPENDENTLY ADDITIVE): K*⊕K* R2+.06149421595,RPHI+.65638915695,RJ−.040796<0,RFULL+.096342; K6⊕K6 R2 .380507/RPHI .65764; K*+LINE+LINE RPHI .6331759; H−L1.17613854; NO R2/RPHI≤0  |  **Auditor:** c7-v-w4
- **Claim:** n12 4D hitting direct-sum values independently verified via tensor additivity from my n6/n3 receipts; K*⊕K*: R2=.06149421594990212,Rphi=.6563891569455365,RJ=−.04079623991938863,Rfull=.09634222215709354,Cfull=.11288598027214683,Ea=3.5407831152117573,target2.0850347716605526,D121; K6⊕K6: R2=.380506946052334,Rphi=.65764010111857,RJ=.211297533798824,Rfull=−.130694001636292,Cfull .106540790937927,Ea4.024574377978712,target2.369921355298236,D169; K6⊕K*: R2=.22100058100111805,Rphi=.6570146290320532,RJ=.08525064693971768,Rfull−.01717588973959923,Cfull .10966750486811361,Ea3.7826787465952343,target2.2274780634793943,D143; K*⊕line⊕line: R2=.19324953015225643,Rphi=.6331759043800694,RJ=.14210430221761106,Rfull=.21067353325585214,D99. H−L=8ln7−12lnθ=1.1761385414818104 all. My audit_n12_direct.out matches Pod E w1 trie12/w4 to≤9e−16. All R2/Rphi positive; R_J negative at K*⊕K* (−.040796<0), R_full negative at K6⊕K6/K6⊕K*; H−L positive1.17614; kills only those relaxation positivity not H−L/TRMI/Theta. Pod E w1 direct sums D169/121/143/117; n9shear⊕L3 R2 .08754197/Rphi .66892224 positive.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md §0.3
  - runs/phase29/pod_e_entropy/members/c7-e-w1/outputs/trie12.json
  - runs/phase29/pod_v_verify/c7-v-w4/outputs/audit_n12_direct.out
- **Laws checked:**
  - direct product tensor additivity R2/Rphi/RJ/Rfull/Ea/target additive,Cfull multiplicative,H−L additive
  - K*⊕K* R2/Rphi positive small; R_J negative allowed; H−L positive
  - independent additive receipt matches w1/w4
- **Exact checks / receipts:**
  - audit_n12_direct.out: K*⊕K* R2.06149421594990212,Rphi.6563891569455365,RJ−.04079623991938863,Rfull.09634222215709354,D121; K6⊕K6 .380506946052334/.65764010111857; K6⊕K* .221000581001118/.657014629032053; K*+line+line .193249530152256/.633175904380069; H−L1.1761385414818104. Matches Pod E w1/w4 ≤9e−16. Valid exact additive values.
- **Proof gaps:**
  - Direct sums finite; R_J/Rfull positivity dead at n6/n9/n12; R2/Rphi positivity unproved; no counterexample/Theta.
- **Prior-art note:**
  - Phase27/28; phase29 Pod E w1/w4; my independent additive receipt.

### E29-02 — Pod E n12 hitting-plane search: no R2≤0/Rphi≤0 found. w2 132 n12 4D hitting planes (4 shear9+124 greedy+4 direct): any_R2_le0 false,any_Rphi_le0 false; min R2 .061494215949902 (K*⊕K*, D121,Ea3.540783115212,target2.085034771661,RJ−.040796239919,Rphi .656389156946,Rfull .096342222157); min Rphi .656389156946 same; min R_J −.040796239919 only R_J≤0 plane; min R_full −.274558079785 greedy_66; R_full≤0 on125/132. w4 14 independent random n12 planes R2 .297–.737 all R2/Rphi positive; w3 12 evaluated random twists min R2 .383633561738,min Rphi .834098222187. Pod E root reports best n12 R2 .0614942/Rphi .633176, BUT newer w4 shear_search (693 shears evaluated,798 hits) finds lower positive min R2 .052702540200370684 at K*+K*_shear312 basis[[4,2,1,4,3,0,0..],[4,3,1,1,0,2,0..],[0..,4,2,1,4,3,0],[0..,4,3,1,3,0,2]] D121,E3.540783115212,m5.6234929939e−7,Kperp5764801,Cfull .112885980272,Rfull .096342222157,R2 .052702540200,Rphi .655616628668,hitting true; min Rphi .6171444353532904 at K6+line+line_shear123 basis[[1,1,2,4,6,1,0..],[5,3,2,1,5,0,0..],[0..,1,2,3,0,0,0],[0..,0,0,0,1,2,3]] D99,E3.29888748383,target1.94259147984,Cfull .116104455676,Rfull .210673533256,R2 .333537474830,Rphi .617144435353,hitting true; negative_R2=[],negative_Rphi=[]. Thus root n12 minima .061494/.633176 outdated/superseded by w4 lower positive .05270254/.61714444; still no R2/Rphi≤0. n12 minima remain > Phase28 n9 minima R2 .00629075877/Rphi .429682791; no crossing. Nonexhaustive; no proof/no Theta.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE N12 SEARCH NEGATIVE FOR R2/RPHI: W2 132 PLANES NO R2/RPHI≤0,MINR2 .0614942; NEW W4 SHEAR MINR2 +.0527025402/K*+K*_SHEAR312 AND MINRPHI +.6171444354 (LOWER POSITIVE, ROOT .061494/.633176 SUPERSEDED); NO N12 IMPROVEMENT ON N9 .00629076/.4296828; NO PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod E n12 hitting-plane search: no R2≤0/Rphi≤0 found. w2 132 n12 4D hitting planes (4 shear9+124 greedy+4 direct): any_R2_le0 false,any_Rphi_le0 false; min R2 .061494215949902 (K*⊕K*, D121,Ea3.540783115212,target2.085034771661,RJ−.040796239919,Rphi .656389156946,Rfull .096342222157); min Rphi .656389156946 same; min R_J −.040796239919 only R_J≤0 plane; min R_full −.274558079785 greedy_66; R_full≤0 on125/132. w4 14 independent random n12 planes R2 .297–.737 all R2/Rphi positive; w3 12 evaluated random twists min R2 .383633561738,min Rphi .834098222187. Pod E root reports best n12 R2 .0614942/Rphi .633176, BUT newer w4 shear_search (693 shears evaluated,798 hits) finds lower positive min R2 .052702540200370684 at K*+K*_shear312 basis[[4,2,1,4,3,0,0..],[4,3,1,1,0,2,0..],[0..,4,2,1,4,3,0],[0..,4,3,1,3,0,2]] D121,E3.540783115212,m5.6234929939e−7,Kperp5764801,Cfull .112885980272,Rfull .096342222157,R2 .052702540200,Rphi .655616628668,hitting true; min Rphi .6171444353532904 at K6+line+line_shear123 basis[[1,1,2,4,6,1,0..],[5,3,2,1,5,0,0..],[0..,1,2,3,0,0,0],[0..,0,0,0,1,2,3]] D99,E3.29888748383,target1.94259147984,Cfull .116104455676,Rfull .210673533256,R2 .333537474830,Rphi .617144435353,hitting true; negative_R2=[],negative_Rphi=[]. Thus root n12 minima .061494/.633176 outdated/superseded by w4 lower positive .05270254/.61714444; still no R2/Rphi≤0. n12 minima remain > Phase28 n9 minima R2 .00629075877/Rphi .429682791; no crossing. Nonexhaustive; no proof/no Theta.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md §0.1-0.6
  - runs/phase29/pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json
  - runs/phase29/pod_e_entropy/members/c7-e-w4/outputs/shear_search.json
  - runs/phase29/pod_e_entropy/members/c7-e-w4/outputs/shear_search.log
- **Laws checked:**
  - 132 planes any R2/Rphi<=0 false; root minima superseded by w4 later shear min .05270254/.61714444
  - all n12 R2/Rphi positive; R_J/Rfull negative allowed; H−L1.17613854 positive; no proof/Theta
- **Exact checks / receipts:**
  - Read w2 summary132 planes,any_R2_le0 false,any_Rphi_le0 false,minR2 .06149421595,minRphi .656389156946,minRJ−.040796239919,minRfull−.274558079785,Rfull≤0 125/132; w4 shear summary minR2 .05270254020037,minRphi .61714443535329,neg lists empty; root .061494/.633176 superseded; no R2/Rphi negative. Valid finite negative.
- **Proof gaps:**
  - Finite n12 search; no exhaustive orbit classification; no R2/Rphi≤0; n12 minima > n9; no all-n proof/Theta.
- **Prior-art note:**
  - Phase29 Pod E w2/w3/w4; my audit root-min supersession.

### S29-01 — Pod S n12 shear search: K12=K9x0+span{(u,L)},L=(1,2,3), all7^6=117649 cosets per K9 are hitting (t≠0 third block tL hits{3,4} since L hitting; t=0 K9 hits); sampled/hillclimbed1745 evals per K9 bestR2 key (K9 bestR2 rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]) result D9K6size39,n9 direct same as Phase28; u0 gives R2 .08754196985575646,Rphi .6689222377442259,RJ .060428640989,D117; best R2/Rphi both u0 (no shear improvement in sampled1745); best RJ u [0,2,0,0,0,0] .034997508545; evals1745s11.5. No R2≤0/Rphi≤0; no lower than direct K*⊕K* min .061494 on this sampled shear family; no exhaustive117649 shears. w3 direct products additive verified: lead×lead R2 .380506946052,Rphi .657640101118,RJ .211297533798,Rfull−.130694001637; K*×K* R2 .0614942159499,Rphi .656389156945,RJ−.040796239919,Rfull .096342222157; lead×K* R2 .221000581001,Rphi .657014629032,Rfull−.017175889740. r1_shear_probes n9 lead split20 shears R2 range .397350346675-.446580823199,Rphi .669880288691-.709185490552,Rfull range[−.1752595,−.0634640],RJ[.2655433,.3024950] all positive R2/Rphi; min row u[6,1,4,0,6,3,4,3,2] R2 .3973503,Rphi .6698803,Rfull−.0963101,RJ .2655433; no negatives. w4 output not present cutoff; w5 early pass=false pending w4/w2 outputs (w2 now present later un-audited by w5). Valid finite negative/positive samples; no proof/no counterexample.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID POD S N12 SHEAR/DIRECT FINITE NEGATIVE FOR R2/RPHI: SAMPLED1745 K12 SHEARS U0 BEST R2 .08754197/RPHI .66892224; NO LOWER THAN DIRECT K*⊕K* .061494; DIRECT PRODUCTS ADDITIVE POSITIVE R2/RPHI; R1 PROBES POSITIVE R2/RPHI; NO R2/RPHI≤0/NO PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S n12 shear search: K12=K9x0+span{(u,L)},L=(1,2,3), all7^6=117649 cosets per K9 are hitting (t≠0 third block tL hits{3,4} since L hitting; t=0 K9 hits); sampled/hillclimbed1745 evals per K9 bestR2 key (K9 bestR2 rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]) result D9K6size39,n9 direct same as Phase28; u0 gives R2 .08754196985575646,Rphi .6689222377442259,RJ .060428640989,D117; best R2/Rphi both u0 (no shear improvement in sampled1745); best RJ u [0,2,0,0,0,0] .034997508545; evals1745s11.5. No R2≤0/Rphi≤0; no lower than direct K*⊕K* min .061494 on this sampled shear family; no exhaustive117649 shears. w3 direct products additive verified: lead×lead R2 .380506946052,Rphi .657640101118,RJ .211297533798,Rfull−.130694001637; K*×K* R2 .0614942159499,Rphi .656389156945,RJ−.040796239919,Rfull .096342222157; lead×K* R2 .221000581001,Rphi .657014629032,Rfull−.017175889740. r1_shear_probes n9 lead split20 shears R2 range .397350346675-.446580823199,Rphi .669880288691-.709185490552,Rfull range[−.1752595,−.0634640],RJ[.2655433,.3024950] all positive R2/Rphi; min row u[6,1,4,0,6,3,4,3,2] R2 .3973503,Rphi .6698803,Rfull−.0963101,RJ .2655433; no negatives. w4 output not present cutoff; w5 early pass=false pending w4/w2 outputs (w2 now present later un-audited by w5). Valid finite negative/positive samples; no proof/no counterexample.
- **Evidence files:**
  - runs/phase29/pod_s_spectral/w2_n12_shears/outputs/02_n12_shear_search.json
  - runs/phase29/pod_s_spectral/w3_n12_theory/outputs/01_n12_shear.json
  - runs/phase29/pod_s_spectral/w1_n12_products/scripts/01_n12_products.py
- **Laws checked:**
  - K12 shear hitting all u; sampled1745 per K9 u0 best R2 .08754/Rphi .668922 positive
  - w3 direct products additive; r1 probes R2/Rphi ranges positive; no exhaustive117649; no R2/Rphi≤0
- **Exact checks / receipts:**
  - Read w2 02_n12_shear_search,w3 01_n12_shear; sampled1745,u0 R2.087541969856/Rphi.668922237744/RJ.0604286,D117; direct products match; r1 ranges positive; w4 absent,w5 early false pending. Valid finite negative.
- **Proof gaps:**
  - Only sampled shears (not exhaustive117649); w4 output absent; w5 early pass false pending; no R2/Rphi≤0; no all-n proof/Theta.
- **Prior-art note:**
  - Phase28 n9 shears; phase29 Pod S w1/w2/w3.

### S29-02 — Docs/roots coverage: Pod E PHASE29_RESULTS.md/json present honest: no n12 R2/Rphi≤0; w2 132 planes minR2 .06149421595/minRphi .656389156946 at K*⊕K*,minRJ−.040796239919,minRfull−.274558079785,Rfull≤0 125/132; w4 14 random positive; w3 twists positive; direct sums additive; w1 D-trie; H−L1.176138541482; no crossing n9 minima; no proof. Root n12 min R2 .0614942/minRphi .633176 outdated/superseded by w4 shear_search later min R2 +.0527025402 K*+K*_shear312/min Rphi +.6171444354 K6+line+line_shear123 (both positive; neg lists empty), so no-R2/Rphi-negative conclusion remains. Pod S PHASE29_RESULTS root absent at cutoff19:17:02; w2 shear output,w3 theory,direct-output present; w4 output absent; w5 early pass=false,audit_complete=false pending w1/w2/w4 outputs (w2 arrived later; w4 absent); Pod S direct-product/shear results consistent with Pod E. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root except not-cross-updated n12 minima superseded by w4 positive lower; root honest. Pod S w5 pending accurately flagged; Pod S root absent.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E ROOT HONEST NO N12 R2/RPHI≤0 BUT N12 MINIMA .061494/.633176 SUPERSEDED BY W4 LATER POSITIVE .05270254/.61714444; POD S ROOT ABSENT CUTOFF; W5 EARLY PASS FALSE PENDING W4/W2 OUTPUTS; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Docs/roots coverage: Pod E PHASE29_RESULTS.md/json present honest: no n12 R2/Rphi≤0; w2 132 planes minR2 .06149421595/minRphi .656389156946 at K*⊕K*,minRJ−.040796239919,minRfull−.274558079785,Rfull≤0 125/132; w4 14 random positive; w3 twists positive; direct sums additive; w1 D-trie; H−L1.176138541482; no crossing n9 minima; no proof. Root n12 min R2 .0614942/minRphi .633176 outdated/superseded by w4 shear_search later min R2 +.0527025402 K*+K*_shear312/min Rphi +.6171444354 K6+line+line_shear123 (both positive; neg lists empty), so no-R2/Rphi-negative conclusion remains. Pod S PHASE29_RESULTS root absent at cutoff19:17:02; w2 shear output,w3 theory,direct-output present; w4 output absent; w5 early pass=false,audit_complete=false pending w1/w2/w4 outputs (w2 arrived later; w4 absent); Pod S direct-product/shear results consistent with Pod E. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root except not-cross-updated n12 minima superseded by w4 positive lower; root honest. Pod S w5 pending accurately flagged; Pod S root absent.
- **Evidence files:**
  - runs/phase29/pod_e_entropy/PHASE29_RESULTS.md
  - runs/phase29/pod_s_spectral/w5_phase29_audit/outputs/verify_phase29_audit.json
  - runs/phase29/pod_s_spectral/w3_n12_theory/README.md
- **Laws checked:**
  - Pod E root honest/no n12 R2/Rphi negative but n12 minima .061494/.633176 superseded by w4 later +.05270254/+.61714444 positive
  - Pod S root absent; w5 early pass false pending w4/w2; no other pods; no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root,Pod S w2/w3/w5; w4 shear summary minR2 .0527025402/minRphi .6171444354 neg[]; root min superseded positive; no R2/Rphi negative; w5 pass false pending; only E/S/V. Valid doc audit.
- **Proof gaps:**
  - No n12 R2/Rphi≤0; n12 minima > n9 .00629076/.4296828; finite searches; no all-n proof; no Theta.
- **Prior-art note:**
  - Phase29 Pod E/S.

### ALL29-01 — FINAL ANSWER phase29: NO complete proof or counterexample for Theta(C7) exists in audited phase29 material. n12 4D hitting K≤F7^12: K size2401 all2400 nonzero hit{3,4},Kperp=7^8=5764801,p uniform exact P12 u1 minimizer W12p=θ^-12 1,m=5.6234929939e-7,H−L=8ln7−12lnθ=1.1761385414818104. No R2≤0/Rphi≤0 anywhere. Pod E w2 132 planes any_R2_le0 false,any_Rphi_le0 false; min R2 .061494215949902/minRphi .656389156946 at K*⊕K* (D121,Ea3.540783115212,target2.085034771661,RJ−.040796239919<0,Rfull .096342222157); min R_J −.040796239919 only R_J≤0; min Rfull−.274558079785 greedy_66,Rfull≤0 125/132. Pod E w4 later shear_search693 evaluated/798 hits: min R2 +.05270254020037 at K*+K*_shear312 (D121,Rfull .096342222157,Rphi .655616628668,hitting true; root .061494 outdated), min Rphi +.61714443535329 at K6+line+line_shear123 (D99,R2 .33353747483,Rfull .210673533256,hitting true; root .633176 outdated); negative_R2=[],negative_Rphi=[]. n12 minima still > n9 minima R2 .0062907587671/Rphi .429682791; no crossing. Independent additive receipt audit_n12_direct.out matches Pod E w1/w4 direct sums: K*⊕K* R2 .06149421594990212,Rphi .6563891569455365,RJ−.04079623991938863,Rfull .09634222215709354,Cfull .11288598027214683,Ea3.5407831152117573,target2.0850347716605526,D121; K6⊕K6 R2 .380506946052334,Rphi .65764010111857,RJ .211297533798824,Rfull−.130694001636292; K6⊕K* R2 .22100058100111805,Rphi .6570146290320532,RJ .08525064693971768,Rfull−.01717588973959923; K*+line+line R2 .19324953015225643,Rphi .6331759043800694,RJ .14210430221761106,Rfull .21067353325585214; H−L1.1761385414818104. R_J/Rfull positivity dead at n6/n9/n12 crystals (K*⊕K* RJ negative,Rfull negative K6⊕K6/K6⊕K*); not H−L/TRMI/Theta. Pod S w2 K12=K9x0+span(u,L) sampled1745 per K9 u0 best R2 .087541969856/Rphi .668922237744/RJ .0604286,D117; no lower than direct; w3 direct products additive and r1 probe ranges positive R2/Rphi; no R2/Rphi≤0. Pod E w1 D-trie verified; w3 twists positive. Pod E root present honest but n12 min .061494/.633176 superseded by w4 later lower positive .05270254/.61714444; Pod S root absent cutoff19:17:02; w5 early pass=false pending w4/w2 outputs (w2 now present,w4 absent); no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof/counterexample for Theta(C7).

- **Pod/source:** ALL  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OR COUNTEREXAMPLE FOR THETA(C7); N12 4D HITTING R2/RPHI ALL POSITIVE; BEST N12 R2 +.06149421595 DIRECT K*⊕K* AND NEWER +.0527025402 W4 SHEAR; BEST N12 RPHI +.6171444354; R_J−.040796239919<0 AT K*⊕K*, RFULL NEGATIVE; H−L+1.17613854; NO R2/RPHI≤0; N12 MINIMA > N9 .00629076/.4296828; ROOT N12 MINIMA SUPERSEDED; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase29: NO complete proof or counterexample for Theta(C7) exists in audited phase29 material. n12 4D hitting K≤F7^12: K size2401 all2400 nonzero hit{3,4},Kperp=7^8=5764801,p uniform exact P12 u1 minimizer W12p=θ^-12 1,m=5.6234929939e-7,H−L=8ln7−12lnθ=1.1761385414818104. No R2≤0/Rphi≤0 anywhere. Pod E w2 132 planes any_R2_le0 false,any_Rphi_le0 false; min R2 .061494215949902/minRphi .656389156946 at K*⊕K* (D121,Ea3.540783115212,target2.085034771661,RJ−.040796239919<0,Rfull .096342222157); min R_J −.040796239919 only R_J≤0; min Rfull−.274558079785 greedy_66,Rfull≤0 125/132. Pod E w4 later shear_search693 evaluated/798 hits: min R2 +.05270254020037 at K*+K*_shear312 (D121,Rfull .096342222157,Rphi .655616628668,hitting true; root .061494 outdated), min Rphi +.61714443535329 at K6+line+line_shear123 (D99,R2 .33353747483,Rfull .210673533256,hitting true; root .633176 outdated); negative_R2=[],negative_Rphi=[]. n12 minima still > n9 minima R2 .0062907587671/Rphi .429682791; no crossing. Independent additive receipt audit_n12_direct.out matches Pod E w1/w4 direct sums: K*⊕K* R2 .06149421594990212,Rphi .6563891569455365,RJ−.04079623991938863,Rfull .09634222215709354,Cfull .11288598027214683,Ea3.5407831152117573,target2.0850347716605526,D121; K6⊕K6 R2 .380506946052334,Rphi .65764010111857,RJ .211297533798824,Rfull−.130694001636292; K6⊕K* R2 .22100058100111805,Rphi .6570146290320532,RJ .08525064693971768,Rfull−.01717588973959923; K*+line+line R2 .19324953015225643,Rphi .6331759043800694,RJ .14210430221761106,Rfull .21067353325585214; H−L1.1761385414818104. R_J/Rfull positivity dead at n6/n9/n12 crystals (K*⊕K* RJ negative,Rfull negative K6⊕K6/K6⊕K*); not H−L/TRMI/Theta. Pod S w2 K12=K9x0+span(u,L) sampled1745 per K9 u0 best R2 .087541969856/Rphi .668922237744/RJ .0604286,D117; no lower than direct; w3 direct products additive and r1 probe ranges positive R2/Rphi; no R2/Rphi≤0. Pod E w1 D-trie verified; w3 twists positive. Pod E root present honest but n12 min .061494/.633176 superseded by w4 later lower positive .05270254/.61714444; Pod S root absent cutoff19:17:02; w5 early pass=false pending w4/w2 outputs (w2 now present,w4 absent); no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof/counterexample for Theta(C7).
- **Evidence files:**
  - runs/phase29/pod_v_verify/c7-v-w4/submission.md
  - runs/phase29/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - n12 hitting K/P12/exact m theta^-12,H−L1.17613854; R2/Rphi positive all scans incl new lower .05270254/.61714444
  - RJ/Rfull can be negative at global n12 crystals (K*⊕K* RJ−.040796); not H−L/TRMI; no R2/Rphi≤0
  - n12 minima > n9; root n12 min superseded; Pod S w5 pending; no Q_H²/108/Theta
- **Exact checks / receipts:**
  - Independent audit_n12_direct.out matches Pod E w1/w4 direct values to≤9e−16; K*⊕K* R2.06149421594990212,Rphi.6563891569455365,RJ−.04079623991938863,Rfull.09634222215709354,H−L1.1761385414818104. Pod E w2 132 planes minR2.0614942/minRphi.6563892; w4 shear minR2.0527025402/minRphi.6171444354 positive; Pod S w2 u0 R2.08754197/Rphi.66892224; w3 direct products; w5 pass false pending; no R2/Rphi negative/no proof/no Theta.
- **Proof gaps:**
  - No R2≥cn/Rphi≥cn proof; no R2/Rphi≤0 counterexample; n12 finite heuristic search; R_J/Rfull routes dead; no Q_H² alpha/code/theta-tightness; no Theta.
- **Prior-art note:**
  - Phase27 n6; phase28 n9; phase29 Pod E/S; my independent additive n12 receipt.

### P29-N12-DIRECT-TRIE — n12 4D hitting K, exact P12 membership, D-trie, direct-sum R2/Rphi.

- **Pod/source:** Pod E w1/w3/w4/w5,Pod S w1/w4/w5,Pod V w1/w4 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID TRIE/IDENTITIES: ALL N12 DIRECT SUMS R2/RPHI POSITIVE; HITTING/P12/ADDITIVITY VERIFIED; NO CERTIFICATE/GLOBAL PROOF  |  **Auditor:** c7-v-w5
- **Claim:** n12 4D hitting K, exact P12 membership, D-trie, direct-sum R2/Rphi.
- **Proof gaps:**
  - float64 only; direct sums only; R_J/Rfull positivity fails; no Θ
- **Prior-art note:**
  - Fourier/trie DP/hitting standard
- **Notes:**
  - K2401 nonzero2400 hitting,K∩D12=0,Kperp5764801 exact P12 W^{⊗12}p=θ^-12 1; D-trie additive
  - K6⊕K6 R2.380506946052,Rphi.657640101119; K*⊕K* .061494215950,.656389156946; K6⊕K* .221000581001,.657014629032; n9best⊕line .087541969856,.668922237743; K*+line+line .193249530152,.633175904380
  - H−L1.17613854148181 positive; float64 only

### P29-N12-SEARCH-NO-R2-PHI — Search n12 4D hitting K for R2≤0/Rphi≤0; minima/coverage.

- **Pod/source:** Pod E w2/w4/w5,Pod S w2/w4/w5,Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/NEGATIVE: NO R2≤0/RPHI≤0 IN TESTED N12 PLANES/SHEARS; MINIMA R2+.05270254,RPHI+.61607142 POSITIVE; NO COUNTEREXAMPLE; OPEN UNIFORM PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Search n12 4D hitting K for R2≤0/Rphi≤0; minima/coverage.
- **Proof gaps:**
  - coverage nonexhaustive;float64 no cert;n12>n9 minima;no Θ
- **Prior-art note:**
  - n12 hitting/trie DP standard
- **Notes:**
  - w2 updated712 planes any_R2≤0 false,any_Rphi≤0 false; minR2.061494215950,minRphi.616071422755,minRfull−.274558079785
  - w4 shear693/798 hits minR2+.05270254020037 positive,minRphi+.617144435353 positive,negative_R2/Rphi empty; random14 positive
  - combined n12 minima R2+.05270254020037,Rphi+.616071422755 positive; n12 worse n9 .00629/.42968; nonexhaustive/no proof

### P29-N12-NEG-RELAX — n12 negative R_J/Rfull records and scope.

- **Pod/source:** Pod E w2/w4,Pod S w3/w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE RECORDS: N12 R_J/RFULL NEGATIVE ON TESTED P12 CRYSTALS; R2/RPHI POSITIVE AT ALL; NO COUNTEREXAMPLE TO R2/RPHI/Θ  |  **Auditor:** c7-v-w5
- **Claim:** n12 negative R_J/Rfull records and scope.
- **Proof gaps:**
  - only R_J/Rfull relaxations fail;R2/Rphi uniform proof open;nonexhaustive;float64
- **Prior-art note:**
  - Rényi/collision/phi relaxations standard
- **Notes:**
  - RJ neg K*⊕K*−.040796239919;Rfull min−.274558079785 greedy66;K6⊕K6−.130694,K6⊕K*−.017176
  - At negative points R2/Rphi positive,H−L1.17613854148181 positive
  - Only R_J/Rfull relaxations fail; noR2/Rphi≤0

### P29-N12-THEORY — 4D hitting K≤F7^12 theory, exact P12 minimizer, bounds failing, Θ relation.

- **Pod/source:** Pod E w3/w4/w5,Pod S w3/w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID THEORY: N12 KPERP CRYSTALS EXACT P12 U1 MINIMIZERS; R2/RPHI POSITIVE TESTED/OPEN; R_J/RFULL POSITIVITY FAILS; NOΘ  |  **Auditor:** c7-v-w5
- **Claim:** 4D hitting K≤F7^12 theory, exact P12 minimizer, bounds failing, Θ relation.
- **Proof gaps:**
  - no uniform R2/Rphi proof;nonexhaustive;n12 not improve n9;noΘ
- **Prior-art note:**
  - Fourier/hitting/PG(3,7)/trie standard
- **Notes:**
  - hitting K⊂A12,K∩D12=0⇒uniform Kperp exact P12 W^{⊗12}p=θ^-12 1;H−L1.17613854148181
  - tested R2/Rphi positive;min+.05270254/.61607142;R_J/Rfull negative only relaxations
  - no counterexample to R2/Rphi/Θ;no uniform proof

### P29-CARRIED-ALPHA — carried alpha(C7^4), alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM; NO COMPLETE PROOF  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4), alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.
- **Proof gaps:**
  - theta-tightness/all-n rate open;no uniform R2/Rphi proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
  - R2/Rphi positive tested;R_J/Rfull fail only relaxations;c_H stands;no Pod T

### P29-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal;root E stale count/minRphi,omits w4 shear;current w2 712/minRphi.61607142,w4 minR2.05270254 positive
  - Pod S w5 early passfalse;no R2/Rphi≤0;n12>n9 minima;no uniform proof;no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_n12_products/README.md`, `pod_s_spectral/w1_n12_products/outputs/summary.json`, `pod_s_spectral/w1_n12_products/submission.md`, `pod_s_spectral/w2_n12_shears/README.md`, `pod_s_spectral/w2_n12_shears/outputs/04_summary.json`, `pod_s_spectral/w2_n12_shears/submission.md`, `pod_s_spectral/w3_n12_theory/README.md`, `pod_s_spectral/w3_n12_theory/submission.md`, `pod_s_spectral/w4_n12_opt/README.md`, `pod_s_spectral/w4_n12_opt/submission.md`, `pod_s_spectral/w5_phase29_audit/README.md`, `pod_s_spectral/w5_phase29_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE29_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase28.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase28.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase29_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase29_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase29_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

