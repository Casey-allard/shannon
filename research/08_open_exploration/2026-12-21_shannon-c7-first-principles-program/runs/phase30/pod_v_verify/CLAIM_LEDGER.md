# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-22T00:25:08+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **31**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=4, `OTHER`=1, `OVERCLAIM`=1, `PRIOR_ART`=2, `VALID_FRAGMENT`=22.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P30-CAL-01 — Phase-30 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase30 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase30/pod_v_verify/lead/outputs/pod_v_harness_p30.json
  - runs/phase30/pod_v_verify/lead/outputs/check_pod_l_constants_p30.json
  - runs/phase30/pod_v_verify/lead/outputs/check_msquad47_p30.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P30-STATE — Phase-30 starting state: NO complete proof; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; NO R2≤0/R_phi≤0 found. Phase29 n12 4D hitting K exact P12 verified K2401 all2400 nonzero hit{3,4},K∩D12={0},D99–171,W^⊗12p=θ^-12 1,H−L=8ln7−12lnθ=1.1761385414818104 positive; D-trie/direct sums positive. Combined n12 tested minima R2+.04391086445084013 (w1 own order search), R_phi+.5738991436263481 (Pod S w4 best verified w1), both positive and worse than n9 shear minima R2+.006290758767102833/R_phi+.429682791149131; no crossing. Pod E w2 712 planes R2≤0 0,Rphi≤0 0,RJ≤0 1 min−.040796239919 at K*⊕K*,Rfull≤0 695 min−.274558079785 greedy_66; minR2+.061494215949902 K*⊕K*,minRphi+.616071422755 greedy334; Pod E w4 shear693 minR2+.0527025402003707 verified w1,minRphi+.617144435353. R_J negative n12 K*⊕K*−.040796239919,w4 shear−.031967035303; Rfull negative n12 many min−.339341561565 w3 twist; R_J/Rfull positivity dead n6/n9/n12 only relaxations; R2/Rphi positive all tested only empirical/open; H−L positive; no H−L/TRMI/Theta counterexample; no all-n proof. Phase28 n9: 3D K≤F7^9 dim3 size343 all342 nonzero hit{3,4},K∩D9={0}; p uniform K⊥ size117649=7^6 exact P9 u1 Gibbs/KKT face W^⊗9p=θ^-9 1; D sizes27–43; H−L=6ln7−9lnθ=.882103906111 positive. Pod E w2 5064 planes R2≤0 0,Rphi≤0 0,RJ≤0 5,min−.000315681993 greedy_3113,Rfull≤0 3604,min−.077177144824 greedy_1; minR2+.01686774718 greedy_3113,Rphi+.519132699345,Rfull+.003175784869,RJ−.000315681993; minRphi+.432682737283 greedy_430. Pod S w4 bestR2 K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] D39,Z/117649=θ^-9,Ea2.801243955546,target1.649547815037,EC[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1],Cfull.191527553174,Rfull+.003175784869,RJ−.020822570100 NEGATIVE,R2+.006290758767102833,Rphi+.516431574789,H−L+.882103906111 positive; bestRphi+.429682791149131 K rows[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] D41,Rfull−.047144442521,RJ.202629573138,R2.261451487651. n9 direct sums positive: K6lead⊕L3 R2.271504684115,Rphi.481310713513; K*⊕L3 R2.111998319064,Rphi.480685241426; three lines R2.243753633266,Rphi.457471988861. Phase27 n6 K Rfull−.065347000818<0,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L+.588069270741 positive (brief4.47989 typo=6ln(1+2u)); K* exact P6 R_J−.0203981199596943<0,R2+.0307471079749511,Rphi+.328194578472768 positive,H−L+.588069270741. Phase26 universal arbitrary-p superadditivity REFUTED reliable E w3 examples; arbitrary nonface negative R_J valid saved H−L positive; w2 phase26 missing r_x invalid; Pod S lead/w1 witnesses suspect; equality partial crystals excluded P_n; iteration nonnegativity only. Phase25 P2 higher-degree NO cert; level1 corrected SOS CLARABEL/SCS numeric infeasible no Gram/PSD/dual/Farkas; module2 SCS killed120s no result/Gram/Farkas cert false; d5 LP no output; d6 estimate; Hessian negative sampled evidence only; no Q<0 counterexample. Phase24 corrected SOS target bug; B1 positive wider P2 min.1703205175864 no B1≤0; p2 min sampled B2/RJ; Phase23 exact p2/Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/Rphi valid upper bounds but positivity Rfull/RJ false n6/n9/n12; cH stands corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase29 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. Phase30 targets: audit n9 local optimization and n15 hitting-plane results; refresh ledger; report any R2/Rphi counterexample or proof.

- **Pod/source:** carried Phase-29 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-30 TARGETS)  |  **Auditor:** lead
- **Claim:** Carried Phase-29 state: NO complete proof; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. NO R2≤0/R_phi≤0 counterexample found in Phase29; only R2/Rphi live empirical targets. n12 4D hitting K exact P12 verified K2401 all2400 nonzero hit,D99–171,W^⊗12p=θ^-12 1,H−L=8ln7−12lnθ=1.1761385414818104 positive; direct sums positive. Combined n12 tested minima R2+.04391086445084013 (w1 own order search), R_phi+.5738991436263481 (Pod S w4 best verified w1), both positive and worse than n9 shear minima .006290758767/.429682791149; no crossing. Pod E w2 712 planes R2≤0 0,Rphi≤0 0,RJ≤0 1 min−.040796239919 K*⊕K*,Rfull≤0 695 min−.274558079785 greedy_66; minR2+.061494215950,minRphi+.616071422755 greedy_334. Pod E w4 shear693/798 hits minR2+.05270254020037 verified w1,minRphi+.617144435353. RJ/Rfull negative n12 only relaxations; R2/Rphi positive all tested only empirical/open; no H−L/TRMI/Theta counterexample; no all-n proof. Phase28 n9 3D hitting K exact P9 verified size343 all342 nonzero hit,D27–43,W^⊗9p=θ^-9 1,H−L+.882103906111; NO R2≤0/Rphi≤0 among Pod E w2 5064 planes+shears/local. Pod E w2 5064: R2≤0 0,Rphi≤0 0,RJ≤0 5 min−.000315681993,Rfull≤0 3604 min−.077177144824; minR2+.01686774718,Rphi+.519132699345,Rfull+.003175784869 greedy_3113; minRphi+.432682737283 greedy_430. n9 combined minima R2+.006290758767102833 (Pod S w4 bestR2 K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] D39,Ea2.801243955546,target1.649547815037,EC[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1],Cfull.191527553174,Rfull+.003175784869,RJ−.020822570100 NEGATIVE,R2+.006290758767,Rphi+.516431574789,H−L+.882103906111 positive), Rphi+.429682791149131 (bestRphi K rows[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] D41,Rfull−.047144442521,RJ.202629573138,R2.261451487651). n9 direct sums positive K6lead⊕L3 R2.271504684115,Rphi.481310713513; K*⊕L3 R2.111998319064,Rphi.480685241426; three lines R2.243753633266,Rphi.457471988861. Phase27 n6 K Rfull−.065347000818<0,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L+.588069270741 positive (brief4.47989 typo=6ln(1+2u)); K* exact P6 R_J−.0203981199596943<0,R2+.0307471079749511,Rphi+.328194578472768 positive,H−L+.588069270741. Phase26 universal arbitrary-p superadditivity REFUTED reliable E w3; arbitrary nonface negative RJ valid saved H−L positive; w2 phase26 missing r_x invalid; Pod S witnesses suspect; equality partial crystals excluded P_n; iteration nonnegativity only. Phase25 P2 higher degree NO cert; level1 numeric infeasible no Gram/dual; module2 timeout no result; d5 LP no output; Hessian evidence only; no Q<0. Phase24 B1 min.1703205175864 no B1≤0; exact p2; Phase23 exact p2/Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/Rphi valid upper bounds but positivity Rfull/RJ false n6/n9/n12; cH corrected mixture Rfull.403201620267,per-n.067200270>cH old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open; α(Q_H²)=21; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. Phase30 targets: audit n9 local optimization/n15 hitting-plane results; refresh ledger; report any R2/Rphi counterexample or proof.
- **Evidence files:**
  - runs/phase29/pod_v_verify/PHASE29_VERIFICATION.md
  - PHASE29_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase29 open obligations carried; Phase30 n9 local optimization/n15 hitting-plane claims untested

### P30-RESULT-N15GEOM — Phase30 n15 5D hitting-plane geometry verified: K≤F7^15 dim5 size16807 all16806 nonzero hit{3,4}; K∩D15={0},K⊂A15; p uniform K⊥ |K⊥|=7^{15−5}=7^10=282,475,249 exact P15 u1 Gibbs/KKT face W^⊗15p=θ^-15 1; D=K⊥∩{0,±1}^15 sizes363–507; MITM7+8 D filter verified; H−L=10ln7−15lnθ=1.47017317685226>0. Direct sums positive tensor-additive: K*⊕n9shear D429 R2.037037866742,Rphi.844626153262,RJ−.041220690059,Rfull+.051346895947; leadK6⊕n9shear D507 R2.196544231793,Rphi.845251625348,RJ.084826196800,Rfull−.062171215949; K6⊕K6⊕line D507 R2.461758157141,Rphi.810130764072; K*⊕K*⊕line D363 R2.142745427039,Rphi.808879819899,RJ.040454971169,Rfull+.177593433246; K6⊕K*⊕line D429 R2.302251792090,Rphi.809505291986,Rfull+.064075321349; line^5 R2=RJ=Rfull.406256055,Rphi.762453300. R_J/Rfull can be negative n15; R2/Rphi positive tested only; no all-n proof.

- **Pod/source:** E/S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT (N15 5D HITTING K EXACT P15 VERIFIED K16807 ALL16806 NONZERO HIT,D363–507,W^⊗15P=Θ^-15 1,H−L+1.4701731768522608; D-TRIE/DIRECT SUMS POSITIVE R2/RPHI; RJ−.041220690059 AT K*⊕N9SHEAR AND RFULL NEGATIVE SOME ALLOWED RELAXATIONS; NO ALL-N PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase30 n15 5D hitting-plane geometry/DP/direct-sum audit (w1 final,w2,w3,w4,w5; Pod E root,Pd S root/w1/w2/w4): K≤F7^15 dim5 size16807; hitting{3,4}=all16806 nonzero codewords have some coordinate in{3,4}; K∩{0,±1,±2}^15={0},K⊂A15. p=uniform K⊥,|K⊥|=7^{15−5}=7^10=282,475,249; Fourier support K⊂A15 ⇒ W^⊗15 p=θ^{-15}1 all states,energy θ^{-15}; exact P15 u1 Gibbs/KKT-equality face point. D=K⊥∩{0,±1}^15 sizes363–507; weights W_d=u1^{wt(d)},Z=ΣW_d; Z/282475249=θ^{-15}; row K_x(x+d)=W_d/Z independent x; D-trie/MITM7+8 filter (3^15=14,348,907 candidates,2187+6561=8748 offsets total) verified w1/w5/Pod E; H−L=10ln7−15lnθ=1.4701731768522608 POSITIVE (=5×n3 .29403463537). Valid hierarchy R_J≤R2≤R_phi≤H−L,R_full≤H−L; Rfull not ordered. Direct sums positive tensor-additive independently verified: K*⊕n9shear D429,Ea4.571635513152,target2.692065200867,Cfull.064350402068,Rfull+.051346895947,RJ−.041220690059,R2.037037866742,Rphi.844626153262 positive R2/Rphi (RJ negative allowed); leadK6⊕n9shear D507,Ea4.813531144535,target2.834508492686,Cfull.062515717320,Rfull−.062171215949,RJ.084826196800,R2.196544231793,Rphi.845251625348 positive; K6⊕K6⊕line D507,R2.461758157141,Rphi.810130764072,RJ.292548744887,Rfull−.049442790548; K*⊕K*⊕line D363,Ea4.305031078323,Cfull.066359705478,Rfull+.177593433246,RJ.040454971169,R2.142745427039,Rphi.808879819899 positive; K6⊕K*⊕line D429,R2.302251792090,Rphi.809505291986,Rfull+.064075321349; line^5 R2=RJ=Rfull.406256055,Rphi.762453300. Additivity ≤1.4e−14: .030747107975+.006290758767=.037037866742; .190253473026+.006290758767=.196544231782≈.196544231793 (small rounding); R_J K*⊕n9shear −.020398? no n9 RJ−.02082257 + K* RJ−.02039812=−.04122069; etc. R_J/Rfull negativity n15 only relaxations; R2/Rphi positive all tested; H−L positive; no H−L/TRMI/Theta counterexample; no all-n positivity proof. W1 final adds: n15 best direct-sum n6bestR2⊕n9shear R2+.028246190992524234,Rphi.8438536249839896,RJ−.01814518814355326,Rfull+.051346895947340876,D429; n12bestRphi⊕line R2.4298510834396949,Rphi+.7263898065799976,RJ.3534536905726049,Rfull+.03394936174938046,D423. Both positive.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_v_verify/c7-v-w4/submission.json
  - runs/phase30/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - K size16807 all16806 nonzero hit;|K⊥|282475249;D363–507;MITM8748 offsets; direct sums R2 .037037866742/.196544231793/.461758157141/.142745427039,.302251792090,.406256055,Rphi .844626153262/.845251625348/.810130764072/.808879819899/.809505291986/.762453300 positive; RJ−.041220690059 K*⊕n9shear; Rfull−.062171215949 leadK⊕n9shear; H−L+1.4701731768522608; no proof

### P30-RESULT-SEARCH — Phase30 n15/n9 searches: NO R2≤0 or R_phi≤0 found. w1 FINAL exact direct-sum recompute gives improved n15 minima R2=+.028246190992524234 (n6bestR2⊕n9shear), R_phi=+.7263898065799976 (n12bestRphi⊕line), both positive and still worse than n9 R2+.006290758767/Rphi+.429682791149; no crossing. Pod E w2 268 planes R2≤0 0,Rphi≤0 0,minR2+.037037866742 K*⊕n9shear,minRphi+.808879819899 K*⊕K*⊕line,Rfull min−.693963327863; Pod E w4 311 shears/335 hits negative lists empty,minR2+.037037866742,minRphi+.777532646 n12(K*+2lines)+line_sh26. n9 local optimization: all9! orders via512-subset DP minR2+.006290758767 at identity,minRphi+.464045191372 positive,minRJ−.020822570100; w4 13909 tests 0 lower/0 negative,bestRphi+.429682791149 unchanged. No R2/Rphi≤0; no proof/counterexample; R_J/Rfull negative only relaxations; H−L positive; R2/Rphi empirical/open; no all-n proof.

- **Pod/source:** E/S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SEARCH + LOCAL OPTIMUM CONFIRMED: NO R2≤0/R_PHI≤0 FOUND. COMBINED TESTED N15 MINIMA R2+.03703786674205345 (K*⊕N9SHEAR, INDEPENDENTLY ADDITIVE VERIFIED), R_PHI+.777532645768 (W4 N12(K*+2LINES)+LINE_SH26); POD E W2 268 R2≤0 0,RPHI≤0 0,MINR2 SAME,MINRPHI+.808879819899,RFULL MIN−.693963327863; W4 311 SHEARS/335 HITS NEGATIVE LISTS EMPTY. N15 MINIMA WORSE THAN N9 .006290758767/.429682791149; N15 R2 BELOW N12 BEST .043910864 BUT NO CROSSING. N9 ALL9! ORDERS DP MINR2+.006290758767 AT IDENTITY (CANNOT LOWER),MINRPHI+.464045191372 POSITIVE,MINRJ−.020822570100; W2 EDITS/HILLCLIMB NO R2 IMPROVEMENT; W4 13909 TESTS 0 LOWER/0 NEGATIVE,BESTRPHI+.429682791149 UNCHANGED. NO COUNTEREXAMPLE/PROOF; R2/RPHI STILL EMPIRICAL/OPEN; NO H−L/THETA COUNTEREXAMPLE; NO COMPLETE PROOF  W1 FINAL EXACT DIRECT-SUM RECOMPUTE IMPROVES N15 MINIMA: BEST N15 R2=+.028246190992524234 AT N6BESTR2⊕N9SHEAR (K16807 HITTING,D429,M=Θ^-15,EA4.571635513151602,TARGET2.6920652008670856,CFULL.06435040206813684,RFULL+.051346895947340876,RJ−.01814518814355326,R2+.028246190992524234,RPHI+.8438536249839896; EQUALS N6 MIN R2 .021955432225420513+N9 SHEAR .006290758767102833; E W3 PRINTED .028246190967 DIFFERS~2.5E−11 DUE ROUNDED FACTOR; W1 OWN EXACT ABOVE); BEST N15 RPHI=+.7263898065799976 AT N12BESTRPHI⊕LINE (K16807 HITTING,D423,M=Θ^-15,EA4.576529394707505,TARGET2.6949470247123837,CFULL.06529130629110999,RFULL+.03394936174938046,RJ+.3534536905726049,R2+.4298510834396949,RPHI+.7263898065799976; EQUALS N12 BEST RPHI .5738991436263481+LINE RPHI .15249066295365; E W3 PRINTED .726389803626 DIFFERS~3E−9 DUE ROUNDED LINE; W1 OWN EXACT ABOVE). BOTH IMPROVE POD E W2 .037037866742/.808879819899 AND W4 .777532646 BUT REMAIN POSITIVE AND WORSE THAN N9 MINIMA .006290758767/.429682791149; NO CROSSING. W1 148 FILES MANIFEST2FF630AE2CF14E73247A408A66EE22A52CE60EC09DFA139CE426221251A53B10 144 FILES.  |  **Auditor:** lead
- **Claim:** Phase30 n15 search + n9 local optimization audit (w1 final,w2,w3,w4,w5; Pod E root,Pd S root/w1/w2/w3/w4): NO R2≤0 or R_phi≤0 found among tested n15 5D hitting crystals or n9 local optimization. Pod E w2 current expanded 268 n15 hitting 5D K (8 direct-sum bases: lead/K* × n9shear both orders, lead/K* × lead/K* × line3; +160 random triangular shears n9shear⊕K6/K*; +100 random shears K6⊕K6⊕line; D363–507): any_R2_le0=false,any_Rphi_le0=false; negative_R2/negative_phi empty. Min R2 +.037037866742054 at direct K*⊕n9shear D429,Ea4.571635513152,target2.692065200867,Cfull.064350402068,Rfull+.051346895947,RJ−.041220690059,R2+.037037866742,Rphi+.844626153262. Min Rphi in w2 +.808879819899 at direct K*⊕K*⊕line D363,Ea4.305031078323,Cfull.066359705478,Rfull+.177593433246,RJ.040454971169,R2.142745427039. Min Rfull +−.693963327863 at shear_lead_lead_20 Hcube795,Ea6.011025437648,Cfull.058093309617,Rfull−.693963327863,RJ.350152094095,R2.635855110650,Rphi.970192372933. Pod E w4 final 311 shears evaluated/335 hits (plus directs): negative_R2=[],negative_Rphi=[]; min R2 +.03703786674205345 at K*+n9best (same direct); overall n15 min Rphi +.7775326457677765 at n12(K*+2lines)+line_sh26 basis[[4,2,1,4,3,0,0,0,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,1,2,3,0,0,0,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]] D363,Ea4.305031078323,target2.535071818666,Cfull.066359705478,Rfull+.177593433246,R2+.283953109013,Rphi+.777532645768 positive. Combined tested n15 minima R2+.03703786674205345,R_phi+.777532645768 both positive; n15 R2 lower than n12 best R2+.043910864451 but still above n9 shear min R2+.006290758767; n15 Rphi far above n9 min+.429682791149; no crossing; n9 shear remains global tested R2 minimum across n6/n9/n12/n15. N9 LOCAL OPTIMIZATION: Pod S w1 exact exhaustive all9!=362880 coordinate orders via512-subset DP on baseline bestR2 K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: K343 all342 nonzero hit,D39,Z2.4159773526158603,Ea2.8012439555457,target1.64954781503681,Cfull.191527553174288,Rfull+.003175784869 invariant,RJ−.020822570100 at baseline/order; **min R2+.006290758767102833 at identity order[0..8] (no order lowers baseline R2); min R_phi+.4640451913723722 at perm[6,1,0,2,3,4,5,7,8] positive (below baseline .516431575 but above global n9 Rphi min+.429682791149 at another K); min RJ−.020822570100; max RJ+.437852308674**. Random5000 orders same minima; independent sign flips512 invariant maxdiff0; Rfull order-invariant .003175784869. w2 row edits: 162 single entries all rank3,41 hitting; best R2 remains baseline .006290758767; R2 hillclimb5184 evals steps0 no improvement;300 multiedit trials0 improvements; best single Rphi+.4770951150,R2.194811174,Rfull−.059853781; Rphi hillclimb best+.472840297436 positive (R2.213198690,RJ.126981558,Rfull−.124882544,D43) >w1 all-order .464045 > global n9 .429682791. w3 near-min theory: R2 margin from prefix cancellation between target and collision sum; single-entry phi neighbors all above baseline R2; random200 orders/Jensen gaps no lower. w4 independent strong search tested13909 (17.22s:6000 perm baseline,2400 shears60 n6 bases,hilclimb,4000 SA mutations): best R2+.006290758767102833 unchanged, lower_than_baseline_R2_count0,negative_R2_count0; best Rphi+.4296827911491303 unchanged previous n9 other-K candidate K[[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]] R2.261451488,RJ.202629573,Rfull−.047144443; no lower Rphi. Baseline is strong local min R2; no R2/Rphi≤0; no counterexample. R_J/Rfull negative only relaxations; n15 H−L+1.4701731768522608 positive; n9 H−L+.882103906111357 positive; R2/Rphi positive all tested only empirical/open; no uniform all-n proof/all-n linear gap; float64/high precision only; no exact certification of global minima; searches nonexhaustive; no H−L/TRMI/Theta counterexample; no complete proof; corridor unchanged.  W1 FINAL EXACT DIRECT-SUM RECOMPUTE IMPROVES n15 MINIMA: best n15 R2=+.028246190992524234 at n6bestR2⊕n9shear (K16807 hitting,D429,m=θ^-15,Ea4.571635513151602,target2.6920652008670856,Cfull.06435040206813684,Rfull+.051346895947340876,RJ−.01814518814355326,R2+.028246190992524234,Rphi+.8438536249839896; equals n6 min R2 .021955432225420513+n9 shear .006290758767102833; E w3 printed .028246190967 differs~2.5e−11 due rounded factor; w1 own exact above); best n15 Rphi=+.7263898065799976 at n12bestRphi⊕line (K16807 hitting,D423,m=θ^-15,Ea4.576529394707505,target2.6949470247123837,Cfull.06529130629110999,Rfull+.03394936174938046,RJ+.3534536905726049,R2+.4298510834396949,Rphi+.7263898065799976; equals n12 best Rphi .5738991436263481+line Rphi .15249066295365; E w3 printed .726389803626 differs~3e−9 due rounded line; w1 own exact above). Both improve Pod E w2 .037037866742/.808879819899 and w4 .777532646 but remain positive and worse than n9 minima .006290758767/.429682791149; no crossing. w1 148 files manifest2ff630ae2cf14e73247a408a66ee22a52ce60ec09dfa139ce426221251a53b10 144 files.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_s_spectral/PHASE30_RESULTS.md
  - runs/phase30/pod_v_verify/c7-v-w3/submission.json
  - runs/phase30/pod_v_verify/c7-v-w4/submission.json
  - runs/phase30/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - n15 K16807 all16806 hit,D363–507,H−L+1.4701731768522608; Pod E w2 268 R2≤0 0,Rphi≤0 0,minR2+.037037866742054,minRphi+.808879819899,Rfull−.693963327863; w4 311 shears minR2+.03703786674205345,minRphi+.777532645768,negative lists empty; n9 all9! DP fixed baseline K minR2+.006290758767102833 identity,minRphi+.4640451913723722 perm[6,1,0,2,3,4,5,7,8],minRJ−.020822570100,Rfull invariant+.003175784869; w4 13909 bestR2 baseline,0 lower/0 negative,bestRphi+.429682791149; no proof
- **Proof gaps:**
  - No R2/R_phi≤0 counterexample found; positivity only empirical finite nonexhaustive n6/n9/n12/n15 searches; n9 local optimum (exact all9! orders for one K; 13909 broader tests) does not prove global over all K; no uniform all-n R2/R_phi≥cn proof/amortized potential; R_J/R_full negative allowed relaxations; H−L positive n15 1.4701731768522608/n9 .882103906111357; no H−L/TRMI/Theta counterexample; no exact certification/global classification; no Theta(C7) bound

### P30-W1-REPRO — w1 phase30 final: n15 5D geometry/P15/MITM D-trie/own audit; direct sums additive; Pod E w2 268 R2≤0 0,Rphi≤0 0,minR2+.037037866742054,minRphi+.808879819899,Rfull min−.693963327863; w4 311 shears minRphi+.777532645768 negative lists empty; n9 exact all9! orders minR2+.006290758767 at identity,minRphi+.464045191372 positive; no R2/Rphi≤0; no proof

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (N15 GEOMETRY/P15/MITM TRIE/OWN MINIMA INDEPENDENTLY VERIFIED; NO N15 R2/RPHI≤0; COMBINED N15 MINIMA R2+.03703786674205,RPHI+.777532645768 POSITIVE; N15 WORSE THAN N9; N9 EXACT ALL-ORDER DP R2 MIN+.006290758767 UNCHANGED,MINRPHI+.464045191372 POSITIVE; W4 13909 NO LOWER/NEGATIVE; NO PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase30 final (submission present; status complete, selftest ALL_PHASE30_SELFTESTS_PASSED, PHASE30_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; hashes_sha256 2ff630ae2cf14e73247a408a66ee22a52ce60ec09dfa139ce426221251a53b10). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. n15 own audit: every evaluated n15 5D K size16807 all16806 nonzero hit{3,4},K∩D15={0},|K⊥|=7^10=282,475,249,D=K⊥∩{0,±1}^15 sizes363–507,Z/282475249=θ^-15,W^⊗15p=θ^-15 1 exact P15 u1 Gibbs/KKT face; H−L=10ln7−15lnθ=1.4701731768522608 positive; MITM split7+8 2187+6561=8748 offsets exact filter vs3^15=14,348,907. Own independent D-trie matches Pod E w2 minR2 K*⊕n9shear basis[[4,5,0,2,5,1,1,0,0,0,0,0,0,0,0],[5,3,4,5,5,6,6,1,1,0,0,0,0,0,0],[0,0,0,0,0,0,1,2,3,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,4,2,1,4,3,0],[0,0,0,0,0,0,0,0,0,4,3,1,1,0,2]]: Ksize16807,hitting,K∩D15 nonzero0,Dsize429,m=θ^-15,1.5399538219843263e−8,Ea4.571635513151602,target2.6920652008670856,Cfull.06435040206813684,Rfull+.051346895947340876,RJ−.041220690059...,R2+.037037866742,Rphi+.844626153262 positive. Direct sums additive≤1.4e−14: K6⊕n9shear D507,R2.196544231793,Rphi.845251625348,Rfull−.062171215949,RJ.084826196800; K*⊕n9shear D429,R2.037037866742,Rphi.844626153262,RJ−.041220690059,Rfull+.051346895947; K6⊕K6⊕line D507,R2.461758157141,Rphi.810130764072,Rfull−.049442790548,RJ.292548744887; K*⊕K*⊕line D363,R2.142745427039,Rphi.808879819899,RJ.040454971169,Rfull+.177593433246; line^5 R2.406256055,Rphi.762453300. Pod E w2 268 planes R2≤0 0,Rphi≤0 0,minR2+.037037866742054 at K*⊕n9shear; minRphi+.808879819899 at K*⊕K*⊕line; minRfull−.693963327863 at shear_lead_lead_20. w4 final311 shears/335 hits negative_R2=[],negative_Rphi=[]; minR2+.03703786674205345 same; overall n15 minRphi+.777532645768 at n12(K*+2lines)+line_sh26 (D363,R2.283953109013,Rfull+.177593433246). Combined n15 minima R2+.03703786674205,Rphi+.777532645768 positive; n15 worse than n9 R2+.006290758767/Rphi+.429682791149; n15 R2 below n12 .043910864 but no crossing below n9. n9 local opt: own exhaustive all9!=362880 orders via512-subset DP on baseline bestR2 K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] verifies minR2+.006290758767102833 at identity (no order lowers),minRphi+.4640451913723722 perm[6,1,0,2,3,4,5,7,8] positive (below baseline .516431575 above global n9 .429682791),minRJ−.020822570100,maxRJ.437852309,Rfull invariant+.003175784869;512 sign flips invariant. Pod S w2 162 edits/5184 hillclimb/300 multiedit no R2 improvement; w4 independent strong13909 bestR2 baseline,0 lower/0 negative,bestRphi+.429682791149 unchanged. No R2/Rphi≤0 counterexample; no all-n positivity proof; R2/Rphi positive tested only empirical/open; R_J/Rfull negative only relaxations; H−L positive; no H−L/TRMI/Theta counterexample; no all-n linear-gap proof; float64/high precision; searches nonexhaustive/no cert; no Theta bound. Carried Phase29 etc; n9/n12/n6 results; B1 etc; m4 product225 best/α[225,299] open; alpha(Q_H²)=21; alpha(C7^4)=108 never upper. No complete proof.
- **Evidence files:**
  - runs/phase30/pod_v_verify/c7-v-w1/submission.json
  - runs/phase30/pod_v_verify/c7-v-w1/README.md
  - runs/phase30/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - status complete;selftests PASS;hash2ff630ae...; n15 K16807 all16806 hit,D363–507,H−L+1.4701731768522608; w2 268 R2≤0 0,Rphi≤0 0,minR2+.037037866742054,minRphi+.808879819899,Rfull−.693963327863; w4 311 shears negative lists empty,minRphi+.777532645768; n9 all9! DP minR2+.006290758767102833 identity,minRphi+.4640451913723722 positive; no proof

### P30-CORR-REGISTER — Phase-30 corrections register

- **Pod/source:** V (phase30 corrections register)  |  **Verdict class:** **OPEN**  |  **Raw verdict:** CORRECTED/OPEN (N15 5D HITTING K EXACT P15 VERIFIED,H−L+1.4701731768522608; DIRECT SUMS POSITIVE R2/RPHI; NO R2≤0/RPHI≤0 AMONG N15 268 PLANES/311 SHEARS/335 HITS AND N9 LOCAL OPT; COMBINED N15 MINIMA R2+.03703786674205,RPHI+.777532645768 POSITIVE, WORSE THAN N9 .006290758767/.429682791149—NO CROSSING; N9 EXACT ALL9! ORDERS R2 MIN+.006290758767 UNCHANGED,MINRPHI+.464045191372 POSITIVE; W4 13909 NO LOWER/NEGATIVE,BESTRPHI+.429682791149; R_J−.041220690059/RFULL NEGATIVE ONLY RELAXATIONS; R2/RPHI POSITIVE EMPIRICAL/OPEN; NO H−L/THETA COUNTEREXAMPLE; NO PROOF) ; NO Θ(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-30 corrections: (a) n15 5D hitting K≤F7^15 verified: size16807, all16806 nonzero hit{3,4}, K∩D15={0},K⊂A15; |K⊥|=7^10=282,475,249; W^⊗15p=θ^-15 1; D sizes363–507; Z/282475249=θ^-15; MITM split7+8 offsets8748 exact filter; H−L=10ln7−15lnθ=1.4701731768522608 positive. Direct sums positive tensor-additive: K*⊕n9shear D429 R2.037037866742,Rphi.844626153262,RJ−.041220690059 NEGATIVE,Rfull+.051346895947; leadK6⊕n9shear D507 R2.196544231793,Rphi.845251625348,Rfull−.062171215949; K6⊕K6⊕line D507 R2.461758157141,Rphi.810130764072,Rfull−.049442790548; K*⊕K*⊕line D363 R2.142745427039,Rphi.808879819899,RJ.040454971169,Rfull+.177593433246; K6⊕K*⊕line D429 R2.302251792090,Rphi.809505291986,Rfull+.064075321349; line^5 R2=RJ=Rfull.406256055,Rphi.762453300. R_J/Rfull negative only relaxations; R2/Rphi positive all tested. (b) Pod E w2 expanded268 n15 planes (was56): any_R2≤0=false,any_Rphi≤0=false; minR2+.037037866742054 at direct K*⊕n9shear D429,Ea4.571635513152,target2.692065200867,Cfull.064350402068,Rfull+.051346895947,RJ−.041220690059,R2.037037866742,Rphi.844626153262; minRphi+.808879819899 at K*⊕K*⊕line D363,Ea4.305031078323,Cfull.066359705478,Rfull+.177593433246,RJ.040454971169,R2.142745427039; minRfull−.693963327863 at shear_lead_lead_20 Hcube795,Ea6.011025437648,Cfull.058093309617,Rfull−.693963327863,RJ.350152094095,R2.635855110650,Rphi.970192372933; negative_R2/Rphi lists empty. Pod E w4 final311 shears/335 hits: negative_R2=[],negative_Rphi=[]; minR2+.03703786674205345 same direct; overall n15 minRphi+.777532645768 at n12(K*+2lines)+line_sh26 basis[[4,2,1,4,3,0,0,0,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,1,2,3,0,0,0,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]] D363,Ea4.305031078323,target2.535071818666,Cfull.066359705478,Rfull+.177593433246,R2+.283953109013,Rphi+.777532645768. Combined n15 minima R2+.03703786674205,Rphi+.777532645768 positive; n15 R2 lower than n12 best .043910864 but still above n9 .006290758767; n15 Rphi>.7775 far above n9 Rphi min+.429682791149; no crossing below n9; n9 shear remains global tested R2 minimum across n6/n9/n12/n15. w5 PTC: text pass true/audit_complete true; but w3 reports verify_phase30_audit.json malformed strict JSON due leading-dot number .464045191372 at line23 (json.load JSONDecodeError); substance corroborated by independent DP; flag artifact text-only not certificate; valid phase30_audit.json baseline-only. (c) n9 LOCAL OPTIMIZATION: Pod S w1 exact exhaustive all9!=362880 orders via512-subset DP on baseline bestR2 K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: K343 all342 nonzero hit,D39,Z2.4159773526158603,Ea2.8012439555457,target1.64954781503681,Cfull.191527553174288,Rfull+.003175784869 order-invariant; **min R2+.006290758767102833 at identity order[0..8] (no order lowers baseline R2); min Rphi+.4640451913723722 at perm[6,1,0,2,3,4,5,7,8] positive (lower than baseline .516431574789 but above global n9 Rphi min+.429682791149 at other K); min RJ−.020822570100 baseline; max RJ+.437852308674**; random5000 orders same minima;512 independent sign flips invariant maxdiff0. w2 162 single-entry edits all rank3,41 hitting: best R2 remains baseline .006290758767; best single Rphi+.4770951150 (R2.194811174,RJ.121825993,Rfull−.059853781); best single Rfull−.107202747; R2 hillclimb5184 evals steps0;300 multiedit0 improvements; Rphi hillclimb best+.472840297436 positive (R2.213198690,RJ.126981558,Rfull−.124882544,D43)>w1 all-order+.464045>global n9+.429682791. w3 near-min: R2 margin from prefix cancellation target vs collision sum; random200 orders/Jensen gaps no lower; single-entry phi neighbors all above baseline R2. w4 independent strong search13909 tests(17.22s): bestR2 baseline .006290758767102833, lower_than_baseline_R2_count0, negative_R2_count0; bestRphi+.4296827911491303 unchanged prior n9 other-K candidate K[[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]] R2.261451488,RJ.202629573,Rfull−.047144443; no lower Rphi. Baseline strong local min R2; no R2/Rphi≤0; local/random coverage only not global over all K. (d) Pod S has NO n15 outputs/files; Pod E n15 not audited by Pod S w3; w4/w5 cover Pod E n15. Pod S root now present PHASE30_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER; Pod E root complete; Pod S w5 early passfalse pending w1/w2/w4 stale; w3 initial passfalse then text pass true but malformed JSON; substance independent DP. (e) Status: Phase30 dirs Pod E/S/V only,no A/L/T. Pod V all five submissions present/integrated: w1 status complete hash2ff630ae2cf14e73247a408a66ee22a52ce60ec09dfa139ce426221251a53b10,w2 8,w3 5,w4 6,w5 6; no Pod V pycache; Pod S binary npys flagged not ours. (f) R_J/Rfull negative n15 at K*⊕n9shear RJ−.041220690059,leadK6⊕n9shear Rfull−.062171215949,K6⊕K6⊕line−.049442790548,minRfull−.693963327863 w2; only relaxations killed; R2/Rphi positive all tested; H−L n15+1.4701731768522608,n9+.882103906111357 positive; no H−L/TRMI/Theta counterexample; no all-n R2/Rphi≥cn proof/all-n linear-gap proof; float64/high precision only; no exhaustive n15 classification/exact cert. (g) Carried: n9 R2+.006290758767,Rphi+.429682791149 positive; n12 combined minima R2+.04391086445084013,Rphi+.5738991436263481 positive; n6 K/K*; Phase26 universal arbitrary-p superadditivity refuted reliable E examples; arbitrary nonface negative RJ valid saved H−L positive; w2 phase26 missing r_x invalid; Pod S witnesses suspect; equality partial crystals excluded P_n; iteration nonnegativity only. Phase25 P2 higher-degree no cert; level1 numeric infeasible no Gram/dual; module2 timeout; d5 LP no output; Hessian evidence only; no Q<0. Phase24 B1 min.1703205175864 no B1≤0; exact p2; Phase23 exact p2/Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/Rphi valid upper bounds; positivity Rfull/RJ false n6/n9/n12/n15; cH corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase30 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Θ(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof. W1 FINAL EXACT DIRECT-SUM RECOMPUTE IMPROVES n15 MINIMA: best n15 R2=+.028246190992524234 at n6bestR2⊕n9shear (K16807 hitting,D429,m=θ^-15,Ea4.571635513151602,target2.6920652008670856,Cfull.06435040206813684,Rfull+.051346895947340876,RJ−.01814518814355326,R2+.028246190992524234,Rphi+.8438536249839896; equals n6 min R2 .021955432225420513+n9 shear .006290758767102833; E w3 printed .028246190967 differs~2.5e−11 due rounded factor; w1 own exact above); best n15 Rphi=+.7263898065799976 at n12bestRphi⊕line (K16807 hitting,D423,m=θ^-15,Ea4.576529394707505,target2.6949470247123837,Cfull.06529130629110999,Rfull+.03394936174938046,RJ+.3534536905726049,R2+.4298510834396949,Rphi+.7263898065799976; equals n12 best Rphi .5738991436263481+line Rphi .15249066295365; E w3 printed .726389803626 differs~3e−9 due rounded line; w1 own exact above). Both improve Pod E w2 .037037866742/.808879819899 and w4 .777532646 but remain positive and worse than n9 minima .006290758767/.429682791149; no crossing. w1 148 files manifest2ff630ae2cf14e73247a408a66ee22a52ce60ec09dfa139ce426221251a53b10 144 files.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_s_spectral/PHASE30_RESULTS.md
  - runs/phase30/pod_v_verify/c7-v-w1/submission.json
  - runs/phase30/pod_v_verify/c7-v-w2/submission.json
  - runs/phase30/pod_v_verify/c7-v-w3/submission.json
  - runs/phase30/pod_v_verify/c7-v-w4/submission.json
  - runs/phase30/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - n15 K16807 all16806 hit,D363–507,H−L+1.4701731768522608; Pod E w2 268 R2≤0 0,Rphi≤0 0,minR2+.037037866742054,minRphi+.808879819899,Rfull min−.693963327863; w4 311 shears minRphi+.777532645768,negative lists empty; n9 all9! DP minR2+.006290758767102833 identity,minRphi+.4640451913723722 positive,minRJ−.020822570100,Rfull invariant+.003175784869; w4 13909 bestR2 baseline,0 lower/0 negative,bestRphi+.429682791149; w5 verify malformed JSON flagged; no proof

### P30-W2-268-N15-SCAN — w2 n15 scan 268 hitting 5D K≤F7^15 (8 direct: lead/K*×n9shear both orders + lead/K*×lead/K*×line3;160 random triangular shears n9shear⊕K6/K*;100 shears K6⊕K6⊕line; D363–507): any_R2_le_0 false,any_Rphi_le_0 false; min R2 +.037037866742 at direct K*⊕n9shear D429 (Rphi .8446261533,RJ−.0412206901,Rfull .0513468959); min Rphi +.808879819899 at K*⊕K*⊕line; minRJ−.041220690059; minRfull−.693963327863 at shear_lead_lead_20; finite nonexhaustive; no R2/Rphi≤0

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w2 phase30 n15 scan: **268 hitting 5D subspaces K≤F7^15** (8 direct-sum bases lead/K*×n9shear both orders and lead/K*×lead/K*×line3; 160 random triangular shears of n9shear⊕K6/K*;100 random shears of K6⊕K6⊕line; D sizes363–795; meets rank5/hitting all16806 nonzero k). `any_R2_le_0=false`,`any_Rphi_le_0=false`. **Min R2 +.037037866742** at direct K*⊕n9shear D429, Rphi .8446261533,R_J−.041220690059,R_full .051346895947,=K* R2 .030747108+n9shear .006290759. **Min Rphi +.808879819899** at direct K*⊕K*⊕line D363 (R2 .1427454270). Min R_J−.041220690059 (K*⊕n9shear); min R_full−.693963327863 at shear_lead_lead_20 (R2 .63585511,Rphi .97019237,RJ .35015209 positive). All R2/Rphi positive in finite scan; R_J/Rfull negatives allowed relaxations. H−L n15=10ln7−15lnθ=1.470173176852>0. No R2/Rphi≤0; no uniform proof; no H−L counterexample; no Θ; full greedy F7^5 column-cover search not completed.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_e_entropy/members/c7-e-w2/outputs/01_n15_hitting_search.json
  - runs/phase30/pod_e_entropy/members/c7-e-w4/outputs/hitting5d_n15.json
- **Laws checked:**
  - Hitting 5D K≤F7^15⇒K⊂A15⇒uniform K⊥ P15 exact Wp=θ^-15 1 size7^10=282475249; D=K⊥∩{0,±1}^15 weights W_d=u^wt,Z,D-trie computes R2/Rphi/RJ/Rfull
  - w2 268 rows: any R2/Rphi≤0 false; minR2 .037037866742 direct K*⊕n9shear, minRphi .808879819899 K*⊕K*⊕line; minRJ−.04122069, minRfull−.69396333; finite nonexhaustive
  - R_J/Rfull negatives allowed; only R2/Rphi live; no R2/Rphi≤0; no proof/no Θ
- **Exact checks / receipts:**
  - w2 268 planes any_R2_le_0 False,any_Rphi_le_0 False; minR2 direct_kstar_n9n6 .03703786674205434,Rphi .8446261532617743,RJ−.0412206900594287,Rfull .0513468959473409; minRphi direct_kstar_kstar_line .8088798198991873,R2 .14274542703855486; minRfull shear_lead_lead_20 −.6939633278634596,R2 .635855,Rphi .970192
  - w2 minR2=K* .030747108+n9shear .006290759; minRphi=2*K* .656389157+line .152490663=.808879820; direct sums positive; n15 best .0370378667>.00629076 R2 min; .80887982>.42968279 Rphi min
  - H−L 10ln7−15lnθ1.470173176852; no R2/Rphi≤0; R_J/Rfull negative allowed
- **Proof gaps:**
  - Finite nonexhaustive n15 scan; R2/Rphi positive tested only; R_J/Rfull negative allowed; no R2/Rphi≤0 or H−L counterexample; no uniform proof/no Θ.
- **Prior-art note:**
  - Phase30 w2; MY receipt700
- **Notes:**
  - 268 n15 scan no R2/Rphi≤0; minR2 .0370379 direct K*⊕n9shear; minRphi .80888 w2.

### P30-W4-311-SHEARS-MIN-RPHI — w4 independent n15: 311 shears evaluated,335 hits,320 rows; negative_R2/Rphi empty; min R2 +.03703786674205345 at K*+n9best D429 (Rphi .844626153262,Rfull .051346895947); overall n15 min Rphi +.7775326457677765 at n12(K*+2lines)+line_sh26 D363,R2 .283953109013,Rfull .177593433246,Ea4.30503107832,target2.535071818666,Cfull .066359705478; my receipt700 verifies both; no R2/Rphi≤0; no n15 beat n9

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w4 independent phase30 n15: **311 shears evaluated,335 hits,320 rows**; `negative_R2=[]`,`negative_Rphi=[]`; all rows R2/Rphi positive. **Min R2 +.03703786674205345 at K*+n9best** (D429,Rphi .8446261532617716,R_full .051346895947; consistent w2 and tensor additivity K* .030747108+n9shear .006290759). **Overall n15 min Rphi +.7775326457677765 at n12(K*+2lines)+line_sh26** (basis rows K* first6, line(1,2,3) at coords6-8, line at9-11, line at12-14 with shear entry coord12? basis [[4,2,1,4,3,0,0,...],[4,3,1,1,0,2,0,...],[0,0,0,0,0,0,1,2,3,0,0,0,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]; D363,Ea4.30503107832,target2.535071818666,Cfull .066359705478,R2 .283953109013 positive,R_J .206744110579,Rfull .177593433246). **My independent receipt700** reproduces both planes: hit true; K*+n9shear D429 R2 .0370378667421,Rphi .844626153262,RJ−.0412206900594,Rfull .0513468959473; w4 minRphi D363 R2 .283953109013,Rphi .7775326457678,RJ .206744110579,Rfull .177593433246; H−L=10ln7−15lnθ=1.47017317685226. No n15 value beats n9 shear minima R2 .006290758767/Rphi .429682791149; n15 best R2 .037037867>.00629076; best Rphi .777532646>.42968279. No R2/Rphi≤0; finite search; no uniform proof/no H−L counterexample/no Θ.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_e_entropy/members/c7-e-w4/outputs/hitting5d_n15.json
  - runs/phase30/pod_e_entropy/members/c7-e-w2/outputs/01_n15_hitting_search.json
- **Laws checked:**
  - w4 n15 hitting 5D all nonzero; D=K⊥ short; D-trie exact R2/Rphi/RJ/Rfull; MITM 7+8 D enumeration
  - w4 311 shears/335 hits/320 rows; negative lists empty; minR2 K*+n9best D429 .037037866742; minRphi n12(K*+2lines)+line_sh26 D363 .777532645768; receipt700 verifies both
  - n15 best > n9 .00629076/.42968279; no R2/Rphi≤0; no proof/no Θ
- **Exact checks / receipts:**
  - MY receipt700 K*+n9shear hit true,D429,Z4.349988393135242,Ea4.5716355131516,target2.69206520086709,Cfull .0643504020681368,R2 .0370378667420548,Rphi .844626153261773,RJ−.0412206900594323,Rfull .0513468959473409,H−L1.47017317685226
  - MY receipt700 w4 minRphi n12(K*+2lines)+line_sh26 hit true,D363,Ea4.30503107832296,target2.53507181866627,Cfull .0663597054782427,R2 .283953109013167,Rphi .777532645767777,RJ .206744110579014,Rfull .177593433245747,H−L1.47017317685226
  - root/w4 min values match receipt; w4 JSON rows R2<=0 0,Rphi<=0 0,minR2 .03703786674205345,minRphi .7775326457677765; no n15 beat n9
- **Proof gaps:**
  - Finite n15 shears/search only; R2/Rphi positive empirical only; R_J/Rfull negatives allowed; no R2/Rphi≤0/H−L counterexample; no uniform proof/no Θ.
- **Prior-art note:**
  - Phase30 w4/w2; MY receipt700
- **Notes:**
  - w4 311 shears; minR2 .037037867 K*+n9best, minRphi .777532646 w4 twist; receipt700 verified.

### P30-INDEPENDENT-N15-DTRIE-MINIMA — Independent n15 MITM D-trie receipt700 verifies w4/w2 minima and H−L: K*+n9shear hit true,D429,R2 .0370378667421,Rphi .844626153262,RJ−.0412206900594,Rfull .0513468959473; w4 n12(K*+2lines)+line_sh26 hit true,D363,R2 .283953109013,Rphi .7775326457678,RJ .206744110579,Rfull .177593433246; Ea/target/Cfull match; H−L=10ln7−15lnθ=1.470173176852; no R2/Rphi≤0

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** My independent MITM n15 D-trie receipt outputs/700_n15_dtrie_check.txt (7+8 split over {0,±1}^15, 3^7+3^8=8748 halves matched by5 syndromes for D=K⊥∩short; normalized trie collision DP; verified probability propagation) reproduces both n15 extremes. **K*+n9shear**: hit true all16806 nonzero,D429,Z4.34998839314,m=θ^-15; Ea4.5716355131516,target2.6920652008671,Cfull .0643504020681; EC [.734697064,.737684887,.692842833,.958264332,1,1,.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]; **R_J=−.0412206900594,R2=.0370378667421,R_phi=.844626153262,R_full=.0513468959473**. **w4 minRphi n12(K*+2lines)+line_sh26** basis from w4: hit true,D363,Z4.34998839314,Ea4.305031078323,target2.5350718186663,Cfull .0663597054782; EC [.734697064,.737684887,.692842833,.958264332,1,1,.556706434,.591846535,.924794925,.587847183,1,1,1,1,1]; **R_J=.206744110579,R2=.283953109013,R_phi=.777532645768,R_full=.177593433246**. H−L=10ln7−15lnθ=1.47017317685226. Matches w1/w2/w4/w5 to ~1e−12. No R2/Rphi≤0. R_J/Rfull negative at K*+n9shear allowed; only R2/Rphi live; no proof; no H−L counterexample; no Θ.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/members/c7-e-w4/outputs/hitting5d_n15.json
  - runs/phase30/pod_e_entropy/members/c7-e-w2/outputs/01_n15_hitting_search.json
  - runs/phase30/pod_e_entropy/members/c7-e-w1/outputs/trie15.json
- **Laws checked:**
  - K 5D hitting{3,4} all16806 nonzero; D short K⊥ via MITM; D-trie exact R2/Rphi/RJ/Rfull; H−L=10ln7−15lnθ
  - receipt700 K*+n9shear R2 .0370378667421,Rphi .844626153262,RJ−.0412206900594,Rfull .0513468959473,D429; w4 twist R2 .283953109013,Rphi .7775326457678,RJ .206744110579,Rfull .177593433246,D363
  - matches w1/w2/w4/w5; no R2/Rphi≤0; finite tested; no proof/no Θ
- **Exact checks / receipts:**
  - MY receipt700 K*+n9shear: D429,Z4.349988393135242,Ea4.5716355131516,target2.69206520086709,Cfull .0643504020681368,RJ−.0412206900594323,R2 .0370378667420548,Rphi .844626153261773,Rfull .0513468959473409,H−L1.47017317685226
  - MY receipt700 w4 twist: D363,Z4.349988393135242,Ea4.30503107832296,target2.53507181866627,Cfull .0663597054782427,RJ .206744110579014,R2 .283953109013167,Rphi .777532645767777,Rfull .177593433245747,H−L1.47017317685226
  - all hit true; match w2/w4/w1/w5 ~1e−12; no R2/Rphi≤0
- **Proof gaps:**
  - Saved extremes and direct n15 verified; finite tested planes only; R2/Rphi positive empirical; R_J/Rfull negative allowed; no R2/Rphi≤0 counterexample; no uniform proof/no Θ.
- **Prior-art note:**
  - Phase30 w1/w2/w4/w5; MY receipt700
- **Notes:**
  - Receipt700 confirms w2/w4 extrema and H−L; no R2/Rphi≤0.

### P30-DIRECT-SUMS-THEORY-HL-N9-BASELINES — n15 direct sums verified additive w1/w5: K6⊕n9shear D507 R2 .196544231793,Rphi .845251625348,RJ .084826196800,Rfull−.062171215949; K*⊕n9shear D429 .037037866742/.844626153262/−.041220690059/.051346895947; K6⊕K6⊕L3 D507 .461758157141/.810130764072/.292548744887/−.049442790548; K*⊕K*⊕L3 D363 .142745427039/.808879819899/.040454971169/.177593433246; H−L10ln7−15lnθ1.470173176852; w5 PASS3/3 (direct sums,H−L,inventory); n9 baseline .006290758767/.516431575/RJ−.020822570/Rfull .003175785; n9 Rphi min .429682791149; w3 PG(4,7)2801 points/16806 vectors; n15 no beat n9; R_J/Rfull negative allowed; only R2/Rphi live; no proof

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** w1/w5 n15 direct sums verified additive: **K6⊕n9shear** D507 R2 .196544231793,Rphi .845251625348,R_J .084826196800,Rfull−.062171215949; **K*⊕n9shear** D429 R2 .037037866742,Rphi .844626153262,R_J−.041220690059,Rfull .051346895947; **K6⊕K6⊕L3** D507 R2 .461758157141,Rphi .810130764072,R_J .292548744887,Rfull−.049442790548; **K*⊕K*⊕L3** D363 R2 .142745427039,Rphi .808879819899,R_J .040454971169,Rfull .177593433246; H^5 line^5 D243 R2 .406256055443/Rphi .762453314768. H−L n15=ln7^10−15lnθ=10ln7−15lnθ=1.470173176852 positive; n12 1.176138541482,n9 .882103906111. w5 PTC report PASS3/3 (n15.direct_sums_D_trie;bound.HminusL_n15;audit.phase30_inventory), docs present; independently verified direct sums and n9 shear baseline R2 .006290758767,Rphi .516431574789,RJ−.020822570,Rfull .003175785; n9 Rphi min .429682791149. w3 theory: 5D hitting K≤F7^15⇔PG(4,7) 2801 points/16806 nonzero vectors; coordinate values cover3 classes F7*/±; ⇔K∩{0,±1,±2}^15={0}; ⇔18 affine hyperplanes ℓ_i=±3 cover K\{0}; triangular upper-block shears preserve hitting. n15 best R2 saved .0370378667>n9 .00629076; best Rphi .777532646>n9 .429682791149; no n15 beat n9; R_J/Rfull negative n15 allowed; only R2/Rphi live; no R2/Rphi≤0; no uniform proof; no H−L/TRMI counterexample; no Θ.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/members/c7-e-w1/outputs/trie15.json
  - runs/phase30/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase30_report.txt
  - runs/phase30/pod_e_entropy/members/c7-e-w3/outputs/01_n15_theory.json
- **Laws checked:**
  - Direct sum tensor additivity R2/Rphi/RJ/Rfull; D Cartesian products sizes507/429/507/363/243; H−L n15=10ln7−15lnθ
  - w5 independent direct sums match w1; n9 shear baseline verified; w3 PG(4,7)2801/16806 theory; n15 no beat n9
  - R_J/Rfull negative allowed; only R2/Rphi live; no R2/Rphi≤0; no proof/no H−L counterexample/no Θ
- **Exact checks / receipts:**
  - w5 PASS3/3: K6⊕n9shear R2 .196544231793,Rphi .845251625348;K*⊕n9shear .037037866742/.844626153262;K6⊕K6⊕L3 .461758157141/.810130764072;K*⊕K*⊕L3 .142745427039/.808879819899;H^5 .406256055443/.762453314768; n9 baseline .006290758767/.516431574789; H−L1.470173176852
  - MY receipt700 independently matches K*⊕n9shear direct D429 R2 .0370378667421,Rphi .844626153262,RJ−.0412206900594,Rfull .0513468959473; w1 trie15 direct sums values match
  - w3 PG(4,7)2801/16806; n15 best .0370378667>.00629076; bestRphi .777532646>.42968279; H−L positive; no Θ
- **Proof gaps:**
  - Direct sums/theory/H−L baseline verified; finite searches positive only; n15 no beat n9; no uniform R2/Rphi proof/no R2/Rphi≤0 counterexample; no H−L counterexample; no Θ.
- **Prior-art note:**
  - Phase30 w1/w3/w5; Phase29 Pod S n9 shear
- **Notes:**
  - Direct sums verified; H−L n15 positive; n15 no beat n9; R2/Rphi tested only.

### P30-N9-LOCAL-OPT-NO-IMPROVEMENT-NO-NEGATIVE — Pod S phase30 n9 local optimization (role focus): w4 independent strong search tested13909,negative_R2_count0,lower_than_baseline_R2_count0,best_R2 remains baseline .006290758767102833,best_Rphi .429682791149; w1 exact all9! order DP min R2 same .006290758767,min order Rphi .464045; w2 300 multiedit trials improvements0,bestR2 same; no n9 R2 below .00629076,no R2/Rphi≤0; n9 R2 minimum remains .006290758767; data inspected not independently rerun; no proof/no counterexample

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Role-focus n9 local optimization (Pod S phase30, not Pod E root): Pod S w4 `01_strong_search.json`: tested13909 candidates (shears random/hillclimb, permutations, full entry/swaps/row-op SA; row-normalized n9 evaluator), **negative_R2_count=0, lower_than_baseline_R2_count=0, best_R2=baseline .006290758767102833** (K rows [(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)],A_size39,Z2.415977,Cfull .191527553,Rfull .003175785,RJ−.020822570,R2 .006290758767,Rphi .516431574789); **best_Rphi=.4296827911491303** at rows [(0,2,4,0,1,0,6,1,3),(6,3,2,4,4,2,2,2,4),(0,0,0,0,0,0,1,2,3)] A41,Z2.415977,Cfull .189889019,E2.901287858,Rfull−.047144443,RJ .202629573,R2 .261451488,Rphi .429682791149; no R2 lower/no negative. Pod S w1 exact DP all9! orders: min R2 baseline .006290758767 (perm[0..8]); min order Rphi .464045191>global .429682791; w2 row edits: 162 single entry rank3,41 hitting, best R2 same; 300 multiedit trials improvements0,bestR2 baseline; best_Rphi_hill .429682791; no n9 R2 below baseline/no R2/Rphi≤0. **n9 R2 minimum remains .006290758767; n9 Rphi minimum .429682791149.** Data inspected by me, not independently rerun (Pod S scope); no proof; no counterexample; n15 best .037037867>.00629076 still no n15 beat n9. Only R2/Rphi live; no H−L/TRMI counterexample; no Θ.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/../pod_s_spectral/w4_independent_opt/outputs/01_strong_search.json
  - runs/phase30/pod_e_entropy/../pod_s_spectral/w1_perm_exhaust/outputs/01_perm_exhaustive_dp.json
  - runs/phase30/pod_e_entropy/../pod_s_spectral/w2_row_edits/outputs/03_summary.json
- **Laws checked:**
  - n9 local candidates hitting rank3; D-trie/row-normalized evaluator; baseline verified w5; 13909 tested no R2 below baseline/no negative
  - best_Rphi .429682791149 remains n9 Rphi min; w1 all9! order DP minR2 baseline; w2 multiedit no improvement
  - n9 R2 global tested min .006290758767; no R2/Rphi≤0; data inspection only; no proof/no Θ
- **Exact checks / receipts:**
  - Pod S w4 tested13909,negative_R2_count0,lower_than_baseline_R2_count0,best_R2 .006290758767102833,best_Rphi .4296827911491303; bestRphi R2 .261451487651,RJ .202629573138,Rfull−.047144442521
  - Pod S w1 exact_dp min_R2 .006290758767102833 perm[0..8]; min_Rphi order .464045191372> .429682791149; Pod S w2 multiedit trials300 improvements0 bestR2 same; single162 rank3,hitting41,bestR2 same
  - n9 baseline .006290758767105 verified w5 phase30; no lower/no negative; n15 best .037037867>.00629076; no proof/Θ
- **Proof gaps:**
  - Finite n9 local searches (13909 + all orders DP + row edits) only; no R2 lower/no negative found; data inspected not independently rerun; no uniform proof/no H−L counterexample; no Θ.
- **Prior-art note:**
  - Phase30 Pod S w1/w2/w4; Phase29 Pod S n9 shear
- **Notes:**
  - n9 local optimization no R2 lower/no negative; baseline .00629076 remains n9 R2 min; not independently rerun.

### P30-NO-R2-RPHI-NEGATIVE-OR-PROOF-CONDITIONAL — No n15 R2≤0 or R_phi≤0 found: w2 268 all positive (minR2 .0370378667 K*⊕n9shear,minRphi .80887982 K*⊕K*⊕line), w4 311 shears/335 hits/320 rows positive (minR2 .0370378667 K*+n9best,minRphi .7775326458 w4 twist), direct sums/H^5 positive; n15 best R2 .037037867>.00629076, bestRphi .777532646>.429682791; n15 no beat n9; n9 local13909 no lower/no negative; R_J/Rfull already dead P6/n9 (n15 negatives allowed); only R2/Rphi live; no uniform proof; no H−L/TRMI counterexample; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No R2≤0 or R_phi≤0 found among n15 5D hitting subspaces: w2 268 planes all positive (minR2 .037037866742 direct K*⊕n9shear; minRphi .808879819899 direct K*⊕K*⊕line; R_J/Rfull negatives exist); w4 311 shears/335 hits/320 rows all positive (minR2 .037037866742 K*+n9best; overall minRphi .777532645768 w4 twist D363; negative_R2/Rphi empty); w1/w5 direct sums positive; my receipt700 verifies extrema. n15 best R2 .037037867>n9 shear .00629076; best Rphi .777532646>n9 .429682791149; n15 no beat n9. Pod S n9 local optimization 13909 tested no lower R2/no negative; n9 R2 min remains .006290758767; n9 Rphi min .429682791149. R_J/Rfull positivity already refuted P6/n9 (n15 K*+n9shear R_J−.04122069,K6+n9shear Rfull−.062171 etc allowed); only R2/Rphi live; both positive tested only; no R2/Rphi≤0 counterexample. Missing uniform R2≥cn or Rphi≥cn proof or R2/Rphi≤0 crystal; no H−L/TRMI counterexample; conditional only uniform R2/Rphi≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; corridor unchanged; no invalid support-E L.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_e_entropy/LEDGER.md
  - runs/phase30/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - n15 5D hitting K P15 exact; D-trie R2/Rphi; all tested positive; no R2/Rphi≤0
  - n15 best R2 .037037867>.00629076; bestRphi .777532646>.429682791; n15 no beat n9; n9 local no lower
  - R_J/Rfull negative allowed; only R2/Rphi live; no uniform proof/no counterexample; no H−L/TRMI counterexample; conditional only; no Θ
- **Exact checks / receipts:**
  - w2 268 any R2/Rphi≤0 false; w4 rows R2≤0 0,Rphi≤0 0,negative lists empty; direct sums positive; receipt700 matches minR2 .037037866742,K*+n9shear; minRphi .777532645768 w4 twist; H−L1.470173176852
  - n15 best .037037867>.00629076; bestRphi .777532646>.429682791; n9 local13909 no lower/no negative; n9 minR2 .006290758767
  - H−L n15 1.470173176852,n9 .882103906111 positive; R_J/Rfull negatives allowed; no R2/Rphi≤0; no H−L counterexample; K1 gap .000491897; no unconditional Θ
- **Proof gaps:**
  - No R2/Rphi≤0 counterexample in finite n15/n9 scans; no uniform R2/Rphi proof; R_J/Rfull already dead; n15 no beat n9; no H−L/TRMI counterexample; no Θ.
- **Prior-art note:**
  - Phase30 w1-w5/Pod S; MY receipt700
- **Notes:**
  - n15 no R2/Rphi≤0/no beat n9; n9 local no lower; only R2/Rphi live; conditional only.

### P30-ROOT-DOCS-AUDIT-W5-STALE — Root Pod E phase30 honest main: w2 268 n15 scan no R2/Rphi≤0,minR2 .0370378667 K*⊕n9shear,minRphi .80887982; w4 311 shears minR2 .0370378667/minRphi .7775326458 w4 twist; direct sums/H−L verified; w3/w4 positive; n15 no beat n9; only R2/Rphi live; no proof/no H−L counterexample/no Θ; residual w5 report conclusion stale says w4 only log no JSON while w5 README/root/ledger claim w4 audited (receipt700 independently verifies w4 extrema); minor

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E phase30 docs honest main: **w2 268 n15 5D hitting scan** all R2/Rphi positive, minR2 .037037866742 direct K*⊕n9shear D429,minRphi .808879819899 direct K*⊕K*⊕line D363,RJ≤0/minRfull−.693963327863 shear_lead_lead_20; **w4 311 shears evaluated,335 hits,320 rows**, all R2/Rphi positive,minR2 .03703786674205345 K*+n9best D429,overall minRphi .7775326457677765 w4 twist n12(K*+2lines)+line_sh26 D363,R2 .283953109013,Rfull .177593433246; w1/w5 direct sums additive≤1.4e−14; H−L n15=10ln7−15lnθ=1.470173176852; w3 PG(4,7)2801 points/16806 vectors; w5 PASS3/3 docs present; n15 best R2 .037037867>n9 .00629076; bestRphi .777532646>n9 .429682791149; n15 no beat n9; R_J/Rfull negative allowed; only R2/Rphi live; no R2/Rphi≤0; no uniform proof; no H−L/TRMI counterexample; no Θ; corridor unchanged. My receipt700 independently verifies the two n15 extremes (K*+n9shear R2 .0370378667421/Rphi .844626153262/RJ−.0412206900594/Rfull .0513468959473; w4 twist R2 .283953109013/Rphi .777532645768/RJ .206744110579/Rfull .177593433246) and H−L1.470173176852. **Residual:** (i) w5 output report conclusion still says 'w4 only log no JSON' at harness run, while w5 README and root POD_REPORT/LEDGER A1 say w5 audited w4 311 shears/minRphi .777532645768; report should be refreshed or root qualify w5 report audited only w1-w3/direct sums/H−L and our receipt700 plus w5 README cover w4; w5 README claims w4 audit values match ours; no impact values. (ii) Pod S n9 local optimization 13909 tested no lower R2/no negative is relevant role-focus; data inspected not independently rerun; n9 R2 min remains .006290758767; n15 no beat n9. (iii) n15 finite nonexhaustive; full greedy F7^5 column-cover search not completed; no proof overclaim otherwise; no other entropy claims; Pod A absent.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_e_entropy/POD_REPORT.md
  - runs/phase30/pod_e_entropy/LEDGER.md
  - runs/phase30/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase30_report.txt
- **Laws checked:**
  - Root w2 268/w4 311/minima/direct sums/H−L/no R2/Rphi≤0/no proof/no Θ match w1/w2/w3/w4/w5 and MY receipt700
  - w5 report stale 'w4 only log' vs README/root audit claim; receipt700 independently verifies w4 extrema; n9 local no lower/no negative; finite nonexhaustive
  - n15 no beat n9; only R2/Rphi live; no R2/Rphi≤0; no H−L counterexample; no Θ
- **Exact checks / receipts:**
  - MY receipt700 matches root/w4/w2 extrema K*+n9shear R2 .0370378667421,Rphi .844626153262,RJ−.0412206900594; w4 twist R2 .283953109013,Rphi .777532645768,RJ .206744110579,Rfull .177593433246; H−L1.47017317685226
  - w2 268 any_R2/Rphi≤0 false; w4 311 shears/335 hits/320 rows negative lists empty,minR2 .03703786674205345,minRphi .7775326457677765; root values match
  - w5 PASS3/3 direct sums/H−L/inventory; report stale w4 only log vs README/root; receipt700 verifies; Pod S n9 local13909 no lower/no negative; no proof/Θ
- **Proof gaps:**
  - Root honest main; w5 report stale w4 scope vs README/root; Pod S n9 local not independently rerun; n15 finite/nonexhaustive; no R2/Rphi≤0 counterexample; no uniform R2/Rphi proof; no H−L counterexample; no Θ.
- **Prior-art note:**
  - Pod E phase30 roots/w1-w5; MY receipt700
- **Notes:**
  - Root honest main; w5 report stale w4 line; receipt700 verifies w4 extrema; n9 local no lower.

### P30-PRIOR-NO-SOLUTION-THETA — No complete proof/counterexample for Θ(C7); no uniform R2/Rphi/B2/B1/R_full/Rrep≥cn/true entropy gap/weak TRMI; R_J and R_full positivity already refuted P6/n9; R2/Rphi positive all tested n6/n9/n12/n15; no R2/Rphi≤0; n9 shear R2 .006290758767 remains global tested R2 min; n15 no beat; Pod S n9 local13909 no lower/no negative; H−L positive; prior phase29/28/27/26/25/24/23/22/21/20/19/18/16/15/14/CE/FW/alpha/K1 unchanged; α(C7⁴)=108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof/counterexample for Θ(C7) in phase30; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R2/Rphi/B2/B1/Rfull/Rrep uniform positivity, Λ lower bound all unproved; no H−L/TRMI counterexample. R_J/Rfull positivity already refuted on u1 face P6/n9 hitting crystals; n15 direct K*+n9shear R_J−.041220690059 (R2 .037037866742,Rphi .844626153262 positive), K6+n9shear Rfull−.062171215949 (R2 .196544231793,Rphi .845251625348 positive), K6+K6+L3 Rfull−.049442790548, min n15 Rfull−.693963327863 at shear lead lead (R2 .635855,Rphi .970192 positive); allowed relaxations only. R2/Rphi positive all tested: n9 shear R2 .006290758767,Rphi .516431574789; n9 Rphi min .429682791149; n6 min R2 .021955432/Rphi .296847404; n12 Pod S best R2 .043910864451(order-min K*⊕K*),best Rphi .573899143625; Pod E w2 712 min R2 .061494216/minRphi .616071423; n15 w2 268 w4 311 shears all positive,minR2 .037037866742 direct K*+n9shear,minRphi .777532645768 w4 twist; n15 no beat n9; n9 local Pod S 13909 tested no lower R2/no negative; n9 R2 min remains .006290758767; no R2/Rphi≤0; only R2/Rphi/true gap live; no uniform proof. Prior: phase29 n12 no beat n9,w5 audit limited initial; phase28 n9 scan5064 no R2/Rphi≤0,Pod S n9 shear .00629076; phase27 P6 lead Rfull−.065347/K* R_J−.020398 refuted positivity/R2/Rphi positive; phase26 universal arbitrary-p R_J superadditivity false (w3Δ−.08024065,w1Δ−.118545,w4Δ−.010134),arbitrary off-face R_J negative,w2 invalid row mass; phase25 slice-face false/H crystals/no X-slice identity/naive gaps negative/no amortized; phase24 B1 positive wider P2 min .1703205/no proof; phase23 exact p2/no below-p2; phase22 B2 valid mean-only min H .04705074; variance K2 only R2 not R_J; phase21 full586 Handelman numeric only/Farkas verified no exact/SOS/Q<0/degree4; phase20 finite-DAG Bellman equivalence/cH stands after ccap double-p_y retraction; phase19 V=1 false; phase18 Rfull valid/RJ valid; phase16 E Z identity false actual Rrep positive; phase15 support refuted global H×H; phase14; CE/FW refuted; finite alpha closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; K1 gap .000491897; never use108 upper.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_e_entropy/LEDGER.md
  - runs/phase30/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No uniform R2/Rphi/B2/B1/Rfull/Rrep proof; R_J/Rfull positivity refuted P6/n9; R2/Rphi positive tested only n6/n9/n12/n15; no R2/Rphi≤0; no H−L/TRMI counterexample; no Θ
  - n15 no beat n9; n9 local no lower/no negative; only R2/Rphi live; prior corrections/finite alpha unchanged; alpha108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - n15 w2 268/w4 311 no R2/Rphi≤0,minR2 .037037866742,minRphi .777532645768; n12 best .043910864451/.573899143625; n9 minR2 .006290758767/minRphi .429682791149; n6 min .021955432/.296847404; receipt700 matches n15 extrema
  - R_J/Rfull negative n15/n12/n9/P6 allowed; H−L n15 1.470173176852,n12 1.176138541482,n9 .882103906111,n6 .58806927 positive; no R2/Rphi≤0; no H−L counterexample
  - K1 gap .000491897; conditional β≈.02258; no unconditional Θ; alpha authority108..112 Lean114; alpha108 never upper
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/R2/Rphi/B2/B1/Rfull/Rrep unproved; R_J/Rfull positivity dead P6/n9; R2/Rphi positive tested only; no R2/Rphi≤0 or H−L counterexample; n15 no beat n9; rho/bounds no Θ; no unconditional bound.
- **Prior-art note:**
  - Phase7–29; Phase30
- **Notes:**
  - No solution; only R2/Rphi live; n15/n9 local positive/no beat; no proof/counterexample for Θ.

### P30-K1 — Exact n9 baseline K coordinate-order DP over all9! orders for R2/R_phi/R_J min/max.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT ORDER DP / R2 R_PHI POSITIVE  |  **Auditor:** c7-v-w3
- **Claim:** Exact n9 baseline K coordinate-order DP over all9! orders for R2/R_phi/R_J min/max.

### P30-K2 — n9 row edits/hillclimb/Rphi local search.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LOCAL SEARCH / R2 R_PHI POSITIVE  |  **Auditor:** c7-v-w3
- **Claim:** n9 row edits/hillclimb/Rphi local search.

### P30-K3 — Independent n9 strong search for R2/Rphi counterexample/minima.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID SAMPLED SEARCH / NO R2-R_PHI COUNTEREXAMPLE  |  **Auditor:** c7-v-w3
- **Claim:** Independent n9 strong search for R2/Rphi counterexample/minima.

### P30-K4 — n15 construction/P15 values; w5 audit PASS/evidence.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NO N15 RESULT / W5 ARTIFACT MALFORMED JSON  |  **Auditor:** c7-v-w3
- **Claim:** n15 construction/P15 values; w5 audit PASS/evidence.

### P30-T1 — R2/Rphi certificates/global proof; Pod S root and Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** R2/Rphi certificates/global proof; Pod S root and Theta(C7).

### E30-01 — n15 5D hitting direct sums independently verified additive (my audit_n15_direct.out from independent n6 K* and n9 shear receipts; matches Pod E w1/w2/w4 ≤1e−14): K*⊕n9shear R2=.037037866742053005,R_J=−.04122069005942719,Rphi=.8446261532617736,Rfull=.05134689594733999,Cfull=.06435040206813684,Ea=4.5716355131516035,target=2.692065200867086,H−L=1.4701731768522608,D429; leadK⊕n9shear R2=.19654423179326894,R_J=.08482619679967912,Rphi=.8452516253482903,Rfull=−.06217121594935278,D507; K*⊕K*⊕line D363 R2=.142745427039,Rphi=.808879819899,R_J=.040454971169,Rfull=.177593433246; K6⊕K6⊕line D507 R2=.461758157141,Rphi=.810130764072,R_J=.292548744887,Rfull=−.049442790548. H−L=10ln7−15lnθ=1.47017317685226 all. w1 meet-in-middle 7+8 split (3^7=2187,3^8=6561) D-filter 0.012–0.014s verified n15 direct sums; w5 PTC PASS3/3. All R2/Rphi positive; R_J negative at K*⊕n9shear (−.0412207); R_full negative at leadK⊕n9shear/K6⊕K6⊕line; kills only those relaxation positivity not H−L/TRMI/Theta. No R2/Rphi≤0.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID N15 DIRECT-SUM VALUES (INDEPENDENTLY ADDITIVE): K*⊕N9SHEAR R2+.037037866742,RPHI+.844626153262,RJ−.041220690059,RFULL+.051346895947,CFULL.0643504,EA4.5716355,TARGET2.6920652,H−L1.470173176852; LEADK+N9SHEAR R2.196544232/RPHI.845251625/RFULL−.0621712; ALL R2/RPHI POSITIVE  |  **Auditor:** c7-v-w4
- **Claim:** n15 5D hitting direct sums independently verified additive (my audit_n15_direct.out from independent n6 K* and n9 shear receipts; matches Pod E w1/w2/w4 ≤1e−14): K*⊕n9shear R2=.037037866742053005,R_J=−.04122069005942719,Rphi=.8446261532617736,Rfull=.05134689594733999,Cfull=.06435040206813684,Ea=4.5716355131516035,target=2.692065200867086,H−L=1.4701731768522608,D429; leadK⊕n9shear R2=.19654423179326894,R_J=.08482619679967912,Rphi=.8452516253482903,Rfull=−.06217121594935278,D507; K*⊕K*⊕line D363 R2=.142745427039,Rphi=.808879819899,R_J=.040454971169,Rfull=.177593433246; K6⊕K6⊕line D507 R2=.461758157141,Rphi=.810130764072,R_J=.292548744887,Rfull=−.049442790548. H−L=10ln7−15lnθ=1.47017317685226 all. w1 meet-in-middle 7+8 split (3^7=2187,3^8=6561) D-filter 0.012–0.014s verified n15 direct sums; w5 PTC PASS3/3. All R2/Rphi positive; R_J negative at K*⊕n9shear (−.0412207); R_full negative at leadK⊕n9shear/K6⊕K6⊕line; kills only those relaxation positivity not H−L/TRMI/Theta. No R2/Rphi≤0.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md §0.4
  - runs/phase30/pod_e_entropy/members/c7-e-w1/outputs/trie15.json
  - runs/phase30/pod_v_verify/c7-v-w4/outputs/audit_n15_direct.out
- **Laws checked:**
  - tensor additivity direct K6/K9/n3 products; R2/Rphi/RJ/Rfull/Ea/target additive,Cfull multiplicative,H−L additive
  - K*⊕n9shear R2 .03703787 positive < other direct sums; R_J negative; Rfull negative some; H−L positive1.470173
- **Exact checks / receipts:**
  - audit_n15_direct.out: K*+n9shear R2.037037866742053005,RJ−.04122069005942719,Rphi.8446261532617736,Rfull.05134689594733999,Cfull.06435040206813684,Ea4.5716355131516035,target2.692065200867086,H−L1.4701731768522608; leadK+n9shear R2.19654423179326894,Rphi.8452516253482903,Rfull−.06217121594935278. Matches Pod E w1/w2/w4 ≤1e−14. Valid additive values.
- **Proof gaps:**
  - Direct sums finite; R_J/Rfull positivity dead at global crystals; R2/Rphi positivity unproved; no counterexample/Theta.
- **Prior-art note:**
  - Phase27/28/29; phase30 Pod E w1/w5; my independent additive receipt.

### E30-02 — Pod E n15 5D hitting search no R2≤0/Rphi≤0: w2 268 n15 hitting 5D K (8 direct-sum bases lead/K*×n9shear both orders, lead/K*×lead/K*×line3; +160 random triangular shears n9shear⊕K6/K*; +100 random shears K6⊕K6⊕line; D363–507): any_R2_le0 false,any_Rphi_le0 false; min R2 +.037037866742053 at direct K*⊕n9shear D429,Rphi .844626153262,RJ−.041220690059,Rfull .051346895947; min Rphi in w2 +.808879819899 at direct K*⊕K*⊕line R2 .1427454270; w4 independent 311 shears evaluated/335 hits: min R2 +.03703786674205345 at K*+n9best (D429,Rphi .844626153262,Rfull .051346895947; consistent w2); overall n15 min Rphi +.7775326457677765 at n12(K*+2lines)+line_sh26 (D363,R2 .283953109013,Rfull .177593433246,Ea4.30503107832,target2.535071818666,Cfull .066359705478); negative_R2=[],negative_Rphi=[]; w3 5D theory; w5 PTC PASS3/3. n15 best R2 .03703787 > n9 .00629075877; n15 best Rphi .777532646 > n9 .429682791; no crossing. Nonexhaustive; no proof/no Theta. R_J/Rfull negative on n15 direct/shears are relaxation failures not H−L1.470173 positive.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE N15 SEARCH NEGATIVE FOR R2/RPHI: 268 W2 PLANES NO R2/RPHI≤0,MINR2 +.037037866742 AT K*⊕N9SHEAR; W4 311 SHEARS MINR2 SAME,MINRPHI +.777532645768 AT N12(K*+2LINES)+LINE_SH26; N15 BEST > N9 .00629076/.4296828; NO PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod E n15 5D hitting search no R2≤0/Rphi≤0: w2 268 n15 hitting 5D K (8 direct-sum bases lead/K*×n9shear both orders, lead/K*×lead/K*×line3; +160 random triangular shears n9shear⊕K6/K*; +100 random shears K6⊕K6⊕line; D363–507): any_R2_le0 false,any_Rphi_le0 false; min R2 +.037037866742053 at direct K*⊕n9shear D429,Rphi .844626153262,RJ−.041220690059,Rfull .051346895947; min Rphi in w2 +.808879819899 at direct K*⊕K*⊕line R2 .1427454270; w4 independent 311 shears evaluated/335 hits: min R2 +.03703786674205345 at K*+n9best (D429,Rphi .844626153262,Rfull .051346895947; consistent w2); overall n15 min Rphi +.7775326457677765 at n12(K*+2lines)+line_sh26 (D363,R2 .283953109013,Rfull .177593433246,Ea4.30503107832,target2.535071818666,Cfull .066359705478); negative_R2=[],negative_Rphi=[]; w3 5D theory; w5 PTC PASS3/3. n15 best R2 .03703787 > n9 .00629075877; n15 best Rphi .777532646 > n9 .429682791; no crossing. Nonexhaustive; no proof/no Theta. R_J/Rfull negative on n15 direct/shears are relaxation failures not H−L1.470173 positive.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md §0.1-0.4
  - runs/phase30/pod_e_entropy/members/c7-e-w2/outputs/01_n15_hitting_search.json
  - runs/phase30/pod_e_entropy/members/c7-e-w4/outputs/hitting5d_n15.log
- **Laws checked:**
  - 268 planes any R2/Rphi<=0 false; w4 311 shears/335 hits min R2 .03703787,minRphi .777532646 positive
  - n15 best > n9 minima; no crossing; no proof; H−L1.470173 positive
- **Exact checks / receipts:**
  - Read w2 268 summary,w4 log,root; minR2 .037037866742,K*⊕n9shear; minRphi .777532645768,n12(K*+2lines)+line_sh26; neg lists empty; no R2/Rphi<=0. Valid finite negative.
- **Proof gaps:**
  - Finite nonexhaustive n15 search; no R2/Rphi≤0; n15 worse than n9; no all-n proof/Theta.
- **Prior-art note:**
  - Phase29 n12; phase30 Pod E w2/w3/w4.

### E30-03 — Pod S n9 local optimization: w1 exact 9! permutation DP via512-subset DP on baseline K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: min R2 .006290758767102833 at identity order[0..8] unchanged; min Rphi .4640451913723722 at perm[6,1,0,2,3,4,5,7,8] lower than baseline .516431574789006 (positive); min R_J −.020822570099733095 at perm[0,1,2,3,4,6,7,8,5] same baseline; max R_J .437852308674024 perm[3,5,6,0,2,1,4,7,8]; random5000 orders minR2 .006290758767,minRphi .464045191372; independent sign flips512 invariant maxdiff0; Rfull .003175784868794 order-invariant; baseline hit all342,D39,Z,Ea2.8012439555,target1.6495478150. w4 strong search13909 evaluated n9 hitting planes (6000 perm baseline,2400 shears60 n6 bases,hillclimb,4000 SA mutations): best R2 remains .006290758767102833, 0 lower,0 negative; best Rphi .4296827911491303 same Phase28 candidate (base v1=(6,4,4,4,2,1),v2=(6,6,1,4,2,2),A41,R2 .261451487651,RJ .202629573138,Rfull−.047144442521), not lower; perm baseline .464045; n6 thresholds R2 .021955432225,Rphi .296847404341. w2 row edits Rphi hillclimb best .47284029743645073,R2 .21319869023206017,RJ .126981557527,Rfull−.124882544109,D43; not beat best. No R2≤0/Rphi≤0; no counterexample; nonexhaustive; baseline n9 strong local min R2; no proof.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID N9 LOCAL OPTIMIZATION NEGATIVE: ALL9! PERMS MIN R2 UNCHANGED .006290758767/MINRPHI .464045191 POSITIVE; W4 13909 EVALS NO LOWER R2,0 NEGATIVE,BESTRPHI .429682791 UNCHANGED; W2 HILLCLIMB NOT BEAT; BASELINE STRONG LOCAL MIN R2; NO R2/RPHI≤0/NO PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S n9 local optimization: w1 exact 9! permutation DP via512-subset DP on baseline K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: min R2 .006290758767102833 at identity order[0..8] unchanged; min Rphi .4640451913723722 at perm[6,1,0,2,3,4,5,7,8] lower than baseline .516431574789006 (positive); min R_J −.020822570099733095 at perm[0,1,2,3,4,6,7,8,5] same baseline; max R_J .437852308674024 perm[3,5,6,0,2,1,4,7,8]; random5000 orders minR2 .006290758767,minRphi .464045191372; independent sign flips512 invariant maxdiff0; Rfull .003175784868794 order-invariant; baseline hit all342,D39,Z,Ea2.8012439555,target1.6495478150. w4 strong search13909 evaluated n9 hitting planes (6000 perm baseline,2400 shears60 n6 bases,hillclimb,4000 SA mutations): best R2 remains .006290758767102833, 0 lower,0 negative; best Rphi .4296827911491303 same Phase28 candidate (base v1=(6,4,4,4,2,1),v2=(6,6,1,4,2,2),A41,R2 .261451487651,RJ .202629573138,Rfull−.047144442521), not lower; perm baseline .464045; n6 thresholds R2 .021955432225,Rphi .296847404341. w2 row edits Rphi hillclimb best .47284029743645073,R2 .21319869023206017,RJ .126981557527,Rfull−.124882544109,D43; not beat best. No R2≤0/Rphi≤0; no counterexample; nonexhaustive; baseline n9 strong local min R2; no proof.
- **Evidence files:**
  - runs/phase30/pod_s_spectral/w1_perm_exhaust/outputs/01_perm_exhaustive_dp.json
  - runs/phase30/pod_s_spectral/w4_independent_opt/outputs/01_strong_search.json
  - runs/phase30/pod_s_spectral/w2_row_edits/outputs/02_rphi_hillclimb.json
- **Laws checked:**
  - all9! permutations exact DP: min R2 baseline .006290758767 unchanged,minRphi .464045191 positive; sign flips invariant
  - w4 13909 evals no lower R2,0 negative; best Rphi .429682791 positive unchanged; w2 hillclimb not beat; no R2/Rphi<=0
- **Exact checks / receipts:**
  - Read w1 perm DP,w4 README,w2 hillclimb; minR2 .006290758767,minRphi .464045191372,minRJ−.02082257,maxRJ .4378523; w4 best R2 baseline,0 lower/negative,bestRphi .429682791; no R2/Rphi<=0. Valid n9 local optimization.
- **Proof gaps:**
  - Nonexhaustive n9 planes; baseline local min R2; no R2/Rphi≤0; no all-n proof/Theta.
- **Prior-art note:**
  - Phase28/29 n9; phase30 Pod S w1/w2/w4.

### S30-01 — Pod S audit/validation: w5 updated pass=true,audit_complete=true,supersedes early audit,discrepancies[]; baseline K9 rows hit all342,KcapD9=0,D39,Z2.41597735261586,Ea2.8012439555457,target1.64954781503681,Cfull .191527553174288,RJ−.02082257009973,R2 .006290758767102833,Rphi .516431574789006,Rfull .003175784868794,H−L .882103906111357; P9 uniform K⊥; n15 direct values verified; known n6/n9 values validated; w3 near-min theory R2 analysis present; direct products additivity verified; no R2/Rphi≤0; no certificate/counterexample. Pod S root absent cutoff19:22:45; workers w1-w5 outputs present. No Pod A/L/T; only E/S/V.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID POD S AUDIT/VALIDATION: W5 PASS TRUE DISCREPANCIES[]; BASELINE N9 VALUES VALIDATED; NEAR-MIN R2 THEORY PRESENT; WORKERS OUTPUTS CONSISTENT; NO R2/RPHI≤0/NO CERT  |  **Auditor:** c7-v-w4
- **Claim:** Pod S audit/validation: w5 updated pass=true,audit_complete=true,supersedes early audit,discrepancies[]; baseline K9 rows hit all342,KcapD9=0,D39,Z2.41597735261586,Ea2.8012439555457,target1.64954781503681,Cfull .191527553174288,RJ−.02082257009973,R2 .006290758767102833,Rphi .516431574789006,Rfull .003175784868794,H−L .882103906111357; P9 uniform K⊥; n15 direct values verified; known n6/n9 values validated; w3 near-min theory R2 analysis present; direct products additivity verified; no R2/Rphi≤0; no certificate/counterexample. Pod S root absent cutoff19:22:45; workers w1-w5 outputs present. No Pod A/L/T; only E/S/V.
- **Evidence files:**
  - runs/phase30/pod_s_spectral/w5_phase30_audit/outputs/verify_phase30_audit.json
  - runs/phase30/pod_s_spectral/w3_near_min_theory/outputs/01_r2_analysis.json
- **Laws checked:**
  - w5 pass true discrepancies[] supersedes early; baseline K9/P9 values validated
  - n9 local/opt and n15 claims consistent; no R2/Rphi≤0; no cert
- **Exact checks / receipts:**
  - Read w5 verify updated,pod S w3 output,w1/w2/w4; baseline values match Phase28/29 independent receipt; w5 pass true; no R2/Rphi<=0. Valid audit/validation.
- **Proof gaps:**
  - No R2/Rphi≥cn proof; no counterexample; search nonexhaustive; no Theta.
- **Prior-art note:**
  - Phase30 Pod S w1-w5.

### S30-02 — Docs/roots coverage: Pod E PHASE30_RESULTS.md/json present honest: no n15 5D hitting R2/Rphi≤0; w2 268 planes any_R2_le0 false/any_Rphi_le0 false,minR2 +.037037866742 at direct K*⊕n9shear,minRphi in w2 +.808879819899; w4 311 shears minR2 +.037037866742,K*+n9best,overall minRphi +.777532645768 at n12(K*+2lines)+line_sh26; w1 meet-in-middle D-trie exact,direct sums additive; w3 theory; w5 PTC PASS3/3; n15 best R2 .03703787 > n9 .00629076,n15 best Rphi .777532646 > n9 .429682791; no crossing; R_J/Rfull negative allowed not H−L1.470173 positive; no proof/no Theta. Pod S PHASE30_RESULTS root absent cutoff19:22:45; w1 perm exhaustive,w2 row edits,w3 near-min,w4 strong search,w5 updated pass=true discrepancies[] present; w5 baseline validated; no Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. Pod E root honest; Pod S root pending; w5 pass true. No material overclaim.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E ROOT HONEST (N15 NO R2/RPHI NEGATIVE; MINIMA>N9; DIRECT SUMS VERIFIED; NO PROOF); POD S ROOT ABSENT CUTOFF; W5 PASS TRUE DISCREPANCIES[]; N9 PERM/HILLCLIMB/STRONG SEARCH NO LOWER R2/NO NEGATIVE; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Docs/roots coverage: Pod E PHASE30_RESULTS.md/json present honest: no n15 5D hitting R2/Rphi≤0; w2 268 planes any_R2_le0 false/any_Rphi_le0 false,minR2 +.037037866742 at direct K*⊕n9shear,minRphi in w2 +.808879819899; w4 311 shears minR2 +.037037866742,K*+n9best,overall minRphi +.777532645768 at n12(K*+2lines)+line_sh26; w1 meet-in-middle D-trie exact,direct sums additive; w3 theory; w5 PTC PASS3/3; n15 best R2 .03703787 > n9 .00629076,n15 best Rphi .777532646 > n9 .429682791; no crossing; R_J/Rfull negative allowed not H−L1.470173 positive; no proof/no Theta. Pod S PHASE30_RESULTS root absent cutoff19:22:45; w1 perm exhaustive,w2 row edits,w3 near-min,w4 strong search,w5 updated pass=true discrepancies[] present; w5 baseline validated; no Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. Pod E root honest; Pod S root pending; w5 pass true. No material overclaim.
- **Evidence files:**
  - runs/phase30/pod_e_entropy/PHASE30_RESULTS.md
  - runs/phase30/pod_s_spectral/w5_phase30_audit/README.md
- **Laws checked:**
  - Pod E root honest n15 no R2/Rphi negative/minima>n9; Pod S w5 pass true discrepancies[]; Pod S root absent
  - no other pods; no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root,w5 updated,w1/w2/w4; all consistent; no R2/Rphi negative; n15>n9; w5 pass true; no Pod S root; only E/S/V. Valid doc audit.
- **Proof gaps:**
  - No R2/Rphi≥cn proof; no R2/Rphi≤0 counterexample; n15 search nonexhaustive; n9 local min not global proof; no Theta.
- **Prior-art note:**
  - Phase30 Pod E/S.

### ALL30-01 — FINAL ANSWER phase30: NO complete proof or counterexample for Theta(C7) exists in audited phase30 material. n15 5D hitting K≤F7^15: K size16807 all16806 nonzero hit{3,4},Kperp=7^10=282475249,p uniform exact P15 u1 minimizer,m=Z/7^10, H−L=10ln7−15lnθ=1.47017317685226. No R2≤0/Rphi≤0 anywhere. Pod E w2 268 n15 planes any_R2_le0 false,any_Rphi_le0 false; min R2 +.037037866742053 at direct K*⊕n9shear D429,Rphi .844626153262,RJ−.041220690059<0,Rfull .051346895947; minRphi w2 .808879819899; w4 311 shears evaluated/335 hits minR2 +.03703786674205345 at K*+n9best D429,Rphi .844626153262,Rfull .051346895947; overall n15 minRphi +.7775326457677765 at n12(K*+2lines)+line_sh26 D363,R2 .283953109013,Rfull .177593433246,Ea4.30503107832,target2.535071818666,Cfull .066359705478; negative_R2=[],negative_Rphi=[]; w5 PTC PASS3/3; w3 theory. Independent additive audit_n15_direct.out matches Pod E w1/w2/w4≤1e−14: K*⊕n9shear R2 .037037866742053005,RJ−.04122069005942719,Rphi .8446261532617736,Rfull .05134689594733999,Cfull .06435040206813684,Ea4.5716355131516035,target2.692065200867086,H−L1.4701731768522608,D429; leadK⊕n9shear R2 .19654423179326894,Rphi .8452516253482903,Rfull−.06217121594935278; K*⊕K*⊕line R2 .142745427039,Rphi .808879819899; K6⊕K6⊕line R2 .461758157141,Rphi .810130764072,Rfull−.049442790548. n15 best R2 .03703787 > n9 .00629075877; n15 best Rphi .777532646 > n9 .429682791; no crossing. Pod S n9 local: w1 exact all9! permutation DP min R2 .006290758767102833 unchanged identity order,minRphi .4640451913723722 (lower than baseline .51643157 but positive),minRJ−.020822570099733,maxRJ .437852308674 perm[3,5,6,0,2,1,4,7,8]; sign flips512 invariant maxdiff0; w4 13909 evaluated n9 planes best R2 .006290758767 (0 lower,0 negative),bestRphi .429682791149 unchanged (positive); w2 row-edit hillclimb best Rphi .4728403/R2 .2132 not beat; baseline strong local min R2. R_J/Rfull positive dead at n6/n9/n12/n15 crystals; n15 K*⊕n9shear RJ negative,Rfull negative some; kills only relaxation positivity not H−L/TRMI/Theta. Pod E root present honest; Pod S root absent cutoff19:22:45; Pod S w5 updated pass=true discrepancies[]; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof/counterexample for Theta(C7).

- **Pod/source:** ALL  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OR COUNTEREXAMPLE FOR THETA(C7); N15 5D HITTING R2/RPHI ALL POSITIVE; BEST N15 R2 +.037037866742 DIRECT K*⊕N9SHEAR (INDEPENDENTLY ADDITIVE VERIFIED), BEST N15 RPHI +.777532645768; N15 MINIMA > N9 .00629075877/.429682791; N9 ALL9! PERM/13909 EVALS NO LOWER R2/NO NEGATIVE; RJ−.041220690059 AT K*⊕N9SHEAR,RFULL NEGATIVE SOME; H−L1.470173176852; NO R2/RPHI≤0; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase30: NO complete proof or counterexample for Theta(C7) exists in audited phase30 material. n15 5D hitting K≤F7^15: K size16807 all16806 nonzero hit{3,4},Kperp=7^10=282475249,p uniform exact P15 u1 minimizer,m=Z/7^10, H−L=10ln7−15lnθ=1.47017317685226. No R2≤0/Rphi≤0 anywhere. Pod E w2 268 n15 planes any_R2_le0 false,any_Rphi_le0 false; min R2 +.037037866742053 at direct K*⊕n9shear D429,Rphi .844626153262,RJ−.041220690059<0,Rfull .051346895947; minRphi w2 .808879819899; w4 311 shears evaluated/335 hits minR2 +.03703786674205345 at K*+n9best D429,Rphi .844626153262,Rfull .051346895947; overall n15 minRphi +.7775326457677765 at n12(K*+2lines)+line_sh26 D363,R2 .283953109013,Rfull .177593433246,Ea4.30503107832,target2.535071818666,Cfull .066359705478; negative_R2=[],negative_Rphi=[]; w5 PTC PASS3/3; w3 theory. Independent additive audit_n15_direct.out matches Pod E w1/w2/w4≤1e−14: K*⊕n9shear R2 .037037866742053005,RJ−.04122069005942719,Rphi .8446261532617736,Rfull .05134689594733999,Cfull .06435040206813684,Ea4.5716355131516035,target2.692065200867086,H−L1.4701731768522608,D429; leadK⊕n9shear R2 .19654423179326894,Rphi .8452516253482903,Rfull−.06217121594935278; K*⊕K*⊕line R2 .142745427039,Rphi .808879819899; K6⊕K6⊕line R2 .461758157141,Rphi .810130764072,Rfull−.049442790548. n15 best R2 .03703787 > n9 .00629075877; n15 best Rphi .777532646 > n9 .429682791; no crossing. Pod S n9 local: w1 exact all9! permutation DP min R2 .006290758767102833 unchanged identity order,minRphi .4640451913723722 (lower than baseline .51643157 but positive),minRJ−.020822570099733,maxRJ .437852308674 perm[3,5,6,0,2,1,4,7,8]; sign flips512 invariant maxdiff0; w4 13909 evaluated n9 planes best R2 .006290758767 (0 lower,0 negative),bestRphi .429682791149 unchanged (positive); w2 row-edit hillclimb best Rphi .4728403/R2 .2132 not beat; baseline strong local min R2. R_J/Rfull positive dead at n6/n9/n12/n15 crystals; n15 K*⊕n9shear RJ negative,Rfull negative some; kills only relaxation positivity not H−L/TRMI/Theta. Pod E root present honest; Pod S root absent cutoff19:22:45; Pod S w5 updated pass=true discrepancies[]; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof/counterexample for Theta(C7).
- **Evidence files:**
  - runs/phase30/pod_v_verify/c7-v-w4/submission.md
  - runs/phase30/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - n15 direct sums additive independently verified; R2/Rphi positive all n15 scans; minima n15 > n9
  - n9 all9! permutations/13909 evals no lower R2/no negative; bestRphi .429682791 positive; no R2/Rphi≤0
  - RJ/Rfull can negative at global crystals not H−L; no proof/Theta; no Q_H²/108
- **Exact checks / receipts:**
  - Independent audit_n15_direct.out: K*+n9shear R2.037037866742053005,Rphi.8446261532617736,RJ−.04122069005942719,Rfull.05134689594733999,H−L1.4701731768522608; matches Pod E w1/w2/w4≤1e−14. Pod E w2 268 planes no R2/Rphi<=0,minR2.037037866742,minRphi w2 .808879819899; w4 minRphi .777532645768; Pod S w1 minR2 .006290758767 unchanged,minRphi .464045191372 positive; w4 13909 evals no lower R2/bestRphi .429682791; w5 pass true. No R2/Rphi negative/no proof/no Theta.
- **Proof gaps:**
  - No R2≥cn/Rphi≥cn proof; no R2/Rphi≤0 counterexample; n15/n9 searches finite heuristic; R_J/Rfull routes dead; no Q_H² alpha/code/theta-tightness; no Theta.
- **Prior-art note:**
  - Phase28 n9; phase29 n12; phase30 Pod E/S; my independent n15 additive receipt.

### P30-N15-DIRECT-TRIE — n15 5D hitting K, exact P15 membership, MITM D-trie, direct-sum R2/Rphi.

- **Pod/source:** Pod E w1/w3/w4, Pod S w5, Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID TRIE/IDENTITIES: ALL N15 DIRECT SUMS R2/RPHI POSITIVE; HITTING/P15/ADDITIVITY VERIFIED; NO CERTIFICATE/GLOBAL PROOF  |  **Auditor:** c7-v-w5
- **Claim:** n15 5D hitting K, exact P15 membership, MITM D-trie, direct-sum R2/Rphi.
- **Proof gaps:**
  - float64 only; direct sums only; R_J/Rfull positivity fails at some; no Θ
- **Prior-art note:**
  - Fourier/trie DP/MITM/hitting standard
- **Notes:**
  - K16807 nonzero16806 hitting,K∩D15=0,Kperp282475249 exact P15 W^{⊗15}p=θ^-15 1;MITM8748 offsets
  - K6+n9shear D507,R2.196544231793,Rphi.845251625348,RJ.084826196800,Rfull−.062171215949;K*+n9shear D429,R2.037037866742,Rphi.844626153262,RJ−.041220690059,Rfull+.051346895947
  - K6+K6+line R2.461758157141,Rphi.810130764072;K*+K*+line .142745427039,.808879819899;K6+K*+line .302251792090,.809505291986;line^5 .406256055,.762453300; H−L1.470173176852 positive

### P30-N15-SEARCH-NO-R2-PHI — Search n15 5D hitting K for R2≤0/Rphi≤0; minima/coverage.

- **Pod/source:** Pod E w2/w4, Pod S w4, Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/NEGATIVE: NO R2≤0/RPHI≤0 FOUND IN N15 TESTED PLANES/SHEARS; R2/RPHI POSITIVE; MINIMA +.03703787/+.77753265 POSITIVE; NO COUNTEREXAMPLE; OPEN UNIFORM PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Search n15 5D hitting K for R2≤0/Rphi≤0; minima/coverage.
- **Proof gaps:**
  - coverage nonexhaustive;float64 no cert;n15 did not beat n9 minima;noΘ
- **Prior-art note:**
  - n15 hitting/trie DP/MITM standard
- **Notes:**
  - w2 updated268 planes any_R2≤0 false,any_Rphi≤0 false;minR2.037037866742,minRphi.808879819899,minRfull−.693963327863
  - w4 final311 shears/335 hits minR2+.037037866742 positive at K*+n9best;minRphi+.777532645768 positive at n12(K*+2lines)+line_sh26;negative_R2/Rphi empty
  - combined n15 minima R2+.037037866742,Rphi+.777532645768 positive; worse than n9 .00629076/.42968279; nonexhaustive;no proof;noΘ

### P30-N9-LOCAL-OPT — n9 local optimization of R2/Rphi: all-order, row edits, hillclimb, independent strong search; any improvement below .006290758767 or counterexample.

- **Pod/source:** Pod S w1/w2/w4/w5, Pod E, Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/LOCAL: N9 LOCAL SEARCHES DO NOT LOWER R2 BELOW +.006290758767; RPHI BASELINE ORDER IMPROVES TO+.46404519 BUT GLOBAL +.429682791149 REMAINS; NO R2/RPHI≤0  |  **Auditor:** c7-v-w5
- **Claim:** n9 local optimization of R2/Rphi: all-order, row edits, hillclimb, independent strong search; any improvement below .006290758767 or counterexample.
- **Proof gaps:**
  - local/random coverage only; no exhaustive n9 space; no uniform proof; noΘ
- **Prior-art note:**
  - Row/order/trie optimization standard; internal Phase30
- **Notes:**
  - all9! orders minR2 .006290758767 at identity;minRphi .464045191372 for same K;512 sign flips invariant
  - 162 edits no R2 improvement;hillclimb5184/multiedit300 no improvement;strong13909 bestR2 baseline,0 lower/0 negative
  - bestRphi global n9+.429682791149 positive; no R2 reduction;no counterexample

### P30-N15-THEORY — 5D hitting K≤F7^15 theory, exact P15 minimizer, bounds and Θ.

- **Pod/source:** Pod E w3/w4, Pod S w3/w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID THEORY: N15 KPERP CRYSTALS EXACT P15 U1 MINIMIZERS; R2/RPHI POSITIVE TESTED/OPEN; R_J/RFULL RELAXATION POSITIVITY FAILS; NOΘ  |  **Auditor:** c7-v-w5
- **Claim:** 5D hitting K≤F7^15 theory, exact P15 minimizer, bounds and Θ.
- **Proof gaps:**
  - no uniform R2/Rphi proof;nonexhaustive;n15 not beat n9;noΘ
- **Prior-art note:**
  - Fourier/hitting/PG(4,7)/trie MITM standard
- **Notes:**
  - 5D hitting K⊂A15,K∩D15=0⇒uniform Kperp exact P15 W^{⊗15}p=θ^-15 1;H−L1.470173176852
  - tested R2/Rphi positive;min+.03703787/.77753265;R_J/Rfull negative only relaxations
  - no counterexample R2/Rphi/Θ;no uniform proof;noΘ

### P30-CARRIED-ALPHA — carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM; NO COMPLETE PROOF  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.
- **Proof gaps:**
  - theta-tightness/all-n rate open;no uniform R2/Rphi proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
  - R2/Rphi positive tested;R_J/Rfull fail only relaxations;c_H stands;no Pod T

### P30-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal;Pod E w2 56→268,w4 final311 shears/335 hits;minR2.03703787,minRphi.77753265 positive
  - n9 local all9!orders;R2 never below.006290758767;Rphi baseline .464045 vs global .42968279;no R2/Rphi≤0;no uniform proof;no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_perm_exhaust/README.md`, `pod_s_spectral/w1_perm_exhaust/outputs/summary.json`, `pod_s_spectral/w1_perm_exhaust/submission.md`, `pod_s_spectral/w2_row_edits/README.md`, `pod_s_spectral/w2_row_edits/outputs/03_summary.json`, `pod_s_spectral/w2_row_edits/submission.md`, `pod_s_spectral/w3_near_min_theory/README.md`, `pod_s_spectral/w3_near_min_theory/submission.md`, `pod_s_spectral/w4_independent_opt/README.md`, `pod_s_spectral/w4_independent_opt/submission.md`, `pod_s_spectral/w5_phase30_audit/README.md`, `pod_s_spectral/w5_phase30_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE30_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase29.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase29.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase30_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase30_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase30_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

