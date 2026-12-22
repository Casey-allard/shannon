# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-22T00:01:35+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **31**. Canonical verdict classes: `OPEN`=3, `OTHER`=1, `OVERCLAIM`=1, `PRIOR_ART`=2, `REFUTED`=4, `VALID_FRAGMENT`=20.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P27-CAL-01 — Phase-27 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase27 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase27/pod_v_verify/lead/outputs/pod_v_harness_p27.json
  - runs/phase27/pod_v_verify/lead/outputs/check_pod_l_constants_p27.json
  - runs/phase27/pod_v_verify/lead/outputs/check_msquad47_p27.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P27-STATE — Phase-27 starting state: NO complete proof; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; Phase26 universal arbitrary-p X-slice superadditivity REFUTED under correct joint q reliable E w3 examples (sparse n2 parent R_J.230551524257,R2.320810696189,weighted slices.310792177994,Δ−.080240653737; worst_negative parent R_J−.001532297949,R2−.001340994582,weighted1.789645e−6,Δ−.001534087594; w1 n2 minΔ−.1185452358,n3−.0468426138,n2 945/4686 Δ<0; w4 n4 Δ−.0101338993; w5 fresh35/200 neg minΔ−.094587116361); arbitrary off-face n2 R_J/R2 can be negative (w1 min−.0015726748,n3−.0087310656; w3 saved−.00153229795/R2−.00134099458; w4 n4−.0071725270; n1 empirical≥0 unproved); saved w3/w1 negative examples have H−L POSITIVE (+.037831721/+.033945472); w2 phase26 arbitrary-p numbers invalid (missing row mass r_x); Pod S lead/w1 negative-D witnesses suspect/artifacts (lead true Δ+.034166841943,best_p +.055111554663); E w3/w1/w4/w5 reliable. Face/P_n tested still positive/surplus (H.081251211,p2.11421466,uniform.703599411,S62 u1 min.05198555,H×H.08125121 etc) empirical only no face/global counterexample; no face-only all-n proof. Equality partial: δ_a⊗q single-slice Δ0,R_J=R_J(q)>0; independent-support crystals R_J=R2=Rφ=0,Δ0; product crystal⊗rest equality; crystals excluded P_n rigorously support size θ^n impossible θ²11.0069>α2 10,θ³36.5173>α3 33; residual lower bounds n2.0091480277,n3.0029187369; no P_n equality found; classification unproved; n1 R_J≥0 empirical only. Iteration only nonnegativity not linear c n; face per-level surplus irregular/arbitrary n4 negative; true conditional suffix Y-row-weighted not X-slice. Phase25 P2 higher degree NO cert: level1 corrected SOS CLARABEL/SCS numeric infeasible145.6s/25.3s no Gram/PSD/dual/Farkas; w2 module2 SCS killed120s no result/Gram/Farkas cert false; w1 d5 LP no output; orbits d5 7639/raw2,869,685,d6 est67224/raw25,827,165,cum cols8532/75756 ranks unknown; Hessian negative sampled concavity evidence only; no Q<0 counterexample. Phase24 corrected SOS target bug arrays/status; B1 positive wider P2 new min.1703205175864 no B1≤0/counterexample; p2 min sampled B2/RJ not B1. Phase23 exact p2; Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/Rφ valid; cH stands corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase26 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. Phase27 targets: independently check K hitting property, u1 minimizer membership, C_full/R_full negative and R_J/R2/Rphi status for n6 hitting-plane point; audit n6/n9 scans; refresh ledger; report complete proof/counterexample.

- **Pod/source:** carried Phase-26 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-27 TARGETS)  |  **Auditor:** lead
- **Claim:** Carried Phase-26 state: NO complete proof; corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. Phase26 universal arbitrary-p X-slice superadditivity REFUTED under correct joint q; reliable E w3 sparse n2 parent R_J.230551524257,weighted slices.310792177994,Δ−.080240653737; worst_negative parent R_J−.001532297949,R2−.001340994582,Δ−.001534087594; w1 n2 minΔ−.1185452358,n3−.0468426138,n2 945/4686 Δ<0; w4 n4 Δ−.0101338993; w5 fresh35/200 neg minΔ−.094587116361. Arbitrary off-face n2 R_J negative real (w1 min−.0015726748,n3−.0087310656;w3−.00153229795/R2−.00134099458;w4 n4−.0071725270), saved w3/w1 negative examples H−L positive (+.037831721/+.033945472); n1 empirical≥0 unproved. w2 phase26 arbitrary-p numbers invalid missing row mass r_x; Pod S lead/w1 negative-D witnesses evaluator artifacts/do not cite (lead true Δ+.034166841943,best_p+.055111554663); E w3/w1/w4/w5 reliable. Face/P_n tested still positive/surplus only empirical no face/global counterexample; no face-only proof. Equality partial δ_a⊗q single-slice Δ0/R_J=R_J(q)>0; independent crystals R_J=R2=Rφ=0,Δ0; product crystal⊗rest; crystals excluded P_n rigorously θ²=11.0069>α2=10,θ³=36.5173>α3=33, residual LB n2.0091480277,n3.0029187369; no P_n equality found; classification unproved. Iteration only nonnegativity not linear gap; floor per-level irregular; n1 empirical only. Phase25 P2 higher-degree NO cert; level1 corrected SOS CLARABEL/SCS numeric infeasible no Gram/PSD/dual/Farkas; module2 SCS killed120s no result/Gram/Farkas cert false; d5 LP no output; d5 orbits7639/raw2,869,685,d6est67224/raw25,827,165,cum cols8532/75756 ranks unknown; Hessian negative sampled evidence only; no Q<0 counterexample. Phase24 corrected SOS target bug; B1 positive wider new min.1703205175864 no B1≤0; p2 min sampled B2/RJ; Phase23 exact p2; Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/Rφ valid; cH stands corrected mixture Rfull.403201620267,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open; α(Q_H²)=21; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. Phase27 focus: audit n6/n9 hitting-plane crystals/K hitting property/u1 minimizer membership/C_full,R_full negative/R_J,R2,Rφ status; refresh ledger; report any complete proof/counterexample.
- **Evidence files:**
  - runs/phase26/pod_v_verify/PHASE26_VERIFICATION.md
  - PHASE26_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase26 open obligations carried; Phase27 n6/n9 hitting-plane claims untested

### P27-RESULT-LEADK — Lead n6 hitting-plane crystal K verified exact: K size49 basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6); every nonzero codeword hits {3,4}, K∩D6={0}, K⊂A6; p=uniform K⊥ size2401 is exact P6 u1 minimizer W^⊗6 p=θ^-6 1 residual≤7.6e−19. E[a]=2.012287188989356,target1.184960677649118,C_full.326405868418334,R_full−.065347000818146 NEGATIVE; R_J.105648766899413,R2.190253473026167,R_phi.328820050559285 all positive; actual H−L=ln2401−6lnθ=.588069270740905>0; brief H−L≈4.47989 WRONG (=6ln(1+2u)); R_full<0 only kills R_full relaxation, no H−L/TRMI/Theta counterexample

- **Pod/source:** E/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT (LEAD N6 K HITTING/P6 EXACT U1 MINIMIZER VERIFIED; R_FULL−.065347000818 NEGATIVE WHILE R_J.105648766899,R2.190253473026,R_PHI.328820050559 POSITIVE; ACTUAL H−L+.5880692707409 POSITIVE; BRIEF 4.47989 ARITHMETIC TYPO WRONG; ONLY R_FULL RELAXATION KILLED, NO H−L/THETA COUNTEREXAMPLE) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-27 lead n6 hitting-plane crystal audit (w1 final,w2,w4,w5; Pod E root/Pod S w1/w3): coordinate functionals pairs (1,5),(1,3),(2,2),(4,1),(6,5),(4,6): K={ (a+5b,a+3b,2a+2b,4a+b,6a+5b,4a+6b):a,b∈F7 }, basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6). K size49; all48 nonzero codewords have some coordinate in {3,4} (hitting set), so K∩{0,±1,±2}^6={0},K∩D6={0},K⊂A6; K⊥ size2401. p=uniform on K⊥ (weight1/2401 each) has Fourier support exactly K⊂A6; each nonzero k∈K product eigenvalue0 (λ_k=1+2u cos(2πk/7) vanishes iff k=3,4); W^⊗6 p=θ^-6 1 all states residual≤7.6e−19, energy θ^-6=.000749899526195768 residual−6.5e−19, KKT equality all states ⇒ p∈P6 exact u1 Gibbs minimizer. D6∩K⊥ size13 (0+12 nonzero), D6 weight counts{0:1,4:4,5:8}; Z/2401=θ^-6. Exact Decimal90 values: E[a]=2.0122871889893556294,target=E[a]ln(1/u1)=1.1849606776491176397; EC levels[.49414423597094897,.82658490312890152,.72829746696662384,.92479492465361581,1,1]; E[−lnC][.704927828761115,.242819162841107,.326807437768301,.100659721304762,0,0]; Eφ[.725259719344566,.253585173595404,.428182141758561,.106753693509873,0,0]; C_full=.32640586841833427727; R_full=−ln C_full−target=−.06534700081814610138 NEGATIVE; R_J=.10564876689941299788; R2=.19025347302616767601; R_phi=.3288200505592853; R_rep=.0708719499772; EH=1.773029948, H=ln2401=7.783640596221253, L6=6lnθ=7.195571325480349; actual H−L=ln2401−6lnθ=.5880692707409044 POSITIVE and R_full≤H−L holds. HIERARCHY lead: R_full−.065347<R_J.105649<R2.190253<R_phi.328820<H−L.588069. Brief/lead H−L≈4.47989 is ARITHMETIC TYPO: 4.47988956885=6ln(1+2u)≈6ln2.109916, not H−L; correct .5880692707409. w1 says R_rep positive; R_full negative at a P6 global minimizer invalidates positivity of R_full lower-bound relaxation only (since R_full≤H−L valid and H−L positive); it is NOT a counterexample to H−L/TRMI/Theta; no contradiction, actual gap positive; R_J/R2/R_phi positive at lead K; no complete proof, corridor unchanged.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_v_verify/c7-v-w1/submission.json
  - runs/phase27/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - K size49 all48 nonzero hit{3,4}; K∩D6={0}; K⊥2401; W^⊗6p=θ^-6 1 residual≤7.6e−19; energyθ^-6; E[a]2.0122871889893556,target1.1849606776491176,C_full.3264058684183343,R_full−.065347000818146,RJ.105648766899413,R2.190253473026168,Rphi.328820050559285; H−L.5880692707409044 positive; brief4.47989 wrong=6ln(1+2u)

### P27-RESULT-RJNEG — NEW major negative: n6 hitting-plane crystal K* (basis v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2)) is exact P6 u1 minimizer with R_J=−.020398119959694 NEGATIVE, while R2=+.030747107975 positive,R_phi=+.328194578473 positive,R_full=+.048171111079 positive,H−L=+.588069270741 positive. R_J positivity REFUTED on P6 face; R_J≤R2≤R_phi≤H−L valid remains; no H−L/TRMI/Theta counterexample. Pod E w2 647-plane scan: 13/647 R_J<0,96 R_full<0,min R2+.0219554,min R_phi+.296847,no R2/R_phi≤0; nonexhaustive. Lead R_full negative remains worst −.065347. n9 limited tests positive; no R_J/R2/R_phi negative n9/n12 (n12 product R_full−.130694).

- **Pod/source:** E/V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED R_J POSITIVITY ON P6 U1 FACE AT EXACT N6 K* CRYSTAL: R_J−.020398119960<0 WHILE R2+.030747107975,R_PHI+.328194578473,R_FULL+.048171111079,H−L+.588069270741 POSITIVE; R_J≤R2≤R_PHI≤H−L VALID; SCAN647 13/647 R_J<0,96 R_FULL<0,MIN R2+.0219554,MIN R_PHI+.296847,NO R2/R_PHI≤0; N9 LIMITED POSITIVE; NO H−L/THETA COUNTEREXAMPLE; R2/R_PHI POSITIVITY OPEN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-27 n6 hitting-plane scan/negative-R_J audit (w1,w2,w4,w5; Pod E w2 refreshed output18:58:50; Pod E root): K* basis v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2) (tag random_9858; Hcube size11). K size49, all48 nonzero codewords hit{3,4}; K∩D6={0}; K⊥ size2401; p=uniform K⊥ has Fourier support K⊂A6; W^⊗6 p=θ^-6 1 residual≤2.2e−19,direct Wp maxdev7.6e−19; energyθ^-6; KKT equality⇒p∈P6 exact u1 Gibbs minimizer. Values: E[a]=1.7703915576058786,target=1.0425173858302763; EC=[.7346970640956773,.7376848874290268,.6928428331296657,.9582643318622807,1,1]; E[−lnC]=[.308297022422584,.313162605401054,.395942935069864,.055861930911726,0,0]; Eφ=[.435397443186617,.427036505831561,.449034184941200,.059243830343667,0,0]; C_full=.33598508935985066; R_full=+.04817111107854677 POSITIVE; R_J=−.0203981199596943 NEGATIVE; R2=+.0307471079749511 POSITIVE; R_phi=+.3281945784727682 POSITIVE; actual H−L=.5880692707409052 POSITIVE. R_full>R2>R_J here but R_phi<H−L; hierarchy R_J≤R2≤R_phi≤H−L valid; R_full≤H−L valid but R_full not ordered with R2/R_J. This REFUTES positivity of the R_J lower-bound relaxation on the u1 face P6; it is NOT a counterexample to H−L/TRMI/true entropy gap/Theta because actual H−L is positive; R2 and R_phi remain positive at K*. Pod E w2 refreshed scan647 hitting 2D subspaces (64 direct sums+lead K+582 random; GL2 RREF reps, not full coordinate order/signed-perm orbit quotient; nonexhaustive): R_full negative96/647,min−.065347000818146 at lead K (no further negative); R_J negative13/647,min−.0203981199596943 at K*; R2 negative0/647,min+.0219554322254203 at (2,5,5,1,0,4),(4,1,5,5,6,1); R_phi negative0/647,min+.2968474043413580 at (0,2,0,6,4,0),(2,2,6,0,2,4); no R2/R_phi≤0 found. R_J,R2,R_phi depend on coordinate order/sequential levels; Pod S w2 canonical7-orbit/order scan positive minima .1038713455/.1625024/.3049813 misses K* or uses invalid evaluator—do not use Pod S w2 absolute values; w3 found its w2 R_J/R2/R_phi inflated invalid. Pod V w2 direct R_J −.020398119959774 correct/EC correct but its printed R2−.020398/Rphi21.296 are formula bugs, not used; authoritative w1/w4/w5/Pod E w1/w2. n9 limited: Pod E w4 products K6lead⊕K3: C_full.191876770192,R_full+.015904210271,R_J.186899977988,R2.271504684115,R_phi.481310713513,H−L+.882103906111 positive; three direct m3 lines C_full.203139006280,R_full=R_J=R2+.243753633266,R_phi.457471988861 positive; Pod S w4 69 random K6⊕K3 min R_full.01590421,min R_J.06085309,min R2.10320664,min R_phi.44933807,no negative; 0/3000 general random3×9 hit{3,4}; full n9 3D hitting-plane sweep not completed; no n9 R_J/R2/R_phi negative found. w3 n12 product K6⊕K6 R_full−.130694 persists (product additivity) but R_J.2112975,R2.3805069,R_phi.6576401 positive; n9/n12 samples only, no all-n proof. So R_J and R_full positivity relaxations fail at exact P6 n6 crystals; R2/R_phi positivity remains open (positive all647 scanned) and is the surviving route; no H−L/TRMI/Theta counterexample; no complete proof; corridor unchanged.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_v_verify/c7-v-w1/submission.json
  - runs/phase27/pod_v_verify/c7-v-w4/submission.json
  - runs/phase27/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - K* basis(4,2,1,4,3,0),(4,3,1,1,0,2); K hitting true,K⊥2401,W^⊗6p=θ^-6 1 residual2.2e−19; E[a]1.77039155760588,target1.04251738583028,C_full.335985089359851,R_full+.04817111107855,RJ−.0203981199596943,R2+.0307471079749511,Rphi+.3281945784727682,H−L+.5880692707409052; EC[.7346970641,.7376848874,.6928428331,.9582643319,1,1]; scan647 Rfullneg96,RJneg13,R2neg0,Rphineg0; min values as stated; n9 products positive; no proof
- **Proof gaps:**
  - R_J positivity on P6 false at K*; R_full positivity false at lead K; R2/R_phi positivity only empirical on647 scan; no proof all-n/window R2/Rphi≥cn; no H−L/TRMI/Theta counterexample; scan nonexhaustive; n9 limited; no Theta(C7) bound

### P27-W1-REPRO — w1 phase27 final139 files manifest0daae301…135 files: independent Decimal90 verification lead K R_full−.065347,RJ.10564877,R2.19025347,Rphi.32882005,H−L.58806927; reproduced E w2 K* RJ−.02039811996,R2+.03074711,Rphi+.32819458; 647 scan counts96 Rfull<0,13 RJ<0,minR2+.0219554,minRphi+.296847; no proof

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT LEAD K AND K* EXACT VERIFICATION: R_FULL−.065347,H−L+.588069 POSITIVE; K* R_J−.020398119960 NEGATIVE ON P6 WHILE R2+.030747,RPHI+.328195 POSITIVE; 647 SCAN COUNTS96 RFULL<0,13 RJ<0,0 R2/RPHI<0; N9 LIMITED POSITIVE; NO H−L/THETA COUNTEREXAMPLE; NO PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase27 final:139 files; ALL_PHASE27_SELFTESTS_PASSED, PHASE27_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 0daae301105e2b0bc611609ee23de0f2775666adb1dc23db8aa086b23bb9aa7b (135 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. Lead K fully verified: K size49 basis(1,1,2,4,6,4),(5,3,2,1,5,6); all48 nonzero hit{3,4}; K∩D6=0;K⊥2401; direct Wp maxdev7.6e−19; exact u1 face minimizer. Decimal90 E[a]=2.0122871889893556294,target1.1849606776491176397,C_full.32640586841833427727,R_full−.06534700081814610138; EC[.49414423597094897,.82658490312890152,.72829746696662384,.92479492465361581,1,1]; R_J.10564876689941299788,R2.19025347302616767601,R_phi.3288200505592853,R_rep.0708719499772; H=ln2401=7.783640596221253,L6=6lnθ=7.195571325480349,H−L=.5880692707409044 POSITIVE; brief H−L4.47989 WRONG:4.47988956885=6ln(1+2u)=6ln2.109916 not H−L. R_full<0 valid≤H−L positive; kills R_full positivity relaxation only not H−L/R2/R_phi. Updated E w2 647-plane scan independently reproduced: R_full negative96/647 min−.06534700081814582 at lead; R_J negative13/647 min−.0203981199596943 at K* v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2) tag random_9858; K* E[a]=1.7703915576058786,target1.0425173858302763,C_full.33598508935985066,R_full+.04817111107855,R_J−.0203981199596943,R2+.0307471079749511,R_phi+.3281945784727682; EC[.7346970640956773,.7376848874290268,.6928428331296657,.9582643318622807,1,1]; own generic evaluator reproduces all minima; K* hitting true,Ksize49,m=θ^-6,direct Wp maxdev7.6e−19,H−L.5880692707409043. R2 negative0/647,min+.0219554322254203 at (2,5,5,1,0,4),(4,1,5,5,6,1); R_phi negative0/647,min+.2968474043413580 at (0,2,0,6,4,0),(2,2,6,0,2,4). Thus R_J positivity on exact P6 face REFUTED at n6; R_J≤R2≤R_phi≤H−L valid; H−L positive; R2/R_phi positive all647 scanned; no counterexample to H−L. Pod S w2 canonical7 GL2-orbit reps positive min R_J.1038713 misses K* (claims R_J/R2/R_phi not coordinate-permutation invariant/order-dependent); E w2 noncanonical orderings found negative; Pod S w2 evaluator values unreliable per w5/w3. E w5 statement 'No counterexample to positivity of R_J/R2/R_phi' STALE/FALSE for R_J (audited only lead K); E w5 otherwise PASS/flags H−L brief error. n9 E w4 deterministic R_full positive K6lead⊕K3 .01590421027,three_lines .24375363327; Pod S w4 69 random K6⊕K3 min R_full.01590421,minR_J.06085309,minR2.10320664,minR_phi.44933807,no negatives; general K3×9 random hits0; no n9 negative found, not exhaustive. Carried Phase26 corrected superadditivity false/reliable examples/w2 numbers invalid/Pod S witnesses suspect; Phase25 P2 higher-degree no cert; B1 positive; exact p2; cH corrected mixture; m4 product225 best/α[225,299] open; α(Q_H²)=21; α(C7^4)=108 never upper; no Theta bound. Receipts n6_plane_phase27_audit.json,n6_own_highprec.json,n6_planes_own_audit.json,n6_Wp_direct_audit.json,n6_own_rphi.json,phase27_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase27/pod_v_verify/c7-v-w1/submission.json
  - runs/phase27/pod_v_verify/c7-v-w1/README.md
  - runs/phase27/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash0daae301...135 files; lead K Decimal90 R_full−.065347000818,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L.588069270740904; K* RJ−.0203981199596943,R2+.030747107974951,Rphi+.328194578472768,H−L+.5880692707409; scan647 96/13/0/0; no proof

### P27-CORR-REGISTER — Phase-27 corrections register

- **Pod/source:** V (phase27 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/OPEN (LEAD K VERIFIED R_FULL−.065347 NEGATIVE,H−L+.588069 POSITIVE; K* R_J−.020398119960 NEGATIVE ON P6, R2+.030747,R_PHI+.328195 POSITIVE; R_J POSITIVITY REFUTED ON P6, R_FULL POSITIVITY ALREADY REFUTED AT LEAD; R2/R_PHI SURVIVAL ONLY EMPIRICAL647 SCAN; H−L+ POSITIVE NO Θ COUNTEREXAMPLE; H−L BRIEF4.47989 TYPO; POD S W2 INVALID INFLATED; POD V W2 R2/RPHI FORMULA BUGS; N9 LIMITED POSITIVE; NO COMPLETE PROOF) ; NO Θ(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-27 corrections: (a) brief/lead H−L≈4.47989 is ARITHMETIC TYPO; actual H−L=ln2401−6lnθ=4ln7−6lnθ=.5880692707409044 POSITIVE (H=7.783640596221253,L6=7.195571325480349); 4.47988956885=6ln(1+2u)≈6ln2.109916, not H−L. Correct in all docs. (b) Lead n6 crystal K verified exact P6 u1 minimizer: K basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6); K size49 all48 nonzero hit{3,4}; K∩D6=0; K⊥2401; direct Wp=θ^-6 1 residual≤7.6e−19; energyθ^-6; E[a]2.0122871889893556,target1.1849606776491176,EC[.494144235971,.826584903129,.728297466967,.924794924653,1,1],C_full.3264058684183343,R_full−.065347000818146 NEGATIVE,R_J.105648766899413,R2.190253473026168,R_phi.328820050559285,R_rep.07087195 positive; actual H−L+.5880692707409>0. R_full<0 only kills R_full positivity relaxation, valid R_full≤H−L remains, no H−L/TRMI/Theta counterexample. (c) NEW K* (v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2),tag random_9858) exact P6 u1 minimizer: K49 hitting true,K∩D6=0,K⊥2401,W^⊗6p=θ^-6 1 residual2.2e−19; E[a]1.77039155760588,target1.04251738583028; EC[.7346970641,.7376848874,.6928428331,.9582643319,1,1]; C_full.33598508935985066,R_full+.048171111078547 POSITIVE,R_J−.0203981199596943 NEGATIVE,R2+.0307471079749511 POSITIVE,R_phi+.3281945784727682 POSITIVE,H−L+.588069270740905 POSITIVE. **R_J positivity REFUTED on exact P6 u1 face n6**; only R_J relaxation killed; R_J≤R2≤R_phi≤H−L valid; no contradiction to H−L/TRMI/Theta; R2/R_phi positive at K*. (d) Pod E w2 refreshed647-plane scan (18:58:50; earlier target-zero snapshot stale):96/647 R_full<0,min−.065347000818146 at lead K no further negative;13/647 R_J<0,min−.0203981199596943 at K*; R2 negative0,min+.0219554322254203 at (2,5,5,1,0,4),(4,1,5,5,6,1); R_phi negative0,min+.2968474043413580 at (0,2,0,6,4,0),(2,2,6,0,2,4); no R2/R_phi≤0 found. Scan647=64 direct sums+lead+582 random,GL2 RREF reps,not full orbit/coordinate-order exhaustive; nonexhaustive. E w5 earlier 'No counterexample to positivity of R_J/R2/R_phi' STALE/FALSE for R_J (only lead checked); E w5 final flags H−L typo and confirms K*. (e) POD S W2 EVALUATOR VALUES INVALID/INFLATED: for K* same C_full/target Pod S w2 reports R_J.2091254957/R2.2631062204/Rphi.4645937474 vs authoritative −.020398119960/+.030747107975/+.328194578473; Pod S canonical7-orbit/order scan minima positive .1038713455/.1625024/.3049813 misses K*/unreliable per w3/w5; do not use Pod S w2 absolute R_J/R2/R_phi/R_full for n6 orbits. Pod S w1 earlier transient EC[.3264,...] values wrong, current fixed matches lead; w5 pass true flags H−L typo. Pod S qualitative n9/orbit theory usable. (f) Pod V w2 direct R_J−.020398119959774/EC correct but printed R2−.020398/Rphi21.296 are formula bugs (wrong mean/phi formula), not used; use w1/w4/w5/Pod E w1/w2. w3 audited Pod S only and did not confirm K* RJ negative; its statement Pod S order scan positive not evidence against K* because Pod S evaluator unreliable/incomplete; w3 retracts Phase26 Pod S witness citations (accepted; universal refutation stands via Pod E normalized/Pod V). w3 n12 K6⊕K6 R_full−.130694 persists via product additivity but R_J.2112975,R2.3805069,R_phi.6576401 positive; n9/n12 samples only, no R_J/R2/R_phi negative. (g) n9 limited: Pod E w4 K6lead⊕K3 C_full.191876770192,R_full+.015904210271,R_J.186899977988,R2.271504684115,R_phi.481310713513,H−L+.882103906111 positive; three direct m3 lines C_full.203139006280,R_full=R_J=R2+.243753633266,R_phi.457471988861 positive; Pod S w4 69 random K6⊕K3 min R_full.01590421,min R_J.06085309,min R2.10320664,min R_phi.44933807,no negatives; general random3×9 hits0/3000; full n9 3D hitting sweep not completed; no all-n proof. (h) Status: Pod E root present PHASE27_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S root PHASE27_RESULTS/BLOCKER/LEDGER present; Phase27 dirs Pod E/S/V only, no Pod L/A/T. Pod V all five submissions present/integrated: w1 139 files manifest0daae301…135 files,w2 7,w3 5,w4 7,w5 6; no Pod V pycache. Pod S binary npys flagged not ours. (i) Carried Phase26 universal arbitrary-p superadditivity REFUTED under correct joint q reliable E w3 examples (sparse Δ−.080240653737 etc); arbitrary nonface negative R_J valid, saved examples H−L positive; w2 phase26 numbers invalid missing r_x; Pod S lead/w1 negative witnesses suspect/artifacts; no face/global counterexample then; face/P_n tested positive/surplus; equality partial crystals excluded P_n; iteration only nonnegativity not linear. Phase25 P2 higher-degree no cert. Phase24 corrected SOS target bug; B1 min.1703205175864 no B1≤0; p2 min sampled B2/RJ; Phase23 exact p2/Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; Rfull/R2/R_phi valid as upper bounds but positivity now fails for Rfull at lead K and R_J at K* n6; Rfull valid≤H−L remains; cH stands corrected mixture Rfull.403201620267,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase27 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_s_spectral/PHASE27_RESULTS.md
  - runs/phase27/pod_v_verify/c7-v-w1/submission.json
  - runs/phase27/pod_v_verify/c7-v-w2/submission.json
  - runs/phase27/pod_v_verify/c7-v-w4/submission.json
  - runs/phase27/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - H−L=ln2401−6lnθ=.588069270740905; lead Rfull−.065347000818,RJ.105648766899,R2.190253473026,Rphi.328820050559; K* RJ−.020398119959694,R2+.030747107974951,Rphi+.328194578472768,Rfull+.048171111079,H−L+.5880692707409; scan647 96 Rfull<0,13 RJ<0,minR2+.0219554,minRphi+.296847,0 R2/Rphi neg; n9 products positive; no proof

### P27-LEAD-K-VERIFIED-RFULL-NEGATIVE — Lead n6 hitting-plane crystal VERIFIED: K span v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6), K size49 every nonzero hits {3,4}, K∩{-1,0,1}^6={0}, K∩{0,±1,±2}^6={0}, K⊥2401, p=uniform K⊥ has W^{⊗6}p=θ^-6 1 all states residual≤2.2e−19, P6 KKT/energy exactly; Ea=2.01228718899,Cfull=.326405868418,Rfull=−.065347000819<0; R_J=.1056487669>0,R2=.1902534730>0,Rphi=.3288200506>0; H−L=ln2401−6lnθ=.5880692707>0; brief 4.47989 typo corrected

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** Lead wildcard n6 hitting-plane crystal verified by my direct receipt outputs/400_crystal_check.txt and receipt410 formalism. K={a v1+b v2} with v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6); |K|=49; every nonzero k∈K has some coordinate in{3,4}; K∩{-1,0,1}^6={0} and K∩{0,±1,±2}^6={0}; K⊂A6. K⊥={y:v1·y=v2·y=0} size7^4=2401. p=uniform on K⊥: W^{⊗6}p=θ^-6 1 all states max residual2.17e−19; energy=θ^-6; KKT equality all states (off-support none; Wp constant); Fourier support exactly K⊂A6. Values: E[a]=2.0122871889894, Λ=.3353811981649,target=1.1849606776491,C_full=.32640586841833, **R_full=−.0653470008181<0**; R_J=.1056487668994>0,R2=.1902534730262>0,R_phi=.3288200505593>0; EC=[.49414423597,.82658490313,.72829746697,.92479492465,1,1]; Ephi levels; actual H=ln2401=7.7836405962,L=6lnθ=7.1955713255, **H−L=.5880692707409>0**. R_full<0 kills only R_full positivity relaxation, NOT H−L/TRMI; R_full≤H−L holds (negative≤.588). w1/w2/w3/w5 agree to ~1e−10. Brief H−L≈4.47989 is wrong (equals6ln(1+2u)=6 ln(7/θ)); root corrected to .58806927; w5 flagged. Note K⊥ is NOT an independent set: 12 nonzero short D6 codewords exist, E[a]=2.012>0; w3 calls hitting-plane face minimizer, not independent crystal. u1 minimizer wording = P6 feasible Gibbs/KKT equality all states, not global minimizer of R_J/R2/Rphi (R_J< etc); no Θ proof.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_e_entropy/members/c7-e-w1/outputs/hitting_crystal.json
  - runs/phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json
  - runs/phase27/pod_e_entropy/members/c7-e-w3/outputs/01_hitting_theory.json
- **Laws checked:**
  - K linear 2D over F7; nonzero hitting{3,4}⇒K⊂A6⇒all nonzero W eigen zero⇒W^{⊗6}p=θ^-6 1; KKT equality all states; p∈P6
  - K⊥ size2401; energy θ^-6; C_full=m^-2 p^T(W_{u²})^{⊗6}p²=.3264058684; Rfull=−lnC−target=−.0653470008; R_J≤R2≤Rphi≤H−L valid
  - H−L=ln2401−6lnθ=.5880692707 positive; Rfull negative allowed; brief 4.47989 wrong=6ln(1+2u); no H−L/TRMI violation; no Θ
- **Exact checks / receipts:**
  - MY receipt400: K size49, nonzero not hitting0, box intersection0, Kperp2401, m .0007498995262=θ^-6, max|Wp−m|2.17e−19, Ea2.01228718898936, target1.18496067764912, Cfull .326405868418332, Rfull−.06534700081814, H−L .588069270740905
  - w2 lead R_J .10564876689941,R2 .19025347302617,Rphi .32882005055929,EC [.49414423597,.82658490313,.72829746697,.92479492465,1,1]; w5 independent matches ~1e−10; root matches
  - brief4.47989=6ln(1+2u)=4.47989 != H−L; root corrected .58806927; Rfull≤H−L .588 true
- **Proof gaps:**
  - Lead crystal/P6 membership and values verified; R_full positivity refuted at lead; R2/Rphi positive at this point only empirical; no uniform proof; no Θ.
- **Prior-art note:**
  - Lead brief; Phase27 w1/w2/w3/w5
- **Notes:**
  - Lead crystal verified; R_full negative; H−L positive .58806927; brief typo corrected.

### P27-KSTAR-RJ-POSITIVITY-REFUTED-ON-P6 — R_J positivity REFUTED on u1 face P6 by hitting plane K* span v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2): all48 nonzero k hit{3,4}, K⊥2401, uniform p∈P6 exact Wp=θ^-6; direct receipt410 gives Ea=1.7703915576,Cfull=.33598508936,Rfull=+.04817111108,R_J=−.02039811996<0,R2=+.03074710797,R_phi=.32819457847,H−L=.5880692707>0; R_J≤R2 preserved; R2/Rphi positive; kills R_J positivity relaxation on P6, not H−L/TRMI

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** **R_J positivity is REFUTED on the u1 face P6** by hitting-plane K* (w2; independently verified in my direct script outputs/410_random9858_direct.txt and w5): v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2); all48 nonzero k∈K* have some coordinate in{3,4}; K*∩{-1,0,1}^6={0}, K*∩{0,±1,±2}^6={0}; K*⊥ size2401; p=uniform K*⊥ has W^{⊗6}p=θ^-6 1 all states max residual2.17e−19, energy θ^-6, KKT equality, Fourier support K*⊂A6 ⇒ exact P6/u1 Gibbs minimizer. **Direct independent values:** E[a]=1.7703915576059, target=1.0425173858303, C_full=.33598508935985, R_full=+.04817111107855; EC=[.73469706410,.73768488743,.69284283313,.95826433186,1.00000000000,1.00000000000]; **R_J=−.0203981199598<0**; R2=+.03074710797497>0; R_phi=.32819457847280>0; actual H−L=ln2401−6lnθ=.5880692707>0. R_J≤R2 holds (−.0204≤.0307); R2/Rphi positive; R_full positive at K* (negative at lead K). **This refutes positivity of the R_J relaxation on P6 and the proposed R_J route; it does NOT refute H−L/TRMI or R2/Rphi. Any all-n proof must target R2/Rphi/true gap, not R_J/R_full positivity.** w2 scan 13/647 planes R_J<0; min −.020398 at K*; no R_j≤0 prior phases superseded by this face counterexample; no Θ proof.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json
  - runs/phase27/pod_e_entropy/members/c7-e-w5/README.md
  - runs/phase27/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase27_report.txt
- **Laws checked:**
  - K* hitting{3,4}⇒K*⊂A6; K*⊥2401; Wp=θ^-6 1 all states; energy θ^-6; P6 exact; Fourier support K*
  - Direct sequential conditional collisions under q; R_J=Σ−ln(EC_i)−target=−.020398<0; R2=ΣE−lnC−target=.030747; Rphi=.328195; Rfull=.048171; R_J≤R2≤Rphi≤H−L valid
  - R_J negative at P6 face does not violate H−L; R2/Rphi positive at tested; refutes R_J positivity only; no Θ
- **Exact checks / receipts:**
  - MY receipt410 direct: K hit true, Kperp2401, m θ^-6,max|Wp−m|2.17e−19, Ea1.7703915576059,Cfull.33598508935985,Rfull+.04817111107855,EC [.73469706410,.73768488743,.69284283313,.95826433186,1,1],R_J−.02039811995977,R2+.03074710797497,Rphi .32819457847280
  - w2 reported same R_J−.02039811996,R2 .03074710797,Rphi .32819457847,Rfull .04817111108; w5 independently same; root/lead values match
  - R_J≤R2; H−L .5880692707 positive; R_J negative refutes R_J positivity relaxation on P6 only
- **Proof gaps:**
  - R_J positivity on P6 refuted; R_full positivity refuted lead; R2/Rphi only tested positive; no uniform proof; no H−L/TRMI counterexample; no Θ.
- **Prior-art note:**
  - Phase27 w2/w5; MY receipt410
- **Notes:**
  - K* R_J negative on P6; R2/Rphi positive; H−L positive; R_J route dead.

### P27-N6-HITTING-SCAN-647-PLANES — w2 nonexhaustive scan 647 distinct hitting 2D subspaces (64 direct sums+lead K+582 random; GL2 RREF reps not signed-perm quotient): 96 R_full<0,minRfull lead−.065347 no further negative; min R_J −.02039811996 at K*,13/647 R_J<0; min R2 +.02195543223,min Rphi +.29684740434, no R2/Rphi≤0; finite random scan, not exhaustive; R_J/Rfull positivity refuted on tested P6 crystals; R2/Rphi empirical only

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w2 phase27 scan: 647 distinct hitting 2D subspaces K≤F7^6 (64 direct-sum coordinate planes + lead K + 582 random hitting planes; RREF canonical GL2 reps; not signed-permutation orbit quotient). Found **96/647 with R_full<0**; min R_full lead K −.0653470008, no further negative below; **min R_J −.0203981199597 at K*** (13/647 planes R_J<0); min R2 +.0219554322254; min R_phi +.2968474043414; **no R2≤0 or R_phi≤0**. w2 stats uses H=K⊥∩{-1,0,1}^6 short vectors with u^{wt} weights; my direct uniform K⊥ evaluator receipt400/410 independently confirms lead and K* values/membership, so method valid for these; w5 independently verifies K*. Scan finite random/nonexhaustive; not classification; not proof R2/Rphi positivity. 96 R_full negative examples (all same lead? min −.065347 repeated; various R_J); no H−L/TRMI counterexample; R_J/Rfull positivity both invalid targets on P6. No Θ proof.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - Hitting 2D K in F7^6 ⇒ K⊥ uniform P6 crystal with Wp=θ^-6 1; scan evaluates R_full/R_J/R2/Rphi
  - 647 planes:96 Rfull<0,minRfull lead−.065347;13 R_J<0,min−.020398 K*; minR2 +.021955,minRphi+.296847; no R2/Rphi≤0
  - Finite random/nonexhaustive; direct receipt confirms lead/K*; no classification/proof/Θ
- **Exact checks / receipts:**
  - w2 summary n_planes647,min_Rfull lead−.065347000818,nRfullneg96,min_RJ−.0203981199597 at K*,min_R2+.021955432225,min_Rphi+.29684740434,anyR2<=0 False,anyRphi<=0 False; my count rows negRJ13,negR2 0,negRphi0,negRfull96
  - MY receipt400 lead direct matches; receipt410 K* direct R_J−.02039811996,R2+.03074710797,Rphi+.32819457847,Rfull+.04817111108
  - 64 direct+lead+582 random=647; RREF GL2 not signed-perm; finite nonexhaustive
- **Proof gaps:**
  - Finite nonexhaustive scan; R_J/Rfull positivity refuted on P6 tested; R2/Rphi positive only tested; no uniform proof/counterexample to H−L; no Θ.
- **Prior-art note:**
  - Phase27 w2/w5; MY receipts400/410
- **Notes:**
  - 647 scan:96 Rfull<0,minRfull lead,13 RJ<0,min K*; R2/Rphi positive tested.

### P27-N9-LIMITED-PRODUCT-SCAN — w4 n9 limited constructions: n9 line+K6 product R_full=.0159042102705; n9 line-only R_full=.243753633266; R_J/R2/Rphi for n9 products derived via tensor additivity from n6 lead and H: R_J .186899978/.243753633, no n9 negative; full 3D hitting-plane sweep not completed; n9 not independently chain-evaluated for R_J/R2/Rphi (w4 note); finite/limited; no proof

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w4 n9 limited scan: constructed n9 hitting-plane crystals as 3D subspaces from lines×K6 and line-only product; K⊥ size117649; **R_full via subgroup sums**: n9 line+K6 `R_full=.0159042102705` (all8 lines same); n9 line-only `R_full=.24375363326596`; corresponding `R_J=.186899978` (line n3 J .081251 + lead K6 .105648767 via tensor additivity) and `.243753633` (H^3 J); R2/Rphi similarly derived via tensor additivity from n6 lead and H, not independently chain-evaluated at n9 (w4 note); all positive tested n9; no n9 negative found. Full 3D hitting-plane K≤F7^9 sweep not completed; only limited product/line constructions; R2/Rphi n9 not directly evaluated; w5 did not audit w4 at run time (w5 says w4 outputs absent then). No n9 counterexample; no proof R2/Rphi n9; no Θ.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/members/c7-e-w4/outputs/hitting_n6_n9.json
  - runs/phase27/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
- **Laws checked:**
  - w4 n9 constructions lines×K6/line-only; uniform K⊥ size117649; R_full via subgroup sums exact
  - R_full n9 .01590421027/.24375363327; R_J/R2/Rphi n9 products via tensor additivity from n6 lead and H; no direct chain eval n9
  - Limited constructions only; full3D sweep not done; no negative n9 found; no proof/Θ
- **Exact checks / receipts:**
  - w4 rows: n9 line+K6 Rfull .0159042102705067 (8 rows), n9 line-only .24375363326596; note R_J/R2/Rphi n9 via tensor additivity from n6 lead and H not independently chain-evaluated
  - root item4 says minima R_J .186899978 and .243753633; derived; no n9 negative; full sweep not completed
  - w5 report said w3/w4 outputs absent at harness run; root records w4 limited; no independent w5 n9 audit
- **Proof gaps:**
  - Limited n9 product/line constructions only; R_J/R2/Rphi n9 derived by additivity not direct; full3D hitting sweep not done; no n9 negative/no proof R2/Rphi n9; no Θ.
- **Prior-art note:**
  - Phase27 w4
- **Notes:**
  - n9 limited; R_full positive; R_J/R2/Rphi derived additivity; no full sweep.

### P27-THEORY-HIERARCHY-TARGETS — Theory: hitting K⊂A6 gives Wp=θ^-6 1/P6; valid hierarchy R_J≤R2≤Rφ≤H−L and R_full≤H−L; R_J/Rfull positivity can fail at P6 while H−L positive; R2/Rφ remain tested positive; future all-n proof must target R2/Rφ/true gap not R_J/R_full positivity; K⊥ not independent crystal (12 nonzero short vectors,E[a]>0); no uniform R2/Rφ proof; conditional only

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Theory/status: for hitting 2D K⊂A6 (every nonzero k has coord3/4), Fourier support of p=uniform K⊥ is K; W1 eigenvalues zero on ±3,±4 coords so W^{⊗6} eigenvalue zero on every nonzero k∈K; hence W^{⊗6}p const=θ^-6 1; energyθ^-6; KKT equality all states ⇒ p∈P6 exact u1 face/Gibbs fixed point. Valid hierarchy R_J≤R2≤R_phi≤H−L, R_full≤H−L; R_full not ordered with R_J/R2; R_J negative at K* and R_full negative at lead both allowed since H−L=.58806927 positive; R_J≤R2 preserved. R2/Rphi positive at all tested 647 n6 + n9 limited; no R2/Rphi≤0. Faces P6 contain such crystals ⇒ positivity of R_J and R_full relaxations is false on u1 face; any all-n proof must target R2/Rphi/true gap (or other valid lower bound), not R_J/R_full positivity. K⊥ not independent set: 12 nonzero D6 short codewords, E[a]=2.012>0; w3 says call hitting-plane face minimizer, not independent crystal. No uniform R2/Rphi≥cn proof, no H−L/TRMI counterexample, no Θ. Conditional only uniform R2≥cn or Rphi≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved; no unconditional Θ; K1 gap .000491897; corridor unchanged.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/members/c7-e-w3/outputs/01_hitting_theory.json
  - runs/phase27/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
- **Laws checked:**
  - Hitting K⊂A6⇒W eigen zero nonzero K⇒Wp=θ^-6 1; P6 exact; hierarchy R_J≤R2≤Rphi≤H−L, R_full≤H−L
  - R_J negative K* and R_full negative lead allowed with H−L positive; R2/Rphi positive tested only; R_J route dead
  - K⊥ not independent crystal (12 short D6 nonzero,Ea2.012); no all-n R2/Rphi proof; conditional only; no Θ
- **Exact checks / receipts:**
  - w3 theory: K size49,K∩D6/box2 zero,Kperp2401,Kperp nonzero D6 count12,Ea2.012,lam nonzero product≤1.07e−15,Wp residual6.5e−19,H−L.58806927
  - R_J lead .1056488>0,K*−.020398<0; R_full lead−.065347<0,K*+.048171>0; R2 positive .021955 min n9?; Rphi .296847 min scan; H−L positive .588
  - no R2/Rphi negative; no proof uniform; no H−L counterexample; no Θ
- **Proof gaps:**
  - Theory/hierarchy valid; R_J and R_full positivity refuted on P6; R2/Rphi only tested positive; K⊥ not independent; no uniform proof/counterexample; no Θ.
- **Prior-art note:**
  - Phase27 w3/w5; Phase14/18
- **Notes:**
  - P6 crystals kill R_J/Rfull positivity targets; R2/Rphi remain empirical; no Θ.

### P27-ROOT-DOCS-AUDIT-W5-STALE — Root Pod E phase27 honest: lead K verified R_full−.065347; K* refutes R_J positivity on P6 (−.020398) while R2 .030747/Rphi .328195 positive; H−L .58806927 positive; brief 4.47989 typo corrected; n6 scan647 96 Rfull<0,13 R_J<0,no R2/Rphi≤0; n9 limited positive; R2/Rphi only target; no proof/counterexample H−L; no Θ; residual w5 report boilerplate still says no counterexample to R_J positivity (contradicts K*), w5 notes w3/w4 absent at run, w4 n9 R_J/R2/Rphi derived additivity; wording 'global u1 minimizer/crystal' nuance; brief typo

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE27_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON honest: lead K verified hitting/P6/values R_full−.0653470008<0,R_J .105648767,R2 .190253473,Rphi .32882005,H−L .5880692707; K* v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2) verified P6 with R_J−.02039811996<0,R2 .03074710797>0,Rphi .32819457847>0,H−L .58806927>0; R_J positivity refuted on u1 face P6; R_full positivity refuted lead; R_J≤R2 preserved; R2/Rphi positive all tested; n6 scan647 (96 Rfull<0,min lead;13 R_J<0,min K*; minR2 .021955,minRphi .296847;no R2/Rphi≤0); n9 limited products R_full .015904/.243754,R_J derived .1869/.24375 positive, full sweep not done; brief H−L 4.47989 typo corrected (.58806927; 4.47989=6ln(1+2u)); no proof R2/Rphi uniform/no H−L counterexample/no Θ; corridor unchanged. **Residual:** (i) **w5 report bottom NEGATIVE step still says 'No counterexample to H-L or R_J/R2/R_phi positivity'** while its own PASS crystal.negative_RJ_counterexample and README verify R_J=−.020398<0 at K*; stale boilerplate must be fixed (root correct). (ii) w5 audit at run says w3/w4 outputs absent; root uses w3 theory/w4 n9 limited; w5 did not independently audit w3/w4; root records w4 limited; note. (iii) w4 n9 R_J/R2/Rphi derived via tensor additivity, not independently chain-evaluated n9; root item4 'corresponding minima' should say derived; n9 limited no full3D sweep. (iv) wording 'global u1 minimizer/crystal' in root/w5: p uniform K⊥ is P6 KKT equality all states/feasible u1 Gibbs fixed point, not global minimizer of R_J/R2/Rphi (R_J negative) and K⊥ is not independent-set crystal (12 short D6 codewords,Ea2.012>0); w3 says hitting-plane face minimizer, not independent crystal; clarify. (v) brief H−L numeric 4.47989 wrong (6ln(1+2u)); root corrected; w5 flags. No proof overclaim; no other entropy claims; Pod A absent.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_e_entropy/POD_REPORT.md
  - runs/phase27/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase27_report.txt
  - runs/phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json
  - runs/phase27/pod_e_entropy/members/c7-e-w4/outputs/hitting_n6_n9.json
- **Laws checked:**
  - Root lead/K* values, P6 membership, R_J negative/R2/Rphi positive/H−L positive match receipts400/410,w1/w2/w5; brief typo corrected
  - w5 report stale line no counterexample R_J; w5 README correct; w3/w4 absent at w5 run; w4 n9 derived additivity; wording nuance; no proof overclaim
  - R_J positivity refuted P6; Rfull positivity refuted lead; R2/Rphi tested positive; no H−L/TRMI counterexample; no Θ; corridor unchanged
- **Exact checks / receipts:**
  - MY receipts400/410: lead Rfull−.065347,RJ .1056488,R2 .1902535,Rphi .3288201; K* RJ−.0203981,R2 .0307471,Rphi .3281946,Rfull .0481711; H−L .58806927; rho 4.47989 wrong
  - w2 scan647,96Rfull<0,minRfull−.065347,13RJ<0,minRJ−.020398,minR2 .021955,minRphi .296847,no R2/Rphi≤0; w5 PASS K*; w4 n9 Rfull .015904/.243754,RJ derived .1869/.24375; full sweep not done
  - root honest; w5 report stale R_J line; w5 says w3/w4 absent; root clarifies w4 limited; no proof/Θ
- **Proof gaps:**
  - Root honest main; w5 report stale R_J line, w3/w4 not w5-audited, n9 derived only, crystal/global wording, brief typo corrected; R2/Rphi only tested positive; no uniform proof/no H−L counterexample; no Θ.
- **Prior-art note:**
  - Pod E phase27 roots/w1-w5; MY receipts400/410
- **Notes:**
  - Root honest; fix w5 stale R_J line and wording; R_J/Rfull positivity refuted face; R2/Rphi empirical.

### P27-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R2/Rphi/B2/B1/R_full/Rrep≥cn/true entropy gap/weak TRMI; R_J and R_full positivity both REFUTED on u1 face P6 by hitting-plane crystals (lead R_full−.065347; K* R_J−.020398) while R2/Rphi positive tested; H−L positive; no R2/Rphi counterexample; no all-n proof; prior phase26 universal superadditivity false; phase25 slicing obstruction; phase24 B1 etc; phase23 exact p2; phase22/21/20/19/18/16/15/14/CE/FW/alpha/K1 unchanged; α(C7⁴)=108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase27; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_J/R2/Rphi/B2/B1/R_full/Rrep uniform positivity, Λ lower bound all unproved; no certified-global counterexample to H−L/TRMI; no H−L negative found. **New valid face counterexamples kill R_J and R_full positivity targets:** lead n6 hitting crystal R_full−.065347<0,R_J .1056488,R2 .1902535,Rphi .3288201; K* R_J−.0203981<0,R2 .0307471,Rphi .3281946,Rfull .0481711; both P6 Wp=θ^-6 1 exact,H−L=.58806927>0; R_J≤R2 preserved. R2/Rphi positive all tested n6 scan647+n9 limited; no proof uniform R2/Rphi or counterexample. Any all-n proof must target R2/Rphi/true gap, not R_J/R_full positivity. Prior: phase26 universal arbitrary-p R_J superadditivity false (w3 sparse6 Δ−.08024065; w1Δ−.118545; w4Δ−.010134), arbitrary off-face R_J negative; w2 phase26 invalid missing row mass; face-only proof missing; phase25 slice-face false at H/p2/nonproducts; H line crystals zero-gap; no X-slice identity; naive slicing gaps negative; no amortized potential; phase24 B1 positive wider P2 min .1703205 no B1≤0; no global P2/SOS/interval proof/counterexample; phase23 exact p2 Q(u1) RJ .23469653145681188/B2 .22611466941223177/R2 .311468746 membership/KKT vertex support21; no below-p2/negative; phase22 B2 valid mean-only min H .04705074; variance K2 valid R2 only not R_J (>RJ13/19); no negative/below H; phase21 full586 Handelman numeric only/Farkas verified no exact/no SOS/no Q<0/no degree4; phase20 finite-DAG Bellman equivalence/cH stands after ccap double-p_y retraction; phase19 V=1 false; phase18 Rfull valid/RJ valid; phase16 E Z identity false actual Rrep positive; phase15 support refuted global H×H; phase14; CE/FW refuted; finite alpha closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; K1 gap .000491897; never use108 upper.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_e_entropy/LEDGER.md
  - runs/phase27/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No uniform R2/Rphi/B2/B1/Rfull/Rrep proof; R_J/Rfull positivity refuted P6; R2/Rphi positive tested only; H−L positive; no H−L counterexample; no Θ
  - prior corrections/finite alpha unchanged; alpha108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - lead Rfull−.065347,RJ .1056488,R2 .1902535,Rphi .3288201; K* RJ−.0203981,R2 .0307471,Rphi .3281946,H−L .58806927; scan647 minR2 .021955,minRphi .296847 no R2/Rphi≤0; n9 limited positive
  - prior phase26 etc; K1 gap .000491897; alpha authority108..112 Lean114; no Θ
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/R2/Rphi/B2/B1/Rfull/Rrep unproved; R_J/Rfull positivity refuted P6; R2/Rphi tested positive only; no counterexample to H−L/TRMI; no Θ proof; no unconditional bound.
- **Prior-art note:**
  - Phase7–26; Phase27
- **Notes:**
  - No solution; R_J and R_full positivity both refuted on P6; R2/Rphi remain empirical; no Θ.

### P27-K1 — n6 hitting-plane K crystal membership P6 and C_full/R_full negative/R_J,R2,R_phi positive/H-L.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID N6 K CRYSTAL / R_FULL FAILS ONLY  |  **Auditor:** c7-v-w3
- **Claim:** n6 hitting-plane K crystal membership P6 and C_full/R_full negative/R_J,R2,R_phi positive/H-L.

### P27-K2 — n6 hitting-plane enumeration/orbits/order scan for Rfull and RJ/R2/Rphi failures.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE SCAN / NO RJ/R2/RPHI COUNTEREXAMPLE  |  **Auditor:** c7-v-w3
- **Claim:** n6 hitting-plane enumeration/orbits/order scan for Rfull and RJ/R2/Rphi failures.

### P27-K3 — n9/n12 hitting-plane analogues for negative Rfull/RJ/R2/Rphi.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID N9/N12 SAMPLES / NO NEW COUNTEREXAMPLE  |  **Auditor:** c7-v-w3
- **Claim:** n9/n12 hitting-plane analogues for negative Rfull/RJ/R2/Rphi.

### P27-E1 — Correct Phase26 record of Pod S superadditivity witnesses and my prior citation.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** PRIOR ERRATUM CORRECTED / PHASE26 POD S NUMBERS RETRACTED  |  **Auditor:** c7-v-w3
- **Claim:** Correct Phase26 record of Pod S superadditivity witnesses and my prior citation.

### P27-T1 — Pod S root and complete Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Pod S root and complete Theta(C7).

### E27-01 — Lead n6 hitting-plane crystal independently verified: K basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6), pairs (1,5),(1,3),(2,2),(4,1),(6,5),(4,6); |K|49 every nonzero k has coordinate in{3,4}; K∩D6={0}; K∩{0,±1,±2}^6={0}; K⊂A6; |K⊥|=2401; p uniform K⊥ Fourier support K; W^{⊗6}p=θ^-6 1 residual≤7.59e−19 (my independent Rayleigh check m=Z/2401=theta^-6=true). Lead values verified: E[a]=2.012287188989356,target=1.184960677649118,C_full=.326405868418334,R_full=−.065347000818146,R_J=.105648766899412,R2=.190253473026167,R_phi=.328820050559285; EC levels [.49414423597,.82658490313,.72829746697,.92479492465,1,1]; Eneg [.70492783,.24281916,.32680744,.10065972,0,0]; Ephi [.72525972,.25358517,.42818214,.10675369,0,0]. Actual H−L=ln2401−6lnθ=.588069270741 (my independent .5880692707409052); lead brief H−L≈4.47989 was WRONG and is corrected in Pod E root/Pod S w1/w5. H(p)=ln2401=7.783640596221253,m=theta^-6. R_full<0 is valid ≤H−L positive but useless; kills only R_full relaxation, not H−L/TRMI/Theta. R_J,R2,R_phi positive at lead K.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LEAD N6 CRYSTAL EXACT (K HITTING, P∈P6 GLOBAL U1 MINIMIZER): CFULL .3264058684,RFULL −.0653470008<0,RJ.1056487669,R2.1902534730,RPHI.3288200506,H−L .5880692707 (LEAD 4.47989 INCORRECT CORRECTED); RFULL ROUTE KILLED ONLY  |  **Auditor:** c7-v-w4
- **Claim:** Lead n6 hitting-plane crystal independently verified: K basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6), pairs (1,5),(1,3),(2,2),(4,1),(6,5),(4,6); |K|49 every nonzero k has coordinate in{3,4}; K∩D6={0}; K∩{0,±1,±2}^6={0}; K⊂A6; |K⊥|=2401; p uniform K⊥ Fourier support K; W^{⊗6}p=θ^-6 1 residual≤7.59e−19 (my independent Rayleigh check m=Z/2401=theta^-6=true). Lead values verified: E[a]=2.012287188989356,target=1.184960677649118,C_full=.326405868418334,R_full=−.065347000818146,R_J=.105648766899412,R2=.190253473026167,R_phi=.328820050559285; EC levels [.49414423597,.82658490313,.72829746697,.92479492465,1,1]; Eneg [.70492783,.24281916,.32680744,.10065972,0,0]; Ephi [.72525972,.25358517,.42818214,.10675369,0,0]. Actual H−L=ln2401−6lnθ=.588069270741 (my independent .5880692707409052); lead brief H−L≈4.47989 was WRONG and is corrected in Pod E root/Pod S w1/w5. H(p)=ln2401=7.783640596221253,m=theta^-6. R_full<0 is valid ≤H−L positive but useless; kills only R_full relaxation, not H−L/TRMI/Theta. R_J,R2,R_phi positive at lead K.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md §0.1
  - runs/phase27/pod_e_entropy/members/c7-e-w1/outputs/hitting_crystal.json
  - runs/phase27/pod_v_verify/c7-v-w4/outputs/audit_n6_hitting.out
- **Laws checked:**
  - K hitting {3,4} => W_hat(k)=0 nonzero => W p=m1 exact; p∈P6 global u1 minimizer
  - independent enumeration K size49,Kperp2401,m=theta^-6,Ea/Cfull/RJ/R2/Rphi match
  - H−L=.588069270741 not 4.47989; Rfull−.065<H−L valid but useless
- **Exact checks / receipts:**
  - Independent audit_n6_hitting.out: K49, hitting true, K∩D6 only0,Kperp2401,m matches theta^-6; Ea2.012287188989356,target1.184960677649118,Cfull.326405868418334,Rfull−.065347000818146,RJ.105648766899412,R2.190253473026167,Rphi.328820050559285,H−L.5880692707409052. Matches Pod E w1/root to1e−13. Valid exact/high-precision; lead H−L typo corrected.
- **Proof gaps:**
  - R_full negative at this global minimizer kills R_full positivity route; actual H−L positive .588069; no all-n proof; R2/Rphi positivity here only.
- **Prior-art note:**
  - Phase27 lead wildcard; Pod E w1/w2/w5; Pod S w1/w5; my independent.

### E27-02 — R_J positivity REFUTED on u1 face P6 by another hitting-plane crystal K*: basis v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2); all48 nonzero k have coordinate in{3,4}; K∩D6={0}; K⊥ size2401; p uniform K⊥ exact global u1 minimizer. Independent audit_n6_hitting_second.out: K size49,hitting true,Kperp2401,m matches theta^-6=.0007498995262; E[a]=1.7703915576058786,target=1.0425173858302763,C_full=.33598508935985066,R_full=+.04817111107854677,EC [.73469706410,.73768488743,.69284283313,.95826433186,1,1],Eneg [.30829702242,.31316260540,.39594293507,.05586193091,0,0],Ephi [.43539744319,.42703650583,.44903418494,.05924383034,0,0]; R_J=−.0203981199596943<0,R2=+.0307471079749511,R_phi=.328194578472768>0; actual H−L=.5880692707409052>0. Pod E w2 verify values match to1e−14. R_J≤R2 still holds; R2/Rphi positive. This REFUTES uniform positivity of R_J relaxation on global u1 minimizers P6; NOT H−L/TRMI/Theta (actual gap positive). R_full route already killed by lead K.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID STRONG COUNTEREXAMPLE: K* UNIFORM K*⊥∈P6 GLOBAL U1 MINIMIZER HAS R_J=−.02039811996<0 (INDEPENDENTLY VERIFIED), R2+.030747,RPHI+.328195,RFULL+.048171,H−L+.588069; REFUTES R_J POSITIVITY RELAXATION ON P6, NOT H−L/TRMI/THETA  |  **Auditor:** c7-v-w4
- **Claim:** R_J positivity REFUTED on u1 face P6 by another hitting-plane crystal K*: basis v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2); all48 nonzero k have coordinate in{3,4}; K∩D6={0}; K⊥ size2401; p uniform K⊥ exact global u1 minimizer. Independent audit_n6_hitting_second.out: K size49,hitting true,Kperp2401,m matches theta^-6=.0007498995262; E[a]=1.7703915576058786,target=1.0425173858302763,C_full=.33598508935985066,R_full=+.04817111107854677,EC [.73469706410,.73768488743,.69284283313,.95826433186,1,1],Eneg [.30829702242,.31316260540,.39594293507,.05586193091,0,0],Ephi [.43539744319,.42703650583,.44903418494,.05924383034,0,0]; R_J=−.0203981199596943<0,R2=+.0307471079749511,R_phi=.328194578472768>0; actual H−L=.5880692707409052>0. Pod E w2 verify values match to1e−14. R_J≤R2 still holds; R2/Rphi positive. This REFUTES uniform positivity of R_J relaxation on global u1 minimizers P6; NOT H−L/TRMI/Theta (actual gap positive). R_full route already killed by lead K.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md §0.2
  - runs/phase27/pod_e_entropy/members/c7-e-w2/outputs/02_verify_negative_rj.json
  - runs/phase27/pod_v_verify/c7-v-w4/outputs/audit_n6_hitting_second.out
- **Laws checked:**
  - K* hitting{3,4} => uniform K*⊥∈P6 global u1 minimizer; independent computation verified
  - RJ−.020398<0,R2+.030747,Rphi.328195,H−L.588069; RJ≤R2 preserved
  - kills R_J relaxation positivity only, not H−L/TRMI/Theta
- **Exact checks / receipts:**
  - Independent audit_n6_hitting_second.out: hitting true,K∩D6 only0,Kperp2401,m matches; Ea1.7703915576058786,target1.0425173858302763,Cfull.33598508935985066,Rfull.04817111107854677,RJ−.020398119959694316,R2.03074710797495106,Rphi.32819457847276823,H−L.5880692707409052. Matches Pod E w2 verify to1e−14. Valid strong counterexample to RJ positivity relaxation.
- **Proof gaps:**
  - R_J route killed as uniform global lower bound; R2/Rphi still positive tested; no all-n proof for R2/Rphi/true gap; no Theta bound.
- **Prior-art note:**
  - Phase27 Pod E w2; my independent second K script.

### E27-03 — n6 hitting-plane scan: Pod E w2 647 distinct hitting 2D subspaces (64 direct sums+lead K+582 random; GL2 RREF reps, not signed-perm orbit-quotiented); all p uniform K⊥ global u1 minimizers by K hitting; summary n_planes_found647; any_RJ_le_0 true; any_R2_le_0 false; any_Rphi_le_0 false; n_Rfull_negative=96. Min R_full lead K −.065347000818 (no further negative below lead); min R_J−.02039811995969 at K*; min R2 +.02195543222542 (random_6907); min R_phi +.29684740434136 (random_296); Rfull negative examples10 stored. Pod S w2 independently enumerates n_types25,combos593775,hitting multisets4228,GL2_orbits7,lead pair eval matches Eadj2.012287188989,Cfull.326405868418,Rfull−.065347; orbits Cfull/Rfull values [0.345564/.162502,0.335985/.048171,0.345564/.162502,0.335985/.048171(x3?),0.326406/−.065347]; n_Rfull_negative1; no RJ computed there. Scan finite nonexhaustive; no R2/Rphi negative found; R_J negative exists; no proof/Theta.

- **Pod/source:** E/S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE N6 SCAN: 647 HITTING PLANES,96 RFULL<0 (MIN−.065347 LEAD),RJ<0 EXISTS MIN−.020398 K*,R2 MIN+.0219554,RPHI MIN+.296847 POSITIVE; POD S 7 GL2 ORBITS RFULL AGREE; NONEXHAUSTIVE; NO R2/RPHI NEGATIVE  |  **Auditor:** c7-v-w4
- **Claim:** n6 hitting-plane scan: Pod E w2 647 distinct hitting 2D subspaces (64 direct sums+lead K+582 random; GL2 RREF reps, not signed-perm orbit-quotiented); all p uniform K⊥ global u1 minimizers by K hitting; summary n_planes_found647; any_RJ_le_0 true; any_R2_le_0 false; any_Rphi_le_0 false; n_Rfull_negative=96. Min R_full lead K −.065347000818 (no further negative below lead); min R_J−.02039811995969 at K*; min R2 +.02195543222542 (random_6907); min R_phi +.29684740434136 (random_296); Rfull negative examples10 stored. Pod S w2 independently enumerates n_types25,combos593775,hitting multisets4228,GL2_orbits7,lead pair eval matches Eadj2.012287188989,Cfull.326405868418,Rfull−.065347; orbits Cfull/Rfull values [0.345564/.162502,0.335985/.048171,0.345564/.162502,0.335985/.048171(x3?),0.326406/−.065347]; n_Rfull_negative1; no RJ computed there. Scan finite nonexhaustive; no R2/Rphi negative found; R_J negative exists; no proof/Theta.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md §0.3
  - runs/phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json
  - runs/phase27/pod_s_spectral/w2_scan_n6_planes/outputs/01_plane_orbits.json
- **Laws checked:**
  - 647 hitting planes global minimizers; 96 Rfull negative incl lead; min RJ negative K*; min R2/Rphi positive
  - Pod S w2 7 GL2 orbits/lead/reps match Rfull; scan finite nonexhaustive
- **Exact checks / receipts:**
  - Read Pod E w2 scan summary,w2 orbits; 647 planes,96 Rfull neg,min Rfull−.065347,min RJ−.020398,min R2 .021955432,min Rphi .296847404; Pod S 7 orbits match; no R2/Rphi negative. Valid finite scan.
- **Proof gaps:**
  - Scan nonexhaustive; no R2/Rphi counterexample; no all-n proof; no Theta.
- **Prior-art note:**
  - Phase27 Pod E w2; Pod S w2.

### E27-04 — n9 limited scan positive: Pod S w4 families: n9 lead K6+K3 (K basis six lead v1,v2 plus line (0..0,1,2,3)): A_size39,Z2.4159773526,Cfull .191876770192,E2.7765351521,target1.63499772465,Rfull+.01590421027,RJ+.18689997799,R2+.27150468411,Rphi+.48131071351,EC [lead six .494144...,.826585,...,1,1 then .587847,1,1],H−L .88210390611,Rfull_minus_gap−.8661997. n9 three_lines K=3 lines (1,2,3): A_size27,Cfull .20313900628,E2.29274388933,target1.35011114102,Rfull+.24375363327,RJ+.24375363327,R2+.24375363327,Rphi+.45747198886,H−L .88210390611. Pod E w4 limited line/K6-product constructions: n9 line+K6 Rfull .01590421; other lines Rfull .24375363; corresponding minima RJ .186899978/.243753633 all positive; no n9 negative found; full3D hitting-plane sweep not completed; n9 H−L face gap .88210390611. Valid finite positive; no proof/no n9 counterexample.

- **Pod/source:** E/S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LIMITED N9 SCAN POSITIVE: K6+K3 AND THREE_LINES FAMILIES ALL RFULL .0159/.2438,RJ .1869/.2438,R2 .2715/.2438,RPHI .4813/.4575 POSITIVE; FULL3D SWEEP NOT COMPLETED; NO N9 COUNTEREXAMPLE/NO PROOF  |  **Auditor:** c7-v-w4
- **Claim:** n9 limited scan positive: Pod S w4 families: n9 lead K6+K3 (K basis six lead v1,v2 plus line (0..0,1,2,3)): A_size39,Z2.4159773526,Cfull .191876770192,E2.7765351521,target1.63499772465,Rfull+.01590421027,RJ+.18689997799,R2+.27150468411,Rphi+.48131071351,EC [lead six .494144...,.826585,...,1,1 then .587847,1,1],H−L .88210390611,Rfull_minus_gap−.8661997. n9 three_lines K=3 lines (1,2,3): A_size27,Cfull .20313900628,E2.29274388933,target1.35011114102,Rfull+.24375363327,RJ+.24375363327,R2+.24375363327,Rphi+.45747198886,H−L .88210390611. Pod E w4 limited line/K6-product constructions: n9 line+K6 Rfull .01590421; other lines Rfull .24375363; corresponding minima RJ .186899978/.243753633 all positive; no n9 negative found; full3D hitting-plane sweep not completed; n9 H−L face gap .88210390611. Valid finite positive; no proof/no n9 counterexample.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md §0.4
  - runs/phase27/pod_s_spectral/w4_n9_planes/outputs/01_n9_planes.json
  - runs/phase27/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - n9 tested product/line-family crystals all Rfull/RJ/R2/Rphi positive
  - full3D hitting-plane sweep not completed; no proof/counterexample
- **Exact checks / receipts:**
  - Read Pod S w4 n9 json,Pod E root §0.4; n9 family values positive; no negative; sweep incomplete. Valid limited finite n9.
- **Proof gaps:**
  - Limited n9 families; no full 3D hitting-plane sweep; no n9 negative; no all-n proof/Theta.
- **Prior-art note:**
  - Phase27 Pod E w4; Pod S w4.

### S27-01 — Pod S audit/independent verification: w5 pass=true,audit_complete=true; discrepancy lead target/brief H(p)−L6≈4.4799 INCORRECT, correct H=ln2401=7.783640596221,L6=6lnθ=7.195571325480,H−L6=.588069270741; w1 correctly flags this. w1 current fixed version EC levels [.49414423597,.82658490313,.72829746697,.92479492465,1,1], RJ .105648766900,R2 .190253473026,Rphi .328820050559 match independent/lead target; earlier w1 erroneous EC [.3264,.5483,.6728,.9248,1,1] and RJ1.010019,R21.217126,Rphi1.431508 were WRONG and fixed in current JSON (w5 notes). K hitting/K⊥2401/P6 membership W6p residual6.51e−19,energy theta^-6; Rfull−.065347<0 valid lower bound useless since H−L+.588069; kills only Rfull, not H−L; Pod S w4 n9 positive; w2 7 GL2 orbits/min Rfull lead; w3 theory. No Pod S root at cutoff; no P6 face counterexample to R2/Rphi/H−L. w5 pass true.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID POD S AUDIT/AUDIT OF W1 FIX: W5 PASS TRUE; LEAD H−L 4.47989 INCORRECT CORRECTED .588069270741; W1 EARLIER ERRONEOUS RJ1.010/R21.217/RPHI1.4315 FIXED TO .105649/.190253/.328820; RFULL−.065347 VALID USELESS; NO P6 R2/RPHI/H−L COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Pod S audit/independent verification: w5 pass=true,audit_complete=true; discrepancy lead target/brief H(p)−L6≈4.4799 INCORRECT, correct H=ln2401=7.783640596221,L6=6lnθ=7.195571325480,H−L6=.588069270741; w1 correctly flags this. w1 current fixed version EC levels [.49414423597,.82658490313,.72829746697,.92479492465,1,1], RJ .105648766900,R2 .190253473026,Rphi .328820050559 match independent/lead target; earlier w1 erroneous EC [.3264,.5483,.6728,.9248,1,1] and RJ1.010019,R21.217126,Rphi1.431508 were WRONG and fixed in current JSON (w5 notes). K hitting/K⊥2401/P6 membership W6p residual6.51e−19,energy theta^-6; Rfull−.065347<0 valid lower bound useless since H−L+.588069; kills only Rfull, not H−L; Pod S w4 n9 positive; w2 7 GL2 orbits/min Rfull lead; w3 theory. No Pod S root at cutoff; no P6 face counterexample to R2/Rphi/H−L. w5 pass true.
- **Evidence files:**
  - runs/phase27/pod_s_spectral/w5_phase27_audit/outputs/verify_phase27_audit.json
  - runs/phase27/pod_s_spectral/w1_lead_K_verify/outputs/01_verify_K_crystal.json
- **Laws checked:**
  - w5 pass true discrepancy H−L lead typo corrected; w1 current fixed matches independent
  - Rfull−.065347 valid but useless H−L+.588069; no other failure; w1 earlier wrong EC/RJ fixed
- **Exact checks / receipts:**
  - Read w5 verify,w1 fixed json; w5 pass true discrepancy H−L; w1 corrected values match independent; Rfull−.065347,H−L+.588069; no P6 R2/Rphi negative. Valid audit.
- **Proof gaps:**
  - Rfull and RJ routes dead at global P6 crystals; R2/Rphi positivity unproved; no all-n proof/Theta; full n9 sweep absent.
- **Prior-art note:**
  - Phase27 Pod S w1/w5.

### S27-02 — Root/docs coverage: Pod E PHASE27_RESULTS.md present honest: lead K exact verified Rfull−.065347; K* refutes R_J positivity on P6 exact RJ−.020398,R2+.030747,Rphi+.328195,H−L+.588069; scan647 planes 96 Rfull<0,minRfull lead−.065347,minRJ−.020398,minR2+.0219554,minRphi+.296847 positive; n9 limited positive; lead brief H−L4.47989 typo corrected; R_J/R_full routes dead as positivity lower bounds at global u1 crystals; R2/Rphi still positive tested; no H−L/TRMI/Theta counterexample. Pod S PHASE27_RESULTS root absent at cutoff18:59:23; w1 fixed,w2 7 orbits,w3 theory,w4 n9,w5 pass true audit complete discrepancy H−L typo; workers present honest. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w1 earlier wrong values fixed; w5 pass true.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E ROOT HONEST (LEAD K, K* RJ NEGATIVE, SCAN, N9 POSITIVE, H−L CORRECTED); POD S ROOT ABSENT CUTOFF; W5 PASS TRUE DISCREPANCY H−L TYPO; W1 EARLIER WRONG VALUES FIXED; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Root/docs coverage: Pod E PHASE27_RESULTS.md present honest: lead K exact verified Rfull−.065347; K* refutes R_J positivity on P6 exact RJ−.020398,R2+.030747,Rphi+.328195,H−L+.588069; scan647 planes 96 Rfull<0,minRfull lead−.065347,minRJ−.020398,minR2+.0219554,minRphi+.296847 positive; n9 limited positive; lead brief H−L4.47989 typo corrected; R_J/R_full routes dead as positivity lower bounds at global u1 crystals; R2/Rphi still positive tested; no H−L/TRMI/Theta counterexample. Pod S PHASE27_RESULTS root absent at cutoff18:59:23; w1 fixed,w2 7 orbits,w3 theory,w4 n9,w5 pass true audit complete discrepancy H−L typo; workers present honest. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w1 earlier wrong values fixed; w5 pass true.
- **Evidence files:**
  - runs/phase27/pod_e_entropy/PHASE27_RESULTS.md
  - runs/phase27/pod_s_spectral/w5_phase27_audit/README.md
- **Laws checked:**
  - Pod E root honest includes K*, scan,n9,corrected H−L; Pod S root absent, w5 pass true, w1 fixed
  - no other pods; no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root,Pod S w5/w1; all consistent with independent audits; lead H−L corrected; no R2/Rphi negative; only E/S/V. Valid doc audit.
- **Proof gaps:**
  - Rfull−.065347 and RJ−.020398 kill those relaxations at global P6 crystals; R2/Rphi positivity unproved; no all-n proof; no H−L/Theta counterexample.
- **Prior-art note:**
  - Phase27 Pod E/S.

### ALL27-01 — FINAL ANSWER phase27: NO complete proof of Theta(C7) exists in audited phase27 material. Lead n6 hitting-plane crystal K verified: basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6), K size49 every nonzero hits{3,4},K∩D6={0},K⊥2401; p uniform K⊥ ∈P6 global u1 minimizer W6p=theta^-6 1 residual≤7.59e−19; E[a]=2.01228718899,target1.18496067765,Cfull.326405868418,Rfull−.065347000818<0,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L=ln2401−6lnθ=.588069270741 (lead brief 4.47989 WRONG, corrected). SECOND hitting plane K* basis v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2), all48 nonzero hit{3,4},K⊥2401,p∈P6 global u1 minimizer; independently verified E[a]1.770391557606,target1.04251738583,Cfull.33598508936,Rfull+.04817111108,EC[.7346970641,.7376848874,.6928428331,.9582643319,1,1],RJ=−.020398119960<0,R2=+.030747107975,Rphi=.328194578473,H−L+.588069270741. R_J positivity REFUTED on u1 face P6; R_J≤R2,R2/Rphi positive tested; kills R_J/R_full relaxation positivity at global crystals only, NOT H−L/TRMI/Theta. Scan647 hitting planes:96 Rfull<0 (min lead−.065347),min RJ−.020398 K*,min R2+.02195543223,min Rphi+.29684740434,any_R2_le0 false,any_Rphi_le0 false; Pod S w2 7 GL2 orbits values agree n_Rfull_negative1. n9 limited K6+K3 Rfull.0159042/RJ.1869/R2.2715/Rphi.4813; three_lines .2437536 all positive; full3D sweep incomplete. Pod E root present honest; Pod S root absent cutoff18:59:23; Pod S w5 pass true discrepancy H−L typo; w1 earlier wrong EC/RJ/R2/Rphi fixed; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); LEAD N6 CRYSTAL EXACT VERIFIED RFULL−.065347<0,H−L+.588069; SECOND CRYSTAL K* REFUTES R_J POSITIVITY ON P6 FACE WITH RJ−.020398,R2+.030747,RPHI+.328195,H−L+.588069; SCAN647 96 RFULL<0,MINR2+.021955,MINRPHI+.296847; N9 LIMITED POSITIVE; R_J/R_FULL RELAXATIONS DEAD, R2/RPHI STILL OPEN; NO H−L/THETA COUNTEREXAMPLE; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase27: NO complete proof of Theta(C7) exists in audited phase27 material. Lead n6 hitting-plane crystal K verified: basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6), K size49 every nonzero hits{3,4},K∩D6={0},K⊥2401; p uniform K⊥ ∈P6 global u1 minimizer W6p=theta^-6 1 residual≤7.59e−19; E[a]=2.01228718899,target1.18496067765,Cfull.326405868418,Rfull−.065347000818<0,RJ.105648766899,R2.190253473026,Rphi.328820050559,H−L=ln2401−6lnθ=.588069270741 (lead brief 4.47989 WRONG, corrected). SECOND hitting plane K* basis v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2), all48 nonzero hit{3,4},K⊥2401,p∈P6 global u1 minimizer; independently verified E[a]1.770391557606,target1.04251738583,Cfull.33598508936,Rfull+.04817111108,EC[.7346970641,.7376848874,.6928428331,.9582643319,1,1],RJ=−.020398119960<0,R2=+.030747107975,Rphi=.328194578473,H−L+.588069270741. R_J positivity REFUTED on u1 face P6; R_J≤R2,R2/Rphi positive tested; kills R_J/R_full relaxation positivity at global crystals only, NOT H−L/TRMI/Theta. Scan647 hitting planes:96 Rfull<0 (min lead−.065347),min RJ−.020398 K*,min R2+.02195543223,min Rphi+.29684740434,any_R2_le0 false,any_Rphi_le0 false; Pod S w2 7 GL2 orbits values agree n_Rfull_negative1. n9 limited K6+K3 Rfull.0159042/RJ.1869/R2.2715/Rphi.4813; three_lines .2437536 all positive; full3D sweep incomplete. Pod E root present honest; Pod S root absent cutoff18:59:23; Pod S w5 pass true discrepancy H−L typo; w1 earlier wrong EC/RJ/R2/Rphi fixed; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase27/pod_v_verify/c7-v-w4/submission.md
  - runs/phase27/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - lead K hitting/P6/values independently verified; H−L corrected .588069
  - K* hitting/P6 global minimizer has RJ negative−.020398,R2/Rphi positive; refutes RJ relaxation only
  - scan647/n9 positive/limited; no R2/Rphi negative; no H−L/Theta counterexample; no Q_H²/108
- **Exact checks / receipts:**
  - Independent outputs audit_n6_hitting.out and audit_n6_hitting_second.out: both K hit, Kperp2401, m theta^-6; lead values match lead/Rfull−.065347,RJ.105649,R2.190253,Rphi.328820,H−L.588069; K* Ea1.770391557606,Cfull.33598508936,Rfull.048171,RJ−.02039811996,R2.03074710797,Rphi.32819457847,H−L.588069. Pod E scan647 min values; Pod S w5 pass true; no R2/Rphi negative; no complete proof/no Theta.
- **Proof gaps:**
  - R_full and R_J positivity routes dead at global u1 crystals; R2/Rphi positivity unproved, no counterexample; no T_RMI; no Q_H² alpha/code/theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase22-26; phase27 Pod E/S; my independent two K receipts.

### P27-LEAD-N6-CRYSTAL — Lead n6 hitting-plane K crystal: K hitting, K∩D6, P6 membership, EC/Rfull/RJ/R2/Rphi/H−L values.

- **Pod/source:** Pod E w1/w2/w4/w5, Pod S w1/w3/w4/w5, Pod V w1/w2/w4 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID: LEAD K IS EXACT U1 MINIMIZER P6 CRYSTAL; RFULL NEGATIVE −.065347 BUT R_J/R2/RPHI POSITIVE; ACTUAL H−L POSITIVE .58806927 (BRIEF H−L VALUE WRONG)  |  **Auditor:** c7-v-w5
- **Claim:** Lead n6 hitting-plane K crystal: K hitting, K∩D6, P6 membership, EC/Rfull/RJ/R2/Rphi/H−L values.
- **Laws checked:**
  - lead
- **Exact checks / receipts:**
  - K hitting size49,K∩D6=0,Kperp2401,P6 Wp=m residual2e−19
  - Ea2.012287189,target1.184960678,Cfull.326405868418,Rfull−.065347000818,RJ.105648766899,R2.190253473026,Rphi.328820050559
  - H−L actual.588069270741 not brief4.47989; Rfull≤H−L; lead values verified
- **Proof gaps:**
  - Rfull negative only relaxation; no contradiction to H−L; no uniform proof; no Θ
- **Prior-art note:**
  - u1 hitting-plane crystal/KKT/Fourier standard; internal Phase27
- **Notes:**
  - K hitting size49,K∩D6=0,Kperp2401,P6 Wp=m residual2e−19
  - Ea2.012287189,target1.184960678,Cfull.326405868418,Rfull−.065347000818,RJ.105648766899,R2.190253473026,Rphi.328820050559
  - H−L actual.588069270741 not brief4.47989; Rfull≤H−L; lead values verified

### P27-N6-RJ-NEGATIVE — n6 hitting-plane scan R_J/R2/R_phi≤0 and Rfull negative claims; new negative R_J point.

- **Pod/source:** Pod E w2/w4/w5, Pod V w2/w4 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEW NEGATIVE: R_J FAILS (−.020398119960) ON N6 P6 HITTING CRYSTAL; R2/RPHI STILL POSITIVE; RFULL POSITIVE THERE; NO R2/RPHI≤0 FOUND; R_J POSITIVITY CANNOT BE USED AS UNIFORM BOUND  |  **Auditor:** c7-v-w5
- **Claim:** n6 hitting-plane scan R_J/R2/R_phi≤0 and Rfull negative claims; new negative R_J point.
- **Laws checked:**
  - result
  - scan
  - scope
- **Exact checks / receipts:**
  - R_J−.020398119960 at K[4,2,1,4,3,0]/[4,3,1,1,0,2]; Cfull.335985089360,Rfull+.048171111079,RJ neg,R2+.030747107975,Rphi+.328194578473,H−L.588069270741
  - Pod V w4 second audit reproduces exact; Pod S w2/R2/Rphi inflated invalid; Pod V w2 direct R2/Rphi formula bug but RJ agrees
  - 647 planes nonexhaustive;96 Rfull negative; minR2+.021955432225,minRphi+.296847404341 no≤0
- **Proof gaps:**
  - R_J relaxation fails; R2/Rphi uniform proof still missing; scan nonexhaustive; no Θ/global counterexample to R2/Rphi/H−L
- **Prior-art note:**
  - hitting-plane crystal/Fourier/sequential collision standard; internal Phase27
- **Notes:**
  - R_J−.020398119960 at K[4,2,1,4,3,0]/[4,3,1,1,0,2]; Cfull.335985089360,Rfull+.048171111079,RJ neg,R2+.030747107975,Rphi+.328194578473,H−L.588069270741
  - Pod V w4 second audit reproduces exact; Pod S w2/R2/Rphi inflated invalid; Pod V w2 direct R2/Rphi formula bug but RJ agrees
  - 647 planes nonexhaustive;96 Rfull negative; minR2+.021955432225,minRphi+.296847404341 no≤0

### P27-SCAN-N9 — n9 hitting planes and scan for Rfull/RJ/R2≤0.

- **Pod/source:** Pod E w4/w5, Pod S w4/w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/PARTIAL: N9 STRUCTURED/RANDOM K6⊕K3 ALL POSITIVE; NO RFULL/RJ/R2/RPHI≤0 FOUND; GENERAL N9 UNSAMPLED/NONEXHAUSTIVE  |  **Auditor:** c7-v-w5
- **Claim:** n9 hitting planes and scan for Rfull/RJ/R2≤0.
- **Laws checked:**
  - n9
  - scope
- **Exact checks / receipts:**
  - K6⊕K3 n9 Rfull+.01590421027,RJ.18689997809,R2.27150468411,Rphi.48131071351 positive
  - three lines Rfull=RJ=R2.2437536333,Rphi.4574719889;69/5000 K6⊕K3 min all positive;0/3000 general hit
  - nonexhaustive; no n9 failure; no Θ
- **Proof gaps:**
  - not classification; 0/3000 general hit; only tested families; no uniform proof
- **Prior-art note:**
  - n9 direct-sum hitting crystal standard; internal Phase27
- **Notes:**
  - K6⊕K3 n9 Rfull+.01590421027,RJ.18689997809,R2.27150468411,Rphi.48131071351 positive
  - three lines Rfull=RJ=R2.2437536333,Rphi.4574719889;69/5000 K6⊕K3 min all positive;0/3000 general hit
  - nonexhaustive; no n9 failure; no Θ

### P27-CRYSTAL-THEORY — Theory of hitting K⊂A6, K∩D6={0}, exact u1 minimizer P6 and which bounds fail.

- **Pod/source:** Pod E w3/w1/w5, Pod S w3/w4 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID THEORY/IDENTITIES: CRYSTAL EXACT P6 MINIMIZER; NEGATIVE RFULL/RJ ARE RELAXATION FAILURES ONLY; H−L ACTUAL POSITIVE .58806927; RFULL/R2 NONORDERED; NO UNIFORM R2/RPHI PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Theory of hitting K⊂A6, K∩D6={0}, exact u1 minimizer P6 and which bounds fail.
- **Laws checked:**
  - theory
  - scope
- **Exact checks / receipts:**
  - Fourier support K⊂A6 + hitting + K∩D6=0 ⇒ p uniform K⊥ P6 exact u1 minimizer Wp=θ^-6 1 residual2e−19
  - hierarchy lead and negative plane; Rfull>R2 at negative plane demonstrates nonordering; R_J neg only relaxation
  - H−L actual.58806927 positive not brief4.47989; no Θ
- **Proof gaps:**
  - R2/Rphi uniform positivity unproved; scan nonexhaustive; no Θ; relaxation failures don't bound Theta
- **Prior-art note:**
  - Fourier/KKT/crystal/hitting-plane standard; internal Phase27
- **Notes:**
  - Fourier support K⊂A6 + hitting + K∩D6=0 ⇒ p uniform K⊥ P6 exact u1 minimizer Wp=θ^-6 1 residual2e−19
  - hierarchy lead and negative plane; Rfull>R2 at negative plane demonstrates nonordering; R_J neg only relaxation
  - H−L actual.58806927 positive not brief4.47989; no Θ

### P27-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, B1/B2, c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM; R_J POSITIVITY NOW REFUTED AT N6  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, B1/B2, c_H.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21; alphaC7²=10,alphaC7³=33; theta open
  - four bounds previously positive; NEW n6 R_J/Rfull negative exceptions; R2/Rphi positive at plane; c_H stands; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no uniform R2/Rphi proof; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21; alphaC7²=10,alphaC7³=33; theta open
  - four bounds previously positive; NEW n6 R_J/Rfull negative exceptions; R2/Rphi positive at plane; c_H stands; no Pod T

### P27-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; H−L brief wrong; Pod S inflated values invalid; Pod V w2 R2/Rphi formula bug; w4 correct
  - scan nonexhaustive; n9 partial; no uniform proof; no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; H−L brief wrong; Pod S inflated values invalid; Pod V w2 R2/Rphi formula bug; w4 correct
  - scan nonexhaustive; n9 partial; no uniform proof; no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_lead_K_verify/README.md`, `pod_s_spectral/w1_lead_K_verify/outputs/summary.json`, `pod_s_spectral/w1_lead_K_verify/submission.md`, `pod_s_spectral/w2_scan_n6_planes/README.md`, `pod_s_spectral/w2_scan_n6_planes/outputs/04_summary.json`, `pod_s_spectral/w2_scan_n6_planes/submission.md`, `pod_s_spectral/w3_plane_theory/README.md`, `pod_s_spectral/w3_plane_theory/submission.md`, `pod_s_spectral/w4_n9_planes/README.md`, `pod_s_spectral/w4_n9_planes/submission.md`, `pod_s_spectral/w5_phase27_audit/README.md`, `pod_s_spectral/w5_phase27_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE27_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase26.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase26.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase27_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase27_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase27_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

