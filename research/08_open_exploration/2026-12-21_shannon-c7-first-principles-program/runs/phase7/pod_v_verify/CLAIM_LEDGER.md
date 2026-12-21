# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T20:49:00+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **39**. Canonical verdict classes: `CONDITIONAL`=12, `OPEN`=3, `OTHER`=1, `OVERCLAIM`=4, `PRIOR_ART`=2, `PROVED_FRAGMENT`=3, `REFUTED`=1, `VALID_FRAGMENT`=13.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P7-CAL-01 — Phase-7 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase7 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase7/pod_v_verify/lead/outputs/pod_v_harness_p7.json
  - runs/phase7/pod_v_verify/lead/outputs/check_pod_l_constants_p7.json
  - runs/phase7/pod_v_verify/lead/outputs/check_msquad47_p7.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P7-STATE — Phase-7 starting state: TRMI(1/8)/RENI(3/2) refuted on closed [u1,3/5] at n=3,s=u1; all-KKT/SOSC class refuted interior; global-minimizer TRMI strictly (u1,3/5] open; H3 route dead; alpha(Q_H^2) in {21,22}; 5 hard Q~ numeric; G_p p>=.1238182

- **Pod/source:** carried Phase-6 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-7 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-6 consensus carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. Pod E: exact rational certified-GLOBAL minimizer p=1/49 uniform on H={x0+2x1+3x2=0}, |H|=49, at n=3,s=u1, W_{u1}^{⊗3}p=theta^{-3}1 all343 exact Q(u), TRMI ratio .09341109195<1/8, RENI .718453084<1; refutes TRMI(1/8)/RENI(3/2)/LP/S8/u1 floors on closed [u1,3/5]. Same p exact rational boundary KKT+strict SOSC for s=.556-.6: TRMI ratios .093924-.116945<1/8, RENI .72245-.90317<1, KKT-universal constant <=.11694495 at .6 and <=.0934110919 uniformly via limit; all-KKT/SOSC class refuted interior n=3. p NOT global for s>u1 (m_H(.6)=.02922449 > global ~.02843799); global-minimizer TRMI/RENI only strictly (u1,3/5] remains OPEN/no certified-global interior counterexample/no proof. No Theta upper bound from refutation; conditional TRMI route unavailable closed window. Pod S: exact rational rho2(Q) certificates w1 U1=4.062881587604917, w4 U2=4.012217591308461 accepted exact Fraction LDL/trig; alpha(Q^2)>=21 => C>=21/U^2; U1 kills C<=5/4; U2 => C>=1.3045187909715739>theta(Q)/4, C rho2(Q)>=21/U2=5.234013>theta(Q) => entire H3=>F2(Q)<theta route dead rigorously; H3 constant OPEN/no upper C; Paley13 rigorous C>=1.444393408759857; Paley17/29/37 numeric. Pod T: 4 new exact symmetric Krawczyk40 seals E77_0,10,11,24 => Q(T)>=4; cumulative E77 11/15; remaining hard5 E77_6,13,16,28,F567 numeric; no Q=3/Q~<theta. Pod L: alpha(Q_H^2) open {21,22}; w3 completed:true invalid (timeout misclassified) retracted; no22-set/no exact21 proof; theta-tightness OPEN; no strict multiplicative upper below theta(Q); one-way implication only. Pod A: G_p(C7)>=theta for p>=p*=.12381820485186351 carried via arbitrary-projection pinching+B(p)=2^{p-1}(5+2^p); 0<p<p* and G_p>=H_f open; top-k singular product/e^{-d} conjectures unproved/no counterexample; no subtheta witness. Phase-7 focus: weak-TRMI constant claim (any positive uniform beta on [u1,3/5] => Theta(C7)<theta) and any Pod E/S proof or counterexample; verify exact alpha status.
- **Evidence files:**
  - runs/phase6/pod_v_verify/PHASE6_VERIFICATION.md
- **Proof gaps:**
  - No complete proof; all Phase-6 open obligations carried

### P7-RESULT-WEAK — Phase 7 weak-TRMI: conditional theorem verified (any positive uniform beta on [u1,3/5] => Theta(C7)<theta); no beta proof; linear K⊥ rate<=1/3 and ratio>=.0817266; nonlinear/H-floor open; no counterexample

- **Pod/source:** E/S (phase7)+V audit  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/OPEN (WEAK-TRMI IMPLICATION PROVED CONDITIONALLY; Β PROOF UNPROVED, NO COUNTEREXAMPLE TO ALL POSITIVE Β; LINEAR K FAMILY RATE<=1/3 RATIO>=.081726557; ENTROPY FLOOR UNPROVED); NO UNCONDITIONAL Θ BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Weak-TRMI(β): for all n>=1 and ALL global minimizers p at ALL s in [u1,3/5], nΔ_n(s;p) >= β I_q. CONDITIONAL THEOREM VERIFIED (w1,w2,w4,w5 independent): if such fixed β>0 exists (or a.e. positive-measure subset/measurable selection covering window), then Theta(C7) <= theta(C7) exp(-∫_{u1}^{3/5} x_β(s) ds/s) < theta(C7), where x_β(s) is smaller root of G_s(x)=F_s(x)+β x ln(1/s)=β L1(s), F_s(x)=h2(x)+x ln(2s), L1(s)=-ln m1(s), m1(s)=(1+s-s^2)/(5-s^2-s) (s<=.6<s_A=.618). Derivation: envelope d/ds ln m_n=nΛ/s a.e.; m_n(1)=1/α_n; integrate => (1/n)ln α_n=lnθ-∫_{u1}^1 Λ_n ds/s; m_n>=m_n(u1)=θ^{-n} => L_n/n<=lnθ; product m_n<=m1^n => L_n/n>=L1; Δ<=F_s(Λ); Iq/n=L_n/n-Λln(1/s)>=L1-Λln(1/s). TRMI => G_s(Λ)>=βL1(s)>0; G_s(0)=0, concave (G_s=F_s+βx ln(1/s), F_s concave); smaller root >0 and Λ>=x_β; integrate => limsup α_n^{1/n}<=θe^{-Iβ}<θ; Fekete. Quantifiers essential: single β independent n,s; all global minimizers; all n; positive-measure subset of window. KKT/local alone insufficient (phase6 refuted). Any positive β enough; no smallest positive; bound→θ as β↓0. Conditional only; hypothesis UNPROVED for every β>0; no weak-TRMI proof or counterexample-to-all-positive-β found in Pod E/S/our audits. RIGOROUS CONDITIONAL INTEGRATION (w1 outward-rounded grid64; w5/recomputed): β=1/16 -> Theta<=3.31414805 (w5 Simpson 3.314147018; interval [3.314146042,3.314148054]); 1/32 ->3.31613648 (interval [3.316135670,3.316136482]); .05 ->3.31498179 (interval [3.314980295,3.314981792]); .081732 ->3.31277934; .09 ->3.31216156; .005 ->3.31748379; 1/8 ->3.3093664483; all <θ (conditional on unproved TRMI(β)). Boundary hyperplane ratio .09341109195 caps any closed-window uniform β<=.09341109195; s=.6 KKT/SOSC ratio .11694495 caps all-KKT β<=.11694495 and uniform KKT over (u1,.6] <=.0934110919 via limit. Known window global candidates pass β<=.093411 (hyperplane .093411, p* .145288, S62 .127298, etc); outside-window s=.7-.95 crystals ratios .0607-.0616<1/16 so upper window 3/5 essential. LINEAR K⊥ FAMILY (w1/w3/w5/w2 verified): K≤F7^n linear dim k, every nonzero codeword hits {3,4}; H=K⊥ size7^{n-k}; p uniform H global minimizer at u1 (Fourier support⊂K; W_{u1}^{⊗n}p=θ^{-n}1; W PSD; R_n PSD kernel). Formulas H(p)=(n-k)ln7, nΔ=(n-k)ln7-n lnθ, Iq/n=Λ ln u1+lnθ; n=3,k=1 gives exact ratio .093411091947; direct sums give same. POLYNOMIAL RATE BOUND: generator columns g_j∈F7^k; P(m)=∏((m·g_j)^2−9) degree2n over F7; P(0)=(−9)^n≠0; hit => factor0 for m≠0; P vanishes on F7^k\{0}; Alon-Füredi minimal degree nonzero poly vanishing on all but one point of F7^k is k(q−1)=6k =>2n>=6k => k/n<=1/3. Direct sums K0=span(1,2,3) attain k/n=1/3 (verified k=1..5). w2 greedy n=7,k=3 invalid (4 uncovered messages (1,6,0),(2,5,0),(5,2,0),(6,1,0)); rate3/7>1/3 impossible. Ratio bound: nΔ/n>=δ0=(2/3)ln7−lnθ=.098011545123484>0; Iq/n<=lnθ => R=nΔ/Iq>=δ0/lnθ=.081726557091927>1/16=.0625. So linear K⊥ family CANNOT drive ratio→0 and cannot refute any positive β; safe against all K for β<=.08172655709 (primary safe bound; minimum over all K not proved exactly .093411; non-direct k<n/3 larger H but Iq varies; sampled n6 non-direct dim2 min .0955736). Higher rates k/n>.3837 would make nΔ<0, impossible. Ratio candidates are BELOW all known window ratios (.116945,.127298,.145288), not above. NONLINEAR u1-face distributions p∈kerR_n∩Δ and s>u1 global minimizers NOT covered by linear K theorem; unproved. SUFFICIENT ENTROPY FLOOR CONJECTURE: H(p)>=(2/3)n ln7 for all window global minimizers => Δ>=(2/3)ln7−lnθ=δ0=.0980115451 (using L_n/n<=lnθ), and Iq/n<=lnθ => TRMI(β0=.081726557) => conditional Theta≈3.31278<θ. Holds known candidates: u1 hyperplane equality (n=3 H=ln49=(2/3)3ln7), p1 1.5276/n, p2 1.4233, p1⊗p2 1.4581, products min1.3549, n3 nonlinear face min1.297273 equality, mixtures1.3343, S62 H/n1.32288, p*1.34947, S65,S20 1.3677; FAILS outside window s=.7 crystal H/n1.24086,s=.8 1.23379. UNPROVED for nonuniform u1 face and s>u1 global minimizers; Pod S w2 proves β=1/16 only on u1 uniform-code subclass via rate<=1/3; full open. w2 reduction valid: KKT pmax<=m, m>=||p||_2^2 => H>=L, Iq<=L, R>=H/L−1; sufficient H>=(1+β)L. u1 face bound from earlier: p_x<=θ^{-n} => H>=n lnθ=L => Δ>=0 only. NO complete proof.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
  - runs/phase7/pod_s_spectral/PHASE7_RESULTS.md
  - runs/phase7/pod_v_verify/c7-v-w1/submission.json
  - runs/phase7/pod_v_verify/c7-v-w5/submission.json
  - runs/phase7/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - w1/w2/w4/w5 independent conditional integration: x_beta roots, boundary values, rigorous intervals; θe^{-I}<θ; formula chain checked
  - polynomial rate proof k<=n/3 independently verified w1/w3/w5/w2; direct sums k1..5; greedy n7 invalid4 bad; ratio arithmetic δ0/lnθ=.08172655709
  - known ratios table; outside-window crystals fail; p_H s=.6 exact KKT not global (p1⊗p2 lower exact energy gap1.699e-6 at .5552 etc)
- **Proof gaps:**
  - TRMI(β) for any positive uniform β is unproved; no counterexample to all positive β; nonlinear u1 face and s>u1 global minimizers uncontrolled; entropy floor H>=(2/3)nln7 unproved; no unconditional Theta<theta bound or complete proof

### P7-RESULT-ALPHA — Pod L Phase 7: alpha(Q_H^2) remains rigorous [21,22], exact OPEN; all resumed MILPs kTimeLimit completed:false; known canonical union90; no 22-set/no upper21 proof

- **Pod/source:** L (phase7)+V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** OPEN (EXACT ALPHA(Q_H^2) IN {21,22}; ALL PHASE7 ENUMERATIONS INCOMPLETE/KTIMELIMIT; NO PROOF ALPHA=21, NO 22-SET) + VALID CARRIED UPPER22 CHAIN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase 7 Pod L: exact alpha(Q_H^2) remains OPEN {21,22}; no 22-set found; no valid alpha<=21 proof. Known canonical union=90 Aut(Q)-orbits (lead known_union_all.json; sources phase5/6) all lifts UNSAT. Resumed enumerations all incomplete: w3 resume_from90 known90 all lifts false max nodes153 time53.1s; MILP resumed from90 cuts10691 status kTimeLimit elapsed85.8s orbits90 new0 completed:false; w4 phase7_enum_progress initial90 total90 cuts10691 completed:false last_status kTimeLimit elapsed180.9s interval[21,22] all_new_lifts_unsat true; second run no new; w1 state_p7 completed:false known_total90 seeded90 new_count0 cutrows10646; lead p7_run/p7_test repeated kTimeLimit ~21-23s no primal/new; lead p7_sym lex-symmetry seeded90 cuts10691 unfinished no result; lead sample_m22 new=[]; lead mcmc_m22 log steps0 tries145M acc0 new0 buggy/trivial not evidence; w1/w4 C++ dfs/cp scratch outputs empty/incomplete. TRANSIENT w3 bug (fixed): first resume_random_highs.py run on kTimeLimit with col_value None treated zero vector as m and logged 'NEW orbit total91 m all zeros' and saved progress_random.json bogus all-zero orbit/all_lifts_false False; script fixed to skip None/invalid; old progress_random removed; do NOT cite orbit91/all-zero; canonical count remains90. w5 exhaustive CSP on171 unique known/random feasible size22 patterns (90 canonical+phase6 extras+20 random-objective MILPs; shapes142 binary+20 integer m_x=2) ALL UNSAT (335601 nodes,23.7s,max45497) but explicitly NOT canonical full orbit coverage => not proof alpha=21. Phase4 upper22 chain independently valid (audit_phase4_upper22 receipts: 1379 cliques, ILP23, all size23 optima0/1, unique orbit147 all147 no-good cuts INFEASIBLE, hom UNSAT23 nodes) and lower21 verified 21-set => rigorous 21<=alpha(Q^2)<=22, alpha(G') in[20,21]; theta-tightness OPEN; no new strict multiplicative upper below theta(Q); theta=theta'=Delsarte=theta(Q); fractional Haemers only [sqrt21,6.125]; no F2(Q)<theta proof; one-way implication only. Pod L phase7 root docs absent at final snapshot. Stale phase6 Pod L PHASE6_RESULTS §2 quoted numerical rho2<=4.0065661; superseded by phase6 Pod S exact U1/U2 and PHASE6_SYNTHESIS. NO complete proof.
- **Evidence files:**
  - runs/phase7/pod_v_verify/c7-v-w3/submission.json
  - runs/phase7/pod_v_verify/c7-v-w3/outputs/audit_phase4_upper22.json
  - runs/phase7/pod_l_lower/members/c7-l-w3/outputs/
  - runs/phase7/pod_l_lower/members/c7-l-w4/outputs/phase7_enum_progress.json
- **Exact checks / receipts:**
  - w3/w4/w1/lead resumed MILPs kTimeLimit completed:false known90 new0; w5 171 patterns all UNSAT not exhaustive; w3 transient all-zero orbit91 retracted/fixed; phase4 upper22 re-audited valid; lower21 verified
  - no 22-set, no upper21 proof; interval carried [21,22]
- **Proof gaps:**
  - Exact alpha(Q_H^2) 21 vs22 open; no complete canonical orbit enumeration; no22-set; theta-tightness open; no strict multiplicative upper bound below theta(Q)

### P7-W1-REPRO — w1 phase7 final: conditional weak-TRMI integration, linear K polynomial bound k<=n/3, alpha status; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID_FRAGMENT (WEAK-TRMI CONDITIONAL THEOREM/CONSTANTS; LINEAR K RATE/RATIO BOUND; ALPHA STATUS AUDIT); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase7 final: 66 files; ALL_PHASE7_SELFTESTS_PASSED, PHASE7_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 1678141248fd96ea369047431f5a4a638f91e7e241b0a238a42934f6d165c1a2 (57 files; mismatches[]). Answer NO complete proof; corridor unchanged. Weak-TRMI conditional implication/derivation/constants independently verified: any positive uniform beta on [u1,3/5] for all n/global minimizers => Theta(C7)<theta via Δ<=F_s(Λ), Iq/n>=L1−Λln(1/s), G_s(x)=F_s(x)+βxln(1/s)=βL1(s), envelope integration; own quadrature beta1/8→3.3093664483,1/16→3.3141470181,.05→3.3149810207,.005→3.3174837470,.001→3.3176369970; w1 rigorous outward-rounded interval grid64 uppers: 1/16→3.31414805,1/32→3.31613648,.05→3.31498179,.09→3.31216156,.081732→3.31277934,.005→3.31748379; conditional on unproved TRMI(β). Known minimum closed-window ratio .09341109195 at u1 hyperplane; linear K⊥ family polynomial bound k<=n/3 (Q=∏(l_i²−2) degree2n nonzero at0 vanishing K\{0} =>2n>=6k) => ratio>=δ0/lnθ=.08172655709>1/16; ratio→0 impossible in linear K⊥ family; direct sums attain1/3 and ratio .0934110919; nonlinear u1 face/window global open. w2 greedy k=3,n=7 invalid (4 bad messages; rate3/7>1/3). No positive-β proof or counterexample-to-all-positive-β found. Pod L alpha: w3 phase7 completed:false known90 kTimeLimit all lifts UNSAT; w4 completed:false; no22-set/no exact21; interval [21,22]. Phase6 exact results carried. Receipts outputs/weak_trmi_linear_K_audit.json, weak_trmi_conditional_audit.json, phase7_claim_audit.json, hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase7/pod_v_verify/c7-v-w1/submission.json
  - runs/phase7/pod_v_verify/c7-v-w1/README.md
  - runs/phase7/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash 1678141248...57 files; conditional integration rigorous intervals; polynomial k<=n/3; greedy n7 invalid4; Pod L completed:false known90 kTimeLimit

### P7-CORR-REGISTER — Phase-7 corrections register

- **Pod/source:** V (phase7 corrections register)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VERIFIED/CORRECTED (WEAK-TRMI CONDITIONAL THEOREM AND K-FAMILY BOUND VALID; ARTIFACT/TYPO/SCOPE ERRATA RECORDED; NO COMPLETE PROOF; CORRIDOR UNCHANGED)  |  **Auditor:** lead
- **Claim:** Phase-7 corrections: (a) Pod E w4 global_search.log claim 'numeric p_H ties global at s≈.5552/.5560' is NUMERICAL ARTIFACT not global tie: exact direct energy p1⊗p2 lower than p_H by 1.699e-6 at .5552, 7.361e-6 at .556, 3.668e-5 at .56, 7.572e-5 at .565,1.174e-4 at .57,2.090e-4 at .58,3.117e-4 at .59,4.256e-4 at .6 (p2 phase6 n2 first row, p1 vertex, tensor; exact energy W^{⊗3}). p_H NOT global any s>u1 tested; FISTA failed to find lower p1⊗p2 basin. Root Pod E PHASE7_RESULTS/LEDGER corrected/qualified tie artifact (root lines82-83 cite gap1.699e-6); global-minimizer TRMI on strictly (u1,.6] remains OPEN (no certified-global interior counterexample/no proof); p_H only KKT there (already refuted). (b) K-family wording: polynomial rate k<=n/3 gives nΔ/n>=δ0=.09801154512, Iq<=nlnθ => ratio>=δ0/lnθ=.08172655709 for EVERY linear K⊥ point; direct sums attain .09341109195; minimum over ALL K not proved exactly .093411 (non-direct k<n/3 larger H but Iq varies; sampled n6 non-direct dim2 min .0955736,n4/n5 1D .2578/.4358). K family cannot drive ratio→0 and protects β<=.08172655709 (e.g.1/16=.0625); β=.09 not protected by K theorem. Root Pod E line37 still reversed wording 'candidates all below .0934110919 and above all other known window ratios' — should be below ALL known window ratios (.116945,.127298,.145288...); lead .08196 typo→.08172655709; Pod S root line30/85 'β<=1/16' safe but stronger exact .08172655709. (c) Face-floor scope: w3/root E2 L2/H>= (2/3)nln7 for u1 face distributions Fourier-supported in linear K⊆allowed is NOT sufficient for window global-minimizer TRMI: global minimizers s>u1 (p*,S62) not in kerR_n∩Δ; polynomial method covers only u1 face linear-support; extension to s>u1 is separate unproved H-floor on window global minimizers. Face H>=L (p_x<=θ^{-n}) valid. (d) w4 structured_subgroups.json earlier phase7 Hq/I/Iq/beta wrong (n3 .567493/I7.216 etc) was FIXED by w4 current 15:44 version (n3 Iq3.147749 beta.093411; n4 .278027; n5 .391054; n6 direct sum .093411); earlier interim superseded. w4 conditional_integration script assertion-failed initially then later bounds 1/8,1/16,1/32; root PHASE7_RESULTS does not use w4 conditional numbers; w1/w5 certified. (e) Pod L: w3 transient all-zero 'orbit91' bug (col_value None on kTimeLimit treated as zero vector) fixed/removed; do NOT cite91/all-zero; canonical known union90; all resumed MILPs kTimeLimit completed:false; no22-set/no upper21 proof; alpha stays [21,22]. Lead dfs/mcmc/lex-sym incomplete/trivial not evidence. Phase6 Pod L PHASE6_RESULTS §2 stale numerical rho2<=4.0065661 superseded by phase6 Pod S exact U1/U2. (f) Pod S w5 boolean artifact one_plus_2u1_equals_7_over_theta:false numeric rounding; identity (1+2u1)θ=7 true. (g) w2 greedy K n=7,k=3 invalid (4 bad messages); rate>1/3 impossible. (h) No weak-TRMI proof for any positive β; no counterexample-to-all-positive-β; no ratio<.0934110919 exact; no unconditional Theta<theta bound; no complete proof. Corridor unchanged. Pod E/S roots present; Pod E POD_REPORT present; Pod S complete; Pod L phase7 root absent; w2 final submission present by ledger build.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
  - runs/phase7/pod_s_spectral/PHASE7_RESULTS.md
  - runs/phase7/pod_v_verify/c7-v-w1/submission.json
  - runs/phase7/pod_v_verify/c7-v-w2/submission.json
  - runs/phase7/pod_v_verify/c7-v-w3/submission.json
  - runs/phase7/pod_v_verify/c7-v-w4/submission.json
  - runs/phase7/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w4/w5 independent weak-TRMI conditional; polynomial proof and direct sums; exact energy p1⊗p2 vs p_H; w3 transient orbit91 fixed; w4 structured_subgroups fixed; roots corrected

### P7-CONDITIONAL-REDUCTION-FORMULA — TRMI(beta>0) for any positive uniform beta on closed [u1,3/5] implies Theta(C7)<theta: chain checked, CONDITIONAL only

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** For beta>0, x_beta(s)=smaller root in (0,1/2) of G_s(x)=F_s(x)+beta x ln(1/s)=h2(x)+x[ln2+(1-beta)ln s]=beta L1(s), F_s(x)=h2(x)+xln(2s), L1(s)=-ln m1(s), m1 piecewise (1+s-s^2)/(5-s^2-s) for s<=sA else (1+s)/(4+2s). If TRMI(beta): nΔ>=beta Iq for all n, all global minimizers on [u1,.6], then Λ_n(s)>=x_beta(s) and Theta(C7)<=theta exp(-∫_{u1}^{.6} x_beta(s) ds/s)<theta. Steps: Δ<=F_s(Λ); Iq/n=L_n/n−Λln(1/s)>=L1(s)−Λln(1/s) since m_n<=m1^n (product test); G_s(Λ)>=0; G_s concave, G_s(0)<0,G_s(1)>0, root<1/2 ⇒ Λ>=x_beta on physical range. Envelope Λ_n=(s/n)d/ds log m_n; integrate logm(.6)−logm(u1)=n∫Λ ds/s; m_n(u1)=theta^{-n}; α_n<=1/m_n(s) by uniform test code (m_n<=1/α_n) ⇒ α_n^{1/n}<=m_n(s)^{-1/n}; m_n(s)>=theta^{-n}exp(n∫x ds/s). Hence Theta<=theta exp(-∫x/s ds). Conditional only: hypothesis TRMI(beta) unproved for every beta>0.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
  - runs/phase7/pod_e_entropy/POD_REPORT.md
  - runs/phase7/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase7/pod_e_entropy/members/c7-e-w1/outputs/rigorous_conditional_integration.json
  - runs/phase7/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase7_report.txt
- **Laws checked:**
  - m_n(s2)>=m_n(s1)(s2/s1)^{nΛ(s2)} by convexity t^a (t=s1/s2<1): E[t^a]>=t^{E a}; equivalently envelope integration
  - m_n(s)<=m1(s)^n via product p1^{⊗n}; m_n(u1)=θ^{-n} DNN; alpha_n<=1/m_n(s) via uniform code energy1/alpha_n
  - G_s strictly increasing on [0,1/2] for beta<=.1; G_s(1)=beta ln s+? check G(1)=h2(1)+ln2+(1-beta)lns =ln2+(1-beta)lns>0; concave => single crossing; Λ>=xβ
- **Exact checks / receipts:**
  - my scipy brentq+quad outputs/81_conditional_beta.txt: β=1/8→3.3093664483; 1/16→3.31414702; 1/32→3.31613606; .05→3.31498102; .005→3.31748375; .081732→3.31277786; all <θ=3.3176672074
  - w1 rigorous outward-rounded interval table: 1/16 upper3.3141480544, 1/32 3.3161364819, .05 3.3149817923, .09 3.3121615592, .081732 3.3127793430, .005 3.3174837906; monotone_ok True; G min on [x,1] ≥−7e-16
  - w5 independent N=80 weaker but consistent uppers: 3.3143275,3.3162149,3.3151189,3.3174937,3.3124419,3.3130306 all <θ; w4 integration script assertion failed (not used)
- **Proof gaps:**
  - TRMI(beta) is UNPROVED for every beta>0; bounds are conditional only. No unconditional Theta bound; corridor unchanged.
  - w4 conditional integration assertion failure; w1/w5 valid.
- **Prior-art note:**
  - Phase1 conditional chain R30-1; phase2/3 improved beta integration
- **Notes:**
  - A proof of any one positive uniform beta on the closed window would solve Theta(C7)<theta; hardest open step is TRMI(beta).

### P7-CERTIFIED-CONDITIONAL-BOUNDS — Rigorous conditional upper bounds for beta=1/16,1/32,.05,.09,.081732,.005; w1 interval certified, independently reproduced

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w1 rigorous outward-rounded rational interval integration (atanh log bounds, bisection width<=1e-11, rational u1 bracket [554958/1e6,554959/1e6], N=64 panels, theta bracket width2.05e-56, Taylor exp N14): conditional Θ uppers: β=1/16 3.3141480544 (lower3.3141460422); 1/32 3.3161364819; .05 3.3149817923; .09 3.3121615592; .081732 3.3127793430; .005 3.3174837906; all strictly <θhi=3.3176672073940954; weakest .005 gap .0001834168. w5 independent N=80 gives slightly weaker but <θ: 3.3143275,3.3162149,3.3151189,3.3174937,3.3124419,3.3130306. Natural β0=δ0/lnθ=.0817265570919272 (brief .081732 rounded by ~5e-6).
- **Evidence files:**
  - runs/phase7/pod_e_entropy/members/c7-e-w1/outputs/rigorous_conditional_integration.json
  - runs/phase7/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase7/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase7_report.txt
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
- **Laws checked:**
  - all bounds conditional on unproved TRMI(beta); no finite-only/unconditional Θ claim
  - w1 outward-rounded interval arithmetic checked for monotonicity/integral lower/upper; w5 independent weaker
- **Exact checks / receipts:**
  - my outputs/81 scipy: β=1/16→3.31414702; 1/32→3.31613606; .05→3.31498102; .005→3.31748375; .081732→3.31277786; matches w1 to ~1e-6 (w1 rigorous looser)
  - w1 JSON: monotone_ok True all; I brackets; θ bracket width2.05e-56
  - w5 PASS 6/6 report lists N80 bounds slightly weaker; consistent; w4 conditional script crashed assertion and its numbers not used
- **Proof gaps:**
  - Conditional on unproved TRMI(β); β=.09 is not protected by any K-family theorem beyond .081726557 (see P7-POLYNOMIAL), though known points pass.
- **Prior-art note:**
  - w1 phase7 rigorous_conditional_integration; w5 N80; phase3 w4 verify_conditional_improved
- **Notes:**
  - Numbers verified; no unconditional consequence.

### P7-NO-WEAK-TRMI-PROOF — No proof of weak TRMI(beta) for any beta>0; no global window counterexample below .0934110919; candidate betas are at most .09 and below all known window ratios

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** Phase7 target: prove TRMI(beta): Δ_n>=beta Iq/n for all n, all global minimizers, s∈[u1,.6]. NO proof obtained for any beta>0. Minimum known window TRMI ratio .093411091947 at u1 hyperplane n=3 (global) (phase6); next H deformation s=.6 .116944948 (KKT non-global), S62 .1272978422, S65 .1371898634, p* .1452883295, n2 S20 .1636008143, p2 .2064559783, p1⊗p2 .2402626942, p1 .3093795621, uniform .8394/.89718. Candidate betas .0625,.03125,.05,.09,.081726557,.005 are all < minimum known window ratio .0934110919 (and below all other known window ratios, which are larger .1169+), so not contradicted by known window points; outside-window crystals violate (n2 s=.7 ratio .061471604; s=1 zero). No global candidate with ratio below .093411 found.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
  - runs/phase7/pod_e_entropy/members/c7-e-w1/outputs/known_ratio_table.json
  - runs/phase7/pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json
  - runs/phase7/pod_e_entropy/members/c7-e-w4/outputs/candidate_table.json
- **Laws checked:**
  - minimum known ratio from u1 hyperplane exact global minimizer; candidates <min known pass all known window candidates
  - outside-window crystals violate, so any proof needs window/global structure
- **Exact checks / receipts:**
  - known_ratio_table matches my phase6 receipts: u1 hyperplane .093411091947; S62 .1272978422; p* .14528833 etc
  - candidate_table window rows all beta>=candidates; outside crystal s=.7 beta .06147<candidate .09? .06147<.0625 etc fails
  - w2/w3/w5 README all explicitly 'no all-n proof'; w5 harness says no weak-TRMI proof accepted
- **Proof gaps:**
  - TRMI(beta) unproved for all beta>0; candidate status is empirical only.
  - Known data do not prove the minimum over all window global minimizers is .093411; the u1 hyperplane is only the minimum found.
- **Prior-art note:**
  - Phase6 refutations; phase7 candidate table
- **Notes:**
  - Explicit answer: no complete proof of weak TRMI or Theta<theta exists.

### P7-POLYNOMIAL-LINEAR-K-LEMMA — Polynomial method k<=n/3 for linear K with every nonzero codeword hitting {3,4}; linear K^perp gives TRMI ratio>=delta0/lnθ=.081726557; direct sums attain .093411; cannot drive ratio to 0

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** For linear K<=F7^n with every nonzero codeword a coordinate in {3,4}: g_i(f)=f^2−2 vanishes iff f∈{3,4}, P=∏g_i deg2n, P|_K vanishes on K\{0}, P(0)=(-2)^n≠0 mod7; on F7^k a nonzero function vanishing on all nonzero points and nonzero at0 has reduced degree at least k(7−1)=6k (indicator δ0=∏(1−y_j^6)); so 2n>=6k ⇒ k=dimK<=n/3. For p uniform on H=K^⊥, |H|=7^{n−k}; Fourier support K⊆allowed zero modes ⇒ p∈ker R_n∩Δ=Argmin_n(u1) global minimizer; H(p)=(n−k)ln7; nΔ=(n−k)ln7−nlnθ; Iq/n=Λlnu1+lnθ; ratio nΔ/Iq. Since k/n<=1/3: nΔ/n>=δ0=(2/3)ln7−lnθ=.09801154512; Iq<=nlnθ (Λ>=0, lnu1<0) ⇒ ratio>=δ0/lnθ=.08172655709>0. Direct sums of k copies of 3-block line (1,2,3) attain k=n/3, H=(2/3)nln7, Δ=δ0, ratio .093411091947 for all k (verified k=1,2,3; n=3,6,9). Strictly: this proves K-family cannot refute β<=.081726557 and cannot yield ratio≤0; it does NOT prove minimum over all K is .093411 (17 sampled non-direct n6 dim2 min .09557356; n4/n5 1D higher).
- **Evidence files:**
  - runs/phase7/pod_e_entropy/members/c7-e-w3/outputs/01_polynomial_linear_lemma.json
  - runs/phase7/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase7/pod_e_entropy/members/c7-e-w2/outputs/01_linear_subgroups.json
  - runs/phase7/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase7/pod_e_entropy/members/c7-e-w4/outputs/structured_subgroups.json
- **Laws checked:**
  - minimal degree of function on F7^k vanishing on F7^k\{0} and nonzero at0 is k(q−1)=6k; reduced polynomial degree comparison; f^2−2 zeros exactly3,4; P(0)=(-2)^n nonzero
  - uniform on K^⊥ Fourier support K; every nonzero frequency in K has zero-mode coordinate ⇒ p∈ker R_n∩Δ global at u1
  - Iq=nΛlnu1+nlnθ≤nlnθ because lnu1<0,Λ>=0
- **Exact checks / receipts:**
  - w3 enum n3: 57 lines/8 allowed, 57 2D/0 allowed; n4 400 lines/128 allowed,2850 2D/0 allowed; P check n3 P(0)=6 nonzero, zeros on all6 nonzero; n6 direct sum P degree12=δ0 degree12
  - my outputs/82_Kfamily_audit.txt: line (1,2,3) all6 multiples hit {3,4}; direct sums k=2,3 all nonzero hit; direct sum ratios .093411091947 for k1,2,3; δ0/lnθ=.08172655709
  - w2 01: n3 8 stable lines min ratio .093411; n4 128 lines ratio .2578–.2780; n5 1360 lines .3628–.3858; n6 sampled 1D min .4357; n6 64 direct sums .093411; 17 non-direct 2D min .0955736; w4 structured corrected n3 .093411,n4 .278027,n5 .391054,n6 direct .093411
  - c7-s-w1 external message corroborates rate<=1/3 (Alon-Furedi degree2n>=6k), direct-sum k1..5, uniform-code lower R>=.08172655709>1/16
- **Proof gaps:**
  - Only linear K Fourier support; nonlinear face points (p1 has Fourier support {0,±3} not additive) not covered.
  - Minimum ratio over all K is not proved .093411; only lower bound .081726557; root phrase 'cannot refute weak TRMI below .093411' overstates. No ratio→0 construction.
- **Prior-art note:**
  - Lead polynomial-method addendum; c7-s-w1 independent Alon-Furedi bound; phase6 hyperplane
- **Notes:**
  - Higher-rate K>n/3 impossible; k/n=1/3 direct sums attain .093411; ratio cannot be driven to0.

### P7-ENTROPY-FLOOR-ROUTE-A — Route A: if H(p)>=(2/3)n ln7 for all window global minimizers then Δ>=δ0=.09801154512 and TRMI(beta0=.08172655709)>1/16; unproved, holds all known candidates, fails outside crystal

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** If H(p)>=(2/3)n ln7 for every global minimizer on [u1,.6], then since m_n>=theta^{-n} (DNN) ⇒ L_n<=nlnθ, Δ=(H−L_n)/n >= (2/3)ln7−lnθ=δ0=.098011545123484; universally Iq/n<=lnθ=1.1992618876 (Iq/n=L_n/n−Λln(1/s)<=lnθ), so Δ>=β0(Iq/n) with β0=δ0/lnθ=.0817265570919272>1/16=.0625 (margin .01922656). Sharp at u1 hyperplane H=ln49=(2/3)3ln7, Δ=δ0, ratio .0934110919; H×H n6 equality. Holds on all known window candidates: p1 1.527638, p2 2.846534, p1⊗p2 4.374172, uniform 3ln7, H 3.89182 equality, H s=.6 equality, S62 3.968633, S65 3.998575, p* 4.048400, n2 S20 2.735466, n1 branchA .6 1.511664, n4 p2⊗p2 5.47093. Fails outside crystal n2 s=.7 H=2.481728<2.594547 and s=.8 2.46758. UNPROVED all-n.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
  - runs/phase7/pod_e_entropy/members/c7-e-w3/outputs/02_entropy_checks.json
  - runs/phase7/pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json
  - runs/phase7/pod_e_entropy/members/c7-e-w4/outputs/candidate_table.json
- **Laws checked:**
  - Δ=(H+lnm)/n=(H−L_n)/n; L_n<=nlnθ; H floor => Δ>=δ0; Iq/n<=lnθ, β0=δ0/lnθ; threshold1/16=.0625
  - β0=.0817265570919272 >1/16; >0 so any such TRMI(β0) gives Θ<θ conditional compactly (via w1 at β=.081732 slightly larger; β0 smaller bound even closer toθ but still<θ)
- **Exact checks / receipts:**
  - w5 entropy_floor_candidate/known table: all rows hold, equality hyperplane; outside crystal s=.7 fails margin −.112819
  - my 82: δ0=.09801154512348398; β0=.08172655709; H floor=(2/3)nln7; direct sums equality
  - p* H=4.04839994 vs required3.89182030 positive margin .15658; S62 3.968633 vs required3.891820 margin .07681
- **Proof gaps:**
  - H(p)>=(2/3)nln7 for all window global minimizers is UNPROVED; known candidate checks/sampling not proof. Python/n3 non-linear u1 face evidence fine but not all s>u1.
  - H2/L2 face floor alone does not prove this for s>u1 (see next entry).
- **Prior-art note:**
  - w3 sufficient entropy floor; lead addendum
- **Notes:**
  - Cleanest sufficient route; proving it for any positive lower H c>0 would also give weak TRMI beta=c/lnθ.

### P7-L2-FACE-ROUTE-B-OVERCLAIM — Route B H2/L2 floor: theorem for linear Fourier support at u1 valid; conjecture for all u1 face open; OVERCLAIM that it suffices for s>u1 window global minimizers

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OVERCLAIM  |  **Auditor:** c7-v-w2
- **Claim:** w3 theorem: for every distribution p whose Fourier support lies in a linear K⊆A_allowed (K every nonzero hits{3,4}), k<=n/3 and p is coset-uniform on K^⊥ ⇒ H2(p)=−ln||p||² >= (2/3)nln7, H(p)>=H2. Sharp at H n3/direct sums. Exact enumeration n3 8 lines,n4 128, etc. Conjecture for arbitrary p∈ker R_n∩Δ: ||p||²<=7^{-2n/3} ⇔ H2>=(2/3)nln7; sampled verified n1/n2/n3 (max n2 norm² .063173<.07468; n3 max .020408=1/49 at H; ascent no improvement). Open. **But w3 README sentence 'it implies entropy floor … and, by global minimality, on window global minimizers' is UNSUPPORTED: global minimizers at s>u1 (p*, S62) are not in ker R_n∩Δ; L2 floor on u1 face alone gives H floor only on u1 global minimizers. It cannot replace route A for the full window target.** Root LEDGER E2/POD_REPORT item5 and PHASE7_RESULTS routeB list it as 'sharper sufficient' without this restriction — overclaim if used for s>u1.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase7/pod_e_entropy/members/c7-e-w3/outputs/01_polynomial_linear_lemma.json
  - runs/phase7/pod_e_entropy/members/c7-e-w3/outputs/03_face_collision_bound.json
  - runs/phase7/pod_e_entropy/members/c7-e-w4/outputs/face_opt_n3_rows.json
- **Laws checked:**
  - coset-uniform entropy: H(p)=H(w)+(n−k)ln7 for p=∑w_C uniform on cosets; ≥(n−k)ln7≥(2/3)nln7 for linear K support
  - H(p)>=H2(p) (Renyi-2 <= Shannon) ⇒ H2 floor implies H floor
  - global minimizers at s>u1 may be boundary/support not in ker R_n; polynomial/Fourier u1 face structure does not apply
- **Exact checks / receipts:**
  - w3 01 enum n3 8 allowed lines,0 2D; n4 128 lines,0 2D; w3 H2 margins p*+.016907,S62+.012894,S65+.035579,p1+.168709,p2+.167329,S20+.061136; H×H equality
  - my H floor route math valid; H2 floor unsupported for s>u1; w2 face search n3 58 points min H=ln49; no proof all face
  - lead/c7-s-w1 message only uniform-code u1 lower bound R≥.081726557; non-uniform u1 and s>u1 search not done
- **Proof gaps:**
  - All-u1-face L2/H2 floor unproved (only linear Fourier support proved).
  - Extension of u1-face floor to s>u1 global minimizers is false as a logical implication; needs separate route A or other argument. w3 README/root should be corrected.
- **Prior-art note:**
  - w3 polynomial linear theorem; face collision ascent; H2 floor
- **Notes:**
  - Linear-Fourier-support H2 theorem is a valid PROVED fragment; the unproved general face floor is a conjecture; window sufficiency overclaimed.

### P7-FACE-GLOBAL-SEARCH-AND-W4-TIE — Face/global coverage: no point below hyperplane ratio found; w4 FISTA claim 'p_H ties global at s≈.5552/.5560' is false (p1⊗p2 strictly lower energy); global interior remains open

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w2 coverage: no face point H<(2/3)nln7, Δ<δ0 or ratio<.0934110919: n1 all7 vertices H1.527638; n2 60 LP vertices minH2.924682; n3 58 face points minH=ln49 equality (hyperplane), 80 mixtures minH4.002982, 3923 products minH5.419458; n4 all128 stable 1D hyperplanes H=3ln7=5.83773, products; w4 structured corrected n3 .093411,n4 .278027,n5 .391054,n6 direct .093411; n6 17 non-direct dim2 min .09557356. This is sampled coverage, not all-n proof. **w4 global_search.log FISTA says at s=.5552,.556,.56,.565,.57 pH ties best global m**: FALSE as a global statement; a feasible p1⊗p2 has strictly lower energy at every s>u1: at .5552 E(pH)=.0273934186371 vs E(p1⊗p2)=.0273917200142 (diff +1.699e−6); .556 +7.361e−6; .56 +3.668e−5; .565 +7.572e−5; .57 +1.174e−4; .58 +2.090e−4; .59 +3.117e−4; .6 +4.256e−4. p_H is NOT global for s>u1 (consistent with phase6 derivative slopes H .03771 > p1⊗p2 .03070; at .6 p* lower). FISTA failed to find lower basin. No global counterexample at s>u1 found; global-minimizer TRMI on (u1,.6] remains OPEN.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/members/c7-e-w2/outputs/02_face_nonlinear.json
  - runs/phase7/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase7/pod_e_entropy/members/c7-e-w4/outputs/structured_subgroups.json
  - runs/phase7/pod_e_entropy/members/c7-e-w4/outputs/global_search.log
  - runs/phase7/pod_e_entropy/members/c7-e-w4/scripts/04_global_search.py
- **Laws checked:**
  - FISTA numeric best among random starts is NOT a global lower bound; direct comparison with feasible p1⊗p2 strictly beats pH
  - p_H energy follows (1+2s^3)/49; p1⊗p2 energy computed dense W_s^{⊗3} at s=.5552…6; derivative at u1 w3 confirms lower slope
- **Exact checks / receipts:**
  - my computation: energies at s=.5552 etc listed; p2 from phase6 w1 n2_minimizers row0 (support21), p1 vertex formula; E_pH vs E_p1⊗p2; all s>u1 pH higher
  - w2 02_face_nonlinear n3 minH=ln49 equality; n3 mixtures min4.00298; products min5.41946; w4 structured corrected values; w4 global log tie lines are FISTA artifact
- **Proof gaps:**
  - Global-minimizer TRMI/RENI on strictly (u1,.6] remains OPEN; no proof, no global counterexample.
  - w4 FISTA tie claim FALSE and must be removed from root docs; no evidence p_H global s>u1. Coverage sampling not proof of H floor.
- **Prior-art note:**
  - w2 face search; w4 FISTA; phase6 derivative at u1
- **Notes:**
  - Correct answer to lead addendum: higher-rate K impossible (k≤n/3); K family cannot drive ratio0. pH not global s>u1.

### P7-W4-SUBGROUP-ERRATA-AND-INTEGRATION — w4 structured_subgroups Hq/Iq/beta were wrong then fixed (current values correct); w4 conditional integration assertion-failed, not used

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** At 15:44 earlier w4 structured_subgroups.json reported Hq=.567493,I=7.216148,I/n=2.405383,beta=.040747 for n3 K^⊥ and similarly wrong n4/.0998,n5/.1266,n6/.0407; these equal aggregated class-weight entropy, not per-pair q entropy. w4 corrected at 15:44-15:45; current values: n3 Hq4.635892,Iq3.147749,Iq/n1.04925,beta.093411; n4 Hq7.93236,Iq3.743101,Iq/n.935775,beta.278027; n5 Hq10.996731,Iq4.57055,Iq/n.91411,beta.391054; n6 direct Hq9.271784,Iq6.295497,Iq/n1.04925,beta.093411. These match w2 ranges and my receipts. w4 conditional_integration.py still assertion failed at G(1) endpoint check; log empty/aborted; its conditional numbers are NOT used; w1 N64 and w5 N80 are the valid integrations.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/members/c7-e-w4/outputs/structured_subgroups.json
  - runs/phase7/pod_e_entropy/members/c7-e-w4/scripts/03_structured_subgroups.py
  - runs/phase7/pod_e_entropy/members/c7-e-w4/outputs/conditional_integration.log
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
- **Laws checked:**
  - true Hq=2H−Iq; true Iq=n(Λlnu1+lnθ); beta=Δ/(Iq/n); for n3 true beta .093411 not .040747
  - current w4 JSON values match independent w2/w3/my receipts
- **Exact checks / receipts:**
  - current structured_subgroups.json rows printed above match w2 01 ranges and phase6 exact n3; direct sum ratio .093411
  - w4 conditional script raised AssertionError G(1) endpoint check failed; root correctly excludes it
- **Proof gaps:**
  - w4 global_search tie false (see P7-FACE-GLOBAL-SEARCH); w4 conditional integration absent; w4 subgroup numbers fixed.
- **Prior-art note:**
  - w4 phase7 outputs; my interim flag
- **Notes:**
  - No residual incorrect beta in current w4 structured file; earlier interim bug superseded.

### P7-GLOBAL-CERT-STATIONARY-PRIOR — Global certification unchanged (K1 gap .000491897; no new cert); stationary-class all-n theorem and phase6 refutations remain; no unconditional Theta bound

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Phase7 adds no unconditional Θ bound and no new global certificate. K1 n=2 exact rational lower m>=92765173/1e9=.092765173, gap .000491897 (.52746%) to 143104/1534511 unchanged; K1 n=3/KKT-MILP incomplete; p*, n2 s<1, n4 global optimality OPEN. Phase5 stationary-class theorem (s∈(u1,1]: unique uniform stationary; TRMI/RENI all n) remains; phase6 u1 global counterexample and all-KKT/SOCS refutation remain. Corridor unchanged. w1/w3/w5 all state no proof of TRMI(beta); no finite-only Θ claim.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
  - runs/phase7/pod_e_entropy/BLOCKER.md
  - runs/phase7/pod_e_entropy/LEDGER.md
  - runs/phase7/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase7_report.txt
- **Laws checked:**
  - conditional bounds not unconditional Θ; no finite-only claim
  - phase6 refutations remain; stationary theorem unaffected
- **Exact checks / receipts:**
  - w5 harness PASS 6/6; K1 reverify matches phase4/5 constants
  - root/brief/READMEs all state corridor unchanged, no unconditional bound
- **Proof gaps:**
  - Global optimality and weak TRMI unproved; conditional beta bounds only.
- **Prior-art note:**
  - Phase4/5/6
- **Notes:**
  - The only new phase7 material is conditional reduction/interval bounds, polynomial lemma, sampling.

### P7-ROOT-DOCS-AUDIT-OVERCLAIMS — Root PHASE7_RESULTS/POD_REPORT/LEDGER/BLOCKER: conditional reduction and K lemma correct, but residual wrong statements (candidate wording, K lower bound, FISTA tie, L2 sufficiency) remain at snapshot 15:47

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OVERCLAIM  |  **Auditor:** c7-v-w2
- **Claim:** Main results correct: conditional reduction formula rigorously certified (w1/w5), no proof of weak TRMI, polynomial k<=n/3 and direct-sum ratios, H routeA unproved. Errors to correct: (1) PHASE7_RESULTS line37/POD_REPORT line27/LEDGER W3 say candidate betas are 'below .0934110919 and above all other known window ratios' — backwards; other known window ratios are larger (.116945,.127298,.145288,...); candidates are below all known window ratios (hence pass known points). (2) PHASE7_RESULTS line48 says K-family 'cannot refute weak TRMI below .0934110919' — proved bound only δ0/lnθ=.08172655709; direct sums attain .093411; minimum over all K not proved (could refute β in (.081726557,.093411) in principle); β=.09 not protected by K theorem. (3) PHASE7_RESULTS line79/POD_REPORT line66/LEDGER E3/BLOCKER line93 'numeric p_H ties global at s≈.5552/.5560' — FALSE as global claim; p1⊗p2 strictly lower energy by 1.699e-6 at .5552 etc; FISTA artifact; p_H not global s>u1. (4) PHASE7_RESULTS routeB/POD_REPORT item5/LEDGER E2 list u1-face L2 floor as sufficient for window global-minimizer TRMI; it covers only u1 face; w3 README sentence 'by global minimality on window global minimizers' unsupported. Need separate routeA H floor on s>u1. (5) 'β=.09 strongest conditional .09' is fine conditionally IF TRMI(.09) proved; but cannot claim K family supports .09. β0=.081726557 is natural safe K bound.
- **Evidence files:**
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md
  - runs/phase7/pod_e_entropy/POD_REPORT.md
  - runs/phase7/pod_e_entropy/LEDGER.md
  - runs/phase7/pod_e_entropy/BLOCKER.md
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.json
  - runs/phase7/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - conditional reduction/interval numbers verified independently; K polynomial proof/rate bound valid
  - candidate wording/mathematical bounds as above; FISTA is not global solver; face L2 floor only u1
- **Exact checks / receipts:**
  - my outputs/81 (conditional numbers),82 (K bound/ratio), hw comparison p1⊗p2 vs pH at .5552..6
  - grep root at snapshot 15:47 shows wrong statements still present in PHASE7_RESULTS.md lines37,48,79; POD_REPORT lines27,66; LEDGER W3/E2/E3; BLOCKER line93
- **Proof gaps:**
  - These are documentation overclaims/errors, not a proof; none changes bottom line: no weak TRMI proof, no unconditional Θ bound, global interior open. Need root corrections before final.
- **Prior-art note:**
  - Pod E phase7 root docs; my independent receipts
- **Notes:**
  - w1/w5 rigorous bounds and polynomial theorem are valid; correct the prose.

### P7-L1 — Resumed from canonical known union90 Aut(Q)-orbits of size-22 row-fibre patterns, all lifts UNSAT; MILPs time-limited without infeasibility; completion false.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO EXACT VALUE (BOUNDS [21,22] UNCHANGED)  |  **Auditor:** c7-v-w3
- **Claim:** Resumed from canonical known union90 Aut(Q)-orbits of size-22 row-fibre patterns, all lifts UNSAT; MILPs time-limited without infeasibility; completion false.

### P7-L2 — w5 collected171 unique feasible size-22 row-fibre patterns (90 canonical + phase6 extras +20 fresh random-objective patterns); all171 lifts exhaustively UNSAT (335601 nodes,23.7s, max45497); not all orbits.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL NEGATIVE (NOT EXHAUSTIVE ORBITS)  |  **Auditor:** c7-v-w3
- **Claim:** w5 collected171 unique feasible size-22 row-fibre patterns (90 canonical + phase6 extras +20 fresh random-objective patterns); all171 lifts exhaustively UNSAT (335601 nodes,23.7s, max45497); not all orbits.

### P7-L3 — Bounds21<=alpha(Q^2)<=22 rigorous; no theta-tightness/fractional Haemers strict bound; w2 phase7 summary uses phase6 exact rho2 certificates U1/U2 and F2 route dead.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Bounds21<=alpha(Q^2)<=22 rigorous; no theta-tightness/fractional Haemers strict bound; w2 phase7 summary uses phase6 exact rho2 certificates U1/U2 and F2 route dead.

### P7-S1 — Hit-property linear code over F7 has rate k/n<=1/3 via Alon-Furedi polynomial P(x)=prod((x.g_j)^2-9), degree2n, P(0)!=0; direct sums of span(1,2,3) attain1/3 for all k. Uniform-code u1 global minimizer weak-TRMI ratio R>= [(2/3)ln7-ln theta]/ln theta =0.0817265570919>1/16=0.0625; direct R=0.093411091947.

- **Pod/source:** ?  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED SUBCASE  |  **Auditor:** c7-v-w3
- **Claim:** Hit-property linear code over F7 has rate k/n<=1/3 via Alon-Furedi polynomial P(x)=prod((x.g_j)^2-9), degree2n, P(0)!=0; direct sums of span(1,2,3) attain1/3 for all k. Uniform-code u1 global minimizer weak-TRMI ratio R>= [(2/3)ln7-ln theta]/ln theta =0.0817265570919>1/16=0.0625; direct R=0.093411091947.

### P7-S2 — No full proof of uniform positive beta on [u1,3/5] for all global minimizers obtained; reductions proved; beta=1/16 verified on all known candidates and uniform-code u1 class; non-uniform u1 faces and s>u1 global minimizers open.

- **Pod/source:** ?  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN / CONDITIONAL (ONLY SUBCASE PROVED)  |  **Auditor:** c7-v-w3
- **Claim:** No full proof of uniform positive beta on [u1,3/5] for all global minimizers obtained; reductions proved; beta=1/16 verified on all known candidates and uniform-code u1 class; non-uniform u1 faces and s>u1 global minimizers open.

### P7-S3 — w5 Phase7 audit PASS: u1 exact ratio, analytic bound matches w1, worker crosschecks; lead0.08196 typo corrected to0.081726557; no complete weak-TRMI/closure proof.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / CORRECT NEGATIVE STATUS  |  **Auditor:** c7-v-w3
- **Claim:** w5 Phase7 audit PASS: u1 exact ratio, analytic bound matches w1, worker crosschecks; lead0.08196 typo corrected to0.081726557; no complete weak-TRMI/closure proof.

### S7-01 — Weak-TRMI reduction verified as a valid CONDITIONAL theorem: if there is beta>0 such that for all n>=1, all s in [u1,3/5], all GLOBAL minimizers p of m_n(s), n Delta_n(s;p) >= beta I_q(X;Y) (equivalently R=nDelta/Iq>=beta), then Theta(C7) <= theta * exp(-int_{u1}^{3/5} x_beta(s) ds/s) < theta. Derivation: Delta<=F_s(Lambda)=h2(Lambda)+Lambda ln(2s) (all-n reverse envelope); I_q/n = Lambda ln s + L_n/n >= L1(s)-Lambda ln(1/s) (L_n/n>=L1 from m_n<=m_1^n); TRMI(beta) nDelta>=beta I_q gives F_s(Lambda)+beta Lambda ln(1/s)>=beta L1(s). G_s is strictly increasing on [0,2s/(1+2s)] (G'>=beta ln(1/s)>0), G_s(0)=0<beta L1(s), so any admissible Lambda>=x_beta(s)>0, the smallest root. R30-1 identity log alpha_n/n=log theta-int_{u1}^1 Lambda_n(s)/s ds gives Theta<=theta exp(-int_{u1}^{3/5} x_beta/s ds). For every beta>0 the integral is strictly positive (x_beta>0 on interval), so bound is strictly <theta; beta=0 gives only theta. Quantifiers: all n, all s in closed window [u1,3/5], all global minimizers; beta must be uniform in n and s. Since any code-supported uniform p has Delta=0, I_q>0, TRMI(beta>0) automatically excludes crystals/non-crystallinity separately. The hypothesis is UNPROVED for any beta>0; the bounds are conditional only, not Theta bounds.

- **Pod/source:** S/E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID CONDITIONAL THEOREM (ANY UNIFORM BETA>0 => STRICT THETA<THETA); HYPOTHESIS UNPROVED; BOUNDS CONDITIONAL ONLY  |  **Auditor:** c7-v-w4
- **Claim:** Weak-TRMI reduction verified as a valid CONDITIONAL theorem: if there is beta>0 such that for all n>=1, all s in [u1,3/5], all GLOBAL minimizers p of m_n(s), n Delta_n(s;p) >= beta I_q(X;Y) (equivalently R=nDelta/Iq>=beta), then Theta(C7) <= theta * exp(-int_{u1}^{3/5} x_beta(s) ds/s) < theta. Derivation: Delta<=F_s(Lambda)=h2(Lambda)+Lambda ln(2s) (all-n reverse envelope); I_q/n = Lambda ln s + L_n/n >= L1(s)-Lambda ln(1/s) (L_n/n>=L1 from m_n<=m_1^n); TRMI(beta) nDelta>=beta I_q gives F_s(Lambda)+beta Lambda ln(1/s)>=beta L1(s). G_s is strictly increasing on [0,2s/(1+2s)] (G'>=beta ln(1/s)>0), G_s(0)=0<beta L1(s), so any admissible Lambda>=x_beta(s)>0, the smallest root. R30-1 identity log alpha_n/n=log theta-int_{u1}^1 Lambda_n(s)/s ds gives Theta<=theta exp(-int_{u1}^{3/5} x_beta/s ds). For every beta>0 the integral is strictly positive (x_beta>0 on interval), so bound is strictly <theta; beta=0 gives only theta. Quantifiers: all n, all s in closed window [u1,3/5], all global minimizers; beta must be uniform in n and s. Since any code-supported uniform p has Delta=0, I_q>0, TRMI(beta>0) automatically excludes crystals/non-crystallinity separately. The hypothesis is UNPROVED for any beta>0; the bounds are conditional only, not Theta bounds.
- **Evidence files:**
  - runs/phase7/pod_s_spectral/lead/PHASE7_STATUS_NOTES.md
  - runs/phase7/pod_e_entropy/PHASE7_RESULTS.md §0
  - runs/phase7/pod_v_verify/c7-v-w4/outputs/audit_weak_trmi.out
- **Laws checked:**
  - Delta<=F_s(Lambda) all-n reverse entropy envelope (phase1 proved)
  - I_q/n=Lambda ln s - ln m_n/n; L_n=-ln m_n>=n L1(s) since m_n<=m_1^n
  - G_s'(x)=ln((1-x)/x)+ln(2s)+beta ln(1/s)>=beta ln(1/s)>0 on [0,2s/(1+2s)]
  - R30-1: log alpha_n/n=log theta-int_{u1}^1 Lambda_n(s)/s ds; floor Lambda>=x_beta on [u1,3/5] gives Theta<=theta exp(-int x_beta/s)
- **Exact checks / receipts:**
  - I independently recomputed roots/integrals with scipy brentq+quad and verified conditional Theta bounds: beta=1/8 x in [.0314915,.0327238], integral .00250512185434, Theta<=3.309366448315 (matches phase1); beta=1/16 x[.0133673,.0138444], integral .0010616068329, bound 3.314147018077 (<theta); beta=1/32 bound 3.316136062635; .05 3.314981020670; .005 3.317483747025; .001 3.317636996962; all <theta=3.317667207394. Checked Delta<=F_s at exact n1/n2/p* rows true with margins .25,.268,.247. Hyperplane n=3,k=1 ratio nDelta/Iq=.093411091947 (audit_weak). Pod E w1/w5 rigorous interval integration gives slightly weaker upper bounds (1/16 3.3141480544, 1/32 3.3161364819, .05 3.3149817923, .005 3.3174837906, .09 3.3121615592, .081732 3.3127793430), all <theta; w5 independent N=80 agrees slightly weaker. No unconditional Theta bound.
- **Proof gaps:**
  - No beta>0 uniform TRMI proven for all n/s/global minimizers; therefore no unconditional Theta bound. Endpoint counterexample only caps beta<=.093411091947. R30-1/reverse envelope cited from phase1; verified formula/numbers, not re-proved from scratch.
- **Prior-art note:**
  - Phase1 conditional TRMI(1/8),(1/7),EOH; phase6 u1 counterexample; phase7 weak-TRMI reduction.

### S7-02 — Linear hit-property code theorem (Alon-Furedi, exact): let K<=F7^n linear, dim k, with every nonzero codeword x in K having some coordinate in {3,4} (zero-mode Fourier frequencies). Then n>=3k, i.e. k/n<=1/3. Proof: P(m)=prod_{j=1}^n((m.g_j)^2-9) over F7 has degree 2n; P(0)=(-9)^n !=0 mod7; for nonzero m hit property gives a factor 0, so P vanishes on F7^k minus {0}; Alon-Furedi (nonvanishing polynomial at one grid point degree>=k(q-1)=6k) gives 2n>=6k. Tight by direct sums of K0=span(1,2,3) in F7^3 (k=1,n=3; direct sums k=1..5 n=3k). For p uniform on H=K^perp (|H|=7^{n-k}), at u1: p in ker R_n cap Delta => W^{tensor n}p=theta^{-n}1, p global minimizer, nDelta=(n-k)ln7-n ln theta, I_q=n(Lambda ln u1+ln theta); k/n<=1/3 and I_q<=n ln theta imply R=nDelta/I_q >= [(2/3)ln7-ln theta]/ln theta = 0.098011545123484/1.19926188758 = 0.081726557091927 >1/16=.0625. Direct sums attain k/n=1/3 and R=0.093411091947. Therefore uniform-code linear K^perp family cannot drive ratio to 0, cannot refute TRMI(beta) for beta<=.081726557 (in particular <=1/16), and cannot attain rate rho*=1-ln theta/ln7=.383701. My independent exact checks: direct sums k=1..5 every nonzero message hits {3,4}, P zero on nonzero and P(0)=6 or1 mod7, deg 2n=6k equality.

- **Pod/source:** S  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID PROVED THEOREM: K/N<=1/3; UNIFORM-CODE U1 MINIMIZERS HAVE R>=0.081726557>1/16; CANNOT DRIVE RATIO0; DIRECT SUMS ATTAIN1/3 WITH R=.093411. NO OVERCLAIM; 'HIGHER-RATE K DRIVES RATIO0' REFUTED FOR LINEAR HIT-PROPERTY CODES  |  **Auditor:** c7-v-w4
- **Claim:** Linear hit-property code theorem (Alon-Furedi, exact): let K<=F7^n linear, dim k, with every nonzero codeword x in K having some coordinate in {3,4} (zero-mode Fourier frequencies). Then n>=3k, i.e. k/n<=1/3. Proof: P(m)=prod_{j=1}^n((m.g_j)^2-9) over F7 has degree 2n; P(0)=(-9)^n !=0 mod7; for nonzero m hit property gives a factor 0, so P vanishes on F7^k minus {0}; Alon-Furedi (nonvanishing polynomial at one grid point degree>=k(q-1)=6k) gives 2n>=6k. Tight by direct sums of K0=span(1,2,3) in F7^3 (k=1,n=3; direct sums k=1..5 n=3k). For p uniform on H=K^perp (|H|=7^{n-k}), at u1: p in ker R_n cap Delta => W^{tensor n}p=theta^{-n}1, p global minimizer, nDelta=(n-k)ln7-n ln theta, I_q=n(Lambda ln u1+ln theta); k/n<=1/3 and I_q<=n ln theta imply R=nDelta/I_q >= [(2/3)ln7-ln theta]/ln theta = 0.098011545123484/1.19926188758 = 0.081726557091927 >1/16=.0625. Direct sums attain k/n=1/3 and R=0.093411091947. Therefore uniform-code linear K^perp family cannot drive ratio to 0, cannot refute TRMI(beta) for beta<=.081726557 (in particular <=1/16), and cannot attain rate rho*=1-ln theta/ln7=.383701. My independent exact checks: direct sums k=1..5 every nonzero message hits {3,4}, P zero on nonzero and P(0)=6 or1 mod7, deg 2n=6k equality.
- **Evidence files:**
  - runs/phase7/pod_s_spectral/w1_code_search/outputs/summary.json
  - runs/phase7/pod_s_spectral/w1_code_search/README.md
  - runs/phase7/pod_s_spectral/w3_global_min/outputs/01_hitting_codes.json
  - runs/phase7/pod_v_verify/c7-v-w4/outputs/audit_hitting_codes.out
  - runs/phase7/pod_v_verify/c7-v-w4/outputs/audit_weak_trmi.out
- **Laws checked:**
  - Alon-Furedi: nonzero polynomial on F_q^k nonzero at >=1 point degree>=k(q-1); or unique reduced delta0 degree6k on F7^k
  - g_i roots of m^2=9 mod7 are {3,4}; P degree2n
  - m=theta^{-n}; nDelta=H+lnm=(n-k)ln7-nln theta; I_q/n=Lambda lnu1+ln theta
  - k/n<=1/3 => nDelta/n>= (2/3)ln7-ln theta=.0980115451; I_q/n<=ln theta; ratio>=.081726557
- **Exact checks / receipts:**
  - audit_hitting_codes.out: k=1..5 direct sums all nonzero hit; P zero on nonzero, P_at0=6/1 alternating, deg2n=6k. ratiobound recomputed .08172655709192699 in audit_weak_trmi.out; delta0=.098011545123484; hyperplane direct ratio .0934110919470122. Pod S w1 exhaustive n=3/4 RREF: n3 allowed only k1 (8 lines), no k2; n4 only k1 (128), k2/k3 none; w3 n3 k1 count8 R.093411, n3 k2 0, n4 k1 128 R>=.25777, n4 k2/k3 0. Consistent. Alon-Furedi cited (standard theorem), not reproved.
- **Proof gaps:**
  - Alon-Furedi cited; theorem covers linear K hit-property only. It does not prove global TRMI(1/16) for all global minimizers (nonlinear/nonuniform/s>u1 open). Lower bound .081726 might not be sharp for all linear codes; direct sums .093411; no ratio0.
- **Prior-art note:**
  - Lead polynomial addendum; phase7 Pod S w1 Alon-Furedi proof and exhaustive n3/4; Pod E w3.

### S7-03 — PROVED PARTIAL weak-TRMI(1/16): for all u1 uniform-code global minimizers p (p uniform on H=K^perp with linear hit-property K), R=nDelta/I_q >= [(2/3)ln7-ln theta]/ln theta =0.081726557091927 >1/16=0.0625; equivalently TRMI(1/16) holds on this subclass (and beta<=.081726557). Direct sums attain ratio .093411091947<1/8 (so TRMI(1/8) fails there, phase6) but >1/16. This is a genuine partial positive uniform-beta result only on the linear uniform-code subclass; not all global minimizers. w5 audit: analytic bound .08172655709192725, u1 exact true hyperplane ratio .093411; w1/w3/w5 flag lead typo '~.08196' -> correct .08172655709; lead status also has 'n*0.098223' typo should be n*0.0980115.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PROVED PARTIAL RESULT: TRMI(1/16) ON U1 UNIFORM-CODE GLOBAL-MINIMIZER SUBCLASS; NOT A PROOF ON ALL GLOBAL MINIMIZERS; NOT THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** PROVED PARTIAL weak-TRMI(1/16): for all u1 uniform-code global minimizers p (p uniform on H=K^perp with linear hit-property K), R=nDelta/I_q >= [(2/3)ln7-ln theta]/ln theta =0.081726557091927 >1/16=0.0625; equivalently TRMI(1/16) holds on this subclass (and beta<=.081726557). Direct sums attain ratio .093411091947<1/8 (so TRMI(1/8) fails there, phase6) but >1/16. This is a genuine partial positive uniform-beta result only on the linear uniform-code subclass; not all global minimizers. w5 audit: analytic bound .08172655709192725, u1 exact true hyperplane ratio .093411; w1/w3/w5 flag lead typo '~.08196' -> correct .08172655709; lead status also has 'n*0.098223' typo should be n*0.0980115.
- **Evidence files:**
  - runs/phase7/pod_s_spectral/w1_code_search/outputs/summary.json
  - runs/phase7/pod_s_spectral/w2_beta_proof/outputs/02_reduction.json
  - runs/phase7/pod_s_spectral/lead/PHASE7_STATUS_NOTES.md §1B
  - runs/phase7/pod_s_spectral/w5_phase7_audit/outputs/phase7_audit.log
- **Laws checked:**
  - for p uniform K^perp at u1: p in ker R_n => W^np=theta^-n1, m=theta^-n; H=(n-k)ln7; nDelta=(n-k)ln7-nln theta
  - I_q/n=Lambda ln u1+ln theta <= ln theta; k/n<=1/3
  - ratio >=(.0980115451)/1.1992618876=.081726557>1/16
- **Exact checks / receipts:**
  - Independent audit_weak_trmi.out: delta0/lnθ=.08172655709192699; hyperplane ratio .09341109194701219. audit_hitting_codes.out direct sums k1..5. Pod S w5 audit PASS with discrepancies only lead analytic typo corrected; w1 summary same .08172655709192699. My E6 phase6 exact hyperplane values match. Valid subclass proof; no extension claimed.
- **Proof gaps:**
  - Only linear uniform-code u1 subclass; nonuniform u1 face and all s>u1 global minimizers open; no uniform beta for full window.
- **Prior-art note:**
  - Phase6 u1 hyperplane counterexample; phase7 coding-interface theorem.

### S7-04 — General rigorous reductions/sufficient entropy gap: for any global minimizer p of m_n(s) on window, L=-ln m, H=H(p), R=nDelta/I_q=(H-L)/I_q. m>=sum p_x^2 => H(p)>=H_2(p)=-ln sum p_x^2 >=L; KKT Wp>=m1 and W_xx=1,W_xy>=0 => p_x<=m; I_q=nLambda lns+L<=L and I_q<=H (mutual info<=entropy); m_n(s)>=theta^{-n} => L<=n ln theta. Hence R >= (H-L)/L = H/L - 1. Sufficient: H(p)>=(1+beta)L (equivalently for target beta=1/16: H>=(17/16)L, or p_max<=m^{17/16}) => R>=beta. Also H>=(2/3)n ln7 would imply Delta>=(2/3)ln7-ln theta=delta0=.0980115451 and beta0=delta0/ln theta=.081726557>1/16. All valid but the entropy gap/floor is UNPROVED for general nonuniform u1 face and s>u1 global minimizers; verified numerically on all listed window candidates (H floor equality at u1 hyperplane; p* H/L-1=.13718>1/16; S62/S65 pass; p_H KKT s=.56-.6 H=ln49 pass; outside-window n2 crystals s=.7,.8 fail H floor margin -.1128,-.1270).

- **Pod/source:** S  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID PROVED REDUCTIONS + SUFFICIENT CONDITIONAL LEMMA; ENTROPY GAP/H FLOOR UNPROVED FOR GENERAL GLOBAL MINIMIZERS; NUMERICALLY PASSES WINDOW CANDIDATES  |  **Auditor:** c7-v-w4
- **Claim:** General rigorous reductions/sufficient entropy gap: for any global minimizer p of m_n(s) on window, L=-ln m, H=H(p), R=nDelta/I_q=(H-L)/I_q. m>=sum p_x^2 => H(p)>=H_2(p)=-ln sum p_x^2 >=L; KKT Wp>=m1 and W_xx=1,W_xy>=0 => p_x<=m; I_q=nLambda lns+L<=L and I_q<=H (mutual info<=entropy); m_n(s)>=theta^{-n} => L<=n ln theta. Hence R >= (H-L)/L = H/L - 1. Sufficient: H(p)>=(1+beta)L (equivalently for target beta=1/16: H>=(17/16)L, or p_max<=m^{17/16}) => R>=beta. Also H>=(2/3)n ln7 would imply Delta>=(2/3)ln7-ln theta=delta0=.0980115451 and beta0=delta0/ln theta=.081726557>1/16. All valid but the entropy gap/floor is UNPROVED for general nonuniform u1 face and s>u1 global minimizers; verified numerically on all listed window candidates (H floor equality at u1 hyperplane; p* H/L-1=.13718>1/16; S62/S65 pass; p_H KKT s=.56-.6 H=ln49 pass; outside-window n2 crystals s=.7,.8 fail H floor margin -.1128,-.1270).
- **Evidence files:**
  - runs/phase7/pod_s_spectral/w2_beta_proof/outputs/02_reduction.json
  - runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/02_entropy_stationarity.json
  - runs/phase7/pod_s_spectral/lead/PHASE7_STATUS_NOTES.md §1C
- **Laws checked:**
  - m=p^TWp>=sum p_x^2 (W entries >=0, diagonal1) => H2>=L
  - KKT for global min: Wp>=m1 equality on support; p_x<=(Wp)_x=m
  - I_q=nLambda lns+L, ln s<=0 Lambda>=0 =>I_q<=L; I_q=H-H(Y|X)<=H
  - H>=(1+beta)L => R>=beta
- **Exact checks / receipts:**
  - Derivations checked; w2/w4 outputs consistent. Phase6 exact n1/n2/p* and phase7 w2 candidate table: p* R=.145288, H/L-1=.137182>1/16; u1 hyperplane ratio .093411, H/(nln7)=4/3; outside crystals fail H floor. My audit_weak_trmi.out reproduces Delta<=F, beta conditional; H-floor candidate values read. No proof all-n.
- **Proof gaps:**
  - H>=(1+beta)L or H>=(17/16)L or H>=(2/3)n ln7 unproved for all nonuniform u1 face and s>u1 global minimizers; only u1 uniform-code subclass proved; no weak TRMI(1/16) general.
- **Prior-art note:**
  - Phase1 universal entropy identities; phase7 w2/w4 reductions.

### S7-05 — Weak-TRMI constant status phase7: NO positive uniform beta>0 is PROVED for all global minimizers on the closed window [u1,3/5]; no counterexample to all beta>0 found. Known exact upper cap: TRMI(beta) fails at u1 hyperplane if beta>.093411091947, so any uniform beta must be <=.093411091947 if true. Candidate beta=1/16=.0625, .05, 1/32, .005, .09, .081732 all below .093411 and above all other known window ratios; not contradicted by known data. Linear hit-property codes cannot refute beta<=.081726557 and cannot give ratio0; nonuniform u1 face random samples n2 minR .58015, n3 minR .70048; n1/n2 LP vertices pass; all recorded s>u1 window candidates R>=.093411 at u1/.116945 KKT p_H s=.6/.127298 S62; no certified-global ratio0. Outside-window n2 crystals s=.7-.95 R=.0607-.0616 violate 1/16, so proof must use window. Global optimality p*/n2 s<1/n3 open.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: NO POSITIVE UNIFORM BETA PROVED; NO COUNTEREXAMPLE TO ALL BETA>0; CAP BETA<=.093411; LINEAR CLASS CANNOT DRIVE RATIO0; GENERAL WEAK TRMI(1/16) OPEN  |  **Auditor:** c7-v-w4
- **Claim:** Weak-TRMI constant status phase7: NO positive uniform beta>0 is PROVED for all global minimizers on the closed window [u1,3/5]; no counterexample to all beta>0 found. Known exact upper cap: TRMI(beta) fails at u1 hyperplane if beta>.093411091947, so any uniform beta must be <=.093411091947 if true. Candidate beta=1/16=.0625, .05, 1/32, .005, .09, .081732 all below .093411 and above all other known window ratios; not contradicted by known data. Linear hit-property codes cannot refute beta<=.081726557 and cannot give ratio0; nonuniform u1 face random samples n2 minR .58015, n3 minR .70048; n1/n2 LP vertices pass; all recorded s>u1 window candidates R>=.093411 at u1/.116945 KKT p_H s=.6/.127298 S62; no certified-global ratio0. Outside-window n2 crystals s=.7-.95 R=.0607-.0616 violate 1/16, so proof must use window. Global optimality p*/n2 s<1/n3 open.
- **Evidence files:**
  - runs/phase7/pod_s_spectral/lead/PHASE7_STATUS_NOTES.md
  - runs/phase7/pod_s_spectral/w2_beta_proof/outputs/01_candidates.json
  - runs/phase7/pod_s_spectral/w3_global_min/outputs/03_phase7_summary.json
  - runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/01_kkt_analysis.json
- **Laws checked:**
  - TRMI(beta) all n,s,global minimizers; ratio R=nDelta/Iq; uniform beta must be <= inf ratio over window global minimizers
  - known upper cap u1 hyperplane exact .093411; linear class lower .0817266; beta=1/16 between
- **Exact checks / receipts:**
  - Read Pod S lead notes/candidates/w3/w4; Pod E phase7 root independently reports same: no proof weak TRMI(beta) any beta>0; known min ratio .093411; beta candidates all pass; outside crystals fail; linear K<=n/3; w5 audit PASS. My audit_weak_trmi.out/audit_hitting_codes.out reproduce .0817266 and .093411. Valid status summary, labelled open/conditional.
- **Proof gaps:**
  - Nonuniform u1 face; s>u1 global minimizers; certified-global ratio0; entropy floor; no weak TRMI proof; no unconditional Theta bound.
- **Prior-art note:**
  - Phase6 TRMI(1/8) refuted at u1; phase7 weak-TRMI program.

### S7-06 — Face/global search finite data: u1 face ker R_n cap Delta sampling n=2 60 random LP vertices min R=.58015, n=3 40-58 face points/mixtures min R=.70048 (hyperplane exact min .093411 outside random), n1 7 vertices min .30938; n4 3923 products min .14787; n6 direct sums of two 3-block hyperplanes attain H=4ln7, Delta=delta0, R=.0934110919; 17 other random 2D subgroups minR .0955736; no face point with H<(2/3)nln7, Delta<delta0, or R<.093411 found. p_H exact KKT at s=.56,.57,.58,.59,.6 with H=ln49 and R=.095906,.100961,.106154,.111483,.116945 all >1/16; m_exact at .6=179/6125; p_H not global at s>.6 (m_H=.02922449 > global .02843799 at .6), so only KKT. All finite sampled/numeric; no proof of full face or s>u1 global minimizers; no counterexample.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE LAB / NEGATIVE SEARCH; NO FACE/GLOBAL COUNTEREXAMPLE BELOW .093411; WEAK TRMI GENERAL REMAINS OPEN; SAMPLES NOT PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Face/global search finite data: u1 face ker R_n cap Delta sampling n=2 60 random LP vertices min R=.58015, n=3 40-58 face points/mixtures min R=.70048 (hyperplane exact min .093411 outside random), n1 7 vertices min .30938; n4 3923 products min .14787; n6 direct sums of two 3-block hyperplanes attain H=4ln7, Delta=delta0, R=.0934110919; 17 other random 2D subgroups minR .0955736; no face point with H<(2/3)nln7, Delta<delta0, or R<.093411 found. p_H exact KKT at s=.56,.57,.58,.59,.6 with H=ln49 and R=.095906,.100961,.106154,.111483,.116945 all >1/16; m_exact at .6=179/6125; p_H not global at s>.6 (m_H=.02922449 > global .02843799 at .6), so only KKT. All finite sampled/numeric; no proof of full face or s>u1 global minimizers; no counterexample.
- **Evidence files:**
  - runs/phase7/pod_s_spectral/w3_global_min/outputs/02_face_search.json
  - runs/phase7/pod_s_spectral/w4_kkt_beta/outputs/02_entropy_stationarity.json
  - runs/phase7/pod_e_entropy/members/c7-e-w2/outputs/02_face_nonlinear.json
- **Laws checked:**
  - u1 face global minimizers = ker R_n cap Delta; entropy floor H>=(2/3)nln7 implies R>=.0817266>1/16; hyperplane equality H=3ln(7^{2/3})
  - p_H boundary KKT verified separately at s=.56-.6; not global for s>u1
- **Exact checks / receipts:**
  - Read w3 face_search/n3 hitting table, w4 KKT/entropy_stationarity, Pod E w2 face_nonlinear; values consistent. My phase6 exact hyperplane values match. No point below hyperplane ratio; samples not exhaustive; w4 notes outside crystals fail H floor. No overclaim of proof; search finite.
- **Proof gaps:**
  - Finite sampling; nonuniform u1 face all points not covered; s>u1 global minimizers unclassified; no certified-global ratio<.093411; entropy floor unproved.
- **Prior-art note:**
  - Phase6 u1 face; phase7 face searches.

### S7-07 — Pod S phase7 docs/root completeness and overclaim audit: root PHASE7_RESULTS.md/json not present at audit cutoff 15:47:32 EST; lead PHASE7_STATUS_NOTES.md, lead constants, and w1-w5 worker READMEs/outputs present; w5 phase7 audit PASS with only discrepancy: lead update quoted analytic ratio ~.08196; correct [(2/3)ln7-ln theta]/ln theta=0.081726557091927 (still >1/16), flagged by w1/w3/w5 and corrected in notes; lead notes also contain typo n*0.098223 instead of n*0.0980115 in item B (inequality/numeric bound .0817266 itself correct). Main claims are properly scoped: rate<=1/3 theorem valid; TRMI(1/16) proved only for u1 uniform-code global minimizers; general weak TRMI beta>0 open; conditional integration only; no unconditional Theta bound; no finite-only Theta claim; H3 no advance; no counterexample to all beta>0 claimed. Root not audited.

- **Pod/source:** S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: PROPERLY SCOPED PARTIAL RESULTS + OPEN WEAK TRMI; MINOR ARITHMETIC TYPOS ONLY (CORRECT VALUES .081726557, .098011545); NO OVERCLAIM; ROOT ABSENT AT CUTOFF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase7 docs/root completeness and overclaim audit: root PHASE7_RESULTS.md/json not present at audit cutoff 15:47:32 EST; lead PHASE7_STATUS_NOTES.md, lead constants, and w1-w5 worker READMEs/outputs present; w5 phase7 audit PASS with only discrepancy: lead update quoted analytic ratio ~.08196; correct [(2/3)ln7-ln theta]/ln theta=0.081726557091927 (still >1/16), flagged by w1/w3/w5 and corrected in notes; lead notes also contain typo n*0.098223 instead of n*0.0980115 in item B (inequality/numeric bound .0817266 itself correct). Main claims are properly scoped: rate<=1/3 theorem valid; TRMI(1/16) proved only for u1 uniform-code global minimizers; general weak TRMI beta>0 open; conditional integration only; no unconditional Theta bound; no finite-only Theta claim; H3 no advance; no counterexample to all beta>0 claimed. Root not audited.
- **Evidence files:**
  - runs/phase7/pod_s_spectral/lead/PHASE7_STATUS_NOTES.md
  - runs/phase7/pod_s_spectral/w5_phase7_audit/outputs/phase7_audit.log
  - runs/phase7/pod_s_spectral/w5_phase7_audit/outputs/verify_phase7_audit.json
- **Laws checked:**
  - compare lead notes/worker outputs to independent receipts; check conditional vs unconditional labels; check minor arithmetic typos
- **Exact checks / receipts:**
  - w5 audit log PASS/discrepancy typo; my receipts audit_weak_trmi.out/audit_hitting_codes.out agree with corrected .081726557091927 and delta0=.098011545123484; Pod E phase7 root independently gives same statuses and rigorous conditional integrations. Root PHASE7_RESULTS absent at cutoff; no overclaim in lead notes/worker docs beyond two arithmetic typos (one already flagged, one minor display).
- **Proof gaps:**
  - Root PHASE7_RESULTS not present at cutoff; general weak TRMI open; no unconditional Theta bound.
- **Prior-art note:**
  - Phase7 Pod S deliverables.

### S7-08 — H3/closure follow-up in phase7 Pod S: no new H3 proof, upper bound, or closure result; Pod S phase7 focus weak TRMI. Phase6 results remain: H3 universal finite C OPEN; no upper C; rigorous lower bounds C>=1.444393408759857 (Paley13 exact rational cert), C>=1.304518790971574 (w4 rho2(Q) cert)>theta(Q)/4, C>=1.272187 (w1), C>=1.25 exact C5; Paley37 SCS numerical C>=~2.29085 uncertified; with C>=1.304518791, H3 no longer gives F2(Q)<theta (4C>=5.218075>thetaQ). No new closure; no finite-only Theta. Phase7 Pod S outputs contain no H3 counterexample/upper claim.

- **Pod/source:** S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** PRIOR/OPEN: H3 UNIVERSAL C UNPROVED, NO C UPPER; RIGOROUS LOWER BOUNDS PHASE6 STAND; NO PHASE7 H3 ADVANCE OR OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** H3/closure follow-up in phase7 Pod S: no new H3 proof, upper bound, or closure result; Pod S phase7 focus weak TRMI. Phase6 results remain: H3 universal finite C OPEN; no upper C; rigorous lower bounds C>=1.444393408759857 (Paley13 exact rational cert), C>=1.304518790971574 (w4 rho2(Q) cert)>theta(Q)/4, C>=1.272187 (w1), C>=1.25 exact C5; Paley37 SCS numerical C>=~2.29085 uncertified; with C>=1.304518791, H3 no longer gives F2(Q)<theta (4C>=5.218075>thetaQ). No new closure; no finite-only Theta. Phase7 Pod S outputs contain no H3 counterexample/upper claim.
- **Evidence files:**
  - runs/phase6/pod_s_spectral/lead/outputs/phase6_corollaries.json
  - runs/phase7/pod_s_spectral/lead/PHASE7_STATUS_NOTES.md
- **Laws checked:**
  - phase6 exact certs unchanged read-only; H3 open; no new upper C in phase7 Pod S files
- **Exact checks / receipts:**
  - Reviewed all phase7 Pod S files: w1 code_search, w2 beta_proof, w3 global_min, w4 kkt_beta, w5 audit, lead notes — all weak-TRMI/u1/coding; none claims H3 advance. Phase6 audit receipts remain valid (not rerun phase7). No H3 overclaim.
- **Proof gaps:**
  - Constant H3 open; no upper C; no unbounded family; phase7 no change.
- **Prior-art note:**
  - Phase6 rigorous C bounds; phase7 no H3 work.

### S7-09 — Pod A phase7 absent: runs/phase7 contains only pod_e_entropy, pod_l_lower, pod_s_spectral, pod_v_verify; no pod_a_algebraic deliverables to audit. No new G_p/top-k/fractional Haemers claims from Pod A in phase7. Phase6 status remains: top-k product conjecture unproved/no counterexample; partial rank7 d2 theorem; G_p>=B(p) for p>=p*=0.12381820485186, p<p* open; no subtheta representation; no fractional Haemers upper<theta; no strict Theta bound.

- **Pod/source:** A  |  **Verdict class:** **OTHER**  |  **Raw verdict:** PRIOR/ABSENT: POD A PHASE7 NOT PRESENT; NO NEW G_P/UPPER CLAIMS TO AUDIT; PHASE6 STATUS UNCHANGED  |  **Auditor:** c7-v-w4
- **Claim:** Pod A phase7 absent: runs/phase7 contains only pod_e_entropy, pod_l_lower, pod_s_spectral, pod_v_verify; no pod_a_algebraic deliverables to audit. No new G_p/top-k/fractional Haemers claims from Pod A in phase7. Phase6 status remains: top-k product conjecture unproved/no counterexample; partial rank7 d2 theorem; G_p>=B(p) for p>=p*=0.12381820485186, p<p* open; no subtheta representation; no fractional Haemers upper<theta; no strict Theta bound.
- **Evidence files:**
  - runs/phase7/ (no pod_a_algebraic directory)
- **Laws checked:**
  - filesystem listing runs/phase7 at 15:39-15:47: no pod_a_algebraic directory
- **Exact checks / receipts:**
  - ls runs/phase7 each poll: pod_e_entropy, pod_l_lower, pod_s_spectral, pod_v_verify only. No Pod A files. Prior phase6 Pod A claims already audited (phase6 submission A6-01..06); no new claims.
- **Proof gaps:**
  - G_p p<p* open; top-k conjecture open; no subtheta matrix; no Theta bound.
- **Prior-art note:**
  - Phase6 Pod A audit.

### ALL7-01 — FINAL ANSWER phase7: NO complete proof exists in audited Pod S/phase7 material. Weak-TRMI(beta>0) for all n,s in [u1,3/5], all global minimizers is UNPROVED for every beta>0; no counterexample to all beta>0 was found. Any positive uniform beta>0 would rigorously imply Theta(C7)<=theta exp(-int x_beta/s ds)<theta (conditionally verified), so the reduction is valid; beta=1/8 already false at u1 (phase6 ratio .093411091947), any uniform beta must be <=.093411091947 if true. Candidate beta=1/16 remains OPEN generally but PROVED on u1 uniform-code global minimizers via Alon-Furedi: linear hit-property codes K<=F7^n have k/n<=1/3, so R>=.081726557091927>1/16; direct sums attain rate1/3 and R=.093411091947 (constant, cannot drive ratio->0; ratio->0 would need rate rho*=1-ln theta/ln7=.383701>1/3, impossible for linear K). Higher-rate linear K cannot drive ratio0. Nonuniform u1 face and s>u1 global minimizers remain open; sampled face points R>=.58015/n2 and .70048/n3; no certified-global ratio<.093411. Sufficient entropy gap H>=(17/16)L or H>=(2/3)n ln7 unproved; holds all listed window candidates incl hyperplane equality (.093411), fails outside-window crystals. Pod S phase7 root absent at cutoff; lead notes/w1-w5 outputs audited; minor arithmetic typos corrected. Pod A absent. H3 unchanged: universal C open, no upper C, rigorous lower C>=1.444393409 (Paley13), no H3 F2(Q)<theta. No unconditional Theta(C7) bound; corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954.

- **Pod/source:** ALL  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF; WEAK-TRMI(BETA>0) UNPROVED GENERALLY; TRMI(1/16) PROVED ONLY UNIFORM-CODE U1 SUBCLASS; BETA CAP .093411; CONDITIONAL THETA<THETA REDUCTION VALID; NO UNCONDITIONAL THETA BOUND; H3 OPEN; POD A ABSENT  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase7: NO complete proof exists in audited Pod S/phase7 material. Weak-TRMI(beta>0) for all n,s in [u1,3/5], all global minimizers is UNPROVED for every beta>0; no counterexample to all beta>0 was found. Any positive uniform beta>0 would rigorously imply Theta(C7)<=theta exp(-int x_beta/s ds)<theta (conditionally verified), so the reduction is valid; beta=1/8 already false at u1 (phase6 ratio .093411091947), any uniform beta must be <=.093411091947 if true. Candidate beta=1/16 remains OPEN generally but PROVED on u1 uniform-code global minimizers via Alon-Furedi: linear hit-property codes K<=F7^n have k/n<=1/3, so R>=.081726557091927>1/16; direct sums attain rate1/3 and R=.093411091947 (constant, cannot drive ratio->0; ratio->0 would need rate rho*=1-ln theta/ln7=.383701>1/3, impossible for linear K). Higher-rate linear K cannot drive ratio0. Nonuniform u1 face and s>u1 global minimizers remain open; sampled face points R>=.58015/n2 and .70048/n3; no certified-global ratio<.093411. Sufficient entropy gap H>=(17/16)L or H>=(2/3)n ln7 unproved; holds all listed window candidates incl hyperplane equality (.093411), fails outside-window crystals. Pod S phase7 root absent at cutoff; lead notes/w1-w5 outputs audited; minor arithmetic typos corrected. Pod A absent. H3 unchanged: universal C open, no upper C, rigorous lower C>=1.444393409 (Paley13), no H3 F2(Q)<theta. No unconditional Theta(C7) bound; corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954.
- **Evidence files:**
  - runs/phase7/pod_v_verify/c7-v-w4/submission.md
  - runs/phase7/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - conditional weak-TRMI theorem all n/s/global minimizers
  - linear hit-property code rate<=1/3; uniform-code R floor .0817266
  - beta cap .093411; beta=1/16 partial proof only; entropy gap unproved
  - no unconditional Theta bound; corridor unchanged
- **Exact checks / receipts:**
  - Independent outputs: audit_weak_trmi.out (beta 1/8 bound 3.3093664483; 1/16 3.3141470181; 1/32 3.3161360626; .05 3.3149810207; .005 3.3174837470; .001 3.3176369970; all<theta; delta0=.0980115451; beta0=.08172655709; hyperplane ratio .093411091947; Delta<=F checks), audit_hitting_codes.out (direct sums k1..5 hit property, P zero nonzero/P0 nonzero, deg2n=6k). No positive uniform beta proved for full window; no counterexample all beta>0; no Theta strict bound. H3 phase6 receipts stand.
- **Proof gaps:**
  - Weak TRMI(1/16) general global minimizers; nonuniform u1 face; s>u1 global minimizers; entropy floor; certified-global ratio0; no unconditional Theta bound; H3 universal C; Pod S root absent at cutoff.
- **Prior-art note:**
  - Phase6 TRMI(1/8) refuted at u1; phase7 weak-TRMI reduction/coding theorem.

### P7-WEAK-TRMI-IMPLICATION — If there exists a fixed beta>0 such that for all n>=1 and every global minimizer p of p^T W_s^{⊗n}p at every s in [u1,3/5], nΔ_n(s;p) >= beta I_q(p), then Theta(C7) <= theta exp(-∫_{u1}^{3/5} x_beta(s) ds/s) < theta, where x_beta(s) is the smaller root of G_s(x)=F_s(x)+beta x ln(1/s)=beta L1(s).

- **Pod/source:** Weak-TRMI claim audit (lead phase7 reduction)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID CONDITIONAL THEOREM (DERIVATION/QUANTIFIERS VERIFIED; HYPOTHESIS UNPROVED)  |  **Auditor:** c7-v-w5
- **Claim:** If there exists a fixed beta>0 such that for all n>=1 and every global minimizer p of p^T W_s^{⊗n}p at every s in [u1,3/5], nΔ_n(s;p) >= beta I_q(p), then Theta(C7) <= theta exp(-∫_{u1}^{3/5} x_beta(s) ds/s) < theta, where x_beta(s) is the smaller root of G_s(x)=F_s(x)+beta x ln(1/s)=beta L1(s).
- **Laws checked:**
  - derivation
  - quantifiers
  - scope
- **Exact checks / receipts:**
  - Envelope/integration identity and F_s/L1/Iq formulas checked algebraically; constants independently reproduced
  - Conditional implication true: any uniform beta>0 would prove Theta(C7)<theta; vacuous without proof of beta
  - No finite-level shortcut; no beta>0 proved; no strict Theta bound now
- **Proof gaps:**
  - Hypothesis TRMI(beta) for some beta>0 on all-n/global minimizers window unproved; current known beta cap<=.0934110919
- **Prior-art note:**
  - Phase0/1 entropy programme carried
- **Notes:**
  - Envelope/integration identity and F_s/L1/Iq formulas checked algebraically; constants independently reproduced
  - Conditional implication true: any uniform beta>0 would prove Theta(C7)<theta; vacuous without proof of beta
  - No finite-level shortcut; no beta>0 proved; no strict Theta bound now

### P7-BETA-CONSTANTS — Independently compute conditional Theta bounds for beta candidates and verify constants/roots; compare lead/w1 numbers.

- **Pod/source:** c7-v-w5 independent computation + Pod E w1/w5 rigorous conditional bounds  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID NUMERICAL/INTERVAL CONDITIONAL COMPUTATION; NO UNCONDITIONAL BOUND  |  **Auditor:** c7-v-w5
- **Claim:** Independently compute conditional Theta bounds for beta candidates and verify constants/roots; compare lead/w1 numbers.
- **Laws checked:**
  - my_computation
  - w1 rigorous intervals
  - constants
  - known caps
- **Exact checks / receipts:**
  - my bounds match w1 rigorous intervals well inside; e.g. 1/16 3.31414702 in [3.31414604,3.31414805]; 1/32 3.31613606 in [3.31613567,3.31613648]; .05 3.31498102 in [3.31498030,3.31498179]
  - conditionally all candidate beta give strict Theta<theta; no proof of any beta
  - lead .08196 slip corrected to .081726557; known u1 cap beta<=.0934110919
- **Proof gaps:**
  - TRMI(beta) unproved for every beta>0; candidate bounds conditional
- **Prior-art note:**
  - entropy programme prior
- **Notes:**
  - my bounds match w1 rigorous intervals well inside; e.g. 1/16 3.31414702 in [3.31414604,3.31414805]; 1/32 3.31613606 in [3.31613567,3.31613648]; .05 3.31498102 in [3.31498030,3.31498179]
  - conditionally all candidate beta give strict Theta<theta; no proof of any beta
  - lead .08196 slip corrected to .081726557; known u1 cap beta<=.0934110919

### P7-LINEAR-K-FAMILY — Linear K<=F7^n with every nonzero codeword hitting {3,4}: p uniform on H=K^⊥ is global minimizer at u1; nΔ=(n−k)ln7−nlnθ, Iq/n=Λln u1+lnθ. Higher-rate K? Can ratio→0 refute any positive uniform beta?

- **Pod/source:** Lead addendum + Pod S w1/w5 + my independent verification  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PROOF/REDUCTION: LINEAR K FAMILY CANNOT REFUTE WEAK TRMI(BETA) FOR BETA<=1/16 NOR DRIVE RATIO->0; MAX RATE1/3; NO ALL-FACE THEOREM  |  **Auditor:** c7-v-w5
- **Claim:** Linear K<=F7^n with every nonzero codeword hitting {3,4}: p uniform on H=K^⊥ is global minimizer at u1; nΔ=(n−k)ln7−nlnθ, Iq/n=Λln u1+lnθ. Higher-rate K? Can ratio→0 refute any positive uniform beta?
- **Laws checked:**
  - construction
  - rate_bound
  - higher_rate
  - ratio
  - nonlinear
- **Exact checks / receipts:**
  - Alon–Füredi proof valid; k<=n/3 exact; rate1/3 attained by direct sums; w2 greedy n7 invalid (4 bad msgs)
  - formulas nΔ/Iq verified; linear family R>=.081726557>.0625, cannot refute positive beta or drive ratio0; caps beta<=.0934110919
  - nonlinear u1 points/search open; no ratio<.093411 found
- **Proof gaps:**
  - nonuniform u1-face ratio lower bound/ratio->0 open; Alon–Füredi only linear K
- **Prior-art note:**
  - Alon–Füredi classical; hit-code support prior phase7 lead/w1
- **Notes:**
  - Alon–Füredi proof valid; k<=n/3 exact; rate1/3 attained by direct sums; w2 greedy n7 invalid (4 bad msgs)
  - formulas nΔ/Iq verified; linear family R>=.081726557>.0625, cannot refute positive beta or drive ratio0; caps beta<=.0934110919
  - nonlinear u1 points/search open; no ratio<.093411 found

### P7-ENTROPY-FLOOR-CONJ — Sufficient entropy-floor conjecture H(p)>=(2/3)n ln7 for all global minimizers s∈[u1,3/5] ⇒ Δ>=delta0=.0980115451 and TRMI(beta0=.081726557) since Iq/n<=ln theta; equality at u1 hyperplane; would give Theta<theta conditionally.

- **Pod/source:** Pod E w1/w3/w5 + Pod S w2/w3 attempt  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/OPEN CONJECTURE; PROVED ONLY ON UNIFORM-CODE U1 SUBCLASS; NO WEAK TRMI PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Sufficient entropy-floor conjecture H(p)>=(2/3)n ln7 for all global minimizers s∈[u1,3/5] ⇒ Δ>=delta0=.0980115451 and TRMI(beta0=.081726557) since Iq/n<=ln theta; equality at u1 hyperplane; would give Theta<theta conditionally.
- **Laws checked:**
  - proof_status
  - sufficient
  - proved_subclass
  - other_reduction
- **Exact checks / receipts:**
  - entropy floor holds all known window candidates, equality hyperplane; fails s=.7 outside; unproved
  - if proved gives beta0=.081726557 and conditional Theta≈3.31278<theta
  - uniform-code u1 subclass proved via Alon–Füredi; nonuniform/s>u1 open
- **Proof gaps:**
  - H≥(2/3)nln7 unproved; nonuniform face and s>u1 global minimizers open; no beta>0 proved
- **Prior-art note:**
  - entropy programme phase0-6; new phase7
- **Notes:**
  - entropy floor holds all known window candidates, equality hyperplane; fails s=.7 outside; unproved
  - if proved gives beta0=.081726557 and conditional Theta≈3.31278<theta
  - uniform-code u1 subclass proved via Alon–Füredi; nonuniform/s>u1 open

### P7-PODE-BOUNDARY-AND-CAPS — Known exact counterexamples to TRMI(1/8) and RENYI(3/2) at s=u1,n=3 (global hyperplane) and KKT/SOSC at s>u1; caps on beta; scope.

- **Pod/source:** Pod E phase6 exact + my verification + Pod S w4 KKT analysis  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID REFUTATION OF TRMI(1/8), RENYI(3/2), ALL-KKT/SOSC UNIVERSAL BETA>.116944948; EXACT U1 GLOBAL; NO S>U1 CERTIFIED-GLOBAL COUNTEREXAMPLE YET  |  **Auditor:** c7-v-w5
- **Claim:** Known exact counterexamples to TRMI(1/8) and RENYI(3/2) at s=u1,n=3 (global hyperplane) and KKT/SOSC at s>u1; caps on beta; scope.
- **Laws checked:**
  - u1
  - s>u1 KKT
  - caps
  - w4_global_search
- **Exact checks / receipts:**
  - u1 boundary global counterexample exact verified; cap beta<=.0934110919; KKT/SOSC beta cap<=.116944948 at .6; all-KKT uniform cap<=.0934110919 via limit
  - w4 numerical tie at .5552-.57 suggest p_H global near u1; not certified; open global interval unknown
  - no strict Θ upper from counterexample; TRMI/RENI open on remaining interior; beta>0 proof absent
- **Proof gaps:**
  - global-minimizer interior counterexample for s>u1 not certified; weak beta proof open; conditional integration still valid if beta<=cap proved
- **Prior-art note:**
  - entropy phase0-6
- **Notes:**
  - u1 boundary global counterexample exact verified; cap beta<=.0934110919; KKT/SOSC beta cap<=.116944948 at .6; all-KKT uniform cap<=.0934110919 via limit
  - w4 numerical tie at .5552-.57 suggest p_H global near u1; not certified; open global interval unknown
  - no strict Θ upper from counterexample; TRMI/RENI open on remaining interior; beta>0 proof absent

### P7-PODS-AUDIT — Audit Pod S/E phase7 proofs/claims: Alon–Füredi rate bound; uniform-code u1 TRMI(1/16); nonlinear face sampling; Pod S w5 audit PASS; w4 conditional integration; no full beta proof/counterexample.

- **Pod/source:** Pod S w1/w2/w3/w4/w5 + Pod E w2/w3/w4/w5 phase7  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL PROOFS/REDUCTIONS (ALON–FÜREDI, UNIFORM-CODE SUBCLASS); OPEN FOR FULL WEAK TRMI; NO NEW EXACT COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** Audit Pod S/E phase7 proofs/claims: Alon–Füredi rate bound; uniform-code u1 TRMI(1/16); nonlinear face sampling; Pod S w5 audit PASS; w4 conditional integration; no full beta proof/counterexample.
- **Laws checked:**
  - PodS_w1
  - PodS_w2
  - PodS_w3
  - PodS_w4
  - PodS_w5
  - PodE
- **Exact checks / receipts:**
  - Pod S Alon–Füredi rate proof valid; uniform-code u1 class TRMI(1/16) proved; reduction valid; nonlinear samples min ratio .093411 no counterexample
  - no full proof: nonuniform u1 face and s>u1 global minimizers open; no exact new counterexample ratio<.093411
  - minor w5 boolean artifact; w4 numeric tie uncertified
- **Proof gaps:**
  - full H entropy gap/TRMI(beta>0) unproved; nonlinear u1 face not exhausted; global interior unknown
- **Prior-art note:**
  - entropy programme prior; Alon–Füredi classical
- **Notes:**
  - Pod S Alon–Füredi rate proof valid; uniform-code u1 class TRMI(1/16) proved; reduction valid; nonlinear samples min ratio .093411 no counterexample
  - no full proof: nonuniform u1 face and s>u1 global minimizers open; no exact new counterexample ratio<.093411
  - minor w5 boolean artifact; w4 numeric tie uncertified

### P7-PRIOR-ART-HYGIENE — Prior art/novelty and errata.

- **Pod/source:** c7-v-w5 prior-art + hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty and errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior art: Alon–Füredi classical; weak-TRMI route internal; linear K family new
  - hygiene issues listed; no overclaim accepted except conditional clearly labeled
  - root phase7 results absent at poll
- **Proof gaps:**
  - none
- **Prior-art note:**
  - classical extremal/entropy
- **Notes:**
  - prior art: Alon–Füredi classical; weak-TRMI route internal; linear K family new
  - hygiene issues listed; no overclaim accepted except conditional clearly labeled
  - root phase7 results absent at poll

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (20 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_code_search/README.md`, `pod_s_spectral/w1_code_search/outputs/summary.json`, `pod_s_spectral/w1_code_search/submission.md`, `pod_s_spectral/w2_beta_proof/README.md`, `pod_s_spectral/w2_beta_proof/outputs/01_candidates.json`, `pod_s_spectral/w2_beta_proof/submission.md`, `pod_s_spectral/w3_global_min/README.md`, `pod_s_spectral/w3_global_min/outputs/03_phase7_summary.json`, `pod_s_spectral/w3_global_min/submission.md`, `pod_s_spectral/w4_kkt_beta/README.md`, `pod_s_spectral/w4_kkt_beta/submission.md`, `pod_s_spectral/w5_phase7_audit/README.md`, `pod_s_spectral/w5_phase7_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (14 candidate-bearing docs): `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/outputs/phase7_summary.json`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/outputs/p7_summary.txt`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (25 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE7_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase6.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase6.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/outputs/candidate_table.json`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase7_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase7_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase7_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

