# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T21:19:08+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **40**. Canonical verdict classes: `CONDITIONAL`=6, `OPEN`=4, `OVERCLAIM`=2, `PRIOR_ART`=2, `PROVED_FRAGMENT`=5, `VALID_FRAGMENT`=21.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P9-CAL-01 — Phase-9 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase9 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase9/pod_v_verify/lead/outputs/pod_v_harness_p9.json
  - runs/phase9/pod_v_verify/lead/outputs/check_pod_l_constants_p9.json
  - runs/phase9/pod_v_verify/lead/outputs/check_msquad47_p9.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P9-STATE — Phase-9 starting state: entropy-gap floors unproved/no certified-global counterexample; alpha(Q_H^2) open {21,22} with histogram reduction a=#{m_x=2}: known90 a0:84,a1:3,a2:1,a3:2; fixed a=1,2,3 infeasible, remaining a=0 binary or a>=4; corridor unchanged

- **Pod/source:** carried Phase-8 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-9 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-8 consensus carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. Entropy-gap target H(p)>=(17/16)L_n for all window global minimizers UNPROVED; stronger H>=(2/3)nln7 UNPROVED; H2/collision/norm forms UNPROVED; no certified-global violation. Exact reductions conditional only: Iq<=L_n; H>=17/16L_n => TRMI(1/16) => conditional Theta<=3.3141480544; H2=L+ln(1/qx). All known window candidates pass; tightest u1 hyperplane n3 H=H2=ln49, gap17+.069173, norm²1/49<=m^{17/16}.02186983, qx.74525<=.79862674; H deformation s=.6 passes gaps but non-global KKT and fails TRMI(1/8); outside s=.7 crystal fails gap17-.004812. u1 face target ||p||²<=7^{-2n/3} unproved general; nonlinear extreme points exist n2 support21-25; n2 samples maxnorm²~.0613<.07468; n3 hyperplane equality; n4 full face unenumerated; linear K⊥ only proved class k<=n/3 ratio>=.081726557; max-atom/autocorrelation/pair LPs insufficient. TRMI(1/8) refuted at u1 by pH ratio.0934110919; all-KKT/SOSC refuted interior; pH non-global s>u1; global-minimizer TRMI strictly (u1,.6] open. alpha(Q_H^2): rigorous 21<=alpha<=22 exact OPEN {21,22}; no22-set/no valid alpha<=21 proof; known canonical90 Aut-orbits raw23912 all lifts UNSAT; all Phase8 MILPs kTimeLimit completed:false; w4 all-zero found_m/m artifacts invalid; w5 SA2.24M steps0 new; w3 B&B incomplete. Phase9 new Q_H histogram reduction: a=#{x:m_x=2}; known90 distribution a=0:84,a=1:3,a=2:1,a=3:2; fixing doubled rows up to stabilizer, all a=1 (1 rep), a=2 (10 reps), a=3 (198 reps) cases HiGHS infeasible; remaining unknown only (1) a=0 binary size22 patterns (84 known orbits; MILP with 1379 clique rows +10142 sparse cuts timed out), (2) a>=4 (no known feasible pattern; fixed-histogram SA found none, no proof). Any new22-set still needs lift; all known90 lift UNSAT. theta-tightness OPEN; no strict multiplicative upper below theta(Q); one-way implication only. H3 route dead (exact rho2(Q) certs; universal C open, Paley13 rigorous lower C>=1.444393); G_p p>=.1238182048518635 proved, p<p*/G_p>=H_f/top-k product unproved, no subtheta; Q~ remaining5 hard E77_6,13,16,28,F567 numeric. Phase-9 focus: audit entropy-floor proofs/counterexamples and Q_H histogram claims.
- **Evidence files:**
  - runs/phase8/pod_v_verify/PHASE8_VERIFICATION.md
- **Proof gaps:**
  - No complete proof; all Phase-8 open obligations carried

### P9-RESULT-HIST — Phase 9 Q_H histogram: all nonbinary size-22 row-fibre patterns a>=1 eliminated exactly (entries<=2; max a=3 OPTIMAL; a=1,2,3 fixed-histogram infeasible); ONLY binary a=0 remains OPEN; alpha stays [21,22]

- **Pod/source:** L (phase8/9)+V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** SUPERSEDED OPEN STATUS BY P9-RESULT-ALPHA21: HISTOGRAM REDUCTION VALID (ALL NONBINARY A>=1 EXCLUDED) AND BINARY A=0 MILP NOW INDEPENDENTLY KINFEASIBLE => ALPHA(Q_H^2)=21 EXACTLY; NO THETA(C7) BOUND  |  **Auditor:** lead
- **Claim:** Phase-9 Q_H histogram reduction (independently audited w1,w5,w3; Pod L w3/lead): (1) any size-22 row-fibre pattern m (m_x=|S_x|, sum22, all1379 maximal-clique rows sum_C m<=4) has entries<=2: own MILP with m0∈{3,4}, m_i∈[0,4], sum22, clique rows is Infeasible; Q_H vertex-transitive by translations => no row m_x>=3; so m∈{0,1,2}^49. (2) Let a=#{x:m_x=2}. Known canonical union90 Aut(Q)-orbits has a-distribution {a=0:84, a=1:3, a=2:1, a=3:2}; all entries∈{0,1,2}, sum22, all clique sums<=4; raw orbit sizes sum23912={294:73,147:16,98:1}; w3 known raw23912 exact verified, raw binary22589. (3) MAX-A MILP: binary u_i=1[m_i>=1], w_i=1[m_i=2], m=u+w, w<=u, sum m=22, clique rows sum_C m<=4, objective maximize sum w. HiGHS status kOptimal max a=3 (Pod L w3 84.9s; Pod L lead independent 91.7s; Pod V w1 own model60.88s and w5 own model50.55s both kOptimal max_a3; optimal witness a=3 counts{0:30,1:16,2:3}, sum22, w<=u, all clique rows valid). Hence a>=4 infeasible/excluded exactly (computer-assisted MILP; no missed a>=4). (4) Fixed-histogram a=1,2,3 exclusions: fix W={x:m_x=2} up to Stab_Aut0 (order6), orbit reps a1=1,a2=10,a3=198; reduce to binary u with u=1 on W, sum u=22−a, clique rows sum_C u<=4−|W∩C|, no-good cuts on known same-a supports with same W (safe: all supports fixed cardinality22−a so cannot exclude proper superset). Phase8 Pod L outputs: a1 1/1 kInfeasible(max6.2s), a2 10/10 kInfeasible(max2.8s), a3 198/198 kInfeasible(max1.2s); w5 independently reran copied p8_fixedW.py with OUT redirected only: all kInfeasible 0 feasible/witness none; w1 independently verified counts/statuses. Therefore no unknown row-fibre orbit with a=1,2,3. COMBINED with max a<=3: ALL nonbinary a>=1 size-22 row-fibre patterns are rigorously excluded; only a=0 binary size-22 row-fibre patterns remain (84 known binary orbits). This is a new rigorous partial reduction; it does NOT prove alpha=21 because unknown binary a=0 patterns are not yet excluded. (5) Binary a=0 MILPs all OPEN/timeouts: w4 phase9 binary_a0_result HighsModelStatus.kTimeLimit26.1s cuts6763 rows8143 no solution; branches (u2,u3)=(0,0)27.1s,(0,1)26.8s,(1,0)26.1s kTimeLimit no incumbent, (1,1) killed; lead binary_u0u1_result kTimeLimit85.1s; w1 900s proof still running at snapshot no status2; w4 phase9_final completed:false new_orbits[] new_count0 certified[21,22]; no status2/new feasible binary orbit. Any alpha=21 claim from max-a/fixedW/timeouts would be overclaim; none made. Rigorous interval stays 21<=alpha(Q^2)<=22, alpha(G')∈[20,21]; no22-set; theta-tightness OPEN; no strict multiplicative upper below theta(Q); theta=theta'=Delsarte=theta(Q); fractional Haemers [sqrt21,6.125]; theta(G') SDP unsolved; one-way implication only. H3 carried exact U1/U2 C bounds; G_p p>=.1238182; Q~ remaining5; no complete proof. Pod L phase9 root absent at final snapshot. [PHASE-9 FINAL UPDATE: binary a=0 MILP later completed genuine kInfeasible (Pod L w1 247.4s + Pod V w1 own independent430.4s + Pod V w3 independent402.9s); exact alpha(Q_H^2)=21 proved as finite computer-assisted result; see P9-RESULT-ALPHA21. All "OPEN/binary kTimeLimit" statuses in this entry are historical/superseded; no alpha=21 overclaim from timeouts; final proof rests on three genuine kInfeasible runs.]
- **Evidence files:**
  - runs/phase9/pod_l_lower/members/c7-l-w3/outputs/max_twos_milp.json
  - runs/phase8/pod_l_lower/members/c7-pod-l/README.md
  - runs/phase9/pod_v_verify/c7-v-w1/submission.json
  - runs/phase9/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1 own MILP kOptimal max_a3 60.88s, own entries<=2 MILP infeasible, own fixedW counts; w5 own max_a3 kOptimal 50.55s + reran fixedW a1/2/3 all kInfeasible; Pod L lead independent max_a kOptimal91.7s; all own1379 cliques; w3 known raw23912/hist validated
  - binary a=0 all kTimeLimit/timeouts, no status2/no22-set; alpha interval [21,22] carried
- **Proof gaps:**
  - Unknown binary a=0 row-fibre patterns not excluded (84 known orbits; MILP kTimeLimit); alpha(Q_H^2) exact 21 vs22 open; no22-set; theta-tightness open; no strict multiplicative upper below theta(Q)

### P9-RESULT-ENTROPY — Phase 9 entropy-floor: still UNPROVED/no certified counterexample; new PZ second-moment mechanism valid but conditional; support/cap route corrected; n1 collision bound proved; naive degree2 PSD/SOS obstruction; no unconditional Theta bound

- **Pod/source:** E/S (phase9)+V audit  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN/CONDITIONAL (ENTROPY-GAP H>=17/16L, H>=L+CN C>0, COLLISION/H2, H>=2/3NLN7 ALL UNPROVED; NO CERTIFIED-GLOBAL COUNTEREXAMPLE) + VALID FRAGMENTS (PZ SECOND-MOMENT BOUND; N1 EXACT COLLISION BOUND; DEGREE-2 PSD/SOS OBSTRUCTION; SUPPORT/CAP CORRECTION); NO UNCONDITIONAL THETA BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-9 Pod E/S entropy-gap results: NO proof of H(p)>=(17/16)L_n, NO proof of ANY positive linear gap H>=L_n+c n (c>0), NO proof of collision ||p||²<=m_n^{17/16} (q_x<=m_n^{1/16}) or H>=(2/3)nln7 for all window global minimizers; NO certified-global counterexample found. All known window candidates pass; tightest u1 hyperplane n3 H=H2=ln49, L=3lnθ, c=(H−L)/3=.0980115451, gap17+.06917303. Outside-window n2 crystals min c=.069888612 at s=.95 (s=.70 .070727), s=1 c=0: window/global essential. NEW PZ SECOND-MOMENT MECHANISM (w3, valid but unproved): a=#{i:x_i~y_i} under q, μ=E_q[a]=nΛ, E2=E_q[a²]; q_x=Pr_q[a=0]<=1−μ²/E2 (Paley–Zygmund). Trivial a²<=n a gives E2<=nμ and mean-only q_x<=1−Λ. PZ sharper: PZ/two-moment LP bound qx<=m_n^{1/16} passes 16/16 tested window points; mean-only 1−Λ fails 5/16 (n3 s=.56,.58,.6,S62,S65). Sufficient unproved lemma E2<=(nΛ)²/(1−m_n^{1/16}) => qx<=m^{1/16} => H2>=17/16L=>H>=17/16L=>TRMI(1/16)=>conditional Theta<=3.3141480544. PZ as bound for strong H>=(2/3)nln7 passes only13/16, fails p*,S62,S65 as bound though actual qx passes; PZ natural for17/16L/TRMI1/16. No universal E2 bound beyond trivial/unproved. CORRECTION p1 n1 'E2 threshold exception' is WRONG: n1 a∈{0,1} => a²=a => E2=E=.23411309 exactly; trivial threshold nE=.23411309, actual equals threshold exactly (PZ bound 1−E=.765887<=target .927786 passes); w1 JSON threshold .054809 is degenerate LP-bisection artifact; no actual E2 above threshold at any tested point; root should remove exception. CAP-DEFECT RELAXATION (w3): n3 support49, 36 atoms at m=theta^-3=.0273842934215 and remainder1−36m=.0141654368 on one atom (12→0+) gives max weight=m cap but H=3.6071230179<floor3.8918202981 margin.284697; NOT in P3 (fails Fourier zeros) and not global; only refutes sufficiency of support>=49 + atom cap p<=m. Support lower bound T>=7^{2n/3} does NOT imply H>=lnT: H<=lnT always, strict nonuniform (p1 T5 H1.527638<ln5; p2 T21 H2.846534<ln21); only n3 uniform H=ln49. Box kernel <p,K_B^{⊗n}p>=Σ|p̂|²=1 gives only lower norm bound ||p||²>=5^{-n} (wrong direction). SUPPORT/VERTEX: P_n=kerR_n∩Δ ⇔ Fourier vanishes on B^n\{0}, B={0,±1,±2}, |B|5; vertices support T<=5^n independent box characters unique positive solution; entropy concave min at vertex. Known vertices verified n1 p1 T5 H1.527638, n2 p2 nonlinear nonuniform T21, n3 p1^3 T125, p1⊗p2 T105, hyperplane p_H T49 rank49. n=1 EXACT COLLISION BOUND PROVED (Pod S w4 analytic; w4 audit): P_1 modes {0,±3}, p_x=(1/7)(1+2ρ cos(2π3x/7−φ)), positivity => ρ<=u1=.5549581321; ||p||²=(1+2ρ²)/7 <= (1+2u1²)/7=.2308510081057 < 7^{-2/3}=.2732758832532 margin.042424875; H>=1.52763778>floor1.29727343; attained by p1 vertex; n=1 completely solved only, does not extend n>=2. EXACT DEGREE-2 PSD/SOS OBSTRUCTION: naive C0−||p||²=p^T(−I+A^T H A)p+const with M=−I+A^T H A PSD impossible since for nonzero v∈ker A, v^T M v=−||v||²<0; ker A dims 7^n−5^n=2,24,218 (n1,2,3); copositive/higher-degree/entropy needed; SCS infeasible n1,2 consistent. SAMPLES negative coverage: n1 all7 vertices minH1.527638; n2 1500 distinct LP vertices minH2.8465342631 maxcollision.06317315631<target.0746797084 supports21-25; Pod E w2 n2 825 unique vertices minH2.89899 maxnorm2.061334; n3 60 sparse LP vertices minH4.452426 maxcollision.014151; n3 random/collision ascent maxcollision.01432-.01562<1/49=.020408, minH4.34-4.48>ln49; hyperplane p_H exact equality ||p||²=1/49,H=ln49=3.891820298; coset mixtures collision Σλ_i²/49<=1/49,H>=ln49; n4 target7^{-8/3}=.00557705884 (corrected), structured products pass; n4 full face dim1776 not enumerated. Max-atom/autocorrelation/pair-majorization linear relaxations give θ^{-n}>target (n1 .3014>.2733,n2 .09085>.07468,n3 .02738>.02041), insufficient; need quadratic factorization/copositive/higher SOS. s>u1 not attempted in phase9; global-minimizer entropy/TRMI strictly (u1,.6] OPEN; Phase8 pH non-global s>u1, TRMI(1/8) refuted at u1, all-KKT/SOSC refuted interior; stationary theorem. Any positive c in H>=L+c n gives TRMI(c/lnθ) positive conditional; no positive c proof; Phase7 conditional Theta bounds conditional only; no unconditional Theta(C7)<theta. H3/closure/G_p/Q~ carried. NO complete proof.
- **Evidence files:**
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
  - runs/phase9/pod_s_spectral/PHASE9_RESULTS.md
  - runs/phase9/pod_v_verify/c7-v-w5/submission.json
  - runs/phase9/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - w2/w4/w5/w1 entropy audits no proof/no counterexample; PZ bound and two-moment LP checks; n1 analytic collision bound verified exact; n3 cap-defect H3.607123 recomputed but not face; support/cap logic corrected; n2/n3 samples pass; vertex rank criterion known points; naive degree2 PSD kernel obstruction exact
  - w1 PZ p1 threshold error corrected by w2: E2=E=.234113; root should remove exception
- **Proof gaps:**
  - H(p)>=(17/16)L_n, H>=L_n+c n c>0, collision ||p||²<=m^{17/16}, H>=(2/3)nln7 unproved for all window global minimizers; no certified-global counterexample; PZ E2 lemma unproved; nonlinear u1 face and s>u1 global minimizers open; no positive weak-TRMI beta proof; no unconditional Theta<theta

### P9-W1-REPRO — w1 phase9 final: independent max-a/fixedW/histogram audits, entropy no proof/no counterexample, PZ checks; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT HISTOGRAM/MAX-A/FIXEDW EXACT AUDITS; ENTROPY/PZ AUDIT) BUT ITS P1 E2-THRESHOLD REMARK SUPERSEDED; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase9 final: 78 files; ALL_PHASE9_SELFTESTS_PASSED, PHASE9_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 98c9950571e56a233c28d8c32507cd59621d25ea14c8554a4af42cd37d2a18a1 (74 files; mismatches[]). Answer NO complete proof; corridor unchanged. Q_H histogram independently CONFIRMED: own script audit_histogram_phase9.py, outputs/histogram_phase9_audit.json: known90 histogram {a0:84,a1:3,a2:1,a3:2} all entries0..2 sum22 clique sums<=4 bad[]; own independent HiGHS MILP (own1379 cliques, binary u,w,m=u+w,w<=u,sum22,clique<=4,maximizeΣw,time_limit300) HighsModelStatus.kOptimal time60.88s max_a=3 valid witness counts{0:30,1:16,2:3} => a>=4 infeasible. Entries<=2: own separate MILP m0∈{3,4},m_i∈[0,4],sum22,clique rows Infeasible; translation transitivity => no row m_x>=3; m∈{0,1,2}^49. fixedW own stab0 W-orbit counts a1=1,a2=10,a3=198; Phase8 fixedW statuses a1 1/1 kInfeasible(max6.2s),a2 10/10(max2.8s),a3 198/198(max1.2s),any_validfalse. Combined a<=3 and a1-3 infeasible => only a=0 binary size22 row-fibre patterns remain (84 known binary orbits). Alpha interval unchanged [21,22]. Binary a=0 MILP: w4 completed:false new_count0 any_lift_satfalse; root kTimeLimit90.5s; branches (u2,u3) all kTimeLimit 26-27s, (1,1) killed; lead kTimeLimit85.1s; w1 900s proof still running at snapshot no status2; w5 trials time-limited no primal. No22-set, no valid alpha<=21 proof. ENTROPY: UNPROVED, no certified counterexample. Pod E PHASE9_RESULTS bottom line no proof H>=17/16L, collision ||p||²<=m^{17/16}, any H>=L+cn c>0; no certified-global counterexample; tightest u1 hyperplane c=.0980115451,gap17+.06917303; outside crystals min c=.0698886. Pod E w2 vertices n1 7,n2 825 unique,n3 extra149 violations0; n2 maxnorm2.061334<target.0746797 minH2.89899; n3 maxnorm2=1/49 equality. Pod S n2 1500 vertices maxcollision.0631731563 minH2.8465343; n1 analytic bound .2308510081<.2732758833 exact; n4 target7^{-8/3}=.00557705884 corrected. PZ second-moment sufficient lemma tested16 candidates 16/16; trivial mean-only11/16; no universal E2 bound/unproved. PZ strong floor bound passes13/16 fails p*,S62,S65 though actual qx passes. NOTE w1 p1 E2 threshold exception retained is erroneous (n1 E2=E=.234113, threshold trivial nE=.234113; JSON .054809 LP-bisection artifact); w2 corrected; root should remove. Carried weak-TRMI conditional intervals/linear K. No complete proof. [FINAL ADDENDUM: w1 own independent binary a=0 MILP rerun completed genuine kInfeasible time430.399s nodes16511 has_x=false cuts6763 rows8143; own audit_binary_a0_phase9.py; this independently confirms alpha(Q_H^2)=21 exactly as finite result; earlier "still running at snapshot" superseded.]
- **Evidence files:**
  - runs/phase9/pod_v_verify/c7-v-w1/submission.json
  - runs/phase9/pod_v_verify/c7-v-w1/README.md
  - runs/phase9/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash98c99505...74 files; own MILP max_a3 kOptimal60.88s; own entries<=2 MILP infeasible; fixedW counts/status; entropy audit no proof/no counterexample; PZ checks 16/16/13/16

### P9-CORR-REGISTER — Phase-9 corrections register

- **Pod/source:** V (phase9 corrections register)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** CORRECTED/OPEN (HISTOGRAM REDUCTION VALID NONBINARY EXCLUDED; ENTROPY FLOORS UNPROVED/NO COUNTEREXAMPLE; P1 THRESHOLD ERROR CORRECTED; NO COMPLETE PROOF; CORRIDOR UNCHANGED)  |  **Auditor:** lead
- **Claim:** Phase-9 corrections: (a) p1 n=1 E2-threshold 'exception' in w1 second_moment_thresholds.json/root sec0.2 is WRONG: n1 a∈{0,1} => a²=a => E2=E=.2341130925 exactly; trivial threshold nE=.2341130925, actual equals threshold exactly; PZ bound qx=1−E=.765887<=target .927786 passes; w1 JSON .054809 is degenerate LP-bisection artifact (single feasible point E2=E). No actual E2 above threshold at any tested point; root should remove exception sentence. (b) Support/cap route correction: support lower bound T>=7^{2n/3} does NOT imply H>=lnT (H<=lnT always, strict nonuniform p1 T5 H1.527638<ln5; p2 T21 H2.846534<ln21); cap-defect n3 support49 36 atoms at m + remainder gives H=3.607123<floor3.891820 but NOT in P3/global; only refutes sufficiency of support>=49+atom cap p<=m; box kernel identity gives only lower norm bound ||p||²>=5^{-n} wrong direction. (c) Pod E w2 vertex enumeration 825 n2/470 n3 is nonexhaustive (missed known p2 support21 and n3 hyperplane support49); rank criterion covers; w4 notes saved w2 minH2.9022 vs saved 2.904345/2.920041 minor. (d) Pod S root quotes w2 300 random minH2.9022 not in saved output; minor; all pass target. (e) Q_H: max-a MILP kOptimal max3 and fixedW a1/2/3 infeasible independently verified by w1/w5; combines to eliminate ALL nonbinary a>=1 row-fibre patterns; only binary a=0 open. Any alpha=21 claim from max-a/fixedW/timeouts would be OVERCLAIM; none made; alpha stays [21,22], no22-set, no alpha<=21 proof. Binary a=0 MILPs all kTimeLimit/no status2: w4 binary_a0 26.1s, branches 26-27s, lead binary_u0u1 85.1s, w1 900s still running at snapshot, w5 time-limited. (f) Hygiene: Pod S lead wrote binary phase9 output n3_best_sparse.npy (plus phase8 lead .npy flags) — .npy discipline violation, not used as certified. Pod E root PHASE9_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER complete; Pod S root PHASE9_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER complete; Pod L phase9 root docs absent at final snapshot; Pod A/T phase9 absent. No Pod V pycache. (g) No proof of entropy-gap H>=17/16L, H>=L+cn c>0, collision/H2, H>=2/3nln7; no certified-global counterexample; PZ mechanism valid but E2 lemma unproved; n1 collision bound proved only; naive degree2 PSD/SOS obstruction; no unconditional Theta<theta bound; conditional weak-TRMI Phase7 unchanged conditional. No complete proof; corridor unchanged. [FINAL ADDENDUM: binary a=0 status now settled: Pod L w1 genuine kInfeasible247.4s; Pod V w1 own independent kInfeasible430.4s nodes16511; Pod V w3 independent kInfeasible402.9s nodes17697; w5 own300s kTimeLimit not counterexample; alpha(Q_H^2)=21 exactly computer-assisted finite; no Theta(C7) bound; earlier "alpha stays [21,22]" statuses superseded.]
- **Evidence files:**
  - runs/phase9/pod_v_verify/c7-v-w1/submission.json
  - runs/phase9/pod_v_verify/c7-v-w3/submission.json
  - runs/phase9/pod_v_verify/c7-v-w4/submission.json
  - runs/phase9/pod_v_verify/c7-v-w5/submission.json
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
  - runs/phase9/pod_s_spectral/PHASE9_RESULTS.md
- **Exact checks / receipts:**
  - w1/w5 independent max-a kOptimal and fixedW; w2/w4/w5 entropy/PZ/n1; w3 cap-defect recomputation; w5 p1 E2 exact; Pod L binary kTimeLimit

### P9-RESULT-ALPHA21 — EXACT alpha(Q_H^2)=21 PROVED computer-assisted (finite Q_H result): normalized binary a=0 MILP genuine kInfeasible in 3 independent runs; nonbinary all excluded; no Theta(C7) bound

- **Pod/source:** L (phase9)+V independent validation  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT (COMPUTER-ASSISTED EXACT FINITE ALPHA(Q_H^2)=21 VIA NORMALIZED BINARY MILP KINFEASIBLE REPRODUCED INDEPENDENTLY BY W1 AND W3; NONBINARY EXCLUDED BY MAX-A/FIXED-HISTOGRAM; 21-SET LOWER) + THETA-TIGHTNESS OPEN; NO THETA(C7) PROOF; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-9 final finite theorem: alpha(Q_H^2)=21 EXACTLY (computer-assisted exact; finite only, NOT a Theta(C7) proof). Logical chain: (A) lower bound alpha(Q_H^2)>=21 via verified 21-set (210 pairs zero conflicts, independently verified Phase3/4). (B) upper alpha(Q_H^2)<=21: every independent set of size22 would give row-fibre m_x=|S_x|, sum m=22, all1379 maximal-clique rows sum_C m<=4. (1) entries<=2: own MILP m0 in{3,4}, m_i in[0,4], sum22, clique rows Infeasible (w1 audit m_ge3_infeasible_audit.json status2); translations transitive => no m_x>=3; m in{0,1,2}^49. (2) a=#{x:m_x=2}; max-a MILP u=1[m>=1], w=1[m=2], m=u+w, w<=u, sum22, clique rows, maximize sum w: HiGHS kOptimal max a=3 (Pod L w3 84.9s; Pod L lead 91.7s; Pod V w1 own60.88s; Pod V w5 own50.55s; witness a=3 counts{0:30,1:16,2:3} valid) => a>=4 infeasible. (3) fixed-histogram a=1,2,3: W={m=2} reps under Stab0 a1=1,a2=10,a3=198; binary u=1 on W, sum u=22−a, clique rows sum_Cu<=4−|W∩C|, safe exact no-good cuts on known same-W supports (all supports cardinality22−a); Phase8 outputs a1 1/1,a2 10/10,a3 198/198 all kInfeasible; Pod V w5 independently reran copied p8_fixedW.py all kInfeasible; w1 verified => no a=1,2,3 patterns. (4) binary a=0 normalized MILP: any binary U size22 has some x∈U with x+e1 notin U (else U union of e1 7-cycles =>7|22 contradiction); translate x→0 => WLOG u0=1,u1=0 (translation is Aut(Q)). Model 49 binary vars, u0=1,u1=0, sum u=22, 1379 clique rows sum_Cu<=4, plus exact no-good cuts sum_{i in im}u_i<=21 for all distinct normalized known binary orbit images im with u0=1,u1=0. Known canonical90 includes84 binary Aut-orbits; raw binary images22589; normalized distinct images u0=1,u1=0 =6763 (independently rebuilt/verified by w1 and w5; all size22 binary u0=1,u1=0 clique-valid; all84 orbits have normalized image; cuts safe since every u fixed cardinality22 so a cut excludes only exactly im). Model rows8143=1379 clique+1 sum+6763 cuts, cols49, nnz158537. Genuine HiGHS kInfeasible: Pod L w1 p9_result/log 'Status Infeasible' time247.424s nodes18038 primal/dual0 has_x=false; Pod V w1 OWN independent rebuild/rerun kInfeasible time430.399s nodes16511 has_x=false cuts6763 rows8143 (outputs/binary_a0_independent_result.json/.log, script audit_binary_a0_phase9.py); Pod V w3 independent rebuild/rerun kInfeasible time402.920s nodes17697 has_x=false cuts6763 rows8143 (outputs/audit_binary_a0_repro.json/.out); Pod V w5 own independent rebuild/rerun kInfeasible time204.55s nodes18038 has_x=false cuts6763 rows8143 (outputs/audit_binary_a0_milp_long.json/.log). Pod V w5 own300s rerun hit kTimeLimit300.1s nodes12059 no x (slower under contention, not counterexample); w5 then reran with time_limit900 and FINISHED genuine kInfeasible time204.55s nodes18038 has_x=false cuts6763 rows8143 (outputs/audit_binary_a0_milp_long.json/.log). Thus no unknown binary a=0 pattern. Combined (2)-(4) no size22 row-fibre pattern exists => alpha(Q_H^2)<=21. With (A): alpha(Q_H^2)=21 exactly; alpha(G')=20; no22-set. Consequences FINITE ONLY: alpha(Q^3)>=21*4=84, alpha(Q^4)>=21^2=441; Theta(Q_H)>=sqrt21=4.582575694956; lift1029 words C7^6 rate3.1773805236628263; delta2>=1−21/theta(Q)^2=.2283533875446; theta(Q_H)=5.216754752740535; theta(Q_H^2)=27.214530150240957; theta'=Delsarte=theta; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication Theta(Q)=theta(Q)=>Theta(C7)=theta(C7) only. NO Theta(C7) upper bound / corridor movement (Theta(C7) corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954). This finite exact value does NOT resolve Shannon capacity; no complete proof of Theta(C7). Pod L root PHASE9_RESULTS 16:09 claims exact alpha=21; accepted as finite computer-assisted exact after independent model/cut validation + three independent kInfeasible runs. H3/G_p/Q~ carried unchanged.
- **Evidence files:**
  - runs/phase9/pod_l_lower/members/c7-l-w1/outputs/p9_result.json
  - runs/phase9/pod_l_lower/members/c7-l-w1/outputs/p9_infeasibility_certificate.json
  - runs/phase9/pod_l_lower/members/c7-l-w1/outputs/p9_log.txt
  - runs/phase9/pod_v_verify/c7-v-w1/outputs/binary_a0_independent_result.json
  - runs/phase9/pod_v_verify/c7-v-w1/outputs/binary_a0_independent.log
  - runs/phase9/pod_v_verify/c7-v-w3/outputs/audit_binary_a0_repro.json
  - runs/phase9/pod_v_verify/c7-v-w5/outputs/audit_binary_a0_stats.json
- **Exact checks / receipts:**
  - w1 own independent binary MILP kInfeasible430.399s nodes16511; w3 independent build_cuts repro kInfeasible402.920s nodes17697; w5 own independent long rerun kInfeasible204.55s nodes18038; Pod L w1 genuine kInfeasible247.424s nodes18038; all has_x false cuts6763 rows8143. w5 300s earlier run kTimeLimit (contention) superseded by 900s kInfeasible.
  - w1/w5 independently rebuilt Aut294 perms, cliques1379, binary84, normalized cuts6763 all valid; normalization/cut-safety proof; max-a kOptimal max3 own w1/w5; entries<=2 w1 MILP infeasible; fixedW a1-3 all kInfeasible independent w5 rerun
  - 21-set lower verified; finite consequences only; no Theta(C7) bound
- **Proof gaps:**
  - Theta(Q_H)=theta(Q_H) open (theta-tightness); no all-n theta-rate family; no strict multiplicative upper below theta(Q); finite alpha=21 is not a Shannon capacity proof; no complete proof of Theta(C7)

### P9-ENTROPY-GAP-AND-POSITIVE-C-UNPROVED — No proof of H≥(17/16)L_n, H2/norm/collision forms, H≥(2/3)nln7, or ANY positive linear gap H≥L_n+c n; no certified-global counterexample

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** Phase9 obtains NO proof of entropy-gap H(p)≥(17/16)L_n for all n/global minimizers on [u1,.6], nor collision/norm/H2 forms, nor stronger H≥(2/3)nln7, nor ANY H≥L_n+c n with c>0. No certified-global counterexample found. All 28 known window candidates c_i=(H_i−L_i)/n=Δ_i>0; min c=.0980115451 at u1 hyperplane H n3 and H×H n6; next non-global H deformation .11969069, S62 .13967877, S65 .14999845, p* .16279020, n2 S20 .18153518, n4 S20² .18153518; outside n2 crystals min c=.069888612 at s=.95 (s=.70 .070726858), s=1 codes c=0. Any H≥L_n+c n (c>0) would give TRMI(β=c/lnθ)>0 ⇒ conditional Θ<θ via Phase7; thresholds c(β)=βlnθ: 1/16 .074953867; 1/32 .037476934; .05 .059963094; .005 .005996309; .09 .107933569; β0→δ0=.098011545; 1/8 .149907735 (sufficient not necessary: S62 c=.139679<.149908 yet ratio .127298>1/8). All conditional/unproved.
- **Evidence files:**
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
  - runs/phase9/pod_e_entropy/LEDGER.md
  - runs/phase9/pod_e_entropy/BLOCKER.md
  - runs/phase9/pod_e_entropy/POD_REPORT.md
  - runs/phase9/pod_e_entropy/members/c7-e-w4/outputs/c_table.json
  - runs/phase9/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase9/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - Iq≤L_n ⇒ H≥17/16L_n ⇒ TRMI(1/16); H≥L_n+c n ⇒ Δ≥c and Iq/n≤lnθ ⇒ TRMI(c/lnθ)>0; conditional chain valid but hypotheses unproved
  - no uniform c>0 proof; outside crystals fail; u1-face/s>u1 separate
- **Exact checks / receipts:**
  - w4 c_table: 28 window candidates all c>0, min_window_c=.0980115451; any_c_le_zero_window=False; outside s=.95 .069888612
  - w5 PASS 5/5 thresholds c(β) match; my arithmetic c(1/16)=.074953867, β0 lnθ=.098011545
  - w1/w2/w3/w4/w5 READMEs all explicitly no proof/no counterexample; root honest UNPROVED
- **Proof gaps:**
  - No proof of any positive uniform entropy gap or entropy-gap floor; no certified-global violation; no unconditional Θ bound; corridor unchanged.
- **Prior-art note:**
  - Phase7/8 conditional reductions and negative searches
- **Notes:**
  - Any positive c would solve Θ<θ conditionally; still open.

### P9-SECOND-MOMENT-PZ-MECHANISM — Paley–Zygmund q_x≤1−μ²/E2 and two-moment LP pass known points with actual E2; universal second-moment lemma unproved; p1 E2 threshold .054809 is w1 bisection bug

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** a=#{i:X_i~Y_i} under q, μ=E_q[a]=nΛ, E2=E_q[a²]; q_x=Pr_q[a=0]≤1−μ²/E2=Var/(Var+μ²) (Paley–Zygmund). Trivial a²≤n a ⇒ E2≤nμ recovers mean-only q_x≤1−Λ, which fails collision target m^{1/16} at n3 s=.56,.58,.6,S62,S65. With actual E2 PZ/two-moment LP pass q_x≤m^{1/16} at 16/16 tested window rows: H .74525, Hdef .69832, S62 B_PZ .75880/B_LP .75543 (thr .80104), S65 .74845/.74504 (.80109), p* .74713/.71570 (.80051), n2 S20 .77863/.75330 (.86219), p1 .76589/.76589 (.927786), p2 .72860/.69534 (.860787), p1⊗p2 .60121/.55208 (.79863), n4 p2⊗p2 .63750/.59649 (.74338). New sufficient lemma (UNPROVED): E2≤E²/(1−m^{1/16}) (PZ) or LP E2_max ⇒ qx≤m^{1/16} ⇒ H2≥17/16L_n ⇒ H≥17/16L_n ⇒ TRMI(1/16). No universal improved E2 bound beyond trivial nμ; Var/univ bound=1 at H/Hdef. w1 thresholds: S62 E2_max1.32976 vs actual1.05611/trivial1.51413; S65 1.43450 vs1.09819/1.57679; p* .76761 vs.59799/1.16658; n4 p2⊗p2 1.45836 vs.99184/2.39847. **w1 p1 row E2_threshold=.054809 is WRONG:** for n=1 a∈{0,1} ⇒ E2=E=nE=.234113 exactly; correct threshold is trivial nE=.234113 (also E²/(1−target)=.759>actual); PZ qx=.765887≤.927786. Bisection failed because n=1 moment constraints force E2=E (single feasible point). **No p1 exception; actual E2 below threshold at all tested points.**
- **Evidence files:**
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
  - runs/phase9/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase9/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/second_moment_bound.json
  - runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/second_moment_thresholds.json
  - runs/phase9/pod_e_entropy/members/c7-e-w3/outputs/02_pz_moment_test.json
- **Laws checked:**
  - PZ: Pr(a>0)≥E[a]²/E[a²] for nonnegative a; qx=Pr(a=0)≤1−E²/E2; two-moment LP tighter
  - trivial E2≤nμ via a²≤n a recovers 1−Λ; no universal improved Var/D bound proved
  - n=1 a∈{0,1} ⇒ a²=a ⇒ E2=E=nE; correct threshold at p1 is .234113 not .054809
- **Exact checks / receipts:**
  - w3 16/16 PZ≤target17; 11/16 trivial; w1 second_moment_bound matches values
  - my calculation for p1: E=.234113,E2=.234113,target=.927786,PZ=.765887; E²/(1−target)=.759>E2; w1 JSON threshold .054809=E² is wrong
  - w1 thresholds S62 etc match root; PZ strong floor passes13/16 fails p*,S62,S65 as bound but actual qx passes
- **Proof gaps:**
  - Second-moment lemma unproved; no universal E2/Var bound; p1 threshold bug in w1/root must be corrected; no proof/Θ bound.
- **Prior-art note:**
  - Phase1 mean-only bound; phase9 w1/w3 PZ
- **Notes:**
  - New analytic target E2≤E²/(1−m^{1/16}); empirical positive only.

### P9-VERTEX-RANK-AND-SUPPORT-CORRECTION — Vertex/box-rank criterion numeric verified; H≤lnT means support lower bound T≥7^{2n/3} does NOT prove entropy floor; box kernel only lower norm bound

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** P_n=ker R_n∩Δ ⇔ Fourier vanishes on B^n\{0}, B={0,±1,±2}, |B|=5. Vertex criterion: support S size T; E_S rows characters b∈B^n, V_S rows b∈B^n\{0}; p vertex iff rank(E_S)=T ⇔ rank(V_S)=T−1 with unique positive nullvector; T≤5^n. Numeric SVD checks verified known points: p1 T5 rankE5/rankV4; p2 nonlinear nonuniform T21 rankE21/rankV20; p1⊗p1 T25; p1^3 T125; p1⊗p2 T105; H T49 rankE49/rankV48; uniform n1/n2/n3 T7/49/343 rankE5/25/125<T not vertices. phi(x)=1+2cos(2πx/7)+2cos(4πx/7)=[5,1.80194,-1.24698,.445042,.445042,-1.24698,1.80194]; box identity <p,K_B^{⊗n}p>=Σ_{B^n}|p̂|²=1 verified p1,p2,H; K_B PSD max eig5^n gives only LOWER norm bound ||p||²≥5^{-n}. **Support-count route invalid as stated:** always H(p)≤ln T (strict nonuniform); p1 T5 H1.527638<ln5=1.609438; p2 T21 H2.846534<ln21=3.044522; only uniform H n3 has equality H=ln49. Even T=49 + cap p_x≤m=θ^{-3}=.0273843 allows H_min≈3.607123 <(2/3)3ln7=3.891820 (36 atoms at m, remainder one atom,12→0). Weight/entropy control essential.
- **Evidence files:**
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
  - runs/phase9/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase9/pod_e_entropy/members/c7-e-w3/outputs/01_face_vertex_structure.json
  - runs/phase9/pod_e_entropy/members/c7-e-w3/outputs/02_pz_moment_test.json
  - runs/phase9/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase9_report.txt
- **Laws checked:**
  - H≤ln T (maximum entropy uniform); lower bound on T is only upper bound on H, cannot imply H≥logT
  - vertex rank criterion: if rankE<T exists nonzero v supported S with Vv=0,sumv=0 ⇒ p±εv feasible not vertex; converse basis gives unique solution
  - box kernel PSD gives lower norm bound only
- **Exact checks / receipts:**
  - w5 rank numeric: p1 minSV .8678 rankE5; p2 rankE21/rankV20 minSV2.14; H rankE49/rankV48; uniforms rank deficient; w3 box residuals ≤6e-15
  - w3 cap-defect H≈3.607123<3.891820; p1/p2 entropy<lnT exact
  - root PHASE9 includes support-route correction; no proof from support counting
- **Proof gaps:**
  - Vertex enumeration incomplete (w2 missed p2 support21 and H support49); rank checks numeric SVD not formal certificates; no all-n proof of norm/entropy floor; H≤lnT obstruction stands.
- **Prior-art note:**
  - Phase8 vertex characterization; phase9 w3 correction
- **Notes:**
  - Corrects naive support lower-bound route; nonlinear vertices remain.

### P9-CANDIDATE-C-TABLE-AND-SEARCHES — All 28 known window candidates c=Δ>0; H-support face only uniform; w2/w4/w5 negative searches; no violation

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w4 c_table: 28 known window candidates all c_i=(H−L)/n=Δ_i>0; min c=.0980115451 at u1 H n3 and H×H n6; Hdef .119690690; S62 .139678770; S65 .149998454; p* .162790203; n2 S20 .181535178; n4 S20² .181535178; outside n2 crystals min c=.069888612 at s=.95 (s=.70 .070726858), s=1 c=0. H-support face: constraint matrix ker R_3∩Δ restricted to 49-point H has 249 rows, rank49, nullity0 → only uniform p_H on H; no nonuniform-supported-H point. n2 12-start FISTA s=.5552-.6 best m .0908673,.0909178,.0911630,.0917286,.0922654,.0927757,.09325707; c .223674,.222538,.215676,.203101,.197340,.190271,.181535; gap17 .29745→.21480; gap23 .25116→.14092; all margins positive; matches exact .56-.6; no violation. u1 n3 300 random convex mixtures min gap17 .657416,gap23 .588243,norm margin .006621,qx margin .241799,beta .293205; no violation. w2 vertex enumeration n1 7; n2 825 unique vertices supports22–25 minH2.89899 max ratio .78428; n3 470 vertices supports123–125; n4 896 linear cosets support343; 0 violations; **missed known p2(T21) and H(T49), explicitly nonexhaustive**. w5 PASS 5/5; rank checks numeric.
- **Evidence files:**
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
  - runs/phase9/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase9/pod_e_entropy/members/c7-e-w4/outputs/c_table.json
  - runs/phase9/pod_e_entropy/members/c7-e-w4/outputs/targeted_checks.json
  - runs/phase9/pod_e_entropy/members/c7-e-w2/outputs/01_vertex_search.json
  - runs/phase9/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase9_report.txt
- **Laws checked:**
  - c_i=Δ_i=(H−L)/n; any c>0 gives TRMI(c/lnθ)>0; c≥β lnθ sufficient; S62 c<.149908 yet ratio>1/8 because bound Iq/n≤lnθ not tight
  - H-support matrix rank49/nullity0 exact numeric; only uniform pH on that support
  - vertex enumeration lists incomplete; rank criterion known points verified separately
- **Exact checks / receipts:**
  - w4 c_table min_window_c=.0980115451 any_c_le_zero_window False; H-support rank49 nullity0; n2 FISTA values match w4 README
  - w2 vertex search 825/470 misses p2,H; root caveats; w5 PASS 5/5
  - no counterexample; global optimization numeric only; p*,n2 s<1,n4 open
- **Proof gaps:**
  - No entropy-gap proof or certified-global violation; vertex lists nonexhaustive; numeric rank/optimization not formal all-n certificate; no unconditional Θ bound.
- **Prior-art note:**
  - Phase8 searches/margins; phase9 w2/w4/w5
- **Notes:**
  - Negative coverage only; all known window c>0.

### P9-PRIOR-AND-GLOBAL-STATUS — Prior phase7/8 reductions, linear K⊥ theorem, phase6 refutations, conditional Θ bounds and global cert status unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Phase7: any positive uniform TRMI(β) on closed window ⇒ Θ<θ conditional; rigorous conditional Θ bounds β=1/16→3.3141480544, 1/32→3.3161364819, .09→3.3121615592, β0→3.3127793430, .005→3.3174837906, all <θ, conditional only. Phase7 linear K↪allowed hitting{3,4}: dimK≤n/3; uniform K⊥ H≥(2/3)nln7; ratio≥.081726557>1/16; direct sums .093411; only linear u1 subclass. Phase8 entropy-gap reductions H≥17/16L⇒TRMI(1/16); H2↔qx↔norm equivalence; all known window pass; no proof. Phase6 refutations stand (u1 global counterexample ratio .093411<1/8; all-KKT/SOCS s>u1 refuted; pH non-global). Stationary-class all-n theorem stands. Global cert unchanged: K1 n=2 exact rational lower .092765173 gap .000491897; p*, n2 s<1, n4 global open; no unconditional Θ; EOH out of scope.
- **Evidence files:**
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
  - runs/phase9/pod_e_entropy/LEDGER.md
  - runs/phase9/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - conditional bounds only; no unconditional/finite-only Θ claim
  - prior proved fragments unchanged; no new global cert
- **Exact checks / receipts:**
  - w5 phase9 PASS 5/5 constants/thresholds consistent with phase7/8; K1 constants unchanged
  - root explicitly no proof/no counterexample; corridor unchanged
- **Proof gaps:**
  - Weak TRMI/entropy gap remains unproved; conditional only; no strict Θ bound.
- **Prior-art note:**
  - Phase5-8
- **Notes:**
  - No solution; corridor unchanged.

### P9-ROOT-DOCS-AUDIT — Pod E PHASE9_RESULTS/LEDGER/BLOCKER/POD_REPORT honest UNPROVED/no counterexample; minor p1 E2 threshold arithmetic error repeated; otherwise accurate

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root PHASE9_RESULTS/LEDGER/BLOCKER/POD_REPORT correctly: no proof of entropy gap/collision/positive c; no counterexample; all 28 window candidates c>0 min .0980115451; second-moment PZ/LP passes 16/16 with actual E2 unproved universal lemma; support-count route corrected (H≤lnT; cap-defect H3.607<3.8918); vertex criterion numeric; nonlinear p1,p2; p_H non-global; global interior open; conditional only; corridor unchanged. **Error repeated in root:** sec0.2/LEDGER P2/BLOCKER §2 say w1 note has p1 u1 exception E2_actual=.234113 > threshold .054809. That threshold is a w1 bisection bug: for n=1, a∈{0,1}⇒E2=E=nE=.234113; correct E2_max=trivial nE=.234113 (PZ qx=.765887≤.927786). There is NO p1 exception; actual E2 below threshold at all tested points as w1's own note says. Fix w1 second_moment_thresholds.json p1 row + root sentences. Root sec0.2b S62/S65/p*/p2⊗p2 E2_max values match w1 and look sound. Other root numbers checked: w2 enumeration caveat correct; c_table min correct; outside crystal c .069888612 correct; no proof overclaim.
- **Evidence files:**
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
  - runs/phase9/pod_e_entropy/LEDGER.md
  - runs/phase9/pod_e_entropy/BLOCKER.md
  - runs/phase9/pod_e_entropy/POD_REPORT.md
  - runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/second_moment_thresholds.json
- **Laws checked:**
  - root honestly unproved/no counterexample; no unconditional Θ claim
  - p1 threshold claim is arithmetic error only; PZ bound itself valid and passes
- **Exact checks / receipts:**
  - grep root p1 .054809 vs my correct .234113 and E²/(1−target)=.759; w1 JSON row E2_threshold .054809 contradict its note
  - root other thresholds/numbers match w1/w4/w5/my arithmetic
- **Proof gaps:**
  - Root p1 E2 threshold exception claim wrong (w1 script bug); correct docs; no residual proof overclaim beyond that.
- **Prior-art note:**
  - Pod E phase9 root/worker docs
- **Notes:**
  - No complete proof; no certified counterexample; no unconditional Θ.

### P9-L1 — Write a=#{x:m_x=2}; known90 orbits have a=0:84,a=1:3,a=2:1,a=3:2; none a>=4; Aut(Q) order294, Stab0 order6.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT  |  **Auditor:** c7-v-w3
- **Claim:** Write a=#{x:m_x=2}; known90 orbits have a=0:84,a=1:3,a=2:1,a=3:2; none a>=4; Aut(Q) order294, Stab0 order6.

### P9-L2 — Fixing doubled support W up to Stab0, a=1 (1 W rep), a=2 (10 W reps), a=3 (198 W reps) binary u MILPs all kInfeasible; hence no unknown size-22 orbit with a=1,2,3.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT (INDEPENDENTLY REPRODUCED)  |  **Auditor:** c7-v-w3
- **Claim:** Fixing doubled support W up to Stab0, a=1 (1 W rep), a=2 (10 W reps), a=3 (198 W reps) binary u MILPs all kInfeasible; hence no unknown size-22 orbit with a=1,2,3.

### P9-L3 — Maximize a=sum w over binary u,w with w<=u, m=u+w, sum m=22, clique sums<=4: HiGHS kOptimal max a=3; hence a>=4 infeasible.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT (INDEPENDENTLY REPRODUCED)  |  **Auditor:** c7-v-w3
- **Claim:** Maximize a=sum w over binary u,w with w<=u, m=u+w, sum m=22, clique sums<=4: HiGHS kOptimal max a=3; hence a>=4 infeasible.

### P9-L4 — a=0 binary remaining search; later w1 completed kInfeasible, proving no binary support outside known84 orbits; independently reproduced.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT ALPHA(Q^2)=21 (INDEPENDENTLY REPRODUCED)  |  **Auditor:** c7-v-w3
- **Claim:** a=0 binary remaining search; later w1 completed kInfeasible, proving no binary support outside known84 orbits; independently reproduced.

### P9-L5 — No theta-tightness/fractional Haemers improvement; exact U1/U2 H3 route dead for every constant; H3 constant open.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED / OPEN  |  **Auditor:** c7-v-w3
- **Claim:** No theta-tightness/fractional Haemers improvement; exact U1/U2 H3 route dead for every constant; H3 constant open.

### P9-L6 — EXACT alpha(Q_H^2)=21 (equivalently alpha(G')=20), computer-assisted; complete finite proof.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT ALPHA(Q^2)=21  |  **Auditor:** c7-v-w3
- **Claim:** EXACT alpha(Q_H^2)=21 (equivalently alpha(G')=20), computer-assisted; complete finite proof.

### P9-S1 — No proof and no certified counterexample to ||p||²<=7^{-2n/3} or H>=(2/3)nln7 on P_n at u1; n1 analytic bound; n2/n3/n4 samples pass; hyperplane n3 equality; linear/SOS relaxations insufficient.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / CORRECT NEGATIVE (SAMPLES ONLY)  |  **Auditor:** c7-v-w3
- **Claim:** No proof and no certified counterexample to ||p||²<=7^{-2n/3} or H>=(2/3)nln7 on P_n at u1; n1 analytic bound; n2/n3/n4 samples pass; hyperplane n3 equality; linear/SOS relaxations insufficient.

### P9-S2 — General weak TRMI(β) on window/closure remains open; phase7 uniform-code u1 subcase valid; no new proof/refutation/Theta bound.

- **Pod/source:** ?  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN / CONDITIONAL (SUBCASE ONLY)  |  **Auditor:** c7-v-w3
- **Claim:** General weak TRMI(β) on window/closure remains open; phase7 uniform-code u1 subcase valid; no new proof/refutation/Theta bound.

### S9-01 — n=1 collision bound PROVED analytically (w4, independently verified): P_1={p>=0,sum1,hat p(1)=hat p(2)=0}, only nonzero Fourier modes ±3, so p_x=(1/7)(1+2 rho cos(2pi*3x/7 - phi)), rho=|hat p(3)|. Among the 7 equally spaced angles one is within pi/7 of pi, so cos<=-cos(pi/7); positivity 0<=1+2 rho cos(pi/7) => rho<=1/(2cos(pi/7))=u1. Hence ||p||^2=(1+2 rho^2)/7 <= (1+2u1^2)/7=0.2308510081056869 < 7^{-2/3}=0.27327588325319846, strict margin .04242487514751156; attained by p1 vertex rho=u1,phi=0 with support5, weights [0.3014166,0.2417174,0.1075743,0.1075743,0.2417174,0,0], H=1.5276377847952867 > H floor1.297273432703542. Strictly below collision target n1, so no n1 counterexample.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PROVED EXACT N=1 COLLISION BOUND; STRICT GAP TO TARGET; N1 NO COUNTEREXAMPLE; DOES NOT EXTEND TO N>=2  |  **Auditor:** c7-v-w4
- **Claim:** n=1 collision bound PROVED analytically (w4, independently verified): P_1={p>=0,sum1,hat p(1)=hat p(2)=0}, only nonzero Fourier modes ±3, so p_x=(1/7)(1+2 rho cos(2pi*3x/7 - phi)), rho=|hat p(3)|. Among the 7 equally spaced angles one is within pi/7 of pi, so cos<=-cos(pi/7); positivity 0<=1+2 rho cos(pi/7) => rho<=1/(2cos(pi/7))=u1. Hence ||p||^2=(1+2 rho^2)/7 <= (1+2u1^2)/7=0.2308510081056869 < 7^{-2/3}=0.27327588325319846, strict margin .04242487514751156; attained by p1 vertex rho=u1,phi=0 with support5, weights [0.3014166,0.2417174,0.1075743,0.1075743,0.2417174,0,0], H=1.5276377847952867 > H floor1.297273432703542. Strictly below collision target n1, so no n1 counterexample.
- **Evidence files:**
  - runs/phase9/pod_s_spectral/w4_sos_polynomial/outputs/01_sos_attempts.json
  - runs/phase9/pod_s_spectral/PHASE9_RESULTS.md §6
  - runs/phase9/pod_v_verify/c7-v-w4/outputs/audit_n1_collision.out
- **Laws checked:**
  - Fourier normalization: only modes 0,±3 survive; real p => p_x=(1/7)(1+2rho cos(2pi3x/7-phi))
  - 7 equally spaced angles: min distance to pi <= pi/7; positivity at closest angle gives rho<=u1
  - ||p||^2=(1+2rho^2)/7; target7^{-2/3}; H extrema
- **Exact checks / receipts:**
  - audit_n1_collision.out: reconstructed p1, FT at k1,k2 ~2e-16, sum1, min -3e-17 (finite rounding), collision .2308510081056871 vs formula .2308510081056869 matches to 1e-15; scan 3600 phi with bisection rho gives max collision .23085100810568696; target-extremal .04242487514751156>0; H_extremal1.5276377847952867 >floor1.297273432703542. Analytic proof valid; n1 completely solved (max norm2/min H at p1).
- **Proof gaps:**
  - n>=2 collision bound remains open; n1 analytic uses only one free Fourier mode.
- **Prior-art note:**
  - Phase8 n1 samples; phase9 w4 analytic proof.

### S9-02 — Exact obstruction to naive degree-2 PSD-multiplier/SOS certificate: on affine face A p=b for equality constraints (Fourier box constraints incl zero freq/sum), ansatz C0-||p||^2=p^T(-I+A^T H A)p+const with M=-I+A^T H A PSD is impossible. ker(A) dimension 7^n-5^n=2,24,218 for n=1,2,3; for nonzero v in ker(A), v^T M v = -||v||^2<0, so M cannot be PSD regardless of H. Equivalent zero-mode form p=1/7^n+z, z in V, z_x>=-7^{-n}, target max ||z||^2<=7^{-2n/3}-7^{-n}; convex quadratic max over polytope (copositive QP). SCS infeasible n=1,2; CLARABEL inaccurate; structural obstruction independent of solver tolerance. Proof must use p>=0 genuinely (copositive multipliers), higher-degree SOS, or entropy/nonlinear structure; equality constraints plus PSD quadratic multiplier alone cannot prove collision bound for n>=1 including n=1 (though n=1 has separate analytic proof).

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT STRUCTURAL OBSTRUCTION TO NAIVE PSD-MULTIPLIER/SOS DEGREE-2 PROOF; NOT A PROOF OR COUNTEREXAMPLE TO COLLISION BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Exact obstruction to naive degree-2 PSD-multiplier/SOS certificate: on affine face A p=b for equality constraints (Fourier box constraints incl zero freq/sum), ansatz C0-||p||^2=p^T(-I+A^T H A)p+const with M=-I+A^T H A PSD is impossible. ker(A) dimension 7^n-5^n=2,24,218 for n=1,2,3; for nonzero v in ker(A), v^T M v = -||v||^2<0, so M cannot be PSD regardless of H. Equivalent zero-mode form p=1/7^n+z, z in V, z_x>=-7^{-n}, target max ||z||^2<=7^{-2n/3}-7^{-n}; convex quadratic max over polytope (copositive QP). SCS infeasible n=1,2; CLARABEL inaccurate; structural obstruction independent of solver tolerance. Proof must use p>=0 genuinely (copositive multipliers), higher-degree SOS, or entropy/nonlinear structure; equality constraints plus PSD quadratic multiplier alone cannot prove collision bound for n>=1 including n=1 (though n=1 has separate analytic proof).
- **Evidence files:**
  - runs/phase9/pod_s_spectral/w4_sos_polynomial/outputs/01_sos_attempts.json
  - runs/phase9/pod_s_spectral/w4_sos_polynomial/README.md
  - runs/phase9/pod_v_verify/c7-v-w4/outputs/audit_face_dims.out
- **Laws checked:**
  - M=-I+A^T H A; for v in ker A, Mv=-v, so v^TMv=-||v||^2<0 => not PSD
  - ker(A_with sum/Fourier box) dim=N-rank=7^n-5^n; affine face dim7^n-5^n-1? zero-mode dim 2,24,218; affine dim 7^n-5^n=2,24,218 for P_n with sum=1? phase dims: affine dim 7^n-5^n =2,24,218; V zero-mode dim same; p=u+z with z in V has dim 7^n-5^n; yes
- **Exact checks / receipts:**
  - Structural proof exact; audit_face_dims.out n2 rank24 nonzero constraints kernel25 incl constant => zero-mode V dim25-1=24; n3 ker219-1=218; n1 nonzero rank4 ker3-1=2. Matches 7^n-5^n. w4 SCS infeasibility consistent. No overclaim: explicitly only rules out naive degree2 PSD multiplier, not collision bound itself.
- **Proof gaps:**
  - Copositive/higher-degree SOS/entropy proof still missing for n>=2; obstruction only degree-2 PSD multipliers on equality constraints.
- **Prior-art note:**
  - Phase8 linear relaxations; phase9 w4 SOS obstruction.

### S9-03 — General u1-face collision/entropy floors remain OPEN: no proof and no certified counterexample for ||p||^2<=7^{-2n/3} (equiv H2>=(2/3)nln7) or H>=(2/3)nln7 for all p in P_n, n>=2. Exact n=3 hyperplane p_H is global u1 minimizer and attains equality ||p_H||^2=1/49=7^{-2}, H=ln49=2ln7, vertex rank49; coset mixtures collision sum lambda_i^2/49<=1/49, H>=ln49; products n4 pass; random LP vertices n2 pass max collision .063173<.0746797, minH2.846534>2.594547; n3 random max collision .01415-.01562<1/49, minH4.34-4.48>ln49; n4 structured products pass (target7^{-8/3}=.00557706). Linear relaxations max theta^{-n}>target; nonlinear vertices exist n2 support21. No finite-only Theta claim; corridor unchanged.

- **Pod/source:** S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: NO PROOF NO CERTIFIED COUNTEREXAMPLE FOR N>=2; EXACT EQUALITY AT N3 HYPERPLANE; N1 SOLVED; NO OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** General u1-face collision/entropy floors remain OPEN: no proof and no certified counterexample for ||p||^2<=7^{-2n/3} (equiv H2>=(2/3)nln7) or H>=(2/3)nln7 for all p in P_n, n>=2. Exact n=3 hyperplane p_H is global u1 minimizer and attains equality ||p_H||^2=1/49=7^{-2}, H=ln49=2ln7, vertex rank49; coset mixtures collision sum lambda_i^2/49<=1/49, H>=ln49; products n4 pass; random LP vertices n2 pass max collision .063173<.0746797, minH2.846534>2.594547; n3 random max collision .01415-.01562<1/49, minH4.34-4.48>ln49; n4 structured products pass (target7^{-8/3}=.00557706). Linear relaxations max theta^{-n}>target; nonlinear vertices exist n2 support21. No finite-only Theta claim; corridor unchanged.
- **Evidence files:**
  - runs/phase9/pod_s_spectral/PHASE9_RESULTS.md
  - runs/phase9/pod_s_spectral/w2_counterexample_search/README.md
  - runs/phase9/pod_s_spectral/w3_n2_global/README.md
  - runs/phase9/pod_s_spectral/w5_phase9_audit/README.md
- **Laws checked:**
  - collision bound implies H>=H2>=(2/3)nln7; hyperplane equality n3
  - u1 face P_n Fourier zeros B^n\{0}; vertex criterion; samples only
  - linear atom/autocorrelation relaxations give theta^{-n}>7^{-2n/3} (ratio ~.9067^n)
- **Exact checks / receipts:**
  - Read Pod S root/w1-w5 outputs; w5 audit PASS discrepancies []; hyperplane exact equality verified phase6; n1 analytic verified audit_n1; n2 samples from phase8/9 consistent; n3 lead candidate H4.452426, collision .014151, residuals 1e-14 in face; no counterexample. All statements labelled open/sample where appropriate. Root quotes one minor w2 minH2.9022 not present in saved outputs (saved best entropy H2.904345, best-collision H2.920041, p2 minH2.903958); immaterial all >target; w5 audit none.
- **Proof gaps:**
  - General P_n collision/H2/H floors open n>=2; no global max norm2/minH certificate n2; n>=4 full face open; nonlinear/copositive proof missing.
- **Prior-art note:**
  - Phase8 entropy floor; phase9 Pod S attempts.

### S9-04 — n=2 global certification attempts all insufficient: exact target ||p||^2<=7^{-4/3}=.07467970836781576 / H floor2.594546865407084; sampled 1500 distinct LP vertices minH2.8465342631, max||p||^2=.06317315631, supports21-25 (best-H support21 nonuniform). Level-1 moment SDP SCS optimal .09085203283897389; positive-definite autocorrelation LP HiGHS optimal .09085197228222652; pair-mass majorization M1=.09085197228,M2=.18170394456, top1/top2 bound .0907952843103241; all ~.0908 > target .07468, so none certifies. Qhull halfspace intersection dim24/49 facets started but did not complete; no vertex list; no certified global max norm2/min H n2; sampled best vertex not exact-cyclotomic reconstructed; no counterexample found.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE RELAXATION/SEARCH: N2 GLOBAL COLLISION/H FLOOR UNPROVED, NO COUNTEREXAMPLE; RELAXATIONS TOO WEAK (~.0908>.07468); EXACT GLOBAL STATUS OPEN  |  **Auditor:** c7-v-w4
- **Claim:** n=2 global certification attempts all insufficient: exact target ||p||^2<=7^{-4/3}=.07467970836781576 / H floor2.594546865407084; sampled 1500 distinct LP vertices minH2.8465342631, max||p||^2=.06317315631, supports21-25 (best-H support21 nonuniform). Level-1 moment SDP SCS optimal .09085203283897389; positive-definite autocorrelation LP HiGHS optimal .09085197228222652; pair-mass majorization M1=.09085197228,M2=.18170394456, top1/top2 bound .0907952843103241; all ~.0908 > target .07468, so none certifies. Qhull halfspace intersection dim24/49 facets started but did not complete; no vertex list; no certified global max norm2/min H n2; sampled best vertex not exact-cyclotomic reconstructed; no counterexample found.
- **Evidence files:**
  - runs/phase9/pod_s_spectral/w3_n2_global/outputs/01_n2_global.json
  - runs/phase9/pod_s_spectral/w3_n2_global/README.md
- **Laws checked:**
  - moment SDP Y>=0, diagY<=y, AY A^T=bb^T; objective trY gives upper bound only if SDP feasible bound correct; values >target insufficient
  - autocorrelation r=p*p~ >=0 in P2, hat r=|hat p|^2>=0 maximizes r0 at ~.090852 > target
  - sampled LP vertices only; not global
- **Exact checks / receipts:**
  - Read w3 output/README; w5 audit independently checked n2 candidates in face and relaxation values match phase8 w4; no proof/counterexample. Qhull incomplete/no overclaim. Numeric solver values labelled; not exact global certificate.
- **Proof gaps:**
  - No rigorous n2 global max norm2/minH; higher-order SOS/branch-bound/support enumeration absent; Qhull incomplete.
- **Prior-art note:**
  - Phase8 n2 LPs; phase9 w3 moment SDP/autocorr.

### S9-05 — Nonlinear counterexample searches finite negative: w2 random sparse supports n2 sizes15..25 (300 trials each) and n3 sizes21..125 (80 each) found no feasible nonnegative face point (feasible_nonneg=0; best residual n2 size25 1.2e-15 but nonneg0; n3 size125 residual5e-15), not exhaustive; structured products collide below target and H above floor (p1^tensor4 collision.002840<.005577,H6.1106>5.1891; p2_cxp2_c .003762<.005577,H5.8401>5.1891); n3 collision ascent 13 starts endpoints collision .01432-.01562,H4.3485-4.4138 all below p_H collision1/49 and above H floor; best p_H equality; lead n3 60 sparse-objective LP vertices minH4.452426,maxcollision.014151, in face residuals1e-14; w5 independent 250 random n2 LP vertices max collision .0613628<.0746797,minH2.912135>2.59455; 100 coset mixtures max collision .011823<=1/49,minH4.80495>=ln49. No violation; samples finite.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE LAB / NEGATIVE SEARCH: NO NONLINEAR COUNTEREXAMPLE N2-4 SAMPLED; SPARSE INFEASIBILITY ONLY RANDOM FINITE; P_H N3 EQUALITY BEST OBSERVED  |  **Auditor:** c7-v-w4
- **Claim:** Nonlinear counterexample searches finite negative: w2 random sparse supports n2 sizes15..25 (300 trials each) and n3 sizes21..125 (80 each) found no feasible nonnegative face point (feasible_nonneg=0; best residual n2 size25 1.2e-15 but nonneg0; n3 size125 residual5e-15), not exhaustive; structured products collide below target and H above floor (p1^tensor4 collision.002840<.005577,H6.1106>5.1891; p2_cxp2_c .003762<.005577,H5.8401>5.1891); n3 collision ascent 13 starts endpoints collision .01432-.01562,H4.3485-4.4138 all below p_H collision1/49 and above H floor; best p_H equality; lead n3 60 sparse-objective LP vertices minH4.452426,maxcollision.014151, in face residuals1e-14; w5 independent 250 random n2 LP vertices max collision .0613628<.0746797,minH2.912135>2.59455; 100 coset mixtures max collision .011823<=1/49,minH4.80495>=ln49. No violation; samples finite.
- **Evidence files:**
  - runs/phase9/pod_s_spectral/w2_counterexample_search/outputs/01_sparse_support_search.json
  - runs/phase9/pod_s_spectral/w2_counterexample_search/outputs/02_structured.json
  - runs/phase9/pod_s_spectral/w2_counterexample_search/outputs/03_collision_ascent_n3.json
  - runs/phase9/pod_s_spectral/w5_phase9_audit/outputs/verify_phase9_audit.json
- **Laws checked:**
  - sparse support linear solve/least squares; infeasible trials only finite
  - vertex rank criteria; collision/H computed from p
  - coset mixture collision formula sum lambda^2/49; products
- **Exact checks / receipts:**
  - Read w2 outputs/README and w5 audit; w5 PASS discrepancies []; sparse feasible_nonneg0 at all sizes incl25 (root wording 'generic feasible' refers nullspace residual0 not nonneg; w2 README correctly says no feasible random support). All candidates pass; no counterexample.
- **Proof gaps:**
  - Random sparse search not exhaustive; supports<49 n3 no proof none; n4 full face not sampled; global floor open.
- **Prior-art note:**
  - Phase8 sampling; phase9 w2 counterexample search.

### S9-06 — Logical distinction verified: collision/Renyi-2 target ||p||^2<=7^{-2n/3} implies H>=H2>=(2/3)nln7, but is stronger than needed for TRMI(1/16): at n3 floor H=(2/3)*3ln7=3.89182030 while (17/16)*3ln(theta)=(17/16)*3*1.1992618876=3.82264727. Thus a point with H in (3.822647,3.891820) would refute the stronger entropy/collision conjecture yet still satisfy H>=(17/16)L_n and the conditional TRMI(1/16) entropy route; only H<3.822647 would threaten TRMI(1/16) via this route. No such point found; no counterexample either way. Collision violation alone does not refute H floor (since H>=H2; larger collision can still have H above floor).

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LOGICAL DISTINCTION/CONSTANT CHECK; COLLISION CONJECTURE STRONGER THAN NEEDED; NO COUNTEREXAMPLE FOUND  |  **Auditor:** c7-v-w4
- **Claim:** Logical distinction verified: collision/Renyi-2 target ||p||^2<=7^{-2n/3} implies H>=H2>=(2/3)nln7, but is stronger than needed for TRMI(1/16): at n3 floor H=(2/3)*3ln7=3.89182030 while (17/16)*3ln(theta)=(17/16)*3*1.1992618876=3.82264727. Thus a point with H in (3.822647,3.891820) would refute the stronger entropy/collision conjecture yet still satisfy H>=(17/16)L_n and the conditional TRMI(1/16) entropy route; only H<3.822647 would threaten TRMI(1/16) via this route. No such point found; no counterexample either way. Collision violation alone does not refute H floor (since H>=H2; larger collision can still have H above floor).
- **Evidence files:**
  - runs/phase9/pod_s_spectral/PHASE9_RESULTS.md §3
  - runs/phase9/pod_s_spectral/w2_counterexample_search/README.md
- **Laws checked:**
  - H>=H2=-ln sum p^2; collision bound is sufficient not necessary for H floor/TRMI
  - 17/16*3 ln theta=3.822647267 vs 2 ln7=3.891820298
- **Exact checks / receipts:**
  - Arithmetic checked: ln theta1.1992618876*3=3.5977856627; *17/16=3.822647267; Hfloor n3=3.891820298; strict gap .06917303. Valid logic; no proof/counterexample claimed. Important for interpreting any future collision candidate.
- **Proof gaps:**
  - General collision/H floors open; TRMI entropy-gap proof open.
- **Prior-art note:**
  - Phase8 target distinction; phase9 root §3.

### S9-07 — Exact inherited u1 face structure and corrected n4 constants: P_n={p>=0,sum1,hat p(f)=0 for f in B^n\{0}}, B={0,±1,±2}; constraint rank5^n-1, kernel dim7^n-5^n+1, affine dim7^n-5^n; vertices iff support S<=5^n with restricted box characters rank|S| and positive unique solution; entropy concave => min at vertex. n=4 collision target corrected 7^{-8/3}=.00557705884 (not .00491); H floor (2/3)*4ln7=5.1890937308. n=3 hyperplane p_H support49 rank49 vertex equality collision1/49,H=ln49; p_x<=theta^{-n} => H>=nln theta weaker. Verified face dims n2/n3; no counterexample; no finite-only Theta.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT/PRIOR STRUCTURE + CORRECTED N4 TARGETS; GENERAL FLOOR OPEN; NO FINITE-ONLY THETA  |  **Auditor:** c7-v-w4
- **Claim:** Exact inherited u1 face structure and corrected n4 constants: P_n={p>=0,sum1,hat p(f)=0 for f in B^n\{0}}, B={0,±1,±2}; constraint rank5^n-1, kernel dim7^n-5^n+1, affine dim7^n-5^n; vertices iff support S<=5^n with restricted box characters rank|S| and positive unique solution; entropy concave => min at vertex. n=4 collision target corrected 7^{-8/3}=.00557705884 (not .00491); H floor (2/3)*4ln7=5.1890937308. n=3 hyperplane p_H support49 rank49 vertex equality collision1/49,H=ln49; p_x<=theta^{-n} => H>=nln theta weaker. Verified face dims n2/n3; no counterexample; no finite-only Theta.
- **Evidence files:**
  - runs/phase9/pod_s_spectral/PHASE9_RESULTS.md §1
  - runs/phase9/pod_s_spectral/w5_phase9_audit/outputs/verify_phase9_audit.json
  - runs/phase9/pod_v_verify/c7-v-w4/outputs/audit_face_dims.out
- **Laws checked:**
  - Fourier face P_n; rank constraints; vertex support criterion
  - n4 7^{-8/3}=.00557705884; Hfloor4=(2/3)4ln7=5.1890937308
- **Exact checks / receipts:**
  - audit_face_dims.out n2 rank24/ker25/affine24; n3 rank124/ker219/affine218; w5 face checks n3 rank49 vertex, hyperplane exact equality; n4 arithmetic .00557705884 vs7^{-8/3}; no overclaim.
- **Proof gaps:**
  - General P_n floor open; n4 full face unenumerated; s>u1 separate.
- **Prior-art note:**
  - Phase8 face structure; phase9 re-verification/correction.

### S9-08 — s>u1 not attempted in phase9 beyond conditional reduction; Pod S root explicitly says 's>u1 not attempted'. Phase8 status carries: u1 face floor does not automatically extend to s>u1 global minimizers; known window candidates pass H>=(17/16)L_n and H2 forms; outside-window n2 crystals s=.7-.95 fail; p_H KKT/SOSC non-global for s>u1; no certified-global counterexample; global minimizer entropy floor/TRMI open. No new proof or counterexample; no closure/H3 change: H3 universal C open no upper C; phase6 rigorous lower C>=1.444393409 Paley13, C>=1.304518791 Q cert; H3 F2(Q)<theta dead; no phase9 H3 claim.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PRIOR/OPEN: S>U1 ENTROPY/TRMI UNPROVED, NO CERTIFIED COUNTEREXAMPLE; H3/S CLOSURE UNCHANGED; NO PHASE9 ADVANCE  |  **Auditor:** c7-v-w4
- **Claim:** s>u1 not attempted in phase9 beyond conditional reduction; Pod S root explicitly says 's>u1 not attempted'. Phase8 status carries: u1 face floor does not automatically extend to s>u1 global minimizers; known window candidates pass H>=(17/16)L_n and H2 forms; outside-window n2 crystals s=.7-.95 fail; p_H KKT/SOSC non-global for s>u1; no certified-global counterexample; global minimizer entropy floor/TRMI open. No new proof or counterexample; no closure/H3 change: H3 universal C open no upper C; phase6 rigorous lower C>=1.444393409 Paley13, C>=1.304518791 Q cert; H3 F2(Q)<theta dead; no phase9 H3 claim.
- **Evidence files:**
  - runs/phase9/pod_s_spectral/PHASE9_RESULTS.md §3,§4
  - runs/phase9/pod_s_spectral/BLOCKER.md
- **Laws checked:**
  - u1 face floor u1-specific; s>u1 separate entropy gap H>=(17/16)L_n; no phase9 proof
  - H3 unchanged; phase6 certs stand
- **Exact checks / receipts:**
  - Read root/blocker; s>u1 absent from phase9 worker outputs; phase8 evidence/corrections still valid; no H3 phase9 outputs. No overclaim; explicitly open.
- **Proof gaps:**
  - s>u1 global minimizers; H3 universal C; closure; no unconditional Theta.
- **Prior-art note:**
  - Phase8 s>u1; phase6 H3.

### S9-09 — Pod S phase9 root/docs completeness and overclaim audit: PHASE9_RESULTS.md, BLOCKER, LEDGER, ROSTER, POD_REPORT, README present by 16:05:51 EST (no PHASE9_RESULTS.json; md suffices); w1-w5 workers with READMEs/outputs; w5 audit pass True discrepancies []. Root honestly says no proof/no certified counterexample, collision/entropy floor open, stronger relaxations insufficient, s>u1 not attempted, no finite-only Theta. Minor wording/numeric notes: root §2 quotes w2 300 random minH2.9022 not in saved outputs (saved w2 best entropy H2.904345, best-collision H2.920041, p2 minH2.903958; all >target), minor; 'sparse supports15-24 infeasible' is finite random trials, not exhaustive, and w2 README correctly qualifies; n4 target correction explicit. No overclaim affecting conclusions.

- **Pod/source:** S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: COMPLETE HONEST ROOT/W1-W5, W5 PASS; ONLY IMMATERIAL NUMERIC/WORDING NOTES; NO OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase9 root/docs completeness and overclaim audit: PHASE9_RESULTS.md, BLOCKER, LEDGER, ROSTER, POD_REPORT, README present by 16:05:51 EST (no PHASE9_RESULTS.json; md suffices); w1-w5 workers with READMEs/outputs; w5 audit pass True discrepancies []. Root honestly says no proof/no certified counterexample, collision/entropy floor open, stronger relaxations insufficient, s>u1 not attempted, no finite-only Theta. Minor wording/numeric notes: root §2 quotes w2 300 random minH2.9022 not in saved outputs (saved w2 best entropy H2.904345, best-collision H2.920041, p2 minH2.903958; all >target), minor; 'sparse supports15-24 infeasible' is finite random trials, not exhaustive, and w2 README correctly qualifies; n4 target correction explicit. No overclaim affecting conclusions.
- **Evidence files:**
  - runs/phase9/pod_s_spectral/PHASE9_RESULTS.md
  - runs/phase9/pod_s_spectral/w5_phase9_audit/outputs/verify_phase9_audit.json
  - runs/phase9/pod_s_spectral/LEDGER.md
- **Laws checked:**
  - compare root claims with w1-w5 outputs and w5 PASS; check exact vs sampled; check open/closed labels
- **Exact checks / receipts:**
  - Read root/workers/w5; w5 PASS discrepancies []; independent receipts audit_n1_collision.out/audit_face_dims.out confirm n1 proof and face dims; root minor numeric/wording notes non-material. All open claims labelled; no finite-only Theta.
- **Proof gaps:**
  - General collision/H floors open n>=2; n2 global unverified; s>u1 unattempted; H3 open; no Theta bound.
- **Prior-art note:**
  - Phase9 Pod S root.

### S9-10 — Pod E phase9 root corroboration (context): no proof of entropy-gap H>=(17/16)L_n, collision ||p||^2<=m_n^{17/16}, H>=(2/3)nln7 or any positive linear gap; no certified-global counterexample; all known window candidates pass; outside crystals fail; new Paley-Zygmund second-moment sufficient mechanism unproved; no unconditional Theta. Consistent with Pod S no proof/no counterexample.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** PRIOR/CORROBORATION: NO PROOF/NO CERTIFIED COUNTEREXAMPLE; CONDITIONAL MECHANISMS ONLY; NO UNCONDITIONAL THETA  |  **Auditor:** c7-v-w4
- **Claim:** Pod E phase9 root corroboration (context): no proof of entropy-gap H>=(17/16)L_n, collision ||p||^2<=m_n^{17/16}, H>=(2/3)nln7 or any positive linear gap; no certified-global counterexample; all known window candidates pass; outside crystals fail; new Paley-Zygmund second-moment sufficient mechanism unproved; no unconditional Theta. Consistent with Pod S no proof/no counterexample.
- **Evidence files:**
  - runs/phase9/pod_e_entropy/PHASE9_RESULTS.md
- **Laws checked:**
  - Pod E mechanisms conditional/unproved; no contradiction with Pod S
- **Exact checks / receipts:**
  - Read Pod E PHASE9_RESULTS headline; consistent statuses. Not independently rerun; corroboration only.
- **Proof gaps:**
  - Same as S9-03/S9-08.
- **Prior-art note:**
  - Phase9 Pod E root.

### ALL9-01 — FINAL ANSWER phase9: NO complete proof exists in audited Pod S/phase9 material; no counterexample to u1-face collision/entropy floor found. EXACT new result: n=1 collision bound proved analytically ||p||^2<=(1+2u1^2)/7=.2308510081<7^{-2/3}=.2732758833, attained p1, H1.527638>floor1.297273; no n1 counterexample. Exact structural obstruction: naive degree2 PSD-multiplier/SOS on equality constraints impossible since ker A dim 2,24,218 gives v^T(-I+A^THA)v=-||v||^2<0; proof needs copositivity/nonlinearity/higher degree. General P_n (n>=2) collision ||p||^2<=7^{-2n/3} and H>=(2/3)nln7 remain OPEN, no certified counterexample: n2 sampled max collision .063173<.0746797, minH2.846534>2.594547; n3 random max collision .01415<1/49, minH4.34-4.48>ln49, hyperplane p_H exact equality1/49,H=ln49 vertex; n4 structured pass target7^{-8/3}=.00557706; coset mixtures/products pass; n2 level1 moment SDP .0908520/autocorr LP .09085197/pair .0907953 all >target insufficient; Qhull incomplete; sparse random supports no feasible finite tests. Collision bound stronger than needed: n3 collision target H2=ln49=3.89182 vs TRMI(1/16) sufficient H>=17/16*3lnθ=3.822647; point H in gap would refute stronger conjecture but still pass entropy route; none found. n1 analytic does not extend n>=2. s>u1 not attempted; H3/closure unchanged: universal C open no upper, rigorous lower C>=1.444393409 Paley13, C>=1.304518791 Q cert; H3 F2(Q)<theta dead. Root PHASE9_RESULTS present and honest; w5 audit PASS discrepancies []; minor root numeric/wording notes non-material. Corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954. No unconditional Theta bound; no finite-only Theta claim.

- **Pod/source:** ALL  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF FOR N>=2; VALID N1 ANALYTIC BOUND AND PSD OBSTRUCTION; NO COUNTEREXAMPLE; NO UNCONDITIONAL THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase9: NO complete proof exists in audited Pod S/phase9 material; no counterexample to u1-face collision/entropy floor found. EXACT new result: n=1 collision bound proved analytically ||p||^2<=(1+2u1^2)/7=.2308510081<7^{-2/3}=.2732758833, attained p1, H1.527638>floor1.297273; no n1 counterexample. Exact structural obstruction: naive degree2 PSD-multiplier/SOS on equality constraints impossible since ker A dim 2,24,218 gives v^T(-I+A^THA)v=-||v||^2<0; proof needs copositivity/nonlinearity/higher degree. General P_n (n>=2) collision ||p||^2<=7^{-2n/3} and H>=(2/3)nln7 remain OPEN, no certified counterexample: n2 sampled max collision .063173<.0746797, minH2.846534>2.594547; n3 random max collision .01415<1/49, minH4.34-4.48>ln49, hyperplane p_H exact equality1/49,H=ln49 vertex; n4 structured pass target7^{-8/3}=.00557706; coset mixtures/products pass; n2 level1 moment SDP .0908520/autocorr LP .09085197/pair .0907953 all >target insufficient; Qhull incomplete; sparse random supports no feasible finite tests. Collision bound stronger than needed: n3 collision target H2=ln49=3.89182 vs TRMI(1/16) sufficient H>=17/16*3lnθ=3.822647; point H in gap would refute stronger conjecture but still pass entropy route; none found. n1 analytic does not extend n>=2. s>u1 not attempted; H3/closure unchanged: universal C open no upper, rigorous lower C>=1.444393409 Paley13, C>=1.304518791 Q cert; H3 F2(Q)<theta dead. Root PHASE9_RESULTS present and honest; w5 audit PASS discrepancies []; minor root numeric/wording notes non-material. Corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954. No unconditional Theta bound; no finite-only Theta claim.
- **Evidence files:**
  - runs/phase9/pod_v_verify/c7-v-w4/submission.md
  - runs/phase9/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - n1 proof via Fourier/positivity; PSD obstruction exact; general n>=2 open
  - n2 relaxations above target; samples only; hyperplane equality n3
  - s>u1/H3 unchanged; no unconditional Theta
- **Exact checks / receipts:**
  - Independent outputs audit_n1_collision.out (p1 formula/collision .2308510081, target gap .0424248751, H1.527638>1.297273) and audit_face_dims.out (n2 rank24/kernel25/affine24; n3 rank124/kernel219/affine218); read Pod S root/w1-w5/w5 PASS; phase6/7/8 receipts stand. No proof n>=2; no counterexample; no Theta bound.
- **Proof gaps:**
  - Collision/H2/H floor for general P_n n>=2; n2 global certification; nonlinear/copositive/higher-order proof; s>u1; H3 universal C; closure; no unconditional Theta.
- **Prior-art note:**
  - Phase8 entropy floor; phase9 Pod S n1 proof/obstruction/searches.

### P9-U1-FACE-FLOORS — u1-face entropy floor H>=(2/3)nln7 and Rényi2/collision bound ||p||²<=7^{-2n/3} or any counterexample/proof via nonlinear vertices/small n.

- **Pod/source:** c7-v-w5 audit of Pod E/S phase9 + my phase8 independent LP/FW  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN/NO COUNTEREXAMPLE: CONJECTURES HOLD ALL SAMPLED VERTICES/STRUCTURED POINTS; P_H EQUALITY; NO PROOF  |  **Auditor:** c7-v-w5
- **Claim:** u1-face entropy floor H>=(2/3)nln7 and Rényi2/collision bound ||p||²<=7^{-2n/3} or any counterexample/proof via nonlinear vertices/small n.
- **Laws checked:**
  - no_counterexample
  - proof_attempts
  - nuance
- **Exact checks / receipts:**
  - no counterexample n<=4 sampled/structured; p_H equality n3; n1/n2 strict margins; n2 SDP/LP relaxations still too weak
  - no all-n proof; exact n2 global max/minH not certified; n4 full face not enumerated; nonlinear vertices unclassified
  - entropy floor open; no complete proof
- **Proof gaps:**
  - no all-n proof; n2 global certification; n3 support classification; nonlinear extreme points; s>u1 separate
- **Prior-art note:**
  - linear-code prior phase7; u1 face prior phase6-8
- **Notes:**
  - no counterexample n<=4 sampled/structured; p_H equality n3; n1/n2 strict margins; n2 SDP/LP relaxations still too weak
  - no all-n proof; exact n2 global max/minH not certified; n4 full face not enumerated; nonlinear vertices unclassified
  - entropy floor open; no complete proof

### P9-CAP-DEFECT-RELAXATION — Cap-defect / support+cap relaxation counterexample and entropy-direction correction: T=49 plus p_x<=m=θ^{-3} does NOT force H>=(2/3)3ln7; H<=ln T so support lower bound does not imply entropy lower bound.

- **Pod/source:** Pod E w3 + my independent entropy recomputation  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID RELAXATION OBSTRUCTION / ENTROPY-DIRECTION CORRECTION; NOT A FACE COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** Cap-defect / support+cap relaxation counterexample and entropy-direction correction: T=49 plus p_x<=m=θ^{-3} does NOT force H>=(2/3)3ln7; H<=ln T so support lower bound does not imply entropy lower bound.
- **Laws checked:**
  - claimed_counterexample
  - scope
  - entropy_direction
- **Exact checks / receipts:**
  - independent H=.3.607123<floor3.891820 verified; max weight cap verified
  - not in face; only refutes cap+support sufficiency; no actual counterexample
- **Proof gaps:**
  - not in P_n; does not refute main floor conjecture; no norm floor consequence
- **Prior-art note:**
  - entropy phase8/9
- **Notes:**
  - independent H=.3.607123<floor3.891820 verified; max weight cap verified
  - not in face; only refutes cap+support sufficiency; no actual counterexample

### P9-SECOND-MOMENT-PZ — Second-moment/Paley–Zygmund mechanism: q_x=Pr_q[a=0]<=1−μ²/E2 (μ=E[a]=nΛ,E2=E[a²]); sufficient lemma E2<=μ²/(1−m_n^{1/16}) would imply q_x<=m^{1/16}⇒H2>=(17/16)L_n⇒TRMI(1/16); check known window points.

- **Pod/source:** Pod E w3/w1/w5  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/OPEN: PROVED PZ BOUND + OPEN SUFFICIENT SECOND-MOMENT LEMMA; NO PROOF/COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** Second-moment/Paley–Zygmund mechanism: q_x=Pr_q[a=0]<=1−μ²/E2 (μ=E[a]=nΛ,E2=E[a²]); sufficient lemma E2<=μ²/(1−m_n^{1/16}) would imply q_x<=m^{1/16}⇒H2>=(17/16)L_n⇒TRMI(1/16); check known window points.
- **Laws checked:**
  - proved
  - sufficient_lemma
- **Exact checks / receipts:**
  - PZ bound proved; passes all16 tested window points; mean-only fails5
  - universal E2 bound unproved; PZ not enough for (2/3)nln7; no counterexample
- **Proof gaps:**
  - E2 universal upper unproved; actual tightness at hyperplane; no all-n proof
- **Prior-art note:**
  - entropy phase8/9
- **Notes:**
  - PZ bound proved; passes all16 tested window points; mean-only fails5
  - universal E2 bound unproved; PZ not enough for (2/3)nln7; no counterexample

### P9-QH-MAX-A — Every feasible size-22 row-fibre m∈{0,1,2}^49 (sum22, all1379 maximal-clique sums<=4) has a=#{m_x=2}<=3; no a>=4 pattern.

- **Pod/source:** Pod L w3 max_twos_milp + my independent MILP rerun  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COMPUTER-ASSISTED MILP RESULT: MAX A=3, A>=4 INFEASIBLE  |  **Auditor:** c7-v-w5
- **Claim:** Every feasible size-22 row-fibre m∈{0,1,2}^49 (sum22, all1379 maximal-clique sums<=4) has a=#{m_x=2}<=3; no a>=4 pattern.
- **Laws checked:**
  - model
  - my_independent_run
  - conclusion
- **Exact checks / receipts:**
  - my HiGHS kOptimal max_a3 50.55s witness valid; w3 kOptimal84.9s; lead independent91.7s
  - model/objective/cliques correct; known90 satisfy rows; no a>=4 pattern
- **Proof gaps:**
  - MILP relaxation only row-fibre patterns; does not imply alpha=21; binary a=0 still open; lift still needed
- **Prior-art note:**
  - Pod L phase8 histogram reduction; HiGHS exact solver
- **Notes:**
  - my HiGHS kOptimal max_a3 50.55s witness valid; w3 kOptimal84.9s; lead independent91.7s
  - model/objective/cliques correct; known90 satisfy rows; no a>=4 pattern

### P9-QH-FIXED-A123 — Known90 a-distribution and fixed-W infeasibility for a=1,2,3 up to stabilizer: no unknown size-22 row-fibre orbit with a=1,2,3.

- **Pod/source:** Pod L phase8 fixedW + my independent reruns + histogram audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COMPUTER-ASSISTED EXCLUSION OF ALL NONBINARY A>=1 ROW-FIBRE PATTERNS  |  **Auditor:** c7-v-w5
- **Claim:** Known90 a-distribution and fixed-W infeasibility for a=1,2,3 up to stabilizer: no unknown size-22 row-fibre orbit with a=1,2,3.
- **Laws checked:**
  - histogram
  - orbit_counts
  - my_independent_reruns
  - logic_checked
- **Exact checks / receipts:**
  - my reruns: a1 1/1, a2 10/10, a3 198/198 all kInfeasible; 0 feasible
  - orbit counts1,10,198 verified; histogram84/3/1/2; cuts safe
  - combined with max-a kOptimal => all nonbinary a>=1 excluded; only a=0 binary remains
- **Proof gaps:**
  - does not exclude binary a=0; no alpha=21 proof; no new 22-set
- **Prior-art note:**
  - Pod L phase8/9
- **Notes:**
  - my reruns: a1 1/1, a2 10/10, a3 198/198 all kInfeasible; 0 feasible
  - orbit counts1,10,198 verified; histogram84/3/1/2; cuts safe
  - combined with max-a kOptimal => all nonbinary a>=1 excluded; only a=0 binary remains

### P9-QH-BINARY-A0-ALPHA — Binary a=0 size-22 support: any new orbit/22-set/alpha=21?

- **Pod/source:** Pod L/lead/w1/w4 phase9 + audit  |  **Verdict class:** **OPEN**  |  **Raw verdict:** UNCHANGED/OPEN: 21<=ALPHA(Q_H^2)<=22; BINARY A=0 UNRESOLVED; NO NEW22-SET; NO ALPHA=21 PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Binary a=0 size-22 support: any new orbit/22-set/alpha=21?
- **Laws checked:**
  - status
  - riemann_check
  - verdict
- **Exact checks / receipts:**
  - lead binary MILP kTimeLimit85.1s; w4 root+branches kTimeLimit; w1 B&B incomplete; no new binary orbit
  - 85 known? known84 binary; no exact21; interval[21,22]
  - any alpha=21 claim from these or max-a/fixedW would be OVERCLAIM; none made
- **Proof gaps:**
  - exhaustive enumeration of binary supports; lift of any new orbit; no 22-set found is not proof
- **Prior-art note:**
  - Pod L prior phases
- **Notes:**
  - lead binary MILP kTimeLimit85.1s; w4 root+branches kTimeLimit; w1 B&B incomplete; no new binary orbit
  - 85 known? known84 binary; no exact21; interval[21,22]
  - any alpha=21 claim from these or max-a/fixedW would be OVERCLAIM; none made

### P9-PRIOR-ART-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior-art/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior internal/classical
  - hygiene flags: Pod S n3_best_sparse.npy binary; cap-defect must not be cited as face counterexample; Pod E/L root results absent at poll
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior internal/classical
  - hygiene flags: Pod S n3_best_sparse.npy binary; cap-defect must not be cited as face counterexample; Pod E/L root results absent at poll
  - no complete proof

### P9-ALPHA-QH2-EXACT21 — Exact finite alpha(Q_H^2)=21 (alpha(G')=20); no size-22 code; no22-set; computer-assisted via exhaustive histogram a=0,1,2,3,>=4 MILPs + all known90 lifts UNSAT; carried verified21-set lower.

- **Pod/source:** Pod L w1/w3/lead + c7-v-w5 independent audit + Pod V w3 independent solver rerun  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COMPUTER-ASSISTED EXACT FINITE ALPHA(Q_H^2)=21; INDEPENDENTLY SOLVER-CONFIRMED BY MY OWN KINFEASIBLE RERUN + W3 + W1; SURROUNDING MODEL/CUTS/MAX-A/FIXEDW INDEPENDENTLY VALIDATED  |  **Auditor:** c7-v-w5
- **Claim:** Exact finite alpha(Q_H^2)=21 (alpha(G')=20); no size-22 code; no22-set; computer-assisted via exhaustive histogram a=0,1,2,3,>=4 MILPs + all known90 lifts UNSAT; carried verified21-set lower.
- **Laws checked:**
  - normalization
  - aut_cuts
  - w1_status
  - w3_independent
  - my_reruns
  - logic_chain
  - lifts
- **Exact checks / receipts:**
  - binary a=0 kInfeasible independently rerun by me (204.55s,nodes18038), Pod V w3 (402.9s,nodes17697), and w1 (247.4s,nodes18038)
  - my max-a kOptimal a3; my fixedW reruns a1 1/1,a2 10/10,a3 198/198 all kInfeasible
  - normalized images6763/perms294/cliques1379/model8143 rows independently rebuilt; alpha=21 exact finite
- **Proof gaps:**
  - computer-assisted exact HiGHS kInfeasible independently reproduced by three runs (w1, w3, my long rerun); relies on solver soundness
  - does NOT prove Theta(Q)=theta(Q) or Theta(C7)=theta(C7); finite only; theta-tightness open
- **Prior-art note:**
  - Pod L phase8/9 histogram reduction; HiGHS exact solver; carried Phase3 21-set
- **Notes:**
  - ALPHA=21 EXACT computer-assisted independently solver-confirmed by my rerun kInfeasible204.55s/nodes18038 plus w3 402.9s + w1 247.4s; no22-set; alpha(G')=20
  - finite only: Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875
  - theta(Q)=5.216754752740535 open; Theta(C7) corridor unchanged; no asymptotic Theta(C7) proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (17 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_collision_theory/README.md`, `pod_s_spectral/w1_collision_theory/submission.md`, `pod_s_spectral/w2_counterexample_search/README.md`, `pod_s_spectral/w2_counterexample_search/submission.md`, `pod_s_spectral/w3_n2_global/README.md`, `pod_s_spectral/w3_n2_global/submission.md`, `pod_s_spectral/w4_sos_polynomial/README.md`, `pod_s_spectral/w4_sos_polynomial/submission.md`, `pod_s_spectral/w5_phase9_audit/README.md`, `pod_s_spectral/w5_phase9_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (18 candidate-bearing docs): `pod_l_lower/BLOCKER.md`, `pod_l_lower/LEDGER.md`, `pod_l_lower/POD_REPORT.json`, `pod_l_lower/POD_REPORT.md`, `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/outputs/phase9_summary.json`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/outputs/p9_summary.txt`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE9_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase8.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase8.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase9_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase9_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase9_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

