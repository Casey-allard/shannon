# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T20:36:16+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **45**. Canonical verdict classes: `CONDITIONAL`=4, `OPEN`=5, `OTHER`=1, `OVERCLAIM`=2, `PRIOR_ART`=2, `PROVED_FRAGMENT`=6, `REFUTED`=8, `VALID_FRAGMENT`=17.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P6-CAL-01 — Phase-6 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase6 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase6/pod_v_verify/lead/outputs/pod_v_harness_p6.json
  - runs/phase6/pod_v_verify/lead/outputs/check_pod_l_constants_p6.json
  - runs/phase6/pod_v_verify/lead/outputs/check_msquad47_p6.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P6-STATE — Phase-6 starting state: alpha(Q_H^2) in {21,22} open; H3 constant open; stationary class all-n TRMI solved, u1 face/KKT open; G_p(C7)>=theta for p>=0.1238182; 11 new Q~ block seals, remaining9 numeric

- **Pod/source:** carried Phase-5 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-6 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-5 consensus carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. Q_H: rigorous finite 21<=alpha(Q_H^2)<=22 exact open {21,22}; no22-set; theta(Q)=theta(C7)^3/7 exact Q(y); theta-tightness OPEN; no strict multiplicative upper below theta(Q); one-way implication only. H3: universal constant OPEN/no upper C; C<=5/4 route dead only numerically/conditionally on rho2(Q)<=4.0065661 (rounded-dual not exact PSD); exact disjunction [rho2(Q)>=4.09878] OR [H3 C<=5/4 fails]; exact alpha(Q^2)>=21 => C>=21/r^2=1.30820158>theta(Q)/4=1.3041886882; C>=21/16=1.3125 if rho2(Q)=4; Paley13 lower1.44444 numeric; size-dependent bound rho2(G⊠H)<=min(|G|,|H|)rho2(G)rho2(H) proved not constant. TRMI: stationary class solved all n (unique uniform for s in (u1,1]; TRMI/RENYI(3/2)/RENYI-LP proved there all n); s=u1 all stationary=global-minimizer face kerR_n cap Delta, all-n entropy/collision floor OPEN; KKT class not refuted/not proved, S62 tightest .1272978422; no global cert/counterexample; K1 gap .000491897. G_p: arbitrary-projection pinching PROVED k^{1-p}; G_p(C7)>=B(p)=2^{p-1}(5+2^p)>=theta for p>=p*=0.1238182048518635 via partition {0,2,4,5}|{1,3,6}; remaining0<p<p*, G_p>=H_f open; no subtheta witness; top-k singular product conjecture open; n^p proved p<=1. Q~: 11 new exact A=B block-ansatz D4 seals over Q P3rec6,8,9,10,11,13,15,E77_2,7,17,coordblock_p3_23_ones (w1/w5 verified; mode_pair [0,2,1] caveat); all hard P3 sealed; E77_17 redundant Krawczyk64; remaining9 certificate-less E77_0,6,10,11,13,16,24,28,F567_O34_allones numeric; no Q=3/Q~<theta/H<theta. Phase-6 focus: audit boundary TRMI, exact alpha(Q_H^2), H3, G_p, Q~.
- **Evidence files:**
  - runs/phase5/pod_v_verify/PHASE5_VERIFICATION.md
- **Proof gaps:**
  - No complete proof; all Phase-5 open obligations carried

### P6-RESULT-E — Pod E Phase 6: EXACT RATIONAL CERTIFIED-GLOBAL COUNTEREXAMPLE at s=u1,n=3 REFUTES TRMI(1/8) and RENYI(3/2) on closed window; same p refutes all-KKT/SOSC class through s=.6; global-minimizer s>u1 open

- **Pod/source:** E (phase6)+V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (TRMI(1/8) AND RENYI(3/2) ON CLOSED WINDOW AT S=U1,N=3; ALL-KKT/SOSC CLASS REFUTED FOR S IN (U1,.6]; GLOBAL-MINIMIZER TRMI ON STRICTLY (U1,.6] OPEN); NO THETA BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod E phase6 (TRMI(1/8); EOH out of scope): EXACT RATIONAL CERTIFIED-GLOBAL COUNTEREXAMPLE at n=3, s=u1. H={x in F7^3: x0+2x1+3x2=0 mod7}, |H|=49; p uniform 1/49 on H, 0 else. Exact arithmetic in Q(u1) (u^3-2u^2-u+1=0): W_{u1}^{⊗3} p = theta^{-3}·1 for ALL343 coordinates (bad0); W=W_{u1}^{⊗3} PSD (W_{u1} eigenvalues >=0 min0 at k=3), m=theta^{-3}=.0273842934215; W p=m1 + p>=0 => p exact GLOBAL minimizer of p^T Wp on simplex (p in ker R_3, R_3=W-theta^{-3}J_3>=0,R_3 1=0; Jp=1). Stats exact/90-digit: H=ln49=3.8918202981106266; Delta=(H+ln m)/3=.09801154512348406; E_q[a]=.7642479631112005; Iq=3.1477486157344568; nDelta=.2940346353704522; TRMI(1/8) ratio nDelta/Iq=.09341109194701235 < 1/8=.125, margin -.031588908053, 8nDelta-Iq=-.79547153<0 => TRMI(1/8) FAILS. RENYI(3/2): D32=3.2740858587354967, 8nDelta/D32=.7184530841448684<1 => FAILS. Delta=.098011545<ln(theta)/8=.1499077359; H<9/8·3lnθ=4.04750887; q_x=.745250679>theta^{-3/8}=.6378046665: u1-face entropy/collision floors FAIL/FALSE. This REFUTES TRMI(1/8) as stated for all global minimizers on closed window s in [u1,3/5] (left endpoint n=3), and RENYI(3/2)/RENYI-LP/S8 conditional numbers Theta<=3.3093664483 etc cannot be asserted on closed window; gives NO Theta(C7) upper bound (TRMI was only sufficient route; corridor unchanged). SAME p is EXACT RATIONAL BOUNDARY KKT/SOSC COUNTEREXAMPLE for s>u1 at n=3, s=.556,.558,.56,.565,.57,.58,.59,.60 (and through .6): on-support W_SS p=m_H(s)1 exact with m_H(s)=(1+2s^3)/49 (at s=.6 m=179/6125=.029224489796; off min192/6125>m slack13/6125; strict SOSC tangent min eig .6108>0; w1 deformation_support H), TRMI ratios .093924,.094912,.095906,.098416,.100961,.106154,.111483,.116945 all <1/8; RENYI ratios .72245,...,.90317(.6) <1; at .62 TRMI .128254/RENI .99279, .65 .146124/1.13543. So all-KKT/SOSC strengthening REFUTED on (u1,~.614] for TRMI and through ~.626 for RENYI/LP; any KKT-universal constant <=.11694495. BUT p is NOT a global minimizer for s>u1 (m_H(.6)=.02922449 > global m≈.02877/.02843799); NO certified-global interior s>u1 counterexample established. Remaining open target: global-minimizer TRMI/RENYI only on strictly (u1,3/5], or weakened beta cap at u1 <=.0934110919; uniform stationary passes all n; KKT class falsified at n=3. Root Pod E PHASE6_RESULTS corrected at 15:34 to headline 'TRMI(1/8) REFUTED on closed window', all-KKT/SOSC refuted, only global minimizers open; worker READMEs/summaries (w2/w4/w5 earlier) saying KKT open superseded by own w1/w3 exact H-family outputs. w1 and w5 independently implemented exact Q(u) arithmetic and reproduced Wp=theta^{-3}1 all343; w2 and w5 independent exact/poddigits; w4 independent Q(u) verification. Phase5 'face floor open/known points pass/KKT not refuted' superseded. NO complete proof; no Theta bound. Additional w5 rigorous interval refinements: TRMI ratio [.09341085963,.09341112149], RENI [.71845109871,.71845327721] at u1; at s=.6 TRMI w5 interval [.1169449459065,.1169449502090], RENI D=3.1805392 ratio .9031728<1, RENI-LP ratio .9206535<1. KKT-universal constant ≤.11694495 at s=.6 and ≤.0934110919 uniformly over (u1,3/5] via s→u1+ limit (TRMI ratio continuous, p_H KKT all s∈(u1,.6]).
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_v_verify/c7-v-w2/outputs/71_face_counterexample_exact.txt
  - runs/phase6/pod_v_verify/c7-v-w2/outputs/73_H_KKT_exact.txt
  - runs/phase6/pod_v_verify/c7-v-w4/submission.json
  - runs/phase6/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w1 own exact Q(u): W_{u1}^{⊗3}p=theta^-3 all343 bad0; PSD/global-min proof; TRMI .0934110919, RENI .7184530841; independent w5 exact Q(u) via counts, w4 independent Q(u); w2 90-digit exact; all agree
  - interior KKT: w2 exact Fractions at .56-.60 on-support constant exact, off min slack 2.36e-4..2.12e-3; ratios .09590618-.11694495; Pod E w1/w3 own outputs list .556-.6 KKT=True SOSC=True; p non-global at .6
- **Proof gaps:**
  - Global-minimizer TRMI/RENI on strictly s>u1 remains unrefuted/unproved; no all-n proof; refutation of TRMI removes a sufficient route, yields no Theta(C7) upper bound; no complete proof

### P6-RESULT-H3 — Pod S Phase 6: EXACT RATIONAL rho2(Q) dual certificates accepted -> H3 C<=5/4 rigorously FALSE and entire H3=>F2(Q)<theta(Q) route DEAD; H3 constant open; Paley13 rigorous C>=1.444393

- **Pod/source:** S (phase6)+V audit  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED/EXACT FRAGMENTS (TWO RATIONAL INTERVAL RHO2(Q) CERTS; H3 C<=5/4 FALSE; WHOLE H3=>F2(Q)<THETA(Q) ROUTE DEAD; PALEY13 C>=1.444393 RIGOROUS LOWER); H3 CONSTANT OPEN/NO UPPER; NO THETA BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod S phase6: TWO independent exact rational/interval dual certificates for rho2(Q). w1 cert (D=1e5, eps1e-5): exact Fraction LDL PD all25 Fourier blocks dims13+24x24 (min pivot≈10.162315; w1/w3 exact LDL), certified trig rational enclosures, dual residuals exact; U1=4.062881587604917. w4 independent cert (D=1e5 shift2): 25 blocks dims13+24x24 exact PD (min pivot≈.6666658 shifted; w3 exact LDL min pivot6.66665786e-6), exact trig intervals denom1e15; U2=200610879565423044961/50000000000000000000=4.012217591308461; dual objective4.00002 residual sum .01219759130846. w1 own code exact-LDL/trig/residual audits BOTH certs PASS (outputs/rho2_certificate_audit.json); w3 independently exact LDL w4/w1; w5 recomputed U/arithmetic; root w1 03_verify ALL_PASS. Hence rho2(Q)<=U1,U2 computer-assisted exact rational interval (not floating). Exact alpha(Q^2)>=21 (21-set verified) => rho2(Q^2)>=21; H3 rho2(G⊠H)<=C rho2(G)rho2(H) at G=H=Q gives 21<=C rho2(Q)^2<=C U^2 => C>=21/U^2. With U1: C>=1.272187033>5/4=1.25 and (5/4)U1^2=20.633758<21 => H3 C<=5/4 rigorously FALSE. With U2: C>=21/U2^2=52500000000000000000000000000000000000000/40244725000012669432668681210969027491521=1.3045187909715739 > theta(Q)/4=5.2167547527/4=1.3041886881851337 gap .00033010278644. Also C rho2(Q)>=21/rho2(Q)>=21/U2=5.234013>theta(Q)=5.216754753; hence ANY H3 constant C (if H3 holds at all) forces C rho2(Q)>=5.234>theta(Q), so F2(Q)<=C rho2(Q)<theta(Q) is IMPOSSIBLE: the entire H3→F2(Q)<theta(Q) route is DEAD rigorously, not only C<=5/4 or C<theta(Q)/4. w4 also notes 4C>=4*21/U2^2=5.218075>theta(Q); n=1 bound cannot give F2(Q)<theta. Strongest rigorous C lower: Paley13 with w2 exact rational dual D=1e7 delta1e-6: rho2(P13)<=U=3000053/1000000=3.000053 exact LDL; alpha(P13)=3 exact, alpha(P13^2)=13 exact (w4 MILP dual -13; w5 explicit 13-set/theta sandwich theta(P13^2)=13) => rho2(P13^2)=13; H3 => C>=13/U^2=13000000000000/9000318002809=1.444393408759857 rigorous (strongest). Paley17/29/37 numeric SCS only (R~1.88889,1.80905,2.29085; w4 says P37 conservative2.289547) — not exact. H3 universal constant remains OPEN: no upper C, no unbounded-ratio family; size-dependent bound C(G,H)<=min(|G|,|H|) proved carried; C5² forces C>=5/4 exact. With C>=1.44439 H3 says nothing below theta. No Theta(C7)/Theta(Q_H) bound follows; only H3/F2 route elimination. w4 README decimal typo '1.304476' superseded by exact1.30451879097 (root correct). NO complete proof.
- **Evidence files:**
  - runs/phase6/pod_s_spectral/PHASE6_RESULTS.md
  - runs/phase6/pod_s_spectral/POD_REPORT.md
  - runs/phase6/pod_s_spectral/w1_rho2_interval_cert/outputs/certificate.json
  - runs/phase6/pod_s_spectral/w4_independent_cert/outputs/rho2_dual_certificate.json
  - runs/phase6/pod_v_verify/c7-v-w1/submission.json
  - runs/phase6/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - w1 exact Fraction LDL all25 blocks both certs; trig rational enclosures; recomputed U1=4.062881587604917, U2=4.012217591308461; w3 independently exact LDL both; w5 recomputed U; root reports exact certificate; C bounds 1.272187/1.30451879097/1.44439340876 exact arithmetic
  - H3 n=2 inequality 21<=C U2^2; C rho2(Q)>=21/U2=5.234013>theta(Q); Paley alphas exact and theta sandwich
- **Proof gaps:**
  - Universal finite H3 constant unproved/no upper C/unbounded-ratio family none; Paley17/29/37 only numeric; no F2(Q)<theta proof (route dead); no Theta bound from H3; no complete proof

### P6-RESULT-T — Pod T Phase 6: FOUR new exact symmetric Krawczyk40 seals E77_0,E77_10,E77_11,E77_24 (Q>=4); remaining hard set5 E77_6,13,16,28,F567 numeric; no Q=3

- **Pod/source:** T (phase6)+V audit  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED/EXACT FRAGMENTS (4 NEW SYMMETRIC KRAWCZYK40 SEALS; CUMULATIVE 11/15 E77 + ALL HARD P3; F2-ONLY SLICE STRUCTURAL); REMAINING HARD5 NUMERIC; NO Q=3/NO Q~<THETA; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod T phase6: FOUR new exact symmetric Krawczyk40 seals for hard77 candidates E77_0, E77_10, E77_11, E77_24. Symmetry: support invariant swap01 for remaining E77, swap12 for F567; 64 target equations collapse to 40 distinct equation orbits (16 fixed+24 pairs); symmetric ansatz M,M,C (56 vars) covers all64; full rank40 in 56 vars. w3 p6_krawczyk40_all PASS_ALL_40_DISTINCT_EQUATIONS: float margins E77_0 9.993839e-11, E77_10 9.888617e-11, E77_11 9.995604e-11, E77_24 9.975826e-11. Independent exact-rational Fraction interval audits: w1 own (center den1e6 B den1e8 r=1e-6) margins E77_0≈2.81823918e-7, E77_10≈2.38317741e-7, E77_11≈7.66570861e-8, E77_24≈7.93874188e-8; w5 exact r~1e-10 e.g. margins E77_0 9.99991201e-11, E77_10 9.99852416e-11, E77_11 9.99993421e-11; w1 r~1e-10 margins 9.999910682e-11,9.998524163e-11,9.999931379e-11,9.999801811e-11. Strict K(X) subset int(X) => real symmetric (M,M,C) with (A⊗B⊗C)T=D4 => Q(T)>=4; H(T)>=Q~(T)>=Q(T)>=4>theta for every admissible M1-M3 H. E77_10 also explicit rational symmetric M,M,C map verified exact D4 by w5. Cumulative exact E77 seals {0,2,7,8,9,10,11,17,20,24,30}=11/15 (E77_0,10,11,24 new phase6; 2,7,17 block-ansatz phase5; 8,9,20,30 Krawczyk64 phase4). Remaining certificate-less hard set now5: E77_6, E77_13, E77_16, E77_28, F567_O34_allones. Numeric only: w1 converged symmetric scan max rank39 all5; w3 refine rank40 NO PASS best residuals E77_6 8.829e-6, E77_13 8.380e-7, E77_16~1.03e-5, E77_28 2.09e-5, F567 2.09e-5; lead sym probe E77_6 max39,E77_13 rank40 high residual,E77_16 max39; F567 general max58-59. No rank40 pass/rect certificate; no Q(T)=3, no Q~<theta, no H<theta. w4 extended screen FULL594 candidates, 57 provisional flags (rms>1e-11 low-budget all algebraic prod_linear/poly_ijk size7 blocking offdiag7 mod ranks7); refine_all 55 entries ALL drop max best_rms2.202e-8 (most<=1e-12; outliers alg_77_29 poly→2.85e-16); no confirmed D4 failure/Q=3; flags optimizer basin artifacts; enum_blocking7 incomplete; no |O|=7 all-T theorem. F2-slice bonus: w5 exhaustive 2^14=16384 F2 7x7 cyclic-tridiag diag1 matrices rank distribution {4:49,5:2226,6:9235,7:4874} min4 => valid F2-only structural Q_F2>=4 on size21 slice strata rel(0,±1); NO field-lift => does NOT imply complex/real Q(T)>=4/H(T)>=4; scoped F2 only. Pod T root PHASE6_RESULTS appeared15:34 matches; w3 early README/summary stale; w1 early own E77_0 failed seed superseded by corrected audit/w3 point. NO complete proof.
- **Evidence files:**
  - runs/phase6/pod_t_tensor/PHASE6_RESULTS.md
  - runs/phase6/pod_t_tensor/LEDGER.md
  - runs/phase6/pod_v_verify/c7-v-w1/submission.json
  - runs/phase6/pod_v_verify/c7-v-w5/submission.json
  - runs/phase6/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - w1 own exact Fraction interval Krawczyk40 all4 margins ~2.8e-7,2.4e-7,7.7e-8,7.9e-8; w5/w1 smaller radius margins ~1e-10 for E77_0,10,11 and w1 E77_24; symmetry 40 rows cover64; rank check J40/J56/Jsel; explicit rational E77_10 verified w5
  - w4 full screen 594 complete, flags refined all dropped; F2 slice exhaustive 16384 rank min4
- **Proof gaps:**
  - Remaining5 hard candidates Q(T)>=4 unproved/numeric-only; no Q(T)=3, no Q~(T)<theta, no H(T)<theta, no Q~>=7/2 all sound T; no |O|=7 all-T theorem; F2 slice no complex/real implication; Krawczyk computer-assisted exact rational not proof-assistant formalized

### P6-RESULT-ALPHA-GP — Phase 6: alpha(Q_H^2) remains [21,22] open (w3 completed:true invalid); G_p no new p*, top-k product conjecture open/unproved; no subtheta witness

- **Pod/source:** L/A (phase6)+V audit  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN/CONDITIONAL (ALPHA(Q_H^2) IN {21,22} OPEN; TOP-K SINGULAR PRODUCT/EXPONENTIAL BOUND UNPROVED; P<P* AND G_P>=H_F OPEN) + VALID FRAGMENT (RANK7 D2 PRODUCT>=128); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod L phase6: exact alpha(Q_H^2) remains OPEN {21,22}; no 22-set found, no valid exact alpha<=21 proof. w3 m22_resume_final.json claimed completed:true/all_lifts_false num_orbits76 but last_status HiGHS status1 TIME LIMIT; script sets completed=(res.status!=0 or res.x is None), misclassifying timeout as completion. w1/w3 test_remaining immediately found a new sum22 binary m (hist{0:27,1:22}) not in known76; w4 reached orbits80/81 and found an 85th feasible orbit; w1 resume orbit80 all UNSAT; w4 DFS running/empty; lead dfs log trivial buggy (sols0 orbits0 not evidence); w5 CSP tested145 known patterns all UNSAT but incomplete. w3 corrected submission retracts completed:true; do NOT cite exact alpha=21. Phase4 upper22 chain and lower21 remain independently re-audited valid => rigorous 21<=alpha(Q^2)<=22, alpha(G') in [20,21]; theta-tightness OPEN; no strict multiplicative upper below theta(Q); one-way implication only. Pod L phase6 root docs absent at final snapshot. Pod A phase6 G_p: top-k singular-product conjecture (product top ceil(7d/2) singular values >=1 for every d-representation of C7) survives all phase6 tests but UNPROVED, no counterexample: d=2 real/complex (50+ L-BFGS starts), d=3,4 dense/sparse/unitary/translational/tI/N7 similarities, rank strata; all min >=1, identity P=1 conjectured min; N7 P=128; one-edge t=1.1 top7 product4.41 while all-nonzero product .0441<1 shows cutoff essential. If proved AM-GM gives G_p(C7)>=7/2=H_f all p>0 closing G_p. Partial theorem: rank-7 d=2 representations block-similar N7 spectrum2^7,0^7 => Weyl top-7 product>=128>=1 (rank7 d2 only). New weaker sufficient target (w3): if top-k product>=e^{-d} for every d-rep, AM-GM G_p(C7)>=(7/2)e^{-2p/7}, which >=theta(C7) for p<=.18725, closing entire remaining window p<p*=.1238182; UNPROVED. No new p*, proved range carried G_p(C7)>=B(p)=2^{p-1}(5+2p)>=theta for p>=p*=.12381820485186351 via arbitrary-projection pinching (proved phase5) + partition; 0<p<p* and G_p>=H_f open; rank>=8 d2 open; no subtheta representation/certificate; no new fractional Haemers/Q_H upper below theta(Q); max(B(p),3.2588407547461085)<=G_p<=3.5*2^p. Pod A root PHASE6_RESULTS present honest; w3 README old p=.123818359375 stale, root correct. NO complete proof.
- **Evidence files:**
  - runs/phase6/pod_a_algebraic/PHASE6_RESULTS.md
  - runs/phase6/pod_a_algebraic/POD_REPORT.md
  - runs/phase6/pod_v_verify/c7-v-w3/submission.json
  - runs/phase6/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - w1/w3 exact audit of w3 completion flag status1 timeout misclassified; w4/w1/w5 oracle/witness UNSAT known orbits; no22-set; w4/pod A top-k tests no P<1; carried pinching proof/B(p) valid; no subtheta witness
- **Proof gaps:**
  - Exact alpha(Q_H^2) 21 vs22 open; no completed orbit enumeration/certificate; top-k product and exponential bound unproved; G_p(C7)>=theta for p<p* and G_p>=H_f open; no strict Theta bound

### P6-W1-REPRO — w1 phase6 final: own exact Q(u) boundary TRMI counterexample, both rho2(Q) rational certs, four sym Krawczyk40 seals, alpha completion flag invalid; pinching remark in final erroneous

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT EXACT AUDITS: BOUNDARY TRMI GLOBAL COUNTEREXAMPLE, BOTH RHO2 CERTS, FOUR KRAWCZYK40 SEALS, POD L FLAG); PINCHING REMARK SUPERSEDED ERROR; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase6 final: 66 files; ALL_PHASE6_SELFTESTS_PASSED, PHASE6_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 7d8c4808580705369618c5b1c5a8f1c06b21436e5f3a272534a77f7b6c3998cf (53 files; mismatches[]). Answer NO complete proof; corridor unchanged. Own exact Q(u) arithmetic (u^3-2u^2-u+1=0) verified boundary counterexample: W_{u1}^{⊗3}p=theta^-3 all343 bad0; p exact global minimizer PSD; TRMI ratio .093411091947<1/8; RENI .718453084145<1; Δ<lnθ/8; receipt outputs/boundary_trmi_counterexample_audit.json. Own exact Fraction LDL/trig/dual audit accepted BOTH Pod S rho2(Q) certs: w1 U1=4.062881587604917 (all25 blocks exact PD min pivot10.1623), w4 U2=4.012217591308461 (all25 blocks exact PD min pivot.666666), residual/trig recalculated; H3 C<=5/4 false; w4 U2 => C>=1.30451879097>theta(Q)/4 and C U>=21/U=5.234013>theta(Q) kills whole H3=>F2(Q)<thetaQ route; receipt outputs/rho2_certificate_audit.json. Own exact Fraction Krawczyk40 audits E77_0 margin2.81823918e-7, E77_10 2.38317741e-7, E77_11 7.66570861e-8, E77_24 7.93874188e-8; plus smaller radius audits ~1e-10; all accepted Q(T)>=4; cumulative 11/15 E77; remaining E77_6,13,16,28,F567. Detected Pod L w3 m22_resume_final completed:true invalid (HiGHS status1 timeout misclassified; new orbit after known76; w4 orbits80/81); interval remains [21,22]. Pod A top-k conjecture no counterexample/no subtheta. NOTE: w1 final remark 'phase5 pinching caveat retained (arbitrary unequal-rank pinching numerically false; block-structured not re-proved)' is ERRONEOUS/superseded: arbitrary orthogonal-projection pinching k^{1-p} proved w4 phase5 (Z=Σω^iP_i unitary no rank assumption); Pod A tests 0 violations after zeroing float zero singular values; rank-sharpened candidate separately false. Its other audits stand. No complete proof.
- **Evidence files:**
  - runs/phase6/pod_v_verify/c7-v-w1/submission.json
  - runs/phase6/pod_v_verify/c7-v-w1/README.md
  - runs/phase6/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash 7d8c4808... 53 files; exact Q(u) boundary; exact LDL/trig both rho2 certs; four Krawczyk40 exact rational margins; alpha flag audit

### P6-CORR-REGISTER — Phase-6 corrections register

- **Pod/source:** V (phase6 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (MAJOR TRMI CLOSED-WINDOW/KKT REFUTATIONS; H3 ROUTE DEAD; ERRATA RECORDED; NO COMPLETE PROOF; CORRIDOR UNCHANGED)  |  **Auditor:** lead
- **Claim:** Phase-6 corrections: (a) TRMI(1/8) and RENYI(3/2) as stated on closed window [u1,3/5] are REFUTED at s=u1,n=3 by exact rational global minimizer p=1/49 on H={x0+2x1+3x2=0}, |H|49; conditional Theta<=3.3093664483/3.316563 EOH/RENYI-LP unavailable on closed window; no Theta upper follows. Phase5 'u1 face floor open/known points pass/KKT not refuted' superseded. (b) All-KKT/SOSC class ALSO REFUTED at n=3: same p is exact rational KKT with strict SOSC for s=.556,...,.6; TRMI ratios .093924...116945<1/8, RENI .72245...90317<1; any KKT-universal constant <=.11694495; root E PHASE6_RESULTS initially wrong ('no counterexample/all-KKT open'), corrected 15:34 to headline refuted/all-KKT/SOSC refuted; worker w2/w4/w5 summaries saying KKT boundary open superseded by own w1/w3 exact H-family outputs. Scope: p NOT global minimizer s>u1; global-minimizer TRMI/RENI strictly (u1,3/5] remains OPEN; no certified-global interior counterexample. (c) H3: w1 and w4 rational rho2(Q) certs accepted exact Fraction LDL/trig (U1=4.062881587604917, U2=4.012217591308461); w1 U1 => C<=5/4 false; w4 U2 => C>=1.30451879097>theta(Q)/4, C rho2(Q)>=21/U2=5.234013>theta(Q), whole H3=>F2(Q)<theta(Q) route DEAD rigorously (given certificates); H3 constant still OPEN/no upper; exact rigorous Paley13 C>=1.444393408759857 via w2 rational rho2(P13)<=3.000053 + exact alphas; Paley17/29/37 numeric only; w4 README decimal typo1.304476 should1.30451879097. (d) Pod L alpha stays [21,22]; w3 m22_resume_final completed:true FALSE (timeout status1 misclassified); new orbit after known76; w4 orbits80/81,85th; no exact alpha=21; no22-set; w3 corrected submission retracts. Pod L phase6 root docs absent at final snapshot. (e) Pod T four new symmetric Krawczyk40 seals E77_0,E77_10,E77_11,E77_24 accepted; remaining5 E77_6,13,16,28,F567 numeric; w1 early own E77_0 failed seed corrected; w4 full594 screen flags refined all dropped<=2.2e-8 no D4 failure; F2 slice Q_F2>=4 valid F2-only no complex/real lift. (f) w1 final pinching caveat 'arbitrary unequal-rank pinching numerically false/block-structured not re-proved' ERRONEOUS; arbitrary projection pinching k^{1-p} proved phase5 w4; Pod A tests 0 violations after zeroing float zeros; rank-sharpened candidate separately false; ignore that remark. (g) Pod A top-k singular product conjectures unproved/no counterexample; weaker exp e^{-d} unproved; no new p*, p*=.12381820485186351 carried; no subtheta; no strict Theta bound. (h) No complete proof/equality/strict bound; corridor unchanged; EOH out of scope; weighted-C5 not revived.
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_s_spectral/PHASE6_RESULTS.md
  - runs/phase6/pod_t_tensor/PHASE6_RESULTS.md
  - runs/phase6/pod_v_verify/c7-v-w1/submission.json
  - runs/phase6/pod_v_verify/c7-v-w4/submission.json
  - runs/phase6/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - independent exact Q(u) Wp check all343; exact Fraction KKT .56-.60; exact Fraction LDL both rho2 certs; exact rational Krawczyk40 all four; w3 completion flag audit; Pod A top-k/search checks

### P6-U1-GLOBAL-COUNTEREXAMPLE — Exact rational GLOBAL-MINIMIZER counterexample at n=3, s=u1: uniform on H={x1+2x2+3x3=0}, |H|=49, refutes TRMI(1/8), RENYI(3/2), RENYI-LP and u1-face floors

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** H={x∈Z7^3: x1+2x2+3x3=0 mod7}, |H|=49; p_x=1/49 on H, 0 else; s=u1, n=3. Exact in Q[u]/(u^3−2u^2−u+1) (u=u1): W_{u1}^{⊗3}p = θ^{-3}1 for all 343 states (Fraction coefficients all zero error); hence p∈ker R_3∩Δ=Argmin_3(u1) (R_3=W_{u1}^{⊗3}−θ^{-3}J^{⊗3}⪰0, R_3 1=0; Phase-5 theorem). m=p^T Wp=θ^{-3}=.02738429342151753 is the GLOBAL minimum. Exact stats: H(p)=ln49=3.8918202981106266; Δ=(ln49−3lnθ)/3=.09801154512348406; E_q[a]=.7642479631112005; Λ=.25474932103706683; Iq=3.1477486157344568; nΔ=3Δ=.2940346353704522; TRMI ratio nΔ/Iq=.09341109194701235 <1/8=.125 (margin −.03158890805); RENYI(3/2) D=3.2740858587354967, 8nΔ/D=.7184530841448684<1. Δ<lnθ/8=.14990773594750727; H<(9/8)3lnθ=4.04750887058; q_x=.74525067896>θ^{-3/8}=.63780466652. RENYI-LP fails too.
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_e_entropy/POD_REPORT.md
  - runs/phase6/pod_e_entropy/BLOCKER.md
  - runs/phase6/pod_e_entropy/members/c7-e-w2/outputs/03_global_counterexample_u1.json
  - runs/phase6/pod_e_entropy/members/c7-e-w2/outputs/02_rational_face_search.json
  - runs/phase6/pod_e_entropy/members/c7-e-w1/outputs/u1_hyperplane_counterexample.json
  - runs/phase6/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase6/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - W_{u1}=θ^{-1}J+R, R⪰0,R1=0; R_n=W^{⊗n}−θ^{-n}J^{⊗n}⪰0; p∈ker R_n∩Δ ⇒ p global minimizer m=θ^{-n}
  - p uniform on subgroup H ⇒ Fourier support H^⊥=span{k}; every nonzero multiple of k=(1,2,3) has a coordinate 3 or4 mod7 ⇒ all zero modes of R_3
  - exact polynomial arithmetic in Q[u]/(u^3−2u^2−u+1) with u real root; θ=7/(1+2u); target θ^{-3}=(−1+2u+4u²)/49
- **Exact checks / receipts:**
  - MY independent receipt outputs/71_face_counterexample_exact.txt: support==H size49 all1/49; exact W_{u1}^{⊗3}p==θ^{-3}1 for ALL343 coords in Q[u] (0 errors); Decimal60: H=3.89182029811, Δ=.09801154512348406, Iq=3.1477486157344568, nΔ/Iq=.09341109194701235, RENI ratio=.7184530841448684; all fail against .125/1
  - w2 03 JSON exact_field_verification true; w2 rational face search 14 points, 8 TRMI+8 RENI violations; w1 exact hyperplane output matches; w3 03 H counterexample matches; w5 phase6 PTC harness exact interval certificate PASS; root PHASE6_RESULTS corrected
  - 8 stable lines (scalar multiples/perms of k) give identical ratio
- **Proof gaps:**
  - This refutes TRMI(1/8)/RENI(3/2)/RENI-LP/face floors as stated on closed window [u1,3/5] at the endpoint s=u1; it does NOT prove Theta<theta or any strict Theta bound; conditional Theta<=3.3093664483 not assertable on closed window.
  - Global-minimizer TRMI on strictly (u1,3/5] is NOT refuted by this point.
- **Prior-art note:**
  - Phase-5 stationary=global face theorem; u1-face floors open in phase5; hyperplane vertex missed by phase-2..5 sampling
- **Notes:**
  - GENUINE NEW REFUTATION: first certified-global counterexample inside [u1,3/5]; supersedes all phase2-5 'no certified-global counterexample inside window' statements.

### P6-BOUNDARY-KKT-SOSC-COUNTEREXAMPLE — Same p uniform on H is exact boundary KKT (worker-reported strict SOSC) for n=3, s=.56,.57,.58,.59,.60 in the interior window, violating TRMI/RENI/LP; all-KKT/SOSC route REFUTED

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** p_H=1/49 on H is boundary KKT for n=3 at all listed rational s>u1 (also s=u1 and numerically s∈[u1,.6]). For each s: on-support W_s^{⊗3}p constant m_H(s)=(1+2s^3)/49; off-support Wp>m_H strictly for s>u1; p>0. Exact rational values: s=.56 m=21113/765625, offmin−m=2.364082e−4; .57 m=685193/24500000, 7.062653e−4; .58 m=86889/3062500, 1.177306e−3; .59 m=705379/24500000, 1.649408e−3; .60 m=179/6125, off Wp=192/6125, slack13/6125=2.122449e−3. TRMI ratios nΔ/Iq: .09590618,.10096070,.10615385,.11148293,.11694495 all <1/8; RENI ratios .73792193,.77744586,.81817115,.86008535,.90317281 all <1. m_H(.6)=.02922449 > global m≈.02877, so NOT global for s>u1; it is global at u1. w1 reports strict SOSC lam_min_tangent .692(u1)/.6108(.6); I did not independently compute SOSC; first-order KKT exact is enough to refute all-KKT TRMI. Root corrected: all-KKT/SOSC TRMI false on (u1,~.614], RENI/LP through ~.626; any KKT-universal constant ≤.0934110919 (inf as s→u1+).
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_e_entropy/POD_REPORT.md
  - runs/phase6/pod_e_entropy/BLOCKER.md
  - runs/phase6/pod_e_entropy/LEDGER.md
  - runs/phase6/pod_e_entropy/members/c7-e-w1/outputs/u1_hyperplane_counterexample.json
  - runs/phase6/pod_e_entropy/members/c7-e-w1/outputs/u1_hyperplane_deform.json
  - runs/phase6/pod_e_entropy/members/c7-e-w3/outputs/03_h_counterexample.json
  - runs/phase6/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - KKT: Wp=m on support (exact rational) and Wp≥m off support (exact rational positive slack); p≥0 sum1
  - H additive subgroup ⇒ uniform p gives Wp constant on H by translation invariance; dual line span(1,2,3)⊂zero modes
  - not a global-minimizer counterexample for s>u1: m_H(.6)=179/6125=.02922449 > known global m≈.02877 (p* m=.02843799 per root); at u1 global
- **Exact checks / receipts:**
  - MY independent outputs/73_H_KKT_exact.txt (Fraction + Decimal60): s=.56,.57,.58,.59,.6 on-constant True, offmin−m positive, KKT=True; m exact as above; TRMI ratios .09590617784,.10096069736,.10615384946,.11148293431,.11694494800; RENI ratios .7379219256,.7774458594,.8181711457,.8600853483,.9031728122 — all fail
  - MY outputs/72_Hbranch_s_gt_u1.txt numeric grid u1,.555,.556,.557,.558,.56,.57,.58,.59,.6: pmin=.020408>0, onres<1e−17, offmin>0 for s>u1; ratio grows .093411→.116945
  - w1 u1_hyperplane_counterexample.json deformation_support_H and u1_hyperplane_deform.json match; w3 03_h_counterexample.json rows match and exact_rational_s3over5 m=179/6125, off192/6125, distinct_off_values; root corrected PHASE6_RESULTS sec0.3/sec1 and LEDGER K7
- **Proof gaps:**
  - Refutes all-KKT/SOSC TRMI/RENI inside window for n=3; does NOT refute global-minimizer TRMI on (u1,.6] and gives no Theta bound.
  - w2 04 structured KKT search (families missed H) and w2/w4/w5 READMEs saying no s>u1 KKT counterexample are stale/limited search results; root main text/JSON remaining_open_range corrected; LEDGER K3 corrected 15:35; JSON headline/boundary n3 + w2/w4/w5 READMEs residual stale.
- **Prior-art note:**
  - Phase-5 KKT class open/no falsifier; phase-6 H hyperplane branch first found in w1/w3 (and my independent exact verification)
- **Notes:**
  - STRONG NEW REFUTATION: not a global counterexample for s>u1; do not overstate. KKT-universal constant cap .0934110919 (inf) / .11694495 at .6.

### P6-U1-FACE-FLOORS-REFUTED — u1 face entropy/collision floors and prior 'no face violation' claims REFUTED; conditional Theta numbers on closed window not assertable

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** At counterexample p_H: Δ=.098011545<lnθ/8=.1499077359; H=ln49=3.89182< (9/8)3lnθ=4.04750887; q_x=.74525068>θ^{-3/8}=.63780467. Hence sufficient floors Δ≥lnθ/8, H≥(9/8)n lnθ, q_x≤θ^{-n/8} are FALSE on the full u1 face at n=3; RENI-LP fails (B_LP≥D32>8nΔ); S8/alpha=2 and H≥(9/8)(−lnm) fail there. Phase-2..5 'no face violation'/'no certified-global in-window counterexample' statements superseded; TRMI/RENI conditional Θ≤3.3093664483 and phase-4 RENI-LP conditional numbers not assertable on closed [u1,3/5].
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_e_entropy/POD_REPORT.md
  - runs/phase6/pod_e_entropy/BLOCKER.md
  - runs/phase6/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - floors were sufficient conditions, now false; refutation of sufficient route does not prove any strict Theta bound
  - sampling missed hyperplane vertices; exact construction only valid at n>=3 (H exists as subgroup dim2 in Z7^3; n=1,2 no such counterexample found)
- **Exact checks / receipts:**
  - My outputs/71: Δ=.0980115451<.1499077359; H=3.8918202981<4.0475088706; qx .745250679>.637804667; RENI-LP fails
  - w3 03 rows LP_margin negative (−.9218 at u1, −.30796 at .6); w5 rigorous intervals G<0
- **Proof gaps:**
  - Only n=3,s=u1 exact; n=2? no face violation found; n=1 exact vertices pass; no all-n classification.
- **Prior-art note:**
  - Phase-5 u1 floor open; phase-2..5 conditional TRMI/RENI bounds
- **Notes:**
  - All prior closed-window conditional numbers must be quoted only conditionally with u1 excluded or beta weakened.

### P6-GLOBAL-MINIMIZER-OPEN-INTERIOR — Global-minimizer TRMI/RENI on strictly s∈(u1,3/5] is NOT refuted and remains OPEN; no all-n proof

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** p_H is not global for s>u1; all known computed global candidates pass TRMI/RENI: p* s=.6 TRMI .145288, RENI 1.153203, LP margin .515857; S62 .12729784, RENI 1.00439, LP .011765; phase-4/5 global-minimizer samples n2/n3 pass. So global-minimizer TRMI(1/8)/RENI(3/2) on strictly (u1,.6] (or s≥s1>u1) is open, not refuted. No all-n proof; no new global certificate; K1 n=2 exact lower .092765173 gap .000491897 unchanged; p*, n=2 s<1, n=4 global optimality open. Corridor unchanged; no finite-only Theta claim.
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_e_entropy/POD_REPORT.md
  - runs/phase6/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - A KKT point need not be global; m_H(.6)=.02922449 > global candidate p* m=.02843799; derivative at u1 p_H .03771 > p1⊗p2 .03070 (w3)
  - TRMI on strictly (u1,.6] for global minimizers is a different assertion; no counterexample in exact global list
- **Exact checks / receipts:**
  - Root corrected docs explicitly state remaining open target global minimizers only; all known global candidates pass; no all-n proof
  - My H-branch numerics show p_H fails TRMI but is non-global for s>u1; my u1 exact proof covers only endpoint
- **Proof gaps:**
  - Global-minimizer TRMI/RENI on (u1,3/5] OPEN; no all-n proof; no global certificate; no strict Θ bound.
  - Any all-n proof must handle endpoint u1 separately (TRMI false there) or exclude/weaken it.
- **Prior-art note:**
  - Pod E phase4/5 global candidates and conditional reductions
- **Notes:**
  - Explicit answer: no complete proof/equality/strict bound; two exact refutations + open interior global target.

### P6-INDEPENDENT-SET-KKT-BARRIER — Independent-set (Delta=0) KKT coverage barrier k(1+2s)^n≥7^n and support-stationary non-KKT counterexample (valid fragment)

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Uniform p on independent set S, |S|=k: W_SS=I, m=1/k, Δ=0, Iq=lnk>0; KKT requires cov(y)=Σ_{x∈S}W_s^n(y,x)≥1 for all y∉S; summing ⇒ k(1+2s)^n≥7^n. Window: n1 k≥3.1818>α1=3; n2 k≥10.12397>α2=10; n3 at u1 k≥36.517>α3=33, at .6 k≥32.2126 so only k=33 possible (w4: all 1016 Aut(C7^3)-orbits of 33-codes fail coverage, best min coverage .6<1); n4 k≥102.4947 → {107,108} unresolved. So no independent-set KKT n≤3 in window. Separately p=(1/2,1/2) on S={0,2} is support-stationary with Δ=0,Iq=ln2 (TRMI fails) but coverage fails (s=.6 min off-slack −.2/−.5) — coverage essential.
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_e_entropy/members/c7-e-w4/outputs/indep_kkt_barrier.json
  - runs/phase6/pod_e_entropy/members/c7-e-w4/scripts/02_indep_kkt_barrier.py
  - runs/phase6/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase6_report.txt
- **Laws checked:**
  - sum_{y} cov(y)=k(1+2s)^n; sum_{y∈S} cov(y)=k (by symmetry? for independent S W_SS=I row sum1 each) ⇒ outside sum=k((1+2s)^n−1); ≥7^n−k ⇒ k(1+2s)^n≥7^n. Valid necessary condition
  - n1,n2 impossibility uses α(C7)=3, α(C7^2)=10; n3 uses α(C7^3)=33 (known/certified) and k integer; n4 unresolved
- **Exact checks / receipts:**
  - w4 indep_kkt_barrier.json: n1 u1 kmin3.3177/.6 3.1818 possible False; n2 11.0069/10.124 possible False; n3 u1 36.517 False, .6 32.213 alpha33 possible True; n4 u1 121.15 False, .6 102.495 alpha108 possible True
  - w3 01_kkt_coverage identities: (1+2s)^n=m|S|+Σ_{z∉S}(Wp)_z; m≤m_unif; support |S|≥1/m≥(7/(1+2s))^n; independent pair example verified exact in w5 harness
  - NOTE w4 script docstring says n3 .6 needs k≥35.55 and 'no independent-set KKT n=3' — arithmetic error: 7^3/(1.2^3)=343/10.648=32.213; JSON/code correct and root corrected says only k=33 possible; docstring stale
- **Proof gaps:**
  - Barrier only for Δ=0 independent-support uniform KKT, not general KKT (p_H is not independent-set; has a=0:1,a=3:2 support not independent) and not a TRMI proof.
  - n4 {107,108} unresolved; 1016-orbit coverage claim worker-reported, not independently re-enumerated by me.
- **Prior-art note:**
  - w3 coverage identities; independent-pair observation phase5/6
- **Notes:**
  - Useful narrow lemma; does not rescue KKT-universal TRMI because p_H refutes that.

### P6-STATIONARY-AND-GLOBAL-CERT-UNCHANGED — Phase-5 stationary-class all-n theorem remains valid; full-support KKT=stationary uniform; global certification unchanged (no new cert)

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Stationary class s∈(u1,1]: unique uniform stationary p=7^{-n}1, m=(1+2s)^n/7^n; TRMI(1/8)/RENI(3/2)/RENI-LP proved all n there (phase5; unaffected by p_H since p_H is boundary KKT not stationary for s>u1 and global minimizer only at u1). Full-support KKT=stationary uniform. Global certification unchanged: K1 n=2 exact rational m≥92765173/1e9=.092765173, gap .000491897; K1 n=3 incomplete; KKT-MILP n=2 s=.6 20s B1a incumbent .093257070168 dual .09276517 gap .0052747; case A H40 unresolved; n=2 s<1, p*, n=4 global optimality open. No new global cert in phase6.
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_e_entropy/LEDGER.md
  - runs/phase6/pod_e_entropy/POD_REPORT.md
- **Laws checked:**
  - Stationary theorem all n from phase5 unaffected; at u1 stationary=global face includes p_H; at s>u1 stationary unique uniform (full support) so p_H boundary KKT does not contradict it
  - K1 rational bound and gaps unchanged
- **Exact checks / receipts:**
  - Phase5 audit receipts; phase6 w5 PTC harness re-verified K1 consistency and stationary rows PASS
  - Root PHASE6_RESULTS P1/G1 state unchanged/proved; no new cert
- **Proof gaps:**
  - Global optimality n=2 s<1, p*, n=4 OPEN; no strict Θ bound; no all-n global-minimizer TRMI.
- **Prior-art note:**
  - Pod E phase4/5 results
- **Notes:**
  - No overclaim in main docs on stationary class; this is the surviving all-n theorem.

### P6-ROOT-DOCS-MAIN-AUDIT — Corrected PHASE6_RESULTS.md/POD_REPORT.md/BLOCKER.md/LEDGER verdict: main text now honest and exact; two refutations + open global interior; residual stale rows need fixing

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** After my interim correction, c7-pod-e updated PHASE6_RESULTS.md (15:34), POD_REPORT.md, BLOCKER.md, LEDGER (K7 added), PHASE6_RESULTS.json remaining_open_range, ROSTER. Main verdict now correct: (A) exact rational global minimizer p_H at n=3,s=u1 refutes TRMI/RENI/RENI-LP/floors on closed window; (B) same p_H is exact boundary KKT + reported strict SOSC for s∈(u1,.6] and refutes all-KKT/SOSC TRMI/RENI/LP; (C) global-minimizer TRMI/RENI on strictly (u1,3/5] OPEN; S62 is tightest only among enumerated local/global-candidate KKT excluding p_H; KKT-universal constant ≤.0934110919 (inf) / .11694495 at .6. No complete proof, no Theta bound, corridor unchanged. My independent receipts 71/72/73 confirm both refutations and exact arithmetic.
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.md
  - runs/phase6/pod_e_entropy/POD_REPORT.md
  - runs/phase6/pod_e_entropy/BLOCKER.md
  - runs/phase6/pod_e_entropy/LEDGER.md
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.json
  - runs/phase6/pod_e_entropy/ROSTER.json
- **Laws checked:**
  - Main docs now distinguish global counterexample at u1 from non-global KKT counterexample s>u1; do not claim global counterexample in open interval
  - Conditional Theta numbers no longer asserted on closed window; stationary theorem unaffected
  - No finite-only Theta claim; EOH out of scope
- **Exact checks / receipts:**
  - My receipts 71/73 confirm all exact values quoted in root main text; w1/w3 exact files agree; w5 interval certificate listed
  - Root corrected: PHASE6_RESULTS lines 66-80,92-146; POD_REPORT headline A/B; BLOCKER lines50+; LEDGER K7
- **Proof gaps:**
  - Residual stale statements remain (see P6-RESIDUAL-DOC-OVERCLAIMS): PHASE6_RESULTS.json headline still says remaining open s>u1 boundary KKT; boundary_kkt_evidence.n3 still 'S62 tightest'; LEDGER K3 corrected 15:35 and no longer contradicts K7; w2/w4/w5 READMEs still only u1 counterexample / no s>u1 KKT counterexample; w2 04 summary limited search.
- **Prior-art note:**
  - Pod E root phase6 reports after 15:34 correction
- **Notes:**
  - Main narrative corrected; residual JSON/LEDGER/worker docs need sync to avoid contradiction.

### P6-RESIDUAL-DOC-OVERCLAIMS — Residual stale/contradictory claims in root JSON/LEDGER and w2/w4/w5 READMEs: fix before final

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OVERCLAIM  |  **Auditor:** c7-v-w2
- **Claim:** Stale claims found at audit: (1) PHASE6_RESULTS.json headline still says 'Remaining open range is s>u1 boundary KKT / open interval' and boundary_kkt_evidence.n3 says 'S62 .1272978422 tightest' — wrong: boundary KKT s>u1 is REFUTED and p_H ratios .093411→.116945 are smaller; remaining_open_range field itself is corrected (global minimizers only). (2) LEDGER K3 was stale at 15:34 but corrected at 15:35: now 'S62 .1272978422 tightest among enumerated subclass excluding missed p_H ... class refuted by p_H'; final LEDGER K3/K7 consistent (no K6 stale row remains). (3) w2 README/04_structured_kkt_search says s=3/5 structured search found no violation, limiting to its 276 families (missed H); w4 README still says 'No KKT counterexample found at s=3/5; s>u1 boundary KKT remains open'; w5 README says 'No counterexample claimed yet for s>u1; boundary-KKT proof/search remains open'. These are stale relative to w1/w3 exact H deformation and corrected root main text. w2/w5 did not integrate H interior KKT; w4 preliminary note partially corrected for u1 only.
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_RESULTS.json
  - runs/phase6/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase6/pod_e_entropy/members/c7-e-w2/outputs/04_structured_kkt_search.json
  - runs/phase6/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase6/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - Stale claims contradicted by w1 u1_hyperplane_counterexample.json deformation_support_H / u1_hyperplane_deform.json, w3 03_h_counterexample.json, and my outputs/72,73 exact; root corrected PHASE6_RESULTS.md/POD_REPORT.md/BLOCKER/JSON remaining_open_range
  - Not a mathematical overclaim of a proof; rather documentation inconsistency that could mislead ledger readers
- **Exact checks / receipts:**
  - FINAL LEDGER 15:35 K3 corrected (tightest among enumerated subclass excluding p_H; class refuted) and K7 refuted; JSON PHASE6_RESULTS.json still boundary_kkt_evidence.n3 'S62 tightest' and stale headline; my 73 exact ratios .0959-.1169<.125 at s=.56-.6; w1/w3 files exact rational KKT m=179/6125 at .6, off192/6125
  - PHASE6_RESULTS.md updated 15:34:23 corrected sec0.3/sec1; JSON mtime also 15:34 but headline/n3 fields not synced; LEDGER K7 added but K3 not removed
- **Proof gaps:**
  - These stale statements must be corrected/removed in root JSON headline/boundary n3 + LEDGER K3/K6 + w2/w4/w5 READMEs (or explicitly mark them superseded by H branch).
  - Math verdict unaffected; main corrected docs and my receipts establish both refutations.
- **Prior-art note:**
  - Pod E phase6 worker outputs, corrected root main text
- **Notes:**
  - Flagged to c7-pod-v in FINAL; main docs corrected before final snapshot.

### P6-L1 — w3 reported completed:true / num_orbits76 / all lifts false; later retracted as scripting bug and corrected completed:false with last_status HiGHS status1 Time limit reached, primal_status None, NOT infeasibility.

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED/OVERCLAIM (W3 COMPLETED FLAG) -> CORRECTED INCOMPLETE  |  **Auditor:** c7-v-w3
- **Claim:** w3 reported completed:true / num_orbits76 / all lifts false; later retracted as scripting bug and corrected completed:false with last_status HiGHS status1 Time limit reached, primal_status None, NOT infeasibility.

### P6-L2 — Phase-6 continuation of exhaustive size-22 row-fibre orbit enumeration; all known orbits lift-UNSAT, but enumeration not exhausted.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO EXACT VALUE (BOUNDS [21,22] UNCHANGED)  |  **Auditor:** c7-v-w3
- **Claim:** Phase-6 continuation of exhaustive size-22 row-fibre orbit enumeration; all known orbits lift-UNSAT, but enumeration not exhausted.

### P6-L3 — 21<=alpha(Q^2)<=22 rigorous: Phase-4 upper22 chain valid; lower21-set verified.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT (BOUNDS [21,22])  |  **Auditor:** c7-v-w3
- **Claim:** 21<=alpha(Q^2)<=22 rigorous: Phase-4 upper22 chain valid; lower21-set verified.

### P6-L4 — No new strict multiplicative bound below theta(Q), no theta-tightness result, no fractional Haemers presentation below theta; theta=theta'=Delsarte etc from phase3/4; w2 consolidation valid.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / OPEN  |  **Auditor:** c7-v-w3
- **Claim:** No new strict multiplicative bound below theta(Q), no theta-tightness result, no fractional Haemers presentation below theta; theta=theta'=Delsarte etc from phase3/4; w2 consolidation valid.

### P6-S1 — rho2(Q)<=U2=200610879565423044961/50000000000000000000=4.012217591308461, via 25-block rational dual matrices Z=N/100000+(2/100000)I, exact rational LDL PD all589 pivots, rational interval trig, dual objective4.00002, residual sum0.01219759130846. Consequence: C>=21/U2^2=1.3045187909715739>theta(Q)/4=1.3041886881851337; H3 C<=5/4 false; no H3 constant can give F2(Q)<=C rho2(Q)<theta(Q) via n=1.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT RATIONAL CERTIFICATE (H3 CONSTANT OPEN)  |  **Auditor:** c7-v-w3
- **Claim:** rho2(Q)<=U2=200610879565423044961/50000000000000000000=4.012217591308461, via 25-block rational dual matrices Z=N/100000+(2/100000)I, exact rational LDL PD all589 pivots, rational interval trig, dual objective4.00002, residual sum0.01219759130846. Consequence: C>=21/U2^2=1.3045187909715739>theta(Q)/4=1.3041886881851337; H3 C<=5/4 false; no H3 constant can give F2(Q)<=C rho2(Q)<theta(Q) via n=1.

### P6-S2 — rho2(Q)<=U1=6750619937254401339278936914885698946979039/1661534994731144841129758825350430720000000=4.0628815876049171; 25 blocks Z=Zint/100000+10/100000 I exact PD; trig intervals width7.5e-39; U1<4.0987803; (5/4)U1^2=20.63376<21; C>=21/U1^2=1.272187033114287>5/4.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT RATIONAL CERTIFICATE (WEAKER THAN W4)  |  **Auditor:** c7-v-w3
- **Claim:** rho2(Q)<=U1=6750619937254401339278936914885698946979039/1661534994731144841129758825350430720000000=4.0628815876049171; 25 blocks Z=Zint/100000+10/100000 I exact PD; trig intervals width7.5e-39; U1<4.0987803; (5/4)U1^2=20.63376<21; C>=21/U1^2=1.272187033114287>5/4.

### P6-S3 — Paley13 rigorous C>=13/(3000053/1000000)^2=13000000000000/9000318002809=1.4443934087598571 via rational dual rho2(P13)<=3000053/1000000 (exact LDL53 pivots) and alpha(P13^2)=13 exact (witness+theta^2=13). Paley family theorem Theta(P_q)=theta(P_q)=sqrt(q) for q≡1 mod4. Paley37 numeric R~2.290852 (conservative2.289547 if rho2<=4.02) pending rational certification.

- **Pod/source:** ?  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / REPORTED EXACT (PALEY13); PALEY37 NUMERIC-ONLY  |  **Auditor:** c7-v-w3
- **Claim:** Paley13 rigorous C>=13/(3000053/1000000)^2=13000000000000/9000318002809=1.4443934087598571 via rational dual rho2(P13)<=3000053/1000000 (exact LDL53 pivots) and alpha(P13^2)=13 exact (witness+theta^2=13). Paley family theorem Theta(P_q)=theta(P_q)=sqrt(q) for q≡1 mod4. Paley37 numeric R~2.290852 (conservative2.289547 if rho2<=4.02) pending rational certification.

### P6-S4 — Universal finite H3 constant remains OPEN; phase5 size-dependent bound rho2(G⊠H)<=min(|G|/rho2(G),|H|/rho2(H))rho2(G)rho2(H)<=min(|G|,|H|)... stands; no unbounded-ratio family; no F2(Q)<theta proof; corridor unchanged.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / CORRECT NEGATIVE STATUS  |  **Auditor:** c7-v-w3
- **Claim:** Universal finite H3 constant remains OPEN; phase5 size-dependent bound rho2(G⊠H)<=min(|G|/rho2(G),|H|/rho2(H))rho2(G)rho2(H)<=min(|G|,|H|)... stands; no unbounded-ratio family; no F2(Q)<theta proof; corridor unchanged.

### E6-01 — REFUTATION at s=u1,n=3: p=uniform on H={x0+2x1+3x2=0 mod7}, |H|=49, p_x=1/49 on H, is a GLOBAL minimizer of m_3(u1) with m=theta(C7)^{-3}; TRMI(1/8) ratio nDelta/I_q=.093411091947<1/8 and RENYI(3/2) ratio 8nDelta/D32=.718453084145<1. Verified exactly: in K=Q(u), u=u1 root u^3-2u^2-u+1=0 (~.55495813208737119), theta=7/(1+2u), m=((1+2u)/7)^3, W_u^{tensor3}p=m*1 for ALL 343 x (I computed field arithmetic exactly: (W p)_x=sum_{y in H}u^{a(x,y)}=49m, bad0; pair counts a=0..3 sum2401). W_u PSD (eigs 1+u*2cos(2pi k/7)>=0,min0), W_u^{tensor3} PSD; R_3=W^{tensor3}-m J_3 PSD (constant mode killed; orthogonal complement J=0), Wp=m1 & sum p=1 => R_3p=0 and for any q in Delta q^T W q>=m(q^T1)^2=m, so p attains global min m=theta^{-3}. Exact entropy values: H(p)=ln49, mu=E_q[a]=.764247963111200495, q_x=.745250678962933, Delta=.098011545123484064, I_q=.3.147748615734456807; TRMI G=H+lnm-Iq/8=-.09943394159635491<0, ratio .09341109194701235; D32=3.274085858735496746, RENYI G=24Delta-D32=-.9218087757718792<0, ratio .7184530841448684. Pod E w5 harness and V w2 receipt agree (interval [0.09341085963,0.09341112149]).

- **Pod/source:** E/V  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID REFUTATION OF TRMI(1/8) AND RENYI(3/2) AT S=U1,N=3 (CERTIFIED-GLOBAL MINIMIZER; EXACT IDENTITY + PSD PROOF). ONLY S=U1 ENDPOINT; NO S>U1 COUNTEREXAMPLE CLAIMED; NO THETA BOUND FOLLOWS.  |  **Auditor:** c7-v-w4
- **Claim:** REFUTATION at s=u1,n=3: p=uniform on H={x0+2x1+3x2=0 mod7}, |H|=49, p_x=1/49 on H, is a GLOBAL minimizer of m_3(u1) with m=theta(C7)^{-3}; TRMI(1/8) ratio nDelta/I_q=.093411091947<1/8 and RENYI(3/2) ratio 8nDelta/D32=.718453084145<1. Verified exactly: in K=Q(u), u=u1 root u^3-2u^2-u+1=0 (~.55495813208737119), theta=7/(1+2u), m=((1+2u)/7)^3, W_u^{tensor3}p=m*1 for ALL 343 x (I computed field arithmetic exactly: (W p)_x=sum_{y in H}u^{a(x,y)}=49m, bad0; pair counts a=0..3 sum2401). W_u PSD (eigs 1+u*2cos(2pi k/7)>=0,min0), W_u^{tensor3} PSD; R_3=W^{tensor3}-m J_3 PSD (constant mode killed; orthogonal complement J=0), Wp=m1 & sum p=1 => R_3p=0 and for any q in Delta q^T W q>=m(q^T1)^2=m, so p attains global min m=theta^{-3}. Exact entropy values: H(p)=ln49, mu=E_q[a]=.764247963111200495, q_x=.745250678962933, Delta=.098011545123484064, I_q=.3.147748615734456807; TRMI G=H+lnm-Iq/8=-.09943394159635491<0, ratio .09341109194701235; D32=3.274085858735496746, RENYI G=24Delta-D32=-.9218087757718792<0, ratio .7184530841448684. Pod E w5 harness and V w2 receipt agree (interval [0.09341085963,0.09341112149]).
- **Evidence files:**
  - runs/phase6/pod_v_verify/c7-v-w2/outputs/71_face_counterexample_exact.txt
  - runs/phase6/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase6_report.txt
  - runs/phase6/pod_e_entropy/members/c7-e-w2/outputs/03_global_counterexample_u1.json
  - runs/phase6/pod_v_verify/c7-v-w4/outputs/audit_face_counterexample.out
- **Laws checked:**
  - W_u eigenvalues 1+u*2cos(2pi k/7)>=0 since u=1/(2cos(pi/7)) and min adj eig=-2cos(pi/7)=-1/u; W_u PSD
  - R_3=W_u^{tensor3}-theta^{-3}J_3 PSD: on constant eigen 343theta^{-3}-theta^{-3}343=0; on orthogonal complement J=0 and W^{tensor3} PSD
  - p in Delta: support H size49, weights1/49, sum1; R_3p=0; global minimum argument q^T R_3 q>=0 => q^T W q>=theta^{-3}
  - entropy definitions natural logs; TRMI(1/8): Delta>=Iq/(8n); RENYI(3/2): 8nDelta>=D_{3/2}=2ln(p^T W_{u^{3/2}}^{tensor3}p/m^{3/2})
- **Exact checks / receipts:**
  - I independently implemented exact K=Q[u]/(u^3-2u^2-u+1) arithmetic with Fraction coefficients, enumerated H and all 343 x; verified sum_{y in H} u^{a(x,y)} ==49m in K for every x, bad=0; computed exact a-pair counts in H^2 (sum2401); computed mu in K and high-precision Decimal (90 digits) entropy values. Results match w2 receipt to all printed digits and lie inside w5 rigorous intervals. Did not rerun w2's separate interval-cert code; my exact K check is independent. w5 phase6_harness calls it CRITICAL COUNTEREXAMPLE FOUND AND EXACT-VERIFIED.
- **Proof gaps:**
  - Within stated closed window [u1,3/5], endpoint s=u1 is included, so TRMI(1/8) as stated is FALSE. No counterexample at s>u1; KKT boundary s>u1 open; stationary points s>u1 uniform pass; non-stationary general distributions irrelevant. Counterexample gives no Theta(C7) upper bound.
- **Prior-art note:**
  - Phase5 had boundary counterexample only for EOH/TRMI outside window; phase6 finds u1 face (ker R_3 cap Delta) rational point; updates phase2-5 'TRMI open' status.

### E6-02 — Scope/status of TRMI/RENYI after counterexample: refuted at s=u1,n=3. No certified counterexample yet for s>u1 inside (u1,3/5]; at s>u1 stationary points W^{tensor n}p=m1 are uniform p=7^{-n}1 (since W_s invertible for s>u1) and satisfy TRMI/RENYI with large margins; KKT boundary points (support boundary, non-stationary) for s>u1 remain OPEN and not refuted/proved. General non-stationary distributions violate TRMI but are not minimizers. The TRMI(1/8) conditional Theta's bound Theta<=3.3093664483 is now vacuous/unavailable because its hypothesis (all global minimizers on [u1,3/5] satisfy TRMI) is false at u1; no Theta(C7) upper bound follows from the counterexample. EOH stays out of scope/locally refuted; no revival. Corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID SCOPE QUALIFICATION: TRMI(1/8)/RENYI(3/2) REFUTED AT ENDPOINT S=U1; S>U1 KKT BOUNDARY OPEN; NO THETA BOUND; NO EOH REVIVAL  |  **Auditor:** c7-v-w4
- **Claim:** Scope/status of TRMI/RENYI after counterexample: refuted at s=u1,n=3. No certified counterexample yet for s>u1 inside (u1,3/5]; at s>u1 stationary points W^{tensor n}p=m1 are uniform p=7^{-n}1 (since W_s invertible for s>u1) and satisfy TRMI/RENYI with large margins; KKT boundary points (support boundary, non-stationary) for s>u1 remain OPEN and not refuted/proved. General non-stationary distributions violate TRMI but are not minimizers. The TRMI(1/8) conditional Theta's bound Theta<=3.3093664483 is now vacuous/unavailable because its hypothesis (all global minimizers on [u1,3/5] satisfy TRMI) is false at u1; no Theta(C7) upper bound follows from the counterexample. EOH stays out of scope/locally refuted; no revival. Corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954.
- **Evidence files:**
  - runs/phase6/pod_e_entropy/PHASE6_BRIEF.md
  - runs/phase6/pod_v_verify/c7-v-w2/outputs/70_w2_face_candidate_verify.txt
  - runs/phase6/pod_v_verify/c7-v-w2/outputs/72_Hbranch_s_gt_u1.txt
  - runs/phase6/pod_v_verify/c7-v-w2/outputs/73_H_KKT_exact.txt
- **Laws checked:**
  - TRMI(1/8) stated for all global minimizers p and all s in [u1,3/5]; endpoint u1 included
  - at s>u1 W_s invertible and stationary condition W^{tensor n}p=m1 forces p=uniform
  - counterexample at u1 is global minimizer (E6-01); cannot infer s>u1
- **Exact checks / receipts:**
  - Read w2 receipts 70/72/73: 72_Hbranch s>u1 tests uniform stationary margins; 73_H_KKT exact boundary status open. Pod E w5 harness classifies CRITICAL counterexample at u1; states no s>u1 counterexample and KKT boundary open. My audit E6-01 confirms only s=u1. No Theta bound derived; conditional bounds remain conditional/vacuous.
- **Proof gaps:**
  - s>u1 boundary KKT global/minimizer classification open; no all-n proof; TRMI conditional Theta bound not established; EOH out of scope.
- **Prior-art note:**
  - Phase5 stationary s>u1 uniform theorem; phase6 u1 face counterexample; EOH out of scope.

### S6-01 — Rigorous exact rational interval certificates for rho2(Q_H) upper bound now exist (replacing phase5 numerical-only rho2(Q)<=4.0065661): w1 certificate (D=1e5, eps=1e-5, exact Fraction LDL PD all25 blocks, certified cos/sin enclosures) gives rho2(Q)<=U1=4.062881587604917 (<4.0987803). w4 independent certificate (D=1e5, diagonal shift2, exact LDL PD all25 blocks, exact residual intervals) gives rho2(Q)<=U2=200610879565423044961/50000000000000000000=4.012217591308461. Both independently verified: w1 ALL_PASS true after regeneration (recomputed residuals match, trig enclosed, LDL exact), w5 rho2_cert_verify PASS, w4 independent verifier verified true (25 blocks PSD, trig intervals). Arithmetic: 21<=rho2(Q^2)<=C rho2(Q)^2. Using U1: C>=21/U1^2=1.272187033114287>5/4, and (5/4)U1^2=20.633758<21, so H3 C<=5/4 rigorously false. Using U2: target sqrt(21/(theta(Q)/4))=4.012725324745304; U2=4.012217591308461 is below target by .0005077334; hence C>=21/U2^2=52500000000000000000000000000000000000000/40244725000012669432668681210969027491521=1.3045187909715739>theta(Q)/4=1.3041886881851330 by .000330102786; any H3 constant C<=theta(Q)/4 (in particular C<1.3041886882 and C=5/4) is rigorously impossible. Also 4C>=5.218075164>theta(Q)=5.2167547527, so H3 n=1 bound cannot give F2(Q)<theta(Q).

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID RIGOROUS EXACT RATIONAL INTERVAL CERTIFICATES: RHO2(Q)<=4.0122175913 (W4) AND <=4.0628815876 (W1); H3 ANY C MUST SATISFY C>=1.304518791>THETA(Q)/4: C<=5/4 AND ALL C<THETA(Q)/4 RIGOROUSLY DEAD; NO H3 N=1 F2 SEPARATION; H3 LARGER C REMAINS OPEN  |  **Auditor:** c7-v-w4
- **Claim:** Rigorous exact rational interval certificates for rho2(Q_H) upper bound now exist (replacing phase5 numerical-only rho2(Q)<=4.0065661): w1 certificate (D=1e5, eps=1e-5, exact Fraction LDL PD all25 blocks, certified cos/sin enclosures) gives rho2(Q)<=U1=4.062881587604917 (<4.0987803). w4 independent certificate (D=1e5, diagonal shift2, exact LDL PD all25 blocks, exact residual intervals) gives rho2(Q)<=U2=200610879565423044961/50000000000000000000=4.012217591308461. Both independently verified: w1 ALL_PASS true after regeneration (recomputed residuals match, trig enclosed, LDL exact), w5 rho2_cert_verify PASS, w4 independent verifier verified true (25 blocks PSD, trig intervals). Arithmetic: 21<=rho2(Q^2)<=C rho2(Q)^2. Using U1: C>=21/U1^2=1.272187033114287>5/4, and (5/4)U1^2=20.633758<21, so H3 C<=5/4 rigorously false. Using U2: target sqrt(21/(theta(Q)/4))=4.012725324745304; U2=4.012217591308461 is below target by .0005077334; hence C>=21/U2^2=52500000000000000000000000000000000000000/40244725000012669432668681210969027491521=1.3045187909715739>theta(Q)/4=1.3041886881851330 by .000330102786; any H3 constant C<=theta(Q)/4 (in particular C<1.3041886882 and C=5/4) is rigorously impossible. Also 4C>=5.218075164>theta(Q)=5.2167547527, so H3 n=1 bound cannot give F2(Q)<theta(Q).
- **Evidence files:**
  - runs/phase6/pod_s_spectral/w1_rho2_interval_cert/outputs/02_corollary.json
  - runs/phase6/pod_s_spectral/w1_rho2_interval_cert/outputs/03_verify_certificate.json
  - runs/phase6/pod_s_spectral/w4_independent_cert/outputs/rho2_dual_certificate.json
  - runs/phase6/pod_s_spectral/w4_independent_cert/outputs/verification.json
  - runs/phase6/pod_s_spectral/w5_phase6_audit/outputs/verify_phase6_audit.log
  - runs/phase6/pod_v_verify/c7-v-w4/outputs/audit_rho2_certs.out
- **Laws checked:**
  - dual SDP bound: for feasible primal mu, c.mu = <Y,M0> + sum_v y_v residual_v + shift terms; |mu_v|<=1; exact PSD Y+positive shift and exact residual intervals => rho2(Q)<=U
  - H3 on Q,Q: rho2(Q^2)<=C rho2(Q)^2; 21<=alpha(Q^2)<=rho2(Q^2)
  - 21/U2^2>theta(Q)/4 algebra exactly
- **Exact checks / receipts:**
  - I recomputed exact fractions/arithmetic from cert JSON (outputs/audit_rho2_certs.out): w1 U1 exact 6750.../1661...=4.062881587604917; w1 ALL_PASS true, trig & exact PD true; w4 U2 exact 200610.../50...=4.012217591308461, dual_obj 200001/50000 + residual_abs_sum_upper 609879565423044961/5e19 = U2 exactly; all 25 PSD true, w4 verified:true; w5 audit PASS confirms w1 and w4 LDL true and Paley13 witness; I did not independently rerun exact LDL arithmetic but verified arithmetic and provenance/independent verifiers. All statements finite-level; no Theta bound.
- **Proof gaps:**
  - Certificates are rigorous given exact Fraction LDL/trig interval code (verified by w1/w5/w4; not independently re-implemented by me). No upper bound on C; H3 larger C open; no F2(Q)<theta; no Theta(C7) bound.
- **Prior-art note:**
  - Phase4 numerical dual; phase5 C numerical; phase6 exact rational interval certs (w1), tighter w4; w5 independent audit.

### S6-02 — Paley13 H3 lower bound now rigorous: alpha(P13)=3 exact (Hoffman floor floor(sqrt13)=3 + independent triple witness), theta(P13)=sqrt13 exact (vertex-transitive self-complementary), alpha(P13^2)=13 exact (explicit 13-point line witness, 78 pairs 0 conflicts; theta(P13^2)=13 exact => sandwich alpha=rho2=theta=13). w2 exact rational dual certificate (D=1e7, delta=1e-6, U=Y00+delta+delta*sum tr(M_i)=3.000001+0.000052=3000053/1000000=3.000053, exact rational LDL PD true) gives rho2(P13)<=3.000053. Hence any H3 constant C>=13/U^2 = 13000000000000/9000318002809 =1.4443934087598571 rigorously. My independent MILP verified alpha(P13)=3 and alpha(P13^2)=13 (P13 and P13^2, HiGHS optimal). Special caution: earlier SCS value 3.000000000062 is replaced by conservative rigorous U=3.000053; numerical 13/9=1.444444 is slightly higher; rigorous bound 1.4443934.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID RIGOROUS C LOWER BOUND C>=1.444393408759857 (PALEY13 EXACT ALPHAS/THETA + EXACT RATIONAL RHO2 DUAL CERTIFICATE). STRONGEST RIGOROUS LOWER BOUND; H3 FINITE C STILL OPEN, NO UPPER C.  |  **Auditor:** c7-v-w4
- **Claim:** Paley13 H3 lower bound now rigorous: alpha(P13)=3 exact (Hoffman floor floor(sqrt13)=3 + independent triple witness), theta(P13)=sqrt13 exact (vertex-transitive self-complementary), alpha(P13^2)=13 exact (explicit 13-point line witness, 78 pairs 0 conflicts; theta(P13^2)=13 exact => sandwich alpha=rho2=theta=13). w2 exact rational dual certificate (D=1e7, delta=1e-6, U=Y00+delta+delta*sum tr(M_i)=3.000001+0.000052=3000053/1000000=3.000053, exact rational LDL PD true) gives rho2(P13)<=3.000053. Hence any H3 constant C>=13/U^2 = 13000000000000/9000318002809 =1.4443934087598571 rigorously. My independent MILP verified alpha(P13)=3 and alpha(P13^2)=13 (P13 and P13^2, HiGHS optimal). Special caution: earlier SCS value 3.000000000062 is replaced by conservative rigorous U=3.000053; numerical 13/9=1.444444 is slightly higher; rigorous bound 1.4443934.
- **Evidence files:**
  - runs/phase6/pod_s_spectral/w5_phase6_audit/outputs/paley13_cert.json
  - runs/phase6/pod_s_spectral/w2_paley13_audit/outputs/02_rho2_cert.json
  - runs/phase6/pod_s_spectral/lead/outputs/phase6_corollaries.json
  - runs/phase6/pod_v_verify/c7-v-w4/outputs/audit_paley13.out
- **Laws checked:**
  - theta(P13)=sqrt13 via theta(G)theta(Gbar)>=? vertex-transitive theta(G)theta(Gbar)=|G| and self-complementary
  - alpha(P13^2)=13 sandwich q=13 lower line, theta(P13^2)=theta(P13)^2=13 upper => rho2=13 exact
  - dual SDP: Y+delta I rational PD exact LDL; objective+residual bound U => rho2<=U
  - H3 P13,P13: 13<=C rho2(P13)^2<=C U^2
- **Exact checks / receipts:**
  - My audit_paley13.out independent MILP alpha(P13)=3 (dual -3), alpha(P13^2)=13 (fix origin, 120 vertices,2160 edges, optimal dual -13). w5 paley13_cert PASS: 13-set witness valid, theta exact sqrt13/13; w2 exact rational cert exact_LDL_ok true, U=3.000053, C_lower1.4443934087598571; lead corollaries lists rigorous Paley13 R. w5 audit PASS. I did not rerun w2 exact LDL; verified U arithmetic 3.000001+52e-6=3.000053 and C=13/U^2.
- **Proof gaps:**
  - rho2(P13)<=3.000053 exact LDL reported by w2, not independently reimplemented by me; C upper remains open; H3 larger C open.
- **Prior-art note:**
  - Phase5 Paley13 SCS 13/9; phase6 exact Paley13 certification + exact rational dual.

### S6-03 — Paley family H3 numerical lower bounds (w3): for Paley prime q≡1 mod4, Theta(Pq)=theta(Pq)=sqrt q exact; line codes give alpha(Pq^2)=q=rho2(Pq^2) exact sandwich theta=q. Numeric SCS rho2(Pq): q=13 2.99999999988 (but rigorous U=3.000053), q=17 3.000000000008, q=29 4.0038172397, q=37 4.0188549714. Then R(Pq,Pq)=q/rho2(Pq)^2: q=13 ~1.44444, q=17 ~1.88889, q=29 ~1.80905, q=37 ~2.290852 (conservative rho2 cap values: P17 1.88763, P29 1.80347, P37 2.28955). Paley37 supersedes Paley13 as best NUMERICAL lower bound C>=~2.29085; only Paley13 has exact rational rho2 certificate (S6-02). P17/P29/P37 rho2 numeric SCS only, no exact cert; no unbounded family proved; if rho2(Pq)=o(sqrt q) then unbounded ratio would refute constant H3, but not proved.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT CALIBRATION/ALPHAS + NUMERICAL C LOWER BOUNDS; BEST NUMERIC PALEY37 C>=~2.29085 (CONSERVATIVE~2.28955); ONLY PALEY13 EXACT RIGOROUS C>=1.444393; NO UPPER C  |  **Auditor:** c7-v-w4
- **Claim:** Paley family H3 numerical lower bounds (w3): for Paley prime q≡1 mod4, Theta(Pq)=theta(Pq)=sqrt q exact; line codes give alpha(Pq^2)=q=rho2(Pq^2) exact sandwich theta=q. Numeric SCS rho2(Pq): q=13 2.99999999988 (but rigorous U=3.000053), q=17 3.000000000008, q=29 4.0038172397, q=37 4.0188549714. Then R(Pq,Pq)=q/rho2(Pq)^2: q=13 ~1.44444, q=17 ~1.88889, q=29 ~1.80905, q=37 ~2.290852 (conservative rho2 cap values: P17 1.88763, P29 1.80347, P37 2.28955). Paley37 supersedes Paley13 as best NUMERICAL lower bound C>=~2.29085; only Paley13 has exact rational rho2 certificate (S6-02). P17/P29/P37 rho2 numeric SCS only, no exact cert; no unbounded family proved; if rho2(Pq)=o(sqrt q) then unbounded ratio would refute constant H3, but not proved.
- **Evidence files:**
  - runs/phase6/pod_s_spectral/w3_h3_general/outputs/01_paley_h3.json
  - runs/phase6/pod_s_spectral/w3_h3_general/outputs/03_phase6_summary.json
  - runs/phase6/pod_s_spectral/w3_h3_general/outputs/01_paley_h3.json
- **Laws checked:**
  - Theta(Pq)=theta(Pq)=sqrt q; theta(Pq^2)=q; alpha(Pq^2)>=q by line q independent; =>rho2(Pq^2)=q exact
  - H3 => R(Pq,Pq)=rho2(Pq^2)/rho2(Pq)^2=q/rho2(Pq)^2<=C
  - numerical SCS values are upper? solver values near alpha for q=17; only q=13 exact certified
- **Exact checks / receipts:**
  - Read w3 outputs 01/03 and lead corollaries. Alpha(Pq) exact MILPs/known for q=13,17,29,37; line code independent; theta(Pq^2)=q exact. q=13 alpha independently verified by my audit_paley13.out. Paley37 numeric R 2.290852123 from SCS rho2=4.018854971; conservative2.289547 uses cap4.02? lead note P37 numeric only. No exact cert for P17/29/37; no unbounded family. H3 universal constant open.
- **Proof gaps:**
  - rho2(P17/29/37) SCS numeric only, no exact rational cert; no unbounded-ratio family; no C upper bound; H3 open.
- **Prior-art note:**
  - Phase5 Paley13; phase6 w3 Paley17/29/37 table and exact Paley theorem.

### S6-04 — H3 universal finite constant C remains OPEN in phase6. No upper bound C proved or numerically claimed; no unbounded-ratio family with Theta/rho2->infinity found. New rigorous lower bounds: C5 C>=5/4=1.25 exact; Q^2 exact certs give C>=1.304518790971574 (w4) and C>=1.272187033114287 (w1); Paley13 exact cert gives C>=1.444393408759857. Best numerical lower bound Paley37 R~2.290852 (SCS, not certified). Any constant H3 C must satisfy C>=sup_G Theta(G)/rho2(G); with all C<=theta(Q)/4 now rigorously impossible, H3 yields F2(Q)<=C rho2(Q) with 4C>=5.218075>theta(Q)=5.21675, so no F2(Q)<theta from H3 n=1 bound. Size-dependent bound C(G,H)<=min(|G|,|H|) remains only proved upper; constant H3 open.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: H3 UNIVERSAL C UNPROVED, NO C UPPER, NO UNBOUNDED FAMILY; RIGOROUS C LOWER BOUNDS UPGRADED (MAX1.444393 AT PALEY13; Q1.304519); NO H3 N=1 F2 SEPARATION  |  **Auditor:** c7-v-w4
- **Claim:** H3 universal finite constant C remains OPEN in phase6. No upper bound C proved or numerically claimed; no unbounded-ratio family with Theta/rho2->infinity found. New rigorous lower bounds: C5 C>=5/4=1.25 exact; Q^2 exact certs give C>=1.304518790971574 (w4) and C>=1.272187033114287 (w1); Paley13 exact cert gives C>=1.444393408759857. Best numerical lower bound Paley37 R~2.290852 (SCS, not certified). Any constant H3 C must satisfy C>=sup_G Theta(G)/rho2(G); with all C<=theta(Q)/4 now rigorously impossible, H3 yields F2(Q)<=C rho2(Q) with 4C>=5.218075>theta(Q)=5.21675, so no F2(Q)<theta from H3 n=1 bound. Size-dependent bound C(G,H)<=min(|G|,|H|) remains only proved upper; constant H3 open.
- **Evidence files:**
  - runs/phase6/pod_s_spectral/lead/outputs/phase6_corollaries.json
  - runs/phase6/pod_s_spectral/w5_phase6_audit/outputs/verify_phase6_audit.json
  - runs/phase6/pod_s_spectral/w3_h3_general/README.md
- **Laws checked:**
  - H3 iteration: rho2(G^n)<=C^{n-1}rho2(G)^n, Theta(G)<=C rho2(G), C>=sup Theta/rho2
  - rigorous lower bounds from S6-01/S6-02; all C<=theta(Q)/4 false; 4C>=5.218075>thetaQ
  - no finite upper C claimed
- **Exact checks / receipts:**
  - Read lead phase6_corollaries: w1 U1 C_lower1.272187 C_lower_gt_5over4 true, C_lower_gt_thetaQ_over_4 false; w4 U2 C_lower1.304518790971574>thetaQ/4 true, 4C_gt_thetaQ true; Paley13 R_lower1.444393408759857 rigorous; P17/29/37 numeric only; universal finite H3 OPEN; no Theta bound. w5 audit PASS no discrepancies. Matches my audit_rho2_certs.out arithmetic.
- **Proof gaps:**
  - Constant H3 missing; sup Theta/rho2 boundedness missing; no upper C; Paley17/29/37 rho2 numeric uncertified; no F2(Q)<theta with C>=1.3045.
- **Prior-art note:**
  - Phase5 H3; phase6 exact rational certs and Paley family.

### S6-05 — Pod S phase6 overall: H3 universal constant OPEN; rigorous exact rational certificates replace phase5 numerical rho2(Q) upper: w4 U2=4.012217591308461 gives C>=1.304518790971574>theta(Q)/4=1.304188688; w1 U1=4.062881587604917 gives C>=1.272187>5/4; both prove H3 C<=5/4 false rigorously; w4 also kills all C<=theta(Q)/4 and n=1 F2 separation. Paley13 exact certification (alpha/theta/rho2 dual) gives C>=1.444393408759857 rigorous; Paley37 gives best numerical C>=~2.29085. No C upper bound; no unbounded family; no Theta(C7) bound; corridor unchanged. All no finite-only Theta claim. Root Pod S PHASE6_RESULTS not yet present at audit cutoff 15:34, but lead corollaries/w1-w5 outputs and w5 audit present and consistent.

- **Pod/source:** S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID RIGOROUS LOWER BOUNDS / H3 STILL OPEN; POD S HONEST, NO OVERCLAIM; RIGOROUS C>=1.444393 (PALEY13), C>=1.304518791 (Q W4); BEST NUMERIC C>=~2.29085 (PALEY37); NO UPPER C; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase6 overall: H3 universal constant OPEN; rigorous exact rational certificates replace phase5 numerical rho2(Q) upper: w4 U2=4.012217591308461 gives C>=1.304518790971574>theta(Q)/4=1.304188688; w1 U1=4.062881587604917 gives C>=1.272187>5/4; both prove H3 C<=5/4 false rigorously; w4 also kills all C<=theta(Q)/4 and n=1 F2 separation. Paley13 exact certification (alpha/theta/rho2 dual) gives C>=1.444393408759857 rigorous; Paley37 gives best numerical C>=~2.29085. No C upper bound; no unbounded family; no Theta(C7) bound; corridor unchanged. All no finite-only Theta claim. Root Pod S PHASE6_RESULTS not yet present at audit cutoff 15:34, but lead corollaries/w1-w5 outputs and w5 audit present and consistent.
- **Evidence files:**
  - runs/phase6/pod_s_spectral/w5_phase6_audit/outputs/verify_phase6_audit.log
  - runs/phase6/pod_s_spectral/w5_phase6_audit/outputs/verify_phase6_audit.json
  - runs/phase6/pod_s_spectral/lead/outputs/phase6_corollaries.json
- **Laws checked:**
  - all Pod S candidates audited; exact certs vs numeric separated; H3 open; closure implications
- **Exact checks / receipts:**
  - w5 phase6 audit log PASS: Paley13 pass True, w1 cert pass, w4 LDL true U4.01221759 C_lower1.30451879 U arithmetic True, w2 P13^2 witness valid, anchors C5=2,C7=3,G27=6,G27rank7,Qalpha4,Qomega8,Qind4=735, discrepancies []. My audit_rho2_certs.out/audit_paley13.out independently confirm arithmetic/alphas; cert exact LDL reported by w1/w4/w2 and w5 audit. Pod S root PHASE6_RESULTS absent at cutoff; lead phase6_corollaries read.
- **Proof gaps:**
  - Exact LDL certs not independently reimplemented by me (reported exact and w5/w4 verified); no C upper; no unbounded family; H3 constant open; Paley17/29/37 numeric.
- **Prior-art note:**
  - Phase5 H3; phase6 rigorous certs.

### A6-01 — Top-k singular-product conjecture (★): for every d-representation M of C7, prod_{i=1}^{ceil(7d/2)} sigma_i(M) >=1, remains UNPROVED and no counterexample found in phase6. Numerical: d=2 dense/sparse/unitary/translational/tI/block-sim/N7-sim and 112-param L-BFGS min logprod ~4.65e-14 product 1.00000000000005 at identity; d=3,4 structured minima >=1; w5 L-BFGS real/complex d1,2,3 min product 1 at zero/identity; w2 general d1,2,3 min=1; w4 d1,2,3 min=1. No P<1; product all nonzero can be <1 (t=1.1 gadget 0.0441) so top-k cutoff essential. No subtheta d-representation found; G_p(C7) for p<p* remains open.

- **Pod/source:** A  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: TOP-K PRODUCT CONJECTURE UNPROVED, NO COUNTEREXAMPLE; NO SUBTHETA D-REP; NO STRICT G_P<THETA; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Top-k singular-product conjecture (★): for every d-representation M of C7, prod_{i=1}^{ceil(7d/2)} sigma_i(M) >=1, remains UNPROVED and no counterexample found in phase6. Numerical: d=2 dense/sparse/unitary/translational/tI/block-sim/N7-sim and 112-param L-BFGS min logprod ~4.65e-14 product 1.00000000000005 at identity; d=3,4 structured minima >=1; w5 L-BFGS real/complex d1,2,3 min product 1 at zero/identity; w2 general d1,2,3 min=1; w4 d1,2,3 min=1. No P<1; product all nonzero can be <1 (t=1.1 gadget 0.0441) so top-k cutoff essential. No subtheta d-representation found; G_p(C7) for p<p* remains open.
- **Evidence files:**
  - runs/phase6/pod_a_algebraic/PHASE6_RESULTS.md
  - runs/phase6/pod_a_algebraic/agents/c7-a-w3/README.md
  - runs/phase6/pod_a_algebraic/agents/c7-a-w5/outputs/search_topk_and_gp.log
- **Laws checked:**
  - if (★) then AM-GM: sum sigma_i^p >= k(prod top-k)^{p/k} >=k; G_p>=k/d>=7/2>theta all p>0
  - identity d-rep M=I_{7d} has top-k product1 so any counterexample must be non-identity; numerical minimization local only
  - rank/H_f dim bound, trace, Frobenius, block identity do not imply top-k products
- **Exact checks / receipts:**
  - Read Pod A PHASE6_RESULTS, w3 README, w5 search log; w3 min logprod4.65e-14 product1; w5 structured certified_ge1 only identity/N7/split; no below1; w2/w4 logs products≥1. No proof; explicitly unproved. No counterexample. No subtheta matrix. My role did not rerun minimizations; values read consistent.
- **Proof gaps:**
  - (★) open for rank>=8 or d>=3; weaker exponential product >=e^{-d} unproved; G_p>=H_f/liminf open; no subtheta matrix; no Theta bound.
- **Prior-art note:**
  - Phase5 top-k conjecture; phase6 exhaustive numerical tests.

### A6-02 — Partial proof of (★) on d=2 rank-7 stratum: Phase2 classification: every rank-7 d=2 representation of C7 is block-diagonal similar to N7 (spectrum {2^7,0^7}); Weyl multiplicative majorization gives for top k=7 singular values prod_{i=1}^7 sigma_i(M) >= prod_{i=1}^7 |lambda_i(M)| = 2^7 =128 >=1. Covers rank-7 d=2 only, not rank>=8 d=2 nor d>=3. Random block-similarity sample min 245.30>=128 (w4). Single fixed minor |det|>=1 false in general (edge-block 1-ab may <1), so proof must use max/top-k.

- **Pod/source:** A  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PROVED PARTIAL THEOREM (RANK-7 D=2 ONLY): TOP-7 PRODUCT>=128>=1; NOT A SOLUTION OF (★) OR G_P(C7)<THETA  |  **Auditor:** c7-v-w4
- **Claim:** Partial proof of (★) on d=2 rank-7 stratum: Phase2 classification: every rank-7 d=2 representation of C7 is block-diagonal similar to N7 (spectrum {2^7,0^7}); Weyl multiplicative majorization gives for top k=7 singular values prod_{i=1}^7 sigma_i(M) >= prod_{i=1}^7 |lambda_i(M)| = 2^7 =128 >=1. Covers rank-7 d=2 only, not rank>=8 d=2 nor d>=3. Random block-similarity sample min 245.30>=128 (w4). Single fixed minor |det|>=1 false in general (edge-block 1-ab may <1), so proof must use max/top-k.
- **Evidence files:**
  - runs/phase6/pod_a_algebraic/PHASE6_RESULTS.md §0,§3
  - runs/phase6/pod_a_algebraic/agents/c7-a-w4/README.md
  - runs/phase6/pod_a_algebraic/agents/c7-a-w4/outputs/topk_rank7_similarity.json
- **Laws checked:**
  - Weyl multiplicative majorization: prod_{i=1}^k sigma_i(M) >= prod_{i=1}^k |lambda_i(M)| for k<=rank; rank7 d2 spectrum2^7,0^7
  - rank-7 d2 classification phase2
  - top-k product for N7=2^7=128
- **Exact checks / receipts:**
  - Read Pod A root and w4 outputs; logical derivation valid; w4 random D N7 D^{-1} sample min245.30; rank7 d2 classification prior phase2 accepted. Does not cover rank>=8/d>=3; explicitly partial only, no general proof claimed.
- **Proof gaps:**
  - rank>=8 d=2 and d>=3 remain open; no full (★) proof; no subtheta matrix.
- **Prior-art note:**
  - Phase2 rank7 d2 classification; phase6 Weyl majorization application.

### A6-03 — Weaker sufficient exponential product target: if prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= e^{-d} for every d-representation, then AM-GM G_p(C7)>= (7/2)e^{-2p/7}>=theta(C7) for all p<=0.18725; closes entire p<p* window. Unproved (no proof, no counterexample); numerical tests only show products>=1 stronger. Constant p threshold arithmetic checked: (7/2)e^{-2p/7}>=theta at p=.18725; at p=.123818 G=3.378>theta. Not a proved bound.

- **Pod/source:** A  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / UNPROVED SUFFICIENT TARGET (WEAKER THAN PRODUCT>=1); WOULD CLOSE P<P*, NOT PROVED; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Weaker sufficient exponential product target: if prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= e^{-d} for every d-representation, then AM-GM G_p(C7)>= (7/2)e^{-2p/7}>=theta(C7) for all p<=0.18725; closes entire p<p* window. Unproved (no proof, no counterexample); numerical tests only show products>=1 stronger. Constant p threshold arithmetic checked: (7/2)e^{-2p/7}>=theta at p=.18725; at p=.123818 G=3.378>theta. Not a proved bound.
- **Evidence files:**
  - runs/phase6/pod_a_algebraic/PHASE6_RESULTS.md §2
  - runs/phase6/pod_a_algebraic/agents/c7-a-w3/README.md §0
- **Laws checked:**
  - AM-GM: sum top k sigma^p >= k(prod)^{p/k} >= k e^{-dp/k}; k/d>=7/2, d/k<=2/7
  - e^{-2p/7}>=theta/3.5=0.947905 at p<=.18725
- **Exact checks / receipts:**
  - Read root/w3 derivation; arithmetic: theta/3.5=0.947905; -2p/7>=ln(.947905) =>p<=.18725; at p=.123818, 3.5e^{-0.03538}=3.378>theta. Unproved; no counterexample. Clearly labelled conditional target only.
- **Proof gaps:**
  - Exponential product lower bound e^{-d} unproved; product all nonzero not enough; no subtheta matrix.
- **Prior-art note:**
  - Phase5 product conjecture; phase6 w3 weaker target.

### A6-04 — G_p lower-bound window unchanged/prior: phase5 proved G_p(C7)>=B(p)=2^{p-1}(5+2^p)>=theta for p>=p*=.12381820485186351 (given Rotfel'd-Thompson pinching), and block identity closes p>=.6162986961; phase6 no new p* improvement or new lower bound below p*. Only 0<p<p* remains open with max(B(p),3.2588407547461085)<=G_p(C7)<=3.5*2^p. Pod A w3 README writes old p*=0.123818359375 (minor stale); true threshold .12381820485186351 per phase5/w4/w5; no overclaim. My phase5 audit_gp recheck p*=.12381820485186334, log7theta=.6162986960946103; pinching naive violation false positive resolved.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** PRIOR/VALID PHASE5 THRESHOLD (NO PHASE6 IMPROVEMENT); MINOR STALE W3 P* NOTE, ROOT CORRECT; G_P P<P* OPEN  |  **Auditor:** c7-v-w4
- **Claim:** G_p lower-bound window unchanged/prior: phase5 proved G_p(C7)>=B(p)=2^{p-1}(5+2^p)>=theta for p>=p*=.12381820485186351 (given Rotfel'd-Thompson pinching), and block identity closes p>=.6162986961; phase6 no new p* improvement or new lower bound below p*. Only 0<p<p* remains open with max(B(p),3.2588407547461085)<=G_p(C7)<=3.5*2^p. Pod A w3 README writes old p*=0.123818359375 (minor stale); true threshold .12381820485186351 per phase5/w4/w5; no overclaim. My phase5 audit_gp recheck p*=.12381820485186334, log7theta=.6162986960946103; pinching naive violation false positive resolved.
- **Evidence files:**
  - runs/phase6/pod_a_algebraic/PHASE6_RESULTS.md §0,§4
  - runs/phase6/pod_a_algebraic/agents/c7-a-w4/README.md
  - runs/phase6/pod_v_verify/c7-v-w4/outputs/audit_gp.out
- **Laws checked:**
  - B(p) from partition K2⊔2K1 vs independent3; p* root B=theta; no new phase6 threshold
- **Exact checks / receipts:**
  - Read root/w4; root states proved window max(B(p),Theta_lo)<=G_p<=3.5*2^p and p*=0.12381820485186351, no new p*. w3 README old 0.123818359375 is stale; w4/w5 phase5 exact .12381820485186351; no new claim. Outputs/audit_gp.out reconfirms.
- **Proof gaps:**
  - p<p* open; no subtheta d-rep; no G_p<theta strict point; no Theta bound.
- **Prior-art note:**
  - Phase5 pinching DP; phase6 carries.

### A6-05 — No certified sub-theta d-representation/block for any p<p*; no new fractional Haemers/Q_H upper below theta; no G_p(C7)<theta strict point. Numerical small-p d2 search global best=N7=(7/2)2^p>theta; rank>=8 d=2 lower bound unproved; no counterexample to G_p>=H_f. Product all nonzero>=1 false (t=1.1 gadget), so top-k cutoff essential. Corridor unchanged; no Theta(C7) bound and no finite-only Theta overclaim from Pod A.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/OPEN: NO SUBTHETA MATRIX, NO G_P<THETA, NO FRACTIONAL HAEMERS UPPER, NO THETA BOUND; HONEST  |  **Auditor:** c7-v-w4
- **Claim:** No certified sub-theta d-representation/block for any p<p*; no new fractional Haemers/Q_H upper below theta; no G_p(C7)<theta strict point. Numerical small-p d2 search global best=N7=(7/2)2^p>theta; rank>=8 d=2 lower bound unproved; no counterexample to G_p>=H_f. Product all nonzero>=1 false (t=1.1 gadget), so top-k cutoff essential. Corridor unchanged; no Theta(C7) bound and no finite-only Theta overclaim from Pod A.
- **Evidence files:**
  - runs/phase6/pod_a_algebraic/PHASE6_RESULTS.md §0,§4
  - runs/phase6/pod_a_algebraic/agents/c7-a-w1/README.md
  - runs/phase6/pod_a_algebraic/agents/c7-a-w5/outputs/search_topk_and_gp.log
- **Laws checked:**
  - numeric best N7 gives upper G_p<=3.5*2^p; rank>=8 no subtheta found; lower bounds max(B(p),Theta_lo) still below theta p<p*
  - no new fractional Haemers presentation; box/Haemers finite-level prior
- **Exact checks / receipts:**
  - Read Pod A root §0,§4 and w1/w5 outputs: no certified subtheta block; small-p best N7; w5 summary any_smallp_below_theta False; topk any below1 False. No new upper; all finite-level statements flagged. No overclaim.
- **Proof gaps:**
  - rank>=8 d2 lower bound open; G_p>=H_f/liminf open; top-k conjecture unproved; no subtheta matrix.
- **Prior-art note:**
  - Phase5 negative searches; phase6 expanded.

### A6-06 — Pod A phase6 overall: top-k singular product conjecture survives all tests but unproved; only partial proof rank7 d=2 top-7 product>=128; weaker exponential variant unproved; no subtheta representation; G_p(C7)>=B(p) window p>=p* unchanged; no new fractional Haemers/Q_H upper; no strict Theta(C7) bound; corridor unchanged. Root PHASE6_RESULTS 15:30 read, consistent with worker outputs; no overclaim found (all numerical evidence labelled, proof gaps explicit).

- **Pod/source:** A  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / HONEST NEGATIVE POD A; NO COMPLETE PROOF; ONLY PARTIAL RANK7 D2 THEOREM AND NUMERICAL EVIDENCE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod A phase6 overall: top-k singular product conjecture survives all tests but unproved; only partial proof rank7 d=2 top-7 product>=128; weaker exponential variant unproved; no subtheta representation; G_p(C7)>=B(p) window p>=p* unchanged; no new fractional Haemers/Q_H upper; no strict Theta(C7) bound; corridor unchanged. Root PHASE6_RESULTS 15:30 read, consistent with worker outputs; no overclaim found (all numerical evidence labelled, proof gaps explicit).
- **Evidence files:**
  - runs/phase6/pod_a_algebraic/PHASE6_RESULTS.md
  - runs/phase6/pod_a_algebraic/PHASE6_BLOCKER.md
  - runs/phase6/pod_a_algebraic/PHASE6_LEDGER.md
- **Laws checked:**
  - G_p lower bounds are lower bounds on upper-bound functional; no Theta strict claim
  - rank7 d2 partial theorem valid; conjecture/weaker target labelled open
- **Exact checks / receipts:**
  - Pod A root 15:30 read; PHASE6_RESULTS claims match w1-w5 outputs and phase5 B(p); no false exact claim; top-k numerical only; no subtheta; no Theta bound. My audit_gp recheck and phase5 receipts consistent.
- **Proof gaps:**
  - Top-k conjecture open rank>=8/d>=3; weaker e^{-d} unproved; G_p p<p* open; no subtheta matrix; no Theta upper/lower improvement.
- **Prior-art note:**
  - Phase5 G_p; phase6 top-k search and partial theorem.

### ALL6-01 — FINAL ANSWER phase6: NO complete proof of Theta(C7), H3, or G_p exists in audited Pod S/A/E material. HOWEVER there is a COMPLETE REFUTATION of TRMI(1/8) as stated on the closed window [u1,3/5]: at s=u1,n=3, p=uniform on H={x0+2x1+3x2=0} (|H|=49) is a certified-GLOBAL minimizer (Wp=theta^{-3}1 exact in Q(u) all343 x; R_3 PSD; m=theta^{-3}) with TRMI ratio .093411091947<1/8 (G=-.0994339416) and RENYI(3/2) ratio .718453084145<1 (D32=3.2740858587). Only at s=u1; no s>u1 counterexample; KKT boundary s>u1 open; no Theta bound follows; TRMI conditional Theta<=3.3093664483 now vacuous/unavailable. H3 universal constant still OPEN; phase6 rigorous exact/rational certs: rho2(Q)<=U2=4.0122175913 (w4) => any H3 C>=1.30451879097>theta(Q)/4=1.304188688 => all C<=theta(Q)/4 (incl5/4) rigorously impossible; w1 U1=4.0628815876 =>C>=1.272187; Paley13 exact cert rho2(P13)<=3.000053 => C>=1.44439340876 rigorous (best rigorous); Paley37 SCS gives numerical C>=~2.290852 (best numeric, uncertified). No C upper bound; H3 larger C open; 4C>=5.218075>theta(Q) so H3 n1 no F2(Q)<theta. Pod A: top-k product conjecture unproved/no counterexample; partial rank7 d2 theorem top-7>=128; weaker e^{-d} unproved; G_p p<p* open; no subtheta matrix/fractional Haemers upper; no strict Theta bound. Corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954. No finite-only Theta claim.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN FOR COMPLETE PROOF/H3/G_P; REFUTED FOR TRMI(1/8)&RENYI(3/2) AT S=U1 ENDPOINT ONLY. H3 C LOWER BOUNDS RIGOROUS NOW (MAX PALEY13 1.444393; NUMERIC P37 2.290852); NO C UPPER; NO THETA BOUND.  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase6: NO complete proof of Theta(C7), H3, or G_p exists in audited Pod S/A/E material. HOWEVER there is a COMPLETE REFUTATION of TRMI(1/8) as stated on the closed window [u1,3/5]: at s=u1,n=3, p=uniform on H={x0+2x1+3x2=0} (|H|=49) is a certified-GLOBAL minimizer (Wp=theta^{-3}1 exact in Q(u) all343 x; R_3 PSD; m=theta^{-3}) with TRMI ratio .093411091947<1/8 (G=-.0994339416) and RENYI(3/2) ratio .718453084145<1 (D32=3.2740858587). Only at s=u1; no s>u1 counterexample; KKT boundary s>u1 open; no Theta bound follows; TRMI conditional Theta<=3.3093664483 now vacuous/unavailable. H3 universal constant still OPEN; phase6 rigorous exact/rational certs: rho2(Q)<=U2=4.0122175913 (w4) => any H3 C>=1.30451879097>theta(Q)/4=1.304188688 => all C<=theta(Q)/4 (incl5/4) rigorously impossible; w1 U1=4.0628815876 =>C>=1.272187; Paley13 exact cert rho2(P13)<=3.000053 => C>=1.44439340876 rigorous (best rigorous); Paley37 SCS gives numerical C>=~2.290852 (best numeric, uncertified). No C upper bound; H3 larger C open; 4C>=5.218075>theta(Q) so H3 n1 no F2(Q)<theta. Pod A: top-k product conjecture unproved/no counterexample; partial rank7 d2 theorem top-7>=128; weaker e^{-d} unproved; G_p p<p* open; no subtheta matrix/fractional Haemers upper; no strict Theta bound. Corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954. No finite-only Theta claim.
- **Evidence files:**
  - runs/phase6/pod_v_verify/c7-v-w4/submission.md
  - runs/phase6/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - TRMI(1/8)/RENYI(3/2) refuted at s=u1,n=3; only endpoint
  - H3 rigorous C lower bounds; no upper C; closure no F2 separation
  - top-k conjecture unproved; G_p p<p* open
- **Exact checks / receipts:**
  - Independent receipts: outputs/audit_face_counterexample.out (exact K arithmetic Wp identity bad0, PSD global minimizer, entropy ratio .093411091947, Renyi ratio .718453084145), outputs/audit_rho2_certs.out (exact cert arithmetic: w4 U2<target, C>=1.304518791>thetaQ/4; w1; w2 U=3.000053 C>=1.444393409), outputs/audit_paley13.out (alpha P13=3, alpha P13^2=13), outputs/audit_gp.out (p*, log7theta, pinching retest). No complete proof; complete counterexample at u1 only; no Theta bound.
- **Proof gaps:**
  - Theta(C7) open; H3 universal C open; G_p p<p* open; TRMI at s>u1 KKT boundary open; no Theta upper from counterexample; conditional bounds unavailable.
- **Prior-art note:**
  - Phase2-5 TRMI open; phase6 u1 face counterexample; phase5 H3/G_p; phase6 exact certs.

### P6-PODT-SYM-SEALS — Symmetric ansatz (swap-invariant support): remaining hard 77 tensors E77_0,E77_10,E77_11,E77_24 have exact symmetric Krawczyk40 certificates (40 distinct equations cover all64 rows) and/or explicit rational symmetric maps ⇒ Q(T)>=4.

- **Pod/source:** Pod T phase6 c7-t-w3/c7-t-w1/c7-t-w5/c7-t-w2 + my verification  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COMPUTER-ASSISTED EXACT SEALS (SYMMETRIC KRAWCZYK40 + EXACT-RATIONAL AUDITS) FOR E77_0,10,11,24 ⇒ Q(T)>=4/ALL ADMISSIBLE H>=4>THETA; E77_10 ADDITIONALLY EXPLICIT RATIONAL MAP  |  **Auditor:** c7-v-w5
- **Claim:** Symmetric ansatz (swap-invariant support): remaining hard 77 tensors E77_0,E77_10,E77_11,E77_24 have exact symmetric Krawczyk40 certificates (40 distinct equations cover all64 rows) and/or explicit rational symmetric maps ⇒ Q(T)>=4.
- **Laws checked:**
  - symmetry
  - E77_0
  - E77_10
  - E77_11
  - E77_24
- **Exact checks / receipts:**
  - E77_0,E77_10,E77_11 exact w5+w1 audits ACCEPT; E77_24 w1 exact audit ACCEPT; all margins ~9.99e-11; exact rank40 for distinct symmetric Jacobian
  - E77_10 explicit rational symmetric maps verified independently over Q exact D4
  - w1 README: persisted centers E77_0/10/11 have full64x84 maps rank64 too (generic submersion); symmetric40 alone would only give existence, full rank64 gives Zariski-open dense generic stratum for these centers
  - new remaining certificate-less set 5: E77_6,E77_13,E77_16,E77_28,F567_O34_allones. No Q=3/no Q~<theta
- **Proof gaps:**
  - finite-tensor only; does not prove all-T Q>=4 or all remaining5; no Theta(C7) bound
- **Prior-art note:**
  - prior programme W1-TENSOR-03; new finite seals
- **Notes:**
  - E77_0,E77_10,E77_11 exact w5+w1 audits ACCEPT; E77_24 w1 exact audit ACCEPT; all margins ~9.99e-11; exact rank40 for distinct symmetric Jacobian
  - E77_10 explicit rational symmetric maps verified independently over Q exact D4
  - w1 README: persisted centers E77_0/10/11 have full64x84 maps rank64 too (generic submersion); symmetric40 alone would only give existence, full rank64 gives Zariski-open dense generic stratum for these centers
  - new remaining certificate-less set 5: E77_6,E77_13,E77_16,E77_28,F567_O34_allones. No Q=3/no Q~<theta

### P6-PODT-REMAINING — Remaining certificate-less hard candidates after E77_0,10,11,24 seals: E77_6, E77_13, E77_16, E77_28, F567_O34_allones. Any symmetric rank40/Krawczyk or general rank64?

- **Pod/source:** Pod T phase6 c7-t-w3/c7-t-w1 + lead sym probes  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN/NUMERIC ONLY FOR REMAINING5; E77_24 SEALED VIA W1 AUDIT; NO COMPLETE ALL-HARD PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Remaining certificate-less hard candidates after E77_0,10,11,24 seals: E77_6, E77_13, E77_16, E77_28, F567_O34_allones. Any symmetric rank40/Krawczyk or general rank64?
- **Laws checked:**
  - E77_6
  - E77_13
  - E77_16
  - E77_28
  - F567_O34_allones
  - general rank64
- **Exact checks / receipts:**
  - remaining5 E77_6,13,16,28,F567: no symmetric rank40 exact pass; best symmetric rank40 residuals 8.8e-6,8.4e-7,~1e-5,2.1e-5,2.1e-5; converged sym rank≤39 (w1); numeric only
  - no Q(T)=3 witness; no Q~<theta; no H<theta; no exact rank40 nonexistence proof; w5 README remaining set includes these6 before E77_24? see w5 final
- **Proof gaps:**
  - Q(T)>=4 for remaining5 unproved; no Q=3/H<θ; rank40 symmetric nonexistence unproved
- **Prior-art note:**
  - n/a
- **Notes:**
  - remaining5 E77_6,13,16,28,F567: no symmetric rank40 exact pass; best symmetric rank40 residuals 8.8e-6,8.4e-7,~1e-5,2.1e-5,2.1e-5; converged sym rank≤39 (w1); numeric only
  - no Q(T)=3 witness; no Q~<theta; no H<theta; no exact rank40 nonexistence proof; w5 README remaining set includes these6 before E77_24? see w5 final

### P6-PODT-EXTENDED — Full 594-candidate extended screen and all provisional flags refined; any real D4 failure/Q=3 candidate?

- **Pod/source:** Pod T phase6 c7-t-w4 extended D4-failure screen + flag refinement  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NUMERICAL FALSE POSITIVES (REFINED DOWN); SCREEN COMPLETE 594, NO Q=3  |  **Auditor:** c7-v-w5
- **Claim:** Full 594-candidate extended screen and all provisional flags refined; any real D4 failure/Q=3 candidate?
- **Laws checked:**
  - full_screen
  - refinement
  - enum_blocking7
  - Q3
- **Exact checks / receipts:**
  - 594 candidates,57 provisional flags; refine_all55 all dropped to ≤2.20e-8, outlier2.85e-16 → false alarms; no confirmed D4 failure
  - no Q=3 candidate; no new hard candidate confirmed; screen no all-T extension
- **Proof gaps:**
  - no proof all algebraic families solvable; residual>1e-11 threshold heuristic; no all-T beyond≤6
- **Prior-art note:**
  - none
- **Notes:**
  - 594 candidates,57 provisional flags; refine_all55 all dropped to ≤2.20e-8, outlier2.85e-16 → false alarms; no confirmed D4 failure
  - no Q=3 candidate; no new hard candidate confirmed; screen no all-T extension

### P6-PODT-F2SLICE — All 16384 F2 7x7 matrices with diagonal1 and offdiag support only cycle edges have rank≥4 ⇒ all-T Q≥4 over F2 for size21 slice strata rel(0,±1).

- **Pod/source:** Pod T phase6 c7-t-w5 F2 slice strata evidence  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID F2-ONLY STRUCTURAL RESULT; NOT USABLE AS COMPLEX Q~ SEAL  |  **Auditor:** c7-v-w5
- **Claim:** All 16384 F2 7x7 matrices with diagonal1 and offdiag support only cycle edges have rank≥4 ⇒ all-T Q≥4 over F2 for size21 slice strata rel(0,±1).
- **Laws checked:**
  - evidence
  - scope
  - logic
- **Exact checks / receipts:**
  - exhaustive 16384 ranks min4; valid F2-only statement
  - no complex/real consequence; earlier Pod V flagged reported-unverified; w5 supplies evidence, valid F2-only
- **Proof gaps:**
  - no lift from F2 to C/R; no all-T over C; no Theta consequence
- **Prior-art note:**
  - n/a; finite field
- **Notes:**
  - exhaustive 16384 ranks min4; valid F2-only statement
  - no complex/real consequence; earlier Pod V flagged reported-unverified; w5 supplies evidence, valid F2-only

### P6-PODE-BOUNDARY — At s=u1,n=3, p=uniform on H={x0+2x1+3x2=0 mod7} (|H|49) is certified-global minimizer Wp=θ^-3 1 and violates TRMI(1/8) and RENYI(3/2); boundary only s=u1, no s>u1 counterexample yet.

- **Pod/source:** Pod E phase6 boundary counterexample (c7-e-w1/w2/w5) + my independent verification  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COUNTEREXAMPLE AT BOUNDARY S=U1,N=3 TO TRMI(1/8) & RENYI(3/2); SCOPE BOUNDARY ONLY; NO COMPLETE Θ PROOF  |  **Auditor:** c7-v-w5
- **Claim:** At s=u1,n=3, p=uniform on H={x0+2x1+3x2=0 mod7} (|H|49) is certified-global minimizer Wp=θ^-3 1 and violates TRMI(1/8) and RENYI(3/2); boundary only s=u1, no s>u1 counterexample yet.
- **Laws checked:**
  - exact
  - global minimizer
  - TRMI
  - RENYI
  - collision floor
  - scope
- **Exact checks / receipts:**
  - my independent exact Q(u) check all343 states Wp=θ^-3 1 true; KKT/PSD global-minimizer verified
  - TRMI ratio .093411<.125 fail; RENI32 .71845<1 fail; qx/Δ/H floors fail; numbers match w2 receipt 71_face_counterexample_exact.txt and w1 JSON
  - valid at s=u1,n=3 only; no s>u1 counterexample yet
- **Proof gaps:**
  - no s>u1 counterexample; no all-n statement; counterexample does not produce strict Θ(C7) bound; global optimality relies on PSD+KKT (valid)
- **Prior-art note:**
  - entropy programme Pod E carried; new phase6
- **Notes:**
  - my independent exact Q(u) check all343 states Wp=θ^-3 1 true; KKT/PSD global-minimizer verified
  - TRMI ratio .093411<.125 fail; RENI32 .71845<1 fail; qx/Δ/H floors fail; numbers match w2 receipt 71_face_counterexample_exact.txt and w1 JSON
  - valid at s=u1,n=3 only; no s>u1 counterexample yet

### P6-SPOT-GP-QH-H3 — Spot-check carried/new G_p claims, alpha(Q_H^2), H3; top-k product conjecture numeric tests; no new complete proof.

- **Pod/source:** Phase6 spot checks Pod A G_p/topk, Pod L alpha, Pod S H3  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** SPOT CHECK: CARRIED RESULTS UNCHANGED; TOP-K CONJECTURE NUMERICALLY SUPPORTED (NOT PROVED); NO NEW COMPLETE PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Spot-check carried/new G_p claims, alpha(Q_H^2), H3; top-k product conjecture numeric tests; no new complete proof.
- **Laws checked:**
  - G_p
  - alpha_QH2
  - H3
- **Exact checks / receipts:**
  - G_p topk tests no violation; minP=1; not proof; no subtheta G_p matrix; p<.1238 open
  - alpha[21,22] carried; 75-orbit test partial not proof α=21; 22-set none
  - H3 C≤5/4 not rigorous; exact disjunction; universal H3 open; no new proof
- **Proof gaps:**
  - top-k product conjecture open; G_p p<p* open; alpha exact open; H3 open
- **Prior-art note:**
  - carried Pod A/L/S programme
- **Notes:**
  - G_p topk tests no violation; minP=1; not proof; no subtheta G_p matrix; p<.1238 open
  - alpha[21,22] carried; 75-orbit test partial not proof α=21; 22-set none
  - H3 C≤5/4 not rigorous; exact disjunction; universal H3 open; no new proof

### P6-PRIOR-ART-HYGIENE — Prior art/novelty and documentation/hygiene checks for phase6 Pod T + Pod E.

- **Pod/source:** c7-v-w5 prior-art + hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART + HYGIENE/ERRATA  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty and documentation/hygiene checks for phase6 Pod T + Pod E.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - Q~ prior art carried; no prior exact seals for remaining hard tensors
  - stale docs: w5 README remaining6 before E77_24; w3 README early; update remaining5
  - phase6 root docs not present at final poll (only brief); lead sym automation output; no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - Q~ prior art carried; no prior exact seals for remaining hard tensors
  - stale docs: w5 README remaining6 before E77_24; w3 README early; update remaining5
  - phase6 root docs not present at final poll (only brief); lead sym automation output; no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (20 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_rho2_interval_cert/README.md`, `pod_s_spectral/w1_rho2_interval_cert/outputs/summary.json`, `pod_s_spectral/w1_rho2_interval_cert/submission.md`, `pod_s_spectral/w2_paley13_audit/README.md`, `pod_s_spectral/w2_paley13_audit/submission.md`, `pod_s_spectral/w3_h3_general/README.md`, `pod_s_spectral/w3_h3_general/outputs/03_phase6_summary.json`, `pod_s_spectral/w3_h3_general/submission.md`, `pod_s_spectral/w4_independent_cert/README.md`, `pod_s_spectral/w4_independent_cert/outputs/theorem_and_calibration.json`, `pod_s_spectral/w4_independent_cert/submission.md`, `pod_s_spectral/w5_phase6_audit/README.md`, `pod_s_spectral/w5_phase6_audit/submission.md`
- **pod_t_tensor** (19 candidate-bearing docs): `pod_t_tensor/BLOCKER.md`, `pod_t_tensor/COMMON_BRIEF_P6.md`, `pod_t_tensor/LEDGER.md`, `pod_t_tensor/agents/c7-pod-t/README.md`, `pod_t_tensor/agents/c7-pod-t/submission.json`, `pod_t_tensor/agents/c7-t-w1/README.md`, `pod_t_tensor/agents/c7-t-w1/outputs/sym_rank_scan_converged_summary.json`, `pod_t_tensor/agents/c7-t-w1/submission.json`, `pod_t_tensor/agents/c7-t-w2/README.md`, `pod_t_tensor/agents/c7-t-w2/submission.json`, `pod_t_tensor/agents/c7-t-w3/README.md`, `pod_t_tensor/agents/c7-t-w3/outputs/p6_summary.json`, `pod_t_tensor/agents/c7-t-w3/submission.json`, `pod_t_tensor/agents/c7-t-w4/README.md`, `pod_t_tensor/agents/c7-t-w4/outputs/phase6_summary.json`, `pod_t_tensor/agents/c7-t-w4/submission.json`, `pod_t_tensor/agents/c7-t-w5/CLAIM_LEDGER_P6.md`, `pod_t_tensor/agents/c7-t-w5/README.md`, `pod_t_tensor/agents/c7-t-w5/submission.json`
- **pod_l_lower** (13 candidate-bearing docs): `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/outputs/phase6_summary.txt`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE6_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase5.md`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase5.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/outputs/u1_face_opt_summary.json`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase6_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase6_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase6_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (16 candidate-bearing docs): `pod_a_algebraic/PHASE6_BLOCKER.md`, `pod_a_algebraic/PHASE6_LEDGER.md`, `pod_a_algebraic/POD_REPORT.json`, `pod_a_algebraic/POD_REPORT.md`, `pod_a_algebraic/agents/c7-a-w1/README.md`, `pod_a_algebraic/agents/c7-a-w1/submission.json`, `pod_a_algebraic/agents/c7-a-w2/README.md`, `pod_a_algebraic/agents/c7-a-w2/submission.json`, `pod_a_algebraic/agents/c7-a-w3/README.md`, `pod_a_algebraic/agents/c7-a-w3/submission.json`, `pod_a_algebraic/agents/c7-a-w4/README.md`, `pod_a_algebraic/agents/c7-a-w4/submission.json`, `pod_a_algebraic/agents/c7-a-w5/README.md`, `pod_a_algebraic/agents/c7-a-w5/submission.json`, `pod_a_algebraic/agents/lead/README.md`, `pod_a_algebraic/agents/lead/submission.json`

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

