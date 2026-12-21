# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T20:58:00+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **32**. Canonical verdict classes: `CONDITIONAL`=8, `OPEN`=2, `OVERCLAIM`=2, `PRIOR_ART`=2, `PROVED_FRAGMENT`=7, `VALID_FRAGMENT`=11.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P8-CAL-01 — Phase-8 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase8 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase8/pod_v_verify/lead/outputs/pod_v_harness_p8.json
  - runs/phase8/pod_v_verify/lead/outputs/check_pod_l_constants_p8.json
  - runs/phase8/pod_v_verify/lead/outputs/check_msquad47_p8.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P8-STATE — Phase-8 starting state: weak-TRMI only conditional; only u1 linear-code TRMI(1/16) proved; entropy floor H>=(2/3)nln7 unproved; alpha(Q_H^2) open {21,22}; H3 route dead; corridor unchanged

- **Pod/source:** carried Phase-7 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-8 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-7 consensus carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. Weak TRMI(beta): any fixed beta>0 with nΔ>=beta Iq for all n, all s∈[u1,3/5], ALL global minimizers implies Theta(C7)<=theta exp(-∫_{u1}^{3/5}x_beta(s)ds/s)<theta (conditional theorem verified; x_beta smaller root of G_s(x)=F_s(x)+beta x ln(1/s)=beta L1(s)). TRMI(beta) UNPROVED for every beta>0; no counterexample-to-all-positive-beta; rigorous conditional bounds: 1/8→3.3093664483,1/16→3.31414805,1/32→3.31613648,.05→3.31498179,.09→3.31216156,beta0=.081726557→3.31277934,.005→3.31748379 all<theta. Caps: u1 hyperplane global ratio .09341109195 => uniform beta<=.09341109195; s=.6 KKT ratio .11694495 caps all-KKT; uniform KKT<=.0934110919. Linear K⊥ family: every nonzero codeword hits {3,4}; p uniform H=K⊥ exact global minimizer at u1; polynomial/Alon-Füredi rate k/n<=1/3; ratio R>=delta0/lnθ=.08172655709>1/16; direct sums attain .093411091947; cannot drive ratio→0/refute positive beta; safe beta<=.08172655709; min over ALL K not proved .093411. Only proved TRMI(1/16): u1 uniform linear-code global minimizers. Nonlinear u1 face p∈kerR_n∩Δ and s>u1 global minimizers uncontrolled; sufficient entropy floor H(p)>=(2/3)nln7 for all window global minimizers => Δ>=delta0=.0980115451 and TRMI(beta0=.081726557)>1/16 => conditional Theta≈3.31278<theta; holds known window candidates, fails outside s=.7 crystals; UNPROVED. u1-face L2/H2 floor only linear-Fourier-support partial, not sufficient for s>u1. TRMI(1/8) refuted at u1,n=3 by exact rational global minimizer p_H (ratio .0934110919<1/8); all-KKT/SOSC refuted interior; p_H not global for s>u1 (p1⊗p2 strictly lower); global-minimizer TRMI strictly (u1,.6] OPEN. Alpha(Q_H^2): rigorous 21<=alpha(Q^2)<=22 exact OPEN {21,22}; no22-set; no valid alpha<=21 proof; canonical union90 Aut-orbits all lifts UNSAT; all resumed MILPs kTimeLimit completed:false; w3 transient all-zero orbit91 bug fixed/retracted; w5 CSP171 patterns UNSAT not exhaustive. theta-tightness OPEN; no strict multiplicative upper below theta(Q); one-way implication only. H3 route dead (exact rho2(Q) certs U1=4.062881587604917,U2=4.012217591308461; universal C open; Paley13 rigorous C>=1.44439340876); G_p p>=.1238182048518635 proved, p<p*/G_p>=H_f/top-k product unproved, no subtheta; Q~ remaining5 hard numeric E77_6,13,16,28,F567. Phase-8 focus: audit entropy-floor/weak-TRMI and alpha claims.
- **Evidence files:**
  - runs/phase7/pod_v_verify/PHASE7_VERIFICATION.md
- **Proof gaps:**
  - No complete proof; all Phase-7 open obligations carried

### P8-RESULT-ENTROPY — Phase 8 entropy-gap/weak-TRMI: exact reductions valid; entropy floors H>=(17/16)L_n and H>=(2/3)n ln7 (and H2/collision/norm forms) UNPROVED for all window global minimizers; no certified-global violation; known window candidates pass (tightest u1 hyperplane); outside s=.7 fails; no proof

- **Pod/source:** E/S (phase8)+V audit  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/OPEN (EXACT REDUCTIONS VALID; ENTROPY-GAP LEMMA AND STRONGER FLOOR UNPROVED; NO CERTIFIED-GLOBAL VIOLATION/IN-WINDOW COUNTEREXAMPLE; KNOWN CANDIDATES PASS, OUTSIDE S=.7 FAILS); NO UNCONDITIONAL THETA BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-8 entropy-gap target: for all n, s∈[u1,3/5], all global minimizers p: H(p)>=(17/16)L_n (L_n=-ln m_n) sufficient for TRMI(1/16); stronger H(p)>=(2/3)n ln7. Both UNPROVED; no certified-global violation found in Pod E/S or our audits; verdict honest open. EXACT REDUCTIONS VALID (conditional only): Iq=L_n-nΛ ln(1/s)<=L_n ⇒ H>=(17/16)L_n ⇒ nΔ=H-L_n>=L_n/16>=Iq/16 ⇒ TRMI(1/16) ⇒ Phase7 conditional Theta<=3.3141480544. H2=-lnΣp_x^2=L_n+ln(1/q_x) exactly; H>=H2; H2>=(17/16)L_n iff ln(1/q_x)>=L_n/16 iff q_x<=m_n^{1/16} iff ||p||_2^2<=m_n^{17/16}. H>=(17/16)n lnθ=1.27421576n ⇒ target; H>=(2/3)n ln7=1.29727343n stronger (margin .02305768n) ⇒ target + TRMI(β0=.08172655709)>1/16. H>=L_n+c n gives TRMI(β) β<=c/lnθ; β=1/16 needs c>=lnθ/16=.07495386797. u1-face norm floor ||p||²<=7^{-2n/3} applies ONLY u1 face; s>u1 global minimizers not in kerR_n∩Δ, separate unproved floor. KNOWN CANDIDATE MARGINS (all window pass; w1/w2/w3/w4/w5): tightest u1 hyperplane n3 H=H2=ln49=3.89182029811, L=3lnθ=3.59778566274, gap17 H−(17/16)L=+.06917303145, gap23 H−(2/3)nln7=0 equality, norm²=1/49=.02040816327 <= m^{17/16}=.02186983 (margin .00146167), q_x=.7452506790 <= m^{1/16}=.79862674 (margin .05337606), Δ=.0980115451, ratio .09341109195. H×H n6 gap17=.13834606, gap23=0, norm margin .00006180, qx margin .08240609. S62 gap17 .197186/gap23 .076813; S65 .228209/.106755; p* .265869/.156580; n2 S20 .214796/.140919; p1 .253422/.230364; p2 .298103/.251987; p1⊗p2 .551525/.482352; n4 S20⊗S20 .429591/.281838, H2gap .270026; u1 p2⊗p2 H5.693069, gap17 .596206, gap23 .503975, H2gap .405211; n4 p2⊗p2 u1 .596206/.503975. OUTSIDE window crystal n2 s=.7: H=2.481728 <(17/16)L=2.486541, gap17=-.004812 FAIL; gap23=-.112817; s=1 fails. H deformation p_H at s=.6 has H=H2=ln49 equality in gaps but is NON-GLOBAL KKT/SOSC and ratio .116945 fails TRMI(1/8): gaps imply only TRMI(1/16)/β0, not 1/8, consistent. FACE/GLOBAL SEARCH negative coverage: Pod E w2 n1 all7 vertices (minH1.5276), n2 400 LP vertices max norm².0610242<bound/max ratio.78032, n3 357 points (56 affine hyperplane cosets+uniform+300 LP) minH=ln49 equality,max norm²1/49,max atom1/49=m cap,max ratio.933165,margins +.069173, n4 40 sampled hyperplanes+80k products max norm².00471125,minH5.419458,margins .32260/.26094, n5 5 lines; 0 violations; n4 full face not enumerated (dim1776,N2401). Pod E w4 targeted n3 FISTA from p1⊗p2/pH/refined/random s=.5552-.60 best m .0273917130... .0284379907; all pHtie=False; gap17 .5509→.2659, gap23 .4814→.1566, beta .2400→.1453. p1⊗p2 strictly lower than p_H all s>u1 (diff +1.699e-6 at .5552, +4.256e-4 at .6); pH not global; global-minimizer TRMI on strictly (u1,.6] OPEN. Pod S face samples: w2 300 n2 random LP+local descent minH~2.904/2.90396>2.59455,max collision.061334<7^{-4/3}=.07468; n3 120 random LP vertices+descent bestH4.43484>3.89182; n1 exact min-support extreme H1.5276>1.2973; hyperplane/direct n3 equality Hln49; w3 500 n1 distinct7 minH1.52764; 1500 n2 distinct supports minH2.846534; 30 n3 samples minH4.48258; 02 Renyi2 n2 best norm².063173<target .07468; n3 hyperplane equality1/49; pair-majorization bound .090795>target insufficient; w4 60 n2 trials minH2.911296; 40 n3 trials minH4.462745; Frank-Wolfe n3 finds hyperplane equality; 02 collision relaxations max-atom/autocorr LPs give θ^{-n}>7^{-2n/3} (n1 .3014>.2733) so linear relaxations fail; missing lemma ||p||²<=7^{-2n/3} open. Pod S analytic valid fragment: for p∈P_n=kerR_n∩Δ, W^{⊗n}p=θ^{-n}1, W nonnegative diag1 => p_x<=θ^{-n} => H(p)>=nlnθ=1.19926n only, weaker than target; nonlinear extreme points exist (n2 samples support21-25). Face cert w5 PASS: n2 rows24 rank24 kernel dim25 affine dim24; n3 rows124 rank124 kernel dim219 affine dim218; P_n=kerR_n∩Δ equivalence. n2 extreme best H=2.901345664>target2.594546865 (Fourier residual2.9e-15,Werr5.1e-16; unproved general). Linear K⊥ (Phase7): k<=n/3 => H=(n−k)ln7>=(2/3)nln7, ratio>=δ0/lnθ=.08172655709>1/16; direct sums equality .093411; covers only u1 linear Fourier support, NOT nonlinear face nor s>u1. Phase7 stationary theorem, Phase6 TRMI(1/8) refutation at u1 by pH and all-KKT/SOSC refutation remain. Phase7 conditional Theta bounds unchanged (1/16→3.3141480544; 1/32→3.3161364819; .05→3.3149817923; .09→3.3121615592; β0→3.3127793430; .005→3.3174837906), conditional only. NO proof of entropy-gap H≥17/16L, H≥(2/3)nln7, or H2/collision/norm form for all window global minimizers; NO certified-global violation; NO unconditional Theta(C7) bound; no complete proof.
- **Evidence files:**
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md
  - runs/phase8/pod_s_spectral/PHASE8_RESULTS.md
  - runs/phase8/pod_v_verify/c7-v-w1/submission.json
  - runs/phase8/pod_v_verify/c7-v-w2/submission.json
  - runs/phase8/pod_v_verify/c7-v-w3/submission.json
  - runs/phase8/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w3/w5 exact reductions; known margins table; w5 PASS5/5 interval table; w2/w4/w5 face/global searches 0 violations (negative coverage only); pH tie artifact corrected by exact energies p1⊗p2 lower; Pod S face cert ranks/dims exact
  - entropy floors unproved; no certified-global counterexample; no positive beta proof
- **Proof gaps:**
  - H(p)>=(17/16)L_n and H(p)>=(2/3)nln7 unproved for all window global minimizers; H2/collision/norm sufficient forms unproved; nonlinear u1 face and s>u1 global minimizers uncontrolled; no positive weak-TRMI beta proof; no unconditional Theta(C7)<theta

### P8-RESULT-ALPHA — Pod L Phase 8: alpha(Q_H^2) remains rigorous [21,22], exact OPEN; no22-set/no upper21 proof; all MILPs kTimeLimit, all-zero found_m artifacts invalid; canonical90 orbits raw23912

- **Pod/source:** L (phase8)+V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** OPEN (EXACT ALPHA(Q_H^2) IN {21,22}; ALL PHASE8 MILPS KTIMELIMIT/INCOMPLETE; ALL-ZERO ARTIFACTS INVALID; NO 22-SET/NO ALPHA<=21 PROOF) + VALID CARRIED INTERVAL; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod L Phase 8: exact alpha(Q_H^2) remains OPEN {21,22}; rigorous interval carried 21<=alpha(Q^2)<=22, alpha(G')∈[20,21]; no 22-set; no valid alpha<=21 proof. known canonical union=90 Aut-orbits; w3 verify_known_raw.json: declared orbit sizes sum23912, distinct raw images23912, per-orbit counts match, all raw valid sum22/clique-feasible, matches_23912 True; w5 p8_summary all171 phase7 collected patterns lie in these raw images (171/171), so canonical90 orbit-closed over known patterns only. w1 p8_highs_result.json = HighsModelStatus.kTimeLimit time180.2s nodes3590 cuts11748 has_x=false; prior p8_highs_log600 at snapshot 62.3s nodes1430 gap38.79% best inf no completion. w4 m0eq1/split_k all kTimeLimit; ERRATUM: w4 phase8 outputs/m0eq1_test.json found_m and split_k.json m are ALL-ZERO vectors (sum0) on HiGHS kTimeLimit — invalid no-primal artifacts, NOT feasible orbits/patterns; 01_run.log/02_run.log show status kTimeLimit m [0..] sum0; ignore for orbit counts; no new feasible orbit. w5 SA914 chains/2,237,132 steps best penalty0 only known feasible, 0 new feasible; 5 MILP random-objective samples all in known raw90 and exhaustively UNSAT nodes23..55505; no22-set. lead SA ~10.22M steps bestP0 sa_new/sa_new2 empty; lead fixedW_a1/a2 small fixed-W cases Infeasible not full rank/pattern exhaustion; no completion. w3 C++ binary B&B found12 solutions in first1e6 nodes ~1.8s and did NOT terminate; ternary DFS no first solution short timeout; README explicitly says exhaustiveness/'only90 orbits' NOT proved, no alpha<=21/alpha=21 claim. No MILP reached infeasible/status2; no M22_FOUND/22-set. Phase4 upper22 chain and lower21 independently valid => rigorous interval [21,22]; theta-tightness OPEN; no strict multiplicative upper below theta(Q); theta=theta'=Delsarte=theta(Q); fractional Haemers only [sqrt21,6.125]; theta(G') SDP unsolved; no new strict multiplicative functional; one-way implication only. Pod L phase8 root docs absent at final snapshot. H3 carried: exact U1=4.062881587604917,U2=4.012217591308461 certs; C>=1.30451879097>theta(Q)/4; C rho2(Q)>=21/U2=5.234013>theta; F2 n=1 route dead for every H3 constant; H3 constant OPEN; Paley13 rigorous C>=1.44439340876. NO complete proof.
- **Evidence files:**
  - runs/phase7/pod_v_verify/PHASE7_VERIFICATION.md
  - runs/phase8/pod_v_verify/c7-v-w3/submission.json
  - runs/phase8/pod_v_verify/c7-v-w1/submission.json
  - runs/phase8/pod_l_lower/members/c7-l-w1/outputs/p8_highs_result.json
- **Exact checks / receipts:**
  - w3 known raw23912 exact verification; w5 SA2.24M steps 0 new; w1/w4 MILPs kTimeLimit no x; w4 all-zero found_m invalid; w3 BB incomplete; w5 171 patterns in known raw and UNSAT; no22-set/no alpha<=21 proof
  - carried phase4 upper22/lower21 valid; H3 U1/U2 certs carried
- **Proof gaps:**
  - Exact alpha(Q_H^2) 21 vs22 open; no completed exhaustive enumeration; no22-set; theta-tightness open; H3 constant/no F2(Q)<theta; no strict multiplicative upper below theta(Q)

### P8-W1-REPRO — w1 phase8 final: entropy-floor audit negative, conditional intervals verified, alpha kTimeLimit no proof; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID_FRAGMENT (ENTROPY-FLOOR AUDIT NEGATIVE; CONDITIONAL INTEGRATION/ALPHA STATUS EXACT AUDITS); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase8 final: 71 files; ALL_PHASE8_SELFTESTS_PASSED, PHASE8_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 527ade923deef10c075684e1063c68e987008b28f5b95ddae207d42dcd0655ea (67 files; mismatches[]). Answer NO complete proof; corridor unchanged. Entropy floors H>=(2/3)nln7 and H>=(17/16)L_n for window global minimizers UNPROVED; no in-window counterexample. Own audit Pod E w1 entropy_floor_candidate.json: 10 in-window rows all hold, min margin4.44e-16 at u1 hyperplane/H deformation equality; only outside-window certified crystals s=.7/.8 fail margins-.1128/-.1270. Pod E w2 face search0 violations; Pod E w4 entropy gap tightest H−(17/16)L +.069173 at u1 hyperplane, H−(2/3)nln7 min0; Pod S w3 sampling no violation. Pod E READMEs explicitly UNPROVED/negative/partial. Pod E w1 rigorous conditional integration intervals independently checked: own point integrals inside intervals and theorem bounds; conditional Theta uppers all<theta: 1/16 UB3.3141480544; 1/32 3.3161364819; .05 3.3149817923; .09 3.3121615592; .081732 3.3127793430; .005 3.3174837906. Own conditional values 1/8→3.3093664483;1/16→3.3141470181;.05→3.3149810207;.005→3.3174837470;.001→3.3176369970. Caps beta<=.093411091947; positive beta unproved. Linear K carried Wp=theta^-n1 exact;k<=n/3;ratio>=.0817265571>0;ratio→0 impossible linear K; nonlinear open. Pod S w5 face cert ranks/dims match exact counts: n2 rank24=5²−1,kernel25,affine24; n3 rank124,kernel219,affine218; analytic H>=nlnθ weaker. Alpha(Q_H^2): w1 p8_highs_result kTimeLimit time180.2s nodes3590 cuts11748 has_x=false; w4 m0eq1/split_k all kTimeLimit all-zero artifacts not cited; w5 2.24M SA steps found0 new feasible patterns, MILP random samples all raw90 lifts UNSAT; w3 binary no completed claim. No22-set/no valid alpha<=21 proof; interval [21,22]. No complete proof/equality/strict bound.
- **Evidence files:**
  - runs/phase8/pod_v_verify/c7-v-w1/submission.json
  - runs/phase8/pod_v_verify/c7-v-w1/README.md
  - runs/phase8/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash 527ade92...67 files; entropy candidate 10 rows hold/outside fail; conditional intervals verified; alpha kTimeLimit/no x; w5 face certs

### P8-CORR-REGISTER — Phase-8 corrections register

- **Pod/source:** V (phase8 corrections register)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CORRECTED/OPEN (ENTROPY FLOORS UNPROVED; NO COUNTEREXAMPLE/NO UNCONDITIONAL THETA BOUND; ARTIFACTS AND NUMERIC/LABEL SLIPS RECORDED; NO COMPLETE PROOF; CORRIDOR UNCHANGED)  |  **Auditor:** lead
- **Claim:** Phase-8 corrections: (a) Pod E root minor slips: PHASE8_RESULTS sec1 outside s=.7 text 'H=2.48173<2.54843' wrong threshold; correct (17/16)L=2.486541 (gap-.004812); 2.54843 unrelated. Table row 'p2⊗p2 n4 H=5.470932 gap17 .429591' is actually n4 S20⊗S20; u1 p2⊗p2 has H=5.693069, gap17=.596206, gap23=.503975, H2gap=.405211; text/LEDGER G3 conflate labels. Sec0 'w5 independent soon' stale—w5 done PASS5/5. LEDGER G5 says 80207 products vs w2 README 80247. w5 narrative old approximations S62 L≈3.55965/gap17≈.186,n4≈.374; correct S62 L=3.549597,gap17=.197186,S20²=.429591; own interval table/main correct. w4 README u1 p1 row initially stale .04280/.09160 corrected current .230851/.279650. (b) Phase7 pH tie artifact remains corrected: direct energies p_H vs p1⊗p2 diff +1.699e-6 at .5552, +7.361e-6 at .556, ..., +4.256e-4 at .6; p1⊗p2 strictly lower all s>u1; pH not global; global-minimizer TRMI strictly (u1,.6] OPEN; no certified-global interior counterexample. (c) Pod L w4 phase8 m0eq1_test.json found_m and split_k.json m ALL-ZERO vectors on HiGHS kTimeLimit invalid no-primal artifacts NOT feasible orbits; 01/02 logs status kTimeLimit m[0..] sum0; ignore for orbit counts; no new feasible orbit; no MILP infeasible/status2. w3 BB/lead SA incomplete/heuristic; w1 long MILP not completed; raw23912 only exact known-set verification; canonical90; no alpha=21 claim. (d) Entropy floors H>=(17/16)L_n, H>=(2/3)nln7, H2/collision/norm forms UNPROVED for all window global minimizers; no certified-global violation; all known window candidates pass (tightest u1 hyperplane gap17 +.069173, norm margin .00146167, qx margin .05337606); outside s=.7 fails gap17 -.004812; H deformation s=.6 passes gaps but non-global KKT and fails TRMI(1/8); gaps imply only TRMI(1/16)/β0 not 1/8. Face norm floor ||p||²<=7^{-2n/3} applies ONLY u1 face; s>u1 separate unproved. Linear K⊥ proves H floor only linear Fourier support u1, not nonlinear face nor s>u1. Pod S analytic H>=nlnθ weaker; nonlinear extreme points exist; n4 full face not enumerated; pair-majorization/max-atom LPs fail/insufficient; lead adaptive npy/w4 relaxation probes no certified claim. (e) No positive weak-TRMI beta proof; no unconditional Theta(C7)<theta bound; conditional Theta bounds Phase7 unchanged conditional only; no complete proof. Corridor unchanged. Pod E root complete (PHASE8_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); Pod S root PHASE8_RESULTS/BLOCKER present (no POD_REPORT/LEDGER at snapshot); Pod L phase8 root absent; Pod A/T phase8 absent; w4 submission absent at final ledger build if noted; w1/w2/w3/w5 submissions present.
- **Evidence files:**
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md
  - runs/phase8/pod_s_spectral/PHASE8_RESULTS.md
  - runs/phase8/pod_v_verify/c7-v-w1/submission.json
  - runs/phase8/pod_v_verify/c7-v-w2/submission.json
  - runs/phase8/pod_v_verify/c7-v-w3/submission.json
  - runs/phase8/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w3/w5 exact reductions/margins; pH exact energies; w4 all-zero artifacts; Pod S face certs; conditional integration intervals; no proof/counterexample

### P8-ENTROPY-GAP-LEMMA-UNPROVED — Entropy-gap lemma H(p)>=(17/16)L_n (and H>=(2/3)n ln7 / H2/collision floor) for all window global minimizers is UNPROVED; no certified-global violation found

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** Target: H(p)>=(17/16)L_n for all n, all global minimizers on [u1,3/5]. Phase8 obtains NO proof; no certified-global violation of H gap, H floor, H2/collision form, qx or norm form found. All known window candidates pass with positive margins; tightest is u1 hyperplane H (n=3): H=H2=ln49=3.89182030, L=3lnθ=3.59778566, gap17=+.06917303, gap23=0 (equality), norm²=1/49=.02040816≤m^{17/16}=.02186983 (margin .00146167), qx=.74525068≤m^{1/16}=.79862674 (margin .05337606), Delta=.0980115451, ratio .09341109. H×H n6 gap17=.13834606, norm margin .00006180. S62 gap17=.197186, gap23=.076813; S65 .228209/.106755; p* .265869/.156580; n2 S20 .214796/.140919; p1 .253422/.230364; p2 .298103/.251987; p1⊗p2 .551525/.482352; n4 S20² .429591/.281838; u1 p2⊗p2 .596206/.503975. Outside crystal n2 s=.7 fails gap17=−.004812, gap23 negative; s=1 fails TRMI. No all-n proof; numerical/sampled evidence only.
- **Evidence files:**
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md
  - runs/phase8/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase8/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase8/pod_e_entropy/members/c7-e-w4/outputs/entropy_gap_table.json
  - runs/phase8/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase8/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase8_report.txt
- **Laws checked:**
  - H≥(17/16)L_n sufficient for TRMI(1/16): nΔ=H−L_n≥L_n/16≥Iq/16 using Iq=L_n−nΛln(1/s)≤L_n; equivalence chain verified
  - H2≥(17/16)L_n ⇔ qx≤m^{1/16} ⇔ norm²≤m^{17/16}; H≥H2; H≥(2/3)nln7 stronger (1.29727343>1.27421576=17/16 lnθ)
  - entropy gap alone gives only TRMI(1/16)/β0; H deformation at s=.6 has H=H2=ln49 equality though ratio .116945 fails TRMI(1/8) — not a contradiction
- **Exact checks / receipts:**
  - w5 phase8 harness: all_window_rows_pass_all_gap_and_TRMI_checks True; equivalence flags True; outside_rows_fail_expected True; H deformation note; tightest margins
  - my independent arithmetic: u1 hyperplane m=θ^{-3}=.02738429342; m^{17/16}=.02186983; norm²=1/49=.02040816; qx=.74525068; m^{1/16}=.79862674; gap17=.06917303; S62 L=3.5495965 gap17=.1971858; n4 S20² gap17=.4295913
  - w1 README explicitly UNPROVED; w2 negative-coverage; w4 README partial/no proof; root PHASE8_RESULTS honest
- **Proof gaps:**
  - No proof of H≥(17/16)L_n or H floor or H2 collision/norm floor for all n all window global minimizers.
  - No certified-global violation either; global optimality open (p*, n2 s<1, n4). No unconditional Θ bound.
- **Prior-art note:**
  - Phase7 H floor β0 route; phase7 linear K/H2 fragments
- **Notes:**
  - Tightest known window point u1 hyperplane H; outside-window crystals fail; window/global structure essential.

### P8-EXACT-REDUCTIONS — Exact reductions verified: H≥(17/16)L_n ⇒ TRMI(1/16); H2≥(17/16)L_n ⇔ qx≤m^{1/16} ⇔ norm²≤m^{17/16}; constant floors; conditional only

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Iq=L_n−nΛln(1/s)≤L_n (Λ≥0, ln(1/s)≥0). H≥(17/16)L_n ⇒ nΔ=H−L_n≥L_n/16≥Iq/16 ⇒ nΔ≥(1/16)Iq, i.e. TRMI(1/16). Then Phase-7 rigorous integration gives conditional Θ≤3.3141480544 (β=1/16). H2=−lnΣp²=L_n+ln(1/qx) exactly; H≥H2; H2≥(17/16)L_n ⇔ ln(1/qx)≥L_n/16 ⇔ qx≤m_n^{1/16} ⇔ norm²≤m_n^{17/16}. H≥(17/16)nlnθ=1.27421576n ⇒ H≥(17/16)L_n since L_n≤nlnθ; H≥(2/3)nln7=1.29727343n stronger, implies target and TRMI(β0) with β0=.08172655709>1/16. Any H≥L_n+c n gives TRMI(β) for β≤c/lnθ; β=1/16 needs c≥lnθ/16=.07495386797. u1 face norm floor ||p||²≤7^{-2n/3} applies only u1 face, not automatically s>u1 global minimizers. All conditional on unproved entropy gap.
- **Evidence files:**
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md
  - runs/phase8/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase8/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase8_report.txt
- **Laws checked:**
  - Iq identity exact; L_n≤nlnθ (m_n≥θ^{-n}); H≥H2 (Renyi-2 entropy≤Shannon); qx=norm²/m; m^{1/16} vs m^{17/16} equivalence exact
  - constant (2/3)ln7−17/16 lnθ=.02305768>0; lnθ/16=.07495387; β0=δ0/lnθ=.08172655709>1/16
- **Exact checks / receipts:**
  - w5 intervals: 17/16 lnθ=1.2742157555538116; (2/3)ln7=1.297273432703542; margin .02305767714973; δ0=.09801154512; β0 interval .0817264431–..5647 >.0625
  - w1/w4/w5 equivalence flags agree on all rows; my arithmetic constants match
  - w4 H deformation s=.6 passes H/H2 gap17 (+.138275) and TRMI(1/16)/β0 but fails TRMI(1/8) (ratio .116945): gaps only sufficient for weaker beta, not 1/8
- **Proof gaps:**
  - Reductions are exact but hypotheses (H gap/H2 floor/H floor) are unproved; conditional Θ bounds only.
- **Prior-art note:**
  - w1/w5 phase8 reductions; Phase7 integration/β0
- **Notes:**
  - No complete proof; no unconditional Θ bound.

### P8-FACE-AND-GLOBAL-SEARCH-NEGATIVE — u1 face & s>u1 global searches: no violation; p_H near-u1 tie corrected as FISTA artifact; global interior open

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** u1 face search w2: n1 all7 vertices; n2 400 random LP vertices max norm² .0610242<bound (max ratio .78032), minH2 margin +.24805; n3 357 points (56 affine hyperplane cosets+uniform+300 LP vertices) minH=ln49 equality, max norm²=1/49, max atom .0273843=m cap, max ratio .933165, min margins +.069173; n4 40 sampled hyperplanes+80k products max norm² .004711, minH5.419458, margins +.32260/+.26094; n5 5 sampled lines; 0 violations; n4 full face not enumerated (dim1776,N2401). w4 targeted n3 multi-start FISTA from p1⊗p2/p_H/refined/random at s=.5552,.556,.56,.57,.58,.59,.60 finds best m .0273917130,.0274161659,.0275362449,.0276806425,.0280413002,.0282464671,.0284379907; all pHtie=False; gaps17 .5509→.2659, gap23 .4814→.1566, beta .2400→.1453. **w4 phase7 pH tie artifact:** direct energies at .5552 E(p_H)=.0273934186371 vs E(p1⊗p2)=.0273917200142 (diff+1.699e−6); .60 diff+4.256e−4; p1⊗p2 lower all s>u1; p_H not global. No global window counterexample; global-min TRMI on strictly (u1,.6] OPEN.
- **Evidence files:**
  - runs/phase8/pod_e_entropy/members/c7-e-w2/outputs/01_face_entropy_search.json
  - runs/phase8/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase8/pod_e_entropy/members/c7-e-w4/outputs/global_search_n3.json
  - runs/phase8/pod_e_entropy/members/c7-e-w4/outputs/ph_artifact_check.json
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md
- **Laws checked:**
  - FISTA numeric best is not a global certificate; direct feasible p1⊗p2 strictly beats pH for s>u1
  - u1 face norm floor only u1; s>u1 global minimizers not in ker R_n∩Δ; separate open lemma
- **Exact checks / receipts:**
  - my energies at .5552 E_pH−E_p1⊗p2=+1.699e−6 etc match w4 ph_artifact_check; targeted FISTA finds m lower .0273917130 at .5552
  - w2 face JSON violations0; n3 minH=ln49; w5 PASS all table rows; outside crystal fails
  - w4 global_search_n3 pH_is_global_tie False all rows
- **Proof gaps:**
  - No proof of entropy gap; no global counterexample; global optimality p*/n2 s<1/n4 open; n4 full face unenumerated.
- **Prior-art note:**
  - w2 phase8 face search; w4 ph artifact/global search; phase7 tie
- **Notes:**
  - Negative coverage and corrected artifact; no complete proof.

### P8-LINEAR-K-AND-PRIOR-FRAGMENTS — Prior valid fragments stand: linear K^⊥ H≥(2/3)nln7 (k≤n/3) and u1-face H2 conjecture; stationary theorem; phase6 refutations; conditional Θ bounds unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Phase7 proved linear K≤F7^n hitting{3,4}: dimK≤n/3; uniform K^⊥ H=(n−k)ln7≥(2/3)nln7; ratio≥δ0/lnθ=.08172655709>1/16; direct sums attain .093411. This covers only linear Fourier support (u1 face subclass); nonlinear u1 face not covered; s>u1 global minimizers not covered. u1-face H2/norm floor ||p||²≤7^{-2n/3} unproved general. Phase5 stationary-class theorem, phase6 u1 global counterexample ratio .09341109195<1/8 and all-KKT/SOCS refutation remain. Conditional Θ bounds from phase7: β=1/16→3.3141480544, 1/32→3.3161364819, .09→3.3121615592, β0→3.3127793430, .005→3.3174837906, all <θ, conditional on unproved TRMI(β). No new global cert: K1 gap .000491897 unchanged.
- **Evidence files:**
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md
  - runs/phase8/pod_e_entropy/members/c7-e-w1/README.md
- **Laws checked:**
  - phase7 polynomial proof and reduction valid; no new proof in phase8
  - conditional bounds only; no unconditional Θ; no finite-only claim
- **Exact checks / receipts:**
  - phase7 receipts; w5 phase8 harness re-verifies constants/implications and phase8 table consistency; w5 PASS 5 checks
  - w4/w1 entropy table current values correct; w4 README corrected u1 p1 row .230851/.279650
- **Proof gaps:**
  - No all-n entropy gap or weak TRMI proof; no unconditional bound; s>u1 global minimizers open.
- **Prior-art note:**
  - Phase5 stationary theorem; phase6 refutations; phase7 polynomial/conditional bounds
- **Notes:**
  - Only new phase8 material is exact margin table, negative searches, corrected artifact; no proof/counterexample.

### P8-ROOT-DOCS-AUDIT — Pod E PHASE8_RESULTS: honest UNPROVED; no proof/counterexample claim; minor numeric/label slips in table/threshold narrative to fix

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** PHASE8_RESULTS honest: no proof of entropy-gap H≥17/16L, H floor, H2/collision form; no certified-global violation; all known window candidates pass; tightest u1 hyperplane; outside crystals fail; global-minimizer TRMI strictly (u1,.6] open; phase7 artifact corrected; conditional bounds only; corridor unchanged. Minor slips: (1) sec1 outside s=.7 says 'H=2.48173<2.54843' — correct target is (17/16)L=2.486541 (gap −.004812); 2.54843 is unrelated (~17/16*2.3985). (2) sec1 table/labels: row 'p2⊗p2 n4 H=5.470932 gap17 .429591' is n4 S20⊗S20; u1 p2⊗p2 has H=5.693069, gap17 .596206, H2 gap .405211. Text 'n=4 p2⊗p2 gap17 .429591; n=4 S20² .429591' conflates. (3) Sec0 'w5 independent soon' stale; w5 PASS 5/5 done. (4) w5 narrative uses old approximations S62 L≈3.55965/gap17≈.186 and n4≈.374; correct S62 L=3.549597,gap17=.197186; S20² gap17=.429591; main table has correct values. (5) w4 README u1 p1 row earlier stale .04280/.09160 then corrected to .230851/.279650; current JSON correct after rerun. No overclaim of proof.
- **Evidence files:**
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md
  - runs/phase8/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase8_report.txt
  - runs/phase8/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase8/pod_e_entropy/members/c7-e-w1/README.md
- **Laws checked:**
  - root explicitly UNPROVED/no violation; no unconditional Θ; H deformation non-global passes gap but fails TRMI1/8 correctly explained
  - numeric slips are documentation; main conclusions unaffected
- **Exact checks / receipts:**
  - grep PHASE8_RESULTS sec1 threshold 2.54843 vs correct 2.486541; table p2⊗p2/S20² mismatch w4 table; w5 narrative outdated approximations vs its interval table
  - w1/w4/w5/current JSON margins agree; my arithmetic matches
- **Proof gaps:**
  - Root table/threshold minor arithmetic/label errors (not proof claims); main unproved status honest.
- **Prior-art note:**
  - Pod E phase8 root/worker docs
- **Notes:**
  - No complete proof exists; no certified counterexample; no unconditional Θ bound.

### P8-L1 — Known canonical union90 size-22 Aut-orbits all lifts UNSAT; resumed searches did not complete/exhaust; no22-set; alpha(Q^2) in{21,22}.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO EXACT VALUE (BOUNDS [21,22] UNCHANGED)  |  **Auditor:** c7-v-w3
- **Claim:** Known canonical union90 size-22 Aut-orbits all lifts UNSAT; resumed searches did not complete/exhaust; no22-set; alpha(Q^2) in{21,22}.

### P8-L2 — W5 phase8 exact orbit closure over known patterns + SA penalty search; w2 phase8 summary values unchanged/theta-tightness/H3 exact certificates.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL / NEGATIVE (NOT EXHAUSTIVE)  |  **Auditor:** c7-v-w3
- **Claim:** W5 phase8 exact orbit closure over known patterns + SA penalty search; w2 phase8 summary values unchanged/theta-tightness/H3 exact certificates.

### P8-L3 — Rigorous alpha bounds21<=alpha(Q^2)<=22; phase6 exact rho2(Q) U1/U2 certificates/C threshold stand.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED RESULTS  |  **Auditor:** c7-v-w3
- **Claim:** Rigorous alpha bounds21<=alpha(Q^2)<=22; phase6 exact rho2(Q) U1/U2 certificates/C threshold stand.

### P8-S1 — u1 face P_n=ker R_n∩Delta; analytic H>=n ln theta for all p in P_n via p_x<=theta^-n; target H>=(2/3)n ln7 verified on samples/structured candidates but UNPROVED for general nonuniform face; no counterexample.

- **Pod/source:** ?  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PARTIAL PROVED (WEAKER FLOOR) + OPEN TARGET ENTROPY FLOOR  |  **Auditor:** c7-v-w3
- **Claim:** u1 face P_n=ker R_n∩Delta; analytic H>=n ln theta for all p in P_n via p_x<=theta^-n; target H>=(2/3)n ln7 verified on samples/structured candidates but UNPROVED for general nonuniform face; no counterexample.

### P8-S2 — General weak TRMI(β) on [u1,3/5] all global minimizers and closure remain OPEN; uniform-code u1 subcase from phase7 remains valid; no new proof/counterexample/closure.

- **Pod/source:** ?  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN / CONDITIONAL (SUBCASE ONLY)  |  **Auditor:** c7-v-w3
- **Claim:** General weak TRMI(β) on [u1,3/5] all global minimizers and closure remain OPEN; uniform-code u1 subcase from phase7 remains valid; no new proof/counterexample/closure.

### S8-01 — Phase8 Pod S entropy-floor/weak-TRMI status: NO proof and NO counterexample for the general u1-face entropy floor H(p)>=(2/3)n ln7 or the stronger sufficient Renyi-2 target ||p||^2<=7^{-2n/3} (equivalently H2(p)>= (2/3)n ln7) for all p in P_n=ker R_n cap Delta. n=1,2,3 samples/LP vertices/local searches all satisfy both; exact equality at n=3 u1 hyperplane p uniform on H=131 vertex: H=H2=ln49=(2/3)*3ln7, ||p||^2=1/49=7^{-2}; no p below floor/higher collision found. Exact missing lemma: prove ||p||^2<=7^{-2n/3} for all p in P_n (or H>=(2/3)nln7 directly); Fourier Parseval equivalent sum|p_hat|^2<=7^{n/3}; no proof/counterexample. General face is not convex hull of linear-code/subgroup uniforms (n=2 has nonuniform extreme points support21, H~2.8465).

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: ENTROPY FLOOR/H2 COLLISION TARGET UNPROVED AND NO COUNTEREXAMPLE; EXACT MISSING LEMMA ISOLATED; EXACT EQUALITY AT HYPERPLANE  |  **Auditor:** c7-v-w4
- **Claim:** Phase8 Pod S entropy-floor/weak-TRMI status: NO proof and NO counterexample for the general u1-face entropy floor H(p)>=(2/3)n ln7 or the stronger sufficient Renyi-2 target ||p||^2<=7^{-2n/3} (equivalently H2(p)>= (2/3)n ln7) for all p in P_n=ker R_n cap Delta. n=1,2,3 samples/LP vertices/local searches all satisfy both; exact equality at n=3 u1 hyperplane p uniform on H=131 vertex: H=H2=ln49=(2/3)*3ln7, ||p||^2=1/49=7^{-2}; no p below floor/higher collision found. Exact missing lemma: prove ||p||^2<=7^{-2n/3} for all p in P_n (or H>=(2/3)nln7 directly); Fourier Parseval equivalent sum|p_hat|^2<=7^{n/3}; no proof/counterexample. General face is not convex hull of linear-code/subgroup uniforms (n=2 has nonuniform extreme points support21, H~2.8465).
- **Evidence files:**
  - runs/phase8/pod_s_spectral/w1_face_fourier/README.md
  - runs/phase8/pod_s_spectral/w1_face_fourier/outputs/summary.json
  - runs/phase8/pod_s_spectral/w5_phase8_audit/README.md
  - runs/phase8/pod_v_verify/c7-v-w4/outputs/audit_face_dims.out
- **Laws checked:**
  - P_n={p>=0,sum1: Fourier p_hat(f)=0 for f in B^n minus0}, B={0,±1,±2}; dim kernel 7^n-5^n+1
  - H(p)>=H2(p)=-ln||p||^2; ||p||^2<=7^{-2n/3} => H2>=(2/3)nln7
  - exact hyperplane n3: support49 uniform => ||p||^2=1/49=7^{-2n/3}, H=2ln7
- **Exact checks / receipts:**
  - Independent audit_face_dims.out: n2 constraints24 rank24 kernel25 affine24; n3 constraints124 rank124 kernel219 affine218, matching w5 face_cert. w5 audit PASS; w1 summary n1 minH1.52764>1.29727, n2 minH2.91345 (lead/adaptive min2.84653) >target2.59455, n3 random minH4.47859/4.46275>target3.89182, hyperplane exact equality; max collisions n2 .06317<.07468, n3 random .01596<.020408 equality hyperplane. All samples not proof; no counterexample.
- **Proof gaps:**
  - No proof ∥p∥²≤7^{-2n/3} or H≥(2/3)nln7 for general P_n; Fourier uncertainty/atom cap insufficient; only linear-code/subgroup class solved; n≤3 sampled.
- **Prior-art note:**
  - Phase7 linear-code floor; phase8 face sampling and collision target.

### S8-02 — Exact u1 face reformulation verified: at s=u1, W_u1 eigenvalues 1+2u1 cos(2πk/7) zero exactly k=±3; R_n=W_u1^{tensor n}-theta^{-n}J_n has zero eigenvalues exactly on frequencies {0} union Z (some coordinate in {3,4}); P_n=ker R_n cap Delta = {p>=0,sum1: hat p(f)=0 for all f in B^n minus{0}}, B={0,±1,±2}, dim ker R_n=7^n-5^n+1. For p in P_n, W^np=theta^{-n}1 and p_x<=theta^{-n}, hence H(p)>=n ln theta (proved all n); target H>=(2/3)nln7 is stronger. n=1 dim3 (affine2), n2 kernel25 affine24, n3 kernel219 affine218; rank of cos/sin constraints 24,124 full.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PROVED/EXACT FRAGMENT: FOURIER FACE STRUCTURE/DIMS AND POINTWISE P_X<=THETA^{-N}, H>=N LN THETA; STRONGER FLOOR OPEN  |  **Auditor:** c7-v-w4
- **Claim:** Exact u1 face reformulation verified: at s=u1, W_u1 eigenvalues 1+2u1 cos(2πk/7) zero exactly k=±3; R_n=W_u1^{tensor n}-theta^{-n}J_n has zero eigenvalues exactly on frequencies {0} union Z (some coordinate in {3,4}); P_n=ker R_n cap Delta = {p>=0,sum1: hat p(f)=0 for all f in B^n minus{0}}, B={0,±1,±2}, dim ker R_n=7^n-5^n+1. For p in P_n, W^np=theta^{-n}1 and p_x<=theta^{-n}, hence H(p)>=n ln theta (proved all n); target H>=(2/3)nln7 is stronger. n=1 dim3 (affine2), n2 kernel25 affine24, n3 kernel219 affine218; rank of cos/sin constraints 24,124 full.
- **Evidence files:**
  - runs/phase8/pod_s_spectral/w1_face_fourier/README.md §1
  - runs/phase8/pod_s_spectral/w5_phase8_audit/outputs/face_cert.json
  - runs/phase8/pod_v_verify/c7-v-w4/outputs/audit_face_dims.out
- **Laws checked:**
  - W_u eigenvalues 1+u*2cos(2pi k/7): zero at k=3,4; R_n=W^tensor n -theta^{-n}J_n PSD kernel frequencies {0}∪Z
  - Fourier orthogonality/rank: constraints B^n minus0 independent (rank5^n-1)
- **Exact checks / receipts:**
  - My audit_face_dims.out independently builds Fourier matrices: n2 freqs24 real rank24 complex rank24 kernel25 affine24; n3 freqs124 rank124 kernel219 affine218. w5 face_cert exact dims match. W_u PSD/eigenvalues and u1 hyperplane identity independently verified phase6 (audit_face_counterexample.out: Wpart=theta^-3 1 all343 x). Exact; no overclaim.
- **Proof gaps:**
  - H>=n ln theta is weaker than target (2/3)nln7; stronger H2/entropy floor unproved; p_x cap equality possible.
- **Prior-art note:**
  - Phase6 W_u PSD/u1 kernel; phase7 R30/face; phase8 rank certification.

### S8-03 — Rigorous reductions: for window global minimizer p, L=-ln m_n, H=H(p), I_q=L_n-nLambda ln(1/s)<=L_n. H>=(17/16)L_n => nDelta=H-L_n>=L_n/16>=I_q/16 => TRMI(1/16) (then phase7 conditional Theta<=3.3141480544<theta). H>=H2=L_n+ln(1/q_x); sufficient H2>=(17/16)L_n <=> q_x<=m_n^{1/16} <=> ||p||^2<=m_n^{17/16}. Constant floor H>=(17/16)nln theta=1.27421575n implies target; H>=(2/3)nln7=1.29727343n is stronger, implies H>=(17/16)L_n (since L_n<=nln theta) and TRMI(beta0) beta0=.081726557>1/16. Any H>=L_n+c n gives TRMI(beta<=c/ln theta); beta=1/16 needs c>=ln theta/16=.074953868. On u1 face H2 target is ||p||^2<=7^{-2n/3}; this is u1 only, does NOT automatically extend to s>u1 global minimizers. All conditional/unproved for general; no unconditional Theta bound.

- **Pod/source:** S  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID PROVED REDUCTIONS/CONDITIONAL LEMMA; H>=(17/16)L_N OR H>=(2/3)NLN7 OR H2 FLOOR UNPROVED GENERAL; U1 FACE FLOOR ONLY  |  **Auditor:** c7-v-w4
- **Claim:** Rigorous reductions: for window global minimizer p, L=-ln m_n, H=H(p), I_q=L_n-nLambda ln(1/s)<=L_n. H>=(17/16)L_n => nDelta=H-L_n>=L_n/16>=I_q/16 => TRMI(1/16) (then phase7 conditional Theta<=3.3141480544<theta). H>=H2=L_n+ln(1/q_x); sufficient H2>=(17/16)L_n <=> q_x<=m_n^{1/16} <=> ||p||^2<=m_n^{17/16}. Constant floor H>=(17/16)nln theta=1.27421575n implies target; H>=(2/3)nln7=1.29727343n is stronger, implies H>=(17/16)L_n (since L_n<=nln theta) and TRMI(beta0) beta0=.081726557>1/16. Any H>=L_n+c n gives TRMI(beta<=c/ln theta); beta=1/16 needs c>=ln theta/16=.074953868. On u1 face H2 target is ||p||^2<=7^{-2n/3}; this is u1 only, does NOT automatically extend to s>u1 global minimizers. All conditional/unproved for general; no unconditional Theta bound.
- **Evidence files:**
  - runs/phase8/pod_s_spectral/w4_poly_uncert/README.md
  - runs/phase8/pod_s_spectral/w4_poly_uncert/outputs/02_collision_relaxations.json
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md §0(2)
- **Laws checked:**
  - nDelta=H-L_n; I_q=L_n-nLambda ln(1/s)<=L_n
  - H>=H2=-ln sum p^2 = L_n+ln(1/q_x) when sum p^2=1/q_x? q_x=sum p^2/m; H2=-ln sum p^2=L_n+ln(1/q_x)
  - beta=1/16 requires H-L_n>=L_n/16 <=> H>=(17/16)L_n; constant floor H>=c n >... L_n<=n ln theta
- **Exact checks / receipts:**
  - Read w4 collision_relaxations/w4 README/Pod E root; algebra checked. Examples: hyperplane H=3.89182030=17/16 L_n margin +.06917303; p* margin+.265869; S62+.197186; S65+.228209; n2 S20+.214796; outside n2 crystal s=.7 margin -.004812 (fails 17/16L despite passing? H=2.481728 vs17/16*2.340274=2.4865). Exact missing general inequality; samples only. No overclaim.
- **Proof gaps:**
  - No proof entropy gap H>=(17/16)L_n / H>=(2/3)nln7 / collision floor for all global minimizers; u1 face open; s>u1 separate; outside crystals fail.
- **Prior-art note:**
  - Phase2/4 TRMI/entropy; phase8 entropy-gap target.

### S8-04 — u1 face sampling/search finite evidence (no counterexample): n=1 all7 vertices minH1.527638>floor1.297273; n=2 random LP vertices minH2.846534/2.901346/2.903958/2.913449 (different searches), all >target2.594547, min below margin .252; 150-1500 random LP vertices all H>=2lnθ=2.398524 and 0 below target; n=3 random LP vertices 30-120 minH4.462745/4.478591/4.482582, all >target3.891820; hyperplane equality H=3.891820, support49, residual ~1e-15; n4 samples/products minH5.419458 >target 2/3*4ln7=5.188? and products; max collision n2 .06317316/0.0608271/0.06133 < target .07467971; n3 hyperplane collision1/49=.020408163=target equality, random collision min .01331/.01596<target; no p below entropy floor or above collision target found; local descent n3 best4.43484>target. Samples only, not exhaustive/global proof.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE LAB / NEGATIVE SEARCH: NO ENTROPY-FLOOR OR COLLISION-TARGET COUNTEREXAMPLE AT N<=4 SAMPLED; SAMPLES NOT PROOF  |  **Auditor:** c7-v-w4
- **Claim:** u1 face sampling/search finite evidence (no counterexample): n=1 all7 vertices minH1.527638>floor1.297273; n=2 random LP vertices minH2.846534/2.901346/2.903958/2.913449 (different searches), all >target2.594547, min below margin .252; 150-1500 random LP vertices all H>=2lnθ=2.398524 and 0 below target; n=3 random LP vertices 30-120 minH4.462745/4.478591/4.482582, all >target3.891820; hyperplane equality H=3.891820, support49, residual ~1e-15; n4 samples/products minH5.419458 >target 2/3*4ln7=5.188? and products; max collision n2 .06317316/0.0608271/0.06133 < target .07467971; n3 hyperplane collision1/49=.020408163=target equality, random collision min .01331/.01596<target; no p below entropy floor or above collision target found; local descent n3 best4.43484>target. Samples only, not exhaustive/global proof.
- **Evidence files:**
  - runs/phase8/pod_s_spectral/w2_entropy_search/outputs/01_search_n2.json
  - runs/phase8/pod_s_spectral/w2_entropy_search/outputs/02_search_n3.json
  - runs/phase8/pod_s_spectral/w2_entropy_search/outputs/03_collision_n2.json
  - runs/phase8/pod_s_spectral/w3_extreme_face/outputs/01_face_sampling.json
  - runs/phase8/pod_s_spectral/w4_poly_uncert/outputs/01_face_vertex_search.json
- **Laws checked:**
  - face vertices support<=5^n, positive solution of Fourier zero constraints; random LP objectives sample extreme points
  - entropy floor target (2/3)n ln7 and H2/collision target 7^{-2n/3}
- **Exact checks / receipts:**
  - Read w1/w2/w3/w4 outputs. n2 targets: floorH2.5945469, collision.0746797; n3 floor3.8918203, collision.02040816. Hyperplane exact equality verified w1/w5 and my phase6 exact values. Lead n2 H2.9013>target; w5 audit lead candidate PASS; no below-target found. All finite sampled; no proof.
- **Proof gaps:**
  - Sampling finite; n>=4 full face not enumerated; no proof all P_n; no certified-global s>u1 counterexample; entropy floor open.
- **Prior-art note:**
  - Phase7 face search; phase8 entropy/collision searches.

### S8-05 — n2 face structure: not all extreme points are uniform on subgroups/codes; P_2 has nonuniform vertices (support21, unequal weights, minH~2.846534); no dimension-1 hitting code at n=2 (Alon-Furedi n>=3k would need n>=3) yet P2 nonuniform vertices exist. n3 hyperplane uniform on H (support49) is a vertex attaining H=H2=2ln7 and collision1/49=7^{-2}; linear collision oracle 1_H is fixed point to 4e-16. n3 coset mixtures of 7 cosets uniform have norm2=1/49*sum w_c^2<=1/49, H=ln49+H(w)>=ln49 (only equality at uniform? H(w)>=0; yes); random Dirichlet mixtures min norm2 .00316 max .01097<1/49, entropy >ln49; hyperplane is max collision/min entropy among coset mixtures. Pair top1+top2 collision LP at n2 gives bound .090795 > target .074680 insufficient; atom/autocorrelation LPs give theta^{-n} > target; need quadratic/factorizable p*p or nonlinear entropy constraints.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COMPUTED/STRUCTURAL FINITE FACTS + NEGATIVE RELAXATION DIAGNOSTICS; NONUNIFORM P2 VERTICES AND COSET MIXTURES UNDERSTOOD; GENERAL FLOOR OPEN  |  **Auditor:** c7-v-w4
- **Claim:** n2 face structure: not all extreme points are uniform on subgroups/codes; P_2 has nonuniform vertices (support21, unequal weights, minH~2.846534); no dimension-1 hitting code at n=2 (Alon-Furedi n>=3k would need n>=3) yet P2 nonuniform vertices exist. n3 hyperplane uniform on H (support49) is a vertex attaining H=H2=2ln7 and collision1/49=7^{-2}; linear collision oracle 1_H is fixed point to 4e-16. n3 coset mixtures of 7 cosets uniform have norm2=1/49*sum w_c^2<=1/49, H=ln49+H(w)>=ln49 (only equality at uniform? H(w)>=0; yes); random Dirichlet mixtures min norm2 .00316 max .01097<1/49, entropy >ln49; hyperplane is max collision/min entropy among coset mixtures. Pair top1+top2 collision LP at n2 gives bound .090795 > target .074680 insufficient; atom/autocorrelation LPs give theta^{-n} > target; need quadratic/factorizable p*p or nonlinear entropy constraints.
- **Evidence files:**
  - runs/phase8/pod_s_spectral/w1_face_fourier/outputs/01_face_vertices.json
  - runs/phase8/pod_s_spectral/w1_face_fourier/outputs/02_renyi2_collision.json
  - runs/phase8/pod_s_spectral/w4_poly_uncert/outputs/02_collision_relaxations.json
  - runs/phase8/pod_s_spectral/w3_extreme_face/outputs/02_renyi2_checks.json
- **Laws checked:**
  - extreme points of P_n support<=5^n and Fourier constraints independent on support; nonuniform vertices exist
  - coset mixture formula norm2=(1/49)sum w_c^2, H=ln49+H(w)
  - linear programming atom/autocorrelation relaxations give theta^{-n} (max) >7^{-2n/3}, so cannot prove floor
- **Exact checks / receipts:**
  - Read w1 face vertices/collision, w4 collision_relaxations, w3 renyi2_checks. w4 max_atom/autocorrelation LP equals theta^{-n}: n2 .09085197 > target .07467971; n3 .02738429> .02040816. w3 M2 bound .090795>target. Hyperplane values exact. Valid finite/structural facts; no claim of general proof.
- **Proof gaps:**
  - General P_n entropy/collision floor open; linear relaxations insufficient; n>=4 full face unclassified; no proof.
- **Prior-art note:**
  - Phase7 face structure; phase8 vertex/collision relaxations.

### S8-06 — Linear-code/subgroup class sharpness (phase7 theorem reused): uniform p on K^perp with linear hit-property K (every nonzero codeword has coordinate in{3,4}) is a u1 face global minimizer; Alon-Furedi gives dim K<=n/3, hence H=H2=(n-k)ln7 >= (2/3)nln7 and collision ||p||^2=7^{-(n-k)}<=7^{-2n/3} with equality at k=n/3. Direct sums of K0=span(1,2,3) attain equality H=H2=(2/3)nln7, ratio .093411091947. TRMI(1/16) proved on this linear uniform-code subclass (R>=.081726557>1/16). Exact minimum over all K not proved; linear K cannot drive ratio0/refute floor on this class; nonlinear extreme points (n2 support21) not covered. No phase8 change to rate bound; no new counterexample.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** PRIOR/VALID SHARPNESS ON LINEAR-CODE UNIFORM CLASS: H=H2 FLOOR EQUALITY AT K=N/3; NOT GENERAL P_N; NO EXACT MIN OVER ALL K  |  **Auditor:** c7-v-w4
- **Claim:** Linear-code/subgroup class sharpness (phase7 theorem reused): uniform p on K^perp with linear hit-property K (every nonzero codeword has coordinate in{3,4}) is a u1 face global minimizer; Alon-Furedi gives dim K<=n/3, hence H=H2=(n-k)ln7 >= (2/3)nln7 and collision ||p||^2=7^{-(n-k)}<=7^{-2n/3} with equality at k=n/3. Direct sums of K0=span(1,2,3) attain equality H=H2=(2/3)nln7, ratio .093411091947. TRMI(1/16) proved on this linear uniform-code subclass (R>=.081726557>1/16). Exact minimum over all K not proved; linear K cannot drive ratio0/refute floor on this class; nonlinear extreme points (n2 support21) not covered. No phase8 change to rate bound; no new counterexample.
- **Evidence files:**
  - runs/phase8/pod_s_spectral/w1_face_fourier/README.md §2
  - runs/phase8/pod_s_spectral/w1_face_fourier/outputs/summary.json
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md §0
- **Laws checked:**
  - Alon-Furedi degree2n>=6k => k<=n/3
  - H=(n-k)ln7, H2=(n-k)ln7; collision7^{-(n-k)}<=7^{-2n/3} iff k<=n/3
  - TRMI ratio R>=delta0/ln theta=.081726557
- **Exact checks / receipts:**
  - Phase7 audit_hitting_codes.out verified direct sums k1..5; phase7 exact hyperplane; w1 phase8 summary repeats rate<=1/3/equality; my phase8 audit_face_dims confirms face dims. No new phase8 counterexample. Valid sharpness on linear subclass only.
- **Proof gaps:**
  - Nonlinear/nonuniform general P_n floor open; n2 nonuniform vertices; exact minimum over all linear K not proved; s>u1 separate.
- **Prior-art note:**
  - Phase7 Alon-Furedi/linear-code theorem; phase8 face framework.

### S8-07 — s>u1 global minimizers / entropy gap: u1 face P_n does NOT automatically cover s>u1; global minimizers for s>u1 are not in ker R_n∩Delta. Known window candidates all satisfy H>=(17/16)L_n and H>=(2/3)nln7? Check p_H KKT non-global at s=.6 H=ln49=3.891820: (17/16)L_n=17/16*3.532748=3.753544 margin+.138275; p* n3 s=.6 H=4.048400 margin+.265869; S62+.197186; S65+.228209; n2 S20+.214796; p1,p2,p1⊗p2,n4 p2⊗p2 pass. Outside-window n2 crystal s=.7 H=2.481728 vs17/16 L_n=17/16*2.340274=2.48654 margin -.004812 FAIL; s=.8 fail. Targeted multistart global search at s=.5552,.556,.56,.57,.58,.59,.60 best energies .0273917130,.0274161659,.0275362449,.0276806425,.0278496152,.0280413002,.0282464671,.0284379907; p_H not global at s>u1 (p1⊗p2 lower at .5552/.556; p_H tie artifact corrected); no certified-global counterexample; global TRMI/entropy open. No proof s>u1.

- **Pod/source:** S/E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/LAB + SCOPE: S>U1 GLOBAL MINIMIZER ENTROPY FLOOR/TRMI UNPROVED; KNOWN CANDIDATES PASS; OUTSIDE S=.7 CRYSTAL FAILS TARGET; NO CERTIFIED-GLOBAL COUNTEREXAMPLE; P_H TIE ARTIFACT CORRECTED  |  **Auditor:** c7-v-w4
- **Claim:** s>u1 global minimizers / entropy gap: u1 face P_n does NOT automatically cover s>u1; global minimizers for s>u1 are not in ker R_n∩Delta. Known window candidates all satisfy H>=(17/16)L_n and H>=(2/3)nln7? Check p_H KKT non-global at s=.6 H=ln49=3.891820: (17/16)L_n=17/16*3.532748=3.753544 margin+.138275; p* n3 s=.6 H=4.048400 margin+.265869; S62+.197186; S65+.228209; n2 S20+.214796; p1,p2,p1⊗p2,n4 p2⊗p2 pass. Outside-window n2 crystal s=.7 H=2.481728 vs17/16 L_n=17/16*2.340274=2.48654 margin -.004812 FAIL; s=.8 fail. Targeted multistart global search at s=.5552,.556,.56,.57,.58,.59,.60 best energies .0273917130,.0274161659,.0275362449,.0276806425,.0278496152,.0280413002,.0282464671,.0284379907; p_H not global at s>u1 (p1⊗p2 lower at .5552/.556; p_H tie artifact corrected); no certified-global counterexample; global TRMI/entropy open. No proof s>u1.
- **Evidence files:**
  - runs/phase8/pod_s_spectral/w4_poly_uncert/outputs/02_collision_relaxations.json
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md §0(5),§1
  - runs/phase8/pod_s_spectral/w3_extreme_face/outputs/01_face_sampling.json
- **Laws checked:**
  - u1 face floor does not extend to s>u1; entropy gap target H>=(17/16)L_n must be checked separately
  - known candidate margins; outside s=.7 crystal fails 17/16 L_n; p_H KKT at s=.6 non-global
- **Exact checks / receipts:**
  - Read Pod S w4/w3, Pod E PHASE8_RESULTS. Margins recomputed/read: p_H .6 margin+.138275; p* +.265869; S62+.197186; S65+.228209; S20+.214796; s=.7 crystal margin-.004812. p1⊗p2 energy lower than p_H at .5552/.556 by ~1.7e-6; no global counterexample. Numeric search not global certificate.
- **Proof gaps:**
  - s>u1 global minimizers unclassified; no entropy floor/weak TRMI proof; global optimality p*/n2 s<1 open; no certified-global counterexample.
- **Prior-art note:**
  - Phase7 KKT/face split; phase8 entropy-gap checks.

### S8-08 — Closure/H3 follow-up: Pod S phase8 focuses entropy-floor/weak-TRMI at u1 face and s>u1 candidates; no new H3 proof, upper bound, or closure result. Phase6/7 H3 status unchanged: universal finite C OPEN; no upper C; rigorous lower C>=1.444393408759857 Paley13 exact rational cert; C>=1.304518790971574 w4 rho2(Q) cert >theta(Q)/4; C>=1.272187 w1; C>=1.25 exact C5; Paley37 SCS numerical C~2.290852; H3 n=1 F2(Q)<theta impossible since 4C>=5.218075>thetaQ. No new H3 counterexample/upper claim in phase8 Pod S outputs.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PRIOR/OPEN: H3 UNIVERSAL C UNPROVED, NO C UPPER; RIGOROUS LOWER BOUNDS PHASE6 STAND; NO PHASE8 H3 ADVANCE  |  **Auditor:** c7-v-w4
- **Claim:** Closure/H3 follow-up: Pod S phase8 focuses entropy-floor/weak-TRMI at u1 face and s>u1 candidates; no new H3 proof, upper bound, or closure result. Phase6/7 H3 status unchanged: universal finite C OPEN; no upper C; rigorous lower C>=1.444393408759857 Paley13 exact rational cert; C>=1.304518790971574 w4 rho2(Q) cert >theta(Q)/4; C>=1.272187 w1; C>=1.25 exact C5; Paley37 SCS numerical C~2.290852; H3 n=1 F2(Q)<theta impossible since 4C>=5.218075>thetaQ. No new H3 counterexample/upper claim in phase8 Pod S outputs.
- **Evidence files:**
  - runs/phase6/pod_s_spectral/lead/outputs/phase6_corollaries.json
  - runs/phase8/pod_s_spectral/w1_face_fourier/README.md
- **Laws checked:**
  - phase8 Pod S outputs: entropy/face/weak-TRMI only; no H3 advance
  - phase6 exact certs unchanged read-only; H3 open
- **Exact checks / receipts:**
  - Reviewed all phase8 Pod S files: w1 face_fourier, w2 entropy_search, w3 extreme_face, w4 poly_uncert, w5 audit, lead outputs; no H3 claim. Phase6 audit receipts already established rigorous C lower bounds; not rerun phase8. No H3 overclaim.
- **Proof gaps:**
  - Constant H3 open; no upper C; no unbounded family; phase8 no change.
- **Prior-art note:**
  - Phase6 H3 exact certs; phase7 no H3 advance.

### S8-09 — Pod S phase8 docs/audit completeness: root PHASE8_RESULTS.md/json not yet present at audit cutoff 15:56-15:57 EST; lead outputs npy candidates, worker w1-w5 READMEs/outputs, w5 phase8 audit present. w5 audit PASS discrepancies []: face dims n2 24/25/24, n3 124/219/218; lead n2 candidate H=2.90134566411291>target2.5945468654 margin+.30680, maxp.08443<=theta^-2=.090852, Fourier residual2.9e-15, W2p residual5.1e-16; valid face point, no counterexample. Worker claims properly scoped: H>=(2/3)nln7 and H2/collision target unproved general; linear-code subclass solved; samples only; s>u1 separate; no unconditional Theta; no finite-only Theta; p_H KKT non-global at s>.6 (artifact corrected in Pod E root; Pod S w4 similarly notes). No overclaim found in phase8 Pod S docs; root not audited.

- **Pod/source:** S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: NO OVERCLAIM IN LEAD/WORKER PHASE8 POD S DOCS; PARTIAL/SAMPLE/OPEN LABELS CORRECT; ROOT ABSENT AT CUTOFF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase8 docs/audit completeness: root PHASE8_RESULTS.md/json not yet present at audit cutoff 15:56-15:57 EST; lead outputs npy candidates, worker w1-w5 READMEs/outputs, w5 phase8 audit present. w5 audit PASS discrepancies []: face dims n2 24/25/24, n3 124/219/218; lead n2 candidate H=2.90134566411291>target2.5945468654 margin+.30680, maxp.08443<=theta^-2=.090852, Fourier residual2.9e-15, W2p residual5.1e-16; valid face point, no counterexample. Worker claims properly scoped: H>=(2/3)nln7 and H2/collision target unproved general; linear-code subclass solved; samples only; s>u1 separate; no unconditional Theta; no finite-only Theta; p_H KKT non-global at s>.6 (artifact corrected in Pod E root; Pod S w4 similarly notes). No overclaim found in phase8 Pod S docs; root not audited.
- **Evidence files:**
  - runs/phase8/pod_s_spectral/w5_phase8_audit/outputs/verify_phase8_audit.log
  - runs/phase8/pod_s_spectral/w5_phase8_audit/outputs/verify_phase8_audit.json
  - runs/phase8/pod_s_spectral/lead/PHASE7_STATUS_NOTES.md
- **Laws checked:**
  - compare w5 audit/lead workers to independent receipts; check conditional vs unconditional; check exact vs sample labels
- **Exact checks / receipts:**
  - w5 verify_phase8_audit.log PASS discrepancies []; face_cert exact dims match my audit_face_dims.out; lead candidate values read; w1-w4 outputs finite samples explicitly labelled. Root absent at 15:56-15:57; all present lead/worker claims honest/open. No overclaim.
- **Proof gaps:**
  - Root PHASE8_RESULTS absent at cutoff; entropy floor/weak TRMI general open; no unconditional Theta.
- **Prior-art note:**
  - Phase8 Pod S deliverables.

### S8-10 — Pod E phase8 root corroboration (context only, not Pod S target): no proof of entropy-gap H>=(17/16)L_n or H>=(2/3)nln7 or H2/collision form; no certified-global violation; all known window candidates satisfy both floors/H2 forms; outside-window crystals fail; exact reductions H>=(17/16)L_n ⇒ TRMI(1/16); constant floor; p_H not global at s>u1 (p_H tie artifact corrected); u1 face n1-5 samples no violations; global search no counterexample; all conditional/no unconditional Theta. Consistent with Pod S phase8 evidence.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** PRIOR/CORROBORATION: POD E AGREES ENTROPY-GAP/WEAK-TRMI UNPROVED, NO COUNTEREXAMPLE; CONDITIONAL REDUCTIONS ONLY  |  **Auditor:** c7-v-w4
- **Claim:** Pod E phase8 root corroboration (context only, not Pod S target): no proof of entropy-gap H>=(17/16)L_n or H>=(2/3)nln7 or H2/collision form; no certified-global violation; all known window candidates satisfy both floors/H2 forms; outside-window crystals fail; exact reductions H>=(17/16)L_n ⇒ TRMI(1/16); constant floor; p_H not global at s>u1 (p_H tie artifact corrected); u1 face n1-5 samples no violations; global search no counterexample; all conditional/no unconditional Theta. Consistent with Pod S phase8 evidence.
- **Evidence files:**
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.md
  - runs/phase8/pod_e_entropy/PHASE8_RESULTS.json
- **Laws checked:**
  - Pod E reductions same as S8-03; entropy floor unproved; conditional weak TRMI
- **Exact checks / receipts:**
  - Read Pod E PHASE8_RESULTS headline; values consistent with Pod S w1-w5 and my receipts; no contradictory claim. Not independently rerun all Pod E searches; used as corroboration only.
- **Proof gaps:**
  - Same as S8-01/S8-03/S8-07; no proof/no counterexample.
- **Prior-art note:**
  - Phase8 Pod E root.

### ALL8-01 — FINAL ANSWER phase8: NO complete proof exists in audited Pod S/phase8 material. Entropy-floor H(p)>=(2/3)nln7, H2/collision target ||p||^2<=7^{-2n/3}, and weak-TRMI(beta>0) for all global minimizers remain UNPROVED; no counterexample found at n<=4 sampled or certified-global s>u1. Exact u1 face P_n Fourier structure/dims verified; H>=nln theta proved pointwise; H>=(2/3)nln7 unproved; linear-code uniform subclass is sharp (H=H2=(2/3)nln7 equality at n=3 hyperplane/direct sums; rate<=1/3; TRMI(1/16) proved there; cannot drive ratio0). n1-n3 face samples obey floor/collision target; n3 hyperplane equality; n2 nonuniform vertices exist; coset mixtures no lower entropy; linear relaxations atom/autocorrelation give theta^-n>target insufficient. s>u1 global minimizers separate; known candidates pass H>=(17/16)L_n, outside s=.7 crystal fails margin-.004812; p_H KKT non-global at s>.6; global non-certified; no certified-global counterexample. H>=(17/16)L_n/H constant floors conditional imply TRMI(1/16) and phase7 conditional Theta<=3.3141480544<theta, but are unproved; no unconditional Theta bound. H3 unchanged open/no upper; rigorous lower C>=1.444393409 Paley13 etc. Corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954. Pod S root PHASE8_RESULTS absent at 15:56-15:57 cutoff; lead/w1-w5 outputs/w5 audit PASS; no overclaim.

- **Pod/source:** ALL  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF; ENTROPY FLOOR/WEAK TRMI UNPROVED, NO COUNTEREXAMPLE; EXACT FACE STRUCTURE; LINEAR SUBCLASS SHARP; S>U1 OPEN; H3 OPEN; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase8: NO complete proof exists in audited Pod S/phase8 material. Entropy-floor H(p)>=(2/3)nln7, H2/collision target ||p||^2<=7^{-2n/3}, and weak-TRMI(beta>0) for all global minimizers remain UNPROVED; no counterexample found at n<=4 sampled or certified-global s>u1. Exact u1 face P_n Fourier structure/dims verified; H>=nln theta proved pointwise; H>=(2/3)nln7 unproved; linear-code uniform subclass is sharp (H=H2=(2/3)nln7 equality at n=3 hyperplane/direct sums; rate<=1/3; TRMI(1/16) proved there; cannot drive ratio0). n1-n3 face samples obey floor/collision target; n3 hyperplane equality; n2 nonuniform vertices exist; coset mixtures no lower entropy; linear relaxations atom/autocorrelation give theta^-n>target insufficient. s>u1 global minimizers separate; known candidates pass H>=(17/16)L_n, outside s=.7 crystal fails margin-.004812; p_H KKT non-global at s>.6; global non-certified; no certified-global counterexample. H>=(17/16)L_n/H constant floors conditional imply TRMI(1/16) and phase7 conditional Theta<=3.3141480544<theta, but are unproved; no unconditional Theta bound. H3 unchanged open/no upper; rigorous lower C>=1.444393409 Paley13 etc. Corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954. Pod S root PHASE8_RESULTS absent at 15:56-15:57 cutoff; lead/w1-w5 outputs/w5 audit PASS; no overclaim.
- **Evidence files:**
  - runs/phase8/pod_v_verify/c7-v-w4/submission.md
  - runs/phase8/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - entropy floor/collision target unproved general; sample evidence only
  - H>=(17/16)L_n or H>=(2/3)nln7 => TRMI(1/16)/beta0; conditional only
  - linear-code subclass sharp/equality; s>u1 separate; p_H non-global artifact corrected
  - H3 open; no unconditional Theta; corridor unchanged
- **Exact checks / receipts:**
  - Independent outputs: audit_face_dims.out (face ranks/dims exact n2 24/25/24 n3 124/219/218), phase7 receipts audit_weak_trmi.out/audit_hitting_codes.out (beta conditional bounds, rate<=1/3, ratio .093411/.0817266), phase6 audit_face_counterexample.out (u1 hyperplane exact). Read Pod S w1-w5/lead and Pod E root; all sample/open labels correct. No proof, no counterexample to floor; no unconditional Theta bound.
- **Proof gaps:**
  - Entropy floor H>=(2/3)nln7/H2 collision ∥p∥²≤7^{-2n/3} all P_n; s>u1 global minimizers; weak TRMI(beta>0) general; certified-global counterexample/ratio0; H3 C universal; no unconditional Theta.
- **Prior-art note:**
  - Phase7 weak-TRMI/coding; phase8 entropy floor/face searches.

### P8-U1-FACE-FLOORS — u1-face (nonlinear) entropy floor H(p)>=(2/3)n ln7 and stronger norm/Rényi2 floor ||p||_2²<=7^{-2n/3} for all p∈P_n=kerR_n∩Δ; any counterexample or exact certificate small n?

- **Pod/source:** c7-v-w5 independent search + Pod E w2/w3/w4 + Pod S w2/w3/w4  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN/NO COUNTEREXAMPLE: CONJECTURES HOLD ALL SAMPLED SMALL-N VERTICES AND KNOWN NONLINEAR POINTS; UNPROVED ALL P_N  |  **Auditor:** c7-v-w5
- **Claim:** u1-face (nonlinear) entropy floor H(p)>=(2/3)n ln7 and stronger norm/Rényi2 floor ||p||_2²<=7^{-2n/3} for all p∈P_n=kerR_n∩Δ; any counterexample or exact certificate small n?
- **Laws checked:**
  - my_independent_search
  - crosscheck
  - structure
  - conjecture_status
- **Exact checks / receipts:**
  - independent n1/n2/n3 LP/FW: 0 violations; n3 exact equality p_H norm²1/49,Hln49; n1/n2 strict margins
  - crosschecks Pod E/S agree best known norm² n2 .063173<.074680, n3=1/49, n1 .230851<.273276
  - no counterexample n<=3; n4 full face unsearched; no proof all n; nonlinear exact certificate none
- **Proof gaps:**
  - no all-n proof; finite sampling not exhaustive; n4+ full face open; nonlinear extreme points not covered by linear-code method
- **Prior-art note:**
  - linear-code equality prior phase7; u1 face prior phase6/7
- **Notes:**
  - independent n1/n2/n3 LP/FW: 0 violations; n3 exact equality p_H norm²1/49,Hln49; n1/n2 strict margins
  - crosschecks Pod E/S agree best known norm² n2 .063173<.074680, n3=1/49, n1 .230851<.273276
  - no counterexample n<=3; n4 full face unsearched; no proof all n; nonlinear exact certificate none

### P8-ENTROPY-GAP-POD-E — Entropy-gap lemma H(p)>=(17/16)L_n for all window global minimizers; sufficient H2/collision q_x<=m^{1/16} or ||p||²<=m^{17/16}; or constant floor H>=(2/3)nln7; no proof/counterexample.

- **Pod/source:** Pod E phase8 PHASE8_RESULTS/w1/w3/w4/w5  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** OPEN/NEGATIVE: NO ENTROPY-GAP PROOF; NO COUNTEREXAMPLE; VALID CORRECTION OF PHASE7 NUMERIC TIE  |  **Auditor:** c7-v-w5
- **Claim:** Entropy-gap lemma H(p)>=(17/16)L_n for all window global minimizers; sufficient H2/collision q_x<=m^{1/16} or ||p||²<=m^{17/16}; or constant floor H>=(2/3)nln7; no proof/counterexample.
- **Laws checked:**
  - status
  - reductions
  - u1_face_only
  - global_search_correction
- **Exact checks / receipts:**
  - no proof/no certified-global violation; reductions valid; tightest u1 hyperplane; outside s=.7 fails
  - w4 phase8 corrects previous p_H tie; p_H not global s>u1; numeric FISTA not certificate
  - s>u1 global entropy-gap and interior global certification open
- **Proof gaps:**
  - H>=(17/16)L_n all window global minimizers unproved; s>u1 separate; no global certification
- **Prior-art note:**
  - entropy programme prior phase0-7
- **Notes:**
  - no proof/no certified-global violation; reductions valid; tightest u1 hyperplane; outside s=.7 fails
  - w4 phase8 corrects previous p_H tie; p_H not global s>u1; numeric FISTA not certificate
  - s>u1 global entropy-gap and interior global certification open

### P8-LINEAR-RELAXATIONS — Max-atom and autocorrelation linear relaxations of u1 face too weak to prove norm floor; quadratic factorization/positivity needed.

- **Pod/source:** Pod S w4 + my understanding  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE RELAXATION OBSTRUCTION (DIAGNOSTIC)  |  **Auditor:** c7-v-w5
- **Claim:** Max-atom and autocorrelation linear relaxations of u1 face too weak to prove norm floor; quadratic factorization/positivity needed.
- **Laws checked:**
  - max_atom
  - conclusion
- **Exact checks / receipts:**
  - max atom/autocorr max=θ^{-n} > target all n1-3
  - strictly too weak; no counterexample, no proof
- **Proof gaps:**
  - not a proof of floor; nonlinear factorizability missing
- **Prior-art note:**
  - entropy programme
- **Notes:**
  - max atom/autocorr max=θ^{-n} > target all n1-3
  - strictly too weak; no counterexample, no proof

### P8-ALPHA-QH2 — Any new alpha(Q_H^2) 22-set or alpha=21 proof?

- **Pod/source:** Pod L phase8 w1/w3/w4/w5/lead + my spot checks  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** UNCHANGED/OPEN: 21<=ALPHA(Q_H^2)<=22; NO 22-SET; NO ALPHA=21 PROOF; NO OVERCLAIM ACCEPTED  |  **Auditor:** c7-v-w5
- **Claim:** Any new alpha(Q_H^2) 22-set or alpha=21 proof?
- **Laws checked:**
  - status
  - my_spot_check
  - overclaim_risk
- **Exact checks / receipts:**
  - known90 all valid size22 patterns; orbit sizes sum23912; w5 SA2.24M steps no new;5 sampled lifts UNSAT; no new22-set
  - w3/w4/w1/lead B&B/MILP time-limited/incomplete; fixedW only a1 and 10 a2 W supports infeasible; not exhaustion
  - alpha=21 unproved; 22-set not found; interval21-22
- **Proof gaps:**
  - exhaustive orbit enumeration incomplete; a>=3 not excluded; no 22-set found cannot become proof; MILP time limits not infeasibility
- **Prior-art note:**
  - Pod L prior phase6/7
- **Notes:**
  - known90 all valid size22 patterns; orbit sizes sum23912; w5 SA2.24M steps no new;5 sampled lifts UNSAT; no new22-set
  - w3/w4/w1/lead B&B/MILP time-limited/incomplete; fixedW only a1 and 10 a2 W supports infeasible; not exhaustion
  - alpha=21 unproved; 22-set not found; interval21-22

### P8-PRIOR-ART-HYGIENE — Prior art/novelty/hygiene and errata.

- **Pod/source:** c7-v-w5 prior art/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene and errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior classical/internal; no new proof
  - hygiene flags: Pod S lead .npy binaries; w1 partial invalid JSON; phase7 w4 tie retracted by phase8; Pod S/L roots absent at poll
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior classical/internal; no new proof
  - hygiene flags: Pod S lead .npy binaries; w1 partial invalid JSON; phase7 w4 tie retracted by phase8; Pod S/L roots absent at poll
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (18 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_face_fourier/README.md`, `pod_s_spectral/w1_face_fourier/outputs/summary.json`, `pod_s_spectral/w1_face_fourier/submission.md`, `pod_s_spectral/w2_entropy_search/README.md`, `pod_s_spectral/w2_entropy_search/submission.md`, `pod_s_spectral/w3_extreme_face/README.md`, `pod_s_spectral/w3_extreme_face/submission.md`, `pod_s_spectral/w4_poly_uncert/README.md`, `pod_s_spectral/w4_poly_uncert/submission.md`, `pod_s_spectral/w5_phase8_audit/README.md`, `pod_s_spectral/w5_phase8_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (8 candidate-bearing docs): `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/outputs/phase8_summary.json`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/outputs/p8_summary.txt`, `pod_l_lower/members/c7-l-w5/submission.json`
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE8_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase7.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase7.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase8_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase8_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase8_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

