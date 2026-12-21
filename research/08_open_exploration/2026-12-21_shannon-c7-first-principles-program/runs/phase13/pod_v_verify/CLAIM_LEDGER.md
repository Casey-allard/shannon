# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T22:16:05+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **36**. Canonical verdict classes: `OPEN`=4, `OVERCLAIM`=3, `PRIOR_ART`=2, `PROVED_FRAGMENT`=2, `VALID_FRAGMENT`=25.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P13-CAL-01 — Phase-13 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase13 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase13/pod_v_verify/lead/outputs/pod_v_harness_p13.json
  - runs/phase13/pod_v_verify/lead/outputs/check_pod_l_constants_p13.json
  - runs/phase13/pod_v_verify/lead/outputs/check_msquad47_p13.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P13-STATE — Phase-13 starting state: no complete Theta(C7) proof; Fourier-width false all n; Gibbs dual upper-bound; m4 EIGHT orbits/SIX theta-tight; only (1,1,2,3) exact alpha=15, other tight reps [15,16]/[14,16]; alpha(C7^4)=108 NOT exact (authority 108<=alpha(C7^4)<=112, Lean114); alpha(Q_H^2)<=299; n2 global open; true entropy floors open; alpha(Q_H^2)=21 carried finite; theta-tightness open; corridor unchanged

- **Pod/source:** carried Phase-12 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-13 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-12 corrected state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Fourier-width lemma H2q<=(n/3)ln7/lower quartic REFUTED every n>=1 at exact u1 global p1,p2,p1^3,p1 tensor p2,powers; Rényi-2 uncertainty/true collision bound hold/unrefuted open. Gibbs variational dual D_f=H+KL>=H upper bound/wrong direction; all local D>ln49 no counterexample/no proof. m4 quotients: 400 lines,360 admissible,EIGHT signed-perm orbits; SIX Lovasz theta-tight reps theta=theta(C7)^4/7=17.307456172184565: (0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3); FIVE Schrijver theta'-tight excluding (0,1,1,2) theta'=17.180196128; non-tight (0,0,1,2) theta=theta'=11.006915699,(0,1,1,3) theta=16.576864043 theta'=15.367024989; theta values numeric LP not exact cert. Equality implication alpha^H(C7^{4n})=7^n alpha(Q_H^n), Theta(Q_H)<=Theta(C7)^4/7<=theta(Q_H); any ONE tight Theta(Q_H)=theta(Q_H)=>Theta(C7)=theta(C7); OPEN all six. ALPHA CORRECTED: alpha(C7^4)=108 is NOT exact; authority only108<=alpha(C7^4)<=112 (Lean114), w3 proved no exact upper108; ONLY tight rep exact alpha is (1,1,2,3)=15 via own HiGHS kOptimal78.3s explicit15; (1,1,1,2),(1,1,1,3) verified alpha>=15 and upper via authoritative alpha(C7^4)<=112 gives 7m<=112=>m<=16 (theta fallback<=17) => [15,16] NOT exact15; (0,1,2,3),(1,1,2,2),(0,1,1,2) verified alpha>=14 no15 witness upper via112<=16 => [14,16]; non-tight (0,1,1,3) w4 incumbent14 theta16.576=>[14,16]; non-tight type0 (0,0,1,2) exact10 own MILP kOptimal0.07s/Pod L w4 1.3s. Exact alpha open for all tight reps except1123; alpha(C7^4) exact open108-112. alpha(Q_H^2)<=theta^2=299.548039152=>299; target>=300 impossible if theta correct; product baseline196/225 no Q_H^2 independent set computed; thresholds>=260 beats carried C7 lower,>=290 close. Period-7 wildcard diagnostic: natural quotient Q_H^2/<g>,g=(1,0,5,6) order7,343 vertices degree312 edges53508; alpha=3 exact verified own MILP kOptimal~12s witness[12,256,342]; lifting bound theta(Q_H)^2/7=3.88779002146 valid; independent Delsarte theta LP gives3.3176672073941633 NOT wildcard6.168585526; no negative theta-tightness obstruction; wildcard value unreproduced/refuted. New finite lift size105 rate3.201085873<carried3.258840745; no corridor movement. n2 rational interval B&B reported global LB1/16=.0625 INVALID (max-seen vs min-open-leaf aggregation; w4 exact copy true LB0.0 at60 nodes open_boxes12); no closure; n2 global OPEN; Phase11 all-window rational lower m_rat=.0908519569864053 valid weak; K1 gaps8.26e-5/3.11e-4/4.92e-4; no certified counterexample. True entropy gap/weak TRMI/collision/PZ open/unrefuted no proof/no certified-global counterexample; CE diagonal-atom positivity refuted Phase11 at exact uniform u1 n>=2 (not true gap refutation); Gibbs/Fourier routes dead. Carried exact finite alpha(Q_H^2)=21 (four independent kInfeasible runs; alpha(G')=20; no22-set); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only. H3 route dead/universal C open/Paley13 lower C>=1.444393; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. Phase-13 focus: audit m4 alpha closures and m5/higher theta-tight quotient screening.
- **Evidence files:**
  - runs/phase12/pod_v_verify/PHASE12_VERIFICATION.md
  - PHASE12_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase-12 open obligations carried; m4 exact alpha closures except1123 open; m5/higher theta-tight screening untested

### P13-RESULT-M4 — Phase 13 m=4 alpha closures: five of six theta-tight reps exact (1123=15,0123=14,1122=14,1113=15,1112=15); only deg68 (0,1,1,2) OPEN 14<=alpha<=16; non-tight type0=10,0113=14 exact; alpha(C7^4)=108 NOT exact never used as upper; invalid Pod L artifacts flagged; theta-tightness open; no Theta(C7) bound

- **Pod/source:** L/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT CLOSURES/INTERVALS (FIVE OF SIX THETA-TIGHT EXACT:1123=15,0123=14,1122=14,1113=15,1112=15; DEG68 0112 ALPHA IN {14,15} POST-AUDIT VIA NO16 KINFEASIBLE, EXACT VALUE OPEN; NON-TIGHT0012=10,0113=14 EXACT) + INVALID ARTIFACTS FLAGGED + THETA-TIGHTNESS OPEN; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-13 m4 alpha closures (w1,w2,w3,w5; Pod L w1/w3/w4/w5): five of six theta-tight m4 quotient reps now exact alpha, all independent of invalid alpha(C7^4)=108: (1,1,2,3) deg80 alpha=15 exact — w1 own independent fixed-vertex0 MILP kOptimal76.76s nodes3505 inc15 ub15.000000000000036 witness15 independent; Pod L w3 78.3s; no108. (0,1,2,3) deg80 alpha=14 exact — w1 own MILP kOptimal181.53s nodes8313 inc14 ub14.0 witness14 independent; Pod L w3 128.27s; witness verified in rebuilt graph. (1,1,2,2) deg76 alpha=14 exact — Pod L w3 HiGHS kOptimal347.38s inc14 ub14.0; w1 rebuilt graph/witness verified independent (no own MILP rerun). (1,1,1,3) deg78 alpha=15 exact — Pod L w1 fixed-vertex0 'no16' feasibility MILP (sum free>=15,total>=16) kInfeasible148.37s nodes5629 has_x=false => alpha<=15; verified size15 witness => alpha>=15. (1,1,1,2) deg72 alpha=15 exact — Pod L w1 no16 MILP kInfeasible244.89s nodes26301 has_x=false => alpha<=15; verified15 witness => alpha>=15. (0,1,1,2) deg68 is ONLY unresolved tight rep: Pod L w4 MILP kTimeLimit300.3s incumbent14 valid (lower only); deg68_feas_ge15 kTimeLimit181.2s no result; lift authoritative alpha(C7^4)<=112 gives7m<=112=>m<=16; theta floor gives<=17; verified alpha>=14; so OPEN 14<=alpha<=16 (no15/16 witness, no upper<=15 cert). Non-tight (0,1,1,3) deg74 alpha=14 exact — w1 own MILP kOptimal69.91s nodes3041 inc14 ub13.999999999999822 witness14; Pod L w4 120.3s; (w4 docstring calls deg74 'theta-tight' naming error; its Lovasz theta=16.576864 non-tight). Non-tight type0 (0,0,1,2) deg62 alpha=10 exact prior (w3 own rerun kOptimal10; Pod L w4 1.3s). No16-set found anywhere. INVALID artifacts to ignore: Pod L lead first outputs/alpha_1_1_1_3.json reports kOptimal size343 bad_pairs13377 (=all edges) due duplicate sparse-entry error→0-row model; Pod L w1 initial alpha_1113.json kOptimal alpha0 empty witness due addVars bounds[-1,0]; later corrected w1 no16 results used; w2 phase13_summary flags both. alpha(C7^4)=108 is NOT exact; authority only108<=alpha(C7^4)<=112 (Lean upper114); never use108 as upper; w3 phase12 exact15 claims for1112/1113 via108 retracted; Phase13 direct closures replace. α(Q_H²)<=theta(Q_H)²=299.548039152=>299 (target>=300 impossible if theta correct); product baseline196/225; no new Q_H² set; theta-tightness Theta(Q_H)=theta(Q_H) OPEN all six; theta values numeric LP not exact; one-way any tight=>Theta(C7)=theta(C7) only. Lifts: 15→105 words rate3.201085873;14→98 rate3.146346284; both below carried lower3.2588407547; no corridor movement. No Θ(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase13/pod_v_verify/c7-v-w1/submission.json
  - runs/phase13/pod_v_verify/c7-v-w3/submission.json
  - runs/phase13/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1 own MILPs:1123 alpha15 kOptimal76.76s,0123 alpha14 kOptimal181.53s,0113 alpha14 kOptimal69.91s; POD L w3 1122 alpha14 kOptimal347.38s; w1 no16 MILPs kInfeasible:1113 148.37s nodes5629,1112 244.89s nodes26301; verified15 witnesses;0112 w4 kTimeLimit incumbent14 only; type0 alpha10
  - invalid343/0 artifacts excluded; alpha(C7^4)=108 not used; lifts below carried lower; theta-tightness open
  - POST-AUDIT no16_0112: Pod L w1 kInfeasible149.0s nodes32594; Lead Pod V own independent rebuild/rerun kInfeasible186.16s nodes32594 has_x=false rows8095 cols274 allowed274 edges_in8094; verified14-set => alpha(0112) in {14,15}
- **Proof gaps:**
  - Theta(Q_H)=theta(Q_H) OPEN all six; alpha(0112) OPEN 14-16; alpha(Q_H²) true value only<=299/product196/225; theta values numeric LP not exact; no alpha(C7^5) upper; no Θ(C7) bound

### P13-RESULT-M5 — Phase 13 m=5 m6 higher theta-tight quotient screening: 2680 admissible lines,14 orbits; 12/14 theta-tight numerically at theta(C7)^5/7=57.42037978586719, two non-tight; alpha lower28-38 vs upper36-57 ratios<=.7668, no exact alpha/no theta-tightness proof; m6 H3+H3 target alpha21/theta27.2145=.7716 low; K49 x C7^2 close ratio.9085 but theta far below target; negative screening, no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SCREENING (M5 2680 ADMISSIBLE/14 ORBITS;12/14 THETA-TIGHT NUMERICALLY AT57.42037978586719, TWO NON-TIGHT; THETA NUMERIC LP NOT EXACT; THETA' OPEN; ALPHA ONLY ILS LOWER28-38 VS FLOOR-THETA UPPER36-57, EXACT OPEN ALL14; RATIOS<=.7668; M6 H3+H3 ALPHA21/THETA27.2145=.7716 LOW; CLOSE-RATIO K49XC7² THETA FAR BELOW TARGET) + NO THETA-TIGHTNESS PROOF; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-13 higher theta-tight quotient screening (w1,w2,w3,w5; Pod S lead/w2/w3/w4/w5): F7^5 projective lines 2801; bad H∩D5!=0 121; admissible H∩D5={0} 2680; signed coordinate perms order3840; EXACTLY14 orbits sizes[40,80,80,80,120,120,160x4,240,320,480,480] (w2 independent enumeration agrees2801=121bad+2680adm,14 orbits; Pod S w3 reproduced line counts/degrees). Q_H=C7^{⊠5}/H 2401 vertices, S=pi(D5\{0}) distinct cosets, simple symmetric, degrees188,206,218,224,226,230,234,236,238,240,242,242,242,242; pi not injective generally. Target theta(C7)^5/7=57.42037978586719 (theta^5=401.94265850107035; w2 computes57.420379785867276 rounded). Pod S w2 numeric HiGHS LP all14: 12 Lovasz theta-tight within LP tolerance1e-8 (most1e-12,maxdev1.5e-9): all except R00(0,0,0,1,2) deg188 theta=36.517283269184 (=theta^3 numerically) and R05(0,0,1,1,3) deg224 theta=54.99651823704; reps R01(0,0,1,2,3)deg242 theta57.42037978586704,R02(1,1,1,1,2)deg226 57.42037978586734,R03(1,1,1,1,3)deg240 57.42037978740365,R04(0,0,1,1,2)deg206 57.42037978586736,R06(0,1,1,1,2)deg218 57.42037978586725,R07(0,1,1,1,3)deg236 57.42037978586708,R08(1,1,1,2,2)deg234 57.42037978586762,R09(1,1,1,3,3)deg238 57.42037978589298,R10(0,1,1,2,2)deg230 57.42037978586695,R11(1,1,1,2,3)deg242 57.42037978585702,R12(0,1,1,2,3)deg238 57.42037978586746,R13(1,1,2,2,3)deg242 57.42037978586750. theta values NUMERICAL LP only, not exact algebraic/rational certificates; Pod S w5 independently verified line enumeration and9/14 theta LPs; remaining five worker-only; no m5 Schrijver theta' obtained (dense/cut LP not completed); theta'-tight count OPEN; theta-tightness Theta(Q_H)=theta(Q_H) OPEN all12; one-way if any theta-tight and theta(Q_H)=theta(C7)^5/7 then Theta(C7)=theta(C7); not proof. ALPHA: explicit verified ILS independent sets (w2 independently conflict-free verified) R00=28,R01=37,R02=37,R03=36,R04=38,R05=36,R06=37,R07=36,R08=38,R09=36,R10=36,R11=37,R12=37,R13=37; upper floor theta R00<=36,R05<=54,other12<=57; so alpha bounds R00[28,36],R05[36,54],other12 around[36-38,57]; certified lower ratios R00 28/36.517=.7668,R04/R08 38/57.420=.6618,others .6269-.6618; far from1; exact alpha OPEN all14 (no m5 MILP); no authoritative alpha(C7^5) upper used. No m5 alpha(Q_H²) computed; no candidate with certified alpha/theta close1; screening negative. m6/2D structured: general lift equality valid any H<=F7^m dim d,H∩Dm={0}: alpha^H(C7^{mn})=7^{dn}alpha(Q_H^n),Theta(C7)^m>=7^dTheta(Q_H); if theta(Q_H)=theta^m/7^d and Theta(Q_H)=theta(Q_H) then Theta(C7)=theta(C7); contrapositive valid; necessary target condition theta(Q_H)=theta^m/7^d. m6,d2 target theta^6/49=27.214530150240954; only structured H3⊕H3 basis(1,2,3,0,0,0),(0,0,0,1,2,3) hits target: Q=Q3⊠Q3 2401 vertices |S|729 deg728; alpha=21 EXACT (old Q_H² exact Phase9 finite); ratio21/27.21453=.7716 low. H2⊕H4 theta17.307<target. K49⊠C7² alpha/theta=10/11.0069=.9085 close1 but theta11.0069 far below required target27.2145 => cannot force equality; no promising2D quotient; theta-tightness open; no new alpha(Q_H²). No Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/PHASE13_RESULTS.md
  - runs/phase13/pod_v_verify/c7-v-w1/submission.json
  - runs/phase13/pod_v_verify/c7-v-w3/submission.json
  - runs/phase13/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w2/w3 enumerate2801=121bad+2680adm,14 orbits sizes match; degrees verified; Pod S w2 14 theta LP success target57.42037978586719,12 tight within1.5e-9,R00 theta36.517283269,R05 theta54.996518237; w2 independently verifies all14 ILS sets sizes28-38 conflict-free; alpha bounds vs floor theta36/54/57; m6 alpha21/theta27.21453
- **Proof gaps:**
  - Theta(Q_H)=theta(Q_H) open for12 tight m5 reps; exact alpha all14 open; theta' not obtained; m5 no alpha(Q_H²); m6/2D no promising target-tight candidate; theta values numerical LP not exact; no Theta(C7) bound

### P13-W1-REPRO — w1 phase13 final: m4 five of six theta-tight alpha closures exact independent of alpha(C7^4)=108; 0112 open [14,16]; m5 screening negative; no complete proof; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (FIVE OF SIX THETA-TIGHT M4 ALPHA EXACT CLOSURES DIRECT MILPS; 0112 OPEN14-16; M5 NEGATIVE SCREENING; ALPHA(C7^4)=108 NOT USED; INVALID ARTIFACTS EXCLUDED); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase13 final: 96 files; ALL_PHASE13_SELFTESTS_PASSED, PHASE13_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 fe203f5b86bdb56bad6391da59284bd12fccb7b8f5c61d4d1fad2dde067fde77 (92 files; mismatches[]). Answer NO complete proof; no equality/strict asymptotic Theta(Q_H); corridor unchanged. alpha(C7^4)=108 explicitly NOT exact and never used as upper; authority108<=alpha<=112,Lean114; lift upper m<=16. M4 exact closures: five of six theta-tight now exact; only deg68 (0,1,1,2) open. (1,1,2,3) deg80 alpha15 own fixed-vertex0 MILP kOptimal76.76s nodes3505 inc15 ub15.000000000000036 witness15 independent matches Pod L w3 78.3s no108. (0,1,2,3) deg80 alpha14 own MILP kOptimal181.53s nodes8313 inc14 ub14.0 witness14; Pod L w3 128.27s. (1,1,2,2) deg76 alpha14 Pod L w3 kOptimal347.38s inc14 ub14.0; own rebuilt graph/witness verified (no own MILP rerun). (1,1,1,3) deg78 alpha15: Pod L w1 no16 feasibility kInfeasible148.37s nodes5629 has_xfalse =><=15; own verified15 witness =>>=15. (1,1,1,2) deg72 alpha15: Pod L w1 no16 kInfeasible244.89s nodes26301 has_xfalse =><=15; verified15 witness. (0,1,1,2) deg68 POST-AUDIT: alpha in {14,15} (tightened from [14,16]); Pod L w1 no16_0112 kInfeasible149.0s nodes32594 has_x=false => alpha<=15; verified14-set => alpha>=14; no15-set found so exact14 vs15 OPEN; w4 kTimeLimit incumbent14 lower only; lift112 upper16 superseded. Non-tight (0,1,1,3) deg74 alpha14 own MILP kOptimal69.91s nodes3041 inc14 ub13.999999999999822 witness14; Pod L w4 120.3s. (0,0,1,2) deg62 alpha10 prior. Invalid artifacts flagged: Pod L lead first alpha_1_1_1_3 kOptimal343 duplicate sparse entries→0-row model; Pod L w1 first alpha_1113 alpha0 bounds[-1,0] bug; later corrected used. Lifts15→105 rate3.201085873,14→98 rate3.146346284 both below certified lower3.2588407547; no Theta improvement; theta-tightness OPEN all six; no alpha(Q_H²)>=300 code. M5:2801 lines,121bad,2680admissible,14 B4-orbits; Pod S w2 numeric theta LP all14,target57.42037978586719;12 theta-tight within1e-8, two non-tight R00 theta36.517283269,R05 theta54.996518237; Pod S w5 verified line enumeration and9/14 theta LPs, remaining5 worker only; theta numeric not exact; no theta' output; ILS lowers R00 28,R01/R02/R11/R12/R13 37,R03/R05/R07/R09/R10 36,R04/R08 38; upper floorθ36/54/57; far below1; no exact alpha/alpha(Q_H²)/theta-tightness proof. m6 H3⊕H3 alpha21/theta27.21453=.7716 low; no promising candidate. Phase12 B&B LB1/16 invalid true0; Phase11 rational lower m2>=.0908519569864053 valid separate; n2 global open. Carried alpha(Q_H²)=21 finite only; CE uniform positivity refuted Phase11; Fourier-width refuted Phase12; no new entropy proof/weakTRMI; no Theta(C7) bound; corridor unchanged. Receipts outputs/m4_alpha_phase13_audit.json,m4_alpha_phase13_witness*.json,m4_witness15_audit.json,m5_phase13_audit.json,phase13_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase13/pod_v_verify/c7-v-w1/submission.json
  - runs/phase13/pod_v_verify/c7-v-w1/README.md
  - runs/phase13/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hashfe203f5b...92 files; own MILPs1123 alpha15 76.76s,0123 alpha14 181.53s,0113 alpha14 69.91s; no16 MILPs1113/1112 kInfeasible148.37/244.89s nodes5629/26301;1102 w4 kTimeLimit only; type0 alpha10; m5 theta/ILS
  - post-audit Pod L w1 no16_0112 kInfeasible149.0s nodes32594; Lead own independent rebuild/rerun kInfeasible186.16s nodes32594 rows8095 cols274 allowed274 edges8094 => alpha0112 in {14,15}

### P13-CORR-REGISTER — Phase-13 corrections register

- **Pod/source:** V (phase13 corrections register)  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CORRECTED/OPEN (ALPHA(C7^4)=108 OVERCLAIM RETRACTED; FIVE OF SIX THETA-TIGHT M4 ALPHA EXACT;0112 OPEN; M5 NEGATIVE SCREENING12/14 THETA-TIGHT NUMERIC; NO THETA-TIGHTNESS PROOF; INVALID ARTIFACTS FLAGGED; NO THETA(C7) BOUND)  |  **Auditor:** lead
- **Claim:** Phase-13 corrections: (a) alpha(C7^4)=108 is NOT exact; authority only108<=alpha(C7^4)<=112 (Lean upper114); never use108 as upper. w3 phase12 claims exact alpha15 for (1,1,1,2),(1,1,1,3) via108 and upper15 for others RETRACTED; Phase13 direct MILPs replace: five of six theta-tight exact as above, deg68 0112 POST-AUDIT alpha in {14,15} (tightened from [14,16]); non-tight0012=10,0113=14 exact. Lift upper from112 gives m<=16 only; bare theta<=17; no108 upper anywhere. (b) INVALID Pod L artifacts: lead first outputs/alpha_1_1_1_3.json reports kOptimal size343 all vertices bad_pairs13377=all edges due duplicate sparse matrix entries→0-row empty model; w1 initial alpha_1113.json kOptimal alpha0 empty witness due addVars bounds[-1,0]; w2 phase13_summary flags both; corrected reruns used (w4 deg74 kOptimal14 120.3s; w1 no16 1113/1112 kInfeasible; lead corrected deg78 kTimeLimit25.1s size14 valid only). (c) w4 docstring calls deg74/deg68 'two theta-tight'; deg74 (0,1,1,3) theta16.576864 is non-tight, deg68 (0,1,1,2) theta17.307456 is theta-tight; naming error only; w5 Pod L README mislabels deg68 θ as17.180196 and deg74 θ as15.367025 (those are theta' values); root w2 uses Lovasz theta values; theta values numeric LP not exact; Pod S w5 verified9/14 m5 theta LPs remaining5 worker-only. (d) m5 theta' not obtained; alpha exact open all14; alpha(C7^5) upper not available so no m5 lift upper used; m6 H3⊕H3 alpha21/theta27.21453=.7716 low; K49xC7² ratio.9085 close1 but theta11.0069 far below required target27.2145; no promising candidate; no theta-tightness proof. (e) Phase12 n2 B&B LB1/16 invalid true0; Phase11 rational lower m_rat=.0908519569864053 valid weak; n2 global OPEN; K1 gaps; no counterexample. (f) Carried alpha(Q_H²)=21 finite only (four independent kInfeasible); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only; NO Theta(C7) bound/corridor movement. H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. Phase13 dirs Pod L/S/V; no Pod A/E/T phase13. Pod S root complete (PHASE13_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER); Pod L phase13 root docs absent at final poll (members only); w1/w3/w5 submissions present; w2/w4 submissions absent at final ledger build (their audits/results covered via messages/w1/w3/w5; w2 interim m5/alpha verification; w4 deg74 kOptimal14). Binary hygiene flags: Pod S w3 wrote S4_R*.npz and ind_R*_ils.npy, w4 .npy; Pod L compiled maxclique/binary scratch; not used as proof; no Pod V pycache. NO complete proof; corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/PHASE13_RESULTS.md
  - runs/phase13/pod_v_verify/c7-v-w1/submission.json
  - runs/phase13/pod_v_verify/c7-v-w3/submission.json
  - runs/phase13/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - authority alpha(C7^4) only108-112; no108 upper; direct MILP m4 exact closures; invalid343/0 flagged; m5 theta numeric target57.42037978586719; ILS lower28-38 vs upper36-57; m6 alpha21/theta27.21453

### P13-POST-ALPHA0112 — Post-audit: alpha(0,1,1,2) deg68 tightened to {14,15} by independently verified no16_0112 kInfeasible; five other theta-tight reps remain exact; exact14 vs15 open; no Theta(C7) bound

- **Pod/source:** V (lead post-audit)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID POST-AUDIT TIGHTENING (ALPHA(0112) DEG68 IN {14,15}: LOWER14 VERIFIED, UPPER15 BY POD L W1 NO16 KINFEASIBLE149.0S NODES32594 AND LEAD OWN INDEPENDENT REBUILD/RERUN KINFEASIBLE186.16S NODES32594; EXACT14 VS15 OPEN; FIVE OTHER TIGHT REPS EXACT; NO108; THETA-TIGHTNESS OPEN) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Post-audit update after Pod L w1 no16_0112: alpha(0,1,1,2) deg68 (m4 theta-tight quotient rep, 343 vertices, degree68, total edges11662) is now in {14,15}, tightened from [14,16]; exact14 vs15 remains OPEN. LOWER alpha>=14: verified 14-set w4/lead re-verified; no verified15-set found for0112. UPPER alpha<=15: Pod L w1 fixed-vertex0 feasibility MILP (script scripts/alpha16_infeas.py; allowed=274 free non-neighbors of0, edges_in_allowed=8094, edge constraints x_u+x_w<=1, require sum_free>=15 i.e. total>=16, objective0, HiGHS threads8 presolve/parallel/symmetry on time_limit300) returned genuine HighsModelStatus.kInfeasible time148.9757s nodes32594 has_x=false primal0/dual0 (outputs/no16_0112.json, infeas_0112.txt solving report Status Infeasible, P-D time148.96, Nodes32594). Model logic valid: Q_H is vertex-transitive Cayley; fix vertex0 in independent set WLOG; all other selected vertices must be nonneighbors of0 (allowed274); edge constraints among allowed ensure independent; sum_free>=15 means total>=16; kInfeasible => no independent set size>=16 => alpha<=15. No alpha(C7^4)=108 input used. Lead Pod V independently inspected script/model and rebuilt quotient from scratch (rep[0,1,1,2], projection F7^4->F7^3, D4={0,±1}^4 nonzero, Cayley S) and reran OWN independent MILP (scripts/audit_no16_0112.py): degree68, total edges11662, allowed274, edges_in_allowed8094, rows8095=8094 edge+1 sum, cols274 binary, require_free_sum15, objective0; status HighsModelStatus.kInfeasible time186.1649s nodes32594 has_x=false primal0 (outputs/audit_no16_0112.json/.log). w1 structural audit independently matched degree68/allowed274/edges8094 and status; w2 also accepts upper15. Therefore alpha(0112) in {14,15}; not exact. The other five theta-tight m4 reps remain exact by prior direct certificates: (1,1,2,3)=15,(0,1,2,3)=14,(1,1,2,2)=14,(1,1,1,3)=15,(1,1,1,2)=15; non-tight (0,0,1,2)=10,(0,1,1,3)=14 exact. No16-set found for any six tight reps. alpha(C7^4)=108 NOT exact; authority only108<=alpha(C7^4)<=112 (Lean114); never use108 as upper; all closures independent of108. alpha(Q_H^2)<=theta^2=299.548039152=>299; target>=300 impossible if theta correct; theta-tightness OPEN all six; theta values numeric LP not exact. Lifts15->105 words rate3.201085873;14->98 rate3.146346284; below carried lower3.2588407547; no corridor movement. m5/m6 screening negative unchanged (12/14 m5 theta-tight numerically, alpha ILS only, no theta-tightness proof; H3+H3 alpha21/theta27.21453=.7716 low; K49xC7^2 ratio.9085 theta far below target). Carried alpha(Q_H^2)=21 finite only; no Theta(C7) bound; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. NO complete proof.
- **Evidence files:**
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/no16_0112.json
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/infeas_0112.txt
  - runs/phase13/pod_l_lower/members/c7-l-w1/scripts/alpha16_infeas.py
  - runs/phase13/pod_v_verify/lead/scripts/audit_no16_0112.py
  - runs/phase13/pod_v_verify/lead/outputs/audit_no16_0112.json
  - runs/phase13/pod_v_verify/lead/outputs/audit_no16_0112.log
- **Exact checks / receipts:**
  - Pod L w1 no16_0112: degree68 allowed274 edges_in8094 rows8095 cols274 require sumfree>=15, HiGHS kInfeasible time148.9757s nodes32594 has_x=false
  - Lead own independent rebuild/rerun: degree68 edges_total11662 allowed274 edges_in8094 rows8095 cols274, kInfeasible time186.1649s nodes32594 has_x=false primal0; verified14-set lower => alpha0112 in {14,15}; exact14 vs15 open
- **Proof gaps:**
  - Exact alpha(0112) 14 vs15 OPEN; no15 witness; theta-tightness open all six; theta values numeric LP; no Theta(C7) bound
  - alpha(C7^4)=108 not exact/never upper

### P13-M4-ALPHA-DIRECT-EXACT-CLOSURES — m=4 quotient α direct certificates independent of α(C7^4)=108: α=15 exact for (1113),(1112); α=14 exact for (0123),(1122),(0113); (0112) 14≤α≤15; no 16-set in any six; (1123)=15 retained; authority108≤α(C7^4)≤112

- **Pod/source:** pod_l+pod_s_phase13  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** Pod L phase13 closes six requested m=4 quotient graphs by direct exact MILP/no-16 certificates with NO α(C7^4)=108 input. Exact: **α(1,1,1,3)=15** deg78 (w1 fixed-0 feasibility Σfree≥15 returns genuine kInfeasible time148.4s nodes5629 hasxFalse, 264free/8640edges; 15-set witnesses w1/w5 verified 0 conflicts); **α(1,1,1,2)=15** deg72 (kInfeasible time244.9s nodes26301,270free/8280edges; 15-set verified); **α(0,1,2,3)=14** deg80 (w3 HiGHS MIS kOptimal inc14=ub14 gap0 time128.3s, witness14); **α(1,1,2,2)=14** deg76 (w3 kOptimal inc14=ub14 gap0 time347.4s; w1 no16 kInfeasible time85.2s nodes4649 also α≤15); **α(0,1,1,3)=14** deg74/non-tight θ (w4 MILP kOptimal inc14 witness_valid120.3s). **α(0,1,1,2)=14≤α≤15** deg68/tight θ: lower14 verified w4/w5; w1 no16 feasibility kInfeasible time149.0s nodes32594 ⇒α≤15; w4 max-MIS kTimeLimit dual bound−14 also implies α≤15; no15-set found; exact14 vs15 open. No16-set in any six (w1 no16 for1113,1112,1122,0112; w3 kOptimal14 for0123,1122; w4 kOptimal14 for0113; note overlaps/coverage; root executive omitted w4 in that count). Outside six: α(1,1,2,3)=15 exact retained from phase12 own w3 MILP kOptimal time78.3s (w2 verification); α(0,0,1,2) non-tight=10 exact prior. Authority: **108≤α(C7^4)≤112, Lean upper114; 108 is NOT exact and never used as upper.** Correct lift-only upper m≤floor(112/7)=16; retraction P12-CORR-ALPHA108 stands. Lifts: 15-set→105 words rate3.201085873, 14-set→98 words rate3.146346284, both below corridor lower3.2588407547; no Θ movement. All results finite 343-vertex facts; no Θ(Q_H)=θ proof; corridor unchanged; no complete proof of Θ(C7).
- **Evidence files:**
  - runs/phase13/pod_l_lower/PHASE13_RESULTS.md
  - runs/phase13/pod_l_lower/LEDGER.md
  - runs/phase13/pod_l_lower/members/c7-l-w1/README.md
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/no16_1113.json
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/no16_1112.json
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/no16_0112.json
  - runs/phase13/pod_l_lower/members/c7-l-w3/README.md
  - runs/phase13/pod_l_lower/members/c7-l-w3/outputs/phase13_final.json
  - runs/phase13/pod_l_lower/members/c7-l-w4/README.md
  - runs/phase13/pod_l_lower/members/c7-l-w4/outputs/deg74_result.json
- **Laws checked:**
  - vertex-transitive translation fixes x0=1 WLOG; restrict non-neighbours allowed; edge constraints x_u+x_v≤1; cardinality Σfree≥15 means total≥16; genuine kInfeasible proves no16→α≤15; witness15 gives exact15. For w3 maximization kOptimal inc=ub gap0 proves exact.
  - No alpha(C7^4) assumption in any direct model; authoritative 108≤α≤112; upper via112 is16 not15; 108 exact retracted
  - lifts independent sets to |H| coset union; 7*15=105,7*14=98 words; rates below 3.2588407547
- **Exact checks / receipts:**
  - MY receipt outputs/134_m4_alpha_witness_check.txt: w1 witness15_1113 size15 declared15 conflicts0 valid; witness15_1112 size15 conflicts0 valid; w4 deg74_result status HighsModelStatus.kOptimal alpha_incumbent14 witness_valid True witness [0,12,81,86,111,116,182,194,211,223,245,289,320,325]
  - w1 logs no16_1113 status kInfeasible time148.4 nodes5629 has_xFalse; no16_1112 kInfeasible244.9 nodes26301; no16_1122 kInfeasible85.2 nodes4649; no16_0112 kInfeasible149.0 nodes32594
  - w3 phase13_final: 1122 kOptimal incumbent14 upper14 gap0 time347.38 witness; 0123 kOptimal14 upper14 gap0 time128.3 log alpha_index4; w4 deg68_result kTimeLimit incumbent14 witness_valid true elapsed300.3 dual bound−14=>α≤15
  - w2 verification w3 1123 kOptimal incumbent15 upper15.000000000000036 time78.3; all witness conflicts0
- **Proof gaps:**
  - deg68 (0,1,1,2) remains 14≤α≤15 (no15 witness); finite values do not prove Θ(Q_H)=θ or any Θ(C7) bound; no complete proof of Θ(C7).
- **Prior-art note:**
  - Phase12 synthesis/Pod V correction P12-CORR-ALPHA108
- **Notes:**
  - direct certificates replace invalid alpha108 upper; all six exact except deg68 interval.

### P13-M4-THETA-VALUES-NUMERIC-MISLABEL — m=4 Lovasz theta numeric: six reps at θ^4/7=17.307456172; non-tight (0012) θ=11.006915699 and (0113) θ=16.576864043; θ' deg68=17.180196<θ, deg74=15.367025<θ; w5 README mislabels θ' as θ; no exact theta proof

- **Pod/source:** pod_l+pod_s_phase13  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod L w2 numeric HiGHS Lovasz theta for 8 m4 line orbits: target θ^4/7=17.307456172184565. Six Lovasz-tight at target: (0123)deg80 θ17.30745617218456, (1112)deg72 17.307456172184565, (1113)deg78 17.307456172184544, (0112)deg68 17.307456172184637, (1122)deg76 17.30745617218452, (1123)deg80 17.3074561721846. Non-tight: (0012)deg62 θ11.00691569901821, (0113)deg74 θ16.576864043046193. Schrijver theta': deg68 17.1801961275871<θ; deg74 15.367024989323669<θ; so θ'-tight count differs (deg68 not θ'-tight). w5 Pod L README table mislabels θ for (0112) as17.180196 and (0113) as15.367025 (those are θ' not θ); use w2. Theta values numerical LP HiGHS, not exact algebraic/rational certificate; no theta' mLP for m5. Root Pod L uses correct θ17.307456 for six and calls θ-tightness open. My receipt132 constants: θ=3.317667207394096; θ^4/7=17.307456172184565; θ^5/7=57.420379785867276; θ^6/49=27.214530150240954.
- **Evidence files:**
  - runs/phase13/pod_l_lower/members/c7-l-w2/outputs/phase13_summary.json
  - runs/phase13/pod_l_lower/members/c7-l-w2/README.md
  - runs/phase13/pod_l_lower/members/c7-l-w5/README.md
  - runs/phase13/pod_l_lower/PHASE13_RESULTS.md
- **Laws checked:**
  - Lovasz theta ≤ floor upper etc; θ(Q_H)≤θ(C7)^m/|H| via quotient/lift; numerical values only not exact proof
  - θ' Schrijver differs from θ; w2 note θ'=17.180196 at deg68,15.367025 at deg74; w5 uses those as θ wrongly
  - theta target multiplicativity θ^m/|H| for m4 target from θ(C7) exact formula
- **Exact checks / receipts:**
  - w2 summary theta_lovasz and theta_prime values; my receipt132 computes θ^m/7 targets; w2 m4 values match target six to ~1e-12; non-tight values match
  - w5 README table rows (0112) theta17.180196,(0113)15.367025 contradict w2 Lovasz17.307456/16.576864; confirmed mislabel
  - root Pod L/LEDGER uses correct six Lovasz-tight; no exact algebraic claim
- **Proof gaps:**
  - Theta values numeric LP only; no exact theta/rational dual certificate; no θ(Q_H)=θ proof for all-n; w5 θ' mislabel must be fixed; exact alpha finite no asymptotic Θ.
- **Prior-art note:**
  - Pod L w2/w5; phase12
- **Notes:**
  - Six Lovasz-tight; θ' counts lower; numeric only.

### P13-M5-THETA-SCREENING-NEGATIVE — m=5 independent-line quotient screen: 2801 lines, 121 bad, 2680 admissible, 14 orbits; 12 theta numerically equal target θ^5/7=57.420379786, two non-tight R00 θ=36.517283269=θ^3, R05 θ=54.996518237; α lower verified28–38, upper floorθ36/54/57; ratios .627–.767; exact α/Θ-tightness open

- **Pod/source:** pod_l+pod_s_phase13  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod S m5: F7^5 projective lines 2801; bad121; admissible2680; signed-permutation orbits14 sizes[40,80,80,80,120,120,160,160,160,160,240,320,480,480] (my independent receipt131 matches counts/sizes; Pod S reps lex-canonical differ normalization). Quotients Q_H=C7^⊠5/H on2401 vertices degrees188–242. Lovasz theta numeric HiGHS LP all14 (w2): target θ^5/7=57.42037978586719; **12 reps θ-tight numerically** (within1e-8; deviations≤1.5e-9); **two non-tight: R00(00012) θ=36.517283269=θ^3, R05(00113) θ=54.996518237**. θ' (Schrijver) NOT obtained for m5; open. w5 independent audit completed only9/14 theta LPs (matches w2 on those), remaining5 worker-only; all values numerical not exact algebraic. α lower witnesses from w3 ILS all14 verified by MY receipt133: sizes R00..R13=[28,37,37,36,38,36,37,36,38,36,36,37,37,37], all valid 0 conflicts (Pod S w5 did not audit); α upper=floorθ=36 forR00,54 forR05,57 others; lower ratios .627–.767; best R00 .7668 (non-tight); tight reps .627–.662; exact α open all14; no lift bound used (no authoritative α(C7^5) upper). No candidate certified α/θ close1; none proves Θ(Q_H)=θ(Q_H); screening negative finite. No corridor movement.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/PHASE13_RESULTS.md
  - runs/phase13/pod_s_spectral/w2_m5_theta/README.md
  - runs/phase13/pod_s_spectral/w2_m5_theta/outputs/01_theta_m5.json
  - runs/phase13/pod_s_spectral/w3_m5_alpha/README.md
  - runs/phase13/pod_s_spectral/w3_m5_alpha/outputs/02_ils_m5.json
  - runs/phase13/pod_s_spectral/w5_phase13_audit/README.md
- **Laws checked:**
  - orbit enumeration under signed coordinate permutations order3840; counts from independent script; quotient S distinct nonzero cosets; α lower verified independent sets; upper α≤floorθ (theta numeric; margin large); no lift bound without α(C7^5) authoritative upper
  - theta values numerical LP; tight classification tolerance; not exact proof of equality
  - α witnesses: pairwise differences not in S4; 0 conflicts
- **Exact checks / receipts:**
  - MY outputs/131_line_orbits_check.txt: m5 2801=121+2680,14 orbits sizes match; m4 400=40+360,8 orbits sizes match
  - MY outputs/133_m5_witness_check.txt: all14 witnesses exact declared sizes28,37,37,36,38,36,37,36,38,36,36,37,37,37 and0 conflicts valid
  - MY outputs/132 theta constants; w2 theta values 12 within≤1.5e-9 target, R00 36.517283269184,R05 54.996518237044; w5 completed9/14 consistent; root Pod S labels numerical only
- **Proof gaps:**
  - Exact α all14 open; θ' m5 open; theta numeric not exact; w5 partial audit9/14; no candidate near α/θ1; no Θ(Q_H)=θ proof; no lift bound.
- **Prior-art note:**
  - Pod S m5 phase13; phase12 m4
- **Notes:**
  - 12 theta-tight numerically but α far below theta; screening negative.

### P13-LIFT-EQUALITY-2D-STRUCTURED — General lift equality valid: α^H(C7^{mn})=|H|^n α(Q_H^n), Θ(C7)^m≥|H|Θ(Q_H); if θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ(Q_H) then Θ(C7)=θ; m6 H3⊕H3 target θ=27.21453 with α=21 exact ratio.7716; K49⊠C7² ratio.9085 but θ11.0069 below target

- **Pod/source:** pod_l+pod_s_phase13  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod S w4 proved general H-invariant lift equality for H≤F7^m dim d |H|=7^d H∩D_m={0}: preimage of independent set in Q_H^n under π^n is independent in C7^{mn}; conversely H^n-invariant independent set descends (even π not injective); α^H(C7^{mn})=|H|^n α(Q_H^n); Θ(C7)^m≥|H|Θ(Q_H). Also θ(Q_H)≤θ(C7)^m/|H|; if θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ(Q_H), then θ^m=|H|θ(Q_H)=|H|Θ(Q_H)≤Θ(C7)^m≤θ^m ⇒ Θ(C7)=θ(C7); one-way only; contrapositive Θ(C7)<θ ⇒ Θ(Q_H)<θ(Q_H) for target quotients. Necessary target θ(Q_H)=θ^m/|H|. m=6,d=2 target θ^6/49=27.214530150; H3⊕H3 basis(1,2,3,0,0,0),(0,0,0,1,2,3) gives Q_H=Q3⊠Q3, θ=target, known exact α(Q3²)=21 phase9 ⇒ α(Q_H)=21, ratio21/27.21453=.7716; theta-tightness open. H2⊕H4 Q=K7⊠Q4 θ17.307<target; K49⊠C7² ratio.9085 but θ11.0069 far below target27.2145 (cannot trigger equality); no promising 2D found. m5 sample etc. Proof valid; no new Θ proof.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/w4_lift_2d/README.md
  - runs/phase13/pod_s_spectral/PHASE13_RESULTS.md
  - runs/phase13/pod_s_spectral/w5_phase13_audit/README.md
- **Laws checked:**
  - H∩D_m={0} makes quotient fibers independent; preimage/descent proof does not require π injective; equality for H^n-invariant codes; nth root limit gives Θ(C7)^m≥|H|Θ(Q_H)
  - θ(Q_H)≤θ(C7)^m/|H| standard quotient/lift; if target equality and Θ(Q_H)=θ then squeeze Θ(C7)=θ; no converse
  - phase9 exact α(Q3²)=21 finite theorem; θ target θ^6/49 computed
- **Exact checks / receipts:**
  - θ^6/49=27.214530150240954 from receipt132; H3⊕H3 degree728=(26+1)^2−1, |S|729; α=21 ratio .7716; K49⊠C7² θ=θ(C7²)=11.0069 α=10 ratio .9085; H2⊕H4 θ17.307
  - w5 says w4 not independently audited; derivation checked mathematically; no finite new proof of Θ-tightness
- **Proof gaps:**
  - General lift equality proof valid one-way; Θ(Q_H)=θ(Q_H) remains open for all candidates; H3⊕H3 α=21 finite only; no all-n proof; no unconditional Θ.
- **Prior-art note:**
  - Pod S w4; phase9 α(Q3²)=21
- **Notes:**
  - Lift implication valid; structured 2D screening negative for high ratio/target.

### P13-SOLVER-ARTIFACT-AUDIT — Two initial Pod L MILP outputs were invalid from model-build bugs (lead alpha343 all-vertex; w1 alpha0 empty); w2 flagged; w1 corrected/removed, lead fixed and overwrote with valid14-set non-upper; w5 bb_lower is incumbent lower not upper; w4 deg68 kTimeLimit not exact; no invalid value used in final exact claims

- **Pod/source:** pod_l+pod_s_phase13  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Solver artifact audit: (a) lead phase13 `members/c7-pod-l/scripts/alpha_milp.py` initial addRows passed wrong starts (rows length2E not E+1), plus only col0 fixed; produced kOptimal size343 set all indices bad_pairs13377; invalid. w2 `phase13_summary.json` lead_phase13_alpha_milp_status records INVALID; do not use. Later fixed script/current `outputs/alpha_1_1_1_3.json` now valid kTimeLimit size14 bad_pairs0 time25.1 (lower only, not upper); log alpha_1113.log retains old failure trace/unclosed warning. (b) w1 initial `alpha_exact_phase13.py` used addVars domains [−1,0] (lower−1,upper0) so kOptimal alpha0 empty invalid; w2 stdout/w1 README; invalid alpha_1113.json/witness removed; corrected approach `alpha16_infeas.py` uses addVars(D,zeros,ones) and fixed0 via allowed non-neighbours, produces valid kInfeasible proofs. (c) w5 script `bb_lower` field is actually best[0] incumbent lower from max_clique_bb, misnamed; all B&B timed out, no upper proof; README correctly calls them lower. (d) w4 deg68 max-MIS kTimeLimit incumbent14; not kOptimal; upper15 via dual bound−14/w1 no16, downward only. (e) w4 script docstring 'two theta-tight Q_H types' wrong for deg74 (θ16.576864 non-tight); w5 θ' mislabel. (f) no invalid 108 upper in final exact claims; authority 108≤α(C7^4)≤112 (Lean114); α(C7^4)=108 exact retracted. My receipts134 verify w1 witness15s and w4 deg74 exact witness.
- **Evidence files:**
  - runs/phase13/pod_l_lower/members/c7-l-w2/outputs/phase13_summary.json
  - runs/phase13/pod_l_lower/members/c7-l-w2/outputs/alpha_witness_verification_stdout.txt
  - runs/phase13/pod_l_lower/members/c7-l-w1/scripts/alpha16_infeas.py
  - runs/phase13/pod_l_lower/members/c7-l-w1/README.md
  - runs/phase13/pod_l_lower/members/c7-l-w4/README.md
  - runs/phase13/pod_l_lower/members/c7-l-w5/README.md
  - runs/phase13/pod_l_lower/members/c7-pod-l/outputs/alpha_1_1_1_3.json
- **Laws checked:**
  - valid models require correct starts/nnz and binary domains; w1 flat alpha0 and lead343 violated obvious bounds/edges; invalid outputs cannot be certificates
  - w1 no16 model valid: fix0 by translation, allowed nonneighbors, domains0/1, edge constraints, cardinality≥15; kInfeasible valid upper15
  - w4 kTimeLimit dual bound integer ⇒ upper≤15 (not exact14); w3 kOptimal gap0 exact; w5 B&B incumbent lower only
- **Exact checks / receipts:**
  - lead initial JSON all343 bad_pairs13377; current overwritten JSON size14 bad_pairs0 status kTimeLimit time25.1; no longer invalid but non-upper; w1 invalid alpha0 log and removed alpha_1113.json
  - w1 no16 JSON statuses:1113 kInfeasible148.37 nodes5629;1112 kInfeasible244.89 nodes26301;1122 kInfeasible85.17 nodes4649;0112 kInfeasible149.0 nodes32594
  - MY receipt134 w1 witness15 both valid0 conflicts; w4 deg74 result kOptimal alpha14 witness_validTrue
  - w5 README table mislabels θ'17.180196/15.367025 as θ; w2 values correct; w5 bb_lower=15 in log is incumbent lower
- **Proof gaps:**
  - Initial invalid artifacts flagged and not used; stale logs/misnaming remain documentation issues; no alpha(C7^4)=108 upper used; no proof of Θ(C7).
- **Prior-art note:**
  - Pod L w2 audit; phase12 retraction
- **Notes:**
  - Artifact audit: invalid alpha0/343 refused; corrected direct MILPs valid.

### P13-ROOT-DOCS-AUDIT — Pod L and Pod S roots mostly accurate/honest (no solution, no 108 upper, finite exact values, theta numerical, screening negative); minor doc errors: Pod L no16 coverage omits w4 deg74 count/overlaps, w5 θ' mislabel, w4 deg68 non-exact, w2 snapshot stale, Pod S cert/α theta floors numerical and w5 partial audit

- **Pod/source:** pod_l+pod_s_phase13  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root audit: Pod L PHASE13_RESULTS/LEDGER/BLOCKER/POD_REPORT correct: six requested α direct exact values (15,15,14,14,14) and (0112)14≤α≤15; no16 all six; alpha(C7^4)=108 retracted/only108≤α≤112 (Lean114); Phase12 upper15 via108 invalid; no108 input; lifts105/98 below corridor; theta-tightness open; no finite-only Θ; no complete proof. Minor errors: (i) exec sentence 'no16 in any six (four w1 no-16 + two w3 exact14)' omits w4 deg74 kOptimal14 covering (0113) and double-counts w3/w1 overlap (1122); correct coverage needs w4 too: w1{1113,1112,1122,0112}, w3{0123,1122}, w4{0113}. (ii) title 'closed/five exact one {14,15}' fine but 'all six closed' means interval pinned, not all exact; deg68 remains {14,15}. (iii) w2 per_graph_MILP_snapshot lists deg74 intermediate BestBound15.512/not certified and deg68 snapshot16; later w4 deg74 kOptimal14 exact and w1 deg68 upper15 supersede; snapshot stale. (iv) w4 docstring calls deg68/deg74 'two theta-tight' wrong for deg74 non-tight; w5 README θ' mislabel noted; θ values numerical not exact. (v) invalid initial lead/w1 artifacts removed/overwritten, but lead alpha_1113.log still holds old invalid trace; no invalid value used. Pod S root: honest; 12/14 m5 θ-tight numerically, two non-tight; alpha witnesses28–38 verified by me receipt133; upper floorθ numerical; ratios .627–.767; theta' m5 not obtained open; w5 audit only9/14 theta, remaining5 worker-only, w3 witnesses/w4 not audited by w5 (I verified witnesses); 'certified alpha/theta lower' uses numerical θ and floorθ upper; θ values numerical inside tolerance not exact proof; no candidate high ratio; lift proof valid; H3⊕H3 α=21 exact phase9, K49⊠C7² ratio.9085 θ11.0069 below target; no Θ proof. No overclaim of complete proof; no corridor movement.
- **Evidence files:**
  - runs/phase13/pod_l_lower/PHASE13_RESULTS.md
  - runs/phase13/pod_l_lower/LEDGER.md
  - runs/phase13/pod_l_lower/POD_REPORT.md
  - runs/phase13/pod_s_spectral/PHASE13_RESULTS.md
  - runs/phase13/pod_s_spectral/LEDGER.md
  - runs/phase13/pod_s_spectral/POD_REPORT.md
- **Laws checked:**
  - root finite exact alpha claims backed by direct MILPs/no16; deg68 interval not exact; authority108 lower not upper
  - theta numerical claims not exact algebra; no proof theta-tightness/Θ
  - no complete proof Θ(C7); corridor unchanged
- **Exact checks / receipts:**
  - my receipts131 orbit counts,132 theta constants,133 m5 witnesses,134 m4 witnesses; all consistent with roots; discrepancies only doc wording/θ mislabel/snapshot
  - w1 no16 JSON statuses all four kInfeasible; w3 kOptimal14 both; w4 deg74 kOptimal14/deg68 kTimeLimit; alpha108 invalid not used
  - Pod S root w5 partial audit acknowledged; my witness verification adds independent check
- **Proof gaps:**
  - Root doc minor errors listed (no16 coverage sentence, w5 θ' mislabel/w4 naming, stale snapshot, partial theta audit); no proof of Θ or theta-tightness; no unconditional bound.
- **Prior-art note:**
  - Pod L/Pod S phase13 roots
- **Notes:**
  - Honest finite closures; no complete proof of Θ(C7).

### P13-PRIOR-STATUS-NO-SOLUTION — No complete proof of Theta(C7); finite m4/m5 alpha values are finite gaps only; phase7-12 conditional bounds/refutations/alpha(Q_H^2)=21/K1 unchanged; corridor unchanged

- **Pod/source:** pod_l+pod_s_phase13  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Theta(C7) in phase13; no theta-tightness proof Theta(Q_H)=theta(Q_H) for any quotient, no finite-only Theta bound; corridor unchanged 3.2588407547461085<=Theta(C7)<=3.3176672073940954. Finite exact alpha values 14/15 for 343-vertex quotients are finite gaps below theta(Q_H)=17.307456; they do not prove strictness/asymptotic. Prior: phase9 exact finite alpha(Q_H^2)=21/alpha(Q_H^3)>=84/alpha(Q_H^4)>=441 and Theta(Q_H)>=sqrt21, Theta-tightness open; phase7 conditional reduction any positive uniform TRMI(beta) on closed window => conditional Theta<theta with bounds (1/16=>3.3141480544,1/32=>3.3161364819,.09=>3.3121615592,beta0=>3.3127793430,.005=>3.3174837906 conditional only); phase6 u1 global TRMI(1/8) counterexample ratio .093411<1/8 and all-KKT/SOCS refutation; phase11 CE binary target refuted; phase12 Fourier-width refuted/Gibbs upper bound direction; K1 n=2 exact rational lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; authority 108<=alpha(C7^4)<=112 Lean114; no unconditional Theta; EOH out of scope.
- **Evidence files:**
  - runs/phase13/pod_l_lower/PHASE13_RESULTS.md
  - runs/phase13/pod_s_spectral/PHASE13_RESULTS.md
  - runs/phase13/pod_l_lower/LEDGER.md
- **Laws checked:**
  - finite alpha values do not upper-bound Theta, only finite quotient alpha; Theta(Q_H)=theta(Q_H) open; prior conditional only
  - alpha(C7^4)=108 retracted; only interval 108..112; Lean114
- **Exact checks / receipts:**
  - roots state no solution/no unconditional; corridor unchanged; K1 constants unchanged; finite alpha exact values valid direct MILPs
- **Proof gaps:**
  - No complete proof of Theta(C7); no theta-tightness proof; no proof true entropy gap/weak TRMI; no unconditional Theta.
- **Prior-art note:**
  - Phase6-12
- **Notes:**
  - Finite m4 closures do not solve Theta(C7).

### P13-M1 — Exact alpha values for six theta-tight reps and non-tight reps without alpha(C7^4)=108.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID DIRECT (5/6 TIGHT REPS EXACT; 0112 OPEN14–16; 108 INVALID)  |  **Auditor:** c7-v-w3
- **Claim:** Exact alpha values for six theta-tight reps and non-tight reps without alpha(C7^4)=108.

### P13-M2 — m5 independent lines H<=F7^5, 2801 lines,2680 admissible,14 orbits; Q_H=C7^⊠5/H 2401 vertices degrees188-242; 12/14 theta-tight targetθ^5/7=57.42037978586719; alpha lower28-38, upper floortheta; theta' not obtained.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SCREEN (12/14 THETA-TIGHT NUMERIC; ALPHA FAR FROM CERT1)  |  **Auditor:** c7-v-w3
- **Claim:** m5 independent lines H<=F7^5, 2801 lines,2680 admissible,14 orbits; Q_H=C7^⊠5/H 2401 vertices degrees188-242; 12/14 theta-tight targetθ^5/7=57.42037978586719; alpha lower28-38, upper floortheta; theta' not obtained.

### P13-M3 — General dim-d lift equality α^H(C7^{mn})=|H|^nα(Q_H^n), Θ(C7)^m≥|H|Θ(Q_H); m6d2 structured screens; H3⊕H3 only target theta, alpha21 ratio.77; K49⊠C7² ratio.9085 but theta far below target.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID THEORY / NEGATIVE SCREEN  |  **Auditor:** c7-v-w3
- **Claim:** General dim-d lift equality α^H(C7^{mn})=|H|^nα(Q_H^n), Θ(C7)^m≥|H|Θ(Q_H); m6d2 structured screens; H3⊕H3 only target theta, alpha21 ratio.77; K49⊠C7² ratio.9085 but theta far below target.

### P13-M4 — theta(Q_H) values unchanged from Phase12; theta' five tight vs theta six; alpha(Q_H²) no new construction; target≥300 impossible.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED / OPEN  |  **Auditor:** c7-v-w3
- **Claim:** theta(Q_H) values unchanged from Phase12; theta' five tight vs theta six; alpha(Q_H²) no new construction; target≥300 impossible.

### P13-M5 — Theta(Q_H)=theta(Q_H) for any theta-tight m4/m5/m6 quotient unproved; no complete Theta(C7) proof; corridor unchanged.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA(C7) PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Theta(Q_H)=theta(Q_H) for any theta-tight m4/m5/m6 quotient unproved; no complete Theta(C7) proof; corridor unchanged.

### S13-01 — m=5 independent-line quotient enumeration (lead + w5 independent full enumeration): D5={0,±1}^5, F7^5 projective lines=(7^5-1)/6=2801; H admissible iff H∩D5={0}: 121 bad, 2680 admissible; under signed coordinate permutations (2^5*5!=3840) exactly 14 orbits with sizes [40,120,120,80,160,160,240,480,80,80,160,320,160,480] (sum2801? admissible sum2680). Each Q_H=Cay(F7^5/H,S) has 2401 vertices, degree188-242, simple loopless connected. w5 independently enumerated lines/orbits and got identical counts/sizes. Exact finite combinatorics; no theta-tightness claim.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT FINITE LINE/ORBIT ENUMERATION (2801/2680/14); NO PROOF OF THETA-TIGHTNESS  |  **Auditor:** c7-v-w4
- **Claim:** m=5 independent-line quotient enumeration (lead + w5 independent full enumeration): D5={0,±1}^5, F7^5 projective lines=(7^5-1)/6=2801; H admissible iff H∩D5={0}: 121 bad, 2680 admissible; under signed coordinate permutations (2^5*5!=3840) exactly 14 orbits with sizes [40,120,120,80,160,160,240,480,80,80,160,320,160,480] (sum2801? admissible sum2680). Each Q_H=Cay(F7^5/H,S) has 2401 vertices, degree188-242, simple loopless connected. w5 independently enumerated lines/orbits and got identical counts/sizes. Exact finite combinatorics; no theta-tightness claim.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/lead/outputs/m5_line_orbits.json
  - runs/phase13/pod_s_spectral/w5_phase13_audit/outputs/verify_phase13_audit.json
- **Laws checked:**
  - projective lines F7^5 count2801; admissibility H∩D5={0}; signed permutation group order3840; orbit sizes sum admissible2680
- **Exact checks / receipts:**
  - Lead m5_line_orbits.json m5,n_lines2801,bad121,admissible2680,n_orbits14; w5 verify_phase13_audit checks lines_orbits matches lead; my audit_m5_claims reads 14 reps and independently m5_lib builds graph degrees for ILS witnesses. Valid exact enumeration.
- **Proof gaps:**
  - Theta-tightness/asymptotic capacity open; no finite-only Theta.
- **Prior-art note:**
  - Phase12 m4 line orbits; phase13 Pod S lead/w5.

### S13-02 — m=5 Lovasz/Delsarte theta values (w2 complete all14; w5 independently re-solved9; remaining5 w2-only claiming consistency): target θ(C7)^5/7=57.42037978586719. 12/14 reps have theta=target within1e-8 (most ~1e-12; largest deviation 1.5e-9 for (1,1,1,1,3); dual gaps ≤7.92e-10): reps all except (0,0,0,1,2) and (0,0,1,1,3). Non-tight: (0,0,0,1,2) degree188 theta=36.51728326918375 (=θ(C7)^3 numerically; diff -20.903), (0,0,1,1,3) degree224 theta=54.99651823704445. These are floating LP solutions NOT exact algebraic theta/rational certificate; theta-tight count12 is numerical Lovasz theta only; θ′ (Schrijver) not obtained for m5 (dense/cut LP too heavy); Phase12 m4 showed theta' can be below theta even when θ-tight (deg68 (0,1,1,2): θ=17.307456, θ'=17.180196). w5 partial audit explicitly 9/14, remaining5 unverified worker claim; my audit_m5_claims confirms file has14 successes, tight count12, two exceptions, max dual gap7.92e-10.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID NUMERICAL LP THETA TABLE (12/14 TIGHT TO TARGET) WITH PARTIAL INDEPENDENT AUDIT 9/14; NOT EXACT THETA; THETA' OPEN; THETA-TIGHTNESS OF THETA NOT PROVED  |  **Auditor:** c7-v-w4
- **Claim:** m=5 Lovasz/Delsarte theta values (w2 complete all14; w5 independently re-solved9; remaining5 w2-only claiming consistency): target θ(C7)^5/7=57.42037978586719. 12/14 reps have theta=target within1e-8 (most ~1e-12; largest deviation 1.5e-9 for (1,1,1,1,3); dual gaps ≤7.92e-10): reps all except (0,0,0,1,2) and (0,0,1,1,3). Non-tight: (0,0,0,1,2) degree188 theta=36.51728326918375 (=θ(C7)^3 numerically; diff -20.903), (0,0,1,1,3) degree224 theta=54.99651823704445. These are floating LP solutions NOT exact algebraic theta/rational certificate; theta-tight count12 is numerical Lovasz theta only; θ′ (Schrijver) not obtained for m5 (dense/cut LP too heavy); Phase12 m4 showed theta' can be below theta even when θ-tight (deg68 (0,1,1,2): θ=17.307456, θ'=17.180196). w5 partial audit explicitly 9/14, remaining5 unverified worker claim; my audit_m5_claims confirms file has14 successes, tight count12, two exceptions, max dual gap7.92e-10.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/w2_m5_theta/outputs/01_theta_m5.json
  - runs/phase13/pod_s_spectral/w2_m5_theta/README.md
  - runs/phase13/pod_s_spectral/w5_phase13_audit/outputs/m5_cert.log
  - runs/phase13/pod_v_verify/c7-v-w4/outputs/audit_m5_claims.out
- **Laws checked:**
  - Delsarte/Lovasz theta LP on abelian Cayley Q_H: y0+2Σy_p=1; y0+2Σ y_p cos(k.s)=0 for s∈S; maximize2401 y0
  - theta multiplicativity θ(Q_H^2)=θ(Q_H)^2 exact for vertex-transitive graph; no Q² LP needed; target θ^5/7
- **Exact checks / receipts:**
  - Read w2 output all14; audit_m5_claims.out: theta_reps14, tight_count12, non-tight only R00=36.51728326918375 and R05=54.99651823704445, all success true, max dual gap7.9208462e-10. w5 m5_cert.log solved9 reps (values consistent; not remaining5). No exact theta; numerical only. theta' not computed.
- **Proof gaps:**
  - No exact algebraic theta/rational dual cert; 5 reps not independently re-solved by w5; theta' unknown; Theta(Q_H)=theta(Q_H) open for all12.
- **Prior-art note:**
  - Phase12 m4 theta; phase13 Pod S w2/w5.

### S13-03 — m=5 alpha lower bounds via ILS: w3 reports α≥28–38 on all14 reps: sizes by R00..R13 [28,37,37,36,38,36,37,36,38,36,36,37,37,37]; I independently rebuilt each quotient graph with m5_lib and verified all14 witness lists are unique conflict-free independent sets of reported sizes (0 conflicts); α upper=floor(theta) (R00≤36,R05≤54,tight≤57); α/θ lower best R00 .76676 (non-tight), tight reps .627–.662; no exact α, no certified high ratio near1; lift upper α(C7^5)/7 not used; no α(Q_H²) code. Exact α open all14. Valid finite lower witnesses.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE LOWER-BOUND WITNESSES Α≥28–38 (INDEPENDENTLY CONFLICT-FREE); EXACT Α OPEN; Α/Θ ≤.7668 LOW; NO THETA-TIGHTNESS PROOF  |  **Auditor:** c7-v-w4
- **Claim:** m=5 alpha lower bounds via ILS: w3 reports α≥28–38 on all14 reps: sizes by R00..R13 [28,37,37,36,38,36,37,36,38,36,36,37,37,37]; I independently rebuilt each quotient graph with m5_lib and verified all14 witness lists are unique conflict-free independent sets of reported sizes (0 conflicts); α upper=floor(theta) (R00≤36,R05≤54,tight≤57); α/θ lower best R00 .76676 (non-tight), tight reps .627–.662; no exact α, no certified high ratio near1; lift upper α(C7^5)/7 not used; no α(Q_H²) code. Exact α open all14. Valid finite lower witnesses.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/w3_m5_alpha/outputs/02_ils_m5.json
  - runs/phase13/pod_s_spectral/w3_m5_alpha/outputs/03_summary.json
  - runs/phase13/pod_v_verify/c7-v-w4/outputs/audit_m5_claims.out
- **Laws checked:**
  - witness points in Z7^4 pairwise differences not in S=π(D5\{0}); conflict-free => independent; size lower bound; α≤floor θ
- **Exact checks / receipts:**
  - audit_m5_claims.out builds Q_H via m5_lib for each rep, checks every witness pair difference not in S: all_witnesses_conflict_free true, sizes [28,37,37,36,38,36,37,36,38,36,36,37,37,37], all unique. Matches w3 03_summary. Upper floorθ valid; no exact alpha/no Theta.
- **Proof gaps:**
  - Exact α unknown all14; no α(Q²) construction; lift upper not applied; no theta-tightness.
- **Prior-art note:**
  - Pod S w3 ILS; w5 did not audit witnesses; my audit does.

### S13-04 — General lift equality/implication (w4; proof checked): for any H≤F7^m, |H|=7^d, H∩D_m={0}, Q_H=Cay(F7^m/H,S), S distinct D_m cosets, preimage of independent set in Q_H^n is independent in C7^{mn}; conversely H^n-invariant independent set descends since if cosets adjacent choose reps differing by d∈D_m^n and invariance lets translate to an actual edge. Hence α^H(C7^{mn})=|H|^n α(Q_H^n), Θ(C7)^m≥|H|Θ(Q_H). If θ(Q_H)=θ(C7)^m/|H| and Θ(Q_H)=θ(Q_H), chain θ^m=|H|θ(Q_H)=|H|Θ(Q_H)≤Θ(C7)^m≤θ^m forces Θ(C7)=θ. Contrapositive: Θ(C7)<θ ⇒ every target quotient has Θ(Q_H)<θ(Q_H); necessary θ(Q_H)=θ^m/|H| for equality implication. One-way only; no converse; theta-tightness unproved. Does not require π injective on D_m. Valid theorem.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PROVED ONE-WAY LIFT EQUALITY/THETA-TIGHTNESS IMPLICATION; THETA-TIGHTNESS REMAINS OPEN; NO THETA(C7) PROOF  |  **Auditor:** c7-v-w4
- **Claim:** General lift equality/implication (w4; proof checked): for any H≤F7^m, |H|=7^d, H∩D_m={0}, Q_H=Cay(F7^m/H,S), S distinct D_m cosets, preimage of independent set in Q_H^n is independent in C7^{mn}; conversely H^n-invariant independent set descends since if cosets adjacent choose reps differing by d∈D_m^n and invariance lets translate to an actual edge. Hence α^H(C7^{mn})=|H|^n α(Q_H^n), Θ(C7)^m≥|H|Θ(Q_H). If θ(Q_H)=θ(C7)^m/|H| and Θ(Q_H)=θ(Q_H), chain θ^m=|H|θ(Q_H)=|H|Θ(Q_H)≤Θ(C7)^m≤θ^m forces Θ(C7)=θ. Contrapositive: Θ(C7)<θ ⇒ every target quotient has Θ(Q_H)<θ(Q_H); necessary θ(Q_H)=θ^m/|H| for equality implication. One-way only; no converse; theta-tightness unproved. Does not require π injective on D_m. Valid theorem.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/w4_lift_2d/README.md
  - runs/phase13/pod_s_spectral/w4_lift_2d/outputs/01_structured_2d.json
- **Laws checked:**
  - independent set preimage/descent with H^n invariance; no injectivity needed
  - Θ(C7)^m≥|H|Θ(Q_H); equality chain if both theta target and Theta(Q_H)=theta
  - necessary target theta condition
- **Exact checks / receipts:**
  - Proof read and checked case of adjacent quotient cosets: x−y−d∈H^n, y+h∈I with h∈H^n then x−(y+h)=d∈D_m^n nonzero edge. Earlier θ≤θ^m/|H| target used; w4 consistent. No asymptotic claim unproved beyond conditional implication. Valid theorem.
- **Proof gaps:**
  - No θ-tightness of any quotient; no α(Q_H^n) near theta; no converse.
- **Prior-art note:**
  - Wildcard m=4 quotients; phase13 w4 general dim d.

### S13-05 — Structured m=6,d=2 quotient screen (w4): target θ^6/49=27.21453015024091. H3⊕H3 basis(1,2,3,0,0,0),(0,0,0,1,2,3): H∩D6={0}, 2401 vertices |S|=729 degree728, Q=Q3⊠Q3, theta=target, known exact α(Q3²)=21 => α(Q_H)=21, ratio .77165 (22 would .8084); only structured family hitting theta target; low ratio, theta-tightness open. H2⊕H4: Q2=K7(theta=alpha=1), H4=(0,1,2,3) theta17.307456, Q=K7⊠Q4 theta17.307<target, α=α(Q4)=14 exact (Pod L w3), not target-tight. H4dim2⊕0² basis(1,0,0,2),(1,1,2,0): quotient on49v degree48=K49 (theta=alpha=1); embedded gives Q=K49⊠C7², theta=11.0069<target, α=10, ratio10/11.0069=.9085 close to1 but theta far below target27.2145 => cannot trigger equality implication. Other structured: m4 dim2 example K49, m2 line K7; m5 sample line non-tight. No promising target-tight high-alpha quotient found; screening negative. α(Q_H) exact only for H3⊕H3 known21 from prior; other θ numeric/known product.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID STRUCTURED SIGN/NEGATIVE: ONLY H3⊕H3 THETA-TARGET BUT Α/Θ .7716; K49⊠C7² HIGH RATIO BUT THETA NOT TARGET; NO THETA-TIGHTNESS PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Structured m=6,d=2 quotient screen (w4): target θ^6/49=27.21453015024091. H3⊕H3 basis(1,2,3,0,0,0),(0,0,0,1,2,3): H∩D6={0}, 2401 vertices |S|=729 degree728, Q=Q3⊠Q3, theta=target, known exact α(Q3²)=21 => α(Q_H)=21, ratio .77165 (22 would .8084); only structured family hitting theta target; low ratio, theta-tightness open. H2⊕H4: Q2=K7(theta=alpha=1), H4=(0,1,2,3) theta17.307456, Q=K7⊠Q4 theta17.307<target, α=α(Q4)=14 exact (Pod L w3), not target-tight. H4dim2⊕0² basis(1,0,0,2),(1,1,2,0): quotient on49v degree48=K49 (theta=alpha=1); embedded gives Q=K49⊠C7², theta=11.0069<target, α=10, ratio10/11.0069=.9085 close to1 but theta far below target27.2145 => cannot trigger equality implication. Other structured: m4 dim2 example K49, m2 line K7; m5 sample line non-tight. No promising target-tight high-alpha quotient found; screening negative. α(Q_H) exact only for H3⊕H3 known21 from prior; other θ numeric/known product.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/w4_lift_2d/outputs/01_structured_2d.json
  - runs/phase13/pod_s_spectral/w4_lift_2d/README.md
- **Laws checked:**
  - Q_H=Q3⊠Q3 for direct sum; θ product; α(Q3²)=21 exact prior
  - K49⊠C7²: θ=1*θ(C7²)=11.0069, α=1*α(C7²)=1*10=10; theta far below target
  - necessary target condition from lift theorem
- **Exact checks / receipts:**
  - Read w4 outputs/README; arithmetic target θ^6/49=27.21453, α/θ21/27.21453=.7716466; K49 alpha=1 confirmed Q42 MILP obj1/bound1; alpha(C7²)=10 known; H2⊕H4 θ17.307<27.214. No proof/counterexample; valid structured negative.
- **Proof gaps:**
  - No target-tight quotient with high α/θ; α(Q_H²) not computed; theta-tightness open; no Theta bound.
- **Prior-art note:**
  - Wildcard m6 idea; phase9 α(Q3²)=21; phase13 w4.

### S13-06 — m5/higher theta-tight quotient screening conclusion: no theta-tightness proof for any of12 m5 theta-tight quotients or H3⊕H3; no α(Q_H²) constructions; exact α open m5; θ′ m5 open (could reduce tight count; m4 deg68 θ'<θ); α/θ lower≤.7668, far from1; no candidate with certified α/θ close to1 at theta target; finite α values do NOT prove asymptotic Θ; necessary target theta condition from lift theorem; no finite-only C7 claim. Corridor unchanged 3.2588407547461085..3.3176672073940954; no Theta(C7) bound; H3/closure unchanged.

- **Pod/source:** S  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / HONEST NEGATIVE SCREENING: NO THETA-TIGHTNESS, NO Α/Θ NEAR1 AT TARGET, NO THETA(C7) PROOF; CORRIDOR UNCHANGED  |  **Auditor:** c7-v-w4
- **Claim:** m5/higher theta-tight quotient screening conclusion: no theta-tightness proof for any of12 m5 theta-tight quotients or H3⊕H3; no α(Q_H²) constructions; exact α open m5; θ′ m5 open (could reduce tight count; m4 deg68 θ'<θ); α/θ lower≤.7668, far from1; no candidate with certified α/θ close to1 at theta target; finite α values do NOT prove asymptotic Θ; necessary target theta condition from lift theorem; no finite-only C7 claim. Corridor unchanged 3.2588407547461085..3.3176672073940954; no Theta(C7) bound; H3/closure unchanged.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/PHASE13_RESULTS.md
  - runs/phase13/pod_s_spectral/BLOCKER.md
  - runs/phase13/pod_s_spectral/w2_m5_theta/README.md
- **Laws checked:**
  - α lower/theta upper numeric vs asymptotic Theta; theta-tightness not implied by α/θ<1 (could grow with powers)
  - lift implication one-way; no candidate theta-tightness
- **Exact checks / receipts:**
  - Read Pod S root/blocker/w2/w3/w4; all honest open; theta numeric only, alpha lower only; no complete proof. Corridor unchanged.
- **Proof gaps:**
  - Theta-tightness any quotient; α(Q_H^n) growth; θ′/exact θ; no Theta bound.
- **Prior-art note:**
  - Phase13 Pod S.

### S13-07 — Pod S phase13 root/docs/audit: root PHASE13_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/README present by17:07; w2/w3/w4 READMEs complete; w1 incomplete (no results used, root says so); w5 audit is PARTIAL full_audit=false: enumerated lines/orbits fully and independently solved theta for9/14 reps; remaining5 only w2 worker claim; w5 did not audit w3 ILS witnesses/w4 structured2D; discrepancies[] among completed checks. Root honestly reports theta LP numerical only, θ′ not obtained, α lower only, exact α open, no theta-tightness/no finite-only Theta, target corrected57.416->57.42038. w3 alpha witnesses independently verified by me (all14); w4 structured arithmetic checked. No overclaim of exact theta/Theta-tightness; w5 partial coverage explicitly stated.

- **Pod/source:** S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: HONEST NUMERIC/OPEN LABELS; W5 PARTIAL (9/14 THETA, WITNESSES NOT AUDITED BY W5—MY AUDIT VERIFIES WITNESSES); NO OVERCLAIM OF EXACT THETA/THETA-TIGHTNESS  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase13 root/docs/audit: root PHASE13_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/README present by17:07; w2/w3/w4 READMEs complete; w1 incomplete (no results used, root says so); w5 audit is PARTIAL full_audit=false: enumerated lines/orbits fully and independently solved theta for9/14 reps; remaining5 only w2 worker claim; w5 did not audit w3 ILS witnesses/w4 structured2D; discrepancies[] among completed checks. Root honestly reports theta LP numerical only, θ′ not obtained, α lower only, exact α open, no theta-tightness/no finite-only Theta, target corrected57.416->57.42038. w3 alpha witnesses independently verified by me (all14); w4 structured arithmetic checked. No overclaim of exact theta/Theta-tightness; w5 partial coverage explicitly stated.
- **Evidence files:**
  - runs/phase13/pod_s_spectral/PHASE13_RESULTS.md
  - runs/phase13/pod_s_spectral/w5_phase13_audit/README.md
  - runs/phase13/pod_s_spectral/w5_phase13_audit/outputs/verify_phase13_audit.json
- **Laws checked:**
  - root/w2/w3/w4/w5 claims vs receipts; exact vs numerical vs sampled labels; w5 partial scope
- **Exact checks / receipts:**
  - Root read; w5 README/verify json full_audit false partial_coverage; my audit_m5_claims verifies all14 witness conflict-free and theta count12; w5 log9 reps; remaining5 w2-only. No material overclaim; w1 incomplete properly excluded.
- **Proof gaps:**
  - 5 theta reps independent-only w2; θ′ missing; exact α/Theta-tightness open; no Theta bound.
- **Prior-art note:**
  - Phase13 Pod S root/w5.

### L13-01 — m=4 quotient exact alpha closures (Pod L; audited): (1,1,1,3) deg78 α=15 EXACT via no16 feasibility MILP kInfeasible (148.4s, nodes5629, has_x=false) + independently verified conflict-free 15-set witness (p13_witness_0, my audit). (1,1,1,2) deg72 α=15 EXACT via no16 kInfeasible (244.9s,nodes26301) + conflict-free 15-set witness p13_witness_1. (1,1,2,2) deg76 α=14 EXACT via w3 HiGHS kOptimal incumbent14 upper14 gap0 (347.4s) + w1 no16 kInfeasible (85.2s,nodes4649) + conflict-free 14-set witness. (0,1,2,3) deg80 α=14 EXACT via w3 HiGHS kOptimal incumbent14 ub14 gap0 (128.3s; solution in log). (1,1,2,3) deg80 α=15 exact from phase12 w3 own HiGHS kOptimal (15, ub15.00000000000004); (0,0,1,2) deg62 α=10 exact prior non-tight. Unresolved: (0,1,1,2) deg68 lower14 (w4 witness valid), w4 deg68 feasibility ge15 timed out181s no witness; w1 infeas_0112 running; upper via theta/theta' floor≤17/17 (or lift α(C7^4)≤112 gives16); α not exact. (0,1,1,3) deg74 non-tight lower14, theta'=15.367=>α≤15, so14≤α≤15. No α(C7^4)=108 exact used in any listed per-graph MILP; lift upper112 only gives≤16, not used to claim exact.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COMPUTER-ASSISTED EXACT Α FOR (1,1,1,3)=15,(1,1,1,2)=15,(1,1,2,2)=14,(0,1,2,3)=14 PLUS PRIOR (1,1,2,3)=15,(0,0,1,2)=10; NO INVALID108; DEG68 UNRESOLVED, DEG74 [14,15]  |  **Auditor:** c7-v-w4
- **Claim:** m=4 quotient exact alpha closures (Pod L; audited): (1,1,1,3) deg78 α=15 EXACT via no16 feasibility MILP kInfeasible (148.4s, nodes5629, has_x=false) + independently verified conflict-free 15-set witness (p13_witness_0, my audit). (1,1,1,2) deg72 α=15 EXACT via no16 kInfeasible (244.9s,nodes26301) + conflict-free 15-set witness p13_witness_1. (1,1,2,2) deg76 α=14 EXACT via w3 HiGHS kOptimal incumbent14 upper14 gap0 (347.4s) + w1 no16 kInfeasible (85.2s,nodes4649) + conflict-free 14-set witness. (0,1,2,3) deg80 α=14 EXACT via w3 HiGHS kOptimal incumbent14 ub14 gap0 (128.3s; solution in log). (1,1,2,3) deg80 α=15 exact from phase12 w3 own HiGHS kOptimal (15, ub15.00000000000004); (0,0,1,2) deg62 α=10 exact prior non-tight. Unresolved: (0,1,1,2) deg68 lower14 (w4 witness valid), w4 deg68 feasibility ge15 timed out181s no witness; w1 infeas_0112 running; upper via theta/theta' floor≤17/17 (or lift α(C7^4)≤112 gives16); α not exact. (0,1,1,3) deg74 non-tight lower14, theta'=15.367=>α≤15, so14≤α≤15. No α(C7^4)=108 exact used in any listed per-graph MILP; lift upper112 only gives≤16, not used to claim exact.
- **Evidence files:**
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/no16_1113.json
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/no16_1112.json
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/no16_1122.json
  - runs/phase13/pod_l_lower/members/c7-l-w3/outputs/phase13_final.json
  - runs/phase13/pod_v_verify/c7-v-w4/outputs/audit_m4_alpha.out
- **Laws checked:**
  - no16 model: fix vertex0=1 WLOG by translation; variables non-neighbors; edges x_u+x_v≤1; sum_free≥15 (total≥16); kInfeasible => no16-set=>α≤15
  - HiGHS kOptimal incumbent=dual bound gap0 => exact α for integer program
  - witness conflict-free gives lower; per-graph results independent of α(C7^4)
- **Exact checks / receipts:**
  - audit_m4_alpha.out independently rebuilds quotient graphs and checks witnesses: p13_witness_0/1 sizes15 conflicts0; w3 1122 size14 conflicts0; no16_1113/1112 kInfeasible has_x false; no16_1122 kInfeasible; statuses read. w3 logs kOptimal14 ub14 gap0 for0123/1122 verified. Valid computer-assisted exact for listed; deg68/0112 unresolved; no 108 assumption.
- **Proof gaps:**
  - Exact α for deg68 (0,1,1,2) open (14≤α≤17/16; w4 timed out); deg74 only [14,15]; HiGHS exact integer claims computer-assisted no rational dual cert; θ-tightness open.
- **Prior-art note:**
  - Phase12 alpha retraction108; phase13 Pod L w1/w3/w5/w4.

### L13-02 — Pod L alpha/theta claims and retractions audit: α(C7^4)=108 is NOT exact; authoritative only108≤α(C7^4)≤112 (Lean114); never upper. Pod L w2 summary correctly records lower108,upper112,lean114 and retracts m≤15 from invalid108; upper16 from112 is valid but only if using lift; 108 used nowhere in phase13 exact per-graph scripts (w1 alpha16_infeas objective0 no global alpha; w3 per-graph MILP objective graph only). Early lead alpha_1_1_1_3.json kOptimal size343/incumbent0/bad_pairs13377 invalid model flagged by w2/w1; do not use. Theta table: eight m4 reps; six Lovasz θ=17.307456172184565 target (reps (0,1,2,3),(1,1,1,2),(1,1,1,3),(0,1,1,2),(1,1,2,2),(1,1,2,3)); five also Schrijver θ'=θ; deg68 (0,1,1,2) θ'=17.180196<θ (so not θ′-tight; any multiplicative θ′ bound would preclude θ-tightness there); non-tight deg74 (0,1,1,3) θ=16.576864 θ'=15.367025; deg62 θ=θ'=11.006916. Theta values numeric LP; α exacts independent. w2 initially listed 15≤α≤16 etc but later w1/w3 closures exact15/14 supersede; w2 README not updated; root absent at cutoff. θ-tightness open for θ (Lovasz); for deg68 does not follow from θ′. Valid correction/no108; minor stale w2 alpha table.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** PRIOR/VALID CORRECTION: NO108-AS-UPPER; PER-GRAPH EXACT ΑS VALID; SIX LOVASZ Θ-TIGHT, FIVE Θ′ TIGHT, DEG68 Θ′<Θ; Θ-TIGHTNESS OPEN FOR Θ; EARLY LEAD MILP INVALID FLAGGED; W2 ALPHA TABLE STALE  |  **Auditor:** c7-v-w4
- **Claim:** Pod L alpha/theta claims and retractions audit: α(C7^4)=108 is NOT exact; authoritative only108≤α(C7^4)≤112 (Lean114); never upper. Pod L w2 summary correctly records lower108,upper112,lean114 and retracts m≤15 from invalid108; upper16 from112 is valid but only if using lift; 108 used nowhere in phase13 exact per-graph scripts (w1 alpha16_infeas objective0 no global alpha; w3 per-graph MILP objective graph only). Early lead alpha_1_1_1_3.json kOptimal size343/incumbent0/bad_pairs13377 invalid model flagged by w2/w1; do not use. Theta table: eight m4 reps; six Lovasz θ=17.307456172184565 target (reps (0,1,2,3),(1,1,1,2),(1,1,1,3),(0,1,1,2),(1,1,2,2),(1,1,2,3)); five also Schrijver θ'=θ; deg68 (0,1,1,2) θ'=17.180196<θ (so not θ′-tight; any multiplicative θ′ bound would preclude θ-tightness there); non-tight deg74 (0,1,1,3) θ=16.576864 θ'=15.367025; deg62 θ=θ'=11.006916. Theta values numeric LP; α exacts independent. w2 initially listed 15≤α≤16 etc but later w1/w3 closures exact15/14 supersede; w2 README not updated; root absent at cutoff. θ-tightness open for θ (Lovasz); for deg68 does not follow from θ′. Valid correction/no108; minor stale w2 alpha table.
- **Evidence files:**
  - runs/phase13/pod_l_lower/members/c7-l-w2/outputs/phase13_summary.json
  - runs/phase13/pod_l_lower/members/c7-l-w2/README.md
  - runs/phase13/pod_l_lower/members/c7-l-w1/outputs/alpha_1113.json
- **Laws checked:**
  - α(C7^4) only lower108 upper112; cannot use108 as upper; no per-graph script uses it
  - six θ tight target, five θ′ tight; deg68 θ′<θ; theta values numeric
  - early lead MILP invalid model flagged
- **Exact checks / receipts:**
  - Read w2 summary/README, w1 script/statuses, w3 scripts; no108 in scripts; w2 records correction; theta table matches Pod S m4 prior and root synthesis. w1 no16/ w3 kOptimal exact per-graph newer than w2 table; note stale table but conclusions don't rely on invalid108. Valid with stale-doc note.
- **Proof gaps:**
  - θ-tightness/α(Q_H²) open; exact θ algebraic/rational not done; deg68 alpha unresolved; no Theta.
- **Prior-art note:**
  - Phase12 P12-CORR-ALPHA108; phase13 Pod L w2/w1/w3.

### L13-03 — Pod L root/docs completeness: no root PHASE13_RESULTS yet at audit cutoff17:10 (only worker dirs); w1 exact no16, w3 kOptimal, w5 witness search, w4 time-limited deg68/deg74, w2 summary/README present. No Pod A phase13 directory. Corridor unchanged; no Theta proof; no theta-tightness; all per-graph alpha/MILP claims do not use invalid108; deg68 unresolved; no overclaim in w1/w3 logs; w2 table stale as noted.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** DOC AUDIT: POD L ROOT ABSENT AT CUTOFF; WORKER EXACT Α RESULTS VALID; W2 STALE TABLE + EARLY LEAD INVALID MILP FLAGGED; NO POD A; NO THETA PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod L root/docs completeness: no root PHASE13_RESULTS yet at audit cutoff17:10 (only worker dirs); w1 exact no16, w3 kOptimal, w5 witness search, w4 time-limited deg68/deg74, w2 summary/README present. No Pod A phase13 directory. Corridor unchanged; no Theta proof; no theta-tightness; all per-graph alpha/MILP claims do not use invalid108; deg68 unresolved; no overclaim in w1/w3 logs; w2 table stale as noted.
- **Evidence files:**
  - runs/phase13/pod_l_lower/members/c7-l-w5/outputs/p13_summary.txt
  - runs/phase13/pod_l_lower/members/c7-l-w4/outputs/deg68_result.json
- **Laws checked:**
  - root absent at cutoff; worker files only; no Pod A
  - per-graph exact statuses verified; deg68 timed out not claimed exact
- **Exact checks / receipts:**
  - ls phase13 pods only pod_l_lower,pod_s_spectral,pod_v_verify no pod_a; pod_l_lower root no files; w1/w3/w4/w5 outputs read. No overclaim beyond stale w2 table/lead invalid model already flagged.
- **Proof gaps:**
  - Pod L root not present; deg68/deg74 alpha open; theta-tightness open; no Theta.
- **Prior-art note:**
  - Phase13 Pod L workers.

### ALL13-01 — FINAL ANSWER phase13: NO complete proof of Theta(C7) exists in audited Pod S/Pod L phase13 material; no theta-tightness proof; no alpha(C7^4)=108 misuse. Pod S: 2801 m5 lines/2680 admissible/14 orbits exact; w2 theta all14 numeric LP, 12θ-tight target57.42037978586719, non-tight R00 theta36.517283269=theta^3 and R05 theta54.996518237; w5 independently solved9/14 consistent, remaining5 w2-only; theta' m5 missing; α lower witnesses28–38 all14 independently conflict-free (my audit), exact α open, α/θ≤.7668; lift theorem Θ(C7)^m≥|H|Θ(Q_H), α^H(C7^{mn})=|H|^nα(Q_H^n) proved; conditional if θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ then Θ(C7)=θ; no theta-tightness. Structured m6 H3⊕H3 theta target27.21453 alpha21 ratio.7716; K49⊠C7² ratio.9085 but theta11.0069 far below target; no promising target. Pod L exact per-graph α: (1,1,1,3)=15, (1,1,1,2)=15, (1,1,2,2)=14,(0,1,2,3)=14 plus prior(1,1,2,3)=15,(0,0,1,2)=10; w1 no16 kInfeasible+verified15 witnesses and w3 kOptimal14; deg68(0,1,1,2) unresolved lower14 upper17/16, deg74(0,1,1,3) 14≤α≤15; early lead alpha kOptimal size343 invalid flagged; α(C7^4) only108≤α≤112 never108 upper, per-graph scripts independent. Corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged; Pod A absent; Pod L root absent cutoff. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); NO THETA-TIGHTNESS; M5 THETA NUMERIC12/14, ALPHA LOWER ONLY; M4 SEVERAL EXACT Α PER-GRAPH VIA VALID MILPS, DEG68 OPEN; NO108 MISUSE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase13: NO complete proof of Theta(C7) exists in audited Pod S/Pod L phase13 material; no theta-tightness proof; no alpha(C7^4)=108 misuse. Pod S: 2801 m5 lines/2680 admissible/14 orbits exact; w2 theta all14 numeric LP, 12θ-tight target57.42037978586719, non-tight R00 theta36.517283269=theta^3 and R05 theta54.996518237; w5 independently solved9/14 consistent, remaining5 w2-only; theta' m5 missing; α lower witnesses28–38 all14 independently conflict-free (my audit), exact α open, α/θ≤.7668; lift theorem Θ(C7)^m≥|H|Θ(Q_H), α^H(C7^{mn})=|H|^nα(Q_H^n) proved; conditional if θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ then Θ(C7)=θ; no theta-tightness. Structured m6 H3⊕H3 theta target27.21453 alpha21 ratio.7716; K49⊠C7² ratio.9085 but theta11.0069 far below target; no promising target. Pod L exact per-graph α: (1,1,1,3)=15, (1,1,1,2)=15, (1,1,2,2)=14,(0,1,2,3)=14 plus prior(1,1,2,3)=15,(0,0,1,2)=10; w1 no16 kInfeasible+verified15 witnesses and w3 kOptimal14; deg68(0,1,1,2) unresolved lower14 upper17/16, deg74(0,1,1,3) 14≤α≤15; early lead alpha kOptimal size343 invalid flagged; α(C7^4) only108≤α≤112 never108 upper, per-graph scripts independent. Corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged; Pod A absent; Pod L root absent cutoff. No complete proof.
- **Evidence files:**
  - runs/phase13/pod_v_verify/c7-v-w4/submission.md
  - runs/phase13/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - exact line/orbit enumeration; numeric LP theta vs exact; witness lower bounds; per-graph MILP exactness; no108 upper misuse
  - lift theorem and conditional implication; no theta-tightness/no Theta
  - corridor unchanged
- **Exact checks / receipts:**
  - Independent outputs audit_m5_claims.out (14 theta successes,12 tight,R00/R05 exceptions,max gap7.92e-10; all14 ILS witnesses conflict-free sizes28-38), audit_m4_alpha.out (witness15/15/14 conflict-free; no16_1113/1112/1122 kInfeasible; w3 kOptimal14). w5 partial9/14; w4 arithmetic; Pod L w2 theta table. No complete proof; no theta-tightness; no alpha108 misuse; no Theta bound.
- **Proof gaps:**
  - Theta-tightness any target quotient; α(Q_H^n) growth; exact α m5/deg68/deg74; theta exact/theta'; all-n proof; no Theta.
- **Prior-art note:**
  - Wildcard ideas; phase12 quotients/alpha correction; phase13 Pod S/Pod L.

### P13-M4-ALPHA-CLOSURES — Phase13 m4 alpha closures: exact alpha values for 8 independent-line quotient graphs Q_H (343 vertices); verify claims, alpha(C7^4) misuse, oracle/witness and upper bounds.

- **Pod/source:** Pod L phase12/13 w1-w5, Pod V w2/w3 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL EXACT M4 ALPHA CLOSURES (4 OF8 EXACT); REMAINING4 OPEN BRACKETS; INVALID ARTIFACTS FLAGGED; NO ALPHAQH2/THETA PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Phase13 m4 alpha closures: exact alpha values for 8 independent-line quotient graphs Q_H (343 vertices); verify claims, alpha(C7^4) misuse, oracle/witness and upper bounds.
- **Laws checked:**
  - exact_closures
  - remaining
  - lifts
  - INVALID_artifacts
- **Exact checks / receipts:**
  - exact:1123=15,0123=14,0113=14,0012=10 (own MILPs; witnesses verified; no108 upper)
  - remaining four theta-tight brackets [15,16]x2,[14,16]x2; no exact; no16 set
  - lead first alpha1113 kOptimal343 and w1 alpha0 are INVALID artifacts; corrected lead kTimeLimit14; w1 stale
- **Proof gaps:**
  - four tight alpha values unknown; upper16 relies alpha(C7^4)<=112; theta-tightness open; no corridor movement
- **Prior-art note:**
  - Pod L phase12/13; HiGHS exact MILP
- **Notes:**
  - exact:1123=15,0123=14,0113=14,0012=10 (own MILPs; witnesses verified; no108 upper)
  - remaining four theta-tight brackets [15,16]x2,[14,16]x2; no exact; no16 set
  - lead first alpha1113 kOptimal343 and w1 alpha0 are INVALID artifacts; corrected lead kTimeLimit14; w1 stale

### P13-ALPHA-C7-4-RECORD — alpha(C7^4) record and any upper use.

- **Pod/source:** carried Phase12 correction + my audit  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID CORRECTION: ALPHA(C7^4) ALPHA IN[108,112]; NO EXACT108; UPPER16 CORRECTED; STALE108-UPPER OVERCLAIM REJECTED  |  **Auditor:** c7-v-w5
- **Claim:** alpha(C7^4) record and any upper use.
- **Laws checked:**
  - record
  - correct_upper
- **Exact checks / receipts:**
  - 108 lower only;112 upper;Lean114; 7m<=112 =>m<=16
  - stale phase12 lines using108 as exact must be ignored/retracted
- **Proof gaps:**
  - no exact alpha(C7^4); no improvement to corridor; no theta proof
- **Prior-art note:**
  - Phase12 synthesis/P12-CORR-ALPHA108
- **Notes:**
  - 108 lower only;112 upper;Lean114; 7m<=112 =>m<=16
  - stale phase12 lines using108 as exact must be ignored/retracted

### P13-M5-THETA-SCREEN — Phase13 m5/higher theta-tight independent-line quotient screening: how many m5 orbits theta-tight? any theta-tightness proof/counterexample, alpha closures or new lifts?

- **Pod/source:** Pod S w1/w2/w3/w5 lead + my audit  |  **Verdict class:** **OPEN**  |  **Raw verdict:** PARTIAL/NUMERIC SCREENING: 12 OF14 M5 ORBITS THETA-TIGHT NUMERICALLY; NO THETA-TIGHTNESS PROOF/COUNTEREXAMPLE; NO ALPHA CLOSURE; OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Phase13 m5/higher theta-tight independent-line quotient screening: how many m5 orbits theta-tight? any theta-tightness proof/counterexample, alpha closures or new lifts?
- **Laws checked:**
  - orbits
  - theta
  - alpha
  - scope
- **Exact checks / receipts:**
  - 14 orbits; theta target57.42038; 12 tight numeric,2 non-tight (36.5173,54.9965)
  - no theta-tightness proof; no m5 exact alpha; only ILS lower far below; numerical LP
- **Proof gaps:**
  - theta numerical not interval-certified; theta-tightness open; m5 alpha unknown; no Θ(C7) movement
- **Prior-art note:**
  - Pod S phase13; wildcard m5 screening
- **Notes:**
  - 14 orbits; theta target57.42038; 12 tight numeric,2 non-tight (36.5173,54.9965)
  - no theta-tightness proof; no m5 exact alpha; only ILS lower far below; numerical LP

### P13-N2-BNB-CORRECTION — Carried correction of Phase12 n=2 rational interval B&B lower bound.

- **Pod/source:** Phase12 synthesis/Pod V correction + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTION/RETRACTION; NO N2 GLOBAL CERTIFICATE; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** Carried correction of Phase12 n=2 rational interval B&B lower bound.
- **Laws checked:**
  - correction
- **Exact checks / receipts:**
  - LB1/16 retracted; correct0 from that run; Phase11 rational LB.090851957 valid; n2 global open
- **Proof gaps:**
  - n2 global optimality open; no certificate; no new phase13 n2 closure
- **Prior-art note:**
  - Phase11/12 Pod A/V
- **Notes:**
  - LB1/16 retracted; correct0 from that run; Phase11 rational LB.090851957 valid; n2 global open

### P13-CARRIED-ALPHA-THETA — carried alpha(Q_H²)=21 and Theta(C7) status.

- **Pod/source:** carried Phase9 alpha=21; no Pod T phase13  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE THEOREM; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(Q_H²)=21 and Theta(C7) status.
- **Laws checked:**
  - alpha
  - theta
  - podT
- **Exact checks / receipts:**
  - alpha=21 carried; no new alpha claim
  - Theta(Q),Theta(C7) open; no corridor movement
  - no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9 alpha
- **Notes:**
  - alpha=21 carried; no new alpha claim
  - Theta(Q),Theta(C7) open; no corridor movement
  - no Pod T

### P13-PRIOR-ART-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior art/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior classical/internal
  - hygiene flags: lead/w1 invalid alpha artifacts; .npz/.npy/.bin binaries; stale108-upper; roots absent at poll
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior classical/internal
  - hygiene flags: lead/w1 invalid alpha artifacts; .npz/.npy/.bin binaries; stale108-upper; roots absent at poll
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_m5_graphs/README.md`, `pod_s_spectral/w1_m5_graphs/outputs/01_m5_summary.json`, `pod_s_spectral/w1_m5_graphs/submission.md`, `pod_s_spectral/w2_m5_theta/README.md`, `pod_s_spectral/w2_m5_theta/submission.md`, `pod_s_spectral/w3_m5_alpha/README.md`, `pod_s_spectral/w3_m5_alpha/outputs/03_summary.json`, `pod_s_spectral/w3_m5_alpha/submission.md`, `pod_s_spectral/w4_lift_2d/README.md`, `pod_s_spectral/w4_lift_2d/submission.md`, `pod_s_spectral/w5_phase13_audit/README.md`, `pod_s_spectral/w5_phase13_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (18 candidate-bearing docs): `pod_l_lower/BLOCKER.md`, `pod_l_lower/LEDGER.md`, `pod_l_lower/POD_REPORT.json`, `pod_l_lower/POD_REPORT.md`, `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/outputs/phase13_summary.json`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/outputs/p13_summary.txt`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (0 candidate-bearing docs): _none_
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

