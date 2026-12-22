# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-22T14:49:04+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

- `alpha(C5)=2`, `alpha(C7)=3`, `alpha(C7bar)=2`, `alpha(C7 boxtimes C7bar)=7` (exact branch-and-bound), `alpha(C7^2)=10` (exact, rate 3.16227766).
- `vartheta(C5)=sqrt(5)=2.23606797749979`; `vartheta(C7)=3.3176672073940954` is the exact root of `x^3+7x^2-49x+49` (200-bit rational bracket).
- `G27 = SRG(27,10,1,5)`: alpha=6, omega=3, rank_Q(I-A)=7 -> `6 <= Theta(G27) <= 7 < 9 = vartheta(G27)`.
- Harness receipt: `lead/outputs/calibration_receipt.json`, status `ALL_EXACT_SELFTESTS_PASSED`, script sha256 `b245681341537dc2...`.

## 1. Candidate ledger

Total entries: **5**. Canonical verdict classes: `OPEN`=1, `VALID_FRAGMENT`=4.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P98-CAL-01 — Phase98 calibration harness receipts exit0 stderr empty.

- **Pod/source:** lead  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT CALIBRATION  |  **Auditor:** lead
- **Claim:** Pinned pod_v_harness/check_pod_l_constants/check_msquad47 exit0 stderr empty;calibration copied. No corridor movement.
- **Evidence files:**
  - runs/phase98/pod_v_verify/lead/outputs/pod_v_harness_p98.json
  - runs/phase98/pod_v_verify/lead/outputs/check_pod_l_constants_p98.json
  - runs/phase98/pod_v_verify/lead/outputs/check_msquad47_p98.json
  - runs/phase98/pod_v_verify/lead/outputs/calibration_receipt.json

### P98-BASELINE-UNIMPROVED-NO-VERIFIED-RATE-RECORD — **PHASE98 AUDIT — NO VERIFIED IMPROVEMENT of Phase97 recurrence baseline γ21;Phase97 ledger/rates/current records remain.** Baseline:common fixed point p*=.5260475418008435153;γ21=(R21(0)−δ21 p*)/21=.045075458809145327895…;γ12=.046434984543479870…;these are recurrence arithmetic diagnostics only,NOT−lnα/capacity/Θ. No Phase98 actual candidate K/rank/D/hit/Decimal with a rate<γ21 or strict record beyond Phase97 was persisted in available receipts. **PodE produced only brief and copied libraries before harness restart;no PodE Phase98 result/claim exists to accept;nothing unverified is promoted.** PodV w1/w2/w3/w4/w5 persisted no Phase98 submission before restart;w4 early outer-spectrum outputs,w2 atom spectra and PodS early rate receipts are the available evidence. **Current baseline therefore unchanged:**Phase97 recurrence fixed point p*,γ21;exact/highprecision closure≤600,highprecision/float to10000,3233 new explicit records multiples3 303..9999;Phase96≤300 current records unchanged. Finite/negative audit only,no global proof/noTheta.

- **Pod/source:** PodV lead audit of available receipts;PodS w1,w2,w4,w5;PodV w2,w4 early  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT NO VERIFIED RATE/RECORD IMPROVEMENT;PHASE97 BASELINE UNCHANGED;NO PODE RESULTS PERSISTED,NO WORKER PHASE98 SUBMISSION;FINITE NEGATIVE ONLY NO GLOBAL/CAPACITY/Θ.  |  **Auditor:** lead
- **Claim:** **PHASE98 AUDIT — NO VERIFIED IMPROVEMENT of Phase97 recurrence baseline γ21;Phase97 ledger/rates/current records remain.** Baseline:common fixed point p*=.5260475418008435153;γ21=(R21(0)−δ21 p*)/21=.045075458809145327895…;γ12=.046434984543479870…;these are recurrence arithmetic diagnostics only,NOT−lnα/capacity/Θ. No Phase98 actual candidate K/rank/D/hit/Decimal with a rate<γ21 or strict record beyond Phase97 was persisted in available receipts. **PodE produced only brief and copied libraries before harness restart;no PodE Phase98 result/claim exists to accept;nothing unverified is promoted.** PodV w1/w2/w3/w4/w5 persisted no Phase98 submission before restart;w4 early outer-spectrum outputs,w2 atom spectra and PodS early rate receipts are the available evidence. **Current baseline therefore unchanged:**Phase97 recurrence fixed point p*,γ21;exact/highprecision closure≤600,highprecision/float to10000,3233 new explicit records multiples3 303..9999;Phase96≤300 current records unchanged. Finite/negative audit only,no global proof/noTheta.
- **Evidence files:**
  - runs/phase98/pod_e_entropy/PHASE98_BRIEF.md
  - runs/phase98/pod_v_verify/c7-v-w2/outputs/atom_full_spectra_n3_n6_n9_n12.json
  - runs/phase98/pod_v_verify/c7-v-w4/outputs/audit_phase98_n24_outer_spectrum.json

### P98-ALT-OUTER-A-n42-IDEAL-BELOW-TARGET-BUT-EFFECTIVE-WORSE — **PHASE98 ALTERNATIVE OUTER A — n42 structured spectrum reaches ideal min slightly below target rate but NOT effective recurrence rate at current p*;no improvement verified.** PodV w4 independently derives n42new outer-A structured coset spectrum and conditional top probabilities:baseline R_A0=1.8934998254350486;minimum R_low=1.892904489177 (δA=.00059533625805) at coset;ideal rate Rmin/42=.04506915450422 <γ21 by≈6.30e−6. **But realized recurrence formula at current p* is γeff=(R_A0−δA p*)/42=.04507587262524 (w4 .04507587262523708),which is WORSE thanγ21=.04507545880914533 by≈4.14e−7.** To beat γ21 would require p≥.5552415911466334 (w4 .555241590740652),well above current p*=.5260475418008436. w4 H map on n42 has same p*≈.5260475418008436,active coordinate13;PodS w2 independently reports same Rmin/R_A0,ideal/effective rates and required p=.5552415911466334. PodS w2 notes global-min proof over cosets is structured/numeric,no exact rational certificate;our PodV w4 output corroborates values. **Therefore n42 ideal lower rate is not an actual improved recurrence rate/record;no new code/rank/D/hit accepted.** Outer A=n24new full structured spectrum (PodV w4) has min at zero coset,max drop only rounding~6e−15,so rate baseline1.0992368/24≈.0458>target;no low coset. Small outer atoms n3,n6,n9,n12,n15,n18:full/PodV spectra have min at baseline or only±1 for n12 (rate .04643+ >target);n21 is Phase97 baseline. PodS w2 ideal estimates for n30,n33,n36,n39,n45,n48,n54,n57,n60 lower bounds all >target/noncompetitive;n63 only unconfirmed lower bound from minR42+R21min,not actual spectrum/effective rate;no candidate. Honest finite/structured audit only,not global all-A impossibility.

- **Pod/source:** PodV w4 independent n24/n42 outer spectra;PodS w2/w5 alt-A audit;PodV w2 atoms  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE ALTERNATIVE-A AUDIT:N42 RMIN IDEAL RATE.0450691545<Γ21 BUT EFFECTIVE AT P*.526 IS.045075872625>Γ21;REQUIRES P≥.55524159 ABOVE CURRENT P*.N24 NO DROP;OTHER TESTED IDEALS≥TARGET OR UNCONFIRMED BOUNDS ONLY. NO VERIFIED IMPROVED RATE/RECORD. NOT GLOBAL PROOF/NOTHETA.  |  **Auditor:** lead
- **Claim:** **PHASE98 ALTERNATIVE OUTER A — n42 structured spectrum reaches ideal min slightly below target rate but NOT effective recurrence rate at current p*;no improvement verified.** PodV w4 independently derives n42new outer-A structured coset spectrum and conditional top probabilities:baseline R_A0=1.8934998254350486;minimum R_low=1.892904489177 (δA=.00059533625805) at coset;ideal rate Rmin/42=.04506915450422 <γ21 by≈6.30e−6. **But realized recurrence formula at current p* is γeff=(R_A0−δA p*)/42=.04507587262524 (w4 .04507587262523708),which is WORSE thanγ21=.04507545880914533 by≈4.14e−7.** To beat γ21 would require p≥.5552415911466334 (w4 .555241590740652),well above current p*=.5260475418008436. w4 H map on n42 has same p*≈.5260475418008436,active coordinate13;PodS w2 independently reports same Rmin/R_A0,ideal/effective rates and required p=.5552415911466334. PodS w2 notes global-min proof over cosets is structured/numeric,no exact rational certificate;our PodV w4 output corroborates values. **Therefore n42 ideal lower rate is not an actual improved recurrence rate/record;no new code/rank/D/hit accepted.** Outer A=n24new full structured spectrum (PodV w4) has min at zero coset,max drop only rounding~6e−15,so rate baseline1.0992368/24≈.0458>target;no low coset. Small outer atoms n3,n6,n9,n12,n15,n18:full/PodV spectra have min at baseline or only±1 for n12 (rate .04643+ >target);n21 is Phase97 baseline. PodS w2 ideal estimates for n30,n33,n36,n39,n45,n48,n54,n57,n60 lower bounds all >target/noncompetitive;n63 only unconfirmed lower bound from minR42+R21min,not actual spectrum/effective rate;no candidate. Honest finite/structured audit only,not global all-A impossibility.
- **Evidence files:**
  - runs/phase98/pod_v_verify/c7-v-w4/outputs/audit_phase98_n42_outer_q.json
  - runs/phase98/pod_v_verify/c7-v-w4/outputs/audit_phase98_n24_outer_spectrum.json
  - runs/phase98/pod_v_verify/c7-v-w2/outputs/atom_full_spectra_n3_n6_n9_n12.json
  - runs/phase98/pod_v_verify/lead/outputs/pods_w2_altA_summary.json
  - runs/phase98/pod_v_verify/lead/outputs/pods_w5_audit.json
- **Exact checks / receipts:**
  - w4 n42 direct structured top probability/q computation,independent PodS w2 same numbers;required p arithmetic;n24 full structured min at0;atom spectra no low cosets.
- **Proof gaps:**
  - No exact rational certificate of all-coset minima;n63 only bound;not all alternative A tested;effective rate at current p* does not improve.

### P98-MULTICOSET-MULTICOLUMN-LINEAR-MAP-NO-VERIFIED-IMPROVEMENT — **PHASE98 MULTI-COSET / MULTI-COLUMN LINEAR MAP AUDIT — no verified improvement over single coordinate/current fixed point;finite negative.** Objective for general U maps y∈D_B to−Uy;for A=n21 only cosets0,±t* avoid loss;other cosets carry penalty ratio≈93.87×δ21 at next high coset. PodS w1 constructed B=n24new D22755 full spectrum and weighted distribution:best dense rank1 SA/e13 gives Eff=.946602015266923,rate21=.04507628644128 (slightly above targetγ21);at fixed p* single-col j13 Eff=.9465846349920455,rate=.04507545880914502 equals target rounding;exhaustive single columns24 and rank1 pair functionals1656 best worse;random rank2/3/4/7 samples put .89–.90 mass bad cosets vs allowed<.0054,analytic penalty bound excludes them as improvements. PodS w3 bounds:to beat target at A=n21 need p> .5260475417897741;single p*=.5260475418008436 only boundary within float1.1e−11,no strict certified gain;general iid best equals e0 rate.04507545880914502 only tie;explicit B=n21,n30new random maps best single-coordinate rates above target;analytic penalty coefficients coef2≈132.6,coef3≈208.4. PodV w4 general rank1 on nested B24/B33 no better current;PodV w2 atom full spectra n3,n6,n9 no below-baseline and n12 only±1;no alternate map candidate. **No actual U with certified strict lower effective rate/record was found;large rank≥2/arbitrary nonlinear maps not exhaustively ruled out. Any ideal Rmin/21 rate .045062022567… ignoring positive-loss cosets is unattainable by observed linear maps.** Finite search/numeric bounds only,no global impossibility/noTheta.

- **Pod/source:** PodS w1,w3,w4,w5;PodV w2,w4 early audits;lead synthesis  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE NEGATIVE MULTI-COSET/MULTI-COLUMN MAPS NO VERIFIED STRICT IMPROVEMENT BEYONDΓ21;BEST TIES WITHIN NUMERIC TOLERANCE,RANK≥2 RANDOM/BOUNDS WORSE;IDEAL LOWER BOUND NOT ATTAINED. NOT EXHAUSTIVE ALL MAPS/NO GLOBAL PROOF/NOTHETA.  |  **Auditor:** lead
- **Claim:** **PHASE98 MULTI-COSET / MULTI-COLUMN LINEAR MAP AUDIT — no verified improvement over single coordinate/current fixed point;finite negative.** Objective for general U maps y∈D_B to−Uy;for A=n21 only cosets0,±t* avoid loss;other cosets carry penalty ratio≈93.87×δ21 at next high coset. PodS w1 constructed B=n24new D22755 full spectrum and weighted distribution:best dense rank1 SA/e13 gives Eff=.946602015266923,rate21=.04507628644128 (slightly above targetγ21);at fixed p* single-col j13 Eff=.9465846349920455,rate=.04507545880914502 equals target rounding;exhaustive single columns24 and rank1 pair functionals1656 best worse;random rank2/3/4/7 samples put .89–.90 mass bad cosets vs allowed<.0054,analytic penalty bound excludes them as improvements. PodS w3 bounds:to beat target at A=n21 need p> .5260475417897741;single p*=.5260475418008436 only boundary within float1.1e−11,no strict certified gain;general iid best equals e0 rate.04507545880914502 only tie;explicit B=n21,n30new random maps best single-coordinate rates above target;analytic penalty coefficients coef2≈132.6,coef3≈208.4. PodV w4 general rank1 on nested B24/B33 no better current;PodV w2 atom full spectra n3,n6,n9 no below-baseline and n12 only±1;no alternate map candidate. **No actual U with certified strict lower effective rate/record was found;large rank≥2/arbitrary nonlinear maps not exhaustively ruled out. Any ideal Rmin/21 rate .045062022567… ignoring positive-loss cosets is unattainable by observed linear maps.** Finite search/numeric bounds only,no global impossibility/noTheta.
- **Evidence files:**
  - runs/phase98/pod_s_spectral/w1_n21_multimap_rate/outputs/summary.json
  - runs/phase98/pod_s_spectral/w3_rate_optimization/outputs/01_rate_bounds.json
  - runs/phase98/pod_s_spectral/w4_independent_rate_search/outputs/01_rate_bounds.json
  - runs/phase98/pod_v_verify/lead/outputs/pods_w1_multimap_summary.json
  - runs/phase98/pod_v_verify/lead/outputs/pods_w5_audit.json
- **Exact checks / receipts:**
  - PodS w1 rank1/pair bounds/penalty;w3 analytic gain budget/random explicitB;w4 independent fixed-point/multicoset;w5 semi-audit core pass;PodV w4 nested rank1;weights and recurrence-only cautions.
- **Proof gaps:**
  - Finite heuristic/bounds not exhaustive general linear/nonlinear U;near ties float tolerance;no actual strict candidate.

### P98-OPEN-NO-VERIFIED-RATE-IMPROVEMENT-BASELINE-HOLDS — **PHASE98 OPEN STATUS — recurrence baseline unimproved;no verified multi-coset/alternative-A rate or new record.** Phase97 baseline remains p*=.5260475418008435153,γ21=.045075458809145327895…,γ12=.046434984543479870…;these recurrence diagnostics are NOT−lnα/capacity/Θ bounds. n42 alternative ideal Rmin rate slightly below target but effective recurrence rate at current p* is worse and would require p≥.55524;n24 no drop;multi-coset/multi-column finite negatives only. PodE persisted no Phase98 result before restart;PodV workers persisted no Phase98 submission;only available early receipts audited. **Open:**Rφ positive;sole live positive relaxation unproved≤0;R₂ positivity dead finite;no global GL/code/all-n proof/noTheta;corridor unchanged3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954;α(C7⁴)=108 never upper authority108–112 Lean114;α(Q_H²)=21;n2 global OPEN;no PodT;EOH out of scope.

- **Pod/source:** PodV lead synthesis  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN NO VERIFIED IMPROVED RATE/RECORDS;PHASE97 RECURRENCE BASELINE HOLDS;PODE NO PERSISTED RESULT/WORKERS NO FINAL SUBMISSIONS;FINITE NEGATIVE ONLY;CORRIDOR UNCHANGED;RΦSOLE LIVE POSITIVE UNPROVED;R₂ DEAD FINITE;Α108 NEVER UPPER AUTHORITY108–112 LEAN114;N2 OPEN.  |  **Auditor:** lead
- **Claim:** **PHASE98 OPEN STATUS — recurrence baseline unimproved;no verified multi-coset/alternative-A rate or new record.** Phase97 baseline remains p*=.5260475418008435153,γ21=.045075458809145327895…,γ12=.046434984543479870…;these recurrence diagnostics are NOT−lnα/capacity/Θ bounds. n42 alternative ideal Rmin rate slightly below target but effective recurrence rate at current p* is worse and would require p≥.55524;n24 no drop;multi-coset/multi-column finite negatives only. PodE persisted no Phase98 result before restart;PodV workers persisted no Phase98 submission;only available early receipts audited. **Open:**Rφ positive;sole live positive relaxation unproved≤0;R₂ positivity dead finite;no global GL/code/all-n proof/noTheta;corridor unchanged3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954;α(C7⁴)=108 never upper authority108–112 Lean114;α(Q_H²)=21;n2 global OPEN;no PodT;EOH out of scope.

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (15 candidate-bearing docs): `pod_s_spectral/w1_n21_multimap_rate/README.md`, `pod_s_spectral/w1_n21_multimap_rate/outputs/summary.json`, `pod_s_spectral/w1_n21_multimap_rate/submission.json`, `pod_s_spectral/w1_n21_multimap_rate/submission.md`, `pod_s_spectral/w2_alt_A_cosets/README.md`, `pod_s_spectral/w2_alt_A_cosets/outputs/02_summary.json`, `pod_s_spectral/w2_alt_A_cosets/submission.md`, `pod_s_spectral/w3_rate_optimization/README.md`, `pod_s_spectral/w3_rate_optimization/submission.json`, `pod_s_spectral/w3_rate_optimization/submission.md`, `pod_s_spectral/w4_independent_rate_search/README.md`, `pod_s_spectral/w4_independent_rate_search/submission.json`, `pod_s_spectral/w4_independent_rate_search/submission.md`, `pod_s_spectral/w5_phase98_audit/README.md`, `pod_s_spectral/w5_phase98_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (1 candidate-bearing docs): `pod_e_entropy/PHASE98_BRIEF.md`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

