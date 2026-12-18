# WAVE 1 SEAT W1-COMB — EXTREMAL AND PROBABILISTIC COMBINATORICS

**Seat:** W1-COMB (w1-comb) · **task:** task-7 (rev 2; timeline task w1-comb, tree tree-bba8c42c2ad1a828) · **date:** 2026-12-17 · **write scope:** this file only (research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_COMB.md) · **no commit**.

**Truth anchor (fixed):** 3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954; audited d=700 lower checkpoint 3.2588407547461085. Both Theta(C_7) < vartheta(C_7) and equality remain open.

**Headline.** Three combinatorial cards, one theorem candidate, one executed kill test and one small compute path. W1-COMB-01 extends the Q-Psi design-strength LP boundary from d<=12 to d=13 (theta^13 at T=7; T=8 numerically infeasible). W1-COMB-02 is an honest kill: the orbit-unsymmetric 4-point/triangle (flag-algebra) LP at n=2 still equals theta^2. W1-COMB-03 corrects an invalid inference in FC-1/CJ-3: the R0 identity does NOT force K-flatness at rate theta (the archive's own R1/R3 already say the identity-only relaxation has no epsilon lower bound); it also gives the exact K-flatness defect spectrum of all 1016 C_7^3 33-code orbits and proves D>0 for every finite nonempty independent set.

---

## 1. READING RECEIPT

Files read for this seat (all in-tree; read tool / targeted ranges):

- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md (1-38), AMENDMENT_1.md (1-27), CROSSREF_PROTOCOL.md (1-235), WAVE1_SEAT_BRIEFS.md (1-197; common contract 7-56, W1-COMB brief 87-91, role table 165-197), CLAIM_LEDGER_SCHEMA.md (structure checked).
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md: §0-§2 (1-108 scan), A (113-142), B (144-171), C (173-203), G (293-318), load-bearing holes §4 (448-461), frontier slate §5 (463-473), cross-links §6 (475-494), source index §7 (496-505).
- research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl (all 38 rows parsed; claim ids, statuses, prior-art pointers).
- memory/WORKING_STATE.md 1-200 plus targeted 2026-12-17 entries (Q-Psi, K-flat, 33-code orbit, R0) by grep.
- research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md 1-175 (H1-H6, W1-W19; especially H2/H3, W2/W3, TP/MR).
- research/07_mechanism_campaigns/c7_discovery_lab/seats/field-combinatorics.md 1-171 (FC-1..FC-4, all prior combinatorial cards and the K-flat/Rao facts).
- research/06_socratic_steps/socratic_step23_convocation/combinatorics_architect/README.md 1-115 (CA-1..CA-3; prior flag-algebra/Turan status; 4-point CA-3).
- research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md 10-40 and 90-130; research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/README.md 1-120 and qpsi_cert/qpsi_lib.py 1-154.
- research/06_socratic_steps/socratic_step23_convocation/optimization_architect/README.md 1-110 (theta-ceiling d=4, scalar-profile certificate, d=5 pointer).
- research/07_mechanism_campaigns/operation_c7_crash/PHASE0_SYNTHESIS.md 14-25 (R0 identity) and research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/README.md 34-42, 144-158 (R0 setup, R1-R4, conclusion).
- research/07_mechanism_campaigns/operation_c7_crash/phase2/bias-mechanism/README.md 65-90 (prior 33-code-orbit bias work B3; no defect census).
- research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md 7-11 (3-point BV SDP), TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md 45-51 (980 optima, 3 orbits), KILL_LOG.md 41-46 (FC-1 n=2 check), seats/conjecturer.md 76-95 (CJ-3).
- search/upper/c7_cube_33_orbits.txt (1016 labelled orbit representatives; header + all rows parsed: 33 words each, 0 conflicts re-checked).
- WAVE1 directory checked twice; no other seat memo was yet materialised there during this sitting.

Archive search. scripts/archive_search.py hardcodes /home/callard/shannon; on this macOS host I built a private index at /tmp/c7comb/ARCHIVE_INDEX.sqlite (5,760 files, 92,406 chunks) with immutable path patches and ran a path-monkeypatched archive_search copy with skip_sync=True. I did NOT edit the repo memory index. Queries and top hits are logged in §10.

---

## 2. OUTPUT AT A GLANCE

| item | id | status | one-line |
|---|---|---|---|
| Mechanism card 1 | W1-COMB-01 | NUMERICAL | Q-Psi design-strength LP at d=13: T=7 optimum = theta^13 (ratio 0.999999999999959); T=8 infeasible (phase-I slack t*=-0.7155). |
| Mechanism card 2 | W1-COMB-02 | NUMERICAL negative (kills this lever) | Orbit-unsymmetric 4-point/triangle (flag-algebra) LP on C_7^2: 20 orbit variables + 2401 triangle inequalities, optimum 11.006915699018 = theta^2, no cut. |
| Mechanism card 3 | W1-COMB-03 | PROVED core + NUMERICAL | Weighted R0 defect theorem; FC-1/CJ-3 rate-to-flatness inference corrected/refuted; all 1016 33-code orbits D in [0.0502197, 0.0774424], median 0.0606513; W=delta verified; no exact K-flat independent set. |
| Theorem candidate | TC-COMB-01 | CONDITIONAL on archived R0 + B11 (analytic core) | delta = sum_{K_n\0} L p; delta/(lambda1 lambda0^{n-1}) <= D <= delta/lambda2^n; D>0 for every finite nonempty independent S. |
| Pre-registered kill test | KT-COMB-01 | RUN, NEGATIVE (kills T=8 survival) | Q-Psi d=13 T=8 feasibility slack t*=-0.715546<0; T=7 control t*=-5.1e-15. |
| Small compute path | CP-COMB-01 | READY | 33-code K-flatness defect scan: reads search/upper/c7_cube_33_orbits.txt; outputs min/median/max D and W=delta. |

---

## 3. MECHANISM CARDS

### W1-COMB-01 — Q-Psi design-strength boundary at d=13

- **claim_id / card_id:** W1-COMB-01 / EV-W1-COMB-01. **seat:** W1-COMB. **wave:** 1. **date:** 2026-12-17.
- **category:** [A, C, E]. **frontier:** F2 (LP-strength boundary; adjacent to face II). **type:** structural (finite LP boundary). **status:** NUMERICAL (no all-n claim).
- **shared formal structure from another field:** DESIGN THEORY / orthogonal arrays. A strength-T orthogonal array condition is the Fourier vanishing of the pair-difference type law; Q-Psi adds these linear design constraints to the Delsarte type-LP (Rao-bound hierarchy). The object imported is the D_7 wr S_d-symmetrised difference-type distribution and its Krawtchouk/character table; no graph-specific analogy is used.
- **statement (exact quantifiers).** Let d=13, q=7, types t=(n_0,n_1,n_2,n_3) with sum d; let phi_m(t)=K_m(t)/N_m, K_m(t)=[y^m x^t] P^d / Mult(d;t), P_{ij}=lambda_i(j), lambda_i(0)=2 (i>=1), lambda_i(j)=2cos(2 pi i j/7), lambda_0(j)=1; N_m=Mult(d;m)2^{m_1+m_2+m_3}; edge types have n_2=n_3=0 and n_1>0. Define Q-Psi_d(T) = max sum_t a_t subject to a_(d,0,0,0)=1, a_t=0 on edge types, a_t>=0, sum_t a_t phi_m(t)>=0 for all m!=0, and sum_t a_t phi_m(t)=0 for all m!=0 with wt(m):=m_1+m_2+m_3 <= T. Then for d=13, T=7: Q-Psi_13(7)=5899655.625072874, while theta^13=5899655.625073114, ratio 0.9999999999999593 (HiGHS status 0). The d=12,T=7 control reproduces 1778254.1937676007 vs theta^12, ratio 1.000000000000115 (status 0). d=13,T=8: direct HiGHS status 4 (unknown/primal infeasible); phase-I slack LP (maximise the minimum Delsarte slack) gives optimal slack t*=-0.7155461497<0, so T=8 is numerically infeasible. T=7 phase-I gives t*=-5.1e-15 (feasible boundary). 560 types, 546 free non-edge non-anchor variables, 559 Delsarte rows; 119 OA equality rows at T=7, 164 at T=8.
- **invariant / sign.** Invariant: LP optimum Q-Psi_d(T). Sign: expected upper-bound direction; observed delta=value/theta^13-1 = -4.07e-14 at T=7 (zero within solve tolerance); T=8 infeasible means no feasible law at all. No strict corridor move: this is an LP boundary datum, not an upper bound below theta^13.
- **why new after nearest prior.** STEP21 (research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md:14 and 36) records strength-blindness for d=1..12 and explicitly says "d>=13 untested"; WALL_AUTOPSY H3 (:40) and W3 (:108) name the same hole. We extend the finite grid by one d and locate its boundary: T_max(13)=7 (consistent with floor(0.6d)), and the first infeasible cell is T=8. This is the first computation of that cell.
- **assumption broken.** "The Q-Psi stress test stops at d<=12; the first untested d is where a strength constraint may start to drop the value." TESTED NEGATIVE at d=13,T=7; T=8 is infeasible. No all-d or analytic statement is claimed.
- **mechanism / formal correspondence.** OBJECT: D_7 wr S_13-symmetrised pair-difference law a_t / OA-strength-constrained Krawtchouk-type linear programme. POSITIVITY SIGN: Fourier nonnegativity (sum a_t phi_m(t)>=0, Delsarte) plus a_t>=0; OA equalities = 0 for wt(m)<=T. COMPLEXITY: 560 types, 546 free variables, 559 inequalities, 119/164 equality rows; two dense LPs solved by HiGHS (scipy 1.18.1) in 43.6 s (T=7) and 33.4 s (direct T=8, status 4), plus 65.4 s nullspace/phase-I. ARGUMENT SHAPE: primal feasible witness value + dual LP upper bound; boundary tested by phase-I slack and nullspace reduction.
- **falsifiable consequence.** A verified feasible Q-Psi_13(7) point with sum <= theta^13(1-1e-9), or an independently verified T=8 feasible point, would kill the stated boundary datum. If T=8 is truly infeasible, any T>=8 is infeasible by monotonicity and the empirical T_max=floor(0.6d) pattern extends to d=13.
- **falsifier / kill condition.** Killed by an independent exact/rational LP rerun that finds T=7 value below theta^13 by more than 1e-9 relative, or finds a T=8 feasible point (contradicting t*<0). Cheapest is a rerun with a second solver or exact Farkas certificate for T=8.
- **minimal test.** Python script /tmp/c7comb/qpsi_d13.py (scipy 1.18.1, HiGHS): prints d=12 T=7 control 1778254.1937676007, d=13 T=7 5899655.625072874 (ratio 0.9999999999999593), d=13 T=8 status 4. Phase-I tester /tmp/c7comb/qpsi_phase1.py prints t*=-0.715546 (T=8) and t*=-5.1e-15 (T=7).
- **compute path.** Input: qpsi_lib.build_K(13,7) and phi_from_K (existing repo module); CPU only, <1 GB; 1-3 min. No solver arbitrariness; tolerances default HiGHS. Artifact = this memo (recorded numbers).
- **prior art / historical backlinks (4, distinct targets; quote strings exact; full strings in §7).**
  1. C7-HIST-017 (NUMERICAL) — research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:9 — theta-ceiling d=4 LP = theta^4 — relation: extends (adjacent LP-strength boundary).
  2. C7-HIST-024 (NUMERICAL) — research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:9 — 3-point BV SDP 10.259448 on C_7^2 — relation: extends/calibrates (finite-n LP bound context).
  3. C7-HIST-030 (seed CONDITIONAL; AMENDMENT_1:23 says A41-1 closed, L2>=3.27208497 unconditional) — docs/REASSESSMENT_2026-12-17.md:22 — theta-rank/Lasserre bound quote — relation: extends.
  4. C7-HIST-005 (PROVED) — docs/HANDOFF_CLAUDE_STEP19.md:16 — theta(C_7) formula corridor — relation: calibrates.
- **cross-seat links (two-way; accepted by messages).**
  - CITE-IT-COMB-01 -> W1-IT-03 (W1-IT; fractional-cover Lambda-Shearer defect FI-4) — label extends — reply_state accepted.
  - CITE-TCS-COMB-02 -> W1-TCS-01 (W1-TCS; PROVED no-go: no Polya/Handelman nonnegative-coefficient copositivity certificate at the s=3/5 G2 threshold) — label extends — reply_state accepted.
- **calibration quartet.** C5: PASS (archive C5 gate: all feasible C5 Q-Psi cells equal sqrt(5)^d for d<=11; d=12 tolerance caveat recorded; no strictness claim). G27: N/A (q=7 cyclotomic type-LP, C7-specific; no general all-n bound engine). vacuity/MH-1: PASS — OA-strength rows have content (d=11,T=7 and d=12,T=8 were exactly infeasible in STEP21 via Q(alpha) Farkas; uniform^{tensor k} is not a 0/1 independent set); conclusion is not an identity. prior-art: PASS — queries logged, 4 exact backlinks, nearest prior located; independent dup review pending. Extended controls: W32.3/G0 not triggered (no spectral point; not a code-count statistic).
- **dependencies / grader / evidence / novelty / dup_check.** Depends on C7-HIST-005 (theta), the Q-Psi LP definition and d<=12 grid (sources cited), qpsi_lib module. Grader: W1-VERIFY/W1-SPEC independent rerun; CRO reviews. Evidence: run log /tmp/c7comb/qpsi_d13.log (d=12 control, d=13 T=7/8), qpsi_phase1.py output; run_by W1-COMB, verified_by pending. Novelty: author candidate EXTENDS W3; reviewer W1-SPEC requested, verdict pending. dup_check block:
    queries: ["Q-psi strength", "Delsarte LP", "theta-ceiling", "Rao bound orthogonal array", "Q-psi d=13"]
    hits: STEP21_SYNTHESIS.md:14,36; qpsi_cert/README.md:9; WALL_AUTOPSY.md:40,108; STEP21_SYNTHESIS.md:112
    object_key: "Delsarte type-LP + OA-strength linear equalities | Fourier nonnegativity + OA equality | finite 560-type LP at d=13 | boundary cell computation"
    nearest_prior: "STEP21 d<=12 strength-blind grid; WALL_AUTOPSY H3/W3; no d=13 cell on record"
    verdict: "EXTENDS (author candidate; independent reviewer pending)"

### W1-COMB-02 — Orbit-unsymmetric 4-point/triangle (flag-algebra) LP at n=2 does not cut theta^2

- **claim_id / card_id:** W1-COMB-02 / EV-W1-COMB-02. **seat:** W1-COMB. **wave:** 1. **date:** 2026-12-17.
- **category:** [A, C, B]. **frontier:** F2. **type:** no-go (finite negative). **status:** NUMERICAL negative (REFUTED as a lever at n=2).
- **shared formal structure from another field:** FLAG ALGEBRAS / graph homomorphism densities (Razborov): a rooted two-vertex flag with difference-type labels; the triple-intersection ("triangle") inequality is the 3-point moment inequality not visible in the type-averaged pair LP.
- **statement (exact quantifiers).** For n=2 let a_d=r(d)/M (d in Z_7^2), r(d)=|S cap (S+d)|; a_0=1; a_d=0 for edge differences (all coords in {0,+-1}, d!=0); Delsarte Fourier constraints sum_d a_d cos(2 pi k.d/7)>=0 for all k!=0. Impose additionally ALL triangle inequalities a_d + a_e <= 1 + a_(d-e) for all d,e in Z_7^2 (valid because |S cap(S+d)|+|S cap(S+e)| <= |S| + |S cap(S+d) cap (S+e)| <= M + r(d-e)). Use the orbit-unsymmetric real symmetric formulation: 20 free orbit variables for unordered {d,-d} pairs (41 allowed differences), not type-averaged. LP optimum = 11.006915699018155; the plain Delsarte LP value on the same variables is 11.00691569901816 = theta^2. No cut. (2401 triangle rows; duplicate/symmetric constraints included.)
- **invariant / sign.** Invariant: the orbit-unsymmetric 4-point LP optimum. Sign: zero drop; the gap theta^2 - alpha_2 = 1.006915699 is untouched. This kills the cheapest non-type 4-point flag-algebra separator at n=2.
- **why new after nearest prior.** FC-2 (field-combinatorics.md:70-94) added type-averaged 4-point energy/triangle inequalities and left theta^2,36.517 unchanged; FC-3 (:95-113) showed only the tautological type-union Turan cut survives and said "A flag-algebra argument would have to use non-type (individual difference) flags, which is exactly CA-3's orbit-unsymmetric 4-point object (FC-2 #2) — not a separate mechanism" (field-combinatorics.md:107). CA-3 (combinatorics_architect/README.md:75-81) listed the orbit-unsymmetric 4-point LP as unexecuted. We execute that first test: it is negative.
- **assumption broken.** "The orbit-unsymmetric 4-point triangle inequalities (the first non-type flag-algebra floor at n=2) separate theta^2 from alpha_2." Refuted at n=2. Also confirms the prior statement that the 3-point relaxation is theta-tight (combinatorics_architect/README.md:28).
- **mechanism / formal correspondence.** OBJECT: orbit-unsymmetric difference-correlation vector (a_d) plus rooted two-flag counts; POSITIVITY SIGN: triangle inequalities / nonnegative triple intersection (PSD Gram of rooted pair profiles is the general flag-algebra form); COMPLEXITY: 20 free orbit variables, 2401 triangle inequalities plus 48 cosine Fourier rows (24 independent up to k<->-k); ARGUMENT SHAPE: LP duality; the Delsarte optimum remains feasible so the upper-bound dual is unchanged.
- **falsifiable consequence.** Any valid 3-point/4-point inequality not implied by Delsarte that lowers the n=2 LP optimum below 11.006915699018155 would kill this negative. In the other direction, an actual 11-independent set in C_7^2 (impossible, alpha_2=10 PROVED) would kill the bound context.
- **falsifier / kill condition.** Add any valid inequality or SDP block (non-type 4-point or full flag-algebra PSD) with numerical optimum <theta^2(1-1e-9); or independent rerun finding the stated LP value differs. Cheapest: solve the same LP with a second LP solver.
- **minimal test.** /tmp/c7comb/venv/bin/python -B /tmp/c7comb/tri_lp_n2.py -> prints "Delsarte value 11.00691569901816 0"; "tri LP value 11.006915699018155 0". Details in §6.
- **compute path.** CPU only; 20 variables; dense LP solved by HiGHS in <1 s; memory negligible. Script /tmp/c7comb/tri_lp_n2.py (ephemeral, not committed; formula above is self-contained).
- **prior art / historical backlinks (4).**
  1. C7-HIST-024 (NUMERICAL) — SPHERICAL_HARMONICS_PLAN_2026-12-17.md:9 — 3-point BV SDP 10.259448 on C_7^2 (finite-n 3-point bound) — relation extends/calibrates.
  2. C7-HIST-023 (PROVED) — TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:47 — 980 maximum independent sets of C_7^2 — relation calibrates (alpha_2=10).
  3. C7-HIST-030 (CONDITIONAL seed; AMENDMENT_1:23 supersedes) — docs/REASSESSMENT_2026-12-17.md:19 — two-face reduction: n-uniform level>=2 is Face II — relation extends.
  4. C7-HIST-005 (PROVED) — docs/HANDOFF_CLAUDE_STEP19.md:16 — theta(C_7) corridor — relation calibrates.
- **cross-seat links (two-way, accepted by messages).**
  - CITE-GEOM-COMB-01 -> W1-GEOM-01 (W1-GEOM; 3-point Bachoc-Vallentin harmonic recoupling) — label extends — accepted.
  - CITE-TCS-COMB-01 -> W1-TCS-03 (W1-TCS; exact Chvatal closure 49/3 on C_7^2, 25/3 on C_5^2, triangle-cover dual) — label extends — accepted.
  - CITE-COMB-REP-01 -> W1-REP-03 (W1-REP; type-limit SDP, ordered triple-type counts 172,14878,862924,37752925) — label extends — accepted.
  - CITE-WILD-COMB-2 -> W1-WILD-02 (W1-WILD; causal-order/comparability no-go C_7^n) — label extends — accepted.
- **calibration quartet.** C5: PASS — every added inequality is valid for every graph (three-line proof above); C_5^2 optimum 5 remains feasible and no over-kill can occur; the mechanism makes no strictness theorem. G27: N/A (finite n=2, C_7-specific computation). vacuity/MH-1: PASS — inequalities are non-tautological (some are violated by the Delsarte optimum in the Turan family, FC-3); uniform^{tensor} is not a code; the LP is not an identity. prior-art: PASS — queries logged; nearest prior FC-2/FC-3/CA-3; independent dup review pending. Extended: W32.3/G0 not triggered.
- **dependencies / grader / evidence / novelty / dup_check.** Depends on C7-HIST-003 (alpha_2=10), C7-HIST-024, and the quoted FC/CA memos; no unproved premise for the finite LP statement. Grader: W1-TCS or W1-VERIFY independent LP rerun; CRO dup review. Evidence: run log for /tmp/c7comb/tri_lp_n2.py (stdout captured in session); run_by W1-COMB, verified_by pending. Novelty: author candidate; reviewer pending. dup_check:
    queries: ["flag algebra", "triangle inequality Delsarte", "three-point SDP", "flag algebra SDP"]
    hits: field-combinatorics.md:70-113; combinatorics_architect/README.md:28,75-81; STEP21 etc.
    object_key: "orbit-unsymmetric 4-point difference-correlation LP | triangle/triple-intersection positivity | 20 orbit vars + 2401 inequalities at n=2 | LP no-cut"
    nearest_prior: "FC-2 type-averaged 4-point negative; FC-3 non-type pointer; CA-3 unexecuted orbit-unsymmetric test"
    verdict: "EXTENDS (author candidate; first executed orbit-unsymmetric version)"

### W1-COMB-03 — Weighted R0 defect, correction of the K-flat implication, and the 33-code orbit defect spectrum

- **claim_id / card_id:** W1-COMB-03 / EV-W1-COMB-03. **seat:** W1-COMB. **wave:** 1. **date:** 2026-12-17.
- **category:** [A, G, C, F]. **frontier:** F5 (exact equality-support/design structure). **type:** structural + no-go (correction) + finite numerical spectrum. **status:** PROVED analytic core; NUMERICAL spectrum.
- **shared formal structure from another field:** DESIGN THEORY / coding theory: Delsarte designs, orthogonal arrays, Rao bound; Fourier-support equality condition (K-flatness) and the R0 eigenvalue-profile identity. Imported object: K_n={0,+-1,+-2}^n and the product eigenvalues L(k)=prod_i lambda_{k_i}, lambda_j=1+cos(2 pi j/7)/cos(pi/7); lambda_0=7/theta=2.109916, lambda_1=1.692021, lambda_2=0.753020, lambda_{+-3}=0.
- **statement (exact quantifiers).** For every n>=1 and every independent S subset Z_7^n with M=|S|: set p(k)=|hat 1_S(k)|^2/(7^n M), K_n={0,+-1,+-2}^n, D(S)=sum_{k in K_n\{0\}} p(k), delta=1-M/theta^n. Then (a) [R0; archived] delta = sum_{k in K_n\{0\}} L(k) p(k). (b) lambda_2^n <= L(k) <= lambda_1 lambda_0^{n-1} for k in K_n\{0}, hence delta/(lambda_1 lambda_0^{n-1}) <= D(S) <= delta/lambda_2^n. (c) D(S)>0 for every nonempty independent S: if D=0 then delta=0 so M=theta^n, contradicting alpha(C_7^n)<theta^n for every finite n (B11; also theta^n noninteger). (d) [NUMERICAL] Over all 1016 Aut(C_7^3)-orbits of 33-word independent sets (alpha_3=33): D min 0.0502196716 (orbit 268), median 0.0606513, q25 0.0578367, q75 0.0640436, mean 0.0611706, max 0.0774424065 (orbit 974); all 1016 satisfy W:=sum_{K_3\0}L p = delta = 0.09631831709 to 1e-15; R0 bound delta/lambda_2^3=0.2255738; max coordinate-marginal deviation 0.069264 (no 33-code is an OA strength-1 because 7 does not divide 33). (e) [NUMERICAL, reproduction of archived out-of-Z mass] record witnesses: d4 108-set D=0.06617, d5 367-set 0.05862, d6 1109-set 0.03832 (wa6 seed 0.04394), d7 3686-set 0.02037; D/delta = 0.61,0.67,0.23,0.12.
- **invariant / sign; correction.** Invariant: D(S), the K_n-flatness defect. Sign: negative correction — the inference "M^{1/n}->theta implies D(S)->0", used in FC-1 (field-combinatorics.md:36-40) and CJ-3 (conjecturer.md:80), is NOT a consequence of R0 because lambda_2=0.753<1: D<=delta/lambda_2^n and delta can decay subexponentially, so the bound diverges. The archive's own R1/R3 (phase1/rigidity-bound/README.md:147,151) already state that the identity-only relaxation has no epsilon lower bound and that epsilon decays empirically (.0675->.0204) while delta stays O(1). A probability vector on K_n\0 supported on frequencies with all nonzero coordinates +-2 has L=lambda_2^n, D=1, delta=lambda_2^n->0 — so the R0 identity alone allows delta->0 with D not->0. This REFUTES the inference, not the separate open K-flat conjecture (KF: no theta-rate sequence with D->0) which remains CONJECTURE.
- **why new after nearest prior.** Prior: FC-1 introduced K-flatness and did the n=2 7-permutation check; CJ-3 stated the conjecture; R1/R3 retired the epsilon-column; KILL_LOG:45 records the n=2 check. New here: (i) the exact quantitative two-sided defect theorem (b) and the proof of (c) from R0+B11 (no exact K-flat independent set); (ii) the explicit correction of the invalid rate-to-defect inference; (iii) the first exhaustive K-flatness-defect spectrum over all 1016 33-code orbits (not a sample; previous RT2 work tested 3 orbits for FI-4 entropy, not defect); (iv) an exact MILP check at n=2: only the empty set is a K-flat independent set.
- **assumption broken.** "R0's lambda_2 floor forces K-flatness at rate theta; hence a no-asymptotically-K-flat theorem would give Theta<theta." Broken at the first step: rate theta gives delta->0 but not D->0; the correct inequality is the weighted identity (a). Also "exact K-flat equality designs exist" — no: (c). The design-support test on actual optima: no 33-code is an OA; D is far from zero.
- **mechanism / formal correspondence.** OBJECT: K_n-flat Fourier-support design / R0 eigenvalue-weighted power spectrum. POSITIVITY SIGN: lambda_2^n>0 and L(k)>=lambda_2^n (weighted identity); alpha_n<theta^n strictness. COMPLEXITY: exact identity over 7^n-cycle eigenvalues; complete 1016-orbit scan; 49-binary MILP for exact n=2 K-flat. ARGUMENT SHAPE: R0 identity + eigenvalue bounds + strict Delsarte LP + finite exhaustive orbit enumeration.
- **path_to_theta (honest).** No current path after the correction. The explicit missing quantity is a code-specific bound D(S_n)=o(1) for theta-rate sequences (or D<=g(delta) with Lambda_n g(delta)=o(delta)); R0 alone gives only D<=delta/lambda_2^n (diverges for subexponential delta). Even the original FC-1 contrapositive is not established. A proof of KF (no theta-rate sequence with D->0) would NOT alone give Theta<theta without such a transfer lemma. This card's corridor contribution is to REMOVE a false route and record exact data.
- **falsifiable consequence.** For the theorem: any counterexample to (b)/(c) (e.g. an exact K-flat independent set) or any 33-code orbit with W != delta (all verified equal). For KF: a theta-rate sequence with D->0 would kill KF. Numerical correction predictions: all 1016 D values and W=delta reproduce.
- **falsifier / kill condition.** A verified independent K-flat set (D=0) contradicts (c) (and would also contradict archived B11); a computation error in the orbit scan/W=delta would kill (d); a proof of the rate-to-defect implication would reinstate FC-1 (we believe impossible from R0; would need new structure).
- **minimal test.** CP-COMB-01 in §6: 1016-orbit defect scan; and /tmp/c7comb/kflat_n2_milp.py (scipy.optimize.milp): with at least one point the MILP is infeasible; max size is 0. Also /tmp/c7comb/defect_witnesses.py reproduces d4-d7 values.
- **compute path.** CPU only, pure Python+numpy for the scan (seconds); MILP <1 s; inputs are the in-tree 33-code orbit file and seed witness files. Artifacts: stdout summary recorded here.
- **prior art / historical backlinks (5).**
  1. C7-HIST-005 (PROVED) — docs/HANDOFF_CLAUDE_STEP19.md:16 — theta corridor — relation calibrates.
  2. C7-HIST-023 (PROVED) — TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:48 (or :47) — 980 C_7^2 optima in 3 orbits — relation calibrates; finite optimum structure.
  3. C7-HIST-024 (NUMERICAL) — SPHERICAL_HARMONICS_PLAN_2026-12-17.md:9 — 3-point BV SDP — relation extends (finite-n bound context).
  4. C7-HIST-026 (PROVED) — memory/WORKING_STATE.md:214 — Z[zeta_7] obstruction norm 2^6*7^8 — relation extends (cyclotomic Fourier arithmetic).
  5. C7-HIST-007 (PROVED) — docs/BREAKTHROUGHS.md:69 — complement-sacrifice / W32.3 — relation calibrates (no spectral point; no contradiction with complement window).
  Additional non-ledger nearest prior (source evidence, not counted): field-combinatorics.md:36-49 (FC-1 and its R0 inequality), conjecturer.md:80 (CJ-3), rigidity-bound/README.md:147,151,157 (R1/R3/conclusion), KILL_LOG.md:45, PHASE0_SYNTHESIS.md:19.
- **cross-seat links (two-way, accepted by messages).**
  - CITE-GEOM-COMB-02 -> W1-GEOM-03 (spherical-design / harmonic-moment defect) — label extends — accepted.
  - CITE-GEOM-COMB-03 -> W1-GEOM-02 (Brunn-Minkowski/Kneser doubling no-go) — label extends — accepted.
  - CITE-COMB-NUM-01 -> W1-NUM-03 (D_pc count-vector L_pc amplification) — label extends — accepted.
  - CITE-COMB-REP-02 -> W1-REP-01 (D_7 wr S_2 orbit counts for Gamma3) — label extends — accepted.
  - CITE-WILD-COMB-1 -> W1-WILD-01 (holographic entropy-cone/MMI test on a 28-code) — label calibrates — accepted.
- **calibration quartet.** C5: PASS — C_5 has exact equality alpha(C_5^2)=5=theta(C_5)^2, so D=0 is attainable there (rigidity-bound:163 notes C_5^2 tight code epsilon=0); our strictly-positive D theorem uses the C_7-specific strictness alpha_n<theta^n and therefore does not over-kill C5. G27: N/A (spectral identity is C7-specific; no all-n bound claim). vacuity/MH-1: PASS — D is not identically 0 (values .05-.077 on optima; D=0 would force M=theta^n, impossible); uniform^{tensor} is not an independent set and the identity has content. prior-art: PASS — queries logged; 4+ exact backlinks; nearest prior/R1/R3 quoted; independent dup review pending.
- **dependencies / grader / evidence / novelty / dup_check.** Depends on R0 identity (PHASE0_SYNTHESIS:19; rigidity-bound:39), C7-HIST-005 (theta), strictness alpha(C_7^n)<theta^n (B11/baseline; C7-HIST-011/017 context), C7-HIST-023 (finite optima), and the orbit list search/upper/c7_cube_33_orbits.txt. Grader: W1-NUM/W1-VERIFY independent recompute; CRO duplicate review. Evidence: /tmp/c7comb/design_defect_33.py, design_defect_33_stats.py, defect_witnesses.py, kflat_n2_milp.py; W=delta on all 1016 to 1e-15, bad=0. Novelty: author candidate EXTENDS (K-flat data + correction); reviewer pending. dup_check:
    queries: ["K-flat", "K-flatness defect", "design support", "33-code orbit", "33-code defect", "Rao bound orthogonal array"]
    hits: field-combinatorics.md:32-69; conjecturer.md:76-88; KILL_LOG.md:45; rigidity-bound:147,151; no prior 1016-orbit defect spectrum found.
    object_key: "K_n-flat Fourier-support design | R0 eigenvalue-weighted identity and positivity | all 1016 33-code orbits + MILP at n=2 | correction + exhaustive defect spectrum"
    nearest_prior: "FC-1 K-flat definition and n=2 7-set check; CJ-3 conjecture; R1/R3 already retired identity-only epsilon lower bounds"
    verdict: "EXTENDS + CORRECTION (author candidate; independent reviewer pending)"

---

## 4. THEOREM CANDIDATE — TC-COMB-01 (weighted R0 defect theorem)

**Candidate id:** TC-COMB-01; linked to W1-COMB-03 (same claim family; counts under that card's backlinks/cross-links). **Status:** CONDITIONAL on two archived PROVED inputs (R0 identity; strictness alpha(C_7^n)<theta^n for all finite n); analytic core fully written.

**Exact statement.** For every integer n>=1 and every independent set S subset Z_7^n, M=|S|, with theta=7cos(pi/7)/(1+cos(pi/7)), K_n={0,+-1,+-2}^n, p(k)=|hat 1_S(k)|^2/(7^n M), L(k)=prod_i lambda_{k_i}, lambda_j=1+cos(2 pi j/7)/cos(pi/7), D(S)=sum_{k in K_n\{0\}}p(k), delta=1-M/theta^n:
  (I) delta = sum_{k in K_n\{0\}} L(k) p(k).
  (II) delta/(lambda_1 lambda_0^{n-1}) <= D(S) <= delta/lambda_2^n, where lambda_0=2.109916..., lambda_1=1.692021..., lambda_2=0.753020...
  (III) D(S)>0 for every nonempty independent S; in particular no exact K-flat (D=0) independent set exists at any finite n.
  (IV) [NUMERICAL subclaim, not part of the theorem] the 1016-orbit C_7^3 spectrum and W=delta values quoted in W1-COMB-03.

**Hypotheses / dependencies.** H1 R0 identity [PROVED, research/07_mechanism_campaigns/operation_c7_crash/PHASE0_SYNTHESIS.md:19-22 / phase1/rigidity-bound/README.md:39]. H2 strictness alpha(C_7^n)<theta^n for every finite n [PROVED, baseline B11: docs/REASSESSMENT_2026-12-17.md:17 / ShannonC7/CubicBounds.lean:11-13; also C7-HIST-005 context]. H3 elementary eigenvalue ordering lambda_0>lambda_1>lambda_2>0=lambda_{+-3} [PROVED by definition; can be checked by Q(alpha) arithmetic].

**Proof-obligation DAG.**
- P1 (eigenvalue bounds): for k in K_n\{0}, at least one coordinate is nonzero so L(k) includes at least one lambda_1 or lambda_2 factor and the rest lambda_0/lambda_1/lambda_2 <= lambda_0; check max is one lambda_1 and n-1 lambda_0 factors; min lambda_2^n. Done by coordinatewise comparison (no computation).
- P2 (R0): sum_k L(k)p(k)=delta (H1); terms outside K_n are zero because lambda_{+-3}=0; this gives (I) [equiv: P2 includes p normalization].
- P3: combine P1 and P2 termwise: lambda_2^n D <= delta <= lambda_1 lambda_0^{n-1} D -> (II).
- P4: if D=0 then (I) gives delta=0 -> M=theta^n; but M<=alpha(C_7^n)<theta^n (H2) -> contradiction; (III). (Also theta^n not integer; use H2 for safety.)
- No missing lemma for (I)-(III).

**Missing lemma (for the separate corridor-relevant statement).** A code-specific "rate-to-defect" transfer: if M_n^{1/n}->theta then D(S_n)->0, or any upper bound D(S_n)<=g(delta_n) with Lambda_n g(delta_n)=o(delta_n). This is NOT supplied by R0 (and is false for the identity-only relaxation; see correction C-1). The open conjecture KF ("no theta-rate independent-set sequence has D->0") is a separate CONJECTURE, not a theorem; even it would need the transfer lemma to give Theta<theta.

**Assumption ledger for TC-COMB-01.**

| id | assumption | status | evidence / kill |
|---|---|---|---|
| AL-01 | R0 identity delta=sum_{K_n\0}L p | PROVED (archived) | PHASE0_SYNTHESIS:19; rigidity-bound:39; re-verified on all 1016 orbits to 1e-15 |
| AL-02 | lambda_0=7/theta, lambda_1=1.692021, lambda_2=0.753020, lambda_{+-3}=0 | PROVED (elementary) | formula; verified in defect script |
| AL-03 | alpha(C_7^n)<theta^n for every finite n | PROVED (archived B11) | docs/REASSESSMENT:17; CubicBounds.lean:11-13 |
| AL-04 | D>0 theorem needs no other premise | PROVED here | P1-P4 above |
| AL-05 | KF conjecture (no theta-rate sequence with D->0) | CONJECTURE | no proof; kill by a theta-rate sequence with D->0 |
| AL-06 | rate-theta => D->0 | REFUTED as inference | lambda_2<1; R1/R3; explicit p on all-+2 support gives delta=lambda_2^n, D=1 |
| AL-07 | 33-code orbit file is complete/correct | DATA (3-solver history) | 1016 rows; all 33 words, 0 conflicts rechecked (bad=0); source TEN_SQUARE:47-48; use as NUMERICAL |
| AL-08 | no exact K-flat independent set at n=2 | PROVED by TC-1 + MILP check | MILP min infeasible/max 0 |

**DAG / missing lemma summary.** TC-COMB-01 = P1+P2+P3+P4; proven modulo H1,H2. The corridor question is untouched: no missing lemma is supplied for KF and the naive FC-1 contrapositive fails. Cost of verifying the theorem: seconds (or symbolic).

---

## 5. PRE-REGISTERED KILL TEST — KT-COMB-01

- **id:** KT-COMB-01. **What it kills:** the claim "Q-Psi strength-blindness extends beyond T=7 at d=13" (i.e. the first untested boundary cell is feasible with value theta^13).
- **Exact test.** Solve the phase-I LP: variables a_t (non-edge non-anchor) and slack t; constraints OA equalities at T=8 (164 rows), Delsarte sum a_t phi_m(t) >= t for all m!=0, a_t>=0, anchor=1; maximize t. Equivalent direct LP: Q-Psi_13(8). Python /tmp/c7comb/qpsi_phase1.py; inputs qpsi_lib (repo). Cost: ~65 s nullspace + <10 s phase-I; CPU only, <1 GB.
- **Pass / fail thresholds.** FATAL TO MECHANISM if t* >= -1e-9 or direct LP returns status 0 with feasible value >= theta^13(1-1e-9): then T=8 survives. Here t* = -0.7155461497 (strongly negative): FAIL (T=8 infeasible). T=7 control returns t*=-5.1e-15 (correct boundary), direct LP 5899655.625072874.
- **Result recorded:** d=13,T=7 value 5899655.625072874 (theta^13=5899655.625073114, ratio 0.9999999999999593); d=13,T=8 direct HiGHS status 4; nullspace status 4; phase-I t*=-0.715546. **Outcome:** boundary is T=7 (consistent with floor(0.6*13)=7); kills T=8 extension. Save log /tmp/c7comb/qpsi_d13.log and qpsi_phase1 output.
- **Secondary exact test (ran, negative for existence):** /tmp/c7comb/kflat_n2_milp.py on Z_7^2 with binary variables: independence + K_2-flat cyclotomic linear constraints (536 rows); with cardinality>=1 the MILP is **infeasible**; maximizing gives 0. This kills "a nonempty exact K-flat independent set at n=2" (also implied by TC-COMB-01).

---

## 6. SMALL REPRODUCIBLE COMPUTE PATH — CP-COMB-01

**Name:** 33-code K-flatness defect scan. **Input:** search/upper/c7_cube_33_orbits.txt (1016 non-comment rows: orbit_id stab orbit_size s0..s6 hex 49-bit masks; word for bit b in mask s is (s,b//7,b%7)). **Output:** 1016-orbit D distribution, W=delta check. **Prerequisites:** Python 3 + numpy only (no scipy, no solver). **Cost:** seconds, CPU, <100 MB. **Artifact:** numbers below / this memo; script is recreated by:

    cd <repo root>
    python3 - <<'EOF'
    import math, itertools, numpy as np
    theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    q=7; M=33
    c=1/(2*math.cos(math.pi/7))
    lam={0:1+2*c,1:1+2*c*math.cos(2*math.pi/7),2:1+2*c*math.cos(4*math.pi/7),3:0.0}
    K=list(itertools.product(range(-2,3),repeat=3))
    rows=[l.split() for l in open('search/upper/c7_cube_33_orbits.txt') if l.strip() and not l.startswith('#')]
    Ds=[]; Ws=[]
    for row in rows:
        masks=[int(h,16) for h in row[3:10]]
        pts=[(s,b//7,b%7) for s,m in enumerate(masks) for b in range(49) if (m>>b)&1]
        F=[abs(sum(complex(math.cos(2*math.pi*sum(ki*xi for ki,xi in zip(k,p))/q),
                            math.sin(2*math.pi*sum(ki*xi for ki,xi in zip(k,p))/q)) for p in pts))**2 for k in K]
        Ds.append(sum(F[i] for i in range(125) if K[i]!=(0,0,0))/(q**3*M))
        Ws.append(sum(F[i]*math.prod(lam[abs(ki)] for ki in K[i]) for i in range(125))/(q**3*M))
    print(len(rows), 'D mean/min/max', float(np.mean(Ds)), min(Ds), max(Ds))
    print('W range', min(Ws), max(Ws), 'delta', 1-M/theta**3)
    EOF

**Expected output (observed):**
    orbits 1016
    D mean 0.0611706 min 0.0502197 q25 0.0578367 median 0.0606513 q75 0.0640436 max 0.0774424
    W min 1 max 1 ; delta 1-M/theta^3= 0.09631831709
    lambda2^3 0.42699247256705963 D bound delta/lambda2^3= 0.22557380581175257
    min orbit 268 0.050219671627835014 max orbit 974 0.07744240645345095
(The script above omits quartiles; the full /tmp/c7comb/design_defect_33_stats.py printed them. All 1016 orbits decode to 33 words with 0 conflicting pairs: bad=0.)

**Other probes (same session; scripts in /tmp/c7comb, ephemeral):**
- Q-Psi d=13: /tmp/c7comb/qpsi_d13.py (d=12 T=7 control 1778254.1937676007; d=13 T=7 5899655.625072874; T=8 status 4). Requires scipy 1.18.1 HiGHS installed in a temp venv. ~44 s for T=7.
- Orbit-unsymmetric triangle LP: /tmp/c7comb/tri_lp_n2.py -> Delsarte 11.00691569901816; triangle LP 11.006915699018155; 20 orbit variables.
- n=2 K-flat MILP: /tmp/c7comb/kflat_n2_milp.py -> min with >=1 infeasible, max=0.
- Witness defect reproduction: /tmp/c7comb/defect_witnesses.py -> d4 .06617, d5 .05862, d6 .038324, d7 .020369.

---

## 7. LINK TABLES (exact quotes, two-way replies)

### 7.1 Historical backlinks used (quotes are exact substrings; length <=240)

- B1 (C7-HIST-017, NUMERICAL), research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:9:
  "1. **θ-ceiling d=4 CERTIFIED [Numerical] (optimization).** 35-type Delsarte type-LP at d=4 = θ⁴ (HiGHS, ratio 1−4.7e−15)"
- B2 (C7-HIST-024, NUMERICAL), research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:9:
  "**The one real positive:** the 3-point Bachoc–Vallentin / spherical-harmonic SDP on C7² gives `10.259448` (`rate 3.203037`) versus θ²=11.0069, exact on C5=2 and C7=3. It is a finite-n bound only."
- B3 (C7-HIST-030, seed CONDITIONAL; AMENDMENT_1:23 supersedes), docs/REASSESSMENT_2026-12-17.md:22:
  "- **θ-rank (AG-1, proved):** τ(G)=min exact Lasserre level. If τ(C₇ⁿ)≤T on an infinite subsequence then Θ=L_T≤θ. Data: τ=(2,3,≥3,≥3); L₂≥3.27208497 unconditional (A41-1 closed 2026-12-17), so τ(n)=2 infinitely often ⇒ Θ=L₂≥3.272085."
- B4 (C7-HIST-005, PROVED), docs/HANDOFF_CLAUDE_STEP19.md:16:
  "$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.3176672073940954.$$"
- B5 (C7-HIST-023, PROVED), research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:47:
  "- Enumerated all maximum independent sets of C7² (king graph on the 7×7 torus) by a cyclic row DP/backtrack: **980 sets** exactly (raw count 980)."
- B6 (C7-HIST-026, PROVED), memory/WORKING_STATE.md:214:
  "Exact $\mathbb{Z}[\zeta_7]$ $5\times 5$ obstruction determinant of $A_6$ is $14(\zeta^5 - \zeta^4 - \zeta^3 + \zeta^2)$ with exact field norm **`N(det) = 2^6 · 7^8`**"
- B7 (C7-HIST-007, PROVED), docs/BREAKTHROUGHS.md:69:
  "**any** $\boxtimes$-submultiplicative upper bound $\Phi$ with $\Phi(C_7) < \vartheta(C_7)$ MUST strictly sacrifice tightness on the complement:"
- B8 (C7-HIST-023, PROVED, second quote), TEN_SQUARE...:48:
  "- Under translations, coordinate reflections (±) and coordinate swap, they split into **3 orbits**: sizes **392, 392, 196**."
- B9 (C7-HIST-030, second quote), docs/REASSESSMENT_2026-12-17.md:19:
  "- **Two-face reduction (Zuiddam):** Θ<θ iff there is a new point f in the asymptotic spectrum with f(C₇)<θ (Face I), or an n-uniform level-≥2 certificate/analysis beating the LP rate (Face II)."

Per-card distribution: COMB-01 uses B1,B2,B3,B4; COMB-02 uses B2,B5,B9,B4; COMB-03 uses B4,B8(or B5),B2,B6,B7. All targets distinct within a card; >=2 distinct archive files per card; quotes verified as exact substrings by a script on 2026-12-17.

### 7.2 Cross-seat links (all two-way via agent messages; CRO to record replies)

| cite_id | from (this card) | target claim | target seat | label | reply_state | reason |
|---|---|---|---|---|---|---|
| CITE-IT-COMB-01 | W1-COMB-01 | W1-IT-03 | W1-IT | extends | accepted | FI-4 fractional-cover Lambda-Shearer defect is the non-LP/shearer complement of the linear Q-Psi boundary; both delimit LP-strength. |
| CITE-TCS-COMB-02 | W1-COMB-01 | W1-TCS-01 | W1-TCS | extends | accepted | Polya/Handelman no-go at s=3/5 is a non-SDP certificate boundary complementary to the Q-Psi LP boundary. |
| CITE-GEOM-COMB-01 | W1-COMB-02 | W1-GEOM-01 | W1-GEOM | extends | accepted | 3-point Bachoc-Vallentin harmonic recoupling is the geometric 3-point bound counterpart of the orbit-unsymmetric 4-point triangle LP. |
| CITE-TCS-COMB-01 | W1-COMB-02 | W1-TCS-03 | W1-TCS | extends | accepted | first Chvatal closure 49/3 on C_7^2 and our triangle LP both are finite-n relaxations strictly above alpha_2=10. |
| CITE-COMB-REP-01 | W1-COMB-02 | W1-REP-03 | W1-REP | extends | accepted | type-limit SDP/triple-type counts (172,14878,862924,37752925) is the n-uniform level-2 counterpart of the n=2 4-point flag LP. |
| CITE-WILD-COMB-2 | W1-COMB-02 | W1-WILD-02 | W1-WILD | extends | accepted | causal-order/comparability no-go is another finite structural obstruction to an antichain-width bound, paired with our finite flag LP no-cut. |
| CITE-GEOM-COMB-02 | W1-COMB-03 | W1-GEOM-03 | W1-GEOM | extends | accepted | spherical-design / harmonic-moment defect and K-flat D are both design-defect invariants on the equality face. |
| CITE-GEOM-COMB-03 | W1-COMB-03 | W1-GEOM-02 | W1-GEOM | extends | accepted | Kneser/doubling rigidity is the additive-combinatorics cousin of the Fourier-support K-flat condition. |
| CITE-COMB-NUM-01 | W1-COMB-03 | W1-NUM-03 | W1-NUM | extends | accepted | D_pc count-vector arithmetic amplification and K-flat equality-support conditions are complementary arithmetic constraints on the same Fourier data. |
| CITE-COMB-REP-02 | W1-COMB-03 | W1-REP-01 | W1-REP | extends | accepted | D_7 wr S_2 orbit enumeration / Wedderburn multiplicities is the symmetry apparatus underlying the 1016-orbit defect census. |
| CITE-WILD-COMB-1 | W1-COMB-03 | W1-WILD-01 | W1-WILD | calibrates | accepted | holographic entropy-cone/MMI test on a C_7^3 28-code is another finite-code necessary-condition test alongside the K-flat design defect spectrum. |

No unresolved disagreement with any replied seat. Cross-seat counts: COMB-01 has 2 accepted distinct seats (IT, TCS); COMB-02 has 4 (GEOM, TCS, REP, WILD); COMB-03 has 5 (GEOM x2, NUM, REP, WILD).

---

## 8. ASSUMPTION LEDGER (global summary)

| id | assumption | status | evidence / kill |
|---|---|---|---|
| AL-01 | R0 identity delta=sum_{K_n\0}L p (terms outside K_n zero) | PROVED (archive) | PHASE0_SYNTHESIS:19; rigidity-bound:39; re-verified 1016 orbits 1e-15 |
| AL-02 | lambda_0=2.109916, lambda_1=1.692021, lambda_2=0.753020, lambda_{+-3}=0, L=lambda^{tensor n} | PROVED (elementary) | formula; script |
| AL-03 | alpha(C_7^n)<theta^n every finite n | PROVED (archive B11) | REASSESSMENT:17; CubicBounds.lean:11-13 |
| AL-04 | D7 wr S_d symmetrised Q-Psi LP equals the general type LP | PROVED (convex averaging over finite group) | STEP21 qpsi_cert §1; LP definition |
| AL-05 | qpsi_lib K/phi implementation correct | validated NUMERICALLY | d=12 T=7 control reproduces theta^12; qpsi_cert validation V1-V8 |
| AL-06 | HiGHS d=13 T=7 value/ratio reliable | NUMERICAL (status 0) | 5899655.625072874; no exact rational primal/dual yet (independent rerun requested) |
| AL-07 | d=13 T=8 infeasible | NUMERICAL (phase-I t*=-0.7155) | direct status 4; nullspace 65 s; exact Farkas certificate not built |
| AL-08 | triangle inequality a_d+a_e<=1+a_{d-e} valid | PROVED (3-line proof) | W1-COMB-02 statement |
| AL-09 | orbit-unsymmetric triangle LP optimum theta^2 | NUMERICAL | tri_lp_n2.py 11.006915699018155 |
| AL-10 | 33-code orbit file complete, 33 words each, independent | DATA + recheck | 1016 rows, bad=0; source TEN_SQUARE:47 |
| AL-11 | 1016-orbit D/summary and W=delta | NUMERICAL | design_defect_33_stats.py; no exact rational cert |
| AL-12 | theta-rate => D->0 | REFUTED (as inference from R0) | lambda_2<1; R1/R3; explicit p counterexample |
| AL-13 | KF conjecture: no theta-rate sequence with D->0 | CONJECTURE | no proof; kill by sequence |
| AL-14 | cross-seat replies accepted | agent-confirmed 2026-12-17 | CRO to enter in graph; list §7.2 |
| AL-15 | Q-Psi d<=12 grid values | NUMERICAL (archived) | STEP21:14,36; d<=12 all 54 cells theta^d; exact Farkas for two boundary cells |
| AL-16 | C5 does not get over-killed | PASS | Q-Psi C5 gate d<=11; exact equality C5^2; validity arguments |

---

## 9. CALIBRATION QUARTET SUMMARY

| card | C5 | G27 | vacuity/MH-1 | prior-art | extended |
|---|---|---|---|---|---|
| W1-COMB-01 | PASS (Q-Psi C5 gate archived; no strictness) | N/A (C7-specific q=7 LP) | PASS (OA rows have content; uniform not a code; not identity) | PASS (4 exact backlinks; queries logged; reviewer pending) | W32.3/G0 not triggered |
| W1-COMB-02 | PASS (valid inequalities; C5^2=5 feasible; no over-kill) | N/A (finite n=2) | PASS (non-tautological; LP not identity) | PASS (FC-2/FC-3/CA-3; queries; reviewer pending) | not triggered |
| W1-COMB-03 | PASS (C5^2 equality has D=0; our strict D>0 uses C7 strictness only) | N/A (C7 spectral identity) | PASS (D varies 0.05-0.077; D=0 would force M=theta^n) | PASS (5 exact backlinks; R1/R3 and nearest prior; reviewer pending) | W32.3 cited as calibration; G0 not triggered |

No claim here asserts Theta(C_7)<vartheta or Theta(C_7)=vartheta. Statuses are not upgraded: numerical statements are NUMERICAL; the theorem candidate is CONDITIONAL on archived PROVED inputs; the KF conjecture is CONJECTURE; FC-1/CJ-3 rate-to-defect inference is recorded REFUTED.

---

## 10. DUPLICATE-CHECK / ARCHIVE SEARCH LOG

Private index: /tmp/c7comb/ARCHIVE_INDEX.sqlite (5760 files, 92406 chunks; built with archive_index path patches; skip_sync used). Queries (top hits summarised):

- "Q-psi strength" -> STEP21/SYNTHESIS:14,36; qpsi_cert/README:9; WALL_AUTOPSY:40,108; STEP21:112.
- "Delsarte LP" -> socratic_step21/00_REVIEW/ATTACK_PLAN:23-24; ROUND2_CROSS; ...
- "theta-ceiling" -> STEP23_SYNTHESIS:9; optimization_architect; c7_discovery_lab IDEAS; ...
- "flag algebra" -> field-combinatorics:95-113 (FC-3); combinatorics_architect:28; KILL_LOG:51-54; ...
- "triangle inequality Delsarte" -> field-combinatorics:70-94 (FC-2) only relevant hit; rest unrelated.
- "K-flat" / "K-flatness defect" -> field-combinatorics:32-69 (FC-1), conjecturer:76-88 (CJ-3), KILL_LOG:45; no prior defect census.
- "Rao bound orthogonal array" -> STEP21 prior-art; no new C7 use.
- "33-code orbit" -> bias-mechanism:73-78 (B3 bias orbit); red-team-2:7-14,74-78 (FI-4); no defect spectrum.
- "33-code defect" -> FI-4 prover/MECHANISM_CARDS FI-4; no K-flat defect.
- "1016 orbits" -> bias-mechanism B3; not a full spectrum.
- "three-point SDP" -> SPHERICAL_HARMONICS_PLAN:36-45; WAVE1 brief (GEOM); ...
- "container method" -> seam hits only (stage20 wedge etc); no C7 mechanism.
- "0.0502 defect" -> unrelated hits; no prior calculation.

Object-key / aliases: Q-Psi = Q-ψ = symmetrised Delsarte type-LP with OA strength; K-flat = K_n-flat Fourier-support design = "asymptotically flat equality face". No hit uses the 1016-orbit defect spectrum or the d=13 boundary cell; nearest prior objects are FC-1/CJ-3/R1/R3 and STEP21. Independent duplicate reviewer still required (CRO); author verdicts are candidates only.

---

## 11. UNRESOLVED / NEXT STEPS

- Independently verify Q-Psi d=13 numbers and, if possible, exact rational dual/Farkas certificates (d<=12 used exact Q(alpha) Farkas). Until then T=8 infeasibility is NUMERICAL (t*=-0.7155).
- Independently re-run the 33-code defect scan and the n=2 triangle LP; obtain a second solver for the LP.
- KF conjecture remains open; no corridor move. The FC-1/CJ-3 contrapositive should be withdrawn as stated unless a new rate-to-defect lemma is proved.
- The 33-code defect spectrum may be extended to all 980 d=2 optima and other d=4..7 witnesses (defect values already match archived out-of-Z_n mass); no all-n prediction is made.

---

## 12. SHORT REPORT TO LEAD (<=200 words)

W1-COMB (task-7, task w1-comb, tree-bba8c42c2ad1a828). Read charter/amendment/crossref/brief, baseline A/C/G, seed ledger, WORKING_STATE, FC-1..4, CA-1..3, R0/R1-R4 sources. Cards: W1-COMB-01 Q-Psi design-strength LP boundary at d=13: T=7 optimum 5899655.625073 = theta^13; T=8 infeasible (phase-I t*=-0.7155). W1-COMB-02 orbit-unsymmetric 4-point/triangle flag LP at n=2 stays 11.006915699018 = theta^2 (honest negative). W1-COMB-03 weighted R0 defect theorem + correction: FC-1/CJ-3 rate-theta=>K-flat is not implied by R0 (R1/R3 already say so); all 1016 C7^3 33-code orbits have D in [.05022,.07744], median .06065, W=delta verified; exact MILP: no nonempty K-flat independent set at n=2. Theorem candidate TC-COMB-01 (conditional on archived R0+B11). Executed kill test KT-COMB-01. Compute path CP-COMB-01 (1016-orbit defect scan). Historical backlinks: 4/4/5; cross-seat accepted: COMB-01 2 seats (IT,TCS), COMB-02 4 (GEOM,TCS,REP,WILD), COMB-03 5 (GEOM,NUM,REP,WILD). Unresolved: independent verification; no corridor move. No commit.

---

*End of W1_COMB.md.*