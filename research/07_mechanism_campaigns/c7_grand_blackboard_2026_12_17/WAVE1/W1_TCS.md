# W1-TCS — Wave 1 seat memo: Theoretical Computer Science and Complexity

**Seat:** W1-TCS (shared task `task-16`; timeline task `w1-tcs`; tree `tree-bba8c42c2ad1a828`).  
**Date:** 2026-12-17. **Write scope:** this file only; no other file edited; no commit.  
**Corridor (unchanged):** `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`; audited d=700 lower checkpoint 3.2588407547461085.  
**Status vocabulary:** PROVED / NUMERICAL / CONJECTURE / CONDITIONAL / REFUTED only. All cross-seat reply states below are recorded from the cited seats' messages; independent duplication checks remain for CRO.

## 0. Reading receipt

Read before writing:

- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md:1-39`, `AMENDMENT_1.md:1-27`, `CROSSREF_PROTOCOL.md:1-235`, `WAVE1_SEAT_BRIEFS.md:1-197`.
- `HISTORICAL_BASELINE_V2.md`: §0–§2 (lines 1–108), category C (173–204), E (234–261), K (396–420), L (422–445), §4–§6 (448–495).
- `claim_ledger.seed.jsonl`: rows C7-HIST-005, -008, -018, -019, -020 and all claim titles; `CLAIM_LEDGER_SCHEMA.md`.
- `memory/WORKING_STATE.md`: opening state and targeted lines 553, 560; `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:1-90`.
- Primary files: `research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:1-45`, `PHASE5_SYNTHESIS.md:1-33`, `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:1-49`, `research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:1-36`, `research/07_mechanism_campaigns/c7_discovery_lab/checks/c1_exact_attempt_status.json`, `research/02_discovery_stages/stage18/round3/geometry_r3.md:62-80`, `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md`, `research/07_mechanism_campaigns/c7_discovery_lab/seats/conjecturer.md:102-116`, `research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md:76-83`, `OAI_EVIDENCE_CARDS.md` TCS-relevant cards 102/117/126/095/380.
- Archive searches were run only through a path-monkeypatched wrapper (`/tmp/tcs_archive_search_wrapper.py`): `archive_search.REPO_ROOT/DB_PATH` repointed to this workspace and `ensure_synced` disabled. The normal CLI was never invoked on this macOS host (lead's archive-index warning).
- Queries logged (top hits): `49-variable copositive G2` (PHASE5:6-17, PHASE4), `Pólya Handelman copositive G2 coefficient positivity boundary` (stage18/round3/geometry_r3:62-80), `Handelman representation copositivity exact zero simplex` (same), `Polya theorem copositive certificate` (external audit only), `interval branch and bound KKT certificate global optimality` (no direct C7 hit), `Krawczyk interval Newton copositive` (no direct C7 hit), `Chvatal Gomory closure cut rank stable set` (field-tcs-optimization:41-58; conjecturer:102-116), `cutting planes hierarchy C7 Lasserre non-conic` (same), `Chvatal Gomory first closure fractional stable set odd cycle C7 squared` (same), `odd cycle closure C7^2 49/3` (no direct hit).

## 1. One-screen output

| Claim | Status | Role | Frontier | Categories | One-line statement |
|---|---|---|---|---|---|
| **W1-TCS-01** | **PROVED** (no-go theorem) | mechanism 1 + theorem candidate | F5 (primary), F2 | K, E, F | At the exact s=3/5 G2 threshold, no Pólya/Handelman nonnegative-coefficient copositivity certificate exists: rational zero p* has negative coefficient of (sum x)^r f for arbitrarily large r, hence for no r does all-nonnegativity hold. |
| **W1-TCS-02** | **CONJECTURE** (mechanism; local leaf PROVED) | mechanism 2 | F2 | K, E, D | Certificate-carrying rational interval KKT branch-and-bound can close G2; the exact rational local KKT + strict second-order certificate at s=3/5 is already verified (slack 51358/7672555, min tangent LDL pivot 1651237276/5361238125). |
| **W1-TCS-03** | **PROVED** (exact LP value; CG identification CONDITIONAL on an external theorem) | mechanism 3 | F5 (primary), F2 | K, E, L | Odd-cycle closure of the edge relaxation has value 49/3 = 16.333333 on C7^2 (25/3 on C5^2), strictly above theta^2 = 11.006916; summing the 196 triangles gives the dual proof. Per external Gerards-Schrijver this is the first Chvátal closure, so rank-1 CG is no engine. |

Each card below carries ≥3 exact historical backlinks and ≥2 accepted cross-seat links (all reply states `accepted`; cite IDs fixed by message exchange).

---

## 2. Evidence Card W1-TCS-01 — Pólya/Handelman boundary no-go at exact G2

- **card_id:** EV-W1-TCS-01; **claim_id:** W1-TCS-01; **seat:** W1-TCS; **wave:** W1; **date:** 2026-12-17.
- **category:** [K, E, F]; **frontier:** F5 (primary), F2 (adjacent).
- **type:** no-go / structural (proof-system obstruction).
- **sign:** no corridor bound; kills the Pólya/Handelman nonnegative-coefficient proof family at the exact G2 threshold. A negative coefficient is a dual obstruction (a Farkas-type witness).
- **status:** **PROVED**.
- **assumption_broken:** exact-boundary Pólya/Handelman coefficient certificate at the recorded rational zero (not the SOS hierarchy).
- **decision:** draft.

### 2.1 Statement (exact quantifiers)

Let s=3/5, W_s=I_7+(3/5)A(C_7), and let C = W_s^{⊗2} - m J_{49} with m = 143104/1534511. Let p* be the rational vector on the S20 support defined by p*_{S20}=W_SS^{-1}1 / (1^T W_SS^{-1}1), zero outside S20. Then:

1. p* is a nonnegative probability vector with p*_i>0 on all i in S20; p*^T C p* = 0 exactly; and C_ii = 1391407/1534511 > 0 for every i.
2. Define f(x)=x^T C x. For **no** integer r>=0 does (sum_{i=1}^{49} x_i)^r f(x) have all coefficients nonnegative.
3. Explicit degree-r=8 witness: for alpha equal to 1 on {0,5,9,18,20,22,27,31,35,40} and 0 elsewhere (sum alpha=10), the coefficient of x^alpha in (sum_i x_i)^8 f(x) is
   `8! * (-55189734/7672555) = -445050014976/1534511 < 0`.
4. General reason for (2): if some r had all coefficients nonnegative, multiplying by (sum x) would make every R>=r all-nonnegative. But for every k that is a multiple of the common denominator of p*, alpha=k p* is an integer vector with sum k and the coefficient is negative with sign q(alpha)=alpha^T C alpha - sum_i C_ii alpha_i = -k sum_i C_ii p*_i < 0 (using p*^T C p*=0). Thus arbitrarily large R fail, so no r works.

The theorem is independent of whether G2 is true: it holds for the recorded candidate form C at its exact zero. If G2 is false, a lower m exists and this statement remains true about the recorded threshold.

### 2.2 Why new after nearest prior (assumption broken)

Nearest prior is the **Handelman/SA-3 degree collapse** of `research/02_discovery_stages/stage18/round3/geometry_r3.md:74-75` (different object: degree-3 nonnegative moment LP for tau_3/T_{beta_7}), the **K2 SOS gap** `research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:14-16` (degree-8 SOS, not coefficient positivity), and the conditional C1 certificate `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38` (takes G2 as premise). No archive hit gives a Pólya/Handelman copositivity certificate or obstruction for the 49-variable n=2 form. **Assumption broken:** "a nonnegative-coefficient non-SOS certificate can be exact at a copositivity boundary optimum of this form"; the boundary zero p* forces every degree to have a negative coefficient. Taxonomy-assumption references: WALL_AUTOPSY H1/W1 (fixed-level Lasserre not closed; non-SOS proof systems open) and the absence of a completeness theorem (W5/C).

### 2.3 Mechanism (reproducible)

Build C = W_s^{⊗2} - m J over Q at s=3/5. Solve W_SS u=1 for the 20-state S20 support (S20 = [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]), set D=sum u, m=1/D, p*=u/D on S20. For a quadratic form f(x)=x^T C x and alpha in Z_+^{49} with |alpha|=r+2:

  `[x^alpha] (sum x)^r f = (r! / prod alpha_i!) * (alpha^T C alpha - sum_i C_ii alpha_i).`

So the sign of the coefficient is the sign of q(alpha)=alpha^T C alpha - sum_i C_ii alpha_i. With rational p*, taking k a multiple of the common denominator makes alpha=k p* an integer vector with q=-k sum_i C_ii p*_i<0. Separately, the displayed degree-8 witness is the largest-remainder rounding of 10 p*, giving q=-55189734/7672555 for alpha as in §2.1(3) (the same exact Fraction check; rounding is not needed for the general proof). Pólya's theorem (strict copositive forms have some r with all coefficients nonnegative) is therefore blocked only at the boundary zero, not at a strict gap (see F6 remark in §9).

### 2.4 Formal correspondence (OBJECT | POSITIVITY SIGN | COMPLEXITY | ARGUMENT SHAPE)

- **OBJECT:** homogeneous quadratic copositivity form f=x^T C x on R_+^{49}; rational KKT zero p* of the 49-variable n=2 problem.
- **POSITIVITY SIGN:** coefficient cone of (sum x)^r f; sign = sign q(alpha); a negative coefficient is an exact dual exclusion for the degree-r nonnegative-coefficient proof system.
- **COMPLEXITY:** Handelman/Pólya proof degree r; the bound says the exact threshold has no finite proof degree; for a strict margin delta the rounding argument suggests degree Omega(1/delta) (conjectural constant; not needed here).
- **ARGUMENT SHAPE:** rational zero -> integer multiples -> coefficient expansion -> negative leading term -> monotone propagation kills all degrees.
- **INVARIANT:** q(alpha)=alpha^T C alpha - sum_i C_ii alpha_i and the coefficient sign formula. **SIGN:** negative for alpha=k p*; no all-n upper bound is claimed.

### 2.5 Falsifiable consequence / kill condition / minimal test / compute path

- **Falsifiable consequence:** every proposed Pólya/Handelman certificate for C at m=m_cand must fail; the degree-8 coefficient at alpha above must be -445050014976/1534511. A valid all-nonnegative (sum x)^r f for some r would refute the theorem.
- **Falsifier (kill):** (i) exact arithmetic returns q(alpha)>=0 or p*^T C p* != 0 or some C_ii<=0; (ii) a correct r with all coefficients >=0. Cheapest measurable test: recompute the degree-8 witness coefficient and sign.
- **minimal_test:** run the pure-Python exact block in §7; expected `m = 143104/1534511`, `q alpha = -55189734/7672555`, `coefficient ... = -445050014976/1534511`. Kill if any sign is nonnegative or p* residual nonzero. Cost: <1 s CPU, exact Fraction arithmetic.
- **compute_path:** §7 block lines; no solver, no floating-point decision; artifact is this memo's printed exact values.
- **prior_art:** 
  1. C7-HIST-018 (CONDITIONAL) — `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38`: conditional-on-G2 C1 certificate; our theorem addresses the unproved G2 premise with a new obstruction.
  2. C7-HIST-019 (CONJECTURE) — `research/06_socratic_steps/socratic_step22_grand_blackboard/HYPOTHESIS_LEDGER.md:102`: all-n C1/LC budget is the all-n chain fed by G2.
  3. C7-HIST-020 (REFUTED) — `research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:16`: post-P1 "49-variable n=2 molecule is no longer the whole story"; explains why G2 alone is a side gate.
  4. Source SRC-K-01 (NUMERICAL) — `research/02_discovery_stages/stage18/round3/geometry_r3.md:75`: Handelman-3 collapse (nearest prior, different object).
  5. Source SRC-K-02 (NUMERICAL) — `research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:14`: K2 dual .093122280 vs candidate .093257070 gap 1.35e-4.
- **cross_links:** see §6; accepted two-way links to W1-CONIC-01, W1-NUM-03, W1-COMB-01, W1-CONIC-03, W1-LOGIC-01, W1-GAME-01 (CITE-TCS-GAME-02).
- **calibration:** 
  - **C5:** PASS — no all-n inequality is claimed, so C5 cannot be over-killed. The boundary lemma is purely about the recorded C7 G2 form; C5 control C7-HIST-008 (Theta(C5)=sqrt5, keyed-flat C5^4=25) is untouched. On a 2-state toy A=[[1,-1],[-1,1]] with boundary zero (1/2,1/2), the same rounding lemma gives negative coefficients; this verifies the lemma's mechanism without any graph claim.
  - **G27:** N/A (C7-specific finite n=2 copositivity form; no general all-n bound claimed). If the theorem is treated as a general proof-system obstruction, it does not return a value on G27.
  - **vac:** PASS — non-tautological: a strictly copositive shifted form passes Pólya eventually while the exact boundary zero fails; uniform^{⊗k} is irrelevant to the conclusion and no identity/theta restatement occurs.
  - **prior:** PASS — queries logged in §0, exact backlinks verified, nearest prior is a different Handelman object; independent duplicate verdict pending CRO.
- **dependencies:** none (the proof is self-contained rational arithmetic; comparison claims only cite C7-HIST-018/019/020 as context).
- **grader:** Red Team Lead / independent referee (W1-LOGIC or W1-CONIC); not W1-TCS.
- **evidence:** exact values run by W1-TCS on 2026-12-17; independent verification pending.
- **novelty:** candidate; author dup_check below.

### 2.6 Assumption ledger (W1-TCS-01)

| ID | Assumption | Status / check |
|---|---|---|
| A1 | S20 support list [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45] is the recorded candidate branch | archived in c1_exact_attempt_status.json (NUMERICAL candidate; used only as data) |
| A2 | u=W_SS^{-1}1 is exact rational and p*=u/sum u is a probability vector with all positive entries | PROVED by exact Fraction solve; min p=0.0022767839... |
| A3 | m=1/D=143104/1534511, p*^T C p*=0 exactly, max on-support gradient residual=0 | PROVED exact |
| A4 | C_ii=1391407/1534511>0 for all i | PROVED exact |
| A5 | Coefficient formula for [x^alpha](sum x)^r f | PROVED algebraically (multinomial) |
| A6 | If one r is all-nonnegative then all R>=r are (multiply by sum x) | PROVED |
| A7 | No use of G2 truth; statement is conditional on the recorded exact candidate achieving zero | explicitly stated |

### 2.7 dup_check (W1-TCS-01)

- **queries:** `Pólya Handelman copositive G2 coefficient positivity boundary`; `Handelman representation copositivity exact zero simplex`; `Polya theorem copositive certificate`; `polya handelman nonnegative coefficient copositivity`.
- **hits:** `research/02_discovery_stages/stage18/round3/geometry_r3.md:74-75` (degree-3 Handelman LP, different object); `research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-global-cert/README.md:76-98` (K2 SOS, not coefficient cone); `research/06_socratic_steps/socratic_step19_blackboard/blackboard/round7_galois.md:372-394` (search log only, not a result).
- **object_key:** `COPOSITIVE_FORM | nonnegative-coefficient cone boundary sign | proof degree r at fixed rational zero | rounding-multiples coefficient obstruction`.
- **aliases checked:** Polya theorem, Handelman representation, nonnegative-coefficient cubature, copositive certificate, Handelman LP, degree-3 Handelman collapse.
- **nearest_prior:** stage18 geometry_r3:74-75 Handelman-3 collapse (numerical LP on tau_3, not exact G2; no boundary-zero constant cone obstruction); PHASE4_SYNTHESIS:14 K2 gap (SOS).
- **reviewer:** CRO independent seat (pending); **verdict:** NOVEL (author candidate; independent confirmation pending).

---

## 3. Evidence Card W1-TCS-02 — Rational KKT interval branch-and-bound for G2

- **card_id:** EV-W1-TCS-02; **claim_id:** W1-TCS-02; **seat:** W1-TCS; **wave:** W1; **date:** 2026-12-17.
- **category:** [K, E, D]; **frontier:** F2 (primary).
- **type:** structural / certificate proposal (decision procedure; local certificate PROVED).
- **sign:** would close the G2 n=2 global-optimality gate; no all-n corridor bound by itself (becomes a corridor route only through F6 all-n C1/LC + SP).
- **status:** **CONJECTURE** for the global decision-tree mechanism; the finite local KKT/SOSC certificate at s=3/5 is **PROVED**.
- **assumption_broken:** the assumption that only the conic K2/Lasserre degree ladder can close G2; non-conic rational interval KKT branch-and-bound.
- **decision:** draft.

### 3.1 Statement

Let s in [u1, 3/5], u1=1/(2cos(pi/7)) ~= 0.554958132, W_s=I_7+sA(C_7), m_cand(s) be the recorded rational two-phase KKT branch (support S21 on [u1,s*], S20 on [s*,3/5], s*~=0.563546176), and C_s=W_s^{⊗2}-m_cand(s)J. **Claim (CONJECTURE):** there exists a finite rational box partition of the semialgebraic KKT cell {(s,p): s in [u1,3/5], p in Delta_49, (W_s^{⊗2} p)_i >= m, equality on active support, sum p=1} together with per-box rational certificate rules (interval lower bound f_s(p)>=m_cand(s), or KKT gradient-sign exclusion, or interval-Newton contraction to a unique point) that proves f_s(p)>=m_cand(s) for all p in Delta_49 and all s in [u1,3/5]. This is exactly G2 in the form of a proof-carrying branch-and-bound tree.

**Proved finite leaf (exact rational, s=3/5):** the S20 vector p* with m=143104/1534511 satisfies:
- p*_i>0 on S20 (min 0.002276783939639403);
- (W^{⊗2}p*)_i=m exactly for i in S20; off-support min slack = 51358/7672555 = 0.0066937284907048564>0;
- on the tangent space {sum v=0} of the S20 face, the Hessian quadratic form v^T W_SS v has exact LDL pivots all >0 with min pivot = 1651237276/5361238125 = 0.3079955110182688.
Hence p* is a strict KKT local minimizer with strict complementarity and positive second variation at s=3/5, and by continuity a rational neighbourhood of that point is locally certified. This is the visible leaf of the proposed tree.

### 3.2 Why new after nearest prior (assumption broken)

Nearest prior: `research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:34-36` (candidate not product; natural Schur complement not PSD; "G2 still needs the full copositive certificate"); `research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:6-19` (K2 degree-8 SOS fails at gap 1.35e-4; "next gate K3 or non-SOS"); `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38` (C1 conditional on G2). No archive hit for a rational interval/KKT branch-and-bound tree; no archive record of the exact rational local LDL/slack lemma. **Assumption broken:** the implicit assumption that the only exact G2 route is the conic Lasserre/SOS degree ladder (WALL_AUTOPSY H1/W1; no completeness theorem). This is a non-conic proof system whose verifier is elementary rational interval arithmetic.

### 3.3 Mechanism; formal correspondence

**Mechanism.** (i) On a box B in (s,p), interval-evaluate f_s(p)-m_cand(s) using exact rational interval endpoints; if the lower bound is >=0 the box is excluded from the search. (ii) Otherwise use KKT: for each support pattern, check stationarity (Wp)_i=m on support and slacks >=0 off support, with interval signs; monotonicity/monotone-range rules exclude boxes where a slack is negative or the Hessian on the tangent space has a negative pivot (second-order necessary condition). (iii) For boxes near a strict KKT point, apply Krawczyk/interval Newton to the reduced stationarity system; if the contraction proves a unique KKT point and the Hessian remains positive definite on the box, the box is certified as a local minimizer (the S20 leaf above is the exact seed). (iv) Recursively split all boxes not yet decided until the finite tree is closed.

- **OBJECT:** semialgebraic KKT cell of the 49-variable quadratic program over the 1-parameter s-window; support face S20 / S21.
- **POSITIVITY SIGN:** rational interval lower bound L(B) vs m_cand(s); exact sign of LDL pivots and off-support slacks; sign = lower bound - candidate.
- **COMPLEXITY:** certificate size = number of boxes times rational interval/LDL verification; a finite tree is polynomial-time verifiable in its own size; no claim of polynomial box count.
- **ARGUMENT SHAPE:** branch-and-bound + interval Newton exclusion + strict complementarity; dual of an interval enclosure tree.
- **INVARIANT:** interval enclosure of the KKT residual and Hessian inertia; no floating-point decision. **SIGN:** nonnegative on every leaf; any negative leaf gives a feasible p below candidate.

### 3.4 Falsifiers, minimal test, compute path

- **Falsifiable consequence:** at s=3/5 the exact leaf values above must reproduce to zero rational residual; any interval certificate for the neighbourhood must return positive minimum pivots/slacks. A valid finite tree must cover all s.
- **Falsifier (kill):** (i) any p in Delta_49, s in [u1,3/5] with p^T W_s^{⊗2}p < m_cand(s) (kills the candidate branch, and voids the C1 n=2 certificate); (ii) a box on which the proposed exclusion rules certify nothing in a covering tree without a new rule; (iii) exact recomputation gives a nonpositive slack/pivot or invalid interval condition.
- **minimal_test:** run §7 block; expected exact outputs `max on-support residual = 0`, `min off-support slack = 51358/7672555`, `min LDL tangent pivot = 1651237276/5361238125`. Kill threshold: any residual nonzero or slack/pivot <=0. Cost <1 s CPU exact arithmetic. A full global tree is not yet built; the only executable part is the local leaf check.
- **compute_path:** §7 block (pure Python Fraction). Full tree would be CPU-only interval arithmetic; no solver needed; cost unknown (proof-obligation, not a claimed runtime).
- **prior_art:** C7-HIST-018 (CONDITIONAL) locator C1_N2_CERTIFICATE.md:38; C7-HIST-019 (CONJECTURE) locator HYPOTHESIS_LEDGER.md:102; C7-HIST-020 (REFUTED) locator PHASE5_SYNTHESIS.md:16; source SRC-K-02 (NUMERICAL) locator PHASE4_SYNTHESIS.md:14 (K2 gap); source SRC-K-03 (NUMERICAL) locator G2_BRANCH_VALIDITY_2026-12-17.md:36 ("G2 still needs the full copositive certificate").
- **cross_links:** W1-CONIC-01 (CITE-TCS-CONIC-02), W1-SPEC-01 (CITE-TCS-SPEC-01), W1-LOGIC-02 (CITE-TCS-LOGIC-03), W1-GAME-01 (CITE-TCS-GAME-01), all accepted; see §6.
- **calibration:** 
  - **C5:** PASS — no all-n upper bound; KKT interval local certificate is a proof-system test and cannot change alpha(C5^2)=5 or Theta(C5)=sqrt5; no over-kill.
  - **G27:** N/A (C7-specific n=2 G2 gate; not a general all-n mechanism).
  - **vac:** PASS — the local leaf has a concrete positive slack and pivot; a random/flat vector fails the KKT equations; not an identity.
  - **prior:** PASS — queries logged; nearest K2/G2 branch reports are prior art, distinct proof system.
- **dependencies:** G2 (this card is the proposed proof of it); F6 chain (C7-HIST-019 etc.) for corridor implication, unproved separately.
- **grader:** Verification Lead / independent rational arithmetic re-run; not W1-TCS.
- **evidence:** local values verified W1-TCS 2026-12-17; global tree not constructed.
- **novelty:** candidate.

### 3.5 Assumption ledger (W1-TCS-02)

| ID | Assumption | Status |
|---|---|---|
| L1 | S20 rational vector p*, m=143104/1534511 has exact KKT+strict SOSC at s=3/5 | PROVED exact (see §7) |
| L2 | Existence of a finite rational box partition closing the global KKT cell | OPEN (this card's conjecture) |
| L3 | Interval predicates are downward/upward sound (coefficient bounds, interval Newton existence) | standard proof obligation; not yet run for a full box |
| L4 | Boundary faces (support drop, s endpoints u1, 3/5, s*) are covered by face recursion | OPEN proof obligation |
| L5 | Corridor implication needs all-n LC/C1 and SP (F6), which are separate unproved conjectures | OPEN; not supplied here |

### 3.6 dup_check (W1-TCS-02)

- **queries:** `rational interval branch and bound global optimality KKT simplex`, `interval Newton Krawczyk certificate n=2 G2`, `49-variable copositive G2`.
- **hits:** PHASE4:6-19 (K2), G2_BRANCH_VALIDITY:32-36 (Schur probe), no interval-Newton hit.
- **object_key:** `KKT_SEMIALGEBRAIC_CELL | interval enclosure sign | finite certificate tree size | branch-and-bound interval Newton`.
- **aliases:** interval Newton, Krawczyk operator, proof-carrying branch-and-bound, global optimum certificate, KKT exclusion.
- **nearest_prior:** G2_BRANCH_VALIDITY:34-36; PHASE4_SYNTHESIS:14; C1_N2_CERTIFICATE:38.
- **reviewer:** CRO independent seat (pending); **verdict:** NOVEL (author candidate; independent confirmation pending).

---

## 4. Evidence Card W1-TCS-03 — First Chvátal/odd-cycle closure is above theta^2

- **card_id:** EV-W1-TCS-03; **claim_id:** W1-TCS-03; **seat:** W1-TCS; **wave:** W1; **date:** 2026-12-17.
- **category:** [K, E, L]; **frontier:** F5 (primary), F2 (adjacent).
- **type:** no-go exact LP value / calibration.
- **sign:** kills rank-1 CG / odd-cycle closure as a sub-theta all-n engine; 49/3 > theta^2 = 11.006916 and 25/3 > Theta(C5)^2=5.
- **status:** **PROVED** for the exact odd-cycle closure value; the identification with first Chvátal closure is **CONDITIONAL** on the external Gerards-Schrijver theorem (untrusted secondary source; not counted among archive backlinks).
- **assumption_broken:** the assumption that a non-conic LP/cutting-plane hierarchy might beat theta^2 at its first round; rank 1 is still at 49/3.
- **decision:** draft.

### 4.1 Statement

For G=C7⊠C7 let F(G)={x>=0: x_u+x_v<=1 for all uv in E(G)}. Let O(G)=F(G) ∩ {sum_{v in C} x_v <= (|C|-1)/2 for every odd cycle C of G}. Then

  max{1^T x: x in O(G)} = 49/3 = 16.333333... on C7⊠C7, and = 25/3 = 8.333333... on C5⊠C5.

Exact proof: x=1/3 on all vertices is in O(G) for both graphs (for an odd cycle of length k, k/3 <= (k-1)/2 for k>=3). W1-LOGIC independently re-derived the vertex-transitive odd-girth form of this argument: if G is vertex-transitive with N vertices and odd girth g, the odd-cycle closure value is N(g-1)/(2g) (uniform x=(g-1)/(2g) is feasible for every odd cycle length k>=g, and averaging the g-cycle inequalities over Aut(G) gives the matching dual); g=3 on C7^2 and C5^2 gives 49/3 and 25/3. C7⊠C7 has 196 triangles and each vertex lies in 12 triangles; summing the 196 triangle inequalities (each is an odd-cycle inequality) gives 12 sum_v x_v <= 196, hence sum x <= 49/3. C5⊠C5 has 100 triangles, 12 per vertex, giving 25/3. Therefore both values equal the primal upper bound 1/3 times |V|. Exact integer counts verified in §7.

**External conditional identification:** Gerards-Schrijver (secondary source retrieved by web search; untrusted, not archive-verified) states the odd-cycle inequalities describe the Gomory-Chvátal closure of the fractional stable set polytope. Under that external theorem, cg1(C7^2)=49/3 and cg1(C5^2)=25/3. I do **not** count this external theorem as evidence for the archive claim; the PROVED statement is the odd-cycle closure value.

### 4.2 Why new after nearest prior (assumption broken)

Nearest prior: `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md:45` and `research/07_mechanism_campaigns/c7_discovery_lab/seats/conjecturer.md:111-112` propose the uncomputed CG rank-1 test ("Compute cg1(C7^2) exactly ... compare with theta^2=11.006916") and state the missing strong-product composition law. No archive file contains the value. Our area now owns it. **Assumption broken:** "a non-conic cutting-plane hierarchy may beat the Lovász bound at its first round"; the exact value is 49/3 > theta^2, so rank 1 is far above the target. This also extends the no-completeness-theorem gap (W5/C; WALL_AUTOPSY H1/WH1).

### 4.3 Mechanism; formal correspondence

**Mechanism.** Chvátal-Gomory rank-1 closure of the edge relaxation: valid inequalities from integer rounding a^T x <= floor(max_{y in F(G)} a^T y) for a in Z^V. The odd-cycle inequalities are the simple rank-1 cuts; separation of violated odd cycles was implemented by parity-expanded Dijkstra and a cutting-plane LP loop, converging to x=1/3 and 49/3 on C7^2 (5 iterations, 160 cuts, scipy HiGHS exploratory only) and 25/3 on C5^2. The exact triangle-cover dual in §4.1 proves the value without the LP solver.

- **OBJECT:** fractional stable set polytope F(G), odd-cycle relaxation O(G), CG closure.
- **POSITIVITY SIGN:** valid inequality violation / objective value; dual certificate is a nonnegative combination of triangle inequalities with positive vertex weights.
- **COMPLEXITY:** Chvátal rank hierarchy (proof-system depth). Rank 1 value is 49/3; higher rank is open; no all-n composition law known.
- **ARGUMENT SHAPE:** integer rounding + triangle counting + primal uniform x=1/3; primal-dual exact.
- **INVARIANT:** sum of triangle inequalities gives 12*objective <= number of triangles = 196; uniform 1/3 attains it. **SIGN:** +16.333 - 11.0069 >0 at n=2; C5: +8.333-5>0.

### 4.4 Falsifiable consequences / kill / minimal test / compute path

- **Falsifiable consequence:** any solver/dual claiming a first CG cut below 49/3 on C7^2 must produce a cut separating x=1/3; x=1/3 satisfies all odd-cycle inequalities by the triangle proof. If Gerards-Schrijver is correct, every CG1 cut leaves x=1/3 feasible.
- **Falsifier (kill):** (i) recompute triangle counts and find not 196/100 or nonuniform per-vertex 12; (ii) exhibit an odd cycle violated by 1/3 (for odd k: k/3 <= (k-1)/2; equality k=3); (iii) a valid rank-1 CG cut with value <49/3 on C7^2 would refute the conditional CG identification (and be a new fact); (iv) a proof that the external theorem is false.
- **minimal_test:** run §7 triangle-count block; expected `k 5 triangles 100 ... value 25/3`, `k 7 triangles 196 ... value 49/3`, degrees set [12]. Kill if counts differ or uniform feasible check fails. Cost <1 s CPU.
- **compute_path:** §7 block (pure Python counting); optional scipy LP path recorded but not needed.
- **prior_art:** C7-HIST-005 (PROVED) locator docs/HANDOFF_CLAUDE_STEP19.md:16 (theta upper bound comparison); C7-HIST-008 (PROVED) locator scripts/calibration_suite.py:8 (C5 exact control); C7-HIST-019 (CONJECTURE) locator HYPOTHESIS_LEDGER.md:102 (alternative all-n LC target); source SRC-K-03 (Idea) locator field-tcs-optimization.md:45; source SRC-K-04 (Idea) locator conjecturer.md:111.
- **cross_links:** W1-CONIC-03 (CITE-TCS-CONIC-03), W1-IT-02 (CITE-IT-TCS-01), W1-COMB-02 (CITE-TCS-COMB-01), W1-LOGIC-01 (CITE-TCS-LOGIC-02), all accepted; see §6.
- **calibration:** 
  - **C5:** PASS — exact value 25/3 = 8.3333 >= 5 = alpha(C5^2) = theta(C5)^2; no over-kill; our computation reproduces the known gate; it actually confirms rank-1 CG is too weak on C5 too.
  - **G27:** N/A (C7-specific strong-product LP; no all-n bound claimed).
  - **vac:** PASS — not an identity: x=1/3 feasible and the triangle dual gives exact bound; random/ghost cannot satisfy all triangle inequalities? Actually a random flat vector would violate odd-cycle constraints; conclusion is a concrete finite value, not theta.
  - **prior:** PASS — queries logged; FTC-2/CJ-5 are proposals without numbers; no archive value exists.
- **dependencies:** C7-HIST-005 and C7-HIST-008 only for comparison values (PROVED); external Gerards-Schrijver for the CG interpretation (CONDITIONAL note).
- **grader:** independent LP/duality verifier (W1-GAME or W1-SPEC), not W1-TCS.
- **evidence:** exact counts by W1-TCS; exploratory HiGHS LP (scipy 1.18.1) 5 iterations, 160 cuts, value 16.333333; exact triangle dual is solver-independent.
- **novelty:** candidate.

### 4.5 Assumption ledger (W1-TCS-03)

| ID | Assumption | Status |
|---|---|---|
| B1 | C7⊠C7 has 196 triangles, each vertex in 12; C5⊠C5 has 100, 12 | PROVED by independent enumeration (§7) |
| B2 | x=1/3 satisfies every odd-cycle inequality | PROVED: k/3 <= (k-1)/2 for odd k>=3 |
| B3 | odd-cycle closure = 49/3 (and 25/3) | PROVED by primal+triangle dual |
| B4 | odd-cycle closure equals first Chvátal closure | CONDITIONAL on external Gerards-Schrijver theorem (not archive-verified) |
| B5 | no strong-product composition law for CG_r | open missing lemma; therefore no all-n conclusion |

### 4.6 dup_check (W1-TCS-03)

- **queries:** `Chvatal Gomory closure cut rank stable set`, `Chvatal Gomory first closure fractional stable set odd cycle C7 squared`, `cutting planes hierarchy C7 Lasserre non-conic`, `odd cycle closure C7^2 49/3`.
- **hits:** field-tcs-optimization:41-58 (FTC-2 Idea, uncomputed), conjecturer:102-116 (CJ-5 Idea, uncomputed), phase0/math-historian:108-115 (query list only).
- **object_key:** `FRACTIONAL_STABLE_SET_POLYTOPE | LP/odd-cycle dual sign | Chvátal rank 1 | triangle-cover primal-dual`.
- **aliases:** cutting planes, Gomory cuts, integer rounding closure, odd-cycle relaxation, fractional stable set polytope, cg1.
- **nearest_prior:** field-tcs-optimization.md:45 (proposed test, no value); conjecturer.md:111-112 (same).
- **reviewer:** W1-LOGIC (independent, non-author) — verdict **EXTENDS** (not duplicate); independently re-derived the vertex-transitive odd-girth formula N(g-1)/(2g) by Aut-averaging, giving 49/3 for C7^2 and 25/3 for C5^2. CRO/RT-PA confirmation pending.

---

## 5. Theorem candidate (primary) — TCS-T1 (in W1-TCS-01)

**Statement.** Let A in R^{n×n} be symmetric and p in Delta_n be rational with p_i>0 on S=supp(p), p^T A p=0, and A_ii>0 for i in S. Then for every r>=0 the polynomial (sum_i x_i)^r (x^T A x) has at least one strictly negative coefficient. In particular no finite-degree Pólya/Handelman nonnegative-coefficient certificate exists at this boundary zero. For our instance, A=C=W_{3/5}^{⊗2}-(143104/1534511)J_{49}, p=p*_{S20}, and the degree-8 witness is as in §2.1.

**Hypotheses / quantifiers:** n finite (49 here); rational p (holds: S20 branch at s=3/5); A_ii>0 (verified 1391407/1534511); exact zero p^T A p=0 (verified). For all r>=0. **No G2 assumption.**

**Proof obligation DAG:**
- O1 [done exact] S20 rational p*, m=143104/1534511; p*>=0; p*^T C p*=0; C_ii=1391407/1534511.
- O2 [elementary] coefficient formula [x^alpha](sum x)^r(x^T C x) = (r!/prod alpha_i!)(alpha^T C alpha - sum_i C_ii alpha_i).
- O3 [done] choose integer k multiple of common denominator of p*, alpha=k p*; sum alpha=k, r=k-2, q=-k sum_i C_ii p_i<0.
- O4 [elementary] if some r all-nonnegative, multiplying by sum x gives all R>=r all-nonnegative; but O3 gives negative coefficients at arbitrarily large R. Contradiction.
- O5 [done] explicit r=8 witness alpha and coefficient -445050014976/1534511.

**Missing lemma:** none for TCS-T1. A sharper quantitative statement (degree lower bound ~ (sum C_ii p_i)/delta at strict margin delta) is left as a secondary conjecture; its O(1) rounding control is not proved here.

**Dependencies:** none (self-contained). **Grader:** independent exact-arithmetic referee.
**Alternative candidate if a separate ID is wanted:** W1-TCS-02 local KKT lemma (PROVED at s=3/5) has DAG: O1 rational solve -> O2 exact gradient/strict slack -> O3 exact tangent LDL pivots -> O4 local continuity. Missing: rational interval radius and global tree.

---

## 6. Cross-seat links (all two-way; reply state accepted by exchanged messages)

| Our claim | Target seat/card | Outbound cite_id | Inbound cite_id (their outgoing) | Label | Reply |
|---|---|---|---|---|---|
| W1-TCS-01 | W1-CONIC-01 (F2/G2 KKT support-slack Schur envelope) | CITE-TCS-CONIC-01 | CITE-TCS-CONIC-01 | extends | accepted |
| W1-TCS-01 | W1-NUM-03 (cyclotomic count-vector integer hull / L_pc) | CITE-TCS-NUM-01 | CITE-TCS-NUM-01 | extends | accepted |
| W1-TCS-01 | W1-COMB-01 (Q-Psi design-strength LP boundary) | CITE-TCS-COMB-02 | CITE-TCS-COMB-02 | extends | accepted |
| W1-TCS-01 | W1-CONIC-03 (F5 non-conic/proof-complexity) | CITE-TCS-CONIC-04 | CITE-TCS-CONIC-04 | extends | accepted |
| W1-TCS-01 | W1-LOGIC-01 (Boolean Nullstellensatz degree barrier) | CITE-TCS-LOGIC-01 | CITE-LOGIC-TCS-01 | extends | accepted |
| W1-TCS-01 | W1-GAME-01 (symmetric potential-game duality for G2) | CITE-TCS-GAME-02 | CITE-TCS-GAME-02 | extends | accepted |
| W1-TCS-02 | W1-CONIC-01 (F2/G2 KKT support-slack Schur envelope) | CITE-TCS-CONIC-02 | CITE-TCS-CONIC-02 | extends | accepted |
| W1-TCS-02 | W1-SPEC-01 (F2 inertia-constrained Schur/negative certificate for G2) | CITE-TCS-SPEC-01 | CITE-TCS-SPEC-01 | extends | accepted |
| W1-TCS-02 | W1-LOGIC-02 (conditional proof-architecture card: G2 premise) | CITE-TCS-LOGIC-03 | CITE-LOGIC-TCS-03 | extends | accepted |
| W1-TCS-02 | W1-GAME-01 (symmetric potential-game duality for G2) | CITE-TCS-GAME-01 | CITE-TCS-GAME-01 | extends | accepted |
| W1-TCS-03 | W1-CONIC-03 (F5 non-conic/proof-complexity) | CITE-TCS-CONIC-03 | CITE-TCS-CONIC-03 | extends | accepted |
| W1-TCS-03 | W1-IT-02 (nonlinear SDPI/entropy-power) | CITE-IT-TCS-01 | CITE-IT-TCS-01 | extends | accepted |
| W1-TCS-03 | W1-COMB-02 (orbit-unsymmetric 4-point/triangle flag-algebra LP) | CITE-TCS-COMB-01 | CITE-TCS-COMB-01 | extends | accepted |
| W1-TCS-03 | W1-LOGIC-01 (Boolean Nullstellensatz degree barrier) | CITE-TCS-LOGIC-02 | CITE-LOGIC-TCS-02 | extends | accepted |

Distinct target seats per card: W1-TCS-01: CONIC, NUM, COMB, LOGIC, GAME (5); W1-TCS-02: CONIC, SPEC, LOGIC, GAME (4); W1-TCS-03: CONIC, IT, COMB, LOGIC (4). All reply states accepted. W1-TENSOR declined a relation and is not listed; no W1-WILD link recorded.


### 6.1 Historical backlinks with exact quotes (verified substrings; target_status copied)

- **W1-TCS-01**
  1. C7-HIST-018 (CONDITIONAL) | research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38 | relation extends | quote: "**Conditional on G2**: the rational branch is the recorded KKT candidate; global optimality of this n=2 branch is still open (K2 SOS gap $1.35\times10^{-4}$ at .60)."
  2. C7-HIST-019 (CONJECTURE) | research/06_socratic_steps/socratic_step22_grand_blackboard/HYPOTHESIS_LEDGER.md:102 | relation extends | quote: "C₁=2Var_p(h)+E−Var_q(r)≥0 (equiv. Φ_n≥E_q[a]); with SP ⇒ Θ<θ via (P3)."
  3. C7-HIST-020 (REFUTED) | research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:16 | relation extends | quote: "The 49-variable n=2 molecule is no longer the whole story."
  4. SRC-K-01 (NUMERICAL) | research/02_discovery_stages/stage18/round3/geometry_r3.md:75 | relation extends | quote: "**At $d = 3$, Handelman-3 breaks cleanly (`c_SA3(C_7^3) = 0.928061 < 1`!)**"
  5. SRC-K-02 (NUMERICAL) | research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:14 | relation extends | quote: "| .60 | .093257070 | .090851972 | .092765171 | .093122280 | 1.35e−4 |"
- **W1-TCS-02**
  1. C7-HIST-018 (CONDITIONAL) | research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:38 | relation extends | quote: "**Conditional on G2**: the rational branch is the recorded KKT candidate; global optimality of this n=2 branch is still open (K2 SOS gap $1.35\times10^{-4}$ at .60)."
  2. C7-HIST-019 (CONJECTURE) | research/06_socratic_steps/socratic_step22_grand_blackboard/HYPOTHESIS_LEDGER.md:102 | relation extends | quote: "C₁=2Var_p(h)+E−Var_q(r)≥0 (equiv. Φ_n≥E_q[a]); with SP ⇒ Θ<θ via (P3)."
  3. C7-HIST-020 (REFUTED) | research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md:16 | relation extends | quote: "The 49-variable n=2 molecule is no longer the whole story."
  4. SRC-K-02 (NUMERICAL) | research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:14 | relation requires | quote: "| .60 | .093257070 | .090851972 | .092765171 | .093122280 | 1.35e−4 |"
  5. SRC-K-03 (NUMERICAL) | research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:36 | relation extends | quote: "So G2 still needs the full copositive certificate; next = exploitable SPN/Γ3 or low-rank spectral copositive search."
- **W1-TCS-03**
  1. C7-HIST-005 (PROVED) | docs/HANDOFF_CLAUDE_STEP19.md:16 | relation requires | quote: "3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.3176672073940954."
  2. C7-HIST-008 (PROVED) | scripts/calibration_suite.py:8 | relation requires | quote: "2. C_5 control (exact Theta(C_5) = sqrt(5), including nonlinear keyed-flat C_5^4)"
  3. C7-HIST-019 (CONJECTURE) | research/06_socratic_steps/socratic_step22_grand_blackboard/HYPOTHESIS_LEDGER.md:102 | relation extends | quote: "C₁=2Var_p(h)+E−Var_q(r)≥0 (equiv. Φ_n≥E_q[a]); with SP ⇒ Θ<θ via (P3)."
  4. SRC-K-04 (Idea target; recorded_status CONJECTURE) | research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md:45 | relation extends | quote: "Let F(G) = {x≥0 : x_u+x_v≤1 ∀uv∈E(G)} and CG^r(F) its r-th Chvátal–Gomory closure."
  5. SRC-K-05 (Idea target; recorded_status CONJECTURE) | research/07_mechanism_campaigns/c7_discovery_lab/seats/conjecturer.md:111 | relation extends | quote: "**First decisive test (cheap).** Compute cg₁(C₇²) exactly: start from the 49-variable edge LP, separate rank-1 CG cuts (odd-cycle/rounding templates) to a fixed point, compare with θ²=11.006916 and α₂=10."

Source nodes used (provenance repo; exact quote is the substring above):

| node | locator | quote (exact substring) | provenance | recorded_status |
|---|---|---|---|---|
| SRC-K-01 | research/02_discovery_stages/stage18/round3/geometry_r3.md:75 | **At $d = 3$, Handelman-3 breaks cleanly (`c_SA3(C_7^3) = 0.928061 < 1`!)** | repo | NUMERICAL |
| SRC-K-02 | research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md:14 | \| .60 \| .093257070 \| .090851972 \| .092765171 \| .093122280 \| 1.35e−4 \| | repo | NUMERICAL |
| SRC-K-03 | research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md:36 | So G2 still needs the full copositive certificate; next = exploitable SPN/Γ3 or low-rank spectral copositive search. | repo | NUMERICAL |
| SRC-K-04 | research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md:45 | Let F(G) = {x≥0 : x_u+x_v≤1 ∀uv∈E(G)} and CG^r(F) its r-th Chvátal–Gomory closure. | repo | CONJECTURE (Idea tag) |
| SRC-K-05 | research/07_mechanism_campaigns/c7_discovery_lab/seats/conjecturer.md:111 | **First decisive test (cheap).** Compute cg₁(C₇²) exactly: start from the 49-variable edge LP, separate rank-1 CG cuts (odd-cycle/rounding templates) to a fixed point, compare with θ²=11.006916 and α₂=10. | repo | CONJECTURE (Idea tag) |


---

## 7. Small reproducible computation path (pure Python, exact)

Run from the repository root (the only dependency is Python 3 and the archived support JSON). This block reproduces every number used above. Cost <1 s CPU; exact Fraction arithmetic; no solver or floating-point decision.

~~~python
import json, math
from fractions import Fraction as F
st = json.load(open('research/07_mechanism_campaigns/c7_discovery_lab/checks/c1_exact_attempt_status.json'))
S20 = st['phase_structure_from_phase2_entropy_mechanism']['S20']
def wval(i,j,s):
    a1 = 1 if (i[0]-j[0])%7 in (1,6) else 0
    a2 = 1 if (i[1]-j[1])%7 in (1,6) else 0
    e1 = 1 if i[0]==j[0] else 0; e2 = 1 if i[1]==j[1] else 0
    return F(e1*e2) + s*F(e1*a2+a1*e2) + s*s*F(a1*a2)
def solve(A,b):
    n=len(A); M=[[A[i][j] for j in range(n)]+[b[i]] for i in range(n)]
    for c in range(n):
        p=next(r for r in range(c,n) if M[r][c]!=0); M[c],M[p]=M[p],M[c]
        q=M[c][c]; M[c]=[x/q for x in M[c]]
        for r in range(n):
            if r!=c and M[r][c]!=0:
                f=M[r][c]; M[r]=[x-f*y for x,y in zip(M[r],M[c])]
    return [M[i][n] for i in range(n)]
s=F(3,5); co=[divmod(x,7) for x in range(49)]
W=[[wval(co[a],co[b],s) for b in range(49)] for a in range(49)]
u=solve([[W[S20[i]][S20[j]] for j in range(20)] for i in range(20)],[F(1)]*20)
D=sum(u); m=1/D; p=[F(0)]*49
for idx,val in zip(S20,u): p[idx]=val/D
print('m =',m,'float',float(m))
print('min p support =',float(min(val/D for val in u)))
gp=[sum(W[i][j]*p[j] for j in range(49)) for i in range(49)]
off=[gp[i]-m for i in range(49) if i not in set(S20)]
print('max on-support residual =',max(abs(gp[i]-m) for i in S20))
print('min off-support slack =',min(off),'float',float(min(off)))
H=[[W[S20[i]][S20[j]]-W[S20[i]][S20[19]]-W[S20[19]][S20[j]]+W[S20[19]][S20[19]] for j in range(19)] for i in range(19)]
piv=[]; A=[row[:] for row in H]
for k in range(19):
    d=A[k][k]; piv.append(d)
    for i in range(k+1,19):
        f=A[i][k]/d
        for j in range(k+1,19): A[i][j]-=f*A[k][j]
print('min LDL tangent pivot =',min(piv),'float',float(min(piv)))
vals=[10*x for x in p]; fl=[int(math.floor(v)) for v in vals]; rem=10-sum(fl)
order=sorted(range(49),key=lambda i: vals[i]-fl[i],reverse=True)
alpha=fl[:]
for i in order[:rem]: alpha[i]+=1
Amat=[[W[i][j]-m for j in range(49)] for i in range(49)]
q=sum(F(alpha[i])*Amat[i][j]*F(alpha[j]) for i in range(49) for j in range(49))-sum(Amat[i][i]*F(alpha[i]) for i in range(49))
print('alpha =',[(i,alpha[i]) for i in range(49) if alpha[i]])
print('q alpha =',q,'float',float(q))
print('coefficient of x^alpha in (sum x)^8 f =',F(math.factorial(8))*q)
import itertools
for k in [5,7]:
    V=list(itertools.product(range(k),repeat=2))
    def edge(i,j):
        u,v=V[i],V[j]
        return u!=v and all(((u[t]-v[t])%k in (0,1,k-1)) for t in range(2))
    tris=[]
    for a,b,c in itertools.combinations(range(k*k),3):
        if edge(a,b) and edge(a,c) and edge(b,c): tris.append((a,b,c))
    deg=[0]*(k*k)
    for t in tris:
        for v in t: deg[v]+=1
    print('k',k,'triangles',len(tris),'value',F(len(tris),12),'degrees',sorted(set(deg)))
~~~

**Expected output (run 2026-12-17):** `m = 143104/1534511`; `max on-support residual = 0`; `min off-support slack = 51358/7672555`; `min LDL tangent pivot = 1651237276/5361238125`; `alpha = [(0,1),(5,1),(9,1),(18,1),(20,1),(22,1),(27,1),(31,1),(35,1),(40,1)]`; `q alpha = -55189734/7672555`; `coefficient ... = -445050014976/1534511`; `k 5 triangles 100 value 25/3`; `k 7 triangles 196 value 49/3`.  
**Artifact path:** this memo §7 (no separate workspace files written; only W1_TCS.md is in scope).

---

## 8. Pre-registered kill tests (run and outcomes)

| ID | Test (exact) | Pass threshold | Observed | Outcome |
|---|---|---|---|---|
| KT-TCS-01 | §7 Pólya witness coefficient at s=3/5, alpha size 10 | coefficient <0; q<0; exact residual 0 | q=-55189734/7672555; coefficient=-445050014976/1534511 | **PASS** for W1-TCS-01; kills every exact Pólya/Handelman certificate |
| KT-TCS-02 | §7 local rational KKT leaf at s=3/5 | on-support residual=0; min off-support slack>0; min tangent LDL pivot>0 | residual 0; slack 51358/7672555; min pivot 1651237276/5361238125 | **PASS local**; global interval tree not yet built (W1-TCS-02 remains CONJECTURE) |
| KT-TCS-03 | §7 triangle counts / odd-cycle closure | counts 196,100; 12 per vertex; x=1/3 feasible; value = |V|/3 | values 49/3, 25/3; verified | **PASS** for odd-cycle closure; rank-1 CG > theta^2; no all-n consequence |

Cost of each test: <1 s CPU; no external solver. If a test's threshold fails, the associated card status is REFUTED and the exact failure line is recorded in this memo (none failed).

---

## 9. Honest limitations / path_to_theta / F3 note

- **Path to theta:** none of the three cards alone moves the corridor. W1-TCS-01 removes one exact-G2 proof system; W1-TCS-02 is a proposed proof of G2 (a conditional side gate, not an all-n bound); W1-TCS-03 rules out rank-1 CG as an all-n route. The only described corridor chain is the F6 chain: G2 + all-n C1/LC + SP floor -> Theta(C7) <= theta e^{-c(1-u1/s0)} < theta (PHASE5_SYNTHESIS:15; C7-HIST-019). That chain is not proved here. Per Red Team, G2 alone is a conditional side gate; do not oversell it.
- **W1-TCS-01** provides no upper bound and no lower bound; it is a sharp no-go for a proof system at the exact boundary. Its constructive reading: a strict-gap Pólya/Handelman approach would need a margin delta and degree growing (at least heuristically) like 1/delta; exact threshold proof must use another system.
- **W1-TCS-02** needs a full rational exclusion tree; only the s=3/5 local leaf is certified. The claimed interval methods can have box-count growth not controlled by this memo.
- **W1-TCS-03** identifies the odd-cycle closure exactly; equality with the first Chvátal closure relies on an external untrusted theorem (secondary web snippet, no archive copy). Without it the PROVED statement is the odd-cycle LP value. No strong-product composition law for Chvátal rank is known (still open).
- **F3/Gamma3 note (not a card):** The plan-stated 181/2397/5061 monomial-orbit and 9.2M/2.08B/9.28B pair-orbit counts were not recomputed here; Red Team's KT-F3 provenance warning stands. They are not used in any claim. TCS-relevant next step (Wave 2) is to derive Gamma3 monomial support under the exact symmetry group and a sparse orbit-block SDP; no value claimed.

---

## 10. Ledger-draft records (for CRO/PMO intake only; not edits to ledger)

Draft claims (minimal fields; full cards above):

~~~json
{"claim_id":"W1-TCS-01","seat":"W1-TCS","category":["K","E","F"],"frontier":"F5","statement":"At s=3/5, for C=W_s^{⊗2}-(143104/1534511)J and rational S20 zero p*, no r>=0 makes (sum x)^r x^T C x have all coefficients nonnegative; degree-8 witness coefficient -445050014976/1534511<0.","status":"PROVED","kill_condition":"Any r>=0 with all coefficients nonnegative, or an exact-arithmetic failure of the S20 zero/diagonal hypotheses.","grader":"independent referee not W1-TCS","dependencies":[]}
{"claim_id":"W1-TCS-02","seat":"W1-TCS","category":["K","E","D"],"frontier":"F2","statement":"There exists a finite rational interval KKT branch-and-bound certificate tree closing G2 on s in [u1,3/5]; local S20 KKT+SOSC leaf at s=3/5 is verified (slack 51358/7672555, min LDL pivot 1651237276/5361238125).","status":"CONJECTURE","kill_condition":"Any p with p^T W_s^{⊗2} p < m_cand(s); or a box not excluded by the proposed rules; or wrong local sign.","grader":"Verification Lead","dependencies":[]}
{"claim_id":"W1-TCS-03","seat":"W1-TCS","category":["K","E","L"],"frontier":"F5","statement":"Odd-cycle closure of the edge relaxation has value 49/3 on C7^2 and 25/3 on C5^2, proved by triangle counts (196,100; 12 per vertex) and x=1/3; under external Gerards-Schrijver this is the first Chvatal closure and exceeds theta^2.","status":"PROVED","kill_condition":"Wrong triangle counts; a valid odd-cycle-violating 1/3; or a rank-1 CG cut separating 1/3.","grader":"independent LP/duality verifier","dependencies":["C7-HIST-005","C7-HIST-008"]}
~~~

---

## 11. Report to lead (<=200 words)

W1-TCS seat, task-16, timeline w1-tcs, tree tree-bba8c42c2ad1a828. Delivered only `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TCS.md`; no commit.

Cards: **W1-TCS-01 (PROVED no-go)**: exact s=3/5 G2 form has rational S20 zero p*, and no Pólya/Handelman nonnegative-coefficient copositivity certificate exists at any degree (degree-8 coefficient -445050014976/1534511<0; rounding p* proves all degrees fail). **W1-TCS-02 (CONJECTURE mechanism)**: rational interval KKT branch-and-bound for G2; exact local leaf verified (on-support residual 0, min slack 51358/7672555, min tangent LDL pivot 1651237276/5361238125). **W1-TCS-03 (PROVED LP value)**: odd-cycle closure = 49/3 on C7^2 and 25/3 on C5^2, both > theta^2 / C5^2, via 196/100 triangle count; rank-1 Chvátal closure is no engine. Theorem candidate TCS-T1 = W1-TCS-01. Kill tests all passed at exact arithmetic (<1 s CPU, pure Python); global interval tree not built. All cards: ≥3 exact historical backlinks, ≥2 accepted cross-seat links (CONIC, SPEC, NUM, COMB, IT, LOGIC, GAME); no unresolved calibration failures. Unresolved: G2 global tree, CG composition law, F3 orbit-count provenance. Inter-seat service: independent duplicate-review verdicts issued to w1-conic for W1-CONIC-01 (EXTENDS), W1-CONIC-02 (NOVEL), W1-CONIC-03 (EXTENDS).
