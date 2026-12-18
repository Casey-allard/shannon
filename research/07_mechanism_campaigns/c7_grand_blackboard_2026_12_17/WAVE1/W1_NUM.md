# WAVE 1 SEAT — W1-NUM: Number Theory and Algebraic Geometry

**Seat:** W1-NUM. **Timeline tree:** tree-bba8c42c2ad1a828. **Timeline task:** w1-num. **Shared task:** task-12. **Date:** 2026-12-17.
**Deliverable:** research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_NUM.md (this is the only file I wrote; no commit).
**Truth anchor (fixed, never moved):** 3.258840066218353 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954; audited d=700 lower checkpoint 3.2588407547461085; both Theta<vartheta and Theta=vartheta remain open.

All statuses use only PROVED / NUMERICAL / CONJECTURE / CONDITIONAL / REFUTED. Novelty is recorded as **candidate** only; the author does not declare novelty or verify numerics.

---

## 0. Reading receipt

Read directly (paths relative to the workspace root; line ranges are those inspected, not full-file dumps of the giant chronicles):

| source | lines read | what was used |
|---|---|---|
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md | 1-38 (all) | mission, gates, truth anchor, statuses |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/AMENDMENT_1.md | 1-27 (all) | frontier slate; path_to_theta and assumption-ledger requirements; corrected ledger note |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CROSSREF_PROTOCOL.md | 1-235 (all; esp. §§1-7) | node/edge schema, mandatory 3+2 links, status lock, calibration quartet, no-orphan rule |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1_SEAT_BRIEFS.md | 1-77, 79-156, 114-127 (W1-NUM: 117-121), 156-197 | contract, field brief, 3-card/TC/kill-test/compute-path requirements |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md | 1-57, 109-320 (B, F, G), 448-505 | category F/G/B baseline, F01-F15, load-bearing holes, frontier slate |
| research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl | all 38 rows; detailed reads of C7-HIST-006,007,008,013,014,026,029,035,037 | seeded statuses, exact anchors, backlink targets |
| memory/WORKING_STATE.md | 1-120, 200-230, 330-355, 380-569 | live arithmetic state, char-7 state, D_pc/D_int state, recent closure record |
| research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md | 100-125 (W10/W11), 142-160 | exact open statements W10, W11; controls |
| research/07_mechanism_campaigns/c7_discovery_lab/seats/field-number-theory.md | 1-143 (all) | NT-1, NT-2, NT-3; archive-search log; killed arithmetic ideas |
| research/07_mechanism_campaigns/c7_discovery_lab/seats/field-algebraic-geometry.md | 1-156 (all) | AG-1/2/3; MH-1 vacuity; fusion notes |
| research/07_mechanism_campaigns/c7_discovery_lab/seats/experimenter.md | 1-22 (all) | NT-1 partial run: face rank 8, HN LP feasible, local-check error, missing step |
| research/07_mechanism_campaigns/c7_discovery_lab/checks/nt1_hasse_test.py and nt1_hasse_result.json | full files | reproduced the 24-var Galois-covariant HN LP and its partial verdict |
| research/07_mechanism_campaigns/c7_discovery_lab/seats/proof-architect.md | 155-200 | NT-1 missing lemma L-NT-1 and pre-registered falsifier |
| research/07_mechanism_campaigns/operation_c7_crash/phase1/idel-higher/README.md | 1-154 | D_pc(7,2)=10; D_int(7,3) in {35,36}; D_pc(7,3) open; T_11 / positivity |
| research/06_socratic_steps/socratic_step23_convocation/proof_architect/README.md | 78-120 | O3 char-7 M2 exact statement, quantifiers, targets |
| research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md | 50-63 | R3 modular representation F7[Z7^n], box operator |
| research/06_socratic_steps/socratic_step21_breakthrough/char7_d1/ROUND5_NOTE.md | 1-60 | M2 restated, denominators 979/2937, tube constants |
| research/06_socratic_steps/socratic_step20_theorists/seat_omega.md | 198-211 | R2.4(c): H_f^(7) is a spectral point; only Psi^(7) can occupy the strip |
| docs/REASSESSMENT_2026-12-17.md | 25-48 | closed arithmetic families and live doors |
| research/05_exact_theta_stages/stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md | 125-160 | White Space 4 (F7^n algebraic/additive methods) — prior proposal context |
| research/01_spectral_and_upper_atlas/c7_new_math/cycle23/algebra/cycle23_algebra.md | 115-136 | Mutation 2 (cyclotomic polynomial ideal method) — prior proposal context |

I did not re-read the giant chronological files wholesale. **Archive-index safety note:** per the Lead's message, scripts/archive_search.py hard-codes /home/callard/shannon and must not be run normally on this macOS host (it wiped the local memory/ARCHIVE_INDEX.sqlite). I had run a small number of searches earlier through a patched copy with skip_sync=True before that warning; after the warning I made no further archive_search calls. Every path:line quote below was re-verified by direct file read, not from the index.

### 0.1 Archive-search log (exact queries used in the dup_check blocks)

Queries fed to the archive search (patched copy, FTS5 index; top hits quoted in the cards):
1. `Hasse norm theorem Hilbert symbol cyclotomic norm square`
2. `D_int D_pc count vector integrality`
3. `characteristic 7 Frobenius rank 7-integrality`
4. `slice rank polynomial method cube difference forbidden`
5. `totally positive algebraic integer trace`
6. `Gauss sums Stickelberger valuation`
7. `uncertainty principle box support Fourier zeros`
8. `perfect Lee code torus packing`
9. `char 7 M2 H_f F7 C7 squared rank 10276 979`
10. `7-integrality Stepanov Bombieri M2 rank`

Top hits that bound the cards: field-number-theory.md:42-65, 84-98; WALL_AUTOPSY.md:115-116; experimenter.md:7-17; proof_architect/README.md:82-93; ROUND5_NOTE.md:39-53; memory/WORKING_STATE.md:390,423; HISTORICAL_BASELINE_V2.md:277-281; phase1/idel-higher/README.md:9,100; seat_omega.md:200-210. Zero hits were found for a D_HN-computation, for an F7 apolar/socle 48-dim fitting system, and for a completed L_pc evaluation. Searches are diagnostic only.

---

## 1. Summary — three mechanism cards, one theorem candidate, one compute path

| item | one-line claim | status | frontier |
|---|---|---|---|
| **W1-NUM-01** | Hasse-norm local-global filter D_HN between D_pc and theta^n; supermultiplicative, so L_HN is the all-n object; n=2, M=11 leaf open. | CONDITIONAL (structure) + CONJECTURE (L_HN<theta); n=2 sub-results NUMERICAL | F5 |
| **W1-NUM-02** | Characteristic-7 Frobenius-socle / apolar 48-dim fitting over F7 for the M2 target (d/s=12 for C7^2). | CONJECTURE (construction not built) | F5 |
| **W1-NUM-03** | Cyclotomic count-vector relaxation D_pc; Fekete limit L_pc in [Theta,theta]; the only arithmetic amplifier; exact n=3 leaf open. | CONDITIONAL reduction + CONJECTURE (L_pc vs theta) | F5 |
| **NUM-TC-01** | Theorem candidate: D_HN is a supermultiplicative relaxation with Theta<=L_HN<=theta; L_HN<theta implies Theta<theta; finite n=2 leaf D_HN(7,2)<=10. | CONDITIONAL / missing lemma P6 | F5 |
| **W1-NUM-C1** | Small reproducible compute path: exact-rank-5 Galois-covariant n=2 Delsarte LP at M=11; strict interior margin 0.20510204081632655. | NUMERICAL | F5 |

Card conventions: every card below has (i) a **shared formal structure from another field** with an OBJECT / POSITIVITY SIGN / COMPLEXITY / ARGUMENT SHAPE tuple, (ii) exact statement and quantifiers, (iii) invariant/sign, (iv) why new after nearest prior, (v) kill test, (vi) path_to_theta, (vii) assumption ledger, (viii) >=3 exact historical backlinks, (ix) cross-seat links, (x) calibration quartet, (xi) dup_check, dependencies, grader, status.

---

## 2. W1-NUM-01 — Hasse-norm local–global filter on cyclotomic Fourier values (D_HN)

**Seat/card:** W1-NUM-01 · **category:** [F, E] · **frontier:** F5 · **type:** structural relaxation / upper-bound candidate
**Sign:** if L_HN<theta then Theta(C7) <= L_HN < theta; at n=2 it would give D_HN(7,2)<=10 < 11 = LP tooth. **Status:** CONDITIONAL for the structural reduction; the all-n strict inequality is CONJECTURE; n=2 auxiliary computations NUMERICAL.

### Statement and quantifiers
Let K=Q(zeta_7)^+, L=Q(zeta_7)=K(sqrt(-7)). For n>=1 an **HN profile of size M** is a family (alpha_xi)_{xi in Z_7^n\{0}} subset K with:
- alpha_{-xi}=alpha_xi, alpha_{k xi}=sigma_k(alpha_xi) for k in (Z/7)^x, and alpha_xi totally positive whenever >0 (0 allowed);
- alpha_xi in N_{L/K}(L^x) for alpha_xi>0 (equivalently (alpha_xi,-7)_v=+1 at every place v of K by the Hasse norm theorem);
- 0<=alpha_xi<=M^2 and the Delsarte equations a_0:=(7^n M)^{-1} sum_xi alpha_xi =1, a_d:=(7^n M)^{-1} sum_xi alpha_xi zeta^{-xi.d}=0 for all d in {-1,0,1}^n\{0}, with 0<=a_d<=1.

Define D_HN(7,n):=max M over HN profiles. **Claim (structure; proved conditional only on the standard Hasse norm theorem):** for all n, D_pc(7,n) <= D_HN(7,n) <= theta^n; D_HN(7,n+m) >= D_HN(7,n) D_HN(7,m); hence L_HN := lim_n D_HN(7,n)^{1/n} = sup_n D_HN(7,n)^{1/n} exists and Theta(C7) <= L_HN <= theta. **CONJECTURE:** L_HN < theta. **Pre-registered finite leaf:** D_HN(7,2) <= 10 (no HN profile of size 11 at n=2).

### Shared formal structure from another field
Class field theory / algebraic number theory: the **local–global norm theorem for a cyclic quadratic extension**, encoded by Hilbert-symbol signs (alpha,-7)_v in {+1,-1}. The object is not a generic inequality: it is the norm torus K^x/N_{L/K}(L^x), a subgroup of infinite index, invisible to trace and positivity inequalities.
Four-part mapping: **OBJECT** = Fourier orbit values alpha_xi=|hat 1_C(xi)|^2 in K, each a norm N_{L/K}(z(xi)) of z(xi)=sum_{a in C} zeta^{xi.a} · **POSITIVITY SIGN** = totally positive archimedean signs + trivial local Hilbert symbols at every finite place (the local norm-group sign vector) · **COMPLEXITY** = the finite local data (even valuations at inert primes, square residue at the prime over 7) plus an infinite-index subgroup condition · **ARGUMENT SHAPE** = relaxation sandwich D_pc<=D_HN<=theta^n, tensor multiplicativity of norms, Fekete.

### Invariant and sign
Invariant: the local symbol vector s(alpha)_v=(alpha,-7)_v in {+1,-1}, v running over places of K (equivalently the class of alpha in K^x/N_{L/K}(L^x)). For a code, alpha_xi=N_{L/K}(z(xi)) so s(alpha_xi) is identically +1; a generic Delsarte LP point has nontrivial classes. Sign: adding s=+1 is expected to lower the Delsarte/fractional profile bound; any drop below theta is a Theta<theta certificate.

### Why new after the nearest prior
Nearest prior: NT-1 (field-number-theory.md:42-65; baseline F11 line 279) is an [Idea] with a partial numerical run: Galois-covariant HN LP feasible at M=11, rational alpha infeasible, local norm checker not validated (experimenter.md:11-17). Our card does not re-run NT-1; it (a) records the exact structural theorem (supermultiplicativity + Fekete), (b) records new n=2 facts that close the "boundary only" ambiguity: strict interior LP point exists (margin 0.20510204081632655) and a real norm-ansatz point exists, (c) identifies an exact mod-7 obstruction showing the fully J/K-symmetric ansatz cannot contain a rational HN point, and (d) states the exact finite rational-point leaf. Broken assumption: **"the only usable arithmetic content of a Fourier value is its Galois trace plus positivity (and the finite count-vector enumeration T_M)"** (field-number-theory.md:52). The Hasse norm condition is strictly thinner than trace/positivity (field-number-theory.md:52: "norm values are a *thin* set ... invisible to trace/norm inequalities").

### Assumption ledger
| id | assumption | status |
|---|---|---|
| A1 | L/K is cyclic quadratic, L=K(sqrt(-7)), K=Q(zeta7)^+; Hasse norm theorem applies | PROVED/standard (field-number-theory.md:44) |
| A2 | alpha_xi=|z(xi)|^2 is a norm, totally positive, Galois-covariant for every code | PROVED (trivial norm identity) |
| A3 | count profiles are HN profiles (so D_pc<=D_HN) | PROVED |
| A4 | HN profiles are Delsarte profiles (so D_HN<=theta^n) | PROVED (relaxation) |
| A5 | D_HN is supermultiplicative under the tensor product (xi,eta) -> alpha_xi beta_eta; Fekete applies | PROVED/standard |
| A6 | **L_HN<theta**, equivalently exists eps>0 with D_HN(7,n)<=(theta-eps)^n for all n | OPEN (CONJECTURE) |
| A7 | **finite leaf D_HN(7,2)<=10** | OPEN; auxiliary computations below only |
| A8 | local-norm checker correctness (even valuations only at inert local-degree-2 primes; 7-adic square-residue rule) | PARTIAL: rule stated by experimenter.md:12, corrected but not yet revalidated (experimenter.md:13) |

### Falsifiable consequence / kill test
- Conceptual falsifier: a Hasse-admissible HN profile at n=2 with M=11 (this would show the local–global filter does not cut the Delsarte tooth; the mechanism is then REFUTED at the only known tooth), or a proof that the Hasse condition is already implied by the LP face.
- Measurable: run the exact rational LP (M=11, 24 variables, 5 equalities + total positivity) and the local norm tests at all places on a rational point; PASS(kill) = an admissible point is produced; FAIL(no cut) = infeasibility certificate for the HN-constrained system. Cheapest first: rational interior point candidates.
- **First test results (this session, NUMERICAL):**
  1. Exact 24-variable system rank = 5 (4 distinct D-orbits + a_0): our rational rebuild matches experimenter.md:10.
  2. Maximising the worst slack over the same rational polytope at M=11 gives **t*=0.20510204081632655>0**, with all 24 embedding coordinates in [8.0175, 9.9682] and feasible a_d. Hence a strict interior LP point exists; the earlier 200 HiGHS vertices were boundary (experimenter.md:14) and do not represent the interior.
  3. The 16-variable real norm ansatz alpha_i=N_{L/K}(a_i+b_i zeta_7), a_i,b_i in R (which automatically lands in N(L^x)), was solved by least squares (TRF) for the 5 rational Delsarte equations: cost 5.9e-19 with all alpha triples >0. So there is no *real* obstruction from positivity.
  4. **Exact finite observation (PROVED algebraically):** impose the fully symmetric sub-ansatz of that norm slice: four classes in J={0,1,2,7} equal (s_J,d_J)=(x,y), four classes in K={3,4,5,6} equal (s_K,d_K)=(z,w), where s=a+b, d=a-b. The five Delsarte equations become 5x^2+7y^2+5z^2+7w^2=209 and 19x^2-7y^2+12z^2-28w^2=0. Mod 7 the second gives 5(x^2+z^2)=0, hence x=z=0, while the first gives 0=209=6 mod 7. No rational point in that symmetric slice.
  5. What remains (unresolved): a rational HN-admissible point at n=2 M=11 was NOT produced; the exact rational feasibility of the full HN system remains OPEN. We did not validate the local test end-to-end; no admissibility claim is made.

### Minimal test / compute path / cost
See **W1-NUM-C1** below for the exact LP command and code (reproduces rank 5 and margin 0.20510204081632655; <5 s, CPU only; numpy + scipy.optimize.linprog HiGHS). Input: the 8 F_7^x-orbits of F_7^2\{0}, cyclotomic arithmetic in F[z]/(Phi_7). Artifact: inline code in §6 (no repository artifact written beyond this memo).

### Path to Theta
D_HN is sandwiched between a known lower bound and theta^n; L_HN, if <theta, is an all-n upper bound: Theta(C7) <= L_HN < theta. If instead L_HN=theta, the Hasse-norm route is exactly theta-tight and the arithmetic door is closed at this relaxation. Either outcome answers a precisely stated question. No path currently supplies the missing uniform inequality A6.

### Historical backlinks (exact path:line and exact quote; verified by direct read)
1. research/07_mechanism_campaigns/c7_discovery_lab/seats/field-number-theory.md:44 — "For every code and every ξ≠0, N̂(ξ)=|z(ξ)|²=N_{L/K}(z(ξ)) is a norm from L=Q(ζ₇) to K=Q(ζ₇)⁺=K(√−7)" — target_status: Idea (NT-1).
2. research/07_mechanism_campaigns/c7_discovery_lab/seats/field-number-theory.md:50 — "Then [Proved] α(C₇ⁿ) ≤ D_pc(7,n) ≤ D_HN(7,n) ≤ θⁿ" — target_status: Proved (within NT-1 card).
3. research/07_mechanism_campaigns/c7_discovery_lab/seats/field-number-theory.md:52 — "The norm-form arithmetic is genuinely local–global: norm values are a *thin* set" — target_status: Idea (assumption-broken statement).
4. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:115 — "**W10.** Arithmetic: D_int(7,3)∈{35,36}; D_pc(7,3)∈{33..36}; L_pc<θ not proved; no all-n integrality tooth." — target_status: open (W10).
5. research/07_mechanism_campaigns/c7_discovery_lab/seats/experimenter.md:10 — "At M=11 the equality system has rank 5 and HiGHS finds a feasible point." — target_status: Numerical partial.
6. research/07_mechanism_campaigns/c7_discovery_lab/seats/experimenter.md:13 — "The corrected rule was not revalidated (job timed out); therefore no admissibility claim is made." — target_status: Numerical caveat.
7. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:279 — "NT-1 Hasse-norm: optimal n=2 face has dimension 8 (not 28); Galois-covariant HN LP feasible at M=11; rational α infeasible; local norm filter unvalidated; no admissible point." — target_status: NUMERICAL (F11).
8. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl:29 — "D_pc(7,2)=10=alpha: integer autocorrelation / phase-count bounds have a first integer tooth at n=2 (LP floor is 11)." — target_status: PROVED (C7-HIST-029).

### Cross-seat links (two-way; reply state recorded in the messages to the Lead/CRO)
| cite_id | target claim | seat | label | reply_state |
|---|---|---|---|---|
| CITE-GEOM-NUM-02 | W1-GEOM-02 | W1-GEOM | extends (lattice/cut-and-project rigidity vs norm relaxation) | accepted (w1-geom message) |
| CITE-IT-NUM-01 | W1-IT-01 | W1-IT | extends (response-Dirichlet/LC budget vs arithmetic relaxation) | accepted (w1-it message) |
| CITE-CONIC-NUM-01 | W1-CONIC-01 | W1-CONIC | extends (relaxation ladder / G2 side) | accepted (w1-conic message) |

### Calibration quartet
- **C5:** PASS. Every C5 count profile is an HN profile (norms of sums of roots of unity); alpha(C5^2)=5=theta(C5)^2, so a Hasse cut cannot over-kill C5; no claim Theta(C5)<sqrt5. Evidence: field-number-theory.md:50-61 (C5 line), CROSSREF_PROTOCOL §6 (C7-HIST-008).
- **G27:** N/A (C7-specific: cyclotomic Z_7 Fourier/norm structure; no G27 analogue claimed). Reason recorded for CRO acceptance.
- **vacuity / MH-1:** PASS. The condition is not satisfied by uniform or by a generic Delsarte LP point: our interior LP point satisfies total positivity and all Delsarte equations but is not asserted to be a norm; the norm subgroup is a thin infinite-index subset. MH-1 consistency is not used; no tautological θ conclusion.
- **prior-art:** PASS (searches logged; 8 exact backlinks). Nearest prior NT-1 is addressed as EXTENDS; independent duplicate verdict PENDING (reviewer to be assigned by CRO/RT-PA; author claims only candidate).
- **W32.3:** N/A — D_HN/L_HN is a sequence relaxation, not a multiplicative graph functional in Delta(G), so no complement endpoint exists to test.

### dup_check (author candidate; independent reviewer PENDING)
- queries: the 10 strings in §0.1 (esp. "Hasse norm theorem Hilbert symbol cyclotomic norm square", "D_int D_pc count vector integrality", "totally positive algebraic integer trace").
- hits: field-number-theory.md:42-65; MECHANISM_CARDS.md:25-38; proof-architect.md:161-178; experimenter.md:7-17; red-team-1.md:45-48; phase0/number-theory-deep/README.md:25 (the untested W5 line); HISTORICAL_BASELINE_V2.md:279.
- object_key: "OBJECT: Fourier orbit values alpha_xi in K=Q(zeta7)^+ | POSITIVITY SIGN: local Hilbert symbols (alpha,-7)_v=+1, total positivity | COMPLEXITY: infinite-index norm subgroup / finite local checks | ARGUMENT SHAPE: relaxation + supermultiplicativity + Fekete"
- aliases: NT-1, D_HN, Hasse-norm relaxation, local-global norm filter.
- nearest_prior: NT-1 (field-number-theory.md:42-65; F11 baseline line 279) — same relaxation idea with partial computations; not identical because this card adds the exact structural theorem, the strict-interior LP point, the real norm-ansatz point, the mod-7 symmetric-slice obstruction, and the exact finite leaf statement.
- reviewer: pending (CRO / RT-PA; not self). verdict: candidate EXTENDS (not confirmed).
- dependencies: standard Hasse norm theorem; C7-HIST-005 (theta bound), C7-HIST-029; open A6/A7.
- grader: independent Verification Lead (LP re-run by W1-TCS or W1-CONIC); no self-verification. **status:** CONDITIONAL / CONJECTURE as above; decision: draft.

---

## 3. W1-NUM-02 — Characteristic-7 Frobenius–socle (apolar) 48-dimensional fitting for M2

**Seat/card:** W1-NUM-02 · **category:** [F, C] · **frontier:** F5 · **type:** finite-field construction / upper-bound candidate
**Sign:** a fitting system with s=4,d=48 over F7 gives H_f^{F7}(C7^2) <= d/s = 12 < 12.245829; via the record's product bound it gives O_idem^{F7}(C7^3) <= 3*12 = 36 and H_f^{F7}(bar C7^3) >= 343/36 = 9.5278 > 9.39281 = vartheta(bar C7)^3, i.e. a positive char-7 rise at n=3. **Status:** CONJECTURE (construction not built; exact test stated).

### Statement and quantifiers
Let R = F7[x,y]/(x^7-x, y^7-y) be the coordinate ring of affine F7^2 (equivalently the regular representation of F7[Z7^2]); it has monomial basis B={x^a y^b: 0<=a,b<=6}, dim 49. Let sigma = x^6 y^6 be its socle (unique nonzero degree-12 monomial), and W = span(B\{sigma}), dim 48. **CONJECTURE (Frobenius-socle fitting):** there exist matrices A_x in F7^{4x48}, B_x in F7^{48x4} for x in C7^2 such that A_x B_x = I_4 for all x and A_x B_y = 0 whenever y-x not in {0,±1}^2. This gives H_f^{F7}(C7^2) <= d/s = 48/4 = 12. (A weaker target is any s<d with d/s <= 35966/2937 = 12.245829; the finite M2 statement is quoted at WALL_AUTOPSY.md:116.)
Quantifiers: finite existential over F7 matrices; no all-n claim in this card.

### Shared formal structure from another field
Algebraic geometry of a 0-dimensional complete intersection: the **apolarity (Gorenstein) pairing** on R, <f,g> = coefficient of x^6 y^6 in fg, is perfect on the 49-dim algebra; deleting the socle line produces a 1-dimensional "Frobenius defect" supported at the diagonal. Complementarily, in char 7 the translation algebra is local: F7[Z7] = F7[epsilon]/(epsilon^7), a single 7x7 Jordan block; the ring R = F7[Z7^2] is the truncated polynomial ring F7[epsilon_1,epsilon_2]/(epsilon_1^7,epsilon_2^7), with unique simple module F7 and socle epsilon_1^6 epsilon_2^6. 
Four-part mapping: **OBJECT** = an F7 fitting system (A_x,B_x) for C7^2 (equivalently subspaces im B_x of dimension 4 with A_y killing the 40 non-neighbours) · **POSITIVITY SIGN** = rank deficit d/s < 12.245829 (a fractional-Haemers upper bound; no positivity cone) · **COMPLEXITY** = finite F7 linear algebra; 49-dimensional function space, one deleted socle dimension · **ARGUMENT SHAPE** = apolar evaluation / divided-power Lagrange interpolation, exact orthogonality on the 3x3 neighbourhood, Frobenius x^7=x.

### Invariant and sign
Invariant: the apolar pairing matrix (perfect of rank 49 on R) and the corank-1 restriction to W; the Frobenius/socle defect is the single degree-12 class x^6 y^6. Sign: if the defect can be placed entirely on the diagonal/non-adjacency pattern, then the 48-dim space supports rank 4 blocks: d/s=12 < 12.245829, giving H_f^{F7}(C7^2) <= 12. Any nonzero orthogonal-pair defect kills the ansatz.

### Why new after nearest prior
Nearest prior: W11 (WALL_AUTOPSY.md:116) records M2 open; proof_architect/README.md:84-92 states the exact matrices and suggests s=4,d=48 or s=8,d=97; ROUND5_NOTE.md:41-48 fixes denominators (979=11*89, 2937=3*979; 10276/979, 35966/2937) and the tube constants; char7_d1 ROUND5_NOTE says the target is 0.034% below the tensor bound (7/2)^2=12.25 with s=4,d=49. The closed list in docs/REASSESSMENT_2026-12-17.md:33 contains "char-7 Frobenius" as a spectral point with no multiplicative sub-theta value; seat_omega.md:201-205 clarifies that H_f^(7) is a spectral point at x=3.5 and can never itself occupy the strip, while the non-spectral object Psi^(7)=7/mu^(7)(bar C7) is the char-7 door. W1-REP-02 (message; R3 of representation_theorist/README.md:52-60) proposes the modular Loewy filtration computation of the 2x2 box operator. This card is a *distinct construction proposal*: an explicit 48-dimensional apolar/socle ansatz in the coordinate ring R, with a sharp s=4,d=48 target (not the weaker M2 value). Broken assumption: **"char-7 can only give the known spectral point at x=3.5 / any 7-specific effect must come from the translation-covariant box module"** — here we allow symmetry-breaking and a socle deletion; the record's only char-7 effect is on non-optimal circulants (WORKING_STATE.md:390).

### Assumption ledger
| id | assumption | status |
|---|---|---|
| B1 | F7[Z7^n] = F7[epsilon_1,...,epsilon_n]/(epsilon_i^7); R = F7[x,y]/(x^7-x,y^7-y), dim 49; socle x^6y^6 | PROVED/standard |
| B2 | existence of an (s=4,d=48) F7 fitting system for C7^2 | OPEN (CONJECTURE) |
| B3 | an (s=4,d=48) system implies M2 target and the n=3 char-7 bound via product | PROVED from record's product inequalities |
| B4 | s=4,d=48 is strictly stronger than needed (12 vs 12.245829); the weaker target may still be attainable even if this ansatz fails | record |
| B5 | 7-integrality of the derivation (denominators 2,979,2937 units mod 7) | record: target values are 7-adic integers (ROUND5_NOTE.md:46-48) |
| B6 | the apolar ansatz actually satisfies the orthogonality for all 49 x | OPEN; to be tested |

### Falsifiable consequence / kill test
- Conceptual: if no choice of A_x,B_x in the apolar/socle construction yields exact orthogonality, or if a rank lower bound shows every 48-dim F7 model has a nonzero non-adjacency pairing, the construction mechanism is dead (card REFUTED, record kept).
- Measurable: build the 49-dim monomial evaluation and divided-power matrices over F7, delete the socle line, and solve for A_x,B_x; check A_xB_x=I4 and A_xB_y=0 on all 49x49 pairs of C7^2. PASS = all identities exact; FAIL = any nonzero pair or no solution. Cheapest first: direct exact F7 Gaussian elimination / linear solve (no SDP).
- **Path to Theta:** no direct corridor move. If the fitting works, it closes/answers W11 at n=3 (and for s=4,d=48 even produces a char-7 rise H_f^{F7}(bar C7^3)>=9.5278>9.39281). The only route from char 7 to Theta is through the non-spectral Psi^(7)=7/mu^(7)(bar C7) for all n (seat_omega.md:201-205); H_f^(7) itself is a spectral point at 3.5 and cannot occupy the strip. We therefore state explicitly: **no path_to_theta is claimed from this finite n=3 target alone**; it can kill or feed the char-7 door, not force Theta<vartheta.

### Historical backlinks
1. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:116 — "**W11.** char-7: M2 open (H_f^{F7}(C₇²)≤12.245829 / O_idem≤10276/979 / 4-fold rank≤48); no n=3 rise proved." — target_status: open (W11).
2. research/06_socratic_steps/socratic_step23_convocation/proof_architect/README.md:84 — "**M2.** ∃ s<d and A_x∈F₇^{s×d}, B_x∈F₇^{d×s} (x∈C₇²) with A_xB_x=I_s and A_xB_y=0 whenever y−x∉{0,±1}², with" — target_status: open (O3).
3. research/06_socratic_steps/socratic_step23_convocation/proof_architect/README.md:87 — "bound (7/2)²=12.25 (two optimal H_f(C₇)=7/2 reps give s=4,d=49; M2 means e.g. s=4,d=48 or s=8,d=97)." — target_status: open (O3).
4. research/06_socratic_steps/socratic_step21_breakthrough/char7_d1/ROUND5_NOTE.md:43 — "d/s ≤ 35966/2937 = 12.245829  (equivalently a b-fold fitting of rank ≤ b·35966/2937; e.g. b=4 rank ≤48" — target_status: open target.
5. memory/WORKING_STATE.md:390 — "**char-7 D1 at n=3: negative.** Correct bracket is [9.33651, 10.3939]." — target_status: Numerical.
6. memory/WORKING_STATE.md:423 — "missing lemma M2 = C7² FracHaemersRep d/s≤35966/2937 or O_idem(C7²)≤10276/979." — target_status: open.
7. research/06_socratic_steps/socratic_step20_theorists/seat_omega.md:201 — "H_f^{(7)} is a spectral point with x = 3.5. **It can never itself occupy the strip.**" — target_status: Proved reduction.
8. research/06_socratic_steps/socratic_step23_convocation/representation_theorist/README.md:54 — "The 2×2-box operator (T_{a,i,j}=P_{a,i,j}+P_{a,i−1,j}+P_{a,i,j−1}+P_{a,i−1,j−1}) is an element of that local algebra" — target_status: Idea (R3).
9. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:281 — "char-7 7-integrality remains unresolved; char-7 D1 at n=3 negative; fixed-field arithmetic/heights/valuations are closed." — target_status: NUMERICAL (F13).
10. docs/REASSESSMENT_2026-12-17.md:33 — "char-7 Frobenius, Galois obstructions — no multiplicative sub-θ point" — target_status: closed-list context.

### Cross-seat links (all accepted by message)
| cite_id | target claim | seat | label | reply_state |
|---|---|---|---|---|
| CITE-SPEC-NUM-01 | W1-SPEC-03 | W1-SPEC | calibrates (matrix-functional screen, W32.3 window) | accepted |
| CITE-TENSOR-NUM-01 | W1-TENSOR-03 | W1-TENSOR | calibrates (parallel strictly-sub-partition-rank escape) | accepted |
| CITE-REP-NUM-01 | W1-REP-02 | W1-REP | extends (char-7 Loewy filtration / box algebra) | accepted |

### Calibration quartet
- **C5:** PASS. No all-n universal inequality is claimed; the card is a C7^2-specific finite fitting system. H_f^{F7}(C5) is not claimed below sqrt5; the char-7 phenomenon is absent at p not dividing q (ROUND5_NOTE context: p=11 semisimple). 
- **G27:** N/A (C7^2-specific, no G27 analogue; requires CRO acceptance).
- **W32.3:** N/A — the target is a finite F7 rank statement for C7^2, not a multiplicative graph functional.
- **vacuity / MH-1:** PASS. The null candidate — the tensor-product fitting system of rank 49/4 = 12.25 — fails the strict threshold 12.245829, and the identity/trivial pairing does not satisfy the non-adjacency zeros. The hypothesis demands an actual rank decrease of 0.034% (or 2% for d=48); uniform/flat data do not satisfy it. No MH-1 consistency is involved.
- **prior-art:** PASS (searches logged; 10 exact backlinks). Nearest prior M2 (W11) is open, not duplicated; the construction proposal is new; independent dup verdict PENDING.

### dup_check
- queries: the 10 in §0.1, especially "characteristic 7 Frobenius rank 7-integrality", "char 7 M2 H_f F7 C7 squared rank 10276 979", "7-integrality Stepanov Bombieri M2 rank".
- hits: WALL_AUTOPSY.md:116; proof_architect/README.md:82-93; ROUND5_NOTE.md:39-53; WORKING_STATE.md:390,423; seat_omega.md:200-210; representation_theorist/README.md:52-61; baseline F13; reassessment line 33; no archive hit for a Frobenius-socle/apolar 48-dim construction.
- object_key: "OBJECT: F7 fitting system for C7^2 (fractional Haemers) | POSITIVITY SIGN: rank fraction d/s<12.245829 (socle defect) | COMPLEXITY: finite F7 linear algebra, dim 48 | ARGUMENT SHAPE: apolarity/socle deletion + exact orthogonality"
- aliases: M2, char-7 D1, F7 fractional Haemers, Frobenius jet rank, Loewy rank.
- nearest_prior: M2/O3 (proof_architect README:82-93; W11); W1-REP-02 (modular Loewy computation; coordinated by message); char7_d1 ROUND5; no identical construction.
- reviewer: pending (suggest W1-REP or W1-SPEC); verdict: candidate NOVEL/EXTENDS (not confirmed).
- dependencies: B1-B3; W1-REP-02 (cross-seat, optional); open B2/B6.
- grader: Verification Lead + independent F7 matrix check by W1-REP/W1-TCS. **status:** CONJECTURE; decision: draft.

---

## 4. W1-NUM-03 — Cyclotomic count-vector relaxation D_pc and the Fekete amplifier L_pc

**Seat/card:** W1-NUM-03 · **category:** [F, A, K] · **frontier:** F5 · **type:** asymptotic relaxation / upper-bound candidate
**Sign:** proof of L_pc<theta would give Theta(C7)<theta; L_pc=theta would close the arithmetic door at this relaxation. **Status:** CONDITIONAL (structural reduction) + CONJECTURE (L_pc vs theta); finite n=3 leaf open.

### Statement and quantifiers
For n>=1 and M>=1, a **count profile** of size M assigns to each projective class [xi] in (Z7^n\{0})/F7^x — there are (7^n-1)/6 classes — a vector n(xi)=(n_a)_{a in Z7} in Z_{>=0}^7 with sum_a n_a=M; put z(xi)=sum_a n_a zeta^a, alpha_xi=|z(xi)|^2; and require a_d=(7^n M)^{-1} sum_xi alpha_xi zeta^{-xi.d}=1 (d=0), 0 for d in {-1,0,1}^n\{0}, and 0<=a_d<=1. Define D_pc(7,n):=max M. **Claim (record; PROVED):** for all n, alpha(C7^n) <= D_pc(7,n) <= theta^n; D_pc is supermultiplicative (convolution of count vectors) but not submultiplicative; hence L_pc := lim_n D_pc(7,n)^{1/n}=sup_n D_pc(7,n)^{1/n} exists with Theta(C7) <= L_pc <= theta. **The all-n question:** is L_pc<theta or L_pc=theta? (field-number-theory.md:86-97 records the bet L_pc=theta, p~.75). **Known finite values:** D_pc(7,2)=10=alpha(C7^2) (proved, CP-SAT over 854 triples; phase1 README:9); D_pc(7,3) in {33,...,36} open; D_int(7,3) in {35,36} open (phase1 README:10,100).

### Shared formal structure from another field
Two shared structures: (a) **Fekete's superadditivity/submultiplicativity lemma** from real analysis: a supermultiplicative sequence has a limit equal to its supremum, which turns a nonmultiplicative integer object into an asymptotic rate L_pc; (b) **cyclotomic norm moment map** from algebraic number theory: z in Z[zeta7], alpha=|z|^2 in O_{K,>0} is the norm form; count vectors are lattice points on the simplex; the relaxation is the integer-point hull (conv(T_M)) of the norm-moment map. Four-part mapping: **OBJECT** = count vectors per projective character class; z(xi) in Z[zeta7]; alpha=|z|^2 · **POSITIVITY SIGN** = integrality plus positivity of the Fourier moment a_d (Delsarte conditions) · **COMPLEXITY** = 7 integer variables per class, (7^n-1)/6 classes, exponentially many but finite per n · **ARGUMENT SHAPE** = supermultiplicative integer relaxation + Fekete limit; a finite-n tooth only counts through L_pc.

### Invariant and sign
Invariant: D_pc(7,n) (max size of a feasible count profile at n); its growth rate L_pc; equivalently the integrality gap log(theta/L_pc). Sign: L_pc<theta gives Theta<theta; L_pc=theta says no all-n arithmetic tooth exists at this level. Finite tooth at n=2: D_pc(7,2)=10<theta^2=11.0069; at n=3 the LP floor is theta^3=36.517, so D_pc(7,3)∈{33,34,35,36} is a finite candidate gap.

### Why new after nearest prior
Nearest prior: NT-3 (field-number-theory.md:84-98) already names L_pc; the Wave 1 brief (WAVE1_SEAT_BRIEFS.md:119-121) asks to define/test L_pc<theta; phase1 idel-higher (README:9-12, 80-101, 122-136) supplies D_pc(7,2)=10 and the corrected ranges; WALL_AUTOPSY.md:115 lists W10. This card consolidates the **exact all-n object** (not a finite-n tooth), states the dichotomy L_pc<theta vs L_pc=theta, records the arithmetic theta-rank tau_arith(n):=min{k: D_pc^{(k)}(7,n)=alpha_n} (tau_arith(2)=1 beats theta-rank tau(2)=3), and records what a decisive n=3 computation would mean. Broken assumption: **"a finite-n integer gap is an all-n tooth"**; only a uniform inequality or the Fekete limit can amplify it.

### Assumption ledger
| id | assumption | status |
|---|---|---|
| C1 | count profile definition and Delsarte conditions; alpha<=D_pc<=theta^n | PROVED (record) |
| C2 | D_pc supermultiplicative via convolution of count vectors; not submultiplicative | PROVED (record; D_pc(1)^2=9<10=D_pc(2)) |
| C3 | Fekete: L_pc=sup D_pc^{1/n} exists in [Theta,theta] | PROVED/standard |
| C4 | D_pc(7,2)=10=alpha | PROVED computer-assisted (phase1) |
| C5 | **L_pc<theta or L_pc=theta decided** | OPEN; if L_pc<theta then Theta<theta |
| C6 | D_pc(7,3)∈{33..36}; D_int(7,3)∈{35,36} | OPEN (W10) |
| C7 | n=2 settlement does not imply all-n; no uniform count-vector inequality currently known | fact/record |

### Falsifiable consequence / kill test
- Conceptual kill: exhibit count profiles of size M_n with M_n^{1/n}->theta (then L_pc=theta and the arithmetic door is closed), or prove D_pc(7,3)=36 and show no uniform inequality in sight (demotes the finite programme).
- Measurable: exact finite feasibility at n=3, M=36. Smallest first test: the 57-orbit count-profile MILP/CP-SAT at M=36 (or D_int(7,3)=36 symmetric lift as in phase1 README:98-100). PASS(tooth) = infeasible at 36 (D_pc(7,3)<=35); FAIL(no tooth) = feasible at 36.
- Cost: the record's 57-orbit CP-SAT is heavy (count-vector enumeration ~3.8M compositions/class at M=34; phase1 README:127-130) but not run here. No arbitrary cap; one exact certificate is the goal.

### Path to Theta
Direct conditional: Theta(C7) <= L_pc; if L_pc<theta then Theta(C7)<theta. Equivalently prove exists eps>0 for all n: D_pc(7,n)<=(theta-eps)^n. No uniform inequality is known; the n=3 exact value is the nearest finite test (D_pc(7,3)=36 would remove the last proved tooth and make L_pc<theta unsupported at n<=3).

### Historical backlinks
1. research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:115 — "**W10.** Arithmetic: D_int(7,3)∈{35,36}; D_pc(7,3)∈{33..36}; L_pc<θ not proved; no all-n integrality tooth." — target_status: open (W10).
2. research/07_mechanism_campaigns/operation_c7_crash/phase1/idel-higher/README.md:9 — "Exact count-profile feasibility at n=2, M=11 is INFEASIBLE; M=10 is the 10-code." — target_status: PROVED computer-assisted.
3. research/07_mechanism_campaigns/operation_c7_crash/phase1/idel-higher/README.md:100 — "**C=36 is open** (symmetric ansatz infeasible only)." — target_status: open.
4. research/07_mechanism_campaigns/c7_discovery_lab/seats/field-number-theory.md:86 — "the entire arithmetic direction consists of one supermultiplicative integer relaxation: D_pc (count-vector / cyclotomic-phase Delsarte)" — target_status: Proved+Conjecture (NT-3).
5. research/07_mechanism_campaigns/c7_discovery_lab/seats/field-number-theory.md:88 — "So L_pc exists and Θ≤L_pc≤θ." — target_status: Proved.
6. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:277 — "D_pc(7,2)=10 (CP-SAT over 854 Galois triples); D_int(7,2)=10=α; D_int(7,3)∈{35,36}; D_pc(7,3)∈{33..36}; D_pc supermultiplicative, L_pc∈[Θ,θ]." — target_status: PROVED (F09).
7. memory/WORKING_STATE.md:491 — "D_pc(7,2)=10 proved (CP-SAT over 854 Galois triples; 11 infeasible 354 s)." — target_status: Numerical.
8. docs/REASSESSMENT_2026-12-17.md:33 — "Number theory/arithmetic**: valuation-weighted Smith–Haemers, heights, adelic, 7-adic Newton polygon, char-7 Frobenius, Galois obstructions — no multiplicative sub-θ point" — target_status: closed-list context.
9. research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl:29 — "D_pc(7,2)=10=alpha: integer autocorrelation / phase-count bounds have a first integer tooth at n=2 (LP floor is 11)." — target_status: PROVED (C7-HIST-029).

### Cross-seat links (all accepted)
| cite_id | target claim | seat | label | reply_state |
|---|---|---|---|---|
| CITE-TCS-NUM-01 | W1-TCS-01 | W1-TCS | extends (proof-system boundary vs integer hull) | accepted (w1-tcs message; they cite W1-NUM-03 back) |
| CITE-GEOM-NUM-01 | W1-GEOM-01 | W1-GEOM | extends (3-point harmonic recoupling vs count-vector arithmetic) | accepted (w1-geom message) |
| CITE-COMB-NUM-01 | W1-COMB-03 | W1-COMB | extends (K-flat design / Fourier-Rao support vs D_pc) | accepted (w1-comb message) |

### Calibration quartet
- **C5:** PASS. D_pc(C5^2)=5=theta(C5)^2; count profiles at C5 never over-kill (record field-number-theory.md:96; C5 gate line). No claim Theta(C5)<sqrt5.
- **G27:** N/A (Z7/cyclotomic count vectors; no G27 analogue).
- **W32.3:** N/A — D_pc(7,n)/L_pc is a count-vector sequence relaxation, not a multiplicative graph functional.
- **vacuity / MH-1:** PASS. D_pc is not an identity: D_pc(7,2)=10 < 11.0069 LP; uniform/random flat profiles fail the a_d=0 constraints. No MH-1 consistency content.
- **prior-art:** PASS (searches logged; 9 backlinks). Nearest prior D_pc/NT-3 is addressed; independent duplicate verdict PENDING.

### dup_check
- queries: the 10 in §0.1, especially "D_int D_pc count vector integrality", "7-integrality Stepanov Bombieri M2 rank".
- hits: phase1 idel-higher README:9-12,80-101,122-136; field-number-theory.md:84-98; WALL_AUTOPSY.md:115; baseline F09; working state 465,491,502.
- object_key: "OBJECT: count vectors n(xi) in Z>=0^7 per projective class of Z7^n | POSITIVITY SIGN: Fourier-moment positivity a_d>=0 and integrality | COMPLEXITY: ILP over (7^n-1)/6 classes | ARGUMENT SHAPE: supermultiplicative relaxation + Fekete"
- aliases: D_pc, count-vector relaxation, cyclotomic phase Delsarte, L_pc, arithmetic theta-rank.
- nearest_prior: NT-3 (field-number-theory.md:84-98); phase1 idel-higher (README 9-12), phase2 arithmetic-mechanism; not identical because this card states the all-n dichotomy + arithmetic theta-rank and the exact n=3 leaf and does not claim a new finite value.
- reviewer: pending (CRO/RT-PA; suggest W1-COMB or W1-REP); verdict candidate EXTENDS.
- dependencies: C7-HIST-029; C1-C3 standard; open C5,C6.
- grader: Verification Lead + independent exact MILP/CP-SAT re-run by W1-TCS. **status:** CONDITIONAL + CONJECTURE; decision: draft.

---

## 5. Concrete theorem candidate — NUM-TC-01 (Hasse-norm reduction)

**Statement (exact quantifiers).** Let D_HN(7,n) and L_HN be as in W1-NUM-01. Then:
(a) for all n>=1, D_pc(7,n) <= D_HN(7,n) <= theta^n;
(b) for all n,m>=1, D_HN(7,n+m) >= D_HN(7,n) D_HN(7,m), hence L_HN:=lim_n D_HN(7,n)^{1/n} exists and Theta(C7)<=L_HN<=theta;
(c) if L_HN<theta then Theta(C7)<theta;
(d) the finite n=2 sublemma is D_HN(7,2)<=10.

**Status:** (a),(b) PROVED (conditional only on the standard Hasse norm theorem for the cyclic quadratic extension L/K; not conditional on any conjecture); (c) CONDITIONAL on the open premise L_HN<theta (A6); (d) OPEN finite leaf. **Missing lemma:** P6: exists eps>0 such that for all n>=1, D_HN(7,n) <= (theta-eps)^n. Equivalently L_HN<theta.

**Proof-obligation DAG.**
- P1 (PROVED): for a code C and xi!=0, alpha_xi=|hat 1_C(xi)|^2=N_{L/K}(z(xi)) with z(xi)=sum_{a in C} zeta^{xi.a}; Galois covariance and total positivity follow; alpha_xi in K. [field-number-theory.md:44]
- P2 (PROVED): count profiles are HN profiles: D_pc<=D_HN. [field-number-theory.md:50]
- P3 (PROVED/record): HN profiles are Delsarte profiles: D_HN<=theta^n. [Delsarte LP optimum theta^n; baseline]
- P4 (PROVED): tensor product of HN profiles is an HN profile: the norm subgroup is multiplicative, and the Delsarte Fourier conditions are the homogeneous tensor conditions (a_d linear in alpha; product of profiles corresponds to the product of the z's). Supermultiplicativity follows.
- P5 (standard): Fekete's lemma for supermultiplicative sequences gives existence of L_HN and equality to the supremum; sandwich gives Theta<=L_HN<=theta.
- P6 (OPEN): uniform all-n a priori decay, or any argument proving L_HN<theta.
- P7 (OPEN finite leaf): exact rational feasibility / infeasibility of n=2 M=11 HN profiles, D_HN(7,2)<=10.

**Why concrete:** every implication except P6/P7 is unconditional and checkable; P6 is the single missing lemma; the finite leaf P7 is an exact rational decision problem (24 rational coordinates, 5 linear equations + positivity + local norm signs, after the exact rank-5 reduction). Dependencies: C7-HIST-005 (theta bound), C7-HIST-029, standard class field theory. Grader: independent Verification Lead/CRO.

**Possible resolutions (both are results):** (i) exhibit a Hasse-admissible rational HN profile at n=2 M=11 -> P7 false, NT-1 killed at the only known tooth; (ii) prove P7 -> first arithmetic cut beyond the count-vector LP at n=2; (iii) prove P6 -> Theta(C7)<theta. If none is proved in this wave, the exact statement remains a conditional reduction, not a corridor move.

---

## 6. Small reproducible compute path — W1-NUM-C1 (n=2 Galois-covariant Delsarte LP, exact constraints)

**Exact command (CPU only; numpy + scipy; ~<5 s):** save the code below as /tmp/w1num_lp.py and run

    PYTHONPATH=/tmp/c7num/site python3 -B /tmp/w1num_lp.py

(on wick use the repository .venv; the script is pure Python + numpy + scipy.optimize.linprog(HiGHS); no GPU, no external data).
**Input:** the 8 F7^x-orbits of F7^2\{0}; exact arithmetic in Q(zeta7)=Q[z]/(Phi7); the exact Delsarte matrix A (24 variables). **Artifact:** the code block below is the artifact (no other repository file written). **Expected output:** success True max_margin 0.20510204081632655; feasible_M11 True. **What it proves:** NUMERICAL: the Galois-covariant HN linear relaxation at n=2, M=11 has a strict interior point (all 24 embedding coordinates >0.205, all a_d>0 and <1), so the LP feasible set is not boundary-only.

    # W1-NUM W1-NUM-01 minimal compute: n=2 Galois-covariant Delsarte LP at M=11.
    # Requires numpy + scipy.optimize.linprog (HiGHS). Exact constraints over Q(zeta_7).
    import itertools, numpy as np
    from fractions import Fraction as Fr
    from scipy.optimize import linprog

    # Q(zeta_7) mod Phi7=z^6+z^5+...+1, represented as 6 rational coeffs
    def mul(a,b):
        r=[Fr(0)]*11
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                r[i+j]+=x*y
        for d in range(10,5,-1):
            c=r[d]
            if c:
                for j in range(6): r[d-6+j]-=c
        return r[:6]
    def add(a,b): return [x+y for x,y in zip(a,b)]
    Q=[Fr(-1)]*6; basis=[tuple(Fr(1) if i==k else Fr(0) for i in range(6)) for k in range(6)]
    def Z(k): return basis[k] if k<6 else Q
    def T(k): return add(Z(k%7),Z((-k)%7))

    V=[(i,j) for i in range(7) for j in range(7)]
    D=[tuple(q%7 for q in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
    seen=set(); reps=[]
    for xi in V:
        if xi==(0,0) or xi in seen: continue
        orb={((k*xi[0])%7,(k*xi[1])%7) for k in range(1,7)}
        seen|=orb; reps.append(xi)

    def row_for(d):
        row=[]
        for i,r in enumerate(reps):
            for e in range(3):
                acc=[Fr(0)]*6
                for k in range(1,7):
                    xi=((k*r[0])%7,(k*r[1])%7)
                    tv=(Fr(1),)+ (Fr(0),)*5
                    t=T(k)
                    for _ in range(e): tv=tuple(mul(tv,t))
                    ex=(-(xi[0]*d[0]+xi[1]*d[1]))%7
                    acc=add(acc,mul(tv,Z(ex)))
                assert all(x==0 for x in acc[1:])
                row.append(float(acc[0]))
        return row
    A0=row_for((0,0)); AD=np.array([row_for(d) for d in D])
    M=11.0
    ts=[2*np.cos(2*np.pi*j/7) for j in (1,2,3)]
    E=np.array([[1,t,t*t] for t in ts])
    Aeq=np.vstack([A0,AD]); beq=np.r_[49*M-M*M, np.zeros(len(D))]
    Aall=np.vstack([np.array(row_for((a,b))) for a in range(7) for b in range(7)])
    rows=[]; rhs=[]
    for i in range(8):
        for e in range(3):
            r=np.zeros(25); r[3*i:3*i+3]=-E[e]; r[24]=1; rows.append(r); rhs.append(0.0)
            r=np.zeros(25); r[3*i:3*i+3]=E[e]; r[24]=1; rows.append(r); rhs.append(M*M)
    for d in range(49):
        r=np.zeros(25); r[:24]=-Aall[d]; r[24]=49*M; rows.append(r); rhs.append(M*M)
    Aeq2=np.zeros((len(beq),25)); Aeq2[:,:24]=Aeq
    res=linprog(np.r_[np.zeros(24),-1],A_ub=np.array(rows),b_ub=np.array(rhs),A_eq=Aeq2,b_eq=beq,bounds=[(None,None)]*24+[(0,None)],method='highs')
    print('success',res.success,'max_margin',res.x[24] if res.success else None)
    res0=linprog(np.zeros(24),A_ub=np.array(rows)[:, :24],b_ub=np.array(rhs),A_eq=Aeq,b_eq=beq,bounds=[(None,None)]*24,method='highs')
    print('feasible_M11',res0.success)

**Independent re-run:** repeat on another machine/seat; the only inputs are the displayed integer/Fraction data; the output values must match to <1e-9. The rationalization of the interior point to six decimals gave residuals ~5e-6, so the strict-margin output is NUMERICAL; an exact rational certificate is an optional next step.

---

## 7. Pre-registered kill test (top-level, cheap first)

**Test K1 (W1-NUM-01 finite leaf).** Does there exist c in Q^24 with A_eq c = b_eq (5 exact equations at M=11), E c_i >0 (all 24 embedding coordinates), a_d>0 for all d, and alpha_i in N_{L/K}(L^x) for i=1..8? Run the LP (W1-NUM-C1) for the rational polyhedron, then test the local norm conditions. **Pass (kills NT-1 / W1-NUM-01):** one admissible rational point at M=11. **Fail (a cut is possible):** an exact infeasibility certificate for the HN system. **Cost:** LP <5 s; local test on one rational point is exact arithmetic in K; full rational search is the open work. **Recorded result so far:** the LP has strict interior (margin 0.20510204081632655), a real norm-ansatz point exists, and the fully J/K-symmetric norm slice is impossible mod 7; no rational HN-admissible point was constructed. This is a partial negative/neutral result, not a kill.

**Test K2 (W1-NUM-02, alternative cheap finite test).** Exact F7 linear-algebra/satisfiability check for s=4,d=48: either exhibit A_x,B_x in F7^{4x48},F7^{48x4} with A_xB_x=I4 and A_xB_y=0 for the 40 non-neighbours, or prove none. **Pass:** all 49x49 conditions hold; then M2 is answered (and H_f^{F7}(bar C7^3)>=9.5278). **Fail:** a nonzero residual is a direct counterexample to the candidate ansatz. **Cost:** finite F7 Gaussian elimination; no SDP.

**Test K3 (W1-NUM-03).** D_pc(7,3) at M=36 (57-orbit exact count-profile MILP/CP-SAT). **Pass (tooth):** infeasible at 36 => D_pc(7,3)<=35. **Fail (no tooth):** feasible at 36. Cost: heavy by record (count-vector enumeration ~3.8M/class at M=34); not run here; no arbitrary cap.

---

## 8. Cross-seat link ledger (all confirmed by message; to be mirrored by CRO)

| cite_id | my card | target | seat | label | reply state |
|---|---|---|---|---|---|
| CITE-GEOM-NUM-01 | W1-NUM-03 | W1-GEOM-01 | W1-GEOM | extends | accepted |
| CITE-GEOM-NUM-02 | W1-NUM-01 | W1-GEOM-02 | W1-GEOM | extends | accepted |
| CITE-IT-NUM-01 | W1-NUM-01 | W1-IT-01 | W1-IT | extends | accepted |
| CITE-CONIC-NUM-01 | W1-NUM-01 | W1-CONIC-01 | W1-CONIC | extends | accepted |
| CITE-TCS-NUM-01 | W1-NUM-03 | W1-TCS-01 | W1-TCS | extends | accepted |
| CITE-COMB-NUM-01 | W1-NUM-03 | W1-COMB-03 | W1-COMB | extends | accepted |
| CITE-SPEC-NUM-01 | W1-NUM-02 | W1-SPEC-03 | W1-SPEC | calibrates | accepted |
| CITE-TENSOR-NUM-01 | W1-NUM-02 | W1-TENSOR-03 | W1-TENSOR | calibrates | accepted |
| CITE-REP-NUM-01 | W1-NUM-02 | W1-REP-02 | W1-REP | extends | accepted |

Every card has at least two distinct cross-seat targets; W1-NUM-01 has three, W1-NUM-02 three, W1-NUM-03 three. Two-way citation was agreed by direct agent messages (w1-geom, w1-it, w1-conic, w1-tcs, w1-comb, w1-spec, w1-tensor, w1-rep); the CRO still has to record the replies in crossref_graph.jsonl.

---

## 9. Unresolved blockers / honest caveats

1. **No corridor move.** All three cards are relaxations/conjectures; none proves Theta(C7)<vartheta(C7) or Theta=vartheta, and no new explicit numeric upper bound on Theta is claimed.
2. **W1-NUM-01 finite leaf unresolved:** rational HN-admissibility at n=2 M=11 is not decided; the local-norm checker was not validated end-to-end (experimenter.md:13 remains true for this seat); our LP interior point is only a candidate target for the rational search.
3. **W1-NUM-02 construction not built:** the Frobenius–socle/apolar 48-dim ansatz is a proposal; no matrices A_x,B_x were produced. Its overlap with W1-REP-02 (modular Loewy filtration) must be adjudicated by CRO; we treat W1-REP-02 as the modular-representation computation and this card as the apolar-rank construction.
4. **W1-NUM-03 finite n=3 value not computed:** D_pc(7,3) in {33..36} and D_int(7,3) in {35,36}; L_pc<theta has no proof and no known uniform inequality.
5. **Independent verification and novelty pending:** no self-verification or self-novelty is claimed; numeric results need the Verification Lead; dup_check reviewers are pending CRO assignment; all statuses are draft/candidate.
6. **Archive index:** after the Lead's warning I did not rerun archive_search; all citations were verified directly from the files; earlier queries were through a patched skip_sync copy.

---

## 10. Short report to lead (<=200 words)

W1-NUM, task-12 (tree tree-bba8c42c2ad1a828, timeline w1-num): delivered W1_NUM.md only; no commit. Cards: W1-NUM-01 Hasse-norm D_HN relaxation (CONDITIONAL/CONJECTURE; exact rank-5 n=2 system; strict interior LP margin 0.20510204081632655; real norm-ansatz point exists; fully symmetric norm slice impossible mod 7; rational leaf open); W1-NUM-02 char-7 Frobenius-socle/apolar 48-dim F7 fitting for M2 (CONJECTURE; s=4,d=48 target gives H_f^{F7}(C7^2)<=12, closing/raising char-7 n=3); W1-NUM-03 D_pc/L_pc cyclotomic count-vector relaxation (CONDITIONAL; L_pc in [Theta,theta]; n=3 leaf open). Theorem candidate NUM-TC-01: D_HN supermultiplicative, Theta<=L_HN<=theta; missing lemma L_HN<theta. Compute path W1-NUM-C1 reproduces the LP number. Historical backlinks: 8/10/9 exact path:line; cross-seat links 3+3+3 accepted (GEOM, IT, CONIC, TCS, COMB, SPEC, TENSOR, REP). Blockers: rational HN leaf, construction, n=3 D_pc; independent verification/dup review pending. Next: rational HN search; F7 48-dim test; exact D_pc(7,3) at 36.
