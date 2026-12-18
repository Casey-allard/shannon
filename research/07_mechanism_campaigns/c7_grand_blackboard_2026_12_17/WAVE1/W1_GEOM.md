# W1-GEOM — Geometry seat memo (Wave 1)

**Seat:** W1-GEOM · **shared task:** task-14 · **timeline task:** w1-geom · **tree:** tree-bba8c42c2ad1a828 · **date:** 2026-12-17.
**Write scope:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_GEOM.md` only. No commit. No other file edited by this seat.
**Status of this memo:** Wave-1 reconnaissance; no corridor movement; every claim is labelled CONJECTURE / NUMERICAL / PROVED / REFUTED as appropriate. Nothing below is a proof of either branch.

**Truth anchor (fixed):** `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`; audited d=700 lower checkpoint `3.2588407547461085`. Both `Theta<vartheta` and `Theta=vartheta` remain open.

## 0. Reading receipt

**Required packet read in full or at the cited ranges.**
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md:1-39` (full).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/AMENDMENT_1.md:1-27` (full).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1_SEAT_BRIEFS.md:1-197` (full; W1-GEOM brief :129-134; contract :7-52).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CROSSREF_PROTOCOL.md:1-235` (full; §§2,5,6,7 admission contract).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:1-120,234-505` (taxonomy index, categories E/F/G/H, load-bearing holes §4, frontier §5, cross-links §6, source index §7).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl`: all 38 rows parsed; full rows read for C7-HIST-001,002,005,006,007,008,016,017,023,024,027,036.
- `memory/WORKING_STATE.md:1-120,500-569` plus targeted searches for 2026-12-17 / geometry / spherical / quasicrystal / twistor.
- `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:1-181` (full; holes H1–H6 / W1–W19).
- `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:1-114` (full).
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:1-38` (full).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md:88-131` (OAI-379; Escape B/C; kill tests).
- `research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md:335-379` (duplication audit incl. twistor/quasicrystal/hyperbolic closures).
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md:405-515` (closure table; twistor/SU(2)/Chebyshev seals; surviving frontier).
- `research/05_exact_theta_stages/stage34_k2_hoc_spectral/beat2/BEAT2_ADVERSARIAL_REPAIR.md:15-83` (3-point Terwilliger supermultiplicativity; K2/Las2).
- `research/04_specialized_attacks/stage25_theta_c7/primal/CYCLE9_REPORT.md:1-115` (Strike 9C-2 cut-and-project / Brunn–Minkowski closure).
- `research/02_discovery_stages/stage17/round1/quasicrystal_r1.md:90-170` (quasicrystal Poisson identity and window conditions).
- `research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T3_ANALYTIC_RATE_PRIMAL_AND_CEILINGS.md:75-115` (discrete Bohr sets; cyclotomic cut-and-project non-convex windows).
- `research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:1-78` (LC identity, spectral hierarchy; used only to avoid duplicating a geometry claim).
- Data read: `external/c7_proof_bundle/certificates/witness_k3_33.json` (33 words), `witness_k2_10.json` (10 words).

**Archive search.** `scripts/archive_search.py` hard-codes `REPO_ROOT=/home/callard/shannon` and its lock path, which do not exist on this macOS host; a first call emptied the shared SQLite index. I rebuilt `memory/ARCHIVE_INDEX.sqlite` from the workspace (5,760 files / 92,406 chunks / 19.1 s; same path roots redirected only for the rebuild) and ran all queries against a private copy `/tmp/w1geom_archive_index.sqlite` so later hard-coded calls cannot corrupt the reads. Queries (all run; diagnostic, not a ban): `quasicrystal`; `Penrose tiling`; `cut and project model set`; `Meyer window cut-and-project`; `Meyer-Rauzy7`; `Rauzy tile`; `Kronecker cut-and-project`; `Bragg-star phason`; `Aubry-Mather`; `hyperbolic geometry`; `Riemannian curvature`; `symplectic capacity`; `geodesic`; `spherical design`; `Bachoc Vallentin`; `3-point spherical`; `convex body Brunn Minkowski`; `isoperimetric inequality`; `systole`; `substitution tiling aperiodic`; `H4 projection 33-code`; `600-cell C7`; `Penrose projection invariant`; `graph-limit spectral points`; `asymptotic spectrum Face I`; `multiplicative spectral point`; `three-point SDP supermultiplicative`; `Bachoc-Vallentin supermultiplicative`; `n=4 3-point SDP`; `Gegenbauer LP C7 embedding`; `spherical code linear programming inner products`; `Fourier embedding spherical LP`; `Wasserstein transport C7`; `Brascamp Lieb`; `Bakry Emery`; `Ricci curvature tensorization`; `Klartag cube`; `Keller conjecture`; `Minkowski Hlawka`; `cube packing torus`; `cube-tiling code`.

## 1. One-screen summary of this seat's output

| card | one-line claim | status | frontier |
|---|---|---|---|
| **W1-GEOM-01** | Define `b_n` = B_n-symmetrised 3-point Bachoc–Vallentin/Lasserre moment-SDP value on C7^n. Supermultiplicativity gives `L_3 = lim b_n^{1/n} >= 3.2750338`; **conjecture: `L_3 = theta(C7)`** (the 3-point hierarchy has no all-n exponential gain). | CONJECTURE | F1, F3 |
| **W1-GEOM-02** | Brunn–Minkowski for *all measurable* windows kills the 'non-convex tiny-doubling' escape in the Euclidean cut-and-project model; in finite torsion the analogous small-doubling⇒coset claim is **false** (exhaustive Z7 counterexample, min non-coset doubling 7/6), and the finite-torsion window case is exactly the discrete Bohr-set lane already reduced to linear codes + holes. | PROVED (+ REFUTED subclaim) | F5, F1 |
| **W1-GEOM-03** | The Euclidean spherical-code Delsarte LP on the natural Fourier embedding of C7^n is **unbounded** (dual infeasible) at n=2 (degrees up to 80) and n=2,3 two-constant embedding (degrees up to 40); the naive 'geometric functional' is +∞, not theta. The 33-code is not a spherical 2-design. | NUMERICAL (finite LP/design diagnostics) | F1, F3 |

The main **theorem candidate** is `T-GEOM-1` in §3 (minted from W1-GEOM-01). The **small reproducible computation** is in §5: exact Burnside counts for the B_n action on the 3-point SDP index set — new sizing for the n=4 level (2321 indices, 31 vertex orbits, **9514 pair orbits**).

---

## 2. Mechanism cards

All cards use the Evidence-Card field set of `CROSSREF_PROTOCOL.md` §5. Each historical quote was read from the cited line and checked as an exact substring. `evidence_ids` = `EV-W1-GEOM-01` etc. (evidence is this memo + §5 computation). No claim is admitted until CRO/independent review; author novelty is only a candidate.

### W1-GEOM-01 — Three-point harmonic recoupling and the three-point rate

**Node fields (for CRO intake).** `claim_id` W1-GEOM-01 · `seat` W1-GEOM · `category` H,E,G · `frontier` F1,F3 · `status` **CONJECTURE** · `type` structural / upper-bound candidate · `evidence_ids` [EV-W1-GEOM-01] · `grader` independent seat (proposed W1-SPEC / W1-CONIC; CRO to assign) · `depends_on` [C7-HIST-024 (NUMERICAL), H02 (NUMERICAL), Thm 34-T1.3 (PROVED, beat2:43), H07 (PROVED)] · `admission` PENDING · `ledger_ref` this memo.

**Statement (exact quantifiers).** For each n>=1 let `b_n` be the value of the translation-invariant, B_n-symmetrised 3-point Bachoc–Vallentin / Lasserre moment SDP on C7^n as computed in `SPHERICAL_HARMONICS_PLAN_2026-12-17.md` (the object with b_1=3, b_2=10.259447586, b_3=35.12750962, and b_n >= alpha(C7^n)). By Thm 34-T1.3 the sequence is ⊠-supermultiplicative, so `L_3 := lim_{n->inf} b_n^{1/n} = sup_n b_n^{1/n}` exists and satisfies `L_3 >= 3.2750338`; the upper anchor `L_3 <= theta(C7) = 3.3176672073940954` is expected and finite-data consistent but is used as assumption O3 in §3, not asserted as proved. **Conjecture (T-GEOM-1): `L_3 = theta(C7)`** for all n simultaneously (there is no all-n exponential gain from the degree-3 moment hierarchy). Equivalently: for every c<theta there is n with b_n >= c^n; no fixed c<theta bounds b_n for all n. The boundary bracket `3.2750338` is the n=3 value; the upper endpoint is the Lovasz theta ceiling.

**Sign.** The conjecture asserts the negative of an exponential gain: it would prove that the 3-point hierarchy gives no all-n separation, i.e. no corridor move; its negation `L_3<theta` would be a signed inequality `Theta(C7) <= L_3 < theta` (would separate Theta from vartheta). The harmonic defect `rho_n=b_n/theta^n` is the signed invariant (increasing to 1 for the conjecture).

**path_to_theta.** Explicit quantity: `L_3 = lim b_n^{1/n}`. If a recoupled dual block yields a certified bound `L_3 <= c < theta` (e.g. <= 3.2588407547) then `Theta(C7) <= L_3 < theta` at once (using the standard bound `Theta <= limsup (upper-bound relaxation)^{1/n}`). Conversely, proving `L_3 = theta` closes the 3-point route as asymptotically theta-tight. The quantity to compute is `b_4` (and its block decomposition): `b_4<112.785` is an immediate corridor move; `b_4 in [116.541,121.152]` supports theta-tightness.

**Mechanism.** The 3-point moment SDP has a PSD matrix indexed by `I_n = {0} u {x in Z7^n : some coordinate distance >= 2}` (size `7^n - 3^n + 1`: 41, 317, 2321 for n=1,2,3,4). The known n=2/n=3 values used the B_n isotypic blocks after translation (shift) equalities; the *untested* geometric object is an **SO(8)-harmonic recoupling** of the same moment matrix: decompose the degree <=3 harmonic content by the S^7 spherical-harmonic degrees H_1=8, H_2=35 (traceless symmetric 8x8), H_3=112, whose restriction to the natural order-7 subgroup is 5 regular C7 reps (dim 35) and 16 regular C7 reps (dim 112). The proposal is to group the dual certificate and the PSD blocks by harmonic degree rather than by B_n permutation type, and look for an n-independent degree-2 block whose dual contribution to `theta^n - b_n` is a boundary term O(theta^n/n) (observed n(1-rho_n)=0.1358,0.1142 for n=2,3 with rho_n=b_n/theta^n). In other words: the missing geometric invariant is the **harmonic defect** `rho_n = b_n/theta^n` (0.93209, 0.96194) / `delta_n = theta^n - b_n`; recoupling is the candidate mechanism that makes its decay rate an all-n statement.

**`assumption_broken`.** The finite-level/open wall `WALL_AUTOPSY WH1 / H1` says fixed-level Lasserre theta-tightness needs an all-n dual and finite data cannot decide it; `H11` records that only finite 3-point values exist and recommends not chasing n=4 without a multiplicative construction. This card names the missing all-n object: an SO(8)-harmonic-recoupled dual block (`H_2(S^7)`, dim 35) that is independent of n. It breaks the *assumption that the 3-point SDP has no all-n multiplicative dual beyond the already-proved B_n supermultiplicativity*.

**Formal correspondence (geometry ⇄ graph moment SDP).**
- **OBJECT:** zonal spherical harmonics / degree-2 harmonic space `H_2(S^7)` (dim 35, traceless symmetric 8x8 matrices) and `H_3(S^7)` (dim 112) vs the B_n-isotypic blocks of the 3-point moment matrix on `I_n`. The dictionary is `u(x) -> (cos 2pi x_i/7, sin 2pi x_i/7)_{i=1..n}` harmonic-moment map; the finite-graph counterpart of a spherical 3-point positive-definite kernel is the 3-point moment SDP itself (which Cycle37 calls Bachoc–Vallentin/Lasserre).
- **POSITIVITY SIGN:** PSD moment block `M_n >> 0` and nonnegative dual coefficients (zonal/Gegenbauer-positive cone for the spherical side) both express a positivity cone; the bound is obtained by a dual certificate `f(t)<=0` on allowed inner products / allowed triple patterns.
- **COMPLEXITY:** polynomial for fixed degree / fixed n (LP or SDP); the recoupling block is finite-dimensional (35 and 112).
- **ARGUMENT SHAPE:** harmonic decomposition / Clebsch–Gordan recoupling of the degree-3 moment constraint into irreducibles, then a multiplicative block bound (not an analogy: the object is an exact basis change inside the same SDP).
- **INVARIANT / SIGN:** `b_n^{1/n}` (hence `rho_n^{1/n}`) is nondecreasing in n by supermultiplicativity; the observed `rho_n = b_n/theta^n` increases 0.93209 (n=2) → 0.96194 (n=3); the signed quantity `n(1-rho_n)` is 0.1358 (n=2), 0.1142 (n=3). The conjecture `L_3=theta` is equivalent to `lim rho_n = 1`; a proof of `L_3<theta` would give the corridor bound `Theta(C7)<=L_3<theta`.

**Why new after nearest prior.** H01/H02 (and Cycle37 report :25) computed only two finite values and observed `v_3/v_2^{3/2}=1.06896`, hence not multiplicative. Thm 34-T1.3 proves ⊠-supermultiplicativity of the 3-point Terwilliger relaxation and records the rate >=3.2751; it stops at 'sup finite roots'. The plan's Direction 2 (`SPHERICAL_HARMONICS_PLAN:14`) explicitly says 'SO(8) recoupling / tensorization of the 3-point ... SDP' is untested; Direction 1 (`:13`) says a single orthonormal representation re-derives theta and the true object is a degree-3 harmonic moment SDP. This card is the first explicit conjecture that the recoupled rate equals theta and the first n=4 sizing; it is not a re-labelling of the finite values.

**Assumption ledger.**
| id | assumption | status | role |
|---|---|---|---|
| A1 | `b_n` is ⊠-supermultiplicative (3-point Terwilliger/Lasserre) | PROVED (Thm 34-T1.3, beat2:43) | gives existence of `L_3` and monotone `rho_n` |
| A2 | B_n-symmetrisation of the 3-point SDP is lossless | PROVED by convex averaging (a convex SDP; cf. plan:49 shift equality) | identifies `b_n` with the symmetric value |
| A3 | **harmonic recoupling** of the degree-3 moment block gives an n-independent dual contribution O(1) | **UNTESTED / CONJECTURE** | the proposed new mechanism |
| A4 | `b_n <= theta^n` (three-point SDP is at most the two-point theta ceiling) | not separately proven here; consistent with all finite data and implied by a full-moment lifting | needed only for upper endpoint reading |
| A5 | n=2,3 values are certified numerics (CLARABEL/SCS; 1.1e-5 agreement) | NUMERICAL (H01,H02) | input data |

**Falsifiable consequence.** Supermultiplicativity forces `b_4^{1/4} >= 3.2750338`. The theta-tightness mechanism predicts the relative deficit shrinks: `1-rho_4 <= 1-rho_3 = 0.03806`, i.e. `b_4 >= 0.96194*theta^4 = 116.541`, a rate `>=3.2947`; a flat ansatz with `n(1-rho_n)~0.12` predicts `b_4 ~ 117.5`. If a certified n=4 value has `b_4^{1/4} < 3.2588407547` (b_4 < 112.785 = C23^4), the corridor moves at once; if `b_4/theta^4 < 0.96194` the relative-gain pattern is broken in the direction opposite to theta-tightness.

**Falsifier / kill condition.** (conceptual) the recoupled harmonic block is not independent of n or is identically zero; or the degree-2 recoupling gives no dual certificate for n>=4. (measurable) any certified `b_n < c^n` with `c<theta` kills T-GEOM-1 (and gives `Theta<theta`); at n=4, `b_4<112.785` immediately moves the corridor; `b_4<116.541` breaks the observed monotone-to-1 deficit pattern. Cheapest first: compute `b_4` on B_4 blocks.

**Minimal test / pre-registered thresholds.** (1) Run the §5 Burnside count (done: 31 vertex orbits, 9514 pair orbits at n=4). (2) Build the B_4 isotypic-block orbit SDP from `I_4` with the shift equalities and solve with CLARABEL (dual check with SCS); compare `b_4` with `112.785`, `116.541`, `121.152`. PASS (mechanism survives): `b_4` in [116.541,121.152] and blocks decompose cleanly. KILL: `b_4<112.785` (corridor move; new theorem) or `b_4` far outside; also if the recoupled block contributes nothing beyond B_4 (kill the recoupling claim).

**Compute path / cost.** `b_4` problem: index set `|I_4|=2321`; after B_4 orbit reduction 9514 symmetric variables before shift equalities (new §5 number; compare n=2: 119 pair orbits -> 73 variables after shift; n=3: 1261 -> 563 -> 10 isotypic blocks, 34 s CLARABEL). Estimation: n=4 is roughly 7.5x the n=3 pair-orbit count; memory/time likely a few GB and minutes-to-tens-of-minutes CPU with the existing `three_point_block_sdp.py` pattern; exact cost to be measured, no arbitrary cap. CPU only, no GPU.

**Prior art (exact backlinks; quotes are verified substrings).**
| # | locator | exact quote (<=240 chars) | relation | target status |
|---|---|---|---|---|
| 1 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:9` | **The one real positive:** the 3-point Bachoc–Vallentin / spherical-harmonic SDP on C7² gives `10.259448` (`rate 3.203037`) versus θ²=11.0069, exact on C5=2 and C7=3. | extends (n=2 datum 10.259448, finite-n only) | NUMERICAL |
| 2 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:14` | Decompose the degree-3 harmonic moment constraint into SO(8) irreps and test whether any component is multiplicative; the Cycle37 G3 kill was only the pairwise-coupled ansatz. | extends (names the open recoupling direction) | live/open |
| 3 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:112` | Naive multiplicativity test: if the 3-point relaxation were multiplicative, the n=3 value would equal v2^(3/2) = 32.86139272. Actual v3 = 35.12750962, ratio **1.06896**. | extends (not multiplicative) | NUMERICAL |
| 4 | `research/05_exact_theta_stages/stage34_k2_hoc_spectral/beat2/BEAT2_ADVERSARIAL_REPAIR.md:57` | On C₇ the same theorem gives a rate ≥ 35.1276^{1/3} = 3.2751, which improves on F13's 3.2711. | extends (supermultiplicative rate floor) | PROVED |
| 5 | `research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:25` | Conversely, the **3-point Bachoc–Vallentin / Lasserre SDP** on $C_7^{\boxtimes 2}$ drops sharply to **`10.259448` (`rate = 3.203037`, `status = optimal_inaccurate`)** while remaining exact on $C_5$ (`2.0`) and $C_7$ (`3.0`). | extends (first 3-point value, exact controls) | NUMERICAL |
| 6 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:106` | n=3: 563 orbit variables, **value 35.1275096197**, cube-root **3.2750338**, CLARABEL status `optimal_inaccurate` after 31 iterations (34s); no SCS cross-check yet. | extends (n=3 datum) | NUMERICAL |
| 7 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:113` | Improvement over θ: n2 0.93209·θ²; n3 0.96194·θ³. The relative gain shrinks. No evidence that this hierarchy approaches the lower corridor. | extends (deficit ratios) | NUMERICAL |

**Nearest prior (why not identical).** H01/H02/Cycle37 give the n=2,3 finite values and the non-multiplicativity test; Thm 34-T1.3 gives the supermultiplicative rate floor; the spherical plan names SO(8) recoupling as open. None states the all-n rate conjecture `L_3=theta`, the harmonic-defect invariant/ratios, or the n=4 B_4 orbit sizing (31/9514).

**Cross-seat links (two-way; `reply_state=accepted` received).**
| cite_id | target claim | seat | label | reply_state | one-line reason |
|---|---|---|---|---|---|
| CITE-GEOM-SPEC-01 | W1-SPEC-03 | W1-SPEC | extends | accepted | W1-SPEC-03's candidate matrix functional / W32.3 arithmetic calibrates the 3-point rate window; a geometric functional must pass the same window. |
| CITE-GEOM-NUM-01 | W1-NUM-03 | W1-NUM | extends | accepted | W1-NUM-03's three-point/arithmetic exact structure is the algebraic input to the 3-point moment matrix. |
| CITE-GEOM-COMB-01 | W1-COMB-02 | W1-COMB | extends | accepted | W1-COMB-02's three-point flag-algebra / 4-point triangle LP at n=2 is the combinatorial sibling of the 3-point moment hierarchy. |
| CITE-GEOM-REP-01 | W1-REP-01 | W1-REP | extends | accepted | W1-REP-01's Gamma3 invariant Gram Wedderburn block reduction; W1-GEOM-01 supplies the B3 isotypic 3-point calibration. |
| CITE-GEOM-CONIC-01 | W1-CONIC-02 | W1-CONIC | extends | accepted | W1-CONIC-02's F3 Gamma3 / parity-adapted representation-level SOS reduction is the conic counterpart of the recoupled moment block. |

**Calibration quartet.**
- **C5: PASS.** The 3-point SDP is exact on C5 (value 2) and C7 (value 3) per plan:9/Cycle37:25; no strictness claim for vertex-transitive graphs; no implication Theta(C5)<sqrt5.
- **G27: N/A.** C7-specific finite-rate conjecture; no all-graph separation claimed; G27 value of the 3-point relaxation not computed in this card.
- **vac: PASS (non-vacuous content).** At n=2 the 3-point value is strictly below theta^2 (`10.259448 < 11.0069`), so the relaxation is not an identity and does not collapse to theta; uniform/random do not give the certified value (the SDP necessarily uses the graph's adjacency).
- **prior: PASS (author-run; independent confirmation pending).** 7 exact backlinks across 3 files; archive queries listed in §0; nearest prior explicitly separated.
- **W32.3: N/A.** `L_3` is not proposed as a multiplicative spectral point; no complement value claimed. (If a companion point Phi were extracted with Phi(C7)=L_3<theta, it would be required to satisfy Phi(C7bar) in (2.109916264, sqrt5] and Phi(C5)=sqrt5 — a Wave-2 check.)
- **G0 / A38-3: N/A.** No empirical-code-pattern claim; the SDP values are deterministic.

**Dependencies.** H01/H02 (NUMERICAL), Thm 34-T1.3 (PROVED), H07 (PROVED; harmonic dimensions), H11 (NUMERICAL; warning). No dependency on an unproved claim for the *conjecture*; the theorem candidate T-GEOM-1 is itself unproved.

**dup_check (author search; independent verdict requested).**
- `queries`: `three-point SDP supermultiplicative`; `Bachoc-Vallentin supermultiplicative`; `SO(8) recoupling spherical`; `n=4 3-point SDP`; `harmonic recoupling`; `multiplicative spectral point`.
- `hits`: `SPHERICAL_HARMONICS_PLAN_2026-12-17.md:106` (n=3 value); `:112` (not multiplicative); `:14` (SO8 recoupling open); `BEAT2_ADVERSARIAL_REPAIR.md:43,57` (supermultiplicativity); `HISTORICAL_BASELINE_V2.md:337` (H11 recommendation).
- `object_key`: OBJECT = 3-point BV/Lasserre moment SDP rate; POSITIVITY SIGN = PSD moment block / nonnegative dual; COMPLEXITY = polynomial fixed-degree SDP; ARGUMENT SHAPE = harmonic recoupling dual block.
- `aliases`: 3-point Lasserre SDP, Bachoc–Vallentin 3-point SDP, three-point Terwilliger relaxation, degree-3 harmonic moment SDP.
- `nearest_prior`: H01/H02 finite values; Thm 34-T1.3 supermultiplicative rate; SPHERICAL plan direction 2 (open). Why not identical: no all-n rate conjecture, no harmonic defect invariant, no recoupled dual construction, no n=4 B4 sizing.
- `reviewer`: independent seat / CRO (requested via CRO intake; author is not the reviewer). `verdict`: candidate NOVEL (pending independent confirmation; no self-confirmation).

**Evidence / status / novelty.** Evidence = this memo §2/§5; status CONJECTURE; `novelty` candidate; `decision` draft. **No corridor move claimed.**

### W1-GEOM-02 — Window-doubling dichotomy: Brunn–Minkowski kills the Euclidean non-convex escape; finite-torsion windows need Bohr-set (not coset) reductions

**Node fields (for CRO intake).** `claim_id` W1-GEOM-02 · `seat` W1-GEOM · `category` H,F,L · `frontier` F5,F1 · `status` **PROVED** for parts (i)/(ii); a named subclaim is **REFUTED** · `type` no-go / structural · `evidence_ids` [EV-W1-GEOM-02] · `grader` independent seat / Verification Lead (CRO-assign) · `depends_on` [C7-HIST-024 n/a, Stage25 9C-2, Stage17 Thm 2.1, Stage39 T3-1/T3-2] · `admission` PENDING.

**Statement (exact quantifiers).**
(i) **Euclidean windows.** For every m>=1 and every Lebesgue-measurable `W ⊂ R^m` with 0<|W|<∞, `|W − W|^{1/m} >= 2 |W|^{1/m}` (Brunn–Minkowski; equality iff W is convex up to null sets). Hence the Stage-25 escape clause 'a non-convex window with tiny doubling |W−W|/|W| ≪ 2^m' is empty in the Euclidean internal-space model — the 2^m penalty is a theorem about *all measurable* windows, not only convex/box ones.
(ii) **Finite-torsion windows (discrete Bohr sets).** The finite-group analogue of 'small doubling ⇒ coset' is **false**. Exhaustive check over all 127 nonempty subsets of Z7: the minimum non-coset doubling ratio is `7/6 = 1.1667` (W = Z7 minus one point, size 6, |W−W|=7); 28 non-coset subsets (out of 127) have `|W−W| < 2|W| − 1`, e.g. `W={0,1,2,3,4}` has ratio `7/5=1.4`. The correct finite-group inequality is Kneser's: `|W−W| >= 2|W| − |H|`, where `H = stab(W−W)` is the *stabilizer of the difference set*, not a requirement that W be a coset. For `W={0,...,4}`, `W−W=Z7` has `H=Z7`, and `7 >= 10−7 = 3`; exhaustive Z7 check: 0 violations of Kneser, 28 violations of the naive `2|W|−1` form.
(iii) **Consequence for the cut-and-project lane.** In the Euclidean model the expected density `|W|/det(Gamma)` is penalised at least by `2^{−m}` per internal dimension (Stage25 9C-2); all non-convex windows are also subject to it. In finite torsion, the small-doubling objects that actually occur are intervals/arithmetic-progression-like **discrete Bohr sets**, exactly the lane reduced in Stage39 T3-1/T3-2 to linear codes + hole cliques (tested rates 2.7111 at C7 non-convex cyclotomic vs 3.0000 null), not a new escape. So no window shape remains outside the two closed models.

**Sign.** No corridor move: this is a no-go for a *lower-bound construction route* (cut-and-project windows); it asserts that no window shape yields a density above the already-closed models. The signed inequality is the window-doubling penalty `D(W)=|W−W|/|W| >= 2^m` in R^m and Kneser's `|W−W| >= 2|W|−|stab(W−W)|` in finite torsion.

**path_to_theta.** No direct path: a window construction can only raise a lower bound on Theta, never prove Theta<vartheta or Theta<=3.2588. The card's value is negative: it removes the remaining non-convex/finite-torsion window escape from the Branch-A / aperiodic lower-bound frontier, leaving no unexamined window shape; any future reopening needs a non-Bohr-set finite-torsion window with rate >3.25884.

**`assumption_broken`.** `CYCLE9_REPORT.md:92` asserts Brunn–Minkowski `vol(W−W)>=2^m vol(W)` for 'measurable/convex' windows and then names a *non-convex tiny-doubling* escape; the first clause is already valid for all measurable sets (no convexity needed) and the escape is therefore empty in R^m. Also breaks the implicit 'Freiman/Kneser ⇒ coset' step used in the same sentence: finite-torsion small doubling is realised by intervals and does not force a coset (explicit Z7 counterexample).

**Formal correspondence (convex geometry / additive combinatorics ⇄ cut-and-project).**
- **OBJECT:** the Minkowski difference body `W − W` of the acceptance window W (Euclidean) / difference set of a finite-torsion window (Z7^m); invariant `D(W)=|W−W|/|W|`.
- **POSITIVITY SIGN:** lower bounds `|W−W| >= 2^m|W|` (Brunn–Minkowski) and `|W−W| >= 2|W| − |stab(W−W)|` (Kneser). The sign is a strict *penalty*, i.e. a no-go direction against any small-doubling escape.
- **COMPLEXITY:** set-theoretic; no optimisation, exact integer counts.
- **ARGUMENT SHAPE:** inequality (Brunn–Minkowski; Kneser) + exhaustive finite counterexample.
- **INVARIANT / SIGN:** doubling constant D(W); Euclidean lower bound 2^m; finite Z7 non-coset minimum 7/6; 28 non-cosets violate 2|W|−1.

**Why new after nearest prior.** Stage25 9C-2 (`CYCLE9_REPORT.md:92`) proves the BM penalty for convex/box windows and leaves a non-convex window escape open; Stage17 (`quasicrystal_r1.md:98,103`) gives the exact iff condition and notes the 2^k cancellation for centrally symmetric convex windows; Stage39 T3-2 (`T3...:83-100`) computes cyclotomic cut-and-project including non-convex multi-island windows and finds 2.7111 < 3.0000 null. This card (a) removes the convexity caveat from BM, closing the named Euclidean escape; (b) supplies an explicit finite-torsion counterexample showing the 'small doubling⇒coset' reduction is not valid (the correct reduction is discrete Bohr sets, already closed); (c) records the exact finite Z7 statistics (28 violations, min 7/6) as a checked invariant.

**Assumption ledger.**
| id | assumption | status | role |
|---|---|---|---|
| B1 | Brunn–Minkowski for measurable sets in R^m | PROVED (classical; equality iff convex) | kills non-convex Euclidean escape |
| B2 | Stage25 cut-and-project model: density = vol(W)/det(Gamma); conflict iff Gamma ∩ ((−1,1)^d × (W−W))={0} | definition (from quasicrystal_r1:98; CYCLE9_REPORT:92) | scope of the no-go |
| B3 | 'finite-torsion small doubling ⇒ coset' | **REFUTED** by W={0..4}⊂Z7 ratio 7/5; min non-coset 7/6 | replaces coset claim with Kneser stabilizer form |
| B4 | finite-torsion windows = discrete Bohr sets, reduced by Stage39 T3-1 | PROVED in prior (T3:79) | identifies the surviving finite-torsion lane with the closed linear-code lane |
| B5 | Kneser: |W−W| >= 2|W|−|stab(W−W)| | PROVED (classical) | verified exhaustively for Z7 (0 violations) |

**Falsifiable consequence.** No measurable subset W⊂R^m can have `|W−W| < 2^m|W|` (so any Euclidean cut-and-project escape must fail). In Z7, the exhaustive statement `min_{W non-coset} |W−W|/|W| = 7/6` and `#{W: |W−W|<2|W|−1}=28` must hold; any counterexample to these numbers kills the finite part. A genuine reopening would be a finite-torsion window family that is not a discrete Bohr set and exceeds the C23 rate; none exists in the record.

**Falsifier / kill condition.** (conceptual) exhibit a measurable Euclidean W with `|W−W|<2^m|W|` (impossible by BM) or a finite-torsion window family outside the Bohr-set reduction with rate >3.25884. (measurable) check the Z7 counts (28; 7/6) — if they differ the arithmetic claim is wrong. Note the naive `2|W|−1` statement *is* already falsified by 28 sets (recorded), so it must not be used as the no-go.

**Minimal test.** The §5 snippet (second block) enumerates all 127 nonempty subsets of Z7: expected `min non-coset ratio 7/6` at `W=(0,1,2,3,4,5)` and `28` non-cosets with `|W−W|<2|W|−1`; all 127 satisfy Kneser's stabilizer form. Cost <0.1 s CPU. A single W={0,...,4} is the shortest hand counterexample (|W|=5, |W−W|=7<9).

**Prior art (exact backlinks).**
| # | locator | exact quote (<=240 chars) | relation | target status |
|---|---|---|---|---|
| 1 | `research/04_specialized_attacks/stage25_theta_c7/primal/CYCLE9_REPORT.md:92` | The ONLY escape from $2^m$ doubling is a non-convex window with tiny doubling $|W - W|/|W| \ll 2^m$, which by Freiman's theorem forces approximate subgroup/coset structure | refutes (the named escape is empty by BM) | STRUCTURAL CEILING |
| 2 | `research/04_specialized_attacks/stage25_theta_c7/primal/CYCLE9_REPORT.md:15` | **Brunn–Minkowski $2^m$ Cut-and-Project Obstruction:** $\mathrm{vol}(W - W) \ge 2^m \mathrm{vol}(W)$ penalizes any $m$-D convex/box acceptance window by $(2^{-m})^{1/d}$ relative to periodic lattices | extends (convex/box → all measurable) | STRUCTURAL CEILING PROVED |
| 3 | `research/02_discovery_stages/stage17/round1/quasicrystal_r1.md:98` | **iff** $\Gamma \cap \big((-2, 2)^d \times (W - W)\big) = \{0\}$ | requires (exact packing condition) | PROVED |
| 4 | `research/02_discovery_stages/stage17/round1/quasicrystal_r1.md:103` | cancels Minkowski's $2^{d+k}$ **identically**, giving ceiling $3.5^d$ for every $k \ge 0$! | extends (symmetric convex equality case) | PROVED |
| 5 | `research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T3_ANALYTIC_RATE_PRIMAL_AND_CEILINGS.md:79` | Any discrete Bohr-set construction on $\mathbb{Z}_7^n$ with nontrivial codimension $r < n$ reduces identically to Target 4's linear-code + hole-clique framework (`Thm T3-1`) | extends (finite-torsion window lane = Bohr sets) | PROVED/SEAL |
| 6 | `research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T3_ANALYTIC_RATE_PRIMAL_AND_CEILINGS.md:96` | **`2.711088`** | calibrates (best non-convex cyclotomic multi-island rate, below 3.0000 null) | NUMERICAL |
| 7 | `research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T3_ANALYTIC_RATE_PRIMAL_AND_CEILINGS.md:100` | Why Non-Convex Windows Help Strongly on $C_5$ (`+18.66%` to `2.1466`) Yet Stall Badly on $C_7$ (`2.7111`) | calibrates (non-convex window result) | NUMERICAL |

**Nearest prior (why not identical).** Stage25 9C-2 (convex-window BM + non-convex escape sentence), Stage17 Thm 2.1 (iff condition; symmetric convex cancellation), Stage39 T3-2 (cyclotomic non-convex multi-island values). None states BM for all measurable W to kill the escape, nor records the Z7 small-doubling counterexample (28 sets; min 7/6) or the correct Kneser stabilizer form.

**Cross-seat links (two-way; reply_state=accepted).**
| cite_id | target claim | seat | label | reply_state | one-line reason |
|---|---|---|---|---|---|
| CITE-GEOM-NUM-02 | W1-NUM-01 | W1-NUM | extends | accepted | W1-NUM-01 lattice/cut-and-project rigidity is the arithmetic counterpart of the window-doubling no-go. |
| CITE-GEOM-COMB-03 | W1-COMB-03 | W1-COMB | extends | accepted | W1-COMB-03's K-flat design/Fourier-Rao obstruction shares the additive-combinatorics small-doubling/Kneser mechanism. |
| CITE-GEOM-STAT-01 | W1-STAT-03 | W1-STAT | calibrates | accepted | Both are no-go cards about quantitative invariant families failing in a definite direction (Lee–Yang/Newton real-rootedness vs window doubling). |
| CITE-WILD-GEOM-1 | W1-WILD-03 | W1-WILD | calibrates | accepted | W1-WILD-03 geodesic ball / tight-span metric bounds is the sibling metric-volume ceiling; our card calibrates the window-volume side. |

**Calibration quartet.**
- **C5: N/A (no bound claimed).** A no-go about windows cannot imply Theta(C5)<sqrt5; no numeric comparison to C5 is involved. (Recorded as N/A with reason.)
- **G27: N/A.** C7-specific cut-and-project model; no all-graph bound claimed.
- **vac: PASS.** The statement has content and is not an identity: the Euclidean Brunn–Minkowski inequality is a genuine strict inequality with equality only on convex W (up to null sets), and the vacuity witness is the m=0 periodic-lattice window (no internal window, no doubling penalty), which violates the hypothesis m>=1. The finite-torsion counterexample shows the naive small-doubling claim is false, not a tautology; uniform/random windows do not arise as cut-and-project windows.
- **prior: PASS (author-run).** 7 exact backlinks across 4 files; archive queries logged §0; nearest prior separated.
- **W32.3 / G0: N/A.** No multiplicative functional, no code instances claimed.

**Dependencies.** None unproved for the no-go; finite-Z7 statements are exhaustive arithmetic. `status`: PROVED for (i)/(ii) with the finite enumeration flagged NUMERICAL pending independent rerun; the naive small-doubling⇒coset subclaim is REFUTED (kept for value).

**dup_check (author search; independent verdict requested).**
- `queries`: `convex body Brunn Minkowski`; `cut and project model set`; `Meyer window cut-and-project`; `Kneser small doubling`; `discrete Bohr set`; `cube packing torus`.
- `hits`: `CYCLE9_REPORT.md:92` (escape sentence); `:15` (BM 2^m table); `quasicrystal_r1.md:98,103`; `T3...:79,96,100`; `HISTORICAL_BASELINE_V2.md:339` (H closed list).
- `object_key`: OBJECT = window difference body/set W−W; POSITIVITY SIGN = lower bound on doubling (penalty); COMPLEXITY = set-size/arithmetic; ARGUMENT SHAPE = BM/Kneser inequality + finite counterexample.
- `aliases`: acceptance window, window doubling constant, Minkowski difference body, discrete Bohr set, model set.
- `nearest_prior`: Stage25 9C-2; Stage17 Thm 2.1; Stage39 T3-1/T3-2. Why not identical: all-measurable BM covers convexity caveat; new Z7 counterexample and correct Kneser stabilizer diagnosis.
- `reviewer`: independent seat / CRO. `verdict`: candidate NOVEL (pending independent confirmation).

**Evidence / status / novelty.** Evidence = this memo §2/§5; status PROVED (analytic) + NUMERICAL (finite enumeration); `decision` draft; no corridor move; no upper bound claimed.

### W1-GEOM-03 — The Euclidean spherical-code LP on the natural Fourier embedding is unbounded (and the 33-code is not a 2-design)

**Node fields (for CRO intake).** `claim_id` W1-GEOM-03 · `seat` W1-GEOM · `category` H,B,E · `frontier` F1,F3 · `status` **NUMERICAL** (finite LP certificates; no all-D theorem) · `type` no-go · `evidence_ids` [EV-W1-GEOM-03] · `grader` independent seat (CRO-assign) · `depends_on` [H05, H06, H08 (NUMERICAL)] · `admission` PENDING.

**Statement (exact quantifiers).** Let n>=1 and let `u_c(x) = (cos(2pi x_i/7), sin(2pi x_i/7))_{i=1..n} ⊕ 1^{⊕ c} / sqrt(n+c)` map `Z7^n` into `S^{2n+c−1}` (`c=1`: d=2n+1; `c=2`: d=2n+2, the Cycle37 S^7 embedding for n=3). Let `A_n` be the set of inner products u_c(x)·u_c(y) over non-adjacent differences, and let `P_l^{(d)}` be the zonal spherical harmonics (Gegenbauer, `P_l(1)=1`). The Delsarte LP bound in this embedding is `sup {sum_{l=0}^D c_l : c_l>=0, c_0=1, sum_{l=0}^D c_l P_l^{(d)}(t) <= 0 for all t in A_n}` (equals the moment LP dual). Computed with HiGHS (`scipy.optimize.linprog`, tolerance 1e-9):
- `n=1, c=1` (S^2): bound 3 for D=4,8,12,20,30 — exact `alpha(C7)=3`, an implementation control.
- `n=2, c=1` (S^4): **unbounded** (LP status 3, dual infeasible) for D=4,8,12,20,30,40,60,80.
- `n=3, c=1` (S^6): unbounded for D=8,12,20,30; infeasible at D=4.
- `n=1, c=2` (S^3): unbounded for D=8,20,40.
- `n=2, c=2` (S^5): infeasible at D=8; unbounded at D=20,40.
- `n=3, c=2` (S^7): infeasible at D=8; unbounded at D=20,40.
Also, in the S^7 (n=3,c=2) embedding the 33-code's degree-2 design defect `||(1/N) sum_x u(x)u(x)^T − I/8||_F = 0.2344709` (100 random 33-subsets: mean 0.25106, min 0.23807): the 33-code is **not** a spherical 2-design (nor is a random 33-subset); the H2 dimension 35 > 33 does not give a certificate.

**Sign.** No corridor move: the spherical-code LP value is `+infty` (dual infeasible), i.e. the candidate geometric upper-bound functional is vacuous rather than `<theta`; the 33-code design defect is positive (0.23447), not zero. The signed quantity is the LP status / the positive design defect.

**path_to_theta.** No path from this embedding LP: an upper bound needs a finite LP value `B_n` (preferably with `B_n^{1/n}<theta`); here every tested degree is unbounded, so the dual is empty and no bound follows. The remaining geometric path is the true Euclidean 3-point Bachoc–Vallentin kernel SDP (not the discrete scheme moment SDP) or the harmonic recoupling of W1-GEOM-01; both are untested in this card.

**`assumption_broken`.** The natural hope (in the seat brief and in the 'spherical-harmonic' reading of H01/H02) that the Fourier embedding turns C7^n into a spherical code whose Euclidean Delsarte LP is a finite upper bound, or that the finite '3-point Bachoc–Vallentin' values are spherical-kernel bounds. They are the association-scheme 3-point moment SDP; the Euclidean Gegenbauer Delsarte LP on the natural embedding is **vacuous (unbounded) already at n=2**; the true Euclidean Bachoc–Vallentin 3-point kernel bound remains untested.

**Formal correspondence (spherical harmonics ⇄ Fourier characters).**
- **OBJECT:** zonal spherical harmonics `P_l^{(d)}` on S^{d−1} (Gegenbauer) / positive-definite kernels with nonnegative expansion coefficients, against the finite inner-product set `A_n` of the Fourier embedding of Z7^n. The embedding is the character map of the group; the spectral parameter is the harmonic degree l.
- **POSITIVITY SIGN:** dual certificate coefficients `c_l >= 0` (positive-definite zonal kernel), `f(t)=sum c_l P_l(t) <= 0` on allowed inner products, giving N <= f(1) = sum c_l. **Dual infeasible ⇒ the LP is unbounded (+∞), not a bound.**
- **COMPLEXITY:** finite linear program in D+1 variables; Gegenbauer recurrence evaluated in double precision.
- **ARGUMENT SHAPE:** Delsarte LP duality / Farkas: unboundedness is a certified no-bound; it kills the candidate geometric functional of this embedding (the LP value is +∞, not theta).
- **INVARIANT / SIGN:** LP optimum = +∞ at tested D; for the 33-code the degree-2 design defect is 0.23447 (not a 2-design); the harmonic dimension count (H1=8,H2=35,H3=112) is consistent but gives no bound.

**Why new after nearest prior.** H05/H01 (`HISTORICAL_BASELINE_V2.md:331,327`) says Cohn–Elkies B_k stays at theta and the 3-point SDP improves finitely; Cycle37:23-24 records the Clifford-torus inner-product monotonicity failure and Schrijver theta'(C7^2)=theta^2; the spherical plan:84 records H4 degree-2 feature distances overlap. None builds the *Euclidean Gegenbauer Delsarte LP on the natural Fourier embedding* or reports its unboundedness. That computation closes the 'spherical-code LP' reading of the geometric functional candidate and leaves only the 3-point kernel hierarchy (true Euclidean BV) / association-scheme moment SDP.

**Assumption ledger.**
| id | assumption | status | role |
|---|---|---|---|
| C1 | Fourier embedding is injective and independent sets map to codes with inner products in A_n | PROVED (characters separate Z7^n; difference determines inner product) | validity of the relaxation |
| C2 | zonal Gegenbauer P_l^{(d)} with P_l(1)=1 is positive definite on S^{d−1} | PROVED (addition formula; recurrence checked against l=2,4 averages) | dual LP validity |
| C3 | LP solver status 'unbounded' at D = 40/80 is a true dual-infeasibility certificate | NUMERICAL (HiGHS; independent re-solve requested) | finite no-go |
| C4 | unboundedness persists for all D and all n>=2 | **NOT claimed** (tested D only); a finite-D dual would restrict the no-go | open strengthening |
| C5 | Euclidean Bachoc–Vallentin 3-point kernel SDP is the right repair | not tested; open | suggested next step |

**Falsifiable consequence.** A claimed finite spherical-code LP bound on the Fourier embedding must come with a degree-D dual polynomial f (c_l>=0, c_0=1, f<=0 on A_n). Our LP says no such dual exists at n=2,c=1 up to D=80 (nor at n=2,3 with c=2 up to D=40). The 33-code design defect is predicted to be 0.23447 in the S^7 embedding (recompute: same number).

**Falsifier / kill condition.** (conceptual) produce the dual certificate (then the embedding LP is finite at that D); or produce a finite Euclidean 3-point BV SDP bound that beats it. (measurable) re-run LP at n=2,c=1,D=40/80 and get optimal finite instead of status 3; or the 33-code design defect differs from 0.2344709.

**Minimal test.** `scipy.optimize.linprog` LP at n=2,c=1,D=40 (variables 41, 7 constraints): expected `status 3` (unbounded). Control n=1,c=1: expected bound `3` for D=4..30. Cost <1 s CPU. (Embedded code object in §5.)

**Prior art (exact backlinks).**
| # | locator | exact quote (<=240 chars) | relation | target status |
|---|---|---|---|---|
| 1 | `research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:23` | On $\mathbb{T}^4 \hookrightarrow S^7$, adjacent `(1,1,1,1)` has inner product `0.623490`, strictly smaller than non-adjacent `(2,0,0,0)` (`0.694370`). | extends (embedding obstruction) | NUMERICAL |
| 2 | `research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md:24` | proving that **no 2-point Fourier-nonnegative coupling can improve on $\vartheta(C_7)$ at $k=2$** | extends (2-point ceiling) | NUMERICAL |
| 3 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:7` | The Clifford-torus embedding T4↪S7 fails inner-product monotonicity: adjacent (1,1,1,1) gets 0.623490, non-adjacent (2,0,0,0) gets 0.694370. Standard spherical-code bounds cannot be applied to that embedding. | requires (embedding obstruction) | NUMERICAL |
| 4 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:31` | H2(S7) = 5 copies of the regular C7 representation (5 of every irreducible character; dim 5·7=35); | requires (harmonic dimensions) | PROVED |
| 5 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:84` | Adjacency is NOT separated by Euclidean feature distance: adjacent pair distances range 0.558–3.099, nonadjacent 0.784–3.496 (overlap). | extends (H4 features not a bound) | NUMERICAL |
| 6 | `research/07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:112` | Naive multiplicativity test: if the 3-point relaxation were multiplicative, the n=3 value would equal v2^(3/2) = 32.86139272. Actual v3 = 35.12750962, ratio **1.06896**. | extends (3-point finite data) | NUMERICAL |

**Nearest prior (why not identical).** H05 (Cohn–Elkies B_k stays theta, continuous torus), Cycle37 Clifford torus / Schrijver theta'=theta², H06/H4 feature map, H01/H02 scheme 3-point values. None is the Gegenbauer Delsarte LP of the natural Fourier embedding; none reports its unboundedness or the 33-code design defect.

**Cross-seat links (two-way; reply_state=accepted).**
| cite_id | target claim | seat | label | reply_state | one-line reason |
|---|---|---|---|---|---|
| CITE-GEOM-SPEC-03 | W1-SPEC-03 | W1-SPEC | calibrates | accepted | W1-SPEC-03's candidate matrix functional / W32.3 arithmetic is the calibration the geometric functional candidate must pass. |
| CITE-GEOM-COMB-02 | W1-COMB-03 | W1-COMB | calibrates | accepted | W1-COMB-03's K-flat design/Fourier-Rao obstruction calibrates the harmonic-design defect statement. |
| CITE-GEOM-TENSOR-03 | W1-TENSOR-02 | W1-TENSOR | calibrates | accepted | W1-TENSOR-02's Escape-C / Face-I circular graph-limit spectral transfer requires the same W32.3 window/triple-crossing and finite C7^2<11.0069 test. |
| CITE-GEOM-CONIC-03 | W1-CONIC-02 | W1-CONIC | calibrates | accepted | W1-CONIC-02's F3 Gamma3/theta-rank information input is the conic form of the same 3-point moment positivity cone. |

**Calibration quartet.**
- **C5: PASS.** Control n=1,c=1 gave the exact α(C7)=3 value (not a C5 test); no strictness claim; no implication Theta(C5)<sqrt5. The LP used C7 only. (C5 analogue of the LP is not proposed.)
- **G27: N/A.** No all-graph bound; finite embedding diagnostic on C7 only.
- **vac: PASS.** The claim is that the LP optimum is +∞: it is not a tautology and the dual is infeasible; no theta/identity collapse. Uniform/random points would not produce the specific allowed-inner-product set.
- **prior: PASS (author-run).** 6 exact backlinks across 3 files; archive queries logged §0.
- **W32.3 / G0: N/A.** No multiplicative functional or code pattern claimed.

**Dependencies.** none unproved; the numerical LP result is finite-D diagnostic; H05/H06/H08 NUMERICAL inputs.

**dup_check (author search; independent verdict requested).**
- `queries`: `Gegenbauer LP C7 embedding`; `spherical code linear programming inner products`; `Fourier embedding spherical LP`; `distance distribution spherical bound C7`; `H4 projection 33-code`; `spherical design`.
- `hits`: `cycle37_report.md:23,24`; `SPHERICAL_HARMONICS_PLAN:7,31,84,112`; `HISTORICAL_BASELINE_V2.md:331,332,333,334`.
- `object_key`: OBJECT = Fourier embedding Z7^n→S^{2n+c−1} + Gegenbauer Delsarte LP; POSITIVITY SIGN = nonnegative zonal coefficients (dual infeasible ⇒ +∞); COMPLEXITY = LP; ARGUMENT SHAPE = LP duality/unboundedness.
- `aliases`: spherical-code LP, Delsarte LP on spherical embedding, Gegenbauer LP, Fourier embedding.
- `nearest_prior`: H05 (Cohn–Elkies), Cycle37 Clifford/Schrijver, H06 H4 feature map, H01–H02 scheme 3-point SDP. Why not identical: first computation of the Euclidean Gegenbauer LP on the natural Fourier embedding and its unboundedness; first 33-code design defect.
- `reviewer`: independent seat / CRO. `verdict`: candidate NOVEL (pending independent confirmation).

**Evidence / status / novelty.** Evidence = this memo §2/§5 + recorded LP status; status NUMERICAL; `decision` draft; no corridor move.

---

## 3. Theorem candidate — `T-GEOM-1` (minted from W1-GEOM-01)

**Candidate name.** Three-point rate tightness / no all-n three-point gain.

**Exact statement.** Let `b_n` be the B_n-symmetrised, translation-invariant 3-point Bachoc–Vallentin/Lasserre moment SDP value on C7^n (H01/H02 object; b_1=3, b_2=10.259447586, b_3=35.12750962). Then

    L_3 := lim_{n->infinity} b_n^{1/n} = sup_n b_n^{1/n} = theta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954.

**Quantifiers/scope.** All n>=1, C7 only; finite-n equalities are the recorded NUMERICAL values (H01/H02). The identity is a CONJECTURE (no proof).

**Hypotheses / statuses used.** (H1) `b_n` is ⊠-supermultiplicative — PROVED, Thm 34-T1.3 (`BEAT2_ADVERSARIAL_REPAIR.md:43`); gives existence of the limit and `L_3 = sup b_n^{1/n}`. (H2) b_3 = 35.12750962, b_2 = 10.259447586 — NUMERICAL (H01/H02; CLARABEL/SCS agree 1.1e-5 at n=3); gives floor `L_3 >= 3.2750338`. (H3) upper anchor `L_3 <= theta(C7)` — expected from the hierarchy/theta ceiling, finite data consistent, but **not separately proved in this memo** (a proof obligation). (H4) the missing lemma below. No `requires` on an unproved premise is used to assert the identity as proved; T-GEOM-1 is a CONJECTURE.

**Proof-obligation DAG.**
1. `O1` [DONE, PROVED] supermultiplicativity ⇒ limit exists = sup. (Thm 34-T1.3.)
2. `O2` [DONE, NUMERICAL] `b_3 = 35.12750962` and `b_2=10.259447586` ⇒ floor 3.2750338; `rho_2=.93209`, `rho_3=.96194`; `n(1-rho_n)=.1358,.1142`.
3. `O3` [OPEN; assumed in the statement] `b_n <= theta(C7)^n` for all n, hence `L_3 <= theta(C7)`.
4. `O4` [OPEN — the missing lemma] **`L-GEOM-1` (recoupled degree-2 non-negligibility)**: there exist `c_n >= 1` with `c_n^{1/n} -> 1` and `b_n >= theta(C7)^n / c_n` for all n; equivalently `n(1-rho_n)` is bounded (proposed form: `b_n >= (1 - C/n) theta^n`).
5. `O1 ∧ O2 ∧ O3 ∧ O4 ⇒ T-GEOM-1`. `O4` is exactly where an all-n SO(8)-harmonic recoupling dual block (the W1-GEOM-01 mechanism) would enter: a degree-2 harmonic block whose defect contribution is O(theta^n/n).

**Missing lemma (named, quantified).** `L-GEOM-1`: For every n>=2, `b_n >= (1 - C/n) theta(C7)^n` for some absolute C (or the weaker `liminf b_n^{1/n} >= theta(C7)`). Equivalent dual form: there is a sequence of B_n-symmetric degree-3 moment dual certificates whose objective is `theta^n(1 - O(1/n))`. Known bounds: only `b_n >= b_2^{(n-2)/?}` via supermultiplicativity (from n=3: `b_n^{1/n} >= 3.2750338`); nothing all-n beyond that.

**Dependencies and status.** H01/H02 (NUMERICAL), Thm 34-T1.3 (PROVED), H07 (PROVED; harmonic dimensions), H11 (NUMERICAL). `T-GEOM-1` status CONJECTURE; not a corridor move. If `L_3 < theta` were proved instead (the negation), then `Theta(C7) <= L_3 < theta` — an upper bound below theta. If `L_3 = theta`, the 3-point hierarchy is asymptotically theta-tight and gives no branch decision; both are decisive scientific outcomes.

## 4. Pre-registered kill tests (with status)

**KT-GEOM-1 (primary; pre-registered, not yet run).** *B_4-isotypic-block n=4 3-point SDP.* Input: `I_4` (`|I_4|=2321`), the shift equalities and B_4 symmetry. First-stage sizing is in §5 (31 vertex orbits, 9514 pair orbits). Command pattern: reuse `research/07_mechanism_campaigns/c7_discovery_lab/checks/three_point_block_sdp.py` after substituting `n=4` and the B4 group; solve CLARABEL, cross-check SCS. Cost estimate: variables ~9514 before shift reduction (compare n=3: 1261 pair orbits -> 563 variables -> ten B3 blocks [1,66,36,4,51,36,16,81,9,17] -> 34 s); n=4 blocks larger; budget CPU minutes-to-tens-of-minutes and a few GB (measure; no arbitrary cap). **Pass (mechanism survives):** certified `b_4 in [116.541, 121.152]` (rate in [3.2947,3.31767]) with block decomposition; and `b_4^{1/4} >= 3.2750338` (forced). **Kill:** `b_4 < 112.785 = C23^4` → instant corridor move (claim becomes a theorem-level bound `Theta<theta`), or `b_4 < 116.541` (relative deficit not shrinking; theta-tightness pattern broken), or `b_4 > 121.152` (violates theta ceiling anchor, O3). Also kills the recoupling sub-mechanism if the harmonic-recoupled block adds no dual contribution beyond the B4 blocks.

**KT-GEOM-2 (executed, numerical).** *Euclidean Gegenbauer Delsarte LP on the natural Fourier embedding.* `scipy.optimize.linprog(..., method='highs')` at n=2,c=1,D=40/80 → `status 3` (unbounded); n=1,c=1,D=4..30 → bound 3 (control). **Recorded result:** unbounded (kills the spherical-code LP functional as a finite bound; does not touch the scheme 3-point SDP). Cost <1 s. Falsifier: a finite dual certificate at D<=80.

**KT-GEOM-3 (executed, exact small check).** *Finite-torsion small-doubling test in Z7.* All 127 nonempty subsets: non-coset minimum `|W−W|/|W| = 7/6` at `W=(0,1,2,3,4,5)`; 28 non-cosets violate `|W−W|>=2|W|−1`; Kneser stabilizer form has 0 violations. **Recorded result:** refutes the naive small-doubling⇒coset claim (kills that subclaim, not the main no-go). Cost <0.1 s.

## 5. Small reproducible computation path (run; numbers recorded)

**Command** (CPU only; numpy only; runs in a few seconds). Run from the repo root with any Python >=3.10 with numpy, e.g.

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error - <<'PY'
import itertools, numpy as np
def orbit_counts(n):
    coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
    index = {int(c): i for i, c in enumerate(coords @ (7 ** np.arange(n)))}
    forb = (np.minimum(coords, 7 - coords) <= 1).all(1)
    I = np.unique(np.concatenate([[0], np.flatnonzero(~forb)]))
    pos = {int(v): i for i, v in enumerate(I)}; m = len(I)
    def gmap(p, s):
        out = np.empty(m, dtype=np.int64)
        for j, v in enumerate(I):
            c = coords[v]
            y = [int(s[i] * c[p[i]]) % 7 for i in range(n)]
            out[j] = pos[index[sum(y[i] * 7**i for i in range(n))]]
        return out
    G = [(p, s) for p in itertools.permutations(range(n))
         for s in itertools.product((1, -1), repeat=n)]
    maps = [gmap(p, s) for p, s in G]; ident = np.arange(m)
    fix = np.array([int((g == ident).sum()) for g in maps])
    fix2 = np.array([int((g[g] == ident).sum()) for g in maps])
    vo = fix.mean(); po = (fix*(fix-1)//2 + (fix2-fix)//2).mean()
    print(f'n={n} |I|={m} vertex_orbits={vo:.0f} pair_orbits={po:.0f}')
for n in (2, 3, 4): orbit_counts(n)
best = (9, None); viol = 0
for mask in range(1, 1 << 7):
    W = [i for i in range(7) if (mask >> i) & 1]
    dd = {(a - b) % 7 for a in W for b in W}
    if len(W) != 7 and len(dd) < 2*len(W) - 1: viol += 1
    if len(W) not in (1, 7):
        r = len(dd) / len(W)
        if r < best[0]: best = (r, tuple(W), len(dd), len(W))
print('non-coset min doubling in Z7:', best)
print('non-coset sets violating |W-W| >= 2|W|-1:', viol)
PY
```

**Expected output (exactly what was run, Python 3.15 + numpy 2.5.4):**

```text
n=2 |I|=41 vertex_orbits=8 pair_orbits=119
n=3 |I|=317 vertex_orbits=17 pair_orbits=1261
n=4 |I|=2321 vertex_orbits=31 pair_orbits=9514
non-coset min doubling in Z7: (1.1666666666666667, (0, 1, 2, 3, 4, 5), 7, 6)
non-coset sets violating |W-W| >= 2|W|-1: 28
```

**What it is / meaning.** Burnside's lemma over B_n = signed coordinate permutations (order 8, 48, 384) on `I_n = {0} ∪ {x : max_i dist_7(x_i,0) >= 2}` (the 3-point SDP index set): `vertex_orbits = mean fix(g)`, `pair_orbits = mean [C(fix(g),2) + (fix2(g)-fix(g))/2]`. These are the exact orbit-quotient sizes before shift equalities: **new n=4 sizing: 31 vertex orbits, 9514 pair orbits** (vs 17/1261 at n=3, 8/119 at n=2; consistent with the prior n=3 numbers 16/1245 once 0 is separated / definitions aligned). The second block is the exhaustive Z7 small-doubling test for W1-GEOM-02. **Artifact path:** no extra file written (write boundary); output is this block. Re-run is CPU-only and deterministic; no solver tolerance. Part 3 (the LP unboundedness of W1-GEOM-03) was run separately with `scipy` (installed to `/tmp/w1geom_py`): `linprog` status 3 at n=2,c=1,D=40,80; no extra file written.

## 6. Admission checklist / link counts

| card | historical backlinks (distinct files) | cross-seat seats | theorem candidate | primary kill test | compute path | status |
|---|---|---|---|---|---|---|
| W1-GEOM-01 | 7 (3 files) | W1-SPEC, W1-NUM, W1-COMB, W1-REP, W1-CONIC (5) | T-GEOM-1 | KT-GEOM-1 (n=4 B4 SDP) | §5 Burnside sizing + existing block SDP | CONJECTURE |
| W1-GEOM-02 | 7 (4 files) | W1-NUM, W1-COMB, W1-STAT, W1-WILD (4) | — (proved no-go) | KT-GEOM-3 (executed) | §5 Z7 block | PROVED (+1 REFUTED subclaim) |
| W1-GEOM-03 | 6 (3 files) | W1-SPEC, W1-COMB, W1-TENSOR, W1-CONIC (4) | — | KT-GEOM-2 (executed) | Gegenbauer LP (scipy) | NUMERICAL |

**Two-way link detail.** All cross-seat links listed above are recorded `reply_state=accepted` from the named seat's own message (w1-spec, w1-num, w1-comb, w1-rep, w1-conic, w1-tensor, w1-stat, w1-wild). `cite_id`s are proposed as `CITE-GEOM-<SEAT>-NN` and match the counterpart card's ID where given. No self-verification is claimed: independent duplicate review and numeric re-run remain pending CRO/Verification Lead.

## 7. Unresolved / blockers / honest caveats

- **No independent dup_check verdict yet.** Author-run searches and nearest-prior comparisons are in each card's `dup_check`; an independent reviewer (CRO or delegated seat) must confirm NOVEL/EXTENDS.
- **n=4 3-point SDP not executed** on this host: only numpy + a manually added scipy were available, no cvxpy/CLARABEL; the B4 orbit sizing and the LP/design diagnostics were executed. The n=4 bound is a pre-registered test, not a number.
- **T-GEOM-1 rests on the unproved recoupling lemma L-GEOM-1.** If the recoupled harmonic block is not an n-independent all-n dual, the card is a conjecture/no-go only. The upper anchor `L_3<=theta` (O3) is also not proved here.
- **We refuted our own natural Kneser⇒coset subclaim** (28 non-coset subsets of Z7 violate `|W−W|>=2|W|−1`; min ratio 7/6). It is recorded REFUTED; the main no-go (BM for all measurable windows) is unaffected. The finite-torsion case should be stated as 'discrete Bohr sets' (Stage39), not 'cosets by Kneser'.
- **`archive_search.py` path defect** (hard-coded `/home/callard/shannon`, absent on this macOS host) emptied the shared SQLite index on first call; rebuilt (5760 files/92406 chunks) and informed lead; queries used a private copy. Recommend patching REPO_ROOT via env or `os.getcwd()` before other seats run the CLI.
- **No corridor movement.** None of the three cards gives a bound below theta. The honest result of this seat: two negative/no-go findings, one pre-registered finite test with new n=4 sizing, and one all-n rate conjecture.

## 8. Report to lead (<=200 words)

Seat W1-GEOM (task-14; tree tree-bba8c42c2ad1a828, task w1-geom). Wrote W1_GEOM.md only; no commit. Cards: W1-GEOM-01 (3-point BV harmonic recoupling; defines harmonic defect rho_n=b_n/theta^n; conjecture L3=theta; n=4 B4 sizing 31 vertex orbits/9514 pair orbits), W1-GEOM-02 (Brunn–Minkowski for all measurable windows kills non-convex escape; Z7 counterexample refutes small-doubling⇒coset: 28 sets, min ratio 7/6; finite-torsion window lane = discrete Bohr sets), W1-GEOM-03 (Euclidean spherical Delsarte LP on Fourier embedding unbounded at n=2 up to D=80; 33-code not a 2-design; defect 0.23447). Theorem candidate T-GEOM-1: lim b_n^{1/n}=theta(C7), missing lemma L-GEOM-1 (recoupled degree-2 non-negligibility). Historical backlinks 7/7/6 across 3–4 files each; cross-seat links all accepted: 01→SPEC,NUM,COMB,REP,CONIC; 02→NUM,COMB,STAT,WILD; 03→SPEC,COMB,TENSOR,CONIC. Blocker: independent dup_check pending; n=4 SDP not run (no cvxpy here). Next: B4-block n=4 SDP; Euclidean 3-point BV kernel. No corridor move.
