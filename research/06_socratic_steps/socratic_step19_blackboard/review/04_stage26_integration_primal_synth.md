# Review digest 04 — Stage 26: `integration/`, `primal/`, `synth/`

Partition: `research/05_exact_theta_stages/stage26_theta_c7/{integration,primal,synth}` (scratch/ ignored; dual/, frontier/,
recovery_audit/ and the two top-level files belong to another reader).

**How this digest is organised.** The partition is 668 git-tracked files, of which 117 are Markdown/text
(about 1.7 MB). It was read by five sub-readers, each taking a contiguous block of cycles across all three
directories so that each blackboard, primal report and audit synthesis for the same cycle was read by the same
reader. Their part-digests (A–E) are reproduced unabridged below, each with the brief's eight sections.
This front section (Part 0) gives the combined coverage, a cross-part summary, and the checks that needed more
than one part (chiefly: what the three integration summary documents say versus what the primary cycle files say).
Statements in Part 0 point to the part and section where the detail and file paths are.

A recurring limitation, stated once: the primary proofs of nearly every "Thm S26-C*", "Thm F*", "Thm U*/D*"
result live in `dual/` and `frontier/`, outside this partition. What is recorded here is what the blackboards
restate and what the synth audits re-derived or re-computed. The dual/frontier reader's digest is the authority
on the proofs themselves.

---

# PART 0 — Combined front matter

## 0.1 Coverage

| Directory | Files | md | txt | py | cpp | json | jsonl | lean | png |
|---|---|---|---|---|---|---|---|---|---|
| integration/ | 26 | 26 | – | – | – | – | – | – | – |
| primal/ | 337 | 57 | 1 | 140 | 30 | 107 | 1 | – | 1 |
| synth/ | 305 | 33 | – | 120 | 3 | 126 | – | 23 | – |
| **Total** | **668** | **116** | **1** | **260** | **33** | **233** | **1** | **23** | **1** |

`git ls-files` and `find` agree (668).

- **Read in full:** all 116 Markdown documents (26 integration, 57 primal, 33 synth).
- **Data text file:** `primal/cycle3_wrappers/coset_3430.txt` (3,430 seven-letter words) — head only.
- **Code (260 py, 33 cpp):** header docstrings and function lists for all; a handful of small verifiers read
  in full; bodies of the large search engines and C++ files not read line by line. Nothing was re-run.
- **Lean (23 files, all in `synth/kernel700`, `synth/cycle4_kernel`, `synth/cycle5_kernel`,
  `synth/cycle5_review`):** read at theorem-statement level; no `sorry` found by grep.
- **JSON (233) and the one JSONL:** summaries and audit receipts read; large packets (code tables, move logs,
  orbit lists) opened for structure only.
- **Not opened:** `primal/mixed700/…/cube_projection.png`.
- **Not read because out of partition:** `dual/`, `frontier/`, `recovery_audit/`, `CORE_THEORY_MAP.md`,
  `FORENSIC_RECOVERY_AUDIT.md`, the external donor repositories the d=700 verifiers depend on.

Slices: A = cycles 1–2 and all top-level primal/synth files; B = cycles 3–5 plus `mixed700`, `kernel700`,
`mixed54`; C = cycles 6–10; D = cycles 11–16; E = cycles 17–23 plus `HISTORY_HANDOFF.md`,
`RESEARCH_DECISION.md`, `STANDING_RESEARCH_PROMPT.md`.

## 0.2 The arc in one page

- **Cycles 1–2 (Dec 10).** Three tracks (dual, primal, frontier) plus an auditor. Upper side: a list of
  blueprint mechanisms, most killed at the gate. Lower side: quotient/multi-subspace searches at d ≤ 8; nothing
  crossed 3.258840066. Lasting output: S26-C2-O3 (what a √11 bound would force), linear quotients attaining
  ϑ^d exactly, the nine-twist cap, the centered-union theorem. (Part A)
- **Cycles 3–5.** A change of style (short plain READMEs). Many small exact theorems about wrappers, checksums,
  cosets, trellises; the d=700 "mixed700" lower-bound lineage with Lean endpoints; the weighted-observer law
  Q(a) = min(Θ, 7/(1+2a)) and the 56/17 pair array; three converse routes proved closed. (Part B)
- **Cycles 6–10.** Two programmes run in parallel: a linear one (prove Θ_lin < ϑ via hole sets Z(M), fidelity
  F(M)) and a nonlinear moment one (fields L_a, Y₂ built from the three conjugate kernels). Ends with a long
  negative map: one-point moment laws are useless, white-noise spectra are realisable below Θ, a list of
  spectral-point candidates sealed. The linear programme is left with two open corners. (Part C)
- **Cycles 11–16.** Each cycle's recommended lever is killed at minute 1 of the next. Durable output: the
  fidelity-decay theorem S26-C13-1 on paper, the Cayley-graph sandwich S26-C14-1, a level-2 Terwilliger floor
  35^{1/3}, a catalogue of ghosts, and one unclosed conditional (the p=6 crater threshold 3.3052). (Part D)
- **Cycles 17–23 ("recovery").** Galois flatness obstruction sealed for every fixed number of observers; the
  mixed Lovász–Motzkin family Θ_mix(θ); finite non-PSD bounds on α(C7^d) slightly below ϑ^d that provably do
  not survive d → ∞; exact classification of maximum independent sets of C7³; the gadget-like graph H_7; the
  lower checkpoint raised to 3.2588407547461085 at d=700. Ends "paused for user direction". (Part E)

Across all 23 cycles the certified corridor's upper end did not move, and the lower end moved only in the tenth
decimal place.

## 0.3 The most reusable results (pointers; full statements and tiers in the parts)

1. **Lean lower bounds above the figure the handoff quotes.** `ShannonC7.mixed700_appended_lower`:
   Θ(C₇) > 3.258840750512030026069398059684 in the repository's capacity definition (axioms `propext`,
   `Classical.choice`, `Quot.sound`; `leanchecker` replay). Files: `synth/cycle5_review/RepositoryAppendedEndpoint.lean`,
   `synth/kernel700/RepositoryEndpoint.lean`, `RepositoryRoleSevenEndpoint.lean`. They are not inside `ShannonC7/`
   and need external pinned sources to rebuild. (Part B §3, §6; existence of the three theorem statements
   re-checked by grep while assembling this digest.)
2. **Checkpoint 3.258840754746108517194270523056** (d=700, 500,650,591 pairs, 0 conflicts): independently
   audited computation, not Lean; packet `primal/cycle23_recovery/joint_physical_c23.json`. (Part E §3)
3. **Weighted-observer law and the 56/17 array** (cycle 5): at a = 9/16 the pair LP with all translated observer
   inequalities, and its Sherali–Adams lifts, is satisfied at rate exactly 56/17, strictly between the lower
   bound and ϑ. (Part B §3, §7)
4. **Exact ϑ of the sum-zero layer of C₇⁷**: 7⁶/(1+42a²+210a⁴+140a⁶+2a⁷), a = 1/(2cos π/7); restricted product
   kernel optimal with an exact four-character dual; checksum min-entropy ≥ 0.3563 m nats is necessary for rate
   → ϑ. (Part B §3)
5. **Converse routes proved closed**: four-site Boolean consistency (tensor-stable feasible lift at ϑ⁴);
   per-block integer-marginal Fourier charging (gives α(C₅²⊠C₇²) ≤ 54 but is diluted away); covers by
   bounded-ϑ pieces (floor 7/2); two-word marking (ϑ′ = ϑⁿ for n ≥ 4). (Part B §4)
6. **White-noise theorem F9-WN and the achievable-rate trap R325-G10**: any rate below Θ is realised with a
   white-noise Parseval spectrum; any upper-bound argument that still runs at rate 3.2588 is wrong. (Part C §3, §7)
7. **Negative map of spectral-point candidates**: von Neumann, tropical, Sym²(+PPT), Hausdorff–Young, semiring
   envelope over any ϑ-dominated base, support-constrained fitting tensors, I-fitting Schatten-p, singular-value
   sums. (Part C §3–§4)
8. **Linear side**: S26-C13-1 (F_{q5}(M) ≤ exp(−1.7745e-5 · rank distance to signed permutations), paper proof,
   interval-certified constants, not Lean); S26-C14-1 (ϑ(C̄₇)^{m₃} ≤ ϑ′(G_M) ≤ (ϑ²/7)^d); no [8,5]₇ edge-free
   code by exhaustive GL₂/GL₃(F₇); upper-triangular staircase shows single-basis Lovász/Schrijver cannot give
   Θ_lin < ϑ. Θ_lin(C₇) < ϑ remains unproved. (Parts D §3, E §3)
9. **Level-2 Terwilliger floor** F13-Level2-Lift: Θ_{Terw,L2}(C₇) ≥ 35^{1/3} = 3.27106631, explicit 423-orbit
   witness on C₇³ plus a lifting theorem; SDP values on C₇³: 35.1275 / 34.3707 pair-quiet / 29.1330 with one
   Helly-2 orbit forbidden. (Part D §3)
10. **Galois flatness** (cycles 17, 20): exact flatness P_x(t₁)=1 off the code is impossible on C₇ (positive
    conjugate 2.24698) and possible on C₅; norm bound Π|P_x(t_j) − 1| ≥ 1; but the 1-point and every fixed-r
    coupled version are satisfiable to exponential accuracy, breaking only at r ≥ n/2 (Thm D20-2). (Part E §3)
11. **Θ_mix(θ)** (cycle 21): Θ ≤ Θ_COP ≤ Θ_mix(θ) ≤ ϑ, Θ_mix(θ) ≥ ϑ^{1−θ}Θ^θ; the product Lovász primal has value
    1 on every mixed kernel, so no PSD-plus-nonnegative certificate separates them; exact values in ℤ+ℤϑ. (Part E §3)
12. **Exact finite objects** (cycles 22–23): 16,672,544 maximum independent sets of C₇³ in 1,016 orbits;
    H_7 = C₇² ∪ E_(2,2) with α = 9, α(H_7 ⊠ C₇) = 30, α(H_7²) ≥ 84; symmetric optimal face of ϑ(C₇²) is a
    4-vertex polygon with a rank-12 PSD form over ℤ[s₇] vanishing on it. (Part E §3, §8)

## 0.4 Cross-part findings on the frontier items

These needed more than one slice to see. They are this reader's judgement unless a source is named.

**(a) The Galois obstruction was met at least five times before Step 19, each time locally.**
- Cycle 1, blueprint U-B2b: pointwise norm floor on the Lovász potential; killed because the σ₂ conjugate has
  mean 2.6039ⁿ. That constant is ϑ ÷ 1.2741, i.e. the brief's second positive root. The proposed repair
  (conditioning on low-weight neighbour counts) was never run. (Part A §4, §7 F1)
- Cycle 3, `primal/cycle3_fibonacci/README.md`: the cubic t³+7t²−49t+49 used through its *negative* root to rule
  out a fixed integer transfer matrix attaining ϑ. (Part B §6–§7)
- Cycles 8–10: three conjugate kernels u₁ = 0.554958, A₂ = 2.246980, a₃ = −0.801938, each annihilating one
  frequency class (±3, ±2, ±1), each equal to 1 on every independent set; `ShannonC7/NonPerronBarrier.lean`
  cited for the conjugates [3.317667, 1.274127, −11.591794]. (Part C §7 Flag A)
- Cycles 11–16: Norm/Trace integrality tested and useless by magnitude (|Norm| ~ 2.710476ⁿ); and Cycle 12 says
  it had "already been killed twice historically". Two-Temperature Gibbs identity and the doubling map
  ξ ↦ 2ξ as the Galois 3-cycle. (Part D §3, §6.3, §7a)
- Cycles 17, 20: the flatness obstruction and its fixed-r satisfiability (item 10 above). (Part E §7 F1)

Taken together: every *local or fixed-order* use of the conjugate has been tried and fails for a quantitative
reason, and the sources themselves conclude that only a global use (a proportional number of coupled observers,
or an averaged product formula over all places) is left. An averaged product/height formula over the places of
ℚ(cos 2π/7) was posed in `integration/CYCLE17_QUORUM_BLACKBOARD.md` §2 and never evaluated. Product behaviour
of the Gibbs terms under ⊠ was never examined.

**(b) Hypothesis (H×) — data already on disk, pointing both ways.**
- For: S26-C10-2DSeal (product (u₁,u₁²) is the unique optimum among 2-D edge-supported PSD kernels); the
  checksum-layer theorem (restricted product kernel optimal); linear quotients with ϑ(Q)·|U| = ϑ^d. (Parts C, B, A)
- Against, on product-like but non-product graphs: optimal Schrijver duals on Cay(F₇^d, S_M) put up to 60.5% of
  their weight on frequencies the product dual zeroes; one [7,3]₇ multi-subspace quotient has a strict Lovász
  gain of +0.232227 over the product value; Thm F10-Lin-M2 refuted on EF[5,3]₇ (coordinatewise conjugate mixing
  is not a symmetry of a linear code). (Parts D §7b, A §7 F3, C §7 Flag A)
None of these is a counterexample to (H×) for honest products; they mark where the product structure is and is
not forced.

**(c) Lasserre level 2 — three statements that do not agree and need reconciling.**
- Blackboards of cycles 8, 9 and 11 list "Las₂⁺"/"Las_r" as "sealed at ≥ ϑ" by citation, with no argument in
  this partition. (Parts C §6.12, D §6.7)
- Cycle 13 gives a level-2 *Terwilliger* floor 35^{1/3} = 3.27106631. (Part D)
- Cycle 19 synth: "Las_2+CLQ on C7³ ∈ [33.90, 34.20]", failing submultiplicativity. (Part E §7 F4)
- The review brief says the level-2 limit is open in [3.2721, ϑ].
These are probably different relaxations; nobody in this partition says so explicitly. The K14-1 "asymptotic
kill" of the Helly-2 cut rests on a pair-level LP, not on any 3-word SDP. (Part D §6.6)

**(d) Optimal face of ϑ(C₇ⁿ).** Fragments only: the Fourier description on the cycle-4 board (Part B §7);
the 4-vertex symmetric face of ϑ(C₇²) and the form Z_Bridge2 vanishing on it but positive on all tested codes
(Part E §7 F3); the fibre-Schrijver map F15 sending codes to points near the face, with 9–21% "non-Perron
leakage" on every known C₇ code and 0% on C₅ (Part D §7d). Nobody connected these to the face dimension
7ⁿ − 5ⁿ − 2n.

**(e) Dilution and ghosts were closed here earlier than "this month".** `primal/cycle3_feedback/MARGINAL_DILUTION.md`
(polynomial-key construction, itself citing an older archive lemma); F9-WN in cycle 9; the {0,3}^{o(n)} product
trap in cycle 11; K17-1 and the OA decay theorem in cycles 17–21. The parts list the ghost objects with paths
(A §7 F6, B §7, C §7 Flag C, D §3 item 21, E §7 F5). One conditional is not obviously covered: the p=6 crater
threshold R* = 3.3052063811, which excludes only codes whose Y₂ is sub-Gaussian (Part D §7e).

**(f) Asymptotic spectrum.** The negative map is in Part C; the W32.3 window and H₂₇ litmus harness are on disk.
The only new families between Θ and ϑ produced here are Q(a) (cycle 5), Θ_COP/Θ_mix (cycle 21) and the
catalyst polynomial inequalities x^{d+p+1} ≥ A x + t x² + 7u (cycle 3). Whether θ ↦ log Θ_mix(θ) is affine was
not asked. (Parts B §7, E §7 F2)

**(g) Non-vertex-transitive gadgets predate G₉.** `C7_ear_9` (9 vertices, ϑ = 4.298084, complement
ϑ = 2.109916) appears in cycle 2 (Part A §7 F5). Whether it equals or relates to the Step 19 gadget G₉
(ϑ = 1 + ϑ(C₇)) was not checked; the two ϑ values differ (4.298 vs 4.318), so they are not the same graph.

## 0.5 What the summary documents get wrong or omit (cross-part)

1. **`CLAUDE.md` §2 / `docs/HANDOFF_CLAUDE_STEP19.md` vs `synth/kernel700`, `synth/cycle5_review`.** The
   "pure-kernel Lean" lower bound is given as 3.258840066218353. Lean theorems at 3.2588407505120300… exist in
   this partition (item 1 of 0.3). Both can be true (the latter are outside `ShannonC7/`), but the handoff omits
   them. `integration/STANDING_RESEARCH_PROMPT.md` and `RESEARCH_DECISION.md` state the higher Lean figure
   correctly.
2. **`integration/RESEARCH_DECISION.md` has no layer for cycles 6–22.** It jumps from the cycle-5 checkpoint to a
   cycle-23 header. Missing from it: F9-WN, the spectral-point seals, S26-C13-1, the level-2 floor, the Galois
   flatness seal and D20-2, Θ_mix, the staircase barrier. (Part E §E.0, §6.9)
3. **`RESEARCH_DECISION.md` top block headlines finite bounds as rates** ("6th root ≤ 3.3176654") and omits
   Thm D22-2 and the two-centre corollary, which prove that margin decays like O(d·t₁^d). The same method gives
   α(C₅³) ≤ 11.178 < 5^{3/2}, so it is not submultiplicative. (Part E §6.3)
4. **`integration/HISTORY_HANDOFF.md`** says of itself that it is built from commit subjects and report extracts;
   it predates everything after cycle 2. Its "non-Perron" correction matches the cycle-3 Fibonacci note.
5. **`STANDING_RESEARCH_PROMPT.md`** is frozen at cycle 5 and still names `CYCLE5_BLACKBOARD.md` as live.
6. **"Exact α(C₇⁵) = 367"** in the cycle-22 blackboard, primal report and synth audit: 367 is a lower bound only
   (the slice's own upper bound is 401.93). (Part E §6.1; phrase confirmed in
   `integration/cycle22_quorum/CYCLE22_QUORUM_BLACKBOARD.md` line 66.)
7. **"q₄(9/16) = 79"** is a lower bound; only d = 2, 3 are exact. (Part C §6.2)
8. **"α(C₇⁴) ≤ 112"** is a Tier-II computation "this board has not replayed"; 114 is the Lean figure. (Part B §6)
9. **Blackboards frozen before the audit.** Cycle 9 "46/46 killed, independently verified" (16 of the 46 kills
   used invalid pairs); cycle 18 lifting lemma (second term refuted); cycle 2 "only unbalanced cuts remain"
   (audit refutes all cuts); cycles 14–16 blackboards stop at ratification with no outcomes. Reading
   `integration/` alone gives a wrong picture for these cycles. (Parts C §6.4, E §6.5, A §6, D §6.11)
10. **"Next options" sections of the audit syntheses are not a reliable list of what is live** — in cycles
    11–16 every recommended lever was killed at the start of the next cycle, several by archive citation.
    (Part D §6.3)
11. **"Zero shared code"** audits share inputs: they read the tracks' JSON certificates and instances; the
    primal d=700 verifiers call the upstream `primal/cycle5_physical/verify.py`. Real independence comes from
    `synth/cycle5_review/check_physical.py`. (Parts A §6, E §6.7)
12. **ALL_PASS audits certify the claimed numbers, not optimality.** "Exact Ψ_{3,2} = 30+ϑ" passed 15/15 and was
    superseded two cycles later by ≥ 27+2ϑ. (Part E §6.4)
13. **Lower-checkpoint drift.** Gates in cycles 6–18 use 3.258840750759 ("external uncertified"); the current
    figure is 3.2588407547. Any "would have crossed the gate" statement in those cycles is against the older bar.
14. **Calibration figures with no stored witness.** Cycle 1 "16 direct, ϑ_w = 17.8065" on C̄₇⁴ (stored witness
    and audit give 14 and 14.247152); the "+1 nucleus at 32%" was not reproduced by the audit;
    `primal/probe_lb_quotients.json` is referenced but absent. (Part A §6)
15. **Unresolved data defects logged by synth, not stated fixed:** J₄ naming collision in
    `dual/cycle7_endgame/cycle7_cert_out.json`; swapped keys in
    `primal/cycle9_breakthrough/forge9d_thm_f9_wn_and_psd_test.json`. (Part C §5)

## 0.6 Threads left open without a mathematical reason (cross-part shortlist)

Full lists with paths are in each part's §5. The ones that recur or that bear on the frontier:

- **Amortized box-gluing loss** (average D > 4.972337 vs Lovász 4.745321; would imply Θ ≤ √11). Stated in
  cycle 3, restated in cycles 11–16 and every cycle 19–23, never attacked as an all-n statement. (B, D, E)
- **Triple extension of the 56/17 pair array** on two growing blocks (cycle 5 "next session"). (B)
- **Conditional-on-suffix marginals / higher-order Fourier constraints** — named as the survivors of dilution in
  cycle 3; never attempted. (B)
- **Multi-observer coupling and global {0,1}-idempotence**; the integer box count N₄(z) ≤ (32/17)ⁿ reduction
  exists but no inequality was derived from it. (C)
- **Ω(n)-order coupling** called for in cycle 12; every later mechanism was again low order. (D)
- **p=6 crater threshold 3.3052**: heavy-tail escape never checked against the product trap. (D)
- **Averaged product formula over all places of ℚ(cos 2π/7)** (cycle 17 gate item 4b). (E)
- **Option 19-A** (basis change among parity-check bases, the proposed escape from the staircase barrier):
  dropped for policy, not mathematics. (E)
- **Θ(H_7) < ϑ′(H_7)?** never attempted beyond finite α bounds. (E)
- **3-block tilted Prékopa–Leindler** for barrier O1-2: proposed in cycles 7, 8, 9; no result reported. (C)
- **[13,8]₇ edge-free linear code** (would give Θ ≥ 3.3118): single-line tests exhausted, multi-line caps
  untested. **Nine-twist window 277–280.** **k=2 blow-up of the gaining [7,3]₇ family.** (B, A)
- **m₃ ≤ d/2 for coupled matrices**: an unstated empirical pattern over 96 tests. (D)

## 0.7 Reusable objects (index; details in each part's §8)

- d=700 code packets and verifiers: `primal/mixed700/`, `primal/cycle4_physical/`, `primal/cycle5_physical/`,
  `primal/cycle19..23_recovery/joint_physical_c*.json`, `synth/cycle5_review/check_physical.py`.
- Lean: `synth/kernel700/`, `synth/cycle4_kernel/`, `synth/cycle5_kernel/`, `synth/cycle5_review/` (23 files).
- SDP/LP engines: `primal/c2_opt4b_multisubspace_sdp.py` (block-diagonal Hermitian SDP on quotients);
  B₃-irrep 3-word SDP on C₇³ and the Cayley-graph Schrijver LP to 7⁶ (cycles 13–15, Part D §8);
  Lovász-entropy LMI evaluator (Part D §8).
- Calibration harnesses: `synth/stage26_preflight_harness.py`, `synth/cycle2_preflight_suite.py`,
  `synth/cycle8..10_*/cycle*_preflight_suite.py` (W32.3 window, H₂₇, C₅⊠H₂₇ with α = 13).
- Exact classifications: maximum independent sets of C₇³ (1,016 orbits), 980 labelled maximizers of C₇²,
  GL₃(F₇) orbit enumerator, the 3,430-word coset code, 367-word crystals (Parts B, D, E §8).
- Ghost catalogue with paths: Part D §3 item 21 and §4; Part C §7 Flag C; Part E §7 F5.

---



---

<!-- ===== BEGIN A_cycles1-2 ===== -->

# Part A — Stage 26 cycles 1–2 (integration C1/C2 blackboards; top-level primal/ and synth/ files)

(Working notes appended as read; the eight required sections are consolidated at the end of this file.)

## Notes: integration/CYCLE1_BLACKBOARD.md (theory-integrator, dated 2026-12-10, 58 KB, read in full)

Purpose: opening blackboard of Stage 26. Four frontiers: U-A (new spectral point Φ in Δ(G) inside "W32.3 window"),
U-B (NL-1 linear/high-energy + NL-2 low-energy nonlinear, directly on C7^n), L-A (d→∞ non-periodic lower bounds),
L-B (nonlinear varieties / non-baseR5 weighted cores). Corridor quoted: 3.258840066218353 ≤ Θ ≤ 3.317667207395.
Also quoted as "certified": 2.056599295491104 ≤ Θ(C7bar) ≤ 2.109916264174742; Θ(C7⊠C7bar)=7; Θ_lin(C7bar)=7^{1/3};
torus equivalence; "cubic non-Perron obstruction on ϑ(C7)".

§1.1 "Master Deduplication Trap Ledger" (prior-stage closures cited, not re-proved here):
- U-A: Stage15UB Thm B3 — any C*/II_1 projection sum ‖ΣP_v‖ ≤ ϑ universally (GNS); Thm A1 — any Aut-equivariant,
  degree-1 homogeneous, monotone nonlinear map collapses on vertex-transitive graphs; Corners E1/E2 — tropical ranks ≥ 3.5
  or = α; single-simplex Gibbs/entropy minimax fails K2=1 since H'(0+)=∞; W32.3/S80(a)/S67/W2-12..21 — NO ⊠-submultiplicative
  bound that is ≤ ϑ globally can beat ϑ(C7) (because Θ_EA(C7bar) ≤ ϑ(C7bar)); convex transpose-invariant norms on fitting
  matrices collapse to ≥ ϑ; s-tensor support fitting ≥ H_f = 3.5.
- U-B1: 1-block Hausdorff–Young L^p (1<p<2) strictly worse than p=2 Chebyshev 0.7778 (p=1.8: 0.8427; 1.6: 0.9880; ≤1.5: inf);
  raw even moments E[(L_a−1)^{2k}] turn back up at k=3,4 (0.702→0.649→0.694→0.822 on GL_4); Thm C9-B1B fails at w0≤2.
- U-B2: all α=1/2 box-unimodularity functionals turn over past d*(ϑ)=12.956 (decay 0.9717^d); "EXACT ARITHMETIC CORRECTION":
  C5^{2m} has unit-cube density (5/6.25)^m = 0.8944^{2m} < 0.9479^{2m} — C5 is MORE cube-dilute than C7; TRUE J_4:
  ‖1_J4‖_{U3}^8/μ^4 = 0.02032 (U3_coh 0.6974), 12.70× above diagonal μ^6.
- L-A: raw nibble/alteration/1RSB/Gaussian rounding proved ≤ 2.4715^d (Stage 15 A1-1/A1-2; Gaussian-threshold ≤ 2.433915^d);
  Brunn–Minkowski correction: vol(W−W) ≥ 2^m vol(W) for every measurable W in R^m; Pirogov–Sinai about a jammed optimum ≤ |I0|.
- L-B: Stage15 Thm L2-A (full-domain even phase graphs repair no bad δ), L2-B (generic degree≥2 maps hit white-noise degree,
  effMult 4.45–4.56); champR8 is structured C5-catalytic lifting (C5 ⊠ (C7c)^4 = 40), not generic quadric.

§2 Blueprints:
- U-A1: complement-category reframing Φ(G)=χ~(Gbar) (hom-monotone, join-additive, co-normal-multiplicative). Calibration table:
  C5 2.236068 / Haemers 2.5; C7bar 2.109916 / 2.333333; C7 3.317667 / 3.5; S27 3 / 4.5; H27 9 / 7; C5⊠H27 ϑ=20.124612, Haemers 17.5
  (target 7√5=15.6525); S27⊠H27 must stay ≥ 27. Observation: Aut(C7) has 2 non-edge orbits ({±2},{±3}); C5 and C7bar have 1.
  Proposals: pair-orbit / 2-copy Vrana–Zuiddam spectrum, bounded-slope entropy, non-self-adjoint idempotents E_v=u_v w_v^*,
  non-convex quasi-norms. Kill gate U-A: soundness, submultiplicativity, Φ(C7bar) ≤ 2.109916264 ⇒ dead (W32.3 lock), Φ(C7)≥3.5 & Φ(C5⊠H27)≥17.5 ⇒ dead.
- U-B1a: hole set Z(M) = F_7^d \ ({-1,0,1}^d + M^T{-1,0,1}^d); target |Z(M)|/7^d < 0.21746257^d (|Z| < 1.52223796^d) at
  R_W* = 0.38370130, m = 0.606194 d. Exact overlap criterion: boxes B_w, B_w' intersect iff M^T(w−w') ∈ {−2..2}^d, overlap
  7^{-d} Π max(0, 3−|(M^T(w−w'))_j|). One-sided Chernoff: EF(8,4) root 0.3623 vs Chebyshev 0.6434 vs true 0.3226.
  Isoperimetry amplification idea (|W_out| ≥ 3.522238^d). 
- U-B1b: extend Conjecture C6-A2 F(M) ≤ e^{-κ r_mono(M)} to K≥3 via conditional 2-variable SVD (≤0.99073320) and joint polymer
  weight α^{wt(S2 z)} β^{wt(S1 z)} (α=0.05, β=0.463229).
- U-B2a: relative Gowers U^3 rigidity; U-B2b: Lovász potential Φ_I(x)=Σ_{y∈I} u_1^{wt(x−y)}, u_1 = 1/(2cos(π/7)) = 0.554958,
  min poly t^3−2t^2−t+1; claim (Stage 25 C1 Thm 1) Φ_I(x) ≠ 1 at every x ∉ I on C7^n while ≡1 on C5^{2m} optimal crystals;
  **Galois-conjugate norm floor** |Φ−1|·|Φ^{σ2}−1|·|Φ^{σ3}−1| = |N(Φ_I(x)−1)| ≥ 1 for all x ∉ I, with σ2(u1)=2.246980,
  σ3(u1)=−0.801938; conjugate eigenvalues at σ3: λ0=−0.6039, λ±1=0, λ±2=1.3569, λ±3=2.4450; E[Φ^{σ2}] = (|I|/7^n) 5.49396^n ≈ 2.60388^n.
- L-A1: non-convex multi-lobe Cayley windows W ⊂ Z_M on over-packed superlattices; gate by ϑ(Cay(Z_M,F)) via 1D FFT.
- L-A2: unjammed continuous-torus template + positive-gain defect polymers (templates 108 (d=4, 3.22371), 1,118 (d=6, 3.22162),
  3,686 (d=7, 3.23227)).
- L-B1: multi-subspace J_4-style fiber-switch varieties over distinct [5,3]_7,[7,4]_7,[10,6]_7 codes (117,649 vs target 135,093);
  degenerate-polar quadratic level sets; chiral odd maps. L-B2: non-baseR5 weighted cores gated by ϑ_w(G_w)^{1/d} > 3.258840
  (baseR5 H_6: ϑ_w^{1/5}=3.259317, odd-cycle LP 134,825 < 135,093).

§4 Rev 1.1 kill log:
- U-B2a KILLED: S_8 gives U3_coh 0.6093 (1.000→0.6974→0.6338→0.6093); nondegenerate C_3_nz/M^2 flat 2.180 (J_4 2.176);
  86.93% of cubes degenerate; iterated Pinwheel (Thm C7-S1) drives every fixed-order U^s to trivial diagonal on C5 towers (Gate G1).
- U-B2b KILLED: (i) for |I|=(ϑ−ε)^n, E[Φ^{σ1}]=|I|/ϑ^n→0 so voids satisfy the product floor trivially; (ii) even at |I|=⌊ϑ^n⌋,
  E[Φ^{σ2}] = 2.603875^n leaves 1.429565^n slack vs RMS ϑ^{-n/2}=0.549014^n.
- min_cut_rank / bipartition rank KILLED (minute 1): 73 all-nonzero det≠0 irreducible edge-free [6,3]_5 codes found in 50,000
  samples ⇒ optimal C5^{2m} sets do not have bounded bipartition rank.

## Notes: primal/CYCLE1_REPORT.md (primal-architect, 26 KB, read in full)
Headline: no construction broke 3.258840066218353. Verifier verify_cycle1_primal.py "7/7 ALL_PASS". All tier = numerical/exact
solver (HiGHS LP, CP-SAT OPTIMAL, SDP), no paper proofs except where "proved analytically" is stated.
- L-A1 (non-convex Cayley windows on over-packed cyclic superlattices) — SEALED by "clique-vs-expander dilemma":
  Stage 25 lattice d=6, M=2411, g=[1,241,884,1607,2,616] has conflict set B+=[90,180,270] (1D 4-clique {0,90,180,270});
  exact Delsarte LP ϑ(Cay(Z_2411,F)) = 602.7490 (rate 2.9064); d=5 M=1103: 261.6579 (3.0447); d=7 M=9103: 1720.6239 (2.8990).
  Half-cube-free lattices: exact Delsarte ϑ 2.5–3.0× below Hoffman (d=5 M=1201: 210.0370 vs Hoffman 343.76; M=1499: 168.193 vs 501.58;
  M=821: 135.856; d=6 M=3803: 438.684 vs 1221.22; M=4201: 610.905 vs 1510.39; M=3769: 201.626). Gates 367.55, 1197.78.
- L-A1b (chiral rotating-wave phase modulation x(k)=kα+Ψ(k)) — NARROWED: cuts conflict edges 15–29% (372→279, 760→570, 14376→10183)
  but roundings ≤186 (d=5), ≤480 (d=6, rate 2.798); works only for corner-critical short vectors (generic have s2≤0.43, s3≤0.28).
- L-A2 (unjammed continuous templates + positive-gain polymers) — SEALED for local product polymers: unrounded I_2^cont (10 cubes)
  has r_min=r_max=1.050000; d=3 chiral 33 and d=4 euler 108 have free_r_max=1.000000 (189 tight pairs vs 96 DOF; 1,509 vs 428 DOF);
  on I_2×I_2 (100 cubes; α(C7^4)=108) CP-SAT: Δ=+0 OPTIMAL for k_del ≤ 24, first +1 at k_del=32 (|V_cav|=453, 33; "32% critical nucleus");
  k_del=48: 50 (UB 53) FEASIBLE; I_3×I_3 (1,089): Δ=+0 OPTIMAL through k_del=45 (|V_cav|=629).
- L-B1 (nonlinear varieties, multi-subspace switches, chiral cubic): calibration PASS on C7bar^4: 16 direct (rate 2.0000), exact
  ϑ_w(Q(F))=17.8065 (rate 2.054208 > 7^{1/3}=1.912931). On C7: "two-regime Gauss-sum scaling" in λ = w^2 (3/7)^d: large-fiber
  (d=5,r=3,w=49, λ=34.7) E/E_rand=0.998–1.044, quotient → K_343 (dense_quad_pert ϑ_w=60.0); small-fiber (d=5,r=4,w=7, λ=0.71) behaves as
  G(7^r,p): Pure_Quad_H0=167, Linear_EF51=196, DegPolar_Rank1_Pert=231 (rate 2.9698). Multi-subspace: 0/195 [5,3]_7 pairs gain,
  K=3 CP-SAT α=343 OPTIMAL (trials 0,3; UB≤345 trials 1,2); 0/26 [7,4]_7 pairs (2,401); d=6 [6,3]_7 K=4,7,12 peak 686. Matrix-pencil
  F(u,v)=(u,(B0+uB1)v+au+cu^2): d=5 best 294, d=6 best 1,029 = 3×343; exact nonedge count 33,614 = 14×49^2 ⇒ Q(F) ≅ C7 ⊠ K_49,
  ϑ_w = 343·ϑ(C7) = 1,137.96 < 1,197.78. Chiral odd cubic on half-space |U|=1,200: best_odd_cubic_edges = 1,151 = best linear; peel 539.
- L-B2 (non-baseR5 weighted cores; Shannon disjoint-union cavity lifting Θ^d ≥ |B| + α(C5⊠H_cav)/√5): 19/19 Venn-atom cores of
  d6_chiral_1118 and d7_chiral_3674 have exact ϑ_w = |I| (1118.0000, 3674.0000). "Local cage clique-cover obstruction":
  euler_d4_108: ϑ(H_cav)−|S| ≤ +0.012 over 15 SDP cavities; CP-SAT α(C5⊠H_cav)=64=2·32 and 120=2·60 OPTIMAL; d6: ≤ +0.004;
  d7 del70: +0.464 (0.20% of +229.38 needed).
- Stated next vectors: P-C2a (global Fourier/phase-field optimisation on zero-spectrum cube Z_d={0,±3}^d), P-C2b (non-dominating
  co-designed multi-subspace varieties; from-scratch d=6,7 cores with ϑ_w^{1/d} > 3.26).

## Notes: synth/CYCLE1_AUDIT_SYNTHESIS.md (cross-field-synth, 2026-12-10, 24 KB, read in full)
Independent zero-shared-code audit of Cycle 1. Four scripts ALL_PASS. Audited dual-track theorems (dual/CYCLE1_REPORT.md is in another
reader's partition; statements below are as the audit restates them):
- Thm S26-B1 (U-B1a; "unconditional all-codes 2k-th moment Z(M) hole-packing"): via Σξ_j=0 ⇒ 1∈C^⊥ ⇒ coloop-free; Fujishige principal
  partition + Brascamp–Lieb/Edmonds base-polytope Hölder: max_C B(C) ≤ (7/9)^7 = 0.17218238 < 0.21746257 at 2k=14; ≤ S_abs(18)^2/7 =
  0.14601904 < 0.14809253 at 2k=18; 0.14462667 at 2k=20. Audit: "100% CERTIFIED PASS", mpmath.iv(50) DP, 0/100 random-code violations,
  5/5 brute force 7^5 matches. NOTE audit §4 words this as "for generic M ... hole density decays at ≤ 0.1722^d" — i.e. the moment bound
  closes generic M, deterministic M still open (see Option 1).
- 3-line discrete C7^d vertex isoperimetry: min(7,k+2) ≥ 3 k^{log2(4/3)} for k=1..7 ⇒ |Z(M)−A| ≥ 3.571563^d; counterexample {0}×Z_7
  (21 < 21.583) to naive (|S|^{1/d}+2)^d. 1D Z_7 (p→2) hypercontractivity base min = 7/9.
- Thm S26-B2 (U-B1b; all-K bounded-degree sparse-rational contraction): audit "100% mathematically airtight for all fixed K≥1, all d≥1".
  Constants: H(p5)=1.3095185614635054, gap_H=0.6363915875918077, β=0.46322861453113406, Δ_L^2=0.6174382339451722, R=s_max/s_min=11.23489802.
  log10 δ_K lower bounds: K=2 −19.8721, K=3 −42.5736, K=4 −73.6798, K=5 −113.1905. Prose typo caught in dual report (R=9.55679 wrong;
  JSON used 11.234898). Planted chain K=3: F_exact 0.244521 (d=5), 0.168690 (d=6) ≤ FG_UB 0.966496.
- Thm S26-A1 (U-A; six "non-conic obstruction seals"): (a) Fekete collapse of sound ⊗-submultiplicative spectral sums to ≥ inf_p Ψ_p(C7)
  ≥ 3.874; (b) I−A(H27) has signature (6,1,20) (+6 mult 6, −9 mult 1, 0 mult 20); Hadamard M_S∘M_H = I_27 so S27⊠H27 kills any
  Lovász–Haemers Hadamard split (3×7=21<27); (c) non-normal radius 1.1604<2 on C5, etc.; (d) pair-orbit Vrana obstruction: 14/49 of
  pair-weight of diagonal IS of C7⊠C7bar lands on edges of C7; non-edge 3-IS histograms C5 {0:5}, C7 {1:7,2:7}, C7bar {0:7};
  (e) Choi map Φ_{1,0,1} preserves PSD on X*^{⊗k} (min eig +0.401); (f) integer co-normal target floor: k=1 impossible, k=2 needs r=11
  (√11 = 3.316625 < 3.317667).
- Thm S26-C1 (U-B2; "ψ̂_2-carrier asymmetry law"): exact zero Fourier mass on {0,±2}^{2m}\{0} for all six optimal C5 crystals
  (I_5^2, Twisted_C5_4, J_4, AsymS6, S_8, J_4^2); closed form (3^{2m}−1)/(5^{2m}(5^m−1)) on J_4\{0} (5.333e-3), S_8\{0} (2.691e-5);
  exact ψ̂_2 Plancherel identity (err ≤ 4.44e-16) on C7_d2_10, C7_d3_33, euler_d4_108 (lhs = −0.97559793).
  CAVEATS found by audit: (1) S26-C1 is a pure 2-point identity so continuous interior Lovász primals (Thm W21.3) satisfy it too — it
  cannot separate {0,1} sets from ϑ without coupling to idempotence 7^n 1̂_I = 1̂_I * 1̂_I; (2) AsymS6 = Switch(J_4,I_5) (d=6, M=125)
  has canonical half-cut Schmidt entropy 0.6280 > 0.500 (rk 23), H_four 0.9053 — refutes dual's observed "S_ent_canon ≤ 0.500".
- Primal audit: Delsarte LPs matched to 6 digits (602.748975; 438.684150; 610.904638). Discrepancies noted by auditor: d=4 tight pairs
  1,507 (discrete) vs primal's 1,509 (after inflation); d=3 188 vs primal 189; k_del=32 with lex tie-break V_cav=443 gives Δ=0 OPTIMAL
  whereas primal's ball (V_cav=453) gives +1; independent orbit I2_cpsat×I2_cpsat: k_del 24 and 32 both Δ=0.
  C7bar^4: audit's Q_mats gives 56 EF fibers, α_w=14 > 13.390518, ϑ_w=14.247152 (rate 1.934336) — primal report headline was
  "16 direct, ϑ_w=17.8065 (2.054208)"; the audit verified a *different/weaker* instance (14), not the 16 / 17.8065 figure.
- Cycle 2 options offered: (1) finish Θ_lin(C7) < ϑ(C7) and NL-1 via deterministic dichotomy for arbitrary M ∈ GL_d(F_7);
  (2) couple S26-C1 to idempotence + min-cut entanglement; (3) k=2 co-normal target r=11 on C7^2; (4) global phase-field / ab-initio ϑ_w cores.

## Notes: integration/CYCLE2_BLACKBOARD.md (theory-integrator, 2026-12-10, 37 KB, read in full)
Restates Cycle 1 stepping stones; S26-B2 stated as F(S1 S2^{-1}) ≤ (1−δ_K)^{⌈r_mono(M)/(4K^5)⌉}.
§1 Five traps:
- Option 1: **block-diagonal counterexample** M = M_5^{⊕(d/5)} with M_5 = irreducible EF(10,5)#1 (|Z(M_5)| = 122/16,807): r_mono ≥ 0.6d,
  F(M) = F(M_5)^k → 0, yet |Z(M)|/7^d = 1 − (1 − 122/16807)^{d/5} → 1. So "r_mono ≥ c0 d ⇒ |Z(M)|/7^d < 0.1481^d" is FALSE as a
  deterministic statement; F(M)→0 alone is not enough inside the "11.76% Δ_2 island" of Thm C8-A2.0. (BlockTri_I2_denseM3: Z_root5=0.8690, ov=2.528.)
- Option 2A: min-balanced-cut Schmidt entropy ≤ 0.5 refuted: AsymS6 min_cut 0.6215 (rk 23) over all 10/10 3|3 cuts; irreducible EF [6,3]_5
  min_cut 0.6667 (rk 25, H_four 0.5000); euler_d4_108 0.7041 (H_four 0.7381).
- Option 2B: bare S26-C1 obeyed by continuous primal P1_lov^{⊗d} (Thm W21.3) to 5.55e-17; unweighted C_odd share of Z_d decays (5/7)^d
  (66.4%→43.4%→25.0% on C7^{2,3,4}); on euler_d4_108 cos(Z_oo,Z_ee)=+0.3724 (no cancellation).
- Option 3: Theorem S26-C2-O3 (below).
- Option 4: Stage 16 Wedge 1 already ran discrete-grid RRR/DR/Gerchberg–Saxton/capped simplex for d=4..8: trap {0,2,4}^6=729 or caps
  1,109 / 3,670 / 12,111; unconstrained Z_d projection dumps 61–86% energy into {±3}^d (negative lobes ~1.6^d), real champions put <1% there
  and 63–88% in n_3=1,2. Stage 18 sealed A(Join) AM-GM mirage (√(2.050·5.369)=ϑ).
§2.1 O1-A: exact identity KL(Z‖q5^{⊗d}) + KL(MZ‖q5^{⊗d}) = 2 ln(1/F(M)) for r(x)=√(q5^{⊗d}(x) q5^{⊗d}(Mx))/F(M); Darmois–Skitovich
  stability proposal for unbounded-degree Conj C6-A2. O1-B: Edmonds basis exchange / 3-block tilted PL for the island (−0.0652 parity gap).
§2.2 O2-A: mixed cubic C_{2,2,1}(I) = Σ_x (μ2^{⊗n}*1_I)^2 (μ1^{⊗n}*1_I), μ̂1=φ_7 (zero on ±3), μ̂2=ψ̂_2 (zero on ±2, negative on ±3);
  pointwise floor C ≥ |I| Z_2^{-2n} Z_1^{-n}; uses 2·{0,±1,±3}^n ≡ A_n ({3,4}+{3,4}={0,±1}; Stage16UB.lean zmod7_top_sum_free_3).
  O2-B: joint H_four + min_cut_S trade-off.
§2.3 **Theorem S26-C2-O3** (stated with a "3-line proof", tier: paper proof on the blackboard): for any co-normal-closed target family
  {T_r} (ω(T_r) ≤ r, T_{r1}*T_{r2}→T_{r1 r2}), S_r := complement: Θ(S_r) ≤ r. If C7^2 ≤_co S_11 then (i) Φ((C7bar)^2) ≥ ⌈49/11⌉ = 5 >
  4.451747 = ϑ(C7bar)^2 (W32.3 twin lock exactly at √5); (ii) S_11 must satisfy α ≤ Θ(S_11) ≤ 11 < 11.00691570 ≤ ϑ(S_11) and
  11 < 12.25 ≤ inf_F H_f^F(S_11) ≤ χbar_f(S_11). Hence soundness of the family cannot be proved by clique cover/LP/volume, ϑ/PSD, or
  minrank over any field. Four families falsified: Kneser/circular (χ_f < ω+1 ⇒ <12 <12.25), finite-field polar/unit-sphere graphs
  (minrk ≤ D ⇒ D≥13; det tensor-square argument), Frankl–Wilson (prime: minrk; composite: zero divisors break closure), volume/Dilworth/
  ⌊ϑ⌋ rounding (⌊11.006916^m⌋^{1/m} → 11.006916 not submultiplicative).
§2.4 O4-A: continuous M-particle flow on (R/3.5Z)^{M×d} with cube-overlap energy + low-weight active-mode penalty; O4-B: co-designed
  non-dominating [6,3]_7 (mean cover 3^6·343/7^6 = 2.125) / [8,4]_7 (2.732) multi-subspace quotients; ab-initio ϑ_w cores.
§4 Rev 2.1 kill log:
- O2-A KILLED (minute 5): (i) when D_act=0, μ1^{⊗n}*1_I ≡ M/7^n constant ⇒ functional collapses to its 2-point diagonal (offdiag 5.59%→0.75%
  on C7^{2..5}); (ii) DC term M^3/7^{2n} beats floor by 14.305586^n (P_1^{⊗n} by 19.195669^n); (iii) Bern(ϑ/7) beats every real C7 crystal d=2..5.
  Pivot: use centered non-μ1 operator ũ_2 := μ2^{⊗n}*1_I − M/7^n (≡0 on all optimal C5 crystals; variance ~1.3418^n on C7^n).
- O2-B KILLED: AsymS6 H_four + min_bal = 0.9053 + 0.6215 = 1.5268 > 1.4422 (euler_d4_108); MultiCode8 min_bal_4|4 = 0.6429 (rk 85, H_four 0.7470).
  "Only unbalanced cuts (|A| in [2,d/2]) remain unrefuted on Gate G1."

## Notes: primal/CYCLE2_REPORT.md (primal-architect, 2026-12-10, 28 KB, read in full)
Verdict: corridor unchanged; verify_cycle2_primal.py "5/5 ALL_PASS".
- Option 4A phase 1–2 (discrete 7^d spectral solvers) KILLED. Exact identity used ("exact Lovász Fourier identity"):
  Σ_{ξ∈A_d\{0}} φ_7(ξ)|f̂(ξ)|^2 = M(ϑ^d − M) + 2ϑ^d Σ_{e∈E(f)} u_1^{wt(e)}, u_1 = 1/(2cos(π/7)) ≈ 0.554958 — so binary f in the Lovász
  ellipsoid of mass M ⟺ 0-edge independent set of size M. Elser RRR solved d=3, M=33 from white noise in 316 iterations; d=4 M=108 stalls
  (min_edges 25, peel 91); d=5 M=367/368 (310/316 edges, peel 239). Cause: weight-d edges cost only u_1^d; M(ϑ^5−M)/(2ϑ^5 u_1^5) = 303.20
  (M=367) / 295.44 (M=368) weight-5 edges fit in the slack. Motzkin–Straus ADMM collapses to 3^d grid (28, 87, 268, 813): "2.004^d
  1D-stripe instability" (λ_3 = 1+2cos(6π/7) = −0.801938 on stripes (±3,0,…,0) vs typical diagonal modes w*≈0.526d base 1.4970).
  Champion spectra: 92.5–95.4% of nonzero power in mixed Z_d, <1% in {0,±3}^d for d≥4, Bragg peaks max_mode 0.415–0.515.
  AltProj_TopK_Zd: d=4: 99 (3.1543), d=5: 308 (3.1457), d=6: 884 (3.0980).
- Option 4A-mutated (continuous M-particle FIRE flow) KILLED at minute 5. Two analytic tools stated as derived/certified:
  (1) Zero-loss rounding: a conflict-free unit-cube packing on (R/3.5Z)^d rounds with zero loss via ⌊2(x+t)⌋ mod 7 for every shift t
  (checked on 200,000 boundary pairs). (2) Exact O(M^2 d) factorisation: Σ_{ξ∈A_d} φ_7(ξ)|S(ξ)|^2 = Σ_{a,b} Π_j K_A(x_j^a − x_j^b),
  K_A(r) = 1 + 2φ_7(1)cos(2πr/3.5) + 2φ_7(2)cos(4πr/3.5), K_A(0)=ϑ(C7), K_A(0.5)=ϑ u_1, K_A(1.0)=K_A(1.5)=0 (to 1e-14).
  Results: d=3: 32 (0/48 solved); d=4: 97 (3.1383); d=5: 284 (3.0950); d=6: 824 (3.0619). E_act reduced to 0.0056 (d=3), 0.0624 (d=4);
  n_3=d share 0.00–0.01%. Diagnosis: "stealthy hyperuniform hard-cube glass" — active-cone suppression without Bragg order.
- Option 4B-2 (co-designed non-dominating multi-subspace quotients) SEALED. Degeneracy: raw N_0 maximisation → zero-column product codes.
  Exact block-diagonal Hermitian SDP over χ ∈ C_0^⊥ (matches full 98×98 SDP to 8.33e-08). Table (ϑ(Q)·|U|, rate):
  [5,2]_7: high-N0 388.20 (3.2947), dense **401.94 (3.3177)**; multi-subspace gain +0.000000; CP-SAT: keep 3 cosets (147v) → 1,127 holes
    → α(H)=147 OPTIMAL (total 294).
  [6,3]_7: all 44/44 codes 1,137.96 (3.2311) i.e. ϑ(Q)=ϑ(C7); gain +0.000003; hole graph α=339, ub 1,107.
  [7,3]_7: high-N0 3,775.37 (3.2434) → multi-subspace 3,855.03 (3.2530), **gain +0.232227**; dense **4,424.15 (3.3177)** (+0.000143).
  [8,4]_7: 12,525.43 (3.2526) (ϑ(Q)=5.216755); Mode A SDP 11,996.70 (3.2351) reported with "gain +0.000001" [the two numbers in this
    row are for different codes; the row is internally inconsistent as printed].
  "Two-regime": half-rate (k=d/2) irreducible shared-C_0 quotients have zero multi-subspace Lovász gain and ϑ(Q)^{1/d}<3.25884;
  sub-half-rate (k<d/2) dense codes reach the full ϑ(C7)^d as a *Lovász ceiling of the quotient* but the hole graph is locked in a
  "linear-coset parity cage".
- Option 4B-1 (ab-initio weighted separation cores Hbar ⊠ C7^d) SEALED. Templates C_9 (ϑ 4.3601, ϑ(C9bar) 2.0642), Wagner_8 (ϑ=2+√2),
  Asym7_tri_free (3.1966), C7_ear_9 (4.2981), Clebsch_16 (6.0). **C_9 coset-partition fact** ("exact 1-line theorem", verified in
  verify_cycle2_primal.py): {a+2b+4c ≡ s mod 9}, s=0..8, partition Z_9^3 into 9 independent sets of C_9^3 of size 81 (81^{1/3}=4.32675
  = 99.24% of ϑ(C_9)); hence for any independent U of total weight W in C9bar ⊠ C7^d: Θ(C7) ≥ (W/9^{1/3})^{1/d}; break gates W ≥ 72 (d=3),
  235 (d=4), 765 (d=5). Best: d=3 C7_ear_9 W=70, ϑ_w=33.177 (=10·ϑ(C7), via embedded C7 ⊠ K10bar; 3.21325); d=4 [4,1]_7 quotient
  C7_ear_9 ϑ_w=106.364 (3.21143); d=5: 343.000 (3.21410); free-topology bilevel SDP d=4: 91.000, 6/6 trials collapse to pure cliques.
  Diagnosis: for apex-free H, trivial 2-slice clique attractor W = 2α(C7^d).
- Stated remaining primal escapes (never run in this report): Z_9-twisted Frobenius-orbit ansatz S_i = ζ_9^i S_0 in F_{7^3} for
  C9bar ⊠ C7^6 (gate W ≥ 2,492 ⟺ |S_0| ≥ 277); non-abelian/Frobenius-coupled union of [7,3]_7 subspaces at k=2 blow-up.
  [primal/verify_frobenius_orbits.py exists at top level — see code notes.]
- Author's opinion (not a result): "reinforcing the mounting theoretical case that Θ(C7) lies strictly below ϑ ... quite possibly close to 3.25884–3.27".

## Notes: synth/CYCLE2_AUDIT_SYNTHESIS.md (cross-field-synth, 2026-12-10, 27 KB, read in full)
Audit scripts: audit_cycle2_dual.py 58/58 PASS; audit_cycle2_primal.py 23/23 PASS. Dual theorems (from dual/CYCLE2_REPORT.md, other
reader's partition) as restated/verified here:
- Thm S26-C2-1 (KL–Shearer contraction, heavy-column conditioning, sparse-rational, rank-s): "CERTIFIED AIRTIGHT". Constants:
  q̂_5 = [1, 4/5, 3/5, 3/5, 3/5, 3/5, 4/5]; R = 11.234898018587334; H(q5) = 1.0167346649984728; c_KL* = 0.0395552953378895 at (2,0,0),h=0;
  1-row gaps K≤2: 0.027182430953, K≤3: 0.007874645933. Audit bonus: asymmetric Chernoff tilt λ=1/(Δ+1) sharpens the exponent by
  1.307× (Δ=2) … → KL(q5‖ν_{2,0,0})/c_KL* = 0.07434625/0.03955530 = 1.8796× as Δ→∞ (auditor's own, numerical/iv).
- Thm S26-C2-2 (basis-free full-code 6th-moment law M_6(H); kills the M_5^{⊕k} trap): DP values 2k=6: 0.4080908001 (α=1; margin
  +0.07688809 n; η < 0.18087373), 0.3919096438 (α=1.5; +0.09767959 n; η < 0.12034522). Extremal subspace [1,1,1,6,6,6].
  EF_5_3: M2=0.07129672, M4=0.0190495, M6=0.00818705, 15 M2^3/M6 = 66.40%. M_3⊕M_3 (Z=12,024) → 2 dense column swaps → Z=250 (48.1×).
- Thm S26-C2-4 (sharpened symplectic Thm C8-A2.1): constants C_old 11.658180 → 8.212567 / 7.761094 / 9.728291 / 10.114738.
- Thm S26-C2-O3 (k=2, r=11 bootstrap obstruction): 7/7 iv(50) inequalities verified ("CERTIFIED AIRTIGHT").
- Thm S26-C2-3 (centered ũ_2 k=3 quartic floor T_A*^{(3)} + T_Z^{(3)} ≤ −3/4 − (σ^2−1/2)^2): "CERTIFIED TRUE" with red-team nuance:
  on C5 with its Lovász-tuned kernel Z_2^{(C5)} = √5 = Z_1^{(C5)} so Ỹ ≡ 0 trivially; with the non-zeroing kernel Unif{−1,0,1} all
  Gate-G1 crystals have T_A*=0 and STILL obey the same quartic floor (I_5^2: −0.3076 ≤ −0.2395; J_4: −0.3108 ≤ −0.2514; EF63: −0.5644
  ≤ −0.5279). So the floor by itself does NOT separate C5 from C7. What does differ (auditor's discovery, numerical): on C7 all 19/19
  zero-sum triples in {0,±1,±3}^3 mod 7 have an even number of ±3 ⇒ every triple weight ψ̂_2ψ̂_2ψ̂_2 > 0 ⇒ κ_3 ≥ 0 on linear codes
  (>0 on every C7^{2..6} benchmark); on (C5, Unif) 1+1−2≡0 gives κ_3 < 0 (I_5^2 −0.0229; J_4 −0.0196; EF63 −0.0044).
  Constants: A_1=0.55495813, Z_1=2.10991626, A_2=2.24697960, Z_2=5.49395921, Z_1/Z_2=0.38404294, 1+2A_1^3=1.34183038;
  Bern σ^2=0.77576934, κ_3=0.63596381. **Exact identity** Σ_{x∈F_7} μ_2(x)^3 = (1+2A_2^3)/(1+2A_2)^3 = 1/7 (checked to 1e-40).
  Caveat: Cauchy–Schwarz bounds on |T_A*^{(3)}| (0.620, 0.395, 8710.8) far looser than actual (0.154, 0.051, 2052.7).
  All-cuts O2-B seal: Fiber_EF63_d8 (625 vertices in C5^8, D_act=0): H_four 0.8159 + min over all k cuts 0.6585 = 1.4744 > 1.4422.
- Primal audit: Lovász Fourier identity checked on random subsets of C7^2, C7^3 (max err 3.32e-11). Prose-vs-JSON catches: slack
  303.0587 / 295.1879 exact (report said 303.20 / 295.44); stripe ratio 2.0018^d ({0,±3} modes; report 2.0040^d) vs 2.29566^d
  ({±1,±3} modes; JSON 2.29554^d). K_A identities to 1.56e-61. **Independently found full-Lovász irreducible linear quotients:**
  [4,1]_7 with ϑ(Q)·7 = 121.152193 = ϑ^4; [5,2]_7 with ϑ(Q)·49 = 401.942659 = ϑ^5; [6,3]_7 with ϑ(Q) = 3.317667 = ϑ (exact Cayley LP).
  [4,2]_7 K=2 shared-C_0 98-vertex quotient: full SDP 2.10991630 vs block SDP 2.10991632 (= Z_1; zero gain at half rate).
  CP-SAT 3-coset [5,2]_7 hole graph (1,127 holes): total_ub = 278 (primal reported 294 OPTIMAL; both ≪ 368). C_9^3 9-coset check
  exhaustive (9×81, 0 edges). Weighted witnesses 33.176672 = 10ϑ(C7); 106.363695; 328.701993 = 147√5.
- Cross-field reading (auditor's synthesis, not a theorem): continuous flow reaches 2-point "stealthy" suppression but lacks the 4-point
  phase lock that S26-C2-3 says a near-Lovász set must have.
- Cycle 3 options: A1 joint (M_2(H), D_act(V)) MacWilliams/Delsarte LP contradiction on the dual-code weight enumerator; A2 joint
  Ω(d)-dimensional Darmois–Skitovich with asymmetric Chernoff; B exploit even-±3-parity (positive triple) asymmetry: need matching upper
  bound |T_Z^{(3)}(I)| < 3/4 and non-CS control of T_A*; C two 5-minute algebraic primal probes (Z_9 Frobenius orbit; Frobenius-coupled [7,3]_7).
- Hygiene note: untracked nested clone `shannon/` dated Dec 9 predates Stage 26.

## Notes: four short top-level primal notes (written after Cycle 2, in a plainer house style; all read in full)
- primal/CYCLE2_COMMON_SUBSPACE.md (base rev 148ebd4): tests Option 4B "centered" construction. **Centered union theorem** (paper proof,
  5 lines): distinct independent k-dim subspaces U_1..U_K ≤ F_7^d (K≥2) all containing the same (k−1)-dim C_0; if 7^{k+1} > ϑ(C7)^d
  then every independent I ⊆ ∪U_i has |I| ≤ (1+5K)|C_0|. Proof: U_i+U_j has dim k+1 > Lovász bound so contains a ternary difference
  z=u−v; translation by C_0 and negation gives 2|C_0| disjoint cross edges; sum b_i+b_j ≥ 2|C_0|. Consequences: d=6,k=3, K≤4 ⇒ ≤ 1,029;
  d=8,k=4, K≤7 ⇒ ≤ 12,348 (gates 1,198; 12,721). Applies to arbitrary nonlinear subsets/partial coset occupancy.
  Exhaustive finite test (verify_common_subspace.py; exact, combinatorial): for 8 fixed common planes in d=6 (seed 20261210) and all
  3,792,846,955 five-extension families, a 7-edge quotient matching exists ⇒ every independent subset ≤ (31−7)·49 = 1,176 < 1,198;
  8,379 families needed the final matching check; all succeeded. Stated open: other common planes, translated subspaces, larger families.
- primal/CYCLE3_SCALAR_TWISTS.md: for the order-nine (Z_9-twisted Frobenius) layered construction S_i = T^i S in F_{7^3}^2 ≅ F_7^6, in
  EVERY F_7-basis: **|S| ≤ 280** (construction needs ≥ 277). Proof: T^3 = multiplication by 2 or 4 (basis-independent); Cayley graph H
  with forbidden differences in {0,±a}^6, a∈{1,2,3}; Fourier-PSD function f with weights (16,9,5,3,2,2) by Hamming weight, f(0)=87,
  f̂ ≥ 0 (min 0), f̂(0)=8,379 ⇒ ϑ(H) ≤ 7^6·87/8379 = 69629/57; then |S| ≤ (69629/57)/ϑ(C_9), ϑ(C_9) > 135/31 ⇒ |S| < 281.
  Exact integer checker verify_frobenius_orbits.py. "Leaves sizes 277 through 280 open when using only the three scalar twists."
- primal/NINE_TWIST_CAP.md: in the polynomial basis F_7[z]/(z^3−2), T(a,b,c)=(2c,a,b) on each triple: **s ≤ 172** (needs ≥ 277), so the
  construction is dead in this basis (and signed-coordinate conjugates, same nine twists, and z^3=4 convention). Certificate: integer f
  with f(0)=398, Σf=62,426, 18 integer coefficients, f̂ min exactly 0 over 1,000 signed-pair frequency classes ⇒ ϑ(H) ≤ 7^6·398/62426 =
  9751/13; 9s ≤ ϑ(C9bar)ϑ(H) ⇒ s < (9751/13)(31/135) < 173. Simpler clique bound s ≤ 187. Verifier verify_nine_twist_cap.py; independent
  replay synth/check_nine_twist_spectrum.py (all 117,649 spectral values mod 998244353). "A general change of field basis ... requires
  its own bound" — OPEN for general bases (only ≤280 there).
- primal/RADIAL_TWIST_LIMIT.md: limit of the certification method: in one explicit basis (A = S A_0 S^{-1}, S = I+4E_23), the optimum of
  the Hamming-weight-radial kernel family averaged over the three field twists is exactly 69629/57 (dual multipliers on six characters:
  1+3Σλ_k = 2793/29). So radial kernels cannot push below 280 in every basis; non-radial kernels / other certificates are open.
  69629/57 > 277·ϑ(C_9) since ϑ(C_9) < 57/13. Checker verify_radial_twist_limit.py (integer/rational).
  Status of the Z_9-Frobenius lower-bound idea: dead in polynomial basis; in a general basis the window 277..280 is not excluded.

## Notes: code and data (skimmed: docstrings, function lists, JSON contents; five small verifiers read in full)
- JSON detail not in the prose: audit_cycle1_dual_out.json holds the S26-B1 DP table for 2k=4..20: 0.6049, 0.4705, 0.3660, 0.2846, 0.2214,
  **0.17218 (2k=14)**, 0.14852 (2k=16; beats injectivity 0.21746 but NOT edge tolerance 0.14809), **0.14602 (2k=18)**, 0.14463 (2k=20);
  extremal blocks switch from [[1,2]]^k (≤14) to a single [1,2k] block (≥16).
- audit_cycle1_blackboard_gates_out.json (gate2_UB2b): the three Galois conjugates of the Lovász kernel 1+2σ cos(2πk/7) have 1D spectra
  σ_1: [2.109916, 1.692021, 0.753020, 0, 0, 0.753020, 1.692021]; and the JSON's own note: "lam1(±3)=0, lam2(±2)=0, lam3(±1)=0 ⇒ all
  three vanish simultaneously on typical frequencies containing ±1, ±2, ±3". Mean bases at M=ϑ^n: σ_1 1.0, σ_2 2.6038754716, σ_3
  −0.2862082642; white-noise L2 bases 0.87515, 2.29344, 1.04094; Hölder best-case floor on |Φ^{σ1}−1|: 0.3840429433 (= Z_1/Z_2);
  slack ratio 1.4295646501. On champions min over x∉I of the norm product is 0.99999999999998 (i.e. the floor 1 is attained) for
  C7_d3_33 and C7_d5_lin343; mean norm product 2.548 (d=3), 22.208 (d=5).
- audit_cycle1_primal_out.json: the auditor's own I2×I2 runs give Δ=0 OPTIMAL at k_del=32 on both orbits (V_cav 443 and 239). The "+1 at
  k_del=32, V_cav=453" nucleus exists only in primal/cycle1_primal_summary.json (verified_size 101 there); the audit did not reproduce it.
- audit_cycle2_primal_out.json: auditor's 3-coset [5,2]_7 hole-graph CP-SAT ended FEASIBLE (best 128, ub 131; total 275, ub 278), a
  different instance from primal's "147 OPTIMAL, total 294"; N_0 of the auditor's full-Lovász codes: [4,1] 262, [5,2] 146, [6,3] 14
  (primal verifier: 262, 164, 22).
- primal/probe_lb_quadratic_varieties.cpp writes primal/probe_lb_quotients.json and analyze_lb_quotients.py reads it — that file is NOT
  on disk. c2_opt4b_abinitio_cores.cpp wrote to scratch/primal_opt4b_cores.txt (scratch is emptied). So the weighted-core witnesses
  survive only as weight vectors in the report.
- cycle1_primal_summary.json records the C7bar^4 calibration as pure_quad_EF_size 14 (rate 1.934336) with explicit Q_mats; the "16 direct /
  ϑ_w 17.8065" headline of CYCLE1_REPORT.md has no stored witness.

====================================================================================================
# CONSOLIDATED PART-DIGEST A (cycles 1–2)
====================================================================================================

## 1. Coverage
Slice: research/05_exact_theta_stages/stage26_theta_c7/{integration/CYCLE1_BLACKBOARD.md, integration/CYCLE2_BLACKBOARD.md, primal/<top-level files>,
synth/<top-level files>}. Cycle subdirectories excluded by assignment. All dated 2026-12-10.
- Markdown read in full, every line (10 files, ≈ 215 KB): integration CYCLE1_BLACKBOARD (58 KB), CYCLE2_BLACKBOARD (37 KB); primal
  CYCLE1_REPORT (26 KB), CYCLE2_REPORT (28 KB), CYCLE2_COMMON_SUBSPACE, CYCLE3_SCALAR_TWISTS, NINE_TWIST_CAP, RADIAL_TWIST_LIMIT;
  synth CYCLE1_AUDIT_SYNTHESIS (24 KB), CYCLE2_AUDIT_SYNTHESIS (27 KB).
- primal top-level non-md: 30 files = 16 .py, 12 .cpp, 2 .json. Read in full: verify_common_subspace.py, verify_frobenius_orbits.py,
  verify_nine_twist_cap.py, verify_radial_twist_limit.py, both summary JSONs. Skimmed (docstring/header + cross-check against report):
  the other 12 .py and all 12 .cpp.
- synth top-level non-md: 17 files = 9 .py, 8 .json. Read in full: check_nine_twist_spectrum.py. Skimmed: 8 .py (docstring + function
  list); JSON outputs: audit_cycle1_dual_out, audit_cycle1_primal_out, audit_cycle2_primal_out read essentially whole;
  stage26_preflight_harness_out, audit_cycle1_blackboard_gates_out, cycle2_preflight_suite_out, audit_cycle2_blackboard_gates_out
  read in part; audit_cycle2_dual_out.json only top-level keys.
- NOT read: bodies of the 12 .cpp and 20 larger .py files beyond headers (≈ 8,000 lines of C++ and ≈ 9,000 lines of Python); nothing run.
- Outside slice but relied on by it: dual/CYCLE1_REPORT.md, dual/CYCLE2_REPORT.md (theorems S26-B1, B2, A1, C1, C2-1..4 are stated there;
  here I only have the auditor's restatements), Stage 25 data files under research/04_specialized_attacks/stage25_theta_c7/primal/.

## 2. Chronological account
**Cycle 1 blackboard** (integration/CYCLE1_BLACKBOARD.md). Opens Stage 26 with four frontiers: U-A (a new spectral point between the
Lovász and Haemers points, which must *exceed* ϑ on C7bar — the "W32.3 window" (2.109916, √5]); U-B (prove Θ_lin(C7)<ϑ and the
"NL-1/NL-2" nonlinear split directly on C7^n); L-A (d→∞ non-periodic lower bounds); L-B (nonlinear varieties and weighted cores).
It lists prior closures as a trap ledger, proposes about ten blueprints, and logs three minute-5 kills: relative Gowers U^3, the
Galois-conjugate norm floor on the Lovász potential, and bipartition rank.
**Cycle 1 primal** (primal/CYCLE1_REPORT.md). Ran all four lower-bound blueprints plus a rotating-wave idea. Nothing crossed
3.258840066. Each ended at a named numerical wall (clique-vs-expander for over-packed cyclic lattices; hyperstatic jamming and a
"32% critical nucleus" for product templates; Gauss-sum randomness of quadratic quotients and rigidity of unions of dominating linear
codes; local cage lock for cavity/Shannon-union lifting).
**Cycle 1 audit** (synth/CYCLE1_AUDIT_SYNTHESIS.md). Re-coded and re-ran everything; all pass; it restates the four dual theorems
(S26-B1 moment bound on hole sets, S26-B2 bounded-degree contraction, S26-A1 six seals on non-conic functionals, S26-C1 ψ̂_2-carrier
identity) and adds two caveats on S26-C1.
**Cycle 2 blackboard** (integration/CYCLE2_BLACKBOARD.md). Finds a block-diagonal counterexample to the naive deterministic form of
Option 1; proves Theorem S26-C2-O3 (any co-normal target family giving Θ(C7) ≤ √11 would have to certify Θ(S_11) ≤ 11 by a method
that is neither LP/cover, nor ϑ, nor minrank); proposes a mixed cubic idempotence functional and an entropy trade-off — both killed
at minute 5; redirects primal to continuous particle flow and ab-initio cores.
**Cycle 2 primal** (primal/CYCLE2_REPORT.md). Discrete and continuous spectral flows (killed: weight-d edge blurring, stripe
instability, hyperuniform glass); co-designed multi-subspace quotients (sealed: zero Lovász gain at half rate; +0.232 gain for one
[7,3]_7 family but still below gate); ab-initio weighted cores on C_9, Wagner, Clebsch etc. (sealed: clique degeneration).
By-products: exact Lovász Fourier identity, zero-loss torus rounding, O(M^2 d) kernel factorisation, C_9^3 coset partition bound,
full-Lovász linear quotients.
**Cycle 2 audit** (synth/CYCLE2_AUDIT_SYNTHESIS.md). 58/58 dual and 23/23 primal checks pass; asymmetric Chernoff sharpening; shows
the S26-C2-3 quartic floor does not by itself separate C5 from C7, and isolates a parity fact (all zero-sum triples in {0,±1,±3}^3
mod 7 have an even number of ±3) that does.
**Post-cycle-2 notes** (four short primal notes, 15:07 same day): centered-union theorem and exhaustive five-extension test kill the
shared-C_0 construction in the tested range; the Z_9-Frobenius layered construction is capped at ≤280 per layer in every basis and
≤172 in the polynomial basis (needs ≥277); a duality argument shows radial kernels cannot improve 69629/57.

## 3. Results that stand (statement — tier as stated in source — path)
Proved on paper in the file (short proofs present):
1. **Centered union theorem.** U_1..U_K distinct independent k-dim subspaces of F_7^d sharing a (k−1)-dim C_0, K ≥ 2, 7^{k+1} > ϑ(C7)^d
   ⇒ every independent I ⊆ ∪U_i has |I| ≤ (1+5K)|C_0|. Corollaries: d=6,k=3,K≤4: ≤1,029; d=8,k=4,K≤7: ≤12,348.
   — paper proof — primal/CYCLE2_COMMON_SUBSPACE.md.
2. **Order-nine layered construction, every basis:** |S| ≤ 280, via ϑ(H) ≤ 69629/57 for the scalar-twist Cayley graph on F_7^6
   (weights (16,9,5,3,2,2), f(0)=87, f̂(0)=8379, min f̂ = 0). — paper proof + exact integer checker — primal/CYCLE3_SCALAR_TWISTS.md,
   primal/verify_frobenius_orbits.py.
3. **Order-nine construction, polynomial basis z^3=2 (and z^3=4, signed-coordinate conjugates):** s ≤ 172 (clique bound s ≤ 187), via
   ϑ(H) ≤ 9751/13 with an 18-coefficient integer kernel (f(0)=398, Σf=62,426). — paper proof + exact integer certificate, independently
   replayed mod 998244353 — primal/NINE_TWIST_CAP.md, primal/verify_nine_twist_cap.py, synth/check_nine_twist_spectrum.py.
4. **Radial-kernel limit:** in the explicit basis A=S A_0 S^{-1}, the Hamming-weight-radial twist-averaged kernel family has optimum
   exactly 69629/57 (six rational dual multipliers; 1+3Σλ = 2793/29). — exact rational check — primal/RADIAL_TWIST_LIMIT.md.
5. **Theorem S26-C2-O3** (k=2, r=11 co-normal bootstrap obstruction; statement in my notes above). — 3-line paper proof on the
   blackboard; numerical side-conditions verified in iv(50) ("CERTIFIED AIRTIGHT") — integration/CYCLE2_BLACKBOARD.md §2.3;
   synth/CYCLE2_AUDIT_SYNTHESIS.md §3.1.3.
6. **Block-diagonal counterexample:** M = M_5^{⊕ d/5} has r_mono ≥ 0.6d and F(M)→0 but |Z(M)|/7^d → 1. — elementary; tower formula
   independently verified — integration/CYCLE2_BLACKBOARD.md §1; synth/CYCLE2_AUDIT_SYNTHESIS.md §3.1.2.
7. **Zero-loss rounding:** conflict-free unit-cube packing of (R/3.5Z)^d ⇒ independent set of C7^d of the same size via ⌊2(x+t)⌋ mod 7,
   any t. — 2-line proof + 200,000-pair test; the report also cites ContinuousTorusAndCatalytic.lean — primal/CYCLE2_REPORT.md §2.2.
8. **C_9^3 coset partition:** {a+2b+4c ≡ s (mod 9)} are 9 disjoint independent sets of size 81 in C_9^3; hence W-weight independent set
   in C9bar ⊠ C7^d ⇒ Θ(C7) ≥ (W/9^{1/3})^{1/d}. — exhaustive check (two independent codes) — primal/CYCLE2_REPORT.md §4.1;
   synth/audit_cycle2_primal_out.json.
Exact identities (algebraic; verified numerically to stated precision):
9. **Lovász Fourier identity:** for f ∈ {0,1}^{7^d}, |f|=M: Σ_{ξ∈A_d\{0}} φ_7(ξ)|f̂(ξ)|^2 = M(ϑ^d−M) + 2ϑ^d Σ_{edges e} u_1^{wt(e)}.
   — stated exact; checked to 3.32e-11 — primal/CYCLE2_REPORT.md §2.1; primal/c2_opt4a_dr_calibration.cpp header.
10. **Kernel factorisation:** Σ_{ξ∈A_d} φ_7(ξ)|S(ξ)|^2 = Σ_{a,b} Π_j K_A(x^a_j−x^b_j); K_A(0)=ϑ, K_A(1/2)=ϑu_1, K_A(1)=K_A(3/2)=0.
   — verified to 1.56e-61 — primal/CYCLE2_REPORT.md §2.2.
11. Σ_{x∈F_7} μ_2(x)^3 = (1+2A_2^3)/(1+2A_2)^3 = 1/7 (A_2 = 2.24697960). — checked to 1e-40 — synth/CYCLE2_AUDIT_SYNTHESIS.md §3.1.4.
12. KL(Z‖q5^{⊗d}) + KL(MZ‖q5^{⊗d}) = 2 ln(1/F(M)). — "direct substitution" — integration/CYCLE2_BLACKBOARD.md §2.1.
13. Box-overlap criterion: B_w ∩ B_w' ≠ ∅ ⟺ M^T(w−w') ∈ {−2..2}^d, with overlap 7^{-d} Π max(0,3−|·|). — stated exact —
    integration/CYCLE1_BLACKBOARD.md §2 U-B1a.
14. Galois norm floor: for x ∉ I (C7^n), Π_{i=1}^3 |Φ_I^{σ_i}(x) − 1| ≥ 1 (nonzero algebraic integer of Z[u_1]); relies on "Stage 25
    Cycle 1 Thm 1" (Φ_I(x) ≠ 1 off I). True but shown useless as an obstruction (§4). — integration/CYCLE1_BLACKBOARD.md §2 U-B2b, §4.
15. Parity fact: every zero-sum triple in {0,±1,±3}^3 mod 7 contains an even number of ±3 (19/19). — exhaustive — synth/CYCLE2_AUDIT_SYNTHESIS.md.
Dual-track theorems as audited here (primary statements live in dual/, other reader):
16. S26-B1: 2k-th moment bound max_C B(C) ≤ 0.17218238 (2k=14), 0.14601904 (2k=18). — "100% CERTIFIED PASS", iv(50) DP —
    synth/CYCLE1_AUDIT_SYNTHESIS.md §2.1, synth/audit_cycle1_dual_out.json. Scope: generic M; not a deterministic all-M statement.
17. S26-B2: F(S_1S_2^{-1}) ≤ (1−δ_K)^{⌈r_mono/(4K^5)⌉}, log10 δ_K ≥ −19.8721 (K=2) … −113.1905 (K=5). — "airtight" per audit — same files.
18. S26-A1 six seals; S26-C1 identity; S26-C2-1, -2, -3, -4. — audited "CERTIFIED AIRTIGHT/TRUE" — synth/CYCLE2_AUDIT_SYNTHESIS.md §2–3.
19. Discrete isoperimetry |Z(M)−A| ≥ 3.571563^d from min(7,k+2) ≥ 3k^{log2(4/3)}. — verified k=1..7 — synth/CYCLE1_AUDIT_SYNTHESIS.md.
Certified numbers (exact solver, independently re-solved):
20. ϑ(Cay(Z_2411,F)) = 602.748975; M=3803: 438.684150; M=4201: 610.904638 (HiGHS Delsarte LP, two codes agree to 6 digits).
21. α of union of three specific [5,3]_7 codes (|∪|=1009) = 343 (CP-SAT OPTIMAL, two codes); generator matrices in cycle1_primal_summary.json.
22. α(C5 ⊠ H_cav) = 64 and 120 for two cavities of euler_d4_108 (CP-SAT OPTIMAL, two codes).
23. Full-Lovász linear quotients: explicit codes G41=[[3,4,1,2]] (ϑ(Q)·7 = 121.152193 = ϑ^4), G52=[[6,1,5,3,5],[2,6,1,1,0]]
    (ϑ(Q)·49 = 401.942659 = ϑ^5), G63 (ϑ(Q)=3.317667); 44/44 irreducible [6,3]_7 have ϑ(Q)=ϑ(C7); [8,4]_7: ϑ(Q)=5.216755.
    (Cayley LP; numerical-exact) — primal/verify_cycle2_primal.py lines 184–193; synth/audit_cycle2_primal_out.json.
24. ϑ and ϑ(complement) of C_9 (4.36009, 2.064178), Wagner_8 (3.414214, 2.343146), Asym7_tri_free (3.196558, 2.236068),
    C7_ear_9 (4.298084, 2.109916), Clebsch_16 (6.0, 2.666667). (Clarabel SDP, two codes.)
25. C7 ⊠ C7: α=10, ϑ=11.0069157; ⌈49/11⌉=5 > ϑ(C7bar)^2 = 4.451747.
Numerical/empirical only: all search ceilings (99/308/884; 97/284/824; 33.177/106.364/343.000; Mode A gain +0.232227); Schmidt-entropy
and Gowers figures; two-regime Gauss-sum "law"; "32% nucleus".

## 4. Mechanisms tried and how each ended
Upper-bound / structural (dual side, as visible from blackboards and audits):
- Relative Gowers U^3 rigidity (U-B2a): **refuted by counterexample** — on the C5 pinwheel tower U3 coherence falls 1.000→0.697→0.634→0.609
  and non-degenerate cube density stays O(1) (2.180), so any U^s-based statement also "proves" something false for C5^{2m} (Gate G1).
- Galois-conjugate norm floor on the Lovász potential (U-B2b): identity is true; **useless** because (i) below-ϑ sets have E[Φ]→0 so
  the floor is met trivially; (ii) at |I|=⌊ϑ^n⌋ the σ_2 conjugate has mean 2.6039^n, leaving slack 1.4296^n. Not proved impossible to
  repair; the stated repair ("conditioning on low-weight c_k(x)") was never tried.
- Bipartition/min-cut rank and Schmidt-entropy bounds (incl. joint H_four + min_cut_S, all cuts): **refuted by counterexample** on C5
  (irreducible [6,3]_5 codes; AsymS6 0.6215; MultiCode8; Fiber_EF63_d8 1.4744 > 1.4422). Blackboard says unbalanced cuts remained
  unrefuted; the audit's all-cuts construction then refuted those too.
- Mixed cubic C_{2,2,1} (O2-A): **killed**: collapses to a 2-point quantity when D_act=0; DC term dominates the floor by 14.3056^n;
  Bernoulli beats crystals. Replacement (centered ũ_2, k=3 quartic floor S26-C2-3) is true but, per audit, does not separate C5 from C7.
- Deterministic "r_mono large ⇒ small hole set": **false** (block-diagonal counterexample). Repair routes O1-A (Darmois–Skitovich
  stability), O1-B (Edmonds exchange / 3-block tilt) proposed; outcome is in dual/ (not my slice).
- k=2, r=11 co-normal target (Option 3): **reduced to an equally hard problem** (S26-C2-O3) and four classical families falsified.
  Not proved impossible: a non-LP, non-ϑ, non-minrank certificate of Θ(S_11) ≤ 11 is the residual requirement.
- S26-A1 seals on U-A: spectral sums, indefinite/Hadamard splits, non-normal matrices, pair-orbit Vrana, Choi maps — each **fails a
  calibration** (K_2, C5, S27⊠H27 soundness). The pair-orbit idea died because 14/49 of the diagonal IS pair weight of C7⊠C7bar lies on
  edges of C7.
Lower-bound (primal):
- Non-convex windows on over-packed cyclic lattices (L-A1): **killed by exact LP** on the tested lattices (Delsarte ϑ of the 1D Cayley
  graph < gate). General claim ("clique-vs-expander dilemma") is empirical over ~130 lattices, not a theorem.
- Rotating-wave phase modulation (L-A1b): **abandoned** ("narrowed"): works only with corner-critical short vectors, none found.
- Product templates + local positive-gain polymers (L-A2): **killed numerically** (CP-SAT Δ=0 up to large cavities). Not a theorem.
- Quadratic/Gold varieties and matrix pencils (L-B1): **killed numerically**; pencil case has an exact structural reason
  (quotient ≅ C7 ⊠ K_49, ϑ_w = 343ϑ = 1,137.96).
- Unions of dominating edge-free codes: 0/195, 0/26, CP-SAT 343 — numerical; later the shared-C_0 case got a **proof** (centered union
  theorem) but only for K below the stated thresholds.
- Chiral odd cubic graphs: abandoned (+0 over linear after SA).
- Cavity / Shannon disjoint-union lifting and Venn-atom cores from champions (L-B2): **killed numerically** (ϑ excess ≤ +0.464).
- Discrete phase-field solvers, continuous particle flow (4A): killed (search stalls 3.06–3.15); causes diagnosed, not theorems.
- Co-designed multi-subspace quotients (4B-2): half-rate zero gain (numerical SDP, +1e-6); [7,3]_7 gain +0.232227 not pursued to
  blow-up — **unfinished** (see §5).
- Ab-initio weighted cores Hbar ⊠ C7^d (4B-1): killed by search ceiling; no proof.
- Z_9 Frobenius layered construction: **proved impossible in the polynomial basis** (≤172 < 277); **not excluded** in general bases
  (≤280 vs need ≥277) and the radial certificate provably cannot close that window.

## 5. Unfinished threads and stated open questions
- Z_9-twisted construction in a non-polynomial F_7-basis: window 277 ≤ |S| ≤ 280 open; needs non-radial kernels or another method.
  primal/CYCLE3_SCALAR_TWISTS.md, primal/RADIAL_TWIST_LIMIT.md ("leaves open kernels depending on more than Hamming weight").
- Centered subspaces: "Common planes outside this list, translated subspaces, larger families and other constructions remain open";
  advice: search for a quotient family with maximum matching ≤ 6. primal/CYCLE2_COMMON_SUBSPACE.md.
- [7,3]_7 multi-subspace quotient with strict Lovász gain +0.232227 (3,775.37→3,855.03): proposed k=2 blow-up α_w(Q_pure^{⊠2})^{1/14}
  never run in this slice. primal/CYCLE2_REPORT.md §5.
- Dense [5,2]_7 / [7,3]_7 / [4,1]_7 quotients with ϑ(Q)·|U| = ϑ^d exactly: gates "≥34 in C9bar ⊠ Q([4,1]_7) (3.2706)", "≥16 in
  C9bar ⊠ Q([5,2]_7) (3.2753)", "24 for [7,3]_7 (3.2661)" (c2_opt4b_cores_exact_and_sym.py header) — searched by tabu/CP-SAT only at
  [4,1],[5,2]; [7,3] case not reported.
- Galois norm floor with conditioning on low-weight neighbour counts c_k(x): flagged as the only way the idea could live; not tried.
  integration/CYCLE1_BLACKBOARD.md §2 U-B2b.
- Option B of the Cycle 2 audit: matching upper bound |T_Z^{(3)}(I)| < 3/4 and non-Cauchy–Schwarz control of T_A*^{(3)} using positive
  triple weights. synth/CYCLE2_AUDIT_SYNTHESIS.md §5.
- Option A1: joint (M_2(H), D_act(V)) MacWilliams–Delsarte LP on the dual-code weight enumerator to get Θ_lin(C7) < ϑ(C7). Same file.
- Asymmetric Chernoff sharpening (up to 1.8796×) of S26-C2-1 "for Cycle 3". Same file §3.1.1.
- Non-self-adjoint idempotents / complement C*-algebra C*_IS(Gbar) with quotient in the submultiplicative direction; Pisier R_p+C_p
  quasi-norms: proposed in CYCLE1_BLACKBOARD §2 U-A1; the Cycle 1 audit's S26-A1 lists matrix seals but I see no explicit test of the
  operator-space/quasi-norm variant in this slice — dropped without a stated kill here (may be in dual/CYCLE1_REPORT.md).
- "C5 ⊠ H27 < 17.5 while S27 ⊠ H27 ≥ 27" toy litmus for any new spectral point: set up as a gate, never passed by anything.

## 6. Disagreements, overstatements, omissions inside this slice
- C7bar^4 calibration: primal/CYCLE1_REPORT.md headline says "16 direct (2.000), ϑ_w = 17.8065 (2.054208)"; the stored witness
  (primal/cycle1_primal_summary.json) and the independent audit (synth/audit_cycle1_primal_out.json) give α_w = 14, ϑ_w = 14.247152
  (rate 1.934336 / 1.942818). The 16 / 17.8065 figures have no witness on disk. The audit synthesis reports "verified ... 14 > 13.39"
  without flagging the difference.
- "32% critical nucleus": primal says first +1 gain at k_del=32 (V_cav=453); audit's two independent runs get Δ=0 at k_del=32
  (V_cav 443, 239) and it did not reproduce the +1. Audit prose still says the barrier is "independently reinforced". The existence of a
  +1 nucleus at 32 rests on the primal verifier alone; the *absence* of small nuclei is what both agree on.
- Tight-pair counts: primal 189 / 1,509; audit 188 / 1,507 (audit attributes 1,507 vs 1,509 to discrete vs inflated configuration).
- Prose vs JSON in primal/CYCLE2_REPORT.md: 303.20/295.44 vs exact 303.059/295.188; 2.0040^d vs 2.0018^d ({0,±3} comparison) vs
  2.29554^d (JSON, {±1,±3} comparison) — caught by synth/CYCLE2_AUDIT_SYNTHESIS.md.
- primal/CYCLE2_REPORT.md table row [8,4]_7: "single 12,525.43" next to "Mode A SDP 11,996.70 (gain +0.000001)" — internally
  inconsistent as printed (different base codes); JSON keeps only modeA_gain 1e-06.
- [5,2]_7 three-coset hole graph: primal "α(H)=147 OPTIMAL, total 294"; audit instance "FEASIBLE best 128, ub 131, total ≤ 278" — the
  audit summary table calls this "CERTIFIED AIRTIGHT" although it is a different instance and not OPTIMAL.
- R constant: dual/CYCLE1_REPORT.md prose 9.55679 vs exact 11.234898 (caught by audit).
- S26-B1 wording drift: CYCLE2_BLACKBOARD header calls it "unconditional all-codes ... beating full NL-1 edge tolerance"; the same
  blackboard §2.1 and the Cycle 1 audit §4 say it closes only *generic* M and that deterministic M is the open gap; and the blackboard's
  own block-diagonal counterexample shows the hole-density conclusion fails for some M with large r_mono.
- S26-C1 / S26-C2-3 are described in the Cycle 2 blackboard as "the sole surviving Gate-G1-clean nonlinear weapon"; the Cycle 2 audit
  shows the quartic floor holds equally on C5 under a non-degenerate kernel, i.e. the "C5-clean" property was an artefact of Z_2=Z_1=√5.
- Blackboard §4 (Cycle 2) says "only unbalanced cuts remain unrefuted"; the audit (§3.1.4) then refutes all cuts. A reader of the
  blackboard alone would think the thread is open.
- "Zero shared code": audits import nothing from primal/dual, but they read the tracks' JSON certificates as reference values
  (audit_thm_s26_b1(cert_b1), audit_lb1(primal_summary)), and audit_cycle1_primal uses the primal's Q_mats/Hs instances. Independent
  code, shared inputs.
- Both primal reports and both audits close with the opinion that the evidence "points strongly toward Θ(C7) < ϑ(C7)". That is an
  inference from failed searches at d ≤ 8; nothing in this slice is an upper bound below ϑ.
- The four post-cycle-2 notes (centered union theorem, nine-twist caps, radial limit) are filed at primal/ top level, not in a cycle
  directory, and are not mentioned in either audit synthesis in this slice (they post-date them). Whether later handoffs record the
  277–280 open window I cannot check from here.

## 7. Ideas worth a second look (my judgement)
**F1 — touches the Galois frontier directly. The three Galois conjugates of the Lovász kernel annihilate complementary frequency
classes.** audit_cycle1_blackboard_gates_out.json: 1+2σ_i cos(2πk/7) vanishes at k=±3 for σ_1, k=±2 for σ_2, k=±1 for σ_3. This is the
Gal(Q(cos 2π/7)/Q) ≅ Z_3 action as the multiplier k ↦ 2k on Z_7^×/±1. The Cycle 1 "U-B2b" attempt is an *earlier, physical-space
version of the Step 19 Galois obstruction*: it used the norm N(Φ_I(x)−1) ≥ 1 pointwise and failed for a quantitative reason (the σ_2
conjugate has mean (1+2σ_2)^n ϑ^n/7^n = 2.6039^n; note 1+2σ_2 = 5.49396 = Z_2 and the conjugate of ϑ under σ_2 is 7/Z_2 = 1.2741,
the "second positive root" in the brief). So the slack 1.4296^n in that kill *is* the conjugate root 1.2741 showing up: the kill and
the R7–R8′ obstruction are the same phenomenon. Worth stating explicitly in the new session, and worth one check: the kill used
unconditioned means; the frontier's J, J′ entropies are the conditioned versions the blackboard asked for and never ran.
**F2 — the multiplier-by-2 map on frequencies and the O2-A/S26-C1 machinery.** 2·{0,±1,±3}^n = A_n and the pair (μ_1, μ_2) with disjoint
zero sets (±3 vs ±2) is exactly the pair (Lovász kernel, its σ_2-conjugate). The killed cubic C_{2,2,1} mixed two conjugates; nobody
tried the fully Galois-symmetric trilinear form using all three conjugate kernels (zero sets ±3, ±2, ±1), whose Fourier support is
forced onto triples (ξ_1,ξ_2,ξ_3) with each ξ_i missing a different class. The audit's parity fact (even number of ±3 in every zero-sum
triple) is the first piece of such a calculus. Caution: the kill reason (i) (when D_act=0 the μ_1 factor is constant) would also apply
to any form containing μ_1 linearly.
**F3 — optimal face / Lovász duals of products.** Linear quotients with ϑ(Q(U))·|U| = ϑ(C7)^d exactly ([4,1], [5,2], [7,3] dense; all 44
[6,3] have ϑ(Q)=ϑ) are explicit low-dimensional sections on which the product Lovász value is attained, with primal optimal matrices
of size 343 or 2401 rather than 7^d. They are a cheap laboratory for (H×) and for the excess optimal face 7^n−5^n−2n: the face of
ϑ(C7^n) restricted to U-invariant matrices is the optimal face of the quotient. The block-diagonal Hermitian SDP in
c2_opt4b_multisubspace_sdp.py is the tool. Also the one genuine strict gain (+0.232227 on high-N_0 [7,3]_7, K=3) shows multi-subspace
quotients are *not* products at the level of ϑ — a concrete non-product Lovász dual in data over F_7; its dual certificate was never
examined.
**F4 — Lasserre level 2.** Nothing in this slice computes a hierarchy level above ϑ. But two results say where level 2 would have to
bite: (a) the Lovász Fourier identity (item 9) shows ϑ sees an edge of weight w only with weight u_1^w, i.e. ϑ is blind to full-weight
edges at rate 0.555^d; (b) the hyperuniform-glass diagnosis and S26-C2-3 say 2-point constraints are satisfiable by disordered
configurations while a negative 4-point term is forced on true independent sets. Both are arguments that the first useful constraint
is 3–4-point, which is what level 2 adds. The quotients of F3 make level 2 on C7^5/[5,2] (343 vertices) or C7^4/[4,1] computable.
**F5 — non-vertex-transitive gadgets already on disk.** C7_ear_9 has ϑ = 4.298084 and ϑ(complement) = 2.109916 = ϑ(C7bar) exactly; its
weighted optimum in d=3 is 10·ϑ(C7) via an embedded C7 ⊠ K10bar. This is a 9-vertex non-vertex-transitive graph with data in
Q(cos 2π/7), found a cycle before the Step 19 gadget G_9 (ϑ(G_9) = 1+ϑ(C7)). Check whether C7_ear_9 and G_9 are the same graph or
related; its adjacency is in c2_opt4b_abinitio_cores.cpp / verify_cycle2_primal.py.
**F6 — ghosts.** The Cycle 2 primal flow produced, constructively, the "ghost" the brief mentions: nonnegative M-point configurations
with E_act reduced by 99.4% and no independent set near M (d=3: best 32 of 33 with E_act 0.0056). The continuous Lovász primal
P_1^{⊗d} (Thm W21.3) and Bern(ϑ/7) are the two analytic ghosts used as kill tests; any new functional should be run against all three
(audit_cycle2_blackboard_gates.py has the harness).
**F7 — Fourier-shell dilution was already measured here.** Unweighted odd-n_3 share decays as (5/7)^d (66.4→43.4→25.0%); box-functional
turnover at d* = 12.956; weight-d edge blurring u_1^d. Consistent with the "dilution" closure this month; no contradiction.
**F8 — S26-C2-O3 as a template for an asymptotic-spectrum statement.** It says any spectral point Φ with Φ(C7^2) ≤ 11 obtained from a
co-normal target family forces Φ(C7bar^2) = 5 exactly, i.e. Φ(C7bar) = √5 — the top edge of the W32.3 window, the value of the
C5-homomorphism point. This is a sharp, checkable prediction about where a new spectral point must sit on the complement, and it ties
C7 to C5 (C7bar ≤_co C5 ≤_co C7). Compare with the Galois list (C3, C5, C9 lack the conjugate).
**F9 — the complement asymmetry (two non-edge orbits ±2, ±3 for C7 vs one for C5 and C7bar)** was noted as "the" structural difference
in Cycle 1 and the only attempt to use it (pair-orbit Vrana) died on a single computation (14/49). The two orbits are exchanged with
the edge orbit by the same multiplier map as in F1; an orbit-coloured (association-scheme, three-class) functional was not tried.

## 8. Objects and data on disk
Verifiers / certificates (exact, standard library):
- primal/verify_nine_twist_cap.py — 18-coefficient integer PSD kernel on F_7^6, ϑ(H) ≤ 9751/13. synth/check_nine_twist_spectrum.py — replay.
- primal/verify_frobenius_orbits.py — scalar-twist kernel (ϑ ≤ 69629/57), orbit conflict inventory for d=3,6, exact small optimum d=3.
- primal/verify_radial_twist_limit.py — six rational dual multipliers.
- primal/verify_common_subspace.py — exhaustive matching test, 8 common planes (generators listed in PLANES).
Engines:
- primal/c2_opt4b_multisubspace_sdp.py — exact Cayley LP ϑ(Q(U)); block-diagonalised Hermitian SDP for shared-C_0 multi-subspace
  quotients (up to 7,203 vertices); CP-SAT hole-graph audit.
- primal/c2_opt4a_dr_calibration.cpp — radix-7 FFT + exact projection onto the Lovász ellipsoid (RRR/DR); c2_opt4a_torus_particle_flow.cpp —
  FIRE flow with O(M^2 d) active-cone energy and zero-loss rounding; c2_opt4a_{motzkin_lovasz_admm,indep_lovasz_rrr,bragg_nucleation_rrr}.cpp.
- primal/c2_opt4b_{nondom,irred}_multisubspace.cpp — harvesting of irreducible non-dominating [5,2],[6,3],[7,3],[8,4]_7 codes;
  c2_opt4b_abinitio_cores.cpp, c2_opt4b_quotient_cores_deep.cpp, c2_opt4b_cores_exact_and_sym.py — weighted-core search on Hbar ⊠ C7^d
  and on full-Lovász quotients (template adjacencies for C_9, Wagner_8, Asym7_tri_free, C7_ear_9, Clebsch_16).
- primal/probe_la1_exact_cayley_gate.py, probe_nonconvex_bohr_diag.py — exact Delsarte LP for cyclic Cayley conflict graphs;
  probe_la2_*.py — elastic-slack LP and CP-SAT cavity search; probe_lb2_cavity_shannon.py — Shannon disjoint-union cavity lifting;
  probe_lb2_nonbaseR5_cores.py — Venn-atom weighted cores; probe_lb_quadratic_varieties.cpp, probe_lb1_*.{cpp,py}, analyze_lb_quotients.py.
- synth/stage26_preflight_harness.py — reusable calibration suite: C5, C6, C7, C7bar, C7⊠C7bar, Haemers-27, Schläfli-27, products;
  Gate-G1 C5 crystals (I_5^m, twisted, J_4, AsymS6, S_8, J_4^2, deletions) via pinwheel_switch/asymmetric_pinwheel_switch; C7 reference
  witnesses (10, 33, linear 343); Fourier diagnostics; evaluate_gate_ua(phi_fn) to test any candidate functional; break table d=1..25.
- synth/cycle2_preflight_suite.py — six GL_5(F_7) adversary matrices with Z(M), moments, F(M); min-cut Schmidt entropy; irreducible
  EF [6,3]_5 code G=[[1,0,0,2,1,1],[0,1,0,0,4,3],[0,0,1,4,2,4]]; continuous W21.3 primal check.
- synth/audit_cycle1_blackboard_gates.py — exact Gowers U^3 cube counts; Galois-potential diagnostics (three conjugates) per vertex.
- synth/audit_cycle2_blackboard_gates.py — mixed cubic/quartic potentials vs Bernoulli and continuous primal; MultiCode8 builder.
- synth/audit_cycle{1,2}_{dual,primal}.py — iv(50) re-derivations (Fujishige DP, KL–Shearer constants, symplectic kernel table,
  centered-ũ_2 evaluator eval_centered_u2_k3, build_c7_d4_108).
Data:
- primal/cycle1_primal_summary.json — lattice generators (M=2411, 3803, 4201), three [5,3]_7 parity-check matrices (Hs), three 4×4
  quadratic forms Q_mats for C7bar^4 (14-point witness), cavity results.
- primal/cycle2_primal_summary.json — all Cycle 2 primal numbers; template ϑ values; full-Lovász code N_0.
- synth/*_out.json — calibration values (ϑ, ϑ′, χbar_f for the suite), S26-B1 DP table 2k=4..20, per-crystal Gowers/Galois/Schmidt
  diagnostics, GL_5 adversary stats, S26-C2 constants in interval form.
- Explicit codes in source: G41, G52, G63, C0_4 in primal/verify_cycle2_primal.py (lines 184–213).
Missing: primal/probe_lb_quotients.json (referenced, absent); scratch outputs of weighted-core searches; no stored witness for the
"16 / 17.8065" C7bar^4 claim; Stage 25 champion files (euler_d4_108.json, d6_chiral_1118_champion.json, d7_chiral_3674_champion.json,
c7_d3_chiral_best.json) are read from research/04_specialized_attacks/stage25_theta_c7/primal/, not copied here.


---

<!-- ===== BEGIN B_cycles3-5 ===== -->

# Part B — Stage 26 cycles 3–5 (integration C3–C5 blackboards; primal cycle3_*/cycle4_*/cycle5_*/mixed700; synth cycle3_*/cycle4_*/cycle5_*/kernel700/mixed54/mixed700)

All paths relative to `research/05_exact_theta_stages/stage26_theta_c7/` unless stated. Written incrementally; running notes first, the eight required sections are assembled at the end (see "SECTIONS" heading).

## Running notes (in reading order)

### integration/CYCLE3_BLACKBOARD.md (read in full)
Board summary of Cycle 3. Decision table: (i) four-site Boolean (fourth-order) consistency route to exclude Lovász's objective CLOSED: upper desk built a simultaneous allocation for all fixed-cardinality rows (feasible lift), reviewer rebuilt incidence table (synth/cycle3_incidence); a weighted graph-specific equation still fails on the same triple distribution -> prioritise weighted constraints. (ii) positive skew does not isolate maximizing codes (products give positive skew at rate; uniform-composition slicing preserves a strict low-energy exponent). (iii) physical d=700 search: 144 two-slot cavity templates closed; broadened to whole product row -> six new rows, new 5-coordinate factor. (iv) order-nine twist search: polynomial basis cap 172 certified; every field basis cap 280 from scalar twists; needs own certificate screen before a search for 277 reps (primal/NINE_TWIST_CAP.md, CYCLE3_SCALAR_TWISTS.md — outside my slice).
Invention session: commuting Hall transports => every coordinate is a rounded circle character whose subgroup boxes cover the grid; optimal C5^2 line passes; all three max C7^2 classes are rounded cyclic packings but best regular cycle covers only 45 of 49 translations; rounded group action on a Cartesian product of independent codes splits, coverage fraction multiplies exactly: (45/49)^t on products of t max C7^2 codes. A 25-word C5^4-optimal code with trivial translation stabilizer has no rounded abelian labelling even on tensor powers (so "every optimizer admits commuting choices" dropped). Box-gluing identity (dual/cycle3_box_gluing): exact code size via suffix sets over prefix cliques; a proposed loss ≥5×previous max per two-coordinate extension FAILS on the 367-word code (367 > 11·33); "average normalized loss of five across even powers would still give Θ(C7) ≤ √11" — stated as a precise converse target. 12,005 tested cycle-promotion cases over a translated 108-word suffix code all too expensive (integral flow). Slack holonomy: odd cycles of the composed matching around seven layers each force a missing site; on the 33-word cube cycles (1,1,1,7) account for whole loss 4. Fibonacci/golden ratio: order-13 lattice 9 words, order-ten rounded cyclic packing 10 in the square; exact golden-ratio rate φ in a two-circle Fibonacci recurrence model. Twisted-cubic projective description; pointed heat variance monotone and multiplicative; ordinary averaged return at optimal NN kernel recovers Lovász ceiling; "strict decrease proportional to block length in the logarithm is the open step". Deformation: optimal unordered C7^2 packings have two path components exchanged by reflection, each containing 490 integer packings; opposite components share ≤6 integer centers, one vacancy suffices to pass. Finite converse α(C5^2⊠C7^2) ≤ 54 (51-word witness known) -> rules out a five-state relation with eleven transitions. Motzkin–Straus collision energy min = 1/α(C7^n); square-phase switching minimax 1/9 (direct interpolation 3/25). Six centered trits + check hold exactly 128 payloads; 729 need four check uses; min check cost per trit exactly log2/logΘ(C7). 3684-word Stage-22 nonlinear wrapper; single-sum seven-use graph Lovász number just below 3098; 672 two-layer families retimed ≤3840 words; 3904 = 7-use improvement threshold. XOR/popcount operator; 3430-word two-layer code, 5,880,735 pairs no conflict; 5-bit/3-use encoder (32 words); four-switch obstruction.

### integration/CYCLE4_BLACKBOARD.md (read in full) — dated Dec 10 2026, resumed from 19acfa5
d=700 lower bound advanced: 599 five-coordinate points replaced across 242 rows + 42 further rows; 360-digit M with 3.258840750715091243438808121824 < M^(1/700) < ...825. Two independent checkers; 205,088,467 side-row pairs and 242,011,000 terminal pairs; standalone Lean kernel replay proved both inequalities and strict improvement ("new physical geometry is certified by the finite checkers"; strongest full physical Lean bridge remains `ShannonC7.mixed700_role_seven_lower`). 92-label factor table; 14 physical modules kernel-replayed. Next: two-point / two-slot moves.
Binary: two-way packet design ceiling 3,601 (< existing 3,686-word 7-use code); 4,096-message encoder excluded in that model. Any 4096 encoder with 3-output section depending on 8 bits would give 112 words in C7^4 (108 known; Lean upper 114; "a later archived computation reports 112"). 3,904 needed in 7 uses to beat lower endpoint. Coset: 1,600 parents, 1,087 signed-coordinate classes; no quotient admits 11 complete cosets; 10 attained (3,430); 308 ten-coset seeds: freeing one site can't help.
Converse: conditioning on one word never decreases optimized Lovász bound; two marked words decrease it exactly for circular-distance patterns (2), (3), (1,3) (after deleting zero coords), gain ≥3/100 each; n=14 ⇒ ≤19,573,093 words for codes containing such a pair. Complementary graph forbidding these patterns still has Schrijver ϑ' exactly ϑ(C7)^n for n ≥ 4. Collective marking: signed binary Hamming code 2^57 words in 63 uses, single observation at origin certifies strict saving. **Theta optimal face: diagonal correlations at equality: one-letter marginals uniform; exactly the Fourier modes supported on ≥2 coordinates with a frequency ±3 somewhere can vary; affine dimension 7^n − 5^n − 2n** (dual/cycle4_theta_face — other reader's partition; board states "second investigator checked"). Conditional entropy bound: strict all-length theta deficit for each fixed binary input rank; robust codes at any rate below capacity with exactly uniform projections onto every small-fraction coordinate set. Separator counts: at rate ≥3.25884 almost every word has ≥exp(0.0005n) partners separated on ≤0.5% positions. Next: projections of many words into two complementary growing blocks; box-gluing loss.

### integration/CYCLE5_BLACKBOARD.md (read in full) — Dec 10 2026, resumed at 1dc30e7
New d=700 witness: retires 82 rectangles, adds 123 across six side books; rate strictly between 3.258840750758974434095161047464 and that +1e-30; 205,608,963 side pairs, 242,011,000 terminal pairs; Lean kernel checks integer comparisons with no axioms; reviewer certified optimal assignment of current side-profile menu across all 2^18 role choices. Public comparison: Sparks 3.258840746644975107662540776574; Ahmed 3.258840749111019675776102925275. Lean full geometry+encoder for earlier six-book certificate 3.258840750512030026069398059684: theorem `ShannonC7.mixed700_appended_lower` (3 standard axioms). 110-factor table passed 42 module replays; eight revised side books + terminal connection remain.
**Weighted observer packing phase law: Q(a) = min(Θ(C7), 7/(1+2a)) for 0<a<1** (prefix-shift construction + expurgation; converse by summing). a=3/5 → 35/11. Board selects a=9/16: fractional rate 56/17 ≈ 3.294117647; exact 3-use max 26 (no 27), square max 8. Pair LP with Fourier positivity + edge zeros + all translated observer inequalities has feasible arrays of mass ≥ 1+(238/243)[(56/17)^n −1] ⇒ rate exactly 56/17: this LP gate cannot give strict converse; Sherali–Adams lifts on subexponentially many literals + first-order moment positivity also satisfied by an extension with zero triple probability; excluded by partner-count consistency or squares of quadratics (i.e. second-order moment/Lasserre-2-type positivity). Ordered vs averaged supports. Faces: max reading at one observer max(1,(2a)^n/2) with ≥2 separators; 6 payload bits+parity first overload in 7 coordinates. Directional/causal theorem. Posterior. Boundary a→1: c_n ≤ log2 gives complement-heptagon capacity, c_n→∞ gives 7/3. Tolerance: at a=1/2 permitting excess (99/100)^n admits rate ≥10/3 > ϑ. Construction: 308 seeds two-site closure (13,860 cases); rolling max-cube family ceiling 98 in C7^4 (witness 98); five distinct completion books needed to exceed 99; a 78-word packing in C5⊠C7^3 would give ≥110 (archive has 74). Next session: test symmetrized pair array at 9/16 extends to triple distribution; squares of quadratics.

### primal/cycle3_atlas/README.md (read in full)
Induced union theorem: prefix cells z∈Z7^p with independent suffix sets Y_z; P_s allowed prefixes; physical graph induces W = ⊔_s G_s; x^{d+p} ≥ Θ(W) ≥ Σ_s Θ(G_s) (x=Θ(C7)). One prefix coordinate: Θ(W)=A+t·x, x^{d+1} ≥ A + t x. Paired catalysts: x^{d+p+1} ≥ A x + t x² + 7u (u induced complement heptagons, paired with adjoined heptagons; diagonal has 7 independent words). Prefix width 3 first admits induced pentagon, width 4 first admits complement heptagon. Finite: 367-word d=5 code: all five 1-prefix cuts common intersection empty, odd-path defects 0,0,5,5,2; all ten 2-prefix cuts every fiber has clique cover of size α(G_s); every single-copy sum exactly 367 ⇒ capacity of each of these 15 embedded unions exactly 367. Active test: planting an induced pentagon: min damage 5 over 4,033,680 placements (8,232-element orbit, 49 suffixes, 10 axis choices); need union damage ≤6 for three pentagons; only 38 placements have damage ≤6, no two jointly compatible ⇒ this orbit's 1-,2-,3-pentagon schemes ruled out on this seed. Open: other embeddings, larger coupled patches, other seeds. Pass condition B + r√5 > x0^5. "supplies no improved numerical lower or upper bound".

### primal/cycle3_bits/ (README, XOR_EMBEDDINGS, PAIR_DEPENDENT, FOUR_SWITCHES read in full)
- Footprint masks: XOR popcount 0/2/4. 4-bit XOR-lookup labels (0,1,5,7,15,12,8) with mask 0x11F; minimum widths 4 (lookup), 6 (small-popcount threshold), 5 (large-popcount), 7 (cyclically invariant distances) — proved (Gram matrix 8I+4A−2J rank 7; 4I−4A+J has eigenvalue 4−8cos(2π/7)<0).
- 3430-word two-layer code (coset_3430.txt): 5,880,735 pairs, zero conflicts, 172,186 pairs with exactly one separator; all 7 coordinate-deletion projections injective.
- Universally separating XOR differences lie in an affine hyperplane ⇒ such schemes carry ≤2^n messages in n uses.
- 8-word square code with 3 bits/2 uses; 5-bit/3-use encoder (rank4_32.json), addresses (t,b),(t,a),(t,a⊕b); from cube orbit 467 with (2,0,3) deleted; 7 of 1,016 archived 33-word reps pass even-multiplicity screen.
- Rank bound: 2^{k+1} ≤ 7d·floor(α(C7^{n−1})/d), d=2^{k−r}; 12-bit/7-use needs rank ≥4 at every coordinate.
- **All-rank-three model capacity bound: |C|^{1/n} < 3.2514** (Bessel + AM-GM over whole messages with handles; F=I+cA, c=5549581/10^7, q=(394,218,248,243,243,248,218); fourth root ≈3.25139719); if ≤11% coordinates have rank >3, rate <3.25884. Applies only to encoders of all 2^k payloads with linear local projections.
- Four-switch obstruction: four 32-word cube codes have ≥22 common occupied cells (parity on lines: Σ|3−a(y)| ≥49, 5+2U≥49); products ≥484 common observations; ≤4088 messages in the product-per-switch model. General: common intersection ≥ (8Σ|A_i| −980)/2.
- Collision energy C = ½ Σ_{d≠0} popcount(∧_i B_{i,L_i d}); checker check_xor_encoder.py.

### primal/cycle3_feedback/ (README, IRREGULAR, MARGINAL_DILUTION read in full; four_lines.cpp, check_irregular.py, check_switching.py, deterministic47.json, switch_certificate.json skimmed by name/role)
- **Finite theorem: 51 ≤ α(C5^2 ⊠ C7^2) ≤ 54** (ϑ = 5ϑ(C7)^2 ≈ 55.0346). Proof: tensor PSD kernel K=F5^⊗2⊗F7^⊗2 with rational c5=618033/10^6, c7=554958/10^6; a hypothetical 55-set has z^T K z = 55, but DC + two axis + two diagonal Fourier line contributions on integer histograms give ≥ 55 + 29453845169577534277/78125000000000000000000 > 55. Uses integrality of four projection histograms (n_i+n_{i+1} ≤16 axis; n_i ≤16 diagonal). Author checker (four_lines.cpp) + independent referee enumerating 12,320,868 diagonal and 28 axis vectors (synth/mixed54). Extension: α(J ⊠ C7^2) ≤ 54 for any finite J with ϑ(J) ≤ 5. Tier: exact integer proof with independent replay (not Lean).
- Excludes a regular eleven-way two-output-coordinate five-state (C5 ambiguity graph) transition construction (needs 55 triples). For rule j=f(y) (target independent of previous state): 4|E| ≤ 49·α(T)·min{4,ω(T)} ⇒ ≤49 transitions for T=C5; excludes regular outdegree 11 for C7, C9 and all odd antiholes.
- IRREGULAR: Perron roots: archived 51-relation ρ∈(10.205569430400, …401), rate 3.19461569369; repaired deterministic 47: ρ∈(10.273686147724,…725), rate 3.20525913893; archived unrestricted 47: ρ≈10.288514 (rate 3.207571388745). Reflection j→3−j of the 47-relation gives char poly t^5−14t^4+40t^3−20t^2+9t−4, ρ∈(10.295652798537,…538), rate 3.208683966759 (improves the archived catalyst, still far below 3.2588). Arbitrary time-dependent switching among listed generators + dihedral relabelings: rate ≤ √10.301 = 3.209517097633 (invariant-set certificate, 186 vertices). Exhaustive deletion/completion searches (664,548 and 106,062 maximal completions; 378 destination twists) found nothing better. All below the lower bound ⇒ this five-state feedback family is dead for improving Θ; stated scope: constructions introducing new (source, output) locations on both sides of an interface are outside the test.
- **MARGINAL_DILUTION (dilution — frontier-relevant):** For any independent I ⊂ H^m, 49 translates keyed by a∈F7^2 plus one guard block give 49|I| words with exactly uniform heptagon-pair marginal at every data block (even conditional on the original word). With polynomial keys over F_{7^u}, complete heptagon marginals on any t data blocks exactly uniform at negligible cost whenever t log m = o(m). Conclusion: "A per-block charge based only on the four unconditional projection histograms cannot supply a positive extensive loss"; a tensor upper bound "would require constraints on conditional fibers or higher-order Fourier coefficients". Sandwich 5Θ(C7)^2 ≤ Θ(H) ≤ 5ϑ(C7)^2.

### primal/cycle3_fibonacci/README.md (read in full; check.py, toral_recurrence.py, result json skimmed)
- 7^{1/φ} ≈ 3.328889 > ϑ: Fibonacci ratios from 13/21 on are impossible as k/n for 7^k-word codes (integer check 7^21·10^408 > 3317667207395^34). 8/13 is below ceiling: a [13,8]_7 linear independent code would give Θ ≥ 7^{8/13} ≈ 3.3117712551 (open; Stage 14/25 studied). No cyclic-shift-invariant (even constacyclic) [13,8]_7 subspace (ord_13(7)=12).
- **Galois/conjugate remark (frontier-relevant, earlier version of Step 19's obstruction):** "The archive proves that the Lovász number has irreducible polynomial t^3+7t^2−49t+49. Its other real root between −12 and −11 has greater absolute value. If a fixed [nonnegative integer transition] matrix had spectral radius ϑ(C7)^m …its characteristic polynomial would also vanish at the m-th power of that conjugate" ⇒ no single fixed finite nonnegative integer recurrence attains ϑ exactly (Non-Perron barrier, ShannonC7/NonPerronBarrier.lean). NOTE: here the obstructing conjugate is the NEGATIVE root (|·|≈11.6 > ϑ), not the second positive root 1.2741 used in Step 19.
- Fibonacci lattice rounding in the square: M=13 → 9 words (all 169 phases), M=21 → 9, M=10,s=3 → 10 (all 100 phases). 
- Exact theorem: rounded Fibonacci trajectories t_{j+2}=t_{j+1}+t_j on R/7Z have lim P_n^{1/n} = φ (proved both directions). First window (i,j,i+j+e): of 98 words exactly 16 can coexist. Powers-of-slope Fibonacci lattices collapse to two phases ⇒ ≤10 words in any dimension (odd M).
- Stage 23 Beatty tower: 105·10^{k−2} words in 2k coordinates (rate √10).

### primal/cycle3_rounding/README.md (read in full; check.py, result.json)
- Question: can a negatively correlated (determinantal) ensemble give ϑ-rate sets with subexponential conflict degree (then greedy cleaning ⇒ Θ=ϑ)? Result: for constant-intensity Hermitian DPP with diagonal p: M{p(D+1)−1} ≤ 2E Z ≤ M D p (D=3^n−1); at M=ϑ^{n+o(n)} conflict degree grows at rate 3ϑ/7 > 1. "This rules out the proposed typical sparse-conflict step for constant-intensity Hermitian DPPs" (proved; does not bound largest independent subset of a typical sample; rare samples allowed).
- Structured intensity: if π is a mixture of block-product laws with block size b, R_eff ≥ M/(α_b^{n/b}(1+d̄)). For the frozen 700 code: ≥14,431,734,882,300,087,966,573,161 components (b=1), ≥1,393,788,401 (b=2). Fixed block size + subexponential components ⇒ exponential conflicts at ϑ rate. Hidden-state chain with B boundary states: obstruction if Bα_b < r^b for some b.
- Additive tree increments: κ(π) ≥ (3/7)^n (proved). Escape example: increments uniform on {0,2,4} hide a 3^{n−1} independent subcode behind high collision count ("look for a short observable that colors the conflicts").
- Local holes: bounded-order anchor motifs that block nearly all of a cube need a nearby anchor: |T| ≥ (1−u/3^n)(3/2)^{εn}.

### primal/cycle3_trellis/ (ANY_ALPHABET, VARIABLE_GAINS read in full; prefix_encoder.py, verify_variable_gains.py, result json)
- Model: additive prefix encoder x_i = L_i x_{i−1} + a_i over F7^2, alphabets ≥11 points. **Theorem: any three-step window with 11-letter alphabets has two distinct input triples with confusable outputs throughout and identical final states (from every initial state); expurgated rate ≤ 1330^{1/6} < √11.** Uniform collision-count estimator certifies at most 11/√13 ≈ 3.050851. Exhaustive: 2,401 gains, 280,917 collision matrices. Scope: state-dependent alphabets, other alphabets, larger prefixes not covered. 1330^{1/6} ≈ 3.3167 is ABOVE the lower bound so the route is not killed for improving the lower bound, only for reaching √11.

### primal/cycle3_wrappers/ (all 10 md read in full; coset_3430.txt = 3,430 lines of 7 space-separated letters, the two-sum-layer code; archive_result.json keys stage22_function/stage22_release/gao/function_release_pool; 10 checkers + 1 cpp + png)
- README: centered-trit wrapper theorem: m centered payload trits + one heptagon check hold exactly 2^{m+1} messages (m ≥2). All 729 six-trit payloads need exactly 4 checks (capacities 128/304/584/729). r(m)=min{r: α(C7^r) ≥ 2^m}; lim r(m)/m = log2/logΘ(C7) (between ≈0.577978 and 0.586731). First unresolved: m=12 — seven checks suffice iff α(C7^7) ≥ 4096 (would give Θ ≥ 2^{12/7} ≈ 3.281341424). 3904 words in d=7 is the improvement threshold of the (then) lower endpoint. Wheel (cube-projection) graph has exact capacity 3. Wrapper ⇔ graph homomorphism from induced confusability graph on payload set to complement C7. A 3904-word 7-book with a missing check letter would contain a 6-letter book of ≥1302 words (rate >3.3044).
- TRIT_FUSION: exact optimum 2^{m−1}Ω(G,H), Ω(G,H)=max_A independent in G⊠H (|A|+|π_G A|), for m ≥ α(H)−1; general formula with f_m. Ω values: 4, 17, 66 for 0/1/2 free heptagon coordinates. (1+1/α(H))α(G⊠H) ≤ Ω ≤ 2α(G⊠H) ⇒ fused model has limiting rate exactly Θ(C7).
- SUM_LAYERS: fixed-sum layer in C7^7: cell count ≤3361; kernel bound 7^6/S_0 <3098 (≤3097); two sums at distance 1/2/3: 3284/3794/4327; three consecutive sums ≤ distance-2 bound. Fixed-sum blocks per-use rate <3.153014. 3904-word code on two layers at distance 3 needs ≥932 per layer. **Unrestricted consequence: M·max_s p_s ≤ (7^6/S_0)^b; at the current lower-bound rate the collision entropy of block-sum vector must exceed 0.33339 b bits.** One global checksum preserves exact capacity: α_n/7 ≤ A_n ≤ α_n. Fixed-checksum block widths 1..10 excluded for beating current rate; width 11 first open (bounds ≈3.252327 at 10, 3.269015 at 11, 3.297094 at 14).
- **CHECKSUM_THETA: exact Lovász number of the sum-zero layer G ⊂ C7^7: ϑ(G) = 7^6/(1+42a²+210a⁴+140a⁶+2a⁷), a=(2cos(π/7))^{-1} ≈ 3097.994** (four-character dual certificate in Z[u], u=2cos(2π/7); restriction of product kernel is optimal). For a family with rate → ϑ(C7), min-entropy of checksum vector ≥ (0.3563231 − o(1)) m nats for every 7-grouping. Tier: exact proof with integer checker (check_checksum_theta.py). NOTE: a non-product, vertex-transitive (on H) graph with data in Q(cos 2π/7) whose ϑ is computed exactly — relevant to the "gadgets"/H× frontier.
- PLANAR_CHECKS: max linear sum-zero code in C7^7 has 7^4=2401 words; exactly four classes (planar 7-point sets with distinct k-subset sums); 594 anchored candidates.
- COSET_PACKING: 3,430 = 10·7^3 words in sums {0,3} as full translates of a 3-dim B=ker A; exhaustive over 1,600 subspaces: none admits 11 cosets (5 admit 10, 44 admit 9); with a third sum still no 11; each ten-coset packing is insertion-maximal in the entire C7^7. SHA-256 of coset_3430.txt b12ef3dc…dbdc0.
- ARCHIVE: Stage-22 3,684-word functional code (thm_A2_func_c7_pow7_ge_3684), 3,686 best d=7 (two constructions, incl. Gao twisted 5+2); 23,720 confusable input pairs; check table not additive (four-word rectangle); max single-valued choice from union of function+release (4,589 rows) is exactly 3,684; signed-sum layer maxima table.
- TWO_LAYER_EXPERIMENT: 3,024-word construction (108 prefixes × 28); any independent-4-prefix × 3-suffix scheme ≤121·28 = 3,388; retiming one coordinate of three archived codes ≤3,840 over 672 families; successor to 3,904 must add ≥64 words on ≥32 new prefixes (Gao).
- DUAL_CHECKS: [13,8]_7 target: single-check test S(h) > 7^4 forbids 42 scalar compositions (matches Stage 25); explicit rank-5 dual with generalized Hamming weights (6,9,11,12,13) avoiding all 42 — but its kernel contains a ternary vector; two-line cap 5,700,458 < 5,764,801. "Whether an edge-free dimension-eight subspace exists remains open."
- WINDING: balanced permutation shell: 31 confusable words (29 zero-winding matchings = F8+F6, plus 2 rotations); ≤630 independent among 5040 permutations; transfer matrix T_w(a,b)=C(m,b)C(m−b,a−w), count tr(T_w^7). Open: whether obligatory circular flows constrain joint placement in arbitrary code (exponential loss needed).

### primal/cycle4_binary/README.md (read in full; check_rank_profile.py, check_cross_coupling.py, check_retentions.py)
- Any 12-bit/7-use encoder: joint-rank necessary condition 2^d ≤ f^{∘b}(⌊α_{7−b}/2^{12−d}⌋), f(k)=⌊7k/2⌋; minimum joint ranks for 1..6 selected coordinates: 4,5,8,8,10,12 (using ceilings 3,10,33,114,399,1333). A rank-8 triple forces an observation with ≥112 four-coordinate words (and ≥4 such observations); rank ≤7 forces ≥128 > 114. So a one-cross-bit 4096-encoder would give α(C7^4) ≥ 112 (known lower 108).
- Status of α(C7^4) upper: "The upper ceiling 114 is proved in the Lean kernel. The later Tier II report gives 112 from a C++ refutation of size 113 … attributed there to an external research volume, and this board has not replayed them."
- Two-way 5+5+2-switch family with fixed eight translations and half exchanges: all 65,536 polarity settings retain ≤3,601 messages (<3,686 existing). Fixed-32-book variants ≤4,052 (using 112) / 4,057 (using 114). Two observations exclude the full 4096 encoder even with free opposite translations. Open: other translations, half-partitions, broader two-way dependence.

### primal/cycle4_cosets/README.md (read in full; exact.cpp, search.cpp, survey.py, planes.py, triangles.py, replay.py + json)
- **Finite theorem:** for the four zero-sum linear [7,4] parents and all 1,600 hyperplanes B (1,087 signed-permutation classes), the largest independent union of complete cosets of B over ALL seven checksum layers is 3,430 (no 11-clique in any quotient compatibility graph; exhaustive colour-bounded clique search with node budgets, hardest classes 15, 16, 23). 308 ten-coset seeds: any single-site arbitrary physical replacement still ≤3,430. Continuation: bipartite conflict support ⇒ Σ f_s ≤ 10; improvement needs an odd cycle in the support. Linear subspaces outside the classification, smaller periods, varying occupancies open.

### primal/cycle4_physical/README.md (read in full; batch_replacements.py, search_replacement.py, terminal.py, verify_changes.py, physical_changes.json)
- d=700: Θ ≥ M^{1/700} > 3.258840750715091243438808121824 via 599 one-point substitutions in 242 rows (J fixed, Q increased) + 42 new rows from synth desk. Table of Q gains per book. All ten books exhausted the single-point move. Verifier tests 2,933,135 rectangle pairs touching 284 affected rows; untouched pairs inherited.

### primal/cycle5_cosets/README.md (read in full; check.py, verify.py, covers.jsonl, results.json, seeds.json)
- For each of the 308 ten-coset seeds, retaining any eight complete cosets caps the packing at 3,430 (all 13,860 two-release choices; pools of 2–14 syndromes covered by two translates of H{0,1}^7 ⇒ ≤686 replacement words). So reaching 3,686/3,904 must keep ≤7 full cosets of these seeds. Three-site release and other seeds open.

### primal/cycle5_physical/README.md (read in full; generate.py, start.py, verify.py, construction.json, joint_physical.json)
- **d=700 lower bound: 3.258840750758974434095161047464 < M^{1/700} ≤ Θ(C7)** (retire 82 rectangles, add 123 built from 46 explicit 5-coordinate factors; steps: enlarge rectangles, find unoccupied rectangles by mask intersection, min-cut role transfers, rigid translation of connected rectangle groups increasing Q). Packet SHA-256 435bda9f…57ca92. Tier: two independent physical verifiers + Lean arithmetic replay of endpoint inequalities (not full Lean geometry for this endpoint).

### primal/cycle5_sections/README.md (read in full; check_books.py, check_rolling.py)
- C7^4 (α between 108 and 114 Lean / 112 Tier-II). Rolling a 33-word cube by constant nonzero step: F_7 = 7ν_v(Y), max ν_v = 14 ⇒ ≤98 words, attained (orbit 215, v=(1,2,6)). Periodic 112-word packing: all four period components nonzero; each 32-band inclusion-maximal and ≥5 away from every 33-cube.
- Book theorem: a C7^4 packing of size >99 needs ≥5 distinct books on every axis (≤4 books ⇒ perfect graph ⇒ ≤3α(H)=99, via strong perfect graph theorem); with exactly five, layout must be AAABCDE, and F_7(A,A,A,B,C,D,E) = |A| + F_5(A,B,C,D,E) — reduces to packing in C5 ⊠ C7^3. A 78-word C5⊠C7^3 packing ⇒ ≥110 words in C7^4; 80 ⇒ 112; conditional upper α(C5⊠C7^3) ≤ 80 (using 112) or ≤81 (using 114). Archive has 74.

### primal/mixed700/ (README, ROLE_BOOKS, CYCLE3_ROLES, CYCLE3_NEW_FACTOR, CYCLE3_APPENDED_ROWS read in full; 15 json/py skimmed)
- Ladder of d=700 endpoints (all exact-integer, physically replayed): Sparks X002 3.258840746644975107662540776574; Ahmed 3.258840749111019675776102925275; whole books 3.258840750238792847802290239647; components 3.258840750456331762483223691858; role-specific two nodes 3.258840750457388115736651264134; min-cut rows 3.258840750499006377651695167198; width-7 horizontal replacement 3.258840750499041103495688991451; 54-operand-class joint selection 3.258840750502150136322809799879; new 45-word factor 3.258840750502206068598886398565; six appended rows **3.258840750512030026069398059684**.
- Structure: side books = lists of Cartesian products of 5-coordinate factors (BPZ base) with profile (J,Q); terminal recursion uses Q and J−Q differently (Tandon heterogeneous product on LVfa layout; 22,001 terminal rectangles, 242,011,000 pairs). Role-specific side codes legal provided the same physical code is used per (width, ordered operands, role) class.
- Negative/saturation: one-free-block augmentation: only two cavity sites (Ahmed rows 8371, 11667) in the width-9 books, mutually exclusive; two-slot test: 144 exact zero counts. Role search: second sweep of 54 classes × 6 linear scores no gain.
- Attribution to Ahmed, Sparks, LaVerdi, LVfa, Inan, Tandon, BPZ, k4its1t, Polak–Schrijver, Itty et al., Gao.

### synth/ (cycle3_cosets, cycle3_incidence, cycle3_minimax READMEs read in full; cycle3_deformation has no README — result.json + review.py skimmed; cycle4_kernel, cycle4_review, cycle5_kernel, cycle5_review, kernel700 (README, CAPACITY_BRIDGE, ROLE_EXTENSION), mixed54 (README, COVER_LIMIT), mixed700 README read in full; all 23 .lean files listed with theorem names, 0 `sorry`; py/cpp docstrings read; json keys inspected)
- cycle3_cosets: independent replay — ≤10 complete cosets in two layers for all 1,600 subcodes (567,975 recursive calls); 3,430 witness: any one letter determined by the other six; 15 of 21 erased pairs recoverable.
- cycle3_deformation (no README): independent replay: 980 maximum C7^2 packings, each of degree 40, 19,600 edges, components 490+490, reflection exchanges components.
- cycle3_incidence: **independent review confirms a FEASIBLE simultaneous four-point lift**: Stage-22 d=4 triple moments extend to local four-site Boolean laws satisfying all fixed-cardinality row equations at M=ϑ(C7)^4 (3,130 triple orbits; residual <1.96332e-8 corrected exactly with change <1.764e-10 inside slack ≥2.93e-8); tensoring preserves it in dimensions divisible by 4. So ordinary 4-site Boolean/cardinality consistency cannot beat ϑ. "Kernel-weighted localizing and conditioned PSD constraints require separate witnesses or obstructions."
- cycle3_minimax: independent proof that minimax of p^T Q p between the two ground-state components of C7^2 is exactly 1/9 (980 codes, 2,156 nine-shared edges, 240,100 opposite pairs each with a negative-definite 2-plane; boundary-pushing lemma).
- cycle4_review: independent d=700 verifier (205,088,467 side pairs; 242,011,000 terminal pairs) for 3.258840750715091243438808121824; **exceptional pairs in C7^14: code containing two words with difference pattern (2), (3) or (1,3) has ≤19,573,093 words (|C| < θ^14 − 3/100)** via residual-handle Bessel argument with rational enclosure of a; **ϑ′ of the exception-free strengthened graph equals ϑ(C7)^n for every n ≥4** (primal feasible nonnegative PSD translation kernels for n=4..7 with 35/56/84/120 shapes; tensoring).
- cycle4_kernel: Lean 4.32.2: integer bracket for cycle-4 M (no axioms); 92-label factor realization in C7^5; four appended rectangles physical; three assembled side books (J,Q) proved. Explicitly: "The corresponding physical existence claim for this M is supported by the two independent geometric verifiers" (i.e. NOT Lean).
- cycle5_kernel: Lean: remaining three cycle-3 side books (45 modules, 877.96 s; axioms propext, Classical.choice, Quot.sound) ⇒ with terminal adapter and capacity bridge, **Θ(C7) > 3.258840750512030026069398059684 unconditionally in Lean** (`ShannonC7.mixed700_appended_lower`, synth/cycle5_review/RepositoryAppendedEndpoint.lean; reports terminal_kernel_report.json, repository_kernel_report.json). Cycle-5 integer bracket at N=3258840750758974434095161047464 in Lean (no axioms). 110-label realization verified (2,053 positive separating pairs; 42 modules); "The side and terminal theorems still need to be instantiated with the cycle-5 rows to derive the current cycle-5 lower bound in Lean."
- cycle5_review: independent physical replay of cycle-5 packet (result SHA c0dad8cc…ad45e9); **menu optimality**: published assignment maximizes terminal mass over all 2^18 profile choices (interval-arithmetic derivative signs; four assignments tie); independent exhaustive proof that the quiet three-use problem at a=9/16 has max 26 (no 27; 141,008 starts).
- kernel700: Lean unconditional theorem Θ(C7) > 3.258840750499006377651695167198 (`ShannonC7.mixed700_lower`; full physical release, 4,410 jobs, axioms propext/Classical.choice/Quot.sound; built on Sparks X002 proof generators + BPZ ShannonBounds); role-seven: `ShannonC7.mixed700_role_seven_lower` at 3.258840750499041103495688991451. Later variants (three-role, 45-factor, appended rows) at kernel700 stage: conditional Lean encoders only (upgraded to unconditional for appended rows in cycle5_kernel/cycle5_review). CapacityBridge: `ShannonC7.shannonCapacity_eq_shannonBounds`.
- mixed54: independent α(C5^2⊠C7^2) ≤ 54 (12,320,868 diagonal profiles; short certificate with 483 vectors); **extension: α(H⊠C7⊠C7) ≤ 54 for every finite H with ϑ(H) ≤ 15312632046687/3062500000000 ≈ 5.000043117285551**. COVER_LIMIT: Proposition: S ⊆ Z7^m with α(C7^m[S]) ≤ k ⇒ |S| ≤ k²2^m; hence averaging the finite catalyst bound over a fractional cover of all suffix vertices by bounded-ϑ pieces can never beat exponential rate 7/2 — route closed for full covers; conditional covers of occupied suffixes/overlap corrections not covered.
- mixed700 (synth): independent stdlib-only replay of every rung of the ladder up to 3.258840750512030026069398059684 (433 physical families; 204,579,724 side-row pairs; 242,011,000 terminal pairs); describes the physical counting argument in five steps.

---------------------------------------------------------------------------------------------------

# SECTIONS

## 1. Coverage

Slice: `integration/CYCLE3_BLACKBOARD.md`, `CYCLE4_BLACKBOARD.md`, `CYCLE5_BLACKBOARD.md`; `primal/cycle3_{atlas,bits,feedback,fibonacci,rounding,trellis,wrappers}`, `primal/cycle4_{binary,cosets,physical}`, `primal/cycle5_{cosets,physical,sections}`, `primal/mixed700`; `synth/cycle3_{cosets,deformation,incidence,minimax}`, `synth/cycle4_{kernel,review}`, `synth/cycle5_{kernel,review}`, `synth/kernel700`, `synth/mixed54`, `synth/mixed700`.

File counts: 3 integration md + 224 files in the primal/synth directories = 227. By type in the primal/synth directories: 46 md, 1 txt, 83 py, 7 cpp, 23 lean, 63 json, 1 jsonl, 1 png. (So 49 md + 1 txt documents.)

Read in full: all 49 Markdown files (every one listed in the running notes). `coset_3430.txt`: data file, head read (3,430 lines, each a 7-letter word of the two-sum-layer code).
Skimmed, not read line by line: 83 py / 7 cpp (first docstring/comment of each read; bodies read only for mixed700 saturation checkers' headers); 23 Lean files (theorem names and sizes; no `sorry` in any); 63 json + 1 jsonl (top-level keys of ~15; the rest are masks, 360-digit integers, kernel reports, certificates); `cube_projection.png` not opened (figure of the cube→hexagon projection).
Not run: nothing was executed other than cat/grep/ls. No verification was re-run; every tier below is as the source states.
Not read (outside slice, although cited heavily by the slice): everything in `dual/` (cycle3_box_gluing, cycle3_energy, cycle3_twistor, cycle3_pointed_flow, cycle3_deformation, cycle4_upper, cycle4_theta_face, cycle5_observers, cycle5_collective), `primal/NINE_TWIST_CAP.md`, `primal/CYCLE3_SCALAR_TWISTS.md`, `integration/RESEARCH_DECISION.md`, `STANDING_RESEARCH_PROMPT.md`. Statements about those appear here only as the three blackboards report them.

## 2. Chronological account

**Cycle 3 (undated in the blackboard; files dated Dec 10 2026).** Goal stated: "matching achievability and converse for a specified value of the unrestricted capacity".
- Upper side: the fourth-order Boolean consistency route was closed by exhibiting a feasible lift (independently rebuilt, synth/cycle3_incidence). Skew/selection arguments shown not to isolate maximizers. A series of "invention" probes: commuting Hall transports (coverage (45/49)^t on products), box-gluing identity and slack holonomy, Fibonacci/golden-ratio models, twisted-cubic projective picture, pointed heat flow, deformation components of C7^2 packings (2 components × 490), Motzkin–Straus collision energy with exact minimax 1/9, DPP rounding (closed), marginal dilution.
- Finite theorems: α(C5^2⊠C7^2) ≤ 54 (and for any J with ϑ(J) ≤ 5); exact ϑ of the sum-zero layer of C7^7 (≈3097.994); classification of linear sum-zero [7,4] codes (4 classes); 3,430-word complete-coset optimum; centered-trit wrapper theorem 2^{m+1}; three-step collision theorem for 11-letter prefix encoders (rate ≤1330^{1/6}); rank-three lookup model rate <3.2514; four-switch obstruction; XOR-width minima.
- Lower side (d=700): mixing Ahmed + Sparks books on the LVfa layout: ladder from 3.25884075023… to 3.258840750512030026069398059684 (whole books → components → role-specific → min-cut rows → three roles → new 45-word factor → six appended rows). Lean: unconditional theorem at the min-cut rung 3.258840750499006… and the one-role rung 3.258840750499041….
- Five-state feedback catalysts: best 3.208683966759 (reflected 47-relation); switching cap 3.2095.

**Cycle 4 (Dec 10 2026, from commit 19acfa5).**
- d=700: one-point substitutions raising Q at fixed J (599 in 242 rows) + 42 new rows ⇒ 3.258840750715091243438808121824. Lean: integer bracket; 92-label factor table; 3 side books.
- Binary: joint-rank table for any 12-bit/7-use encoder; link to α(C7^4) ≥ 112; two-way packet family ceiling 3,601.
- Cosets: full-coset optimum 3,430 over all seven layers for all 1,087 classes; one-site repairs closed.
- Upper (reported from dual/, checked in synth/cycle4_review): one marked word never helps; two marked words help exactly for patterns (2),(3),(1,3) with gain ≥3/100 ⇒ ≤19,573,093 at n=14; exception-free graph still has ϑ′ = ϑ^n for n ≥4. Collective marking (2^57 Hamming example). Theta optimal face dimension 7^n − 5^n − 2n. Conditional-entropy stability bound and the robust-code counter-construction. Separator counts (≥exp(0.0005n) near partners at rate ≥3.25884).

**Cycle 5 (Dec 10 2026, from commit 1dc30e7).**
- d=700: 82 retired / 123 added rectangles incl. rigid translations of rectangle groups ⇒ 3.258840750758974434095161047464 (two physical verifiers; Lean integer bracket only). Lean full physical theorem for the earlier six-book endpoint 3.258840750512030026069398059684 (`ShannonC7.mixed700_appended_lower`). 2^18 role-menu optimality.
- Upper (reported from dual/): weighted observer packing phase law Q(a)=min(Θ(C7), 7/(1+2a)); a=9/16 test (rate 56/17; exact cube max 26, square max 8); pair-LP + all observer inequalities admits rate exactly 56/17 (gate closed); Sherali–Adams lifts satisfied by a zero-triple extension, which is excluded by squares of quadratics / partner-count consistency; faces, triple masks, directional/causal theorem, posterior, boundary a→1 and tolerance results.
- Constructions: two-site coset release closed (13,860 cases); rolling cube family ≤98 in C7^4; five-book theorem and reduction to C5⊠C7^3.

## 3. Results that stand (statement — tier as source states — path)

Lower bounds / constructions
1. Θ(C7) > 3.258840750758974434095161047464 (d=700 code, 360-digit M). Tier: two independent exact physical verifiers (205,608,963 side pairs + 242,011,000 terminal pairs) + Lean kernel check of the integer root bracket only; full Lean geometry NOT done for this endpoint. `primal/cycle5_physical/README.md`, `synth/cycle5_review/README.md`, `synth/cycle5_kernel/README.md`. (Superseded later by C23 = 3.2588407547461085 per CLAUDE.md.)
2. Θ(C7) > 3.258840750715091243438808121824 (cycle 4). Same tier (two verifiers + Lean integer bracket). `primal/cycle4_physical/README.md`, `synth/cycle4_review/README.md`, `synth/cycle4_kernel/README.md`.
3. Θ(C7) > 3.258840750512030026069398059684. Tier: **Lean 4.32.2 unconditional**, theorem `ShannonC7.mixed700_appended_lower` in the repository capacity definition, axioms propext/Classical.choice/Quot.sound, standalone leanchecker replay. `synth/cycle5_review/RepositoryAppendedEndpoint.lean`, `synth/cycle5_review/README.md`, `repository_kernel_report.json`. (Build depends on external pinned Ahmed/Sparks/BPZ sources and scratch object trees not stored in the repo.)
4. Θ(C7) > 3.258840750499041103495688991451 (`ShannonC7.mixed700_role_seven_lower`) and > 3.258840750499006377651695167198 (`ShannonC7.mixed700_lower`). Tier: Lean unconditional, same axioms. `synth/kernel700/{RepositoryRoleSevenEndpoint,RepositoryEndpoint}.lean`, `CAPACITY_BRIDGE.md`, `ROLE_EXTENSION.md`.
5. `ShannonC7.shannonCapacity_eq_shannonBounds` (repository capacity = BPZ ShannonBounds capacity for every finite simple graph). Lean. `synth/kernel700/CapacityBridge.lean`.
6. Optimality of the published side-profile assignment over all 2^18 role choices of the cycle-5 menu. Exact interval arithmetic, independent reviewer. `synth/cycle5_review/check_menu.py`, README.
7. 3,430-word independent set in C7^7 (two sum layers 0,3; every single coordinate determined by the other six). Physically verified by two programs. `primal/cycle3_wrappers/coset_3430.txt`, `COSET_PACKING.md`, `synth/cycle3_cosets/`.
8. 3,024-word two-layer construction (maximal by insertion). `primal/cycle3_wrappers/TWO_LAYER_EXPERIMENT.md`.
9. 98-word rolling code in C7^4 (orbit 215, v=(1,2,6)). `primal/cycle5_sections/README.md`.
10. Five-bit / three-use Boolean encoder with rank-4 addresses (32 words); 3-bit / 2-use 8-word square code. `primal/cycle3_bits/rank4_32.json`, `PAIR_DEPENDENT.md`.
11. Reflected five-state catalyst: Perron root in (10.295652798537, 10.295652798538), rate 3.208683966759… (improves archived 3.207571388745). Exact integer root checks. `primal/cycle3_feedback/IRREGULAR.md`.

Exact finite upper bounds / classifications
12. 51 ≤ α(C5^2 ⊠ C7^2) ≤ 54; α(H ⊠ C7^2) ≤ 54 whenever ϑ(H) ≤ 15312632046687/3062500000000. Exact rational proof, two independent programs. `primal/cycle3_feedback/README.md`, `synth/mixed54/README.md`.
13. ϑ(G) = 7^6/(1+42a²+210a⁴+140a⁶+2a⁷), a = 1/(2cos(π/7)), for G = C7^7 induced on the sum-zero hyperplane (≈3097.994; α(G) ≤ 3097). Exact (primal product kernel + four-character dual in Z[2cos(2π/7)], integer checker). `primal/cycle3_wrappers/CHECKSUM_THETA.md`.
14. Sum-layer caps in C7^7: one sum 3097; two sums at distance 1/2/3: 3284/3794/4327; three consecutive sums ≤3794; per-use fixed-sum rate <3.153014; fixed-checksum blocks of width 1–10 cannot beat the (then) lower endpoint, width 11 open. Exact rational. `SUM_LAYERS.md`.
15. Unrestricted necessary condition: for any code in 7b uses, M·max_s p_s ≤ (7^6/S_0)^b; min-entropy of the checksum vector ≥ (0.3563231 − o(1)) m nats for any family with rate → ϑ; collision entropy >0.33339 b bits at the then-current lower rate. Proved. `SUM_LAYERS.md`, `CHECKSUM_THETA.md`.
16. lim A_n^{1/n} = Θ(C7) where A_n = max independent set with total sum zero (one global checksum is free). Proved. `SUM_LAYERS.md`.
17. Max linear sum-zero independent code in C7^7 has 7^4 words; exactly four equivalence classes. Exhaustive enumeration + independent check. `PLANAR_CHECKS.md`.
18. Largest independent union of complete cosets of any hyperplane B of those four parents (1,600 subspaces, 1,087 classes), over all seven sum layers, is 3,430; each ten-coset packing insertion-maximal in C7^7; 308 seeds: one-site and two-site arbitrary physical repairs keep ≤3,430. Exhaustive exact search with independent replays. `primal/cycle4_cosets/README.md`, `primal/cycle5_cosets/README.md`, `synth/cycle3_cosets/README.md`.
19. Centered-trit wrapper: m centered trits + one heptagon check hold exactly 2^{m+1} messages; general fusion optimum 2^{m−1}Ω(G,H); r(m) = min{r: α(C7^r) ≥ 2^m}; lim r(m)/m = log 2/log Θ(C7); the fused model has limiting rate exactly Θ(C7). Proved; finite checkers. `primal/cycle3_wrappers/README.md`, `TRIT_FUSION.md`.
20. Cube-projection wheel graph has capacity exactly 3. Proved. `primal/cycle3_wrappers/README.md`.
21. Induced union theorem: x^{d+p} ≥ Θ(W) ≥ Σ_s Θ(G_s); one prefix coordinate Θ(W) = A + t·x; paired catalysts x^{d+p+1} ≥ A x + t x² + 7u. Proved. The 15 one-/two-prefix atlases of the 367-word d=5 code each have capacity exactly 367 (finite check). `primal/cycle3_atlas/README.md`.
22. Rank bound for binary-address encoders 2^{k+1} ≤ 7d⌊α(C7^{n−1})/d⌋; a 12-bit/7-use encoder needs rank ≥4 at every coordinate; joint ranks ≥ 4,5,8,8,10,12 for 1..6 coordinates; a rank-8 triple forces ≥4 observations each carrying 112 words of C7^4. Proved from α ceilings 3,10,33,114,399,1333. `PAIR_DEPENDENT.md`, `primal/cycle4_binary/README.md`.
23. All-rank-three lookup model: |C|^{1/n} < 3.2514; ≤11% higher-rank coordinates ⇒ rate <3.25884. Proved (Bessel/AM-GM, exact rationals). `PAIR_DEPENDENT.md`.
24. Four 32-word cube codes share ≥22 occupied cells; product-per-switch 12-bit encoders carry ≤4,088 messages. Proved. `FOUR_SWITCHES.md`. Two-way 5+5+2 family (fixed eight translations): ≤3,601 over all 65,536 settings. Exhaustive. `cycle4_binary/README.md`.
25. XOR/popcount label widths for the heptagon: 4 / 6 / 5 / 7 bits (lookup / small-popcount / large-popcount / cyclic-invariant). Proved. `XOR_EMBEDDINGS.md`.
26. Three-step collision theorem for additive prefix encoders with ≥11-letter alphabets over F7^2; expurgated rate ≤1330^{1/6}; uniform collision estimator ≤11/√13. Proved + exhaustive replay. `primal/cycle3_trellis/`.
27. Five-state feedback: regular outdegree 11 with T=C5 impossible; for j=f(y): 4|E| ≤ 49α(T)min{4,ω(T)}; time-dependent switching among listed generators ≤√10.301. `cycle3_feedback/README.md`, `IRREGULAR.md`.
28. Rounded Fibonacci toral trajectories: lim P_n^{1/n} = φ exactly; first window max 16 of 98. Proved + finite. Fibonacci ratios F_{m−1}/F_m from 13/21 on impossible as log_7 rates; no (consta)cyclic [13,8]_7. `cycle3_fibonacci/README.md`.
29. Constant-intensity Hermitian DPPs at ϑ-rate have exponentially many conflicts per word (rate 3ϑ/7); block-product mixture component bound R_eff ≥ M/(α_b^{n/b}(1+d̄)); additive-tree κ(π) ≥ (3/7)^n. Proved. `cycle3_rounding/README.md`.
30. Marginal dilution: any code can be padded (rate-preservingly) to have exactly uniform heptagon marginals on any t blocks with t log m = o(m). Proved. `cycle3_feedback/MARGINAL_DILUTION.md`.
31. Cover limit: α(C7^m[S]) ≤ k ⇒ |S| ≤ k²2^m. Proved. `synth/mixed54/COVER_LIMIT.md`.
32. C7^4: rolling 33-cube ≤98 (max matching number 14 over 1,016 orbit reps × 171 directions); >99 words needs ≥5 distinct books per axis; five books ⇒ AAABCDE and F_7 = |A| + F_5; 78-word C5⊠C7^3 packing ⇒ 110 in C7^4. Proved (uses strong perfect graph theorem) + finite checks. `primal/cycle5_sections/README.md`.
33. Balanced permutation packet: 31 confusable words (29 = F_8+F_6 zero-winding); ≤630 independent among 5040; transfer formula tr(T_w^7). `WINDING.md`.
34. Feasible four-point lift at ϑ(C7)^4 (all fixed-cardinality rows), tensor-stable. Exact with algebraic bounds; independent review. `synth/cycle3_incidence/README.md`.
35. Minimax collision energy between the two phases of C7^2 is exactly 1/9; 980 maximum packings, two components of 490. Two independent proofs/enumerations. `synth/cycle3_minimax/README.md`, `synth/cycle3_deformation/result.json`.
36. Codes in C7^14 containing an exceptional pair ((2),(3),(1,3)) have ≤19,573,093 words; ϑ′(exception-free strengthened graph) = ϑ(C7)^n for all n ≥4. Independent rational check. `synth/cycle4_review/README.md`, `check_pair_upper.py`.
37. Quiet three-use problem at observer weight 9/16: max exactly 26. Independent exhaustive C++. `synth/cycle5_review/check_quiet_cube.cpp`.
38. [13,8]_7: 42 forbidden single-check compositions (matches Stage 25); explicit dual passing all single checks and generalized-weight constraints but excluded by a two-line cap 5,700,458 < 7^8. Exact. `DUAL_CHECKS.md`.
Reported on the blackboards from `dual/` (other reader's partition; tier as the board states): theta optimal-face affine dimension 7^n − 5^n − 2n ("second investigator checked"); phase law Q(a) = min(Θ(C7), 7/(1+2a)) ("referee independently checked the construction"); pair-LP feasible mass 1+(238/243)[(56/17)^n − 1]; separator counts exp(0.0005n).

## 4. Mechanisms tried and how each ended

Upper-bound / converse mechanisms
- Four-site Boolean (Sherali–Adams-type) consistency against ϑ: **proved unable** — explicit feasible lift at ϑ^4, tensor-stable (synth/cycle3_incidence). Left open there: kernel-weighted localizing and conditioned PSD constraints.
- Per-block integer-marginal Fourier charge (the 54-bound technique) tensored over blocks: **proved unable** — marginal dilution makes all unconditional projection histograms uniform at zero rate cost (MARGINAL_DILUTION.md). Hidden assumption that failed: that non-uniform block marginals recur in every block.
- Averaging the 54 catalyst bound over covers of C7^m by bounded-ϑ pieces: **proved unable** for full fractional covers (rate floor 7/2; COVER_LIMIT.md). Conditional covers of occupied suffixes not addressed (abandoned, no stated follow-up in slice).
- Single marked word conditioning: never decreases ϑ (C4 board). Pair conditioning: gains only for three patterns; exception-free graph has ϑ′ = ϑ^n ⇒ **pairwise marking cannot give a rate gap** (proved, n ≥ 4).
- Local crowding / observer-load inequalities (Cycle 5): pair LP with all translated observer inequalities has rate exactly 56/17 at a=9/16; SA lifts on subexponentially many literals also satisfied ⇒ **gate closed at pair/first-moment level**. What survives per the board: partner-count consistency and positivity of squares of quadratic polynomials (i.e. second-order moment constraints) exclude the zero-triple extension. Left as "next session", not finished in this slice.
- Skew / record-selection arguments: products and uniform-composition slicing defeat them (C3 board) — closed.
- Commuting transports / rounded group actions: exact product law (45/49)^t but a C5^4 optimal code with trivial stabilizer has no rounded abelian labelling ⇒ "every optimizer admits commuting choices" **refuted**; selection theorem for *some* near-rate codes left open.
- Box-gluing loss: proposed "loss ≥ 5× previous maximum per two-coordinate extension" **refuted** by 367 > 11·33; averaged version (would give Θ ≤ √11) remains an unproved target. Slack holonomy gives exact lower certificates on small cases; forcing enough odd cycles on large powers is open.
- Fixed checksum layers / wrappers: single sum, two sums at distance 1 or 2 **proved unable** to reach 3,904 in d=7 (even jointly across blocks); two sums at distance 3 survive (cap 4,327; needs ≥932 per layer).
- Complete-coset constructions on the four zero-sum parents: **proved capped at 3,430** incl. one- and two-site repairs; three-site and other periods open.
- Boolean-lookup encoders: universal-XOR schemes ≤2^n; rank-3 lookups <3.2514; product-per-switch ≤4,088; two-way family ≤3,601 — each **proved** for its stated family; coupled blocks / other translations open.
- Five-state feedback catalysts (C5 ambiguity graph): regular 11-out impossible (54-bound); exhaustive local searches top out at 3.2087; switching ≤3.2095 — **dead for improving the lower bound within the tested generators**.
- Eleven-letter additive prefix encoders: cannot reach √11 (≤1330^{1/6} ≈ 3.3167) — only the √11 target is killed; cap is above the lower bound.
- DPP / negatively-correlated rounding to ϑ-rate codes: **proved unable** for constant-intensity Hermitian DPPs and for fixed-block product mixtures with subexponentially many components. Growing blocks or exponentially many components remain possible.
- Fibonacci/golden-ratio: 7^{1/φ} > ϑ impossible; rounded-trajectory model has rate φ only; Fibonacci lattices ≤10 words. Closed except the [13,8]_7 linear target (open).
- Passive/active fiber atlases on the 367 code: all 15 atlases have capacity exactly 367 (clique covers); pentagon planting on the tested orbit costs ≥5, three pentagons infeasible — closed for that orbit/seed; other embeddings/seeds open.
- Winding/circular-flow obstruction on balanced shells: only finite controls; no exponential loss proved (**unfinished**).
- Pointed heat flow, twisted-cubic incidence, shared-film energy: reported on the C3 board as recovering ϑ or needing an "open step"; no bound obtained (details in dual/).

Lower-bound mechanisms (d=700)
- Whole-book / component / min-cut row mixing of Ahmed + Sparks; role-specific side codes; cavity filling; appended rows; one-point Q-raising substitutions; role transfers; rigid group translations. Each produced a verified increment (1e-9 … 1e-11 scale). Each has an explicit saturation statement: one-block and two-slot cavity tests zero; single-point move exhausted on all ten books; 2^18 menu optimal. Remaining stated moves: two mutually blocking points / two factor slots together; new profiles/grammar.

## 5. Unfinished threads and stated open questions
- "Whether an edge-free dimension-eight subspace [of F7^13] exists remains open" — would give Θ ≥ 7^{8/13} ≈ 3.3117712551. `primal/cycle3_wrappers/DUAL_CHECKS.md`, `primal/cycle3_fibonacci/README.md`.
- α(C7^7) ≥ 4096? (twelve centered trits with seven checks; Θ ≥ 3.281341424.) Two sum layers at distance 3: cap 4,327 vs constructions 3,430 — undecided. `cycle3_wrappers/README.md`, `SUM_LAYERS.md`.
- α(C7^4): 108 ≤ α ≤ 114 (Lean) / 112 (Tier II, "this board has not replayed"). Routes: find 78–80-word packing of C5⊠C7^3 (archive 74); a 12-bit encoder section. `cycle5_sections/README.md`, `cycle4_binary/README.md`.
- Fixed-checksum block of width 11 (first width the kernel test leaves open; bound ≈3.269015) and one checksum over 14 positions (≈3.297094). `SUM_LAYERS.md`.
- Three-site coset release; ten-coset seeds beyond the 308; "a three-dimensional independent period outside all four classified zero-sum parents"; odd-cycle supports for partial coset occupancies. `cycle4_cosets/README.md`, `cycle5_cosets/README.md`.
- "Kernel-weighted localizing and conditioned PSD constraints require separate witnesses or obstructions." `synth/cycle3_incidence/README.md`.
- "A tensor upper bound would require constraints on conditional fibers or higher-order Fourier coefficients"; conditional marginal inequalities on physical suffix configurations. `MARGINAL_DILUTION.md`.
- Conditional covers of occupied suffixes / overlap corrections / larger catalysts. `synth/mixed54/COVER_LIMIT.md`.
- Designated imperfect fibers with a common re-optimizable boundary; pass condition B + r√5 > x0^5. `cycle3_atlas/README.md`.
- Winding: "whether the obligatory circular flows constrain the joint placement of swaps in an arbitrary independent code". `WINDING.md`.
- "look for a short observable that colors the conflicts". `cycle3_rounding/README.md`.
- Cycle 5 "Next session": does the symmetrized pair array at a=9/16 extend to a single triple distribution on two growing blocks; positivity of squares of quadratics on that extension; amplify any refutation to a dimension-uniform exponential deficit. `integration/CYCLE5_BLACKBOARD.md`. (Whether this was done is in later cycles — not my slice.)
- Cycle 4 "Next unrestricted test": inconsistencies between projections of many words into two complementary growing blocks; lower estimate for box-gluing loss. `integration/CYCLE4_BLACKBOARD.md`.
- Cycle 3: averaged box-gluing loss target (⇒ Θ ≤ √11); selection theorem for near-rate codes admitting commuting choices; "strict decrease proportional to block length in the logarithm" for pointed heat flow. `integration/CYCLE3_BLACKBOARD.md`.
- Lean: cycle-5 (and cycle-4) endpoint geometry not instantiated ("The side and terminal theorems still need to be instantiated with the cycle-5 rows"). `synth/cycle5_kernel/README.md`.
- d=700 search: two-point / two-slot moves; "simultaneous changes that have no increasing single-class step, untested scores, and rows outside the two-source inventories". `mixed700/CYCLE3_ROLES.md`, `CYCLE4_BLACKBOARD.md`.
- Dropped without a stated reason within this slice: the 3-switch/"coupled blocks" 12-bit encoder search after the 3,601 cap; the hidden-state-chain criterion "Bα_b < r^b" at r = ϑ (stated as "an additional finite-power question", never evaluated).

## 6. Things later documents get wrong or omit (and internal disagreements)
- **Lean tier understated.** `CLAUDE.md` §2 and `docs/HANDOFF_CLAUDE_STEP19.md` give the "pure-kernel Lean 4" lower bound as 3.258840066218353 (ShannonC7/Main.lean). The Stage 26 primary files state Lean-kernel-checked, axiom-audited theorems in the repository's own capacity definition at much higher endpoints: `ShannonC7.mixed700_lower` (3.258840750499006377651695167198), `ShannonC7.mixed700_role_seven_lower` (…499041…), `ShannonC7.mixed700_appended_lower` (3.258840750512030026069398059684) — `synth/kernel700/CAPACITY_BRIDGE.md`, `synth/cycle5_review/README.md`. These theorems live under `research/05_exact_theta_stages/stage26_theta_c7/synth/` and are not part of `ShannonC7/` (grep finds them nowhere in `ShannonC7/`), and their build needs external pinned repos + scratch object trees; so both statements can be true, but the handoff omits that a Lean bound ≈3.2588407505 exists on disk.
- **α(C7^4) upper bound has two tiers that documents mix.** `primal/cycle4_binary/README.md` and `cycle5_sections/README.md` are careful: 114 is Lean-kernel; 112 is a Tier-II C++ result "this board has not replayed". `integration/CYCLE4_BLACKBOARD.md` says "a later archived computation reports 112". Any summary quoting "α(C7^4) ≤ 112" as certified overstates.
- The handoff's Seal-family table (as grepped) lists `NonPerronBarrier.lean` but I found no mention there of: the exact checksum-layer ϑ formula, the 54-bound for C5^2⊠C7^2 / any ϑ(H) ≤ 5.000043, marginal dilution (as proved in Cycle 3), the 3,430 coset theorem, or the rank-three <3.2514 bound. (I only grepped the handoff for a few keywords; flagging as "possibly omitted", not verified absent.)
- "Fourier-shell / dilution closed this month" (brief's frontier list): an essentially identical dilution construction (keyed translates + guard block, polynomial keys for t-wise uniformity) was already proved in Cycle 3 — `primal/cycle3_feedback/MARGINAL_DILUTION.md` — which itself cites "the archive's low-support masking lemma" as even earlier.
- Within the slice, time-ordering rather than contradiction: `primal/mixed700/ROLE_BOOKS.md` says "This directory contains no new Lean theorem for this endpoint" and "No physical build for this adapter was run", while `synth/kernel700/ROLE_EXTENSION.md` later reports the one-role physical release fully compiled. `synth/kernel700/README.md` says the appended-row variant has only "conditional Lean encoders"; `synth/cycle5_kernel/README.md` + `cycle5_review` later make it unconditional.
- `integration/CYCLE4_BLACKBOARD.md` says "Standalone Lean kernel replay proved both inequalities and strict improvement" for the cycle-4 M — true only of the integer comparisons; `synth/cycle4_kernel/README.md` is explicit that physical existence of that M rests on the two geometric verifiers. A reader of the blackboard alone could over-read it (the board does add "The new physical geometry is certified by the finite checkers").
- `primal/cycle3_fibonacci/README.md` describes the Galois conjugate obstruction only via the negative root (between −12 and −11, larger modulus ⇒ non-Perron). It does not mention the second positive root 1.2741 that Step 19 uses. Not an error, but the earlier statement is weaker/different from the Step-19 obstruction.

## 7. Ideas worth a second look (my judgement)

**Touching the stated frontier — flagged:**
- **[Lasserre level 2 / "which constraint survives"] Cycle 5's diagnosis is the sharpest statement in my slice of what a level-2 certificate must use.** The pair-LP + all observer inequalities + SA lifts are all satisfied at a rate strictly inside (Θ_lower, ϑ) (56/17) by an explicit rational array, and the board states the zero-triple extension is killed precisely by "positivity of squares of quadratic polynomials" or by "partner counts agreeing with the same code size". That is a concrete, small, exactly-specified test object (the a=9/16 prefix-shift pair array with its recursion) on which Lasserre-2 can be evaluated *in the limit of growing blocks*. If the Las_2 limit on C7^n is open in [3.2721, ϑ], the weighted-observer family Q(a) gives a one-parameter family of relaxations with known exact answer min(Θ, 7/(1+2a)) to calibrate any level-2 argument against. Source: `integration/CYCLE5_BLACKBOARD.md` (primary files in dual/cycle5_observers — other reader).
- **[Optimal face of ϑ(C7^n)]** The C4 board gives the face description in Fourier terms: marginals uniform; exactly the modes supported on ≥2 coordinates with a frequency ±3 somewhere are free; dimension 7^n − 5^n − 2n. Two results in my slice are natural probes of that face: (a) the checksum-layer theorem (item 13) shows the restricted product kernel stays optimal on the sum-zero sublattice, with the four dual characters each "hitting a zero factor at every shift" — i.e. the dual support is governed by the same frequency-±3 zero set; (b) the exception-free ϑ′ certificates for n=4..7 (item 36) are explicit entrywise-nonnegative points of the face. Both come with exact data in Q(cos 2π/7) and could be reused to test "rational part needs one coordinate in each distance class".
- **[Gadgets with data in Q(cos 2π/7), non-product graphs, hypothesis H×]** The sum-zero layer G ⊂ C7^7 is a non-product (but Cayley, so vertex-transitive) graph whose exact ϑ lies in Q(cos 2π/7) and is *not* a power of ϑ(C7): 7^6/(1+42a²+210a⁴+140a⁶+2a⁷). By multiplicativity ϑ(G^m) = ϑ(G)^m, and G^m sits inside C7^{7m} as a fiber of the block-checksum map, with C7^{7m} partitioned into 7^m translates. This is a ready-made family for testing Galois-entropy functionals J, J′ and (H×) on something other than hand-built 9-vertex gadgets: here the Lovász dual of the sub-structure is explicitly the *restriction of a product dual*. The entropy consequence (item 15: checksum min-entropy ≥0.3563 m nats at ϑ-rate) is a genuine extensive necessary condition on any Θ=ϑ sequence; nobody in my slice tried to pair it with an upper bound on that entropy from physical separation ("would require another argument").
- **[Galois conjugate]** `primal/cycle3_fibonacci/README.md` is an earlier, weaker cousin of the R7–R8′ obstruction (non-Perron via the negative conjugate). Worth citing in the method session so the two conjugate arguments (negative root kills fixed integer transfer matrices; second positive root 1.2741 kills finite vertex-transitive certificates) are stated side by side; together they use all three roots.
- **[Dilution / Fourier-shell]** `MARGINAL_DILUTION.md` + the C4 board's "robust codes" paragraph + the C5 "directional/causal" theorem already delimit what survives dilution: only statistics *conditional on suffix configurations* or involving ≥ linear-in-n many coordinates jointly. Any new mechanism should be checked against the explicit polynomial-key construction (t-wise uniform at cost t log m = o(m)).
- **[Ghosts]** The C5 tolerance result (at a=1/2, allowing excess (99/100)^n admits rate ≥10/3 > ϑ) is a clean quantitative ghost: exponentially small violations already overshoot ϑ. And `cycle3_rounding`'s DPP theorem is a ghost-separation statement in the other direction (flat negatively-correlated ensembles at ϑ-rate necessarily have exponential conflict degree 3ϑ/7 per word). Both are calibration material for gate G0.
- **[Asymptotic spectrum]** The induced-union/paired-catalyst inequalities (item 21: x^{d+p+1} ≥ A x + t x² + 7u) and the fusion functional Ω(G,H) = max(|A| + |π_G A|) are the only places in my slice where non-multiplicative, disjoint-union-type quantities of sub-structures of C7^n are related to Θ(C7) itself. The catalyst inequality is exactly a polynomial inequality in x = Θ(C7) with integer data from a finite physical configuration containing induced complement-heptagons; evaluated at any spectral point it must hold, so it is a finite test that could in principle separate candidate spectral points from ϑ if a configuration with A x + t x² + 7u > x^{d+p+1} at x slightly below ϑ existed. Only the 367 seed and one pentagon orbit were tried. Under-used.

**Other under-used items:**
- The 54-bound technique is the only *integrality-based* strict improvement over ϑ on a product involving C7^2 in my slice (55.03 → 54), and its extension to any H with ϑ(H) ≤ 5.000043 is robust. Dilution kills the naive tensorization, but the proof's actual input is "four line-marginals of an independent set are integer vectors with Lovász-bounded neighbouring sums". The conditional version (marginals conditional on a suffix configuration, where the key is determined) is explicitly named as the surviving route and was never attempted.
- The five-book theorem reduces α(C7^4) > 99·… questions to C5 ⊠ C7^3 (need 78–80; have 74). This is a small, concrete finite search target that would move α(C7^4) from 108 (unchanged since 2002) — though it is finite-power trophy work and the project constitution deprioritises it.
- The [13,8]_7 linear question: single-line and generalized-weight tests are exhausted (explicit counter-dual), but two-line caps already cut to 5,700,458 on that example; a systematic multi-line (≥2 dual lines) Fourier cap over all rank-5 duals is the obvious unfinished computation and would decide a 3.3118 lower bound candidate either way.
- Winding transfer matrices tr(T_w^7) give an exact count of confusable neighbours inside a uniform-composition shell split by winding number; combined with the uniform-composition reduction this is a tractable exact statistic that no later gate in my slice used.

## 8. Objects and data on disk (reusable)

Codes / witnesses
- `primal/cycle3_wrappers/coset_3430.txt` — 3,430 words of C7^7 (SHA-256 b12ef3dc4403d1e4eaf024e70d1095a69a919d21b160eb9d34719184ca0dbdc0); generator/verifier `check_coset_packing.py`, `check_planar_cosets.cpp`.
- `primal/cycle3_bits/rank4_32.json` — 5-bit/3-use lookup encoder; `check_xor_encoder.py` (general exact collision counter for parity-table encoders: JSON in, conflict count out), `check_bits.py` (bit-plane separation operator).
- `primal/cycle3_feedback/deterministic47.json`, `switch_certificate.json` — five-state relations and invariant-set certificate; `check_irregular.py`, `check_switching.py`.
- `primal/cycle3_fibonacci/toral_recurrence_result.json` — 16-word witness.
- `primal/cycle3_atlas/passive_fibers.json`, `pentagon_costs.json` + `check_fibers.py`, `plant_pentagon.py`, `check_pentagon_clusters.py` — fiber atlases of the 367-word d=5 seed (seed at `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt`).
- `primal/cycle3_wrappers/archive_result.json` — projection histograms for the Stage-22 3,684 / 3,686 and Gao 3,686 d=7 witnesses.
- `primal/cycle4_cosets/{classes.json, checkpoint.json, triangles.json, plane_results.json}` + `exact.cpp`, `search.cpp`, `survey.py`, `planes.py`, `replay.py` — 1,087 class representatives and exact clique-decision engine for coset quotient graphs. `primal/cycle5_cosets/{seeds.json, covers.jsonl, results.json}` + `verify.py`.
- `primal/cycle5_sections/check_rolling.py`, `check_books.py` — rolling/matching census over the 1,016 cube orbits (`search/upper/c7_cube_33_orbits.txt`) and five-book layout certificates.

d=700 lower-bound packets (all need the pinned external checkouts: Ahmed 312ee77…, Sparks 708730d… / proof f0fdcc5…)
- `primal/mixed700/` — masks and results for every rung (`result.json`, `component_*`, `mincut_*`, `role_*`, `cycle3_role_*`, `cycle3_physical_extension.json`, `cycle3_appended_rows.json`), verifiers (`verify*.py`), `optimize_rows.py` (weighted bipartite min-cut row selection), saturation checkers.
- `primal/cycle4_physical/physical_changes.json` (599 substitutions, 360-digit M), `batch_replacements.py`, `terminal.py` (exact LVfa terminal weight for a side profile).
- `primal/cycle5_physical/joint_physical.json` (SHA-256 435bda9f…57ca92), `construction.json`, `generate.py`, `verify.py`.
- `synth/mixed700/replay.py` — stdlib-only independent physical replay of the whole construction; outputs `*-books.json`. `synth/cycle4_review/{verify.py, physical_rows.json, result.json}`; `synth/cycle5_review/{check_physical.py, check_menu.py, result.json}`.

Lean (Lean 4.32.2; 23 files, no `sorry`)
- `synth/kernel700/` — `TerminalGrammar.lean` (generic terminal packing proof), `*Numbers.lean` / `*Terminal.lean` for five rungs, `CapacityBridge.lean`, `RepositoryEndpoint.lean`, `RepositoryRoleSevenEndpoint.lean`; generators `generate_terminal.py`, `prepare_physical.py`, `prepare_role_extension.py`, `full_build.py`, `check_bridge.py`; reports `*_report.json`, `physical_kernel_release.json`.
- `synth/cycle4_kernel/` — `Assembly.lean` (92-label realization), `Append.lean`, `BookCounts.lean`, `Cycle4EndpointNumbers.lean`.
- `synth/cycle5_kernel/` — `Patch.lean`, `Counts.lean`, `CurrentAssembly.lean` (110 labels), `Cycle5EndpointNumbers.lean`; `synth/cycle5_review/RepositoryAppendedEndpoint.lean`, `prepare_terminal.py`.

Upper-bound certificates / checkers
- `primal/cycle3_wrappers/check_checksum_theta.py` — exact four-character dual for ϑ of the sum-zero layer (arithmetic in Z[2cos(2π/7)]); `check_sums.py` (layer caps, width 1–14 table); `check_dual_checks.py` ([13,8]_7 single/two-line tests + counter-dual); `check_planar.py`; `check_fusion.py`, `check_centered.py`; `check_winding.py`; `check_layer_retiming.py`.
- `primal/cycle3_feedback/four_lines.cpp`, `synth/mixed54/{check.py, minima.cpp, short_certificate.py}` — the 54 bound and the ϑ(H) ≤ 5.000043 extension.
- `synth/cycle4_review/check_pair_upper.py` — exceptional-pair bound at n=14 and exception-free ϑ′ certificates (inputs in `dual/cycle4_upper/exception_free_certificates.json`).
- `synth/cycle3_incidence/review.py` + `result.json` — four-point lift replay (inputs `dual/cycle3_incidence/triple_weights.json`).
- `synth/cycle3_minimax/check.cpp`, `synth/cycle3_deformation/review.py` — enumeration of all 980 maximum C7^2 packings, component structure, minimax 1/9.
- `synth/cycle5_review/check_quiet_cube.cpp` — exhaustive 26/27 decision at a=9/16.
- `primal/cycle3_rounding/check.py` — exact DPP Fourier-projection conflict controls (ranks 13, 37, 121, 403, 1333).
- `primal/cycle3_trellis/{prefix_encoder.py, verify_variable_gains.py}`; `primal/cycle4_binary/check_{rank_profile,cross_coupling,retentions}.py`.


---

<!-- ===== BEGIN C_cycles6-10 ===== -->

# Part C — Stage 26 cycles 6–10 (integration / primal / synth)

All paths relative to `research/05_exact_theta_stages/stage26_theta_c7/`. Written incrementally; per-cycle working notes first
(Section 2 raw material), consolidated Sections 1 and 3–8 at the end.

## 2. Chronological account (per cycle)

### Cycle 6 ("Fused Cycle 6", dated 10 Dec 2026)

Sources: `integration/CYCLE6_FUSED_BLACKBOARD.md`, `primal/cycle6_fused/CYCLE6_REPORT.md`,
`synth/cycle6_fused/CYCLE6_AUDIT_SYNTHESIS.md` (+ code/json in the two cycle6 dirs).

**Setting.** The blackboard fuses two labs: "Stage 26 Cycles 1–2" and "Astra6.2 Ultra Cycles 3–5" (PRs #1–#3).
External lower checkpoint used as break-gate: 3.258840750759 (called "uncertified" here, `RESULTS.md`).
Companion constants quoted as certified: 2.056599295491104 ≤ Θ(C̄7) ≤ ϑ(C̄7)=1+2u₁≈2.109916264174742;
Θ(C7⊠C̄7)=7; Θ_lin(C̄7)=7^{1/3}. u₁=1/(2cos(π/7))=0.554958132087. log₇ϑ=0.616298696095.
Central object of the "disordered branch": pointwise-quiet codes. Kernel K_a(y,x)=a^{#coords at distance 1}
(0 if any coord at distance ≥2), load L_a(y)=Σ_{x∈C}K_a(y,x); "quiet" = L_a ≤ 1 everywhere;
B_a = 7/(1+2a); at a=9/16, B=56/17=3.29411765; quoted "certified equivalence" (from Astra6.2 cycle 5)
Q_{C7}(a) = min(Θ(C7), B_{C7}(a)). k̂_{9/16}(t)=[2.125, +1.70142603, +0.74966395, −0.01358998]
(negative only at ±3). C5 control: u₁^{(5)}=0.618034; at a=5/8, B_{C5}=20/9<√5 and Q_{C5}(5/8)=20/9 **is attained**
(so any quietness-based upper bound must fail on (C5, 5/8) — "Gate G1 post-u₁ trap").

**Blackboard's dedup table (assumptions that killed earlier attempts)** — notable entries:
- "Catch #1": a single weight-3 dual word (1,2,3,0,…) or EF[5,3]₇ ⊕ C′ injects Ω(1) into M₂(V), M₆(V), so
  moment constraints M₂(V) ≥ 7^{−0.1279n}, M₆(V) ≥ 7^{−0.3837n} are vacuous without conditioning on dual distance.
- "Catch #2": the F₇^×-invariant one-word MacWilliams–Delsarte LP still converges to ϑ(C7)
  (n=10: 3.314206^10); it is blind to additive closure V−V=V.
- "Catch #3" (4-line Cauchy–Schwarz): E_y[W(y)] ≤ (R(1+2a²)/7)^{n/2} for the winner term, so as R→B_a typical
  observers get their load from ≥1.140805^n distinct codewords; secondary-load decay c(R,a) ≤ ln(B_a/R).
- "Catch #4": C5 at a=5/8 attains 20/9 (above). "Catch #5": swapping μ₂→μ_{9/16} in Thm S26-C2-3 loses the −1 pin.
- From Astra6.2 cycles 3–5 (other reader's range, quoted here): PAIR_LP prefix-shift array (p=(1,0,27/34,6/17),
  D=243/238) passes every 2-point LP with rate 56/17 and bounded variance → all 2-point pair-correlation methods
  dead; LOCAL_LIFTS: o(n)-local Boolean lifts + level-1 PSD still give 56/17, "explicitly fails at degree-2
  pair-indexed moment matrix"; CHIRAL_DENSITY: guard coordinates erase all fixed-size local patterns at zero rate cost.
- Break-gate table: d=4 ≥113 (112 "sealed Tier II"), d=5 ≥368, d=6 ≥1198, d=7 ≥3904, d=8 ≥12721, d=10 ≥135093,
  d=14 ≥15,236,456; C̄9⊠C7^6 Frobenius orbit |S₀| ≥ 277.

**Blackboard "3-line PSD active-cone V−V=V theorem" (stated as "proved & verified here").** φ₇=μ̂₁ ≥ 0
([1, 0.801938, 0.356896, 0]) is a PD kernel on F₇ⁿ with Σ_{u∈V}φ₇(u)=ϑ(C7)ⁿ/|C| for V=C^⊥, C edge-free linear.
For S ⊆ V: (1/|S|)Σ_{v1,v2∈S}φ₇(v1−v2) ≤ ϑⁿ/|C|. On {0,±1}: 3×3 kernel matrix PD (evals 0.030384, 0.643104,
2.326512), π^T M π ≥ c(1) = (1+φ₇(2))/2 = 0.67844793, hence |S| ≤ 1.473952ⁿ ϑⁿ/|C| = 7^{0.199366n}ϑⁿ/|C| for
S ⊆ V∩{0,±1}ⁿ. Left a "0.0302 n" gap to the −0.1279n contradiction threshold. (Sharpened by the dual lab
to (2u₁)ⁿ = 1.10991626ⁿ = 7^{0.05359167n}, "3.72009× tighter", Thm S26-C6-2 — and shown NOT to close:
exact radial n=200 (0.2,0.8) leak −0.0738 > −0.1279.)

**Blueprints issued.** 1A-1 dual-distance dichotomy + V−V=V; 1A-2 asymmetric Chernoff "1.88×" upgrade of KL–Shearer
(limit KL(q₅‖ν_{2,0,0})=0.07434625 vs c*_KL=0.03955530) and a quantitative finite-field Darmois–Skitovich attack on
"Barrier O1-1" (dense K=cd rows): F(M)=e^{−o(d)} forces Z to be nearly product in both bases I and M;
1B-1 coupled two-kernel SOS (E[(1−L_a)Ỹ₂²] ≥ 0 etc.) using μ̂₂(±2)=0 ⇒ "0/19" odd-±3 zero-sum triples;
1B-2 separator-partner cluster overload (uses that distance-3 separators exist on C7 but not C5);
2-1 P1a/P1b Frobenius probes; 2-2 P2a quiet finite-d scaling, P2b coupled rank≥4 binary encoders.

**Primal cycle 6 outcomes (all negative; lower endpoint unchanged; "Vast.ai = NO-GO").**
- P1a (Z₉-twisted orbit in C̄9⊠C7^d via ζ₉∈F_{7³}, Φ₉=(x³−2)(x³−4) mod 7): Aut(C7^d)=D₇^d⋊S_d has no element of
  order 9 for d<9 (Sylow-3 exponent 3); algebraic order-9 M∈GL_d(F₇) is not a graph automorphism, the nine rotated
  edge-balls shatter (|U_self|=5,833–6,445 vs 729). d=3: exact CP-SAT α(G_M) ≤ 2 on 17 operators (W ≤ 18 vs gate 72).
  d=6: M₃⊕I₃ exact UB 66 ≪ 277; M₃⊕M₃ greedy (20 trials) |S₀|=29. Killed "Minute 1". Status: d=3 exact; d=6
  non-degenerate operators only greedy + density argument (30.2–32.8% conflict density), not an exact bound.
- P1b (Frobenius-coupled [7,3]₇ multi-subspace quotient): (x±1)⁷=x⁷±1 mod 7 ⇒ every cyclic / signed-cyclic invariant
  subspace of F₇⁷ contains a {−1,0,1} vector ⇒ zero edge-free cyclic [7,2]₇ bases (exact). π₃: x_i→x_{3i} gives exactly
  16 full-support edge-free π₃-invariant [7,2]₇ bases, 48 K=6 orbits. 12-thread C++ search: all 6 families collapse to
  one subspace; best α(Q_pure)=10, α(Q²)=100 (rate 3.19920) vs gate 130. Search result (heuristic), not a proof.
- P2a (exact-integer quiet packings at a=9/16): q₂=8 (exact), q₃=26 (exact), **q₄ ≥ 79** (new witness
  `primal/cycle6_fused/q4_916_witness_79.json`, max_off=64800/65536), q₅ ≥ 240, q₆ ≥ 727 — all below 3^d; fraction of
  (56/17)^d falls 73.7%→72.7%→67.1%→61.9%→56.9%. At a_*: 8, 26, 81, 250, 756. Unrestricted champions (33 in d=3,
  108 in d=4) overload 28.3–28.9% of observers (max 1.31–1.33). Homotopy quiet→unconstrained gives Δ_best = 0,0,−1,−4.
  NB the report table heads the column "Exact/Best"; only d=2,3 are marked exact. The synth scorecard titles this
  "New q_4(9/16) = 79 Witness" — it is a lower bound (witness), see §6.
- P2b (binary lookup encoders F₂^12→Z₇^7): "Exact optimal-Gram Bessel" ceilings by jointly optimising Gram G and
  handle w in a Schur-complement log-SDP (Clarabel 1e-8): rank-3 profile [2,1,1,1,1,1,1] → 3.23358397 (sharpening
  Astra6.2's 3.2513962); rank-4 profiles [4,2,2,2,2,2,2] 3.23358397; best {3,3,3,2,2,2,1} = [1,3,2,2,3,2,3] 3.25208847;
  [3,3,2,2,2,2,2] 3.26488351; [3,2,2,3,2,2,2] 3.28044907; [3,2,3,2,2,2,2] 3.28854830; rank 5 best 3.31007064; rank 6
  best 3.31611542; uniform → ϑ. "Rank-4 4,096-word forcing theorem" (patched after synth catch #34→#35): zero coords
  with max ≥ 4 (3.2885483⁶·3.23358397=4089.87<4096); at most one {3,3,3,2,2,2,1} (two copies 4067.67<4096); at most
  two adjacent-3 coords (4070.24<4096); at least one distance-2 profile (3.28044907⁷=4088.21<4096).
  SWAR C++ SA over 12 coupled architectures: best peeled independent 2,200 (rate 3.00254) vs gate 3,904.
  The "entangled-bucket CSP frustration wall" is a diagnosis of the search, not a theorem.

**Synth cycle 6.** 52/52 zero-shared-code checks (27 dual, 25 primal). Caught the rank-4 forcing loophole
({3,3,3,2,2,2,1} overlooked; 262 dihedral-inequivalent profiles then solved exhaustively). Reports the dual lab's
Cycle 6 theorems (dual/ is another reader's partition; recorded here only as synth states them):
Thm S26-C6-1 (positive-dual max-shift: min_u ŝ(u) ≥ 0.42359821 > 0 ⇒ max_b F_shift(M;b)=F(M) ⇒
F(M₀+E) ≤ 7^{rank E} F(M₀); asymmetric Chernoff–Shearer 1.31×–2.14×); Thm S26-C6-2 (V−V=V sharpening, Delsarte LP
seal: these LPs cannot close "Barrier O1-2"); **Thm S26-C6-3** ("landmark": strict contraction F(M)^{1/d}<1 for all
M whose code has relative distance δ ≥ 0.235, i.e. below 7-ary rate-½ GV δ_GV=0.2372401561; independent box-cover
bounds 0.997066 (δ=0.235), 0.992026 (GV), 0.961342 (0.25), 0.886888 (0.30), 0.896683 (primal-only 0.35));
Thm S26-C6-4 (PAIR_LP 238/243 array dead for all n via twin exclusion 2·9/16=9/8>1; EF[5,3]₇ is 100% a_*-quiet,
0/49 overloads — an explicit infinite a_*-quiet linear family EF[5,3]₇^{⊕k}; finite-n 3-word LP fails Gate G1 at
(C5,5/8) (root ≤1.4953<20/9); matched-A₂ C5 crystals have κ₃∈[−0.138,−0.109]<0 vs κ₃≥0 on C7).
Recommended Cycle 7: Option 1 close the band 0<δ<0.235 ("Conj C6-A2"); Option 2 two-kernel exponential bound on
|T_Z^{(3)}(C)| below 3/4.

Code in `primal/cycle6_fused/`: p1a (py), p1b (py + cpp), p2a (cpp), p2b (py + 2 cpp), `verify_cycle6_primal.py`
(5/5), `cycle6_primal_summary.json`. Code in `synth/cycle6_fused/`: preflight suite, blackboard-gate audit,
dual audit (incl. interval-arithmetic 3-simplex branch-and-bound), primal audit; each with `_out.json`.

### Cycle 7 ("Endgame", 10 Dec 2026)

Sources: `integration/CYCLE7_ENDGAME_BLACKBOARD.md`, `primal/cycle7_endgame/CYCLE7_REPORT.md`,
`synth/cycle7_endgame/CYCLE7_AUDIT_SYNTHESIS.md`.

**Question.** Two parallel proof programmes plus a witness forge.
- *Option 1 (linear / "NL-1")*: prove "Conj C6-A2": F(M) ≤ e^{−κ r_mono(M)} for every M∈GL_d(F₇), where
  F(M)=Σ_x √(q₅^{⊗d}(x) q₅^{⊗d}(Mx)) is a Bhattacharyya overlap over the graph code C_M={(z,Mz)} ⊂ F₇^{2d}
  (also written F(C)=Σ_{c∈C}s^{⊗2d}(c), Poisson-dual Σ_{u∈C^⊥}s_dual^{⊗2d}(u), s_dual=ŝ/√7), r_mono = monomial rank
  defect. After Cycle 6 only the relative-distance band 0<δ<0.235 was open. Stated goal of this branch is
  **Θ_lin(C7) < ϑ(C7)** (linear codes) and the "ordered / edge-tolerant NL-1" class — NOT Θ(C7) itself; and even with
  C6-A2 closed a second gap "Barrier O1-2" (an "11.76% Δ₂ interior island" from Stage 25 Thm C8-A2.0) remains.
- *Option 2 (nonlinear / "NL-2")*: a tensorizing inequality proving Θ(C7) < 56/17 via pointwise quietness.
- *Forge*: primal lab builds adversarial matrices and quiet codes to break candidate lemmas.

**Blackboard's own results (stated as proved/verified there; "iv(50) certified #47" where noted):**
- Catch #1: direct-sum code C₁⊕C₂ (rates 0.73/0.27, GV codes) has primal and dual relative distance ≥ 0.052669
  (critical floor 0.054278) yet F(C)≈1.012673^d > 1. So **no bound that uses only distances of a generic [2d,d]₇ code can
  work below δ≈0.054**; must use the bipartite graph-code axiom (which forces F(M) ≤ 1).
- Tool 1 (weighted shortening): F(C) ≤ (Σ_x s(x))^s F(C^{(S)}) = 2.02632805^s F(C^{(S)}); dual version with (√5)^s
  (Σ_u s_dual(u)=√5 exactly). Tool 2: F(M₀+E) ≤ 2.39758368^s F(M₀) for E supported on s columns/rows
  (vs 7^s for general rank-s; 7^s is asymptotically exact for dense rank-s since F(I_d)/F(I_d+11^T)→7).
  Tool 3 (RREF light-subspace kill): Σ_{c∈W_low}s^{⊗2d}(c) ≤ (5/7)^{d−s′}; dual 0.58657219^{d−s}.
- Catch #2 (tensorization trap): a one-coordinate 3-tensor LP with f ≤ 0 on non-edges over-kills C5 (1.8143<√5);
  restricted to tensorizing {0,±1}² 9-point support it returns exactly ϑ(C7) (ratio 1.000000). So a single product
  3-tensor dual cannot beat ϑ.
- Pre-flight #43 item 3: the real-space sign of κ₃ or cov(L̃_a,Ỹ₂²) does NOT separate C7 from quiet (C5,5/8)
  (exact CP-SAT optimal quiet C5^d codes at a=5/8: d=2 M=2 OPT, d=3 M=6 OPT, d=4 M=13; all κ₃>0, cov>0).
- Two-kernel structure on C7: K_{u₁} has k̂(±3)=0; K_{A₂} (A₂=2.246980, Z₂=5.493959) has k̂(±2)=0; Cov(L_{u₁},L_{A₂}) ≥ 0
  unconditionally; quoted Astra6.2 fact "Q(u₁)=Θ(C7)": capacity-achieving families can be taken pointwise u₁-quiet
  with zero rate loss. C5 has only one non-edge class so the second kernel does not exist there.
- Entropy pinch (corrected by synth #47): for every a-quiet code, n h_a − ln(1/α) ≤ H(X|Y) ≤ n h_a with
  h_a=2a ln(1/a)/(1+2a) = 0.304605 (a=9/16), 0.309770 (a=u₁); α=|C|/B_aⁿ. Equality on I₅ at u₁^{(5)}.
- One-coordinate triple sign census for ψ̂₂ on {0,±1,±3}: sum 0 → 19/19 positive; sum ±3 → 18/19 negative, sole positive
  (1,1,1). For ξ₁,ξ₂,ξ₃∈{0,±3}ⁿ: sign = (−1)^{c₂(ξ₄)+c₃(ξ₄)} ("checkerboard sign lock").

**Primal forge results** (`primal/cycle7_endgame/`, verifier 4/4, max|dF|=2.52e-12):
- 41 exact matrices d=2..20 (30 Forge 1 + 11 Forge 1B). Shear S₂=[[1,1],[0,1]]: F=0.891271 — the maximum of
  F(M)^{1/r_mono} over all 41 (empirical ceiling, "zero violation of F(M) ≤ 0.8913^{r_mono}"; not a theorem).
  Best dense 2×2 block [[1,1],[1,2]]: 0.863060. Exact "Fourier-Bridge" identity
  F(M₀+UV^T)=7^{−s}Σ_{a,ξ}ω^{−⟨ξ,a⟩}Π_j G_j(a,ξ) (self-tested 4e-15); dense rank-s bridges **shrink** F
  (0.168× at rk1, 0.059× at rk2; d=10 sweep 0.9441→0.7972→0.7391→0.7242 monotone, s=0..4).
  Arch-villains: DualBidiag_K2_d9 (M and M⁻¹ dense, δ=0.2222, F^{1/9}=0.750618); Kron_J3_x_B3_d9 (δ=0.1667,
  0.794987); Kron_S2_x_S2_x_B2 (d=8, δ=0.1875, 0.808853). (I_tot(Z)+I_tot(MZ))/d ∈ [0.3518,0.4634] on all 11.
  F^{1/d}→1 whenever r_mono/d→0 (Bridge_I16+2xS2+rk1: 0.897115). 0/920 random dense circulants had δ<0.235.
- **Closed-form quiet C5 family** C₀(k)={x∈I₅^k : Σt_j ≡ 0 mod 5} ⊂ C5^{⊠2k}, |C₀(k)|=5^{k−1}: 5/8-quiet for
  every k∈[2,103] (d≤206) by a 5-point Fourier bound L ≤ (1/5)((65/64)^m+2ρ₁^m+2ρ₂^m), ρ=(0.833128,0.384514);
  ub(d=206)=0.987571<1, ub(d=208)=1.003002>1. Rate at d=206: 2.218666 = 99.84% of 20/9; κ₃≫0; R₂ reaches 98.02%
  of the Blueprint 2-A ceiling. This is the "lethal Gate-G1 control".
- Linear 5/8-quiet C5 codes [5,2]₅…[13,6]₅ (M=15,625, rate 2.10185): cov/σ² flips negative (−0.00310, −0.00357).
- Quiet C7: **Lin_C7_916_[7,4]₇** (M=2,401, rate 3.040277, "97.72% of 28/9", exact over 823,543 vertices) — new
  9/16-quiet record; C7_ILS_d6_M675 (E₄=0.009, very disordered; T_Z=−1.367); EF[5,3]₇ at a_* rate 3.214096
  (H=[[1,0,1,1,3],[0,1,2,4,1]] per synth). No quiet C7 code had κ₃<0 (min +0.05499) or cov ≤ 0 (min +0.00073) in
  8 adversarial SA runs. Blueprint 2-B catch: on EF[5,3]₇, T_{Z,c₃ even}=−0.13044<0 and T_{Z,(c₂+c₃) even}=−0.34193<0
  (also −0.24546 on [7,4]₇) because of mixed triples 1+1+(−3)≡−1: partitioning by output parity is not enough.
- Defensive alert (any non-5D witness > 3.258840750759): FALSE.

**Synth cycle 7** (48/48: 24 primal + 24 dual). Dual-lab theorems as reported by synth (dual/ is another partition):
- Thm S26-C7-1: contraction threshold pushed from δ=0.235 to **δ=0.224** (independent iv(50) UB ≤ 0.999900;
  dual's 0.999818), primal-only 0.300 (≤0.993859). All 8 regimes certified <1.
- Thm S26-C7-2 (Tools 1–3, block-triangular submultiplicativity; block contractions ρ(I₁)=4/5 exact, ρ(B₂)=0.847066,
  ρ(S₂)=0.874126, ρ(B₄)=0.898429, ρ(J₄^Jordan)=0.899332), Thm S26-C7-3 (Fourier-bridge shrinkage, "49^s sharper").
- Thm S26-C7-4 ("landmark", universal finite-N defect-tolerant Krawtchouk-square): closes IntermedSparseRat; threshold
  λ(0.235) ≤ 0.37779759 (1/λ=2.65 for A={0}); synth nuance: worst factor ≈ 2.1^w, so what remains open is matrices with
  exponentially dense low-weight subcodes on BOTH sides, B_w ≳ 2.1^w for w ≤ 0.45d (rigid Kronecker/concatenated).
- Thm S26-C7-5(A): d=4, N=8 bipartite (L,R) 4-class MacWilliams LP: at d_min=2, 2.22057524 (generic) → 1.00000000
  exactly (bipartite); d_min=3: 0.70250926 → 0.57299941. (B): single-shell M₂(V) bounds cannot reach −0.1279 even at
  super-GV distances (−0.00895, −0.09789) — "Barrier O1-2" not reachable by one-word M₂ bounds.
  (C) Option-2 seals: support-only 4-body bipartite-PSD SDPs (Star-27, Matching-59) give c_opt=0 on both C5 and C7
  (zero-warning Clarabel dual certificate, max_eq_res 2.47e-14); single-observer ratios R_q(a,b) and H(X|Y) pinch are
  non-refuting (P₃^{⊠n} Kraft ceiling 1.6188ⁿ > 1.3631ⁿ, 1.3428ⁿ); pure-zero-face {0,±3}ⁿ checkerboard mass vanishes
  identically on EF[5,3]₇ and decays 81.26%→12.88%→10.16%→6.43% on C7_ILS_d3..6.
- Five audit catches (none invalidating headline theorems): s vs s_dual bug in forge peeling audit (fixed); the
  H(X|Y) sign flip on the blackboard (fixed); a J₄ naming collision in `dual/cycle7_endgame/cycle7_cert_out.json`
  (L502–514) producing an invalid ub=0.018342 < actual 0.018469 for Bridge_5xJ4+rk1 — "documented here", **synth does
  not say the dual JSON was corrected**; the 2.65^w vs 2.1^w nuance; an `optimal_inaccurate` SDP upgraded.
- Synth's conclusion for NL-2: any nonlinear bound below ϑ "MUST break out of single-observer balls, support-only PSD
  cones, and pure {0,±3}ⁿ projections" — either global {0,1}-idempotence phase coupling, or "multi-observer / non-conic
  multiplicative functionals Φ∈Δ(G) (asymptotic spectrum points) in the W32.3 window Φ(C̄7)∈(2.109916,√5]".
  Recommended Cycle 8: Option 8-A (finish linear) / Option 8-B (asymptotic-spectrum moonshot or {0,1}-convolution rigidity).

### Cycle 8 ("Breakthrough", 10 Dec 2026) — a fourth agent, `@frontier-inventor` (`frontier/cycle8_breakthrough/`), joins

Sources: `integration/CYCLE8_BLACKBOARD.md`, `primal/cycle8_breakthrough/CYCLE8_PRIMAL_REPORT.md`,
`synth/cycle8_breakthrough/CYCLE8_AUDIT_SYNTHESIS.md`.

**Question.** Option 8-A: finish the linear programme (Conj C6-A2 corner + Barrier O1-2). Option 8-B: unrestricted
nonlinear Θ(C7)<ϑ(C7), by (B1) multi-observer / continuous-torus / {0,1}-idempotence, (B2) new asymptotic-spectrum
functionals Φ∈Δ(G) in the W32.3 window, (B3) wildcard primal.

**Blackboard §1.1 "shared arsenal"** (a useful single list of what the lab regarded as proved; sources quoted there):
- `ShannonC7/ContinuousTorusAndCatalytic.lean`: α(circ_{7m}^{⊠d}) = α(C7^{⊠d}) exactly for all m,d; independent sets ↔
  unit-cube packings in (R/3.5Z)^d, volume fraction (Θ/3.5)^d ≤ 0.947905^d; C5 analogue density 0.894427^{2m}.
- `ShannonC7/ComplementDuality.lean` (W32.3): any ⊠-submultiplicative Φ with Φ(C5)=√5, Φ(C7)<ϑ(C7) must have
  Φ(C̄7)∈(2.109916264, √5].
- **`ShannonC7/NonPerronBarrier.lean`: "ϑ(C7) has algebraic conjugates [3.317667, 1.274127, −11.591794], so ϑ(C7)^d ∉ N
  (∀d≥1) and no finite nonnegative integer transfer matrix / regular language / finite-state automaton can attain
  ϑ(C7)."** ← an earlier, Lean-level statement of the Galois-conjugate obstruction (see §7).
- `dual/cycle5_collective/README.md`: Q_{C7}(a)=min(Θ(C7), 7/(1+2a)) for every 0<a<1.
- `dual/cycle4_theta_face/SEPARATOR_COUNTS.md`: every code with |C| ≥ 3.25884ⁿ has all but ≤ e^{−0.0008n} codewords
  with ≥ e^{0.0005n} partners at separator count ≤ n/200.
- stage25 Thm C5-1 (active-cone extinction for near-Lovász codes); Thm S26-C2-3 (centered quartic floor
  T_{A*}^{(3)}+T_Z^{(3)} ≤ −3/4 − (σ²−½)² + O(0.3868ⁿ)); Thm S26-C2-2 (M₆(H) ≥ 7^{−0.383701n} vs random 7^{−0.460589n}).
- §1.2 sealed list for W32.3 functionals: "sealed at ≥ ϑ(C7)": all ⊗-closed copositive/SDP/conic hierarchies
  (ϑ′, ϑ⁺, SA₃+MET, **Las₂⁺**, KS_{o(n)}, N₊^{o(n)}), all 1-marginal quantum/operator cones; "sealed at ≥3.5 or ≤2":
  all Haemers/Bukh–Cox fractional ranks over every field, slice/partition rank, ⊠-closed s-tensor supports (Thm W26.1),
  polymatroids, co-homomorphisms Φ_T (Thm W30.4), Box-complex. **NB: "Las₂⁺ sealed at ≥ ϑ" here vs the current
  frontier statement "Lasserre level 2 limit on C7ⁿ is open in [3.2721, ϑ]" — flagged in §6/§7.**

**Blackboard's own new material.**
- "3-line Bipartite Sanov Pinning" (later Thm S26-C8-1): since C_M and C_M^⊥ are graphs of bijections,
  |C_M^⊥ ∩ (Type(p_L)×Type(p_R))| ≤ √(|Type(p_L)||Type(p_R)|), and s², s_dual² are probability distributions
  (q₅=(5/7, 0.185542, 0.088855, 0.011318), q_dual=(0.586572, 0.283209, 0.051267, 0.078952)), so
  F(C_M)|_p ≤ poly(d) e^{−d KL(p‖q₅)}, F_dual(C_M^⊥)|_p ≤ poly(d) e^{−d KL(p‖q_dual)} for every M. Consequences:
  one-sided primal-only threshold 0.300 → 0.165, dual-only 0.360 → 0.235; survivors must have A_w(C_M) ≥ 3.30^w at some
  w ≤ 0.33d.
- "Isomorphism I": for any independent set I, ν_I(ξ)=|1̂_I(ξ)|²/(|I|7ⁿ) is a probability distribution whose Fourier
  transform p̄_I(d)=|I∩(I+d)|/|I| vanishes on {0,±1}ⁿ∖{0}; so Thm S26-C7-4 lifts verbatim:
  E_{ξ∼ν_I}[Q_r(ξ)²] ≤ E_Unif[Q_r²](1+Σ_{0<wt(d)≤2r} p̄_I(d) λ_f(ρ)^{wt(d)}). (A Fourier-shell inequality on codes.)
- Beat-2 log: half-split Cauchy–Schwarz kills shear bridges; Spark F1 (frontier) "all-subset mix1 parity Ward
  identity" M_{2,S}=L⁺_{2,S}−L⁻_{2,S}, K_abs^{(2)}(0..3)=[2.742238, 0.677277, 1.086268, −0.387685]: ward difference
  exactly 0 on 7/7 C7 codes vs strictly negative on 9/9 C5 codes; **"Non-Perron 3rd Galois kernel K^{(3)}"
  (a₃=−0.801938, Z₃=−0.603875): L₃|_I = 1 exactly, K̂^{(3)}(±1)=0; cannot use |L₃|≤1 since 7/(1+2|a₃|)=2.6883≪3.2588**;
  continuous-torus quietness Q_cont(K_β)=min(Θ(C7), 7(1+β)/4); Spark F2 sealed/open W32.3 map — sealed: Vrana
  convex-corner F_α(G,P) (`AsymptoticSpectrumProbe.lean`), geometric rank (Stage 22 Thm C-GeoRank), C border rank, tight
  T_ori subrank (=3), rk_psd ≥ 4, 3-tensor nuclear norm; "100% wide open": tropical/Newton-polytope mixed volume,
  free-probability norms, non-1-marginal multi-party quantum channels, complement-triangle incidence algebras,
  non-PSD 2-copy Schur–Weyl/partial-transpose invariants (several of these were then sealed the same cycle by Thm F2-A..D).

**Primal cycle 8** (`primal/cycle8_breakthrough/`, verifier 5/5):
- Forge 8A: 11 rigid "double-dense" matrices d=7..10 (Walsh/Kronecker/RM/involution/SA) with exact bipartite
  (w_L,w_R) enumerators; max B_w^{1/w}=2.960<3.30, δ ≥ 0.1875 — all killed by Thm C8-1.
- Asymptotic bosses: FinalBoss_LinearBridgeShear (M=S₂^{⊕d/2}+UV^T, s=0.08d) beat 7^s, 49^s and C8-1; killed by
  half-split Cauchy–Schwarz (656.7× sharper than 7^s at s=0.375d) + Thm S26-C8-3A/B/C. FinalBoss_v2_BlockFactorized
  (M=I_d+U_blk A V_blk^T, b=4,3,2; 9 exact witnesses to d=16) beat C8-1, C8-3B, and (b=2) the rank-1 bijection majorant
  (1.0497^s>1); killed by Thm S26-C8-5 (quotient-Hölder; b=2 RG contraction F ≤ F_{ν₂}(I_s+2A)).
- Forge 8B: 8 three-block codes H=[I_d|M^T|N^T] ([10,6]₇, [15,9]₇, [16,10]₇) with exact M₂, M₆ and tilts; 2-column
  Edmonds swap gives 791.3× M₆ collapse on EF15_Dense3rdBlockN_d6_n15, 1.0× on AdvEF_MinM2_d4_n10.
- Spark F1 testbed, 15 exact codes: ward_k3 = E[M₂³]−E[Y₂³] = 0 (1e-15) on 8/8 C7 codes vs +0.663..+12.393 on 7/7 C5
  codes; M₄/Y₄ ∈ [0.998,1.034] on C7 (1.000 on EF[5,3]₇) vs 1.63→31.28 on C5. Code-set lock M₂|_I = 2L₂⁺|_I − O(0.384^d).
  (This is a *separation of C7 from C5*, exact identity from residue arithmetic; it is not an upper bound.)
- Spark F3 (3-wave bispectrum continuous-torus flow in (R/3.5Z)⁴): overlaps cut 13–14% vs 2-point stealthy flow
  (M=100: 6.12→5.32) but still jammed above zero. No lower-bound movement. Defensive alert FALSE.

**Synth cycle 8** (16/16 blocks). Dual and frontier theorems as synth reports them (other readers' partitions):
- Thm S26-C8-1: 11/11 interval regimes <1 (primal_only 0.165 ≤ 0.999973; dual_only 0.235 ≤ 0.999996; sym_0.224 ≤
  0.979229); defect contraction λ_small(0.0825) ≤ 0.293389. F₇^×-invariance essential in the d=4 LP.
- Thm S26-C8-2 (matroid Shearer–Sanov; H_mult(q_dual)=1.309519, H_mult(q₅)=1.016735).
- Thm S26-C8-3A/B/C: ŝ strictly positive (min +0.060514) ⇒ Bochner; E|G_B|²=7^{−k}; bridges killed to s<0.5d —
  **synth's "precision clarification": 3C is an ensemble/generic-bridge theorem, not deterministic.**
- Thm S26-C8-4A/B: exact α=u₁ derivative identity (lifts to all nonlinear independent sets; Var(L′_{a*}) ≤ 0.809542n;
  S1/n=1.109916 = 1.8412× random); **4B: no 1-word unsigned shell cap can push M₂ below −0.1279 or rank-1 M₆ below
  −0.3837 ("honest complete 1-word seal" of Barrier O1-2; needs multi-word signed cancellation).**
- Thm S26-C8-5a/5b: b=3..6 ≤ 0.914578^d, 0.856773^d, 0.833586^d, 0.829885^d for all A; b=2 RG.
- Thm F1-A/B/C (Ward identity; zero-sum tuple counts Z₇ (19,0,8,0) vs Z₅ (6,8); derivative tower k=1..3).
  **Thm F1-B(b): explicit 2-atom one-point joint law (L_a≡1, L₂⁺≡1, L₂⁻∼Unif{±1}) shows NO one-point marginal moment
  inequality on (1_I, L_a, L₂^±, L₃, L′_{a*}) can refute Θ=ϑ** → only multi-observer coupling or global
  Ω(n)-shift idempotence survive.
- Thm F1-CT: Q_{circ7m}(a)=min(Θ(C7), 7m/(1+(4m−2)a)) → min(Θ, 7/(4a)); for m≥3, a>1/2 forbids all 1-coordinate
  Hamming twins; "zero-overload hypercube discrepancy" equivalence on T_{3.5}ⁿ; k=7 Umklapp negative mode of K_β at
  β=0.895810 (−0.004284). Synth refinement: use conflict radius 2m, not 2m−1.
- **Thm F2-A..D (four W32.3 seals): all von Neumann projection functionals (types I, II₁, II_∞, III, L(F_∞)) via GNS;
  odd-cycle tropical fitting rank ≥ k+1 and K₂-blowup non-soundness (0/44,100 unique 4×4); 2-copy Sym² and Sym²+PPT
  Schur–Weyl (C5<√5; C7·C̄7=6.557<7 → unsound); Hausdorff–Young ℓ_p-umbrella ≤ ϑ(C̄7).** Synth sharpening: full PPT
  collapses C5 to exactly 2.000000.
- Report typo caught: `frontier/cycle8_breakthrough/CYCLE8_FRONTIER_REPORT.md` L79–80 lists M=72, 100 where the cert JSON
  has M=70, 99.
- Cycle 9 options: 9-A corner A1 needs a "non-block subspace-quotient / structure theorem" (any M with A_w ≥ 3.30^w,
  w ≤ 0.33d contains a low-rank split or contracting quotient); corner A2 needs signed 6-tuple cancellation in M₆(H).
  9-B highway B1 (multi-observer hypercube discrepancy) and B2 ("non-linearizable C5⊠H27 spectrum point Φ*",
  complement-triangle incidence algebras).

### Cycle 9 ("Breakthrough", 10 Dec 2026)

Sources: `integration/CYCLE9_BLACKBOARD.md` (Rev 5, synced through board message #99),
`primal/cycle9_breakthrough/CYCLE9_PRIMAL_REPORT.md`, `synth/cycle9_breakthrough/CYCLE9_AUDIT_SYNTHESIS.md`.

**Question.** 9-A corner A1: generalise the block-factorised kill to non-block/overlapping low-weight subcodes;
corner A2: signed 6-tuple cancellation in M₆(H). 9-B highway B1: multi-observer hypercube discrepancy (to escape the
one-point meta-obstruction); highway B2: reverse-engineer the "guaranteed C5⊠H27 spectrum point Φ*".

**Blackboard archive guard for B2** — sealed list now includes (with sources): Cycle 8 Thm F2-A..D; **Stage 18 Family II
(`research/02_discovery_stages/stage18/round1..3/spectrum_r*.md`): semiring operator norm Φ̂₀(G)=sup_H Φ₀(G⊠H)/Φ₀(H); Thm B-NG5
"multiplicative-hybrid collapse" (multiplicative base ⇒ Φ̂₀=Φ₀); Ramsey R(3,3)=6 functional Φ_tf(C̄7)=√5 but fails on
C5²; Φ_Box, Φ_Hom, strict vector colouring, prime-3 Hom(K₃,Ḡ)**; Stage 14/22: Vrana convex corners
(`AsymptoticSpectrumProbe.lean`), octonion fitting (`SheafAndSFTBarriers.lean`), Thm C-GeoRank, T_ori subrank=3,
rk_psd ≥ 4. Further traps caught on the frontier's Spark 9-B2 (§6.3): α(C5⊠H27)=13 already certified (Stage 25 Cycle 2);
GGOW ncrank / blown-up M_d(F) sealed (`research/01_spectral_and_upper_atlas/c7_new_math/cycle28`, `cycle29/CYCLE29_PLAN.md`, "F116"); indefinite /
Lorentzian (6,1,20) / Krein (p,q) orthogonal representations sealed (Thm S26-A1(b) via S27⊠H27: 21<27; M29-B2);
**all entanglement-assisted bounds sealed (`stage20/cycle2/wedge_a_c2.md`, `stage25/CORE_THEORY_MAP.md`,
`c7_new_math/cycle17/28`) — "any useful Φ separating H27 (<9) MUST be entanglement-UNSOUND".**
Declared open for B2: unassisted-only multi-copy operator-system invariants; non-support complement-triangle bilinear
algebras; genuinely non-multiplicative bases inside Φ̂₀.

**Blackboard's own new items.**
- α=A₂ "sweet spot" for the tilted 6th-moment law: A_fac=Z₁·A₂/Z₂=0.862937 (log₇=−0.075756), rank-1 part
  log₇=−0.49021 vs floor −0.38370 (margin +0.10651n, vs +0.07689n at α=1); μ̂_{A₂}(±2)=0 exactly so M₆^{(A₂)}(H) lives
  on {0,±1,±3}ⁿ and equals E[(Y₂−1)⁶] ("Isomorphism I": linear corner A2 ≡ nonlinear field Y₂).
- **Exact half-integer grid reduction**: T_{3.5}ⁿ has period 7·½, so the hypercube-corner average of a unit-cube
  packing restricted to a coset y₀+½Z₇ⁿ equals the integer width-4 box count
  N₄(z)=|I_{y₀}∩(z+{0,1,2,3}ⁿ)| ≤ (32/17)ⁿ=1.882353ⁿ for all z (for 9/16-type quiet families at a=17/32), mean
  (4/7)ⁿ|I|. |1̂_{{0,1,2,3}}(ξ)|=[4, 1.8019, 0.4450, 1.2470] (no dead modes). Adjacent observers differ by a face shift
  of 4 ≡ −3 mod 7 (non-adjacent on C7, adjacent on C5). EF[5,3]₇: mean 20.898, min 18, max 24.
- §6 Beat-1: "Universal non-block subspace quotient inequality" F(M) ≤ BC(ν_V,ν_W)=Σ√(ν_Vν_W) ≤ 1 with W^T=V^TM⁻¹,
  any rank-s V; trivial (=1) for nilpotent shears, cured by transverse coordinate projection V_S (BC=0.795733 on
  Overlap_Nilpotent_d6_s3). 2^n-observer Hamming identity S_C(z)=Σ_ε N₄(b+3ε)=Σ_{x∈C}2^{n−d_H(x,z)} has 1/8
  per-coordinate Fourier damping ⇒ flat to <1% for any code with d^⊥ ≥ 4 (so that identity alone has no teeth);
  twin-exclusion d_H ≥ 2 is NOT inherited by the discretised code.
- §7 Beat-2 (dual-lab theorems as summarised on the blackboard): "PHASE-3 LOCK: 46/46 corner-A1 bosses killed" by
  Thm S26-C9-3+ (entropy-collision submatrix: F(M) ≤ exp(−(β/2)[H₂(ν_W) − s′H_{1/(1+β)}(q)]); slopes
  0.587647·d_min(W) (q_dual), 0.438942·d_min(W) (q₅); sparsity ladder to b_eff ≥ 3), C9-7 (F(E+UV^T) ≤ 7^r F(E)),
  C9-8 (F([[A,C],[B,D]]) ≤ 7^{rk B}F(A)F(D)), C9-6 (random-subset averaged Parseval), C9-1 + **entropic
  Darmois–Skitovich/Feldman identity 2ln(1/F(M)) = Σ_j KL(P_j‖q₅)+Σ_i KL(Q_i‖q₅)+I(Z*)+I(MZ*)** (verified 4.6e-16;
  q₅ non-Gaussianity gap 0.818163 nats). Corner A2: Thm S26-C9-5 (2v∈A_n; rank-1 annihilated for d_min(V) ≥ 0.2817n at
  2k=10); the a=0 floor M_{2k}^{(α)}(H) ≥ 7^{−0.383701n} is independent of k; Thm S26-C9-9 (Schur-PSD ellipse cap,
  det K₂=+0.07068760; L₂^{(A₂)}<0 on the p₃=0 boundary; global L₂^{(A₂)} down to +0.0351; critical exponent p*→2.513613).
- **Highway B1: Thm F9-PSD-Exact and Thm F9-WN (frontier, "#97 landmark")** — generalising the cycle-5 shift-tree
  dispersion: a single "Galois–Lovász kernel" w_*=t_*w^{(1)}+(1−t_*)w^{(2)} (t_*=0.356896, ŵ_*(1)=ŵ_*(3)=1.088145>1)
  kills 100% of mix1/mix2/mix3; over all 1-D PSD kernels the surviving type polytope is the simplex
  S₇={p∈Δ₃: q̂(j) ≤ 0} (97.36% of Δ₃ killed; p₀ ≤ 1/7). With 3·C(k,2) pair-difference PSD kernels S₇ collapses to one
  point: **for every δ>0 and every 1<R<Θ(C7) there is a rate-(R−o(1)) code with 100% of dominant Parseval mass within
  ‖q_ξ−Unif(Z₇)‖₂<δ ("universal white-noise concentration")**. Stated consequence: "permanently seals ALL unweighted
  2-point Parseval attacks"; survivors: exponentially-weighted rare-tail mix1 balance (white noise has unsigned surplus
  1.053137ⁿ vs C5's 1.000000ⁿ) and multi-observer {0,1}-idempotence.
- **Highway B2: Thm F9-Env** — for every base Φ₀ ≥ α with Φ₀(K₁)=1 (multiplicative or not),
  Φ̂₀(G) ≥ max(|V(G)|/Φ₀(Ḡ), limsup Φ₀(G^{⊠k})^{1/k}); hence every ϑ-dominated base (Las_r, Sym², Sym²+PPT, ϑ⁺, SA,
  min(ϑ,H_f^R)) gives Φ̂₀(C7) ≥ ϑ(C7), Φ̂₀(H27) ≥ 9. Schatten-p guard: projection ϑ_{S_p} sealed for p ≥ 1 (Stage 18
  Thm B-NG1), unsound for 0<p<1; I-fitting Φ^I_{S_p}(G)=inf_{M fits G,|M_ii|≥1}‖M‖_{S_p}^p declared "genuinely
  unsealed, 100% sound, ⊠-submultiplicative" — and then sealed the same cycle by Thm F9-Sp (see synth).

**Primal cycle 9** (`primal/cycle9_breakthrough/`, verifier 10/10; max verified C7 rate 3.214096; alert FALSE):
- Forge 9A: 10 non-block matrices d=8,9. **Kirchhoff–Laplacian Householder involutions** M=I−2B_G L_G⁻¹B_G^T mod 7
  (G connected, τ(G)≢0 mod 7; M=M^T=M⁻¹, 100% dense) and an isotropic nilpotent shear make the canonical quotient
  bound BC_can ≡ 1 exactly; all 10 rescued by transverse BC_crd^{1/d} ≤ 0.9099 and by C9-3/C9-3+ (0.960^d..0.968^d).
  Iterated b=2 RG: c_KL(1,1) 0.039555→0.048960→0.036164→0.010015→0.000374 for depth k=0..4 (RG weakens past k ≥ 3).
- Forge 9C: 9 FinalBoss_v3 sparse+low-rank matrices d=8..24; v3_SparseB2_Rank1_d16 exposed an O(1) stall of standalone
  C9-3 (blows up to 1.01606^16 at sp=4), killed by C9-7 (0.86328^16); v3_SublinSqrt_3Lay_d24_r2 0.96762^24;
  clustered 4×B4+rank2 d=16 killed only with cross-cluster column selection (0.66347).
  Entropic DS: multi-information is 64.4%–90.6% of 2ln(1/F) on 5 d=8 bosses.
- Corner A2 testbed: at α=1 random dense 3-block codes show 99.74–99.95% destructive signed cancellation in M₆
  (unsigned log₇(M₆^abs)/n = −0.1419..−0.3446 > −0.383701: **every unsigned bound fails even on random codes**);
  at α=A₂ EF_5_3_⊕2/⊕3 have exactly zero cancellation (M₆=M₆^abs). 2k=6 margin at α=A₂ is narrow
  (Rand_Dense3Blk_d6_n16: −0.3493 > −0.3837); 2k=8: −0.4315; 2k=10: −0.5055 (M₁₀/(945M₂⁵)=1.037, rank-1 share 7.71e-10);
  AdvEF_MinM2_d4_n10 stays sub-Gaussian (0.448; log₇M₁₀/n=−0.2545).
- Forge 9B: 27 witnesses for N₄. EF[5,3]₇ maxN₄=24=1.88818⁵ (+1 above (32/17)⁵=23.63) and the only code with
  corr(N₄,M₂)<0 (−0.1210). Direct N₄-quiet codes: C7 d=3 (cap 6) M=25; d=4 (cap 12) M=81; **d=5 (cap 23) M=249
  (rate 3.015)**; C5 (a=0.56): d=5 (cap 18) M=40 (2.091). Off-half-lattice circ7m/circ5m (m=2,3, radius 2m) packings
  lower peak N₄ (8→6, 12→8, 8→7).
- mix1 (c₂=0) share of Var(N₄): 77.75–97.49% on 9/9 C7 codes vs 0.00–16.60% on 7/7 C5 codes (d≥4); explained by
  |B̂₄(±1)|²/|B̂₄(±2)|²=16.44 on Z₇ and by white noise (0.978064^d; exact finite-d 88.79%, 87.06%, 85.29% at d=5,6,7
  per synth).
- F9-WN check: ‖q_C−Unif(Z₇)‖₂ = 0.13444 (d=3) → 0.02583 → 0.01035 → 0.00436 (d=6) on C7_ILS codes; Lin[7,4]₇ 0.00271
  (inside S₇). Strict w_*-quietness (no η slack) collapses to 2^d (M=8,16): the 1+ηⁿ tolerance is essential.

**Synth cycle 9** (16/16 after two real pre-lock patches):
- **Soundness bug in the dual lab's C9-3+/C9-4+/C9-6**: the claim F_{q₅}(M)=F_{q₅}(M^T) is false
  (star-shear M₃: 0.82622628 vs 0.81470469). Correct law: F_{q₅}(M)=F_{q₅}(M⁻¹)=F_{q_dual}(M^{−T})=F_{q_dual}(M^T);
  exactly four valid (view, twin) pairs {(M,q_dual),(M⁻¹,q_dual),(M^T,q₅),(M^{−T},q₅)}; 16/46 boss kills had used
  invalid pairs; after patch 46/46 kills, worst root 0.976138^d.
- **Thm F9-TensorS classification fix**: ⊠-closed order-s fitting-tensor supports valid iff "non-K_s-cluster /
  induced-P₃" (s=3: 4/256; s=4: 50/64 allowed incl. 12 disconnected P₃⊔K₁); all collapse (flattening/tensor rank,
  geometric rank via Thm C-GeoRank, slice rank ≥ minrk by subadditivity) ⇒ sealed at ≥ minrk ≥ 3.5^d.
- Other frontier theorems as reported: Thm F9-Flat3 (4 flattened 3-tensor operator-norm SDPs; 16/16 independent
  primal=dual Clarabel SDPs, gap 2.52e-9); independent MILP α(C5⊠H27)=13; **Thm F9-Sp (Schatten-p, 0<p<1, I-fitting:
  H27 → 8.423118 < 9, i.e. genuinely entanglement-unsound, yet sealed on cycles by Weyl log-majorisation and unsound on
  cliques K_m → m^p)**; Thm F9-Qw(2): 0 ≤ Y₂(y) ≤ e^{o(n)}; **Thm F9-NL-Mom: every rate-ϑ(C7) nonlinear code must have
  E[(Y₂−1)^{2k}] ≥ (1−o(1))·7^{−0.383701n} for all k ≥ 1, vs white-noise Gaussian decay 7^{−0.130479kn}
  (margin +0.2687n at 2k=10)**. Y₂ exists only on C7 (a₂(C5)=−1.618<0).
- Synth's "exact unification": corner A2 (linear M₂^{(A₂)}, κ_{2k}^{(A₂)}) and highway B1 (Var(Y₂), κ_{2k}(Y₂)) are the
  same mechanism. Remaining gap stated: (1) rare-tail mix1 variance M₂^{(A₂)}<1 — "+0.0351 away on linear codes at
  p=(0.48, 0.4525, 0, 0.0675)"; (2) connected 2k-point cumulants κ_{2k}(Y₂), 2k=8,10.
- W32.3 "exact surviving escape rule": Φ must break both support-only tensor constraints and ϑ-domination
  (non-support algebraic / polynomial-ideal / quantum-channel-simulation semiring valuations).
- Minor: swapped display keys q5_val/dual_val in `primal/cycle9_breakthrough/forge9d_thm_f9_wn_and_psd_test.json`
  (0.66347 is the valid (M,q_dual) bound) — synth logs it; not stated as fixed.

### Cycle 10 ("Endgame", 10 Dec 2026)

Sources: `integration/CYCLE10_BLACKBOARD.md` (Rev 4, synced through #121),
`primal/cycle10_endgame/CYCLE10_PRIMAL_REPORT.md`, `synth/cycle10_endgame/CYCLE10_AUDIT_SYNTHESIS.md`.

**Question.** "Unified Y₂ engine": if Θ(C7)=ϑ(C7) then for every ε,δ there is a nonlinear code C_n of rate ϑe^{−ε} obeying
five simultaneous laws for the C7-only nonnegative field Y₂(y)=(7ⁿ/|C|)(μ_{A₂}^{⊗n}*1_C)(y)
(μ̂_{A₂}=[1, +0.69202147, 0, −0.55495813]); try to contradict them. In parallel: finish linear corners A1/A2;
≤25% budget on W32.3 spectrum points.

**The five laws (blackboard §2.1), as stated there:**
1. Codeword crater (Thm F9-NL-Mom): Y₂(x)=0.384043ⁿe^{εn}→0 on C ⇒ E[(Y₂−1)^{2k}] ≥ (1−o(1))7^{−0.38370130n}e^{−εn} ∀k,
   vs white-noise Gaussian 7^{−0.13047881kn}.
2. Thm F9-Qw(2): 0 ≤ Y₂ ≤ Kn(1+δ)ⁿ everywhere, E[Y₂^p] ≤ e^{o(n)}.
3. **Thm F10-Galois-Act**: for the "Galois–Lovász mixture" w_{t_opt}=t_opt w^{(1)}+(1−t_opt)w^{(2)}, t_opt=0.52604754,
   quietness L_{w_t}(y) ≤ 1+ηⁿ on C_n forces Σ_{ξ∈mix1, wt(ξ)≥α₀n} P_C(ξ)μ̂_{A₂}^{⊗n}(ξ)² ≤ 0.81029845^{α₀n}·D_act(ε),
   D_act(ε)=(1+ηⁿ)(ϑ/R)ⁿ−1; p_galois*=1.50915383.
4. Thm F9-WN white-noise flatness.
5. Thm F1-A parity Ward; on linear codes E[(Y₂−1)³] ≥ 0 always (exactly 0 on EF[5,3]₇).

**Minute-1 catches (blackboard §1.1, §6):**
- **Linear "Thm F10-Lin-M2" (frontier) is FALSE**: counterexample EF[5,3]₇: D_act=0.17184449 but
  Σ_{v≠0}Πψ_{t_opt}(v_j)=0.84494639 (4.917× larger), L_{w_t}(0)=1.57439525>1. Reason: the mixture mixes
  *coordinatewise* scalings (2 on S^c, 1 on S), whereas a linear code is only invariant under *global* v↦2v.
  The nonlinear Thm F10-Galois-Act (for shift-tree dispersed codes of Thm F9-Qw(3)) stands. Blackboard calls this a
  "structural inversion: unrestricted nonlinear quietness is strictly stronger than arbitrary linear codes".
- Trap HC-1: 1-D L₂→L_{2k} hypercontractive factorisation of Y₂−1 is dead (ρ_HC(7,4) ≤ 0.509136, (7,6) ≤ 0.378718,
  (7,8) ≤ 0.313786, (7,10) ≤ 0.273499; need ρ > 0.824027). Also recalls Stage 25 / `upper_attack_v6/gen12 Thm S40(b)`
  seals: single-step F₇^r Bonami–Beckner (6.972), Young–Beckner E_{2k} (gen18), nonnegative Riesz products (gen19, sharp
  at 2.606194=1/R_W*), cube-packing level-k DSC hypercontractivity.
- Trap WN-2: PSD quietness kernels alone cannot beat white-noise variance 7^{−0.130479n}; and 0 ≤ Y₂ ≤ e^{o(n)} +
  Var(Y₂) ≤ 7^{−εn} is fully consistent with the crater.
- **Trap R325-3 / R325-G10 (the key soundness check): at the already-achievable rate R=3.25884075 the crater alone
  forces E[(Y₂−1)^{2k}] ≥ 7^{−0.392895n} and G₁₀=M₁₀/(945M₂⁵) ≥ 7^{+0.2135n}. So no argument that ignores
  D_act(ε)=(ϑ/R)ⁿ−1→0 (which is 7^{+0.00919n} at 3.25884) can be sound.** Finite-d "sub-Gaussian" G₁₀<1 at d=5 is a
  log₇(945)/5=+0.704 artefact.
- Beat-2: odd-moment positivity M₃ ≥ 0 refuted for nonlinear codes at low rate (C={0,3}⊂C7: M₃=−0.110617) but 0/6
  high-rate adversaries broke it (min +0.001055).
- Frontier Beat-2 theorems as summarised: non-separable k=2,3 Galois-Act (p=2 contraction 0.810298→0.801621→0.789143;
  p*: 1.5092→1.4881→<1.46); **Thm F10-Block-Duality: exact k→∞ floor (1+2|λ(1)|^p+2|λ(3)|^p)/ϑ(C7) = 1.053137 (p=1),
  0.775769 (p=2); p_∞*=1.15751317** (corrected by synth #122: finite-k floor is (a_p^k−1)/(ϑ^k−1));
  **Thm F10-Cross: exact Q(cos π/7) identity φ₇(1)λ(1) ≡ a_* ⇒ Cov(U₁,Y₂) ≥ 0 always; the "Galois-rotated" field U₂
  isolates odd-c₃ mix1 parity with corr(U₂,Y₂)=−0.9785 on EF[5,3]₇ (white noise: +(0.182018)ⁿ)**;
  Thm F10-SecFloor (secondary quietness tail ≥ 0.789071ⁿ on any rate-ϑ code);
  Thm F10-SZ-Fix (replaces Cycle 9's unproved "100 C5⊔H27" remark by a Legendre-dual crossing p_*=0.69254335 on
  7C5⊔H27, 8C5⊔H27, 15C5⊔2H27, gap −0.349%); **Thm F10-Idem-Fit / F10-Spec-Unique: Haemers rank is the unique sound,
  clique-normalised, ⊠-submultiplicative monotone singular-value sum Σg(σ_i(M)) on I-fitting matrices.**
- Dual Beat-2 as summarised: Thm S26-C10-1/-2 (zero-pinning "Galois K₇-PSD" cuts the linear L₂^{(A₂)} gap
  +0.035138 → +0.016841 at [0.675,0.275,0,0.05]; p* 2.5136 → 2.424; group-averaging + Sinkhorn shows this rank-1
  envelope is asymptotically exact to 10+ digits; 2-D edge-supported PSD maximiser is uniquely (u₁,u₁²));
  **the raw linear code EF[5,3]₇^{⊕(n/5)} has log₇(M₂^{(A₂)})/n = +0.015935, within 0.0009 of +0.016841 — raw linear
  single-kernel PSD cannot go below +0.015935**; Thm S26-C10-NL lifts K₇-PSD to nonlinear codes (+0.2917 → +0.0678);
  Thm S26-C10-3 (bounded-degree disjoint-column BC; wt-2 constants 0.976242/0.980417) and C10-5 (zero-log-d greedy
  low-cut peeling F(M) ≤ 7^{3φd}F(M_core)ΠF(A_t); L×L torus grids ≤ 0.980801^d [blackboard] / 0.983747^d at K=200
  [synth]); "61/61 corner-A1 kills"; Conj C6-A2 reduced to a pure φ-rank-expander core.

**Primal cycle 10** (`primal/cycle10_endgame/`, verifier 7/7; max rate 3.223710 [euler_d4_108]; alert FALSE):
- forge10a: Y₂ X-ray on 17 codes (10 certified + 7 forged nonlinear). Uncapped nonlinear codes: 99.4–100% of M₁₀ from
  off-code spikes Y₂>2 (G₁₀=2.95..15.48). **AdvY2_QuietNL_d5_M325** (non-affine, rate 3.180, max Y₂=2.00): on-C share
  33.1%, G₁₀=0.27, κ₁₀/M₁₀=−1.20; AdvY2_MaxK10_Quiet_d5_M315 (G₁₀=0.24). EF[5,3]₇: max Y₂=1.89, on-C 50.7%, G₁₀=0.29,
  and max L_{w_t}(C)=1.5744>1 (the linear counterexample).
- forge10b/d: 15 "b=2 non-expanding web" matrices d=8..36 (2-D torus grids, B₂/S₂ expander webs, star-shear web), all
  killed under the 4-pair law by C9-3+ (0.9600^d..0.9857^d) and C10-3 DisjBC (Web2D_Torus_B2Pair_d36:
  0.30985=0.96798^36). Permanent M₃ star-shear regression (0.82622628 vs 0.81470469).
- forge10c: corr(L_{w_t},Y₂) = −0.583..−0.897 on 10/10 codes. M₃ results above.
- forge10d: 17/17 Cov(U₁,Y₂) ≥ 0 (exactly 0 on the two linear codes), 17/17 Cov(U₂,Y₂)<0, sec_root ≥ 0.8893>0.789071.

**Synth cycle 10** (15/15; zero Phase-B defects; two Phase-A catches: F10-Lin-M2 refuted; finite-k Block-Duality
claim refuted at k=1,p=10 (ρ₁(10)=0.03332651 ≪ 0.318271) and replaced by the exact floor (a_p^k−1)/(ϑ^k−1)).
Synth's **four "exact walls" on single-moment Y₂ concentration**:
 1. Block-Duality: no k-block exact-D_act PSD kernel contracts M₂ faster than white noise (a₂/ϑ=0.775769 ⇒
    log₇Var ≥ −0.1305n, 0.253n above the crater floor), nor contracts L₁ at all (a₁/ϑ=1.053137>1).
 2. Trap R325-G10 (G₁₀ ≥ 7^{+0.213530n} already at the achievable rate).
 3. SecFloor + forge10c: M₃ cannot be forced negative near capacity; U₂−Y₂ positive-tail floor 0.789071ⁿ.
 4. Thm S26-C10-2DSeal (2-D edge-supported PSD kernels: unique maximiser (u₁,u₁²), analytic KKT λ₀₃=4u₁, λ₃₃=4u₁²,
    strong-duality error 7.48e-50) + Thm F10-Spec-Unique ⇒ "any spectral point beating ϑ(C7) MUST break out of
    quadratic/singular-value algebra into genuinely higher-order non-rank functionals".
 Corner A1: sole surviving regime = linear-cut φ-rank-expanders with sublinear degrees 1 ≪ b(d) ≪ δd and b_eff<3
 (synth notes it is not known whether this regime is even non-empty).
 Also verified: H27 min_c rank_{F_p}(A+cI)=7 for p∈{2,3,5,7}; R_crit=2.573744; p30_ratio=0.597171;
 A_C(x)² ≤ A_C(x) autocorrelation lift on 7/7 forged nonlinear codes.
 Cycle 11 options: 11-A off-codeword truncated moments Y₂^off / exponential tilting, or "non-quadratic / higher-order
 tensor spectral point (3-tensor / quantum-channel / **Lasserre** / Strassen asymptotic-spectrum functional)";
 11-B close Conj C6-A2 on sublinear-degree rank-expanders; 11-C both (recommended).


---

## 1. Coverage

Slice: Stage 26 cycles 6–10, three of the labs (integration blackboard, primal, synth). All dated 10 Dec 2026 in the
sources. Paths under `research/05_exact_theta_stages/stage26_theta_c7/`.

| Location | md | py | cpp | json |
|---|---|---|---|---|
| `integration/CYCLE{6_FUSED,7_ENDGAME,8,9,10}_BLACKBOARD.md` | 5 | – | – | – |
| `primal/cycle6_fused/` | 1 | 4 | 4 | 2 |
| `primal/cycle7_endgame/` | 1 | 3 | 3 | 7 |
| `primal/cycle8_breakthrough/` | 1 | 5 | 1 | 6 |
| `primal/cycle9_breakthrough/` | 1 | 5 | 0 | 5 |
| `primal/cycle10_endgame/` | 1 | 5 | 0 | 5 |
| `synth/cycle6_fused/` | 1 | 4 | 0 | 4 |
| `synth/cycle7_endgame/` | 1 | 4 | 0 | 4 |
| `synth/cycle8_breakthrough/` | 1 | 6 | 0 | 6 |
| `synth/cycle9_breakthrough/` | 1 | 6 | 0 | 6 |
| `synth/cycle10_endgame/` | 1 | 4 | 0 | 4 |
| **Total (118 files)** | **15** | **46** | **8** | **49** |

- **Read in full:** all 15 Markdown documents (5 blackboards, 5 primal reports, 5 audit syntheses). No .txt or .lean
  files exist in this slice.
- **Code (54 files):** read the header docstring / opening block of every primal .py and .cpp (enough to state what
  each computes; results taken from the reports and JSONs). The synth audit scripts (24 .py, 8k–91k each) were NOT
  opened individually; their purpose and outcomes are taken from the audit syntheses and from their `_out.json`.
- **JSON (49 files):** loaded every file and inspected top-level structure and first records; did not read record by
  record. No file failed to parse.
- **Not read (out of slice, but heavily cited by it):** `dual/cycle6..10_*/` and `frontier/cycle8..10_*/` reports.
  Every statement below about a "Thm S26-C*" or "Thm F*" is therefore *as relayed by the blackboard or by synth*,
  not checked against the theorem's own report. Likewise cycles 3–5 ("Astra6.2") material is quoted second-hand.
- Nothing was executed except read-only listing/JSON-key inspection.

## 3. Results that stand

Tier vocabulary used by the sources: "Lean-certified" (only the corridor and the three ShannonC7 files cited);
"zero-shared-code audited" = re-derived and re-coded by the synth lab, usually with `mpmath.iv(50)` interval
arithmetic or exact integer arithmetic; "verified by primal verifier" = the authoring lab's own standalone script;
"numerical" = floating SDP/LP/search. None of the items below is Lean-certified unless marked. Nothing in this slice
changes the Θ(C7) corridor.

### 3a. About C7, codes, and upper-bound mechanisms (reusable for Θ(C7) itself)

| # | Statement | Tier (as source states) | Path |
|---|---|---|---|
| R1 | Lean-cited: α(circ_{7m}^{⊠d})=α(C7^{⊠d}) ∀m,d; W32.3 complement-sacrifice window; ϑ(C7) conjugates [3.317667, 1.274127, −11.591794] ⇒ ϑ^d∉N, no finite nonneg-integer transfer matrix attains ϑ | Lean (cited: `ShannonC7/ContinuousTorusAndCatalytic.lean`, `ComplementDuality.lean`, `NonPerronBarrier.lean`) | `integration/CYCLE8_BLACKBOARD.md` §1.1 |
| R2 | One-coordinate triple census for supp μ̂₂={0,±1,±3} ⊂ Z₇: zero-sum triples 19/19 positive weight (c₃∈{0:7, 2:12}); sum ±3: 18/19 negative; Z₇ vs Z₅ tuple counts (19,0,8,0) vs (6,8) | exact enumeration, audited | CYCLE7 blackboard §2 (2-B); `synth/cycle8_breakthrough/CYCLE8_AUDIT_SYNTHESIS.md` §2.2 |
| R3 | Ward identity (Thm F1-A): on every code in C7^{⊠n}, E[M₂^k]=E[Y₂^k] for k ≤ 3 (ward_k3=0 to 1e-15 on 8/8 codes); fails on C5 (+0.66..+12.39). M₄/Y₄∈[0.998,1.034] on C7 | exact identity (frontier), audited on 15–16 codes | `primal/cycle8_breakthrough/CYCLE8_PRIMAL_REPORT.md` §2.1; synth C8 §2.2 |
| R4 | Thm F1-B(b): a 2-atom one-point joint law satisfies all one-point moment laws ⇒ no one-point marginal moment inequality on (1_I, L_a, L₂^±, L₃, L′) can refute Θ=ϑ | proved (frontier), audited | synth C8 §1 item 5; CYCLE9 blackboard §1.2 |
| R5 | Entropy pinch for a-quiet codes: n h_a − ln(1/α) ≤ H(X|Y) ≤ n h_a, h_a=2a ln(1/a)/(1+2a) (0.304605 at 9/16; 0.309770 at u₁) | proved on paper (blackboard, sign corrected by synth #47) | CYCLE7 blackboard §2 (2-A); `synth/cycle7_endgame/CYCLE7_AUDIT_SYNTHESIS.md` §3 catch 2 |
| R6 | Winner-term bound: E_y[W(y)] ≤ (R(1+2a²)/7)^{n/2}; at R→B_a load comes from ≥1.140805ⁿ codewords (a=9/16) | proved (4-line C–S), gate-audited | CYCLE6 blackboard §1.2 catch 3; `synth/cycle6_fused/audit_cycle6_blackboard_gates_out.json` |
| R7 | Closed-form 5/8-quiet C5 family C₀(k)⊂I₅^k, k ≤ 103 (d ≤ 206), rate 2.218666 = 99.84% of 20/9; ub(206)=0.987571, ub(208)=1.003002 | proved (Fourier bound) + iv(50) audited + brute force d=4,6 | `primal/cycle7_endgame/CYCLE7_REPORT.md` §2.1; synth C7 §1 block 2 |
| R8 | Quiet packings at a=9/16: q₂=8, q₃=26 exact; q₄ ≥ 79, q₅ ≥ 240, q₆ ≥ 727 (witness lower bounds); at a_*: 8, 26, 81, 250, 756; linear 9/16-quiet [7,4]₇ M=2401 (rate 3.040277); N₄-quiet d=5 M=249 | exact-integer verified witnesses; d=2,3 exact optimum | `primal/cycle6_fused/CYCLE6_REPORT.md` §4; `primal/cycle7_endgame/…` ; `primal/cycle9_breakthrough/…` §2.1 |
| R9 | EF[5,3]₇ (H=[[1,0,1,1,3],[0,1,2,4,1]], 343 words, rate 3.214096): a_*-quiet with 0/49 overloads (2/49 at 9/16, max 1.006768); κ₃=0, T_{A*}=0; max Y₂=1.8921; M₄/Y₄=1.000; corr(U₂,Y₂)=−0.97847; NOT w_{t_opt}-quiet (L(0)=1.57439525); D_act=0.17184449 | exact, audited repeatedly | synth C6 §3.1; primal C7 §2.2; CYCLE10 blackboard §1.1 |
| R10 | Half-integer grid reduction: hypercube-corner average of a unit-cube packing on T_{3.5}ⁿ = integer width-4 box count N₄(z)=|I∩(z+{0,1,2,3}ⁿ)|; Hamming identity Σ_ε N₄(b+3ε)=Σ_{x∈C}2^{n−d_H(x,z)} | exact identity, verified to 0 error (three labs) | `integration/CYCLE9_BLACKBOARD.md` §3 (9-B1), §6.2; primal C9 §2.1 |
| R11 | Thm F9-PSD-Exact / F9-WN (universal white-noise concentration: for every R<Θ(C7) and δ>0 a rate-(R−o(1)) code has all dominant Parseval mass within δ of uniform type); surviving 1-D polytope S₇ (volume share 1/49 per synth) | proved (frontier), audited iv(50); empirically ‖q_C−U‖₂ 0.134→0.0044 (d=3..6) | CYCLE9 blackboard §7.3; `synth/cycle9_breakthrough/CYCLE9_AUDIT_SYNTHESIS.md`; primal C9 §2.2 |
| R12 | Thm F9-NL-Mom + F9-Qw(2): any rate-ϑ nonlinear family can be taken with 0 ≤ Y₂ ≤ e^{o(n)} and must have E[(Y₂−1)^{2k}] ≥ (1−o(1))7^{−0.383701n} ∀k | proved (frontier), audited | synth C9 §3.2; CYCLE10 blackboard §2.1 |
| R13 | Thm F10-Galois-Act (k=1,2,3): on w-quiet dispersed nonlinear codes, extensive-weight mix1 variance ≤ ρ^{α₀n}·D_act, ρ=0.81029845 (k=1), 0.801621 (k=2), 0.789144 (k=3); p*=1.50915383 → <1.46 | proved (frontier), audited iv(50) on all 49/343 DFTs | CYCLE10 blackboard §1.1, §6.4; `synth/cycle10_endgame/CYCLE10_AUDIT_SYNTHESIS.md` §2 |
| R14 | Thm F10-Block-Duality: finite-k floor ρ_k(p) ≥ (a_p^k−1)/(ϑ^k−1) → a_p/ϑ; a₁/ϑ=1.053137, a₂/ϑ=0.775769; p_∞*=1.1575131721 | proved (frontier; finite-k form corrected by synth #122), audited | synth C10 §1 catch 2, §2 |
| R15 | Trap R325-G10: at R=3.25884075 the crater forces E[(Y₂−1)^{2k}] ≥ 7^{−0.392895n} and G₁₀ ≥ 7^{+0.213530n}; hence any valid contradiction must use D_act→0 | proved (calibration argument), audited | CYCLE10 blackboard §1.1 item 2, §6.2; synth C10 §3 |
| R16 | Thm F10-Cross: φ₇(1)λ(1)=a_* exactly in Q(cos π/7) ⇒ Cov(U₁,Y₂) ≥ 0 on every code; Cov(U₂,Y₂)<0 on 17/17 tested codes (empirical) | identity proved/audited (<1e-47); sign of Cov(U₂,Y₂) numerical | CYCLE10 blackboard §6.4; primal C10 §1.1 |
| R17 | Nonlinear M₃=E[(Y₂−1)³] can be negative: C={0,3}⊂C7 gives −0.110617; linear codes have M₃ ≥ 0 | exact | `primal/cycle10_endgame/CYCLE10_PRIMAL_REPORT.md` §1.1 |
| R18 | Seals of candidate spectrum functionals (W32.3): Thm F2-A (all von Neumann projection functionals reduce to ϑ), F2-B (tropical fitting rank ≥ χ̄ on odd cycles; K₂-blowup unsound), F2-C (Sym², Sym²+PPT unsound: C7·C̄7=6.557<7; full PPT gives C5=2.000), F2-D (Hausdorff–Young ℓ_p umbrella ≤ ϑ(C̄7)); F9-Env (every ϑ-dominated base in the semiring envelope gives ≥ ϑ(C7)); F9-TensorS/F9-Flat3 (all ⊠-closed support-constrained fitting tensors, all orders, all fields ≥ minrk); F9-Sp (I-fitting Schatten-p, 0<p<1: sound, H27→8.423118, but no gain on cycles and unsound on cliques); F10-Spec-Unique (Haemers rank unique sound clique-normalised ⊠-submultiplicative monotone singular-value sum); F10-SZ-Fix | proved (frontier), audited (SDPs to 4e-12; MILP α(C5⊠H27)=13) | synth C8 §1–2.2; synth C9 §1–3; synth C10 §2 |
| R19 | One-coordinate 3-tensor LP on tensorising {0,±1}² 9-point support returns exactly ϑ(C7) | numerical LP, gate-audited | CYCLE7 blackboard §1.2 catch 2; `synth/cycle7_endgame/audit_cycle7_blackboard_gates_out.json` |
| R20 | Support-only 4-body bipartite-PSD SDPs (Star-27, Matching-59): c_opt=0 on C5 and C7 | zero-warning dual certificate (Clarabel, residual 2.47e-14) | synth C7 §2.2 block 5 |
| R21 | Thm S26-C10-2DSeal: among 2-D edge-supported PSD kernels the maximiser is uniquely (u₁,u₁²); KKT λ₀₃=4u₁, λ₃₃=4u₁²; strong-duality error 7.48e-50 | analytic + iv audited | synth C10 §2 track 3 block 3 |
| R22 | Optimal-Gram "Bessel" ceilings for letter-multiplicity profiles (rank-3: 3.23358397; rank-4 table; rank-5 3.31007064; rank-6 3.31611542) and the rank-4 4,096-word forcing theorem (patched) | numerical SDP (Clarabel 1e-8/1e-10), exhaustive over 262 profiles, audited | `primal/cycle6_fused/CYCLE6_REPORT.md` §5.1; synth C6 §3.2 |
| R23 | Aut(C7^{⊠d}) has no element of order 9 for d<9; every cyclic/signed-cyclic invariant subspace of F₇⁷ contains a {0,±1} vector; exactly 16 full-support edge-free π₃-invariant [7,2]₇ codes | exact, audited | primal C6 §2–3; synth C6 §3.2 |

### 3b. Linear-code programme (bounds on F(M); bear on Θ_lin(C7) only)

| # | Statement | Tier | Path |
|---|---|---|---|
| L1 | Tools 1–3: F(C) ≤ 2.02632805^s F(C^{(S)}); dual (√5)^s; column/row perturbation 2.39758368^s; RREF light-subspace (5/7)^{d−s′}, 0.58657219^{d−s} | proved (blackboard), iv(50) audited | CYCLE7 blackboard §2 (1-A); synth C7 block 2 |
| L2 | Generic-code floor: C₁⊕C₂ has both relative distances ≥ 0.052669 (critical 0.054278) yet F>1 ⇒ distance-only bounds on generic [2d,d]₇ codes cannot work | exact counterexample, audited | CYCLE7 blackboard §1.1 |
| L3 | Bipartite Sanov pinning (Thm S26-C8-1): F(C_M)|_p ≤ poly(d)e^{−dKL(p‖q₅)}; primal-only δ ≥ 0.165 (≤0.999973), dual-only 0.235 (≤0.999996) | proved, iv(50) audited (11/11 regimes) | CYCLE8 blackboard §2; synth C8 §2.1 |
| L4 | Thm S26-C6-3 → C7-1: contraction for δ ≥ 0.235 → 0.224 | iv(50) box cover, independently re-certified | synth C6 §3.1; synth C7 §2.1 |
| L5 | Thm S26-C7-4 (defect-tolerant Krawtchouk-square), C8-3A/B/C (3C generic only), C8-5a/b, C9-3+, C9-6/7/8, C9-1 + entropic Darmois–Skitovich identity, C10-3, C10-5 | proved (dual), audited; C9-3+ only under the 4-pair law | synth C7–C10 |
| L6 | 4-pair law: F_{q₅}(M)=F_{q₅}(M⁻¹)=F_{q_dual}(M^T)=F_{q_dual}(M^{−T}) ≠ F_{q₅}(M^T) (M₃: 0.82622628 vs 0.81470469) | exact | `synth/cycle9_breakthrough/CYCLE9_AUDIT_SYNTHESIS.md` §2 |
| L7 | Exact F(M) for 41+11+9+10+9+15 forged matrices; shear S₂: F=0.891271; dense-2×2 max 0.863060 | exact enumeration / Fourier-bridge, audited | primal C7–C10 JSONs |
| L8 | "Honest 1-word seal" of Barrier O1-2 (Thm C6-2, C7-5(B), C8-4B); raw linear single-kernel PSD ceiling +0.016841 and EF[5,3]₇^{⊕m} at +0.015935 (Thm C10-1/-2) | proved (dual), audited | synth C8 §1; synth C10 §3.1 |

## 4. Mechanisms tried and how each ended

**Lower-bound (primal) constructions — all ended below 3.258840750759:**
1. Z₉-twisted Frobenius orbits in C̄9⊠C7^6 (P1a). *Proved impossible in the intended form* for d<9 (no order-9
   automorphism); non-automorphism lifts: exact UB 66 for M₃⊕I₃, d=3 exact α ≤ 2; other d=6 operators killed by greedy
   (29) and density — **abandoned at "Minute 1"**, not exhaustively bounded. Hidden assumption that failed: an algebraic
   order-9 map need not preserve adjacency.
2. Frobenius-coupled [7,3]₇ multi-subspace quotients (P1b). Cyclic/signed-cyclic variants *proved impossible* (char-7
   Jordan block). π₃ orbits: search collapses to one subspace (best 100 vs gate 130) — heuristic kill, **abandoned**.
3. Quiet-packing as a regulariser / homotopy to unconstrained (P2a). Finite-d quiet codes are far below 3^d; homotopy
   gain 0, 0, −1, −4. **Abandoned** (empirical). Assumption failed: quietness at small d resembles capacity-achieving structure.
4. Coupled rank-4..7 binary lookup encoders F₂^12→Z₇^7 (P2b). Rank ≤ 3 (and several rank-4 profiles) *proved below
   gate* by SDP ceilings; rank ≥ 4 general case **not proved impossible** — search stalled at 2,200 (rate 3.0025).
5. Spark F3 continuous-torus 3-wave bispectrum flow (cycle 8): jams above zero overlap. **Abandoned** after one test.
6. N₄-quiet / Y₂-quiet / off-half-lattice forges (cycles 9–10): built as test objects, not as record attempts; max rate
   3.180 (nonlinear quiet d=5), 3.223710 (euler_d4_108 from archive).

**Upper-bound mechanisms for unrestricted codes ("NL-2"):**
7. Two-point pair-correlation / variance LPs on quiet codes — *proved impossible*: PAIR_LP array feasible with rate
   56/17 (cycles 3–5), then white-noise concentration (R11) shows the entire unweighted 2-point Parseval family is
   saturated by a dispersed capacity-achieving code.
8. Finite-n free 3-word quiet LP — over-kills C5 at a=5/8 (1.2247/1.4953 < 20/9 attained). *Unsound as an asymptotic
   bound* (non-tensorising finite-n exclusion).
9. Real-space sign tests (κ₃, cov(L̃_a,Ỹ₂²)) — do not separate C7 from quiet C5 (C₀(k), CP-SAT optimal quiet C5 codes).
   *Refuted by counterexample.*
10. Single-observer ratios R_q(a,b), H(X|Y) pinch — *structurally non-refuting* (P₃^{⊠n} Kraft ceiling 1.6188ⁿ; C₀(206)
    reaches 98.02% of the ceiling).
11. One-coordinate product 3-tensor dual — returns exactly ϑ (R19). *Proved no gain.*
12. Support-only 4-body PSD SDPs — c_opt=0 (R20). *Proved no gain.*
13. Checkerboard parity on the pure zero face {0,±3}ⁿ — mass on that face is 0 on EF[5,3]₇ and decays to 6.4% by d=6;
    even/odd output-parity split has the wrong sign on EF[5,3]₇ and [7,4]₇ (mixed 1+1−3 triples). *Refuted.*
14. All one-point marginal moment inequalities — *proved impossible* (R4).
15. 1-D hypercontractive factorisation of Y₂−1 — *proved impossible* (Trap HC-1 constants).
16. Sub-Gaussianity of Y₂ (G₁₀ bounded) from Y₂ ≤ e^{o(n)} — *proved impossible* (R15: false already at achievable rate).
17. k-block PSD quietness kernels alone (Galois-Act) — *proved insufficient* (R14: cannot beat white-noise variance; L₁
    cannot contract). The Galois-Act theorem itself stands; it just does not reach the crater floor (gap 0.253n).
18. Forcing M₃<0 near capacity — empirically fails (0/6 adversaries); status **numerical**, not proved.
19. Multi-observer hypercube discrepancy (N₄): exact reduction obtained (R10), Hamming identity shown toothless for
   d^⊥ ≥ 4, **no inequality ever derived** — unfinished, not refuted.
20. Separator-partner cluster overload (Blueprints 1B-2, 8-B1c): fixed-support pigeonhole has a 76.82× entropy deficit;
   the unfixed-support version is proposed in cycle 8 and **never reported on again in this slice** (dropped, no reason).
21. Global {0,1}-idempotence (1̂_C*1̂_C=7ⁿ1̂_C) coupling: named as "surviving highway" in every cycle 7–10 document;
   only the A_C² ≤ A_C autocorrelation lift (Thm C10-NL) was done. **Unfinished.**

**Asymptotic-spectrum functionals (W32.3):** every family tried was sealed (R18), each for a stated reason: reduces to
ϑ (von Neumann, HY, ϑ-dominated envelope bases); ≥ minrk ≥ 3.5 (tropical, support tensors, flattenings); unsound
(Sym²(+PPT), K₂-blowup, Schatten-p on cliques, free-graph product norm on I₅); or no gain on cycles (I-fitting
Schatten-p). Declared still open at end of cycle 10: non-Boolean algebraic/polynomial-ideal valuations; unassisted-only
(entanglement-unsound) multi-copy operator-system invariants. **None constructed.**

**Linear programme:** each successive bound was beaten by a forged matrix family and then repaired
(distance-only → bipartite Sanov; 7^s/49^s bridges → half-split Parseval; block-factorised → quotient-Hölder/RG;
non-block Householder/nilpotent → transverse BC_crd / C9-3+; sparse+rank-1 → C9-7; b=2 webs → C10-3/C10-5).
End state: Conj C6-A2 **still open** on sublinear-degree φ-rank-expanders with b_eff<3 (non-emptiness unknown).
Barrier O1-2: all one-word unsigned bounds *proved impossible*; raw-linear single-kernel PSD *proved unable* to go below
+0.015935 (EF[5,3]₇^{⊕m}); frontier's linear shortcut Thm F10-Lin-M2 *refuted*. Θ_lin(C7)<ϑ(C7) deterministically:
**not proved** in this slice.

## 5. Unfinished threads and stated open questions

- Conj C6-A2 final regime; "is the regime even non-empty?" — `synth/cycle10_endgame/CYCLE10_AUDIT_SYNTHESIS.md` §3.3, §5 (Option 11-B).
- Barrier O1-2 ("11.76% Δ₂ interior island"): needs multi-word signed cancellation in M₆(H) or 3-block tilted
  Prékopa–Leindler; 3-block PL was proposed in cycles 7, 8, 9 (`CYCLE8_BLACKBOARD.md` §2 8-A2; `CYCLE9_BLACKBOARD.md` 9-A2)
  and **no result on it is reported** in any of the three synths.
- Remaining linear gap numbers: L₂^{(A₂)} +0.016841 at p=[0.675,0.275,0,0.05]; connected cumulants κ_{2k}^{(A₂)}, 2k=8,10 —
  `CYCLE10_BLACKBOARD.md` §6.5.
- Off-codeword truncated moments Y₂^off / exponential tilting (Option 11-A) — synth C10 §5.
- Multi-observer coupling: (Y₂, L_{w_t}) across y₁≠y₂; the "3.4× jump" of L_{w_t} between y∈C (=1) and y∉C (≤0.2919) —
  `CYCLE10_BLACKBOARD.md` §2.2 U-1(b). corr(L_{w_t},Y₂)=−0.58..−0.90 measured; no theorem.
- Roth–Schmidt/Beck–Chen discrepancy for N₄ on T_{3.5}ⁿ — `CYCLE9_BLACKBOARD.md` §3; untested.
- Continuous-torus Ward identities on all of Z^d (Umklapp bands, sinc factors) — `CYCLE8_BLACKBOARD.md` 8-B1a; only
  Thm F1-CT (K_β, k=7 negative mode) came of it.
- "Isomorphism II/III" (lifting bipartite Sanov / quotient-Hölder to 2-observer couplings) — `CYCLE8_BLACKBOARD.md` §4,
  `CYCLE9_BLACKBOARD.md` §4; no outcome reported.
- M₃ ≥ 0 near capacity for nonlinear codes: conjectural/empirical — primal C10 §1.1.
- Universal ceiling F(M) ≤ 0.891271^{r_mono(M)}: empirical on 41 matrices — primal C7 §1.1.
- Exact q_d(9/16) for d ≥ 4 — primal C6 §4.
- Blueprint 1A-2 "quantitative finite-field Darmois–Skitovich": became the exact entropic identity (C9-1); the
  stability statement itself was never proved.
- `dual/cycle7_endgame/cycle7_cert_out.json` L502–514 J₄ naming collision (invalid ub for Bridge_5xJ4+rk1) and the
  swapped keys in `primal/cycle9_breakthrough/forge9d_thm_f9_wn_and_psd_test.json`: logged by synth, not stated fixed.
- Open W32.3 targets (above) — `CYCLE10_BLACKBOARD.md` §4.

## 6. Disagreements, overstatements and omissions inside this slice

1. **Lower checkpoint value.** Every document here uses the "external uncertified" checkpoint 3.2588407507589744
   (break-gate 3.258840750759). The current project statement (CLAUDE.md / review brief) is an independently audited
   3.2588407547461085. The gates in this slice are therefore slightly *below* today's bar; any "would have crossed the
   gate" reasoning must be re-read against 3.2588407547.
2. **"q₄(9/16) = 79".** `synth/cycle6_fused/CYCLE6_AUDIT_SYNTHESIS.md` scorecard and §3.2 write "= 79"; the primal
   report (`primal/cycle6_fused/CYCLE6_REPORT.md` §1, §4) writes "q₄ ≥ 79" in the summary but heads the table column
   "Exact/Best". Only d=2,3 are exact. Later blackboards also write "q_4(9/16)=79".
3. **Scope inflation.** Cycle 6–9 syntheses call the linear programme "closest to a full proof", "within reach",
   "almost fully closed", "zero blind alleys left". What it targets is Θ_lin(C7)<ϑ(C7) plus the "NL-1" class, and at the
   end of cycle 10 both its corners remain open; moreover cycle 10 (Thm C10-1/-2 + EF^{⊕m}) shows the single-kernel
   route for corner A2 cannot close on raw linear codes. A reader of `CYCLE9_AUDIT_SYNTHESIS.md` alone would not learn this.
4. **"46/46 bosses killed, 0 violations … independently verified"** — `integration/CYCLE9_BLACKBOARD.md` §7.1 and footer
   (Rev 5, through #99) predate synth's #104 finding that 16/46 of those kills used invalid (view, twin) pairs
   (`synth/cycle9_breakthrough/CYCLE9_AUDIT_SYNTHESIS.md` §2.1). The blackboard was not revised; the correction appears
   only in synth and in `CYCLE10_BLACKBOARD.md` §0.
5. **Thm S26-C8-3C scope.** `primal/cycle8_breakthrough/CYCLE8_PRIMAL_REPORT.md` says C8-3A/B/C "kill ALL linear bridges
   up to s < 0.50d"; `CYCLE8_BLACKBOARD.md` §6 similar. Synth (`CYCLE8_AUDIT_SYNTHESIS.md` §2.1.3) states 3C is an
   ensemble/generic-bridge theorem, deterministic only to s<0.2429d on I_d.
6. **Thm S26-C7-4 "100% unconditionally closes IntermedSparseRat"** with threshold 2.65^w in the dual report vs synth's
   ≈2.1^w worst factor (`CYCLE7_AUDIT_SYNTHESIS.md` §3 catch 4); the cycle-8 blackboard then uses 3.30^w (different ρ).
7. **Stale "wide open" lists.** `CYCLE8_BLACKBOARD.md` §6.3 lists tropical, free-probability, non-PSD Schur–Weyl
   invariants as "100% wide open"; Thm F2-A..D sealed those the same cycle (synth C8). `CYCLE9_BLACKBOARD.md` §7.4 calls
   I-fitting Schatten-p "genuinely unsealed"; Thm F9-Sp sealed it the same cycle (synth C9 §3.3).
8. **Torus-grid constant.** `CYCLE10_BLACKBOARD.md` §6.5: "≤ 0.980801^d (all L→∞)"; `CYCLE10_AUDIT_SYNTHESIS.md`:
   "≤ 0.983747^d at K=200" (=7^{2/200}·0.964789). Different tile sizes presumably; both < 1; not reconciled.
9. **Ward-identity sample counts and sign.** Blackboard C8 §6: "7/7 C7 vs 9/9 C5, strictly negative"; primal C8: "8/8 C7
   vs 7/7 C5, +0.663..+12.393"; synth: 16-code battery. Different batteries and opposite sign conventions
   ((E[L₂³]−E[M₂³]) vs (E[M₂³]−E[Y₂³])); no substantive conflict.
10. **F^{1/r_mono} ceiling.** Primal C7 text: "max F^{1/r_mono} = F(S₂) = 0.891271"; its verifier line: "max = 0.779207
    ≤ 0.891271". The tables list only upper bounds "r_mono ≤", so the quantity is computed with an upper bound on r_mono.
11. **"97.72% of 28/9"** for Lin_C7_916_[7,4]₇ (primal C7, synth C7): the a=9/16 ceiling used everywhere else is
    56/17=3.2941; 28/9=3.111 is B_{C7}(5/8). The reference value is unexplained in the text.
12. **Las₂⁺.** `CYCLE8_BLACKBOARD.md` §1.2 lists "Las₂⁺" among hierarchies "sealed at ≥ ϑ(C7)" (all ⊗-closed conic
    hierarchies), and `CYCLE9_BLACKBOARD.md` §7.4 lists "Las_r" as a ϑ-dominated base giving Φ̂₀(C7) ≥ ϑ. The current
    frontier statement says the Lasserre level-2 limit on C7ⁿ is open in [3.2721, ϑ]. These are different objects
    (a ⊗-closed/regularised functional vs the plain level-2 value on powers), but the blackboard wording reads as if
    Lasserre were closed; no source for the Las₂⁺ seal is given in this slice. Needs checking against the cited stages.
13. **Size of the surviving polytope S₇.** `CYCLE9_BLACKBOARD.md` §7.3: "97.36% of Δ₃ killed";
    `CYCLE9_AUDIT_SYNTHESIS.md`: "exact 1/49 simplex S₇" (which would be 97.96% killed). Not reconciled in the slice.
14. **Unverified-footer risk.** Blackboards repeatedly say "independently verified on CPU" in their footers; the only
    independent verification with a paper trail is the synth lab's. Blackboard-only items (e.g. the N₄ grid reduction
    before #87/#88, the α=A₂ sweet-spot numbers) were later audited; the cycle-6 "3-line PSD theorem" constant was
    superseded (7^{0.199366n} → 7^{0.05359167n}).

## 7. Ideas worth a second look (reader's judgement)

**Flag A — earlier, sharper forms of the Galois-conjugate theme already exist here.**
- The three "Lovász-zeroing" edge kernels are the three Galois conjugates a=1/(2cos(kπ/7)): u₁=0.554958 (k=1),
  A₂=2.246980 (k=3), a₃=−0.801938 (k=2, "Non-Perron 3rd Galois kernel"). Each kills one non-trivial Fourier class
  (±3, ±2, ±1 respectively), and **L_a|_I = 1 exactly on every independent set for all three**. The frontier lab built
  its whole cycle 8–10 programme on mixing them ("Galois–Lovász kernel" w_t, "Galois-rotated field U₂", "Galois
  K₇-PSD"). This is the same object as the current "places of ϑ" identity, in kernel form, with tested code-level
  consequences (R3, R13, R16). `CYCLE8_BLACKBOARD.md` §6.2; `CYCLE9_BLACKBOARD.md` §7.3; `CYCLE10_BLACKBOARD.md` §2.1, §6.4.
- `ShannonC7/NonPerronBarrier.lean` is cited (R1) as a Lean statement of the conjugates [3.317667, 1.274127,
  −11.591794] with the consequence "no finite nonnegative integer transfer matrix attains ϑ". The current frontier's
  "no finite vertex-transitive certificate of Θ=ϑ" should be compared with it: same conjugate 1.2741, possibly an
  already-certified special case.
- **The "structural inversion" (Thm F10-Lin-M2 refuted on EF[5,3]₇) is a concrete instance of a product-rule failure
  under Galois mixing**: the mixture w_t acts by *coordinatewise* choice of conjugate (2 on some coordinates, 1 on
  others), which is a symmetry of the product kernel but not of a linear code (only global v↦2v). EF[5,3]₇ violates
  w_t-quietness by exactly 1.57439525 per block and EF^{⊕m} by 1.5744^m. This looks like the same phenomenon as "J
  fails the product rule on G₉" and bears on hypothesis (H×): it is a clean, small, exactly computed example where
  conjugate-mixing is multiplicative on kernels but not respected by an optimal-looking code. `CYCLE10_BLACKBOARD.md` §1.1.
- Thm S26-C10-2DSeal (R21): within 2-D edge-supported PSD kernels the optimum is uniquely the product (u₁,u₁²), with
  explicit KKT multipliers. That is a proved "dual of the product is the product" statement in a restricted class —
  direct evidence for (H×) at n=2, and its DFT-vanishing pattern (zero iff a coordinate is in {3,4}) is exactly the
  zero-face structure. Worth reading the dual report to see how far the restriction (edge-supported, translation-
  invariant) is from the full optimal face of dimension 7ⁿ−5ⁿ−2n.

**Flag B — asymptotic spectrum.** This slice contains the most complete *negative* map of spectrum-point candidates I
have seen referenced: R18 plus the archive lists in `CYCLE8_BLACKBOARD.md` §1.2 and `CYCLE9_BLACKBOARD.md` §1.2, §6.3
(Stage 14/18/20/22/25, c7_new_math cycles 17/28/29). Before proposing any functional, check those lists. Three items
deserve attention rather than dismissal:
 (i) Thm F9-Env gives a *lower* bound Φ̂₀(G) ≥ |V|/Φ₀(Ḡ) for the Stage-18 semiring envelope — i.e. the envelope of any
     base is at least the "complement-sacrifice" value. For a spectral point below ϑ(C7) one needs a base with
     Φ₀(C̄7)>2.1099; the escape requirement is recorded in `synth/cycle10_endgame/cycle10_preflight_suite_out.json`
     (gate_10b.escape_requirements).
 (ii) I-fitting Schatten-p (Thm F9-Sp) is a sound, ⊠-submultiplicative functional that is *not* ϑ-dominated and
     *not* entanglement-sound (H27: 8.423118 < 9). It was dropped because it gives nothing on cycles. It is the only
     explicit non-Haemers, non-ϑ sound functional below ϑ on some graph produced in this slice.
 (iii) Thm F10-Spec-Unique says singular-value-sum functionals other than rank are out. Together with (ii) this
     fences the "matrix fitting" family completely; anything new must be non-matrix (the sources say "higher-order
     non-rank"), consistent with the brief's "rank-type functionals closed".
 The 8/9-graph W32.3 calibration suite (C5, C6, C7, C̄7, C7⊠C̄7, H27, S27, C5⊠H27 with α=13, ϑ=20.1246, Haemers 17.5)
 is a ready-made test harness: `synth/cycle8_breakthrough/cycle8_preflight_suite.py`, `synth/cycle9_breakthrough/…`,
 `synth/cycle10_endgame/cycle10_preflight_suite.py`.

**Flag C — Fourier-shell inequalities / dilution / ghosts.** The brief says Fourier-shell inequalities on codes were
closed this month by "dilution". This slice already has that result in strong form: Thm F9-WN (R11) — any rate below
Θ can be realised by a code whose Parseval mass is white noise — and its consequence list (R14, R15, methods 7, 15–17).
It also has the specific shell inequality that was lifted from linear to nonlinear codes ("Isomorphism I",
`CYCLE8_BLACKBOARD.md` §4.1). The ghost catalogue here is reusable as a pre-flight battery for any new inequality:
PAIR_LP prefix array (2-point), the 2-atom one-point law (R4), the dispersed white-noise code (R11), C₀(k) and the
linear quiet C5 codes (C5 over-kill control), EF[5,3]₇ and EF^{⊕m} (linear extremal), and the "achievable-rate test"
R15 (does the argument still go through at R=3.2588? then it is wrong). **R15 is the single most reusable soundness
check in the slice**: an upper-bound argument must visibly use D_act(ε)=(ϑ/R)ⁿ−1→0.

**Flag D — what is genuinely left standing for unrestricted codes, per these documents.** After cycles 6–10 the only
un-refuted nonlinear directions are (a) *multi-point* constraints coupling distinct observers, and (b) exact global
{0,1}-idempotence. Neither was executed. Two concrete starting points exist on disk: the integer box-count
formulation N₄(z) ≤ (32/17)ⁿ with the non-adjacent face shift 4≡−3 mod 7 (R10; C5 control has 4≡−1 adjacent), and the
measured strong anticorrelation corr(L_{w_t},Y₂)≈−0.6..−0.9 with the 1 vs ≤0.2919 jump of L_{w_t} on/off code. Both are
two-field, two-observer statements that the one-point ghost (R4) cannot reproduce. My judgement: (a) via N₄ is the
least explored idea with an exact reduction already proved; it was displaced by the Y₂ moment programme, which then
hit walls 1–4.

**Flag E — excess optimal face.** Nothing in this slice computes the optimal face of ϑ(C7ⁿ) directly. Related
fragments: R19 (9-point tensorising support returns exactly ϑ), R21, and the active-cone language (A_n={0,±1,±2}ⁿ,
zero face Z_n, D_act). The "Lovász dual puts 100% of its mass on {0,±3}ⁿ" remark (`CYCLE7_ENDGAME_BLACKBOARD.md` 2-B)
is the product dual; the non-product part of the face is not discussed.

**Flag F — Lasserre.** See §6 item 12: the slice asserts Las₂⁺ / Las_r are sealed at ≥ ϑ in a regularised sense, and
synth C10 §5 lists "Lasserre" among possible "higher-order" functionals for cycle 11. No Lasserre computation on C7ⁿ
appears here. If the level-2 limit is truly open, these blackboard lines should not be cited as closing it.

**Other under-used items.**
- The entropic Darmois–Skitovich identity 2ln(1/F(M)) = ΣKL(P_j‖q₅)+ΣKL(Q_i‖q₅)+I(Z*)+I(MZ*) is exact and general;
  multi-information carries 64–91%. It is a clean variational characterisation of the Bhattacharyya overlap that could
  be re-used for any "two bases cannot both look Lovász-optimal" argument beyond linear maps.
- Bipartite Sanov pinning is a three-line argument that broke a floor seven cycles had accepted; the pattern
  ("use that the object is a graph of a bijection, then Sanov") might transfer to pairs (x,y)∈I×I as the blackboard
  suggested (Isomorphism II) — never tried.
- Kirchhoff–Laplacian Householder involutions mod 7 (τ(G)≢0 mod 7) are a tidy explicit family of dense symmetric
  involutions over F₇ built from graphs; they defeat any bound based on a canonical invariant subspace.
- The optimal-Gram letter-profile ceilings (R22) are a cheap exact tool: for any proposed construction whose
  per-coordinate letter multiplicities are constrained, they give an immediate capacity ceiling.

## 8. Objects and data on disk (reusable)

Codes and witnesses
- `primal/cycle6_fused/q4_916_witness_79.json` — 79-word 9/16-quiet code in C7⁴ (base-7 labels).
- `primal/cycle7_endgame/forge2_c7_quiet_witnesses.json` — quiet C7 codes: ILS d=3..6 (`code_ids`), linear [7,4]₇
  (parity-check H), 8 spectral-adversarial codes d=3,4.
- `primal/cycle7_endgame/forge2_c5_quiet58_witnesses.json` — 5/8-quiet C5 codes: ILS d=4..7 (M=14,29,61,131), linear
  [5,2]₅..[13,6]₅ with H.
- `primal/cycle7_endgame/forge2_spectral_audit.json` — C₀(k) family table (9 dims to d=206) + 24 codes × 29 spectral
  metrics (σ², κ₃, T3 splits, H(X|Y), R₂, E₄).
- `primal/cycle9_breakthrough/forge9b_circ7m_hypercube_discrepancy.json` — 27 codes with N₄ statistics, incl. 6
  N₄-quiet codes (C7 d=5 M=249) and 9 off-half-lattice circ7m/circ5m packings (raw coords per synth).
- `primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json` — 17 codes with Y₂ moments/cumulants and 4-way
  splits; 7 forged nonlinear codes with raw coordinates (AdvY2_QuietNL_d5_M325 etc.).
- `primal/cycle10_endgame/forge10c_…json`, `forge10d_…json` — min-M₃ adversaries; Cov(U₁,Y₂), Cov(U₂,Y₂), sec_root for 17 codes.

Matrix families over F₇ with exact F(M) (for the linear programme)
- `primal/cycle7_endgame/forge1_opt1_adversaries.json` (30, with M), `forge1b_intermed_sparserat.json` (11),
  `forge1_peeling_audit.json` (28).
- `primal/cycle8_breakthrough/forge8a_double_dense_bosses.json` (11, bipartite weight enumerators),
  `forge8e_finalboss_v2_blockfactor.json` (9), `forge8b_barrier_o12_3block.json` (8 three-block codes + 3 Edmonds swaps).
- `primal/cycle9_breakthrough/forge9a_nonblock_and_signed_m6.json` (10 non-block + RG tower + 9 signed-M₆ codes),
  `forge9c_…json` (19 v3 matrices; 2k-moment profiles; N₄ Fourier shares), `forge9d_…json`.
- `primal/cycle10_endgame/forge10b_b2_web_bosses_4pair.json` (14 webs with M, M₃ regression).

Engines
- C++ (sources only; no binaries kept): `primal/cycle6_fused/p2a_quiet_916_probe.cpp` (exact-integer quiet packing
  ILS), `p2b_coupled_binary_encoders.cpp` / `p2b_structured_coupled_encoders.cpp` (SWAR conflict test, 7 coords in a
  uint64), `p1b_7_3_square_search.cpp`; `primal/cycle7_endgame/forge1_opt1_adversaries.cpp`,
  `forge1_intermed_sparserat.cpp` (exact F(M) to 7^10), `forge2_opt2_quiet_witnesses.cpp` (quiet ILS + syndrome-bucket
  linear search); `primal/cycle8_breakthrough/forge8a_double_dense_bosses.cpp`.
- Python: per-cycle `verify_cycle{6..10}_primal.py` (standalone verifiers); `primal/cycle6_fused/p2b_rank_bounds_and_obstructions.py`
  (optimal-Gram log-SDP ceilings); `primal/cycle7_endgame/forge2_spectral_audit.py` (exact spectral/entropy metrics for
  any code); `primal/cycle8_breakthrough/forge8d_spark_f1_f3_testbed.py` (Ward-identity fields M₂, L₂^±, K^{(3)});
  `primal/cycle9_breakthrough/forge9b_…py` (N₄ / S_C); `primal/cycle10_endgame/forge10a_…py` (Y₂ X-ray).
- Synth (independent re-implementations, each with `_out.json`): `synth/cycle{6..10}_*/audit_cycle*_{primal,dual,frontier}.py`
  — include interval-arithmetic 3-simplex branch-and-bound certifiers (cycles 6, 7, 8, 10), a bipartite (L,R)
  MacWilliams LP (cycle 7), Clarabel SDPs for Sym²/PPT and flattened 3-tensors (cycles 8, 9), a from-scratch H27
  construction + MILP α(C5⊠H27)=13 (cycle 9), Sinkhorn dual (cycle 10).
- Pre-flight gate suites: `synth/cycle{6..10}_*/cycle*_preflight_suite.py` — Gate G1 quiet-C5 controls, PAIR_LP
  control, break-gate table, W32.3 8/9-graph calibration suite, hypercontractivity and white-noise traps, M₃
  star-shear 4-pair regression.


---

<!-- ===== BEGIN D_cycles11-16 ===== -->

# Part D — Stage 26, Cycles 11–16 (integration / primal / synth)

Root: `research/05_exact_theta_stages/stage26_theta_c7/`. Written incrementally; cycle notes first (raw §2), consolidated §1,§3–§8 at the end.

Glossary used by these cycles (as the sources use the terms):
- `a_* = 0.554958`, `A_2 = 2.246980`, `sigma_3 = -0.801938`: the three Galois conjugates from `NonPerronBarrier.lean` (cubic field Q(cos 2pi/7)).
- For a code C in Z_7^n and y in Z_7^n, `Q_y(t) = sum_k b_k(y) t^k` = distance enumerator of C ∩ (y+{0,±1}^n). `U_1 = L_{w^(1)} = Q_y(a_*)` (Lovász field, ≡1 on C); `Y_2 = Q_y(A_2)/2.603875^n` ("mix1" field, ≡1 on C); `Y_3 = Q_y(sigma_3)` (third conjugate field, Fourier support on mix3={0,±2,±3}^n, ≡1 on C).
- `D_act`: "active-cone deficit" (how far a code is from saturating the Lovász bound); `gamma_n` similar slack.
- "Conj C6-A2": linear-code conjecture that a fidelity `F(M) = sum_x sqrt(q5^{⊗d}(x) q5^{⊗d}(Mx))` decays exponentially for M in GL_d(F_7) away from monomial matrices; would give `Theta_lin(C_7) < vartheta` (claimed "88.24% of Delta_2").
- "4-pair law": the bound may only be applied to pairs (M,q_dual),(M^-1,q_dual),(M^T,q5),(M^-T,q5); `M_3` star-shear regression 0.826226 vs 0.814705.
- `Thm F1-B(b)++`: 4-atom "Mirror-Crater" model showing every 1-point (single-observer marginal) law of Y_2 is consistent with a ghost distribution.
- `Trap R325-G10`, Gate `G1` (must not kill C_5^{2m}), `W32.3` window: standing calibration gates.

## 2. Chronological account (raw, per cycle)

### Cycle 11 (Dec 10 2026) — "Option 11-C": Galois-triad fields, mirror atom, Conj C6-A2 rank-expanders
Sources: `integration/CYCLE11_QUORUM_BLACKBOARD.md`, `primal/cycle11_quorum/CYCLE11_PRIMAL_REPORT.md`, `synth/cycle11_quorum/CYCLE11_AUDIT_SYNTHESIS.md`.

Question: after Cycle 10 sealed all 1-point laws, can degree-3 / multi-kernel / multi-observer functionals of 1_C, built from all three Galois conjugates, give Theta(C_7) < vartheta? And can the linear conjecture C6-A2 be closed?

Phase-1 quorum kills before compute (K1–K7), with reason each:
- K1 all 1-point off-codeword Y_2 moments/tilts/KL: killed by the 4-atom Mirror-Crater model (F1-B(b)++, "50-digit certified"): a ghost with on-C crater + off-C mirror atom B_+ (Y_2 = 2-gamma, prob rho) + bulk obeys every 1-point law through Cycle 10 while KL(P_bulk||Unif) = 7^{-0.1305 n} -> 0.
- K2 quadratic 2-point E[Y_2(y)Y_2(y+h)]: collapses by Plancherel to the power spectrum (sealed by W21.3, F9-WN); E_{y in C,h}[Y_2(y+h)^2] ≡ E[Y_2^3] is a 1-point moment.
- K3 linear Galois–Delsarte LP perturbing Lovász dual h=(1,a_*+0.6920 eps, eps, 0): requires M(eps)=1+3.0489 eps > 1+1.6039 eps, always loses.
- K4 naive 3-Galois-dilate cubic: the g=3 dilate Z_3 has Fourier support entirely on mix2 (the Lovász active cone), so Z_3 ≡ 1 at D_act=0; collapses to 2-point.
- K5 CVZ quantum functional F_theta on 3-tensors: already sealed (track1_ub report §3 + F9-TensorS): GIT semistability wall F_theta = n; minrank ceilings C_5>=3, C_7^c>=3>sqrt5 (fails W32.3), C_7>=4>vartheta.
- K6 strict vector-colouring dimension d_svc+1: (3 on C_7^c; 11<11.0069 on C_7^2 complement) fails ⊠-submultiplicativity (3×3=9<11).
- K7 block idempotent fitting, F_p((t)) rank, and "all Stage 1–26 sealed cones/ranks/quantum bounds" listed as permanently sealed (copositive/SDP/Las_2^+/N_+^{o(n)}/NPA_k/1-marginal/EA/Sym^2+PPT/Haemers/…). NOTE: this is an assertion in a kill table, listing `Las_2^+` as "permanently sealed" with no argument in this file.

Mechanisms run:
- Q-1 Galois-triad (U_1,Y_2,Y_3). New field Y_3(y)=Q_y(sigma_3); Y_3 ≡ 1 exactly on C (checked on 20 codes, err ≤ 2e-15); mean (-0.286208)^n; Hölder |Y_3| ≤ Q_y(a_*)^{0.73675} Q_y(A_2)^{0.26325} ≤ 1.28650^n off C. Cubics E[U_2 Y_2^2], E[Y_2 Y_3^2]/E[Y_3^2], E[Y_2 Y_2^(2) Y_3] measured. Empirical: ratio E[Y_2Y_3^2]/E[Y_3^2] < 1 on quiet high-rate codes (EF53 0.9475; adversarial max 0.9813), E[U_2Y_2^2] = 1.107..1.179.
  Single-observer Z_3 on (K_1 ⊔ K_2)^{⊠n} sealed: binomial-knapsack LP max 3.123759^n (slack 1.199658^n), and (K_1⊔K_2)^{⊠n} contains a 2^n independent set attaining c_k = C(n,k); so any Z_3 contradiction must couple two observers z_1≠z_2.
- Q-2 Mirror-atom localisation. Empirical: the mirror atom sits on C ± 3e_j not C ± e_j (r_1 ≈ 0.63 <1 "crater shadow"; r_3 ≈ 1.478; max Y_2 attained on C±3e_j in 100% of high-rate quiet codes); W_3^{(3)} := E[Y_2(x+3e_j)Y_2(x-3e_j)] could not be pushed below 2.2964 by 700 SA steps. P_5^{⊠d} ball Hamming fraction 0.795..0.804 (= white noise 4/5).
- Dual guard `Thm S26-C11-4` (blackboard numbering; called `C11-5` in primal/synth reports): product-factor trap {0,3}^{o(n)} × C preserves L_{w_t} ≡ 1 and max Y_2 = e^{o(n)} at rate Theta - o(1) yet drives r_3, W_3^{(3)} -> 0 and E[Y_2Y_3^2]/E[Y_3^2] -> +inf, E[U_2Y_2^2] -> 0 sub-exponentially. Verified exactly at d=6 on {0,3}×EF[5,3]_7 (ratio flips 0.947536 -> 1.027121; E[U_2Y_2^2] 1.107435 -> 0.809885; multiplicativity < 1e-11). CONSEQUENCE: all the Q-1/Q-2 empirical inequalities above are not laws; any contradiction must be exponential in n. Also seals single-ball P_5^{⊠n} + all-t L_{w_t} packing at 2.673012^n > 2.369762^n.
- Frontier theorems reported on blackboard (primary files are in frontier/, other reader): `Thm F11-Helmholtz` — the three fields obey exact pointwise 7-point axis wave equations (res ~1e-15), with law Delta_3 - t_* Delta_1 - (cos(pi/7)/cos(2pi/7)) Delta_2 = |sigma_3|(1-gamma_n), and Tr(Q_y), Norm(Q_y) ∈ Z with |Norm(Q_y)| ≥ 1 on every covered point y ∈ C+{0,±1}^n. `Thm F11-Krawtchouk-Halo` (zero rate loss): using shell multiplicity d_r(y) ≤ e^{o(n)} t_*^{-r}, t_* = a_*/3 = 0.18498604: Var_off(Y_2) ≥ 7^{-0.347016 n}; ≥ 7^{+0.690206 n} off-C points (synth says 0.690183) with |Y_2-1| ≥ 7^{-0.051432 n} > sigma_wn = 7^{-0.065239 n}. Self-stated ceiling: all S_n-symmetric mix1 annihilators on Hamming balls cap at 7^{-0.210750 n} (synth: -0.210789) < white-noise variance 7^{-0.130479 n}. So this "refutes the 4-atom ghost exponentially" for L_p, p ≥ 6, but does not reach white-noise level and gives no capacity bound.
  Dissection: k_{Y_2} * k_{Y_3}^2 puts 46.02% mass on forbidden edges ±1 (explains ratio<1). `Probe 1C` 3-wave alignment is tautological (W_3wave ≡ 0 when f_B ≡ 0).
- Q-3 Conj C6-A2: `Thm S26-C11-1` nullity identity rk((M^-1)_{S^c,T}) = rk(M_{T^c,S}) + zero-penalty hub-dropping; `C11-2` exact MacWilliams duality for Thm C9-6 (err 2.07e-48 in iv(50)), Stirling constants gamma/alpha ≤ 2.480313, K_0 ≤ 4.3874, Scale-(ii) fibre 2.254693; `C11-3` deterministic small-p kill of M = I+UV^T up to rho < 0.395463 delta_U. Primal forged 10 sublinear-degree rank-expander "bosses" (d=8..64) + 2 dense linear-rank; all 12 killed ("71/71 cumulative").
  Primal NECESSITY result (`forge11d`): exact formula F(I_d+UV^T) = 7^{-r} Σ_{y,η∈F_7^r} ω^{-η^T y} Π_i Σ_x ω^{(Vη)_i x} sqrt(q5(x) q5(x+(Uy)_i)) = 7^{-r} + O(7^r γ^d); verified vs 7^8 brute force to 2.63e-15; DenseLowRank r=1 d=128 has F = 1/7, F^{1/128} = 0.984913 -> 1. Hence Hamming/sparsity-only forms of Conj C6-A2 are FALSE; linear rank distance min_{P,D} rk(M-PD) ≥ εd is necessary.
- Q-4 (≤20% budget): `F11-Q4a` seals SEP/LOCC/EB/DPS_k Lovász-cone variants by complement-duality sandwich; exact rational certificate theta=theta'=theta^+=9 on H_27 (vs rank_Q(A-I)=7). `F11-Q4b` Stanley–Reisner invariants floored by |V|-omega+1 (C_7 ≥ 6, C_7^c ≥ 5, H_27 ≥ 25). Both sealed.

Outcome: corridor unchanged. Synth audit 15/15. Stated remaining gap: (a) couple wave-halos across distinct codewords / use Y_2≥0 + Trace/Norm integrality inside halo / multi-observer Z_3; (b) C6-A2 only open for two-sided phi-rank-expanders with linear rank distance, diverging sublinear degree in all 4 views, and an e^{-4.39 αd}-dense ball-compressing family. Options 12-A/B/C proposed.

Code (primal/cycle11_quorum): forge11a (X-ray of 17 library + 3 SA-forged codes: Y_3, cubics, W_3, B_5 balls; JSON includes raw coords), forge11b (10 boss matrices + bounds), forge11c (product trap, 7^8 MacWilliams check, I+UV^T bosses), forge11d (rank-r Fourier fidelity formula vs brute force), verify_cycle11_primal.py (5/5). Synth: minute1_kill_check.py (4-atom model), cycle11_preflight_suite.py, audit_cycle11_{dual,frontier,primal}.py (5/5 each).

### Cycle 12 (Dec 11 2026) — "Option 12-C": posterior/sign-cube geometry; Doeblin–Edmonds attack on C6-A2
Sources: `integration/CYCLE12_QUORUM_BLACKBOARD.md`, `primal/cycle12_quorum/CYCLE12_PRIMAL_REPORT.md`, `synth/cycle12_quorum/CYCLE12_AUDIT_SYNTHESIS.md`.

Pre-compute kills K1–K6 (exact reasons):
- K1 Galois magnitude integrality (|Norm(Q_y)| ≥ 1, Tr ∈ Z): useless slack — typical |Norm(Q_y)| ~ 2.710476^n >> 1; Tr integrality ripples Y_2 by 0.384043^n << sigma_wn; on EF[5,3]_7 off-C |Norm| ∈ [27,232]. Stated as "already killed twice historically" (c7_frontier_v2/seminar3 Prune S3-UB-P1; Stage 26 Cycle 1 U-B2b; Stage 25 Thm S42). **This retracts the "Galois Trace/Norm integrality" direction that Cycle 11 synthesis §5 Option 12-A had recommended.**
- K2 quadratic / fixed-k moments of multi-observer Z_3: E[Z_3(z)Z_3(z+h)] ≡ 1 at D_act = 0 (100% mix2 Parseval).
- K3 scalar POSTERIOR curve I(Y_2;Z_delta)/n at A_2: prefix-tree codes already attain it at every achievable R (POSTERIOR.md's proof never uses a<1).
- K4 pure mix1 linear RKHS + Y_2 ≥ 0: Krawtchouk-Halo ceiling = single-word RKHS = F10-Block-Duality(p=0) = (vartheta/5)^n = 7^{-0.210789 n} << 7^{-0.130479 n}; single-word optimal wave already ≥ 0; on real codes 0 violations.
- K5 S26-B1 L_inf isoperimetry on Hamming-1 halos: metric mismatch.
- K6 uncoupled Q3 without phi-rank-expansion: counterexamples `BlockSplit_LowRank` (alpha < 0.436610 q5 / 0.482825 q_dual; linear rank distance yet MacWilliams bound > 1), `ZeroQuad_Block` (two-sided expander with rk(M_{J,U}) = 0 — balanced-cut theorem C10-5 needs |R|+|U| = d), `Sparse3Reg_Expander` (b=3 loses 0.5567^3 = 17.25% > 14.83% columns on random J_7).

"Mined gems" from earlier (Astra6.2) treatises in dual/cycle5_*: VISIBLE_PARTNERS (Caro–Wei projected partner law: E[(1+d_S(X))^{-1}] ≤ 0.635966^b (vartheta^n/|C|), ≥ 1.572417^b partners on every b-set), DIRECTIONAL (chiral menu quietness for all 2^n orientations chosen after y), POSTERIOR + FACES (disjoint sign-cube faces; separator corridor s(X,X') ∈ [0.01735 n, 0.0434 n]).

Option 12-A outcomes (frontier theorems as reported on blackboard/synth; primary in frontier/):
- `Thm F12-RKHS-Wall`: any linear weight on mix1 has universal RKHS floor 1/Σ_{mix1} P_C = (vartheta/5)^n = 7^{-0.210789 n}; unifies Krawtchouk-Halo, single-word RKHS, F10-Block-Duality(p=0), F9-PSD-Exact. Permanently closes all linear/RKHS single-field mix1 annihilators.
- `Thm F12-Z3-MultiBall-Seal` / `Thm S26-C12-5`: constructive witnesses: for every nonzero shift h, 2 balls (and 3 consecutive balls {0,1,2} via {0,3}^n ⊔ {1,4,5}^n ⊔ {2,6}^n) attain P_{z_i}(a_*) ≤ 1 and P_{z_i}(A_2) = 3.123759^n (3.123766 in later text) = 1.199660^n mu_2^n simultaneously. Raw-coordinate witnesses at d=7 (M=30, ratio 1.0586x), d=12 (M=219, 1.0972x), plus synth's own C_7^8 witness (M=84, 3603.73 > 2113.30). So local 2-/3-ball Z_3 overlap packing gives nothing. PROVED by construction.
- `Thm F12-Coupled-Halo-Barrier`: multi-conjugate linear/Hölder boosts sealed; Y_2 is the unique conjugate with macroscopic on-C crater (statement only; details in frontier/).
- `Thm F12-Posterior-Sharp`: 2-atom convex envelope raises POSTERIOR separator floor 0.01735448 -> 0.03653172 n at a_* (0.01502463 -> 0.08373734 n at A_2), above FACES typical-codimension cap d_max(p_* n) = 0.02274794 n.
- `Thm F12-Posterior-Product-Rigidity`: along the existential DIRECTIONAL.md quiet sequence **assuming Theta = vartheta**, (1/(n/k)) Σ_ℓ (1-P_{0,ℓ}) KL(π̃_{y;ℓ} || q̃_{a_*}^{(k)}) ≤ -log L_{a_*}(y) / ((n/k) τ_k(η)) -> 0, τ_1(0) = |sigma_3| = 0.801938. I.e. every fixed-k posterior marginal converges to i.i.d. q_{a_*}^{⊗k}; mean pair-separation -> p_*^2/2 = 0.13836301; exactly ln(7/vartheta) = 0.74664827 nats/coord (70.677% of H(q_{a_*})) of structure must live in Ω(n)-order multi-information. C_5 analogue 75.1564%. Tier: certified in iv(50)/iv(55) and re-derived by synth; proof on paper ("3-line concavity").
  Meaning: no local / fixed-k / prefix-tree-fakeable test can separate a rate-vartheta code from product noise.
- `Thm F12-Phase-Map`: diagnostic — invariants attainable by randomly shifted prefix-tree codes (log log N_n = o(n) tests) are useless; only global Ω(n)-order multi-observer invariants can change at R -> vartheta.
- Single-observer chiral corridor calibration: M_obs = 1.363111^n; chiral clusters ≥ 1.238979^n < cap; so single-observer FACES×DIRECTIONAL has no teeth.
- Primal forge12a: 12 codes; E[s|Y]/d ≥ 0.15069 > 0.138363 on all; max Q_y(1/2) = 1.00000; odd sine wave residual < 1e-12; chi95_max = 1.31066 > 1 at finite d (chiral ≤ 1 is asymptotic only); non-5D d=6 quadratic-phase radar M=711 rate 2.98753.

Option 12-B outcomes:
- Exact decompositions of q_dual*q_dual: 0.443292 Unif + rest (Doeblin); 0.311916 Unif(F_7) + 0.688084 Binary (100% active); 0.530893 U{0,±1} + 0.189982 U{0,±2} + 0.196223 U{0,±3} + 0.082902 δ_0 (91.710% ternary). q5: Doeblin 0.135457.
- Spectral-Doeblin: Σ_y p^{|y|} Π_i q̂((Ay)_i)^2 ≤ Σ_y p^{|y|}(1-θ_spec)^{|Ay|} = E_{J~Bern(θ_spec)^d}[W_{ker(A_J)}(p)], θ_spec(q_dual) = 1 - 0.680609^2 = 0.536771 > 1/2, θ_spec(q5) = 0.36.
- `Thm S26-C12-1`: closure for all matrices with t = 4 disjoint row bases (t_crit = 3.678310 < 4), no degree assumptions. `C12-2`: decompositions + exact F_7 Littlewood–Offord table (ternary m=1..3: 2/3, 6/9, 20/27 > τ_MW(q_dual) = 0.730050; binary crosses at m=9); counter-pattern B = 1(e_1^T+e_2^T)+I_6 has 279/729. `C12-3`: BlockSplit necessity thresholds. `C12-4`: 17/17 primal bosses killed ("88/88 cumulative").
- Primal forge12b: BlockSplit_LowRank_a20_d30 gives MacWilliams MC^{1/d} = 1.00055 > 1 on all 4 valid pairs (the bound genuinely fails there → phi-rank-expansion is necessary); but local 7^{s'} Parseval (C9-3+) still kills it.
- NOT closed: Conj C6-A2. Stated remaining step: a ternary F_7 Littlewood–Offord concentration theorem for matrices at linear rank distance from weight ≤ 2, or a dichotomy "t=4 disjoint row bases OR explicit low-weight submatrix".

Outcome: corridor unchanged; synth 15/15. Options 13-A (global Ω(n)-order multi-observer coupling) / 13-B (finish C6-A2).
Code: primal forge12a/b/c + verify (4/4); synth minute1_cycle12_kill_check.py, cycle12_preflight_suite.py, audit_cycle12_{primal,frontier,dual}.py.

### Cycle 13 (Dec 11 2026) — "Option 13-C": Conj C6-A2 closed; Helly-2 triple obstruction; Level-2 lift
Sources: `integration/CYCLE13_QUORUM_BLACKBOARD.md`, `primal/cycle13_quorum/CYCLE13_PRIMAL_REPORT.md`, `synth/cycle13_quorum/CYCLE13_AUDIT_SYNTHESIS.md`.

New permanent guards:
- `G1-PT` (C_5 prefix-tree trap): C_5 with I_5^{⊠m} prefix trees satisfies F12-Posterior-Product-Rigidity verbatim (a_5 = 0.618034, p_5 = 0.552786, 75.1564% global MI > C_7's 70.6774%). So Cycle 12's headline theorem cannot separate C_7 from C_5. Single-distance co-visibility counting 3^{d0}2^{d1}: 2.10557^n (C_7) vs 2.07579^n (C_5) — also no separation.
- `TOLERANCE.md` filter: relaxing L_C(y) ≤ 1 by (99/100)^n admits random non-independent sets of rate 10/3 > vartheta; a sound bound must detect exact independence at precision ≤ a_*^{n-o(n)} (e.g. via Y_2|_C = 1; random non-independent sets have max Y_2|_C = 120..397).
Kills: K13-1 (the above); K13-2 (unmined seals: LOCAL_LIFTS rate-56/17 pair kernel satisfies all 2-word linear/Helmholtz identities, all sub-exponential Sherali–Adams lifts and Level-1 PSD; ROBUST_CODES ⌊δn⌋-wise independent codes seal all o(n)-nat observations; SLACK_HOLONOMY slices bipartite; STABILITY single-letter penalty Φ_stab(p) < KL(p||U_7) always, needs Σ_j I(X_j;Z) >> I(X;Z)); K13-3 (naive route "t=4 disjoint row bases OR local Parseval" killed in all 4 views by symmetric involution `SymInvZeroQuad_a42`, M = M^T = M^-1, zero block ⌊0.42d⌋: 0.58d < 4·0.1483d).

**`Thm S26-C13-1` — unconditional closure of Conj C6-A2 over all GL_d(F_7)** (dual-theorist #188, tightened 11r→8r by primal #189; "20-line, Lean-4-ready", iv(50)/iv(55) certified constants, line-by-line checked by 5 agents; NOT Lean-formalised):
  F_{q5}(M) ≤ exp(-c_univ · min_{P∈S_d, Σ∈{±1}^d} rk_{F_7}(M - PΣ)), c_univ ≥ 1.774507e-5 (≥ 8.4839e-4 vs Mon_d).
  Lemma 1 (two disjoint bases Cauchy–Schwarz): ρ_2(M) := max r with S,R_1,R_2 of size r, R_1∩R_2=∅, M_{R_1,S}, M_{R_2,S} invertible. Then H_2(ν_W) ≥ r ln(7/K_4(q_dual)) = 1.46871640 r > 1.30951856 r = H_1(q_dual) r, where K_4(q) = Σ_c |q̂(c)|^4 = 1.61154565 < C_0(q_dual) = 1.88964993; gives F ≤ 0.99323586^{ρ_2(M)}. (q5: K_4 = 2.3376 < 2.53242.)
  Lemma 2 (inclusion-maximal Schur-complement monomial lemma): rk(M - PD) ≤ 8 ρ_2(M) for some monomial PD.
  Lemma 3 (signed-permutation scale dichotomy): γ_scale = max_{c∈{2..5},b} Σ_x s_5(x)s_5(cx+b) = 0.9202214555 < 1, η = 0.02136299.
  With forge11d's lower bound F(I+U_rV_r^T) = 7^{-r}+…, gives iff: F decays exponentially ⇔ min rank distance to signed permutations = Ω(d).
  Scope claimed: "88.24% of Δ_2 for Theta_lin(C_7) < vartheta" and branch NL-1 (`Thm S26-C13-4`, "lifts verbatim to NL-1 via BSG + F_7-PFR" — synth statement). `Thm S26-C13-3`: lifts to 867/867 strictly positive 3-face tilted kernels (grid sweep, numerical + iv at worst points).
  REMAINING linear gap (synth §4): the "signed 3-block sum on the 11.76% Δ_2 interior island" ((0.29,0.32,0.39), gap +0.026565), where unsigned |ψ_w| loses by ||g_5||_1 = 1.71256 > 1 and ρ_2 alone cannot force |Z(M)|/7^d < 0.217463^d. So Theta_lin(C_7) < vartheta is NOT proved.
  Primal forge13b: 16 bosses (d=8..48) + 120-matrix sweep: max rk(M-PD)/r = 5.0 ≤ 8; "104/104 cumulative".

Option 13-A results (frontier theorems, as reported/audited by synth):
- `Thm F13-TwoTemp-Gibbs` (exact identity, verified to 2.78e-16 on codes): for every a_*-quiet code under P_2(x,y) ∝ A_2^{h(y,x)}: KL(Y_2/E[Y_2] || Unif) + E_{P_2}[log 1/L_{a_*}(Y)] + E_{P_2}[KL(π_Y^{(A_2)}||π_Y^{(a_*)})] = n(KL(p_2||p_*) + log(vartheta/R)) = 0.18690550 n + n log(vartheta/R). Y_2-support floor 7^{0.903950 n} = 5.806655^n. On real codes 71.8–76.4% of budget is in the third term T_3.
- `Thm F13-Stability-Exact-Hessian`: exact algebraic Hessians of the Lovász entropy penalty in Q(c): h_1 = 0.8901, h_2 = 0.7928, h_3 = 1/(2A_2 - 1) = 0.2862 (445x/396x/143x over STABILITY.md's 1/500); converse threshold Σ_j I(X_j;Z) > 1.044612 I(X;Z) (3.493959 on mode 3). Verified to 1.09e-55 by independent Schur perturbation.
- **`Thm F13-Level2-Lift`**: an explicit 423-orbit B_3×S_3-symmetric witness with M = 35.00 on C_7^{⊠3} satisfying unconstrained 3-word Level-2 Terwilliger PSD (raw 343×343 min eig -1.03e-9; lifted t=2 blocks 685/684 min eig -3.67e-9 / -2.36e-13) plus a 5-term algebraic lifting theorem ⇒ **Θ_{Terw,L2}(C_7) ≥ 35^{1/3} = 3.27106631 > 3.25884075**. I.e. the level-2 (Schrijver/Terwilliger-type 3-word) bound cannot go below 3.27107 asymptotically. Tier: numerical witness independently re-verified with no CVXPY + paper lifting theorem.
  Finite SDP values on C_7^{⊠3} (independently re-solved by synth): full 423 orbits 35.127507 (frontier 35.127572); pair-quiet 391 orbits 34.370731; **forbidding only the single Helly-2 triple orbit oid=196 ({0,(1,0,2),(2,1,0)}, orbit size 288): 29.132994** (-15.24%).
- **`Thm F13-Helly2-Collapse` + primal Helly theorem**: radius-1 balls in C_7 have Helly number 2 (0/133 failing triples in 1D; 0/341,693 co-visible triangles with empty triple intersection across 11 codes), whereas on C_5 {0,2,4} gives Helly number 3 (30/125). Every pairwise co-visible triple of codewords shares an observer u with a_*^{h_x}+a_*^{h_y}+a_*^{h_z} ≤ 1. Orbit 196: all pairs quiet (≤ a_*+a_*^2 = 0.862937) but unique Helly observer (1,0,1) has load 1.03385185 > 1 — a triple invisible to all pair constraints but forbidden by the 3-point Lovász-observer constraint.
- `Thm F13-Hall-Private2`: Hall matching floor ≥ 3 - 7A_n/|C| (85.20%–89.01%); empirical 86.7–100%.
- `Thm F13-Pointed-Heat-Seal`: pointed heat-variance loss (zero on C_5 I_5^m; positive on all finite C_7 codes: 0.00565..0.05014) is asymptotically ≤ log(vartheta/R) + log L_max/n → 0. SEALED (cannot separate asymptotically).
- Box-gluing constants: D_n = 49 - 4A_{n+2}/A_n ≥ 4.972337 vs Lovász 4.745321 vs C_5 exact 5.
- Primal non-5D radar (forge13c): d=4 euler_108 box-gluing fibre promotion: exact 1,372-network min-cut gain 0.0000 (108 < 112.7854); joint (M_0,T) best 92.518. d=7 non-Cartesian C++ search (4 families: quadratic/cubic phase, coupled coset, two-constraint): best M = 2045..2050 (rate ~2.972) vs target > 3904 — "amorphous jamming plateau". Negative.

Outcome: corridor unchanged; synth 15/15; options 14-A (does the Helly-2 collapse lift to n→∞?) / 14-B (signed 3-block island; optional Lean formalisation of C13-1).
Code: primal forge13a (Gibbs split, ±3 pairs, Helly triangles, Hall matching, heat loss on 11 codes), forge13b (16 bosses with explicit (S,R_1,R_2,PD) triples + 120 sweep; JSON has raw matrices), forge13c (min-cut + embedded C++ d=7 search), verify (4/4). Synth: minute1_cycle13_reality_check.py, preflight, three audits — audit_cycle13_frontier.py (56 KB) contains an independent B_3 ≅ S_4×Z_2 Peter–Weyl block-diagonalisation and SDP re-solve of the C_7^{⊠3} 3-word programme: reusable.

### Cycle 14 (Dec 11 2026) — "Option 14-C": Helly-2 SDP killed asymptotically; linear endgame recast as Z(M)/Cayley graph G_M; continuous-torus seals
Sources: `integration/CYCLE14_QUORUM_BLACKBOARD.md` (Rev 1, no live addendum), `primal/cycle14_quorum/CYCLE14_PRIMAL_REPORT.md`, `synth/cycle14_quorum/CYCLE14_AUDIT_SYNTHESIS.md`.

Kills:
- **K14-1 (kills Cycle 13's Helly-2 lever)**: since 3a_*^2 = 0.923936 < 1, the only pairwise-quiet 3-word overloads in any dimension are types (1,2,2) and (1,2,3) (oid=196), both needing d_H ≤ 4. Expurgating to d_H ≥ 4 removes 100% of them (d_H ≥ 5 kills 4-/5-word, d_H ≥ 8 kills 10-word), and the exact B_8-orbit LP gives **theta'(C_7^8, d_H ≥ 4)^{1/8} = 3.31766721 = vartheta(C_7) exactly** (M = 14,677.8539, 165 shapes). So all fixed-k quiet-tuple cuts are vacuous at rate vartheta: minimum-distance expurgation costs no rate at the SDP level. Tier: exact LP (synth minute-1 script reproduces), asymptotic claim by argument "via LOCAL_LIFTS".
- K14-2 naive (α,ω)/perfection bounds on co-visibility graph G_cov(C): TOLERANCE random non-independent set already obeys Helly-2; EF[5,3]_7 has max_u|C_u| = 8 giving 3.19803 < its own rate 3.21410 (so bound false as stated); E_u|C_u|·vartheta(C_7^c) = 3.000^n.
- K14-3: P_I(t) ≡ 7^n|I| is 2-word only; 1D continuous Cohn–Elkies on R/3.5Z restricts to discrete Lovász dual ≥ vartheta; all 1-letter memoryless STABILITY channels obey log7 - H(q) + Φ_Lov(q) ≥ log vartheta; and RESEARCH_CHRONICLE L29/L35/L47 already closed Cl(0,6), quaternionic theta (ϑ_H ≡ ϑ since H⊗H ≅ M_4(R)), octonions, Grassmann (3.5; Cauchy–Binet breaks ⊠), standard containers (3.5).
- K14-4: unsigned 867/867 tilted kernels / C10-1 leave all 606/606 island points untouched (V_rand attains 7^{+0.026565 n}); pure cardinality bounds on |Z(M)| fail (B_2^{⊕k}: |Z|/7^d = 1-(41/49)^k → 1); a typo |Z(M)|/7^d = (3/7)^d F_{q3}(M) refuted at M = 2I_1.

Option 14-B (linear endgame; structure of rate-maximal edge-free linear codes U = ker[I_d | M^T | N^T] ⊂ F_7^n, d=(1-R)n, m_3 = n-2d; at R_vartheta = log_7 vartheta = 0.61629870, m_3/d = 0.60619391):
- `Thm S26-C14-1` (Edmonds matroid union; "4-line/6-line", unconditional, paper proof + iv(55) constants): every rate-maximal edge-free linear code has parity check partitioning as [I_d | M^T | N^T] with M ∈ GL_d(F_7), L_0(M) = 1, rk(N^T) = m_3. Hence N^T is injective on {-1,0,1}^{m_3}: |Z(M)| ≥ 3^{m_3} - 1 = 1.94638163^d - 1, and B = N^T({0,1}^{m_3}) is an independent set of size 2^{m_3} = 1.52223796^d in Cay(F_7^d, S_M) =: G_M.
- Exact identity ("Cay 1.032964^d"): 1 + Σ_{ξ≠0} μ̂_{a_*}^{⊗d}(ξ) μ̂_{a_*}^{⊗d}(Mξ) Π_k cos^2(π(Nξ)_k/7) = vartheta^{2d}/(7^d 2^{m_3}) = (1.57241653/1.52223796)^d = 1.03296368^d. Primal catch: the ξ≠0 part is 100% code-independent (depends only on (d,m_3)), so the identity by itself carries no information about M.
- **Zero-slack Schrijver pushforward** (C14-1, "5-line"): vartheta(C_7^c)^{m_3} ≤ vartheta'(G_M) ≤ vartheta(G_M) ≤ (vartheta(C_7)^2/7)^d = 1.57241653^d, with equality of the two ends exactly at R = R_vartheta (to 1e-48). I.e. a linear code of rate R_vartheta exists iff some M has a Cayley graph G_M whose Schrijver number is extremal; proving vartheta'(G_M) ≤ (1.5724 - δ)^d uniformly over L_0(M) = 1 would give Theta_lin(C_7) < vartheta.
- `Thm S26-C14-2`: exhaustive GL_2(F_7): 2,016 matrices, 904 with L_0=1, |Z| histogram {0:456, 2:192, 4:96, 6:64, 8:96}; all 448 non-empty admit an explicit 1-mode C_7 homomorphism ξ_M·Z(M) ⊆ {±r_M} ⇒ every 2×2-block-diagonal M (with arbitrary N) has m_3 ≤ d/2, R ≤ 3/5 < R_vartheta. SA extremisers of vartheta'(G_M)^{1/d}, d=1..5: 1.000, 1.453, 1.499, 1.521, 1.5233 (d=5 value 8.202911) < 1.5724 — numerical, increasing with d.
- `Thm S26-C14-3` + forge14b: 14 coupled 3-block bosses ([5,3]..[25,15]); crown boss `CyclicIrredZeroEF53_d4_n10` (irreducible cyclic [10,6]_7, rate 3.214096, zero shortened EF[5,3] subcodes): vartheta'(G_M) = 4.45174664 = vartheta(C_7^c)^2 exactly (Lovász 4.63801552 has slack) ⇒ m_3 ≤ 2. IrredShear_d5_n12: 5.278317 ⇒ m_3 ≤ 2.2281 < 3.0310. Empirical "Z(M) additive anti-closure": in 82 coupled L_0=1 matrices (d=3,4,5) + 16 shear deformations, none exceeds m_3/d = 0.5 (< 0.606194); d4 example with |Z|=244 has zero pairs u±v ∈ Z. Empirical only.
- NOT proved: Theta_lin(C_7) < vartheta.

Option 14-A (frontier theorems as audited):
- `Thm F14-ContCE-Seal`: CE_cont((R/3.5Z)^n) = vartheta(C_7)^n exactly for all n (Poisson restriction + closed-form Fejér spline; verified 4.53e-72). The continuous Cohn–Elkies LP on the torus equals Lovász — SEALED, proved.
- `Thm F14-ThreeTemp-Uncond`, `F14-Keller-Slice`: pointwise-nonnegative conservation T_1+T_2+T_3 = d(KL(p_2||1/2) + ln(7/(2M^{1/d}))) with KL(p_2||1/2) = 0.21870731, Keller deficit ln(7/(2ϑ)) = 0.05350108; unconditional Y_2-support ≥ 5.331869^n = 7^{0.860113 n}; half-cube disjointness P_u(1/2) ≤ 1, fibre cap ≤ 3; these annihilate TOLERANCE controls (max P_u(1/2) = 2.9375, crater dev 364, corr sign flips) but G1-PT void clustering is the same on C_5^4 (1.3889) and EF53 (1.3903) — no C_7/C_5 separation.
- `Thm F14-Stability-Channel-Seal`: every memoryless channel satisfies log 7 - H(q) + Φ_Lov(q) ≥ log vartheta; ℓ_β dual equivalence 7 ϑ^{-β} = 2 at β = 1.04461167. `F14-Stability-Correlated-Barrier`: kissing-balance falsifiers on both real d=5 codes (min 3.35638, 3.33004) falsify all λ>0; Product-Edge Impossibility Lemma. Primal: 0/24 non-degenerate correlated channels beat log ϑ on C_7 codes; C_5^4 trees hit η = 1.000000 exactly; a d=4 apparent success (η = 1.0277) exposed as a finite-d artefact (α(C_7^2) = 10 < ϑ^2). STABILITY route: SEALED for memoryless, no working correlated Z found.
- `Thm F14-W323-NonConic-Seals`: Lee–Yang radius ρ_LY(C_7) = 2+2cos(π/7) = 3.80193774 and clique blow-up identity I(G⊠K_m, z) = I(G, mz) obstruct; hom(G^c,T) target-graph functionals 6/6 fail; Motzkin–Straus Ψ_{P_3}(C_5^2) = 5 > 4; ℓ_p/ℓ_q Bessel counterexample. SEALED.
- Primal: (R/3.5Z)^3 shifted-column packing at resolutions k=1,2,3: best M = 30, 28, 28 < α(C_7^3) = 33.

Outcome: corridor unchanged; synth 15/15 ("118/118 cumulative kills"). Options 15-A (non-product Schrijver dual kernel on G_M / 3-point Delsarte or Lasserre on G_M), 15-B (idempotent Keller void set; non-1-marginal W32.3 functionals).
Code: primal forge14a (Three-Temp/Keller X-ray, CLARABEL LMI Φ_Lov evaluator, torus probe), forge14b (14 bosses with H, M, N; Z(M), closure pairs, Cay identity, ψ̂_2 island mass), verify (4/4). Synth: minute1_cycle14_reality_check.py (contains the d=8 d_H≥4 B_8-orbit LP), preflight, 3 audits (dual audit enumerates GL_2(F_7) and re-solves Schrijver LPs on Cayley graphs incl. d=5 FFT cutting plane).

### Cycle 15 (Dec 11–12 2026) — "Option 15-C": Schrijver number of Cayley graphs G_M; 3-point parallelogram pruning; Y_2 skewness dichotomy
Sources: `integration/CYCLE15_QUORUM_BLACKBOARD.md` (Rev 1, no live addendum), `primal/cycle15_quorum/CYCLE15_PRIMAL_REPORT.md`, `synth/cycle15_quorum/CYCLE15_AUDIT_SYNTHESIS.md`.

Kills:
- K15-1 non-adjacent cavity set K(C) = Z_7^n \ (C+{-1,0,1}^n): empty on EF53 and on C_5 controls.
- K15-2 half-cube indicator 1_{S(C)} = 1_C * 1_{{0,1}^n} idempotency / void set V(C) (proposed in Cycle 14 synth Option 15-B!): holds verbatim on C_5; its cube filter |1+ω^{-k}|^2 = [4.0, 3.2470, 1.5550, 0.198062] low-passes the ±3 band; 1-/2-point moments collapse to μ = 1-v and P_u(1/2).
- K15-3 "all 30+ sealed W32.3 families" incl. DSW/PPT-DSW, Wang–Duan Υ = Θ_NS = 3.5, Υ_PPT, β, entanglement-assisted Rains, synchronous α_qc (α_qc(C_5) = 2 < √5), PPT_dual, fixed T_G^{(3)} — archive dedup citing RESEARCH_CHRONICLE L31, L43–44, Stage22C1.lean, Thm B17.2. No recompute. (This also retracts Cycle 14 synth's "non-1-marginal quantum-graph / Strassen-spectrum functionals" suggestion without new work — archive citation only.)
- K15-4 global shift-void Z_nl(C) = Z_7^n \ (C-C+{-1,0,1}^n): for linear U, U-U = U so it is empty.

Option 15-A (linear):
- Exact von Neumann minimax (dual #234): vartheta'(G_M) = 1 + 1/γ_*(Z(M)), γ_* = max_{w∈Δ(F_7^d\0)} min_{a∈Z(M)} (-C_w(a)) = min_{p∈Δ(Z(M))} max_{ξ≠0} (-p̂(ξ)); strict contraction ⇔ γ_* > 1/((ϑ^2/7)^d - 1) ≈ 0.635964^d.
- X-ray of optimal Schrijver duals: they put large weight on "HAS3" frequencies (those containing ±3 coordinates) which the product Lovász dual f_0 = μ_{a_*} * M^T μ_{a_*} zeroes: Crown_d4 HAS3 = 38.2%; SA_d5 60.5% with support 53 (0.31% sparse). Templates A/B/C for analytic HAS3 duals proposed (sharper-kernel subtraction; t > a_* kernel which fails PSD only on odd-#(±3) modes; sparse minimax) — no closed-form family certified in my partition's documents.
- Primal forge15b (numerical, dual-certified FFT cutting-plane LPs; extremisers re-solved unreduced by synth): scanned 8,798 structured (circulant / skew-circulant / symmetric circulant) + 195 SA general matrices, d = 3..6. Record vartheta'(G_M)^{1/d}: d=3 1.373010 (2.588336); d=4 1.511298 (5.216755, SA general); **d=5 1.527015 (8.302658, circulant/skew, |Z|=650)**; d=6 1.481112 (10.556675, skew sample, first exact 7^6 scan; exact ClosPr = 143,526 per synth). Threshold F_0 = ϑ^2/7 = 1.57241653; nothing within 2.88%. All d ≤ 5 records have max_m3 ≤ 2. Trend in d: 1.373, 1.511, 1.527, (1.481 at d=6 from a partial scan) — NOT shown bounded away from F_0 as d→∞.
- `Thm S26-C15-2` (dual; synth re-enumerated with zero LP): exhaustive GL_3(F_7): 33,784,128 matrices → 9,732 B_3×B_3 orbits with L_0=1; closure pairs 0/9,732 ⇒ max m_3 ≤ 1 at d=3 ⇒ **no [8,5]_7 edge-free linear code exists**; partition 996 empty-Z / 4,050 C_7-hom (≤ 2.109916) / 4,670 C_7^c-hom (≤ 3.317667) / 16 others with explicit dual weights (max 3.36538639). Corollary "Block-Size-≤3 asymptotic seal" (iv(55)): for M block-diagonal with blocks of size ≤ 3 (arbitrary dense N): vartheta'(G_M)^{1/d} ≤ 1.49857450, m_3/d ≤ 0.54177361, R ≤ 0.60657393, **7^R ≤ 3.25547556 < ϑ**. Note 3.2555 < 3.2588: such codes cannot even match the current lower bound. (Minor prose rounding discrepancy in the dual report noted by synth: 0.541757/0.606572 vs 0.541774/0.606574.)
- **`Blade 15-A2` (3-point additive-parallelogram pushforward)**: for u ∈ Z^+(M) define Z_u(M) = F_7^d \ (S_M + {-u,0,+u}); ternary cube of dim m_3 containing u forces the rest into Z_u. On all 11/11 d ≤ 5 extremisers every nonempty Z_u admits an explicit 1-mode homomorphism (0 exceptions); d=5 record collapses 8.302658 → exactly 4.45174664 = ϑ(C_7^c)^2 (m_3 ≤ 2 sharp on 105/105 Z_u); SA_d5 → exactly 7.000000 (m_3 ≤ 2.6062 < 3). LP-free, exhaustive on those instances; no general theorem.
- Synth's scratch MWU duals beat 1.572417^d at d=5 (1.556455^5) and d=6 (1.555263^6) on the extremisers. "130/130 cumulative kills".

Option 15-B (nonlinear):
- `Thm F15-NL-Fiber-Schrijver` (15-B1a): for any code and any coordinate split [n] = A ⊔ B, fibres C_b satisfy (C_b - C_{b'}) ∩ {-1,0,1}^{A} = ∅ for b ~ b' in C_7^{⊠|B|}; the fibre-overlap Gram K_λ(b,b') = <1_{C_b}*k_λ, 1_{C_{b'}}*k_λ> is a feasible Schrijver primal point on C_7^{⊠|B|} (G ≥ 0, PSD, zero on edges, trace |C|); on linear codes recovers G_M. Exactly tight on C_5 (R_G = √5, Perron share 100%); kills TOL_Rand and TOL_Filt (AdjViol 2.15 / 1.03 vs 0 on physical codes). On C_7 codes: R_G = 2.70..3.04 with 9–21% non-Perron leakage (EF53 5-axis R_G = [2.831150, 3.037573, 3.037573, 2.831150, 2.831150]). This is a sound reformulation, not a bound below ϑ.
- 15-B1b bispectrum, primal red-team: pure-shell (3,3,1)/(3,2,2)/(3,2,1) triads of 1_C vanish (≤ 0.0002; exactly 0 on EF53) since 86.5–91.8% of energy is in S_mix; the dominant T_MMM is larger on the C_5 prefix tree (0.8832) than on C_7 (0.456..0.666). Raw bispectrum of 1_C: dead (empirical + C_5 control).
- `Thm F15-Y2-Parity-Skew` (proved, iv(55) + exhaustive triad enumeration): k̂_{A_2}(±2) = 0, so Y_2 has spectrum on S_013 = {0,±1,±3}; among zero-sum triads in S_013^3 there are 19 with even #(±3) and 0 with odd #(±3); degree 3 is the unique odd moment with this parity cancellation (degree-5 witness (3,1,1,1,1)). On EF53 κ_3(Y_2) = -5.3e-11 (all 6 dual-word classes pure Odd3); quiet nonlinear code skew +0.0280 vs TOL controls +0.72/+0.90 (25–32x). C_5^4 control has B_OOO = 0.2496 > 0.2149, so the k̂(±2)=0 filter is essential.
- `Thm F15-Y2-Even3-Forcing` ("4-line", algebraic): for every code, κ_3(Y_2) ≥ (σ^2/μ_2)(σ^2 - μ_2^2) ⇒ max_u Y_{2,even,nz}(u) ≥ (Var(Y_2) - μ_2^2)/(3μ_2). Dichotomy: either Var(Y_2) ≤ μ_2^2 (then KL(P_2||Unif) ≤ ln 2, i.e. T_1 ≤ ln 2 and all of the 0.186906 n Gibbs budget sits in T_2+T_3), or macroscopic positive "Even3" peaks are forced. EF[5,3]^{⊕k} tower: r_2 = 1.16769718 = 1.031492^5; Even3 forced from k=5 (peak ≥ +0.056986), KL = 0.767725 > ln 2 at k=8.

Outcome: corridor unchanged; synth 15/15. Options 16-A (iterated k-step parallelogram core; d=6,7 stress), 16-B (close both arms of the Y_2 dichotomy), 16-C (optional Lean promotion — only if authorised).
Code: primal forge15a (fibre Gram, AdjViol, bispectrum bands on 16 codes), forge15b (symmetry-reduced Schrijver LP on Cay(F_7^d,S_M) with FFT cutting planes, d ≤ 6; JSON holds record matrices), verify (4/4). Synth: audit_cycle15_dual.py (full GL_3(F_7) orbit enumeration in 0.7 s, 1-mode homomorphism finder, parallelogram pruning, MWU dual), audit_cycle15_primal.py (unreduced 7^6 primal-dual check), audit_cycle15_frontier.py (zero-FFT Y_2 replay, triad enumeration, EF53 tower).

### Cycle 16 (Dec 12 2026) — "Option 16-C": 3-AP cubing on Z(M); Galois-doubling 3-AP of Y_2; p=6 crater threshold
Sources: `integration/CYCLE16_QUORUM_BLACKBOARD.md` (Rev 1, no live addendum), `primal/cycle16_quorum/CYCLE16_PRIMAL_REPORT.md`, `synth/cycle16_quorum/CYCLE16_AUDIT_SYNTHESIS.md`.

Kill K16-1 (kills most of Cycle 15 synth's Option 16-B): Arm 2 of F15-Even3-Forcing (Var(Y_2) > μ_2^2) is empty for capacity-achieving quiet codes, since the Lovász-quiet white-noise base b_WN(A_2) = 0.77576934 = 7^{-0.13047881} < 1 (b_WN(t) < 1 for all t ∈ (0.2818, 17.9138)); so T_1 → 0. Arm 1 has zero tension with TwoTemp-Gibbs (binomial shells satisfy it). Single-split Δ_012(C;A)/|C| ≤ ϑ^m(1 - |C|/ϑ^n) → 0. At p=3 the nonnegativity floor -0.77577^n dominates the crater -0.47395^n. At t=1, p=6, C_5 already beats Gaussian (0.4472^n > 0.4141^n).

Option 16-A (linear):
- Exact identities (dual #255/#258): a ∈ Z_u(M) ⇔ {a-u, a, a+u} ⊂ Z(M); Σ_u |Z_u(M)| = 7^{-d} Σ_ξ f̂(ξ)^2 f̂(-2ξ) with f = 1_{Z(M)}; per-u expansion with ρ_0^3 main term.
- Count lower bound (#259): a 3-block code forces Σ_{u_1..u_k ∈ Z} |Z_{u_1..u_k}(M)| ≥ (2k+3)^{m_3} - O((2k+1)^{m_3}); at R_ϑ: k=1 2.652842^d, k=2 3.253069^d, k=3 3.788401^d. Any upper bound on k-step 3-AP counts in Z(M) below these proves Theta_lin < ϑ.
- `Thm S26-C16-1` (iv(50); scope clarified by synth): IF hole density ρ_0 ≤ (7/9)^d, then k=3 cubing kills ρ_0 < 0.787453^d (symmetric 40-pair version 0.851043^d): 7^4(7/9)^{27} = 2.713339^d < 3.788401^d. Does NOT cover high-density Z(M), e.g. block sums EF53^{⊕k} with ρ_0 = 1-(41/49)^k → 1; those need block decomposition / density increment (not done).
- `Thm S26-C16-2` + forge16b: 14 bosses d=4..7 incl. first three d=7 (7^7) matrices: greedy k-step tower hits a 1-mode-homomorphism graph by k=2 and empties by k=3 in 14/14; LP-free towers: d=6 skew-circulant record 12,376 → 1,548 → 6 → 0 (64/64 C_7-hom ⇒ 1.452555^6, m_3 ≤ 3 sharp; first non-block m_3 = 3 and first instance where 1-step pruning leaves 5/5 NO_1mode holes); d=7 skew-circ 2,954 → 14 → 0 (⇒ 1.237791^7, m_3 ≤ 2). S_3AP/(7^{2d}ρ_0^3) ∈ [0.9553, 1.6209] — 3-AP counts in Z(M) are near-random. "134/134 cumulative kills". Synth enumerated all 1,032 d=6 and 211 d=7 orbits for those two matrices.
- Still NOT proved: Theta_lin(C_7) < ϑ(C_7).

Option 16-B (nonlinear):
- `Thm F16-Galois-Y2-3AP` (exact identity for every subset C ⊂ Z_7^n): E_{x,u}[Y_2(x-u)Y_2(x)Y_2(x+u)] = μ_2^3 + 7^{-3n} Σ_{ξ∈{0,±3}^n\0} k̂_{A_2}(ξ)^2 k̂_{A_2}(-2ξ) 1̂_C(ξ)^2 1̂_C(-2ξ). Mechanism: multiplication by 2 acts on Z_7^× frequencies as the Galois 3-cycle ±1→±2→∓3→±1; S_013 ∩ (-2)^{-1}S_013 = {0,±3}; and -2ξ ∈ {0,±1}^n lies in the Lovász active cone, so the deviation is O(sqrt(D_act)) → 0 and exactly 0 when P_u(a_*) ≡ 1. Also exact Q(cos 2π/7) complementarity q_3 + q_1 ≡ 1 (err < 4.5e-55). Consequence: global Y_2 3-AP correlations carry NO information at rate ϑ (annihilation) — it is a seal, not a lever. Empirically |d3AP| < 0.001% on d=5 codes.
- Primal's "crater-conditioned 3-AP +16.57..16.77%" on all d=5 codes was diagnosed by synth as trivial: for a linear code Y_2(x-u) = Y_2(x+u) for x ∈ C, so the quantity equals Var(Y_2)/μ_2^2 = m_2 = 0.1676971801809302 identically; in general |·| ≤ m_2 by Cauchy–Schwarz, which decays as 7^{-0.1305 n}. It only detects proximity to EF53 cosets.
- `Thm F16-Crater-p6-PhaseTransition` / `F16-Crater-Parity-p4p6`: exact c_3 ≡ 1/7 (err < 1.2e-55; makes R*_{6,33} = 7^{3/5} = rate of EF[5,3]_7); p=6 is the unique even moment whose crater-vs-Gaussian crossover R*_{6,Gauss} = 3.3052063811 lies inside (3.25884075, 3.31766721): at R=ϑ the crater contribution (ϑ/7)^n = 0.473952^n to E[(Y_2/μ_2 - 1)^6] exceeds 15k_2^3 = 0.466872^n and the other random-set cumulant terms (0.415766, 0.404450, 0.392936), by 1.01516573^n; at R = 3.25884 it is sub-Gaussian (0.465549 < 0.492614) so no R325-G10 trap; no C_5 analogue. What this proves (synth): it rules out only codes whose Y_2 is sub-Gaussian white noise at rates in (3.30520638, ϑ]; the "heavy-tail / growing-variance escape" (m_2 ≥ 0.779671^n or m_6/(15 m_2^3) ≥ 1.015166^n) is open. NOT an upper bound on Theta.
- Primal forge16a: all 8 d=5 physical codes are sub-Gaussian at p=6 (m6/G6 ∈ [0.74,0.84]) vs TOL controls 1.63/2.40; 17–32% of m_6 from the crater; 100–109% of crater depth in the Odd3 channel.

Outcome: corridor unchanged; synth 15/15. Options 17-A (k=3 cubing + Kelley–Meka-style density increment + d_i ≤ 3 seal; classify d=4 irreducible blocks), 17-B (independent upper bound on m_2 or m_6 of Y_2 for capacity-approaching codes, or a non-Y_2 invariant).
Code: primal forge16a (moments p=3..6, parity split, 3-AP), forge16b (k-step Z_u towers on d≤7; exact 3-AP sum by FFT; JSON holds matrices), verify (4/4). Synth: minute1_cycle16_reality_check.py, preflight, audits (dual audit: zero-LP orbit towers and C_7-hom search).

---

## 1. Coverage

Slice: cycles 11–16 under `research/05_exact_theta_stages/stage26_theta_c7/{integration,primal,synth}`. 122 files.
- Markdown: 18 (6 blackboards, 6 primal reports, 6 audit syntheses) — ALL read in full (≈ 300 KB).
- Python: 52 (primal 22: 16 `forge*.py` + 6 `verify_cycle*_primal.py`; synth 30: per cycle a minute-1 check, a preflight suite, and audits of primal/dual/frontier). Read: every file's header docstring (first ~14 lines) to confirm purpose matches the report; plus targeted reading of `synth/cycle14_quorum/minute1_cycle14_reality_check.py` around the d_H ≥ 4 LP. Bodies NOT read line by line.
- JSON: 52 (primal 22, synth 30). Read: 3 primal summaries in full, 4 synth dual-audit receipts in full, the K14-1 block of `minute1_cycle14_reality_check_out.json`, and the top-level key structure of all 16 `forge*.json`. Large data payloads not read.
- No `.lean`, `.cpp`, `.txt` files exist in this slice (forge13c embeds C++ source as a string and deleted the binary).
- Not read, by design of the partition: the frontier and dual track reports (`frontier/cycle1X_quorum/`, `dual/cycle1X_quorum/`) which hold the primary proofs of every `Thm F1X-*` and `Thm S26-C1X-*`. Everything I record about those theorems is second-hand from the blackboard and the synth audit. A reader of dual/ and frontier/ should be checked against §3.
- Nothing was executed except small read-only inspection commands.

## 3. Results that stand

Tiers, as the sources use them: "iv(50)/iv(55)" = constants certified in mpmath interval arithmetic and re-derived by a zero-shared-code audit script; "exact" = verified to machine/interval precision on explicit instances; none of these is Lean-certified (the sources say "Lean-4-ready" for C13-1 only as an aspiration; ShannonC7/ was not touched).

A. Unrestricted codes — structural identities (true for every independent set C ⊂ C_7^{⊠n} unless noted)
 1. Third-conjugate field: Y_3(y) = Q_y(σ_3) ≡ 1 on C; Fourier support on {0,±2,±3}^n; mean (-0.286208)^n. Exact on 20 codes (≤ 2e-15); argument on paper. `integration/CYCLE11_QUORUM_BLACKBOARD.md` §2 Q-1; `primal/cycle11_quorum/forge11a_*`.
 2. F11-Helmholtz: (U_1, μ_2^n Y_2, Y_3) satisfy exact 7-point axis wave equations; Tr(Q_y), Norm(Q_y) ∈ Z, |Norm| ≥ 1 on covered points. Exact/numerical 1e-15 + iv(50). Blackboard C11 §4.5; synth C11 §2. (Magnitude consequence useless: C12 K1.)
 3. F11-Krawtchouk-Halo: Var_off(Y_2) ≥ 7^{-0.347016 n}; ≥ 7^{0.6902 n} off-code points with |Y_2 - 1| ≥ 7^{-0.051432 n}; and its own ceiling 7^{-0.2108 n}. iv(50) + 65-digit Krawtchouk check. Same paths.
 4. F12-RKHS-Wall: every linear/RKHS mix1 single-field annihilator is capped at (ϑ/5)^n = 7^{-0.210789 n} < white-noise variance 7^{-0.130479 n}. iv(55). Blackboard C12 §2/§5; synth C12 §4.2.
 5. Multi-ball Z_3 seal (F12-Z3-MultiBall-Seal / S26-C12-5; C11 single-ball version): explicit independent sets attain P_{z_i}(a_*) ≤ 1 and P_{z_i}(A_2) = 3.1237..^n on 1, 2 and 3 overlapping balls simultaneously. Constructive, raw witnesses at d=7,8,12. `primal/cycle12_quorum/forge12c_*`; synth C12.
 6. F12-Posterior-Product-Rigidity (conditional on existence of rate→ϑ quiet sequence): fixed-k posterior marginals → i.i.d. q_{a_*}; ln(7/ϑ) = 0.74664827 nats/coord in Ω(n)-order correlations; holds verbatim for C_5 (75.1564%). iv(55) + paper proof. Blackboard C12 §5.2; synth C12 §4.2; C13 guard G1-PT.
 7. F13-TwoTemp-Gibbs: the three-term identity = n(0.18690550 + log(ϑ/R)). Exact (2.78e-16 on codes) + iv(55). Blackboard C13 §3; `primal/cycle13_quorum/forge13a_*`; synth C13 §3.3.
 8. F14-ThreeTemp-Uncond / Keller-Slice: pointwise-nonnegative version with constants 0.21870731 and 0.05350108; Y_2-support ≥ 5.331869^n; P_u(1/2) ≤ 1. iv(55) + exact 7^5 replays. Synth C14; `primal/cycle14_quorum/forge14a_*`.
 9. Helly-2: radius-1 balls of C_7 (and of the torus R/3.5Z since 3 < 3.5) have Helly number 2; C_5 has Helly number 3. Exhaustive in 1D (0/133 vs 30/125), product argument; 0/341,693 on codes. `primal/cycle13_quorum/CYCLE13_PRIMAL_REPORT.md` §1.3, §3.1.
10. Three-word overload classification: since 3a_*^2 = 0.923936 < 1, pairwise-quiet overloaded triples are only types (1,2,2) [load 1.17091519] and (1,2,3) [1.03385185]; both have pairwise Hamming distance ≤ 3–4. Exact enumeration. `synth/cycle14_quorum/minute1_cycle14_reality_check_out.json`.
11. F13-Stability-Exact-Hessian: h_1 = 0.8901, h_2 = 0.7928, h_3 = 1/(2A_2-1) = 0.2862; threshold constant 1.044612. Verified 1.09e-55. Synth C13 §3.3.
12. F14-Stability-Channel-Seal: log 7 - H(q) + Φ_Lov(q) ≥ log ϑ for all memoryless channels; 7ϑ^{-β} = 2 at β = 1.04461167. iv(55); 16/16 numerically. Synth C14; primal C14 §2.2.
13. F14-ContCE-Seal: continuous Cohn–Elkies LP on (R/3.5Z)^n equals ϑ(C_7)^n. Paper proof + 4.53e-72. Synth C14 §1, §3.3.
14. F15-NL-Fiber-Schrijver: fibre Gram of any code under any coordinate split is Schrijver-feasible on C_7^{⊠m}; tight on C_5. Exact on all splits m=1,2. Synth C15 Track 3; `primal/cycle15_quorum/forge15a_*`.
15. F15-Y2-Parity-Skew: k̂_{A_2}(±2) = 0; 19 even / 0 odd #(±3) zero-sum triads in S_013^3; degree 3 unique. Exhaustive + iv(55). Synth C15 Track 3.
16. F15-Y2-Even3-Forcing: κ_3(Y_2) ≥ (σ^2/μ_2)(σ^2 - μ_2^2). Algebraic. Synth C15 Track 3. (Its Arm 2 is vacuous for quiet codes — C16 K16-1.)
17. F16-Galois-Y2-3AP identity and annihilation at D_act → 0; q_3+q_1 ≡ 1; c_3 ≡ 1/7. iv(55). Blackboard C16 §3; synth C16 §0.
18. F16 p=6 crossover R* = 3.3052063811 (exact constant; conditional meaning only — see §4). iv(50)/(55).
19. Level-2 lower bound: Θ_{Terw,L2}(C_7) ≥ 35^{1/3} = 3.27106631 (F13-Level2-Lift). Numerical witness (min eigs ~ -1e-9) re-verified without CVXPY + paper lifting theorem. Finite values on C_7^{⊠3}: 35.1275 (full), 34.3707 (pair-quiet), 29.1330 (one Helly-2 orbit removed). Synth C13 §3.3.
20. Expurgated LP: the B_d-symmetric Schrijver/Delsarte LP for ϑ'(C_7^d, d_H ≥ 4) equals 7, 49, 343, 2401 at d = 4..7 and 14677.853918 = ϑ^8 at d = 8 (the standard d_H ≥ 1 LP gives ϑ^d at every d). Numerical LP. `synth/cycle14_quorum/minute1_cycle14_reality_check_out.json`. [My reading: the values 7^{d-3} are the Singleton bound; d=8 is the first d where 7^{d-3} > ϑ^d.]
21. Ghost / control library (each is an explicit object satisfying a named family of constraints): 4-atom Mirror-Crater model (all 1-point Y_2 laws); {0,3}^{o(n)} × C product factor (all sub-exponential cubic/mirror statistics); C_5 prefix trees from I_5^{⊠m} (posterior rigidity); TOLERANCE random non-independent sets at rate 10/3 (all (99/100)^n-tolerant tests) and TOL_Filt; LOCAL_LIFTS rate-56/17 pair kernel (all 2-word, Level-1, sub-exponential Sherali–Adams); ROBUST_CODES (all o(n)-nat observations). Paths: `synth/cycle11_quorum/minute1_kill_check.py`, blackboards C11 §4.4, C13 §0–§1.

B. Linear codes / GL_d(F_7)
22. Thm S26-C13-1: F_{q5}(M) ≤ exp(-1.7745e-5 · min_{P,Σ} rk(M - PΣ)) for all M ∈ GL_d(F_7), via K_4(q_dual) = 1.61154565 < C_0 = 1.88964993, rk(M-PD) ≤ 8ρ_2(M), γ_scale = 0.9202214555. Paper proof, iv(55) constants, 16 bosses + 120 + 50 matrix sweeps; not Lean. Blackboard C13 §2; synth C13 §3.2.
23. Converse (forge11d): F(I+UV^T) = 7^{-r} + O(7^r γ^d), exact formula, verified vs 7^8 brute force (≤ 2.63e-15). `primal/cycle11_quorum/CYCLE11_PRIMAL_REPORT.md` §3.3.
24. Spectral-Doeblin constants θ_spec(q_dual) = 0.536771385469, θ_spec(q5) = 0.36; Doeblin/binary/ternary decompositions of q_dual*q_dual; F_7 Littlewood–Offord table. iv(55). Blackboard C12 §3; synth C12 §4.3.
25. MacWilliams duality for Thm C9-6 (S26-C11-2), hub-dropping (C11-1), small-p kill of I+UV^T to ρ < 0.395463 δ_U (C11-3). iv(50).
26. Necessity counterexamples: BlockSplit_LowRank (α_crit 0.436610 / 0.482825), ZeroQuad_Block, Sparse3Reg_Expander, SymInvZeroQuad_a42. Explicit matrices in the forge JSONs.
27. Thm S26-C14-1: Edmonds partition H = [I_d | M^T | N^T], L_0(M)=1, rk N^T = m_3 for rate-maximal edge-free linear codes; |Z(M)| ≥ 3^{m_3} - 1; ϑ(C_7^c)^{m_3} ≤ ϑ'(G_M) ≤ ϑ(G_M) ≤ (ϑ^2/7)^d with zero slack at R_ϑ. Paper + iv(55). Blackboard C14 §2; synth C14 §1.
28. Thm S26-C14-2: GL_2(F_7) exhaustive (904 L_0=1; 448/448 1-mode C_7 homs) ⇒ 2×2-block-diagonal M give R ≤ 3/5.
29. Thm S26-C15-2: GL_3(F_7) exhaustive (9,732 orbits): no [8,5]_7 edge-free code; blocks ≤ 3 ⇒ ϑ'(G_M)^{1/d} ≤ 1.49857450, 7^R ≤ 3.25547556. Exhaustive, LP-free, iv(55). Synth C15 Track 2.
30. Minimax formula ϑ'(G_M) = 1 + 1/γ_*(Z(M)). Synth/blackboard C15.
31. Numerical records of ϑ'(G_M)^{1/d}: 1.373010 (d=3), 1.511298 (d=4), 1.527015 (d=5), 1.481112 (d=6, partial scan), all < 1.57241653. Dual-certified LPs, re-solved unreduced. `primal/cycle15_quorum/forge15b_*.json`.
32. 3-AP identities on Z(M), (2k+3)^{m_3} count bound, conditional k=3 cubing theorem (ρ_0 ≤ (7/9)^d regime). iv(50). Blackboard C16 §2; synth C16 §2.
33. Crown boss: irreducible cyclic [10,6]_7 edge-free code, rate 3.214096, no shortened EF[5,3] subcode, ϑ'(G_M) = ϑ(C_7^c)^2 exactly. `primal/cycle14_quorum/forge14b_*.json`.

C. Negative primal searches (numerical)
34. d=7 non-Cartesian algebraic families plateau at M ≈ 2045–2050 (rate 2.972); d=4 euler_108 box-gluing fibre promotion gains 0; (R/3.5Z)^3 shifted columns ≤ 30 < 33; non-5D d=6 quadratic phase M=711 (2.98753). Max rate seen in all six cycles: 3.223710 (euler_d4_108).

## 4. Mechanisms tried and how each ended

PROVED IMPOSSIBLE / SEALED (with the stated reason)
- 1-point laws of Y_2 off the code (moments, tilts, KL): 4-atom ghost satisfies all of them. [C11 K1]
- 2-point (quadratic) correlations of any of the fields: collapse by Plancherel to the power spectrum, already sealed (W21.3, F9-WN). [C11 K2, C12 K2]
- Linear Galois–Delsarte perturbation of the Lovász dual: loses 3.0489ε vs 1.6039ε. [C11 K3]
- Single-observer and 2-/3-ball Z_3 packing: explicit witnesses saturate. [C11, C12]
- Sub-exponential cubic / mirror-atom statistics (r_3, W_3^{(3)}, E[Y_2Y_3^2]/E[Y_3^2], E[U_2Y_2^2]): flipped by the {0,3}^{o(n)} product factor. [C11]
- Galois Trace/Norm magnitude integrality: slack 2.71^n. [C12 K1]
- Linear/RKHS mix1 annihilators, with or without Y_2 ≥ 0: RKHS wall 7^{-0.2108 n}. [C12 K4]
- Any local / fixed-k posterior test, single-distance co-visibility counts: satisfied by C_5 prefix trees and by product-rigidity. [C12–C13]
- Any test tolerant to (99/100)^n slack: TOLERANCE rate 10/3. [C13]
- 2-word identities, Level-1 PSD, sub-exponential Sherali–Adams: LOCAL_LIFTS kernel. o(n)-nat observations: ROBUST_CODES. [C13 K13-2]
- Pointed heat-variance monotone: loss ≤ log(ϑ/R) + o(1). [C13]
- Unconstrained 3-word Level-2 Terwilliger PSD: ≥ 3.27106631. [C13] (This is a floor for that relaxation, not a seal at ϑ.)
- Fixed-k Helly-2 quiet-tuple cuts: removed by d_H ≥ 4 expurgation; LP value returns to ϑ^8 at d=8. [C14 K14-1] — NB this is a statement about the pair-level LP with a distance constraint, taken by the quorum as an asymptotic kill "via LOCAL_LIFTS"; I did not see a written proof for all n in my slice.
- (α,ω)/perfection bounds on co-visibility graph. [C14 K14-2]
- Continuous Cohn–Elkies on the torus (= ϑ^n); memoryless STABILITY channels; Lee–Yang radius, hom-target functionals, Motzkin–Straus, ℓ_p/ℓ_q Bessel. [C14]
- SEP/LOCC/EB/DPS_k cone variants (complement-duality sandwich; ϑ=ϑ'=ϑ^+=9 on H_27); Stanley–Reisner invariants (≥ |V|-ω+1). [C11 Q-4]
- Cavity set, half-cube idempotent/void set, global shift-void. [C15 K15-1,2,4]
- Raw bispectrum of 1_C. [C15, primal red-team; empirical + C_5 control]
- Global 3-AP correlations of Y_2: annihilated at rate ϑ (F16-Galois-Y2-3AP). Crater-conditioned 3-AP: bounded by m_2. [C16]
- F15 dichotomy both arms (as stated): Arm 2 empty, Arm 1 tension-free. [C16 K16-1]
- Linear side: Hamming/sparsity-only C6-A2 (false); MacWilliams-only route without φ-expansion (BlockSplit); "t=4 row bases or local Parseval" (SymInvZeroQuad); unsigned tilted kernels on the island (0/606); cardinality bounds on |Z(M)| (B_2^{⊕k}); the Cay 1.032964^d identity (code-independent).

CLOSED BY ARCHIVE CITATION ONLY (no new argument in this slice — treat as "asserted sealed")
- CVZ quantum functional on 3-tensors; d_svc+1; block idempotents; F_p((t)) rank; "all Stage 1–26 cones/ranks" incl. Las_2^+, N_+^{o(n)}, NPA_k. [C11 K5–K7]
- Cl(0,6), quaternionic/octonionic theta, Grassmann, containers. [C14 K14-3]
- DSW/PPT-DSW, Υ, Θ_NS, Rains, α_qc, PPT_dual, fixed T_G^{(3)}. [C15 K15-3]

ABANDONED / UNFINISHED (no impossibility shown)
- Coupled two-conjugate (Y_2,Y_3,U_1) wave-halo on the same integer polynomial Q_y ∈ Z_{≥0}[t]: only "linear/Hölder boosts" were sealed (F12-Coupled-Halo-Barrier); the genuinely arithmetic coupling was not pursued after K1.
- Multi-observer Z_3 (z_1 ≠ z_2) beyond 2–3 nearby balls; multi-observer g_y vs g_{y+se_j}: declared the only place 12-A1 could have teeth, then superseded.
- Correlated code-adaptive Ω(n)-nat observation Z for STABILITY (needs Σ_j I(X_j;Z) > 1.044612 I(X;Z)): 0/24 tried channels work; no general barrier beyond "kissing-balance falsifiers" on two d=5 codes and a product-edge lemma.
- Midpoint-pinned Keller packing on (R/3.5Z)^n at macroscopic m = e^{Ω(n)}: only conservation laws and d=3 numerics done.
- p=6 crater: needs an independent upper bound on m_2 or m_6 of Y_2 for near-capacity codes (heavy-tail escape). Left as Option 17-B.
- Theta_lin(C_7) < ϑ: reduced to sup_{L_0(M)=1} ϑ'(G_M)^{1/d} < ϑ^2/7, or to a k-step 3-AP upper bound in Z(M), or to the signed 3-block sum on the "11.76% Δ_2 island"; high-density Z(M) regime and d ≥ 4 irreducible blocks open. Left as Option 17-A.
- Analytic HAS3 Schrijver dual templates A/B/C: proposed C15, no certified family reported in my slice.
- Lean formalisation of S26-C13-1 (offered C13 §5, C15 §3 16-C; never authorised).

## 5. Unfinished threads and stated open questions (with paths)
- `synth/cycle16_quorum/CYCLE16_AUDIT_SYNTHESIS.md` §3: Option 17-A (density-increment lemma for high-ρ_0 Z(M); classify d=4 irreducible blocks) and 17-B (bound m_2/m_6 of Y_2; or a non-Y_2 Galois-doubling covering invariant on Z_7^n).
- `synth/cycle13_quorum/CYCLE13_AUDIT_SYNTHESIS.md` §4: "sole remaining linear gap … signed 3-block sum on the 11.76% Δ_2 interior island ((0.29,0.32,0.39), gap +0.026565)".
- `synth/cycle12_quorum/CYCLE12_AUDIT_SYNTHESIS.md` §6: "genuinely global Ω(n)-order multi-observer coupling … or log log N_n = Ω(n) code-adaptive tests" — never instantiated; all later mechanisms were again low-order.
- `integration/CYCLE14_QUORUM_BLACKBOARD.md` §3 14-A1: multi-observer midpoint-pinned Keller slice overlap — only partially executed.
- `integration/CYCLE15_QUORUM_BLACKBOARD.md` §2 15-A1 Templates A–C — outcome not visible in my slice.
- `primal/cycle15_quorum/CYCLE15_PRIMAL_REPORT.md` §1.1: d=6 scans were samples ("d6_circ_3000", "d6_skew_3000"), max_m3 not computed for d=6 rows; d=6 general SA not run.
- `primal/cycle14_quorum/CYCLE14_PRIMAL_REPORT.md` §1.2: "ZERO coupled matrices across all 96 tests exceed m_3/d = 0.5" — an empirical conjecture (m_3 ≤ d/2 for coupled L_0=1?) contradicted at d=6 by the skew-circulant with m_3 = 3 = d/2 (not exceeding) — still no instance with m_3/d > 1/2. If m_3 ≤ d/2 held for all M it would give R ≤ 3/5 for all linear codes; nobody states or tests this as a conjecture.
- Dropped without stated reason: the Cycle 11 "Probe 1C" 3-wave stop-band (declared tautological), Q-2's P_5^{⊠n} ball flux, Hall private-+2 rigidity (measured, bound stated, never used), box-gluing D_n ≥ 4.972337 deficit (constants verified, never used), VISIBLE_PARTNERS coupling.

## 6. Things later documents get wrong or omit (inside this slice)
1. Theorem numbering: the product-factor trap is `Thm S26-C11-4` in `integration/CYCLE11_QUORUM_BLACKBOARD.md` §4.4 but `Thm S26-C11-5` in `primal/cycle11_quorum/CYCLE11_PRIMAL_REPORT.md` and `synth/cycle11_quorum/CYCLE11_AUDIT_SYNTHESIS.md` (where C11-4 is the boss-kill theorem). Later blackboards use C11-5.
2. Constants drift: halo count exponent 0.690206 (blackboard C11) vs 0.690183 (synth C11); Krawtchouk ceiling -0.210750 (blackboard C11) vs -0.210789 (synth C11 and all later); Z_3 base 3.123759 vs 3.123766; c_univ 1.774507e-5 vs 1.774506e-5.
3. Cycle 11 synthesis §5 recommends "Galois Arithmetic Integrality (Tr, Norm ∈ Z, |Norm| ≥ 1)" as Option 12-A; Cycle 12 blackboard K1 says this had "already been killed TWICE historically" before Cycle 11. So Cycle 11's "complete historical review" missed its own archive. Same pattern each cycle: C13 synth says the Helly-2 lever "survived EVERY killer gate" → C14 K14-1 kills it at minute 1; C14 synth proposes the idempotent void set and "Strassen-spectrum functionals" → C15 K15-2/K15-3 kill both; C15 synth proposes closing "both arms" of the Y_2 dichotomy → C16 K16-1 kills both arms. The synthesis "next options" sections are therefore unreliable as statements of what is live.
4. Headline overstatement: "100.000% unconditional closure of Conjecture C6-A2 … 88.24% of Δ_2" (blackboard C13 title, synth C13 §1) reads as if the linear problem were nearly solved; the same synth §4 states Theta_lin(C_7) < ϑ is NOT proved and Cycles 14–16 did not prove it. "Lean-4-ready" ≠ Lean-certified. Later summaries should say: C6-A2 (a fidelity-decay statement) is proved on paper; its consequence for Theta_lin is partial.
5. "Breakthrough" language vs content: F11-Krawtchouk-Halo "exponentially refutes F1-B(b)++" (it shows the 4-atom ghost is not realisable in L_p, p ≥ 6; gives no rate bound and has its own ceiling); F12-Posterior-Product-Rigidity "landmark" (holds verbatim on C_5 — C13 G1-PT); primal C16 "dramatic +16.77% crater 3-AP" (a trivial identity for linear codes — synth C16 §2; the primal report was not amended); blackboard C16 §3 floats "Θ(C_7) ≤ 3.305206 < ϑ" as a possible outcome of 16-B2 — synth C16 §3 makes clear only sub-Gaussian codes are excluded.
6. K14-1 is described as "exact d=8 ϑ kill of fixed-k Helly-2 quiet-tuple SDPs" (blackboard C14 header). The computation in `synth/cycle14_quorum/minute1_cycle14_reality_check.py` is a pair-level B_d-symmetric LP with a d_H ≥ 4 constraint (values 7^{d-3} for d=4..7, ϑ^8 at d=8). It shows the pair LP is unaffected by expurgation at d=8; it does not compute any 3-word SDP with the Helly cut at n=8. The asymptotic kill rests on the classification of overloads (result 10) plus the unproved-in-this-slice assertion that expurgation to d_H ≥ 4 is rate-free.
7. C11 K7 lists `Las_2^+` among "permanently sealed" bounds with no argument; C13 then computes a Level-2 Terwilliger floor 3.27106631. The review brief's frontier says Lasserre level 2 is open in [3.2721, ϑ]. The two numbers (3.27107 here vs 3.2721 in the brief) differ and come from different relaxations/sources; a later reader should reconcile them rather than quote either as "the" level-2 limit.
8. R_6^* formula written three ways: (7a_2^3)^{1/4} (`integration/CYCLE16_QUORUM_BLACKBOARD.md` §3), 7a_2^{3/4} (`primal/cycle16_quorum/CYCLE16_PRIMAL_REPORT.md` §0), 7c_2^{3/4} (`synth/cycle16_quorum/CYCLE16_AUDIT_SYNTHESIS.md` §0). The first two are not the same function of a_2; the value 3.30520638 agrees everywhere.
9. `primal/cycle13_quorum/cycle13_primal_summary.json` has `d4_joint_best_rhs: 108.0` while the report §3.2 says the joint (M_0,T) deformation best is 92.518 (108.0 is the static value).
10. Dual-report prose slips recorded by synth (certified JSON unaffected): C12 dual report line 106 block notation; C15 dual 0.541757/0.606572 vs 0.541774/0.606574; C16 dual "3.100^d" vs 2.713339^d and 1.237705 vs 1.237791.
11. Blackboards for Cycles 14, 15, 16 stop at ratification (Rev 1, no Phase-3 addendum). Anyone reading only `integration/` gets the plans but none of the outcomes for those cycles; outcomes are only in the synth syntheses and the track reports.
12. Synth C14 §3.3 note: frontier's `max_fiber_sum_ca = 2.375` on EF53 was for one axis; the true max over axes is 2.625 (still ≤ 3).

## 7. Ideas worth a second look (my judgement)

Flagged against the frontier list in the brief.

(a) GALOIS CONJUGATES — earlier, more concrete version of the Step-19 theme. Cycles 11–16 worked throughout with the three conjugates (a_*, A_2, σ_3) of the Lovász weight in Q(cos 2π/7), as three evaluations of ONE nonnegative-integer polynomial Q_y(t) attached to every observer y. What they established is directly relevant to "Galois entropies J, J′": (i) the positive non-Perron conjugate A_2 = 2.24698 produces a field Y_2 with an on-code crater (Y_2 ≡ 1 on C while mean is 2.6039^n-normalised) and there is no C_5 analogue; (ii) the frequency action ξ ↦ 2ξ is the Galois 3-cycle ±1→±2→∓3, and S_013 ∩ 2^{-1}S_013 = {0,±3} (F16); (iii) exact identities q_3+q_1 = 1, c_3 = 1/7, k̂_{A_2}(±2) = 0; (iv) the Two-Temperature Gibbs identity (result 7) is literally a relative-entropy between the a_*-tilted and A_2-tilted posteriors with constant KL(p_2||p_*) = 0.18690550 — this looks like a per-observer version of a "Galois entropy", and 72–76% of it sits in the cross term T_3 on real codes. (v) Norm/Trace integrality was tested and is useless by magnitude (2.71^n) — if J/J′ rely on integrality of a norm they hit the same wall. I think the Step-19 seats should read result 7 and F16 before defining further Galois functionals; the product behaviour of T_1,T_2,T_3 under ⊠ was never examined (the {0,3} product trap shows related cubics are exactly multiplicative, `forge11c` part 1).

(b) LOVÁSZ DUALS OF PRODUCTS / hypothesis (H×). Cycles 14–15 contain hard data on when a product Lovász dual is NOT optimal: on the Cayley graphs G_M = Cay(F_7^d, S_M) the product dual f_0 = μ_{a_*} * M^Tμ_{a_*} gives (ϑ^2/7)^d but the optimal Schrijver dual is sparse and concentrated on "HAS3" frequencies that f_0 zeroes (60.5% on the d=5 SA extremiser), and ϑ' < ϑ strictly (4.4517 vs 4.6380 on the crown boss). G_M is a twisted product (C_7^d against its M-image), so this is a family where the dual of a product-like graph is far from a product. The zero-slack sandwich (result 27) says a linear code at rate ϑ exists iff product-type duals are asymptotically optimal on some G_M. This is the closest thing in the repo to a testable instance of (H×); the LP engine and record matrices are on disk (§8).

(c) LASSERRE LEVEL 2. `Thm F13-Level2-Lift` (floor 35^{1/3} = 3.27106631 for the 3-word Terwilliger level-2 relaxation, with an explicit 423-orbit witness and a "5-term lifting theorem" to all n) and the three C_7^{⊠3} SDP values are prior work on exactly the open item "level 2 limit in [3.2721, ϑ]". The discrepancy 3.27107 vs 3.2721 should be resolved. The single Helly-2 orbit cut (35.13 → 29.13 at n=3) shows which 3-point constraint has teeth at small n; K14-1 argues it is vacuous asymptotically but (see §6.6) only via a pair-level LP. Whether full Lasserre-2 on C_7^{⊠n} (which contains ALL 3-point observer-load constraints, not just fixed-radius ones) tends to ϑ is not settled by anything here.

(d) OPTIMAL FACE of ϑ(C_7^n). `Thm F15-NL-Fiber-Schrijver` gives a canonical map {codes in C_7^{⊠n}} × {splits [n]=A⊔B} → feasible points of Schrijver's programme on C_7^{⊠|B|}; a code of rate → ϑ must land asymptotically on the optimal face, and for C_5 it lands exactly on it with 100% Perron share, while every known C_7 code has 9–21% "non-Perron leakage" (R_G up to 3.04 at m=1). Combined with the Stage-26 face dimension 7^n - 5^n - 2n and the requirement of one coordinate in each distance class, the leakage spectrum of fibre Grams of real codes is a measurable coordinate on that face that nobody connected to the face computation. Likewise F12-Posterior-Product-Rigidity says which points of the face are reachable (all fixed-k marginals product).

(e) FOURIER-SHELL / DILUTION / GHOSTS — consistent with "closed this month", and these cycles supply the cleanest catalogue of why (result 21 and §4): the {0,3}^{o(n)} product trap, d_H expurgation, prefix trees, TOLERANCE, LOCAL_LIFTS. One item is NOT obviously covered by dilution: the p=6 crater threshold R* = 3.3052 inside the corridor. It becomes a theorem Θ ≤ 3.3052 if one can bound the 2nd or 6th central moment of Y_2 for near-capacity codes. My judgement: the product trap makes me expect the heavy-tail escape is real (moments of Y_2 are multiplicative under products, so a factor with large Var(Y_2)/μ_2^2 inflates them at o(1) rate cost), in which case this is dead for the same dilution reason — but nobody wrote that down; it is a one-line check worth doing before anyone revives 17-B.

(f) ASYMPTOTIC SPECTRUM. The W32.3 window Φ(C_7^c) ∈ (2.109916, √5] and the H_27 litmus gate are the right calibration for any new spectral point. In this slice every candidate functional was dismissed either by a short argument (Lee–Yang: clique blow-up identity; Stanley–Reisner; SEP/DPS) or by archive citation (§4 middle list). The citation-only list is where a new spectral point could still hide; I would not treat K7/K14-3/K15-3 as proofs without reading the cited stage files.

(g) RANK FUNCTIONALS (closed this month): the linear programme here is a different use of rank — rank distance to signed permutations controls a fidelity (results 22–23) — and Z(M)/G_M reformulates "is there a linear code at rate ϑ" as a clean extremal question about Cayley graphs with numerical records 1.37, 1.51, 1.53 < 1.5724 for d=3,4,5. It decides Theta_lin, not Θ; by the project constitution it is a side-quest unless NL-1 lifting (asserted, `Thm S26-C13-4`) is real. If someone wants one concrete finite computation that is cheap and informative: finish the d=6 exhaustive circulant/skew scan and a d=6 SA, to see whether the record sequence keeps rising toward 1.5724 or has peaked.

(h) Helly-2 is a genuine, simple C_7-vs-C_5 combinatorial separation (3·1 < 3.5 on the torus; fails on R/2.5Z) that is also true on the continuous torus. It was used only inside fixed-k SDP cuts. It has not been combined with the torus formulation at macroscopic scale (14-A1 was abandoned after conservation laws).

## 8. Objects and data on disk (all under `research/05_exact_theta_stages/stage26_theta_c7/`)

Codes (raw coordinates inside JSON):
- `primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json` — 17 library codes + 3 SA-forged quiet nonlinear codes (AdvQ2_MinW3s3_d4_M96, AdvQ2_MinW3s3_Quiet_d5_M320, AdvQ1_MaxY2Y3sq_Quiet_d5_M320) with coords; 4 C_5 controls.
- `primal/cycle12_quorum/forge12a_*.json` — adds Adv12A_MinPairSep_Quiet_d5_M320, Adv12A_MinDactChiral_Quiet_d5_M320 (coords), non-5D d=6 M=711.
- `primal/cycle12_quorum/forge12c_*.py/json` — builders for 2-ball/3-ball Z_3 saturating witnesses.
- TOLERANCE / TOL_Filt / C_5 prefix-tree control generators: inside `primal/cycle14_quorum/forge14a_*.py`, `primal/cycle15_quorum/forge15a_*.py`, `synth/cycle15_quorum/audit_cycle15_frontier.py`.
Matrices / linear codes:
- `primal/cycle11_quorum/forge11b_*.json`, `forge11c_*.json`, `forge11d_*.json`; `cycle12_quorum/forge12b_*.json` (17 bosses); `cycle13_quorum/forge13b_*.json` (16 bosses + (S,R_1,R_2,PD) triples) — GL_d(F_7) adversaries for fidelity bounds.
- `primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json` — 14 edge-free linear codes with H, M, N (incl. crown [10,6]_7 and [12,7]_7, up to [25,15]_7), Z(M) statistics.
- `primal/cycle15_quorum/forge15b_gm_extremizer_and_cube_forge.json` — record ϑ'(G_M) matrices d=3..6 with dual data. `primal/cycle16_quorum/forge16b_*.json` — 14 matrices d=4..7 with k-step towers.
Engines:
- Field X-ray (U_1, Y_2, Y_3, Q_y, wave equations, norms): `primal/cycle11_quorum/forge11a_*.py`; independent re-implementation `synth/cycle11_quorum/audit_cycle11_frontier.py`.
- Posterior/sign-cube/chiral/visible-partner measures: `primal/cycle12_quorum/forge12a_*.py`.
- Gibbs split, Helly triangles, Hall matching, pointed heat flow: `primal/cycle13_quorum/forge13a_*.py`.
- 3-word B_3×S_3 SDP on C_7^{⊠3} with own Peter–Weyl block-diagonalisation; raw 343×343 / lifted 685×685 PSD checks of the Level-2 witness: `synth/cycle13_quorum/audit_cycle13_frontier.py` (witness data lives in frontier/cycle13_quorum and `dual/cycle4_upper/exception_free_certificates.json`).
- B_d-orbit LP for ϑ'(C_7^d) with minimum-distance constraint (d ≤ 8): `synth/cycle14_quorum/minute1_cycle14_reality_check.py`.
- CLARABEL LMI evaluator of the Lovász entropy Φ_Lov(p): `primal/cycle14_quorum/forge14a_*.py` part C.
- Schrijver ϑ' on Cayley graphs Cay(F_7^d, S_M) by FFT cutting planes, symmetry-reduced to d=6: `primal/cycle15_quorum/forge15b_*.py`; unreduced 7^6 checker `synth/cycle15_quorum/audit_cycle15_primal.py`; GL_2/GL_3(F_7) exhaustive orbit enumerators and 1-mode-homomorphism search: `synth/cycle14_quorum/audit_cycle14_dual.py`, `synth/cycle15_quorum/audit_cycle15_dual.py`.
- k-step additive-parallelogram pruning Z_{u_1..u_k}(M) and exact 3-AP sums up to 7^7: `primal/cycle16_quorum/forge16b_*.py`, `synth/cycle16_quorum/audit_cycle16_dual.py`.
- Y_2 moments / parity channels / 3-AP: `primal/cycle16_quorum/forge16a_*.py`; zero-FFT version `synth/cycle16_quorum/audit_cycle16_frontier.py`.
- Ghost model scripts: `synth/cycle11_quorum/minute1_kill_check.py` (4-atom model), `synth/cycle12_quorum/minute1_cycle12_kill_check.py`, `synth/cycle13_quorum/minute1_cycle13_reality_check.py` (G1-PT), `synth/cycle15_quorum/minute1_cycle15_reality_check.py`, `synth/cycle16_quorum/minute1_cycle16_reality_check.py`.
Receipts: every `*_out.json` / `cycle1X_primal_summary.json` is a pass/fail receipt with max errors; all report ALL_PASS.


---

<!-- ===== BEGIN E_cycles17-23 ===== -->

# Part E — Stage 26 cycles 17–23 (integration / primal / synth) + three integration summary documents

(Working notes appended as read; final sections 1–8 at the end of this file. All paths relative to
`research/05_exact_theta_stages/stage26_theta_c7/`.)

## E.0 What the three integration top-level summary documents claim (for cross-checking by the lead)

### integration/STANDING_RESEARCH_PROMPT.md (8 KB) — a prompt, not a results file
- Goal text: identify Θ(C7) by a characterization independent of the capacity; keep both Θ=ϑ and Θ<ϑ live.
- Asserts as facts (about EARLIER cycles, to be checked by other sub-readers):
  - "exact weighted packing law" at weight a=9/16 with fractional target 56/17; a "rational pair array that reaches
    the target within a constant factor in every dimension"; "explicit local distributions that pass
    subexponentially many literal conditionings"; "three-use quiet packing"; "randomly shifted high-rate construction".
  - Six-plus-one wrap: "existing systematic seven-coordinate packing" vs a "3904-message target" (cycle3_wrappers).
  - "exact collision-energy minimum" and "two-component square landscape" as controls.
  - "The unconditional physical Lean theorem now reaches 3.258840750512030026069398059684 on the repository's
    capacity definition." Follow-on goal (NOT claimed complete): "full physical Lean certificate for the latest
    700-coordinate packing at 3.258840750758974434095161047464".
  - Points to CYCLE5_BLACKBOARD.md as the "Live expert blackboard" — i.e. this prompt was frozen at cycle 5 (Dec 10)
    and never updated for cycles 6–23.
- Active Codex goal (Dec 10, 2026): determine Θ(C7); complete only with achievability + matching all-power converse.

### integration/HISTORY_HANDOFF.md (9 KB) — "C7 lab historical review", base rev 148ebd4 (Stage 26 cycle 2 rev 5)
- Scope statement: reviewed 163 (later 164) commit SUBJECTS Nov 27–Dec 10 2026, directory index, chronicle, "headings
  and outcome extracts" of primary reports — it says itself it is "campaign-level coverage", did not rerun solvers
  or audit every Lean certificate. (So it is itself a summary-of-summaries.)
- Claims per era (verbatim-level):
  - Foundations/Waves 1–25: α(C7^1,2,3)=3,10,33; lower bound raised via dims 220, 620, 660, 330; "continuous torus
    equivalence, exact complement-product capacity 7 and copositive collapse".
  - Stages 1–6, Upper Attack gens 1–24, New Math 1–38: Fourier conservation identifies active/kernel modes; asymptotic
    spectrum desk derived "the conditional complement window"; core Lean library proves "the exact linear capacity of
    the complement"; Gen24 review corrected a claim about non-tracial NPA.
  - Stages 7–9: Stage 9 gave the repo's nonlinear lower bound via "four-state signature calculus", 20-dim input,
    40-,75-,55-dim components at total power 340; numerator 3258840066218353/10^15.
  - Stages 10–13: "the necessity of a tensorization argument recurred"; G310 and G28 screens concern only their
    prescribed symmetry classes.
  - Stages 14–19: Stage 16 "discrete Fourier projection concentrating energy in the wrong kernel shells"; Stage 18
    unconjugated cubic quantities; "A finite-dimensional topology improvement alone does not pass to capacity".
  - Stages 20–23: 8-dim complement base amplified at dim 6144; Cay(41) counterexamples; "Stage 23 theorem exhibits a
    feasible certificate at theta for every power d≥4 of its specified two-/three-point relaxation"
    (Stage23C2.lean:34335).
  - Stage 24: chiral permutation quotients, sliver lattices, asymmetric substitutions, ternary hard-core annihilation,
    shear packing, genus-two MacWilliams, exact saturation witnesses.
  - Stage 25 cycles 1–9: basis exchange, tilted caps, fixed-degree sparse contraction, shared hole set Z(M); "Twisted
    optimal C5 crystals defeat proposed universal energy and single-spike inequalities"; "The strongest linear
    deductions still require a nonlinear bridge".
  - Stage 26 cycles 1–2: cycle 1 bounded AVERAGE hole density for uniform matrices; contraction per fixed sparsity
    degree; "A block diagonal family still has hole density tending to one".
- Five "corrections that matter":
  1. `OpenQuestion_ExactValue` at ShannonC7/Main.lean:609 is vacuous ("exists c equal to capacity", proved by rfl).
     Sandwich at line 183 uses the d=340 witness. "The opening of RESULTS.md still displays a superseded
     dimension-660 lower bound."
  2. Diagonal in C7 ⊠ complement: any sound strong-product-submultiplicative functional beating ϑ at C7 must EXCEED ϑ
     at the complement; the √5 upper window endpoint additionally needs co-homomorphism monotonicity + tight C5
     calibration (Gen24). A graph-specific proof needs no such calibration.
  3. Rev 5 co-normal target axioms imply integer price of complement-squared ≥ ceil(49/11)=5; "equals 5" needs an
     extra comparison of C5² to S5. Necessary obstruction: Θ(S11)≤11, ϑ(S11)≥ϑ(C7)², all-field fractional Haemers
     ≥ 49/4.
  4. "A fixed finite-state nonnegative integer transfer matrix cannot realize the non-Perron target theta" (can
     improve lower bounds below ϑ; growing state spaces could approach it). [FRONTIER-RELEVANT: this is an early
     statement of the Galois/Perron obstruction — ϑ(C7) has a positive conjugate ≈1.2741 that is not smaller in
     modulus in the right sense... the doc only says "non-Perron".]
  5. v2 manuscript literature table compares d=340 with Tandon, Buys–Polak–Zuiddam, Gao, Itty et al., Polak–Schrijver;
     a Dec 10 priority ranking needs a separate review.
- "Next handoff": predecessor pushed 09bb3ac; both predecessor audit scripts passed on replay. Invention session
  used: Theorem W9.2 (min number of heptagon coords for a twin-free diameter-two catalyst: induced pentagon first
  fits in 3 coords, complementary heptagon in 4) [upper_attack_v6/gen3/wild/gen3_phase_d.md]; Stage 21 nonextendable
  near-max suffix sets [stage21/cycle1/wedge_c_c1.md]; Stage 18 physical catalyst automata
  [stage18/round4/trellis_r4b.md]; new cyclic gluing identity [dual/cycle3_box_gluing/README.md]; encoder test
  [primal/cycle3_trellis/VARIABLE_GAINS.md].

### integration/RESEARCH_DECISION.md (34 KB) — layered: a Dec 11 "Cycle 23" header on top of the Dec 10 text
Top block (Dec 11, cycle 23; written in all-caps promotional style):
- Interval: 3.258840754746108517194270523056 < Θ(C7) ≤ ϑ ≈ 3.317667207394095.
- Thm P23-1: d=700 code; beats cycle 22 (3.258840754442020491218970862801) by +3.04088e-10; +3.98713e-09 past Dec 10
  (3.258840750758974434095161047464); 1,921 C++ moves; 567 bank factors, 47,208 points; verified "zero shared code"
  over 258,639,591 side pairs + 242,011,000 terminal pairs = 500,650,591 pairs, 0 conflicts; donors ahmed 312ee77f,
  sparks 708730d9; 360-digit M_C23; bracket p^700 < 10^21000 M < (p+1)^700.
- Thm D23-1: "zero-SDP" C7^6 ≤ 1333.50758162 < 1333.51197736 = ϑ^6 (6th root ≤ 3.3176654); C7^5 ≤ 401.93048065.
  [These are FINITE-POWER bounds on α(C7^n), n=5,6 — they are below ϑ^n but far above the true α; not capacity bounds.]
- Thm D23-2..3: C7^2 ≤ 10.61469381 (true α=10); "H_7 ≤ 10.60879441", "H_7^{⊠2} ≤ 121.09246765 < C7^4 bound
  121.099012"; ϑ(H_40) ≤ 9.95577301 < ϑ7²−1; "Product-Fiber 110.536932".
- Thm U23-1..3: exact α(H_7 ⊠ C_7)=30 (vs α(C7^3)=33), α(H_7^{⊠2}) ≥ 84 > 81; H_7 ≤ 10.780574 < (53/16)²;
  "zero escape across all standard and Cycle 22/23 non-Cayley codes".
- Thm P23-2..3: non-Cayley windows d=6: 1,098 > 1,029; d=7: 3,620 > 3,087; 36 synthesized 367-crystals.
- Next options 24-A/B/C "Paused cleanly for user direction". Links FORENSIC_RECOVERY_AUDIT.md and CORE_THEORY_MAP.md
  (Rev 60) (other reader's partition).
Lower layers (Dec 10 checkpoint 2a748f6 and earlier; what it claims about cycles 2–5):
- Dec 10 700-coordinate code 3.258840750758974434095161047464; "standalone axiom-free Lean replay checks the strict
  root bracket and comparison with previous mass"; the earlier 3.258840750512030026069398059684 endpoint "passed a
  full physical Lean proof on the repository capacity definition".
- Cycle 5 decision: rational weighted packing; at weight 9/16 asymptotic integer rate is exactly min(Θ(C7), 56/17);
  three uses settled exactly at 9/16: 26-word witness, exhaustive exclusion of 27; explicit positive pair array
  reaches target within constant factor 238/243 in every dimension even after every translated load inequality;
  subexponential local conditioning still allows the fractional rate.
- Cycle 3: processor/XOR model — if a physical letter reads ≤3 linear parities and ≤11% of coordinates exceed this
  rank, rate < 3.25884 in every dimension; square packings have two path components; opposite-orientation adjacent
  ten-word sections force ≤32 words in three coordinates (33 unrestricted), 32-word witness attains it;
  α(H ⊠ C7^{⊠2}) ≤ 54 for every finite H with ϑ(H) ≤ 5 (synth/mixed54) — "rules out a regular five-state
  eleven-transition mechanism"; seven-bag square atlas loss ≥ 3/8; collision energy = 1/α(C7^n) by Motzkin–Straus;
  wrappers: 3 trits + check = 16 msgs, 6 + check = 128; fixed seven-way sum caps 3361 → 3097; 3904-word threshold
  unreachable with two sums at distance 1 or 2; min check symbols per trit → log2/logΘ; minimum peak collision
  energy between two square phases exactly 1/9 (ground 1/10), 240,100 opposite pairs.
- Mixed700 lineage: Ahmed (Dec 4) certificate already exceeded d=340; Ahmed + Sparks X002 share LVfa terminal layout;
  min-cut row selection; 45-word factor; six appended rows; 433 physical families, 204,579,724 side-row pairs,
  242,011,000 terminal pairs; gain over Ahmed ≈1.4010e-9; "Global priority has not been established."
- Lean: Lean 4.32.2; shared-book endpoint 3.258840750499006377651695167198 fully proved; repo theorems
  `ShannonC7.mixed700_lower`, `ShannonC7.mixed700_role_seven_lower` at 3.258840750499041103495688991451;
  later witnesses only CONDITIONAL on 87 physical token specifications.
- Section B (Fourier route): identity 1 + D_act = ϑ(C7)^n / M for independent code of size M (weighted active-cone
  defect); D_act→0 is NOT implied by near-ϑ rate (subsampling by e^{-√n} forces D_act ≥ e^{√n}−1); {0,3} has centered
  third moment in (−0.111,−0.110); two 9-word codes in C7^3 with identical difference counts/additive energy but
  projected quartic differing by >1.14; all 980 labelled maximizers of the square (3 symmetry classes) have positive
  centered third moment, as does the 33-word cube — "sign conjecture for record maximizers open"; record-maximizer
  marginal inequalities p_i+p_{i+1} ≤ 1/r_n, p_i ≥ 1−3/r_n; Parseval bound (7/(2 r_n))^b − 1 on clique-cube-weighted
  Fourier mass; Stage 22 dimension-4 pair/triple witness is feasible for Boolean four-site consistency at the
  Lovász objective, tensor-extends to all n≡0 mod 4 (7,515,130 face incidences) → that relaxation can't give a
  uniform improvement; 588 of 980 square maximizers avoid the anchored motif; keyed selection: near-rate sequences
  can be made exactly uniform on all ≤b(n)=o(n) coordinate sets — "low-support calculations can be eliminated ...
  surviving signed extensive terms require a separate mechanism". [FRONTIER: this is an early form of the
  Fourier-shell "dilution" closure.]
- Section A (structural/linear): direct-sum moments kill the 15 M2^3 vs M6 ratio (0.01440017, 0.00253986 at 8
  copies); any mixture of the 18 Stage-25 blocks + two Stage-26 trap blocks with arbitrary extra parity columns
  gives edge-free LINEAR code of rate ≤ 3.2352395894; Hellinger affinity ≥ 7^{-s} at rank distance s from a signed
  permutation; universal exponent ≤ 0.08314093.
- Section C: F_7[z]/(z³−2) nine-twist basis admits at most 172 compatible representatives (target 277; Lovász number
  of Cayley graph ≤ 9751/13); scalar-twist-only cap 280 in every basis; radial kernel can't beat 280.
- Invention track: commuting Hall transports — pentagon-square passes, every max heptagon-square code fails, best
  cyclic coverage 45 of 49; multiplicative (45/49)^t; cyclic gluing identity; amortized loss criterion "would imply
  Θ(C7) ≤ √11" — "The criterion is open"; switched pentagon code with no rounded abelian labelling in any power;
  positive-slack holonomy: odd cycles in loop permutation lower-bound gluing loss, accounts for the full loss of 4 in
  a projection of the 33-word cube; fifteen passive completions of the 367-word seed have exact internal capacity 367.
- NOTE: RESEARCH_DECISION.md has NO layer for cycles 6–22; it jumps from the Dec 10 (cycle 5) checkpoint to the
  cycle 23 header. Everything between is only in the per-cycle blackboards.

## E.1 Working notes per cycle

### Cycle 17 (integration/CYCLE17_QUORUM_BLACKBOARD.md; primal/cycle17_quorum/; synth/cycle17_quorum/)
Certified corridor quoted: Lean 3.258840066218353 ≤ Θ ≤ ϑ=3.3176672073940954; "external uncertified" 3.2588407507589744.
Blackboard (plan, "locked 5/5", boards #269–#273):
- Kill K17-1 (3-line tensor-power blowup): for ANY finite independent C0 of any rate, X=Y2(C0)/μ2 nonconstant ⇒
  r2=E X²>1, r6>r2³ (strict Hölder); tensor powers keep rate but m2(C)=r2^k−1 blows up and m6/(15 m2³)→∞. So no
  universal upper bound on second/sixth moments of the 1-point field Y2 can exist ("non-tensor-stable functionals
  are dead"). Part (b) "Mirror-Atom": even bounded Y2∈[0,2] with white-noise variance 0.775769^n forces
  m6 ≥ 2·0.473952^n > 15 m2³. Status: stated proof on blackboard; synth preflight "proved 3-line K17-1".
- Kill K17-2: circulant-symmetric 3-tensor Christandl–Vrana–Zuiddam quantum functionals F_θ on clique-supported
  C5/C7 3-tensors give 7 on C7 (5 on C5) at θ=(1/3,1/3,1/3) and 5 at (0,0,1) — trivial. [FRONTIER: asymptotic-spectrum
  / quantum functionals tried here at "minute 1"; only the circulant-balanced clique tensor was tested.]
- Blueprint 17-A (linear codes only): sumset–energy identity |S_M|/7^d ≥ 1/F_q3(M), S_M=B1+M^T B1,
  F_q3(M)=Σ_ξ Π_j q3(ξ_j) q3((Mξ)_j), q3(r)=((1+2cos(2πr/7))/3)²; E(B1,M^T B1)=9^{2d}/7^d·F_q3. m3/d =
  (2R_ϑ−1)/(1−R_ϑ)=0.6061939061; ρ_crit(k) ladder (k=3: 0.787453 "pierces Stage 25's 7/9"). Three regimes;
  Regime III (subexponential middle window) flagged as NOT closed.
- Blueprint 17-B2: tensor-invariant Φ_q3(C)=(7^n E(C,B1)/(|C|²3^{2n}))^{1/n}; disjoint hypercube packing
  A(C)=C+{0,1}^n with density (2R/7)^n=0.947905^n at R=ϑ; "Galois-doubling 3-AP multiplier"
  (1+ω^{-ξ})²(1+ω^{2ξ}) = 8, +4.04891734, −0.69202147, −0.35689587 (real, in Q(cos 2π/7)).
- Blueprint 17-B3 **[FRONTIER — direct ancestor of the Galois obstruction]**: Y_Lov(x)=P_x(t1)=Σ c_k(x) t1^k,
  c_k(x)=#codewords at ℓ∞-distance ≤1 and Hamming distance k from x, t1=1/(2cos(π/7))=0.55495813 root of
  t³−2t²−t+1; Φ_Lov(C)=(E[(Y_Lov/μ)²])^{1/n} ∈ [1, ϑ/R]. Subcube-Kraft: P_x(1/2) ≤ 1 for all x, all C (each sign-cube
  x+s{0,1}^n is a clique). "C7-vs-C5 Galois non-flatness theorem": on C5, t1=1/φ has NEGATIVE conjugate −φ and
  P_x(t1)≡1 is attained by optimal C5^{2m} codes; on C7 the conjugate t3=1/(2cos(3π/7))=+2.24697960 is POSITIVE, so
  P_x(t1)=1 for x∉C would force P_x(t3)=1, impossible since c_k≥0 ⇒ P_x(t3) ≥ (t3/t1)P_x(t1)=4.0489>1. Norm bound
  |P_x(t1)−1||P_x(t2)−1||P_x(t3)−1| ≥ 1. The integrator itself posed the falsification gate: can P_x(t1)=1+O(e^{-εn})?
Primal (forge17a/b; verify 4/4):
- forge17a: greedy binary β-expansion of 1 in base 1/t1 gives c_k∈{0,1} with P(1/2)<7/8 and 0<1−P(t1)<t1^n → the
  1-point Subcube-Kraft + Liouville-norm route does NOT force a gap ("seals U-B2b"). Real code
  AdvQ1_MaxY2Y3sq_Quiet_d5_M320 already hits the unit-norm Liouville floor (min|Y_Lov−1|=0.00206).
  Table of 17 codes: Φ_Lov=1.00000 exactly on C5 controls (I5, I5², non-product prefix tree); on C7 codes
  1.00113 (EF53) … 1.0146; TOL_Rand 1.0508.
- forge17b: 875 SA evals over irreducible L0(M)=1 matrices d=4,5,6: none beat block-diagonal EF53^{⊕k}
  (|S|^{1/d}=41^{1/2}=6.4031); best irreducible d=4 |Z|=434 (6.6596), d=5 |Z|=2,310 (6.7960), d=6 rank-1 chain
  |Z|=32,168 (6.6371). Peak ϑ'(G_M) over 5 d=4 bosses 5.216755 (target <6.113225). Cauchy–Schwarz product
  (|S|/7^d)F_q3 ∈ [1.206,1.866]. Numerical/SA — not exhaustive.
Synth (15/15 "ALL_PASS", mpmath iv(55), 1.188 s):
- Exact rationals: Σq3=7/3, F_q3(I1)=133/81, EF53 F_q3=9653/6561=1.471270, w_dual=[9,4,1,0,0,1,4]/19.
- "Regime III is genuinely non-empty" via M_d=EF53^{⊕⌊√d⌋}⊕M_dense (so the 3-regime dichotomy does NOT close).
- New "GL_4(F_7) Schrijver record" max ϑ'(G_M) found = 5.40465268 (−11.59% below 6.11322529) — a search record, not
  an exhaustive max. Reducible GL3_minS229⊕[2] has |S|=1,603<1,681. "141/141 cumulative strict 4-pair kills".
- Thm F17-NL-Fiber-Fq3-HoleIntersection: fiber version of F_q3 for arbitrary nonlinear C, exactly
  tensor-multiplicative (1.75→3.0625). Unit cubic x³−3x²−4x−1=0 for the {0,1}-cube 3-AP multipliers.
- Thm F17-YLov-Galois-Subcube-Beta-Seal: closed form 1 = t1 + Σ_{j≥1} t1^{2j}; explicit pairwise-disjoint subcube
  set with P_x(1/2)<5/6 and 1−P_x(t1)=t1^{2m}/A2 (2.6231e-11 at n=40) — "permanently sealing ALL 1-point
  Subcube-Kraft / Width-4 N4 extensions".
- Thm F10-Galois-Act k=6: ρ_6 ≤ 0.77776180 < (ϑ/7)^{1/3}=0.77967138 via 84-orbit rational primal witness.
- Honest line: "global unrestricted corridor has not yet moved"; max_rate 3.223710.
- Forensic catch: pigeonhole fill ratio differs between swap-smoothed and greedy TOL_Filt (205.1% vs 78.1%).
- Options 18-A (GL_4 block seal + irreducible Regime III) / 18-B (nonlinear hole-intersection dichotomy).

### Cycle 18 (integration/CYCLE18_QUORUM_BLACKBOARD.md; primal/cycle18_quorum/; synth/cycle18_quorum/)
"Strict anti-sprawl" cycle: only all-d / all-n statements allowed. Corridor unchanged.
Blackboard "historical seals enforced" (its own list, citing CORE_THEORY_MAP §2.1 #1–#33): slice rank, partition rank,
projective rank ξ_f, oblique ξ_f^obl, weakly-fitting tensors, oriented Haemers "ALL collapse at ≥3.5" [FRONTIER:
rank-type functionals]; single-word PSD/Delsarte/MacWilliams recover Lovász exactly; continuous-torus Cohn–Elkies LP
(Thm F14-ContCE-Seal), fixed-k Helly-2 SDPs (K14-1), 1-point Galois-norm+Subcube-Kraft; von Neumann types, semiring
envelopes, SEP/LOCC/PPT/DPS_k, DSW/Υ/Rains/α_qc, Clifford/quaternion/octonion/Grassmann/containers.
Primal reality check: linear codes ≤3.2141; all finite-power lifts d≤7, convex Meyer windows, degree-2 varieties,
d=4 min-cut gluing (≤108), 3D shifted columns (≤33) are below 3.25884075.
Minute-0/1 kills (blackboard, then certified by synth preflight):
- K18-1/K18-B1: fiber-F_q3 + hole-intersection + raw hypercube-packing 3-AP — killed because the leaf-twisted C5 code
  C5_G1PT already hits exact 100.00% hole-intersection fill at β=0.25<β_max(C5)=0.267513, law |I(z)|=5^{(1−2β)n}; C5
  has STRONGER 3-AP depletion than C7. (Fails gate G1.)
- K18-2/K18-A1/A2: weighted 3-fold Fourier Hölder / 2-factor Cauchy–Schwarz give min RHS/LHS=1.000000 (Lovász
  tautology); {0,1}-cube CS 1.1144^d>0.6569^d; half-cube packing 0.8074, Lovász-half-cube 0.6530>0.6062; slice rank
  degree 6d>5.212d; Galois 2Q,3Q collide on EF53.
- K18-B2: torus perimeter is a 2-pt quadratic (≤ϑ); Loomis–Whitney saturated by {0,2,4}^n at R=3.0; Haemers over
  Z/6Z or F_p[ε]/(ε²) collapses by CRT to minrank_{F_p} ≥ 3.5; BSG/PFR on C or A(C): doubling 2.11^n, 1.055^n.
- K18-B1-Final: order-3 "Galois triangle" 1+2+4≡0 mod 7 signed kernel on A(C): explicit independent n=2 triangle
  T2={(0,0),(1,4),(3,5)}; c1+2c2+4c3 hits 49/49 residues; orbit {±ξ,±2ξ,±4ξ} always has 6 elements (−1∉{1,2,4}) ⇒
  zero expectation under Hermitian random-phase noise. NOTE: the kill is against an UNCORRELATED white-noise model —
  cycle 19 blackboard explicitly says this is not a kill for true {0,1} indicators and reopens it.
- K18-A3: reweighting supported inside A2(M)={p̂0>0} gives exactly zero gain (A2/p0=1.0000) on hardest irreducible
  bosses (C17_GL4, C14_Crown, C17_RegimeIII, d=5 C15_SkewCirc) ⇒ any universal witness must put Fourier mass outside
  A2(M); Schrijver ϑ' strictly stronger than Lovász there (5.4047 vs 5.7036).
- K18-A4: on UT staircases UT_k(EF53) single-block lifting collapses (FULL/p0=1.1722).
Target theorem 18-A1 (never proved): ∃ε>0, ∀d, ∀M∈GL_d(F_7) with L0(M)=1 a Schrijver witness with
Σp ≥ ((7/ϑ)²(1+ε))^d = (4.451747(1+ε))^d — would give Θ_lin(C7)<ϑ(C7) (LINEAR codes only) and close "NL-1".
Primal (forge18a/b; verify 4/4):
- K18-A6: the SECOND term of the integrator's "Block-Triangular Lifting Lemma" (blackboard #288 L48) is FALSE:
  counterexample M=UT(2I_2,[[1,0],[1,0]],EF53), d=4: ϑ(G_M)=5.216754752741 (Schrijver 5.13494214), violating the
  claim by exactly the factor ϑ(C7-complement)=2.10991626. Reason: M^{-1} stays upper-triangular; M^T breaks L0=1.
  Only first term ϑ(Ḡ_M) ≥ 4.451747^{d1} ϑ(Ḡ_{M2}) holds.
- Closed-form family M_n=UT(2I_n,[1_n,0_n],EF53), d=n+2: ϑ(G_{M_n}) = min(F0^n·ϑ(C̄7), 7), verified n=0..4 to 1e-14
  (F0=1.572417); for n≥3 a hyperplane clique {x_{d-1}=0} caps at 7. (Verified numerically for n≤4; "all-d" is by the
  clique argument.)
- Table of 12 matrices with Lovász/Schrijver values (see report).
Synth (15/15, 10.133 s):
- **Main structural finding ("UT_k staircase barrier / phantom inflation")**: on upper-triangular EF53 staircases the
  per-dimension Schrijver value RISES toward F0=1.572417: d=2 1.452555; d=3 1.491458 (exact ϑ'=ϑ=ϑ(C7)=3.31766721);
  d=4 1.511298 (exact 5.21675475, closed-form witness f4 = X_Lov(x1)X_Lov(2x1+x2)X_Lov(2x2)); d=5 ≥1.521068
  (Schrijver ≥8.142226); d=6 ≥1.526832 (Schrijver ≥12.669145), while the true m3 ≤ d/2. Conclusion stated:
  single-basis Cayley relaxations ϑ(G_M), ϑ'(G_M) CANNOT close Θ_lin(C7)<ϑ(C7). Tier: exact for d≤4 (zero-LP iv(75)),
  certified lower bounds d=5,6; the limit → F0 is extrapolated, not proved.
- K18-A6 confirmed by three tracks; Dual report patched. Advice: record only the valid first term in CORE_THEORY_MAP.
- Options offered: 19-A (multi-basis gauge selection + projected-cube m3 subadditivity m3(UT(M1,B,M2)) ≤ m3(M1)+m3(M2)
  — a stated TARGET, unproved) and 19-B (non-conic W32.3 spectral functional with Φ(C̄7)∈(2.109916,√5], or d≥8 Keller
  / non-convex torus packing). Neither 19-A item was executed: cycle 19 changed regime entirely ("recovery").

### Cycle 19 "Recovery" (integration/cycle19_recovery/CYCLE19_RECOVERY_BLACKBOARD.md)
Regime change: after a "Forensic Recovery Audit" (other reader's partition) the lab adopted an "anti-corruption
constitution": no minute-1 kill gates, no micro caps; Class A (airtight all-n theorems) vs Class B/C (reopened).
Lower corridor now quoted with the Dec 10 value 3.258840750758974434 in brackets. Blackboard = four "bridges", mostly a
re-reading of cycle 3–5 material ("Astra6.2"):
- Bridge 1 (U-R1): disjoint-box gluing identity α(C7^m ⊠ H) = 2^{-m} max_Y(Σ_s|Y_s| − Σ_x d_m(J_x)); thresholds:
  m=2, D_n := 49 − 4A_{n+2}/A_n: Lovász alone gives liminf avg D_{2j} ≥ 4.745321; beating ϑ needs > 49−4ϑ² = 4.972337;
  ≥5 would give Θ ≤ √11=3.316625. Pointwise D_3 ≤ 149/33=4.515<5 (367 words) so target must be amortized. m=1:
  need amortized D/a > 7−2ϑ = 0.3646655. Slack holonomy: #odd cycles of loop permutation ≤ D(Y). Routing energy Γ:
  D(Y) ≥ aΓ. The blackboard headline "ALREADY CROSSED ϑ(C7)": on full maximum square bags (a=10, no dummies)
  ‖V‖2<5/8 ⇒ D_t/10^t ≥ 3/8 ⇒ F_t ≤ (53/16)·10^t = 3.3125·10^t. **CAUTION**: RESEARCH_DECISION.md (cycle 3 layer)
  says of the same result "Both estimates apply to the specified atlases. A universal proof would have to control
  optimizers outside them." The cycle-19 blackboard wording drops this scope restriction.
  Commuting-transport obstruction: complete commuting Hall matchings iff rounded abelian characters; (45/49)^t vs
  100% on C5; any near-ϑ code with complete commuting transports has a non-identity shift with ≥
  log(7/(2ϑ))/log(3/2)=13.1919% exact integral coordinates. Separator counts: at rate ≥3.25884 all but e^{-0.0008n}
  codewords have ≥e^{0.0005n} partners with ≤n/200 separating coords. Handedness: 980 optimal 10-word packings =
  two 490 components, barrier 1/9, 33→32. **COP(α) interpolation [FRONTIER: possible spectral-point family]**:
  Θ_COP(α)(C7) := lim (min_μ μ^T L_α^{⊗n} μ)^{-1/n}, L_α(0)=1, L_α(±1)=α, else 0; "Stage18UB.lean ALREADY proved
  Θ ≤ Θ_COP(α) ≤ ϑ for all α∈(u1,1]"; α=1 is Motzkin–Straus (=Θ), α=u1=0.554958 is Lovász; at α=0.75 "14.7×
  (0.05641) headroom below ϑ" for IID uniform (2.8000) and log-Gaussian fields (2.8902) (i.e. test distributions do
  not reach ϑ; no bound proved).
- Bridge 2 (U-R2/U-R3): Thm G78(c) (Gen24/25): 4-triple equalized distribution with η_eq = −0.094412713344 on C7 vs
  +cos(2π/5)=+0.309016994375 on C5; "Alg 2a" coordinate-anisotropic weights; proposals: nonlinear lift via bispectrum;
  coupled multi-observer Subcube-Kraft (x, x+e) to break the cycle-17 1-point seal; idempotent phase lock
  1_C²=1_C for the 1+2+4 triangle; untruncated launchpads: **Las_3^+ (exact 10 on C7², ≤34.1899 on C7³), Las_2+SA_3/4
  "testing if higher-order cuts break the Las_1.5 (3/7)^d cliff" [FRONTIER: Lasserre]**, Viennot P4+ (Stage 18,
  submultiplicative via 35/36-nonnegative 6×6 Ursell matrix), Stage 23 Thm D2-NONPSD-QV (non-PSD quantized potential
  "strictly beat ϑ(C_n) for EVERY odd n≥5 and was NEVER tested for tensorization because stage24_direct/ was
  abandoned empty").
- Bridge 3 (L-R1): the physical 700-D engine; counts (z,e,o,b) per 5-D factor, row counts J=Πs_i,
  Q=Πs_i−Πu_i+½(Πv_i−Πt_i); proposed mutations: contact-graph unit slides, non-isomorphic 367-crystals from
  /mnt/nvme2tb/shannon_exact_attack/discovery_v4, CORE_5D_MAX_THETA.json, H_19 (g10a) (ϑ^{1/10}=3.259844).
- Bridge 4 (L-R2): d=8 Mackey/BHMN non-face-sharing Keller packing on (R/3.5Z)^8; needs ≥12,870 words in C7^8;
  non-convex/torus-wrapped cut-and-project windows (integrator notes Brunn–Minkowski holds for all measurable sets in
  R^m; only torus wrap or forbidden-set-only avoidance escapes).

Cycle 19 primal (primal/cycle19_recovery/CYCLE19_PRIMAL_REPORT.md; verify 5/5):
- Thm P19-1: d=700 physical code, 700th root 3.258840751649079136146013404706 (+8.90105e-10 over cycle 5;
  dM/M=+1.911948e-07). Drafts: (1) Aut(C7^5) sweep (64,538,880 automorphisms × 26 non-isomorphic 367-crystals) →
  3.258840750759006756877439661378; (2) capped soft-blocker cascade → ...750763135733896089345359; (3) unlimited
  soft-blocker multi-row eviction cascade (620 moves, 34 retired rows; 9 of 10 books improved). Frozen in
  joint_physical_c19.json (SHA-256 ad54cb90…, 82 bank factors, 8,856 points), verified by UNMODIFIED
  primal/cycle5_physical/verify.py over 205,294,966 side pairs, 0 conflicts; exact bracket p^700<10^21000·M<(p+1)^700.
  Needs pinned external donor repos (ahmed 312ee77f…, sparks 708730d9…) for the full replay.
- Thm P19-2: explicit 256-clique in Keller graph G_{8,2} (Mackey-type; 4+4 pair-parity ansatz, CaDiCaL 0.72 s;
  32,640 pairs, 0 overlaps, 0 twin pairs). Lifted Mackey tiling to C7^8 by floor map: best 6,305 words (rate
  2.985112) vs 3^8=6,561 for the face-sharing control. Diagnosis: "odd-modulus boundary shear" (7≡3 mod 4 → one
  giant wrap-around conflict component). So Keller-clipping FAILS; needs native period-7 (Z_14^8) construction.
  (The "first-ever" is first in this project; Mackey's clique is a known literature object.)
- Thm P19-3: compact-torus cut-and-project windows: 14/15 experiments have |W−W|/|W| < 2^m (e.g. Z_7^3: 3.30, 3.00,
  2.33) — but LINEAR projections φ(x)=Ax stay capped by the Cayley-quotient ratio (max rate 3.2141 at d=5, 3.1774 at
  d=6). "Breaking 3.25884 via compact-torus windows requires nonlinear phase maps."
Cycle 19 synth (synth/cycle19_recovery/CYCLE19_AUDIT_SYNTHESIS.md; 15/15):
- Confirms P19-1 incl. ALL 242,011,000 terminal-rectangle pairs with synth/cycle5_review/check_physical.py
  (independent referee) → "independently audited" tier. NOT Lean.
- Reports (dual/frontier results; primary files are in the other reader's partition):
  - Thm U19-1: exact 13-vertex chiral COP(α) ground state S13=R9⊔Q4; values 49/505, 1369/13921, d=1 7/22.
  - Thm U19-2: all 980 codes → 240,100 pairs; threshold α_crit^(2)=φ^{-1/2}=0.78615138 for the 2-D negative-definite
    subspace; unconditional continuous chiral barrier for α>0.93259328 (+2.7987% at 0.95).
  - Thm U19-3: "proved unconditionally for ALL n" stride-2 collision floor (1/M)Σ e2(r) ≥ (3ρ−7)/(7−ρ) = X_Lov(2) =
    0.80193774 at ρ=ϑ; "stride-2 monodromy 0% return on C7 vs 100% on C5".
  - Thm D19-1: global nonlinear G78(c) (η_eq=−0.09441271, q*=0.08626792); anisotropic 1-shell equipartition.
  - Thm D19-2: exact P4⊠P3^m MILP witnesses m=1..3 (C5: 0; C7: (1−t1)t1^{2m}); {0,1}-idempotent 1+2+4 phase lock.
  - Thm D19-3: "zero-SDP dipole NONPSD-QV": α(C7²)≤10.809494, **α(C7³)≤36.358303** (true 33; ϑ³=36.517…),
    "δ grew 0.243→0.289" from d=2 to 3 [finite-power bounds below ϑ^d — FRONTIER-relevant as a non-PSD certificate
    family whose gap to ϑ^d GROWS with d on d=2,3]; C5 control C5³·ϑ5 = 24.99503 < 25 (i.e. it does NOT over-kill C5…
    but note 24.995<25 means the bound on the C5 side dips below the true value 25?? — the synthesis prints
    "C_5^3*th5=24.99503<25" without comment; needs checking in dual primary file: if it is a claimed upper bound on
    α(C5^3·…)=25·… this would be a G1 violation. FLAG for the dual reader.)
  - "Shearer's 3-line theorem permanently closes Viennot P_n": 1/p1(Ḡ) ≥ χ̄_f(G) ≥ ϑ(G) (Class A) — polymer/Viennot
    route gives ≥ fractional clique cover, i.e. 3.5 for C7 (3.5 ≤ 5.791288 ≤ 5.794033 printed for C7).
  - **[FRONTIER: Lasserre]** "untruncated 54,538×54,538 Las_2 + 105,906 CLQ3/4 on C7³ stays at [33.90, 34.20] >
    33.1767 = 10ϑ(C7) (failing submultiplicativity without true degree-6 Las_3 blocks)". I.e. numerically
    Las_2(C7³)^{1/3} ∈ [3.2364, 3.2459]?? (33.90^{1/3}=3.2365, 34.20^{1/3}=3.2460) — both BELOW ϑ=3.3177 and BELOW
    the lower bound 3.2588?? No: α(C7³)=33 exactly, so a level-2 value ≈34 is just a finite bound; the statement is
    that Las_2(C7³) > Las_2(C7²)·ϑ = 10ϑ, i.e. level-2 is not submultiplicative from n=2 to n=3. Solver-level
    numerical bracket, not certified.
- Options 20-A/B/C.

### Cycle 20 (integration/cycle20_quorum/CYCLE20_QUORUM_BLACKBOARD.md Rev 2 incl. post-audit §4)
Watch-out matrix cites as Class A: Stage23C2 (⊗-closed conic collapse), Thm F1-B(b)++ (1-pt marginals), K14-1,
K17-1, G1-PT, new Thm D19-3 Shearer closure of Viennot; "C_5^3 ≤ 11.1781 < 5^{3/2}" quoted as a NON-SUBMULTIPLICATIVITY
/ G1 hazard of the pure P3^d-local NONPSD-QV (i.e. the cycle-19 NONPSD-QV functional over-kills C5 at odd power —
resolves my flag above: the cycle-19 dipole bound is NOT G1-safe as stated; cycle 20 recalibrates to
"C5^2 ≥ 5.000, C5^4 ≥ 25.000"). Stage 10 FINAL_REPORT L92 (KQC 4/7 cross-sheet blowup in circ7m 2); Stage15LB.lean
Thm L2-A (full-domain even quadratics). d=8 record threshold: M ≥ 12,721 (3.258840751649^8=12,720.53).
Bridge 1 = **"2-line all-d Lovász–Motzkin entrywise concavity theorem"** (integrator proof, on blackboard): for
α∈(u1,1], c1=(α^d−u1^d)/(1−u1^d), c2=1−c1: L_α^{(d)} ≥ c1 L_1^{(d)} + c2 L_{u1}^{(d)} entrywise (Jensen on t^{k/d}).
Consequence at d=2 on any 10-code-free face: p^T L_α p ≥ B9^Lov(α) := c1/9 + c2/ϑ² > E2*(α) = (1+α)²/(9(1+α)²+4) for
all α > 0.7046231550 ⇒ with U19-2, an "unconditional full-49-simplex continuous chiral minimax barrier" for
α∈(φ^{-1/2},1]. This is a statement about the TWO-coordinate COP(α) energy landscape (finite d=2; a 3-D penalty
B32^Lov(0.95)=0.030585>1/33). It is NOT an all-n capacity statement.
Post-audit §4 headline results:
- Thm P20-1: 3.258840751945613178021074547688 (+2.96534e-10 vs C19); 892 moves (657 exact 2-slot rectangle splits, 92
  hard-blocker slides, 143 soft cascades); joint_physical_c20.json SHA-256 3a5b5a5a4f907b7f…, 154 bank factors /
  15,130 pts; 208,041,878 side + 242,011,000 terminal = 450,052,878 pairs, 0 conflicts (independent
  synth/cycle5_review/check_physical.py).
- P20-2/3: native Z_14^8 lifts 10,000 & 12,111 words in C7^8 (need 12,721 — FAILS to beat record); non-Cayley
  region-switched torus window code 24 > 21 at d=3 (finite, tiny).
- Thm U20-1: certification of Bridge 1; 3-D opposite-handedness penalty for all α>0.927118.
- **Thm U20-2 "Exact Mixed Lovász–Motzkin Kernel Spectrum Ψ_{d,k}(C_q)"**: Ψ_{2,1}(C7)=7+ϑ(C7)=10.317667;
  Ψ_{3,2}(C7)=30+ϑ(C7)=33.317667 (err<1e-68 on all vertices; "closed-form P4-fiber KKT ground states"); C5:
  Ψ_{d,k}(C5)≡5^{d/2}. Integrator conjecture (untested at the time): Ψ_{d,d−1}(C7) = (α(C7^d)−3)+ϑ(C7).
  **[FRONTIER: this "α−3+ϑ" additive pattern is the same shape as the Step-19 gadget identity ϑ(G9)=1+ϑ(C7): one
  C7 fiber valued by ϑ, the rest by integer independence — values in Z+Zϑ ⊂ Q(cos 2π/7).]**
- Thm U20-3: 2-D optimal-weight multi-stride + knight-chiral collision theorem: 12.944272 on C5 with 0 slack on
  I5² and G1PT; 19.403420 on C7 with excess +24.9%→+60.3%→+129.0% on the 33-, 108-, 367-word codes.
- Thm D20-1: unique zero-diagonal cyclotomic kernel h_zd (−cos(π/7), +cos(2π/7)); "all-n full-Hamming non-edge
  concentration ≥ (0.387685)^n M²"; signed (3AP − Gal3) statistic: EF53=0.0000 vs +0.196..+0.700 on nonlinear codes.
- **Thm D20-2 (declared a new Class A seal)**: for every fixed r≥1, the periodic-torus multi-observer Subcube-Kraft
  excess ε_m^{(rD)}(C7) → 0 exponentially in m (proper colouring + 2t1>1 corner splitting; checked r=2, m=12,16,20).
  I.e. coupling any FIXED number r of periodic directions of Lovász observers cannot force a gap.
- Thm D20-3: NONPSD-QV: α(C7³) ≤ 36.356082; **α(C7⁴) ≤ 121.117372 < ϑ⁴ = 121.152193** (root 3.317429), G1 check
  "C5^4 ≥ 25.043691 ≥ 25.000". "Tensor-Amortization Dichotomy" (#311).
Cycle 20 primal report (primal/cycle20_recovery/CYCLE20_PRIMAL_REPORT.md; verify 5/5): as above; three new move
types (exact 2-slot rectangle splitting by blocker-signature classes — zero eviction cost; hard-blocker
slide-to-unblock; post-split soft cascade). Budgets hit caps (shared8 200*, shared9/H[9] 60*) — "still discovering
improving splits". Native Z_14: exact 100 in circ(14,3)^4 with 8 genuinely half-integer points; product lifts only
(10,000 = 100²; 12,111 = 367·33, rate 3.238900) — no genuinely 8-dim gain. Non-Cayley windows: d=3 24>21; d=4 84<98;
d=5 245<343 (i.e. FAIL at d=4,5). Diagnostics G78/Aniso/T_7 used as "spectral filters": 367-code has G78=+0.4130,
Aniso 0.04%, T_7=0/54.
Cycle 20 synth (synth/cycle20_recovery/CYCLE20_AUDIT_SYNTHESIS.md; 15/15; 3.248 s + replay):
- P20-1 independently replayed, 450,052,878 pairs, 0 conflicts, exact (dJ,dQ) on 10/10 books.
- U20-1: α_conc^(2)=0.7046231550, α_conc^(3)=0.9271178210; inv(B32^conc(0.95))=32.695772<33; re-enumerated the 980 =
  490+490 10-codes of C7².
- U20-2: polynomial identity Ψ(P4, L_{u1}) = ϑ7 − 1 exactly; KKT verified at all 49 / 343 vertices; "naive VMS
  refutation gap 0.0035510696".
- U20-3: Motzkin–Straus + Cauchy–Schwarz proof on H=C_q^{⊠(n−2)}; value 19.40342030 on C7, 12.94427191 on C5;
  Astra corridor 4.74532104 vs 4.97233720 (gap 0.22701617).
- D20-1: h_zd verified; on C5 impossible (ĥ_zd(±2)=+0.138197≠0); A_n^* = {ξ: ξ,2ξ,4ξ ∈ A_n} statistic is 0 at d=2,
  flips negative at d=5 (−0.2058 on seed_d5_367).
- D20-2: 2-D torus witnesses eps_2D: C5 0; C7 0.445042 (m=0), 0.204767 (m=1), 0.050573 (m=2); explicit r=2 witnesses
  m=12,16,20 with all 49 observers < (1+2t1)² t1^m (1.30e-3 → 1.78e-4 → 1.52e-5). "Permanently seals ALL
  fixed-codimension r=O(1) single-slice Subcube-Kraft relaxations."
- D20-3: 2,089 independent sets of P3³ (87 types); P3⁴ DP 6,590 (radial,dipole) types; C7³ ≤ 36.35608183 (root
  3.312778); C7⁴: 1-rad ≤121.14592113, 2-rad ≤121.13719708, 2-rad+dipole ≤121.11737192 (root 3.317429). G1: evaluating
  the C7⁴ certificate on Z_5⁴ gives 31.5204 ≥ 25; tuned C5⁴ min UB 25.0437. "#311 pure-slice I^{⊗(d−2)}⊗W_2D
  obstruction (L_Lov(3)=0 vs I(3)=1)".
- Options 21-A/B/C; 21-B explicitly asks for an "all-n proportional-rank (r=Ω(n)) non-PSD / COP(α) dual" escaping D20-2.

### Cycle 21 (integration/cycle21_quorum/CYCLE21_QUORUM_BLACKBOARD.md Rev 2 incl. post-audit §4)
Corridor quoted: [3.258840752231856619704269133991] < Θ ≤ ϑ. **This cycle is the most frontier-relevant in the slice.**
Phase-1 catches (blackboard-level proofs):
1. Mixed kernel M_{d,k} = L_{u1}^{⊗(d−k)} ⊗ Q_{C7}^{⊗k} (Q = I + A, the closed-neighbourhood 0/1 kernel; L_{u1} the Lovász
   kernel) vanishes on all non-edges ⇒ α(C7^d) ≤ Ψ_{d,k}(C7) ≤ ϑ^d, and Ψ is SUPERmultiplicative:
   Ψ_{d1+d2,k1+k2} ≥ Ψ_{d1,k1}Ψ_{d2,k2}. (Ψ := 1/min_μ μ^T M μ, a copositive/Motzkin–Straus-type value.)
2. **"3-line DNN-impossibility guard"**: ⟨X_Lov^{⊗d}, M_{d,k}⟩ ≡ 1 ⇒ NO PSD+nonneg (DNN / ϑ') dual can certify
   Ψ_{d,k} < ϑ^d; any proof needs "rank-1 / discrete quantization". **[FRONTIER: Lovász-dual-of-product = product,
   hypothesis (H×); here the tensor-power Lovász primal X_Lov^{⊗d} is the universal ghost for all DNN certificates.]**
3. Fixed-k collapse: Ψ_{d,k} ≥ α(C7^k) ϑ^{d−k} ⇒ need proportional rank k=⌊θd⌋. D20-2's breaking point is r ≥ n/2.
4. Refutations: Ψ_{3,1} ≥ (7+ϑ)ϑ = 34.230586 > 34.224824 (cycle 20 value was a local min); the cycle-20 conjecture
   Ψ_{d,d−1} = (α(C7^d)−3)+ϑ is REFUTED at d=4: Ψ_{4,3} ≥ 33ϑ = 109.483018 > 105+ϑ = 108.317667; Ψ_{4,2} ≥ 10ϑ² =
   110.069157. (Note 105+ϑ presumes α(C7⁴)=108, which is only a lower bound in the literature.)
Bridges:
- B1 **Hoeffding/binomial sandwich**: α_θ := θ+(1−θ)u1; L_{α_θ}^{(d)} = ((1−θ)L_{u1}+θQ)^{⊗d};
  Θ(C7) ≤ Θ_COP(α_θ)(C7) ≤ Θ_mix(θ) := lim_{k/d→θ} Ψ_{d,k}^{1/d} ≤ ϑ, and Θ_mix(θ) ≥ ϑ^{1−θ}Θ^θ.
  **[FRONTIER: a one-parameter family of candidate upper functionals between Θ and ϑ. They are Motzkin–Straus
  (copositive) values — NP-hard at each d, supermultiplicative (so the limit exists as a sup), not obviously
  spectral points (not shown multiplicative/additive).]**
- B2 induced-fiber hierarchy: α(C7^d) ≤ Θ_fiber(d,k) := max_{S_u} Σ_{u∈Z7^k} ϑ(S_u) ≤ Ψ^∞_{d,k} ≤ Ψ_{d,k} ≤ ϑ^d
  (β→∞ penalised kernel L_{u1}^{⊗(d−k)}⊗(I+βA)^{⊗k}). At d−k=1 every proper induced subgraph of C7 is a path union
  (perfect) so Θ_fiber(d,d−1) = max(A + tϑ) = cycle3_atlas equation; Θ_fiber(2,1)=10.
- B3: D20-2 breaks exactly at r ≥ n/2 ↔ θ ≥ 1/2.
Post-audit §4:
- Thm P21-1: 3.258840752231856619704269133991 (+2.86243e-10 vs C20; cumulative +1.472882e-9; dM/M=+3.163756e-7);
  Dinic min-cut → C++ "turbo" (532 splits, 19 1-blocker slides, 64 2-blocker simultaneous slides, 70 post-cascades) →
  Dinic; joint_physical_c21.json SHA-256 742503276955706d…, 209 bank factors / 18,561 pts; 218,244,349 side +
  242,011,000 terminal = 460,255,349 pairs, 0 conflicts.
- P21-2/3: non-Cayley windows d=3: 28>21 (rate 3.0366); d=4: 98 with [3,11] fibers (ties linear ceiling); d=5:
  211/221 (<343); Z_14^8 twins 5,497→5,495.
- Thm U21-1: "Motzkin–Straus edge-compression theorem": finite-β staircase β_r = s_7^r hits Ψ^∞ at β=s_7^{d−k};
  exact closed forms d=5,k=4: 359+2ϑ+4/(1+u1) = 368.207751 (365+4/(1+u1)=367.572417 at β=∞); d=3,k=1: 34.724871.
  [Note: 367.57 > 367 = best known α(C7^5) lower bound: Θ_fiber-type bound at (5,4) is within 0.57 of the record
  code.] Hoeffding certified 85/85 for d=2..6.
- **Thm U21-2a/b/c**: universal "K2-cover" bound Ψ(L_{u1}(C_q)^{⊗r} ⊗ Q_G) ≤ (q/2)^r α(G) (C7: ≤10.5, 35, 115.5, 378),
  "proving exact equivalence Θ(C7)<ϑ ⟺ ∃θ∈(0,1): Θ_mix(θ)<ϑ"; odd-cycle sharpening Ψ_{2,1}(C7;1) ≤ 10.4341959791
  < 10.5 < ϑ²; 30-class transfer matrix "globally proving" Ψ^∞_{2,1}(C7) = 7+ϑ.
- Thm U21-3: exact 4-term pure-PSD all-n 3×3 plaquette floor (9 + P_{3×3} ≥ a7ρ2 − b7; 49/49 eigs ≥ 0); 0 slack on
  both C5⁴ codes; +0.56..+0.78 excess on C7 codes.
- **Thm D21-3**: NONPSD-QV with all non-edge orbits H_uv ≤ 0: α(C7²) ≤ 10.629767 ("Knights χ²"), α(C7³) ≤ 36.346165,
  α(C7⁴) ≤ 121.099012, **α(C7⁵) ≤ 401.942038 < 401.942659 = ϑ⁵** (root 3.317666); G1: C5^{2,4,5} = 5, 25, 5^{5/2}.
  Headline "piercing the d=5 Las_1.5 cliff". [The margin below ϑ^d SHRINKS in relative terms: d=2 −3.4%, d=3 −0.47%,
  d=4 −0.044%, d=5 −0.00015% — the opposite of what a capacity bound needs. My observation.]
- Thm D21-1/2: DNN-impossibility certified (<1e-62); Θ_fiber(C7²,1)=10.0, Θ_fiber(C7³,2)=30+ϑ; proportional-rank
  kernel K_{n,r} = h_zd^{⊗(n−r)} ⊗ M_Lov^{⊗r} "pinch": >99% off-diagonal r-block edges on the 367 code vs 0% on
  X_Lov^{⊗n}; D20-2 nullspace drop T_min(3)=0.999208<1 (316-coordinate witness).
- Options 22-A/B/C. 22-B asks whether the K2-parity sharpening is multiplicative over r, and for an "asymptotic
  tensorization / submultiplicative lift of zero-SDP NONPSD-QV" — both left OPEN.
Cycle 21 primal report (primal/cycle21_recovery/CYCLE21_PRIMAL_REPORT.md; verify 5/5): pipeline Dinic(1.6 s:
…751962968789824988253642) → C++ turbo (292.58 s: …752174004489809397757586) → Dinic (final
…752231856619704269133991). shared3..shared6 untouched (0 moves). Non-Cayley window "merge condition":
‖c[t]‖_{∞,7} ≥ 2 on redirected points lets two points of the same slice share a bucket; d=5 windows remain 211<343
("cross-bucket conflict degree grows faster than fiber gain unless co-designed with a 367-compatible partition").
Z_14^8: 367·33 product has 5,497 face twins; 3 coupled slides → 5,495; "0 free cavities in 40k probes" — 12,111 is
locally tight against 1-cube slides; needs multi-cube 2-for-3 swaps. Stage 22's 3,684 (d=7) has rate 3.232021.
Cycle 21 synth (synth/cycle21_recovery/CYCLE21_AUDIT_SYNTHESIS.md; 15/15; 7.420 s + replay):
- P21-1 replay confirmed (460,255,349 pairs). Two cosmetic defects noted: d=5 window params not self-describing
  (auditor's canonical 13-set gives 221 not 211); JSON verdict text prints 3.230479 where 3.232021 is right.
- U21-1: full-grid KKT in iv(75): d3_k1_b1 34.72487089 (343/343 v), d3_k1_binf 34.59848314; d5_k4_b1 = 361 isolated
  + 2 P4 + 2 P2 = 359+2ϑ+4/(1+u1) = 368.20775094 (16,807/16,807 v); d5_k4_binf = 365 iso + 2 P2 = 367.57241653;
  d5_k3 staircase 370.1013 > 368.7824 > 368.7487.
- U21-2: K2-cover values 5.0, 10.5, 35.0, 115.5, 378.0; analytic proof of
  φ(a,b) ≥ (1/3)(a+b)² + μ* min((2a−b)_+², (2b−a)_+²); Ψ_{2,1}(C7;1) ≤ 10.4341959791011215; neighbourhood classes 30
  (C7), 13 (C5); max-plus closed-walk DP ⇒ Ψ^∞_{2,1}(C7) = 7+ϑ, Ψ^∞_{2,1}(C5)=5.
- U21-3: Z_{P3×3} PSD: 49/49 eigenvalues ≥0 with 21 exact zeros on C7²; 25/25 with 17 zeros on C5²; "V2"
  reconstructed (9+P_{3×3} = 19.8689983412; "d22=0 obstruction").
- D21-1..3 as in blackboard; G1 direct evaluation of the C7 certificates on Z_5^{2,4,5}: 5.189 ≥ 5, 31.513 ≥ 25,
  74.734 ≥ 55.902.
- **My note (not in source):** α(C7^d) is an integer, and ⌊ϑ^d⌋ = 36, 121, 401 for d=3,4,5 are unchanged by the
  NONPSD-QV improvements (36.346 → 36; 121.099 → 121; 401.942038 → 401). So D19-3/D20-3/D21-3/D22/D23 give NO new
  integer bound on α(C7^d) at d=3,4,5 (and are far above the Lasserre-type numbers ~34 for d=3 quoted in cycle 19).
  Their only possible value is as a NON-PSD certificate family that is provably not blocked by the X_Lov^{⊗d}
  ghost; whether its relative margin can be made to grow with d is exactly the open question the cycles leave.

### Cycle 22 (integration/cycle22_quorum/CYCLE22_QUORUM_BLACKBOARD.md Rev 2 incl. post-audit §4)
Pre-compute structural theorems (blackboard-level, later "certified"):
- **Block-Cover Floor Theorem**: (a) every PERFECT block S ⊆ C7^m has χ(S)=ω(S) ≤ 2^m ⇒ 7^m α(S)/|S| ≥ 3.5^m > ϑ^m;
  (b) every translation-invariant decoupled decomposition L_{u1}^{⊗r} = Σ_x W_x (W_x ≥ 0) gives
  (7^r/|B|²) Ψ(W_B ⊗ Q_G) ≥ ϑ^r α(G) (β_1 ≥ (7+ϑ)/3 = 3.4392). ⇒ K2-/block-cover bounds that DECOUPLE the Lovász
  factor from Q_G can never go below ϑ^r. Escape suggested: clique-divisibility frustration (4∤10) and the V2
  quantization.
- **"5-line asymptotic NONPSD-QV decay theorem"**: inside a single P3^d box the 2^d corners {−1,+1}^d form one
  independent set of Lovász weight (2t1)^d = 1.1099^d → ∞; sign-flip-symmetric ensembles annihilate all multipoles
  of order 1..k while Σ t1^{‖u‖1} = 1+O(t1^d) ⇒ the NONPSD-QV margin δ_d = O(t1^d); this explains the observed margins
  +3.43% → +0.47% → +0.044% → +0.00015% for d=2..5. Later certified as **Thm D22-2, "Class A explicit
  Simplex/Hadamard OA(M_d,d,2,2) O(d·t1^d) decay theorem rigorously closing fixed-multipole-order
  single-P3^d-box NONPSD-QV asymptotically"**. So the NONPSD-QV line as built in cycles 19–22 is PROVED unable to
  give a capacity gap (proved impossible in that scope: single box, fixed multipole order).
- Critical-occupancy mixed boxes W_{d,k} = K2^{d−k} × P3^k at θ_crit = ln(7/(2ϑ))/ln(3/2) = 0.131919 (same constant as
  the cycle-3 commuting-transport kernel-covering inequality) — expected occupancy ≡ 1 for all d; proposed escape.
- 3-blocker slide race-condition guard (soundness condition for simultaneous slides).
Post-audit results:
- Thm P22-1: 3.258840754442020491218970862801 (+2.210164e-09 vs C21; cumulative +3.68305e-09; rel dM/M=+4.74744e-07
  vs C21); 2,591 C++ moves (1,003 direct 3-slot splits, 87 cross-slot blocker severings, 2 three-blocker slides, 23
  1/2-blocker slides, 339 escape 2-splits + polish, 1,137 cascades); 9/10 books incl. shared4,5,6;
  joint_physical_c22.json SHA-256 cf86e00fc4…792f, 451 bank factors / 37,072 pts; 243,449,769 side + 242,011,000
  terminal = 485,460,769 pairs, 0 conflicts. "Stage A rigidity confirmed across all 358 small pools & 81 1-row
  cavities of shared3..6".
- Thm P22-2/3: multi-zone chiral non-Cayley torus windows: d=3: 30>21; d=4: 107>98; **d=5: 367>343 (the blackboard
  says "EXACT α(C7^5)!!" — α(C7^5)=367 is NOT known to be exact; 367 is the best known lower bound. Overclaim in the
  blackboard wording.)** BM=1.400; Z_14^8: 0 1-for-2 / diagonal 2-for-3 swaps on 367·33 (rigid); twins 5,794→5,767.
- Thm U22-1: Kőnig-matching odd-α(G) phase transition at m*=10; **exact rational Ψ_{4,3}(C7;1) ≤ 3811/33 = 115.484848
  < 115.5 < ϑ⁴**; 4∤10 ceiling 121.223670 (still > ϑ⁴ = 121.152: FAILS to beat ϑ⁴ on Ψ_{4,2}; "shaving 94.70%").
- Thm U22-2: 37-vertex witness (29 isolated + 2 disjoint P4 fibers): Ψ_{3,2}(C7;1) ≥ Ψ^∞_{3,2} ≥ 27+2ϑ = 33.635334 >
  30+ϑ = Θ_fiber(C7³,2) — so the cycle-20 "exact Ψ_{3,2}=30+ϑ" (Thm U20-2, certified "err<1e-68 on all 343 vertices"
  as a KKT point) was NOT the global optimum. **Correction of a certified claim two cycles later** (KKT ≠ global for
  a non-convex Motzkin–Straus problem). Ψ^∞_{4,2} ≥ 111.590845.
- **Thm U22-3 [FRONTIER-relevant object]**: H_7 := C7^{⊠2} ∪ E_{(2,2)} (add the (±2,±2) diagonal differences as edges):
  α(H_7)=9 ("0/200 10-IS" — i.e. none of the 200 orbit reps? of 10-sets survive); **classification: ALL 16,672,544
  maximum (33-point) independent sets of C7³ fall in 1,016 canonical orbits (3,048 projections)**, and every one has
  ≥6 E_(2,2)-edges in some projection ⇒ 29 ≤ α(H_7 ⊠ C7) ≤ 32 < 33, "d22(I) ≥ 0.228775 universally" (for 33-sets).
  Plus an exact rank-12 PSD matrix Z_Bridge2 with entries in Z[s_7] ("37/49 exact algebraic zeros") vanishing on the
  whole 4-vertex Lovász optimal polygon V0..V3 of C7² (value 25.139667) while positive (+0.469..+0.695) on real codes.
  **[FRONTIER: "4-vertex Lovász polygon V0..V3" = the optimal face of ϑ(C7²) restricted to the symmetric cone has 4
  vertices; Z_Bridge2 is a PSD functional that is zero on the Lovász optimal face yet positive on all tested codes.
  Compare the Stage-26 excess-optimal-face dimension 7^n−5^n−2n.]**
- Thm D22-3: α(C7⁵) ≤ 401.93323318 (root 3.317652; "15.3× deeper"); α(C7³) ≤ 36.344076; mixed-box
  K2×P3² certificate α(C7³) ≤ 36.514199 < 36.517283=ϑ³ with only 11 types; "exact cos²(3π/7) leak dichotomy".
- Thm D22-1: "exact V0..V3 (3,3)-mass conservation (t1² vs 1−t1²)"; **H_40 identity ϑ_{u1}(H_40) ≡ ϑ7² − 1**
  [value in Z+Zϑ+Zϑ²; another gadget-type identity]; r=4 nullspace T_min(4)=0.928156<1.
- Options 23-A/B/C. Open: is Θ(H_7) < ϑ(H_7) = ϑ7² ("notice H_7 has ϑ(H_7)=ϑ7²") — later (cycle 23) ϑ-type bounds
  on H_7 are reported BELOW ϑ7² (10.6088), so "ϑ(H_7)=ϑ7²" must refer to a restricted kernel class; see cycle 23.
Cycle 22 primal report (primal/cycle22_recovery/CYCLE22_PRIMAL_REPORT.md; verify 5/5): rounds: R1 C++ turbo (836 s)
…753836611203924273876250 → Dinic …754171077266960233098686 → R2 (498 s) …754442009294670251197166 → final
…754442020491218970862801. New primitives: direct 3-slot simultaneous splitting; cross-slot blocker severing;
3-blocker slides; escape 2-splits. "Stage A low-width rigidity": 0 single-slot improvements over all 358 small pools
of shared3..6 (exact CP-SAT), 0 over 64.5M Aut(C7^5) alignments × 26 367-crystals, 0 net over 81 one-row cavities of
shared3/4 — shared3 remains untouched through cycle 23. All three width-7 books converged to an identical (J,Q).
Non-Cayley windows rule: φ(x0,h) = h + a[x0] + Σ_j 1_{R_j}(h) c_j[x0] mod 7 ∈ W, zones K=3 (d=3, 30 words, rate
3.10723), K=14 (d=4, 107 words, 3.21622), K=18 (d=5, 367 words, 3.25787). [With 14–18 zones for 107/367 points the
"compact algebraic template" is close to a lookup table; my observation.] Z_14 rigidity: exhaustive 6,168,169 box
points in Z_14^5 and 11,319 in Z_14^3: no 1-for-2 or diagonal 2-for-3 swap exists on 367·33.
Cycle 22 synth (synth/cycle22_recovery/CYCLE22_AUDIT_SYNTHESIS.md; 15/15; 8.28 s + replay):
- All of the above confirmed. Extra facts: Ψ_{4,3} bound: "all 10 orbits rational multiples of 1/33; P6 boundary 7/792
  > 33/3811"; U22-3a: min_edges=6 (ns=1, na=5), d22 ≥ 2(1+5u1)/33 = 0.228775, 29-vertex witness with 0 edges (so
  29 ≤ α(H_7⊠C7) ≤ 32 here); D22-1: exact bitmask B&B α = (10, 9, 9, 7) on "all 4 V2 graphs"; ⟨h_zd^{⊗2}, x⟩ ≡
  ϑ⁴/49² on V0..V3 because ĥ_zd(3)=0 is orthogonal to the 4 active 3-mode frequencies {(0,3),(1,3),(2,3),(3,3)} of
  F_Lov(C7²) **[FRONTIER: explicit description of the Lovász optimal face of C7²: a 4-vertex polygon, active
  frequencies have a coordinate equal to ±3]**; D22-2: r=4 nullspace witness on all 2,401 vertices, all 2,385 free
  2⁴-cliques ≤ 0.928156405; OA(M_d,d,2,2) constructed d=3..12; D22-3a: binding profile (0,1,0,2,0,2), exact 27-digit
  integer 755819459564118559684000000; K2 leak cos²(3π/7)=0.049516 per K2 axis.
- Cosmetic defect: primal report table h_zd=1.0079 for d=3 vs JSON 0.986105.
- "Combined structural verdict" (synth's words): single-centre P3^d-local NONPSD-QV decays O(d·t1^d); r=1..4
  nullspace T_min(r) ≈ 0.9287^r; fixed-fiber Ψ^∞ fails to beat Θ_fiber; K2 mixed boxes leak cos²(3π/7) per axis;
  what "remains wide open": multi-axis non-localized submultiplicative penalties from V2/E_(2,2) quantization
  (Z_Bridge2) and parity-partition coupled multipoles.
- Repeats "exact α(C7^5)=367" (overclaim; see §6).

### Cycle 23 (integration/cycle23_quorum/CYCLE23_QUORUM_BLACKBOARD.md Rev 2; primal/cycle23_recovery/; synth/cycle23_recovery/)
Pre-compute catches:
- Gate G1 "chasm": H_5 = C5² ∪ E_(2,2) has ω(H_5)=5 (main-diagonal 5-clique), and I_5 and G1-PT have 0 edges in H_5 ⇒
  α(H_5^m)=Θ(H_5)^m=ϑ'(H_5)^m=5^m exactly. H_7 = C7² ∪ E_(2,2): ω=4 (χ̄_f=12.25), ϑ'(H_7)=ϑ7²=11.0069 ("V2"), yet
  α(H_7)=9<10, α(H_7⊠C7) ≤ 32, and the 108-word d=4 seed has 167/214/255 H_7²-edges under the three pairings.
- "OA survival": E_(2,2) kills 4-corner OA ensembles in H_7^m (1.2319^m → 0.6160^m) but opposite axis pairs
  {(±1,0)} survive with weight (2t1)^m=1.1099^m and tripods with (t1+2t1²)^m=1.1709^m.
- Slice-sum superset lemma: P3^6 = P3^5 ⊠ P3 split (S_A,S_C,S_B) with S_A⊔S_C, S_B⊔S_C independent in P3^5 ⇒ sound
  superset P_sup(P3^6) of profiles built from the 1,828 P3^5 profiles.
- "Two-centre OA escape theorem": two-centre NONPSD-QV (shift (2,2) or knight) also decays O(d·t1^{d−w}) — so it is a
  finite-d tool only (later "Class A Two-Center OA Decay Corollary").
- Record gates: d=6 needs ≥1,198; d=7 needs ≥3,904 (3.258840754442^7=3,903.39; "matching cycle3_wrappers L26").
Results (post-audit §4, primal report, synth 15/15 in 11.73 s):
- **Thm P23-1**: d=700 code with 700th root lower bracket 3.258840754746108517194270523056 (+3.04088e-10 vs C22,
  rel dM/M=+6.53182e-08; cumulative +3.98713e-09 vs cycle 5). 1,921 C++ moves (358 direct 4-slot splits, 95
  full-slot s1=6,7,8 3-slot splits, 102+27 cross-slot severs, 149 2-splits, 27 slides, 1,174 cascades), 7/10 books.
  joint_physical_c23.json SHA-256 6c7d887fe608afb6568503949522ba7957b5127e4dde82b26d38f4c0f673fc2f; 567 bank
  factors / 47,208 points; 258,639,591 side + 242,011,000 terminal = 500,650,591 pairs, 0 conflicts (independent
  synth/cycle5_review/check_physical.py on fresh clones of ahmed 312ee77f, sparks 708730d9); 360-digit M (printed
  in synth_check_physical_c23_out.json), lower_numerator 3258840754746108517194270523056 / 10^30. Tier:
  independently audited computation; NOT Lean. shared3 (231/231 row pairs) and shared4 (1,209/1,209 colliding
  pairs) certified 2-row rigid (best_net = 0).
- P23-2: non-Cayley windows d=6: 1,098 (K=95 zones; fully replayed over 7^6) and ILS code 1,109 (coordinates
  stored, 0 edges, rate 3.21728; gate 1,198 NOT reached); d=7: 3,620 (K=82; region_points NOT serialized — only
  c_tables and a 64-point sample verified) and 367·10=3,670 product (rate 3.23026; gate 3,904 not reached; Stage 22
  has 3,684). P23-3: 36 distinct 367-point codes in C7^5 by plateau walks (JSON holds summary of 10 only).
- **Thm D23-1**: "zero-SDP" α(C7⁶) ≤ 1333.50758162 < ϑ⁶=1333.51197736 (27,338 sup-profiles, m=5 "32-pole", 84
  B6-orbits; exact big-int equality on 483039509005000000000000000); α(C7⁵) ≤ 401.93048065; "spectral leak law":
  (d−1)-th sine leak 0.753020^{d−1} vs block-anisotropy 4.451747^{d−2}. G1 checks: C5⁶ 177.10 ≥ 125 (cert evaluated),
  tuned C5⁶ = 125.000000.
- Thm D23-2/3: two-centre v=(2,2): α(C7²) ≤ 10.61469381; α(H_7) ≤ 10.60879441; α(H_7²) ≤ 121.09246765 (121 profiles,
  55 orbits); Class A two-centre OA decay corollary (d=3..12); Θ_fiber(C7⁴,2) witness "1 full + 30 rows" achieving
  (30+ϑ)ϑ = 110.53693192 (lower witness; exact value still not pinned — "complete exact Θ_fiber(C7⁴,2)" was the
  task; the report gives "exact product-fiber reduction"); pure 65-digit Cholesky: ϑ(H_40) ≤ 9.95577301 < ϑ7²−1
  (gap ≥ 0.051143). NOTE: cycle 22 Thm D22-1 said "H_40 identity ϑ_{u1}(H_40) ≡ ϑ7²−1"; cycle 23 shows the
  unrestricted ϑ(H_40) is strictly smaller — two different quantities (ϑ_{u1} = Lovász value with the kernel
  restricted to the u1-family).
- **Thm U23-1**: H_5: ω=α=Hoffman=ϑ=Θ=5, rank_{F2}=9; H_7: ω=4, Hoffman 11.5287, adjacency full rank 49 over
  F_2,F_3,F_7,F_1000003 [FRONTIER: rank functional gives nothing on H_7]; all 588 nine-point independent sets of
  H_7 enumerated (0 ten-point); **exact α(H_7 ⊠ C7) = 30** (223 D4-representative 6-step BFS shows no 31-set;
  30-set witness); 84-point independent set in H_7² ⇒ Θ(H_7) ≥ √84 = 9.165151 > 9 = α(H_7); Kőnig m=4:
  Ψ(L_{u1} ⊗ Q_{H_7}) ≤ 31.461946 < 31.5.
- Thm U23-2: "zero-nonedge" NONPSD-QV: α(H_7) ≤ 10.78057362 < (53/16)²; α(C7²) ≤ 10.90411853; exact enumeration of
  449,066 independent sets / 121 profiles of the H_7² local box ⇒ α(H_7²) ≤ 121.14782107 < ϑ⁴.
- Thm U23-3: Z_Bridge2 rank 12 with positive modes on frequency orbits (1,0),(1,1),(2,0); H_7-edge counts of the
  cycle-22 windows: d=3: 8..16, d=4: 50..113, d=5: 323..466; d=6: 1,433; d=7: 4,310 ("zero escape": every tested
  dense code has many E_(2,2) edges in some coordinate plane); "(1,1)-led excess 40.7%–74.4%".
- Options 24-A/B/C "paused cleanly for user direction". No cycle 24 exists in this partition.

====================================================================================================
# FINAL SECTIONS (Part E)
====================================================================================================

## 1. Coverage

Slice: `research/05_exact_theta_stages/stage26_theta_c7/` — integration: CYCLE17/18 blackboards, cycle19_recovery/, cycle20–23_quorum/,
HISTORY_HANDOFF.md, RESEARCH_DECISION.md, STANDING_RESEARCH_PROMPT.md; primal: cycle17_quorum … cycle23_recovery;
synth: cycle17_quorum … cycle23_recovery. 143 files (all git-tracked): 24 .md, 54 .py, 6 .cpp, 59 .json. No .lean
and no .txt files exist in this slice.
- Read in full: all 24 Markdown files (10 integration, 7 primal reports, 7 synth audit syntheses).
- Code (54 .py, 6 .cpp): read the header docstring / first ~10–25 lines of every file to establish what it computes;
  did NOT read the bodies (they are 200–1,600 lines each; the C++ engines 1,000–1,500 lines). I did not re-run
  anything. So soundness of e.g. the split/slide guards in the C++ turbo engines rests on the reports + the
  independent pair replays, not on my reading.
- JSON (59): loaded every primal JSON and listed top-level keys/values; read synth_check_physical_c23_out.json and
  parts of audit_cycle19_{dual,frontier}_out.json. Did not read the large packets (joint_physical_c19..c23.json,
  cascade/move logs, window JSONs) line by line. Other synth *_out.json files: only grepped for fail/overall flags.
- Not read (outside slice, though constantly cited): dual/ and frontier/ cycle 17–23 reports (the primary sources for
  all "Thm S26-C17-x, F17-x, U19..U23, D19..D23" results — I know them only through the blackboards and the synth
  audits), recovery_audit/FORENSIC_RECOVERY_AUDIT.md, CORE_THEORY_MAP.md, primal/cycle5_physical/,
  synth/cycle5_review/check_physical.py, external donor repos (ahmed, sparks — not in the repo).

## 2. Chronological account (plain language)

- **Cycle 17** (quota-limited "quorum" regime, gemini-4-neon model, ≤24 threads). Asked: can a tensor-stable
  functional or a sumset/energy dichotomy separate C7 from C5? Did: killed all moment bounds on the 1-point field
  Y2 by a tensor-power argument (K17-1); tested circulant CVZ quantum functionals (trivial, K17-2); built the
  sumset–energy identity F_q3 for 2-block linear codes; built the Lovász-weighted neighbour polynomial P_x(t1)
  with the Galois-conjugate argument and immediately showed (β-expansion) that the 1-point version cannot force a
  gap. Outcome: several exact identities, no movement of the corridor.
- **Cycle 18** ("anti-sprawl": all-d statements only). Asked: is there a universal Schrijver witness beating
  (7/ϑ)² per dimension for every L0=1 matrix (would give Θ_lin<ϑ)? Did: a battery of minute-1 kills; found the
  second half of the integrator's lifting lemma false (K18-A6); found the "UT_k staircase": single-basis
  Lovász/Schrijver values of the Cayley graph G_M climb towards the trivial ceiling F0 on upper-triangular EF53
  staircases. Outcome: the single-basis Cayley-ϑ' route to Θ_lin<ϑ is closed (numerically/extrapolated);
  nonlinear lifts 18-B1/B2 closed against C5 controls. Linear follow-up 19-A (multi-basis, m3 subadditivity)
  proposed and never run.
- **Cycle 19** ("recovery" regime after a forensic audit: no kill gates, no caps, mutation-first). Asked: reopen
  cycle 3–5 geometric material and Stage 18–25 launchpads. Did: primal broke the d=700 record by a soft-blocker
  eviction cascade; built a d=8 Keller clique and showed clipping it into C7^8 loses (6,305 < 6,561); torus
  windows. Upper side (reported via synth): COP(α) chiral ground states; stride-2 collision floor; NONPSD-QV
  "dipole" finite bounds; Shearer closes Viennot; Las_2 on C7³ ≈ [33.90, 34.20].
- **Cycle 20**. Primal: 2-slot rectangle splitting → second record. Upper: 2-line concavity theorem closing the
  d=2 COP(α) chiral barrier; mixed Lovász–Motzkin kernel values Ψ_{2,1}=7+ϑ, Ψ_{3,2}=30+ϑ (the latter later shown
  not globally optimal); fixed-r periodic torus seal D20-2; α(C7⁴) ≤ 121.117 < ϑ⁴ by a non-PSD certificate.
- **Cycle 21**. Primal: Dinic min-cut + C++ engine → third record. Upper: the Θ_mix(θ) sandwich
  Θ ≤ Θ_COP(α_θ) ≤ Θ_mix(θ) ≤ ϑ; DNN-impossibility (X_Lov^{⊗d} is feasible with value 1 for every M_{d,k});
  K2-cover bound; Θ_fiber hierarchy; α(C7⁵) ≤ 401.942038 < ϑ⁵.
- **Cycle 22**. Primal: 3-slot splits crack low-width books → largest single jump (+2.21e-9); multi-zone non-Cayley
  windows reach 30/107/367 at d=3,4,5. Upper: block-cover floor theorem (decoupled covers cannot beat ϑ^r);
  **OA decay theorem: single-box NONPSD-QV margin is O(d·t1^d)** — the finite-d ladder cannot reach the
  capacity; H_7 = C7²∪E_(2,2) introduced; classification of all 16,672,544 maximum independent sets of C7³ (1,016
  orbits); Z_Bridge2.
- **Cycle 23**. Primal: 4-slot splits → fifth record 3.2588407547461085… (the current checkpoint); d=6 1,109 and
  d=7 3,670 codes (below record gates). Upper: α(C7⁶) < ϑ⁶ by slice-sum superset; exact α(H_7⊠C7)=30; two-centre
  OA decay corollary (also closes two-centre NONPSD-QV asymptotically). Ends "paused for user direction" with
  options 24-A/B/C. RESEARCH_DECISION.md top block = this state.

## 3. Results that stand (statement — tier as the source states it — path)

Tier vocabulary used by the sources: "15/15 ALL_PASS zero-shared-code audit" = an independently written script
(mpmath interval arithmetic iv(55–75) or exact integers) reproduced the numbers. None of the cycle 17–23 results is
Lean-certified. "Proved" below means a short argument is written on the blackboard/report; I mark where I only saw
the claim via the audit.

Lower bound
- L1. Θ(C7) > 3.258840754746108517194270523056 via an explicit code in C7^{700} of 360-digit size M_C23 with
  p^700 < 10^21000·M < (p+1)^700. Independently audited computation (500,650,591 pairs, two code bases: upstream
  primal/cycle5_physical/verify.py and synth/cycle5_review/check_physical.py), depends on external pinned donor
  repos. `primal/cycle23_recovery/joint_physical_c23.json`, `synth/cycle23_recovery/synth_check_physical_c23_out.json`.
  Earlier checkpoints, same tier: C19 3.258840751649079136146013404706; C20 …751945613178021074547688; C21
  …752231856619704269133991; C22 …754442020491218970862801 (packets joint_physical_c19..c22.json).
- L2. Rigidity facts for that construction (exact search, audited by JSON cross-check only): no single-slot gain
  in 358 small pools of shared3..6; no gain over Aut(C7^5) (64,538,880) × 26 crystals; shared3 2-row rigid on
  231/231 pairs, shared4 on 1,209/1,209. `primal/cycle22_recovery/lr1ppp_stageA_lowwidth.json`,
  `primal/cycle23_recovery/lr1p4_stageA_shared3_2row.json`.
- L3. Explicit 256-clique in Keller graph G_{8,2} (0 overlaps, 0 twins; exhaustively checked). Clipping
  K256+4Z^8 into C7^8 gives ≤6,305 found (< 3^8). `primal/cycle19_recovery/lr2_keller_d8_and_torus_windows.json`.
- L4. Z_14-native: no 1-for-2 or diagonal 2-for-3 swap on the product 367×33 in Z_14^8 (exhaustive over box
  points). `primal/cycle22_recovery/lr2ppp_z14_d8_twins.json`.
- L5. Small explicit codes: C7^6 size 1,109 (coords stored), C7^7 3,670 (product), non-Cayley windows 30 (d=3),
  107 (d=4), 367 (d=5), 1,098 (d=6). None beats known records (33, 108, 367; 3,684 at d=7).
  `primal/cycle22_recovery/lr2ppp_multizone_windows.json`, `primal/cycle23_recovery/lr2p4_d6_d7_windows.json`.

Exact identities / structural lemmas (upper side)
- U1. Tensor-power blowup (K17-1): for any finite independent C0, moments of X=Y2/μ2 satisfy r2>1, r6>r2³;
  hence m2(C0^k)=r2^k−1 and m6/(15m2³)→∞ at fixed rate. Proved (3 lines). integration/CYCLE17 §1.2;
  synth/cycle17_quorum/minute1_cycle17_reality_check.py.
- U2. Sumset–energy: |S_M|/7^d ≥ 1/F_q3(M); E(B1,M^T B1)=9^{2d}7^{-d}F_q3(M); Σq3=7/3, F_q3(I1)=133/81,
  F_q3(EF53)=9653/6561. Exact rational, audited. integration/CYCLE17 §2; synth/cycle17_quorum/audit_cycle17_dual.py.
- U3. Subcube-Kraft: P_x(1/2) ≤ 1 for all x and all independent C ⊆ C7^n. Proved (2 lines). integration/CYCLE17 §2 17-B3.
- U4. **Galois non-flatness**: t1=1/(2cos(π/7)) has minimal polynomial t³−2t²−t+1 with conjugate
  t3=1/(2cos(3π/7))=2.24697960>0; for x∉C, P_x(t1)≠1 exactly, and |P_x(t1)−1||P_x(t2)−1||P_x(t3)−1| ≥ 1 (norm of a
  nonzero algebraic integer). On C5 the conjugate −φ<0 and P_x(t1)≡1 is attained. Proved. integration/CYCLE17 §2.
- U5. **Seal of the 1-point version**: 1 = t1 + Σ_{j≥1} t1^{2j}; an explicit pairwise-disjoint subcube family has
  P_x(1/2)<5/6 and 1−P_x(t1)=t1^{2m}/A2 → 0. So U3+U4 at a single observer force nothing asymptotically. Proved +
  audited to n=40. synth/cycle17_quorum/CYCLE17_AUDIT_SYNTHESIS.md §0.3.
- U6. Fixed-r extension of U5 (Thm D20-2): for every fixed r, coupling Lovász observers on an r-dimensional
  periodic torus slice Z_7^r × P3^m has excess → 0 exponentially in m; explicit witnesses r=2, m=12,16,20; breaks
  exactly at r ≥ n/2. Declared Class A; proof seen only as a sketch (proper colouring + 2t1>1 corner splitting).
  integration/cycle20 §4; synth/cycle20_recovery/CYCLE20_AUDIT_SYNTHESIS.md §3.3.
- U7. K18-A6: for block upper-triangular M with L0=1 only ϑ(Ḡ_M) ≥ 4.451747^{d1}·ϑ(Ḡ_{M2}) holds; the symmetric
  second term is false (explicit d=4 counterexample, off by exactly ϑ(C̄7)=2.10991626). Exact LP + zero-LP audits.
  primal/cycle18_quorum/CYCLE18_PRIMAL_REPORT.md §0.2.
- U8. ϑ(G_{M_n}) = min(F0^n ϑ(C̄7), 7) for M_n = UT(2I_n,[1,0],EF53), n=0..4 numerically exact; n≥3 by hyperplane
  clique. primal/cycle18 report §0.4.
- U9. UT staircase values: ϑ'=ϑ=3.31766721 (d=3), 5.21675475 (d=4) exact (zero-LP iv(75)); Schrijver ≥ 8.142226
  (d=5), ≥ 12.669145 (d=6). synth/cycle18_quorum/CYCLE18_AUDIT_SYNTHESIS.md §2.
- U10. Entrywise concavity: L_α^{(d)} ≥ c1 L_1^{(d)} + c2 L_{u1}^{(d)}, c1=(α^d−u1^d)/(1−u1^d). Proved (Jensen).
  integration/cycle20 §2 Bridge 1.
- U11. Hoeffding/binomial sandwich: Θ(C7) ≤ Θ_COP(α_θ) ≤ Θ_mix(θ) ≤ ϑ(C7), α_θ=θ+(1−θ)u1, and
  Θ_mix(θ) ≥ ϑ^{1−θ}Θ^θ; Ψ_{d,k} supermultiplicative; α(C7^d) ≤ Θ_fiber(d,k) ≤ Ψ^∞_{d,k} ≤ Ψ_{d,k} ≤ ϑ^d.
  Proved on blackboard; Hoeffding inequality audited 85/85 cases d=2..6. integration/cycle21 §1–2.
  (The first inequality Θ ≤ Θ_COP(α) is attributed to Stage18UB.lean in integration/cycle19 §1.2 — Lean claim not
  checked by me.)
- U12. **DNN-impossibility**: ⟨X_Lov^{⊗d}, M_{d,k}⟩ = 1, so no PSD+entrywise-nonnegative dual certifies
  Ψ_{d,k}<ϑ^d. Proved (3 lines), audited <1e-62. integration/cycle21 §1; synth/cycle21 §3.3.
- U13. K2-cover: Ψ(L_{u1}(C_q)^{⊗r}⊗Q_G) ≤ (q/2)^r α(G); stated consequence Θ(C7)<ϑ ⟺ ∃θ: Θ_mix(θ)<ϑ.
  "Proved (4 lines)" per blackboard; audited numerically. integration/cycle21 §4.
- U14. Exact values: Ψ^∞_{2,1}(C7)=7+ϑ (30-class transfer-matrix global proof); Ψ_{2,1}(C7;1) ≤ 10.4341959791;
  Ψ(P4,L_{u1})=ϑ−1; Ψ_{4,3}(C7;1) ≤ 3811/33; Ψ^∞_{3,2} ≥ 27+2ϑ=33.635334; Ψ_{5,4} KKT value 359+2ϑ+4/(1+u1)
  =368.207751 (KKT point, not shown global); Θ_fiber(C7²,1)=10, Θ_fiber(C7³,2)=30+ϑ; Θ_fiber(C7⁴,2) ≥ (30+ϑ)ϑ.
  Audited iv(75). integration/cycle21–22 §4; synth/cycle21–23.
- U15. Block-cover floor theorem (decoupled translation-invariant covers give ≥ ϑ^r α(G); perfect blocks give
  ≥ 3.5^m). "Certified 2-line theorem". integration/cycle22 §1.
- U16. **OA decay (Thm D22-2) and two-centre corollary (D23-2)**: single-P3^d-box, fixed-multipole-order
  NONPSD-QV margin is O(d·t1^d); two-centre variants O(d·t1^{d−w}). Declared Class A; explicit OA(M_d,d,2,2) built
  d=3..12. integration/cycle22 §1, §4; cycle23 §1, §4.
- U17. Finite "zero-SDP" bounds on α(C7^d) (non-PSD certificates, interval/exact-integer audited): d=2: 10.61469381;
  d=3: 36.34407616; d=4: 121.099012; d=5: 401.93048065; d=6: 1333.50758162 (all < ϑ^d; none changes ⌊ϑ^d⌋ except
  d=2 where α=10 is known anyway). synth/cycle21–23 audit syntheses. These are bounds on α only — NOT
  submultiplicative: the same method gives "α(C5³) ≤ 11.178 < 5^{3/2}" (synth/cycle19_recovery/audit_cycle19_dual_out.json
  key C5^3_gate_g1_nonsubmult), so their d-th roots are not bounds on Θ.
- U18. H_7 := C7^{⊠2} ∪ E_(2,2): α(H_7)=9 (588 maximum sets), ω=4, **α(H_7⊠C7)=30 exactly**, α(H_7²) ≥ 84,
  ϑ'(H_7)=ϑ7² (as stated), adjacency full rank over F_2,F_3,F_7,F_1000003. Exhaustive; audited.
  integration/cycle23 §4; synth/cycle23 §2 check 1.
- U19. **All 16,672,544 maximum (33-point) independent sets of C7³ lie in 1,016 canonical orbits**; each has ≥6
  E_(2,2)-edges in some projection. Exhaustive integer enumeration, audited. synth/cycle22 check 3. (The
  enumeration itself lives in frontier/cycle22_recovery — other reader.)
- U20. Lovász optimal face of C7² (symmetric part) is a 4-vertex polygon V0..V3; active frequencies have a ±3
  coordinate; ⟨h_zd^{⊗2},X⟩ is constant on it; a rank-12 PSD matrix Z_Bridge2 over Z[s_7] vanishes on all four
  vertices and is positive on all tested codes. Audited iv(75). synth/cycle22 checks 4, 6.
- U21. COP(α) on C7²: 980 optimal 10-codes = 490+490; mixed faces admit a 2-D negative-definite plane iff
  α>φ^{-1/2}=0.78615138; unconditional chiral barrier for α>0.7046231550 (d=2); 3-D penalty for α>0.927118.
  Audited. integration/cycle20 §2, §4.
- U22. Stride-2 floor (Thm U19-3): (1/M)Σe2(r) ≥ (3ρ−7)/(7−ρ) (=0.80193774 at ρ=ϑ) "for all n"; 2-D multi-stride
  theorem U20-3; 3×3 plaquette PSD floor U21-3. Stated proved/audited; primary proofs in frontier/.
- U23. Shearer closure: 1/p1(Ḡ) ≥ χ̄_f(G) ≥ ϑ(G) — Viennot/polymer P_n bounds never beat the fractional clique
  cover. Declared Class A. synth/cycle19 §3.2.
- U24. K17-2 (circulant CVZ = 7 / 5), K18-B2 (non-field Haemers ≥3.5 by CRT; Loomis–Whitney saturated at 3.0),
  K18-2 (3-fold Hölder/CS = Lovász tautology). Blackboard-level proofs + preflight scripts. integration/CYCLE18 §1.2.

## 4. Mechanisms tried and how each ended

Proved impossible (within stated scope):
1. Moment bounds on the 1-point field Y2 (m2, m6 sub-Gaussianity) — tensor powers blow them up (U1). Scope: any
   non-tensor-stable functional.
2. 1-point Subcube-Kraft + Galois norm (17-B3 / "U-B2b") — β-expansion construction (U5). Fixed-r multi-observer
   version — D20-2 (U6), for r=O(1); breaks only at r ≥ n/2.
3. Circulant CVZ quantum functionals on the clique tensor (K17-2) — only that symmetric tensor tested.
4. Second term of block-triangular lifting (K18-A6) — counterexample.
5. A2(M)-internal reweighting (K18-A3) — exactly zero gain on the hard bosses (numerical-exact on 4 matrices).
6. Single-basis Lovász/Schrijver on G_M as a route to Θ_lin<ϑ — UT staircase climbs to F0 (exact to d=4, certified
   LBs d=5,6, limit extrapolated).
7. Bare fiber-F_q3 / hole-intersection / hypercube 3-AP (K18-1) and order-3 Galois triangle with random phases
   (K18-B1-Final) — C5 controls saturate them; the latter kill is only against uncorrelated phases.
8. Non-field Haemers, Loomis–Whitney, perimeter, BSG/PFR directly on C (K18-B2).
9. Viennot/polymer P_n (Shearer).
10. DNN/ϑ' duals for Ψ_{d,k} (U12). Decoupled block covers (U15).
11. Single-box and two-centre NONPSD-QV as an asymptotic tool (U16) — proved to decay; remains a finite-d device.
12. Clipping a period-4 Keller tiling into C7^8 (odd-modulus shear; empirical 6,305<6,561, with a structural
    explanation, not a theorem). Linear cut-and-project windows capped by Cayley-quotient ratio (≤3.2141 d=5).
13. Cycle-20 conjecture Ψ_{d,d−1}=(α−3)+ϑ — refuted at d=4; "exact Ψ_{3,2}=30+ϑ" — superseded (≥27+2ϑ).

Abandoned / never finished (no impossibility shown):
a. 17-A sumset–energy trichotomy: Regime III (subexponential F_q3) shown non-empty, never closed; 18-A1 universal
   Schrijver witness outside A2(M) never constructed; option 19-A (multi-basis gauge selection, projected-cube m3
   subadditivity) never run — dropped when the regime switched to "unrestricted only, zero linear retreats".
b. GL_4(F_7) block seal: best found 5.40465268 < 6.11322529 by search; never exhaustive.
c. Amortized box-gluing target (avg D > 4.972337; Lovász gives 4.745321; gap 0.22701617) — quoted every cycle
   19–23 as the goal; all results are finite-n "pricing" of excesses on known codes; no all-n amortized inequality.
d. Θ_mix(θ) < ϑ for some θ: equivalent to the main problem by U13; only finite (d≤5) values computed.
e. K2-parity sharpening: r=1 gives 10.4342<10.5; multiplicativity over r untested; Ψ_{4,2} via 4∤10 stalled at
   121.223670 > ϑ⁴=121.1522.
f. Z_Bridge2 / H_7 "edge-forcing chain": finite facts only (α(H_7)=9, α(H_7⊠C7)=30, α(H_7²)≥84); whether
   Θ(H_7)<ϑ7² or an all-n d22 floor holds is open; "Branch A + Branch B fusion" is the unexecuted 24-B.
g. Critical-occupancy mixed boxes K2^{d−k}×P3^k at θ_crit=0.131919: one 11-type certificate at d=3 (36.514199)
   and a per-axis leak cos²(3π/7)=0.049516 found; asymptotic test not done.
h. Coupled multi-observer Subcube-Kraft beyond fixed r (r=Ω(n)); proportional-rank kernel K_{n,r}: only
   diagnostics on known codes ("pinch >99% on 367").
i. Idempotent phase-lock for the 1+2+4 Galois triangle (true {0,1} indicators): measured (+0.208 vs −0.097), no theorem.
j. Las_3^+ / Las_2+SA on C7³: one numerical bracket [33.90,34.20] for Las_2+CLQ; no level-2 limit analysis.
k. Stage 23 Thm D2-NONPSD-QV tensorization — became the NONPSD-QV ladder (then closed by U16 in the single-box form);
   multi-centre non-single-box versions "wide open" per synth/cycle22 §3.
l. Primal: d=8 native Z_14 (best 12,111 = product; gate 12,721); d=6 1,109 vs gate 1,198; d=7 3,670 vs 3,904;
   shared3/shared4 never improved; Lean certificate for any post-cycle-5 record never attempted; the STANDING
   prompt's follow-on Lean goal for the Dec-10 700-D packing is not reported complete anywhere in this slice.
m. COP(α) for α<φ^{-1/2} mixed faces; 3-D penalty for α∈[0.75,0.927] (empirical only).

## 5. Unfinished threads and stated open questions (with paths)

- "Options 24-A/B/C — paused cleanly for user direction" (integration/RESEARCH_DECISION.md top;
  integration/cycle23_quorum/CYCLE23_QUORUM_BLACKBOARD.md §4.2; synth/cycle23 §3): 24-B = recursive slice-sum to
  C7⁷; H_7³; "Branch A + Branch B fusion into a single all-n trade-off inequality targeting 4.7453→4.9723 / 53/16".
- "multi-axis non-localized submultiplicative penalties … remain WIDE OPEN" (synth/cycle22_recovery §3.1).
- "construct the first all-n proportional-rank (r=Ω(n)) non-PSD / COP(α) dual" (synth/cycle20_recovery §4.2).
- "can odd-cycle K2-parity beat (7/2)^r multiplicatively across r coordinates?" (integration/cycle21 §4.2).
- "test α(H_7^{⊠2}) and whether Θ(H_7) < ϑ(H_7)=ϑ7²" (integration/cycle22 §4.2); exact α(H_7²) still unknown (≥84).
- "complete exact Θ_fiber(C7⁴,2)" (integration/cycle22 §4.2; cycle 23 gives only the witness 110.536932).
- Regime III of F_q3; "irreducible-only bound on |S_M|^{1/d}" (synth/cycle17 §3 option 18-A).
- 19-A multi-basis selection: "test whether EVERY [2d+m3,d+m3]_7 linear code admits a non-staircase basis M′"
  (synth/cycle18 §5) — dropped without a stated mathematical reason (policy change).
- 19-B(i): "a genuinely non-conic, non-fitting W32.3 spectral functional Φ with Φ(C̄7)∈(2.109916,√5]"
  (synth/cycle18 §5) — never taken up as such.
- Cycle-19 Bridge 2 item 2 (coupled observers) and item 3 (idempotent phase lock): partially done (D19-2, D20-2).
- Serialization debts: d=7 window region_points missing (synth/cycle23 transparency note); 36 new 367-crystals
  only summarised (primal/cycle23_recovery/lr2p4_d6_d7_windows.json key synth_367_summary[10]).
- STANDING_RESEARCH_PROMPT.md still points to CYCLE5_BLACKBOARD.md as live board (stale).

## 6. Things later documents get wrong or omit (within my slice; both paths)

1. **"EXACT α(C7^5) = 367"** — integration/cycle22_quorum/CYCLE22_QUORUM_BLACKBOARD.md §4.1 and
   synth/cycle22_recovery/CYCLE22_AUDIT_SYNTHESIS.md §3.2 and primal/cycle22 report table ("=α!"). 367 is a lower
   bound; the same slice's own upper bounds are 401.93 (D23-1) and Ψ-type ≈367.57. Overclaim of exactness.
2. **"ALREADY CROSSED ϑ(C7)" for the routing-energy 53/16 bound** — integration/cycle19_recovery blackboard §1.1
   vs integration/RESEARCH_DECISION.md (cycle-3 layer): "Both estimates apply to the specified atlases. A universal
   proof would have to control optimizers outside them."
3. **Finite α-bounds presented with d-th roots as if rates** — RESEARCH_DECISION.md top block ("6th root ≤
   3.3176654", "HISTORIC … beat of ϑ^6") and every cycle 20–23 headline. The same certificates are not
   submultiplicative (C5³ ≤ 11.178 < 5^{3/2}: synth/cycle19_recovery/audit_cycle19_dual_out.json), give no new
   integer information on α(C7^d) for d=3..5, and the method is proved asymptotically vanishing by the cycle's own
   Thm D22-2. RESEARCH_DECISION.md does not mention D22-2 or the two-centre decay corollary at all.
4. **Thm U20-2 "exact Ψ_{3,2}(C7)=30+ϑ (err<1e-68 on 343/343 vertices)"** (integration/cycle20 §4.1,
   synth/cycle20 §3.2 "Check 3") vs Thm U22-2 "Ψ^∞_{3,2} ≥ 27+2ϑ = 33.635334 > 30+ϑ" (integration/cycle22 §4.1).
   The 15/15 audit certified a KKT point, not a global optimum; likewise "Ψ_{3,1}=34.224824" (cycle 20) →
   34.724871 (cycle 21). "ALL_PASS" audits verify the numbers claimed, not global optimality or the all-n claims.
5. **Lifting lemma**: integration/CYCLE18_QUORUM_BLACKBOARD.md footer still lists "4-Line Block-Triangular Lifting
   Lemma … independently verified" while primal/cycle18 report and synth/cycle18 §3 refute its second term (the
   blackboard was "locked" before the refutation; synth asks that only the first term go into CORE_THEORY_MAP).
6. **K18-B1-Final "OFFICIALLY KILLED … ALL-n"** (integration/CYCLE18 §1.2; primal/cycle18 §2) vs
   integration/cycle19 §Bridge 2.3: the kill "relied purely on uncorrelated Hermitian random phases" and the
   mechanism is reopened. The CYCLE18 seal wording overstates.
7. **"zero-shared-code"**: primal "verify_cycleNN_primal.py" calls the unmodified upstream
   primal/cycle5_physical/verify.py (shared with the construction lineage); genuine independence comes only from
   synth/cycle5_review/check_physical.py. Both rely on the same JSON schema and the same external donor commits.
8. **Corridor wording**: cycle 17/18 documents call the Dec-10 value "external uncertified"
   (3.2588407507589744), while RESEARCH_DECISION.md (cycle-5 layer) says the 3.258840750512… endpoint has a full
   physical Lean proof and the Dec-10 code a standalone Lean arithmetic replay. Different statements about the same
   objects; the lead should reconcile with ShannonC7/Main.lean (only 3.258840066218353 is in Main).
9. RESEARCH_DECISION.md has no layer for cycles 6–22: K17-1, U4/U5 (Galois seal), UT staircase, D20-2, U11–U13
   (Θ_mix), U15, U16, U19, U18 are all absent from it. HISTORY_HANDOFF.md predates everything after cycle 2.
10. Cosmetic: primal/cycle22 report h_zd=1.0079 vs JSON 0.986105; primal/cycle21 JSON verdict 3.230479 vs 3.232021;
    CYCLE17 dual-report table column stale (noted in synth/cycle17 §2.3); d=8 threshold 12,732.14 → 12,721
    (integration/cycle20 §1); d=6/7 gates 1,204/3,922 → 1,198/3,904 (integration/cycle23 §1).
11. cycle-22 "ϑ(H_7)=ϑ7²" / "ϑ_{u1}(H_40) ≡ ϑ7²−1" vs cycle-23 "ϑ(H_40) ≤ 9.955773 < ϑ7²−1": two different
    functionals under near-identical names (restricted-kernel vs unrestricted Lovász); summaries conflate them.
12. Style: every cycle 19–23 document headlines "world record / historic first-ever"; the "first-ever Mackey
    256-clique" is first in the project only.

## 7. Ideas worth a second look (MY JUDGEMENT) — frontier links flagged

**F1 [Galois obstruction — direct precursor, PROMINENT].** Cycle 17's 17-B3 is the same phenomenon as Step 19's
conjugate obstruction, seen from the code side: the Lovász weight t1 has a POSITIVE conjugate t3 (C7) versus a
negative one (C5), so exact flatness P_x(t1)=1 off the code is impossible on C7 and attainable on C5; norm bound
Π|P_x(t_j)−1| ≥ 1. And the program already proved the matching negative results: 1-point (U5) and every fixed-r
(U6) version are satisfiable to exponential accuracy; the breaking threshold is r ≥ n/2. So any use of the
conjugate must be GLOBAL (proportional number of coupled observers). The Step-19 "no finite vertex-transitive
certificate" statement and D20-2 are two faces of one fact; a new method session should cite
synth/cycle17 §0.3 and synth/cycle20 §3.3 rather than rediscover them. Unused piece: the three-place inequality
uses P_x(t2) with |1+2t2|=0.603875<1 (the blackboard remarks |P_x(t2)| can be exponentially small while P_x(t3)
grows like 2.60384^n) — an averaged (over x) product formula / height inequality over all places of Q(cos 2π/7)
was posed in the integrator's gate (CYCLE17 §2 item 4b) and never evaluated globally. This is the same "places of
ϑ" identity Step 19 R8 Seat α worked on — compare.

**F2 [Asymptotic spectrum / new functionals].** Θ_COP(α) and Θ_mix(θ) (U11) are a concrete one-parameter family
sandwiched between Θ and ϑ, with Θ_mix(0)=ϑ, Θ_mix(1)=Θ and the log-convexity-type bound Θ_mix(θ) ≥ ϑ^{1−θ}Θ^θ.
They are defined by copositive (Motzkin–Straus) programs, supermultiplicative in (d,k). Open and cheap to ask:
is θ ↦ log Θ_mix(θ) convex/affine? If affine, Θ_mix carries no information beyond its endpoints; if strictly
convex somewhere, that is a new handle. Also whether G ↦ Ψ(L⊗Q_G) is a spectral point on some sub-semiring
(it is ≤ (q/2)^r α(G) — U13). Values in Z+Zϑ (7+ϑ, 27+2ϑ, 359+2ϑ+4/(1+u1)) echo the gadget identity
ϑ(G9)=1+ϑ(C7): mixed kernels evaluate "some fibers by ϑ, the rest by α". The Galois entropies J, J′ of Step 19
could be tested on exactly these mixed values.

**F3 [Lovász duals of products / hypothesis (H×)].** U12 is (H×) in action: the product Lovász primal
X_Lov^{⊗d} kills every DNN certificate for the mixed kernels. U20 gives the optimal face of ϑ(C7²) explicitly
(4 vertices V0..V3 in the symmetric slice, active frequencies with a ±3 coordinate) and a PSD form Z_Bridge2 over
Z[s_7] vanishing on the whole face — a rational-structure object directly comparable with Stage 26's excess face
of dimension 7^n−5^n−2n ("rational part needs one coordinate in each distance class"). Worth checking: does
Z_Bridge2 generalise to a PSD form vanishing on the full optimal face of ϑ(C7^n)? The synth says it is positive on
all real codes (+0.469..+0.695): a functional that is 0 on the Lovász face and >0 on codes is exactly the shape a
gap proof needs, but only finite-n evidence exists.

**F4 [Lasserre level 2].** Only two data points in this slice: "Las_3^+ exact 10 on C7², ≤34.1899 on C7³" (from
older stages) and "Las_2+CLQ on C7³ ∈ [33.90,34.20] > 10ϑ, failing submultiplicativity" (synth/cycle19 §3.2).
The "Las_1.5 (3/7)^d cliff" is named but not analysed here. Nothing in cycles 17–23 bears on the level-2 LIMIT
[3.2721, ϑ]; but U19 (complete classification of the 16,672,544 maximum sets of C7³ into 1,016 orbits) is a ready
test set for any level-2 pseudo-distribution argument at n=3.

**F5 [Fourier-shell / dilution, ghosts].** K17-1 (tensor-power blowup), RESEARCH_DECISION §B (subsampling forces
D_act ≥ e^{√n}−1; keyed selection makes all ≤o(n)-coordinate marginals uniform) are the earlier forms of the
"dilution" closure. The OA decay theorem (U16) is the cleanest ghost in the slice: sign-symmetric corner
ensembles of P3^d annihilate all fixed-order multipoles. Any new local-certificate idea should be run against the
OA(M_d,d,2,2) ensemble and the X_Lov^{⊗d} ghost first.

**F6 [Rank functionals].** Already closed again here: K18-B2 (non-field Haemers → ≥3.5 by CRT); H_7 adjacency
full rank over four fields. Consistent with the Step-19 closure.

**F7 [H_7 as a gadget — under-used].** H_7 = C7²∪E_(2,2) is a vertex-transitive (Cayley on Z_7²) graph with
ϑ'(H_7)=ϑ7² but α(H_7)=9, α(H_7⊠C7)=30, α(H_7²)≥84 (so Θ(H_7) ≥ 9.165 > α). Its C5 analogue is tight (5^m).
Because every dense C7 code tested has many E_(2,2) edges ("zero escape"), an upper bound Θ(H_7⊠…)-type statement
would transfer. It is a natural non-C7 test graph with data in Q(cos 2π/7) for the Galois-entropy program, and it
is NOT a non-vertex-transitive gadget — so by the Step-19 obstruction no finite certificate of Θ(H_7)=ϑ7² exists
either; but a certificate of Θ(H_7)<ϑ'(H_7) is not obstructed and was never attempted beyond finite α bounds.

**F8 [Amortized gluing identity].** The exact identity α(C7^m⊠H)=2^{-m}max_Y(Σ|Y_s|−Σ d_m(J_x)) with the numeric
target 4.972337 vs Lovász 4.745321 was restated five cycles running and never attacked as an all-n statement.
With the Θ_fiber hierarchy (U11, exact collapse to the cycle3_atlas equation x^d ≥ A+tx at d−k=1) there is now a
second exact description of the same quantity; d−k=2 (non-perfect induced subgraphs of C7²) is the first
genuinely new case and was left at a witness.

**F9 [Linear side].** The UT-staircase barrier + K18-A3 say precisely what a proof of Θ_lin<ϑ needs (mass outside
A2(M); beyond single-basis ϑ′). Option 19-A (basis change among the C(2d+m3,d) parity-check bases) was the
proposed escape and was dropped for policy, not mathematics.

**F10 [Lower bound].** The construction side is healthy but is "inching" (gains 1e-10..1e-9 on the 700th root);
the structural facts worth keeping are the rigidity certificates (shared3/4) and that all low-dimensional
attempts (d=6,7,8) stay below record gates. Nothing here suggests a route to a qualitatively higher rate.

## 8. Objects and data on disk (reusable)

- Record packets (schema shannon-c7-700d-physical-delta-v1 / stage26-cycleNN-joint-physical-v1; keys M, root,
  factors, books, upstream_pins): primal/cycle19_recovery/joint_physical_c19.json (82 factors) …
  primal/cycle23_recovery/joint_physical_c23.json (567 factors, 47,208 pts, 1.7 MB). Verifiers:
  primal/cycle5_physical/verify.py (upstream), synth/cycle5_review/check_physical.py (independent); both need
  external repos ahmed@312ee77f931dfef8236a60d63e6828c9f71e71d8 and sparks@708730d9ba17032513c8e515c315d2201c7fe967.
  Replay outputs: synth/cycle{19..23}_recovery/synth_check_physical_cNN_out.json (contain the 360-digit M).
- Search engines (source only; binaries deleted): primal/cycle19_recovery/lr1_nuclear_huge_ils.cpp (bit-sliced ILS),
  lr1_cascade_record_breaker.py (soft-blocker cascade), lr1_aut_and_367_strike.py (Aut(C7^5) FFT sweep);
  cycle20 lr1p_2slot_split_and_slide.py; cycle21–23 lr1pp/lr1ppp/lr1p4_cpp_turbo_engine.cpp (splits/slides/cascades),
  *_dinic_bridge.py / lr1pp_mincut_and_export.py (weighted bipartite min-cut role transfer). Move logs:
  lr1_cascade_summary.json (620 moves), lr1p_cycle20_summary.json (892 moves).
- Codes: C7^6 1,109-point code (lr2p4_d6_d7_windows.json key d6_best_coords); multi-zone windows d=3,4,5 with
  region_points (lr2ppp_multizone_windows.json); Keller G_{8,2} 256-clique and 15 torus-window experiments
  (lr2_keller_d8_and_torus_windows.json); Z_14 witnesses (lr2p_*.json, lr2ppp_z14_d8_twins.json); 36 367-crystals
  (summary only).
- Linear-code matrix zoo with F_q3, |S_M|, ϑ, ϑ′: primal/cycle17_quorum/forge17b_minsumset_fq3_and_gl4_bosses.json
  (15 bosses), primal/cycle18_quorum/forge18b_alld_18a1_falsifier.json (12 matrices + S_n family).
- Tensor-stable diagnostics on 17 codes (Φ_q3, E(C), Φ_Lov, Liouville floors):
  primal/cycle17_quorum/forge17a_option17b_tensor_stable_xray.json.
- Independent interval-arithmetic auditors (self-contained, mpmath only; reusable as calculators):
  synth/cycle17_quorum/audit_cycle17_frontier.py (Galois/β-expansion, k=6 F10 witness),
  synth/cycle18_quorum/audit_cycle18_{dual,frontier}.py (zero-LP Lovász/Schrijver certificates on G_M),
  synth/cycle20_recovery/audit_cycle20_frontier.py (980 ten-codes of C7², COP(α), Ψ KKT),
  synth/cycle20–23_recovery/audit_cycleNN_dual.py (P3^d independent-set profile DPs: 87 types d=3, 12,999 quad
  types d=4, 1,828 radial profiles d=5, 27,338 sup-profiles d=6; NONPSD-QV evaluation),
  synth/cycle21_recovery/audit_cycle21_frontier.py (Ψ_{d,k} full-grid KKT, 30-class transfer matrix, K2-cover),
  synth/cycle22_recovery/audit_cycle22_frontier.py (H_7, classification replay of 33-sets of C7³, Z_Bridge2),
  synth/cycle23_recovery/audit_cycle23_frontier.py (α(H_7⊠C7)=30 BFS, 588 nine-sets, F_p ranks).
- Summary documents: integration/RESEARCH_DECISION.md (state at cycle 23 + cycle ≤5 layers), HISTORY_HANDOFF.md
  (pre-cycle-3 history + 5 corrections), STANDING_RESEARCH_PROMPT.md (frozen at cycle 5).
