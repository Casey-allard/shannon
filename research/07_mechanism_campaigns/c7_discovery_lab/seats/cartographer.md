# CARTOGRAPHER — seat memo (wall autopsy / assumption → escape map)

**Seat:** cartographer · **Date:** 2026-12-17 · **Anchor:** origin/main dd2e436
**Deliverable:** `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY_DRAFT.md` (§0 status key; §1 six holes H1–H6; §2 closed-family table; §3 assumptions-never-tested; §4 exact WHERE-THE-WALL-IS-NOT-PROVEN list W1–W19; §5 escape map; §7 smallest tests).
**Read:** SEAT_BRIEF; `docs/REASSESSMENT_2026-12-17.md`; `operation_c7_crash/PHASE5_SYNTHESIS.md` and PHASE0–4 syntheses; Step-22 ASSUMPTION/KILL/HYPOTHESIS ledgers; Round-6 `cross_theory` A19–A36; phase5 lc-proof, m1-lc, mechanism-hunter, theta-rank, p1-proof READMEs; archive line anchors in §8 of the draft; seat memos **fresh-eyes-a** and **fresh-eyes-b**.

## 0. Result in one screen

The no-go map calls five different things "closed": all-n theorems (T), finite-n numerical checks (N), inventory statements (I), absence of constructions (A), and untested entries (U). Only T is a wall. The closed-list wording leans on six load-bearing assumptions that are NOT established:

| hole | closure claim | what is actually proved | source |
|---|---|---|---|
| **H1 fixed-level Lasserre** | "no fixed-level bound beats the LP rate" | Conj L∞ (Lₜ=θ ∀ fixed t) OPEN; L₂∈[3.27208497,θ]; finite data cannot decide (S41-1); fixed-level SOS seal is a Class-A target | REASSESSMENT:31; S41 audit:50–58; Stage34 repair:113 |
| **H2 θ-ceiling** | "certified d≤4" | d=2,3,4 NUMERICAL only (d4 DNN cert eigmin −2.8e−12); d≥5 untested; all-d open (A19); even all-d would not bound Θ (A34) | STEP23:9; cross_theory:82,97 |
| **H3 Q-ψ strength-blind** | "d≤12" | 54 cells d≤12 numeric =θ^d; no exact T>0 cert; no analytic reason; d≥13 untested | STEP21_SYNTHESIS:31,36,112 |
| **H4 SDPI/entropy-power** | listed closed | H22-011 "raised (not executed)"; Door 5 never executed; only 1-D constants exist | HYPOTHESIS_LEDGER:17; archive_synth:91–97 |
| **H5 symmetry-lossless** | A12 assumed in symmetric ansätze | **false for mixed-LM** (A31: p*(2,1) 15-point support); true for convex SDP by averaging; untested for P1 / θ-ceiling q / RG | ASSUMPTION_LEDGER:16; cross_theory:94 |
| **H6 NonPerron** | "no finite-state/periodic construction reaches θ" | only excludes a SINGLE finite automaton attaining θ exactly; Fekete sequences →θ are not excluded (own Stage-33 correction) | REASSESSMENT:18; Stage33 audit:56 |

Also unproved and needing the same care (flagged in the draft): the spectral-point catalog is exhaustive (A1/A5, inventory only); θ⁴ tracial ceiling is not a theorem (TN4≥121.148858<θ⁴=121.152193); θ-rank τ(3) blocked; mixed-LM (L_int)/UB open; arithmetic n=3 open; W4/W19 in §4 of the draft.

## 1. Assumptions never tested (the explicit list requested)

C — convexity/conic completeness (no completeness theorem for conic relaxations; CT-A is one DNN cone). FL — fixed level. AP — abelian/projective (abelianization=Delsarte; no nonabelian/cocycle search; projective rank=3.5). SL — symmetry lossless. PS — product structure (P1 false .60; actual non-product minimisers exist). TP — two-point (3-point sits in level-2, corr .99915). MR — marginal realizability (no existence/no obstruction; MH-1 Λ missing). SG — spectral-gap equivalence (Hoffman bound=θ; identity Φₙ=Θₙ+2Σcⱼ²(1/λⱼ−1) is [P], but λmax<1=.9886 so no uniform gap; cⱼ orthogonality numeric). UB — uniform bias threshold (d3 kills only uniform; δ→0 phase diagram open). FS — finite state. See draft §3 table.

## 2. Mechanism cards (escape cards; template compressed)

### CAR-1 — Unseal the fixed-level Lasserre θ-ceiling (Conj L∞)
- **Claim.** ∃t≥2: Lₜ:=limₙ Lasₜ(C₇ⁿ)^{1/n}<θ ⇒ Θ<θ (AG-1); otherwise Lₜ=θ for all fixed t and the open θ-ceiling is the whole convex/SOS ladder's rate statement. **Field:** optimization / real algebraic geometry (θ-rank).
- **Exact quantifiers.** ∀ fixed t: is Lₜ=θ? Known L₁=θ, L₂≥3.27208497 (A41-1), τ=(2,3,≥3,≥3); τ(n)≤T i.o. ⇒ Θ=L_T.
- **Old no-go escaped / hidden assumption broken.** "Fixed-level Lasserre closed" (REASSESSMENT:31). Broken: finite-n data can settle an all-n limit (S41-1 proves it cannot).
- **Closure shape.** D (θ-rank dichotomy) + S.
- **Nearest prior.** AG-1 θ-rank lemma (Step23); Lemma S41-1 (Stage41). Path: a proof of Lₜ<θ is Θ<θ at once.
- **First decisive test.** τ(3) via the 423-block B₃-trivial type-Lasserre or χ=0-only block (value 33 ⇒ τ(3)=3; >33 inconclusive). Calibration: C5 must not be over-killed; G27 is Las₂-blind. **Kill:** an all-n pseudo-moment family proving Lₜ≥θ (θ-ceiling). **Tags** [Conjecture]/[Open].

### CAR-2 — Symmetry-broken θ-ceiling counterexample search
- **Claim.** Maximise the θ-ceiling functional over arbitrary q≥0 (no B₄-orbit restriction); a violation at d≤5 is a non-DNN copositive profile witness. **Field:** nonconvex optimization.
- **Exact.** ∃d≥2, ∃q≥0 with max_{a∈LP}⟨K(q),a⟩ < θ^d Δ(q) — then θ-ceiling (A19) false; quantifiers per-d/all-d.
- **Old no-go / broken assumption.** Assumes A12 (D₇≀Sₙ averaging lossless), which A31 refuted for the mixed-LM QP (15-point support). Convex SDP averaging is safe; this maximisation is not convex.
- **Closure shape.** W (spectral witness, a copositive profile object).
- **Nearest prior.** A19; A31 (cross_theory:82,94); θ-ceiling d≤4 [N] (STEP23:9). Path: a failure is a new non-DNN witness; success alone is only a no-go.
- **First decisive test.** d=2 or 3, no symmetry: start from known LP vertices and random q; compare to θ^d. Expected: no violation (d≤4 symmetric results are tight). **Kill:** an unrestricted d≤4 check with no violation, or a valid symmetrisation proof. **Tags** [Idea].

### CAR-3 — SDPI / collision-probability nonlinear inequality (merge of H4 and fresh-eyes-a #10)
- **Claim.** A nonlinear all-n inequality on distributions supported on independent sets (e.g. Σₓμₓ²≥θ^{−n}, or an SDPI entropy-power inequality on W_s) whose validity is tested off the conic ladder. **Field:** information theory (SDPI; nonlinear entropy-power).
- **Exact.** ∀n, ∀μ supported on an independent set (or the exact W_s optimizer): the inequality; equality on C5; must fail a flat random ghost.
- **Old no-go / broken assumption.** Listed "entropy/SDPI closed" but H22-011 was never executed. Broken: "linear/entropy inequalities exhaust the entropy direction".
- **Closure shape.** S (all-n sequence bound).
- **Nearest prior.** H22-011 (HYPOTHESIS_LEDGER:17); H4 (PROBLEM_ANATOMY_PHYSICS:127–131); exact 1-D SDPI spectrum s*(U±3)=cos²(π/7)=0.811745.
- **First test.** Write the inequality and evaluate it on the exact d=2 LC optimiser; require equality (not >) on C5; check θ-bound implication. **Kill:** fails on the d=2 optimizer (or on C5). **Tags** [Idea].

### CAR-4 — EXCH-θ: exchangeable local-limit consistency (MH-1)
- **Claim.** Θ=θ ⇒ a consistent exchangeable family qₖ∈Pₖ exists (πₖ₋₁qₖ=qₖ₋₁). Finite-k infeasibility ⇒ Θ<θ. **Field:** probability / exchangeable local limits.
- **Exact.** ∀k, qₖ∈Pₖ; Pₖ the θ-optimal k-block laws. quantifiers all k. The Λ normalisation must be recovered first (unrecognised in summaries).
- **Old no-go / broken assumption.** E5 was a necessity only; turned around (Phase5 mechanism-hunter). Broken: local limit is a construction target only.
- **Closure shape.** R (contradiction from Θ=θ).
- **Nearest prior.** Phase5 `mechanism-hunter` README:44–60 (MH-1), E5. Path: finite-k infeasibility directly gives Θ<θ.
- **First test.** k=2: determine P₁ (uniform), solve consistency q₂∈P₂ with π₁q₂=uniform. **Kill:** feasible k=2,3 with no pattern, or Pₖ trivial. Calibration: C5 must be consistent. **Tags** [Idea].

## 3. Falsifier I would run first

Unrestricted (no B-orbit restriction) re-optimisation of the d=2 θ-ceiling functional q≥0. It is cheap, and it simultaneously tests H2/A19 and the A12 symmetry-lossless assumption (A31). If a q<θ² appears, a whole family dies and a non-DNN copositive profile witness exists; if none appears, the d≤4 numerical θ-ceiling gets a strictly stronger verification. My H1 reading would be falsified by a pointer to an actual proof of Conj L∞ (I found none; the only all-n statements aimed at it are still open Class-A targets).

## 4. Why this is not a re-run

It does not rerun a killed computation: it names the unproved premise of a closure, its exact quantifier, and the test that would decide it. None of H1–H6 repeats a filed negative result. The six holes are in the closure *arguments* (rate limits, finite-range verification, never-executed SDPI, refuted symmetry assumption, corrected NonPerron scope), not in the numbers themselves, which I quote unchanged.

## 5. Fusion / adversarial note (read: fresh-eyes-a, fresh-eyes-b)

- **Adversarial (fresh-eyes-a #9; fresh-eyes-b #11–12, A1).** Both treat the Perron obstruction as excluding "finite-state constructions". It does not: NonPerronBarrier excludes only a single finite automaton attaining θ exactly; by Fekete a sequence of finite constructions can still approach θ. Rewrite these as a growing-state/aperiodic escape (H6), not a closure. (fresh-eyes-b #12's infinite-state Bratteli already is the correct direction.)
- **Adversarial (fresh-eyes-a #4, #18).** A symmetry-reduced SOS hierarchy repeats A12 and is the fixed-level Lasserre lane whose rate is open (H1, Conj L∞) — do not present another level as a decision. After A31 (mixed-LM p* 15-point support) symmetry reduction is known false for nonconvex QPs (safe for the SDP by averaging).
- **Fusion.** fresh-eyes-a #10 (collision-probability inequality) + fresh-eyes-b #8 (hidden-state Markov entropy rate) + H4 (SDPI) are three faces of one thing: a nonlinear all-n inequality on a distribution (or stationary process) supported on independent sets. Merge into CAR-3 and test first on the exact d=2 LC optimiser with a C5 equality check. It sits exactly in the never-executed H22-011 slot.
- **Consistent (fresh-eyes-a #5 stability; fresh-eyes-b #2).** A stability-of-θ-proof route needs the LC KKT structure (no uniform spectral gap: λmax<1=.9886); the exact spectral identity is [P] but cⱼ-orthogonality is only numeric (SG).

## 6. Proposed ledger additions (lead integrates)

`A37` fixed-level Lasserre rate equals θ for every fixed t — OPEN (Conj L∞). `A38` θ-ceiling d≤4 ⇒ all-d — OPEN, d≥5 untested, and no bound on Θ even if true. `A39` Q-ψ strength-blind for d≥13 — UNTESTED. `A40` SDPI/entropy-power closed — UNTESTED (never executed). `A42` NonPerron excludes sequences — FALSE (corrected; exact attainment only, one finite automaton). `A12` symmetry lossless — FALSE for mixed-LM (A31), untested elsewhere.

## 7. Files

- **`research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY_DRAFT.md`** — the delivered draft (main artifact).
- seat memo: this file.
