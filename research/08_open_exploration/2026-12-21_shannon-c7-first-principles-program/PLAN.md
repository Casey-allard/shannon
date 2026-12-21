# Program plan — solve Θ(C₇), from proof obligation to invention

**Start:** 2026-12-21. **Base commit:** `107bf1c6` (plus concurrent repo state).
**Predecessor reads (do not repeat their closed families):**
`DIAGNOSIS.md` here; repo `PLAN.md`, `HANDOFF.md`, `memory/WORKING_STATE.md`;
campaign READMEs and `SYNC_02` from the 2026-12-21 lower/quantum and
quantum-decision/d10 campaigns. Treat all prior work as a map of barriers and
laboratory data, not as a prohibition on genuinely new objects.

## What we are trying to produce

A completed proof of one of:

- **strict branch:** a new all-`n` multiplicative upper-bound functional
  evaluated at `C₇` (or a tensor spectral point evaluated at a non-product
  `C₇`-fitting tensor) strictly below `ϑ(C₇)=3.3176672073940954`; or
- **equality branch:** an asymptotic independent-set construction reaching
  `ϑ(C₇)`; or
- **collapse theorem:** an equivalent structural theorem that identifies
  `Θ(C₇)` with a computable value and proves that value.

A finite numerical improvement is not the goal by itself. It is a laboratory
signal to be converted into an all-`n` theorem or an explicit new invariant.

## Team structure (first tranche: six pods × six agents = 36)

Each pod has a lead and five direct workers. The small roster is deliberate:
this is a slow, high-context theory program, not a fresh blind swarm. Pods may
be expanded only when a candidate becomes concrete enough for parallel proof
work. Every pod keeps a ledger: object → definition → laws → calibration →
falsifier → blocking lemma → status.

- **Pod S — Spectral-point / weighted-C5 / graph-limit upper bounds.**
  Construct a new monotone multiplicative graph parameter `φ` (or a
  type-adaptive spectral point). Study graph-limit/closure constructions and
  entropy/type functionals. **Phase-0 correction:** the weighted-C5 type gap is
  NOT a proved route to Θ(C7)<θ (the recorded inequalities put Θ_w(P*) on the
  lower-bound side; see `PHASE0_SYNTHESIS.md` and `PV-CORR-WC5-01`). Deliver a
  fully defined object and the
  first exact finite calibration, or a precise theorem showing an obstruction.
- **Pod T — Tensor geometry / non-product C7-fitting tensors.**
  Attempt the direct question: a non-product `C7`-fitting tensor `T` and a
  geometric/ordinary tensor spectral point `φ` with `φ(T)<ϑ(C₇)`. Use the
  supplied *Arithmetic tensor geometry* paper only as one tool. Develop new
  functionals from its definitions; test non-natural fitting tensors.
- **Pod L — Lower-bound / equality architecture.**
  Construct an all-`n` independent-set family whose rate approaches θ, or prove
  a structural limit theorem. Study recursive/homomorphism/arithmetic
  constructions, gauge/quotient routes, and the newest external row-dependent
  substitution ideas. Produce a candidate family and its first exact
  verifiable lemma.
- **Pod E — Entropy/global-optimization (C1/SP/G2 and neighbours).**
  Seek a new all-`n` entropy inequality or minimizer theorem that gives Θ<θ.
  Also revisit the mixed Lovász–Motzkin
  proportional-rank kernel leads at the level of new proof objects.
- **Pod A — Nonconic algebraic/combinatorial invariants.**
  Develop a new algebraic invariant (PSD sign-rank/box secant, group-algebra
  valuation, hypergraph/association-scheme bound, or other) with all-`n`
  multiplicativity and a rigorous C₇ evaluation. Highest-upside, most likely
  to fail at definition; demand formal laws before computation.
- **Pod V — Adversarial proof/verification and synthesis.**
  Independent auditor for all new definitions/lemmas; guards against finite-level
  overclaim, wrong normalization, non-multiplicative "spectral points" and
  prior-art duplication. Maintains the claim ledger, calibrates on C5/G27, and
  turns surviving fragments into a coherent proof plan.

The first tranche can be run with only these six leads plus a mandatory worker
capacity **only when needed**. Every agent writes only in their own pod dir
under `runs/<round>/`; all claims are evidence-linked. No git by teammates.

## Phase plan (open-ended; repeatable rounds)

### Phase 0 — Diagnose the exact object (current)

- Write one-page definitions for each candidate: domain, normalization,
  monotonicity, multiplicativity, evaluation target, calibration.
- Identify the exact missing lemma (not "prove a bound").
- Produce a short ledger `LEDGER.md` with live/dead/blocked entries.

### Phase 1 — Free invention before prior-art gates

- Each pod proposes at least one genuinely new candidate object/mechanism.
- State its laws as mathematics; test on C5 (must recover √5 where relevant),
  G27 (7 vs 9), and one C7 finite level.
- No archive query may be used as an automatic stop; prior hits are diagnostic.

### Phase 2 — Falsification and structural simplification

- Try to refute every new object at d≤4 or by an exact identity/composition law.
- Simplify the object to its minimal definition; if it collapses to θ/fractional
  Haemers/known closure, state the exact reduction and stop that branch.
- Independent Pod V reproduces the key computation exactly or by two solvers.

### Phase 3 — Build the proof bit by bit

- For survivors: prove the law, find an explicit finite certificate, prove the
  all-`n` passage.
- If a gap appears, isolate the missing lemma and run a dedicated micro-round.
- Any claimed solution must be a complete logical chain with exact witnesses,
  not a numerical sign.

### Phase 4 — Assemble, verify, and (only then) announce

- Pod V certifies the complete implication from definitions to conclusion.
- Root writes the final claim and commits only checked material.

## Success and honesty contract

- We may finish a round with only structural lemmas or a refuted subclass; that
  is progress if recorded precisely.
- A complete solution requires an actual proof. No stepping stone will be
  reported as the solution.
- "No arbitrary caps": when a lead is live, continue it as long as it produces
  testable progress; when a mechanism is killed, record the exact reason and
  move to another live object.

## Immediate first action

Run `DIAGNOSIS.md` Phase 0. Pod leads must each produce:
1. `OBJECT.md` — one candidate mechanism and its five laws;
2. `CALIBRATION.md` — C5/G27/small-d exact checks;
3. `BLOCKER.md` — the one missing lemma;
4. `LEDGER.md` — status of all ideas in the pod.

Only after those is a large computation justified.
