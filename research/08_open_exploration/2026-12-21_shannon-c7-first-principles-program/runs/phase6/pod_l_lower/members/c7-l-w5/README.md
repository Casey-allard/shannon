# c7-l-w5 — Phase 6: exhaustive CSP lift test for size-22 row-fibre patterns

Worker `c7-l-w5`, Pod L, Phase 6. Read `PHASE5_SYNTHESIS.md` and phase-5
README/outputs/scripts. Wrote only under this member directory; no git,
installs, subagents, binaries; Python
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** Settle `α(Q²) ∈ {21,22}`. This worker found **no 22-set**; all
145 collected feasible size-22 row-fibre patterns are **exhaustively UNSAT**
for lifts. Certified interval `21 ≤ α(Q²) ≤ 22` (Phase-4 lower/upper) is
unchanged, not improved to a proof of 21.

## 1. Exhaustive CSP over collected size-22 patterns

`scripts/exhaustive_csp.py`, `outputs/exhaustive_csp.json`,
`outputs/exhaustive_csp.log`, `outputs/phase6_summary.txt`:

- **Patterns.** 145 unique size-22 row-fibre row-count patterns `m`
  (length 49, `Σm=22`, `Σ_{x∈C}m_x≤4` for all 1379 maximal cliques of Q)
  were collected from phase-5 enumerations:
  * w3 `m22_enumerate.json`: 67 orbit patterns;
  * w1 `size22_orbits_m012.json`: 44 orbit patterns;
  * this worker phase-5 `orbits22.json` (12) + `extra22_orbits.json` (22):
    34 binary support patterns.
  Shapes: **134 binary** (`22` rows of size 1); **11 integer** patterns with
  `m_x=2`: 6× `{1:20,2:1}`, 2× `{1:18,2:2}`, 3× `{1:16,2:3}`.
- **Exact reduction.** Every pattern `m` expands to a 22-vertex graph `H_m`:
  row `x` contributes `m_x` copies; two distinct copies are adjacent iff they
  come from the same row or from Q-adjacent rows. A 22-set lift is exactly a
  graph homomorphism **`H_m → complement(Q)`**: assign each copy a label in
  `Z7²`, with every edge label difference outside `T=S_H∪{0}`. (This covers
  both binary and `m_x=2` cases uniformly.)
- **Exhaustive solver.** 49-bit domain arc-consistency propagation + MRV
  backtracking, fixing one maximum-degree vertex to label 0 by translation
  symmetry; no heuristic node cap (safety deadline 10 s/pattern).
- **Result: all 145 patterns UNSAT** (exhaustive), total 43,793 search nodes,
  maximum 40,097 nodes per pattern, total 10.3 s. No SAT lift, no 22-set
  witness, no lift to 1078 words in C7⁶.
- **Coverage caveat.** 145 unique pattern vectors are not a certified
  complete list of `Aut(Q)`-orbits of feasible size-22 row patterns
  (phase-5 enumerations were incomplete); orbit duplicates across sources were
  not all removed. Hence this is **not a proof of `α(Q²)≤21`** and
  `α(Q²)∈{21,22}` remains open. What is proved: every one of these 145
  patterns has no lift; none of the three source enumerations yields a 22-set.

## 2. Rate / theta-tightness context

- If `α(Q²)=21`: pure Q²-block product rate `√21 = 4.582575695`.
  If `α(Q²)=22`: rate `√22 = 4.690415760`.
  Both `< θ(Q)=5.216754753`; product families capped at `√22`.
  `θ(Q²)=27.214530` remains far above the finite bounds.
- **H3 note (Phase-5 synthesis, corrected).** The earlier numeric claim
  `ρ₂(Q)≤4.00657` is not an exact PSD certificate; the rigorous statement is
  the disjunction `ρ₂(Q)≥4.0987803` OR H3 with `C≤5/4` fails. Exact universal
  lower bound `C≥5/4` (from C5²); if `ρ₂(Q)=4` exactly then `C≥21/16=1.3125`.
  New proved size-dependent bound
  `ρ₂(G⊠H)≤min(|G|/ρ₂(G),|H|/ρ₂(H))·ρ₂(G)ρ₂(H)`. H3 universal open.
  Conditional: if `ρ₂(Q)=4` exactly and H3 holds with
  `C<θ(Q)/4=1.3041887` (e.g. `C=5/4`), then `F₂(Q)≤4C≤5<θ(Q)`,
  refuting the equality route for Q, not giving a C7 upper bound.
- `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ` one-way remains the open equality target.

## 3. Files / reproduce

- `scripts/exhaustive_csp.py` → `outputs/exhaustive_csp.{json,log}`
- `outputs/phase6_summary.txt`
- `README.md`, `submission.json`

Run with `PER_DEADLINE=10.0 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/exhaustive_csp.py`.
