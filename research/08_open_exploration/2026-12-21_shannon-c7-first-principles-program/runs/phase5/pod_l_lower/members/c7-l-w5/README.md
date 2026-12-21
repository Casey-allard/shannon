# c7-l-w5 — Phase 5: targeted 22-set search via row-fibre patterns

Worker `c7-l-w5`, Pod L, Phase 5. Read `PHASE4_SYNTHESIS.md` and phase-4
README/outputs. Wrote only under this member directory; no git/installs/
subagents; Python `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** `Q = Q_H` (`H=<(1,2,3)>`), 49 vertices, `α(Q)=4`,
`θ(Q)=5.216754752740535`; certified `α(Q²) ∈ {21,22}` (Phase 4).
This worker found **no 22-set**; `α(Q²) ∈ {21,22}` is unchanged, not
exhaustively settled. No `Θ(C7)` claim.

## 1. Binary size-22 row-fibre supports

`scripts/search22.py`, `scripts/lift_orbits22.py`, `scripts/lift_extra22.py`,
`outputs/orbits22.json`, `outputs/extra22_orbits.json`,
`outputs/lift_orbits22.json`, `outputs/lift_extra22.json`:

- **Support enumeration and orbit reduction.** Binary clique-feasible size-22
  row supports satisfy `Σm=22`, `Σ_{x∈C}m_x≤4` over all 1379 maximal cliques.
  * The 3381 supports obtained by deleting one row from the 147 size-23
    `Aut(Q)`-orbit supports collapse to **12 `Aut(Q)`-orbits**.
  * 25 additional supports (the lead's clique-feasible example
    `[0,1,4,5,9,11,14,17,19,23,24,26,27,29,32,35,38,39,41,44,45,47]` plus 24
    random MILP supports) collapse to **22 additional `Aut(Q)`-orbits**,
    induced `Q`-edge counts `113..120`. The lead's example is representative
    of one of these orbits (lift tested, UNSAT by our search too).
  * `Aut(Q)` has order 294 = translations 49 × GL stabilizer 6; liftability
    is `Aut(Q)`-invariant, so one rep per orbit suffices.
- **Lifting criterion.** For 0/1 support `S0` of size22, a 22-set
  `{(x,f(x))}` is equivalent to a graph homomorphism
  `Q[S0] → complement(Q)` (edge label differences outside `T=S_H∪{0}`).
- **Search results.**
  * all 12 orbit reps from 23-removals: min-conflicts 2.0 s + forward-checking
    backtracking 1.2 s each → **no lift**;
  * all 22 extra orbit reps: min-conflicts 1.2 s + backtracking 0.8 s each →
    **no lift**;
  * earlier `search22.py`: 272 raw candidates tested with 0.2+0.25 s budgets
    (including 9 random supports) → no lift.
  No 22-set was found, so no exact 231-pair verification/lift to 1078 words in
  `C7^6` was triggered.

## 2. Integer row-fibre patterns with `m_x ≥ 2`

`outputs/int_patterns.txt`: 11 distinct integer clique-feasible patterns with
sum 22 and some `m_x≥2` were generated (MILP with a random forced vertex
`m_v≥2`). All have `max m_x=2`, with 19–21 rows and 1–3 rows of size2.
A generic set-valued min-conflicts lift was implemented: each row gets an
independent set `S_x⊂Z7²` of size `m_x` (size-2 domains = 539 nonadjacent pairs
in Q), adjacent rows must be cross-separated (`y−y'∉T` for all pairs).
All 11 patterns tested at 0.6 s each: **no lift found**.
No exhaustive integer-pattern orbit enumeration was performed.

## 3. Coverage and remaining search space

`outputs/phase5_coverage.txt`:

- Tested, up to `Aut(Q)` transitivity: 12 binary orbits (23-removal family) +
  22 extra binary orbits + 11 integer patterns.
- **Not exhaustive:** all `Aut(Q)`-orbits of all clique-feasible size-22 row
  patterns (binary and `m_x≥2`) have not been enumerated. Remaining search
  space is exactly those orbits, each lifting to a finite CSP
  (`Q[S0]→complement(Q)` for 0/1; set-valued hom for `m_x≥2`). No proof of
  `α(Q²)≤21` was obtained.
- Phase-4 ILS from the verified 21-set found no 22-set (20 s, 49,471
  iterations); phase 5 did not run a longer ILS.

## 4. All-n / theta-tightness context (conditional)

- If `α(Q²)=21`: pure Q²-product rate `√21=4.582575695`.
  If `α(Q²)=22`: rate `√22=4.690415760`.
  Both are strictly below `θ(Q)=5.216754753`; product families are capped at
  `√22` even in the best case. `θ(Q²)=27.214530` remains far above
  `α(Q²)≤22` (finite defect).
- **H3 note (from Phase 4 synthesis):** if `ρ₂(G⊠H) ≤ C ρ₂(G)ρ₂(H)` with
  `C < θ(Q)/4 = 1.3041887` (e.g. `C=5/4`), then `F₂(Q) ≤ 4C ≤ 5 < θ(Q)`,
  which would refute the equality route for Q (not give a C7 upper bound).
  H3 is open; `ρ₂(Q)=α(Q)=4` numerically.
- `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ` one-way remains the open equality target.

## 5. Files / reproduce

- `scripts/search22.py` → `outputs/search22.{json,log}`
- `scripts/lift_orbits22.py` → `outputs/orbits22.json`, `outputs/lift_orbits22.{json,log}`
- `scripts/lift_extra22.py` → `outputs/extra22_orbits.json`, `outputs/lift_extra22.{json,log}`
- `outputs/int_patterns.txt`, `outputs/phase5_coverage.txt`
- `README.md`, `submission.json`

Run with the pinned Python command; the orbit-lift scripts respect
`LOCAL_PER` / `BT_PER` budgets used in the saved runs.
