# p5-w18 — finite Gibbs/KL nonnegativity and the anti-blocking entropy functional

**Worker:** `p5-w18` (Pod 5, Lean 4 formalizer & lemma library)  
**Status:** `proved (Lean)`  
**Lean file:** `GibbsKL.lean` (208 lines, imports `Mathlib`)  
**Compile command:**

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging
lake env lean ../workers/p5-w18/GibbsKL.lean
```

The captured log is `GibbsKL.lean.compile.log`; it ends with `exit_code=0`.
Every `#print axioms` line reports only
`[propext, Classical.choice, Quot.sound]`.  The file contains no `sorry`,
`admit`, custom `axiom`, `native_decide`, `partial`, or `unsafe`.

## What is proved in Lean

All declarations live in namespace `GibbsKL`.

### 1. Elementary real-log inequalities (Mathlib wrappers)

- `log_le_sub_one {x : ℝ} (hx : 0 < x) : Real.log x ≤ x - 1`
- `one_sub_inv_le_log {x : ℝ} (hx : 0 < x) : 1 - 1 / x ≤ Real.log x`

These are convenience wrappers around
`Real.log_le_sub_one_of_pos` and `Real.one_sub_inv_le_log_of_pos`; the second
wrapper is chosen with the `1 / x` form used in the assignment.

### 2. Termwise and finite Gibbs inequalities

Definitions:

- `klDiv p q = ∑ i, p i * Real.log (p i / q i)` for a finite type `ι`.
- `entropy p = -∑ i, p i * Real.log (p i)`.
- `spectralFunctional P a = ∑ i, P i * Real.log (1 / a i)`.

Proved theorems:

- `sub_le_mul_log_div {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :`
  `p - q ≤ p * Real.log (p / q)`.
  Proof: apply `log_le_sub_one` to `q / p`, multiply by `p > 0`, and use
  `Real.log_div` to switch `log (q / p)` to `-log (p / q)`.
- `klDiv_ge_one_sub_sum (p q : ι → ℝ)`
  `(hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i) (hp_sum : ∑ i, p i = 1) :`
  `1 - ∑ i, q i ≤ klDiv p q`.
  This is a quantitative sub-probability form of Gibbs' inequality; no
  normalization of `q` is needed.
- `klDiv_nonneg (p q : ι → ℝ)`
  `(hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i)`
  `(hp_sum : ∑ i, p i = 1) (hq_sum : ∑ i, q i = 1) :`
  `0 ≤ klDiv p q`.
  This is finite Kullback–Leibler nonnegativity for strictly positive
  probabilities.
- `klDiv_self (p : ι → ℝ) (hp : ∀ i, 0 < p i) : klDiv p p = 0`.

### 3. Entropy and the anti-blocking spectral functional

- `entropy_nonneg (p : ι → ℝ) (hp : ∀ i, 0 < p i) (hp_sum : ∑ i, p i = 1) :`
  `0 ≤ entropy p`.
- `spectralFunctional_eq_klDiv_add_entropy (P a : ι → ℝ)`
  `(hP : ∀ i, 0 < P i) (ha : ∀ i, 0 < a i) :`
  `spectralFunctional P a = klDiv P a + entropy P`.
- `spectralFunctional_ge_entropy_add_one_sub_sum (P a : ι → ℝ)`
  `(hP : ∀ i, 0 < P i) (ha : ∀ i, 0 < a i) (hP_sum : ∑ i, P i = 1) :`
  `entropy P + (1 - ∑ i, a i) ≤ spectralFunctional P a`.
- `spectralFunctional_ge_entropy (P a : ι → ℝ)`
  `(hP : ∀ i, 0 < P i) (ha : ∀ i, 0 < a i)`
  `(hP_sum : ∑ i, P i = 1) (ha_sum : ∑ i, a i ≤ 1) :`
  `entropy P ≤ spectralFunctional P a`.
- `spectralFunctional_nonneg (P a : ι → ℝ)`
  `(hP : ∀ i, 0 < P i) (ha : ∀ i, 0 < a i)`
  `(hP_sum : ∑ i, P i = 1) (ha_sum : ∑ i, a i ≤ 1) :`
  `0 ≤ spectralFunctional P a`.

In particular, for any strictly positive `a` satisfying `∑ i, a i ≤ 1`
(a finite sub-probability vector) and any strictly positive probability
vector `P`, Lean proves `0 ≤ ∑ i, P i * log (1 / a i)`.  This is the
pointwise anti-blocking functional direction: if `C(G) ⊆ STAB(G)^∘` is
nonempty and every `b ∈ C(G)` satisfies `∑ i, b i ≤ 1` (in fact every
`b ∈ STAB(G)^∘` has this property), then each candidate vector has
nonnegative functional value.  The theorem is stated at the vector level,
without a graph-specific definition of `C(G)` or of a minimum over a family.

### 4. Two-point Bernoulli KL formula

- `bernoulli (p : ℝ) : Fin 2 → ℝ := fun i => if i = 0 then p else 1 - p`.
- `klDiv_bernoulli (p q : ℝ) :`
  `klDiv (bernoulli p) (bernoulli q) =`
  `p * Real.log (p / q) + (1 - p) * Real.log ((1 - p) / (1 - q))`.
- `klDiv_bernoulli_nonneg {p q : ℝ}`
  `(hp0 : 0 < p) (hp1 : p < 1) (hq0 : 0 < q) (hq1 : q < 1) :`
  `0 ≤ p * Real.log (p / q) + (1 - p) * Real.log ((1 - p) / (1 - q))`.

## Hypotheses and limits (honest scope)

- **Strict positivity.** All KL/entropy/functional theorems assume
  `0 < p i`, `0 < q i`, `0 < P i`, and `0 < a i`.  No boundary convention
  for `0 * log 0` or `log (1 / 0)` is asserted.  The positivity hypotheses
  are explicit in each signature above.
- **Normalization.** `p` (and `P`) is assumed to sum to `1`; `q` is allowed
  to have `∑ q ≤ 1` in the quantitative corollary, and `a` is allowed to
  have `∑ a ≤ 1` in the anti-blocking corollary.  No unproved converse is
  stated.
- **Wrappers are not new mathematics.** The two log-inequality theorems are
  named wrappers around existing Mathlib results; the finite-table Gibbs/KL
  results, the entropy decomposition, and the anti-blocking functional
  corollary are the substantive Lean additions here.
- **No Θ(C₇) bound claimed.** This is a lemma-library deliverable for
  Target (b), not a candidate upper bound and not a proof about `C₇`.
  `is_candidate=false`, `gate_passed=false`.
- **No equality characterization.** The file does not prove
  `klDiv p q = 0 ↔ p = q`; that is a possible extension, not claimed here.

## Prior-art / duplicate check

- `grep` over the read-only `ShannonC7/` tree found no existing `KL`,
  `Kullback`, `Gibbs`, `entropy`, or `log_le_sub_one` declarations.
- `scripts/archive_search.py` is unusable in this macOS workspace because it
  hard-codes `REPO_ROOT = /home/callard/shannon`; its FTS database
  `memory/ARCHIVE_INDEX.sqlite` was queried read-only as a substitute.
  The `ShannonC7/` Lean entries had no hits for `Kullback`, `Gibbs`,
  `entropy`, or `log_le_sub_one`; hits for `KL` were unrelated substring
  matches in `AlphaC7Cube.lean`.
- Mathlib v4.32.2 does provide `Real.log_le_sub_one_of_pos`,
  `Real.one_sub_inv_le_log_of_pos`, and measure-theoretic
  `InformationTheory.KullbackLeibler.klDiv`; this file uses the former two
  via explicit wrappers and provides a finite real-vector KL development
  (`klDiv` in namespace `GibbsKL`) rather than duplicating the measure API.

## What failed / was fixed

The first draft compile failed at `sub_le_mul_log_div` because `field_simp`
already closed the auxiliary rational identity and the following `ring`
reported `No goals to be solved`; this was a tactic-script issue only.
Removing the redundant `ring` produced the final clean compile
(`exit_code=0`, allowed axioms only).  No statement was weakened or dropped.

## Axiom evidence (from compile log)

```text
'GibbsKL.log_le_sub_one' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.one_sub_inv_le_log' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.klDiv_ge_one_sub_sum' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.klDiv_nonneg' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.entropy_nonneg' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.spectralFunctional_eq_klDiv_add_entropy' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.spectralFunctional_ge_entropy_add_one_sub_sum' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.spectralFunctional_nonneg' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.klDiv_bernoulli' depends on axioms: [propext, Classical.choice, Quot.sound]
'GibbsKL.klDiv_bernoulli_nonneg' depends on axioms: [propext, Classical.choice, Quot.sound]
```
