# p5-w12 — Submultiplicative functionals as Shannon-capacity upper bounds

**Status:** `proved (Lean)` (staged, exit_code=0, no `sorry`/`sorryAx`).

## Files

- `SubmultCapacityUpper.lean` — standalone Lean 4 module, imports `ShannonC7.Defs` and
  `Mathlib` only (not `ShannonC7.ComplementDuality`).
- `SubmultCapacityUpper.lean.compile.log` — exact command, compiler output, axiom audit,
  and `exit_code=0`.
- `submission.json` — machine-readable record.

## What is proved in Lean

Namespace `ShannonC7`.

1. **`shannonCapacity_le_of_submult`** — for a finite graph `G`, a real `F`, `0 ≤ F`,
   `(G.indepNum : ℝ) ≤ F`, and
   `∀ d : ℕ, 0 < d → ((strongPow G d).indepNum : ℝ) ≤ F ^ d`, one gets
   `shannonCapacity G ≤ F`. Direct use of `ShannonC7.shannonCapacity_le` from
   `ShannonC7.Defs`.

2. **`ScratchSubmult`** — a local, universe-polymorphic graph-functional structure with
   fields
   `val : ∀ {V : Type u} [Fintype V], SimpleGraph V → ℝ`,
   `ge_indepNum : α(G) ≤ val G`, and
   `submult : val (G ⊠ H) ≤ val G * val H`.
   It is a scratch copy of the three-field interface of the repository's
   `ShannonC7.SubmultGraphFunctional` (defined in `ShannonC7/ComplementDuality.lean`),
   generalized to an arbitrary universe `u`. It is **not** claimed to be definitionally
   equal to the repository structure; `ComplementDuality` was not imported because it is
   not built in the staging tree. `ScratchSubmult.{0}` has the same three fields at
   `Type 0`.

3. **`pow_indepNum_le_of_submult`** — for `F : ScratchSubmult.{u}`, finite graph `G`,
   and `hFG : 0 ≤ F.val G`:
   `∀ d : ℕ, 0 < d → ((strongPow G d).indepNum : ℝ) ≤ (F.val G) ^ d`.

4. **`shannonCapacity_le_of_scratchSubmult`** — for `F : ScratchSubmult.{u}` and finite
   `G`: `shannonCapacity G ≤ F.val G`. Nonnegativity of `F.val G` is derived from
   `0 ≤ G.indepNum ≤ F.val G`, so it is not a separate hypothesis.

5. **`shannonCapacity_le_of_functional`** — the same bound for a bare function
   `F : ∀ {W : Type u} [Fintype W], SimpleGraph W → ℝ` supplied with pointwise
   dominance and submultiplicativity hypotheses.

Auxiliary declarations: `StrongPowPosV`, `instFintypeStrongPowPosV`, `strongPowPos`,
`strongPowIsoStrongPowPos`.

Axiom audit (from the compile log): all four named theorems depend only on
`[propext, Classical.choice, Quot.sound]`. There is no `sorry`, `admit`, custom axiom,
`native_decide`, `partial`, or `unsafe` in the module.

## Key formalization detail (trailing unit in `strongPow`)

In `ShannonC7.Defs`, `strongPow G 0 = ⊥` and `strongPow G (d + 1) = G ⊠ strongPow G d`,
so `strongPow G 1` is `G ⊠ ⊥` on `V × PUnit`, not literally `G`. A functional `F`
with only `α ≤ F` and submultiplicativity need not satisfy `F(G ⊠ ⊥) ≤ F(G)`; one only
gets `F(G ⊠ ⊥) ≤ F(G) F(⊥)`. To avoid silently assuming `F(⊥) ≤ 1` or isomorphism
invariance of `F`, the proof introduces a unit-free nested power `strongPowPos` with
`strongPowPos G 0 = G` and `strongPowPos G (d + 1) = G ⊠ strongPowPos G d`. The
induction runs on `strongPowPos` (base case `F(G) ≤ F(G)^1`, step by `F.submult`), and
the graph isomorphism `strongPowIsoStrongPowPos G d : strongPow G (d + 1) ≃g
strongPowPos G d` transfers the independence-number bound back using
`ShannonC7.iso_indepNum_eq`. This makes the three-field interface sufficient as stated,
with no extra normalization axiom on `F`.

## Prior-art check

- `scripts/archive_search.py` is broken in this macOS workspace (hard-coded
  `/home/callard/shannon` path); the lead confirmed this. Prior-art search was done with
  the grep tool over `ShannonC7/`.
- `ShannonC7/Defs.lean`: `strongPow`, `strongPowPi`, `iso_indepNum_eq`, `indepNum_mul_le`,
  `shannonCapacity_le` — reused directly.
- `ShannonC7/ComplementDuality.lean`: defines `SubmultGraphFunctional` and proves the
  complement-duality bottleneck for `C₇`, but does not state/prove the general
  capacity reduction. Not imported (staging builds only `Defs`/module dependencies).
- `ShannonC7/UniversalSOSAndTensorBarriers.lean`: `submult_pow_iter` and
  `submult_bound_c7_pow_ge_shannonCapacity_pow` treat a sequence `F : ℕ → ℝ` on powers of
  `C₇`; the present module is the general graph-functional reduction.
- `ShannonC7/Fekete.lean`: `strongPow_indepNum_mul_le`, `strongPowAddEquiv` (Fekete
  supermultiplicativity; not needed or imported here).
- `ShannonC7/Haemers.lean`: `shannonCapacity_le_haemers_rank` is an instance of the
  single-graph `shannonCapacity_le` pattern.

## What is not claimed

- No new bound on `Θ(C₇)` and no candidate for the species gate (`is_candidate=false`,
  `gate_passed=false`). This is a reusable formal reduction only.
- `ScratchSubmult` is not claimed equal to `ShannonC7.SubmultGraphFunctional`.
- `scripts/archive_search.py` could not be run to completion in this environment; see
  above.

## What failed / was killed

Nothing mathematical was killed. Early draft iterations had Lean compile errors
(instance unfolding and pair-equality rewriting); they are fixed in the delivered file,
and the final compile log has `exit_code=0` with only the three standard kernel axioms.
