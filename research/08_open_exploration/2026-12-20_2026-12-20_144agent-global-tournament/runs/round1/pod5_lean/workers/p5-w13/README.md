# p5-w13 — Abstract Complement-Duality Bottleneck (Lean 4)

**Status:** `proved (Lean)` — `ComplementDualityAbstract.lean` compiled with
`lake env lean` from `pod5_lean/staging`, `exit_code=0`; all declared theorems
depend only on `[propext, Classical.choice, Quot.sound]`.

## What is proved in Lean

`ComplementDualityAbstract.lean` imports only `ShannonC7.Defs` and Mathlib. It
does **not** import `ShannonC7.StructuralBounds` and does not define or import
Lovász theta. Everything is in namespace `ShannonC7.ComplementDualityAbstract`.

1. `diag_isIndepSet` — for any finite type with decidable equality and any
   `G : SimpleGraph V`, the diagonal `Finset.univ.image (fun v => (v, v))`
   is an independent set in `G ⊠ Gᶜ`.
2. `card_le_prod_compl_indepNum` — `Fintype.card V ≤ (G ⊠ Gᶜ).indepNum`.
3. `AbstractSubmultFunctional` — local structure with fields
   `val`, `ge_indepNum : (G.indepNum : ℝ) ≤ val G`, and
   `submult : val (G ⊠ H) ≤ val G * val H`.
4. `val_nonneg` — `0 ≤ F.val G`.
5. `card_le_mul_val_compl` — `(Fintype.card V : ℝ) ≤ F.val G * F.val Gᶜ`.
6. `card_lt_mul_of_val_lt` — on nonempty `V`, if `F.val G < t` and
   `F.val Gᶜ ≤ t'`, then `(Fintype.card V : ℝ) < t * t'`.
7. `card_div_lt_val_compl` — on nonempty `V`, if `F.val G < t`, then
   `(Fintype.card V : ℝ) / t < F.val Gᶜ`.
8. `val_compl_gt_of_mul_le_card` — on nonempty `V`, if `F.val G < t` and
   `t * t' ≤ (Fintype.card V : ℝ)`, then `t' < F.val Gᶜ`.
9. `complement_duality_squeeze` — contradiction form: on nonempty `V`,
   `F.val G < t`, `F.val Gᶜ ≤ t'`, and `t * t' ≤ Fintype.card V` are jointly
   inconsistent.
10. `fin_card_le_mul_val_compl`, `fin_card_div_lt_val_compl` — specializations
    to `Fin (n + 1)` (any positive size): `((n + 1 : ℕ) : ℝ) ≤ F.val G * F.val Gᶜ`
    and `((n + 1 : ℕ) : ℝ) / t < F.val Gᶜ` when `F.val G < t`.

The `t`-positivity needed for the squeeze is derived, not assumed: from
`0 ≤ F.val G < t` we get `0 < t`; nonemptiness gives `0 < Fintype.card V`, and
`card ≤ F.val G * F.val Gᶜ` forces `0 < F.val Gᶜ`.

## What is only documentation / not claimed

- This is a scratch-only reusable reduction, not a candidate for the Θ(C₇)
  upper-bound gate: `is_candidate=false`, `gate_passed=false`.
- No new Θ(C₇) bound, no claim about Vrana's cone, and no numerical result is
  asserted here. The module is a self-contained re-proof of the existing
  complement-duality bottleneck pattern in abstract form.

## Prior art checked

- `grep` over `ShannonC7/` found:
  - `ShannonC7/StructuralBounds.lean:1622` — `card_le_prod_compl_indepNum`
    (same diagonal bound for `G : SimpleGraph V`, `[Fintype V]` only, with the
    proof using `classical`; this module re-proves it without importing that
    file and with `[DecidableEq V]` in the statement).
  - `ShannonC7/ComplementDuality.lean:33` — `SubmultGraphFunctional`;
    `:47` — `complement_duality_bottleneck` for `C₇` and `ϑ`.
  - `ShannonC7/Main.lean`, `ContinuousTorusAndCatalytic.lean`,
    `Tests/StructuralTests.lean` mention the same names.
- `scripts/archive_search.py` is broken in this macOS workspace (hardcoded
  `REPO_ROOT = /home/callard/shannon`; raises `OSError: [Errno 45] Operation
  not supported` while creating `.agents/state`). The lead confirmed this is
  expected on macOS; grep over `ShannonC7/` was used instead.

## Compile / axiom evidence

Compiled from `pod5_lean/staging` with:

```bash
lake env lean "$P/workers/p5-w13/ComplementDualityAbstract.lean"
```

Full captured output is in `ComplementDualityAbstract.lean.compile.log`
(command line, all `#print axioms` lines, `exit_code=0`). No `sorry`, `admit`,
custom `axiom`, `native_decide`, `partial`, or `unsafe` occurs in the source.
The initial draft failed only on dot-notation field projection (`F.val_nonneg`);
it was changed to `val_nonneg F` and the final compile exited `0` with no
warnings/errors and no `sorryAx`.

## Files

- `ComplementDualityAbstract.lean` — compilable Lean 4 module.
- `ComplementDualityAbstract.lean.compile.log` — exact compile log, `exit_code=0`.
- `submission.json` — machine-readable summary.
- `README.md` — this file.

## Blockers

None.
