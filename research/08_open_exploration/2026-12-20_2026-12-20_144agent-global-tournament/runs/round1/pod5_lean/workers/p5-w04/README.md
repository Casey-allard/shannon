# p5-w04 — Finite-power exact & record certificates inventory

**Worker:** `p5-w04` (Pod 5, Lean 4 formalizer & lemma library)
**Assignment:** inventory the finite-power record modules + standalone compiled
exact-arithmetic Lean module `FinitePowerArithmetic.lean`.

## Proved in Lean (`FinitePowerArithmetic.lean`, compile exit 0)

`FinitePowerArithmetic.lean` is **Mathlib-only** (`import Mathlib.Tactic.NormNum`),
imports no `ShannonC7` record module and no `ShannonC7.Defs`. It compiles in
isolation with `lake env lean` from `pod5_lean/staging/` (exit code `0`), no
`sorry`/`admit`/custom axiom/`native_decide`/`partial`. `#print axioms` for the
audited theorems reports only `[propext, Classical.choice, Quot.sound]`.

It proves 46 arithmetic theorems about the exact finite-power numbers named in
`ShannonC7/Main.lean`, including:

- sandwich consistency and upper-bound improvements:
  `pow4_lower_le_upper : 108 ≤ 114`, `pow5_lower_le_upper : 367 ≤ 399`,
  `pow4_upper_lt_baseline : 114 < 115`, `pow5_upper_lt_baseline : 399 < 401`;
- strict lower-bound count chain:
  `pow4_lower_lt_pow5_lower`, `pow5_lower_lt_pow6_lower`,
  `pow6_lower_lt_pow8_lower : 1109 < 12119`, `pow8_lower_lt_pow9_lower`,
  `pow9_lower_lt_pow10_lower`, `pow10_lower_lt_pow15_lower`,
  `pow15_lower_lt_pow16_lower`, `pow16_lower_lt_pow17_lower`,
  `pow17_lower_lt_pow18_lower`, `pow18_lower_lt_pow19_lower`,
  `pow19_lower_lt_pow20_lower`, and
  `pow20_w26_strict_improvement : 18184254657 < 18184849857`;
- Stage 21 upgrades: `pow8_s21_improves : 12119 < 12143`,
  `pow9_s21_improves : 39652 < 39676`, `pow9_s21c2_improves : 39676 < 39684`,
  `pow18_s21c2_improves : 1638223423 < 1643048719`,
  `pow19_s21c2_improves : 5352795852 < 5359696580`;
- exact `α(C₇^⊠1) = 3` / small-power relations:
  `pow1_sq_lt_pow2 : 3^2 < 10`, `pow2_mul_pow1_lt_pow3`,
  `pow3_mul_pow1_lt_pow4`, `pow4_mul_pow1_lt_pow5`,
  `pow5_mul_pow1_lt_pow6 : 367*3 < 1109`, `pow2_mul_pow3_lt_pow5`,
  `pow3_sq_lt_pow6`, `pow4_sq_lt_pow8`, `pow5_sq_lt_pow10`,
  `pow10_sq_lt_pow20`, `pow15_beats_pow5_cube`, `pow16_beats_pow8_sq`,
  `pow18_beats_pow6_cube`, `pow20_beats_pow4_fifth`,
  `pow20_w26_beats_pow10_sq`, and trivial-growth comparisons
  `trivial_pow6_lt_record`, `trivial_pow8_lt_record`, `trivial_pow20_lt_record`;
- exact rational root certificates:
  `pow2_root_rational_cert : (316/100)^2 < 10`,
  `pow3_root_rational_cert : (318/100)^3 < 33`,
  `pow4_root_rational_cert : (16/5)^4 < 108`,
  `pow5_polak_schrijver_rational_cert : (325786596/100000000)^5 < 367`,
  `pow5_polak_schrijver_cross_mul`;
- combined entry points `finite_power_integer_summary` and
  `finite_power_rational_summary`.

All 47 arithmetic facts were first checked in exact Python (`check_arithmetic.py`,
`fractions.Fraction`; output `check_arithmetic.output.txt`, `ALL_PASS=True`).
None of these arithmetic lemmas is a graph-theoretic finite-power bound: the
bounds themselves are the existing compiled theorems in `SmallPowers`,
`AlphaC7Cube`, `FinitePowerUpper`, `AlphaC7Quad`, `Pow6Lower`, `Pow8Lower`,
`Pow9Lower`, `Pow20Lower`, `Pow15to19Lower`.

## Documented only (`inventory.json`)

`inventory.json` covers the requested modules: `SmallPowers`,
`FinitePowerUpper`, `AlphaC7Cube`, `AlphaC7Quad`, `Pow6Lower`, `Pow8Lower`,
`Pow9Lower`, `Pow20Lower`, `Pow15to19Lower`, and the requested `Pow10Lower`.
For each present module it records role, public entry theorems, declaration
counts (private included, parsed while stripping `set_option … in` prefixes),
key definitions/tables, reusable pieces and compile-weight notes.

Key inventory findings:

- **`ShannonC7/Pow10Lower.lean` does not exist.** `ShannonC7/Pow20Lower.lean`
  proves both the d = 10 and d = 20 lower bounds
  (`alpha_c7_pow10_ge_134753`, `alpha_c7_pow20_ge_18184254657`); Main.lean
  imports `Pow20Lower` and exposes `c7_pow10_lower` from it.
- Heavy modules: `AlphaC7Cube` = 5,684 lines / 389 declarations but only two
  public theorems (`alpha_c7_pow3_le`, `alpha_c7_pow3`); `AlphaC7Quad` =
  29,208 lines / 7,085 declarations and only two public theorems
  (`alpha_c7_pow4_le_114`, `alpha_c7_pow5_le_399`), with all internals private
  inside `ShannonC7.QuadCoreTest`.
- `Pow8Lower` holds the reusable `SepFamily` block/list/composition engine
  used by `Pow9Lower`, `Pow20Lower`, `Pow15to19Lower` and later waves.
- Raw counts increase strictly, but per-dimension roots do not: exact checks
  show `367^6 > 1109^5` (so `367^(1/5) > 1109^(1/6)`) and
  `49496279^16 > 150928469^15`.
- `scripts/archive_search.py` is broken in this macOS workspace (hardcoded
  `/home/callard` paths; `FileNotFoundError` on `.agents/state`). Prior-art
  checking for this task was therefore done by `grep` over the read-only
  `ShannonC7/` sources.

## Failed / killed / limitations

- No claim was killed and no Lean proof failed. One draft typo
  (`(16/5)^7` instead of `(16/5)^4`) was caught and fixed before compilation;
  the Python pre-check listed the final true facts only.
- `inventory.json` entries are documentation, not new proofs. Declarations
  marked private are not part of the public API despite being compiled.
- This worker reports **no** progress on `Θ(C₇) < ϑ(C₇)` itself; deliverable is
  finite-power exact bookkeeping and reusable arithmetic certificates.
