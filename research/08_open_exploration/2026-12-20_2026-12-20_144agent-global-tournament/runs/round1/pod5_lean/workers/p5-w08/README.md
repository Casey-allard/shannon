# p5-w08 — public entrypoint / tests / audit inventory + exact sandwich arithmetic

Worker: `p5-w08` (Pod 5, Lean 4 formalizer & lemma library).
Writes confined to this directory. No protected path, `ShannonC7/`, `lakefile.toml`,
`lake-manifest.json`, or other pod output was modified. No commits/pushes.

## 1. Proved in Lean (`SandwichArithmetic.lean`)

**Status: `proved (Lean)`.** Standalone Mathlib-only file, compiled from the lead's
staging tree with `lake env lean`; `SandwichArithmetic.lean.compile.log` records
`exit_code=0`. It imports only `Mathlib.Data.Rat.Defs` and `Mathlib.Tactic.NormNum`.
No `sorry`, `admit`, custom axiom, `native_decide`, `partial`, or metaprogramming.
All 15 declarations print axioms exactly `{propext, Classical.choice, Quot.sound}`.

Genuine exact rational inequalities over `ℚ` (15 theorems):

| Theorem | Statement |
| :--- | :--- |
| `ten_pow_twelve_rat` | `(10 : ℚ)^12 = 1000000000000` |
| `ten_pow_fifteen_rat` | `(10 : ℚ)^15 = 1000000000000000` |
| `canonical_lower_gt_decimal_325884` | `3258840066218353/10^15 > 3.25884` |
| `canonical_lower_gt_325884` | `3258840066218353/10^15 > 325884/100000` |
| `canonical_lower_lt_upper_rational` | `3258840066218353/10^15 < 3317667207395/10^12` |
| `canonical_sandwich_thresholds` | `3.25884 < 3258840066218353/10^15 < 3317667207395/10^12` |
| `sqrt5_lower_sq_gt_five` | `(2236067977499790/10^15)^2 > 5` |
| `sqrt5_upper_sq_lt_five` | `5 > (2236067977499789/10^15)^2` |
| `sqrt5_rational_bracket` | `(2236067977499789/10^15)^2 < 5 < (2236067977499790/10^15)^2` |
| `complement_lower_strict_improvement` | `2036699207167477/10^15 < 2056599295491104/10^15` |
| `canonical_lower_gt_sqrt5_upper_bracket` | `3258840066218353/10^15 > 2236067977499790/10^15` |
| `canonical_lower_gt_three` | `3258840066218353/10^15 > 3` |
| `upper_rational_gt_three` | `3317667207395/10^12 > 3` |
| `complement_baseline_gt_two` | `2036699207167477/10^15 > 2` |
| `complement_s20_gt_two` | `2056599295491104/10^15 > 2` |

These are **arithmetic threshold lemmas only**: they do not restate or reprove the
analytic/certificate theorems `c7_shannonCapacity_sandwich` or `c7_compl_sandwich`,
and they do not move the corridor. They package the exact rational endpoints used by
the public sandwich into a compilable Mathlib-only module.

## 2. Exact Python pre-verification (`computer-assisted (exact arithmetic)`)

`verify_arithmetic.py` checks all 15 statements using `fractions.Fraction` before the
Lean proof; `verify_arithmetic.out` records `ALL 15 EXACT RATIONAL CHECKS PASSED`
and `exit_code=0`. Run with `python3 -B -W error` (no `__pycache__`).

Exact facts:
- Canonical lower: `3258840066218353/10^15 = 3.258840066218353`.
- Rational Lovász upper enclosure: `3317667207395/10^12 = 3.317667207395`.
- `sqrt5` bracket squares: `5.000000000000002` (upper rational) and
  `4.9999999999999964` (lower rational), exact fractions in `verify_arithmetic.out`.
- Complement gap: `2056599295491104/10^15 - 2036699207167477/10^15
  = 19900088323627/10^15`.

## 3. Inventory / documentation (not new proofs)

- `inventory.json` (19 module entries): `ShannonC7.Main`, all 15 files in
  `ShannonC7/Tests/`, and the read-only audit tooling `docs/LEAN_VERIFICATION.md`,
  `scripts/verify_axioms.sh`, `verify/e2e_audit.lean`. Main entry lists all 40
  theorems, both open-problem defs, and exact numeric constants. Test suite totals:
  15 files, 56 named theorem/lemma declarations (29 public, 27 private), 525
  `example` blocks, 503 `#print axioms` checks, 28 `#check` commands. None of the test
  modules adds a new asymptotic theorem; they are contract/regression checks.
- `MAIN_API_MAP.md`: concise table of all 40 `Main` exported theorems, both
  open-problem defs (`OpenQuestion_StrictGap`, `OpenQuestion_ExactValue`), the exact
  lower-bound ladder, and the canonical numeric constants.
- `docs/LEAN_VERIFICATION.md` documents the trusted kernel base
  (`{propext, Classical.choice, Quot.sound}`), 74 `ShannonC7` files, 20,010
  theorem/lemma declarations, and `0` sorry/admit/native_decide/partial/custom axiom.
- `scripts/verify_axioms.sh` is a 4,610-line three-stage read-only audit harness
  (Lean-parser positive-whitelist hygiene, `.olean` freshness, kernel replay at
  `trustLevel = 0`). It was inspected, not executed (`--build`/staging is lead-owned).
- `verify/e2e_audit.lean` is a 901-line opaque-box end-to-end audit importing only
  `ShannonC7.Main` plus minimal Mathlib leaves: 6 defs, 32 named theorem/lemma
  declarations (23 public + 1 private theorem + 8 private lemmas), 81 examples,
  140 `#print axioms` checks, 2 `#eval` constant exports. Key theorem:
  `E2EAudit.textbook_eq_project`. Inspected, not executed here.

## 4. Failed / blocked / caveats

- `scripts/archive_search.py` is broken in this macOS workspace: it hardcodes
  `/home/callard/shannon` (`REPO_ROOT`) while the repo is under the iCloud path, so
  `ensure_synced` tries to mkdir `/System/Volumes/Data/home/callard` and fails.
  `memory/ARCHIVE_INDEX.sqlite` is unhealthy (0 files, 0 chunks). Prior-art search was
  therefore done by `grep` over `ShannonC7/` and direct reading of the mandatory files;
  no archive-search evidence is claimed. Lead confirmed this tooling issue.
- No mathematical claim failed or was killed. No candidate claim / no gate was run
  (`is_candidate=false`, `gate_passed=false`), since this is inventory plus arithmetic.
- No blocker remains. The Lean file compiled once the lead's Mathlib cache was ready.
