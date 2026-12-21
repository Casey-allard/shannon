# p5-w16 — `GateThresholdArithmetic` (exact rational certificates around the gate thresholds)

**Worker:** `p5-w16` (Pod 5, Lean 4 formalizer & lemma library)
**Status:** `proved (Lean)` — Mathlib-only, pure-kernel `norm_num`, no `native_decide`
**Scope of writes:** this directory only.

## Files

| File | Role |
|---|---|
| `GateThresholdArithmetic.lean` | Mathlib-only Lean module; 48 named theorems |
| `GateThresholdArithmetic.lean.compile.log` | Exact `lake env lean` command, output, `#print axioms`, `exit_code=0` |
| `verify_thresholds.py` | Independent exact `fractions.Fraction` mirror + 110-digit `Decimal` side check |
| `verify_thresholds.out` | Captured output of the verifier (`exit_code=0`) |
| `submission.json` | Machine-readable submission record |

## What is proved in Lean

All theorems live in namespace `GateThresholdArithmetic`. Every proof is by
`norm_num` over `ℚ` (kernel proof terms), and every one of the 48 theorems is
covered by a `#print axioms` line in the compile log; each depends only on the
standard Mathlib kernel axioms `[propext, Classical.choice, Quot.sound]`.
There is no `native_decide`, no `sorry`, no `admit`, no custom axiom, and no
`partial`/`unsafe` declaration.

### 1. `√5` brackets (Gate 2)

* `sqrt5_15dp_lower_sq_lt_five`: `(2236067977499789 / 10^15)^2 < 5`
* `sqrt5_15dp_upper_sq_gt_five`: `5 < (2236067977499790 / 10^15)^2`
* bundled: `gate2_sqrt5_15dp_bracket`
* tighter 18-digit bracket: `sqrt5_18dp_lower_sq_lt_five`,
  `sqrt5_18dp_upper_sq_gt_five`, bundled `gate2_sqrt5_18dp_bracket`
  (`2236067977499789696 / 10^18` and `...697 / 10^18`)
* looser 12-digit bracket: `sqrt5_12dp_lower_sq_lt_five`,
  `sqrt5_12dp_upper_sq_gt_five` (`2236067977499 / 10^12` and `2236067977500 / 10^12`)
* nesting: `sqrt5_12dp_lt_15dp_lower`, `sqrt5_15dp_lower_lt_upper`,
  `sqrt5_15dp_lower_lt_18dp_lower`, `sqrt5_18dp_upper_lt_15dp_upper`,
  `sqrt5_15dp_upper_lt_12dp_upper`

### 2. `vartheta(C7)` decimal rational `33176672073940954 / 10^16`

Let `V := (33176672073940954 : ℚ) / 10^16` (the brief's 16-digit decimal
rational). Proved:

* `varthetaDec_pos`: `0 < V`
* `varthetaDec_gt_13dp`, `varthetaDec_lt_13dp`:
  `33176672073940 / 10^13 < V < 33176672073941 / 10^13`
  (`3.3176672073940 < V < 3.3176672073941`)
* `varthetaDec_gt_15dp`, `varthetaDec_lt_15dp`:
  `3317667207394095 / 10^15 < V < 3317667207394096 / 10^15`
  (`3.317667207394095 < V < 3.317667207394096`), bundled
  `gate3_varthetaDec_15dp_bracket`
* exact reduced powers: `varthetaDec_sq_eq` (`V^2 = 275172892475453390479360169607529 / 25000000000000000000000000000000`)
  and `varthetaDec_cube_eq`
  (`V^3 = 4564660408647965685898050195755883306935249921333 / 125000000000000000000000000000000000000000000000`)
* square comparisons: `varthetaDec_sq_gt_eleven` (`11 < V^2`),
  `varthetaDec_sq_lt_eleven_01` (`V^2 < 11.01`);
  tight `varthetaDec_sq_gt_tight` / `varthetaDec_sq_lt_tight`:
  `11.006915 < V^2 < 11.006916`; bundled `gate3_varthetaDec_sq_bracket`
* cube comparisons: `varthetaDec_cube_gt_36`, `varthetaDec_cube_lt_37`;
  tight `varthetaDec_cube_gt_tight` / `varthetaDec_cube_lt_tight`:
  `36.517 < V^3 < 36.518`; bundled `gate3_varthetaDec_cube_bracket`

**Not asserted:** that the transcendental number `vartheta(C7)` equals `V`
or is bounded by `V`; the file contains no trigonometry.

### 3. `1 + sec(pi/7)` decimal rational `2109916264174742 / 10^15`

Let `S := (2109916264174742 : ℚ) / 10^15`. Proved:

* `secDec_pos`: `0 < S`
* `secDec_gt_lower`: `2109916264174741 / 10^15 < S` (`2.109916264174741 < S`)
* `secDec_lt_upper`: `S < 2109916264174743 / 10^15` (`S < 2.109916264174743`)
* coarse: `secDec_gt_coarse` (`2.1099 < S`), `secDec_lt_coarse` (`S < 2.11`)
* bundled: `gate3_secDec_15dp_bracket`

**Not asserted:** that the transcendental number `1 + sec(pi/7)` equals `S`
or is bounded by `S`.

### 4. Complement squeeze arithmetic

* `complement_squeeze_identity`:
  `7 / V = (35000000000000000 : ℚ) / 16588336036970477` (exact reduced value)
* `complement_squeeze_strict` (the requested inequality):
  `S < 7 / V`, i.e.
  `2109916264174742 / 10^15 < 7 / (33176672073940954 / 10^16)`
* `complement_squeeze_upper`: `7 / V < 2109916264174743 / 10^15`
* `secDec_mul_varthetaDec_lt_seven`: `S * V < 7`
* bundled: `gate3_complement_squeeze`
* `complement_squeeze_conditional`: for arbitrary `a b : ℚ`, if `0 < a`,
  `a < V`, and `7 ≤ a * b`, then `S < b`. This is a purely rational
  formalization of the gate's complement-duality implication, with the
  transcendental thresholds replaced by their decimal rationals.

### 5. Species 1 local-conditioning baselines (extra exact arithmetic)

`species1_baseline_d4` … `species1_baseline_d7`:
`(3/7)^4 = 81/2401`, `(3/7)^5 = 243/16807`, `(3/7)^6 = 729/117649`,
`(3/7)^7 = 2187/823543`; bundled positivity `species1_baselines_pos`.

## What is only numerical / documented, not Lean-proved

`verify_thresholds.py` (run with `python3 -B -W error`) checks 40 exact
`Fraction` instances mirroring the Lean inequalities (40/40 PASS), then uses
an independent 110-digit `Decimal` Machin/Taylor computation to record the
rounding directions of the two gate decimals:

* true `vartheta(C7) = 3.317667207394095392733208298...`; the 16-digit decimal
  rational `V = 3.3176672073940954` is **above** it by about `7.27e-18`;
* true `1 + sec(pi/7) = 2.109916264174742382844389742...`; the 15-digit decimal
  rational `S = 2.109916264174742` is **below** it by about `3.83e-16`;
* consequently `7/V` is about `4.62e-18` below the true `1 + sec(pi/7)`, but
  still about `3.78e-16` **above** `S`, so `S < 7/V` is true.

These decimal-series observations are **numerical evidence only**; they are
not part of the Lean module. The Lean module's complement-squeeze statement
is exact `ℚ` arithmetic between the gate's decimal rationals. Replacing both
transcendental thresholds by exact values would require a separate
trigonometric formalization and is outside this arithmetic-only assignment.

No Shannon-capacity bound, graph invariant, or candidate property is claimed
here; `is_candidate=false`, `gate_passed=false`.

## Prior-art check

* `grep` over `ShannonC7/` found no prior declaration using
  `2236067977499789`, `2236067977499790`, `2109916264174742`,
  `2109916264174741`, or `2109916264174743`; no prior `√5` rational bracket.
* Existing `ShannonC7/CubicBounds.lean` proves
  `lovaszThetaC7 < (3317667207395 : ℝ) / 10^12` via a trigonometric/cubic
  argument (`lovaszThetaC7_lt_rational`, `c7_upper_rational`). That is a
  different (12-digit) constant and a different, analytic proof; the module
  here is Mathlib-only and proves pure `ℚ` arithmetic about the 16-digit
  rational `33176672073940954 / 10^16`.
* `scripts/archive_search.py "gate thresholds sqrt5 vartheta rational bounds" --lean`
  fails on this macOS workspace because the script and `archive_index.py`
  hardcode `REPO_ROOT = /home/callard/shannon` (`OSError: [Errno 45]`).
  As a substitute, the existing read-only SQLite FTS5 index
  `memory/ARCHIVE_INDEX.sqlite` was queried directly with `mode=ro` for
  `rational`, `223606`, `3317667207395`, `210991`, `sec/pi`; hits were the
  existing `CubicBounds.lean` / `MinrankLower.lean` rational upper bounds and
  generic `Real.sqrt` lemmas, matching the grep result.

## Reproduce

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
P="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean"
cd "$P/staging"
{
  echo "$ lake env lean $P/workers/p5-w16/GateThresholdArithmetic.lean"
  lake env lean "$P/workers/p5-w16/GateThresholdArithmetic.lean"
  echo "exit_code=$?"
} > "$P/workers/p5-w16/GateThresholdArithmetic.lean.compile.log" 2>&1

{
  echo "$ python3 -B -W error $P/workers/p5-w16/verify_thresholds.py"
  python3 -B -W error "$P/workers/p5-w16/verify_thresholds.py"
  echo "exit_code=$?"
} > "$P/workers/p5-w16/verify_thresholds.out" 2>&1
```

Final captured result: Lean compile `exit_code=0`, 48 theorems, 48 axiom-audit
lines (all `[propext, Classical.choice, Quot.sound]`), zero errors/warnings;
verifier `exit_code=0`, 40/40 exact checks PASS.

## Falsifier

Any failed `Fraction` check in `verify_thresholds.py`, or any failed
`lake env lean` on `GateThresholdArithmetic.lean`, or any `#print axioms`
line naming an axiom outside `{propext, Classical.choice, Quot.sound}`.

## Closed-bucket check

Not a capacity-bound candidate and not a mechanism proposal: this is a
mathlib-only arithmetic lemma library that certifies the gate's own threshold
comparisons in `ℚ`. No closed engine from Buckets 1–28 is invoked or
modified.
