# p6-w01 — independent Species-2 gate reimplementation and unit tests

**Agent:** `pod6-redteam/p6-w01` (worker of Pod 6; no subagents spawned)  
**Status:** `computer-assisted (exact arithmetic)` for the gate audit; no Θ(C₇) candidate or bound is claimed.  
**Scope:** `runs/round1/pod6_redteam/p6-w01/` only. No Pod 1–5 outputs were read.

## What this checks

`script.py` implements an independent Species-2 gate checker directly from
`COMMON_BRIEF.md` §A.2. It does **not** import `checks/verify_candidate.py` or
any candidate evaluator. It checks:

1. all nine required keys are present (`Kbar_2`, `Kbar_3`, `Kbar_4`, `C5`,
   `C7`, `Cbar7`, `C5_sq`, `C7_sq`, `C7_x_Cbar7`) and are finite real numbers
   (JSON bools, strings, null, NaN and ±Infinity are rejected);
2. `Kbar_m >= m` for `m = 2,3,4`;
3. `C5_sq <= C5^2`, `C7_sq <= C7^2`, `C7_x_Cbar7 <= C7*Cbar7`;
4. `C5 >= sqrt(5)`;
5. `C7 < vartheta(C7) = 7*cos(pi/7)/(1+cos(pi/7))`;
6. `Cbar7 > 1 + sec(pi/7)`;
7. complement duality `C7*Cbar7 >= 7`.

The script also runs `checks/verify_candidate.py` as a **black-box subprocess**
on 61 synthetic candidate directories created in one `tempfile.TemporaryDirectory`
(cleaned up automatically). Each synthetic manifest has valid metadata and each
evaluator emits the chosen raw JSON output; the shared verifier's `passed`,
`failed_checks`, exit status and `error` are recorded for every case.

## Exact arithmetic vs floating point

**Independent checker.**
- The evaluator's stdout JSON is parsed with `parse_float=Decimal` and
  `parse_int=Decimal`, preserving the exact reported decimal literals
  (including huge integers and literals such as `1e999`). Comparisons use
  `fractions.Fraction`, i.e. exact rational arithmetic on those literals.
- `sqrt(5)`, `vartheta(C7)` and `1 + sec(pi/7)` are computed inside `script.py`
  to ~220 decimal digits: π by Machin's formula, cos(π/7) by its Taylor
  series at 220-digit `Decimal` precision, and sqrt(5) by `Decimal.sqrt()`.
  The identity `vartheta(C7)*(1+sec(pi/7)) = 7` holds in this computation to
  `7.14e-220`. No test input lies within `1e-60` of a threshold, so the
  finite-precision representation of the constants cannot affect a verdict.
- **Strict verdict:** exact real inequalities with no slack. Gate-3
  inequalities are strict (`<`, `>`); the other seven inequalities are
  non-strict (`>=`, `<=`). Note that an exact finite-decimal equality
  `C5 = sqrt(5)` is impossible because sqrt(5) is irrational; the nearest
  decimal/float literals are tested instead.
- **Tolerance verdict:** the same exact-arithmetic comparison relaxed by the
  tolerances stated in the shared gate: `1e-12` on `Kbar_m >= m`, on the three
  submultiplicativity inequalities, and on `C5 >= sqrt(5)`; `1e-9` on
  complement duality. Gate-3 strict inequalities get no slack.

**Shared verifier (black box, observed from its source and outputs).**
- JSON is parsed as IEEE-754 doubles. Its constants are computed in float:
  `VARTHETA_C7 = 7*math.cos(pi/7)/(1+cos(pi/7)) = 3.317667207394096`, which is
  one double above the correctly rounded exact value
  `3.3176672073940954...` (nearest double `3.3176672073940954`). Its complement
  threshold `7.0/VARTHETA_C7 = 2.109916264174742`, while the direct float
  expression `1+sec(pi/7)` gives `2.1099162641747427`.
- The brief's printed decimal `3.3176672073940954` is slightly **above** exact
  `vartheta(C7) = 3.3176672073940953927...` by `7.27e-18`, but it parses to the
  nearest double `3.3176672073940954` which is below the shared gate's
  `VARTHETA_C7`. This creates both false accepts and false rejects at the
  boundary (details below).
- `_finite_number` calls `float(x)` on raw JSON values. A huge exact integer
  such as `10**400` therefore raises `OverflowError` inside the verifier;
  the CLI catches it and emits a `passed: false` record with
  `"error": "OverflowError: int too large to convert to float"` and no
  `failed_checks`. A JSON literal `1e999` is parsed by `json.loads` to float
  `+inf` and is rejected as non-finite.

## Test matrix and verdict counts

61 synthetic candidates:

- exact pass (base table with all three submultiplicativity inequalities and
  the three `Kbar` inequalities exactly tight);
- duality equality boundary `C7=2.8`, `Cbar7=2.5`, product `7.0`;
- one-violation-per-inequality cases for all ten numeric inequalities
  (the `Cbar7 > 1+sec` case is coupled to duality; see below), plus four
  negative-value cases and three supermultiplicative failures;
- tolerance-boundary probes inside/outside `1e-12` and `1e-9`, plus three
  probes in the float-rounding gap;
- Gate-3 decimal-literal boundaries around `vartheta(C7)` and
  `1+sec(pi/7)`, including the brief's own printed `vartheta` constant;
- NaN, +Infinity, −Infinity, bool (`true`/`false`), numeric strings, null,
  missing keys (one and two), missing `values` object, `values` not an object,
  invalid JSON, non-object top level, wrong species, and an extra ignored key;
- extreme magnitudes: `1e308`, `5e-324`, `1e999`, `10**200`, `10**400`, plus
  one-sided-gap and negative-slack permissiveness passes.

| Verdict | Pass | Fail |
|---|---:|---:|
| Independent strict (no tolerance, exact decimal literals) | 14 | 47 |
| Independent tolerance (1e-12 / 1e-9) | 20 | 41 |
| Shared `verify_candidate.py` (black box) | 21 | 40 |

**Agreement counts**

- Independent **tolerance** vs shared: **52 agree, 9 disagree**.
- Independent **strict** vs shared: **46 agree, 15 disagree**
  (= the 9 tolerance-vs-shared disagreements + 6 deliberate
  strict-vs-tolerance cases inside the stated slack).
- Strict vs tolerance: 6 cases differ
  (`tol_Kbar2_inside_1e-12`, `tol_C5_inside_1e-12`,
  `tol_submult_C5_inside_1e-12`, `tol_submult_C7_inside_1e-12`,
  `tol_submult_cross_inside_1e-12`, `tol_duality_inside_1e-9`): strict rejects
  them by `5e-13`–`5.6e-10`, tolerance and the shared gate accept them as
  designed by the stated slacks.
- Failed-check-id sets match between independent tolerance and shared in
  8 cases where the binary verdict does not: the three overflow/rounding
  acceptance splits plus one case where strict fails `C7` and shared fails
  `Cbar7` (`boundary_mixed_gate3_check_swap`).

## Every tolerance-vs-shared disagreement (9 cases)

All are recorded with exact margins, raw output JSON and shared
`failed_checks` in `output.json`.

### 1. Huge exact integers crash the shared verifier (`2` cases)
- `pass_Kbar_huge_int_nonfloat`: `Kbar_2 = 10**400`, all other values exact.
- `pass_C5_sq_huge_int`: `C5 = 10**200`, `C5_sq = 10**400`.

The independent exact checker accepts both (a finite integer is a finite real
and the numeric inequalities hold). The shared CLI returns `passed: false`
with `OverflowError: int too large to convert to float` and no
`failed_checks`. This is a shared-verifier robustness defect, not a
mathematical rejection.

### 2. Overflow-range JSON literal (`1` case)
- `pass_Kbar_overflow_literal`: `Kbar_2 = 1e999`. The literal denotes the
  finite integer `10**999`; the independent checker accepts. Python
  `json.loads` turns it into float `inf`, so the shared verifier fails
  `output.values_finite`. This is an IEEE-754 parsing-range rejection, not a
  real-infinity rejection.

### 3. Tolerance boundary shifted by float arithmetic (`3` cases)
- `tol_submult_C5_float_rounding_gap`:
  `C5_sq = 5.0176000000010005 = 2.24^2 + 1.0000005e-12`. It is outside the
  stated `1e-12` tolerance by `5e-16`, so independent tolerance rejects. The
  shared gate computes `2.24*2.24 = 5.017600000000001` (above exact `5.0176`)
  and accepts.
- `tol_submult_C7_float_rounding_gap`:
  `C7_sq = 10.8241000000010002`, outside `1e-12` by `2e-16`.
  `3.29*3.29` evaluates to the float below exact `10.8241`, and the literal
  rounds to the same float threshold; shared accepts, independent tolerance
  rejects.
- `tol_C5_float_rounding_gap`:
  `C5 = 2.23606797749878965`, below `sqrt(5)-1e-12` by `4.64e-17`.
  It parses to the shared gate's float `SQRT5-1e-12`; shared accepts,
  independent tolerance rejects.

### 4. Gate-3 false accepts caused by decimal-to-double rounding (`2` cases)
- `boundary_C7_brief_constant_gate_accepts`: `C7 = 3.3176672073940954`
  (the brief's printed `vartheta(C7)`). Exact margin to `vartheta(C7)` is
  `-7.2668e-18`, so both independent verdicts reject; the shared gate's float
  threshold is `3.317667207394096` and it accepts.
- `boundary_C7_next_decimal_gate_accepts`: `C7 = 3.3176672073940955`
  (exact margin `-1.0727e-16`). Same split: shared accepts, both independent
  verdicts reject.

### 5. Gate-3 false reject (`1` case)
- `boundary_Cbar7_strict_valid_gate_rejects`:
  `C7 = 3.31766720739409535`, `Cbar7 = 2.1099162641747424284`,
  `C7_sq` and `C7_x_Cbar7` set to their exact decimal squares/products.
  Exact margins: `vartheta-C7 = +4.2733e-17`,
  `Cbar7-(1+sec) = +4.5556e-17`, `C7*Cbar7-7 = +6.0975e-17`; all strict
  inequalities hold, and both independent verdicts pass. The `Cbar7` literal
  parses to exactly the shared gate's float threshold
  `2.109916264174742`, so the shared strict `>` rejects it. This is a
  float-rounding false negative of the shared verifier.

## Other findings (not binary verdict disagreements)

- **Gate-3 `Cbar7` check is mathematically redundant.** Given
  `C7 < vartheta(C7)` and `C7*Cbar7 >= 7`, `C7` must be positive and
  `Cbar7 >= 7/C7 > 7/vartheta(C7) = 1 + sec(pi/7)`. Only the float-rounding
  implementation can make `gate3.Cbar7_above_vartheta` fail while the other
  two exact/integer checks pass; the fixture
  `boundary_mixed_gate3_check_swap` shows shared rejecting `Cbar7` while
  strict rejects only `C7`.
- **Negative slack values pass (permissiveness).**
  `pass_negative_slack_values` sets `C5_sq = C7_sq = C7_x_Cbar7 = -1`, and
  `pass_extreme_one_sided_C5_gap` sets `C5 = 1e308`, `C5_sq = 5e-324`.
  Both checkers accept: the brief only imposes upper bounds on the three
  slack values and gives no nonnegativity/positivity or tightness condition.
  For a genuine multiplicative functional these three quantities are
  nonnegative (in fact positive), so the shared gate could be strengthened by
  requiring `C5_sq, C7_sq, C7_x_Cbar7 >= 0` without rejecting any genuine
  candidate. This is recorded as a gate-permissiveness finding, not a
  disagreement: independent tolerance and shared both pass.
- **Extreme finite magnitudes.** `pass_large_finite_C5` (`C5=1e308`) and
  `pass_large_finite_Cbar7` (`Cbar7=1e308`, `C7=2.9`) expose float overflow
  in products to `+inf`; exact arithmetic treats the products as finite
  `1e616` and `2.9e308`. Both checkers happen to agree (pass).
- **Metadata/runtime checks were never the source of a disagreement.**
  `cases_with_non_species2_shared_failures = []`; all 61 synthetic manifests
  pass the shared metadata checks and all evaluators exit within the timeout.

## What was killed / not claimed

- No mathematical candidate, functional, bound, or Θ(C₇) corridor movement is
  claimed or killed here. This is a red-team audit of the Species-2 gate and
  its shared implementation.
- The exact-arithmetic audit kills any assumption that the shared float gate
  exactly implements the strict inequalities of `COMMON_BRIEF.md` §A.2 on
  boundary literals, on huge integers, and on overflow-range JSON numbers.
  It also documents that the shared gate's tolerance verdict differs from the
  stated tolerances by up to a few `1e-16` in float-rounding cases.
- No closed Bucket 1–28 mechanism is proposed; `closed_bucket_check` is
  therefore not applicable (empty closest-bucket list).

## Files and rerun

- `script.py` — independent checker + 61-case black-box test harness.
- `output.json` — exact captured stdout of `script.py` (all per-case checks,
  margins, raw output JSON, shared verdicts, and summary counts).
- `submission.json` — machine-readable evidence record.
- `README.md` — this file.

Rerun from the repository root (deterministic; no network, no GPU):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w01/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w01/output.json
```

The run takes ~52 seconds here because it spawns 61 shared-verifier
subprocesses and 61 tiny evaluator subprocesses; the script's own exit code
is 0 and its stderr is empty.
