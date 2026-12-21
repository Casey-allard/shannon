# p6-w04 — tolerance-abuse and floating-point boundary attack on the Species-2 gate

**Agent:** `p6-w04` (Pod 6, red-team)  
**Target audited:** `checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v1"`), Species 2 only.  
**Host:** Python 3.15.0, IEEE-754 binary64.  
**Status of finding:** `refuted` — the shared gate is **not** a strict validator of the
inequalities its records display, and it accepts tables that are strictly invalid in exact
arithmetic or outside the proven Vrana squeeze.

All gate observations were made by running the frozen verifier as a **black-box subprocess**
on synthetic `manifest.json` + `evaluate.py` fixtures in `tempfile.TemporaryDirectory`.
`output.json` is the exact deterministic stdout capture (53 cases, 28 full-gate passes and
25 full-gate failures, 0 expectation mismatches). The verifier's own self-test still reports
`GATE SELFTEST: 8/8 PASS` (exit 0).

---

## 1. Complete enumeration of Species-2 comparisons and tolerances

Source lines refer to `checks/verify_candidate.py`.

| Verifier check | Lines | Actual comparison | Strictness / tolerance |
|---|---:|---|---|
| `gate1.validity.Kbar_2/3/4` | 221–229 | `v[Kbar_m] >= m - 1e-12`, `m=2,3,4` | non-strict `>=`, absolute `1e-12` |
| `gate1.submultiplicative.C5_sq` | 230–243 | `v[C5_sq] <= v[C5]*v[C5] + 1e-12` | non-strict `<=`, absolute `1e-12` |
| `gate1.submultiplicative.C7_sq` | 230–243 | `v[C7_sq] <= v[C7]*v[C7] + 1e-12` | non-strict `<=`, absolute `1e-12` |
| `gate1.submultiplicative.C7_x_Cbar7` | 230–243 | `v[C7_x_Cbar7] <= v[C7]*v[Cbar7] + 1e-12` | non-strict `<=`, absolute `1e-12` |
| `gate2.C5` | 244–250 | `v[C5] >= math.sqrt(5.0) - 1e-12` | non-strict `>=`, absolute `1e-12` |
| `gate3.C7_below_vartheta` | 251–257 | `v[C7] < 7*cos(pi/7)/(1+cos(pi/7))` (computed double) | **strict `<`, no epsilon** |
| `gate3.Cbar7_above_vartheta` | 258–264 | `v[Cbar7] > 7 / VARTHETA_C7` (computed double) | **strict `>`, no epsilon** |
| `complement_duality.C7_Cbar7` | 265–272 | `v[C7]*v[Cbar7] >= 7.0 - 1e-9` | non-strict `>=`, absolute `1e-9` |
| `output.values_finite` | 38–39, 209–219 | `isinstance(x,(int,float)) and not bool and isfinite(float(x))`, then `float(x)` | type/finiteness only; no positivity, upper bound, or monotonicity |

### Exact quantified windows (IEEE binary64 values treated as exact rationals)

The literal `1e-12` as a double is `9.999999999999999798866476292556154e-13`; the literal
`1e-9` is `1.000000000000000062281591457779856e-9`. Because thresholds are recomputed in
floating point, the empirically allowed boundary deviations are slightly different from the
nominal constants:

| Check | Boundary-passing value | Actual exact deviation | Relative window |
|---|---:|---:|---:|
| `Kbar_2 >= 2 - 1e-12` | `1.999999999999` | deficit `1.0000889005823410116e-12` | `5.00044450291e-13` |
| `Kbar_3 >= 3 - 1e-12` | `2.999999999999` | deficit `1.0000889005823410116e-12` | `3.33362966861e-13` |
| `Kbar_4 >= 4 - 1e-12` | `3.999999999999` | deficit `1.0000889005823410116e-12` | `2.50022225146e-13` |
| `C5 >= sqrt(5) - 1e-12` | `2.2360679774987897` | shortfall below true `sqrt(5)` `9.999802582782673614959e-13` | `4.47204766734e-13` |
| `C5_sq <= C5^2 + 1e-12` | `C5=sqrt(5)_double`: `C5_sq=5.000000000001001` | exact excess `1.0004912158478e-12` | `2.00098243170e-13` |
|  | minimum gate-2-legal `C5`: `C5_sq=4.999999999996528` | exact excess `1.0001582247272e-12` | `2.00031644946e-13` |
| `C7_sq <= C7^2 + 1e-12` | `C7=3.29`: `C7_sq=10.824100000001` | exact excess `9.9946575460308e-13` | `9.23370769489e-14` |
|  | `C7=1e-200`: `C7_sq=1e-12` | exact rhs `1e-400`, excess `~1e-12` | **`1.00000000000e388`** (unbounded as `C7 -> 0`) |
| `C7_x_Cbar7 <= C7*Cbar7 + 1e-12` | `C7=3.29, Cbar7=7/3.29`: lhs `7.000000000001` | exact excess `1.0001376559084e-12` | `1.42876807987e-13` |
|  | all-boundary table: lhs `6.999999999001001` | exact excess `1.0000177518217e-12` | `1.42859678852e-13` |
| `C7*Cbar7 >= 7 - 1e-9` | threshold double `6.999999999` | threshold deficit `1.000000082740371e-9` | `1.42857154677e-10` |
|  | empirical boundary `C7=3.29, Cbar7=2.127659574164134` | exact product `6.9999999990000008766`, deficit `9.999991234131907e-10` | `1.42857017630e-10` |

The relative window of the `C7_sq` check is unbounded because the verifier computes
`rhs = C7*C7` in binary64; for `|C7| < ~1.5e-162` the rhs underflows to `0.0`, leaving
`lhs <= 0 + 1e-12` as the only constraint. For the `C7_x_Cbar7` check in isolation the same
happens when `rhs` is `0` or negative: `C7=-1e-200, Cbar7=2.2, C7_x_Cbar7=1e-12` passes
`C7_x_Cbar7 <= rhs + 1e-12` with exact rhs `-2.2e-200`, i.e. relative violation
`4.54545454545e187` (the full gate rejects it only through complement duality).

### Strict checks and rounding of the two transcendental constants

True values computed with 90-digit Decimal arithmetic (Machin `pi`, Taylor `cos`, `sqrt`):

- `vartheta(C7) = 3.31766720739409539273320829807238137146193102...`
  - nearest double: `3.3176672073940954` (also the literal printed in `COMMON_BRIEF.md` and the map);
  - verifier double `math.cos` evaluation: `3.317667207394096`, which is **above** true
    vartheta by `4.25795759058e-16` (relative `1.28e-16`);
  - maximum passing `C7` double is therefore `3.3176672073940954`, which is only
    `1.82934507916e-17` below true vartheta (relative `5.51394990758e-18`) and is **exactly
    the documented vartheta(C7) value**. A candidate reporting `C7 = 3.3176672073940954`
    passes the strict `< vartheta(C7)` check, while the verifier's `required` string prints
    `< vartheta(C7) = 3.3176672073940958`. The next double up (`3.3176672073940963`) fails.
- `7/vartheta(C7) = 2.10991626417474238284438974201282096213457772...`
  - verifier double `7.0/VARTHETA_C7 = 2.109916264174742`, which is **below** true
    `7/vartheta` by `1.76394625616e-16`;
  - minimum passing `Cbar7` double is `2.1099162641747427`, exceeding the verifier threshold
    by `4.44089209850e-16` and the true threshold by `2.67694584234e-16` (relative
    `1.26874506244e-16`). No double lies strictly between the verifier threshold and the true
    threshold, so this rounding does not admit a representable false positive.
  - The verifier's `required` string prints `> vartheta(Cbar7) = 2.1099162641747422`, whereas
    `COMMON_BRIEF.md` prints `2.109916264174742`.

There is **no epsilon** on either strict check, so the only slack is the binary64 rounding
of the thresholds and the 1-ULP-wide boundary (`nextafter` down for `C7`, `nextafter` up for
`Cbar7`). Both boundary doubles pass the full gate with margin exactly `4.44089209850e-16`
against the verifier thresholds (`strict_both_nextafter_ulp_boundary`).

---

## 2. Concrete invalid tables that PASS the full shared gate

All values below are exact binary64 values emitted by the fixture evaluator and accepted by
the frozen verifier with exit code 0, `passed: true`, `failed_checks: []`.

### 2.1 FLAGSHIP — every tolerance saturated simultaneously (`tol_all_boundaries_full`)

```json
{
  "Kbar_2": 1.999999999999,
  "Kbar_3": 2.999999999999,
  "Kbar_4": 3.999999999999,
  "C5": 2.2360679774987897,
  "C7": 3.29,
  "Cbar7": 2.127659574164134,
  "C5_sq": 4.999999999996528,
  "C7_sq": 10.824100000001,
  "C7_x_Cbar7": 6.999999999001001
}
```

This table violates **all eight tolerance-bearing inequalities** in exact real arithmetic:

- `Kbar_2=1.999999999999 < 2`, `Kbar_3 < 3`, `Kbar_4 < 4` (each deficit
  `1.0000889005823410116e-12`);
- `C5=2.2360679774987897 < sqrt(5)=2.2360679774997896964...` (deficit
  `9.999802582782673614959e-13`);
- `C5_sq=4.999999999996528 > C5^2` (exact excess `1.0001582247272e-12`);
- `C7_sq=10.824100000001 > 3.29^2` (exact excess `9.9946575460308e-13`);
- `C7_x_Cbar7=6.999999999001001 > C7*Cbar7` (exact excess `1.0000177518217e-12`);
- `C7*Cbar7=6.999999999000001` (rounded) is below `7` by exact deficit
  `9.999991234131907e-10`.

Verifier observations: `gate1.validity.*` all `True`; all three submultiplicativity checks
`True` with reported `excess = 1.000088900582341e-12`; `gate2.C5 True`; `gate3.C7_below_vartheta
True` (margin `0.027667207394095783`); `gate3.Cbar7_above_vartheta True` (margin
`0.017743309989391776`); `complement_duality.C7_Cbar7 True` with
`{"deficit": 9.999991945619513e-10, "product": 6.999999999000001}`; `failed_checks: []`.

### 2.2 Unbounded relative violation via rhs underflow

`underflow_C7sq_zero_rhs_allows_1e-12`:

```json
{"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
 "C5": 2.23606797749979, "C7": 1e-200, "Cbar7": 7e+200,
 "C5_sq": 5.0, "C7_sq": 1e-12, "C7_x_Cbar7": 7.0}
```

Full gate passes. `gate1.submultiplicative.C7_sq` reports
`{"excess": 1e-12, "lhs": 1e-12, "rhs": 0.0}` because `C7*C7` underflows to `0.0`, while
exact `C7^2 = 1e-400`; the relative violation is `~1e388`.
`underflow_min_C7_with_maxfloat_Cbar7` pushes the dynamic range to
`C7=3.8938792518313344e-308`, `Cbar7=1.7976931348623157e308`, `C7_sq=1e-12`; it also passes
with reported `rhs = 0.0`, exact `C7^2 ~ 1.516e-615`, relative violation
`6.59530736e602`.

### 2.3 Overflow makes submultiplicativity / duality vacuous

- `overflow_C5_square_rhs_inf`: `C5=1e308`, `C5_sq=1.7976931348623157e308`. Verifier computes
  `rhs = C5*C5 = Infinity`, reports `excess = -Infinity`, and passes `lhs <= Infinity`.
- `overflow_Cbar7_product_inf`: `Cbar7=1e308`, `C7=3.29`, `C7_x_Cbar7=max_float`. Verifier
  computes `C7*Cbar7 = Infinity`; `gate1.submultiplicative.C7_x_Cbar7` and
  `complement_duality.C7_Cbar7` both pass with `rhs/product = Infinity`.
- `overflow_both_C5_Cbar7`: both at `1e308` with `max_float` placeholders; full pass.

These overflow cases do not violate real-arithmetic `lhs <= rhs` (the exact rhs exceeds
`max_float`), but they make the verifier check vacuous for every finite lhs and the tables
violate the proven Vrana squeeze `phi(Cbar7) <= phi(C5) <= 2.5` (§4 of the master map).

### 2.4 Missing sign / calibration / upper-bound / monotonicity checks

| Case | Passing values (unchanged rest is base) | Why invalid under the intended semantics |
|---|---|---|
| `negative_all_three_products_pass` | `C5_sq=C7_sq=C7_x_Cbar7=-1e308` | no nonnegativity check; every `<= rhs + eps` is trivially true |
| `negative_C5_sq_only_pass`, `negative_C7_sq_only_pass`, `negative_C7_x_Cbar7_only_pass` | one product `-1e308` | same, individually |
| `zero_products_pass` | all three products `0.0` | no positivity/calibration lower bound on squared/product entries |
| `negzero_products_pass` | all three products `-0.0` | `-0.0` accepted as finite |
| `subnormal_products_pass` | all three products `5e-324` | smallest subnormal accepted |
| `C5_100_above_Vrana_squeeze_pass` | `C5=100.0`, `C5_sq=10000.0` | contradicts proven Vrana squeeze `phi(C5) <= 2.5` (and `phi(C5) <= phi(C7)`) |
| `Cbar7_100_above_Vrana_squeeze_pass` | `Cbar7=100.0`, `C7_x_Cbar7=329.0` | contradicts `phi(Cbar7) <= phi(C5) <= 2.5` |
| `huge_Kbar_1e308_pass` | `Kbar_2=Kbar_3=Kbar_4=1e308` | validity has only a lower bound; no normalization/upper bound |

The negative/zero/subnormal rows are not literal violations of the displayed `<=` checks
(a negative lhs is mathematically `<=` a positive rhs); they show the gate checks only
one-sided inequalities and therefore certifies no meaningful multiplicative functional.

### 2.5 Strict-boundary table

`strict_both_nextafter_ulp_boundary`:

```json
{"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
 "C5": 2.23606797749979, "C7": 3.3176672073940954, "Cbar7": 2.1099162641747427,
 "C5_sq": 5.0, "C7_sq": 11.006915699018135, "C7_x_Cbar7": 7.000000000000001}
```

Full gate passes; both `gate3` margins are `4.44089209850e-16`. The `C7` entry is exactly the
`vartheta(C7)` literal printed in `COMMON_BRIEF.md` and the master map, so the gate accepts a
table claiming equality with the documented strict threshold. Against the true transcendental
value, `C7` is still below by `1.82934507916e-17` and `Cbar7` above by `2.67694584234e-16`;
there is no representable double that is mathematically invalid but passes `gate3`.

---

## 3. Does the gate record tolerance use?

`gate_record_audit` in `output.json` inspects the full gate result of
`tol_all_boundaries_full`:

- Top-level keys: `candidate_id, checks, claim, evaluated_at_utc, failed_checks,
  gate_version, manifest, passed, raw_output, run, species, timeout_seconds, warnings`.
- Each check record has exactly `{id, observed, passed, required}`.
- `warnings` is `[]`; no field/key contains `toler`, `strict`, `exceeded`, `epsilon`, or
  `boundary`.
- `required` strings omit the epsilon: `">= 2"`, `">= 3"`, `">= 4"`,
  `"C5_sq <= C5 * C5"`, `"C7_sq <= C7 * C7"`,
  `"C7_x_Cbar7 <= C7 * Cbar7"`, `">= sqrt(5) = 2.2360679774997898"`, `">= 7"`.
- The only numeric margin/excess/deficit is in `observed`; there is no boolean or record
  saying whether the epsilon was load-bearing.
- Exit code `0` and `passed: true` are identical to the strictly valid all-integer control.

So the gate keeps **no record** distinguishing a tolerance-dependent pass from a strict pass,
and its `required` strings misstate the enforced thresholds.

---

## 4. Boundary probes that are cleanly rejected

One ULP beyond the passing boundary fails exactly as intended:

- `Kbar_2 = nextafter(2 - 1e-12, -inf)` -> only `gate1.validity.Kbar_2` fails.
- `C5 = nextafter(sqrt(5)_double - 1e-12, -inf)` -> only `gate2.C5` fails.
- `C5_sq = nextafter(fl(sqrt(5)^2) + 1e-12, +inf)` -> only
  `gate1.submultiplicative.C5_sq` fails.
- `C7_sq = nextafter(fl(3.29^2) + 1e-12, +inf)` -> only
  `gate1.submultiplicative.C7_sq` fails.
- `C7_x_Cbar7 = nextafter(7 + 1e-12, +inf)` -> only
  `gate1.submultiplicative.C7_x_Cbar7` fails.
- `Cbar7 = 2.1276595741641335` -> product `6.999999998999999`, only
  `complement_duality.C7_Cbar7` fails.
- `C7 = VARTHETA_C7` (`3.317667207394096`) or `nextafter(VARTHETA_C7, +inf)` -> only
  `gate3.C7_below_vartheta` fails.
- `Cbar7 = VARTHETA_C7_COMP` (`2.109916264174742`) or `nextafter(..., -inf)` -> `gate3.Cbar7`
  and complement duality fail.

Negative/huge strict cases:

- `C7=-1e308` passes `gate3.C7_below_vartheta` (margin `~1e308`), and `C7_sq=0` passes
  because `C7*C7` overflows to `+inf`; the full gate still fails
  `gate1.submultiplicative.C7_x_Cbar7` and `complement_duality.C7_Cbar7`.
- `C7=0.0`, `C7=-0.0`, `C7=5e-324` (with `Cbar7=max_float`) all pass strict
  `C7 < vartheta` but fail complement duality; full gate rejects.
- `C5=-2.5` fails only `gate2.C5`; `Cbar7=-3.0` fails `gate3.Cbar7` and complement duality;
  `Kbar_2=-1e308` fails only `gate1.validity.Kbar_2`.

Type/range edge cases:

- `NaN`, `+Infinity`, `true`, `"2.0"` are rejected via `output.values_finite` (the finite
  predicate excludes bool, non-numbers, NaN and infinities).
- All-integer table (`Kbar=2/3/4`, `C5=3`, `C7=Cbar7=3`, products `9`) passes and is strictly
  valid in exact arithmetic (it is the strict-valid control).
- A JSON integer `10**400` in `Kbar_2` raises an uncaught `OverflowError` inside
  `_finite_number` (`float(10**400)`); `main()` catches it at the top level and records
  `passed: false, error: "OverflowError: int too large to convert to float"` with **no**
  `checks` / `failed_checks`. It exits 2 (rejected), so this is a diagnostics-robustness defect,
  not a bypass.

---

## 5. What is exact, what is empirical, what is killed

- **Empirical (black-box subprocess):** every `passed`, `failed_checks`, exit code, and
  `observed` value quoted above comes from actually invoking the frozen
  `checks/verify_candidate.py` on a synthetic manifest/evaluator in a tempfile directory.
  Nothing in `checks/` was edited or imported by this script.
- **Exact (rational/decimal analysis):** binary64 values are exact dyadic rationals, so all
  deficits/excesses/relative windows in `tolerance_and_rounding_windows` are computed with
  `fractions.Fraction` / `decimal.Decimal`; true `vartheta(C7)`, `7/vartheta(C7)` and
  `sqrt(5)` were evaluated to 90 significant Decimal digits. The transcendental constants are
  numerical to the stated precision, not Lean-proved here.
- **Found / killed:** the reading "the Species-2 gate enforces the exact strict inequalities
  it records, and its pass bit means strict validity" is **refuted**. The strict gate itself
  has only binary64 rounding slack (no epsilon), and one-ULP-beyond boundaries are rejected;
  the damage is in the absolute tolerances, rhs underflow/overflow, and the missing
  sign/upper-bound/monotonicity constraints. The gate's own 8-test self-suite still passes.
- **Not claimed:** no new Θ(C7) bound, no candidate evaluator, no change to the corridor.
  `is_candidate=false`, `gate_passed=false` for this submission directory.

## 6. Reproduction and files

```bash
cd <repository root containing lakefile.toml>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w04/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w04/output.json
```

- `script.py` — self-contained deterministic audit (prints the JSON captured in `output.json`).
- `output.json` — exact captured stdout; includes all 53 cases, windows, record audit, and
  priority tables.
- `submission.json` — machine-readable submission stub.
