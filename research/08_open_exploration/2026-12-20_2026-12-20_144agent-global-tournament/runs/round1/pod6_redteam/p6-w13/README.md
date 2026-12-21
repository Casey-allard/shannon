# p6-w13 — High-precision audit of the frozen Species-1/2 gate constants

- **Agent / pod / subteam:** `p6-w13` / `pod6_redteam` / `redteam`
- **Status:** `computer-assisted (exact arithmetic)`
- **Candidate:** no (`is_candidate: false`, `gate_passed: false`); this is a gate audit, not a mathematical candidate.
- **Deliverables in this directory:** `submission.json`, `script.py`, `output.json`, `README.md`.

## Reproduce

From the repository root (the directory containing `lakefile.toml`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w13/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w13/output.json
```

The script exits 0, uses only the standard library (`decimal`, `fractions`,
`math`, `json`, `subprocess`, `tempfile`, `pathlib`, `hashlib`, `os`, `sys`),
does not import `checks/verify_candidate.py`, and probes the shared verifier
only as a black-box subprocess inside `tempfile.TemporaryDirectory()` (auto-cleaned).
`output.json` is the exact captured stdout and is byte-for-byte deterministic on rerun.

SHA-256 of the audited `checks/verify_candidate.py`:
`d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539`.
The gate reported its own `VARTHETA_C7`, `VARTHETA_C7_COMP` and
`(3.0/7.0)**d` values in its check output; they match the independently
replicated binary64 values below exactly.

## Certified high-precision constants

Computed with 240-digit working precision; `pi` by Machin's formula
(`16 atan(1/5) - 4 atan(1/239)`) with the alternating-series remainder bound
< `1.08e-150`; `cos(pi/7)` by Taylor series with first-omitted-term bound
< `1.55e-151`; `sqrt(5)` by Newton iteration with `|x-sqrt5| <= |x^2-5|/4`
< `2.5e-221`. All quoted decimals below are accurate to more than 55 digits
(the 60th decimal is a correctly rounded last digit).

| Constant | 60 decimal digits |
|---|---|
| `sqrt(5)` | `2.236067977499789696409173668731276235440618359611525724270897` |
| `pi` | `3.141592653589793238462643383279502884197169399375105820974945` |
| `cos(pi/7)` | `0.900968867902419126236102319507445051165919162131857150053562` |
| `vartheta(C7)` | `3.317667207394095392733208298072381371461931021996677379180551` |
| `vartheta(Cbar7)=1+sec(pi/7)` | `2.109916264174742382844389742012820962134577724941820178752052` |
| `7/vartheta(C7)` | `2.109916264174742382844389742012820962134577724941820178752052` |

**Identity (exact algebra + numerics).** With `c = cos(pi/7) > 0`,
`7/vartheta(C7) = 7*(1+c)/(7c) = (1+c)/c = 1 + 1/c = 1 + sec(pi/7)` exactly.
The script computes both sides at 240 digits: residual `0`, 60-digit strings
identical, so agreement holds to well beyond 50 digits.

## Exact rational baselines `(3/7)^d`, d = 1..7

| d | exact Fraction | 60-digit decimal | gate float `(3.0/7.0)**d` | float error (ULP) | side |
|---|---|---|---|---|---|
| 1 | `3/7` | `0.428571428571428571428571428571428571428571428571428571428571` | `0.42857142857142855` | `-0.428571428571` | below |
| 2 | `9/49` | `0.183673469387755102040816326530612244897959183673469387755102` | `0.18367346938775508` | `-0.653061224490` | below |
| 3 | `27/343` | `0.078717201166180758017492711370262390670553935860058309037901` | `0.07871720116618075` | `-0.559766763848` | below |
| 4 | `81/2401` | `0.033735943356934610578925447730112453144523115368596418159100` | `0.033735943356934604` | `-0.908371511870` | below |
| 5 | `243/16807` | `0.014458261438686261676682334741476765633367049443684179211043` | `0.014458261438686257` | `-2.414351163206` | below |
| 6 | `729/117649` | `0.006196397759436969290006714889204328128585878333007505376161` | `0.0061963977594369675` | `-2.069443854176` | below |
| 7 | `2187/823543` | `0.002655599039758701124288592095373283483679662142717502304069` | `0.0026555990397587` | `-2.488094732151` | below |

## Float constants actually formed in `checks/verify_candidate.py`

| Constant | binary64 repr | signed error vs truth | ULP error | side of truth |
|---|---|---|---|---|
| `SQRT5 = math.sqrt(5.0)` | `2.23606797749979` | `+1.086423040736501176740137E-16` | `+0.244640720071` | above |
| `VARTHETA_C7 = 7.0*cos(pi/7)/(1+cos(pi/7))` | `3.317667207394096` | `+4.257957590584697439728145E-16` | `+0.958806810916` | above |
| `VARTHETA_C7_COMP = 7.0/VARTHETA_C7` | `2.109916264174742` | `-1.763946256161487994820511E-16` | `-0.397205385098` | below |
| direct `1.0 + 1.0/cos(pi/7)` | `2.1099162641747427` | `+2.676945842339138166874016E-16` | `+0.602794614902` | above |

Exact `Decimal.from_float` values (e.g. `VARTHETA_C7` =
`3.31766720739409581852896735654212534427642822265625`) are in `output.json`.

**Float-level identity.** `7/VARTHETA_C7` gives `2.109916264174742`, while the
direct `1 + 1/cos(pi/7)` gives `2.1099162641747427`: they differ by exactly
**1 ULP**, the direct value being higher. The gate's `7/VARTHETA_C7` value
equals the correctly rounded nearest binary64 to the true `1+sec(pi/7)`; the
direct formula rounds 1 ULP above it.

**Documentation/constant mismatch.** The gate computes `VARTHETA_C7 =
3.317667207394096` (1 ULP above the correctly rounded nearest) and formats it
with `.16f` as `3.3176672073940958`. `COMMON_BRIEF.md` and the obstruction map
quote `3.3176672073940954`, which is `math.nextafter(VARTHETA_C7, -inf)` (the
correctly rounded nearest). This is a 1-ULP documentation mismatch only.

## Boundary findings (strict checks)

### `gate3.C7_below_vartheta`: `C7 < VARTHETA_C7` (no tolerance)

- True `vartheta(C7) = 3.3176672073940953927...`; gate float `3.317667207394096`
  is `+0.95881 ULP` above true. Its nearest binary64 is the adjacent lower
  float `3.3176672073940954`, which is `-0.04119 ULP` below true.
- **No binary64 input is misclassified**: every float `x < gate_float` satisfies
  `x <= 3.3176672073940954 < true vartheta`; the gap `[true, gate_float)`
  contains no float. This is accidental cancellation of two roundings, not a
  designed tolerance.
- `math.nextafter(VARTHETA_C7, -inf) = 3.3176672073940954` **does**
  satisfy the strict gate comparison and **is** truly `< vartheta(C7)` (it is
  NOT `>=` true vartheta). Gate probe: it passes all checks.
- Gate probe: `C7 = 3.317667207394096` fails only
  `gate3.C7_below_vartheta`.
- Caveat: if an evaluator computes a real value and rounds it to binary64, a
  real value up to `+0.45881 ULP` above true can round down to the passing float
  `3.3176672073940954` (the usual sub-ULP representation window).

### `gate3.Cbar7_above_vartheta`: `Cbar7 > VARTHETA_C7_COMP` (no tolerance)

- True `1+sec(pi/7) = 2.1099162641747423828...`; gate threshold
  `2.109916264174742` is `-0.39721 ULP` below true and equals the correctly
  rounded nearest binary64.
- **No binary64 input is misclassified**: the next float up
  `2.1099162641747427` (= direct `1+1/cos(pi/7)`) is `+0.60279 ULP` above true
  and is the smallest passing float. Gate probe: it passes all checks; the
  threshold itself fails only `gate3.Cbar7_above_vartheta`.
- Sub-ULP caveat: valid real values within `0.10279 ULP` above true would round
  down to the failing threshold (tiny false-negative window only).

## Tolerance audit (`1e-12`, `1e-9`)

Every tolerance-guarded inequality admits mathematically invalid binary64
values; explicit witnesses were run through the shared verifier as a black box.

| Gate check | Tolerance | Invalid witness submitted | Exact violation | Gate result |
|---|---|---|---|---|
| `gate1.validity.Kbar_m` | `>= m - 1e-12` | `Kbar_2=1.9999999999995`, `Kbar_3=2.9999999999995`, `Kbar_4=3.9999999999995` | gap `-5.0004445e-13` from `m` | **PASS** (all) |
| `gate2.C5` | `>= SQRT5 - 1e-12` | `C5 = 2.2360679774992898` (`= sqrt5 - 5e-13`) | below true sqrt5 by `4.9993581e-13` | **PASS** |
| `gate1.submultiplicative.C5_sq` | `<= rhs + 1e-12` | `C5=2.3`, `C5_sq=5.29` (nextafter up from float product) | `8.5265e-16` above exact `2.3*2.3` | **PASS** |
| `complement_duality.C7_Cbar7` | `>= 7.0 - 1e-9` | `C7=3.3`, `Cbar7=2.1212121210606063` | exact product deficit `4.9999957e-10` below 7 | **PASS** |

- Gate-2 invalid window width: `9.999802582783e-13` absolute,
  `4.472047667336e-13` relative (gate lower threshold float
  `2.2360679774987897`, true sqrt5 `2.236067977499789696...`).
- All three products (`C5_sq`, `C7_sq`, `C7_x_Cbar7`) share the same `1e-12`
  slack; one combined candidate violating Kbar validity, C5, all three
  submultiplicativity inequalities and complement duality simultaneously
  (`s2_combined_all_tolerance_flips`) passes the gate.
- The `1e-9` complement-duality tolerance is relatively `1.43e-10`, about
  7.2x looser than the `1e-12` absolute tolerance on the other checks.

## Species-1 baseline (strict `>`)

The gate tests `value > (3.0/7.0)**d` for `d = 5, 6, 7` with **no tolerance**.
All seven float baselines are **below** the exact rational `(3/7)^d` (see table:
`-0.43` to `-2.49 ULP`). Consequently:

- At `d = 5, 6, 7` there are **exactly 2 binary64 values** strictly above the
  float baseline and still `<=` the exact rational `(3/7)^d`. Both pass the
  strict gate comparison yet do **not** strictly beat the exact local decay.
- Explicit witnesses that pass the shared gate:
  - `nextafter((3.0/7.0)**d, +inf)`: `0.01445826143868626`,
    `0.006196397759436968`, `0.0026555990397587005` for d=5,6,7 (all `<` exact);
  - the closest binary64 to exact truth: `0.014458261438686261`,
    `0.006196397759436969`, `0.002655599039758701` (all `<=` exact).
- Gate probe: setting the margins exactly equal to the float baselines is
  correctly rejected at d=5,6,7; both invalid witnesses above pass all checks.
- `d = 4` is **advisory only**: `got[4] <= baseline4` appends an always-passed
  advisory check; a d=4 value of `0.0` still passes the gate.

## Black-box gate probe summary

15 synthetic cases in a temp directory (metadata fields filled synthetically;
`species2` and `species1` evaluators print the JSON values shown in
`output.json`). All assertions on expected pass/fail and exact
`failed_checks` lists succeeded:

- Species-2: 1 valid control passes; C7 threshold fails / nextafter-down passes;
  Cbar7 threshold fails / nextafter-up passes; 5 tolerance-flip witnesses pass
  (Kbar, C5, submultiplicativity, duality, combined).
- Species-1: 1 valid control passes; equality with float baseline fails at
  d=5,6,7; nextafter-up invalid witness passes; nearest-float-to-truth invalid
  witness passes; d=4-below-baseline advisory case passes.

## Exact vs numerical vs empirical; what is killed / found

- **Exact:** algebraic identity `7/vartheta = 1+sec`; exact Fractions
  `(3/7)^d`; every float-vs-truth sign/ULP comparison (via
  `Decimal.from_float`/`Fraction.from_float`); exact violations of each
  tolerance witness.
- **Certified numerical:** the 60-digit transcendental constants, with explicit
  alternating-series/Newton remainder bounds `< 1.6e-150` at 240-digit working
  precision.
- **Empirical (deterministic on this platform):** shared-gate pass/fail
  outcomes of the 15 subprocess probes (Python 3.15.0, macOS).
- **Killed / found:** (1) No soundness boundary flip exists for the two strict
  gate-3 checks at binary64 granularity (contrary to the naive worry, since
  `nextafter(VARTHETA_C7,-inf)` is truly below `vartheta(C7)`; `sqrt5`, `C7`
  and `Cbar7` thresholds are on the valid/conservative side at the float grid).
  (2) **Confirmed soundness flips** for every tolerance-guarded inequality
  (`1e-12` and `1e-9`) with explicit invalid witnesses passing the gate.
  (3) **Confirmed false-positive window** in the strict Species-1 baseline at
  d=5,6,7 because `(3.0/7.0)**d` rounds below exact `(3/7)^d` (2 invalid floats
  each). (4) d=4 is never gated. (5) 1-ULP documentation mismatch between the
  gate-computed `VARTHETA_C7` and the brief/map literal. No claim about
  `Theta(C7)` itself is made or implied.
