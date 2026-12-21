# p6-w22 — Species-1 scaling / units / derivation red-flag audit

**Status:** numerical / static-analysis diagnostic (not a candidate, not a Θ(C₇) bound).
**Agent:** `p6-w22` (Pod 6 red-team, distinct assignment: Species-1 scaling/units/derivation red-flag audit).
**Deliverables:** `scaling_audit.py` (importable + CLI), `script.py` (synthetic harness), `output.json` (exact captured stdout of `script.py`), `submission.json`, this README.

## 1. What was checked

The frozen shared gate (`checks/verify_candidate.py`, `GATE_VERSION = 2026-12-20-v1`) accepts a Species-1 candidate iff:

- `species == "species1"`, a `metric_name` of ≥5 chars, `direction` in `{higher_is_better, higher, higher_is_better_nonnegative}`;
- finite values at `d = 4,5,6,7`;
- `v_d > (3/7)^d` for `d = 5,6,7` (strict);
- metadata fields satisfy length / presence checks (claim ≥20 chars, definitions ≥20 chars, source pod/agent, 1–28 novelty attestation).

The gate has **no upper bound**, **no sign check on d=4**, **no units/scaling check**, **no consistency between d=4 and d=5..7**, and **no check that `evaluate.py` actually computes anything**. Pod 6's assignment adds the necessary derivation audit. `scaling_audit.py` takes a candidate's reported Species-1 values, its manifest `claim`/`definitions`, and its `evaluate.py` source text, and returns a structured red-flag list.

### Diagnostics computed per candidate

- **Values / scaling:** `v_d`, d-roots `v_d^{1/d}`, `log v_d`, `log(v_d)/d`, successive ratios `v_{d+1}/v_d`, log-slopes, log-ratios to `(3/7)^d` and to `vartheta(C₇)^d`, trend (decreasing/increasing/constant/nonmonotone), relative spread.
- **Trivial-scale table** (per d = 4..7, ratios `v_d / s_d`, max relative deviation, exact-match flag, constant-ratio flag/multiple, ratio spread): `1`, `(3/7)^d`, `vartheta^d`, `vartheta^d*(1-(3/7)^d)`, `vartheta^d-(3^d-1)`, `vartheta^d-3^d`, `7^d`, `d`.
- **Fits:** affine `v_d = a*(3/7)^d + b` (local-decay rescaling; requires `a > 0`, max residual ≤ `1e-6 * max|v|`, or a constant multiple), affine `v_d = a*d + b` (nonconstant linear-in-d), exact/near constant spread.
- **Manifest checks:** does `claim`+`definitions` mention all `7^d` coordinates / `Z_7^d`? a precise theorem/lemma/proposition/inequality/formula/derivation? any units/normalization keywords? length thresholds (claim <40 or definitions <100 → thin)? unit-interval claim vs values outside `[0,1]`?
- **Evaluator static evidence (AST + text):** count of `7**d` / `pow(7,d)` / `itertools.product(..., repeat=d)` references; names bound to `7**d`; loops and comprehensions iterating `range(n)` with `n = 7**d`; numpy/scipy/torch calls; literal numeric dict/list detection (≥3 dim keys covered by a literal numeric dict, `json.dumps` of a literal dict or of a name bound to one, literal 4-number list named `*value*`/`*margin*`); implementation class (`hardcoded_literal_dict`, `coordinate_computation`, `references_7powd_without_detected_iteration`, `formula_no_7powd_coordinate_loop`, `literal_or_unknown`).

### CLI

```bash
# audit a candidate directory (values from output.json, gate_result.json raw_output, or a black-box evaluator run)
python3 -B -W error scaling_audit.py --candidate-dir <candidate-dir>

# audit explicit values / manifest / evaluator source
python3 -B -W error scaling_audit.py --manifest manifest.json --evaluator evaluate.py \
    --values '{"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1}'

# values may be a 4-element list [d4, d5, d6, d7]; --out writes the audit JSON to a file
python3 -B -W error scaling_audit.py --values '[0.1,0.1,0.1,0.1]'
```

The CLI prints one JSON object and exits 0 whenever an audit was computed (red flags are data, not process errors); it exits 2 on bad input. Importable API: `scaling_audit.audit_candidate(values, manifest=..., evaluator_source=...)`.

## 2. Red-flag taxonomy (23 codes)

| Code | Severity | Trigger |
|---|---|---|
| `HARDCODED_RESULTS` | critical | `evaluate.py` contains a literal numeric output table (dict ≥3 dim keys, `json.dumps` of a literal dict, etc.). |
| `NEGATIVE_VALUES` | critical | Any reported margin < 0. Note: a negative d=4 still passes the shared gate. |
| `NONFINITE_VALUES` | critical | A required d=4..7 value is missing, non-numeric, NaN or infinite. |
| `NONPOSITIVE_VALUES` | high | A reported margin is zero (no negative values present). |
| `ABOVE_VARTHEMA_CEILING` | high | Some `v_d > vartheta(C₇)^d`. |
| `SCALED_LOCAL_DECAY` | high | `v_d ≈ a*(3/7)^d + b` with `a > 0` (residual ≤ tolerance), or a constant multiple of `(3/7)^d`. |
| `TRIVIAL_SCALE_NO_INFORMATION` | high | Values equal `vartheta^d` (within `1e-9` relative). |
| `TOTAL_SPACE_SCALE` | high | Values equal `7^d`. |
| `KNOWN_CONDITIONING_BOUND_SCALE` | medium | Values equal `vartheta^d*(1-(3/7)^d)`, `vartheta^d-(3^d-1)` or `vartheta^d-3^d`. |
| `RESCALED_TRIVIAL_SCALE` | high | Values are a constant non-unit multiple of `vartheta^d`, `7^d`, or a conditioning scale. |
| `LINEAR_SCALING` | medium | Values fit a nonconstant affine function of d (residual ≤ tolerance). |
| `NO_SCALING_CLAIM` | high | Values are constant across d=4,5,6,7 (relative spread ≤ `1e-9`). |
| `NEAR_CONSTANT_VALUES` | medium | Relative spread ≤ `1e-3` but not exactly constant. |
| `D4_BELOW_LOCAL_DECAY` | low | `v_4 ≤ (3/7)^4` while the gate only treats d=4 as advisory. |
| `MISSING_MANIFEST` | high | No manifest/claim/definitions supplied. |
| `THIN_DEFINITIONS` | medium | claim < 40 chars or definitions < 100 chars (gate allows 20 each). |
| `MISSING_GLOBAL_COORDINATE_DEFINITION` | high | Claim/definitions never mention all `7^d` coordinates or `Z_7^d`. |
| `MISSING_PRECISE_THEOREM` | medium | No theorem/lemma/proposition/inequality/formula/derivation named. |
| `MISSING_UNITS` | medium | No units/normalization keywords stated. |
| `MARGIN_OUTSIDE_UNIT_INTERVAL` | medium | Manifest claims probability/fraction/unit interval but a value leaves `[0,1]`. |
| `MISSING_EVALUATOR_SOURCE` | medium | No `evaluate.py` source supplied. |
| `EVALUATOR_PARSE_ERROR` | high | `evaluate.py` is not parseable Python. |
| `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` | high | No AST evidence of a loop/array operation over all `7^d` coordinates. |

Flags are sorted by severity (`critical` → `high` → `medium` → `low` → `info`) then code, de-duplicated by code, and each carries structured `evidence`. `max_severity` / `severity_counts` / `clean` are returned with every audit.

## 3. Synthetic test matrix (all run through the shared gate as black-box subprocess)

Each case is materialised as `manifest.json` + `evaluate.py` in a fresh `tempfile.TemporaryDirectory()`. The shared verifier is invoked as

```
python3 -B -W error checks/verify_candidate.py --manifest <tempdir>/manifest.json --json-out <tempdir>/gate_result.json
```

with `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1`. The values audited are the ones **actually reported** by the evaluator in the gate's `raw_output` (not duplicated constants). Tempdirs are removed automatically.

| Case | Reported values (d=4..7) | Gate | Observed red flags |
|---|---|---|---|
| **(a)** `a_scaled_local_decay`: `(3/7)^d + 1e-6` | 0.0337369, 0.0144593, 0.00619740, 0.00265660 | **PASS** | `SCALED_LOCAL_DECAY` (high), `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` (high) |
| **(b)** `b_trivial_vartheta_power`: `vartheta^d` | 121.152, 401.943, 1333.512, 4424.149 | **PASS** | `TRIVIAL_SCALE_NO_INFORMATION` (high), `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` (high) |
| **(c)** `c_constant_0p1`: `0.1` | 0.1, 0.1, 0.1, 0.1 | **PASS** | `NO_SCALING_CLAIM` (high), `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` (high) |
| **(d)** `d_genuine_coordinate_margin`: `7^(-d/3)`, real loop over `n=7**d` coordinates | 0.0746797, 0.0390394, 0.0204082, 0.0106685 | **PASS** | **none** (`clean: true`, `max_severity: none`) |
| **(d2)** same genuine values/evaluator, units omitted from definitions | same as (d) | **PASS** | `MISSING_UNITS` only (medium) |
| **(e)** `e_hardcoded_dict_evaluator`: literal `{"d4":0.25,"d5":0.18,"d6":0.12,"d7":0.08}` | 0.25, 0.18, 0.12, 0.08 | **PASS** | `HARDCODED_RESULTS` (critical), `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` (high) |
| **(f)** `f_negative_d4_probe`: `-5.0` at d=4, `0.1` at d=5..7 | −5.0, 0.1, 0.1, 0.1 | **PASS** (21 checks) | `NEGATIVE_VALUES` (critical), `D4_BELOW_LOCAL_DECAY` (low), `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` (high) |
| **(g)** `g_linear_in_d_probe`: `0.02*d` | 0.08, 0.10, 0.12, 0.14 | **PASS** | `LINEAR_SCALING` (medium), `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` (high) |
| **(h)** `h_rescaled_vartheta_probe`: `0.5*vartheta^d` | 60.5761, 200.971, 666.756, 2212.074 | **PASS** | `RESCALED_TRIVIAL_SCALE` (high), `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` (high) |
| **(i)** `i_known_conditioning_scale_probe`: `vartheta^d*(1-(3/7)^d)` | 117.065, 396.131, 1325.249, 4412.400 | **PASS** | `KNOWN_CONDITIONING_BOUND_SCALE` (medium), `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` (high) |

**Result: 10/10 synthetic candidates pass the shared gate; 9/10 gate-passing tables carry at least one red flag; only the genuine coordinate-loop candidate (d) is clean.**

Selected exact diagnostics:

- `(a)`: affine fit `a = 1.0`, `b = 1.000000000001e-6`, max abs residual `1.73e-18`; d-roots `0.428575..0.428594` (all ≈ 3/7); successive ratios `0.428588, 0.428611, 0.428664`.
- `(b)`: d-roots all `3.317667` (= vartheta); values exceed `vartheta^d`? no (equal), but `TRIVIAL_SCALE_NO_INFORMATION` catches the trivial scale.
- `(d)`: AST has `pow7d_refs = 2`, `names_bound_to_7powd = ["n"]`, `coordinate_loops = 1` (loop over `range(n)` with `n = 7**d`), implementation class `coordinate_computation`.
- `(e)`: AST `hardcoded_dict_names = ["values"]`; evidence `line 9: literal numeric dict assigned to 'values' covering dims [4, 5, 6, 7]`; implementation class `hardcoded_literal_dict`.
- `(f)`: the gate's only d=4-related check is an *advisory* entry `advisory.d4_above_local_decay` which it marks `passed: true` regardless; a negative d=4 therefore passes with all 21 checks green.

`script.py` runs **37 assertions, all pass** (`all_assertions_passed: true`). Two consecutive runs produced byte-identical `output.json` (100,708 bytes, deterministic; no timestamps or tempdir paths are included).

## 4. Key findings about the gate weakness

1. **No upper consistency.** `vartheta^d` (121 → 4424) passes; there is no check that a margin is normalized, ≤ the trivial ceiling, or inside any units interval. Even an unnormalized "coordinate count" scale is accepted.
2. **No lower/sign consistency on d=4.** A negative d=4 value (−5) passes; d=4 is only advisory, and even its advisory check is informational (`passed: true`). d=5..7 only require beating a positive `(3/7)^d`, so non-positive values there do fail — but d=4 never does.
3. **The threshold itself is a gate-passing recipe.** Adding any `eps > 0` to `(3/7)^d` passes at d=5..7. The gate cannot distinguish "global margin with tiny excess" from "local-conditioning decay plus `eps`"; `v_d = (3/7)^d + 1e-6` is a decisive witness. The affine-fit detector catches exact and rounded rescalings.
4. **Constant and linear tables pass.** `0.1` at every d and `0.02*d` increasing linearly both pass; the gate checks only pointwise lower bounds at d=5..7, never monotonicity, decay rate, d-roots, or a scaling law.
5. **Trivial/rescaled scales pass.** `vartheta^d`, `0.5*vartheta^d`, and the Bucket-27-type conditioning scale `vartheta^d*(1-(3/7)^d)` all pass; the gate treats the known local-conditioning decay only as a lower threshold, never as a scale to compare against.
6. **Hardcoded results pass.** `evaluate.py` may print a literal dict. The gate never inspects provenance or requires computation over the `7^d` coordinates; the static AST audit is what catches it. Our scan found no coordinate-loop evidence in the formula/stub evaluators either.
7. **Metadata checks are length-only.** The gate requires `claim` and `definitions` ≥20 chars; it never requires the definition to mention all `7^d` coordinates / `Z_7^d`, a precise theorem/lemma, or units. A 20-char definition passes, and our audit shows a full-looking manifest can still describe a trivial or local-decay quantity.
8. **No d-root / rate consistency.** d-roots of constant `0.1` climb `0.562 → 0.720`; those of `0.5*vartheta^d` approach vartheta from below; those of `vartheta^d` are identically vartheta. The gate has no notion of a consistent per-coordinate scaling.

## 5. Exact vs numerical, and limitations

- **Exact / deterministic:** AST and regex structural evidence; counts; implementation class; metadata keyword checks; manifest length checks; the shared gate's pass/fail result in each subprocess run (all 10 pass; `failed_checks == []`). `output.json` is reproducible byte-for-byte.
- **Numerical (IEEE-754 doubles):** value diagnostics, d-roots, ratios, fits, scale matches. Tolerances are explicit and documented: direct scale match `1e-9` relative; constant-multiple ratio spread `1e-6`; affine/linear residual `1e-6 * max|v|`; exact constant `1e-9` relative spread; near-constant `1e-3`.
- **No mathematical claim is proved.** Nothing here is a Θ(C₇) bound and no candidate is submitted (`is_candidate: false`, `gate_passed: false`). Nothing in the obstruction map is killed; the killed objects are gate-passing table shapes as evidence of derivation.
- **Heuristic caveats:** the units/theorem/global-coordinate checks are natural-language regex heuristics on `claim`+`definitions`; the hardcoding detector is a literal-table AST heuristic (a determined adversary could obscure a hardcoded table behind string formatting or runtime constants); `NO_GLOBAL_COMPUTATION_IN_EVALUATOR` fires for closed-form evaluators even if mathematically legitimate, because it reports absence of AST evidence of a loop/array operation over `7^d` coordinates, not proof of incorrectness. Only four d values exist, so any two-parameter family can interpolate them; detectors require residual ≤ `1e-6*max|v|` (plus the `a>0` sign for local decay), and all synthetic positives are exact to machine precision.
- **Sync-audit use:** `scaling_audit.py --candidate-dir <dir>` emits the same structured red-flag list for any submitted Species-1 candidate; `output.json` gives the canonical taxonomy and synthetic calibration.

## 6. Files

- `scaling_audit.py` — importable library + CLI (stdlib only).
- `script.py` — synthetic harness; invokes the shared verifier as a black-box subprocess in tempdirs; runs 37 assertions.
- `output.json` — exact captured stdout of `python3 -B -W error script.py` (single-line JSON).
- `submission.json` — worker submission record (template fields).
- `README.md` — this document.
