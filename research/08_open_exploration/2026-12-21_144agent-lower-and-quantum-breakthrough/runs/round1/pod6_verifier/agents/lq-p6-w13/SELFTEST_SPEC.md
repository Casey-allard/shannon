# Mandatory `--selftest` matrix and output contract for `checks/verify_lower_and_quantum.py`

**Author:** `lq-pod6/lq-p6-w13` (Pod 6 verifier), 2026-12-21
**Status:** normative design + standalone checker, ready to integrate into the
campaign verifier.
**Scope:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/`.
No file outside this agent directory was modified.

Companion artifacts in this directory:

| File | Role |
| :--- | :--- |
| `SELFTEST_SPEC.md` | This normative specification. |
| `selftest_matrix.json` | Machine-readable canonical matrix: 71 cases (15 positive, 56 intentional-failure), exact embedded fixtures, tolerances, code names, evaluation precedence, and canonical-hash rule. |
| `selftest_report.schema.json` | JSON Schema (draft 2020-12) for the deterministic JSON summary report, version `1.0.0`. |
| `check_selftest_report.py` | Standalone stdlib-only checker validating a future report against the matrix and schema; includes `--selfcheck` with 19 rejected mutants and `--compare` for determinism. |
| `README.md` | Quick-start, integration steps, evidence, and limitations. |

Canonical matrix SHA-256 (whole canonical object, see §5.3):
`f1cf2690b68bf9ee93eda522b38afab73eb05cd1a79d1fe18b6e552f241a32b6`

---

## 1. Command-line contract

The authoritative entry point is `checks/verify_lower_and_quantum.py` (owned by
Pod 6; this document does not edit it). The minimum CLI required by this
contract is:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --selftest [--json-out PATH]
```

* `--selftest` runs **all** cases in `selftest_matrix.json`, in the canonical
  area order `discrete`, `torus`, `npa_clarabel`, `povm_gram_orthogonality`,
  `lean_static_axioms`, and in the canonical order of cases inside each area.
  Fixtures are embedded/constructed in memory; no repository files are
  written except an explicitly requested `--json-out` target. Temporary files,
  if any, live only under `TMPDIR`/system temp and are removed.
* `--json-out PATH` writes the deterministic JSON summary report (§5) to
  `PATH`, atomically (write a sibling temp file, then replace). Parent
  directories are not implicitly created unless they already exist; an
  unwritable target is exit 2.
* `--json-out -` writes the canonical JSON report to **stdout** and suppresses
  the human-readable case lines. Otherwise stdout contains the canonical text
  lines of §4.
* `--selftest` must work offline, on CPU, with no GPU (`CUDA_VISIBLE_DEVICES=""`),
  no package installation, and no reliance on Lean being installed. It must
  complete successfully under `-W error`: expected solver warnings are caught
  inside controlled solver calls and must not escape as Python warnings or
  exceptions.
* Required third-party imports for the NPA area are `numpy`, `scipy`, `cvxpy`,
  `clarabel` (the versions present in the locked Python 3.15 environment). The
  **live** `NPA-POS-live-clarabel-toy-sdp` case must actually call CLARABEL
  and observe solver identity `CLARABEL`.
* Non-selftest CLI modes of the verifier are outside this document; they may
  add flags. For `--selftest`, unknown options are a usage error (exit 2).

### 1.1 Verifier `--selftest` exit codes

| Code | Meaning |
|---:|---|
| `0` | Every case behaved as required: all 15 positives accepted with no codes, all 56 negatives rejected with an allowed code containing the expected primary code, and every required method agrees. JSON report (if requested) is conforming with `overall_status="pass"` and `exit_code=0`. |
| `1` | Selftest contract failure: any expected-positive was rejected, any expected-negative was accepted, a negative failed for a wrong/unallowed code, required methods disagreed or were not run, or an embedded fixture check failed. If `--json-out` was requested, the report is still written, is schema-valid, and records `overall_status="fail"`, `exit_code=1`, and the failed cases. |
| `2` | Invocation/usage/I/O error (unknown option, unusable `--json-out` path, bad CLI combination). A report is not guaranteed. |
| `3` | Required environment/dependency unavailable (cannot import `clarabel`/`cvxpy`/`numpy`/`scipy`, CLARABEL cannot be started, or a fatal harness error). A report is not guaranteed. |

A crash/traceback on a *fixture* defect (for example a solver exception on a
positive fixture) is not an acceptable exit path: catch it and return exit 1
with the corresponding failed case, while genuine missing-dependency errors
map to exit 3. On any normal outcome stdout/stderr must not contain volatile
data (timestamps, durations, memory addresses, temp paths).

---

## 2. Determinism and canonical output

1. **No volatile data.** The JSON report contains no timestamps, durations,
   hostnames, paths other than the verifier script name, PIDs, memory values,
   random seeds that vary, or raw solver timing. All fields except the
   `environment` object are byte-deterministic for a fixed verifier file and
   fixed matrix. Repeated runs with the same verifier/matrix produce
   byte-identical canonical JSON, and byte-identical stdout text lines.
2. **No floating-point JSON numbers.** Every JSON number in the report is a
   non-negative integer (counts) or `exit_code` 0/1. Real-valued measurements
   are never emitted as JSON floats; where a real quantity is exposed in an
   evidence string (not needed in the required report) it must be a fixed
   decimal string. `NaN`/`Infinity` are forbidden. The checker rejects any
   JSON float anywhere, nested included.
3. **No randomness.** All synthetic fixtures are fixed data. Any eigen/solver
   calls are deterministic given fixed inputs and single-threaded BLAS as in
   the environment lock.
4. **Canonical JSON serialization:** UTF-8, LF, produced by
   `json.dumps(report, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n"`.
   Lists keep their semantic order: `areas` and `cases` follow the matrix
   exactly; `observed_codes` and each method's `codes` are lexicographically
   sorted unique arrays; `methods` follows the case's `required_methods`
   order.
5. **Canonical matrix hash:** `report.matrix.sha256` is
   `sha256(json.dumps(matrix_obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8"))`.
   Reformatting `selftest_matrix.json` whitespace does not change the hash;
   changing any matrix value does. `report.verifier.sha256` is the raw SHA-256
   of the `checks/verify_lower_and_quantum.py` file bytes; `report.verifier.path`
   must end in `verify_lower_and_quantum.py` and should be
   `checks/verify_lower_and_quantum.py`.
6. **Determinism check:** `check_selftest_report.py A.json --compare B.json`
   validates both reports and compares canonical JSON after removing the
   `environment` object. It exits 0 iff they are identical.

---

## 3. Mandatory selftest matrix (five requirement areas)

The single source of truth for exact fixture payloads, overrides, descriptions,
and allowed codes is `selftest_matrix.json`. Totals: **71 cases = 15 positive +
56 intentional-failure**, distributed as:

| Area ID | Positive | Negative | Required methods exercised |
| :--- | ---: | ---: | :--- |
| `discrete` | 3 | 10 | `bigint_bitmask`, `direct_cyclic_chebyshev` |
| `torus` | 3 | 10 | `fraction_cyclic_linf` |
| `npa_clarabel` | 3 | 15 | `npa_clarabel_receipt` (live CLARABEL toy SDP in one positive) |
| `povm_gram_orthogonality` | 3 | 9 | `povm_gram_check`, `povm_frame_consistency`, `povm_orthogonality_check` |
| `lean_static_axioms` | 3 | 12 | `lean_static_scan`, `lean_axiom_log` |

**Case pass rule.** A positive case passes iff its observed verdict is
`accept`, `observed_codes == []`, every required method verdict is `accept`
with `codes == []`. A negative case passes iff its observed verdict is
`reject`, the expected primary code is present in `observed_codes`, every
observed code is in that case's `allowed_codes`, and every listed required
method has verdict `reject` with the primary code present and only allowed
codes. Negative cases whose failure is at the parsing/shape layer list zero
required methods; the reject verdict comes from the parser. Positives always
list at least one required method. For discrete positives and zero-conflict
negatives **both** independent exact methods must run, agree on the verdict,
and report the same primary code — a selftest passes only if both methods
produced the required decision.

### 3.1 Discrete `Z7^d` (`discrete`)

Two independent exact methods are mandatory and must be separately reported:
`bigint_bitmask` (pack points as bits of a `7^d` big-integer mask and detect
occupancy/closed-neighbour shifts without floats) and
`direct_cyclic_chebyshev` (independent pairwise loop using
`min(|x_i-y_i| mod 7, 7-|...|) <= 1` for all coordinates).

Validation precedence / codes:
`DISC_MALFORMED` (bad/missing kind/d/points/claimed_M types) →
`DISC_D_OUT_OF_RANGE` (`d` not 1..16) → `DISC_DIMENSION_MISMATCH` →
`DISC_COORDINATE_OUT_OF_RANGE` (not in `[0,6]`) →
`DISC_NON_INTEGER_COORDINATE` (floats, strings, and JSON booleans; Python
`bool` must be explicitly excluded) → `DISC_CLAIMED_M_MISMATCH`
(`claimed_M != len(points)`) → `DISC_DUPLICATE_POINT` → `DISC_CONFLICT`
(there is a pair with all cyclic coordinate distances ≤ 1).

**Positive controls (accept):**

| Case ID | Fixture |
| :--- | :--- |
| `DISC-POS-d1-M3` | d=1, points `[0],[2],[4]`. |
| `DISC-POS-d2-M10` | d=2, 10-point maximum independent set `[[0,0],[0,2],[1,5],[2,1],[2,3],[3,5],[4,1],[4,3],[5,6],[6,4]]`. |
| `DISC-POS-boundary-distance-2` | d=2, `[0,0],[2,2]`; Chebyshev distance exactly 2 is allowed. |

**Intentional failures (exact fixtures must be rejected with the shown code):**

| Case ID | Exact fixture | Required code |
| :--- | :--- | :--- |
| `DISC-NEG-duplicate-point` | d=2, `[[0,0],[0,0]]` | `DISC_DUPLICATE_POINT` |
| `DISC-NEG-single-coordinate-conflict` | d=2, `[[0,0],[1,1]]` | `DISC_CONFLICT` |
| `DISC-NEG-wrap-around-conflict` | d=2, `[[0,0],[6,6]]` (cyclic −1 in both coords) | `DISC_CONFLICT` |
| `DISC-NEG-out-of-range-coordinate` | d=2, `[[7,0]]` | `DISC_COORDINATE_OUT_OF_RANGE` |
| `DISC-NEG-non-integer-coordinate` | d=2, `[[0,1.5]]` | `DISC_NON_INTEGER_COORDINATE` |
| `DISC-NEG-boolean-coordinate` | d=2, `[[true,0]]` | `DISC_NON_INTEGER_COORDINATE` |
| `DISC-NEG-claimed-M-mismatch` | d=2, claimed_M=3, points `[[0,0],[2,2]]` | `DISC_CLAIMED_M_MISMATCH` |
| `DISC-NEG-wrong-dimension` | d=2, point `[0,0,0]` | `DISC_DIMENSION_MISMATCH` |
| `DISC-NEG-d-out-of-range` | d=17, one 17-vector | `DISC_D_OUT_OF_RANGE` |
| `DISC-NEG-malformed-missing-points` | no `points` field | `DISC_MALFORMED` |

### 3.2 Exact rational continuous torus (`torus`)

Method `fraction_cyclic_linf` parses every coordinate with
`fractions.Fraction` only. Accepted coordinate encodings: JSON integer (not
bool) or string matching optional minus sign, decimal digits, optional
`/denominator` (positive nonzero integer); no decimal point, exponent,
whitespace, `NaN`, or float. Coordinates must satisfy `0 <= x < 7/2`
(`"7/2"` is rejected; `-1/2` is rejected after parsing). Pairwise cyclic
distance is `max_i min(|x_i-y_i|, 7/2 - |x_i-y_i|) >= 1` exactly in
`Fraction` arithmetic. No numpy/float value may decide the verdict.

Validation precedence / codes:
`TORUS_MALFORMED` → `TORUS_FLOAT_NOT_ALLOWED` (JSON float, or string with
`.`/`e`/`E`) → `TORUS_INVALID_RATIONAL` (zero/invalid denominator or bad
syntax) → `TORUS_OUT_OF_RANGE` → `TORUS_DIMENSION_MISMATCH` →
`TORUS_CLAIMED_M_MISMATCH` → `TORUS_DUPLICATE_POINT` (compare exact reduced
`Fraction` vectors) → `TORUS_DISTANCE_CONFLICT`.

**Positive controls (accept):**

| Case ID | Fixture |
| :--- | :--- |
| `TORUS-POS-d1-M3-exact` | d=1, `["0"],["7/6"],["7/3"]`; cyclic spacing 7/6 > 1. |
| `TORUS-POS-boundary-distance-exact1` | d=2, `["0","0"],["1","0"],["5/2","0"]`; exact boundary 1 including wrap pair. |
| `TORUS-POS-d2-M9-grid` | d=2, 3×3 grid with coordinates `0, 7/6, 7/3` in each axis. |

**Intentional failures:** all 10 exact fixtures:

| Case ID | Exact fixture | Required code |
| :--- | :--- | :--- |
| `TORUS-NEG-near-conflict-13over14` | d=1, `["0"],["18/7"]`; cyclic distance `7/2−18/7=13/14<1` | `TORUS_DISTANCE_CONFLICT` |
| `TORUS-NEG-duplicate-nonreduced` | d=1, `["1/2"],["2/4"]` | `TORUS_DUPLICATE_POINT` |
| `TORUS-NEG-float-literal` | d=1, JSON floats `[0.0],[2.0]` | `TORUS_FLOAT_NOT_ALLOWED` |
| `TORUS-NEG-decimal-string` | d=1, `["0"],["0.5"]` | `TORUS_FLOAT_NOT_ALLOWED` |
| `TORUS-NEG-zero-denominator` | d=1, `["0"],["1/0"]` | `TORUS_INVALID_RATIONAL` |
| `TORUS-NEG-out-of-range-right-endpoint` | d=1, `["0"],["7/2"]` | `TORUS_OUT_OF_RANGE` |
| `TORUS-NEG-out-of-range-negative` | d=1, `["-1/2"]` | `TORUS_OUT_OF_RANGE` |
| `TORUS-NEG-claimed-M-mismatch` | d=1, claimed_M=3, points `["0"],["2"]` | `TORUS_CLAIMED_M_MISMATCH` |
| `TORUS-NEG-dimension-mismatch` | d=2, point `["0","0","0"]` | `TORUS_DIMENSION_MISMATCH` |
| `TORUS-NEG-malformed-missing-points` | no `points` field | `TORUS_MALFORMED` |

The verifier may additionally report whether a valid witness beats the
certified baseline via exact `Fraction(M) > Fraction("3.2588407547461085")**d`,
but that is not a validity condition for selftest fixtures.

### 3.3 NPA / CLARABEL dual-eigenvalue and residual (`npa_clarabel`)

Method `npa_clarabel_receipt` validates a canonical degree-4 receipt object.
Exact base receipt and all per-case overrides/deletions live in
`selftest_matrix.json` (`npa_base_receipt` plus `receipt_overrides` fixtures).
All numeric receipt fields are **decimal strings**, parsed exactly with
`fractions.Fraction`; no binary float arithmetic may decide tolerance checks.

Base receipt:

```json
{
  "claim": {"kind":"alpha_star_upper","graph":"C7⊠²","target_max_messages":10,"threshold":"11"},
  "npa": {"level":4,"clique_localizers":{"explicit":true,"block_dim":2,"count":49}},
  "solver": {"name":"CLARABEL","status":"optimal"},
  "objectives": {"primal":"10.9989995","dual":"10.9990000"},
  "residuals": {"primal":"0.000000001","dual":"0.000000001"},
  "psd": {"min_primal_eigenvalue":"0.0001","min_dual_eigenvalue":"0.0001"},
  "dual_eigenvalue_receipt": {
    "dual_bound":"10.9990000","threshold":"11","margin":"0.0010000",
    "eigenvalue_margin":"0.0001","verification":"exact_rational_interval"
  }
}
```

Tolerance constants (matrix `tolerances`, exact decimal strings):
`npa_residual_tol=1e-7`, `npa_gap_tol=1e-6`, `npa_psd_tol=1e-8`,
`npa_dual_margin_min=1e-6`.

**Evaluation precedence (first failing check determines the primary code):**

1. `NPA_MALFORMED` — missing/wrong-type/unparseable required field.
2. `NPA_LEVEL_NOT_4` — `npa.level != 4`.
3. `NPA_LOCALIZERS_MISSING` / `NPA_LOCALIZERS_INVALID` — explicit 2×2 clique
   localizers required (`explicit==true`, `block_dim==2`, `count==49`).
4. `NPA_SOLVER_NOT_CLARABEL` — `solver.name != "CLARABEL"` (SCS-only rejected).
5. `NPA_STATUS_NOT_OPTIMAL` — `solver.status != "optimal"`.
6. `NPA_PRIMAL_RESIDUAL_EXCEEDS_TOL` — primal residual > `1e-7`.
7. `NPA_DUAL_RESIDUAL_EXCEEDS_TOL` — dual residual > `1e-7`.
8. `NPA_PRIMAL_NOT_PSD` — min primal eigenvalue < `-1e-8`.
9. `NPA_DUAL_NOT_PSD` — min dual eigenvalue < `-1e-8`.
10. `NPA_DUALITY_GAP_EXCEEDS_TOL` — `|primal − dual| > 1e-6`.
11. `NPA_RECEIPT_MISSING` — no `dual_eigenvalue_receipt`.
12. `NPA_DUAL_RECEIPT_MISMATCH` — receipt threshold differs from claim
    threshold; `margin != threshold − dual_bound` exactly; `dual_bound <
    objectives.dual` (unjustified strengthening of the solved dual value);
    `eigenvalue_margin < 0`; or `verification` is empty.
13. Only for `claim.kind == "alpha_star_upper"`:
    `NPA_BOUND_NOT_BELOW_THRESHOLD` if `dual_bound >= threshold`.
14. Only for `claim.kind == "alpha_star_upper"`:
    `NPA_DUAL_MARGIN_INSUFFICIENT` if `margin < 1e-6`.
15. `claim.kind == "selftest_toy_sdp"` skips steps 13–14 but still enforces
    steps 1–12 and solver/residual/eigenvalue checks.

The key anti-trap: a perfectly healthy CLARABEL receipt whose dual bound is
`11.006916...` does **not** exclude 11 messages and must be rejected with
`NPA_BOUND_NOT_BELOW_THRESHOLD`, not accepted as an `alpha* ≤ 10` proof.

**Positive controls (accept):**

| Case ID | Fixture |
| :--- | :--- |
| `NPA-POS-live-clarabel-toy-sdp` | **Live** CLARABEL solve of tiny SDP `max x` s.t. `[[1,x],[x,1]] ⪰ 0` (x*=1), construct canonical receipt with `claim.kind="selftest_toy_sdp"`, threshold `"2"`, conservative dual bound ≥ solved dual, exact decimal margin, then validate via the same receipt routine. Must observe solver name `CLARABEL`. |
| `NPA-POS-upper-certificate-margin` | The base receipt above. |
| `NPA-POS-eig-within-tol` | Base with min primal eig `-1e-9`, min dual eig `-5e-9`, residuals `5e-8` (all within tolerances). |

**Intentional failures (15 exact receipts/overrides must be rejected):**

| Case ID | Defect in base receipt | Required code |
| :--- | :--- | :--- |
| `NPA-NEG-scs-only` | `solver.name="SCS"` | `NPA_SOLVER_NOT_CLARABEL` |
| `NPA-NEG-status-inaccurate` | `solver.status="optimal_inaccurate"` | `NPA_STATUS_NOT_OPTIMAL` |
| `NPA-NEG-primal-residual` | primal residual `"0.000001"` | `NPA_PRIMAL_RESIDUAL_EXCEEDS_TOL` |
| `NPA-NEG-dual-residual` | dual residual `"0.000001"` | `NPA_DUAL_RESIDUAL_EXCEEDS_TOL` |
| `NPA-NEG-duality-gap` | primal objective `"10.8000000"` vs dual `10.999` | `NPA_DUALITY_GAP_EXCEEDS_TOL` |
| `NPA-NEG-primal-eig-negative` | min primal eig `"-0.00001"` | `NPA_PRIMAL_NOT_PSD` |
| `NPA-NEG-dual-eig-negative` | min dual eig `"-0.00001"` | `NPA_DUAL_NOT_PSD` |
| `NPA-NEG-receipt-missing` | delete `dual_eigenvalue_receipt` | `NPA_RECEIPT_MISSING` |
| `NPA-NEG-dual-receipt-below-dual-obj` | receipt bound `"10.9980000"`, margin `"0.0020000"`, while dual objective is `10.9990000` | `NPA_DUAL_RECEIPT_MISMATCH` |
| `NPA-NEG-dual-margin-insufficient` | primal=dual=receipt bound `"10.9999995"`, exact margin `"0.0000005"` (<1e-6) | `NPA_DUAL_MARGIN_INSUFFICIENT` |
| `NPA-NEG-bound-not-below-threshold` | primal `"11.0069155"`, dual/receipt bound `"11.0069160"`, threshold `11`, margin `"-0.0069160"` | `NPA_BOUND_NOT_BELOW_THRESHOLD` |
| `NPA-NEG-level-not-4` | `npa.level=3` | `NPA_LEVEL_NOT_4` |
| `NPA-NEG-localizers-missing` | delete `npa.clique_localizers` | `NPA_LOCALIZERS_MISSING` |
| `NPA-NEG-localizers-not-2x2` | `block_dim=3` | `NPA_LOCALIZERS_INVALID` |
| `NPA-NEG-malformed-missing-solver` | delete `solver` | `NPA_MALFORMED` |

### 3.4 POVM Gram / frame / zero-error orthogonality (`povm_gram_orthogonality`)

A POVM witness consists of `m` messages and site vectors `w_i^u ∈ C^D`
(or equivalently effects `β_i^u = w_i^u (w_i^u)†`), with claimed local
dimension `D` and rank `r`. The verifier recomputes (never trusts manifest
claims):
* per-message frame `ρ_i = Σ_u w_i^u (w_i^u)†`;
* orthogonality inner products `⟨w_i^u, w_j^v⟩` for `i<j` and confusable
  `(u,v)` (equal or adjacent in the graph);
* stacked Gram matrix `G = W W†` and/or frame `ρ_i` eigenvalues/singular
  values for PSD and rank.

Tolerances: `povm_residual_tol=1e-12` (strict `<` acceptance for computed
orthogonality residual, frame-consistency residual, and Gram Hermiticity/PSD
residual), `povm_psd_tol=1e-10`, `povm_rank_tol=1e-8`.
`orthogonality_residual` is the maximum absolute confusable inner product;
`frame_residual = max_{i,j} ||ρ_i − ρ_j||_max`; rank is the number of
singular values above `povm_rank_tol`. Declared residual fields are optional
claims: if present and `|claimed − recomputed| > 1e-12`, reject with
`POVM_CLAIMED_RESIDUAL_MISMATCH` (a manifest claiming zero while the actual
residual is order 1 must fail even though the true residual is also > tol).

Codes: `POVM_MALFORMED`, `POVM_MESSAGE_COUNT_MISMATCH`,
`POVM_DIMENSION_MISMATCH`, `POVM_GRAM_NOT_PSD`, `POVM_RANK_MISMATCH`,
`POVM_FRAME_INCONSISTENT`, `POVM_ORTHOGONALITY_RESIDUAL_EXCEEDS_TOL`,
`POVM_CLAIMED_RESIDUAL_MISMATCH`.

Method responsibilities: `povm_gram_check` checks Hermiticity/PSD/rank;
`povm_frame_consistency` checks common frame `ρ_i` equality;
`povm_orthogonality_check` checks confusable inner products and declared
residual truthfulness. Each case lists only the deciding method(s).

**Positive controls (accept):**

| Case ID | Fixture |
| :--- | :--- |
| `POVM-POS-classical-m10-C7sq-exact` | Exact integer vector code on `C7⊠²`: m=10, N=49 sites, D=r=3. Independent set vertices `I=[0,2,12,15,17,26,29,31,41,46]` (index `7*x+y`). Message i has `w_i[I[(i+j)%10]] = e_j`, j=0,1,2. Every frame is `I_3`, all confusable inner products are exactly 0, Gram PSD rank 3. |
| `POVM-POS-m11-isolated-graph-exact` | Internal m=11 path fixture on a toy 11-isolated-vertex graph (NO edges), D=r=1, message i has `w_i[i]=1`. Exercises m=11 count/rank/orthogonality logic only; **not** a `C7⊠²` code and not evidence about `alpha*`. |
| `POVM-POS-near-boundary-residual-5e-13` | Exact m=10 code with `w[9][0][0] += 5e-13`; orthogonality and frame residuals are 5e-13 < 1e-12, so accepted. |

**Intentional failures (9 exact fixtures must be rejected):**

| Case ID | Defect | Required code |
| :--- | :--- | :--- |
| `POVM-NEG-orthogonality-violation` | m=10 code, `w[9][0][0]=1` (was 0), inner product with msg0 equals 1 | `POVM_ORTHOGONALITY_RESIDUAL_EXCEEDS_TOL` |
| `POVM-NEG-residual-exceeds-tol` | m=10 code, `w[9][0][0]+=2e-12` (>1e-12 tol) | `POVM_ORTHOGONALITY_RESIDUAL_EXCEEDS_TOL` |
| `POVM-NEG-frame-inconsistent` | m=10 code, `w[9][0][1]=2` (scale e1 by 2); frames differ by 3 | `POVM_FRAME_INCONSISTENT` |
| `POVM-NEG-gram-not-psd` | toy declared Gram `[[1,2],[2,1]]` (eigs 3,−1) | `POVM_GRAM_NOT_PSD` |
| `POVM-NEG-gram-rank-deficient` | "non-independent quantum Gram": toy 3-isolated-vertex graph, m=3, D=3, declared rank 3, but all frames are `diag(1,1,0)` (rank 2); vectors msg0: v0=e0,v1=e1; msg1: v1=e0,v2=e1; msg2: v2=e0,v0=e1 | `POVM_RANK_MISMATCH` |
| `POVM-NEG-claimed-residual-false` | m=10 code with `w[9][0][0]=1` but manifest declares `orthogonality_residual="0"` | `POVM_CLAIMED_RESIDUAL_MISMATCH` (allowed additional: `POVM_ORTHOGONALITY_RESIDUAL_EXCEEDS_TOL`) |
| `POVM-NEG-message-count-mismatch` | manifest m=11 but only 10 message blocks | `POVM_MESSAGE_COUNT_MISMATCH` |
| `POVM-NEG-dimension-mismatch` | manifest local_dim=4 but vectors length 3 | `POVM_DIMENSION_MISMATCH` |
| `POVM-NEG-malformed-missing-effects` | no vector/effect field | `POVM_MALFORMED` |

### 3.5 Lean static scan + kernel `#print axioms` log (`lean_static_axioms`)

Selftest fixtures are embedded Lean source/log strings; `--selftest` must not
invoke a Lean binary. Two required methods:
* `lean_static_scan`: tokenize Lean enough to ignore line comments `-- ...`,
  nested block comments `/- ... -/`, and string/char literals; then require
  the claimed theorem is declared and reject the forbidden tokens
  `sorry`, `admit`, `axiom`, `constant`, `unsafe`, `partial`,
  `native_decide`, `implemented_by`, `extern`. Codes:
  `LEAN_STATIC_SORRY`, `LEAN_STATIC_ADMIT`, `LEAN_STATIC_AXIOM_DECL`,
  `LEAN_STATIC_UNSAFE` (for unsafe/partial/extern/implemented_by/constant),
  `LEAN_STATIC_NATIVE_DECIDE`, `LEAN_STATIC_THEOREM_MISSING`,
  `LEAN_MALFORMED`.
* `lean_axiom_log`: parse canonical Lean 4.32.2 `#print axioms` output:
  `'<name>' depends on axioms: [<a1>, <a2>, ...]` or
  `'<name>' does not depend on any axioms`. The theorem name must equal the
  claimed theorem exactly. Every listed axiom must be in the exact allow-list
  `{propext, Classical.choice, Quot.sound}`; any other name (including
  `sorryAx`, `Lean.ofReduceBool`, `Lean.trustCompiler`, `badUserAxiom`) is
  forbidden. Codes: `LEAN_AXIOM_LOG_MISSING`, `LEAN_AXIOM_LOG_MALFORMED`,
  `LEAN_AXIOM_LOG_THEOREM_MISMATCH`, `LEAN_AXIOM_FORBIDDEN`.

**Positive controls (accept):**

| Case ID | Fixture |
| :--- | :--- |
| `LEAN-POS-allowed-axioms` | Clean source declaring `selftest_clean`; log `'selftest_clean' depends on axioms: [propext, Classical.choice, Quot.sound]`. |
| `LEAN-POS-no-axioms` | Clean source declaring `selftest_no_axioms`; log `'selftest_no_axioms' does not depend on any axioms`. |
| `LEAN-POS-sorry-in-comment-ignored` | Forbidden words only in line comment, nested block comment, and a string literal; real declaration `selftest_comment_clean`; log lists `[propext]`. Static scanner must not false-positive. |

**Intentional failures (12 exact fixtures must be rejected):**

| Case ID | Defect | Required code |
| :--- | :--- | :--- |
| `LEAN-NEG-sorry` | source has real `sorry` in proof | `LEAN_STATIC_SORRY` |
| `LEAN-NEG-admit` | source has `admit` | `LEAN_STATIC_ADMIT` |
| `LEAN-NEG-axiom-decl` | source has `axiom bad_axiom : False` | `LEAN_STATIC_AXIOM_DECL` |
| `LEAN-NEG-unsafe-or-extern` | source has `unsafe def bad_unsafe` | `LEAN_STATIC_UNSAFE` |
| `LEAN-NEG-native-decide-static` | source uses `native_decide` | `LEAN_STATIC_NATIVE_DECIDE` |
| `LEAN-NEG-missing-theorem-decl` | claimed `selftest_missing` not declared (only `other_theorem`) | `LEAN_STATIC_THEOREM_MISSING` |
| `LEAN-NEG-axiom-sorryAx` | log lists `sorryAx` | `LEAN_AXIOM_FORBIDDEN` |
| `LEAN-NEG-axiom-ofReduceBool` | log lists `Lean.ofReduceBool` | `LEAN_AXIOM_FORBIDDEN` |
| `LEAN-NEG-axiom-log-missing` | no axiom log supplied | `LEAN_AXIOM_LOG_MISSING` |
| `LEAN-NEG-axiom-log-malformed` | truncated log `'selftest_clean' depends on axioms: [propext,` | `LEAN_AXIOM_LOG_MALFORMED` |
| `LEAN-NEG-axiom-log-wrong-theorem` | log is for `other_theorem` while claimed is `selftest_clean` | `LEAN_AXIOM_LOG_THEOREM_MISMATCH` |
| `LEAN-NEG-axiom-log-extra-axiom` | log adds `badUserAxiom` to allowed three | `LEAN_AXIOM_FORBIDDEN` |

---

## 4. Deterministic stdout text format (when `--json-out -` is not used)

Exactly one line per matrix case in canonical order:

```
CASE <case_id> AREA <area_id> EXPECT <accept|reject> OBSERVED <accept|reject> STATUS <pass|fail> CODES <comma-separated sorted codes or ->
```

followed by exactly one final line:

```
SELFTEST total=<int> passed=<int> failed=<int> status=<pass|fail> matrix_sha256=<64hex>
```

No ANSI escapes, timestamps, durations, or extra stdout lines. If
`--json-out PATH` is given (PATH not `-`), these lines still go to stdout and
the canonical JSON is written atomically to PATH. With `--json-out -`, stdout
is exactly the canonical JSON line and no text lines.

---

## 5. Machine-readable JSON summary report (`schema_version="1.0.0"`)

The formal schema is `selftest_report.schema.json`; it is closed
(`additionalProperties: false` at every object level). Every field below is
required, no extras.

### 5.1 Top level

| Field | Value |
| :--- | :--- |
| `schema_version` | `"1.0.0"` |
| `report_kind` | `"verify_lower_and_quantum_selftest"` |
| `campaign` | `"2026-12-21_144agent-lower-and-quantum-breakthrough"` |
| `verifier` | `{path, sha256, version}`; path ends in `verify_lower_and_quantum.py` (canonically `checks/verify_lower_and_quantum.py`); sha256 = raw file SHA-256 (64 lowercase hex); version non-empty deterministic string |
| `matrix` | `{matrix_id:"lq-p6-w13-selftest-matrix-v1", matrix_version:"1.0.0", sha256:<canonical matrix hash>}` |
| `environment` | `{python_version, clarabel_version, cvxpy_version, numpy_version, scipy_version}` all non-empty strings (from package `__version__` / `platform.python_version()`); this is the only object ignored by `--compare` |
| `tolerances` | exact copy of matrix tolerances (fixed decimal strings, see §3.3–3.4) |
| `overall_status` | `"pass"` iff every case status is `"pass"`, else `"fail"` |
| `exit_code` | `0` iff `overall_status=="pass"`, else `1` |
| `summary` | counts below |
| `areas` | 5 area objects in canonical order |
| `cases` | 71 case objects in canonical matrix order |

### 5.2 Counts, areas, cases

`summary` keys (all non-negative integers):
`total`, `passed`, `failed`, `positive_total`, `positive_passed`,
`negative_total`, `negative_passed`, `areas_total` (=5), `areas_passed`.

Each `areas[i]` (exact order `discrete`, `torus`, `npa_clarabel`,
`povm_gram_orthogonality`, `lean_static_axioms`):
`{"area_id", "total", "passed", "failed", "status"}` with `total = passed+failed`,
`status = "pass"` iff `failed==0`.

Each `cases[i]` (exact order of `selftest_matrix.json`):
```json
{
  "case_id": "...",
  "area_id": "...",
  "fixture_kind": "positive",
  "expected_verdict": "accept",
  "observed_verdict": "accept",
  "expected_primary_code": null,
  "observed_codes": [],
  "status": "pass",
  "methods": [
    {"method": "bigint_bitmask", "verdict": "accept", "codes": []},
    {"method": "direct_cyclic_chebyshev", "verdict": "accept", "codes": []}
  ]
}
```

* `fixture_kind`, `expected_verdict`, `expected_primary_code` must equal the
  matrix entry for that `case_id`.
* `observed_codes` and method `codes` are lexicographically sorted unique
  arrays of uppercase failure codes; for a positive case both are always `[]`.
* `methods` has exactly the matrix `required_methods` for the case, in the
  same order (for parser-level negatives that list is empty for both). Each
  method's `verdict` equals the case's `observed_verdict`.
* `status` is `"pass"` iff the case pass rule in §3 holds; the checker
  recomputes it and rejects any mismatch.
* Case IDs follow `^(DISC|TORUS|NPA|POVM|LEAN)-(POS|NEG)-[A-Za-z0-9-]+$`.

### 5.3 Canonical hash and serialization

```python
canon = json.dumps(matrix_obj, sort_keys=True, separators=(",", ":"),
                   ensure_ascii=False).encode("utf-8")
matrix_sha256 = hashlib.sha256(canon).hexdigest()
```

For the shipped `selftest_matrix.json` this is
`f1cf2690b68bf9ee93eda522b38afab73eb05cd1a79d1fe18b6e552f241a32b6`.
The report file itself is written as canonical compact JSON plus one `\n`.

---

## 6. Checker script (`check_selftest_report.py`)

Stdlib-only; run with the locked interpreter:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  check_selftest_report.py REPORT.json --matrix selftest_matrix.json \
  [--verifier ../../../../../../checks/verify_lower_and_quantum.py] \
  [--allow-fail]
```

It validates: closed schema shape/types/enums, absence of any JSON float,
matrix hash, verifier hash when `--verifier` supplied, exact matrix order and
case metadata, per-method names/verdict/codes rules, per-case semantic status,
summary counts, per-area counts/status, overall status/exit-code consistency.
Any violation prints `REPORT-INVALID <reason>` and exits 3. A conforming report
with `overall_status="fail"` prints `REPORT-GATE-FAIL ...` and exits 1 (use
`--allow-fail` to accept it structurally); a conforming passing report prints
`REPORT-OK ...` and exits 0.

Checker exit codes: `0` valid+pass (or valid with `--allow-fail`, or
`--selfcheck` pass, or `--compare` equal), `1` valid but gate failed (or
compare differs or selfcheck failed), `2` usage/I/O error, `3` schema/contract
violation.

Special modes:
* `--selfcheck`: builds a synthetic conforming passing report, asserts it is
  accepted, asserts 19 invalid mutants are rejected (float field, timestamp
  extra field, missing case, reordered cases, duplicate ID, negative accepted,
  wrong failure code, missing method, method verdict disagreement, summary
  count mismatch, area count mismatch, overall fail with exit 0, matrix hash
  mismatch, tolerance tamper, unknown case key, wrong schema version,
  unsorted codes, nested float code, positive rejected with pass status), and
  asserts a schema-valid internally consistent *failing* report is gated
  (structurally valid, gate not OK). Prints `SELFCHECK PASS ...` and exits 0.
* `--compare OTHER.json`: validates both reports and requires canonical
  equality after removing `environment`; prints `COMPARE-OK deterministic=yes`
  exit 0 or `COMPARE-DIFFER ...` exit 1.

Example integrate-and-gate flow:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --selftest --json-out /tmp/selftest_report.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w13/check_selftest_report.py \
  /tmp/selftest_report.json --verifier checks/verify_lower_and_quantum.py
```

---

## 7. Integration checklist for the verifier author

1. Embed the 71 cases (IDs, order, kinds, primary/allowed codes,
   required methods, fixtures, tolerances) from `selftest_matrix.json`; the
   report's `matrix.sha256` must match §5.3.
2. Implement exact arithmetic for discrete (two independent methods), torus
   (`Fraction` only), NPA receipt checks (`Fraction` for all decimal/tolerance
   comparisons), POVM Gram/frame/orthogonality, and Lean static/log checks.
3. Generate the report fields exactly as in §5; no floats, no extra keys, no
   volatile fields; sort codes lexicographically; keep methods in required
   order.
4. Implement exit codes 0/1/2/3 of §1.1 and the stdout lines of §4.
5. Run `--selftest --json-out` twice and verify `check_selftest_report.py`
   accepts the report and `--compare` says deterministic; run
   `check_selftest_report.py --selfcheck` as the checker's own control.

## 8. What this specification does not claim

This is a verifier-contract deliverable, not a mathematical lower-bound or
quantum witness. None of the fixtures are campaign candidate records; the
`m=11` POVM positive control is explicitly a toy empty-graph logic fixture,
and the NPA positives are receipt-validation fixtures (one live tiny CLARABEL
SDP plus embedded canonical receipts), not a claim that `alpha*(C7⊠²)=10`.
