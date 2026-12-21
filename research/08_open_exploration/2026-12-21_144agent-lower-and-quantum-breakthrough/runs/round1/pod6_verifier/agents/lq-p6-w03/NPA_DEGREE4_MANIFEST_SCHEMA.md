# CLARABEL-only degree-4 NPA manifest schema (`npa-degree4-manifest/1.0`)

Task: `lq-p6-w03` (Pod 6, 2026-12-21 lower-bound / quantum campaign).
Status: **prototype schema + independent verifier + synthetic fixtures**; lead
integrates into `checks/verify_lower_and_quantum.py`.

This is the machine-readable contract for Pod-4 NPA artifacts that claim a
degree-4 NPA bound on `alpha*(C7 strong C7)` (or any closely related
moment/localizer SDP in this campaign). It is enforced by
[`verify_npa_manifest.py`](verify_npa_manifest.py), which shares no code with
any producer and imports only the standard library + `numpy`.

The JSON Schema file [`npa_degree4_manifest.schema.json`](npa_degree4_manifest.schema.json)
mirrors this document for tooling; the executable authority is the manual
validator in `verify_npa_manifest.py` (the allowed dependency list does not
include `jsonschema`).

---

## 1. Mathematical standard form (maximisation only)

Every manifest describes an SDP written as a **maximisation**:

```
primal:   maximize   c0 + c^T x
          subject to A_i(x) = A0_i + sum_j x_j A_ij  >=  0      (i = 1..I)
                     E x = d                                   (m_eq rows)

dual:     minimize   c0 + sum_i <A0_i, Y_i> + d^T z
          subject to Y_i >= 0,   i = 1..I
                     r := c + sum_i A_i^*(Y_i) - E^T z = 0,
          where A_i^*(Y)_j = <A_ij, Y> = trace(A_ij^T Y).
```

`x in R^n` is the vector of symmetry-reduced moment parameters (what CVXPY
optimises); `Y_i` are symmetric `s_i x s_i` dual PSD matrices and `z in R^{m_eq}`
the equality multipliers. This is exactly the structure produced by
`npa2_sdp.py`-style "blocks = A0 + tensordot(Acoef, x)" SDPs (one block per
moment/localizer sector), and it reproduces CVXPY's `constraint.dual_value`
convention for `cp.Maximize(c @ x + c0)` with `A_i(x) >> 0`, `E @ x == d`
(verified numerically on the toy fixtures):

* `c0 + sum_j x_j c_j` equals `P = primal objective`;
* `D = c0 + sum_i <A0_i, Y_i> + d^T z` equals the dual objective;
* `r = c + sum_i A_i^*(Y_i) - E^T z` is the stationarity residual.

Weak duality (exact algebra): if `Ex = d`, `A_i(x) >= 0`, `Y_i >= 0` and `r = 0`

```
P = c0 + c^T x = D - sum_i <Y_i, A_i(x)> <= D.
```

So a feasible dual point certifies `SDP_opt <= D`; a feasible primal point
certifies `SDP_opt >= P`.

Linear inequalities `a^T x >= b` are represented as `1 x 1` PSD blocks with
`role: "scalar_inequality"`, `A0 = [-b]`, `Acoef = a`, `basis_ref = null`.

---

## 2. Directory / file layout

One artifact directory contains:

```
<artifact_dir>/
  manifest.json
  problem_data.npz      # c, c0, E, d, A0__<block>, Acoef__<block>  (float64)
  solution_data.npz     # x, z, Y__<block>                          (float64)
  ... producer scripts / logs (optional; list them in provenance)
```

* All paths in `manifest.json` are **relative to the manifest's directory**;
  absolute paths or any `..` component are rejected (`unsafe_path`).
* `data_files.problem` / `data_files.solution` name the two `.npz` files.
* Every data file must be listed in `files` with its **SHA-256** (`hash_mismatch`
  / `file_missing` / `file_not_hashed` otherwise). `np.load` is called with
  `allow_pickle=False`.
* Array keys are fixed by convention from the block `name`:
  `A0__<name>`, `Acoef__<name>`, `Y__<name>`.
* Block names must match `[A-Za-z_][A-Za-z0-9_]*`.

Array shapes (`n = len(c)`, `s_i = block.size`, `m_eq = E.shape[0]`):

| key | shape | meaning |
|---|---|---|
| `c` | `(n,)` | objective vector |
| `c0` | scalar | objective constant |
| `E` | `(m_eq, n)` | equality matrix (may be `(0, n)`) |
| `d` | `(m_eq,)` | equality RHS (may be `(0,)`) |
| `A0__<name>` | `(s_i, s_i)` | block constant term, symmetric |
| `Acoef__<name>` | `(n, s_i, s_i)` | affine coefficients, symmetric in axes 1,2 |
| `x` | `(n,)` | primal parameter vector |
| `z` | `(m_eq,)` | equality duals |
| `Y__<name>` | `(s_i, s_i)` | dual block matrix, symmetric |

All entries must be finite real numbers (`nonfinite_value`, `dtype_invalid`).
An asymmetry of more than `1e-8 * max(1, max|matrix|)` is rejected
(`asymmetric_block_coefficient`, `asymmetric_dual_block`); otherwise the
verifier symmetrises before computing eigenvalues.

For dense symmetry-reduced SDPs of the `npa2_sdp.py` size this is small
(toy: `n=4`; degree-4 Pod-4: `n` a few hundred/thousand, `sum s_i^2 * n` is the
storage driver). If a producer needs a sparse/compressed representation, the
prototype does not implement it — keep `Acoef` dense in `.npz` (optionally
`np.savez_compressed`) or extend the loader in the integrated verifier.

---

## 3. `manifest.json` fields

Required unless marked optional. Unknown extra keys are allowed but ignored
(do not hide acceptance data in them).

### 3.1 Identity / provenance

| field | type | rule |
|---|---|---|
| `schema_version` | string | exactly `"npa-degree4-manifest/1.0"` |
| `artifact_id` | non-empty string | unique id |
| `kind` | string | exactly `"npa_sdp_certificate"` |
| `provenance` | object | must contain non-empty string `pod`, `agent`; optional `campaign`, `script`, `created_utc`, `notes` |

### 3.2 `claim`

| field | type | rule |
|---|---|---|
| `direction` | `"upper"` or `"lower"` | direction of the claimed bound on `quantity` |
| `relation` | `"<="`, `"<"`, `">="`, `">"` | upper ⇒ `<=` or `<`; lower ⇒ `>=` or `>` |
| `value` | finite number | claimed bound (e.g. `10` or `11`) |
| `required_margin` | finite number, optional (default `0.0`) | extra safety separation demanded by the producer |
| `quantity` | non-empty string | what is bounded, e.g. `"alpha_star(C7 strong C7)"` |
| `model_reduction` | non-empty string | why the SDP optimum bounds `quantity` (human-review hook; see §6) |

Allowed combinations of `direction` with `model.bound_type`:

| `model.bound_type` | meaning | allowed `claim.direction` | required `certificate.direction` |
|---|---|---|---|
| `"relaxation_upper"` | SDP is a **relaxation**: `quantity <= SDP_opt` (the NPA upper-bound case for `alpha*`) | `"upper"` only | `"dual"` |
| `"restriction_lower"` | SDP is a **restriction**: `SDP_opt <= quantity` | `"lower"` only | `"primal"` |
| `"sdp_optimum"` | `quantity` is the SDP optimum itself | `"upper"` or `"lower"` | `"dual"` for upper, `"primal"` for lower |

Any other pairing is rejected (`claim_direction_inconsistent_with_model`,
`certificate_direction_mismatch`). **Pod-4 upper artifacts must use
`bound_type: "relaxation_upper"`, `claim.direction: "upper"`,
`certificate.direction: "dual"`.**

### 3.3 `model`

| field | type | rule |
|---|---|---|
| `graph` | string | e.g. `"C7 strong C7"` |
| `formulation` | non-empty string | e.g. `"npa_tracial_projective_degree4"` |
| `npa_degree` | integer | **must be exactly 4** (`degree_invalid`) |
| `degree` | optional | if present must also be 4 |
| `bound_type` | enum | see §3.2 |
| `moment_basis` | object | `{name, description, words, size}`; non-empty `words` of distinct non-empty strings; `size == len(words)` |
| `localizer_bases` | list, non-empty | each `{name, description, words, size, localizer(optional)}`; same word/size rules; names unique across bases |
| `blocks` | list, non-empty | each `{name, role, size, basis_ref}`; ≥1 `role:"moment"` and ≥1 `role:"localizer"` |
| `objective` | object | `{sense:"maximize", c_key:"c", c0_key:"c0"}`; `sense` must be `"maximize"` |
| `equalities` | object | `{E_key:"E", d_key:"d"}` |
| `dimension` | optional int | `n` |

Role rules:

* `role: "moment"` — `basis_ref` must equal `model.moment_basis.name`, and
  `size` must equal that basis size.
* `role: "localizer"` — `basis_ref` must equal one of
  `model.localizer_bases[*].name` (for Pod-4 upper: the explicit `2x2` clique
  localizers), size must match.
* `role: "scalar_inequality"` — `size` must be 1, `basis_ref` must be `null`.
* `basis_ref` naming an undeclared basis or a size mismatch is rejected
  (`block_basis_unknown`, `block_basis_size_mismatch`, `block_basis_mismatch`).

`basis_ref`/`words` make the moment and localizer bases auditable. Words are
free labels (e.g. `["1", "A_0", "A_1", ...]`); the verifier checks explicit
presence, non-emptiness, uniqueness, and size consistency, not the algebra of
the word labels. The algebraic derivation belongs to `claim.model_reduction`.

### 3.4 `solver` (CLARABEL-only)

| field | type | rule |
|---|---|---|
| `name` | string | **must be exactly `"CLARABEL"`**; any name containing `SCS` is rejected with `solver_scs_only_rejected`; any other name with `solver_not_clarabel` |
| `version` | string | clarabel version |
| `status` | string | `"optimal"` or `"optimal_inaccurate"` (latter passes with warning `solver_status_optimal_inaccurate`; numeric thresholds still apply) |
| `settings` | object, optional | e.g. `{"tol_gap_abs":1e-9,"tol_gap_rel":1e-9,"tol_feas":1e-9}` |
| `num_iters` | int, optional | solver iterations |
| `solve_time_s` | number, optional | wall time |
| `cvxpy_version` | string, optional | provenance |

**Zero SCS-only claims:** `solver.name` must be CLARABEL. Cross-check runs with
SCS (if any) must not be the certificate source and must not appear as
`solver.name`; the numeric receipt blocks (below) are what make an SCS
artifact fail even if it were mislabelled: a typical SCS residual violates the
primal/dual PSD or gap/stationarity thresholds.

### 3.5 Reported receipt sections (must be present and cross-checked)

These are the producer's claims about the solution; the verifier recomputes
every one from the `.npz` arrays and requires
`|reported - recomputed| <= 1e-7 * max(1, |recomputed|, |reported|)` for each
(`receipt_mismatch` / `receipt_missing_fields` otherwise).

`objectives`:

```json
{"sense": "maximize", "primal": 1.0, "dual": 1.0, "gap": 0.0}
```

`residuals`:

```json
{"primal_equality_inf": 0.0, "dual_stationarity_inf": 0.0,
 "primal_psd_min_eig": 0.0, "dual_psd_min_eig": 0.0,
 "duality_gap_rel": 0.0}
```

`psd`:

```json
{"blocks": [{"name": "M", "role": "moment", "size": 3,
             "primal_min_eig": 0.0, "primal_max_eig": 0.0,
             "dual_min_eig": 0.0, "dual_max_eig": 0.0}],
 "primal_global_min_eig": 0.0, "dual_global_min_eig": 0.0}
```

`dual_receipt` (the dual certificate / eigenvalue receipt with margins):

```json
{"dual_objective": 1.0,
 "dual_min_eig": 0.0,
 "psd_margin": 1e-8,
 "stationarity_residual_inf": 0.0,
 "error_budget": 2e-7,
 "certified_bound": 1.0000002,
 "margin_to_claim": 0.0009998}
```

Definitions:

* `dual_min_eig = min_i lambda_min(Y_i)` (symmetrised);
  `psd_margin = dual_min_eig + TOL_PSD` (signed margin above the acceptance
  floor `-TOL_PSD`; non-negative ⇔ dual PSD acceptance). `primal_psd_min_eig =
  min_i lambda_min(A_i(x))`.
* `duality_gap_rel = |P - D| / max(1, |P|, |D|)`.
* `error_budget` and `certified_bound` / `margin_to_claim` are defined in §4.

Producers can generate all four sections with the verifier's own reference
functions:

```python
import verify_npa_manifest as V
computed = V.evaluate_arrays(c, c0, E, d, blocks, x, z, dual)
sections = V.reported_sections_from_computed(computed, claim)
manifest.update(sections)
```

(`make_fixtures.py` does exactly this.)

### 3.6 `certificate`

```json
{"direction": "dual", "description": "dual feasible (Y_i,z) certifies SDP_opt <= dual_objective"}
```

`direction` selects the bound used for the claim (§3.2). Both primal `x` and
dual `(Y_i, z)` arrays are always required so that primal and dual residuals
and spectra can be verified.

### 3.7 `data_files` and `files`

```json
"data_files": {"problem": "problem_data.npz", "solution": "solution_data.npz"},
"files": [
  {"path": "problem_data.npz", "sha256": "<64 hex>", "bytes": 1234},
  {"path": "solution_data.npz", "sha256": "<64 hex>", "bytes": 5678}
]
```

---

## 4. Exact acceptance inequalities

Let `eps_psd = 1e-8`, `eps_eq = 1e-8`, `eps_stat = 1e-8`, `eps_gap = 1e-7`,
`eps_receipt = 1e-7` (fixed constants in `verify_npa_manifest.DEFAULT_TOLERANCES`;
not tunable per artifact). Symmetrise `A0_i`, `A_ij`, `Y_i`. Define

```
A_i(x)  = A0_i + sum_j x_j A_ij
P       = c0 + c^T x
D       = c0 + sum_i <A0_i, Y_i> + d^T z
r       = c + sum_i A_i^*(Y_i) - E^T z
e       = E x - d
gap     = P - D
s_stat  = max(1, ||c||_inf, ||sum_i A_i^*(Y_i)||_inf, ||E^T z||_inf)
s_eq    = max(1, ||d||_inf)
s_obj   = max(1, |P|, |D|)
```

A manifest **passes** iff the structural / solver / hash rules of §3 hold and
all of the following numeric conditions hold:

| # | condition | inequality | reason code on failure |
|---|---|---|---|
| 1 | primal PSD | `lambda_min(A_i(x)) >= -eps_psd` for all `i` | `primal_psd_violation` |
| 2 | dual PSD | `lambda_min(Y_i) >= -eps_psd` for all `i` | `dual_psd_violation` |
| 3 | primal equality | `||e||_inf <= eps_eq * s_eq` | `primal_equality_violation` |
| 4 | dual stationarity | `||r||_inf <= eps_stat * s_stat` | `dual_stationarity_violation` |
| 5 | duality gap | `|gap| <= eps_gap * s_obj` | `duality_gap_violation` |
| 6 | receipt agreement | for every reported number: `|v_rep - v_rec| <= eps_receipt * max(1, |v_rec|, |v_rep|)`; all required fields present; block names/roles/sizes match | `receipt_mismatch`, `receipt_missing_fields` |
| 7 | solver / degree / bases / direction / hashes | §3 | respective codes |

**Conservative error budget and certified bound.** Because residuals and
eigenvalues are numeric, the certified bound is widened by

```
err = eps_psd  * (1 + sum_i Tr(Y_i))
    + eps_stat * s_stat * (1 + ||x||_1)
    + eps_eq   * s_eq   * (1 + ||z||_1)
    + eps_gap  * s_obj
U = D + err        (upper certificate)
L = P - err        (lower certificate)
```

**Claim check** with `value = claim.value`, `m_req = claim.required_margin`:

* upper, relation `<=`: `U + m_req <= value`
* upper, relation `<` : `U + m_req < value`
* lower, relation `>=`: `L - m_req >= value`
* lower, relation `>` : `L - m_req > value`

Failure ⇒ `claim_not_certified` (reason detail reports `certified_bound`,
`margin_to_claim = value - U` for upper or `L - value` for lower, and
`required_margin`).

**Certificate direction.** For `bound_type: "relaxation_upper"` (Pod-4 NPA):
an upper claim on `alpha*` requires `certificate.direction: "dual"`. A primal
feasible point alone can only lower-bound `SDP_opt`, which does **not** lower-
bound `alpha*` (since `alpha* <= SDP_opt`); such a manifest is rejected with
`claim_direction_inconsistent_with_model` or `certificate_direction_mismatch`.
Conversely, `sdp_optimum` upper claims use the dual bound `U`; lower claims
use the primal bound `L`.

**Why these tolerances.** CLARABEL at `tol_gap_abs = tol_gap_rel = tol_feas =
1e-9..1e-10` on O(10–1000)-dimension moment SDPs typically gives `~1e-10..1e-8`
eigenvalue/residual floors. The thresholds accept genuine CLARABEL solutions
at machine/1e-9 precision while rejecting SCS-scale pseudo-moments (the old
SCS near-feasible `m=11` point had worst block eigenvalue `-1.92e-9`, which is
accepted by `-eps_psd` only marginally; but the point was produced by SCS, so
`solver.name != "CLARABEL"` rejects it outright, and its large residual/gap
would fail conditions 3–5 anyway). The `err` budget is a conservative numeric
allowance, not a formal interval proof: it grows with the dual trace and the
`l1` norms of `x`, `z` so that an ill-scaled but accepted solution cannot
silently produce an over-sharp bound.

**Recommended producer practice.** Before writing a manifest, verify
`max_i lambda_min(Y_i) >= 0` (or `>= -1e-9`), `||r||_inf <= 1e-9`, `||e||_inf
<= 1e-9`, and make the claimed value comfortably larger than `U + m_req`
(e.g. ≥ `1e-5` margin for `alpha* <= 11` style thresholds). For a claim
`alpha* < 11`, use `relation: "<"`, `value: 11`; for `alpha* <= 10`, use
`relation: "<="`, `value: 10`. Report `optimal_inaccurate` honestly (it still
needs to pass every numeric threshold).

---

## 5. Minimal example (from `fixtures/toy_good_relaxation_upper/manifest.json`)

A genuine CLARABEL-solved toy SDP:

```
variables (p, a, b, u)
M(x) = [[1, p, a], [p, p, b], [a, b, u]] >= 0        (moment, 3x3)
L(x) = [[p, b], [b, u]] >= 0                          (localizer, 2x2)
2p + a = 1,   maximize p                              optimum = 1.0
```

CLARABEL (via CVXPY, `tol_gap_abs=tol_gap_rel=tol_feas=1e-10`) gives
`status=optimal`, `P = 1.0000000000166`, `D = 1.0000000000428`,
`||e||_inf = 4.4e-16`, `||r||_inf = 6.7e-11`, `lambda_min(Y_M) = 1.38e-11`,
`lambda_min(Y_L) = 1.89e-11`, `err = 2.04e-7`, `U = 1.0000002044`.
With `claim: {"direction":"upper","relation":"<=","value":1.001}` the manifest
passes (`margin_to_claim = 9.998e-4`). The same solution with
`claim.direction: "lower"` and `certificate.direction: "primal"` certifies
`L = 0.9999997957 >= 0.999`.

Producer recipe (CVXPY + CLARABEL):

```python
prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
assert prob.status in ("optimal", "optimal_inaccurate")
x        = np.asarray(x_expr.value, float).ravel()
Y        = [np.asarray(c.dual_value, float) for c in psd_constraints]
z        = np.asarray(eq_constraint.dual_value, float).ravel()
# store A0/Acoef/c/E/d with np.savez, fill reported sections via
# verify_npa_manifest.reported_sections_from_computed(...)
```

---

## 6. What the verifier certifies — and what it does not

**Certified (numeric, independently recomputed from the hashed arrays):**

1. the stored arrays are hash-consistent and structurally valid;
2. the primal blocks rebuilt from `(A0, Acoef, x)` are PSD to `-1e-8` and
   satisfy `E x = d` to relative `1e-8`;
3. the stored dual blocks `Y_i` are PSD to `-1e-8` and satisfy the
   stationarity identity to relative `1e-8`;
4. `P` and `D` agree to `1e-7` relative and the producer's full receipt
   (`objectives`, `residuals`, `psd`, `dual_receipt`) matches the recomputed
   values to `1e-7`;
5. the claim inequality holds with the conservative error budget of §4, and
   the certificate direction matches the claim direction for the declared
   `model.bound_type`.

**Not certified (must be reviewed separately at sync):**

* the **model-reduction theorem** `alpha*(C7⊠²) <= SDP_opt` (or any
  `quantity <= SDP_opt` statement) — the manifest records it in
  `claim.model_reduction` + explicit `moment_basis` / `localizer_bases`, and a
  human or a second independent script must check the word-to-moment
  correspondence, the `2x2` clique localizers, and the normalization;
* **exact arithmetic**: all checks are float64 with the stated tolerances and
  error budget; an exact rational dual certificate (or interval arithmetic)
  would be a strictly stronger upgrade path;
* that CLARABEL actually produced the stored point: `solver.name/status` is a
  provenance declaration, and the numeric certificate is checked on its own
  merits;
* that a passing NPA bound resolves `alpha* in {10,11}`: for
  `relaxation_upper`, a bound `SDP_opt < 11` refutes `alpha*=11` only if the
  reduction is valid (e.g. `alpha* <= 10` if the bound is `<= 10`).

---

## 7. Verifier output / reason codes

`verify_manifest_file(path)` returns (and CLI prints / `--json-out` writes):

```json
{
  "manifest_path": "...", "artifact_id": "...", "verdict": "pass" | "fail",
  "ok": true, "reasons": [{"code": "...", "detail": "..."}], "warnings": [],
  "thresholds": {"psd": 1e-8, "eq": 1e-8, "stat": 1e-8, "gap_rel": 1e-7, "receipt": 1e-7},
  "solver": {...}, "claim": {...}, "computed": {...},
  "certified": {"direction": "upper", "certificate_direction": "dual",
                 "certified_bound": ..., "margin_to_claim": ...,
                 "claim_certified": true, ...},
  "receipt_mismatches": [], "receipt_missing": []
}
```

CLI exit codes: `0` pass, `1` fail, `2` unreadable invocation. Reason codes
are exactly the strings named in §3–§4 (e.g. `solver_scs_only_rejected`,
`solver_not_clarabel`, `degree_invalid`, `moment_basis_missing`,
`localizer_basis_missing`, `dual_psd_violation`, `primal_psd_violation`,
`primal_equality_violation`, `dual_stationarity_violation`,
`duality_gap_violation`, `receipt_mismatch`, `hash_mismatch`,
`certificate_direction_mismatch`, `claim_direction_inconsistent_with_model`,
`claim_not_certified`, `unsafe_path`, `nonfinite_value`, ...).

## 8. Fixture matrix

`make_fixtures.py` creates 29 fixture directories (`fixtures/<name>/`).
`tests.py` asserts the verdict and required codes for each:

* **pass (3):** `toy_good_upper` (`bound_type=sdp_optimum`, upper/dual),
  `toy_good_relaxation_upper` (Pod-4-style `relaxation_upper`, upper/dual),
  `toy_good_lower` (lower/primal).
* **fail (26):** `bad_solver_scs`, `bad_solver_mixed_name`, `bad_solver_status`,
  `bad_degree3`, `bad_missing_localizer`, `bad_missing_moment_basis`,
  `bad_missing_moment_block`, `bad_nonpsd_dual`, `bad_nonpsd_primal`,
  `bad_inconsistent_equalities`, `bad_stationarity`, `bad_asymmetric_dual`,
  `bad_objective_tamper`, `bad_receipt_eig_tamper`, `bad_dual_receipt_tamper`,
  `bad_margin_tamper`, `bad_bound_tamper`, `bad_certificate_direction`,
  `bad_model_direction`, `bad_relation_direction`, `bad_claim_unmet`,
  `bad_required_margin`, `bad_hash_mismatch`, `bad_unsafe_path`,
  `bad_missing_array`, `bad_nonfinite`.
