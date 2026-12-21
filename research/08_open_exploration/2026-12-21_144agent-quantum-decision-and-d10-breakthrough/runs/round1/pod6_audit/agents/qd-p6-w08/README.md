# qd-p6-w08 — standalone exact rational linear algebra prototype for a PSD / Farkas verifier

**Pod:** Pod 6 — independent adversarial auditor (Round 1, isolated)
**Agent:** `qd-p6-w08`
**Status:** complete (prototype + deterministic self-tests + captured outputs + alignment probe)
**Arithmetic:** exact `fractions.Fraction` / Python big integers only. No floats, no `sympy`, no
`numpy`, no third-party packages, no installs. Standard library only.

This directory is the only path written by this seat. `checks/` was read-only and was not modified.

---

## Deliverables

| File | Purpose |
|---|---|
| `rational_farkas_proto.py` | Standalone prototype module: strict rational parsing, exact PSD decision via congruence/LDLᵀ, exact inertia, PSD factorization verification, Farkas identity/margin/certificate checks, multi-block verifier-aligned Farkas check, exact objective gap. |
| `test_rational_farkas_proto.py` | 31 deterministic `unittest` test methods (exact arithmetic; fixed seeds only). |
| `selftest_output.txt` | Captured verbose test output (`31 tests … OK`, exit 0). |
| `demo_output.txt` | Captured `rational_farkas_proto.py --demo` output. |
| `probe_shared_verifier.py` | Read-only probe of `checks/verify_rational_farkas.py` PSD logic against this prototype. |
| `verifier_edge_probe_output.txt` | Captured v1.0.1 re-audit: zero disagreements, 16,697 exhaustive small matrices + 360 random rational symmetric + 150 zero-pivot PSD/factor cases. |
| `README.md` | This document: algorithms, conventions, API, evidence, failure modes. |
| `submission.json` | Machine-readable summary with SHA-256 hashes of the other deliverables. |

Reproduction commands (run from this directory):

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  test_rational_farkas_proto.py -v

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  rational_farkas_proto.py --demo

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  probe_shared_verifier.py
```

No `__pycache__` or compiled artifacts are produced when run with `PYTHONDONTWRITEBYTECODE=1` and `-B`.

---

## 1. Exact rational parsing / validation

`parse_rational(value) -> Fraction`

Accepted values:

* `fractions.Fraction` (already exact; denominator must be positive) — library convenience;
* Python `int` (not `bool`);
* string `^[+-]?[0-9]+(?:/[0-9]+)?$` with a positive denominator; surrounding whitespace is
  stripped, internal whitespace is rejected.

Rejected (raises `RationalFormatError`, a `ValueError` subclass): floats (never silently converted),
`bool`, `None`, complex/Decimal, `NaN`/`Inf`, zero denominator (`"1/0"`), negative denominator
(`"1/-2"`), signed denominator (`"1/+2"`), decimals (`"0.5"`), scientific notation, repeated
slashes, empty strings, malformed tokens, and wrong container types.

Also provided:

* `rational_from_parts(numerator, denominator)` — explicit integer pair, requires both ints (not
  bool) and `denominator > 0`.
* `parse_rational_vector`, `parse_rational_matrix(..., square=, symmetric=)`,
  `parse_rational_object` — exact shape/raggedness/symmetry validation.
* `format_fraction` — canonical `"p"` or `"p/q"` strings for JSON output.

The string regex matches the shared verifier's `^[+-]?[0-9]+(?:/[0-9]+)?$`; negative/plus
denominators are rejected.

---

## 2. Exact symmetric PSD decision (`psd_decide`)

`psd_decide(A, pivot_rule="max_diag"|"first") -> PSDResult`

For a rational symmetric matrix `A`, exact congruence elimination with symmetric pivoting:

1. Maintain the congruence-reduced matrix `S = R A Rᵀ` (initially `S = A`, `R = I`) on the active
   index set.
2. If any active diagonal `S_ii < 0`, reject with explicit rational witness
   `x = row_i(R)`, since `xᵀ A x = S_ii < 0`.
3. If some active diagonal `S_ii > 0`, pivot on it (`d = S_ii > 0`). Remove index `i`; update the
   remaining block by the exact Schur complement
   `S_rest ← S_rest − v vᵀ / d`, `v = S[rest, i]`.
   This is a congruence so PSD-ness is preserved. Update witness map rows by
   `R_j ← R_j − (S_ji/d) R_i` for remaining indices `j`.
4. If every active diagonal is zero:
   * if the entire active block is zero, accept (the remaining directions contribute only zero
     eigenvalues);
   * otherwise some off-diagonal `S_ij = b ≠ 0`. For `t = −sign(b)` and
     `x = t·row_i(R) + row_j(R)`, `xᵀ A x = 2 t b = −2|b| < 0`; reject with this explicit witness.
5. A PSD matrix with zero diagonal necessarily has a zero row/column, so for PSD inputs every pivot
   is strictly positive and the zero-diagonal branch above is only reached on zero directions or
   on non-PSD matrices. Thus zero pivots and semidefinite/singular cases are handled exactly.

Deterministic pivot rule: `max_diag` (largest positive active diagonal; smallest index on ties) by
default, or `first` (first positive active diagonal). Both are tested against each other.

`PSDResult` contains: `is_psd`, `is_pd`, `rank` (matrix rank = positive + negative; equals
`positive` when PSD), `positive`, `zero`, `negative` (exact inertia), `reason`, `method`,
and:

* for PSD inputs: an exact diagonal factorization `A = L D Lᵀ` (`L` rational n×n, `D_diag`
  nonnegative rationals; `L` has the pivot permutation folded into its rows);
* for non-PSD inputs: a rational negative-curvature witness `witness` and its exact value
  `witness_quadratic_value = xᵀ A x < 0` (checked by `quadratic_form`).

`quadratic_form(A, x)` computes `xᵀ A x` exactly.

### 2b. General inertia / 2×2-block fallback — `symmetric_inertia`

`_symmetric_inertia_parsed` / `symmetric_inertia(A) -> InertiaResult(positive, zero, negative)` is
the general congruence fallback:

* a nonzero diagonal is eliminated with a 1×1 pivot and contributes `+1` or `−1`;
* if all remaining diagonals are zero but `S_ij = b ≠ 0`, eliminate the 2×2 block
  `[[0,b],[b,0]]` (inertia `(1,1)`, inverse `[[0,1/b],[1/b,0]]`), updating the rest by the
  exact Schur complement;
* a remaining all-zero block contributes only zeros.

It is used to report full inertia on non-PSD inputs and as an independent cross-check in tests.

### 2c. Principal-minor fallback (small dimensions) — `psd_via_principal_minors`

`all_principal_minors(A)` enumerates all nonempty principal minors exactly using `det_exact`
(fraction Gaussian elimination with row pivoting). `psd_via_principal_minors(A)` returns True iff
all principal minors are `≥ 0` (the all-principal-minors PSD criterion). This is exponential
(`2^n − 1` minors) and documented as a small-matrix independent audit/fallback, not the production
large-matrix path.

---

## 3. Exact PSD factorization verification

### `verify_factorization(Y, L, *, D=..., D_diag=..., D_blocks=...) -> FactorizationResult`

Exactly one D specification is supplied:

* `D_diag`: flat vector of nonnegative rationals; `D = diag(D_diag)`;
* `D_blocks`: list of blocks, each a rational scalar (1×1) or a small square symmetric rational
  matrix (typically 2×2); blocks are placed on the diagonal and each block is checked PSD by
  `psd_decide`; non-diagonal 2×2 PSD blocks are accepted;
* `D`: dense symmetric rational r×r matrix, checked PSD by `psd_decide`. A flat list supplied as
  `D` is accepted as the diagonal vector (`{"L": ..., "D": [...]}` shared-verifier shape).

Checks, all exact: Y square/symmetric; D symmetric and PSD (including every diagonal entry of
`D_diag` and each block); shape `L: n×r` with `r` the size of D; recomputed `L D Lᵀ` equals `Y`
entrywise (residual exactly zero, `max_abs_residual == 0`). Works for rank-deficient/singular Y
and zero D entries.

### `verify_psd_factor(matrix, factor) -> PSDFactorResult`

Exactly mirrors the shared verifier's per-block `psd_factors` shapes:

* `{"weights": [w_j >= 0], "vectors": [[v_j...],...]}` proving
  `matrix = Σ_j w_j v_j v_jᵀ` (`len(weights) == len(vectors)`, each vector length n);
* `{"L": n×n rational matrix, "D": [d_i >= 0]}` proving `matrix = L diag(D) Lᵀ`.

All weights/`D` entries must be `>= 0`; the recomputed matrix must equal the input exactly. The
`weights`/`vectors` branch takes precedence if both pairs are present. Invalid/unknown shapes fail
closed with an exact reason.

---

## 4. Exact Farkas checks

### `check_linear_combination(ys, objects, target=None, require_nonnegative=False)`

Exact identity `Σ_k ys[k] · objects[k] == target` for rational scalars, vectors, or matrices
(all objects and target same shape; `target=None` means zero of that shape; an explicit scalar 0
broadcasts to a non-scalar zero object). Reports exact `left`, `target`, `residual`,
`max_abs_residual`, nonnegativity, and identity status. Any format/shape error fails closed.

### `check_farkas_identity(ys, A_list, b, relation="sum_eq_neg_b"|"sum_eq_b"|"sum_eq_zero", require_nonnegative=False)`

* `sum_eq_neg_b` (default): exact `Σ_k y_k A_k == -b`;
* `sum_eq_b`: exact `Σ_k y_k A_k == b`;
* `sum_eq_zero`: exact `Σ_k y_k A_k == 0`.

`A_k` and `b` may be scalars/vectors/matrices of matching shape. With
`require_nonnegative=True`, also requires every `y_k >= 0` (inequality-constraint Farkas
convention). This is the identity check only; margin/PSD are separate or handled by
`check_farkas_certificate`.

### `check_farkas_margin(ys, bs, require_nonnegative=True)`

For constraints `<A_k, X> <= b_k` (or equalities where y is free), with `Σ y_k A_k >= 0`, a
feasible `X >= 0` would require `0 <= Σ y_k b_k`. The certificate refutes feasibility with the
**explicit strict margin**

```
margin := - Σ_k y_k b_k  >  0.
```

Returns the exact `margin`, `b_dot_y = Σ y_k b_k`, `margin_ok` (strict `> 0`; exact zero is
rejected), and `nonnegative_ok`.

### `check_farkas_certificate(ys, A_list, b_list, *, Y=None, Y_factorization=None, require_psd_Y=True, require_nonnegative_ys=False)`

End-to-end exact SDP/LP-style Farkas check over Q. Primal feasibility question:
find `X >= 0` (PSD; scalar in 1×1) with `<A_k, X> = b_k` (equality form), or
`<A_k, X> <= b_k` for all k (inequality form, requiring `y_k >= 0`). A certificate is `y` with

```
Y := Σ_k y_k A_k  PSD,       margin := - Σ_k y_k b_k > 0.
```

Then for feasible `X >= 0`, `0 <= <Y,X> = Σ y_k b_k = -margin < 0` — contradiction. (For
inequality constraints the middle equality becomes `<=`, still a contradiction.)

Checks: lengths; all `A_k` symmetric n×n (a scalar is accepted as a 1×1 matrix of dimension 1);
exact `Y_sum = Σ y_k A_k`; if explicit `Y` given it must equal `Y_sum` entrywise; if
`Y_factorization` given, it is `{"L": ..., "D" | "D_diag" | "D_blocks": ...}` verified through
`verify_factorization` as `Y = L D Lᵀ` with PSD D (otherwise `psd_decide(Y)` must be PSD); strict
`margin > 0`; and `y_k >= 0` when requested. `Y = 0` is PSD and allowed (classic LP Farkas with
zero matrix combination) as long as the strict margin holds. `ok` iff every required check passes.

### `check_farkas_block_system(ys, C_blocks, rhs, *, free_variables=None, psd_factors=None, require_nonnegative_ys=False)`

Aligned with the shared verifier's multi-block system semantics
(`checks/verify_rational_farkas.py` v1.0.1/v1.0.0):

* `C_blocks`: dict block name -> list of K symmetric matrices `C_{b,k}` (or list of blocks, named by
  integer index strings). Computes `S_b = Σ_k y_k C_{b,k}`; every `S_b` must be PSD by
  `psd_decide`.
* `free_variables`: optional dict `name -> coeffs` or schema-style list
  `[{"name": str, "coeffs": [...]}]`; requires `Σ_k y_k F_{v,k} = 0` for every free variable v.
* `rhs`: length-K rationals; **`y.rhs = Σ_k y_k rhs_k < 0` strictly**, i.e.
  `margin = -y.rhs > 0`; also reported as `dual_objective` and `margin`.
* `psd_factors`: optional dict block name -> factor in either `verify_psd_factor` shape. If
  supplied it must cover exactly the block names, each factor must exactly verify `S_b`, and the
  independent `psd_decide` test still runs on every block.
* `require_nonnegative_ys`: require all `y_k >= 0` for the inequality form.

Sign convention matches the shared verifier exactly: `S_b = Σ y_k C_{b,k}` PSD, free pairing zero,
`y.rhs < 0` (equivalently explicit positive margin `-y.rhs > 0`).

---

## 5. Exact objective gap

* `exact_objective_gap(primal_obj, dual_obj, orientation="dual_minus_primal") -> Fraction`:
  default `dual - primal` (nonnegative gap for primal-max/dual-min); also
  `"primal_minus_dual"`.
* `check_objective_gap(primal, dual, orientation=..., requirement="nonnegative"|"positive"|"zero"|"any")`
  returns `GapResult` with exact `gap`, sign check, reason.
* `exact_threshold_gap(value, threshold, orientation="value_minus_threshold"|"threshold_minus_value")`
  and `check_threshold_gap(value, threshold, orientation=..., requirement=...)` for exact
  value/threshold gaps (e.g. dual bound vs 10 or 11). Zero is distinguished from positive exactly.

All inputs parsed strictly (floats/bools rejected).

---

## 6. Shared-verifier alignment and PSD bug found

During Round 1, `checks/verify_rational_farkas.py` v1.0.0 was released with an in-place Schur
update in `symmetric_psd_evidence` that zeroed `row_i[r]` inside the trailing-row loop, corrupting
subsequent updates for n ≥ 3. Three concrete integer counterexamples were reported to `qd-pod6`:

| Matrix | Truth | v1.0.0 result |
|---|---|---|
| `[[1,1,1],[1,2,0],[1,0,1]]` | indefinite (leading minors 1, 1, det −1; inertia +,+,-) | **false positive PSD** |
| `[[1,1,1],[1,2,2],[1,2,2]]` | PSD rank 2 (all principal minors ≥ 0) | **false negative** |
| `[[2,1,1],[1,1,1],[1,1,1]]` | PSD rank 2 | **false negative** |

The cause was diagnosed and reported; `qd-pod6` fixed it in v1.0.1 (sha256
`37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`) by snapshotting the pivot row
before trailing Schur updates and adding regression/zero-pivot/exhaustive cross-checks.

Independent re-audit against v1.0.1 (captured in `verifier_edge_probe_output.txt`, produced read-only
by `probe_shared_verifier.py`):

* 3/3 regression matrices now agree;
* exhaustive 3×3 over `{0,1,2}`: 729/729 agree;
* exhaustive 3×3 over `{-2,-1,0,1,2}`: 15,625/15,625 agree;
* exhaustive 2×2 over `{-3,…,3}`: 343/343 agree;
* 360 random rational symmetric matrices n=1..6: 0 mismatches;
* 150 random constructed PSD matrices with zero directions: shared PSD true everywhere,
  `zero_pivots` count equals nullity everywhere, and 150/150 valid `L diag(D) Lᵀ` factors accepted
  by shared `check_psd_factor`.

No remaining counterexample was found.

---

## 7. Self-test evidence (`selftest_output.txt`)

`31` test methods, exit code `0`, captured result `Ran 31 tests in 0.572s / OK`:

* parsing valid/invalid forms, vectors/matrices/objects, ragged/symmetry/bool/float rejection;
* 20 hand-picked PSD/indefinite/singular/zero-diagonal matrices across ± rational entries, each
  cross-checked against principal minors, full inertia, both pivot rules, factorization
  verification, or explicit negative-curvature witness;
* exhaustive 1×1, 2×2, 3×3 symmetric matrices over `{-1,0,1}` cross-checked against all principal
  minors;
* 125 deterministic pseudo-random symmetric matrices (n=0..4, 25 each) cross-checked against
  principal minors and inertia;
* 20 generated PSD matrices `L diag(D) Lᵀ` with zero D entries, rank and factorization verified;
* exact determinant and principal-minor values;
* the three shared-verifier v1.0.0 regression matrices explicitly decided correctly by this module;
* factorization verification valid/invalid for diagonal, dense, 2×2 PSD block, mixed blocks, wrong
  shapes, negative D, indefinite block, nonsymmetric inputs, floats;
* `verify_psd_factor` weights+vectors and L+D positive/negative cases;
* linear-combination, Farkas identity relations, strict margin, end-to-end certificate accept/reject
  (including factorization path, signed/negative multipliers, zero/negative margin, non-PSD Y,
  format failures);
* multi-block Farkas system with free variables and per-block factors (weights+vectors and L+D),
  missing/extra/wrong factors, wrong free pairing, nonnegative requirement, non-PSD block;
* objective gap and threshold gap positive/zero/negative/orientation/requirement/format failures;
* JSON serialization stays exact strings (no NaN/Infinity).

All randomness uses fixed seeds (`random.Random(...)`); repeated runs are deterministic.

---

## 8. Failure modes / limitations (documented)

* **Exact equality only**: every matrix identity, PSD entry, weight, and margin check is over Q
  with zero tolerance. Any nonzero float-derived or rounded input is rejected at parse time; a
  rationalized certificate must satisfy identities exactly.
* **Strict margin**: margin exactly 0 fails (`> 0` required); a negative margin (wrong sign) fails.
  For equality-form Farkas, signed multipliers are allowed unless `require_nonnegative_ys=True`.
* **Format handling**: low-level `parse_*` functions raise `RationalFormatError`; verification
  entry points (`psd_decide` excepted for malformed input; `verify_factorization`,
  `verify_psd_factor`, `check_linear_combination`, `check_farkas_identity`, `check_farkas_margin`,
  `check_farkas_certificate`, `check_farkas_block_system`, gap checks) fail closed by returning
  `ok=False` with `"format error: ..."` rather than crashing. `psd_decide` raises on malformed
  non-symmetric/ragged input.
* **Scalar-as-1×1 only in certificate helpers**: in `check_farkas_certificate`, scalar `A_k` / `Y`
  is a 1×1 matrix; for an explicit 1×1 matrix pass `[[[...]]]` or a scalar. A bare `[1]` is a
  length-1 vector, not a matrix.
* **Complexity / bit growth**: dense exact congruence is O(n³) rational operations; Fraction
  numerator/denominator bit lengths can grow substantially on ill-conditioned dense inputs. This
  prototype is intended for small/medium symmetry-reduced blocks or rationalized certificates; it
  does not implement modular, sparse, or interval acceleration. `all_principal_minors` is
  exponential (2^n − 1) and intended for small n only; no silent truncation cap is imposed.
* **Dense D vs block D**: `verify_factorization(D=...)` checks a dense symmetric PSD matrix
  (which mathematically may be a single block); use `D_blocks` to demand explicit small blocks or
  `D_diag` for diagonal factors.
* **No manifest/hash/reconstruction logic here**: canonical JSON hashing, system parsing, reduced
  multiplier maps, and claim acceptance live in the shared verifier. This module supplies the
  exact algebra checks aligned with its conventions; it does not modify `checks/`.
* **No complex/cyclotomic arithmetic**: Hermitian POVM/cyclotomic lifts over Q(ζ₇) would need
  reduction to rational real/imaginary blocks outside this prototype's scope.
