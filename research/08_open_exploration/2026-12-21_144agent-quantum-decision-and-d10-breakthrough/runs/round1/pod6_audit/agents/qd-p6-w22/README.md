# qd-p6-w22 — exact rational linear algebra prototype (Pod 6, Round 1)

**Worker:** `qd-p6-w22` (Pod 6, independent adversarial auditor)
**Assignment:** Implement and self-test a standalone exact rational linear
algebra utility under this worker directory using only
`fractions.Fraction` (plus `re`): exact RREF/Gaussian elimination, rank,
determinant, nullspace, matrix arithmetic/inverse/solve, symmetric LDL^T with
pivoting including zero pivots/indefinite/singular matrices, exact PSD decision,
and exact checking of `Y = L D L^T` with `D` diagonal nonnegative.

**Status:** complete, all deterministic self-tests pass (15/15 top-level test
functions; see `test_output.txt`). No repository paths outside this directory
were modified. No Pod 1–5 Round-1 outputs were read. No git commands, no
installs, no sympy, no floats in any exact computation.

## Files

| File | Purpose |
| :--- | :--- |
| `exact_rational_linalg.py` | Standalone module; only stdlib `fractions` and `re`. |
| `test_exact_rational_linalg.py` | Deterministic exhaustive + randomized tests with independent local reference algorithms (Bareiss, Leibniz/Sarrus, local reconstruction, local quadratic form). |
| `test_output.txt` | Captured stdout of the final test run (15 PASS lines, summary `TOTAL tests=15 passed=15 failed=0`). |
| `demo_exact_rational_linalg.py` | Small deterministic demonstration of RREF, determinant, PSD factorization, non-PSD negative-direction witness, general zero-diagonal indefinite congruence, and tamper rejection. |
| `demo_output.txt` | Captured stdout of the demo (`DEMO COMPLETED ALL ASSERTIONS`). |
| `submission.json` | Machine-readable summary, test counts, commands, and artifact SHA-256 hashes. |
| `README.md` | This document. |

## Reproduce

Run from this directory with the pinned environment:

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_exact_rational_linalg.py
```

Expected final lines:

```
TOTAL tests=15 passed=15 failed=0
ALL TESTS PASSED
```

Demo:

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error demo_exact_rational_linalg.py
```

Both runs leave zero stderr bytes and no `__pycache__`. The tests use only
local `random.Random(seed)` instances with fixed seeds and print no timing, so
stdout is deterministic.

## Exact rational encoding

`to_fraction` / `as_vector` / `as_matrix` accept only:

- JSON/Python `int` (not `bool`),
- `fractions.Fraction`,
- strings matching `^[+-]?[0-9]+(/[0-9]+)?$` with a strictly positive
  denominator.

Floats, booleans, decimal strings (`"1.5"`), scientific notation (`"1e3"`),
whitespace, zero/negative denominators (for example `"1/0"`, `"1/-2"`),
`None`, and nested/malformed containers are rejected with `TypeError` or
`ValueError`/`ShapeError`. This matches the campaign's
`RATIONAL_FARKAS_FORMAT.md` rational encoding. `fraction_to_str`,
`vector_to_strs`, and `matrix_to_strs` emit canonical `"p"`/`"p/q"` strings.

Matrices are nested lists of `Fraction`; vectors are lists of `Fraction`.
`[]` denotes the 0x0 matrix. A non-square empty matrix (for example `n x 0`)
has no representation and raises `ShapeError`; all other matrices must have at
least one column and equal-length rows.

## Module API and algorithms

### RREF, rank, nullspace, determinant

- `rref_with_transform(A) -> (R, pivots, T)` performs exact Gauss-Jordan
  elimination with deterministic row pivoting (first nonzero row at or below
  the current pivot row) and returns `T` with `T A = R`; `T` is invertible. It
  is the source for `rref(A)`, `rref_with_pivots(A)`, `rank(A)`,
  `row_space_basis(A)`, and `column_space_basis(A)`.
- `nullspace(A)` returns a deterministic basis of `{x : A x = 0}`: one vector
  per free column with the free coordinate set to 1 and the pivot coordinates
  read from RREF. `rank + nullity = n`; the left nullspace is
  `nullspace(transpose(A))`.
- `determinant(A)` uses exact Gaussian elimination without row scaling
  (determinant = row-swap sign times product of pivots; 0x0 determinant = 1).
- `bareiss_determinant(A)` is a second, independent fraction-free Bareiss
  elimination with deterministic row swaps and exact divisions. Tests compare
  it with `determinant` and with a third Bareiss implementation local to the
  test file.

### Rational matrix arithmetic, inverse, solve

- `zeros`, `identity`, `transpose`, `mat_add`, `mat_sub`, `mat_scale`,
  `mat_mul`, `mat_vec_mul`, `quadratic_form`.
- `inverse(A)` uses exact Gauss-Jordan elimination on `[A | I]` and raises
  `SingularMatrixError` for singular matrices; `[]` for 0x0.
- `solve_linear_system(A, b)` returns `(particular, nullspace_basis)` by exact
  RREF of `[A | b]`; free variables are zero in `particular`; inconsistent
  systems raise `InconsistentSystemError`. `solve(A, b)` returns the particular
  solution, `solve_unique(A, b)` additionally raises
  `UnderdeterminedSystemError` if free variables exist, and
  `solve_matrix(A, B)` solves multiple right-hand sides exactly.

### Symmetric LDL^T with pivoting (indefinite, singular, zero diagonal)

Two complementary exact routines are provided:

1. **`ldlt_psd(Y)` — pivoted diagonal LDL^T + exact PSD decision.**
   - For PSD input (including singular PSD and zero rows/columns) returns
     `is_psd=True`, `L`, `D`, `permutation`, `L_perm`, and `rank` such that
     `Y = L diag(D) L^T` with every `D[i] >= 0`, `L_perm` is unit lower
     triangular, and `Y[perm[i]][perm[j]] = (L_perm diag(D) L_perm^T)[i][j]`.
   - Diagonal pivots are selected by deterministic symmetric row/column
     permutation. A zero diagonal entry is skipped when a later nonzero
     diagonal exists. When the whole active block is zero, the remaining
     `D` entries are zero (singular PSD success). When the active block has
     zero diagonal but a nonzero off-diagonal entry `a = M[i][j]`, the matrix
     is not PSD and the routine returns an explicit rational vector `v` with
     `v^T Y v = -2|a| < 0`.
   - A negative pivot also returns an explicit rational negative-direction
     witness `v` with `v^T Y v = D[k] < 0`.
   - Failure dicts contain `is_psd=False`, `reason` (`"negative_pivot"` or
     `"zero_diagonal_nonzero_offdiagonal"`), `negative_direction`,
     `quadratic_value` (exact `Fraction < 0`), and `pivot_index`. Every
     witness is independently re-verified against `Y` inside the routine
     before being returned.
   - `is_psd(Y)` is the boolean wrapper.

2. **`congruence_diagonalize(A)` / `ldlt_congruence(A)` — every symmetric
   matrix, including indefinite with zero diagonal.**
   - `congruence_diagonalize` returns invertible rational `C` and diagonal `D`
     with `C^T A C = diag(D)`, plus inertia `(n_pos, n_neg, n_zero)`,
     `rank = n_pos + n_neg`, and `is_psd = (n_neg == 0)`.
   - Zero diagonal entries are handled by the exact congruence operation
     `basis_i <- basis_i + basis_j` (row and column `i +=` row and column `j`),
     which creates diagonal entry `2*M[i][j] != 0` whenever the active block is
     nonzero. Thus matrices such as `[[0,1],[1,0]]` and zero-diagonal singular
     indefinite matrices never cause division by zero.
   - `ldlt_congruence` returns `L = C^{-T}` and the same diagonal `D`, giving
     `A = L diag(D) L^T` for every symmetric rational matrix (indefinite and
     singular included). `L` is invertible but not necessarily triangular in
     original coordinate order.
   - `inertia(A)` and `is_psd_congruence(A)` are convenience wrappers.

### Exact PSD decision by two further independent methods

- `ldlt_psd(Y)["is_psd"]` is the exact Schur-complement/diagonal-LDL test
  above (`O(n^3)` field operations; no tolerance).
- `is_psd_congruence(Y)` decides via Sylvester inertia of the exact congruence
  diagonalization above (`D[i] >= 0` for all `i`).
- `psd_principal_minor_certificate(Y)` / `is_psd_principal_minors(Y)` enumerate
  all nonempty principal submatrices in deterministic bitmask order and check
  every principal minor is `>= 0`. On failure it returns the first negative
  principal minor subset and its exact determinant. Cost is `O(2^n n^3)`
  determinants, intended as an independent cross-check for small matrices;
  `ldlt_psd` is the `O(n^3)` decision for larger certificates. There is no
  arbitrary size cap.

Together, PSD outputs are certified by an explicit exact factorization
(`L D L^T`, `D >= 0`) and non-PSD outputs by an explicit exact negative
direction (`v^T Y v < 0`), so agreement of the methods is backed by checkable
witnesses in both directions.

### Exact check of `Y = L D L^T` with `D` diagonal nonnegative

- `check_ldlt_factorization(Y, L, D, require_nonnegative=False)` accepts `D`
  either as a length-`n` vector of diagonal entries or as an `n x n` diagonal
  matrix, recomputes every entry of `L diag(D) L^T` with Fractions (no symmetry
  shortcut, no tolerance), and returns a structured report:
  `ok`, `n`, `shape_ok`, `Y_symmetric`, `D_diagonal`, `D_nonnegative`,
  `reconstruction_exact`, `max_abs_reconstruction_error` (exact Fraction),
  extracted `D`, `require_nonnegative`, and deterministic `errors`.
  Malformed entries/shapes return `ok=False` with error text rather than
  crashing.
- `check_ldlt_psd(Y, L, D)` calls the same routine with
  `require_nonnegative=True`; `ok` is true iff Y is symmetric, shapes match,
  D is diagonal and nonnegative, and `L diag(D) L^T == Y` entrywise exactly.
- `assert_ldlt_psd(Y, L, D)` raises `CertificateVerificationError` carrying
  the report on failure and returns the report on success.

The report format is directly compatible with the optional Pod-6
`certificate.psd_factors` form
`{"block_name": {"L": [...], "D": [d_i >= 0]}}`; `ldlt_psd(Y)["L"]` and
`ldlt_psd(Y)["D"]` can be emitted as that factor. `check_ldlt_factorization`
with `require_nonnegative=False` also checks the general exact congruence
factorization `A = L diag(D) L^T` for indefinite matrices.

## Test coverage (all deterministic; 15/15 functions pass)

`test_exact_rational_linalg.py` contains 15 top-level test functions with
hundreds of thousands of exact assertions in total:

- strict rational coercion: accepted integer/Fraction/`p/q` forms; rejected
  floats, bools, decimals, exponents, whitespace, zero/negative denominators,
  malformed shapes; 0x0 conventions; error types for shape, asymmetry,
  singularity, inconsistency, underdetermination.
- basic arithmetic: known products, rational random associativity,
  distributivity, transpose identity, quadratic forms, sparse multiplication.
- RREF known cases and random property checks for 12 shapes: `T A = R`,
  invertibility of `T`, `T^{-1} R = A`, RREF idempotence, pivot structure,
  rank transpose consistency, nullspace residual/independence/dimension,
  row/column-space bases, left-nullspace annihilation, rank invariance under
  invertible left/right multiplication, `rank(BC) <= r`, rank subadditivity.
- determinant known cases and identities `det(A^T) = det(A)`,
  `det(AB)=det(A)det(B)`, `det(kA)=k^n det(A)`.
- **exhaustive determinant tests against independent algorithms**:
  - all 625 `2x2` integer matrices with entries in `[-2,2]` against closed
    form, module Bareiss, local Bareiss, rank/det consistency, inverse checks
    (including exactly 129 singular cases);
  - all **19,683** `3x3` matrices with entries in `{-1,0,1}` against Gaussian
    determinant, module Bareiss, local Bareiss, Sarrus, and Leibniz
    permutation expansion, plus rank/det consistency;
  - 40 random `4x4` integer matrices against local Leibniz and local Bareiss.
- inverse/solve: known inverses/solves, singular examples, rectangular
  consistent/inconsistent systems, multi-RHS solve, 125 random integer
  matrices sizes 1..5 with inverse identities, `det(inv)=1/det`, inverse
  transpose/involution, solve residual and `solve = inv * rhs`, constructed
  consistent rectangular systems and nullspace-span checks.
- **exhaustive PSD tests against independent methods**:
  - all 125 symmetric `2x2` integer matrices over `[-2,2]` compared with the
    independent closed-form 2x2 PSD oracle (`a>=0, c>=0, ac-b^2>=0`),
    congruence method, and principal-minor method; 19 PSD cases each with
    checked factorization, non-PSD cases with checked negative witnesses;
  - all **729** symmetric `3x3` matrices over `{-1,0,1}` compared across
    `ldlt_psd`, `is_psd_congruence`, and principal-minor certificate (each
    PSD case certified by exact factorization; each non-PSD case by an exact
    negative direction and a negative principal-minor witness);
  - all 125 diagonal `3x3` matrices over `[-2,2]` against the known diagonal
    PSD oracle;
  - random symmetric integer matrices sizes 1..5 and random rational
    symmetric matrices sizes 2..4 compared across all three PSD methods;
  - random Gram matrices `B B^T` for `n=1..6`, `r=0..n+1` (rectangular B,
    including zero/rank-deficient cases) verified PSD, exact factorization,
    `rank(BB^T)=rank(B)`, congruence inertia, and `-B B^T` inertia;
  - forced zero-diagonal-block Gram matrices checking pivot skipping and
    permutation handling;
  - constructed `B diag(signs) B^T` matrices with known inertia, determinant
    sign `(-1)^{n_neg}`, inertia negation, and PSD agreement across methods;
  - known PSD, singular PSD, negative definite, indefinite, and zero-diagonal
    non-PSD matrices, including explicit check of witness values.
- certificate checker/tamper suite: canonical string certificates, D as vector
  and as diagonal matrix, tampered `Y`, tampered `L`, negative `D`, non-diagonal
  `D`, asymmetric `Y`, bad shapes, float/bool rejection, 0x0 certificate,
  `assert_ldlt_psd` failure report, tamper detection on a rational `3x3` PD
  matrix.
- determinism/formatting: repeated calls yield identical exact outputs;
  `__all__` names exist and are unique; canonical string helpers.
- an `8x8` rational Gram PSD matrix end-to-end (rank 4) with `ldlt_psd`,
  exact factorization, congruence, and a non-PSD modification witness.

Captured final test output (`test_output.txt`):

```
PASS test_rational_coercion
PASS test_shape_and_error_handling
PASS test_basic_matrix_arithmetic
PASS test_rref_known_cases
PASS test_rref_random_and_properties
PASS test_determinant_known_cases
PASS test_determinant_exhaustive_small_integer
PASS test_inverse_and_solve
PASS test_ldlt_psd_known_cases
PASS test_congruence_general_ldlt
PASS test_check_ldlt_psd_tamper
PASS test_psd_exhaustive_small_symmetric
PASS test_random_symmetric_psd_cross_check
PASS test_determinism_and_formatting
PASS test_large_enough_exact_psd_certificate
TOTAL tests=15 passed=15 failed=0
ALL TESTS PASSED
```

## Honest scope notes

- This is a **general exact rational linear algebra utility and self-test
  deliverable** for Pod 6's rational Farkas/PSD audit infrastructure. It does
  not claim any new mathematical bound, quantum result, or corridor movement.
- It is standalone and shares no code with `checks/verify_rational_farkas.py`
  (the Pod-6 lead verifier); it can be used as an independent cross-check or
  copied/adapted by the lead. It does not modify `checks/` or any other path.
- The strict rational encoding matches the campaign format; floats are never
  accepted in certificate inputs and no floating tolerances are used.
- `psd_principal_minor_certificate` is intentionally exponential and
  documented for small-matrix independent cross-checking; the production PSD
  decision is the `O(n^3)` exact `ldlt_psd`. No arbitrary resource caps are
  imposed.
- Test runtime is dominated by the exhaustive 3x3 determinant loop; there is
  no timing dependency in outputs.
