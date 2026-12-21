# qd-p1-w15 — exact rational PSD witness / factorization specialist

**Pod 1 (quantum upper `alpha*(C7⊠²) <= 10`), worker 15, shared task `task-35`.**
**Status: exact PSD toolkit implemented and self-tested (47/47 checks PASS);
NO exact dual certificate `Y ⪰ 0` was available to factorize, so no
`alpha*(C7⊠²) <= 10` claim is made.**

## Deliverables

| file | role |
|---|---|
| `scripts/exact_psd.py` | standalone exact-rational PSD / factorization / witness library + CLI (`test`, `selftest`) |
| `outputs/exact_psd_selftest.json` | captured deterministic self-test + benchmark report (47/47 pass, 15 benchmarks) |
| `README.md` | this report |
| `submission.json` | machine-readable submission |

No `__pycache__` / `.pyc` / binaries are created (all runs use `-B` and
`PYTHONDONTWRITEBYTECODE=1`).

## What `exact_psd.py` provides

All verdicts are exact statements about the **rational** matrix supplied; no
float eigenvalue or solver residual is ever used to decide PSD.

1. **`ldlt_psd(M, shift=0, order="natural"|"diagonal_desc", want_factor=False,
   want_witness=True)`** — primary algorithm: fraction-free (Bareiss)
   integer-preserving symmetric Gaussian elimination / `LDL^T` congruence.
   - The active matrix is kept as exact Python integers with the exact
     Sylvester/Bareiss division `(p*A[l][j] - A[l][k]*A[j][k]) / c`, so there is
     no `Fraction` gcd normalisation inside the O(n³) loop. Entries are exact
     leading principal minors (bit-growth controlled).
   - **Negative pivot** `d_k < 0` ⇒ exact non-PSD witness vector `v` with
     `vᵀ M v = d_k < 0` (lifted from the Schur complement through the recorded
     unit-lower `L` columns).
   - **Zero pivot with a non-zero remaining row/column entry** `a` at index `j`
     ⇒ the 2×2 principal submatrix `[[0,a],[a,b]]` has determinant `-a² < 0`;
     an explicit rational vector `(1,t)` with `t = -a/(b+|a|)` (if `b>=0`) or
     `t = -sgn(a)` (if `b<0`) gives an exact negative quadratic form.
   - **Zero pivot whose whole remaining row/column is exactly zero** ⇒ legal
     singular-PSD boundary pivot (deflated). Singular PSD matrices are
     accepted; rank = number of positive pivots; the zero-pivot count is
     checked against `n - rank`.
   - **PSD** ⇒ optionally returns the exact sum-of-squares / `LDL^T`
     factorization `M + shift·I = L diag(D) Lᵀ` with `D >= 0` rational, `L`
     unit lower triangular rational (natural order), plus `D` in the
     `factorization` object.
   - `order="diagonal_desc"` applies a static symmetric permutation putting
     larger diagonal entries first; the permutation is returned and the
     factorization satisfies `M = L D Lᵀ` in the original coordinates (L is
     unit lower triangular only in the permuted ordering; Pod-6 accepts any
     rational `L`).
   - `shift` is an exact rational diagonal shift. A PSD verdict for `shift=s>0`
     certifies `lambda_min(M) >= -s`, **not** PSD of `M`.

2. **`ldlt_psd_fraction(M, ...)`** — direct `Fraction` `LDL^T` reference
   implementation (no Bareiss), used as an independent code path on small and
   medium blocks.

3. **`sturm_psd(M)`** — independent exact method: exact characteristic
   polynomial by Faddeev–LeVerrier over `Fraction`, zero-root deflation,
   square-free part + exact Sturm sequence, negative distinct eigenvalue count
   `= V(-∞) - V(0)`; PSD iff count is 0 (all eigenvalues of a real symmetric
   matrix are real). Intended for small blocks (`n <= ~14`); O(n⁴) rational.

4. **`gershgorin_psd(M, weights=None)`** — independent exact rational
   generalized-Gershgorin / Levy–Desplanques **sufficient** certificate:
   finds rational `w_i > 0` with `w_i M_ii >= sum_{j!=i} w_j |M_ij|`.
   Weights come from a float hint only; acceptance is exact rational.
   `certified: false` never means non-PSD (e.g. equicorrelation
   `rho=3/5`, which is PD, is not diagonally dominant in any scaling).

5. **`verify_factorization(M, D, L=...|L_cols=..., perm=None, shift=0,
   require_unit_lower=True)`** — independent `O(n³)` exact verification of
   `M + shift·I == L diag(D) Lᵀ`, `D >= 0`, with structural unit-lower
   triangular check. PSD verdict + this identity is a proof of PSD without
   trusting the elimination code.

6. **`quadratic_form_exact(M, v)`**, **`matrix_sha256(M)`**,
   **`rationalize_float_matrix(M, bits)`** (explicit rational rounding with
   exact max entry error), **`find_psd_shift(M, bits)`** (float hint → exact
   rational-shift PSD verdict, loops doubling until exact PSD).

7. **Pod-6 manifest adapters** —
   `factorization_to_pod6(factor)` returns the dense rational
   `{"L": [[...]], "D": [...]}` encoding and
   `factorization_to_weights_vectors(factor)` the equivalent
   `{"weights": [...], "vectors": [[...], ...]}` sum-of-squares encoding
   `M = sum_j w_j v_j v_jᵀ` (columns of `L` scaled by `D`). Both are accepted
   by the campaign verifier `checks/verify_rational_farkas.py` as
   `certificate.psd_factors[block]`; this is exercised live in the self-test.

## Self-test evidence (`outputs/exact_psd_selftest.json`)

Command:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
       OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/exact_psd.py selftest --out outputs/exact_psd_selftest.json
```

Result: **`all_passed: true`, 47/47 cases pass** (wall ≈ 9 s):

| group | cases | content |
|---|---:|---|
| fixtures | 17 | 1×1/2×2/3×3 PSD, singular, zero-middle-pivot, indefinite, off-diagonal-zero-pivot breakdown, w04 exact 3×3 dual fixture (rank 2, one zero pivot) |
| exhaustive | 2 | all 27 symmetric 2×2 and all 729 symmetric 3×3 matrices over `{-1,0,1}`: Bareiss LDL = Fraction LDL = Sturm = Sylvester principal-minor criterion |
| randomized | 2 | 60 random PSD/singular/indefinite matrices (LDL vs Fraction vs Sturm, factorization identity, witness quadratic form); 25 rational-denominator PSD matrices |
| boundary | 3 | shuffled zero diagonals, dense rank-deficient PSD (zero pivots verified, `n_zero_pivots = n - rank`), `diagonal_desc` symmetric permutation |
| shift | 2 | exact boundary shift semantics (`s=1/10` PSD, `1/11` non-PSD, `1/9` PD); `find_psd_shift` on already-PSD returns 0 |
| gershgorin | 3 | strictly dominant PSD certified; PD equicorrelation declined; non-PSD never certified |
| float_rationalization | 2 | 8×8 float PD at 40 bits → PSD; shifted indefinite → non-PSD |
| benchmark | 15 | see table below |
| pod6_integration | 1 | `checks/verify_rational_farkas.py --manifest` returned exit 0 / `ok: true` for both `{L,D}` and `{weights,vectors}` `psd_factors` encodings |

Exact-arithmetic cross-checks: all four methods agree on the full exhaustive
2×2/3×3 sweeps, and all 60 random + 25 rational tests agree.

## Performance (recorded in `outputs/exact_psd_selftest.json`)

Environment: pinned Python 3.15.0, single-threaded, CPU only.

| benchmark | n | time (s) |
|---|---:|---:|
| dense integer PD `B Bᵀ` (~41-bit entries), Bareiss LDL | 8 / 16 / 24 / 32 / 48 / 64 | 0.0003 / 0.057 / 0.150 / 0.136 / 0.517 / **1.407** |
| dense rational PD, denominator 2³², Bareiss LDL | 16 / 32 / 48 | 0.013 / 0.083 / **0.560** |
| `verify_factorization` exact L D Lᵀ check | 16 / 32 / 48 | 0.020 / 0.366 / **0.921** |
| `sturm_psd` (charpoly + Sturm) | 4 / 8 / 12 | 0.0007 / 0.055 / 0.206 |

Honest scale note: the fast final self-test (kept <2 min per the campaign
finalize directive) covers up to n=64 integer matrices and n=48 rational
matrices; the algorithm is O(n³) big-integer operations and was not
benchmarked at n≈100–300 in the saved run. Every verdict is exact at any
size; cost grows with bit length. `sturm_psd` is for small blocks only.
The primary algorithm skips nothing structurally but uses the exact integer
Bareiss recurrence throughout; a previous development probe (not in the
saved report) reached n=70 dense 41-bit entries in ~2 s.

## Candidate dual blocks and honest outcome

- No candidate rational dual block files appeared in
  `../qd-p1-w09/outputs/` or `../qd-p1-w07/outputs/` by finalization (w09:
  `pipeline_selftest.json`, `audit_prior_w04.json`; w07:
  `clean_model_receipt.json`, `identity_counts_*.json`, `zero_cols_tmp.npy`).
  Therefore no live Pod-1 m=11 dual block could be fed through the tool.
  The only dual-like block tested is the prior Round-2 hand fixture
  `Z = (1/20)[[13,-10,-3],[-10,12,-2],[-3,-2,5]]` (PSD, rank 2, one zero
  pivot, exact factorization verified).
- Pod-1 diagnostic outcome at finalization (from lead report and
  `../qd-pod1/outputs/`): SCS on the tightened K-lift finds a primal iterate
  that looks feasible near `p ≈ 1/49` (e.g. `scs_probe.json` p≈0.020405,
  `scs_aug_probe.json` p≈0.020408, `homog_feas_probe.json` p≈1.0) but with
  **small negative minimum PSD eigenvalues** (`-5.31e-5`, `-6.03e-5`,
  `-6.34e-4` respectively). There is **no valid exact dual `Y ⪰ 0`** with
  nonneg inequalities and exact stationarity, and no Farkas exclusion with
  `D <= 0`. Hence there is nothing to factorize and **`alpha*(C7⊠²) <= 10`
  is NOT claimed**.
- What would be certified if a rational dual appeared: feed each rational PSD
  block to `ldlt_psd(Y_block, want_factor=True)`; require
  `result["psd"] == True`; optionally export
  `factorization_to_pod6(result["factorization"])` into a Pod-6
  `rational_farkas` manifest (`certificate.psd_factors`). The self-test
  confirms this path is accepted end-to-end by
  `checks/verify_rational_farkas.py`.

## Reproduction / usage

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
       OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w15
$PY -B -W error scripts/exact_psd.py selftest --out outputs/exact_psd_selftest.json
$PY -B -W error scripts/exact_psd.py test MATRIX.json [--shift 1/1000] [--factor]
```

Python API:

```python
import exact_psd as ep
r = ep.ldlt_psd(M_fractions)              # exact PSD verdict + witness/factor
r = ep.ldlt_psd(M, shift="1/1000", want_factor=True)
assert ep.verify_factorization(M, D_list, L=L_list, shift="1/1000")["ok"]
ep.sturm_psd(M)                            # independent exact check, small n
ep.gershgorin_psd(M)                       # exact sufficient certificate
pod6_factor = ep.factorization_to_pod6(r["factorization"])
```

## Honest limitations

- `ldlt_psd` returns an exact verdict for the rational matrix supplied. If a
  float SDP dual is rationalized, the verdict concerns the rounded matrix only;
  rationalization metadata reports the exact rounding error.
- A diagonal shift `s > 0` is a PSD certificate for `M + s I`, i.e. a lower
  bound `lambda_min(M) >= -s`; accounting for the dual-objective cost of the
  shift is the caller's responsibility (the module reports `s` but does not
  know the objective weights).
- Gershgorin is a sufficient-only certificate and can decline PSD matrices.
- Sturm is intended for small blocks; the exhaustive cross-check is limited to
  n ≤ 3 by construction.
- No exact dual certificate exists from this seat; no upper-bound claim is made.
