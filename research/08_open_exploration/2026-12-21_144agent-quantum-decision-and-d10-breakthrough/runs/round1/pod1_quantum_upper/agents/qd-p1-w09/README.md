# qd-p1-w09 — exact rationalization / interval dual-certification pipeline

**Worker:** `qd-p1-w09` (Pod 1, quantum upper `alpha*(C7⊠²) <= 10`)
**Task / tree:** shared `task-35`, `tree-a7e8c2de89848c9d`, parent `qd-pod1`
**Status: pipeline implemented and selftested (9/9); NO exact m=11 Farkas/dual
certificate produced — no valid numeric dual `Y ≽ 0` exists for the m=11
K-lift at handoff, and `alpha*(C7⊠²) <= 10` is NOT claimed by this seat.**

All writes are confined to
`runs/round1/pod1_quantum_upper/agents/qd-p1-w09/`.
No protected path, no git command, no install, no compiled/bytecode artifact.

## Deliverables

| file | role |
|---|---|
| [`scripts/certify_dual.py`](scripts/certify_dual.py) | standalone exact-arithmetic pipeline (stdlib `fractions`/int, no sympy; exact PSD LDL^T, rounding, shifts, stationarity, pairing, repair, Q(√2) svec adapter, JSON certificate) |
| [`outputs/pipeline_selftest.json`](outputs/pipeline_selftest.json) | captured deterministic selftest: **9/9 pass** |
| [`outputs/audit_prior_w04.json`](outputs/audit_prior_w04.json) | structured audit of prior `lq-p4u-w04` exact/interval tools (7 gaps) |
| [`submission.json`](submission.json) | machine-readable submission / status / hashes |

Script SHA-256 `c08216f605a68aa63dbc363cb2c46d7724dd5b4da7f96832b75f75827dd08f77`;
selftest SHA-256 `ddb2675328d433c5a11242beafd3b6bf4ad7ae5c4b42bb46faca34a868404cf0`.

## 1. What the pipeline certifies

Canonical reduced SDP (all data exact rational after an explicit rounding
denominator choice):

```
variables x in R^n
PSD blocks b:   M_b(x) = M_b0 + sum_{k=0}^{n-1} x_k M_bk  >= 0
equalities:     E x = e                      (optional)
objective:      c^T x                        (optional)
```

Dual variables `Y_b` symmetric PSD and free `nu`. Exact identities:

```
A*(Y,nu)_k = sum_b <Y_b, M_bk> - (E^T nu)_k
P(Y,nu)    = sum_b <Y_b, M_b0> + e^T nu
```

Two certified modes:

* **Farkas infeasibility (`mode: farkas`)** — `Y_b >= 0`, `A*(Y,nu) = 0`
  **exactly**, and the pairing `P(Y,nu) < 0` **strictly and exactly**. For any
  feasible `x`, `0 <= sum_b <Y_b,M_b(x)> + nu^T(e-Ex) = P < 0`, contradiction.
* **Dual optimality (`mode: dual_optimality`)** — `Y_b >= 0`,
  `A*(Y,nu) = -c` exactly, giving exact upper bound `c^T x <= P(Y,nu)` for every
  feasible `x`. If a rational primal `x` is supplied, its exact feasibility and
  exact gap `P - c^T x` are also checked.

Everything used in a verdict are exact rational numbers (`Fraction`/big int);
there is no float64 eigenvalue, no SCS residual, and no tolerance in the PSD,
stationarity, or pairing decisions. The certificate explicitly names the
rationalized data it certifies via `data_sha256` and never claims a float64 SDP.

### Exact PSD / semidefinite boundary

* `ldlt_psd` performs exact rational symmetric Gaussian elimination / LDL^T.
  A negative pivot rejects PSD. A **zero pivot is accepted only if the entire
  remaining row/column is zero**; otherwise the residual principal 2×2 block
  has negative determinant. Zero-pivot rank-deficient PSD matrices are handled
  exactly (fixtures below).
* On success it emits a sparse exact factorization `M = L diag(D) L^T` with
  `L` unit lower triangular, `D >= 0`, and verifies the factorization entrywise
  (`factor_ok`).
* Shifts are supported: the pipeline tests `Y_rounded + s I >= 0` exactly
  (`auto` uses a Gershgorin-guaranteed upper bound and rational bisection;
  `--shift-all` applies an explicit rational shift). Crucially, the shifted
  object `Y_cert = Y_rounded + sI` is then used for **all** stationarity and
  pairing checks; the certificate states `shift_applied` per block. This fixes
  the prior w04 gap where the shift was only applied inside the PSD test.
* Changing a rational dual block by an exact shift changes `A*` and `P`; the
  pipeline reports the exact identities for the shifted certificate, or fails
  honestly. A successful shift on a rounded matrix also gives a rigorous exact
  statement `lambda_min(Y_rounded) >= -s`; no floating interval claim is made.

### Rationalization, stationarity repair, JSON output

* Input is a floating (or exact) dual candidate `Y` blocks + `nu` and reduced
  constraints (`blocks` with dense `coef` or sparse `coef_sparse`, `equalities`,
  optional `objective`). Every entry of `Y,nu` is rounded to the chosen common
  denominator `D_y` (default `2^60`, `--y-bits` / `--y-denominator`), with
  round-half-away-from-zero and the maximum rounding error recorded. SDP data
  is exact from the input by default, or rounded to `--data-bits` if requested;
  the exact rational data hash is embedded in the certificate.
* Exact stationarity `A*(Y,nu) = target` (`target = 0` in Farkas mode,
  `target = -c` in dual-optimality mode) is computed with integer-scaled sparse
  inner products and reported as an exact residual plus its first nonzero
  coordinate if any.
* Optional `--repair-stationarity` implements the correction that prior w04
  only sketched: it builds the exact stationarity map columns from candidate
  dual coordinates (`nu`, then block entries), greedily selects an independent
  set of `n` coordinates by exact elimination, solves `G alpha = -r` exactly
  over `Q` by rational Gaussian elimination, applies the rational correction,
  re-factorizes every block exactly and re-checks stationarity, PSD and the
  pairing. (Practical for small/medium `n`; large `n` can be bounded by
  `--max-repair-vars`, which reports an honest non-repair rather than
  silently claiming success.)
* Output certificate JSON (`schema: qcert-dual-certificate-v1`) contains:
  integer numerator matrices + common denominator for every `Y_b, nu`; exact
  sparse LDL factors (`D_exact`, `L_lower_sparse`, `factor_ok`, `shift_applied`,
  rank/zero pivots); exact stationarity target/residual and first nonzero;
  exact pairing fraction/sign (and primal gap if provided); per-block data
  metadata/rounding error/shift; reconstruction map copied from the input; and
  explicit verdict booleans separating
  `all_dual_blocks_psd_exact`, `stationarity_identity_exact`,
  `farkas_pairing_negative`, `exact_farkas_infeasibility_certificate`, and
  `exact_dual_bound_certified`.

### Optional CLARABEL `svec` adapter (Q(√2))

`verify_svec_conic` / `Q2` / `ldlt_psd_q2` handle rational conic dual vectors
`z` in CLARABEL's upper-triangle `svec` convention (off-diagonals scaled by
√2). In that basis the natural PSD matrix has off-diagonal entries `z_ij/√2`,
i.e. in `Q(√2)`; the adapter performs exact `Q(√2)` LDL^T with factorization
verification, exact stationarity `A^T z = target`, and exact pairing sign.
The primary natural-block mode remains purely rational `Q`. For very large
svec blocks this pure-Python Q(√2) factorization is slower than the rational
mode and was not run on the 4,957-variable K-lift.

## 2. Selftest evidence (`outputs/pipeline_selftest.json`, 9/9)

Reproduce (short, ~0.03 s after interpreter start):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
A=research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w09
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$A/scripts/certify_dual.py" --selftest --out "$A/outputs/pipeline_selftest.json"
# exit 0; JSON summary all_passed=true, passed=9, total=9
```

| # | fixture | expected | result / evidence |
|---:|---|---|---|
| 1 | `feasible_corr3_hand_verified` | certified dual optimum | hand dual `Z=(1/20)[[13,-10,-3],[-10,12,-2],[-3,-2,5]]`, 3×3 rank-2 boundary block (`n_zero_pivots=1`), `A*(Z)=-c=(-1,-3/10,-1/5)` exact, `P=3/2`, primal `x=(1,1,1)` exact feasible, exact gap 0, `factor_ok=true` |
| 2 | `infeasible_block2_farkas` | certified Farkas | hand non-diagonal `Y=[[2,1],[1,1]] > 0` (`rank 2`, `det=1`), exact `A*(Y)=(0,0)`, exact pairing `P=-2 < 0`, factorization verified |
| 3 | `infeasible_scalar_mixed_farkas` | certified Farkas | equality `x=0` + two 1×1 PSD blocks `y>=0`, `-1-y>=0`; `Y=(1,1)`, exact stationarity 0, exact pairing `-1` |
| 4 | `singular_boundary_psd_accept` | PSD accepted, not a Farkas cert | rank-2 3×3 block with zero pivot accepted exactly (`n_zero_pivots=1`, `factor_ok=true`); stationarity 0; pairing positive so status honestly `not_certified` in Farkas mode |
| 5 | `feasible_two_ineq_dual_opt` | certified dual optimum | `max x` s.t. `1-x>=0`, `2-x>=0`; `Y=(1,0)` exact PSD (zero dual variable), primal `x=1`, bound `P=1`, exact gap 0 |
| 6 | `noisy_farkas_without_repair_rejected` | **rejected** | noisy float dual rounded to `2^30`: PSD exact true but stationarity residual nonzero → `status=not_certified` (no float-only certification) |
| 7 | `noisy_farkas_with_repair_certified` | certified after repair | same noisy candidate: exact rational stationarity repair applied (2 nonzero coordinate corrections), then exact PSD + zero residual + negative pairing → certified |
| 8 | `shift_repair_psd_boundary` | exact shift; not Farkas | `Y=diag(1,-1/10)` rounded at `2^10`, auto exact shift `102/1024` makes block `diag(1,0)` PSD (`factor_ok=true`); stationarity/pairing recomputed on shifted certificate gives positive pairing so honestly `not_certified` (and would not have been caught by w04's buggy combination) |
| 9 | `svec_conic_q2_farkas` | certified in Q(√2) svec cone | rational `z=(1,1,1,0)`, 2×2 PSD block `Z=[[1,1/√2],[1/√2,1]]`; exact Q(√2) LDL PSD, exact `A^T z=0`, exact `b^T z=-1<0`, factorization verified |

## 3. Audit of prior w04 approach (details in `outputs/audit_prior_w04.json`)

Prior `lq-p4u-w04` was honest that Round 2 was unexecuted and made no claim; its
Q(√2) field choice and zero-pivot Fraction LDL test are sound. Concrete gaps to
fix before reuse:

1. **Critical — shift not propagated (bug).** In
   `exact_certificate.py:214-238` the shift is added only inside the Q(√2) PSD
   test (`M[i][j]=Q2(diag)`), while stationarity (`z_used`) and objective
   (`D=b^T z_used`) at lines 243-273 use the unshifted `z`. The flag at
   lines 275-276 can therefore return `exact_certificate=True` with a non-PSD
   unshifted dual block when `shift>0`. Our pipeline puts the shifted matrix
   into the certified object and recomputes all identities on it.
2. **Critical — stationarity only checked, never corrected.**
   Independent rounding of solver `z` leaves nonzero `A^T z + q`; the README
   describes an exact correction but no implementation/output exists. Our
   pipeline implements and tests exact rational repair and distinguishes
   `not_certified` when residual is nonzero.
3. **Critical — `exact_certificate` ignores pairing sign/semantics.**
   `exact_certificate=True` does not require `D<=0`/`b^T z<0` nor primal gap;
   it is true for a p-scale dual (e.g. `D=0.015168`) that excludes nothing.
   Our verdict separates PSD/stationarity/Farkas-sign/dual-bound flags.
4. **High — inconsistent rationalization in `exact_rational.py`.**
   `exact_dual_check` rounds block data, `y/lam/Z`, `e/h` but reads
   `c = Fraction(float(v))` raw (line 319); the exact check is against mixed
   rationalizations, and `exact_certificate` (lines 343-344) has no strict gap
   or sign requirement. No factorization/hash/reconstruction is returned.
5. **High — no executed validation.** w04's only fixture is one feasible
   dual-optimality example; no infeasible Farkas fixture, no rejection test
   for float-only/inexact stationarity, no separate zero-pivot fixture, and no
   captured certificate JSON. Our selftest has 9 deterministic tests including
   positive and negative cases.
6. **Medium — interval/perturbation accounting is prose only**, with no actual
   computed bound tied to the verdict. Our exact rational certificates state
   the exact instance (`data_sha256`); exact shifts give a true
   `lambda_min >= -s` statement.
7. **Medium — Q(√2) LDL lacks emitted verified L,D factorization and data
   provenance.** Our Q2 adapter emits sparse L, D and checks the exact
   reconstruction identity.

## 4. Real-data status for `alpha*(C7⊠²) <= 10` (no certificate)

* No numeric dual from `w07/w08` (or another Pod-1 seat) on disk at finalize was
  a valid PSD dual witness: in particular the K-lift model built by the lead
  (`Ared` 19,593×4,378, `bord`, `qred`, 22 PSD blocks incl. 96×96) has only
  SCS diagnostics (w17: dual stationarity `~6e-5..7.5e-5`, dual min PSD
  eigenvalue slightly negative at rounding level; fixed-p cap run primal
  near-feasible `p≈0.02040816326` with PSD min eig `-5e-5`). Lead confirms
  **no valid numeric dual `Y ≽ 0` exists for m=11 K-lift** (primal appears
  feasible near `p=1/49`).
* Therefore this seat produces **no exact Farkas/dual certificate for m=11**
  and does not claim `alpha*(C7⊠²) <= 10`. The synthetic certificates in the
  selftest are exact statements about their synthetic rational instances only.
* The pipeline is ready to certify any future rationalized dual: supply the
  canonical input spec (`schema: qcert-dual-input-v1`) or first convert a
  solver dual; if the candidate has nonzero exact stationarity the pipeline
  first attempts exact repair only when asked, otherwise reports exact failure
  with the first residual coordinate. This is zero-float-only discipline.

### Input format needed for Pod 6 `checks/verify_rational_farkas.py`

Pod 6's verifier expects a `manifest_kind: "rational_farkas"` manifest with
`system: {psd_blocks, rhs, free_variables}`, `certificate`,
`reconstruction` (`map`, `reduced_y`, and canonical hashes), and exact
rationals encoded as JSON integers or `"p/q"` strings (no floats). Mapping our
canonical system to Pod 6's system (`X_b` symmetric PSD block variables,
equations `sum_b <C_{b,k},X_b> + sum_v F_{v,k} z_v = rhs_k`, full Frobenius
`<C,X>=sum_{ij} C_ij X_ij`):

* Free variables: one `z_k` per our variable `x_k`, with `F_{k,row}` below.
* For each block `b` and upper-triangle pair `0<=i<=j<n_b`, one equation row:
  let `C_{b,ij}` be the symmetric basis matrix with entry `1` at `(i,i)` (if
  `i=j`) or entries `1` at `(i,j)` and `(j,i)` (if `i<j`); set
  `rhs_row = <C_{b,ij}, M_b0>`,
  `F_{k,row} = -<C_{b,ij}, M_bk>`.
  Then Pod 6's dual block `S_b = sum y_row C_row` is our `Y_b`, and the free
  stationarity `sum y_row F = -A*(Y,nu)_k` (with equality rows added).
* For each our equality row `r` (`E x=e`): a row with all `C_{b,r}=0`,
  `F_{k,r}=E_{r,k}`, `rhs_r=e_r`; its multiplier is `nu_r`.
* Pod 6's `obj = sum y_row rhs_row = P(Y,nu)` exactly. A valid Farkas
  certificate needs `S_b = Y_b` PSD for all `b`, free stationarity `0`, and
  `obj<0`; the manifest's `certificate.kind="infeasibility_farkas"` with optional
  `psd_factors` (weights/vectors or L,D) can carry our exact LDL factors.
  Pod 6 expects `reconstruction.map` from reduced to full multipliers and
  canonical hashes via `verify_rational_farkas.py --hash-system SYSTEM.json`.
  An unreduced conversion uses the identity map `reduce_y = y`; no Pod-6
  manifest exists from this seat because no valid numeric m=11 dual exists.

Our own `--input` schema is documented at the top of `scripts/certify_dual.py`
(`qcert-dual-input-v1`): `blocks` (`const`, dense `coef` or `coef_sparse`),
optional `equalities {E,e}`, optional `objective`/`mode`,
`dual_candidate {Y,nu}`, optional `rounding {y_bits/data_bits/...}`,
`primal_candidate {x}`, and `reconstruction` map. Example CLI:

```bash
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$A/scripts/certify_dual.py" --input spec.json --out cert.json \
  --y-bits 60 [--data-bits 80] [--shift auto] [--repair-stationarity]
```

## 5. Reproducibility / hygiene

* Python pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`;
  `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`,
  `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`.
* All arithmetic in verdicts is exact (`fractions.Fraction`, Python integers);
  the module imports only standard library (no numpy/scipy/sympy dependency).
* No `__pycache__`, `.pyc`, binaries, or writes outside this agent directory.
* Honest partial status: exact pipeline + synthetic self-tests complete;
  real m=11 certificate absent because no valid exact-compatible numeric dual
  was supplied/available; `alpha*(C7⊠²) ∈ {10,11}` remains open from this
  seat's evidence.
