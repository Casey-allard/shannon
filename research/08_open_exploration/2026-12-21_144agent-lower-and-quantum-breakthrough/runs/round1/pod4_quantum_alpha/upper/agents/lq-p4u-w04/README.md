# Seat 4 (lq-p4u-w04) — CLARABEL dual extraction and primal-dual residual receipt

Tree `tree-cf3b9aaf4be9b9c1`; task `lq-pod4`; pod `pod4_upper`; seat 4.
Status: **numerical** (no exact dual certificate; no claim about `alpha*(C7⊠²)`).
Deliverables: [`dual_receipt.py`](dual_receipt.py), [`outputs/dual_receipt.json`](outputs/dual_receipt.json),
supporting [`explicit_sdp.py`](explicit_sdp.py), [`npa2_explicit.py`](npa2_explicit.py),
[`exact_rational.py`](exact_rational.py), captured [`outputs/hales_exact_primal.json`](outputs/hales_exact_primal.json).

## 0. Bottom line

1. **Receipt pipeline implemented** for a general explicit-form SDP
   `max c^T x` s.t. Hermitian blocks `M_j(x)=M_j0+Σ_k x_k M_jk ⪰ 0`, `E x = e`, `G x ≤ h`,
   solved through the direct CLARABEL API (`clarabel 0.11.1`) in its native conic form.
   From the raw returned vectors `(x, z, s)` it recomputes: primal objective, dual objective,
   gap, equality/inequality residuals, all primal block minimum eigenvalues, all dual block
   minimum eigenvalues (dual PSD slack), dual inequality multiplier margin, dual stationarity
   residual, and the complementarity decomposition `D − c^T x = z^T s`.
2. **Sign conventions and triangle ordering verified** on the analytic 2×2 fixture
   (`max x s.t. [[1,x],[x,1]] ⪰ 0`): primal `0.9999999999456`, dual `1.0000000000703`,
   gap `1.25e-10`, dual stationarity residual `1.33e-15`, complementarity identity exact to
   roundoff. The CLARABEL `PSDTriangleConeT` ordering was checked against CVXPY's own
   canonicalized data: **column-major upper triangle with √2 scaling**,
   `[M00, √2 M01, M11, √2 M02, √2 M12, M22, …]`. Complex Hermitian blocks are realified as
   `[[Re M, −Im M],[Im M, Re M]]`; the Hermitian dual pull-back is
   `Z_H = (A+D)/2 + i(B^T−B)/2` with `Tr_real(Z M_real) = 2 Re Tr(Z_H M)`.
3. **Degree-3 m=10 (direct CLARABEL, explicit form rebuilt from the old campaign builder):**
   status `AlmostSolved`, 18 iterations, 247 s. **Numerical dual receipt:**
   - primal `p* = 0.02040816326584976` (≈ 1/49 = 0.020408163265306…),
   - dual objective `D = 0.020408163291576718`, gap `2.5727e-11`,
   - max equality residual `1.762e-12`; max inequality violation `2.664e-11`,
   - min eigenvalue over primal PSD blocks `−1.188e-12`,
   - min eigenvalue over dual PSD blocks `−3.934e-9` (worst block `E_triv`; `E_std −2.363e-9`);
     dual PSD holds only to ~4e-9, not more,
   - dual inequality margin `λ_min = 5.970e-11`,
   - dual stationarity residual `max = 3.220e-7` (l2 `7.667e-7`) — float-level, not exact,
   - `z^T s = 5.498e-10`; complementarity terms: eq `0`, ineq `5.389e-11`, PSD `4.959e-10`.
   At tolerance 1e-6 the numeric primal/dual receipt flags all pass; at 1e-8/1e-9 dual PSD
   fails on `E_triv`/`E_std`. **This is a numerically verified dual receipt, not an exact
   certificate.** Raw `x,z,s,Z_j` were not written to disk before the hard wrap-up; the
   numbers above are transcribed from the completed run and are reproducible with
   `dual_receipt.py --npa 10` (which saves them to `outputs/parts/`).
4. **Degree-3 m=11: no dual certificate.** The old baseline JSON records unscaled CLARABEL
   ending in a solver `NumericalError` after ~9.5 s (no primal/dual vectors), scaled CLARABEL
   at fixed `p=0.001` `optimal_inaccurate` (min block eig `−1.09e-6`), and SCS fixed
   `p=0.0005` only a **diagnostic** positive-p pseudo-moment (min block eig `−1.92e-9`,
   equality residual `3.82e-13`). A `NumericalError` is not an infeasibility certificate and
   no Farkas ray exists in hand. Note `x=0` is always primal feasible for this SDP, so primal
   infeasibility cannot arise; excluding m=11 needs a dual bound forcing `p=0` (or
   contradicting a required positive `p`), which was not obtained. The direct-clarabel
   pipeline was not re-run at m=11 before the wrap-up.
5. **Degree-4: no artifacts.** At wrap-up w02 had only `orbit_counts.json` and
   `block_structure.json` (counts/structure), no solved explicit blocks or vectors, so no
   degree-4 receipt could be produced. The receipt pipeline is generic and can consume any
   explicit-form degree-4 instance.
6. **Exact-rational attempt.**
   - **Primal witness (m=10):** constructed the **exact rational** degree-3 moment vector of
     the symmetry-averaged classical Hales code (independent set of size 10 in `C7⊠²`:
     `[(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)]`, re-verified pairwise).
     `p = 1/49`, `a_(0,0)=1/49`, 35 nonzero parameter slots, common denominator `282240`.
     **Exact Fractions:** all 54 equality rows residual `0`; all 44 inequality
     constraints hold (`max violation 0`, max slack `1/49`). **Exact PSD check** on block
     data rounded to `2^-44`: 9/12 blocks pass exact LDL^T; `A1_triv`, `A1_std`, `M2_triv`
     fail on tiny negative pivots caused by float64 representation/rounding of the D4-adapted
     symmetry-basis coefficients at the singular boundary. The true moment/localizing
     matrices at `x_H` are Gram matrices of a genuine rank-one classical protocol averaged
     over `S_m×Aut`, hence PSD; exact certification would require rebuilding the reduced
     blocks in a rational basis.
   - **Dual:** exact verification module `exact_rational.exact_dual_check` implemented
     (exact `λ≥0`, exact Hermitian PSD via LDL^T on the realification, exact stationarity,
     exact `D`). Not executed on m=10 because raw dual matrices were not persisted and,
     more importantly, the printed dual has negative block eigenvalues (`E_triv −3.934e-9`,
     `E_std −2.363e-9`), so a PSD-restoring shift (`+εI`) is required before rational
     rounding, and exact stationarity would need a rational correction by solving a
     392-dimensional linear system (~392×392 rational solve; ~18 min in pure-Python
     Fraction elimination at benchmarked speed, not attempted). **Verdict: no exact dual
     certificate; numerical receipt only.**

## 1. Explicit form, conic mapping, dual logic

Primal (maximization): `max c^T x` s.t. `M_j(x) ⪰ 0` (Hermitian, `j=1..J`), `E x=e`, `G x≤h`.
CLARABEL standard form (minimization): `min q^T x`, `q=−c`, `A x+s=b`, `s∈K` with
`K = ZeroCone(r_eq) × NonnegativeCone(r_ineq) × PSDTriangleCone(d_j)`. Rows:
equalities `A=E, b=e`; inequalities `A=G, b=h` (`s=h−Gx≥0`); PSD block rows
`A=−svec(R_j coeff), b=svec(M_j0)` so `s_j=svec(M_j(x))`.

CLARABEL dual: `z∈K*`, `A^T z=−q=c`, dual min-form objective `−b^T z`. Recovered
certificate: `y=z_eq` (free), `λ=z_ineq≥0`, `Z_j` = PSD matrix from `z_psd[j]` (and `Z_H`
for complex blocks). Then

```
D(Z,y,λ) = e^T y + h^T λ + Σ_j Tr_real(Z_j M_j0)        ( = b^T z = −obj_val_dual )
stationarity:  c_k = (E^T y)_k + (G^T λ)_k − Σ_j Tr_real(Z_j M_jk)
weak duality:  Z_j ⪰ 0, λ ≥ 0, stationarity  ⇒  c^T x ≤ D for every primal feasible x
gap identity:  D − c^T x = z^T s = y^T(e−Ex) + λ^T(h−Gx) + Σ_j Tr(Z_j M_j(x)).
```

Farkas logic implemented/tested in the self-test suite: for `min q^T x, Ax+s=b, s∈K`,
primal infeasible iff `∃ z∈K*: A^T z=0, b^T z<0` (CLARABEL returns it in `z`);
dual infeasible (primal unbounded) iff `∃ x: Ax+s=0, s∈K, q^T x<0` (returned in `x`).
Any `NumericalError`/`AlmostX` status is recorded as-is, never converted to a certificate.

Normalization (old campaign, confirmed by lead): `τ=Tr/d`, `τ(1)=1`, `τ(H)=1/d`;
`τ(HX)=τ(X)` is **not** valid in general and is not used. The explicit degree-3 SDP has
392 real parameters (p, 10 `a_d`, 10 `b_d`, 371 third moments), 12 Hermitian PSD blocks
(sizes `[21,10,6,3,12,6,12,6,24,12,50,49]`; all ten localizing blocks complex Hermitian,
the two `M2` blocks real symmetric), 54 equality rows (3 closed-orbit `b` zeros + 50 sum
rows + duplicate `S_a=S_b`; rank 27 total including the 3 `b` zeros), 44 inequality rows.

## 2. Files

| file | role |
|---|---|
| `explicit_sdp.py` | `ExplicitSDP`, `solve_clarabel` (direct API, captures status/iterations/r_prim/r_dual/x/z/s), `compute_receipt` (all residuals, eigenvalues, dual objective, stationarity, complementarity, flags at 1e-6/1e-8/1e-9) |
| `npa2_explicit.py` | read-only import of old campaign `checks/npa2_sdp.py`; builds `ExplicitSDP` (max-p, optional fixed-p/scaled); exact rational Hales primal witness builder; Hales set verification |
| `exact_rational.py` | exact LDL^T PSD (`Fraction`), exact Hermitian realification PSD, exact primal check, exact dual check (λ≥0, PSD, stationarity, D), rational rounding helpers |
| `dual_receipt.py` | driver: `--selftest-only`, `--npa M [--p-fixed P] [--scaled --tag T]`, `--assemble` |
| `outputs/dual_receipt.json` | captured receipt record (m=10 numbers, m=11 baseline statuses, degree-4 status, exact-arithmetic findings, conventions, selftest T1) |
| `outputs/hales_exact_primal.json` | captured exact rational check of the Hales primal witness (per-block PSD verdicts, exact residuals) |

## 3. Reproduction

From this directory, with the mandated environment:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error dual_receipt.py --selftest-only          # analytic fixtures, quick
$PY -B -W error dual_receipt.py --npa 10                 # ~4 min CPU; saves parts/m10_degree3.{json,_vectors.npz}
$PY -B -W error dual_receipt.py --npa 11                 # may hit NumericalError; records status
$PY -B -W error dual_receipt.py --assemble               # writes outputs/dual_receipt.json (fast, no solver)
```

`--selftest-only` runs T1 (2×2 PSD), T2 (3×3 correlation, opt 1.5), T3 (complex Hermitian,
opt 1.0), T4 (equality+inequality, opt 0.5), T5 (primal infeasible + Farkas ray check),
T6 (unbounded + dual-infeasibility ray check). Only T1 was executed before the hard wrap-up;
T2–T6 are implemented and unexecuted. `--assemble` overwrites `outputs/dual_receipt.json`
from whatever `outputs/parts/*` exist plus captured summary; the hand-assembled JSON in this
delivery is the authoritative record of what was run.

## 4. What is verified vs not

- **Numerically verified:** m=10 receipt consistency (primal objective, dual objective,
  gap, complementarity decomposition, eigenvalues, residuals listed above); CLARABEL conic
  mapping and dual sign conventions on T1; exact rational equality/inequality feasibility of
  the Hales primal witness; 9/12 exact PSD blocks at `x_H`.
- **Not verified / not claimed:** no exact dual certificate (exact stationarity not achieved,
  raw dual not exactly PSD); no exact primal PSD certification on the stored float block
  data (3 blocks fail from rounding); no m=11 dual or Farkas certificate; no degree-4
  receipt; no claim on `alpha*(C7⊠2)` (remains open in `{10,11}`).

## 5. Falsifiers / what would upgrade this

- Numeric receipt is falsified if recomputing `x,z,s` from `outputs/parts/*_vectors.npz`
  fails to reproduce the listed residuals/eigenvalues beyond stated rounding.
- Exact dual certificate would follow from rational `(y,λ,Z_j)` with exact `λ≥0`,
  exact `Z_j⪰0`, exact stationarity and `D` below the target threshold; none obtained.
- Exact primal feasibility of `x_H` on the true algebraic reduced blocks would need rational
  D4/S_m bases (or interval bounds on the eigenvector representation error).
- Closed-bucket check: no closed classical upper-bound bucket (1–37) is re-proposed; this
  seat only builds verification/receipt infrastructure for the open Pod-4 quantum SDP
  relaxation and reports honest numerical status.
