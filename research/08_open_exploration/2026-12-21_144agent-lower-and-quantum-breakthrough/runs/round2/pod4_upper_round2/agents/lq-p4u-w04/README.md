# Seat 4 (`lq-p4u-w04`) — Round 2: exact/interval dual certificate pipeline

Task R2-5 / shared task `task-32`. Pod `pod4_upper_r2`, seat 4.
**Status: partial — pipeline implemented, NO exact/interval certificate, NO new
CLARABEL run by this seat in Round 2; `alpha*(C7⊠²) ≤ 10` is NOT claimed.**
The Round-2 stop order arrived before any R2 computation was executed; all
statements below distinguish what ran from what did not.

## Files

| file | role |
|---|---|
| `exact_certificate.py` | R2 exact/interval dual certificate tools: `Q2` arithmetic in `Q(√2)`, exact LDL^T PSD verdict for svec-scaled CLARABEL dual blocks, `check_conic_dual` (rational rounding / PSD shift / λ≥0 / exact stationarity residual `r=A^Tz+q` / exact `D=b^Tz` / verdict), interval-perturbation accounting, hand-verified exact fixture. **Implemented, not executed.** |
| `explicit_sdp.py`, `exact_rational.py`, `npa2_explicit.py`, `dual_receipt.py` | Round-1 modules copied (read-only source) for reuse: explicit-form SDP, direct CLARABEL extraction/receipt, exact `Fraction` LDL^T primal/dual checks, degree-3 builder + exact Hales primal witness. |
| `outputs/r2_status.json` | captured R2 status, read-only summary of w02's mode-X m=11 artifact, what ran / did not, threshold-semantics warning. |

## What ran in Round 2

1. Copied the Round-1 modules into this directory.
2. Read-only inspection of sibling Round-2 artifacts:
   - `../lq-p4u-w02/outputs/run_X_m11.json`, `run_X_m11_arrays.npz` (mode X,
     m=11, 412 vars, 22 blocks, nnz 154,666; saved `x` (412), `z` (6930), `s` (6930));
   - lead's `lead_K_m11_maxp_col.log` (K build only, 4,957 vars/22 blocks, solve not captured);
   - w05/w06 scripts and the shared verifier schema
     `checks/verify_lower_and_quantum.py --schema` (npa_degree4 checks).
3. No solver run; `exact_certificate.py` was not executed (no test output exists).

## Read-only Round-2 evidence: w02 mode-X m=11 CLARABEL run

From `../lq-p4u-w02/outputs/run_X_m11.json` (copied values):
CLARABEL status **`NumericalError`**, 12 iterations, 76 s;
`raw_obj_primal = -2.806664e-05` (`p = 2.806664e-05`),
`raw_obj_dual = -0.015168027118196419` (`b^T z = 0.015168027118196417`),
primal `min_block_eig = -35.3694` (unusable primal), dual
`min_dual_block_eig = 0.0031119567401487343`, `r_prim = 7.13e-05`,
`r_dual = 1.006e-04`. Saved dual vector `z` has length 6930.

**This is not a certificate:** status `NumericalError` is not decisive; primal
`min eig = -35.37`; float dual stationarity residual `~1e-4`; and mode X
(`old + L_{H²}`) is only a relaxation of the full K master lift, not the K lift.
Its saved `z` is the intended first test input for `check_conic_dual` (rebuild
the mode-X conic data with w02's scripts, ~72 s build, then exact LDL^T in
`Q(√2)` and exact stationarity).

## Threshold semantics — important honest correction

The w05/w06/w02 K/X-lift SDP maximizes `p = τ(A_a)` with `τ=Tr/d`, `τ(1)=1`,
`τ(H)=1/d` (`τ(HX)=τ(X)` invalid). The dual objective `D=b^T z` is an upper
bound on `p`. The shared `npa_degree4` schema computes
`margin = threshold(11) − D`, which is trivially `>1e-6` for any p-scale dual
(e.g. w02's `D=0.015168` gives `10.9848`). **That is a manifest bookkeeping
check, not a mathematical exclusion of m=11.** Every protocol has
`p = 1/(49 d) > 0`; the SDP always has the feasible point `x=0` (`p=0`);
therefore a dual certificate excludes protocols only if it proves `p ≤ 0`,
i.e. `D ≤ 0` exactly. Any `D > 0` (including `0.015168`) leaves a positive-p
pseudo-moment region and excludes nothing. `check_conic_dual` reports both
`dual_objective_D_over_threshold11 = 11−D` and `exclusion_margin_minusD = −D`.
To obtain a genuine exclusion one needs a dual certificate with exact
stationarity, exact PSD dual blocks (or exact Farkas/improving ray), and
`D ≤ 0` — not obtained here.

## Exact/interval pipeline implemented (not executed)

`exact_certificate.py`:
- **Exact `Q(√2)` arithmetic** (`Q2`) and exact LDL^T PSD verdict, because a
  CLARABEL triangle dual `z` maps to `Z_ii=z_ii`, `Z_ij=z_ij/√2` (entries in
  `Q(√2)`).
- **`check_conic_dual(A,b,q,row_offsets,block_dims,z,Qbits=40,z_bits=40,shift=0)`**:
  rounds `A,b,q` to integers/`2^Qbits` and `z` to integers/`2^Qz`; checks
  `λ=z_ineq≥0` (clamping negatives recorded); checks every dual PSD block
  exactly, with optional per-block PSD-restoring diagonal shift `Z_k+s_k I`;
  computes exact stationarity residual `r=A^T z+q` and exact dual objective
  `D=b^T z`; `exact_certificate = (λ≥0) and (all blocks PSD exactly) and (r==0)`.
- **Interval/perturbation accounting:** shift `s_k≥0` gives
  `λ_min(Z_k+s_k I)≥0` exactly and raises `D` by `Σ_k s_k Tr(M_k0)`; the
  rounding error of `svec`-coordinated data is bounded in Frobenius norm, so a
  Weyl-type interval statement `λ_min(Z_rounded) ≥ λ_min(Z_exact+shift) − δ`
  holds; the exact LDL^T verdict certifies the sign rigorously without floats.
- **Hand-verified exact fixture** (`synthetic_exact_fixture`): for the 3×3
  correlation SDP `max x01 + (3/10)x02 + (1/5)x12` s.t. `M(x)⪰0`, the rational
  dual `Z=(1/20)[[13,-10,-3],[-10,12,-2],[-3,-2,5]]` has principal minors
  `13,12,5,56,56,56,0` (PSD), `Tr(Z)=3/2`, stationarity `−2Z_ij = 1, 3/10, 1/5`,
  so `D=3/2=primal` exactly. This is the target output format of an exact
  certificate; it is a pure-arithmetic fact and was not run through CLARABEL in R2.
- **Exact stationarity correction** (design): for small instances, solve the
  rational system `G α = −r` over a full-column-rank subset of the dual-block
  PSD coordinate columns, update `Z_j → Z_j + ΔZ_j`, and re-verify PSD and
  `r==0` exactly. For n=392 (degree-3) or n=412 (mode X) this is a
  ≈400×400 rational solve (benchmarked pure-Python `Fraction` elimination
  ≈18–25 min under load), so it was not attempted; a model-reduction or
  faster exact linear algebra is needed for large instances.

## Round-1 reference (read-only)

Degree-3 m=10 direct-CLARABEL receipt: `AlmostSolved`; `p*=0.02040816326585`,
`D=0.02040816329158`, gap `2.57e-11`, primal PSD `-1.19e-12`, dual PSD
`-3.93e-9`, dual stationarity `3.22e-7`, `λ_min=5.97e-11` — numerical only, not
exact. Exact rational Hales primal witness at m=10 (`p=1/49`): all
equality/inequality residuals exactly 0; exact PSD passes 9/12 blocks on
`2^-44`-rationalized block data (3 fail from float representation of the
irrational symmetry-basis coefficients).

## Honest conclusion / next steps

- No exact or interval dual certificate in Round 2.
- No m=11 exclusion; `alpha*(C7⊠²) ∈ {10,11}` remains open.
- Next (if Round 3): rebuild mode-X/K conic data, run `check_conic_dual` on any
  saved dual `z` (first w02 mode-X `z`), add rational stationarity correction
  / exact-algebraic block data, and require `D ≤ 0` (not `<11`) for a genuine
  exclusion certificate.

## Reproduction (when re-run)

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error exact_certificate.py          # prints the hand-verified exact fixture
$PY -B -W error dual_receipt.py --npa 10      # Round-1 degree-3 m=10 (CPU heavy, ~4 min)
```
