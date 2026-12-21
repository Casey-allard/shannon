# W04 — exact algebraic/rational lift + independent high-precision verifier + witness packaging

**Agent:** `lq-p4l-w04` (seat 5, Lower half of Pod 4)
**Pod:** `pod4_lower`
**Tree:** `tree-cf3b9aaf4be9b9c1` (task `lq-pod4` / `task-26`)
**Write root:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w04/`

## 0. Headline

1. **No m=11 candidate existed** under `lower/agents/*/candidates/` or in any
   other worker's `CANDIDATE_FOUND.json` at the scan time
   (`outputs/candidate_audit.json`).  W04 therefore delivers the exact
   decision machinery and the m=10 calibration; no `alpha*(C7⊠²)=11` claim is
   made or implied.  `alpha*(C7⊠²) ∈ {10,11}` is unchanged by this seat.
2. **Independent verifier** `scripts/verify_povm_witness.py` (standalone, no
   imports from `common/c7sq.py`; the graph, constraints and arithmetic are
   re-derived from scratch):
   - numeric `.npz` / JSON witnesses in **beta form** `beta_i^u` (sum to rho,
     zero products at all confusable pairs, u=v and 196 edges), **A form**
     `A_i^u` (sum to I, `A_i^u rho A_j^v=0`), and **rank-one frame** form
     `W_i` (`beta=w w^H`); computes both the beta-form and the equivalent
     A-form residual, Hermiticity, trace, minimum eigenvalues, shape/dtype
     receipts and file/array SHA-256.
   - exact JSON with `"exact": true`: `fractions.Fraction` entries (and
     Gaussian `Q(i)` entries as `[re,im]` pairs) with exact Hermiticity,
     exact `sum_u beta_i^u == rho`, exact zero-product checks and **exact PSD
     via Hermitian LDL^T with symmetric positive pivoting** (certificate:
     permutation, positive pivots, trailing zero block, exact
     `P M P^T = L D L*` factorization verified).  Also supports exact number
     fields `Q(√2)`, `Q(ρ)` (`ρ=2cos(π/7)`) and `Q(ζ7)` with exact sign
     determination in the conjugation-fixed real subfield, so PSD is exact
     there as well.
3. **m=10 baseline re-verified independently, exactly**: Hales 10-set
   `{(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)}`
   (7×7 torus king graph, `alpha=10`); exact rational witnesses pass
   `PASS_EXACT` for beta form r=1..6 and A form r=1..6 (`rho=I_r/r`,
   `beta_i^{I[(i+j)%10]}=(1/r)E_jj`, `A_i^{...}=E_jj`) and for rational frame
   witnesses r=2 (weights 3/5,4/5) and r=3 (2/3,2/3,1/3).  Their `.npz`
   copies pass numeric `PASS_NUMERIC` at `tol=1e-12`.
4. **Evidence packager matches the shared Pod-6 schema exactly**
   (`scripts/package_witness.py`).  Packaged m=10 control
   (`outputs/packaged_m10_control/`) ran the shared
   `checks/verify_lower_and_quantum.py` and returned
   **`ok=true`, `status="checked_noncertificate"`, `accepted=false`**
   (`claim_type="povm_control"`), with all checks pass:
   `gram.effects_equal_vectors_outer` residual `1.11e-16`,
   completeness residual `0`, orthogonality Frobenius residual `0`,
   `rho_min_eigenvalue=0.5`, `effects_min_eigenvalue=0`,
   `rho_numeric_rank=2`.  Three further controls (A-form r=3, frame r=2,
   beta r=6) also pass the shared verifier with `ok=true`.
5. **Lift toolkit** (`scripts/lift_toolkit.py` + `scripts/run_lift_experiments.py`):
   - rational sweep `Fraction.limit_denominator(D)` with exact re-verification;
   - algebraic detection and lifting in `Q`, `Q(i)`, `Q(√2)`, `Q(ρ)`, `Q(ζ7)`
     via LLL integer-relation fitting / rational coefficients;
   - near-structured value-cluster and symmetry-enforced ansatz (all 392
     automorphisms of C7⊠² × dihedral message permutations).
   End-to-end tests: noisy m=10 baseline recovers the exact witness;
   a `1/√2`-frame m=10 witness lifts to `Q(√2)` and passes `PASS_EXACT`;
   shifted-symmetric m=7 line code (`1e-6` noise) detects 14 combined
   symmetries and lifts to `PASS_EXACT`; a fake m=11 candidate (duplicated
   message) is **rejected** by the exact verifier (`cross_zero_product_exact`
   fails) — the lift never manufactures a valid witness.
6. **Why float-only claims are rejected.**  Exact equations have no
   tolerance: rounding destroys zero products/sum equalities.  Rational
   reconstruction of denominators `≤D` requires entry error `|x-p/q| <
   1/(2D²)` (so `D=24 → 8.7e-4`, `D=120 → 3.5e-5`, `D=2000 → 1.25e-7`,
   `D=10^4 → 5e-9`, `D=10^6 → 5e-13`); the zero-product residual scales
   linearly `O(σ)` in entry noise.  A numeric `PASS_NUMERIC` at `1e-12` is
   only a search signal; admission requires `PASS_EXACT`.
   For an actual m=11 candidate the exactness level required is: exact
   Hermiticity, `Tr rho = 1`, PSD of `rho` and every effect/beta, exact
   completeness `sum_u beta_i^u = rho` and exact zero products
   `beta_i^u beta_j^v = 0` for all `i≠j` and all 441 ordered confusable
   pairs — or an exact A-form equivalent.  Plausible algebraic classes for a
   real m=11 witness: rational / Gaussian-rational entries in the natural
   symmetry-adapted basis, or entries in small number fields
   `Q(√2)`, `Q(ρ)`, `Q(ζ7)` (the present toolkit verifies all of these
   exactly).  Generic floating-point-only candidates are not acceptable.

## 1. Shared-verifier schema quirks (verified by running it)

Source: `checks/verify_lower_and_quantum.py` (shared infrastructure; only
invoked, not modified; no Pod-6 audit reports were read).

- **`effects` is the BETA ensemble**, not the A-form: it checks
  `sum_u effects_i^u == rho` (Frobenius ≤ 1e-9) and
  `effects_i^u @ effects_j^v == 0` for confusable pairs (Frobenius < 1e-12).
  A-form `sum A = I` arrays must first be converted
  `beta_i^u = rho^{1/2} A_i^u rho^{1/2}` (our packager does this).
- **`rank` must equal dim(rho) and the numeric rank** (count of eigenvalues
  `> 1e-9`).  Rank-deficient `rho` must be compressed to its support before
  packaging (`package_witness.py` does this automatically and records
  `compression` in the manifest); `local_dimension` may be `>= rank`.
- **`graph`** must pass `_is_c7_square`; we use `"C7 strong C7"`.
- **`sites`** must be a permutation of all 49 vertices `[[x,y],...]` in
  effect-axis order; we use canonical `[[0,0],[0,1],...,[6,6]]`, i.e.
  `u = 7*x + y`, matching `c7sq.VERT`.
- **`data.sha256`** is the SHA-256 of the `.npz` file bytes; `data.path` is
  resolved relative to the manifest directory.  Keys:
  `rho_key="rho"`, `effects_key="effects"`, optional `vectors_key="vectors"`.
- **Optional `vectors`** (m,49,r) must satisfy
  `effects = vectors vectors^H` within 1e-12.  Omit if any effect has rank>1;
  the packager derives rank-one factors from eigendecomposition and includes
  them only when the Gram residual is ≤ 5e-13.
- Only `claim_type="povm_m11_code"` **with m=11** is accepted as a code
  certificate; m=10 must be `claim_type="povm_control"` and returns
  `ok=true / status=checked_noncertificate / accepted=false`.  An m=10
  manifest marked `povm_m11_code` would fail `claim.m_equals_11`.

## 2. Files

### Scripts (`scripts/`)
| script | purpose |
|---|---|
| `verify_povm_witness.py` | standalone independent numeric + exact verifier (beta/A/frame; Q, Q(i), Q(√2), Q(ρ), Q(ζ7); exact LDL^T PSD certificates; SHA-256 receipts; `--json` report). |
| `make_baseline_m10.py` | builds the exact rational m=10 calibration witnesses (Hales 10-set via HiGHS MILP + orthogonal label construction) in beta/A/frame form and `.npz` numeric copies. |
| `package_witness.py` | converts any W04 witness to the shared Pod-6 `povm_code` schema, writes `arrays.npz` (rho, effects=beta, optional vectors), manifest + hashes + reports, invokes the shared verifier, and audits manifests (`--audit`). |
| `lift_toolkit.py` | rational reconstruction sweep, algebraic detection/lifting (LLL), value-cluster ansatz, symmetry detection/averaging + exact re-verification. |
| `run_lift_experiments.py` | reproducible lift/threshold/smoke experiments written to `outputs/lift/`. |

### Key outputs (`outputs/`)
- `baseline_m10/`: `independent_set.json`, `m10_beta_r{1..6}.json`,
  `m10_A_r{1..6}.json`, `m10_frames_r{2,3}.json`, numeric `.npz` copies, and
  `verify_m10_beta_r2.json` (exact report).
- `lift/`: `exact_thresholds.json`, `perturbation_sweep.json`,
  `algebraic_detection.json`, `algebraic_lift_frames_sqrt2.json`,
  `m11_pseudo_candidate.json`, `symmetry_m7_line.json`,
  `field_exact_smoke.json`, `lift_summary.json`.
- `packaged_m10_control/`: `arrays.npz`, `manifest.json`,
  `exact_witness.json`, `w04_verify.json`, `shared_verify.json`,
  `package_report.json`, `audit.json`, `audit_shared_verify.json`.
- `packaged_m10_control_A_r3/`, `packaged_m10_control_frames_r2/`,
  `packaged_m10_control_beta_r6/`: further shared-schema controls.
- `candidate_audit.json`: read-only scan of other workers'
  `candidates/` and `CANDIDATE_FOUND.json` (0 found at scan time).

## 3. Verifier details

### Numeric (`.npz` or numeric JSON)
- shapes/dtypes validated; keys: `rho` + one of `betas`, `A`/`effects`,
  `W`/`frames`; `.npz` `effects` is auto-detected as beta (sum=rho) vs A
  (sum=I); complex entries in JSON as `[re,im]` or `{"re":..,"im":..}`.
- outputs: Hermiticity max abs (rho, matrices), min eigenvalues (rho and all
  beta/A), trace rho, rank, completeness/sum residual (max abs + Frobenius),
  cross-message zero-product residual over all `i<j` and all **441 ordered
  confusable pairs** (Frobenius max, abs max, trace-product max, argmax),
  equivalent A-form residual `A_i^u rho A_j^v` (or derived beta residual
  when input is A), frame residual + masked Gram inner products, optional
  manifest hash audit (`--manifest`).
- default tolerances: `--tol 1e-12` (pass requires Hermiticity, PSD
  `min_eig >= -tol`, trace, sum and zero-product residuals all `<= tol`).
  `PASS_NUMERIC` is explicitly flagged `numeric_certificate: false`.

### Exact (`"exact": true`)
- entries: int or `"p/q"` strings (floats are rejected with a clear error),
  `[re,im]` pairs for Q(i), or coefficient lists for `exact_field` presets
  `"Q(i)"`, `"Q(sqrt(2))"`, `"Q(rho)"`, `"Q(zeta7)"` (custom modulus /
  conjugation / fixed-field sign interval also accepted).
- checks: exact Hermiticity, exact trace=1, exact sum equality, exact
  zero-product (sparse BFS-free row accumulation, early-report violations),
  exact PSD via pivoted Hermitian LDL^T returning a certificate
  (`method`, `rank`, `permutation`, `pivots`, `trailing_zero_block`,
  `factorization_verified_exact: true`).  On failure it reports the negative
  pivot or the offending `[[0,a],[a*,0]]` 2×2 block.
- verified exact smoke fixtures (`outputs/lift/field_exact_smoke.json`):
  `Q(i)`, `Q(√2)`, `Q(ρ)`, `Q(ζ7)` all `PASS_EXACT`; a non-PSD `Q(√2)`
  matrix is `FAIL_EXACT`.

## 4. Lift experiments (summary)

- **Thresholds** (`outputs/lift/exact_thresholds.json`): uniqueness theorem
  `|x-p/q| < 1/(2D²)` for `denominator ≤ D`; entry-noise `σ` gives
  zero-product residual `O(σ)`.  Table D→threshold included.
- **Noise sweep on the exact m=10 r=2 witness** (both `rho` and `betas`
  perturbed, Hermitian-projected): numeric `PASS_NUMERIC` only for
  `σ ≤ 1e-14` at tol `1e-12`; for `σ ≥ 1e-12` numeric fails, while
  `limit_denominator(D=4)` still recovers the exact witness up to
  `σ=0.05` because the true values `{0,1/2}` have small denominators
  (distance to nearest denominator≤4 alternative is 1/4).  Value clustering
  also recovers exactly at all tested `σ`.  This demonstrates the lift on a
  known feasible code; it is not evidence for m=11.
- **Algebraic detection** (`algebraic_detection.json`): field-basis fits on
  constructed values in `Q`, `Q(i)`, `Q(√2)`, `Q(ρ)`, `Q(ζ7)`; exact values
  are accepted only in the correct minimal field (plus supersets such as
  `Q(ζ7)` for `Q(ρ)`), and a random complex value is rejected by all fields.
  (`algebraic_detection.json` was produced by the LLL detector before the
  final denominator-gate polish; corrected spot-check: exact `Q(√2)`, `Q(ρ)`,
  `Q(ζ7)`, `Q(i)` values are uniquely detected with residual ~1e-16 and the
  random value is rejected.)
- **`Q(√2)` lift**: m=10 frame witness with entries `1/√2` lifts to exact
  `Q(√2)` coefficients and passes `PASS_EXACT` (only `Q(√2)` among the five
  fields passes; the other fields' rounded entries fail `frame_sum_equality`
  and `trace_rho_equals_one`).
- **Fake m=11**: m=10 witness + duplicated message gives nonzero cross
  residuals; numeric fails, rational lifts at D=4,12 fail
  `cross_zero_product_exact`, value-cluster lift fails the same check.
- **Symmetry ansatz**: m=7 line code `(i,2i)` with `1e-6` noise: 14 combined
  (message, vertex-automorphism) symmetries detected (pure vertex
  stabilizer 1), averaged + rational-clustered → `PASS_EXACT` on all exact
  checks.

## 5. Reproduction

From this directory:

```bash
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/make_baseline_m10.py
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/verify_povm_witness.py \
    outputs/baseline_m10/m10_beta_r2.json --json /tmp/w04_verify.json
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/package_witness.py \
    --witness outputs/baseline_m10/m10_beta_r2.json \
    --outdir outputs/packaged_m10_control \
    --claim-id w04-m10-control-beta-r2 --notes "W04 m=10 control"
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/package_witness.py \
    --audit outputs/packaged_m10_control/manifest.json
# lift experiments (may take a few minutes; LLL detection is pure Python):
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/run_lift_experiments.py
```

Running the shared verifier directly:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    checks/verify_lower_and_quantum.py \
    --manifest runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w04/outputs/packaged_m10_control/manifest.json \
    --json-out /tmp/w04_shared.json
```

## 6. Falsifiers / limitations

- **Falsifier of the m=11 lower-bound claim:** any m=11 witness passing
  `verify_povm_witness.py` with `PASS_EXACT` (or `.npz` `PASS_NUMERIC` plus an
  exact-rational/algebraic lift verified exactly).  None was found.
- **Falsifier of the verifier:** a valid witness the script rejects, or an
  invalid one it accepts; intentional bad fixtures (non-Hermitian, wrong
  sum, non-PSD, violated zero product, fake m=11) are rejected in the lift
  experiments; exact PSD certificates include the factorisation and can be
  independently rebuilt from the stated pivots/permutation.
- **Not claimed:** exclusion of m=11; any new upper bound; any
  entanglement-assisted code beyond the classical m=10 baseline.  The
  numerical lift thresholds are sufficient-condition theory plus empirical
  tests on m=10, not a theorem about m=11.

## 7. Closed-bucket avoidance

This work does not propose or revive any upper-bound engine or any closed
Bucket 1–37 item, `POD1C`, `T4-SHEARER-TC-1118`, or single-vertex `P3^d`
variance floor.  It is exclusively constructive/verification work on the
finite entanglement-assisted POVM problem (Pod 4 Lower) plus exact verifier
infrastructure; it makes no classical all-`d` spectral claim.
