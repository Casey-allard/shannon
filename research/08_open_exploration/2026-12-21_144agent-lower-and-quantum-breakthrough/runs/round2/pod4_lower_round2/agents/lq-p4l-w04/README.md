# W04 — Round-2 independent exact verification + rational/algebraic lift audit

**Agent:** `lq-p4l-w04` · **Pod:** `pod4_lower` · **Task:** R2-6 (`task-33`)
**Tree:** `tree-cf3b9aaf4be9b9c1`
**Round-2 write root:** `runs/round2/pod4_lower_round2/agents/lq-p4l-w04/`
**Round-1 material:** read-only (scripts re-used/adapted inside this dir).

## 0. Headline

1. **All Round-2 candidate arrays independently audited — 0 candidates ready
   for a `povm_code` manifest.** 38 unique `.npz` arrays (37 under Round-2
   `agents/*/outputs/` + lead's `gns_r16_correct`; SHA-256 deduplicated) were
   re-evaluated with a fresh standalone implementation
   (`scripts/independent_residuals.py`; no imports from any producer or
   `common/c7sq.py`).  **26 contain a usable PSD ensemble**; the remaining
   entries are raw-factor/empty-error records.  **None** has all residuals
   `< 1e-12`; hence **no `povm_m11_code` manifest was prepared**, and no
   `alpha*(C7⊠²)=11` claim is made.
   Output: `outputs/final_candidate_audit.json`.
2. **Best improved residuals** (orthogonality Frobenius max, independent
   implementation; 441 ordered confusable pairs):

   | rank r | best file | orthogonality Frobenius max | min eig rho / effects |
   |---:|---|---:|---|
   | 3 | `pilot_r3_pgd_eta_big_best.npz` | 1.95445e-4 | 0.333333 / 6.117e-4 |
   | 4 | `gns_r4_raw.npz` | 1.29757e-4 | 0.06736 / 1.375e-3 |
   | 5 | `pilot_r5_w05_eta_big_best.npz` | 4.50226e-5 | 0.07470 / 1.403e-3 |
   | 9 | `gns_r9_raw.npz` | 5.11840e-5 | 5.238e-4 / 1.069e-5 |
   | 10 | `w07_r10_s2.npz` (betas) | 3.63588e-4 | 0.08439 / −7.6e-18 |
   | 11 | `w07_r11_s2.npz` | 3.33417e-4 | 0.07598 / −9.0e-18 |
   | 12 | `w07_r12_s2.npz` | 2.34612e-4 | 0.07042 / −7.5e-18 |
   | 16 | `gns_r16.npz` (lead Gu) | **2.29078e-5** | 1.730e-4 / 3.530e-6 |
   | 25 | `gns_r25.npz` | 1.67262e-5 | ≈0 / ≈0 |
   | 36 | `gns_r36.npz` (W02) | **8.60061e-6** | ≈0 / −6.4e-19 |

   Full per-rank/per-file ledger: `outputs/final_candidate_audit.json`; raw
   independent rows `outputs/round2_audit/candidates_audit.json` plus
   `outputs/round2_audit/lead_gns_r16_audit.json`.
3. **Lead's two GNS r=16 candidates independently verified:**
   - `../lq-pod4-lower/outputs/gns_r16/gns_r16_candidate.npz` (upper-W08 Gu
     formula, normalized): cross (orthogonality) residual
     **2.2907783079561643e-5**, completeness 1.11e-16, min eig rho
     1.729882e-4, effects min eig 3.530372e-6, max Hermiticity dev 0 →
     **NOT_READY** (matches lead's 2.29078e-5).
   - `../lq-pod4-lower/outputs/gns_r16_correct/gns_r16_correct_candidate.npz`
     (lead's conjugated Gc): cross residual **3.263580081073688e-5**,
     completeness 5.55e-17, min eig rho 0.0188078, effects min eig
     2.580856e-6, max Hermiticity dev 0 → **NOT_READY** (matches lead's
     3.26358e-5).
   Both are PSD/Hermitian/trace-1/completeness-exact to ~1e-16, but the
   zero-product residual is ~2–3e-5, ~7 orders above the 1e-12 threshold.
4. **Cross-check between two independent implementations:**
   `scripts/verify_povm_witness.py` (adapted with Y-factor auto-detection:
   W07 `Y` is the **A-form factor** `A=YY^H`, sum A=I, `beta=rho^{1/2}A
   rho^{1/2}`; beta-factor Y is also auto-detected) agrees with
   `independent_residuals.py` to **0.0 absolute difference** on the top 10
   unique arrays (`outputs/round2_audit/verifier_crosscheck.json`, all
   `FAIL_NUMERIC`); W07 `Y` sum error to `I` is 2.9e-15.
5. **m=10 control packaged in Round-2 schema and passed shared Pod-6
   verifier**: `outputs/controls/packaged_m10_control/manifest.json`
   (`claim_type=povm_control`, m=10, rank=2) ran
   `checks/verify_lower_and_quantum.py`: **exit 0, `ok=true`,
   `status=checked_noncertificate`, `accepted=false`**, no failed checks;
   rho min eig 0.5, effects min eig 0, completeness 0, orthogonality 0,
   rho numeric rank 2.  (Shared schema quirks confirmed: `effects` is the
   beta ensemble summing to rho; `rank` must equal `dim(rho)` and numeric
   rank; graph `"C7 strong C7"`; sites `c7sq.VERT` order; data.sha256 of the
   npz bytes.)
6. **Rational/algebraic lift probe on the best improved candidates**
   (`scripts/lift_probe.py`, `outputs/lift/lift_probe_summary.json`):
   Gaussian-rational reconstruction via `Fraction.limit_denominator(D)` at
   `D=12, 60` gives entry errors `0.04/0.008` (r=36 candidates) — far above
   the uniqueness threshold `1/(2D²)` = `3.47e-3 / 1.39e-4`; the exact screen
   fails immediately at **`trace_rho_equals_one`** (or earlier
   Hermiticity/completeness; see summary).  Algebraic field detection (LLL
   relation fit, `D=24`, `tol=1e-9`) on sampled entries rejected every
   non-negligible entry in Q, Q(i), Q(√2) and Q(ρ).  A few generic real
   entries were flagged by Q(ζ7) only as **spurious dense approximations**
   with large coefficient heights (e.g. coefficients `5495/18, -7301/9,
   1160/9, 6928/9, -19817/18, 2798/9`, residual 1.65e-11): Q(ζ7) has Q-dim 6
   and is dense in C over Q, so unrestricted numerators fit any float to high
   precision.  Field membership from float64 is therefore only a heuristic;
   a genuine algebraic lift needs low-height coefficients and must pass the
   exact verifier.  Near-zero noise entries also accept as 0.
   **No exact lift succeeded.**  Float-only residuals are rejected: exact
   arithmetic has zero tolerance and rounding breaks exact trace/sum/zero
   product equations; an admitted m=11 witness would need exact Hermiticity,
   trace 1, PSD, completeness and zero products, or an exact A-form equivalent,
   over Q, Q(i), Q(√2), Q(ρ) or Q(ζ7) — verified exactly.

## 1. What was audited

- Scope: every `.npz` under
  `runs/round2/pod4_lower_round2/agents/*/outputs/` (excluding W04's own
  controls), deduplicated by SHA-256; plus lead's newly saved
  `gns_r16_correct`.  Round-1 near-candidates appear through the W08
  `outputs/start/` copies (`w05_r5_cplx`, `w07_r9..r12_s2`, `w02_r3_uniform`,
  `gns_r16`) and were audited there.
- Formats handled: `rho`+`betas` (beta ensemble), `rho`+`A` (A-form),
  `rho`+`Y` (auto: A-form factor with `sum A=I` as in W07, or beta factor),
  `rho`+`W`/`frames` (rank-one frames), `rho`+`effects` (auto beta vs A).
- Independent residual computations (per file): Hermiticity max abs for rho
  and all matrices; min eigenvalues of rho and all matrices; trace error;
  completeness max-abs residual (`sum_u beta = rho` or `sum_u A = I`);
  cross-message zero-product Frobenius/abs/trace max over all 441 ordered
  confusable pairs; A-form `A_i^u rho A_j^v` and derived-beta residual; frame
  consistency + masked Gram inner products; sha256, shapes/dtypes.
- Shared-schema readiness: Hermitian/PSD ≤1e-9, trace ≤1e-9, completeness
  ≤1e-9, orthogonality Frobenius <1e-12, Gram ≤1e-12.  `n_ready = 0`;
  `n_strict_all_residuals_lt_1e-12 = 0`.

## 2. Files (Round-2 dir)

### Scripts (`scripts/`)
| script | purpose |
|---|---|
| `independent_residuals.py` | standalone fresh-implementation residual audit (graph/constraints re-derived; betas/A/Y/frames/effects; no producer/common imports). |
| `verify_povm_witness.py` | adapted Round-1 independent verifier (numeric + exact Fraction/number-field + exact LDL^T PSD certificates + SHA-256 receipts; added Y-factor and `effects` auto-detection). |
| `audit_round2.py` | scans all agents' `outputs/`, dedupes SHA-256, runs independent audit + verifier cross-check; writes audit JSON/summary. |
| `package_witness.py` | shared Pod-6 `povm_code` schema packager/auditor (m=10 control packaging; would prepare `povm_m11_code` only for verified <1e-12 candidates). |
| `lift_toolkit.py` | rational reconstruction sweep, LLL algebraic field detection/lift, value-cluster/symmetry ansatz. |
| `lift_probe.py` | fast exact-screen rational/algebraic lift probe on best candidates (exact Hermiticity → trace → completeness → full exact verifier; field detection sample). |
| `make_baseline_m10.py` | Round-1 baseline generator (copied; baseline JSON/npz also copied to `outputs/baseline_m10/`). |

### Outputs (`outputs/`)
- `final_candidate_audit.json` — merged final audit ledger (38 unique arrays,
  per-rank best, GNS notes, ready list = []).
- `round2_audit/candidates_audit.json`, `audit_summary.json`,
  `verifier_crosscheck.json`, `lead_gns_r16_audit.json`, `audit_run.log`.
- `controls/packaged_m10_control/`: `arrays.npz`, `manifest.json`,
  `w04_verify.json`, `shared_verify.json`, `package_report.json`.
- `lift/lift_probe_summary.json`, `lift_probe.log`.
- `baseline_m10/`: exact rational m=10 calibration witnesses (beta r=1..6,
  A r=1..6, frames r=2,3) + numeric `.npz` copies.

## 3. Reproduction

```bash
cd runs/round2/pod4_lower_round2/agents/lq-p4l-w04
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/audit_round2.py --which round2
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/lift_probe.py
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/package_witness.py \
  --witness outputs/baseline_m10/m10_beta_r2.npz \
  --outdir outputs/controls/packaged_m10_control \
  --claim-id w04-r2-m10-control-beta-r2 --no-vectors
# shared verifier (from campaign root):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --manifest \
  runs/round2/pod4_lower_round2/agents/lq-p4l-w04/outputs/controls/packaged_m10_control/manifest.json
```

## 4. Falsifiers / limits / closed-bucket avoidance

- **Falsifier of readiness:** any m=11 ensemble passing the independent audit
  and `verify_povm_witness.py` with exact zero products (or float
  orthogonality <1e-12 and exact lift) would supersede the no-candidate
  result; then a `povm_m11_code` manifest would be prepared and the shared
  verifier invoked.
- **Falsifier of the audit:** a valid candidate mis-rejected or invalid
  candidate accepted by `independent_residuals.py` / `verify_povm_witness.py`.
- **Not claimed:** exclusion of m=11; any new upper bound; any exact lift of
  the near-candidates; anything beyond numeric near-feasibility.  The
  near-candidates remain controls/numerical evidence only.
- **Closed buckets:** no upper-bound engine or closed Bucket 1–37 spectral
  proposal, no `POD1C`, no `T4-SHEARER-TC-1118`, no single-vertex `P3^d`
  variance floor.  Work is confined to verification/lift audit of the finite
  entanglement-assisted POVM problem (Pod 4 Lower).
