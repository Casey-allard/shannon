# qd-p1-w10 — certificate packaging, verifier interface & w11 rejection audit

**Agent:** `qd-p1-w10` · **Pod:** Pod 1 (`pod1_quantum_upper`) · **Tree:** `tree-a7e8c2de89848c9d`
· **Shared task:** `task-35` · **Write scope:** only this agent directory.

## Bottom line (honest status)

- **No exclusion certificate exists for the m=11 K-lift in Pod-1 Round-1 outputs.**
  The tightened K-lift (4,957 full / 4,378 reduced vars, 22 realified PSD blocks,
  53 rank-27 equalities + 552 zero columns + sum-rule rows, 44 inequalities) is
  indicated **feasible near p ≈ 1/49** by the lead's SCS diagnostics
  (`p ≈ 0.020408`, primal/dual residuals ≈ 3e-5, min PSD eig ≈ −6e-5). SCS is
  diagnostic only; CLARABEL produced no decisive optimum/certificate. Hence
  `alpha*(C7⊠²) ≤ 10` is **not** proved by this pod and no `upper`/`exclusion`
  manifest is claimed.
- What is delivered: the **schema checklists**, a tested **packaging pipeline**
  (`build_pod1_manifest.py`), an independent deterministic **package verifier**
  (`verify_self.py`), an **honest audit of the prior w11 rejected manifest**, and
  an honest **diagnostic record package** for the actual Pod-1 reduced data.
- Format-level tests on a *synthetic toy* infeasible SDP pass 12/12
  (`outputs/format_test_report.json`): builder emits `npa_degree4` accepted by
  shared verifier v1.1.0 and `rational_farkas` accepted by Pod-6 verifier v1.0.1
  (both encodings). `verify_self.py --selftest` passes 11/11 (incl. 9 tamper
  cases). These toy tests verify the *interface*, not any C7 statement.

## Deliverables

| Path | Purpose |
|---|---|
| `README.md`, `submission.json` | this report + evidence contract |
| `scripts/build_pod1_manifest.py` | packager: `--bundle` (exact certificate bundle → `npa_degree4` + Pod-6 `rational_farkas` + hashes) and `--pod1-data` (actual Pod-1 lead data → honest diagnostic record) |
| `scripts/verify_self.py` | standalone deterministic verifier of built packages + `--selftest` tamper suite |
| `scripts/run_format_tests.py` | deterministic toy-bundle end-to-end format tests (ephemeral temp dir) |
| `scripts/audit_w11_rejected.py` | reruns shared verifier on prior w11 rejected manifest and explains each failure |
| `outputs/schema_checklist_npa_degree4.{json,md}` | field-by-field `npa_degree4` checklist, tolerances, check names, semantic gaps |
| `outputs/schema_checklist_rational_farkas.{json,md}` | Pod-6 `rational_farkas` v1.0.1 field checklist + how to encode the K-lift (two encodings) + what acceptance still needs |
| `outputs/w11_rejected_audit.json`, `W11_REJECTED_AUDIT.md`, `w11_rejected_verifier_report.json` | honest audit of the prior w11 rejection |
| `outputs/format_test_report.json` | 12/12 format tests (toy only) |
| `outputs/verify_self_selftest.json` | 11/11 verify_self selftest |
| `outputs/pod6_selftest_summary.json` | Pod-6 verifier selftest ok (v1.0.1, 47 cases, 729/729 PSD cross-check) |
| `outputs/pod1_diagnostic_package/` | diagnostic package of actual Pod-1 lead reduced/augmented data (see below) |
| `outputs/selftest_toy_bundle/bundle.json` | synthetic toy fixture input (NOT C7) |

## 1. `npa_degree4` manifest — key field rules (full detail in checklist)

Required: `manifest_kind="npa_degree4"`, non-empty `claim_id`, `claim_type` ∈
{upper,lower,diagnostic} (**only upper can be accepted**), `level=4` (all
present level aliases consistent int 4), non-empty `definition`, `solver`
names exactly `["CLARABEL"]` via `solver.clarabel_only` and no SCS flags,
`solver.status` ∈ {optimal, optimal_inaccurate, solved}, `objectives` finite
primal/dual agreeing within `1e-6·max(1,|p|,|d|)`, non-empty `residuals` all
numeric leaves in `[0,1e-6]` with a `primal`-token and a `dual`-token key,
non-empty `psd_min_eigenvalues` all `≥ −1e-7`, and for `upper` a `dual_receipt`
with `threshold`, `margin = threshold − dual ≥ 1e-6`, and at least one
hash-bound PSD matrix (or non-empty eigenvalue list). Tolerances:
gap/residual `1e-6`, PSD/eigmin `1e-7`, Hermitian deviation `1e-9`, eig match
`1e-6`, min margin `1e-6`. Strict JSON: no duplicate keys/NaN/Inf/bool-as-number.

Verifier gaps: it does not bind matrices to the SDP affine data, does not know
the model is C7⊠², and `margin = 11 − dual ≥ 1e-6` passes for a p-scale dual
(~1/49) without implying α* ≤ 10. A genuine exclusion needs `claimed_bound ≤ 10`
plus the exact certificate/audit.

## 2. `rational_farkas` manifest — Pod-6 verifier v1.0.1 (checklist in outputs)

Top-level `manifest_kind="rational_farkas"`, `claim_id`, `claim_type`,
`system` (inline or `{path,sha256}`), `certificate`, `reconstruction` (`map`,
`reduced_y`, and canonical `system_sha256` / `blocks_sha256` /
`equations_sha256`). Rationals are ints or `p/q` strings only. System =
`sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k` over rational symmetric PSD
blocks (dense or `{"sparse":[[i,j,rational],…]}`) and free scalars.
Certificate kinds: `infeasibility_farkas` (accepted as `exclusion_certificate`
iff every `S_b = Σ y_k C_{b,k}` is exactly PSD, every free-variable
stationarity sum is 0, and `Σ y_k rhs_k < 0`) or `feasibility_primal`
(`feasibility_certificate`; explicit PSD blocks satisfying every equation —
not an exclusion by itself).

Two ways to encode the K-lift SDP are documented in the checklist:
- **A — native `infeasibility_farkas`**: blocks `X_k = S_k(x)` + 1×1 inequality
  slacks, free variables `x_i`, per-entry linking equations. Directly accepted
  as exclusion; but `free_variables[*].coeffs` are dense length-L arrays, so
  the m=11 model (n≈4,957, L≈19,593) is ~97M rationals in JSON — not practical
  without a sparse encoding from Pod 6.
- **B — compact `feasibility_primal` over the dual system**: blocks `Z_k` + 1×1
  `z_j`, free variables `y_r`, L = n+1 stationarity+normalisation equations.
  A feasible point is exactly a dual-feasible Farkas witness with `D = −rhs[−1]`;
  for `c=0`, `rhs[−1] > 0` proves the SDP infeasible. Sparse/practical, but
  Pod 6 returns `claim_type: feasibility_certificate` — the exclusion semantics
  must be stated and audited. (Our toy tests verify both encodings are accepted.)

What Pod-6 acceptance still needs for a real exclusion: exact rational
`(y,z,Z_k)` in **plain symmetric rational coordinates** (CLARABEL's svec dual
gives `Z_ij = z_ij/√2`; rationalisation + exact stationarity correction/PSD
repair is required), exact stationarity zero, exact PSD slacks, `z ≥ 0`,
`D < 0` (or `D ≤ 0` for a p-scale objective), and an audited reconstruction
binding the system to the full degree-4 clique-localizer/NPA model.

## 3. Builder (`scripts/build_pod1_manifest.py`)

```
# exact certificate bundle -> package
python3 -B -W error scripts/build_pod1_manifest.py \
    --bundle outputs/selftest_toy_bundle/bundle.json --out OUTDIR --mode auto
# actual Pod-1 lead reduced data -> honest diagnostic record
python3 -B -W error scripts/build_pod1_manifest.py --pod1-data \
    --out outputs/pod1_diagnostic_package --bits 24 --skip-pod6-verify
```

Bundle schema `pod1-quantum-upper-bundle/1`: `status` ∈
{certificate, diagnostic_only, format_fixture_synthetic}; `claim`
(`claim_id`, `threshold`, `claimed_bound`, `exclusion_rule` ∈
{farkas_infeasible, dual_bound_le_zero, dual_bound_le_claimed_bound, none});
`sdp` (plain symmetric rational `psd_blocks` with `S0`/`S` or
`S_coeffs_sparse`; `equalities`/`inequalities` dense or sparse; `objective_c`);
`certificate` (`kind: dual_farkas`, `y`, `z`, `Z_blocks`);
`reconstruction`; `solver_receipt`; optional `primal_point`, `residuals`.

Honesty guard: `claim_type: upper` is written only if the exact Fraction
stationarity/PSD/objective check passes, the exclusion rule holds, the solver
receipt is decisive, and the manifest accepted by shared verifier v1.1.0.
Otherwise it is downgraded to `diagnostic`; `--mode require-upper` exits 2.
For homogeneous Farkas (`c=0`, `D<0`) the ray is scaled by `2^−k` so
`|D_scaled| ≤ 1e-8`, making `objectives = {primal: 0.0, dual: D_scaled}` pass
the shared arithmetic checks; unscaled D, scale and exact identity are kept in
`dual_certificate.json` / `exact_check_report.json`. A valid exact bundle
emits: `submission.json`, `rational_farkas_manifest.json`, `pod6_system.json`,
`dual_certificate.json`, `reduced_sdp.json`, `reconstruction_map.json`,
`exact_check_report.json`, `matrices/*.npy`, `npa_manifest_check.json`,
`pod6_verifier_report.json`, `build_report.json`, `SHA256SUMS.json`.

## 4. `scripts/verify_self.py`

Standalone (no imports from the builder): verifies SHA-256 manifest
completeness, full `npa_degree4` replica, dual `.npy` hashes/shape/symmetry/PSD,
exact rational stationarity/PSD/D/exclusion-rule, consistency between exact
certificate and manifest numbers, Pod-6 manifest hashes/certificate
consistency, reconstruction binding; handles diagnostic packages too.

```
python3 -B -W error scripts/verify_self.py --package PKG_DIR
python3 -B -W error scripts/verify_self.py --selftest     # 11/11
```

## 5. Prior w11 rejected manifest — why it fails (honest audit)

`scripts/audit_w11_rejected.py` reruns shared verifier v1.1.0 on the prior
read-only `lq-p4u-w11/outputs/rejected_npa_degree4_w02_X_m11.json`:
`ok=false`, `accepted=false`, status `rejected`, **4 failed checks**:

| failed check | exact reason |
|---|---|
| `solver.status_decisive` | CLARABEL status `NumericalError` (12 iters, 76 s), not in {optimal, optimal_inaccurate, solved} |
| `objectives.primal_dual_agreement` | primal −2.8067e−5 vs dual −0.015168, gap 0.01514 > 1e−6; both are p-scale, not α* |
| `residuals.bounded` | dual stationarity 0.4075, primal inequality violation 1.379e−5, primal PSD violation 35.369 all > 1e−6 (only equality residual 3.55e−8 passes) |
| `psd.min_eigenvalues_bounded` | primal_min_block −35.369 < −1e−7 (dual +0.00311 alone is not enough) |

Deeper (not enforced by the shared verifier): eigenvalue list only (no
hash-bound matrices/PSD proof); margin `11 − (−0.015) = 11.015` is bookkeeping,
not an α* bound; no `claimed_bound ≤ 10`; no rational Farkas package; primal is
not feasible so no strong duality. The artifact honestly labels itself
REJECTED; the rejection is correct and the prior pod did not overclaim.

## 6. Actual Pod-1 data → diagnostic package (honest, not a certificate)

`outputs/pod1_diagnostic_package/` (from lead `qd-pod1/outputs`: `Ared.npz`,
`bord.npy`, `qred.npy`, `row_split.npz`, `reduction_map.npz`,
`reduction_summary.json`, `A_aug_dense_int.npy`):

- `pod6_system_reduced.json` (11.7 MB, canonical system sha256
  `6c6d36b7…cdcc92`): Pod-6-format **dual-feasibility system template** built
  from the 4,378-variable reduced model (22 PSD dual blocks + 44 1×1
  inequality blocks; 53 free y variables; L = 4,379 stationarity+normalisation
  equations). Float64 source coefficients are rounded to dyadic rationals at
  24 bits — this is a **diagnostic template**, not an exact proof object.
- `rational_farkas_diagnostic_manifest.json`: `claim_type: diagnostic`,
  `certificate.kind: infeasibility_farkas` with the **zero multiplier** (map=0,
  reduced_y=0). It is deliberately not a certificate; Pod 6 would report
  `farkas.dual_objective_negative` false (D = 0, not < 0).
- `reconstruction_map.json`: n_full=4,957, n_reduced=4,378, free/pivot/zero
  columns, T (nnz 5,346), row/svec convention (upper triangle column-major,
  off-diagonal ×√2), block labels/sizes, source file hashes, SCS probe summary.
- `diagnostic_record.json`: summary, SCS probe evidence (please read from
  lead's JSON: `p ≈ 0.0204078`, `min_psd_eig ≈ −6.03e-5`, residuals ≈ 3e-5),
  honest status "DIAGNOSTIC ONLY - NO EXCLUSION CERTIFICATE EXISTS FOR THE
  K-LIFT".
- `verify_self.py --package outputs/pod1_diagnostic_package` →
  `ok: true, status: diagnostic_record_consistent` (hashes + structure +
  honest diagnostic status). The Pod-6 verifier run on this 11.7 MB template
  was **skipped** at wrap-up (`pod6_diagnostic_verifier_report.json` says
  skipped): its parser materialises every sparse `C_{b,k}` as a dense matrix
  for 22×4,379 matrices, which is slow; this is itself an interface finding
  for Pod 6.

## 7. Interface findings for lead / Pod 6 / root

1. Shared `npa_degree4` requires CLARABEL status ∈ {optimal,
   optimal_inaccurate, solved}; a natural `PrimalInfeasible` ray status is
   rejected. For an infeasibility proof, report the bounded/normalised dual
   SDP solved to optimality, or agree the status convention with Pod 6/root.
2. Pod-6 `infeasibility_farkas` needs plain symmetric rational matrices; a
   CLARABEL svec dual has `1/√2` off-diagonals → exact rationalisation +
   stationarity/PSD repair is the hard step. Also `free_variables[*].coeffs`
   are dense length-L arrays (~97M rationals at full K-lift size); either add
   sparse coeff encoding or use the dual-feasibility `feasibility_primal`
   encoding (with exclusion semantics documented/audited).
3. Current Pod-6 sparse matrix parser densifies each `C_{b,k}`: a 4,379-row
   22-block system is slow to verify; a truly sparse reader would help.
4. `npa_degree4`'s `threshold`/`margin` check is not a mathematical bound —
   always attach `claimed_bound ≤ 10` and the exact certificate.

## 8. Reproduce (pinned env)

```bash
export CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w10
$PY -B -W error scripts/run_format_tests.py            # 12/12 toy format tests (~10 s)
$PY -B -W error scripts/verify_self.py --selftest      # 11/11 (~10 s)
$PY -B -W error scripts/audit_w11_rejected.py          # w11 audit (~1 s)
$PY -B -W error scripts/build_pod1_manifest.py --pod1-data \
    --out outputs/pod1_diagnostic_package --bits 24 --skip-pod6-verify   # ~13 s
$PY -B -W error scripts/verify_self.py --package outputs/pod1_diagnostic_package
```

No git, no installs, no protected/old paths modified; no `__pycache__`/`.pyc`
(or run with `-B`); temp fixtures live in system temp dirs and are removed.
