# w20 — Synthetic CLARABEL degree-4-style receipt fixtures

Agent: `lq-pod6/lq-p6-w20` (Pod 6, independent verifier workstream).
All files here are self-contained and written only under this directory.

## Scope / honesty

These are **synthetic verifier self-test fixtures**. They exercise the machinery
that a Pod-4 quantum upper-bound receipt needs:

- a `CLARABEL`-only solve label (SCS-only is rejected);
- explicit primal PSD blocks and dual PSD slack blocks with reported minimum
  eigenvalues;
- primal equality residuals, dual consistency residuals, primal/dual objectives,
  duality gap, and reported-value integrity;
- canonical SHA-256 hashes of the stored arrays.

The toy problem is a 3-block correlation SDP with a hand-known optimum of 18
(one 4×4 "moment" block and two "localizer" blocks of sizes 3 and 2). It is
**not** an NPA computation and **must never be cited** as evidence for
`alpha*(C7^2) <= 10`, `alpha*(C7^2) == 11`, or any `Theta(C7)` bound. The
manifest carries `synthetic: true` and `claim_scope` stating this.

## Files

| File | Role |
|---|---|
| `build_fixtures.py` | Solves the toy SDP with CVXPY + CLARABEL; extracts primal blocks, dual multipliers `y`, dual slack blocks `S`; recomputes objectives/residuals/min eigenvalues; writes the good manifest and all bad variants. |
| `check_receipt.py` | **Independent** checker (shares no code with the builder; reads only the manifest JSON). Recomputes every objective, matrix relation, eigenvalue, residual, and hash. CLI exit 0 = ACCEPT, 1 = REJECT; `--json` emits a structured verdict. |
| `selftest.py` | Deterministic test runner: runs the checker in a clean subprocess on every fixture, asserts expected accept/reject and expected reason codes, verifies the good fixture's objective equals the analytic optimum 18, and adds a hash-tamper test. |
| `fixtures/good_manifest.json` | Positive fixture: CLARABEL optimal receipt, value 18. |
| `fixtures/bad_scs_only.json` | Negative: solver label is SCS (`solver_not_clarabel`). |
| `fixtures/bad_sign_flipped_dual.json` | Negative: stored `S_k` negated (`dual_not_psd`, `dual_consistency_residual_too_large`). |
| `fixtures/bad_non_psd_certificate.json` | Negative: consistent dual with `min eig = -1/2`, same dual objective/gap (`dual_not_psd`). |
| `fixtures/bad_objective_mismatch.json` | Negative: reported dual objective and claimed bound inflated by +0.25 (`reported_dual_objective_mismatch`, `claimed_bound_mismatch`). |
| `fixtures/bad_residual_too_large.json` | Negative: primal equality residual 1e-3 (`primal_affine_residual_too_large`, `duality_gap_too_large`). |
| `fixtures/index.json` | Expected outcome and expected reason codes for every fixture. |
| `results/build_report.json` | Raw solver run details, CVXPY equality duals, analytic optimal-pair cross-check, file hashes. |
| `results/selftest_report.json` | Captured pass/fail evidence for every fixture. |
| `RECEIPT_REQUIREMENTS.md` | Exact acceptance requirements for a valid dual-eigenvalue / solver receipt, including how the toy schema generalizes to Pod-4 NPA manifests. |
| `submission.json` | Evidence-contract submission record. |

## Toy SDP

Blocks and objective data `C_k`:

```text
moment_matrix        4x4   C = [[1.5,.5,0,0],[.5,1.5,0,0],[0,0,1.5,.5],[0,0,.5,1.5]]
localizing_matrix_0  3x3   C = I + J/3          (diag 4/3, off-diag 1/3)
localizing_matrix_1  2x2   C = [[1.5,.5],[.5,1.5]]
```

Primal (maximize): `sum_k <C_k, X_k>` over symmetric PSD `X_k` with every
diagonal entry fixed to 1 (9 equality constraints). Dual: `min b^T y` over
`y in R^9` subject to `S_k = sum_i y_i A_{i,k} - C_k >= 0` for each block.

Exact optimal pair (value **18**):

```text
X*_M = blockdiag(J2, J2),  X*_L0 = J3,  X*_L1 = J2,   y* = 2 * ones(9)
S*_M = blockdiag([[.5,-.5],[-.5,.5]], [[.5,-.5],[-.5,.5]])
S*_L0 = I - J/3,           S*_L1 = [[.5,-.5],[-.5,.5]]
Tr(S*_k X*_k) = 0, min eig(S*) = 0.
```

CLARABEL agrees: primal `17.999999999443006`, dual `17.99999999932669`,
`|gap| = 1.163e-10`, primal affine residual `2.22e-16`, dual consistency
residual `0.0`, primal min eig `+5.73e-11`, dual min eig `-1.27e-10`.

## Reproduction commands

Run from this directory (`.../agents/lq-p6-w20`), with the locked environment:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_fixtures.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error selftest.py

# single-fixture CLI examples (exit code 0 = ACCEPT, 1 = REJECT)
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  check_receipt.py fixtures/good_manifest.json --json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  check_receipt.py fixtures/bad_non_psd_certificate.json --json
```

## Observed selftest evidence (2026-12-21 UTC)

All 7 checks in `results/selftest_report.json` pass:

| Fixture | Expected | Checker result | Reason codes |
|---|---|---|---|
| `good_manifest.json` | ACCEPT (rc 0) | ACCEPT, rc 0; obj 18 to <1e-6 | — |
| `bad_scs_only.json` | REJECT | REJECT, rc 1 | `solver_not_clarabel` |
| `bad_sign_flipped_dual.json` | REJECT | REJECT, rc 1 | `dual_consistency_residual_too_large`, `dual_not_psd` |
| `bad_non_psd_certificate.json` | REJECT | REJECT, rc 1 | `dual_not_psd` |
| `bad_objective_mismatch.json` | REJECT | REJECT, rc 1 | `claimed_bound_mismatch`, `reported_dual_objective_mismatch` |
| `bad_residual_too_large.json` | REJECT | REJECT, rc 1 | `duality_gap_too_large`, `primal_affine_residual_too_large` |
| hash tamper (temp copy) | REJECT | REJECT, rc 1 | includes `hash_mismatch` |

## Notes for the lead / final verifier

`check_receipt.py::check_manifest` is the reference acceptance logic. To fold
it into `checks/verify_lower_and_quantum.py`:

1. Keep the reason codes and the fixed thresholds in
   `RECEIPT_REQUIREMENTS.md` §6 (the manifest's
   `acceptance_tolerances_reference` is informational and must not be trusted).
2. For real Pod-4 manifests, generalize the two toy shortcuts:
   - replace the `diagonal` constraint kind with explicit symmetric `A_i`
     matrices (or a documented sparse basis) per block;
   - allow array references (`arrays.npz` + shape/dtype/sha256) instead of
     inline JSON lists.
   The acceptance equations are unchanged: `S_k = sum_i y_i A_{i,k} - C_k`,
   PSD checks on every primal and dual block, equality residual, duality gap,
   and solver provenance.
3. Keep the synthetic fixtures in the verifier's self-test suite so acceptance
   and rejection paths stay covered. Never mix them into Pod-4 evidence lists.
4. For an `alpha* <= 10` **exclusion** receipt the primal-feasibility branch is
   different from this optimal-value fixture: an infeasible moment SDP needs a
   strictly positive dual/Farkas margin (see `RECEIPT_REQUIREMENTS.md` §7).

## Cleanliness

No `__pycache__`, `.pyc`, compiled binaries, or scratch files are created:
Python is always run with `-B`/`PYTHONDONTWRITEBYTECODE=1`, and the only
temporary directory is created under `results/` and removed by `selftest.py`.
