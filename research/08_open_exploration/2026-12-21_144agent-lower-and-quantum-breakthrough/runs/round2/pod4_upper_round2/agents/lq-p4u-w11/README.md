# lq-p4u-w11 — Round-2 receipt red team + `npa_degree4` manifest builder

**Agent:** `lq-p4u-w11` · **Pod:** `pod4_upper_r2` · **Seat:** 11
**Order:** R2-5 (shared `task-32`), tree `tree-cf3b9aaf4be9b9c1`.
**Status:** audit complete 2026-12-20 23:25 EST — **no valid certificate**.

## Result

No valid degree-4 CLARABEL certificate exists in the Round-2 Upper outputs at
cutoff. `alpha*(C7⊠²) ≤ 10` is not proved and `alpha*(C7⊠²) ∈ {10,11}` remains
open. No SCS was used by R2 solvers.

- w02 saved full CLARABEL `x/z/s` arrays for mode X m=11/m=10 and mode E m=11.
  I independently rebuilt mode X m=11 from w02's scripts and recomputed all
  primal block eigenvalues, dual block eigenvalues, residuals, dual
  objective and stationarity; array SHA-256 digests match. **All saved runs
  are infeasible/non-optimal:** mode-X m=11 statuses are `NumericalError`
  (primal min block eig **−35.3694**, **−26.2397**) and `AlmostSolved` with
  primal min eig **−0.1761**; mode-E m=11 `NumericalError` with min eig
  −0.1776/−0.0439.
- w06 full 4,957-variable K-lift direct CLARABEL: both m=10 and m=11 terminate
  `MaxTime` after 1 iteration (~577 s / ~589 s): primal min PSD eig
  **−1.9462 / −1.9542**, dual min PSD eig **−15.63 / −16.52**, stationarity
  203.7 / 203.5. Saved x/z arrays + exported exact sparse model with SHA-256
  manifest, but no certificate.
- w05 full K m=10 built (4,957 vars, 22 blocks, 53 eq / 44 ineq, 187 s); its
  solve was still running with no saved point at cutoff. Lead K m=11 build
  also had no solver result at cutoff.
- A complete `npa_degree4` manifest was built from the best saved point
  (w02 mode-X m=11 `maxp_default`) as a rejection fixture and sent to Pod 6's
  shared verifier: **rejected** (`accepted: false`, `ok: false`; failed
  `solver.status_decisive`, `objectives.primal_dual_agreement`,
  `residuals.bounded`, `psd.min_eigenvalues_bounded`).

Full details, per-run numbers and blockers: [AUDIT_R2.md](AUDIT_R2.md).

## Deliverables

| File | Purpose |
| :--- | :--- |
| [AUDIT_R2.md](AUDIT_R2.md) | Round-2 red-team report: recomputed receipts, rejected manifest, blockers |
| [submission.json](submission.json) | Evidence contract (pod `pod4_upper_r2`, seat 11) |
| [receipt_checker.py](receipt_checker.py) | copied Round-1 checker (`sdp_receipt_v1` + `npa_degree4` evaluator/auditor) |
| [selftest_receipt_checker.py](selftest_receipt_checker.py) | 7/7 selftests PASS (`outputs/selftest_run.txt`) |
| [scripts/monitor_r2.py](scripts/monitor_r2.py) | read-only R2 + Round-1 file/solution monitor |
| [scripts/recheck_w02.py](scripts/recheck_w02.py) | independent rebuild/re-evaluation of w02 mode-X m=11 arrays |
| [scripts/build_rejected_manifest.py](scripts/build_rejected_manifest.py) | build rejected `npa_degree4` manifest + run Pod-6 verifier |
| [outputs/monitor_r2.json](outputs/monitor_r2.json) | final inventory/solution detector snapshot (`monitor_r2.log`) |
| [outputs/w02_X_m11_independent_recheck.json](outputs/w02_X_m11_independent_recheck.json) | recomputed hashes, primal/dual residuals, block eigenvalues (`w02_recheck.log`) |
| [outputs/rejected_npa_degree4_w02_X_m11.json](outputs/rejected_npa_degree4_w02_X_m11.json) | complete manifest from best saved CLARABEL point (explicitly REJECTED fixture) |
| [outputs/pod6_verifier_on_rejected_w02_manifest.json](outputs/pod6_verifier_on_rejected_w02_manifest.json) | Pod-6 shared verifier raw output: rejected |

## Reproduce (locked environment)

Run from this directory:

```bash
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

$PY -B -W error selftest_receipt_checker.py                  # 7/7 PASS, fast
$PY -B -W error scripts/monitor_r2.py                        # read-only scan, fast
$PY -B -W error scripts/recheck_w02.py                       # rebuilds mode-X m=11 (~170 s)
$PY -B -W error scripts/build_rejected_manifest.py           # builds manifest + Pod-6 verifier, fast
```

Notes:
- `monitor_r2.py` reads only R2 upper dirs (and frozen R1 w02/w05/w06 for
  provenance); it never writes outside `outputs/`.
- `recheck_w02.py` imports w02's scripts read-only and writes only to this
  dir's `outputs/`.
- The rejected manifest is **not** a claim of `alpha* ≤ 10`; it demonstrates
  why the saved CLARABEL point does not certify anything. The Pod-6 verifier
  rejects it. No accepted `npa_degree4` manifest exists in the upper half.
