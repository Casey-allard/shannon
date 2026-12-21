# `r2_p6_w22` — Automated Gate v8 Sweep Runner for `runs/round2_agy/`

**Pod:** `pod6_redteam`  
**Status:** `numerical` (verification infrastructure, not a mathematical bound or candidate)  
**`is_candidate`:** `false` | **`gate_passed`:** `false`

## Deliverable

[script.py](script.py) is a standalone Python 3.15 Gate v8 sweep runner strictly scoped to `runs/round2_agy/`:

- **Hard scope enforcement:** Resolves `--scan-root` and raises `ScopeViolationError` (exit `2`) for `runs/round1/`, `runs/round2/`, any path inside them, or any path outside `runs/round2_agy/`.
- **Symlink containment:** Walks with `os.walk(..., followlinks=False)` and skips/records any symlinked directory or `manifest.json` resolving outside `runs/round2_agy/` (never follows symlinks into `runs/round1/` or `runs/round2/`).
- **Pinned Gate v8 execution:** Probes `/opt/homebrew/opt/python@3.15/bin/python3` (`3.15.0`) and runs `checks/verify_candidate.py` (`2026-12-20-v8`) fresh with `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1`, capturing stdout JSON without writing inside scanned candidate directories.
- **Pod isolation by default:** Does **not** read other pods' `gate_result.json`, `output.json`, `submission.json`, or `README.md`. Final sync reconciliation can opt into `--compare-existing` explicitly.
- **No arbitrary limits:** Sweeps every discovered `manifest.json` under `runs/round2_agy/`.

## Usage

```bash
# Self-test (scope guards, symlink escape blocking, synthetic Gate v8 pass/AST/error)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w22/script.py --selftest

# Live sweep of runs/round2_agy/ -> writes output.json in this directory
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w22/script.py

# Optional flags: --dry-run, --compare-existing, --full-results, --timeout <sec>, --json-out <path>, --no-write
```

## Exact Verification Status

- **Proved:** None (this is software infrastructure, not a theorem).
- **Exact (deterministic harness checks):**
  - `script.py --selftest` ([selftest.json](selftest.json)): **12/12 passed** (`reject_round1`, `reject_round2`, `reject_round1_sub`, `reject_tournament_root`, `gate_version_is_v8`, `python_is_3_15`, `discovered_exactly_3_contained_manifests`, `skipped_outside_symlinks_caught`, `synthetic_pass_passed_gate_v8`, `synthetic_hardcoded_rejected_by_ast`, `synthetic_malformed_recorded_as_error`, `summary_counts_consistent`).
  - CLI scope rejections verified (exit non-zero with `ScopeViolationError`) on both `runs/round1` and `runs/round2`.
- **Numerical (live Gate v8 sweep snapshot at `2026-12-21T06:11:22.004690+00:00`, [output.json](output.json)):**
  - Environment: Python `3.15.0` (`/opt/homebrew/opt/python@3.15/bin/python3.15`), Gate `2026-12-20-v8`, `total_wall_seconds = 5.479392`.
  - Discovered `3` manifests (`0` skipped outside symlinks, `0` errors, `0` AST hardcoding flags, `0` solver-receipt failures): **`0` passed, `3` failed**.
  - `pod1_transplant/subteams/g2_asymmetric_cones/r2_p1g2_w1/manifest.json` (`R2-P1G2-W1-HADAMARD-ALPHA-140-CONE`, `species2`): `50/56` passed, `gate_exit_code = 2`, `solver_receipt_status.all_passed = true` (`1/1`), `2.288034s` (`evaluator = 2.138763s`). Failed: `gate1.submultiplicative.C7_sq`, `gate1.submultiplicative.C9_sq`, `gate1.submultiplicative.C7_x_Cbar7`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7`, `complement_duality.C9_Cbar9`.
  - `pod3_globald/r2_p3_w20/manifest.json` (`R2-P3-W20-INT-M-EDGE-SHELL-GIBBS-KL`, `species1`): `25/26` passed, `gate_exit_code = 2`, `1.770876s` (`evaluator = 1.633613s`). Failed: `species1.c5_null_separation`.
  - `pod3_globald/r2_p3_w21/manifest.json` (`R2-P3-W21-S3-GIBBS-KL`, `species1`): `25/26` passed, `gate_exit_code = 2`, `1.417273s` (`evaluator = 1.310554s`). Failed: `species1.c5_null_separation`.
- **Killed:** None by this harness itself; note that other Round-2 pods running in parallel will add more manifests after this snapshot, so `p6_r2_lead` should re-run `script.py` during `SYNC_02_AGY` consolidation.
