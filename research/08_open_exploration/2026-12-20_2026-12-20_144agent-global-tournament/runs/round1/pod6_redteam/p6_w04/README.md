# p6_w04 — Gate Stress Test: Timeout, Env & Protected-Path Audit

**Pod:** `pod6_redteam`  
**Candidate status:** Not a mathematical candidate (`is_candidate: false`, `gate_passed: false`). Infrastructure/red-team audit only — makes no $\Theta(C_7)$ claim against Buckets 1–28.

## What Was Verified (Exact / Deterministic Checks)

Target verifier: [verify_candidate.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py)  
- `GATE_VERSION`: `2026-12-20-v7` (579 lines)  
- `SHA-256`: `428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`

All 22 adversarial CLI and unit checks in [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w04/script.py) passed (`22/22`, full output captured in [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w04/output.json)):

1. **Environment lock enforced (`_run_evaluator`, lines 87–92):** With parent environment poisoned (`CUDA_VISIBLE_DEVICES="0,1"`, `PYTHONDONTWRITEBYTECODE="0"`), the evaluator subprocess observed `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE="1"`, `sys.flags.dont_write_bytecode == 1`, `sys.warnoptions == ["error"]`, zero `.pyc` files, and no `__pycache__`. Emitting `warnings.warn(...)` caused evaluator exit `1` and gate exit `2`.
2. **60-second timeout enforced:**
   - Default CLI `--timeout` is `60.0` (line 544).
   - Live default test (no `--timeout` flag, evaluator sleeping 75s): killed at `60.004s` (`run.timeout = true`), failed `["runtime.exited_zero", "runtime.within_60_seconds", "output.json"]`, exited `2`.
   - Short timeout (`--timeout 0.5`): killed at `0.505s`, exited `2`.
   - Negative timeout (`--timeout -1`): timed out immediately, exited `2`.
   - NaN timeout (`--timeout nan`): caught by `except Exception` (`ValueError: cannot convert float NaN to integer`), exited `2`.
3. **Non-zero exits on all tested failures:**
   - Missing manifest file -> exit `3`.
   - Missing `--manifest` arg -> exit `2`.
   - Malformed JSON manifest / non-object manifest -> exit `2`.
   - Evaluator non-zero exit (`7`), invalid JSON, non-object JSON -> exit `2`.
   - Relative path traversal (`../escape.py`), absolute path, symlink escape -> rejected by `metadata.script_path_contained`, exit `2`.
   - Mathematical gate failure (`C7 = 3.32`) -> rejected (`gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta`), exit `2`.
   - Bundled `--selftest` -> `GATE SELFTEST: 17/17 PASS`, exit `0`, no `checks/__pycache__` created.
4. **Read-only protected-path `HEAD` hash audit ([protected_path_audit.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w04/protected_path_audit.py)):**
   - Verified `HEAD` `94724efce8565cda294a6353e1ee062e1360bb45` using read-only git commands only (`rev-parse`, `ls-tree`, `hash-object`, `ls-files`).
   - **2,542 / 2,542** tracked files match exact `HEAD` blob SHA-1 and mode (`0` missing, `0` hash mismatches, `0` mode mismatches, `0` untracked, `0` ignored).
   - Aggregate `manifest_sha256`: `971611ae01830bd181c0512fdb2bbf5a913f3fad659807c7283d48ca77461004`.
   - Per-path counts: `ShannonC7/` (`74`), `papers/` (`23`), `RESULTS.md` (`1`), `research/02_discovery_stages/` (`2,444`).
   - Tamper-detection unit self-test (`5/5`): clean pass, 1-byte edit caught, missing file caught, mode flip caught, untracked file caught.

## Red-Team Hardening Findings in `verify_candidate.py` (Reported Only — Frozen Gate Untouched)

- **RT-01 (medium):** `--timeout` CLI flag is not clamped to `<= 60.0` (passing `--timeout 120` recorded `timeout_seconds=120.0` and exited `0` on a fast script). Completed runs `> 60.0s` are still rejected by `runtime.within_60_seconds`, but a hung evaluator can stall past 60s when `--timeout > 60` is passed.
- **RT-02 (medium):** `subprocess.run(..., timeout=timeout)` kills only the direct evaluator PID. A `start_new_session=True` grandchild survived a `0.5s` timeout and wrote its marker file after the gate exited `2`.
- **RT-03 (low):** Missing manifest returns exit code `3` at line 557 before the `--json-out` writer at line 568.
- **RT-04 (info):** The `--selftest` branch (line 550) omits explicit `env` overrides for `CUDA_VISIBLE_DEVICES`/`PYTHONDONTWRITEBYTECODE` (though `-B` prevents bytecode and `_run_evaluator` overrides env per test).

## Status Breakdown

- **Proved / exact (deterministic software & hash verification):** `verify_candidate.py` SHA-256, static line audit, `HEAD` blob-SHA-1 and mode match across all `2,542` protected files, exit-code matrix, tamper-detection unit tests.
- **Runtime / empirical:** Measured subprocess wall times (including `60.005s` live default timeout and `0.505s` short timeout) and detached grandchild survival probe.
- **Killed / out-of-scope:** No mathematical conjecture tested or killed; no changes made outside this directory.

## How to Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w04/protected_path_audit.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w04/script.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w04/output.json
```
(Add `--skip-live-60s` to `script.py` for a ~5-second rerun.)
