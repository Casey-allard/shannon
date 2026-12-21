# `r2_p6_w23` — Unified Round-2 AGY Sync Aggregator

Standalone, pure-stdlib Python 3.15 aggregator built for `p6_r2_lead` to compile `SYNC_02_AGY.{md,json}` and `MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md` strictly from `runs/round2_agy/`.

## Status Separation
- **Proved (Lean / written):** None. This is Round-2 sync infrastructure, not a $\Theta(C_7)$ upper-bound candidate (`is_candidate: false`, `gate_passed: false`).
- **Exact / deterministic software verification (`output.json`):** `31/31` synthetic dry-run checks passed under `/opt/homebrew/opt/python@3.15/bin/python3.15 -B -W error` (zero warnings, zero sibling-pod reads).
- **Numerical:** None.
- **Killed / excluded:** Enforces Buckets 1–37 (from `checks/exclusion_buckets.json` and `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §8), the 5 auto-rejected families, the 3 new Round-2 exclusions (`EXCLUSION_1_POD1C_GLOBAL`, `EXCLUSION_2_SHEARER_TC_1118`, `EXCLUSION_3_P3D_LOCAL_PHI`), and retired seat `RETIRED_P2_W11`.

## Files
- `aggregate_round2_agy.py` — Unified aggregator scanning `runs/round2_agy/` only.
- `test_aggregate_round2_agy.py` — Self-contained synthetic dry-run fixture suite (cleans up its temporary `.dryrun_fixture/` directory inside this folder; reads zero sibling pods).
- `output.json` — Verified `31/31` dry-run test report.
- `submission.json` — Contract metadata matching `templates/SUBMISSION_TEMPLATE.json`.

## Usage (for `p6_r2_lead`)
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w23/aggregate_round2_agy.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/p6_r2_lead/agg_round2_agy.json \
  --md-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/p6_r2_lead/agg_round2_agy.md
```

Pass `--dry-run` to print summary JSON without writing files, or `--strict` to exit `1` if any contract issue or high-severity duplicate flag is present.

## What It Collects & Enforces
1. **Strict isolation:** Refuses `runs/round2/` and protected path segments; default root must be named `round2_agy`; skips `__pycache__` and symlinks whose resolved target escapes the scan root.
2. **Roster & `submission.json`:** Tracks Round-2 AGY quotas (`24+16+28+28+24+24 = 144`), Pod 1 subteams, required template keys, valid statuses, relative file existence/containment, duplicate agents, and `closest_buckets` in `1..37`.
3. **Gate v8 (`gate_result_sync_r2.json` & `gate_result.json`):** Reconciles every `manifest.json` against sync and self-run gate files (even when `gate_result_sync_r2.json` sorts alphabetically before `manifest.json`), checks `2026-12-20-v8`, `python@3.15` pin, AST anti-hardcoding, `CLARABEL` receipt thresholds (`min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, `duality_gap <= 1e-7`), Species 1/2 metadata, `candidate_id` match, duplicate `candidate_id`s, and self-vs-sync mismatches.
4. **Lean 4.32.2 audit:** Comment-stripped static scan of `*.lean` (`sorry`, `admit`, `axiom`, `unsafe`, `implemented_by`, `extern`, `import Mathlib`), staging count, and JSON/text audit-log parsing for errors, `sorry` mentions, and reported axioms.
5. **Pod 4 witness catalog:** Indexes witness/data files, extracts JSON summaries, tags record codes (`d=4..8` matched on filename boundaries so `pod4` never collides with `d4`), tracks Gate v8 counterexample tag coverage (`C9_sq`, `C11_sq`, `C13_sq`, `P6`, `Cbar9`, `K2`, `Petbar`, `Cbar7_sqcup_K1`, `Paley17`, `G27`), and flags duplicate SHA-256 hashes.
6. **Buckets 1–37 + 3 exclusions + retired `p2_w11`:** Separates `high` (candidate overlap), `medium` (non-candidate active overlap), and `info` (refuted/killed/Lean references) flags, and records self-declared kills and unattested bucket overlaps.
