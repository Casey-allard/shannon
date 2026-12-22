# Phase 74 / W4 — full-kernel n21 order polish/mutation search from ordered D7317 record

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase74, tree-6be26c8968d658d3)
**Write scope:** `runs/phase74/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- **Full-kernel MITM split10+11 D rebuild and full hitting check823,542 per
  evaluation; no D-slicing/shortcut used.**
- Current ordered K21 record independently validated:
  D=7317, rank7, hitting bad0,
  **Rphi `.9677050396323876`** (lead `.967705039632162`, diff2.3e−13
  roundoff), R2 `.6110491316831999`.
- **No lower Rphi / no Rphi≤0 found:** adjacent-swap polish (all20 adjacent
  swaps), random-swap hillclimb30 steps (total50 order evaluations), and30
  hitting-filtered subspace mutation attempts (3 valid hitting evaluated;
  full MITM53 evals beyond baseline) **all failed to improve**; identity
  ordered K21 remains best. Total ~54 full MITM evaluations, wall41.6s.
- **No Rphi≤0/counterexample; current ordered record holds under this
  full-kernel order/mutation search.** No finite-only Θ(C7) claim.

## 1. Search details

- Evaluator: DL=3^10=59049, DR=3^11=177147, F7^7 syndrome matching;
  full D rebuild; fast_stats n21; hitting kco7 over all823,542 nonzero
  coefficients; RREF row canonicalization.
- Baseline ordered K21 rows assigned; validated D7317,rank7,hitbad0,
  Rphi `.9677050396323876`, R2 `.6110491316831999`.
- Order search:
  - all20 adjacent swaps of ordered baseline: none lower;
  - 30 random swap-hillclimb steps around best: none lower;
  - identity perm `[0..20]` remains best.
- Subspace mutation (order fixed):30 attempts single/two-entry,row
  replacement,crossover; hitting filter ->3 valid; all full MITM evaluated;
  none lower. (R2 best remains baseline; no better mutation.)
- Baseline/seed K matrices loaded read-only for context (D6207,D6193,D6273)
  but multi-seed deep evolution was cut to order+mutation polish in this
  window; reported honestly as partial coverage. No evidence of lower n21.

## 2. Files / timings

- Wall41.6s; full K21/metrics/EC in `outputs/01_n21_ordered_search.json`.
- [scripts/01_n21_ordered_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase74/pod_s_spectral/w4_independent_deep/scripts/01_n21_ordered_search.py>)
- [outputs/01_n21_ordered_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase74/pod_s_spectral/w4_independent_deep/outputs/01_n21_ordered_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase74/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase74/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
