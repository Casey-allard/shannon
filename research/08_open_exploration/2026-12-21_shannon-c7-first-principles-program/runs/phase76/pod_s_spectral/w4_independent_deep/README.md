# Phase 76 / W4 — full-kernel n21 order/mutation search from current D7633 record

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase76, tree-6be26c8968d658d3)
**Write scope:** `runs/phase76/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- **Full-kernel MITM split10+11 D rebuild and full hitting check823,542 per
  evaluation; no D-slicing used.**
- Current n21new record independently validated:
  D=7633, rank7, hitting bad0,
  **Rphi `.9606797317420623`** (lead `.9606797317418057`, diff2.6e−13
  roundoff), R2 `.6198393001169116`.
- **No lower Rphi / no Rphi≤0 found:**
  - all20 adjacent swaps around current order: no improvement;
  -30 random-swap hillclimb steps around best order: no improvement;
  -80 subspace mutation attempts (single/two-entry,row replacement,
   crossover) with hitting filter: **25 valid hitting evaluated** full MITM;
   none lower. Identity order remains best.
  - total75 full MITM evaluations beyond baseline seeds, wall26.8s.
- Other n21 seeds independently checked as baselines (full MITM):
  orderedD7317 `.9677050396323876` D7317; D6207 `.9726393666139064`;
  D6193 `.984332360392516`; D6273 `.988771071438947`; all hitbad0 and above
  current D7633 `.9606797317420623`.
- **No Rphi≤0/counterexample; current D7633 record holds.** Multi-seed deep
  SA evolution beyond evaluating seed baselines was cut due wrap; order+
  mutation search from current is complete as reported. No finite-only
  Θ(C7) claim.

## 1. Method / coverage

- Evaluator: DL=3^10=59049, DR=3^11=177147, F7^7 syndrome matching; full D
  rebuild; fast_stats n21; hitting kco7 all823,542; RREF canonicalization;
  in every candidate full D is rebuilt (never sliced from previous D).
- Baseline ordered K21 rows assigned: D7633,rank7,hitbad0,Rphi
  `.9606797317420623`, R2 `.6198393001169116`.
- Order polish: all20 adjacent swaps;30 random swap-hillclimb steps.
- Subspace mutations:80 attempts single55%,two17%,row replacement17%,
  crossover11%; only hitting rank7 accepted;25 valid full MITM eval.
- Extra seed validation: orderedD7317,D6207,D6193,D6273 full MITM metrics
  in JSON; no lower.
- Wall26.8s; full K21/metrics/EC in `outputs/01_n21_D7633_search.json`.

## 2. Files

- [scripts/01_n21_D7633_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase76/pod_s_spectral/w4_independent_deep/scripts/01_n21_D7633_search.py>)
- [outputs/01_n21_D7633_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase76/pod_s_spectral/w4_independent_deep/outputs/01_n21_D7633_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase76/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase76/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
