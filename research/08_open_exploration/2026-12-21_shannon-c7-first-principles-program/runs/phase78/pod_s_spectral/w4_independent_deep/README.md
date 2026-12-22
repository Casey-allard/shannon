# Phase 78 / W4 — full-kernel n21 order/mutation search from current D7721 record

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase78, tree-6be26c8968d658d3)
**Write scope:** `runs/phase78/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- **Full-kernel MITM split10+11 D rebuild and full hitting check823,542 per
  candidate; no D-slicing.**
- Current n21 D7721 record independently validated:
  D=7721, rank7, hitting bad0,
  **Rphi `.9468978101684291`** (lead `.9468978101681191`, diff3.1e−13
  roundoff), R2 `.6035790071971512`.
- **No lower Rphi / no Rphi≤0 found:**
  - all20 adjacent swaps around current order: no improvement;
  -30 random-swap hillclimb steps: no improvement; identity order best;
  -120 hitting-filtered subspace mutation attempts (single/two-entry,row
   replacement,crossover): **29 valid hitting evaluated** full MITM; none
   lower.
  -79 full MITM evaluations beyond extra seed baselines, wall34.3s.
- Extra n21 seeds full MITM checked:
  orderedD7633_959 `.9594114929008253` D7633;
  D7633_base/ordered960 `.9606797317420623`;
  D6207 `.9726393666139064`; D6193 `.984332360392516`;
  D6273 `.988771071438947`; all hitbad0 and above current.
- **No Rphi≤0/counterexample; current D7721 record holds.** No finite-only
  Θ(C7) claim.

## 1. Method / coverage

- Full MITM DL=59049/DR=177147, F7^7 syndromes, full D7721 rebuild per
  candidate; fast_stats n21; hitting kco7 all823,542; RREF.
- Baseline ordered K21 rows assigned; validation D7721,rank7,hitbad0,Rphi
  `.9468978101684291`,R2 `.6035790071971512`.
- Order polish:20 adjacent swaps+30 random swap-hillclimb; none lower.
- Mutation attempts120: single55%,two17%,row repl17%,crossover11%; hitting
  filter gave29 valid evaluated; none lower.
- Full K21/metrics/EC/order/archive in `outputs/01_n21_D7721_search.json`.

## 2. Files

- [scripts/01_n21_D7721_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase78/pod_s_spectral/w4_independent_deep/scripts/01_n21_D7721_search.py>)
- [outputs/01_n21_D7721_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase78/pod_s_spectral/w4_independent_deep/outputs/01_n21_D7721_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase78/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase78/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
