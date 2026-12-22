# Phase 77 / W4 — full-kernel n21 order/mutation search from ordered D7633 record .9594114929005944

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase77, tree-6be26c8968d658d3)
**Write scope:** `runs/phase77/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- **Full-kernel MITM split10+11 D rebuild and full hitting check823,542 per
  evaluation; no D-slicing.**
- Current ordered n21 record independently validated:
  D=7633, rank7, hitting bad0,
  **Rphi `.9594114929008253`** (lead `.9594114929005944`, diff2.3e−13
  roundoff), R2 `.6098371161031508`.
- **No lower Rphi / no Rphi≤0 found:**
  - all20 adjacent swaps around current order: none lower;
  -30 random-swap hillclimb steps: none lower; identity order best;
  -100 hitting-filtered subspace mutation attempts (single/two-entry,row
   replacement,crossover): **37 valid hitting evaluated** full MITM; none
   lower.
  -87 full MITM evaluations beyond seed baselines, wall29.6s.
- Other n21 seeds full MITM checked: orderedD7317 `.9677050396323876`;
  baseD7633 `.9606797317420623`; D6207 `.9726393666139064`;
  D6193 `.984332360392516`; D6273 `.988771071438947`; all hitbad0 and above
  current.
- **No Rphi≤0/counterexample; current ordered D7633 record holds.** No
  finite-only Θ(C7) claim.

## 1. Method / coverage

- Full MITM DL=59049/DR=177147, F7^7 syndrome matching, full D7633 rebuild
  per candidate; fast_stats n21; hitting kco7 all823,542; RREF.
- Baseline ordered K21 assigned; validation D7633,rank7,hitbad0,Rphi
  `.9594114929008253`,R2 `.6098371161031508`.
- Order polish:20 adjacent swaps+30 random swap-hillclimb; none lower.
- Mutation attempts100: single55%,two17%,row repl17%,crossover11%; hitting
  filter gave37 valid, all full MITM evaluated; no improvement.
- Extra seed baselines full MITM in JSON; all higher.
- Full K21/metrics/EC/order in `outputs/01_n21_ordered959_search.json`.

## 2. Files

- [scripts/01_n21_ordered959_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase77/pod_s_spectral/w4_independent_deep/scripts/01_n21_ordered959_search.py>)
- [outputs/01_n21_ordered959_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase77/pod_s_spectral/w4_independent_deep/outputs/01_n21_ordered959_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase77/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase77/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
