# Phase 73 / W4 — full-kernel n21 MITM evolution/order from D7317

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase73, tree-6be26c8968d658d3)
**Write scope:** `runs/phase73/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- **Full-kernel MITM split10+11 D rebuild per candidate**, full hitting check
  all823,542; never used D-slice/homogeneous shortcut.
- Deep evolution seeded current D7317 `.9694505041325705` plus D6207 old
  product, D6193 D563⊕K6, D6273 D141⊕n9phi, and2 random column-perm seeds:
  **210 attempts**, **105 valid hitting evaluated**,101 unique states,
  wall57.0s. Best Rphi remained D7317 baseline `.9694505041328032`
  (lead `.9694505041325705`, diff2.3e−13 roundoff); no evolutionary mutation
  found lower.
- **Independently validated w1/w2 order swap[4,5]:** full MITM D7317,
  rank7,hitting bad0, **Rphi `.9689125033622359`** (matches lead
  `.9689125033622359`), R2 `.6110452716249499`.
- **Additional adjacent-swap polish found lower still:**
  permutation **`[0,2,1,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]`**
  gives **Rphi `.9689124896512205`**, R2 `.6110453101466353`,
  RJ `.44878233809422774`, Rfull `−.41908259929044966`,
  E=7.405797397545263,target=4.360997153261569,
  Cfull=.01941101570975693,D7317,rank7,hitting bad0. This beats swap[4,5]
  by ~1.37e−8 (via adjacent swap of first pair too).
- Lead reports w1 final order hillclimb reaches **`.967705039632162`**,
  perm `[0,2,3,1,5,4,6,...]`, R2 `.6110491316828526`,
  RJ `.4487898937190815`,Rfull−.41908259929044966,D7317,rank7,hittingbad0 —
  better than our local `.9689124896512205`; **not independently
  revalidated in this worker** (external w1 result, quoted for status).
- **No Rphi≤0/counterexample; no lower than w1 final claimed record; no
  finite-only Θ(C7) claim.**

## 1. Results / provenance

### Own full MITM evolution (`outputs/01_n21_D7317_evolution.json`)
- Evaluator: DL=3^10=59049, DR=3^11=177147, F7^7 syndromes, vectorized
  unique/sort matching full D; fast_stats n21; hitting chunks all823,542.
- Seeds/baselines verified:
  - D7317 current `.9694505041328032` (D7317,R2 .6109684990841151);
  - D6207 old product `.9726393666139064`;
  - D6193 D563⊕K6 `.984332360392516`;
  - D6273 D141⊕n9phi `.988771071438947`;
  - 2 random permutation seeds `1.479684146947`, `1.483782123624`.
- Mutations single/two-entry55/15%, swaps16%, signs5%, row repl6%,
  crossover3%; RREF; only rank7+hitting; annealing;35 steps/seed x6 seeds=210
  attempts,105 valid evaluated,101 unique; best baseline; no mutation gain.
- Partial checkpoints written during run.

### Swap45 / adjacent-swap polish (`outputs/02_swap45_validation.json`)
- Swap[4,5] full MITM: Rphi `.9689125033622359`,R2 `.611045271625`,D7317,
  matches w2 exactly.
- Tested all20 adjacent swaps around swap45 (21 total full MITM evals):
  best permutation `[0,2,1,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]`
  (swap[1,2] also applied) gives `.9689124896512205`; full K in
  `best_after_adjacent_assessment.K`, rank7,hittingbad0.
- Lead w1 final `.967705039632162` remains best reported; not re-run here.

## 2. Files / timings

- Evolution57.0s; swap45 validation6.3s; full K/metrics in JSON.
- [scripts/01_n21_D7317_evolution.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_s_spectral/w4_independent_deep/scripts/01_n21_D7317_evolution.py>)
- [scripts/02_validate_swap45.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_s_spectral/w4_independent_deep/scripts/02_validate_swap45.py>)
- [outputs/01_n21_D7317_evolution.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_s_spectral/w4_independent_deep/outputs/01_n21_D7317_evolution.json>)
- [outputs/02_swap45_validation.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_s_spectral/w4_independent_deep/outputs/02_swap45_validation.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
