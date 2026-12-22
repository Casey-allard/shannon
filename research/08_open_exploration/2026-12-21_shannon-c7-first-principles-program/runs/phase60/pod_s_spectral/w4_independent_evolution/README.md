# Phase 60 / W4 — independent evolutionary n12 hitting-subspace R_phi search

**Worker:** `c7-pod-s/c7-s-w4` (task-240, tree-6be26c8968d658d3)
**Write scope:** `runs/phase60/pod_s_spectral/w4_independent_evolution/` only.

## 0. Bottom line

- Own evaluator/hitting checker/RREF row-basis canonicalizer built; seeds
  D141 Rphi record (Rphi `.5692533082091198`, R2 `.3415892356811643`,D141),
  D149 witness, D171, Phase29 n12 bestRphi identity. Evolutionary runs:
  4 seeds ×2 restarts ×140 mutations (single-entry72%, column swaps20%,
  row replacement8%; only rank4+hitting2400 accepted; RREF canonicalization;
  annealing;452 total evals,438 unique subspaces/orders; wall18.5s).
- **No genuine R_phi below `.5692533082091198`:** best Rphi
  `.5692533082091193` differs by5e−16 floating roundoff (same D141 seed
  subspace/order); no Rphi≤0. Full best K in JSON (`best_Rphi.K`, seeded by
  Phase47 permutation); D141,rank4,hitting bad0; R2 `.3415892356811643`,
  RJ `.2683432305131226`, Rfull `−.047301849339272284`, E=3.812281431596304,
  target=2.2449099777066657, Cfull=.11106850250167996.
- **Bonus new low positive R2 found by evolution:** at D171,
  **R2 `.0005645459703491618`**, Rphi `.5987458024108716`,
  RJ `−.08322629035091245`, Rfull `−.20070418698672698`, E=4.128111492897207,
  target=2.4308904905821866, Cfull=.10750839906863438.
  Independently verified rank4, **hitting all2400 bad0**; full K rows in
  JSON `best_R2.K` (RREF):
  ```
  [[1,0,4,1,1,2,0,0,6,5,0,4],
   [0,1,2,2,5,3,0,0,2,0,0,2],
   [0,0,0,0,0,0,1,0,1,4,0,5],
   [0,0,0,0,0,0,0,1,2,5,4,3]]
  ```
  This is below prior positive n12 minima (.013283 D171, .019391 Phase45,
  .040429 witness), but above Phase46 negative-R2 counterexamples and
  still positive (not a new negativity). Rphi .59875 above record.
- No Rphi≤0; no counterexample to Rphi positivity; no finite-only Θ(C7)
  claim.

## 1. Search/coverage

- Evaluator: D12=3^12 scanned/filter; D=K⊥∩D12 box; sequential12-prefix
  recursion for EC/Elog/Ephi; R2/Rphi/RJ/Rfull/target/E/Cfull.
- Hitting: all nonzero c∈F7^4 (2400) checked some coordinate in{3,4}.
- Mutations: single matrix entry (72%), random column swap (20%), random row
  replacement (8%); RREF row canonicalization; rank4+hitting accepted;
  simulated annealing temp0.002→1e−5; current accepted improvements.
- Seed baselines: D141 `.5692533082091198`, D149 `.6619989804046`, D171
  `.6382588223950`/R2 `.0132830642853`, identity `.5738991436263`.
- 452 evals, 452 valid hitting (all iterations accepted only hitting),
  438 distinct canonical subspace/order keys. No Rphi below record, no
  Rphi≤0; best Rphi is seed/roundoff tie. New low-positive R2 `.0005645`
  from D171 mutation (rank4/hitting verified); negative-R2 exists separately
  Phase46 but not found here.

## 2. Files / timings

- [scripts/01_evolution.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase60/pod_s_spectral/w4_independent_evolution/scripts/01_evolution.py>)
- [outputs/01_evolution.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase60/pod_s_spectral/w4_independent_evolution/outputs/01_evolution.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase60/pod_s_spectral/w4_independent_evolution/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase60/pod_s_spectral/w4_independent_evolution/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
