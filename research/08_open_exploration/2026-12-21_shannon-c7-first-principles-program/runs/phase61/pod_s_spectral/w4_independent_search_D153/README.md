# Phase 61 / W4 — independent evolution from D153; new deep-negative-R2 candidate

**Worker:** `c7-pod-s/c7-s-w4` (task-243, tree-6be26c8968d658d3)
**Write scope:** `runs/phase61/pod_s_spectral/w4_independent_search_D153/` only.

## 0. Bottom line

- Own evaluator/hitting2400/RREF evolution seeded with **D153** record plus
  D141 record, D149, D171, Phase29 identity:
  5 seeds ×2 restarts ×130 mutations = **562 evaluations** (562 hitting valid,
  549 unique subspace/order states; wall28.3s); mutations single-entry,
  column swaps, column sign flips, row replacement; hitting/rank filtered.
- **No genuine R_phi below D153 `.5650165430592486`:** best found
  `.5650165430524434` is the same D153 K, difference **−6.8e−12** numerical
  evaluation roundoff (same D153/rank4/hitting bad0; values match lead to
  ~7e−12). D153 remains best; R2 `.3432971489908172`, RJ
  `.2573691867855956`, Rfull `−.14757344989641386`, E=4.034708077850381,
  target=2.3758887122106733,Cfull=.10770974002124672.
  No Rphi≤0; no Rphi counterexample.
- **Bonus major new deep-negative R2 found by evolution:**
  **R2 `−.09185907847529462`**, Rphi `.6263511276327378`,
  RJ `−.1561353405548016`, Rfull `−.2079607924803506`,
  E=4.140854551041586,target=2.438394401006458,Cfull=.1074818149987799,
  D=173, independently verified rank4 and **hitting all2400 bad0**.
  This is much more negative than Phase46 n12 negative R2 (`−.025739`,
  `−.012315`) and Phase60 `.000564`; full RREF K in JSON `best_R2.K`:
  ```
  [[1,0,4,1,5,6,0,0,1,6,0,6],
   [0,1,2,2,4,2,0,0,1,6,0,2],
   [0,0,0,0,0,0,1,0,0,3,3,5],
   [0,0,0,0,0,0,0,1,5,3,0,1]]
  ```
  It is a genuine R2 counterexample (Rphi positive `.62635`); Rphi≤0 still
  not found. Needs audit/coordination.
- No Rphi≤0; no finite-only Θ(C7) claim.

## 1. Method / coverage

- D12=3^12 filtered for D=K⊥∩box; sequential12-prefix recursion for
  EC/Elog/Ephi; R2/Rphi/RJ/Rfull/E/target/Cfull; hitting all nonzero c∈F7^4
  (2400).
- RREF row-basis canonicalization; annealing T0=0.003→1e−5; single-entry72%,
  column swap18%, column sign flip6%, row replacement4%; only rank4/hitting
  accepted; 2 restarts/seed.
- Seeds/baselines: D153 `.565016543059` (our `.05244` numeric), D141 record
  `.569253308209`, D149 `.661998980405`, D171 `.638258822395`, identity
  `.573899143626`. All hitting; 562 evals, 549 distinct keys. Best Rphi D153
  baseline (no real change); best R2 `−.091859078475` D173.

## 2. Files / timings

- [scripts/01_evolution_D153.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase61/pod_s_spectral/w4_independent_search_D153/scripts/01_evolution_D153.py>)
- [outputs/01_evolution_D153.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase61/pod_s_spectral/w4_independent_search_D153/outputs/01_evolution_D153.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase61/pod_s_spectral/w4_independent_search_D153/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase61/pod_s_spectral/w4_independent_search_D153/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
