# Phase 62 / W4 — independent deep evolution from new D153 Rphi record

**Worker:** `c7-pod-s/c7-s-w4` (task-246, tree-6be26c8968d658d3)
**Write scope:** `runs/phase62/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- Own evaluator/hitting2400/RREF evolution from **new D153 record** plus
  old D153, D141 record, D149, D171, K6r², Kstar², identity seeds:
  8 seeds ×2 restarts ×80 mutation steps; **573 evaluations**,573 valid
  hitting,552 unique subspace/order states; wall30.1s. Mutations single/two
  entry, column swaps, sign flips, row replacement, crossover; RREF
  canonicalization; anneal; only rank4/hitting accepted.
- **No genuine R_phi below new record `.5590882802896164`:**
  best `.5590882802896151` differs by **−1.33e−15** floating roundoff and is
  the same NEW_D153 record (D153,rank4,hitting bad0). Values match lead:
  R2 `.33406636697896586`, RJ `.2517945674526274`, Rfull
  `−.14440468029020392`, E=4.029036883450889,target=2.372549157898807,
  Cfull=.10772813676838937. **No Rphi≤0.**
- Best R2 in this run remains D171 `.013283064285295687` (Rphi
  `.6382588223950361`,D171,rank4,bad0); no new negative R2 found here
  (Phase61 deep-negative `−.091859` remains elsewhere).
- New D153 record holds against this independent evolution/order/edits;
  no counterexample to Rphi positivity; no finite-only Θ(C7) claim.

## 1. Seeds / coverage

Seeds and baselines:
- NEW_D153_Rphi_record `.5590882802896164` D153,R2 .334066366979 (our eval
  matches to ~1e−15);
- OLD_D153 `.5650165430524443`; D141 record `.5692533082091193`;
  D149 `.6619989804046233`; D171 `.6382588223950361`;
  K6r² `.5936948086827165`; Kstar² `.6563891569455356`;
  identity `.5738991436263472`.
- 573 evals; 573 hitting valid; 552 unique canonical subspace/order keys;
  wall30.1s. Mutations: single-entry52%, two-entry16%, column swap16%,
  sign flip5%, row replacement5%, crossover6%.
- Best Rphi NEW D153 baseline (roundoff tie). Best R2 in run `.013283064285`
  at D171 (Rphi .638258822395), no new low; best negative remains Phase61.

## 2. Files / timings

- [scripts/01_evolution_newD153.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase62/pod_s_spectral/w4_independent_deep/scripts/01_evolution_newD153.py>)
- [outputs/01_evolution_newD153.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase62/pod_s_spectral/w4_independent_deep/outputs/01_evolution_newD153.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase62/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase62/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
