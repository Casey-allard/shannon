# Phase 85 / W4 — full-kernel n15 random-gauge/order/structural SA search from D563

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase85, tree-6be26c8968d658d3)
**Write scope:** `runs/phase85/pod_s_spectral/w4_independent_n15/` only.

## 0. Bottom line

- **Direct full-kernel MITM7+8 D rebuild and full hitting check16,806 per
  candidate; D allowed to change; no D-slicing.**
- Baseline independently validated: K15 final rows, **D=563, rank5,
  hittingbad0/16806**, Rphi `.6874849560509926` (lead `.6874849560509868`,
  diff5.8e−15 evaluator rounding), R2 `.4250354480634222`,
  RJ `.3079638415748`/Rfull/EC in JSON.
- **Two full search runs, no lower Rphi / no Rphi≤0:**
  - Run1 (`01_n15_gauge_search.json`):44 order candidates (14 adjacent
    swaps+30 random swaps),10 random gauge/order candidates (column
    permutations/signs ±,row GL5),260 structural mutation attempts
    (single/two-entry, column replacement/shear, row replacement/crossover,
    row shears/twists) → **92 accepted hitting** full MITM evaluations;
    total146 full evals, wall2.0s; none lower.
  - Run2 deeper (`02_n15_deep_sa.json`): same44 order+10 gauge+
    **1,600 structural SA attempts** → **550 accepted hitting** full MITM
    evaluations; total604 full evaluations, wall12.8s; none lower; best
    remains baseline identity.
- Best full K15 = current final D563 rows, identity order, rank5,
  hittingbad0,D563,Rphi `.6874849560509926`,R2 `.4250354480634222`.
- **No genuine lower Rphi; no Rphi≤0/counterexample; current n15final
  `.6874849560509868` record holds.** No finite-only Θ(C7) claim.

## 1. Method / coverage

- MITM split7+8: DL=3^7=2187,DR=3^8=6561; syndrome dim5; full D563 rebuild
  every accepted/order/gauge candidate; fast_stats n15 direct stats/EC;
  hitting kco5 all16,806 nonzero (bad0 baseline+best).
- Row GL5 preserves subspace/D/hitting; random column signs/perms/order
  search; structural mutations single/two-entry, column replacement/shear,
  row replacement, crossover, row shear/twist; RREF; rank5+hitting filter.
- Run2 SA attempts1600, accepted550 (34.4% hitting), full MITM/stat each;
  best unchanged baseline; archive/checkpoints in JSON.

## 2. Propagation thresholds (baseline n15 .6874849560509868)

- **n30=n15²:** current 2*n15 `.1.3749699121019736` already at n30 record
  `.1.3749699121019772` within rounding; any genuine lowering δ lowers n30
  by2δ; threshold to beat record Rphi15<`.6874849560509886`.
- **n36=n21(D7721 .9468978101681191)⊕n15:** current sum
  `.1.6343827662191059` at n36 record `.1.6343827662191321` within
  rounding; any genuine lowering δ lowers n36 byδ; threshold
  Rphi15<`.687484956051013` for strict lead threshold.
- Since no genuine lower n15 found, no propagation improvement needed.

## 3. Files / timings

- Run2 wall12.8s; run1 wall2.0s; full K15/metrics/EC/archive in JSONs.
- [scripts/01_n15_gauge_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase85/pod_s_spectral/w4_independent_n15/scripts/01_n15_gauge_search.py>)
- [scripts/02_n15_deep_sa.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase85/pod_s_spectral/w4_independent_n15/scripts/02_n15_deep_sa.py>)
- [outputs/01_n15_gauge_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase85/pod_s_spectral/w4_independent_n15/outputs/01_n15_gauge_search.json>)
- [outputs/02_n15_deep_sa.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase85/pod_s_spectral/w4_independent_n15/outputs/02_n15_deep_sa.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase85/pod_s_spectral/w4_independent_n15/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase85/pod_s_spectral/w4_independent_n15/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
