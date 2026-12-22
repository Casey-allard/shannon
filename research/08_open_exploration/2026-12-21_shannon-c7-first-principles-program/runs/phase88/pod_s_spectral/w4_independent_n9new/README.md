# Phase 88 / W4 — full-kernel fresh deep search around NEW n9 record D41 .42702612995651834

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase88, tree-6be26c8968d658d3)
**Write scope:** `runs/phase88/pod_s_spectral/w4_independent_n9new/` only.

## 0. Bottom line

- **Direct full-kernel MITM4+5 D rebuild and full hitting check342 every
  candidate; D allowed change; no D-slicing.**
- Baseline K9new independently validated: **D=41, rank3, hittingbad0/342**,
  **Rphi `.4270261299565197`** (lead `.42702612995651834`, diff1.4e−15
  evaluator rounding), R2 `.24943751747963439`.
- **Fresh deep multi-strategy search completed, no lower Rphi / no Rphi≤0:**
  -48 order candidates (8 adjacent swaps+40 random swaps): none lower;
  -12 random rowGL3/column sign/perm gauges: none lower;
  - **all162 single-entry edits**: rank3+hitting filter accepted **65**
    full-MITM evaluated; none lower;
  - **10,000 structural SA/ILS mutation attempts** (restart every500):
    **3,415 accepted hitting** full-MITM/stat evaluated; none lower
    (SA roundoff ties ~1e−15 not counted as improvement).
  - **3,540 full-kernel D rebuilds total**, wall18.1s; best remains
    baseline identity K9new.
- Best full K9 = given K9new rows, identity order, rank3,hittingbad0,
  D41,Rphi `.4270261299565197`,R2 `.24943751747963439`.
- **No genuine lower Rphi; no Rphi≤0/counterexample; new n9 record holds.**
  No finite-only Θ(C7) claim.

## 1. Method / coverage

- MITM split4+5 (DL=81,DR=243), syndrome dim3; full D41 rebuild per
  accepted; fast_stats n9 direct stats/EC; hitting kco3 all342 nonzero
  checked baseline+best.
- Exhaustive single-entry edits all3×9×6=162; rowGL3 gauges, column
  permutations/signs; structural SA attempts10,000 with single/two-entry,
  column replacement/shear, row replacement/crossover, row shear/twist,
  RREF, rank3+hitting filter, ILS restart every500.
- Archive top10/checkpoints/EC in `outputs/01_n9new_deep_search.json`.

## 2. n30 propagation

- n21(D7721)⊕n9 additive M+C current = `.9468978101681191+
  .42702612995651834 = 1.3739239401246374`; any genuine lowering Δ>0
  lowers this by Δ.
- Propagation fields: rank10,D=7721×D9,Z product,R2 additive,Cfull product;
  current M+C already beats B² min `1.3749699121019736` by `.0010459719773`.
- No genuine lower n9 found, so no propagation improvement.

## 3. Files / timings

- Wall18.1s; full K9/metrics/EC/archive in JSON.
- [scripts/01_n9new_deep_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88/pod_s_spectral/w4_independent_n9new/scripts/01_n9new_deep_search.py>)
- [outputs/01_n9new_deep_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88/pod_s_spectral/w4_independent_n9new/outputs/01_n9new_deep_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88/pod_s_spectral/w4_independent_n9new/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88/pod_s_spectral/w4_independent_n9new/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
