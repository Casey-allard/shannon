# Phase 87 / W4 — full-kernel n9 deep gauge/order/exhaustive edits/SA from D41

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase87, tree-6be26c8968d658d3)
**Write scope:** `runs/phase87/pod_s_spectral/w4_independent_n9/` only.

## 0. Bottom line

- **Direct full-kernel MITM4+5 D rebuild and full hitting check342 every
  candidate; D allowed change; no D-slicing.**
- Baseline independently validated: K9 C1 rows, **D=41, rank3,
  hittingbad0/342**, **Rphi `.4296827911491292`** (lead
  `.429682791149131`, diff−1.8e−15 evaluator rounding), R2
  `.26145148765147996`.
- **Deep search completed, no lower Rphi / no Rphi≤0:**
  -48 order candidates (8 adjacent swaps+40 random swaps): none lower;
  -12 random rowGL3/column sign/perm gauges: none lower;
  - **all162 single-entry edits**: rank3+hitting filter accepted **47**
    full-MITM evaluated; none lower;
  - **10,000 structural SA/ILS mutation attempts** (restart every500):
    **3,639 accepted hitting** full-MITM/stat evaluated; none lower;
  - **3,746 full-kernel D rebuilds total**, wall23.5s; best remains
    baseline identity (roundoff SA ties ~4e−16 not counted).
- Best full K9 = current C1 D41 rows, identity order, rank3,hittingbad0,
  D41,Rphi `.4296827911491292`,R2 `.26145148765147996`.
- **No genuine lower Rphi; no Rphi≤0/counterexample; current n9C1 record
  holds.** No finite-only Θ(C7) claim.

## 1. Method / coverage

- MITM split4+5 (DL=81,DR=243), syndrome dim3; full D41 rebuild per
  accepted; fast_stats n9 direct stats/EC; hitting kco3 all342 nonzero
  checked baseline+best.
- RowGL3 gauges, column permutations/signs; exhaustive single-entry edits
  all3×9×6=162; structural SA attempts10,000 with single/two-entry,
  column replacement/shear, row replacement/crossover, row shear/twist,
  RREF, rank3+hitting filter, ILS restart every500.
- Archive top10/checkpoints/EC in `outputs/01_n9_deep_search.json`.

## 2. n30 propagation

- n21(D7721)⊕n9 additive M+C current = `.9468978101681191+
  .429682791149131 = 1.3765806013172502`; any genuine lowering Δ>0 lowers
  this by Δ.
- Current n30 additive minimum B² (n15²) = `1.3749699121019736`; to beat
  that min need Δ > `.001610689215` (from M+C).
- No genuine lower n9 found, so no propagation improvement.

## 3. Files / timings

- Wall23.5s; full K9/metrics/EC/archive in JSON.
- [scripts/01_n9_deep_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87/pod_s_spectral/w4_independent_n9/scripts/01_n9_deep_search.py>)
- [outputs/01_n9_deep_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87/pod_s_spectral/w4_independent_n9/outputs/01_n9_deep_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87/pod_s_spectral/w4_independent_n9/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase87/pod_s_spectral/w4_independent_n9/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
