# Phase 86 / W4 — full-kernel n12 deep gauge/order/exhaustive edits/SA from D153

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase86, tree-6be26c8968d658d3)
**Write scope:** `runs/phase86/pod_s_spectral/w4_independent_n12/` only.

## 0. Bottom line

- **Direct full-kernel MITM6+6 D rebuild and full hitting check2,400 every
  candidate; D allowed change; no D-slicing.**
- Baseline independently validated: K12 current rows, **D=153, rank4,
  hittingbad0/2400**, **Rphi `.5590882802896218`** (lead
  `.5590882802896151`, diff6.7e−15 evaluator rounding), R2
  `.3340663669789743`.
- **Deep search completed, no lower Rphi / no Rphi≤0:**
  - 41 order candidates (11 adjacent swaps+30 random swaps): no lower;
  -10 random rowGL4/column sign/perm gauges: no lower;
  - **all288 single-entry edits**: rank4+hitting filter accepted **123**
    full-MITM evaluated; none lower;
  - **4,000 structural SA/ILS mutation attempts** (restart every500):
    **1,452 accepted hitting** full-MITM/stat evaluated; none lower;
  - **1,626 full-kernel D rebuilds total**, wall11.0s; best remains
    identity baseline.
- Best full K12 = current final D153 rows, identity order, rank4,
  hittingbad0,D153,Rphi `.5590882802896218`,R2 `.3340663669789743`.
- **No genuine lower Rphi; no Rphi≤0/counterexample; current n12 record
  holds.** No finite-only Θ(C7) claim.

## 1. Method / coverage

- MITM split6+6 (DL=DR=729), syndrome dim4; full D153 rebuild per accepted;
  fast_stats n12 direct stats/EC; hitting kco4 all2,400 nonzero checked
  baseline+best.
- RowGL4 gauges, column permutations/signs; exhaustive single-entry edits
  all4×12×6=288; structural SA attempts4,000 with single/two-entry,
  column replacement/shear, row replacement/crossover, row shear/twist,
  RREF, rank4+hitting filter, ILS restart K12 every500.
- Archive top10/checkpoints/EC in `outputs/01_n12_deep_search.json`.

## 2. n33 propagation threshold

- n33 = n21(D7721 .9468978101681191)⊕n12. Current sum
  `1.505986090457734` is at the n33 record `1.5059860904577516` within
  rounding; any genuine lowering δ of n12 lowers n33 by δ.
- Required Rphi12 < `.5590882802896325` for strict lead-threshold
  improvement; current baseline `.5590882802896151` already below by
  ~1.7e−14 rounding. Since no genuine lower n12 found, no propagation
  improvement.

## 3. Files / timings

- Wall11.0s; full K12/metrics/EC/archive in JSON.
- [scripts/01_n12_deep_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase86/pod_s_spectral/w4_independent_n12/scripts/01_n12_deep_search.py>)
- [outputs/01_n12_deep_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase86/pod_s_spectral/w4_independent_n12/outputs/01_n12_deep_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase86/pod_s_spectral/w4_independent_n12/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase86/pod_s_spectral/w4_independent_n12/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
