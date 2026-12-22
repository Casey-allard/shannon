# Phase 90 / W4 — fresh deep multi-strategy search around n9 Kopt A and tie B

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase90, tree-6be26c8968d658d3)
**Write scope:** `runs/phase90/pod_s_spectral/w4_independent_n9_kopt/` only.

## 0. Bottom line

- **Direct full-kernel MITM4+5 D rebuild and full hitting check342 every
  candidate; D/rank allowed change; no D-slicing.**
- Both seed representatives independently validated identical:
  - A=D47, rank3, hittingbad0/342, Rphi `.41896528721671067` (lead
    `.41896528721671098`, diff−3.1e−16 rounding), R2 `.1427565657923504`;
  - B=D47, rank3, hittingbad0/342, same metrics; inequivalent tie confirmed.
- **Fresh deep search completed, no lower Rphi / no Rphi≤0:**
  -56 order candidates (adjacent8+random20 each for A,B): none lower;
  -12 random rowGL3/column sign/perm gauges (6 each): none lower;
  - **all324 single-entry edits around both A and B**:92 accepted by
   rank3+hitting filter, full MITM; none lower;
  - **12,000 structural SA/ILS attempts** (alternating A/B restarts every500,
   larger neighborhoods: single/two/three-entry perturbations, column
   replacement/shear, row replacement/crossover, row shear/twist, column
   swap): **3,232 accepted hitting** full-MITM/stat evaluated; none lower.
  - **3,392 full-kernel D rebuilds total**, wall25.0s; best remains
    baseline representative A (identity order), D47,rank3,hitbad0.
- **No genuine lower Rphi; no Rphi≤0/counterexample; current n9 Kopt record
  holds.** No finite-only Θ(C7) claim.

## 1. Propagation (if a lower n9 with Δ>0 were found)

- n30=n21(D7721)⊕n9: current record `1.3658630973848302` lowers by Δ.
- n48=n21⊕n18⊕n9: current record `2.186011801045` lowers by Δ.
- n51=n21²⊕n9: current record `2.312760907553` lowers by Δ.
- No genuine lower found, so no propagation update.

## 2. Method / coverage

- MITM split4+5 (DL=81,DR=243), syndrome dim3; full D47 rebuild per
  accepted; fast_stats n9 direct stats/EC; hitting kco3 all342 nonzero;
  rank3 filter; RREF canonicalization.
- Seeds A and B both; exhaustive single-entry edits both3×9×6=162 each;
  random gauge/order both; 12,000 SA attempts alternating seed restarts,
  larger neighborhoods; archive top12/checkpoints/EC in JSON.
- Wall25.0s; full K/metrics in `outputs/01_n9AB_deep_search.json`.
- [scripts/01_n9AB_deep_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase90/pod_s_spectral/w4_independent_n9_kopt/scripts/01_n9AB_deep_search.py>)
- [outputs/01_n9AB_deep_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase90/pod_s_spectral/w4_independent_n9_kopt/outputs/01_n9AB_deep_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase90/pod_s_spectral/w4_independent_n9_kopt/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase90/pod_s_spectral/w4_independent_n9_kopt/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
