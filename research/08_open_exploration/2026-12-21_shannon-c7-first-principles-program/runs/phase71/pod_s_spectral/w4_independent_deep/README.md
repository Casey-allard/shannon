# Phase 71 / W4 — deep n18 evolution/order from current D2069 record

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase71, tree-6be26c8968d658d3)
**Write scope:** `runs/phase71/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- Own MITM9+9 n18 evaluator, hitting checker all117,648 nonzero, RREF
  canonicalizer. Deep evolution from current **n18 D2069**
  `.8201487036600299` plus seeds D1689 n15final⊕L3, D1617 n15prev⊕L3,
  D1681 n9phi², D1551 D141⊕K6, D1331 K6min³.
- 6 seeds ×2 restarts ×75 mutation attempts: **900 attempts**, **506
  evaluated valid hitting candidates**, **488 unique subspace/order states**,
  wall165.4s. Mutations single/two-entry, column swaps, sign flips, row
  replacement, crossover; hitting+rank6 filter; RREF; annealing; final150
  swap order polish.
- **No R_phi below D2069 `.8201487036600299`:** best Rphi exactly baseline
  `.8201487036600299` (delta0.0); full K18 rank6, hitting bad0, D2069,
  R2 `.5210083565049728`, RJ `.37155022607133725`,
  Rfull `−.36613454723494376`, E=6.359843424194516,
  target=3.7450739710074656,Cfull=.034083583811130275.
  Order polish kept identity permutation `[0..17]` (no gain); no Rphi≤0.
- Bonus best R2 in run `.25564422695188815` at D1689
  (Rphi `.96471442501882`, rank6, hitting bad0, RJ `.17792009932089448`,
  Rfull `−.19372376396909763`) — not target Rphi and not global R2
  (n12 negative/deep-negative candidates lower).
- No Rphi≤0/counterexample; current D2069 record holds under deep
  independent search. No finite-only Θ(C7) claim.

## 1. Search details / baselines

Seed Rphi/R2/D:
- n18_NEW_D2069 D2069 `.8201487036600312` / `.5210083565049715`;
- n18_D1689 n15final⊕L3 D1689 `.8399756190046426` /`.5062866591520687`;
- n18_D1617 n15prev⊕L3 D1353 `.8524979341702692`/`.5069913582508669`;
- n18_D1681 n9phi² D1681 `.8593655822982567`/`.5229029753029644`;
- n18_D1551 D141⊕K6 D1683 `.8559356846309778`/`.5060211569285316`;
- n18_D1331 K6min³ D1331 `.8905422130240783`/`.5158643698486927`.
Only hitting rank6 candidates analyzed; 506 evaluated; 488 unique; best
Rphi D2069 baseline. D sizes observed ~1331–2167; all hits verified for
best. Full archive top10 K in `outputs/01_n18_evolution_D2069.json`.

## 2. Files / timings

- Wall165.4s. Full K18/metrics/archive/EC in JSON.
- [scripts/01_n18_evolution_D2069.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase71/pod_s_spectral/w4_independent_deep/scripts/01_n18_evolution_D2069.py>)
- [outputs/01_n18_evolution_D2069.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase71/pod_s_spectral/w4_independent_deep/outputs/01_n18_evolution_D2069.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase71/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase71/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
