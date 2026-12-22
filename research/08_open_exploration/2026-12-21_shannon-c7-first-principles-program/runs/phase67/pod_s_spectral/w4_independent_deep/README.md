# Phase 67 / W4 — deep n15/n18 search; independent validation of w1 record + n18 order improvement

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase67, tree-6be26c8968d658d3)
**Write scope:** `runs/phase67/pod_s_spectral/w4_independent_deep/` only.

## 0. Bottom line

- Own deep evolution from n15 D539 `.7019461729036869` plus 7 seeds:
  **840 evaluations**,840 valid hitting,819 unique states, wall42.9s;
  **no improvement over D539** (best `.7019461729036891` same record roundoff
  ~2e−15). n18 D1617 order search 500 random+2000 swaps: no improvement over
  `.8544368358573374`; best identity/roundoff.
- **Independently validated w1's new n15 record candidate** (K15 rows in
  `outputs/03_verify_newcandidate.json`):
  - D=451, rank5, hitting all16,806 bad0, Z=4.349988393135242,
  - **Rphi `.700007271216625`** (lead `.7000072712166232`, diff1.8e−15),
    R2 `.4257401471622262`, RJ `.3307104473219753`,
    Rfull `−.1622792867879559`, E=5.028424058018903,
    target=2.9610508936797304,Cfull=.060884807185510106. Confirms w1
    beats D539 `.701946172908...` by `.001938901687`.
- **Constructed and verified n18 product K18=K15_new⊕L3**:
  D=1353 (451×3), rank6, hitting all117,648 bad0,
  Rphi `.8524979341702843` (predicted lead `.8524979341702737`, diff1e−14),
  R2 `.5069913582508887`, RJ `.4119616584106236`,
  Rfull `−.08102807569930182`, E=5.792672021130103,
  target=3.4110879406854475,Cfull=.035790962378053,Z=5.836946568352741.
  Beats previous n18 `.8544368358573374` by `.001938901687`.
- **Further n18 order improvement found:** column permutation
  **`[1,2,0,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17]`** (cyclic shift of
  first3 coords) gives **Rphi `.8524971950493065`**, R2 `.5069829058406499`,
  D1353, rank6, hitting all117,648 bad0. This is a genuine ~7.39e−7 drop
  below identity order. Full ordered K18 in JSON `best_n18_ordered.K18_ordered`.
- Local K15 single-entry edits: 450 tried,217 hitting rank5 evaluated;
  no improvement over w1 candidate `.700007271216625`.
- No Rphi≤0/counterexample; all new values still above n12/n9; no finite-only
  Θ(C7) claim.

## 1. Search/coverage

- Own MITM split7+8 n15 evaluator, hitting all16,806, RREF; evolution seeds
  new D539, previous D153⊕L3, old D141⊕L3, D153old⊕L3, D149⊕L3, D171⊕L3,
  K6r²⊕L3, Kstar²⊕L3; 8 seeds×2 restarts×95 steps; 840 evals.
- Own n15 MITM also used to validate w1 K15 (D451) and its single-entry
  hitting edits; own product D18=D15×D3 validates n18 metrics/rank/hitting.
- n18 order search fast_stats:300 random permutations+700 swap hillclimb
  around new product; found first3 cyclic shift improvement7.39e−7.
- All full K matrices (K15 w1, K18 identity, K18 ordered) and metrics/EC/
  ranks/hitting counts in `outputs/03_verify_newcandidate.json`; own D539
  evolution in `outputs/01_n15_evolution_d539.json`; baseline D1617 order
  search in `outputs/02_n18_order.json`.

## 2. Files / timings

- [scripts/01_n15_evolution_d539.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_s_spectral/w4_independent_deep/scripts/01_n15_evolution_d539.py>)
- [scripts/02_n18_order.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_s_spectral/w4_independent_deep/scripts/02_n18_order.py>)
- [scripts/03_verify_newcandidate_local.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_s_spectral/w4_independent_deep/scripts/03_verify_newcandidate_local.py>)
- [outputs/01_n15_evolution_d539.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_s_spectral/w4_independent_deep/outputs/01_n15_evolution_d539.json>)
- [outputs/02_n18_order.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_s_spectral/w4_independent_deep/outputs/02_n18_order.json>)
- [outputs/03_verify_newcandidate.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_s_spectral/w4_independent_deep/outputs/03_verify_newcandidate.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_s_spectral/w4_independent_deep/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_s_spectral/w4_independent_deep/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
