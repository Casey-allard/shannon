# Phase 65 / W4 — independent n15 evolution/order search from new D153⊕L3

**Worker:** `c7-pod-s/c7-s-w4` (task-255, tree-6be26c8968d658d3)
**Write scope:** `runs/phase65/pod_s_spectral/w4_independent_n15/` only.

## 0. Bottom line

- Own MITM n15 evaluator (split7+8, D15=K⊥∩box via 5D syndrome matching;
  fast sequential stats) + hitting checker all16,806 nonzero coefficients +
  RREF row canonicalizer.
- **Baseline validated exactly:** K15 new D153⊕L3, D459, rank5, hitting bad0,
  Rphi `.7115789432432718` (lead `.7115789432432673`, diff4.4e−15),
  R2 `.41531757806762615`, RJ `.3330457785413019`,
  Rfull `−.0631534692015503`, E=4.793284846562089,
  target=2.8225862049045243,Cfull=.06332768170534314.
- Evolution from 6 seeds (new D153⊕L3, old D141⊕L3, D153old⊕L3, D149⊕L3,
  D171⊕L3, identity⊕L3), 2 restarts ×90 mutations = **594 evaluations**,
  594 valid hitting, **583 unique subspace/order states**, wall20.2s.
  Mutations single/two-entry, column swaps, sign flips, row replacement,
  crossover; only rank5+hitting accepted; annealing.
- **No Rphi below baseline `.7115789432432673`:** best is baseline itself
  (difference +4.4e−15 roundoff); no Rphi≤0; no counterexample.
  Best R2 in run `.09453427537395331` at D171⊕L3 D513
  (Rphi .790749485349,rank5,bad0), not a new low.
- Search/order/edits did not improve on new product baseline; no finite-only
  Θ(C7) claim.

## 1. Method / coverage

- D15 MITM: left7 (2187) / right8 (6561) box vectors, syndrome in F7^5;
  pair matching; D size ~423–571 observed; fast_stats n15; hitting
  kco5×K over all16,806 nonzero; RREF row basis dedup.
- Seeds baselines (D,Rphi,R2):
  new D153⊕L3 (459,.711579,.415318);
  old D141⊕L3 (423,.721744,.422840);
  D153old⊕L3 (459,.717507,.424548);
  D149⊕L3 (447,.814490,.121680);
  D171⊕L3 (513,.790749,.094534);
  identity⊕L3 (423,.726390,.429851).
- 594 evals; 594 hitting valid; 583 distinct canonical subspace/order keys.
- Best Rphi baseline; best R2 `.094534275374` (D171⊕L3), not improved
  over n12/n15 known negative/deep-negative candidates elsewhere.

## 2. Files / timings

- [scripts/01_n15_evolution.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase65/pod_s_spectral/w4_independent_n15/scripts/01_n15_evolution.py>)
- [outputs/01_n15_evolution.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase65/pod_s_spectral/w4_independent_n15/outputs/01_n15_evolution.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase65/pod_s_spectral/w4_independent_n15/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase65/pod_s_spectral/w4_independent_n15/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
