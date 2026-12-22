# Phase 39 / W4 — random/greedy systematic 7D hitting search at n21

**Worker:** `c7-pod-s/c7-s-w4` (task-186, tree-6be26c8968d658d3)
**Write scope:** `runs/phase39/pod_s_spectral/w4_random_greedy/` only.

## 0. Bottom line

- Implemented systematic hitting cover search: first7 columns I7, remaining14
  columns c∈F7^7 must cover bad set
  `A={a∈{0,1,2,5,6}^7\{0}: a_i∉{3,4} all i}`, |A|=**78,124**.
- Two randomized greedy cover trials (250 random columns +80 sparse ±1/0
  candidates per step, 14 greedy steps) reached residual bad counts
  **226** and **228** (started78,124; each greedy step covers~2/7 of
  remaining). Local coordinate descent (200 single-entry changes +80 random
  column replacements) reduced best residual to **222**; no zero residual /
  no new hitting systematic matrix found.
- Full verification/known best n21 generators remain those from Phase36:
  direct n12bestR2⊕n9bestR2 R2 `.050201623218`, Rphi1.171275675,
  RJ−.015467806, Rfull.099518007, hitting all823,542 verified; shear baseline
  K18(n9R2²)⊕line R2 `.093832728623`; lead reference other shear
  `.121268174`; n9 min `.006290758767`. No R2/Rphi≤0 or below n9.
- Coverage: 2 greedy trials +280 local residual moves; no new hitting G7×21;
  no R2/Rphi evaluation of new general hitting (none found). No finite-only
  Θ(C7) claim.

## 1. Systematic bad set / greedy search

A 7×21 generator K hitting all nonzero k∈F7^7 can be put in systematic form
K=[I7 | C14] by choosing a basis of columns when the first7 are independent.
With first7 I7, a vector a=(a1..a7) already hits {3,4} in first7 coordinates
unless every a_i∈B={0,1,2,5,6}; the uncovered/bad set is B^7\{0}, size
5^7−1=**78,124**. Need 14 extra columns c_j with a·c_j∈{3,4} for every bad a.

Greedy trial: at each of14 steps generate250 random F7^7 columns +80 random
sparse {−1,0,1} columns; compute dots on currently uncovered bad rows, pick
column covering most; update. Stats:
- seed0 residual **226** after14 steps;
- seed1 residual **228** after14 steps;
- local search from best (single entry changes + random column replacements)
  reached residual **222**; no zero.
Residual222 bad vectors out of78,124 (~0.284%); random greedy cannot close
final gap with14 columns; more structured/backtracking cover needed for
systematic new hitting matrices.

## 2. Known n21 reference values (read-only Phase36)

| candidate | R2 | R_phi | R_J | R_full | hitting |
|---|---:|---:|---:|---:|---|
| direct n12bestR2⊕n9bestR2 (best R2) | **.050201623218** | 1.171275675179 | −.015467806187 | .099518007026 | all823542 true |
| shear K18(n9R2²)⊕line s=0 | .093832728623 | 1.185353812532 | .039606070889 | .087602780826 | all823542 true |
| lead other shear ref | .121268174 | — | — | — | known hitting |
| n9 baseline reference | .006290758767 | .516431574789 | −.020822570100 | .003175784869 | 342 true |

Full 7×21 generator matrices in `outputs/02_summary.json` (known direct and
shear), copied from Phase36 read-only outputs. No new general hitting matrix
from greedy (residual222), so no new R2/Rphi values to report; no drop below
n9 or direct best; no negative.

## 3. Assessment / obstruction

Random greedy + local single changes stuck at residual~222; hitting all
nonzero k in F7^7 is tight. Need structured cover/backtracking or seed from a
known hitting matrix and perform hitting-preserving local column moves (not
found here). General non-systematic random21 columns have ~704 bad expected;
not searched separately. No counterexample to R2 positivity; no finite-only
Θ(C7) claim.

## 4. Files

- [scripts/01_greedy_cover.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase39/pod_s_spectral/w4_random_greedy/scripts/01_greedy_cover.py>)
- [outputs/01_greedy_cover.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase39/pod_s_spectral/w4_random_greedy/outputs/01_greedy_cover.json>)
- [outputs/02_summary.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase39/pod_s_spectral/w4_random_greedy/outputs/02_summary.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase39/pod_s_spectral/w4_random_greedy/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
