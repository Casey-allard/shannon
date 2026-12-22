# Phase 46 / W4 — independent search around D171: NEGATIVE R2 found at n12

**Worker:** `c7-pod-s/c7-s-w4` (task-207, tree-6be26c8968d658d3)
**Write scope:** `runs/phase46/pod_s_spectral/w4_independent_search/` only.

## 0. Breaking result — R2 negative at n12, independently revalidated

- **Best permutation of D171 witness gives `R2 = −.0257393370316725`**
  (below 0, below target `.0132830642853`). Rphi `.6134937233564277`
  (positive), RJ `−.09247457572033069`, Rfull `−.20070418698672698`,
  D=171, rank4, hitting all2,400 nonzero k bad0. Independent second script
  (dense D12 recompute, no permutation shortcut) reproduces
  `R2=−.025739337031672527` within2.5e−16.
- **Also a single-entry edit gives negative R2:**
  row3 col7=5 (0-based index [3,7], 1-based col8) gives
  **`R2=−.012314902274765505`**, Rphi `.6582381080606767`,
  RJ `−.05320755704881153`, Rfull `−.09618511177123912`, D=149, rank4,
  hitting bad0. Independently revalidated.
- These are **counterexamples to the empirical R2>0 conjecture at n12**
  (only if our evaluator convention is the program's R2; baseline D171 and
  Phase44 witness both reproduce all known values exactly). Need prompt
  w1/w2/w3/w5 audit; no Rphi≤0 found (best Rphi `.592597002804` still above
  target `.573899143626` and n9 `.429682791149`).
- Baseline D171 revalidated exactly: D=171,R2=.013283064285295687,
  Rphi=.6382588223950361,RJ=−.0598217110584458,
  Rfull=−.20070418698672698,E=4.128111492897207,
  target=2.4308904905821866,Cfull=.10750839906863438; rank4, hitting2400
  bad0, K9 hitting342 true.

## 1. Negative-R2 witnesses

### A. Best permutation (from D171 witness)

Permutation `[0, 1, 3, 4, 9, 11, 6, 7, 8, 5, 10, 2]` applied to columns of
D171 witness. Full K12 rows in `outputs/02_verify_negative.json`
(`best_perm.K`); equivalently:

```
[[4,5,5,2,4,0,1,3,4,1,0,0],
 [5,3,5,5,2,0,5,3,1,6,0,4],
 [0,0,0,0,2,0,1,2,3,0,0,0],
 [0,0,0,0,1,3,5,0,0,0,2,0]]
```

D171, rank4, hitting all2400 nonzero bad0. R2 `−.025739337032`,
Rphi `.613493723356`, RJ `−.092474575720`, Rfull `−.200704186987`.

This is a pure coordinate reordering of the same hitting subspace (so
hitting/rank/D size unchanged); **R2 order dependence produces negative
value**. R2=RJ+gap_sum checked (`2.5e−16`).

### B. Best single-entry edit [3,7]=5 (from D171)

K rows (`outputs/02_verify_negative.json` `best_single_edit.K`):
```
[[4,5,0,5,2,1,1,3,4,4,0,0],
 [5,3,4,5,5,6,5,3,1,2,0,0],
 [0,0,0,0,0,0,1,2,3,2,0,0],
 [0,0,0,0,0,0,5,5,0,1,2,3]]
```
D149, rank4, hitting bad0; R2 `−.012314902275`, Rphi `.658238108061`,
RJ `−.053207557049`, Rfull `−.096185111771`.

## 2. Search coverage and other results

- **Permutation search** (D fixed171): 3000 random coordinate permutations +
  2500 swap-hillclimb steps R2 +2500 Rphi. Best R2 found at above perm
  (negative). Best Rphi `.592597002804` at perm
  `[0,1,2,5,6,8,7,4,3,11,10,9]` (R2 `.169548168221`), still above target.
- **Single-entry edits from D171:** all4×12×6=288 tried; 82 had rank4 and
  hitting2400 bad0; all82 evaluated D recomputed. Best R2 is negative edit
  above; best Rphi remains baseline `.638258822395`.
- **All343 shear extensions** of plain K9 bestgap rows (D171 without its
  extra row3 col6=5 edit) + line: evaluated via syndrome decomposition.
  Min R2 `.019390791170` at s=[4,2,2] (matches Phase45 plain pre-edit swap),
  best Rphi `.616798631253` at s=[1,0,6]; baseline s422 R2 `.019390791170`.
  This shear family alone does not include D171's extra row3 edit and does
  not beat D171; no negative in343 shears.
- K9 hitting342 checked true; D171 hits all2400. No Rphi≤0; no R2 below
  `.025739337` found (negative is current best R2).

## 3. Files / independent verification

- [scripts/01_D171_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase46/pod_s_spectral/w4_independent_search/scripts/01_D171_search.py>)
- [scripts/02_verify_negative.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase46/pod_s_spectral/w4_independent_search/scripts/02_verify_negative.py>)
- [outputs/01_D171_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase46/pod_s_spectral/w4_independent_search/outputs/01_D171_search.json>)
- [outputs/02_verify_negative.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase46/pod_s_spectral/w4_independent_search/outputs/02_verify_negative.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase46/pod_s_spectral/w4_independent_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase46/pod_s_spectral/w4_independent_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths. No
finite-only Θ(C7) claim.
