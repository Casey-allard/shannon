# c7-e-w4 — Phase 62: deep anneal/evolution from newest D153 record; no improvement below .559088280290

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 62; same roster) |
| Target | verify newest D153 record; longer multi-start anneal/evolution + swaps/edits/order from it; exact Rφ; seek below `.559088280290` or ≤0 |
| Status | **No new best, no Rφ below record, no Rφ≤0.** Newest D153 baseline verified exact: rank4, hitting bad0/2400, **D153**, **Rφ `.5590882802896155`**, R2 `.334066366978966`, R_J `.251794567452629`, R_full `−.144404680290202`, E4.029036883451. All66 swaps and all288 edits checked (rankfail0, hitfail165, **123 feasible**); minimum grid Rφ `.559097191660` = baseline grid value (no improvement). Permutation hillclimb 0 improving swaps; SA 8×120=960 trials no below baseline. Evolutionary search: pop28, **59 generations**, 3,418 proposals, **2,229 unique evaluations**, cache322, rankfail249, hitfail2012, elapsed42.1s; best grid/exact remains D153 baseline `.5590882802896151`; no new best. EOH out of scope; corridor unchanged. |

## 1. Baseline verification

Rows from PHASE61/62 synthesis:
`[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],
[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]`.
Rank4, brute hitting bad0/2400, D=153 via MITM6+6; exact scalar φ:
Rφ `.5590882802896155`, R2 `.33406636697896586`, R_J
`.2517945674526287`, R_full `−.14440468029020215`, E
`4.029036883450887`; matches record `.5590882802896–.622` to 1e−12.
`scripts/01_deep_search.py`, `outputs/deep_search.json`.

## 2. Neighborhoods and permutation search

- **All66 swaps:** D153 invariant; min grid Rφ `.5590971916603635`
  (= baseline grid value; baseline exact .559088280290; grid offset
  ~8.9e−6); no swap below exact record; no Rφ≤0.
- **All288 single-entry edits:** rankfail0, hitfail165, **feasible123**
  evaluated; min grid Rφ `.5590971916603631` same baseline grid; min R2
  `.330688728568` positive; no below-record/negative.
- **Greedy swap-permutation hillclimb:** 0 improving neighbors.
- **Permutation SA:** 8 restarts×120 swap trials=960; best grid
  `.5590971916603635` (no below baseline).

## 3. Evolutionary general rank4 search

Seeds newest D153 (grid .559097), old D153 base `.565023`, D171 `.631184`,
D149 `.658238`. Population28 elites6; mutations multi-entry edits ±1/±2,
row replacement/row+random, column swaps/shears, coordinate permutations,
crossover; every candidate RREF/rank4/hitting/D-trie; cache. Budget42s:
- **59 generations**, **3,418 proposals**, **2,229 unique evaluations**,
  322 cache hits, rankfail249, hitfail2012.
- Best grid `.5590971916603631`, best exact `.5590882802896151` (same
  newest D153 baseline rows); no lower Rφ encountered in any generation.
- No new best, no below `.559088280290`, no Rφ≤0, no new negative R2
  (minimum R2 among feasible edits `.330688728568` positive).

## 4. Coverage / status

Substantial budget completed: all66 swaps, all288 edits (123 feasible),
exhaustive swap hillclimb, 960 SA trials, 59-generation population28
evolution with2,229 unique evals (~42s). Search non-exhaustive over
Grassmannian [12 choose4]_7; stochastic, no global-min claim. Record
`.559088280290` stands; no Rφ≤0; no uniform proof; no unconditional Θ
claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_deep_search.py` → `outputs/deep_search.json`, `.log`
Read-only inputs: newest D153 rows, old seeds, prior record values. Only
this member dir written; no pycache; no git.
