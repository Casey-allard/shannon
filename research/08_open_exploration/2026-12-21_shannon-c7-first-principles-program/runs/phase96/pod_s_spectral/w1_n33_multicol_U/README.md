# Phase 96 / Pod S / worker `c7-s-w1` — multi-column U search for F2 n12×n21→n33: no lower (frozen partial)

**Write scope:** only `runs/phase96/pod_s_spectral/w1_n33_multicol_U/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Formula exact from n12 full spectrum, D21 weights.

## Bottom line (frozen partial at wrap; no lower)

- Exact n12 coset spectrum (Phase95 w2) R12min=**.5555363850365973** at tcode686/1715; R12(0)=.5590882802865407; D21 partner weights p21; R21base=.9468978101681351; lower bound R21base+R12min=**1.502434195204?** (see JSON exactly), current best n33 record1.5042213188829896, room~.001787.
- **Rank1/dense-functional search:** 12,121 evals (all21 unit seeds +100 random dense a +8 SA restarts×1500); best a=e10, v=[0,0,0,2], avg .5573235087191744 (single-col avg .5573235087191935 rounding); **no rank1 improvement**; rank1 best Rphi=1.5042213188873095 formula (direct full Phase95 validation1.5042213188829896; difference rounding / R21base source). Best remains Phase95 single-column record.
- **General multi-column U SA/ILS:** 3 workers main/b/c each **36,080** evals = **108,240 total** (80 chains×450 proposals); all completed; **no IMPROVED history; archive top20 per worker baseline best; best remains U only col10=[0,0,0,2] avg=.5573235087191935,Rphi=1.5042213188829896**. No lower multi-column candidate found. Times ~20.88s,20.80s,20.75s.
- **Coordinate descent attempt:** `scripts/03_coordinate_descent.py` failed before any evaluation due a missing `import math` (log `outputs/coordinate_descent.log` saved; fixed line not rerun before wrap); **no coordinate-descent result**; not claimed. Greedy multi-column/structured search therefore incomplete.
- **No new n33 record; no propagation**; best remains Phase95 U col10=[0,0,0,2], K33=[[U,K12],[K21,0]], D1,158,705, rank11, hitting all7^11−1=1,977,326,742 bad0 (triangular theorem), Rphi1.5042213188829896. Lower bound shows room≤.001787 remains unexplored by incomplete methods.

## 1. Counts/timings

| part | evals | best avg | best Rphi | notes |
| :--- | ---: | ---: | ---: | :--- |
| rank1/dense-functional search |12,121|.5573235087191744|1.5042213188873095 formula|no improvement; best single col j10 t=[0,0,0,2]|
| multi-column SA main |36,080|.5573235087191935|1.5042213188829896|80 chains×450; no IMPROVED|
| multi-column SA b |36,080|.5573235087191935|1.5042213188829896|same|
| multi-column SA c |36,080|.5573235087191935|1.5042213188829896|same|
| **total SA** |**108,240** |**.5573235087191935** |**1.5042213188829896** |frozen; no lower|
| coordinate descent |0 (error)|—|—|missing math import; not run|

- Objective eval avg_U ~561µs (D21×U targets 7721×4, encode base7, dot p21 with R12). Proposal mix: single/two entry edits, random column vector, column add/shear, column swaps, row additions, column copy from archive, random sparse starts/restarts, single-col perturb starts; T0 {.0003,.0008,.0015,.003}; no history entries.
- States saved distinct `02_state.json`, `_b.json`, `_c.json`; all complete=true, archive top20 baseline/same avg; logs saved.

## 2. Limits

- No lower found in completed rank1 + 108,240-eval general SA. Coordinate descent and structured/greedy multi-column searches not completed; lower bound room~.001787; no claim of global no-lower. No Rphi≤0; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `n24_lib.py`, `n9_search_lib.py`, `n12_search_lib.py`, `01_search_multiU.py` (rank1), `02_multicol_sa.py`, `03_coordinate_descent.py` (failed pre-eval).
- `outputs/01_rank1_search.json`, `02_state.json`, `02_state_b.json`, `02_state_c.json`, `summary.json`; logs `multicol_sa_main.log`, `multicol_sa_b.log`, `multicol_sa_c.log`, `coordinate_descent.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
