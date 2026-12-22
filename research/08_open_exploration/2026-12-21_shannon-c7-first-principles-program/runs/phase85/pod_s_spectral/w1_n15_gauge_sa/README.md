# Phase 85 / Pod S / worker `c7-s-w1` — random-gauge structural/order SA on n15 D563: no lower

**Write scope:** only `runs/phase85/pod_s_spectral/w1_n15_gauge_sa/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Target CURRENT n15final K15 (given), rank5. Independent full-kernel evaluator: baseline **D=563, Z=4.349988393135242, hitting all7^5=16807 tuples nonzero16806 bad0, Rphi safe=0.6874849560509926** (given .6874849560509868; rounding), R2=.4250354480634222, R_J=.3079638415747916, R_full=−.27497497505775037, E_a=5.228641366336081, target=3.078951379573974, C_full=.0605687373390242.
- **No lower candidate and no Rphi≤0 found** in completed searches (order + two structural SA workers). Best remains baseline .6874849560509926 safe / .6874849560509868 given, D563.
- Every rank5 candidate evaluated with **full hitting check all16806 nonzero tuples** and **full-kernel MITM split7+8 D rebuild from full5×15 K**; D allowed to change (all archived top candidates D563); no D slicing. Baseline full MITM9? Actually n15 split7+8; full hit bad0.

## 1. Searches / coverage / timings

### Order search (`04_order_all.json`, completed55.82s)
- all C(15,2)=**105 single swaps** (1.1s): min Rphi .6874849560509921 vs baseline .6874849560509926 — −5e−16 tie/rounding.
- steepest-swap hillclimb Rphi: **local optimum iter0**.
- **3000 random full15 permutations** evaluated: best random Rphi .7010428834953149 > baseline; plus **3000 permutation SA iterations**; no lower.
- best R2 and best RJ across all order candidates are .17694674916724829 and .09821118504815374 at order [0,1,2,13,4,5,6,7,8,9,10,11,12,3,14], Rphi=.8142786866458591 > baseline; not lower-Rphi candidates; distinct evaluated count saved in `04_order_all.json`.
- All order permutations full hitting/D/stats evaluated by `eval_full`.

### Structural/gauge SA (`05_state.json`, `05_state_b.json`, both completed40 chains×250 steps)

| worker | complete | proposals | rank_reject | rank5/hit_pass | full MITM D rebuilds | stats | sec |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| main `05_state.json` |true |10040 |5745 |4295 |4295 |4295 |53.55 |
| b `05_state_b.json` |true |10040 |5776 |4264 |4264 |4264 |53.19 |
| **total** | — |**20080** |**11521** |**8559** |**8559** |**8559** | — |

- `sec_eval` totals ~102.4s; every rank5 candidate hit full117? n15 hitting16806 and D rebuilt full MITM7+8; rank-reject ~57% (structural moves often drop rank below5); hit_reject0 among rank5.
- No IMPROVED lines; `history` empty both; archived top20 per worker all Rphi≥baseline; best baseline D563.
- Proposal mix: single/two-entry edits, column shear, column replacement, column swap/sign, row GL gauge, crossover/row replacement, block column replacement, coupled row+column twists; random row GL5 + coordinate sign flips at chain init and in proposals.

## 2. Validation / additive propagation

- Baseline full verified: K15 rows given; rank5; D=563 split7+8 full F7^5 syndromes; hitbad0; stats above.
- **No lower Rphi<baseline found**, so additive propagation check n30=n15² and n36=n21(D7721)⊕n15 was **not triggered**; no propagation claim/witness needed.
- Secondary objectives: order search best R2 and best RJ are .17694674916724829 and .09821118504815374 at order [0,1,2,13,4,5,6,7,8,9,10,11,12,3,14], Rphi=.8142786866458591 > baseline (secondary minima, not lower-Rphi); structural archive top20 all baseline-best Rphi; no lower-Rphi secondary recorded.
- No Rphi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n15_lib.py`, `n15_search_lib.py`, `01_seed_validation.py` (inline), `02_order_search.py`, `03_structural_sa.py`.
- `outputs/01_seed_validation.json`, `02_swaps.json`, `03_hillclimb_rphi.json`, `04_order_all.json`, `05_state.json`, `05_state_b.json`, `summary.json`; logs `order.log`, `structural_sa_main.log`, `structural_sa_b.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
