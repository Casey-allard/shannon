# Phase 81 / Pod S / worker `c7-s-w1` — n27 D84931 order swaps: no lower Rphi; secondary R2/RJ improved

**Write scope:** only `runs/phase81/pod_s_spectral/w1_n27_swaps/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. **Order only:** all candidates are coordinate permutations of same K27; no D/rank alteration; full D set84931 evaluated (no D slicing/undercount).

## Bottom line

Current n27 = n21(D7721) ⊕ n6best(K6min), K27 rows from Phase79 w1; identity block order [0..26]; rank9,D84931,Z14.101930717569086. Full D set = product D21×D6 (complete84931 codewords), weights exact.
- **All C(27,2)=351 single swaps evaluated:** min Rphi = **1.2437452145074177** (safe) vs baseline safe 1.2437452145074186 — difference −9e−16 (tie/rounding), swap(9,10) gives R2=.7755337971431153,RJ=.5620598867407862. **No lower R_phi than baseline.**
- **Steepest-swap hillclimb Rphi:** local optimum at **iter0**; no single swap lowers baseline beyond numerical noise.
- **Random transposition SA partial:** frozen at **200/400 iters**, distinct evaluated547, no improvements beyond baseline (best SA remains baseline; current SA state Rphi1.247717); no saved further gains.
- **Secondary objective:** swap(5,12) order `[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20,21,22,23,24,25,26]` gives **best R2=.5165361907777566** and **best RJ=.33752006026737025** (vs baseline .7755337971431153/.562059886740788), but its Rphi=**1.3384265647393576** > baseline; not a lower-Rphi record.
- **No Rphi≤0; no lower candidate validated; no finite-only Theta.**

## 1. Seed/direct validation (`01_seed_validation.json`)

- K27 rows: first7=current n21(D7721) rows padded6 zeros, last2=[0^21|K6min rows]; rank9.
- Full D set D84931 built as D21×D6 complete Cartesian; Z14.101930717569086.
- Direct p36 stats baseline: **Rphi=1.2437452145094783**, R2=.7755337971460774, R_J=.5620598867441311, R_full=−.42000420806011984, E_a=9.265642064456992, target=5.456190130131173, C_full=.006498486846214761 (7.69s).
- Order-safe vectorized stats (contiguous remapped prefix ids, avoids int64 overflow; full D): Rphi1.2437452145074186,R2=.775533797142? exact .7755337971431153,RJ .562059886740788; safe-vs-p36 diffs Rphi −2.06e−12,R2 −2.96e−12,RJ −3.34e−12; used for ranking, final baseline p36 reported.
- Hitting theorem (unchanged by coordinate permutation): factors n21 full hitting823542 bad0 and n6 full hitting48 bad0; K27 blockdiag rank9; total7^9=40,353,607, nonzero40,353,606 all hit bad0 (OR theorem). Seed D full set; no D slice.

## 2. Coverage / timings

| stage | evals | best Rphi | notes |
| :--- | ---: | ---: | :--- |
| baseline identity |1|1.2437452145074186 safe / 1.2437452145094783 p36|rank9 D84931|
| all C(27,2)=351 single swaps |351|1.2437452145074177 (tie −9e−16)|min ties baseline; bestR2/RJ secondary swap(5,12)|
| steepest-swap Rphi hillclimb |0 extra beyond swaps|1.2437452145074186|local optimum iter0|
| random transposition SA partial |200 iterations (frozen)|1.2437452145074186|no gains; distinct evaluated547; SA current Rphi1.247717|
| **distinct orders evaluated** |**547**|**baseline/rounding**|no lower|

- Timings: seed validation7.95s total (build0.11s, p367.69s); all351 swaps56.6s; SA partial to iter200 cumulative98.35s. Full safe evaluation~0.13s/order.
- All top candidates saved in `02_single_swaps.json` (all351 records + top30 Rphi/top10 R2/RJ); `03_hillclimb_rphi.json`; `04_sa_swap_partial.json`; consolidated `summary.json`.

## 3. Candidate validation / limits

- **No Rphi<baseline candidate found** (only tie at −9e−16 within floating noise). Therefore no new witness beyond baseline; baseline full D/rank/hitting already validated direct/p36.
- Secondary order witness can be formed K27[:,swap(5,12)]; Rphi higher, R2/RJ lower; saved for reference in outputs; no record claim.
- Partial stochastic SA only (200/400 iters); no global27! order proof; no rho≤0; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `n27_lib.py`, `01_seed_validation.py`, `02_order_search.py`.
- `outputs/01_seed_validation.json`, `02_single_swaps.json`, `03_hillclimb_rphi.json`, `04_sa_swap_partial.json`, `summary.json`, `order_search.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
