# Phase 87 / Pod S / worker `c7-s-w1` — deep structural/order search on n9 D41: no lower Rphi

**Write scope:** only `runs/phase87/pod_s_spectral/w1_n9_gauge_sa/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Target CURRENT n9C1 K9 rows given, rank3. Independent full-kernel evaluator: baseline **D=41, Z=2.4159773526158608, hitting all7^3=343 tuples nonzero342 bad0, Rphi safe=0.4296827911491288** (given .429682791149131; rounding), R2=.26145148765147996, R_J=.20262957313767238, R_full=−.047144442520556495, E_a=2.901287858253706, target=1.7084599282759998, C_full=.18988901942754197.
- **No lower Rphi and no Rphi≤0 found** in frozen searches. Best remains baseline .4296827911491288 safe / .429682791149131 given, D41.
- Every rank3 candidate evaluated with full hitting check all342 nonzero tuples and full-kernel MITM split4+5 D rebuild from full3×9 K; D may change (all archived top candidates D41); no D slicing.

## 1. Exhaustive-order shards (partial, frozen at wrap)

All9!=362880 coordinate-order permutations split across4 processes; **partial total 168,000 permutations evaluated** (42,000 each shard) of362880 (46.3%); fails0; timings ~69s/shard. Best Rphi across all shards remains baseline **.4296827911491288**, D41; **no order permutation lower**.

| shard | n evaluated | best Rphi (all baseline) | best R2 found | best RJ found | sec |
| :--- | ---: | ---: | ---: | ---: | ---: |
|0 |42000 |.4296827911491288 |.09251592367447459 |.06148185224613134 |~69.4 |
|1 |42000 |.4296827911491288 |.09251592367447459 |.06148185224613134 |~69.0 |
|2 |42000 |.4296827911491288 |.09251592367447459 |.06148185224613134 |~69.6 |
|3 |42000 |.4296827911491288 |.09251592367447459 |.06148185224613134 |~68.7 |
| **total** |**168000** |**baseline** |**.09251592367447459** |**.06148185224613134** | — |

- **Secondary minima** found by some order permutation(s): best R2=**.09251592367447459**, best RJ=**.06148185224613134** at order [0,3,1,5,2,4,6,7,8] with Rphi=**.5105623785057414** > baseline .4296827911491288 (both lower than baseline R2 .26145/RJ .20263); secondary only, not lower-Rphi. Orders saved in shard JSON.
- Shards were killed at/after checkpoint40000 each; final shard JSONs at latest40000; no full9! completion claim.

## 2. Structural/gauge SA (`03_state.json`, `03_state_b.json`, both complete40 chains×350 steps)

| worker | complete | proposals | rank_reject | rank3=hit_pass | full MITM D rebuilds | stats | sec |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| main |true |14040 |8405 |5635 |5635 |5635 |14.43 |
| b |true |14040 |8350 |5690 |5690 |5690 |13.94 |
| **total** | — |**28080** |**16755** |**11325** |**11325** |**11325** | — |

- No IMPROVED lines; history empty both; archived top20 per worker all Rphi≥baseline; best baseline D41.
- Proposal mix: single/two-entry edits, column shear, column replacement, column swap/sign/order, random row GL3 gauge, crossover/row replacement, block replacement, coupled twists.

## 3. Propagation / limits

- **No lower Rphi<baseline found**, so n30=n21(D7721)⊕new n9 propagation not triggered; current M+C additive1.3765806013172502 > current B² min1.374969912102; no n30 improvement claim (need Δ>.001610689215, none).
- No R_phi≤0 counterexample; order exhaustive only partial168k/362880; structural partial completion both; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n9_search_lib.py`, `01_seed_validation.py` inline, `02_order_exhaustive.py`, `03_structural_sa.py`.
- `outputs/01_seed_validation.json`, `02_order_shard_0..3.json`, `03_state.json`, `03_state_b.json`, `summary.json`; logs `order_shard0..3.log`, `structural_sa_main.log`, `structural_sa_b.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
