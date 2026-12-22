# Phase 82 / Pod S / worker `c7-s-w1` — frozen partial random-gauge structural SA/ILS n24 D23163 (no lower)

**Write scope:** only `runs/phase82/pod_s_spectral/w1_gauge_sa/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (frozen at wrap; no lower)

Target CURRENT n24 = n21(D7721)⊕line(1,2,3), rank8, D23163, p36 Rphi=1.0993884731217918, baseline safe Rphi=1.0993884731213397. Three workers ran random-gauge structural SA/ILS. **Every rank8 proposal was evaluated with the FULL direct hitting check over all7^8=5,764,801 coefficient tuples and a full-kernel MITM12+12 D rebuild from the full8×24 K; no D-slicing/homogeneous shortcut; hitting failures rejected before D/stats; rank<8 proposals rejected.**
- **Best remains baseline n24 Rphi=1.0993884731213397 safe / 1.0993884731217918 p36, D=23163, rank8; NO lower candidate and no R_phi≤0 found** in frozen partial.
- Seed direct hitting each worker: total5,764,801, good_all5,764,800, bad_all_incl_zero1, **bad_nonzero0**; D full MITM12+12=23163. Baseline p36 validated in Phase80; here full safe baseline matches.

## 1. Final frozen counts (latest saved states)

| worker | chain/step | proposals | rank_reject | rank8 evaluated | hit_reject | hit_pass | full hitting checks | D rebuilds | sec |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| main `01_state.json` | 1/18 | 39 | 0 | 39 | 18 | 21 | 39 | 21 | 63.15 |
| b `01_state_b.json` | 2/1 | 42 | 3 | 39 | 19 | 20 | 39 | 20 | 63.62 |
| c `01_state_c.json` | 1/18 | 39 | 2 | 37 | 16 | 21 | 37 | 21 | 62.44 |
| **total** | — | **120** | **5** | **115** | **53** | **62** | **115** | **62** | — |

- Total full coefficient tuples checked = 662,952,115 (115×5,764,801). Hitting pass rate 62/115; structural random edits mostly break hitting; gauge/rowspace-preserving candidates hit pass.
- All states `complete=false`; latest saved main chain1 step18 sec63.15, b chain2 step1 sec63.62, c chain1 step18 sec62.44. No IMPROVED lines in any log; best=baseline each. Top archive20 saved per worker in states; all archived entries D23163 and Rphi≥baseline.
- Proposal mix: single/two-entry edits, random column replacement vector, column add/shear/twist, random row GL/gauge, crossover/row replacement, column swap; each proposal rank-checked; full direct hitting + full MITM D rebuild per rank8 candidate. Random gauge row GL/column perms/signs used at chain init and in proposals; no shortcut used for evaluation.

## 2. Seed validation (`01_state*.json` baseline entry)

- K24 seed rows current n21 rows padded3 zeros + [0^21|1,2,3]; rank8; D full-kernel MITM12+12=23163 (Z10.509473441956603); direct full hitting all5764800 nonzero bad0.
- Safe baseline Rphi1.0993884731213397,R2=.6848302182847448,RJ=.4974200783804106; p36 baseline Rphi1.0993884731217918,R2=.6848302182853816,RJ=.497420078379311 (Phase80). No new candidate to validate.
- Full hitting implementation: precomputed all F7^8 coefficient rows int16, chunked matmul `(C@K)%7`; any coordinate3/4; counts all tuples exactly (~2.8–3.0s/check). Full D rebuild: split12+12 full F7^8 syndrome matching (~0.35s). Stats safe prefix-group (~0.07s).

## 3. Limits

- Partial stochastic search: main/c chain1 only; b chain2 step1; no lower found; hit rejection high; no global n24 minimum proof; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged. No gauge-only invariance shortcut used to skip full hitting/D.
- Seeds/archive states saved distinct: `01_state.json`, `01_state_b.json`, `01_state_c.json`; logs `gauge_sa_main/b/c.log`.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `n24_lib.py` (patched with `hit_bad_full_fast`), `01_gauge_sa.py`.
- `outputs/01_state.json`, `01_state_b.json`, `01_state_c.json`, `summary.json`, logs `gauge_sa_main.log`, `gauge_sa_b.log`, `gauge_sa_c.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
