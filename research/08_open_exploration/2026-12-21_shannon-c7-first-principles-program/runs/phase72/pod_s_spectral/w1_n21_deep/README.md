# Phase 72 / Pod S / worker `c7-s-w1` — partial n21 deep anneal from D6207 `.972639366614`

**Write scope:** only `runs/phase72/pod_s_spectral/w1_n21_deep/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (frozen at wrap)

Independent n21 evaluator built (RREF 7×21, two-stage sample/full hitting check all823542, split10+11 MITM D rebuild, fast_stats_m3). Multi-start SA/repair runs were seeded from current **n21 D6207 record .9726393666136804** and other n21 products. Frozen partial after chain0 in each of three distinct workers:
- **Best remains the D6207 baseline `.9726393666136804`** (raw `.9726393666139064`; independent validation `.9726393666137119`), D=6207, rank7, hitting all823542 nonzero **bad0**, Z=7.832192218161072.
- **No lower candidate than `.9726393666136804` and no R_phi≤0 found** in frozen partial.
- Local single-swap coordinate-order check on D6207 (all210 swaps): **identity already local optimum** (`01_order_local.json`).

## 1. Coverage / timings (partial)

| run | chain reached/planned | proposals | valid evals | unique valid per-run | best Rphi | best D | sec |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| main `01_n21_state.json` |0/24 (L400) |406 |187 |189 |.972639366614 |6207 |80.11 |
| b `01_n21_state_b.json` |0/16 (L320) |326 |140 |142 |.972639366614 |6207 |66.08 |
| c `01_n21_state_c.json` |0/16 (L320) |326 |146 |148 |.972639366614 |6207 |61.27 |
| **total** | — |**1,058** |**473** |**479 sum** |**.972639366614** |**6207** | — |

States complete=false; distinct filenames `01_n21_state.json`, `_b.json`, `_c.json` (no racing). Seeds: D6207 baseline; D6193 n15final⊕K6min .984332360392; D6273 n12new⊕n9C1 .988771071439; D5067 n15final⊕2L3 .992466281958. Mutations single/two-entry, column swaps/perms, crossover,row replacement; sample hitting filter2000 coeffs (fast reject) then full823542 for passing candidates; repair by sample wall-climb; SA T {.003,.006,.012,.02}. Search slow because each valid candidate full hitting check ~0.2s; frozen at chain0 checkpoints per wrap.

## 2. Validated best (`03_validate_best_n21.json`)

K21 best = given canonical D6207 rows (K18new6 rows|000 plus row7 [0_18|1,2,3]), identity order.
- rank mod7=**7**; hitting all7^7=823543 coefficient tuples nonzero823542 **bad0**; D split10+11=**6207**; Z=7.832192218161072.
- **R_phi=.9726393666137119** (given .9726393666136804; diff3.1e−14); R2=.6022595675936238; R_J=.452801437160? see JSON; R_full=−.284883336146?; E[a]=7.124091387306; target=4.195111018013183; C_full=.0200359387223895; EC in JSON.
- below_D6207_baseline=false; local order identity optimal.

## 3. Caveats

Partial stochastic search (each worker chain0 only); no global n21 minimum claim; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `01_anneal_n21.py`, `01_anneal_n21_b.py`, `01_anneal_n21_c.py`, `03_validate_best_n21.py`.
- `outputs/01_n21_state.json`, `_b.json`, `_c.json`, `01_order_local.json`, `03_validate_best_n21.json`, `summary.json`, logs `anneal_n21_main.log`, `anneal_n21_b.log`, `anneal_n21_c.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
