# Phase 76 / Pod S / worker `c7-s-w1` — partial n21 deep anneal from current D7633 `.960679731742`

**Write scope:** only `runs/phase76/pod_s_spectral/w1_n21_deep/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (frozen at wrap)

Independent n21 evaluator (`n21_lib.py`, copied from Phase74 full-kernel MITM) with split10+11 D rebuild and full hitting check823542; optional assume_hit only for coordinate-permutation/sign mutations that provably preserve hitting. Multi-start SA/repair runs were seeded from **CURRENT n21 D7633 ordered record `.9606797317418057`**, old D7633 `.964476623869`, base D7317 `.9694505`, D6207 `.972639`, D6193 `.984332`, D6273 `.988771`.
Frozen partial states:
- **Best remains current D7633 baseline `.9606797317418057`** (raw evaluator `.9606797317418145`; independent validation `.9606797317418145`), **D=7633**, rank7, **full hitting all823542 nonzero bad0**, Z=7.832192218161072, R2=.6198393001165234, R_J=.436234254541, R_full=−.494143490134, E[a]=7.539485984017, target=4.439721362652061.
- **No lower candidate than `.9606797317418057` and no R_phi≤0 found** in frozen partial.
- Local coordinate-order hillclimb on D7633 (all210 single swaps): **identity already local optimum** (`01_order_hillclimb.json`).

## 1. Coverage / timings (partial)

| run | chain reached/planned | proposals | valid evals | unique valid per-run | best Rphi | best D | sec |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| main `01_n21_state.json` |0/24 |357 |163 |165 |.960679731742 |7633 |59.38 |
| b `01_n21_state_b.json` |1/16 |568 |297 |300 |.960679731742 |7633 |120.14 |
| c `01_n21_state_c.json` |1/16 |568 |299 |302 |.960679731742 |7633 |126.07 |
| **total** | — |**1,493** |**759** |**767 sum** |**.960679731742** |**7633** | — |

States complete=false; checkpoints saved distinct; no IMPROVED lines in logs. Seeds included current D7633 record, old D7633 .964476, base D7317, D6207,D6193,D6273. Mutation mix single/two-entry, column swap/perm, scalar column, crossover,row replacement; sample repair; SA T{.002,.004,.008,.015}; archive cap3 per (D,round Rphi).

## 2. Validated best (`03_validate_best_n21.json`)

K21 baseline = CURRENT ordered D7633 rows identity (given in assignment; stored in state/validation). Independent:
- rank mod7=**7**; full hitting823542 **bad0**; **D=7633** via both MITM split10+11 and independent split11+10 (`D_match=true`); Z=7.832192218161072.
- Rphi=.9606797317418145 (given .9606797317418057; diff9e−15); R2=.6198393001165234; R_J=.436234254541; R_full=−.494143490134; E[a]=7.539485984017; target=4.439721362652061; C_full=.01934003706397; EC in JSON.
- below_current_D7633_baseline=false.

## 3. Limits

Partial stochastic search (main chain0, b/c chain1); no global n21 minimum claim; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `01_anneal_n21.py`, `01_anneal_n21_b.py`, `01_anneal_n21_c.py`, `03_validate_best_n21.py`.
- `outputs/01_n21_state.json`, `_b.json`, `_c.json`, `01_order_hillclimb.json`, `03_validate_best_n21.json`, `summary.json`, logs `anneal_n21_main.log`, `anneal_n21_b.log`, `anneal_n21_c.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
