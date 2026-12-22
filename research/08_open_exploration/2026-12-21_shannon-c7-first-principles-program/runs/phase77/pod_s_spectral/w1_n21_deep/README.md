# Phase 77 / Pod S / worker `c7-s-w1` — partial n21 deep anneal from CURRENT ordered D7633 `.959411492901`

**Write scope:** only `runs/phase77/pod_s_spectral/w1_n21_deep/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (frozen at wrap; no lower)

Independent full-kernel n21 evaluator (`n21_lib.py` from Phase76: MITM split10+11 D rebuild, full hitting823542, RREF7×21, fast_stats_m3; optional assume_hit only for coordinate-permutation/sign mutations preserving hitting). Multi-start SA/repair seeded from **CURRENT ordered D7633 record `.9594114929005944`** (raw evaluator `.9594114929008253`) plus prior D7633 `.960679731742`, old D7633 `.964476623869`, D7317 `.9694505`, D6207 `.972639`, D6193 `.984332`, D6273 `.988771`.
- **Best remains CURRENT ordered D7633 baseline `.9594114929005944`**; independent validation p36.stats **`.959411492900581`** (diff1.3e−14; within rounding), **D=7633**, rank7, **full hitting all823542 nonzero bad0**, Z=7.832192218161073, R2=.6098371161027742, R_J=.435179188264, R_full=−.494143490134, E[a]=7.539485984017, target=4.43972136265206.
- **No lower candidate than baseline `.9594114929005944` and no R_phi≤0 found** in frozen partial.
- Local coordinate-order hillclimb on current ordered D7633 (all210 single swaps): **identity already local optimum** (`01_order_hillclimb.json`; 5.1s).

## 1. Final frozen counts

| run | chain reached/planned | proposals | valid evals | unique valid per-run | best Rphi | best D | sec |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| main `01_n21_state.json` |0/24 |358 |180 |186 |.959411492901 |7633 |69.14 |
| b `01_n21_state_b.json` |0/16 |288 |142 |147 |.959411492901 |7633 |53.79 |
| c `01_n21_state_c.json` |0/16 |288 |133 |138 |.959411492901 |7633 |49.86 |
| **total** | — |**934** |**455** |**471 sum** |**.959411492901** |**7633** | — |

States complete=false; distinct filenames; no IMPROVED lines in logs; main/c chain0 bestchain .960664454/.960112259 (higher than baseline), b chain0 bestchain baseline .959411493; globalbest baseline all workers. All workers stopped/frozen at safe checkpoints. Seeds evaluated correctly: current .9594114929008253, prev .9606797317420623, old .9644766238692446, baseD7317 .9694505041328032, D6207 .9726393666139064, D6193 .9843323603925587, D6273 .9887710714389462.

## 2. Validated best (`03_validate_best_n21.json`)

K21 best = CURRENT ordered D7633 rows identity (given; in state and validation):
- rank mod7=**7**; full hitting check823542 **bad0**; **D=7633** via both full MITM split10+11 and independent split11+10 (`D_match=true`); Z=7.832192218161073.
- independent p36.stats: Rphi=.959411492900581 (baseline given .9594114929005944; no below beyond rounding; below_current_phase77_baseline=false); R2=.6098371161027742; R_J=.435179188264; R_full=−.494143490134; E[a]=7.539485984017; target=4.43972136265206; C_full=.01934003706397; EC in JSON.
- Full-kernel MITM always; no D slicing/homogeneous shortcut.

## 3. Limits

Partial stochastic search each worker chain0 only; no global n21 minimum claim; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `01_anneal_n21.py`, `01_anneal_n21_b.py`, `01_anneal_n21_c.py`, `03_validate_best_n21.py`.
- `outputs/01_n21_state.json`, `_b.json`, `_c.json`, `01_order_hillclimb.json`, `03_validate_best_n21.json`, `summary.json`, logs `anneal_n21_main.log`, `anneal_n21_b.log`, `anneal_n21_c.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
