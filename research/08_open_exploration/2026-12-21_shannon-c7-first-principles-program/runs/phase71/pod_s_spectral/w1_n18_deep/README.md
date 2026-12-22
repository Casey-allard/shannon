# Phase 71 / Pod S / worker `c7-s-w1` — partial n18 deep anneal from D2069 `.820148703660`

**Write scope:** only `runs/phase71/pod_s_spectral/w1_n18_deep/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (frozen partial at wrap)

Independent n18 evaluator built (RREF 6×18, hitting117648, split9+9 MITM D rebuild, fast_stats_m3). Main multi-start SA/repair run seeded from **current n18 D2069 record .8201487036600299** and other n18 seeds reached **chain3/24** before freeze: **650 proposals, 277 valid evaluations, 276 unique valid RREFs, 91.58 s**. **Best remains the D2069 baseline `.8201487036600299`** (independent validation `.8201487036600317`, D2069, rank6, hitting117648 bad0, Z=5.836946568352741, R2=.5210083565049737, R_J=.3715502260713266, R_full=−.3661345472349438, E[a]=6.359843424194516, target=3.7450739710074656, C_full=.03408358381113028). **No lower candidate than .8201487036600299 and no R_phi≤0 found in frozen partial.**
- Local coordinate-order hillclimb on D2069 (all153 single swaps + iterations): **identity already local optimum** (`01_order_local.json`).

## 1. Run details / coverage

- Seeds evaluated: n18_D2069_final .8201487036600725 (D2069), n18_D1689_n15final+L3 .8399756190046617, n18_D1353_D451+L3 .8524979341702839, n18_D1617_D539+L3 .8544368358573569, n18_D1683_n12new+K6min .8559356846309982, n18_D1681_n9best_sq .8593655822982873.
- Main state `01_n18_state_main.json` (copy of `01_n18_state.json`), chain3, complete=false: proposals650, valid277, unique276, seconds91.58; best D2069 baseline.
- **Process/race note:** first launch accidentally ran three identical copies of main (shell variable expansion) all writing `01_n18_state.json`; stopped. Corrected genuine b/c scripts (`01_anneal_n18_b.py`,`_c.py`) were launched with distinct seeds `_b/_c` output names, but frozen before completing chain0, so they produced **no b/c state checkpoint** (logs only show seed/INIT). Only the main D2069-seeded state is valid/current; no b/c lower claim. All saved states are D2069-seeded (not old D539 mis-seed).
- Checkpoints saved after each chain; frozen at safe checkpoint.

## 2. Validated best (`03_validate_best_n18.json`)

K18 best = given canonical D2069 RREF rows (identity order). Direct validation:
- rank6; hitting all117648 nonzero **bad0**; D split9+9=**2069**; Z=5.836946568352741.
- **R_phi=.8201487036600317** (given .8201487036600299; diff1.8e−15); R2=.5210083565049737; R_J=.3715502260713266; R_full=−.3661345472349438; E[a]=6.359843424194516; target=3.7450739710074656; C_full=.03408358381113028; EC in JSON.
- `below_D2069_baseline=false`.

## 3. Limits

Partial stochastic search only (chain3/24); no global n18 minimum claim; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n18_lib.py`, `01_anneal_n18.py`, `01_anneal_n18_b.py`, `01_anneal_n18_c.py`, `03_validate_best_n18.py`.
- `outputs/01_n18_state_main.json` (valid current), `01_n18_state.json` (same main copy), `01_order_local.json`, `03_validate_best_n18.json`, `summary.json`, logs `anneal_n18_main.log`, `anneal_n18_b.log`, `anneal_n18_c.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
