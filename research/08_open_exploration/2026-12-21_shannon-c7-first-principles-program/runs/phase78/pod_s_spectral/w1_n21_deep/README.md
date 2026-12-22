# Phase 78 / Pod S / worker `c7-s-w1` — partial n21 deep anneal from CURRENT D7721 `.946897810168`

**Write scope:** only `runs/phase78/pod_s_spectral/w1_n21_deep/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (frozen at wrap; no lower)

Independent full-kernel n21 evaluator (`n21_lib.py` from Phase77; MITM split10+11 D rebuild, full hitting823542, RREF7×21, fast_stats_m3; optional assume_hit only for coordinate-permutation/sign mutations preserving hitting). Multi-start SA/repair seeded from **CURRENT D7721 ordered record `.9468978101681191`** (raw `.9468978101684291`), D7015 `.951555931862`, ordered D7633 `.959411492901`, old D7633 `.964476623869`, D7317 `.969450504133`, D6207 `.972639366614`, D6193 `.984332360393`, D6273 `.988771071439`.
- **Best remains CURRENT D7721 baseline `.9468978101681191`**; independent validation p36.stats `.9468978101681351` (diff1.6e−14; rounding), D=7721, rank7, **full hitting all823542 nonzero bad0**, Z=7.832192218161073, R2=.6035790071966884, R_J≈.416168867292, R_full≈−.468175319139, E[a]=7.4952505068511135, target=4.4136727443008965.
- **No lower candidate than baseline `.9468978101681191` and no R_phi≤0 found** in frozen partial.
- Local coordinate-order hillclimb on D7721 (all210 single swaps): **identity already local optimum** (`01_order_hillclimb.json`; 4.47s).

## 1. Final frozen counts

| run | chain reached/planned | proposals | valid evals | unique valid per-run | best Rphi | best D | sec |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| b `01_n21_state_b.json` |0/16 |289 |156 |161 |.946897810168 |7721 |70.65 |
| c `01_n21_state_c.json` |0/16 |289 |145 |152 |.946897810168 |7721 |78.42 |
| **total saved** | — |**578** |**301** |**313 sum** |**.946897810168** |**7721** | — |

- Main worker was frozen before completing chain0/checkpoint; **no `01_n21_state.json` was written** (no main state/counters to report). b/c chain0 states are distinct saved files; both best remain baseline D7721 raw `.9468978101684291`. No IMPROVED lines in logs. All workers stopped at safe point.
- b chain0 bestchain .947019708 (higher than baseline); c chain0 bestchain .955470365 (higher); globalbest baseline both.
- Seeds verified: current D7721 .9468978101684291 R2 .6035790071971512, D7015 .9515559318618427, orderedD7633 .9594114929008253, oldD7633 .9644766238692446, D7317 .9694505041328032, D6207 .9726393666139064, D6193 .9843323603925587, D6273 .9887710714389462.

## 2. Validated best (`03_validate_best_n21.json`)

K21 best = CURRENT D7721 rows identity (given; stored in state b/c and validation). Independent:
- rank mod7=**7**; full hitting823542 **bad0**; **D=7721** via both full MITM split10+11 and independent split11+10 (`D_match=true`); Z=7.832192218161073.
- independent p36.stats: Rphi=.9468978101681351 (given .9468978101681191; diff1.6e−14; below_current_phase78_baseline=false), R2=.6035790071966884, R_J≈.416168867292, R_full≈−.468175319139, E[a]=7.4952505068511135, target=4.4136727443008965, C_full=.0193415929813917; EC in JSON.
- Full-kernel MITM always; no D-slicing/homogeneous shortcut.

## 3. Limits

Partial stochastic search: only b/c chain0 saved; main no state; not global n21 minimum proof; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `01_anneal_n21.py`, `01_anneal_n21_b.py`, `01_anneal_n21_c.py`, `03_validate_best_n21.py`.
- `outputs/01_n21_state_b.json`, `01_n21_state_c.json`, `01_order_hillclimb.json`, `03_validate_best_n21.json`, `summary.json`, logs `anneal_n21_main.log`, `anneal_n21_b.log`, `anneal_n21_c.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
