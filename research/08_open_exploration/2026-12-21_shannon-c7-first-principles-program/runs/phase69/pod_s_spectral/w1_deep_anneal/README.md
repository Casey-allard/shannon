# Phase 69 / Pod S / worker `c7-s-w1` — deep anneal from FINAL n15 D563 `.687484956051`

**Write scope:** only `runs/phase69/pod_s_spectral/w1_deep_anneal/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## CORRECTION / bottom line

Initial Phase69 runs accidentally still seeded the old D539/D451 records; they are **stopped and renamed `STALE_D539_*`** and are not current. Corrected scripts now **actually seed and evaluate the canonical final Phase67 n15 D563 K15 rows**; logs show `SEED n15finalrecord D563 Rphi .6874849560509926` and globalbest `.687484956051 D563`.
Three corrected partial runs (main2/30 chains, b2/20, c2/20) were frozen at checkpoints for urgent delivery:
- **Best over all corrected runs remains the final D563 baseline `.6874849560509868`** (raw `.6874849560509926`; independent validation `.6874849560509886`), D=563, rank5, hitting16806 bad0, Z=4.349988393135243, R2=.4250354480634133, target=3.0789513795739736.
- **No lower candidate than `.6874849560509868` and no R_phi≤0 found** in corrected partial chains.
- Local single-swap coordinate order hillclimb on D563 (all105 swaps + iterations): **identity is already local optimum** (`01_order_local.json`).

## 1. Corrected search coverage

| run | chain reached/planned | proposals | valid evals | unique valid per-run | best Rphi | best D | sec |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| main `03_deep_final_state.json` |2/30 (L480) |2,854 |574 |575 |.687484956051 |563 |48.19 |
| b `03_deep_final_state_b.json` |2/20 (L420) |2,674 |510 |508 |.687484956051 |563 |42.61 |
| c `03_deep_final_state_c.json` |2/20 (L420) |2,674 |498 |501 |.687484956051 |563 |42.58 |
| **total** | — |**8,202** |**1,582** |**1,584 sum** |**.687484956051** |**563** | — |

States complete=false; search stopped at urgent checkpoints. Seeds include n15finalrecord D563 (used for chain0/1 etc), old D451/D539 records, n15 old products; mutations single/two-entry, column swaps/perms, crossover,row replacement; hitting repair; SA temperatures {.004,.008,.015,.025}; archive diversity cap3 per (D,round Rphi), max300. Old mis-seeded states/logs/scripts retained as `STALE_D539_*` only for audit trail.

## 2. Validated current best (`03_validate_final_best.json`)

K15 canonical final D563 rows (identity order):
```
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
 [0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
 [0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]
```
- Independent split7+8 D rebuild: **D=563, rank5, hitting all16806 nonzero bad0**, Z=4.349988393135243.
- **R_phi=.6874849560509886** (canonical given .6874849560509868; diff2e−15); R2=.4250354480634133; R_J=.30796384157477; R_full=−.27497497505775; E[a]=5.228641366336081; target=3.078951379573974; C_full=.0605687373390242; EC in JSON.
- Below final baseline flag = **False**; no lower candidate found.

## 3. Caveats

- Corrected searches covered only first2 chains of each run before urgent stop; no claim of exhaustive search; rolling hash? rank/hitting exact mod7; old D539/D451 runs do not test final D563 and are explicitly stale.
- No R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n15_lib.py`, corrected `02_deep_n15.py`, `02_deep_n15_final_b.py`, `02_deep_n15_final_c.py`, `03_validate_final_best.py`; `STALE_D539_02_deep_n15_b.py`, `STALE_D539_02_deep_n15_c.py` (stale).
- Current outputs: `03_deep_final_state.json`, `_b.json`, `_c.json`, `03_validate_final_best.json`, `01_order_local.json`, `summary.json`; current logs `deep_final_main.log`, `deep_final_b.log`, `deep_final_c.log`.
- Stale outputs/logs: `STALE_D539_*`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
