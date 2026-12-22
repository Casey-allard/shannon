# Phase 67 / Pod S / worker `c7-s-w1` — new n15 R_phi record `.700007271217` (D451)

**Write scope:** only `runs/phase67/pod_s_spectral/w1_n15_deep/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## HEADLINE — new n15 R_phi record

**R_phi = 0.7000072712166161** (independent p36.stats validation), **D=451**, **rank5**, hitting all16806 nonzero coefficients **bad0**, order identity. Improves Phase65 D539 record `.7019461729036869` by **.00193890168707**.
Full validated values (`03_validate_deep_best.json`):
- **R_phi=.7000072712166161**; **R2=.4257401471622124**; **R_J=.33071044732193844**; **R_full=−.16227928678795545**; **E[a]=5.028424058018903**; **target=2.9610508936797304**; **C_full=.060884807185510065**; **Z=4.349988393135243**; EC in JSON.
- Source: **variant b**, chain2 step18 (`02_deep_n15_state_b.json`, best raw .7000072712166232); variant c separately found same score region `.7000072712166241` at chain2 step153. Validated rank5/bad0/D451/Z above.

Best K15 rows (RREF, identity order):
```
[[1,0,0,0,0,2,0,0,0,0,0,4,2,0,0],
 [0,1,0,0,0,0,3,5,6,2,0,0,0,1,0],
 [0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],
 [0,0,0,1,0,0,0,5,0,0,4,0,0,0,0],
 [0,0,0,0,1,0,0,0,2,5,0,0,3,2,2]]
```
(variant c alternate same score rows in `02_deep_n15_state_c.json`/log.)

## 1. Search coverage (partial at checkpoints)

`02_deep_n15.py` + variants b,c seeded from n15newrecord D539, n15c_record D563, n15main_record D445, old n15/D141 products, n9⊕n6min, n9⊕L3⊕L3, n6⊕n9; mutations single/two-entry, column swaps/perms, crossover,row replacement; hitting repair; SA T{.004,.008,.015,.025}; archive diversity cap3 per (D,round Rphi), max300. Stopped at urgent request after improvements; states complete=false.

| run | chain reached/planned | proposals | valid evals | unique valid per-run | best Rphi | D | sec |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| main `02_deep_n15_state.json` |2/30 |4,253 |536 |536 |.701946172904 |539 |50.65 |
| **b** `02_deep_n15_state_b.json` |2/20 |4,073 |509 |512 |**.700007271217** |**451** |47.45 |
| c `02_deep_n15_state_c.json` |2/20 |4,073 |531 |529 |**.700007271217** |**451** |47.82 |
| **total** | — |**12,399** |**1,576** |**1,577 sum** |**.700007271217** |**451** | — |

Local coordinate order check on old D539 record: all105 single swaps + hillclimb found **identity order already local optimum** (no improvement; `01_order_local_best.json`). D451 new record order identity; exact order DP not run.

## 2. n18 propagation candidate

Additive n15new(D451) ⊕ L3 predicted (not independently constructed in this urgent phase): **R_phi=.8524979341702665**, R2=.5069913582508654, R_J=.4119616584105908, R_full=−.08102807569930287, E[a]=5.7926720211301035, target=3.411087940685448, C_full=.035790962378053015, **D=1353**, Z=5.83694656835274. This would improve Phase66 n18 `.8544368358573391` by `.00193890168707`; needs independent product validation in follow-up.

## 3. Validation / limits

- Independent `03_validate_deep_best.py`: rank5, hitting16806 bad0, split7+8 D451, p36.stats values above; Z direct sum4.349988393135243. No R_phi≤0; search partial and stochastic; no global n15 minimum proof; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n15_lib.py`, `02_deep_n15.py`, `02_deep_n15_b.py`, `02_deep_n15_c.py`, `03_validate_deep_best.py`; local order inline output `outputs/01_order_local_best.json`.
- `outputs/02_deep_n15_state.json`, `_b.json`, `_c.json`, `03_validate_deep_best.json`, `summary.json`, logs `deep_n15_main.log`, `deep_n15_b.log`, `deep_n15_c.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
