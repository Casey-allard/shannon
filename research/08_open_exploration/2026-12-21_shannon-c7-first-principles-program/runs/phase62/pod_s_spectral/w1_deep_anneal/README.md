# Phase 62 / Pod S / worker `c7-s-w1` — deep multi-restart anneal from Phase61 record `.559088280290`

**Write scope:** only `runs/phase62/pod_s_spectral/w1_deep_anneal/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Continued deep/deeper multi-restart simulated annealing + repair + random penalty hitting search from the Phase61 n12 record **K12 .5590882802896164** (D153) and old seeds. **Completed three independent deep runs** (main + variants b,c; a fourth variant d failed immediately on a NumPy seed >2^32−1 and is unused). Across the three completed runs: **351,405 proposals, 97,698 valid hitting evaluations, sum of per-run unique valid RREFs = 95,411** (not cross-run deduped; final top archives only retain top50). **No new lower than `.5590882802896164` and no R_phi≤0 found; the best over all runs remains the Phase61 record**, revalidated here:
- K12 rows (RREF, identity order) = Phase61 record:
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
- **R_phi=.5590882802896164**, R2=.3340663669789663, R_J=.25179456745262874, R_full=−.1444046802902026, E[a]=4.029036883450887, target=2.372549157898806, C_full=.10772813676838937.
- rank4, hitting all2400 nonzero **bad0**, direct full D12 enumeration **D=153**, exact12! order DP confirms **identity order min Rphi .5590882802896164** (`04_exact_order_best.json`; pre-target DP value 2.9316374381884285).

## 1. Completed runs and coverage

Each run uses `01_deep_anneal*.py`: seeds include NEW_RECORD, old D153, D141 best/orig, D171, D149 edit/nonsemi, D123 n9×L3, D121 n6², Kstar², K6r²; random penalty-anneal hitting seeds; 6+6 split D-builder + `fast_stats_m3` vectorized stats; mutation mix single/two-entry edits, column swaps/perms, crossover, row replacement; invalid proposals repaired by hitting-penalty wall-climb; SA temperatures {.002,.004,.008,.015,.025,.04} down to1e−5; archive diversity cap3 per (D, rounded Rphi), max400; checkpoints every~1200 proposals and after chains.

| run | chains×L | proposals | valid evaluations | unique valid RREFs (per-run) | seconds | best Rphi | best D |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| main (`01_deep_state.json`) | 84×1800 +36 random trials | **194,495** | **54,589** | **53,319** | 464.56 | .5590882802896218 | 153 |
| b (`01_deep_state_b.json`) | 44×1400 +14 random trials | 78,455 | 21,802 | 21,312 | 180.44 | .5590882802896218 | 153 |
| c (`01_deep_state_c.json`) | 44×1400 +14 random trials | 78,455 | 21,307 | 20,780 | 179.16 | .5590882802896218 | 153 |
| **total** | — | **351,405** | **97,698** | **95,411 sum** | **824.16** | **.5590882802896164 validated** | **153** |

- Main run checkpoints/complete in `01_deep_state.json`; variants b,c complete. Archives top50 are mostly D153 but include other D sizes: main {153:48,155:2}; b {153:44,143:3,133:3}; c {153:31,143:7,133:3,151:6,141:3}; no Rphi≤0.
- No run found a candidate below `.5590882802896164`; global best identical to Phase61 record (validated difference <1e−12).

## 2. Validation

- `03_validate_best.py`/`03_validate_best.json`: direct independent rank/hitting/full D12 stats on final main best: rank4,bad0,D153,Rphi=.5590882802896164,R2=.3340663669789663,RJ=.25179456745262874,Rfull=−.1444046802902026,Ea=4.029036883450887,target=2.372549157898806,Cfull=.10772813676838937.
- `04_exact_order_best.py`/`04_exact_order_best.json`: exact subset DP over all12!=479M coordinate orders (4096 states): min R_phi=.5590882802896164 at identity order; min R2/ R_J orders recorded in JSON (their Rphi .68078). EC per level in JSON.
- No candidate rank/hitting failure; no lower/counterexample.

## 3. Caveats / limits

- Search is stochastic/evolutionary; 95,411 per-run unique valid RREFs (cross-run dedup not stored) is small compared with all rank4 hitting subspaces; top50 archives are mostly D153 with other D sizes also represented. No global n12 minimum proof; only no improvement found in this deep search. No finite-only `Theta(C7)` claim; corridor unchanged.
- Failed variant d (`01_deep_anneal_d.py`/`deep_d.log`) due NumPy legacy seed 20261262100 >2^32−1; unused.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `base_anneal.py` (imported Phase61 base), `01_deep_anneal.py` (main), `01_deep_anneal_b.py`, `01_deep_anneal_c.py` (variants; d failed), `03_validate_best.py`, `04_exact_order_best.py`.
- `outputs/01_deep_state.json`, `01_deep_state_b.json`, `01_deep_state_c.json`, `03_validate_best.json`, `04_exact_order_best.json`, `summary.json`, `deep_anneal.log`, `deep_b.log`, `deep_c.log`, `deep_d.log` (failed).
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
