# Phase 61 / Pod S / worker `c7-s-w1` — anneal from D153: new n12 R_phi record `.559088280290`

**Write scope:** only `runs/phase61/pod_s_spectral/w1_anneal_D153/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## HEADLINE — new n12 R_phi record

**R_phi = 0.5590882802896164**, D=153, rank4, hitting all2400 bad0. This is **below the D153 record `.5650165430592486` by `.005928262769632`** and below D141 `.5692533082091198` by `.010165027919503`.

Best RREF K12 rows (order identity `[0,1,2,3,4,5,6,7,8,9,10,11]`):
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
Direct validation (`04_exact_order_best.json`):
- rank mod7 = **4**; hitting all2400 nonzero coefficients: **bad=0**; direct full D12=3^12 enumeration: **D=153**.
- exact subset DP over all12! coordinate permutations on this D set: **min R_phi = .5590882802896164 at identity order** (identity order optimal for Rphi); DP pre-target value 2.9316374381884285.
- **R2 = .3340663669789663**; **R_J = .25179456745262874**; **R_full = −.1444046802902026**; **E[a] = 4.029036883450887**; **target = 2.372549157898806**; **C_full = .10772813676838937**; EC per level in JSON.
- Provenance: emerged during diversity-aware multi-restart anneal `02_anneal_diverse.py`, **chain12**: step357 R_phi .5642645029619131, step522 .5590890781859188, step711 **.5590882802896218** (validated .5590882802896164). New subspace (not the old D153 K rowspace), same D size153; ancestry D153 seed family, 36 SA chains + repair/random hitting. Improvement vs old D153 confirmed by independent evaluator/direct enumeration.

## 1. Search setup

- Reused Phase60/61 fast evaluator: vectorized hitting check over2400, RREF canonicalization, 6+6 split D-builder, `fast_stats_m3.py` m≤3 φ stats.
- Seeds: old **D153_record** (RREF rows above), D141 best/orig, D171, D149 edit/nonsemi, D123 n9×L3, D121 n6², Kstar², K6r²; plus random penalty-annealed hitting subspaces (9 random hits found from20 trials).
- **Diversity-aware multi-restart SA (`02_anneal_diverse.py`, complete 163.18 s):** 36 chains ×1400 steps +20 random penalty annealing trials (1200 steps each); proposals **74,446**, valid evaluations **22,165**, unique valid RREFs **21,701**; archive diversity cap3 per (D,rounded Rphi), max300; mutation mix single/two-entry, column swap/perm, crossover, row replacement; invalid proposals repaired by random wall-climb reducing hitting bad count; SA temperatures {0.004,.008,.015,.025} down to1e−5; periodic JSON checkpoint `02_anneal_state.json` (complete=true).
- Preliminary non-diversity `01_anneal.py` run was stopped after ~6,599 iterations when archive was D153-only, then replaced by the above complete diverse run.
- Archive top50 in final state all D=153 (several D153-family subspaces/orders); no R_phi≤0 seen.

## 2. Validation files

- `03_validate_best.py`/`03_validate_best.json`: independent rank/hitting/direct full D12 stats for best.
- `04_exact_order_best.py`/`04_exact_order_best.json`: direct validation + exact12! order DP; min_Rphi identity `.5590882802896164`; DP also records min_R2 and min_R_J orders (their Rphi higher .68078); EC/DP values in JSON.
- Values match independent evaluator/direct enumeration to ~1e−14; compare previous D153 `.5650165430592486` (our evaluator reproduces `.565016543053` within ~7e−12 rounding) — improvement .005928 is far above numeric noise.

## 3. Caveats

- Stochastic/evolutionary search, not exhaustive over all rank4 hitting subspaces; no claim of global n12 minimum beyond this found record; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.
- Old D153 record target was `<.5650165430592486`; new record `.5590882802896164` satisfies it. Further search could continue from this new K12.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `01_anneal.py` (preliminary diversity run), `02_anneal_diverse.py` (final complete search), `03_validate_best.py`, `04_exact_order_best.py`.
- `outputs/02_anneal_state.json` (final complete state/archive), `03_validate_best.json`, `04_exact_order_best.json`, `summary.json`, `anneal_diverse.log`, plus preliminary `01_anneal_state.json`/`anneal.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
