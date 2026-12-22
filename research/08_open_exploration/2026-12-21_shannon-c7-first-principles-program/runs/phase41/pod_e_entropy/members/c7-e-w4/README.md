# c7-e-w4 — Phase 41: P6 formulation verified; full HiGHS random-vertex sampling NOT run (resource/time partial)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 41; same roster) |
| Target | sample random-objective HiGHS vertices of full n6 face P6; evaluate R2/Rφ; seek below n6 `.030747107975`/`.296847404346` or counterexample |
| Status | **PARTIAL: P6 formulation and known-crystal feasibility verified; no HiGHS LP vertices sampled.** `W^{⊗6}p=θ^-6 1` (117649 variables =7^6; W rank5^6=15625; 117649 equality rows redundant; p≥0). Sparse W nnz=3^6*7^6=**85,766,121** (~.686 GB values alone; CSR values+indices >1GB). No LP run completed; no vertex R2/Rφ values, no below-min/counterexample claim. Baselines remain n6 R2 `.030747107975`/Rφ `.296847404346`. EOH out of scope; corridor unchanged. |

## 1. P6 formulation verification

At u1, `W1=I+u1*Adj(C7)` (3 nnz/row). Face condition for uniform-K⊥
crystals is `W^{⊗6}p=θ^-6 1`; by summing rows, `Σp=1` follows. W has rank
`5^6=15625`; 117649 equality rows are redundant; variables `7^6=117649`,
p≥0. Sparse tensor W has `3^6=729` nnz/row → **85,766,121 nonzeros**
(717MB float64 values; CSR indices+indptr push >1GB). Known crystal K lead
(support K⊥2401) and K* (support2401) evaluated by applying W tensor:
`max|Wp−θ^-6| = 6.5e−19`, l2 residual 1.8e−16 — both exactly feasible.
`scripts/01_P6_setup.py`, `outputs/P6_setup.json`. Formulation matches
earlier phases; no guess of orientation: p index lexicographic base7.

## 2. LP sampling status — honest blocker

**No HiGHS LP solve or random-objective vertex was completed.** Full
formulation is 117649 vars ×117649 equalities with 85.8M nonzeros; building/
solving exceeds the available time/memory window for this member. No reduced
equivalent model was derived. Consequently:
- no random Gaussian/sparse/structured-objective vertices sampled;
- no targeted objectives run;
- no vertex support/basic/R2/Rφ values obtained;
- no counterexample or value below n6 minima.

Prior baselines remain: n6 K* R2 `.030747107975`/Rφ `.328194578`; n6
Rphi-min `.296847404346`; n6 R2-min `.0219554322`; lead K
`.1902534730`/`.3288200509`. No R2/Rφ≤0 known. This is a partial/resource
report, not a proof about P6 vertices.

## 3. Missing work

Need dedicated sparse model/reduced face formulation (Fourier rank15625
constraints instead of117649 rows, or incremental/column-generation) and
HiGHS solves; evaluate vertices with existing n6 D-trie; seek below minima.
No uniform proof; no unconditional Θ claim; EOH out of scope; corridor
unchanged.

## 4. Artifacts

* `scripts/01_P6_setup.py` → `outputs/P6_setup.json`, `.log`
Read-only inputs: prior K/K* bases, u1/theta definitions. Only this member
dir written; no pycache; no git.
