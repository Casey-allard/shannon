# Phase 40 / Pod S / worker `c7-s-w1` — additional general n21 7D hitting covers + metrics

**Write scope:** only `runs/phase40/pod_s_spectral/w1_more_covers/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Ran larger-pool randomized greedy covers of `B^7\{0}` for systematic n21 `G=[I7|C14]`. **Two new hitting generators found and fully verified** (all 823542 nonzero codewords hit {3,4}, bad0; rank7). Both improve on Phase39 G metrics:
- **Trial A (seed20261240, pool20000): D=7151, R2=+.931881780508, R_phi=+1.408874933921**, R_J=.700780356273, R_full=−.573799871539, E[a]=7.686570575840, target=4.526333978660, C_full=.019205970070.
- **Trial B (seed20261241, pool30000): D=9143, R2=+1.041647418551, R_phi=+1.517134308954**, R_J=.767604327509, R_full=−.941527048048, E[a]=8.340031605354, target=4.911132743264, C_full=.018880876488.
- Phase39 G: D9533, R2=1.082317860029, Rphi1.594580738673. w4-reported second cover: D8609, R2≈1.035291962244, Rphi≈1.555506545093. Our trial A is best among these general-cover metrics, but **still far above direct best R2 .050201623218 and n9 R2 .006290758767; no drop, no R2/Rphi≤0**. Rfull negative is allowed relaxation only; H−L21=2.058242447593>0. No finite-only Θ claim.

## 1. Greedy trials (`outputs/01_multi_greedy.json`)

Candidate pools: uniform random F7^7 + sparse support1–4 columns; ties random. Residual trajectory for both A and B: `[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]` (same counts as Phase39, but different selected columns/Gs).
- Trial A `pool20000` (16000 random+4000 sparse), seed20261240, max greedy: **residual0**, 130.89 s.
- Trial B `pool30000` (24000+6000), seed20261241, max greedy: **residual0**, 131.64 s.
- Trial C (top3 randomized, seed20261242, pool20000) started but killed at wrap before completion; no saved result.

## 2. Exact verification and D21 metrics (`outputs/02_eval_new_covers.json`, ~5.6 s total)

For each saved hitting G: full enumeration of all7^7=823543 coefficients → hitting_bad0, rank7; MITM split10+11 D={d∈{0,±1}^21:Gd=0}, max|G Dᵀ mod7|=0; Z=7.832192218161; weights u1^wt; D-trie stats. Full G (7×21), extra columns, D arrays and weight hist saved:

| cover | D | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Trial A | **7151** | 7.686570575840 | 4.526333978660 | .019205970070 | .700780356273 | **.931881780508** | **1.408874933921** | −.573799871539 |
| Trial B | **9143** | 8.340031605354 | 4.911132743264 | .018880876488 | .767604327509 | **1.041647418551** | **1.517134308954** | −.941527048048 |
| Phase39 G (ref) | 9533 | 8.334282935661 | 4.907747566648 | .018688330383 | .786685063193 | 1.082317860029 | 1.594580738673 | −.927891573025 |

Files: `outputs/01_multi_greedy.json`, `02_eval_new_covers.json`, `D_trialA_pool20000_max.npz`, `D_trialB_pool30000_max.npz`, `summary.json`.

## 3. Optimization status / limits

- Multiple independent greedy covers yield different Gs and D sizes; varying column choices at fixed residual0 changes R2/Rphi modestly (best so far trialA .9319/1.4089). This is **not a direct R2/Rphi optimization**; no local column-swap optimization was run due lead wrap. Trial C incomplete.
- All new covers have R2/Rphi huge positive, nowhere near counterexample/drop below direct/n9 minima; Rfull negative is allowed. R_J positive for both; H−L positive. No finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_multi_greedy.py` — optimized multi-trial greedy (BLAS coverage); A/B completed, C killed at wrap.
- `scripts/02_eval_new_covers.py` — full hitting verify, MITM D21, D-trie stats (~2.8 s/cover).
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
