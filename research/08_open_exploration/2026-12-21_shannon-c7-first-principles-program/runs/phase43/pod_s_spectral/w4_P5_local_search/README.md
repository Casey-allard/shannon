# Phase 43 / W4 — P5 hitting-line local/coset/mixture search

**Worker:** `c7-pod-s/c7-s-w4` (task-198, tree-6be26c8968d658d3)
**Write scope:** `runs/phase43/pod_s_spectral/w4_P5_local_search/` only.

## 0. Bottom line

- Enumerated all projective lines in F7^5 (2801) and checked hitting of
  {3,4}: **1360 hitting lines**. For each, uniform K⊥ crystal dim1
  (support7^4=2401) evaluated exactly via D5∩K⊥ prefix recursion.
- **New lower line-crystal minima than the reference line (1,2,3,0,0):**
  - best R2 line `[0,1,3,2,2]` (and permutations): **R2=1.286922578024**,
    Rphi=1.501033679800, RJ=1.235223732407, Rfull=1.406787399908,
    D_size=33, E=2.315848214160,target1.363716413939,C_full=.062630442708;
  - best Rphi line `[1,3,2,2,2]`: **Rphi=1.486162931279**,
    R2=1.306001904161, RJ=1.244529935737, Rfull=1.451641301183,
    D_size=33,E=2.421208183428,target1.425758959985,C_full=.056280888419;
  - reference line `(1,2,3,0,0)`: R2=1.488450032659,
    Rphi=1.632356445116 (matches assigned baseline), D=27.
- **Coset-simplex local mixtures/kernel perturbations:** for each of three
  lines (reference, best R2, best Rphi), scanned 6 nonidentity cosets ×7 ε
  plus 100 random Dirichlet q over the 7 K-cosets =142 tests each (426
  total). All mixtures strictly increased R2 and Rphi; baseline δ0 remains
  local min along every coset direction.
- **Distinct-line crystal mixtures:** 3 pairs (top R2, top Rphi, reference)
  ×5 t=.1,.25,.5,.75,.9 =15 arbitrary-P5 evaluations; all much worse
  (R2 1.53–2.02, Rphi1.77–2.21). No improvement.
- **Known n5 product baseline H×p2: R2=.392719957157,Rphi=.584176013899**
  remains much lower than all line/coset/mixture points found here; our
  best line R2 1.2869/Rphi1.4862 does not beat product; **no R2/Rphi≤0,
  no drop below product min, no counterexample.** No finite-only Θ(C7) claim.

## 1. Method / coverage

- D5=243 vectors in {0,±1}^5, weights u1^{wt}; for dim1 hitting K uniform
  K⊥: D5∩K⊥, sequential prefix collision recursion for EC_i/Elog/Ephi,
  R2,Rphi,RJ,Rfull,E,target,Cfull.
- Projective line scan: 2801 directions; hitting if every t∈F7* has some
  coordinate tk_i∈{3,4}; 1360 hitting; full scan0.66s. All values saved in
  `outputs/01_p5_lines_cosets.json` (`line_crystals`).
- Coset-simplex: p(x)=q(Kx)/|K⊥|, K dim1, 7 cosets; rows over
  D5 syndromes; 142 fast tests per line.
- Pair mixtures: arbitrary p=(1−t)p_lineA+t p_lineB, exact row
  q(y|x)=p_yW_xy/θ^-5 normalized; support~4753; 15 evals.

## 2. Results table

| candidate | D/support | R2 | R_phi | R_J | R_full |
|---|---:|---:|---:|---:|---:|
| reference line (1,2,3,0,0) | 27 | 1.488450032659 | 1.632356445116 | 1.488450032659 | 1.488450032659 |
| **best line R2 [0,1,3,2,2]** | 33 | **1.286922578024** | 1.501033679800 | 1.235223732407 | 1.406787399908 |
| **best line Rphi [1,3,2,2,2]** | 33 | 1.306001904161 | **1.486162931279** | 1.244529935737 | 1.451641301183 |
| best coset q (all three lines) | — | equals line base | equals line base | — | — |
| best distinct-line pair mixture | ~4753 | 1.533828476836 (t=.1) | 1.774618626074 (t=.1) | — | — |
| prior product H×p2 n5 | — | .392719957157 | .584176013899 | — | — |

No line-baseline/product crossing; no R2/Rphi≤0. Coset local perturb at
δ0 strictly increases both objectives; pair mixtures are humps.

## 3. Status / obstruction

P5 LP vertices from Phase42/43 w1/w2 were not available in time (w2 P5 probe
timed out at180s; no vertex); no new P5 random vertex evaluation here.
Our search covers all dim1 hitting-line crystals, coset-simplex local
perturbations around three best lines, and 3 distinct-line mixture pairs.
P5 product H×p2 remains known min; reaching below .39272 would require
non-line/product LP vertices or more general feasible P5 points. No
finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_p5_lines_cosets.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase43/pod_s_spectral/w4_P5_local_search/scripts/01_p5_lines_cosets.py>)
- [outputs/01_p5_lines_cosets.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase43/pod_s_spectral/w4_P5_local_search/outputs/01_p5_lines_cosets.json>)
- [outputs/02_p5_line_pairs.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase43/pod_s_spectral/w4_P5_local_search/outputs/02_p5_line_pairs.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase43/pod_s_spectral/w4_P5_local_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase43/pod_s_spectral/w4_P5_local_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
