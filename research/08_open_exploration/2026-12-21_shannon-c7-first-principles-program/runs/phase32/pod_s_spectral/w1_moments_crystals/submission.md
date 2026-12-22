# Phase 32 submission — `c7-s-w1`: moments/support of Y_i=−ln C_i across crystals

**Scope:** Phase 32, Pod S, task-165. Write scope only this directory.
**Verdict:** baseline validated against w2/w5 to ≤5.3e−13; raw/central moments, skewness, support/min/max computed for n9 baseline/bestRphi/two direct sums and n6 lead/K*. Every C_i≥1/3 (Y_i≤ln3); min C=.455594419, max Y=.786152296<ln3; no violation. n12 skipped (too expensive without trie DP). No finite-only Θ claim.

## 1. Baseline validation + raw moments

Atoms over interior x-prefix projection and prefix draws with weights (1/m)·prefix_prob (correct weighting). Validation maxdiff EC2.88e−13, μ4.29e−13, var4.28e−13, κ3 5.28e−13.

| i | μ | E[Y²] | E[Y³] | var | skewness | Cmin | support |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | .430449407248 | .185286692200 | .079756546829 | 0 | 0 | .650216817 | 1 |
| 1 | .201015804015 | .045206064762 | .011497062500 | .004798711299 | +1.446049 | .714205544 | 2 |
| 2 | .510114940819 | .290139535937 | .165604549805 | .029922283090 | −2.497611 | .530629349 | 3 |
| 3 | .200706920045 | .041740756806 | .008975028470 | .001457489052 | +.221295 | .780326806 | 3 |
| 4 | 0 | 0 | 0 | 0 | 0 | 1 | 1 |
| 5 | .313551501677 | .110927798169 | .039946488059 | .012613253965 | −1.937696 | .639961283 | 3 |
| 6–8 | 0 | 0 | 0 | 0 | 0 | 1 | 1 |

κ3 `[0,.000480695426,−.012927569734,.000012313453,0,−.002744899079,0,0,0]`; support `[1,2,3,3,1,3,1,1,1]`; sums Σμ=1.655838574, RJ=−.020822570, R2=.006290759, Rphi=.516431575.

## 2. Other crystals summary

| crystal | n | D | min C_i | max Y_i | RJ | R2 | Rphi | C<1/3? |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| n9_baseline | 9 | 39 | .530629349 | .633691526 | −.020822570 | .006290759 | .516431575 | no |
| n9_bestRphi | 9 | 41 | .455594419 | .786152296 | .202629573 | .261451488 | .429682791 | no |
| n9_orbit6_direct | 9 | 39 | .488815138 | .715770901 | .186899978 | .271504684 | .481310714 | no |
| n9_orbit5_direct | 9 | 33 | .523589724 | .647046870 | .060853091 | .111998319 | .480685241 | no |
| n6_lead | 6 | 13 | .488815138 | .715770901 | .105648767 | .190253473 | .328820051 | no |
| n6_orbit5 | 6 | 11 | .523589724 | .647046870 | −.020398120 | .030747108 | .328194578 | no |

No violation of C_i≥1/3/Y_i≤ln3: global min C=.455594419>.333333; max Y=.786152296<ln3=1.098612289; all `C_violation_levels=[]`. Full per-level raw E[Y],E[Y²],E[Y³], var, skewness, κ3,κ4, min/max C_i,Y_i, histograms in `01_moments_crystals.json`.

## 3. Limits/files

n12 order-min K*⊕K* not computed: projection image dim8 (7^8=5.76M)×D121 too heavy without trie/DP optimization; skipped. Deterministic levels detected by sampling and match known; all numeric. Files: `scripts/01_moments_crystals.py`; outputs `01_moments_crystals.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
