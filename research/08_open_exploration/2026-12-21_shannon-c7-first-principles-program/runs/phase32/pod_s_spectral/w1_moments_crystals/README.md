# Phase 32 / Pod S / worker `c7-s-w1` — per-coordinate moments/support of `Y_i=−ln C_i` across crystals

**Write scope:** only `runs/phase32/pod_s_spectral/w1_moments_crystals/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**Baseline moments verified against w2/w5 to ≤5.3e−13** (`all_match=True`), then per-level raw moments, central moments/skewness, support/min/max computed for n9 baseline, n9 bestRphi, two n9 direct-sum extensions, and n6 lead/K*. **Every tested crystal has every C_i≥1/3, equivalently Y_i≤ln3**; no violation. Global smallest C seen `.455594419` (n9 bestRphi), largest Y `.786152296` < ln3=`1.098612289`. n12 not computed (projection enumeration dim8 too expensive; no trie DP implemented). No finite-only `Theta(C7)` claim.

## 1. Baseline validation and raw moments

Atoms computed over uniform x-prefix projection and prefix draws, weighted `(1/m)·prefix_probability`; correct Phase31 weighting. Baseline validation max diffs: EC 2.88e−13, μ 4.29e−13, var 4.28e−13, κ3 5.28e−13.

n9 baseline D=39; per-level raw moments (E[Y],E[Y²],E[Y³]), μ, var, skewness, Cmin, support:

| i | E[Y]=μ | E[Y²] | E[Y³] | var | skewness | C_min | support |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | .430449407248 | .185286692200 | .079756546829 | 0 | 0 | .650216817 | 1 |
| 1 | .201015804015 | .045206064762 | .011497062500 | .004798711299 | +1.446049 | .714205544 | 2 |
| 2 | .510114940819 | .290139535937 | .165604549805 | .029922283090 | −2.497611 | .530629349 | 3 |
| 3 | .200706920045 | .041740756806 | .008975028470 | .001457489052 | +.221295 | .780326806 | 3 |
| 4 | 0 | 0 | 0 | 0 | 0 | 1 | 1 |
| 5 | .313551501677 | .110927798169 | .039946488059 | .012613253965 | −1.937696 | .639961283 | 3 |
| 6,7,8 | 0 | 0 | 0 | 0 | 0 | 1 | 1 |

Baseline κ3: `[0,.000480695426,−.012927569734,.000012313453,0,−.002744899079,0,0,0]`; **support sizes `[1,2,3,3,1,3,1,1,1]`**. Sums `Σμ=1.655838574`, `R_J=−.020822570100`, `R2=.006290758767`, `R_phi=.516431574789`.

## 2. Other crystals (`crystals` in JSON)

| crystal | n | D | E[a] | min C_i | max Y_i | R_J | R2 | R_phi | C<1/3? |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| n9_baseline | 9 | 39 | 2.801243956 | .530629349 | .633691526 | −.020822570 | .006290759 | .516431575 | no |
| n9_bestRphi | 9 | 41 | — | **.455594419** | **.786152296** | .202629573 | .261451488 | .429682791 | no |
| n9_orbit6_direct | 9 | 39 | — | .488815138 | .715770901 | .186899978 | .271504684 | .481310714 | no |
| n9_orbit5_direct | 9 | 33 | — | .523589724 | .647046870 | .060853091 | .111998319 | .480685241 | no |
| n6_lead | 6 | 13 | 2.012287189 | .488815138 | .715770901 | .105648767 | .190253473 | .328820051 | no |
| n6_orbit5 | 6 | 11 | 1.770391558 | .523589724 | .647046870 | −.020398120 | .030747108 | .328194578 | no |

(Full per-level E[Y],E[Y²],E[Y³],var,skewness,κ3,κ4,min/max C_i,Y_i,support,C_values/Y_values/probabilities in `01_moments_crystals.json`; E[a] for some n9 variants not printed in condensed table but present in JSON.)

**C_i≥1/3 check:** minimum C over all tested atoms = **.455594419** (n9_bestRphi, level?) >1/3; max Y=**−ln(.455594419)=.786152296** < ln3=1.098612289. No violation; `C_violation_levels=[]` for all six crystals.

## 3. Not done / limitations

- n12 order-min K*⊕K*: not computed; x-prefix projection image dim up to8 (7^8=5,760,801) × D121 atoms too expensive without a trie/DP optimization at wrap. All other requested n9/n6 crystals done.
- Deterministic levels detected by sample (and match known deterministic supports); all numeric doubles; no rational exact reconstruction. No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_moments_crystals.py` — generic K⊥/D/projection atoms, raw/central moments/skewness/kurtosis, histograms, validation (~24 s).
- `outputs/01_moments_crystals.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
