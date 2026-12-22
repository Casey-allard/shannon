# Phase 29 submission — `c7-s-w1`: n12 4D hitting products/direct sums

**Scope:** Phase 29, Pod S, task-156. Write scope only this directory.
**Verdict:** 7 n12 K4 verified |K|=2401, hitting0 bad, K∩B12={0}, |K⊥|=5764801, D sizes81–169, exact P12. Base additive values match expectations. Order scans lower R2/Rphi but all R2/Rphi minima positive; R_J negative for K*⊕K*; R_full negative for lead⊕lead and mixed lead/K*. No finite-only Θ claim.

## 1. Verification

All seven: |K|=2401 (2400 nonzero), hitting bad0, K∩B12={0} size1, K⊥ size7^8=5,764,801. D=K⊥∩{0,±1}^12 sizes: lead⊕lead169, K*⊕K*121, K*⊕lead143, lead⊕K*143, n9r2best⊕L3 117, n9rphibest⊕L3 123, four_lines81. H−L12=8ln7−12lnθ=1.1761385414818104.

## 2. Base block-order values

| base | E[a] | target | Cfull | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| lead⊕lead | 4.024574378 | 2.3699213553 | .1065407909 | .2112975338 | .3805069461 | .6576401011 | −.1306940016 |
| K*⊕K* | 3.5407831152 | 2.0850347717 | .1128859803 | −.0407962399 | .0614942159 | .6563891569 | .0963422222 |
| K*⊕lead | 3.7826787466 | 2.2274780635 | .1096675049 | .0852506469 | .2210005810 | .6570146290 | −.0171758897 |
| lead⊕K* | same | same | same | same | same | same | same |
| n9r2best⊕L3 | 3.5654919187 | 2.0995848620 | .1125889326 | .0604286410 | .0875419699 | .6689222377 | .0844269960 |
| n9rphibest⊕L3 | 3.6655358214 | 2.1584969753 | .1116257251 | .2838807842 | .3427026987 | .5821734541 | .0341067686 |
| four_lines | 3.0569918524 | 1.8001481880 | .1194146926 | .3250048444 | .3250048444 | .6099626518 | .3250048444 |

Matches expected additive lead/K*/n9/four-lines values.

## 3. Order/interleaving scan (sampled+hillclimb)

| base | min R_J | min R2 | min R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: |
| lead⊕lead | .044263557 | .119450131 | .654654438 | −.130694002 |
| K*⊕K* | −.040796240 | .043910864 | .639585160 | .096342222 |
| K*⊕lead | .001733659 | .081680498 | .639490328 | −.017175890 |
| lead⊕K* | .001733659 | .081680498 | .654749269 | −.017175890 |
| n9r2best⊕L3 | .060428641 | .087541970 | .616535854 | .084426996 |
| n9rphibest⊕L3 | .155364180 | .189927573 | .582173454 | .034106769 |
| four_lines | .325004844 | .325004844 | .609962652 | .325004844 |

Per base 924/220 block interleavings +200 random + swap hillclimb; not exhaustive. Best orders and per-level stats in `01_n12_products.json`. All R2/Rphi positive; R_J negative only K*⊕K* (base/min −.04079624); R_full negative for lead⊕lead and mixed K*. No R2/Rphi≤0; no finite-only Θ claim.

## 4. Files

`scripts/01_n12_products.py`; outputs `01_n12_products.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.
