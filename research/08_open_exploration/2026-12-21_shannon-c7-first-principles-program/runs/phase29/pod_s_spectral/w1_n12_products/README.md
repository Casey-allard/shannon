# Phase 29 / Pod S / worker `c7-s-w1` — n=12 4D hitting products/direct sums

**Write scope:** only `runs/phase29/pod_s_spectral/w1_n12_products/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Built/verified **7 n=12 4D hitting K4=K6a⊕K6b (or n9⊕L3 / four lines)**. Every K has |K|=2401 (2400 nonzero), **hitting {3,4}: 0 bad**, `K∩B12={0}`, |K⊥|=**7^8=5,764,801**, exact P12; D=K⊥∩{0,±1}^12 sizes **81–169**. Block-order base values match additive expectations. Order scans lower R2/Rphi but **no R2 or R_phi ≤0** found; `R_J` negative for K*⊕K* (base/min −0.04079624); `R_full` negative for lead⊕lead (−.130694) and mixed lead/K* (−.01717589). No finite-only Θ claim.

Using translation-invariant x=0 row (uniform subgroup K⊥) and prefix DP over D; validated n6/n9 values against Phase27/28/lead.

## 1. Verification and D sizes

All seven bases: |K|=2401, bad=0, K∩B12={0} (size1), D sizes:
`lead⊕lead 169`, `K*⊕K* 121`, `K*⊕lead 143`, `lead⊕K* 143`, `n9r2best⊕L3 117`, `n9rphibest⊕L3 123`, `four_lines 81`.
`H−L12=8ln7−12lnθ=1.1761385414818104` for all.

## 2. Base block-order values (identity order 0..11)

| base | E[a] | target | Cfull | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| lead⊕lead | 4.024574378 | 2.3699213553 | .1065407909 | .2112975338 | **.3805069461** | **.6576401011** | **−.1306940016** |
| K*⊕K* | 3.5407831152 | 2.0850347717 | .1128859803 | **−.0407962399** | **.0614942159** | **.6563891569** | .0963422222 |
| K*⊕lead | 3.7826787466 | 2.2274780635 | .1096675049 | .0852506469 | .2210005810 | .6570146290 | −.0171758897 |
| lead⊕K* | 3.7826787466 | 2.2274780635 | .1096675049 | .0852506469 | .2210005810 | .6570146290 | −.0171758897 |
| n9r2best⊕L3 | 3.5654919187 | 2.0995848620 | .1125889326 | .0604286410 | **.0875419699** | .6689222377 | .0844269960 |
| n9rphibest⊕L3 | 3.6655358214 | 2.1584969753 | .1116257251 | .2838807842 | .3427026987 | .5821734541 | .0341067686 |
| four_lines | 3.0569918524 | 1.8001481880 | .1194146926 | .3250048444 | .3250048444 | .6099626518 | .3250048444 |

Expected additive matches: lead⊕lead R2 .3805069461, Rphi .6576401011; K*⊕K* .0614942159/.6563891569; K*⊕lead .2210005810/.6570146290; n9r2best⊕L3 .0875419699/.6689222377; n9rphibest⊕L3 .3427026987/.5821734541; four_lines .3250048444/.6099626518.

## 3. Coordinate order/interleaving search

Per base: identity + all block-preserving interleavings (C(12,6)=924 for 6+6; C(12,3)=220 for9+3) +200 random full permutations + swap hillclimb (20 sweeps). Not exhaustive 12!.

| base | min R_J (order) | min R2 (order) | min R_phi (order) | R_full invariant |
| :--- | ---: | ---: | ---: | ---: |
| lead⊕lead | .044263557 | **.119450131** | **.654654438** | −.130694002 |
| K*⊕K* | **−.040796240** | **.043910864** | **.639585160** | .096342222 |
| K*⊕lead | .001733659 | **.081680498** | **.639490328** | −.017175890 |
| lead⊕K* | .001733659 | **.081680498** | .654749269 | −.017175890 |
| n9r2best⊕L3 | .060428641 | .087541970 | **.616535854** | .084426996 |
| n9rphibest⊕L3 | .155364180 | .189927573 | .582173454 | .034106769 |
| four_lines | .325004844 | .325004844 | .609962652 | .325004844 |

(Exact best orders in `outputs/01_n12_products.json`; R2/Rphi all positive. K*⊕K* R_J is negative at base and remains negative; lead⊕lead and mixed K bases R_full negative invariant; no R2/Rphi≤0. Four-lines order-invariant sampled.)

## Files/reproduce

- `scripts/01_n12_products.py` — all bases verification, D enumeration, prefix-DP stats, order scans (~110 s).
- `outputs/01_n12_products.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
