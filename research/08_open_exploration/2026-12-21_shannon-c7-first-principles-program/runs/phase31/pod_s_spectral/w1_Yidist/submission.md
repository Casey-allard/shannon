# Phase 31 submission — `c7-s-w1`: Y_i distributions baseline n9 R2 shear

**Scope:** Phase 31, Pod S, task-162. Write scope only this directory.
**Verdict:** CORRECTED final distributions computed; μ, EC, variances and support match w2. Buggy intermediate output (EC>1/all support1) superseded. No finite-only Θ claim.

## 1. Correct moments

| i | μ | variance | κ3 | κ4 | EC_i | gap |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | .430449407248 | 0 | 0 | 0 | .650216816902 | 0 |
| 1 | .201015804015 | .004798711299 | .000480695426 | .000002096853 | .819798773254 | .002319436706 |
| 2 | .510114940819 | .029922283090 | −.012927569734 | .004141249063 | .610892988374 | .017281463891 |
| 3 | .200706920045 | .001457489052 | .000012313454 | −.000003961665 | .818746807189 | .000726528389 |
| 4 | 0 | 0 | 0 | 0 | 1 | 0 |
| 5 | .313551501677 | .012613253965 | −.002744899079 | .000536619631 | .735823056298 | .006785899881 |
| 6,7,8 | 0 | 0 | 0 | 0 | 1 | 0 |

Σμ=1.6558385738039123, Σ−lnEC=1.6287252449370757, Σgaps=.0271133288668367; R_J=−.0208225700997335, R2=.0062907587671031, R_phi=.5164315747890065. Baseline invariants E[a]=2.8012439555457234, target=1.6495478150368093, C_full=.1915275531742884, R_full=.0031757848687939, H−L9=.8821039061113556.

## 2. Atoms/support

Support sizes levels0..8 `[1,2,3,3,1,3,1,1,1]`.
i1 C{.714206:.20704,.847369:.79296}; i2 {.530629:.17128,.576242:.72852,1:.10021}; i3 {.780327:.29935,.795573:.16465,.847322:.53601}; i5 {.639961:.14562,.719232:.75417,1:.10021}; i0 atom .6502168; i4,6,7,8 atom1. Full unique C/Y/prob in JSON. Matches w2.

## 3. Interpretation/correction

Atoms weighted over (x,prefix) with prefix probability; initial buggy code averaged C over prefixes before −ln and omitted weighting, causing EC>1/support1; fixed and superseded. Y variance only levels1,2,3,5; Jensen gaps sum .0271133 turning R_J −.02082257 into R2 .00629076. No finite-only `Theta(C7)` claim.

## 4. Files

`scripts/01_Y_distributions.py`; outputs `01_Y_distributions.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.
