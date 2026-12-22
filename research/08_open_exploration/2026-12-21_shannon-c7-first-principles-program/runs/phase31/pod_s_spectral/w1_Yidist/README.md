# Phase 31 / Pod S / worker `c7-s-w1` — per-coordinate `Y_i=−ln C_i` distributions at baseline n9 R2 shear

**Write scope:** only `runs/phase31/pod_s_spectral/w1_Yidist/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**CORRECTED final distributions computed.** Earlier intermediate output in this phase (EC>1, all supports1, negative means) was a bug: it averaged conditional C over prefixes before taking −ln and omitted prefix-probability weighting. Superseded by `outputs/01_Y_distributions.json` / `summary.json` now; correct μ, EC, variances match w2 exactly; support sizes `[1,2,3,3,1,3,1,1,1]`.

For uniform x∈K⊥ (117649) and prefix draws under row q_x, atoms are all `(x,prefix)` conditional collisions `C_i=Σq_i²`, with weights `(1/m)·prefix_probability`. `Y_i=−ln C_i`.

## 1. Baseline and moments (`outputs/01_Y_distributions.json`)

K rows given; |K|=343 (342 nonzero), hitting0 bad, D=K⊥∩{0,±1}^9 size39; E[a]=2.8012439555457234; target=1.6495478150368093; C_full=.1915275531742884; R_full=.0031757848687939; H−L9=.8821039061113556.

| level i | μ=E[Y] | variance | κ3 | κ4 | EC_i | Jensen gap |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | .430449407248 | 0 | 0 | 0 | .650216816902 | 0 |
| 1 | .201015804015 | .004798711299 | .000480695426 | .000002096853 | .819798773254 | .002319436706 |
| 2 | .510114940819 | .029922283090 | −.012927569734 | .004141249063 | .610892988374 | .017281463891 |
| 3 | .200706920045 | .001457489052 | .000012313454 | −.000003961665 | .818746807189 | .000726528389 |
| 4 | 0 | 0 | 0 | 0 | 1.0 | 0 |
| 5 | .313551501677 | .012613253965 | −.002744899079 | .000536619631 | .735823056298 | .006785899881 |
| 6,7,8 | 0 | 0 | 0 | 0 | 1.0 | 0 |

Sums: Σμ=**1.6558385738039123**; Σ−lnEC=1.6287252449370757; Σgaps=**0.0271133288668367**; `R_J=−.0208225700997335`; `R2=.0062907587671031`; `R_phi=.5164315747890065`. EC matches expected to 7.4e−11 (10-digit reference).

## 2. Histograms/atoms (`histograms` in JSON)

Correct support sizes: levels 0..8 = `[1,2,3,3,1,3,1,1,1]`.
- i=1: C `{.714206:.20704, .847369:.79296}`
- i=2: C `{.530629:.17128, .576242:.72852, 1.0:.10021}`
- i=3: C `{.780327:.29935, .795573:.16465, .847322:.53601}`
- i=5: C `{.639961:.14562, .719232:.75417, 1.0:.10021}`
- i=0,4,6,7,8: single atom (i0 C=.6502168; i4/6/7/8 C=1).
Exact unique C, Y=−lnC and probabilities in JSON; matches w2 support values. Weights derive from row weights `u1^{wt(d)}` with algebraic u1; numeric doubles; no rational reconstruction attempted beyond exact row-weight structure.

## 3. Interpretation

Y_i has nonzero variance only at levels1,2,3,5; Jensen gap `μ_i+ln EC_i=μ_i−ln(1/EC_i)≥0` contributes mainly i2 (.01728) and i5 (.00679); total gap .0271133 exactly turns negative R_J −.02082257 into R2 .00629076. Deterministic levels i4,6,7,8 give zero variance/gap. w2 moment/support values verified; buggy preliminary version flagged/superseded. No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_Y_distributions.py` — K/K⊥/D, projected prefix images, atom weighted distributions, moments/cumulants/histograms (~10 s).
- `outputs/01_Y_distributions.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
