# Phase 32 / W4 — support-aware Jensen envelope and crystal tests

**Worker:** `c7-pod-s/c7-s-w4` (task-165, tree-6be26c8968d658d3)
**Write scope:** `runs/phase32/pod_s_spectral/w4_atomic_envelope/` only.

## 0. Bottom line

- Recomputed per-level `Y_i=−ln C_i` moments `μ_i=E Y_i`, `v_i=Var(Y_i)` and
  the sharp mean+variance envelope
  `G(μ,v;L)=ln[(d² e^{v/d}+v e^{−d})/(d²+v)]`, `d=L−μ`, `L=ln3`.
  At n9 best-R2 baseline: **`ΣG=.019878462866`**, while `−R_J=.020822570100`;
  shortfall **`+.000944107234`** (matches Phase31/32 quick root). Actual gap
  `Σg=.027113328867`; actual−G `=.007234866001`.
- Support refinement using per-level max conditional support
  `L_i=ln s_i` (`s_i∈{1,2,3}`) gives the same `.019878462866` at baseline:
  all non-deterministic levels have max support3 (`maxsup=[3,3,3,3,1,3,1,1,1]`);
  no level has max support2. Deterministic levels1,4,6,7,8 contribute0.
- Atomic exact envelope is the actual gap `.027113328867` (uses the actual
  distribution of C_i, not a universal inequality); it exceeds `−R_J`, but
  cannot by itself certify without knowing/deriving the atomic law. The valid
  universal mean+variance envelope remains short by `.000944`.
- **Other crystals all pass mean+variance envelope** (negative shortfall):
  n6 leadK, n6 K*, n6 bestR2, n9 bestRphi, n9 phase31 bestgap, n12 bestRphi,
  n12/n15 direct sums; all 647 n6 scan planes have `shortfall≤−.01619`.
  **No crystal worse than n9 baseline; n9 baseline is unique positive
  shortfall among tested.** No counterexample to R2≥0; no finite-only Θ claim.

## 1. n9 baseline per-level Y moments / G

`C_i` atoms from Phase31 w2; `Y_i=−ln C_i`; `L=ln3=1.098612288668`.

| i | μ=E Y | v=Var Y | actual gap g | G(μ,v;ln3) | max support |
|---:|---:|---:|---:|---:|---:|
| 0 | .430449407 | 0 | 0 | 0 | 3 |
| 1 | .201015804 | .004798711 | .002319437 | .001819287 | 3 |
| 2 | .510114941 | .029922283 | .017281464 | .012555849 | 3 |
| 3 | .200706920 | .001457489 | .000726528 | .000552130 | 3 |
| 4 | 0 | 0 | 0 | 0 | 1 |
| 5 | .313551502 | .012613254 | .006785900 | .004951196 | 3 |
| 6–8 | 0 | 0 | 0 | 0 | 1 |

Sums: `ΣG=.019878462866`,
`Σg=.027113328867`, `−R_J=.020822570100`, shortfall `.000944107234`.
Support-sharpened G same (`L_i=ln3` on all non-deterministic levels).
C_i min atom `.530629`>1/3; maxsupport3; structural C_i∈[1/3,1] is sharp here
(no support≤2 tightening).

## 2. Crystals table

| crystal | n | R_J | R2 | gap | ΣG(L=ln3) | ΣG support | shortfall G3 | shortfall support |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **n9 bestR2** | 9 | −.020823 | .006291 | .027113 | .019878 | .019878 | **+.000944** | +.000944 |
| n6 leadK | 6 | .105649 | .190253 | .084605 | .071655 | .074298 | −.177303 | −.179947 |
| n6 K* | 6 | −.020398 | .030747 | .051145 | .040928 | .042421 | −.020530 | −.022023 |
| n6 bestR2 | 6 | −.011569 | .021955 | .033524 | .027755 | .030247 | −.016186 | −.018678 |
| n9 bestRphi | 9 | .202630 | .261451 | .058822 | .050380 | .051497 | −.253009 | −.254127 |
| n9 phase31 bestgap | 9 | .108208 | .125286 | .017078 | .012495 | .012495 | −.120703 | −.120703 |
| n12 phase29 bestRphi | 12 | .272202 | .348600 | .076397 | .066333 | .068977 | −.338536 | −.341179 |
| n12 K6lead×2 | 12 | .211298 | .380507 | .169209 | .143309 | .148597 | −.354607 | −.359894 |
| n12 K6star×2 | 12 | −.040796 | .061494 | .102290 | .081857 | .084842 | −.041060 | −.044046 |
| n12 n9bestR2⊕line | 12 | .060429 | .087542 | .027113 | .019878 | .019878 | −.080307 | −.080307 |
| n15 n6lead⊕n9R2 | 15 | .084826 | .196544 | .111718 | .091533 | .094177 | −.176359 | −.179003 |
| n15 n6star⊕n9R2 | 15 | −.041221 | .037038 | .078259 | .060807 | .062299 | −.019586 | −.021079 |
| H n3 | 3 | .081251 | .081251 | 0 | 0 | 0 | −.081251 | −.081251 |

Direct sums/compositions use tensor additivity of per-level row statistics
(concatenate factor level distributions). **Support refinement lowers G**
(shorter L_i is a weaker bound; valid but not helpful for closing shortfall);
largest positive shortfall remains n9 baseline `.000944`.

## 3. Random/variation scan

All 647 n6 hitting planes from Phase27 w2 evaluated: max shortfall_G3 =
`−.01618617` (worst n6 bestR2); **0 positive shortfall**. n9/n12/n15 random
shears from Phase28–31 also mostly negative (table); no other positive.
n9 baseline remains tightest; random variations did not produce a worse
counterexample.

## 4. Assessment / obstruction

Mean+variance envelope with L=ln3 (`ΣG=.01987846`) is short of `−R_J` by
`.00094411` at n9 baseline; support refinement does not change baseline
(all random levels already s=3). Atomic exact gap `.02711333` exceeds `−R_J`
but is not a universal inequality. Need sharper universal bound using third
moment/skew/actual support distribution, or different inequality; other
crystals pass with margins. No proof of R2≥0, no counterexample, no finite-only
Θ(C7) claim.

## 5. Files

- [scripts/01_envelopes.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase32/pod_s_spectral/w4_atomic_envelope/scripts/01_envelopes.py>)
- [outputs/01_envelopes.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase32/pod_s_spectral/w4_atomic_envelope/outputs/01_envelopes.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase32/pod_s_spectral/w4_atomic_envelope/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
