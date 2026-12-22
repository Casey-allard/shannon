# Phase 37 / Pod S / worker `c7-s-w1` — general evaluator for P9 mixtures of n9 hitting crystals

**Write scope:** only `runs/phase37/pod_s_spectral/w1_mixture_eval/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Implemented a general **affine-coset mixture evaluator** on P9 using quotient symmetry `H=K_a⊥∩K_b⊥` and precomputed full `D9={0,±1}^9` syndrome maps (not just `D_a`), with correct overlap mass `p_y=Σ_a w_a p_a(y)`. **All five single crystals C0–C4 validated exactly** (K hitting 0 bad; R2/Rphi match given values). Evaluated **all 10 pairs at 11 weights each (110 grid points)**: **no interior dip below vertex values; no R2/Rphi≤0; no drop below .006290758767**. Mixtures create large positive interior humps (e.g. C0+C1 at t=.5: R2 .939978, Rphi1.256520). Coset-translate mixture tests also show interior humps only. No finite-only `Theta(C7)` claim.

## 1. Singles validated (`outputs/01_mixture_curves.json`)

All C0–C4: K size343 nonzero342, hitting {3,4} 0 bad. D sizes: C0 39, C1 41, C2 39, C3 33, C4 33.

| crystal | D | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: |
| C0 n9bestR2 | 39 | −.020822570100 | **.006290758767** | **.516431574789** | .003175784869 |
| C1 n9bestRphi | 41 | .202629573138 | .261451487651 | **.429682791149** | −.047144442521 |
| C2 orbit6 split | 39 | .186899977988 | .271504684115 | .481310713513 | .015904210271 |
| C3 orbit5 split | 33 | .060853091129 | .111998319064 | .480685241426 | .129422322167 |
| C4 phase31 bestgap | 33 | .108207721679 | .125286163881 | .483797849567 | .129422322167 |

C0–C4 R2/Rphi match assignment; C1/C4 Rfull negative but R2/Rphi positive.

## 2. Pair mixtures (10 pairs ×11 weights; total ~121 s)

Weights `[0,.01,.05,.1,.25,.5,.75,.9,.95,.99,1]`. Prep: common H=K_a⊥∩K_b⊥; reps 97 for most pairs, 13 for C0+C4; row supports up to ~100. All rows normalized sum1; target computed from row adjacency `E[a]`; P9 is convex hull of verified hitting-crystal uniforms (each Wp=m1, m=θ^-9=θ^-9; mixture Wp=m1), so P9 holds exactly by convexity.

| pair | reps | min R2 (at vertex) | max R2 (interior) | min Rphi (at vertex) | max Rphi | t=.5 R2 | t=.5 Rphi |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| C0_C1 | 97 | .006290759 (t=1) | .939978 | .429682791 (t=0) | 1.256520 | .939978 | 1.256520 |
| C0_C2 | 97 | .006290759 (t=1) | .901692 | .481310714 (t=0) | 1.241419 | .901692 | 1.241419 |
| C0_C3 | 97 | .006290759 (t=1) | .838252 | .480685241 (t=0) | 1.206353 | .838252 | 1.206353 |
| C0_C4 | 13 | .006290759 (t=1) | .655404 | .483797850 (t=0) | 1.066712 | .655404 | 1.066712 |
| C1_C2 | 97 | .261451488 (t=1) | .973406 | .429682791 (t=1) | 1.277851 | .973406 | 1.277851 |
| C1_C3 | 97 | .111998319 (t=0) | .912541 | .429682791 (t=1) | 1.207939 | .912541 | 1.207939 |
| C1_C4 | 97 | .125286164 (t=0) | .946659 | .429682791 (t=1) | 1.234012 | .946659 | 1.234012 |
| C2_C3 | 97 | .111998319 (t=0) | .900721 | .480685241 (t=0) | 1.201149 | .900721 | 1.201149 |
| C2_C4 | 97 | .125286164 (t=0) | .932608 | .481310714 (t=1) | 1.210479 | .932608 | 1.210479 |
| C3_C4 | 97 | .111998319 (t=1) | .867502 | .480685241 (t=1) | 1.175829 | .867502 | 1.175829 |

- In **every pair**, global min over the 11-point grid occurs at an endpoint (vertex), for both R2 and Rphi; interior values are much larger (humps). No dips below vertices; no negative R2/Rphi.
- Full curves (all t values including R_J,R_full,E[a],C_full,row support) in `outputs/01_mixture_curves.json`; summary table in `summary.json`.
- Rfull and R_J are not monotone/convex; Rfull can be negative at C1 vertex but positive in mixtures; still R2/Rphi stay positive.

## 3. Coset translate tests (`outputs/02_coset_tests.json`, ~24 s)

Important: even same-crystal disjoint cosets have cross transitions because `d=y−x∈D9` need not lie in `K_a⊥`; full syndrome maps are required.

| test | reps | t range | min R2 | max R2 | min Rphi | max Rphi |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| C0 + shifted C0 (shift e0, disjoint coset) | 2 | 0,.25,.5,.75,1 | .006290759 (endpoints) | **.908760** (t=.5) | .516431575 | 1.294458 |
| C0 + shifted C0 (shift∈K0⊥, same support) | 1 | 0,.5,1 | .006290759 | .006290759 | .516431575 | .516431575 (identical) |
| C0+c0 + C1+c1 random shifts | 98 | 0,.25,.5,.75,1 | .006290759 | **.969858** | .429682791 | 1.283187 |
| C0 + C4+shift | 14 | 0,.25,.5,.75,1 | .006290759 | **.976452** | .429682791 | 1.281864 |

- Same-support translate leaves p unchanged → identical vertex metrics for all t.
- Disjoint/shifted cosets produce **interior humps** (R2 up to .91–.98, Rphi up to1.28–1.29), not dips; endpoints recover vertex values. No negative R2/Rphi.
- Uniform P9 membership preserved by affine coset translates and convex mixtures (each coset uniform also in P9 because translation permutes lattice; verified via same syndrome construction); row probabilities sum1.

## 4. Interpretation / limits

- Within tested mixture families, the minimum of R2 and Rphi is attained at pure vertices; blending increases both strongly. Thus mixtures do not lower R2 below .006290758767 or Rphi below .429682791; no R2/Rphi≤0.
- Search is over 10 all-pairs grid and 4 coset cases, not a proof for arbitrary weights/cosets/higher mixtures. Weight grid has 11 points; no claim of strict convexity globally beyond sampled curves. No finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_mixture_curves.py` — general evaluator, singles, all pairs, cosets used by 02; ~121 s for singles+pairs.
- `scripts/02_coset_tests.py` — coset-translate tests; ~24 s.
- `outputs/01_mixture_curves.json`, `02_coset_tests.json`, `summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
