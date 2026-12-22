# Phase 28 / Pod S / worker `c7-s-w1` — n=9 split/extension crystals from n6 K6,K6*

**Write scope:** only `runs/phase28/pod_s_spectral/w1_n9_split_verify/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Verified both n9 subspaces `K9=K6⊕<(1,2,3)>` on the last three coordinates (orbit6 lead K and orbit5 R_J-negative K*):
- |K9|=343 (342 nonzero), **hitting {3,4}: 0 bad**, `K9∩B9={0}`; |K9⊥|=**117649**; exact P9 by product `p9=p6⊗h3` (W9p=θ⁻⁹1, Fourier support K9 hitting; no direct 117k row enumeration needed because uniform-subgroup translation invariance reduces row stats to x=0 and |K9⊥∩D9|=39/33).
- Block-order values **match lead exactly** for both bases.
- **No R2/Rphi/RJ≤0 and no negative R_full found.** Coordinate interleaving/permutation lowers R2/Rphi (and R_J for orbit6) but all remain positive; R_full invariant as expected. Search was sampled+hillclimb, not exhaustive. No finite-only Θ claim.

## 1. K9 verification

Basis for n9: append `w=(0,0,0,0,0,0,1,2,3)` to K6 bases. Both `K9=K6⊕K0`, K0=span(1,2,3).
- size343, nonzero342; every nonzero has coordinate in {3,4} (0 bad); `K9∩B9={0}` (intersection size1); `K9⊥` size7^6=117649.
- `K9⊥∩D9=L6×L3` with L3={ (0,0,0),(1,1,6),(6,6,1)} size3; sizes **39** (orbit6, L6=13) and **33** (orbit5, L6=11).
- Exact P9: product of verified P6 crystal and H3 line; Fourier support K9⊂allowed zero modes; W9p=θ⁻⁹1. `H(p)−L9=ln(7^6)−9lnθ=.8821039061113556` for both.

## 2. Block-order values (identity order 0..8)

| basis | E[a] | target | C_full | H−L | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| orbit6 K | 2.7765351521005575 | 1.6349977246548357 | .19187677019229518 | .88210390611 | **.18689997798806646** | **.27150468411481987** | **.4813107135129353** | **.01590421027050648** |
| orbit5 K* | 2.534639520717079 | 1.4925544328359939 | .19750788823598447 | .88210390611 | **.06085309112896109** | **.1119983190636038** | **.48068524142641844** | **.12942232216720018** |

Matches lead expected: orbit6 R2 .2715046841, Rphi .4813107135, RJ .186899978, Rfull .0159042103; orbit5 R2 .1119983192, Rphi .480685241, RJ .060853091, Rfull .129422322. All positive here.

## 3. Coordinate order/interleaving search (`outputs/01_n9_eval_orders.json`)

Searched 84 block-preserving interleavings (all ways to place the 3 line coordinates among 9), 400 random full permutations, plus swap hillclimb from best for each objective. (Not exhaustive 9!.)

| basis | objective | minimum sampled | best order | values at best order |
| :--- | :--- | ---: | :--- | :--- |
| orbit6 | R_J | **.103382989704** | [1,7,0,6,2,8,5,3,4] | R2 .140976277, Rphi .487631 |
| orbit6 | R2 | **.140976276606** | [6,8,7,1,0,5,2,4,3] | RJ .103383, Rphi .487631 |
| orbit6 | R_phi | **.479817881888** | [0,5,3,8,1,2,4,7,6] | RJ .198536, R2 .287077 |
| orbit5 | R_J | **.060853091129** | identity [0..8] | R2 .111998, Rphi .480685 |
| orbit5 | R2 | **.103206643314** | [0,3,5,7,4,8,1,2,6] | RJ .069682, Rphi .479913 |
| orbit5 | R_phi | **.464653772400** | [8,1,2,4,6,7,5,0,3] | RJ .193250, R2 .252286 |

- **R_full is coordinate-order invariant:** .0159042102705 (orbit6), .1294223221672 (orbit5) for every permutation.
- Interleaving lowers R2 from .2715→.14098 (orbit6) and .1120→.10321 (orbit5); lowers Rphi from .48131→.47982 (orbit6) and .48069→.46465 (orbit5); lowers orbit6 R_J .18690→.10338; orbit5 R_J minimum stays .06085 at identity.
- All sampled minima positive: no R2/Rphi/RJ≤0; R_full positive for both n9 extensions (unlike n6 orbit6 R_full negative). No proof all permutations/orders; hillclimb sampled.

## Files/reproduce

- `scripts/01_n9_eval_orders.py` — K9/K9⊥/L9 construction, hit checks, translation-invariant x=0 row stats, permutation search (~seconds).
- `outputs/01_n9_eval_orders.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
