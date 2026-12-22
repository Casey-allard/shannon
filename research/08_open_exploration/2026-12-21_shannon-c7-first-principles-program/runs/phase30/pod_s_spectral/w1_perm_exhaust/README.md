# Phase 30 / Pod S / worker `c7-s-w1` — exhaustive coordinate-order optimization of n9 R2-min crystal K9

**Write scope:** only `runs/phase30/pod_s_spectral/w1_perm_exhaust/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**Exact exhaustive search over all 9!=362,880 coordinate permutations** was performed via a 512-subset shortest-path DP (path cost additive over prefix set S and next coordinate j; no truncation). Results for K9 rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`:

- **Global minimum R2 = .006290758767103** (baseline identity order attains it; cannot go lower toward zero/negative).
- **Global minimum R_phi = .464045191372372** at permutation **[6,1,0,2,3,4,5,7,8]** (lower than baseline .516431574789, still positive).
- **Global minimum R_J = −.020822570099733** (baseline; negative), **global maximum R_J = .437852308674** (order [3,5,6,0,2,1,4,7,8]).
- R_full, E[a], target, C_full are order-invariant: R_full **+.003175784869 positive**.
- All **512 column sign flips** give identical R2,R_phi,R_J (max diff 0.0): invariant under coordinate sign relabeling.
- No R2≤0 or R_phi≤0 found; R2 global minimum stays positive .006290758767.

## 1. K/D/P9 verification

- K basis 3×9: |K|=343 (342 nonzero), hitting {3,4} **0 bad**, K∩B9={0} (intersection size1), K⊥ size7^6=117649.
- D=K⊥∩{0,±1}^9 size **39**, weight sum verified. Baseline direct stats:
  `E[a]=2.8012439555457234`, `target=1.6495478150368093`, `C_full=.1915275531742884`, `R_full=.0031757848687939`.
- Baseline identity order: `R_J=−.0208225700997327`, `R2=.0062907587671028`, `R_phi=.5164315747890065`; matches lead values. `H−L9=6ln7−9lnθ=.8821039061113556`.
- EC levels baseline `[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]`.

## 2. Exact subset DP (all 9! orders)

For row distribution over δ∈D with prefix set S and next coordinate j, the conditional collision/entropy/EC depends only on (S,j), not on the order within S. Precomputed f(mask,j) for all 512 masks×j; DP over subsets gives exact min/max over all 9! paths.

| objective | exact global value | best order | other objectives at best |
| :--- | ---: | :--- | :--- |
| min R2 | **.006290758767103** | [0,1,2,3,4,5,6,7,8] | RJ −.02082257, Rphi .516431575 |
| min R_phi | **.464045191372372** | [6,1,0,2,3,4,5,7,8] | RJ .169364809, R2 .261294197 |
| min R_J | **−.020822570099733** | [0,1,2,3,4,6,7,8,5] (same objective values as identity) | R2 .006290758767, Rphi .516431575 |
| max R_J | **.437852308674024** | [3,5,6,0,2,1,4,7,8] | R2 .550231604, Rphi .764142151 |

`R_full` invariant `.0031757848688`; E[a],C_full,target invariant. Random 5000 orders hit the same min R2 and min Rphi (consistent with exact DP; DP is exhaustive).

## 3. Sign flips

All `2^9=512` independent coordinate sign flips: R2/R_phi/R_J max absolute difference vs baseline **0.0** → invariant (coordinate sign changes are symbol relabelings, preserving collisions and entropy). R_full invariant too. Hitting property preserved by sign flips (3↔4).

## 4. Interpretation

- For this K9 crystal, **R2 is exactly minimized at the baseline order .006290758767 and cannot be driven lower by coordinate permutations**; positive margin remains. R_phi can be lowered by order to .464045191372 (still positive). R_J can be negative (−.02082257) and varies up to .43785. R_full is order/sign invariant and positive (.00317578).
- No counterexample to R2/R_phi positivity at n9; no finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_perm_exhaustive_dp.py` — K/D verification, baseline, mask precompute, exact DP, random orders, all512 sign flips (~2.7 s).
- `outputs/01_perm_exhaustive_dp.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
