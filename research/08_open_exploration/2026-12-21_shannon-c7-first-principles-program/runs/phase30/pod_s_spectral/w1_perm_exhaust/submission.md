# Phase 30 submission — `c7-s-w1`: exhaustive coordinate-order search on n9 K9 crystal

**Scope:** Phase 30, Pod S, task-159. Write scope only this directory.
**Verdict:** exact exhaustive over all 9! permutations via 512-subset DP. Global min R2=**+.006290758767** (baseline; cannot lower; positive); global min Rphi=**+.464045191372** at order [6,1,0,2,3,4,5,7,8]; min RJ=−.020822570100 (negative), max RJ=.437852308674; Rfull=+.003175784869 invariant. All512 sign flips invariant. No R2/Rphi≤0. No finite-only Θ claim.

## 1. Baseline verification

K9 rows given: |K|=343 (342 nonzero), hitting0 bad, K∩B9={0}, K⊥=117649. D=K⊥∩{0,±1}^9 size39. E[a]=2.8012439555457234, target=1.6495478150368093, C_full=.1915275531742884, R_full=.0031757848687939; baseline R_J=−.0208225700997327, R2=.0062907587671028, R_phi=.5164315747890065; H−L9=.8821039061113556. Matches lead. EC baseline `[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]`.

## 2. Exhaustive DP

Prefix collision/entropy/EC depends on prefix set S and next coord j only (not order within S); precompute f(S,j) for 512×9; subset DP covers all 9! exactly.

| objective | global value | order |
| :--- | ---: | :--- |
| min R2 | **.006290758767103** | [0,1,2,3,4,5,6,7,8] |
| min R_phi | **.464045191372372** | [6,1,0,2,3,4,5,7,8] |
| min R_J | **−.020822570099733** | [0,1,2,3,4,6,7,8,5] |
| max R_J | **.437852308674024** | [3,5,6,0,2,1,4,7,8] |

At min-Rphi order: R_J=.169364809, R2=.261294197. At max-RJ: R2=.550231604, Rphi=.764142151. R_full/Ea/Cfull/target order-invariant; Rfull positive. Random5000 orders hit min R2/min Rphi; exact DP is exhaustive.

## 3. Sign flips

All512 independent coordinate sign flips: max|ΔR2/Rphi/RJ| vs baseline=0.0 → invariant (symbol relabelings); Rfull invariant; hitting preserved. No negative R2/Rphi.

## 4. Files

`scripts/01_perm_exhaustive_dp.py` (~2.7 s); outputs `01_perm_exhaustive_dp.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
