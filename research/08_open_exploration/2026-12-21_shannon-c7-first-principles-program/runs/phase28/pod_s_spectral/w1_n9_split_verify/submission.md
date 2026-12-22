# Phase 28 submission — `c7-s-w1`: n9 K6/K6* split crystals and order search

**Scope:** Phase 28, Pod S, task-153. Write scope only this directory.
**Verdict:** both n9 extensions `K9=K6⊕<(1,2,3)>` verified hitting (0 bad), K9∩B9={0}, |K9⊥|=117649, exact P9; block-order values match lead; coordinate interleaving lowers R2/Rphi/RJ but all positive; R_full invariant and positive. No finite-only Θ claim.

## 1. Verification

K9 size343 (342 nonzero), hitting {3,4} 0 bad, K9∩B9={0}; |K9⊥|=7^6=117649. L9=K9⊥∩D9=L6×L3 with |L3|=3; sizes orbit6 39, orbit5 33. Exact P9 via product W6p6=θ⁻⁶1 and H3 line W3h=θ⁻³1; H−L9=ln7^6−9lnθ=.8821039061113556.

## 2. Block order 0..8 (matches lead)

| base | E[a] | target | Cfull | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| orbit6 | 2.7765351521 | 1.6349977247 | .1918767702 | .186899977988 | .271504684115 | .481310713513 | .015904210271 |
| orbit5 | 2.5346395207 | 1.4925544328 | .1975078882 | .060853091129 | .111998319064 | .480685241426 | .129422322167 |

## 3. Order/interleaving search

84 block-preserving interleavings +400 random permutations + swap hillclimb.
| base | objective | minimum | best order |
| :--- | :--- | ---: | :--- |
| orbit6 | R_J | .103382989704 | [1,7,0,6,2,8,5,3,4] |
| orbit6 | R2 | .140976276606 | [6,8,7,1,0,5,2,4,3] |
| orbit6 | Rphi | .479817881888 | [0,5,3,8,1,2,4,7,6] |
| orbit5 | R_J | .060853091129 | identity |
| orbit5 | R2 | .103206643314 | [0,3,5,7,4,8,1,2,6] |
| orbit5 | Rphi | .464653772400 | [8,1,2,4,6,7,5,0,3] |

R_full invariant: .0159042102705 (orbit6), .1294223221672 (orbit5). Interleaving lowers R2/Rphi (orbit6 RJ too) but all sampled minima positive; no R2/Rphi/RJ≤0; no negative R_full. Search not exhaustive; no proof over all orders; no finite-only Θ claim.

## 4. Files

`scripts/01_n9_eval_orders.py`; outputs `01_n9_eval_orders.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.
