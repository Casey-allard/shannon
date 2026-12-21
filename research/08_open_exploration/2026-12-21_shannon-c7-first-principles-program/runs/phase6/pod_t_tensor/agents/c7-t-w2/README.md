# c7-t-w2 — Phase 6: symmetric ansatz exact rational search on the 9 remaining hard candidates

Write scope: only `runs/phase6/pod_t_tensor/agents/c7-t-w2/`.
Script: `scripts/phase6_symmetric_scan.py`.
Outputs: `outputs/symmetric_ls_phase6.json`,
`outputs/symmetric_signed_search_phase6.json`,
`outputs/certificates_phase6.json`.

## 1. Mode-swap symmetry and symmetric LS solutions

All 9 remaining candidates have the lead-reported mode-swap symmetry:
E77_0,6,10,11,13,16,24,28 swap modes 0↔1; F567_O34_allones swaps modes 1↔2.
We used the symmetric ansatz `(M,M,C)` (56 variables, 40 distinct equations).
Symmetric least-squares solutions were found for all 9 with max residuals
`5.2e-16 .. 4.1e-15` (`outputs/symmetric_ls_phase6.json`); these are numerical
diagnostics only. Several solutions exhibited exact-looking zero patterns
(recorded in the JSON, e.g. E77_6 M row2 supported on column 4; E77_10 has
sparse rows; E77_28/F567 show M row1 supported on col2 and coincident zero
patterns). Direct rationalization of these numerical solutions with
denominator bounds 100/1000/10000 did NOT give an exact solution (all retained
nonzero residual), so no certificate was inferred from rounding.

## 2. Exhaustive symmetric block/partial-partition scans

Already completed in Phase 5 with fixed `eval_M` and including the correct swap
mode pairs:
* all 350 unordered full 4-block partitions × 3 mode-pair placements;
* all 1050 unordered partial (coordinate+block) 4-block partitions × 3 mode
  placements.
For all 9 candidates these exhaustive symmetric block-partition ansätze gave
NO exact certificate (see Phase-5 outputs read-only). Phase-6 therefore searched
beyond partitions.

## 3. New signed/overlapping row symmetric ansatz (Phase 6)

Dictionary of 442 row vectors: all 127 nonzero 0/1 rows (overlapping supports
allowed) plus all signed rows supported on ≤3 vertices (entries ±1).
For each candidate, 2500 random 4-row choices of M (shared on the swap pair)
and 4000 additional random choices for the 8 not yet certified, with the third
map C solved linearly over Q (modular consistency p=101, then exact Fraction
solve/verify). Every accepted map was verified exactly by contraction
`(M⊗M⊗C)T = <4>` over Q.

### NEW EXACT CERTIFICATE FOUND: E77_10

* Swap pair: modes `(1,0,2)` i.e. shared maps `A=B=M` on modes 0,1; C on mode 2.
* `M` rows (0/1 and signed):
  * `[0,0,0,0,0,0,1]`
  * `[0,1,1,0,1,0,0]`
  * `[0,1,1,1,1,0,0]`
  * `[0,1,0,0,0,1,-1]`
* `C` rows (rationals):
  * `[1, 1, -1/2, 0, -1/2, 0, 0]`
  * `[0, -1, -1/2, 1, -1/2, 1, 0]`
  * `[0, -2, -1, 1, 1, 2, 0]`
  * `[0, 1, -1/2, 0, -1/2, 0, 0]`
* Exact contraction `(A⊗B⊗C)T = ⟨4⟩` verified independently over Q (diag all 1,
  all 63 off-diagonal entries 0). Hence exact rational `Q(T) ≥ 4` for E77_10.
  Full maps persisted in `outputs/certificates_phase6.json` and
  `outputs/symmetric_signed_search_phase6.json`.

### Remaining candidates without Phase-6 exact certificate (8)

`E77_0, E77_6, E77_11, E77_13, E77_16, E77_24, E77_28, F567_O34_allones`.

For these, Phase 6 tested 6500 random signed/overlapping row M choices each
(2500 + 4000) with C-linear exact solve: no certificate found. They also have
no symmetric full/partial 4-block partition certificate (Phase 5 exhaustive).
They remain numeric-only in our rational ansatz search; symmetric 40×40
Krawczyk certification is the parallel w1/w3 route.

## 4. Honest limits

* Random signed/overlapping row search is a finite randomized search (6500
  trials per uncertified candidate), not exhaustive over all rational M.
* Rational reconstruction/homotopy from the symmetric LS solutions was not
  completed; no exact Krawczyk/interval proof is claimed here.
* No Q(T)=3 witness, no Q~(T)<theta certificate, no new spectral point; no
  covering theorem.
