# p96-w2 — independent validation, nested candidates, bounds, propagation

**Member:** c7-e-w2 (Pod E, Phase 96). **Status:** FINALIZED.
All writes are inside this member directory. Pinned Python:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Results

1. **Independent D/coordinate reconstruction.** Rebuilt the zero-coset ternary
   tables for every source block of the eight Phase95 records
   (n3,n12,n15,n18,n21,n24old,n27,n30new; also n24new) directly from the record
   codes: every row satisfies `K D^T = 0`, counts match
   (3,153,563,2069,7721,23163,97243,355543; n24new 22755). See
   `outputs/01_build_D.json` and `outputs/01_build_D.log`.
2. **Independent pnz for every coordinate of every new record.** Computed from
   the factor decomposition `D_record = {(y,x): y in D_base, x in A_parent(...)}`
   without enumerating huge D sets; all 8 records' full coordinate arrays match
   w1 to <=2.3e-16 (`outputs/02_nested_pnz.json`).
3. **Nested single-column records independently predicted and validated.**
   All 16 nested record pairings were rescanned; the 8 best improvements over
   Phase95 (exact Decimal R_phi, ranks, K matrices/hashes, D sizes) are:

   | n | B' record | A' | j | rank | D | R_phi (prefix) |
   |---:|---|---|---:|---:|---:|---|
   | 45 | n24 | n21 | 13 | 15 | 172,312,299 | 2.0458388268806996319... |
   | 54 | n42 | n12 | 34 | 18 | 8,791,677,369 | 2.4507313918908053541... |
   | 57 | n36 | n21 | 28 | 19 | 32,345,284,499 | 2.5806834795243087768... |
   | 60 | n39 | n21 | 31 | 20 | 118,867,596,917 | 2.7133373236709108705... |
   | 63 | n42 | n21 | 34 | 21 | 443,581,757,513 | 2.8400864301790019131... |
   | 66 | n45 | n21 | 37 | 22 | 1,330,745,272,539 | 2.9925770931326522371... |
   | 69 | n48 | n21 | 40 | 23 | 5,586,777,055,099 | 3.1323026108876218489... |
   | 72 | n51 | n21 | 43 | 24 | 20,466,715,513,399 | 3.2588129997531830549... |

   Full 160-digit Decimal receipts (`R_phi,R2,Ea,target,C_full,Rfull`), K rows
   and RREF pivots are in `outputs/05_nested_validate.json`. Also w1's
   alternative n54 = B33+n21 = `2.4508083379688500137...` is dominated by
   B42+n12. `R_J` is in w1's full receipt file; our independent R_phi/R2/Rfull
   agree to the printed digits.
4. **Rank>=2 and multi-column closure (original eight sources).** For any
   rank>=2 map toward A=n21/n12, `L^{-1}(span(t_A))` is a hyperplane (or the
   target misses the image, giving no gain). Using pairwise disjoint spanning
   bases of D_B, every nonzero functional has `P(psi!=0) >= L`; hence
   `gain <= delta - (delta+loss_min)L`, which is negative for all original
   (A,B) pairings (and below the coordinate gain also for n33 A=n12,B=n21).
   Values are in `outputs/04_bounds.json`; full 593-basis packing for B=n21 in
   `outputs/04b_bound_n21_full.json`. See `04_bounds.log`.
5. **Propagation.** Min-plus DP over multiples of 3 up to 300 reproduces the
   Phase95 DP rows to 1.78e-15 and then improves **84 lengths**: all multiples
   of 3 from 45 through 300 except unchanged 48 and 51. Exact float rows and
   compositions are in `outputs/06_propagation.json` (samples: n48, n51 remain
   Phase95; n75=3.3976292020589245, n78=3.5275713862299884,
   n300=13.545823009217145).
6. **Negatives.** No new lower candidate was found around the original eight
   records beyond the already audited Phase95 single-column records; all
   nested improvements are coordinate single-column on the new record's
   A-block. Rank>=2 is rigorously excluded for the original sources; rank1
   non-coordinate search (exhaustive d<=9, ILS d>=11) is in w1 `03`/`04` and
   agrees with our structural/coordinate results.

## Files
- `scripts/01_build_D.py` — rebuild/verify D tables.
- `scripts/02_nested_pnz.py` — independent nested coordinate pnz.
- `scripts/03_nested_predict.py` — all nested pair predictions + D formulas.
- `scripts/04_bounds.py`, `04b_bound_n21_full.py` — rank>=2 disjoint-basis bounds.
- `scripts/05_finalize_validate.py` — actual nested K matrices, ranks, exact Decimal receipts.
- `scripts/06_propagation.py` — DP replay/update to 300.
- `outputs/*` — JSON/log receipts; `submission.json`, `submission.md`.
