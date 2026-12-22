# Submission — c7-pod-s/c7-s-w4, Phase 35 (task-174)

**Scope:** `runs/phase35/pod_s_spectral/w4_products_types/` only. Prior dirs read-only.

## Results

- Extracted conditional support shapes/sizes/probabilities/C_i/Y laws for n9 baseline, n18 n9bestR2², n12 K*⊕K* (plain and order-min), n15 n6bestR2⊕n9bestR2, n15/h18 plus line.
- **Only four normalized support types occur; baseline already has all four:** s1, s2_d1 (distance1), s2_d2 ({−1,1}), s3_{1,1,5} ({−1,0,1}). **No new type in any product/order.** Distance3 size2 impossible (conditional symbols subset {x−1,x,x+1}).
- Type spectra/masses by level in JSON: e.g. n9 i1 s3 .793/s2d2 .207, i2 s3 .729/s1 .100/s2d1 .171, i3 s3 .536/s2d1 .299/s2d2 .165, i5 s3 .754/s1 .100/s2d1 .146; n12 K* order levels shift masses but same types; n18 doubles n9 spectrum.
- Verified values: n9 R2=.006290758767,D39; n18 R2=.012581517534,D1521; n12 K*⊕K* R2=.061494216,D121; n12 K* order-min R2=.04391086445,D121; n15 R2=.028246190993,D429; n15 plus line (width18) R2=.109497402081,D1287.
- Envelopes: barG_size n9 .027110716433 (residual2.612e−6), n18 .054221432867 (residual5.225e−6), n12 K* .102290455869 exact, n12 order .038556100538 exact, n15 .060635064002 (residual2.612e−6); barG_type (partition by level+shape) equals actual gap numerically for all six (≤1e−12), R_J+barG_type=R2>0. Support-type conditioning closes gaps in tested products; size-conditioned already positive.
- No counterexample to R2 positivity; no all-n/distribution-free proof; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_support_types.py`; `outputs/01_support_types.json`.
