# INVALID — DO NOT TRUST

`dp_n18.json` (and any `dp_n21.json`) produced by `scripts/exact_dp.cpp` in Phase92 w4 are **INVALID**.

Bug: C++ exact subset DP initialized the root block mass `bmass[0]=Z` (unnormalized Z≈5.8369) instead of `1.0` after probabilities `p[i]/=Z` were normalized. This made empty-prefix edge costs ~Z times too large and produced wrong minimum:
- invalid `min_Rphi=11.409256459031322`, `best_cost_before_target=15.154330430038703`, order `[16,1,...]`;
- trusted w1/w2 n18 exact DP (from Phase92 PodE members) reports `min total Eφ=4.56522267466744`, `Rphi≈0.8201487036600299`, identity optimal, ways_optimal=362880.

No trusted n21 exact result came from our code; n21 run was killed/never completed. Binary and temp D raw file removed. Script retained only to document failed verifier; do not rerun without fixing root mass and revalidation. 
