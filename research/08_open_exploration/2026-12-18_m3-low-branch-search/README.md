# Is p* the global minimiser of m₃(3/5)?

| Field | Value |
| :--- | :--- |
| Status | closed (2026-12-18) |
| Started | 2026-12-18 |
| Question | Is p* (support 87, m = 2218112/77998197) the global minimiser of m₃(s) = min_{p∈Δ} pᵀ(I + sA(C₇))^⊗3 p at s = 3/5, and does C1 stay positive along p*'s branch? |
| Builds on | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6_INTEGRATION.md` (task W7-03); `WAVE6/W6_B3.md` (p*); `WAVE5/W5_C1.md` (B and its branch); `WAVE6/W6_C1.md` (search history); `../2026-12-18_founding_lab/ADDENDUM_C1_AT_PSTAR.md` (C1 at p*) |
| Assumption it breaks | None. This is a search and a check for the F6 route (C1_alln ∧ SP ∧ G2 ⇒ Θ < ϑ) |

## Results

1. **No KKT point below p* in 16,384 runs.** Every one of the 3,000 lowest endpoints refines to p* (2,369 runs) or to B (631 runs).
   - 12,288 runs were seeded just above u₁ (at s = .560 and .575), along random mixtures of the negative-curvature Fourier modes of W at the uniform point (158 modes at s = .56). Each was carried up to s = 3/5 by warm-started FISTA in steps of .0025. The best reached m ≈ 0.02860.
   - 4,096 runs kicked p* (multiplicative log-normal noise with σ ∈ [0.3, 3], plus random mass on 5% of the states).

   p* stays the record. This is evidence, not a certificate: the best certified lower bound is still the level-0 DNN value 0.027384.
2. **Bifurcation seeding from u₁ does not reach the low basins.** Generic multistart (Waves 4–5) found 0.02855 at best; seeding along random negative-curvature modes bottoms out near 0.02860 and misses both B and p*. Those two sit in narrow basins that only targeted continuation has found. Don't rely on either method for W7-03.
3. **C1 is positive along p*'s branch**, exactly so at four rational points. From s = 3/5 down to 0.56 the support grows from 87 to 109 and C1 rises from 0.396 to 0.545 (a floating-point track at 17 points, exact at the 4 below).

| s | support | m | min off-support slack | C1 (exact sign) | Θ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 3/5 | 87 | 0.0284379907 | 9.4e-4 | +0.3959 | +0.2764 |
| 29/50 | 90 | 0.0280413002 | 1.6e-4 | +0.4280 | +0.2848 |
| 57/100 | 97 | 0.0278122790 | 7.6e-6 | +0.4912 | +0.2990 |
| 14/25 | 109 | 0.0275428157 | 9.9e-6 | +0.5452 | +0.3229 |

At each of these points the exact KKT system was solved over the rationals, with all weights positive, the on-support residual 0, and every off-support slack positive.

## Files

- `checks/m3_search.py`: the search (float64; FISTA with adaptive restart; active-set KKT refinement). Output is in `checks/m3_search_out.json`, the log in `checks/m3_search_run.log`. It took 23 minutes on CPU.
- `checks/c1_branch_exact.py` with `checks/c1_exact_check.py`: exact KKT and C1 at rational s. Output is in `checks/c1_branch_exact.json`. At s = 3/5 the checker reproduces both Wave 6 witnesses and DeepSeek's independent C1(p*).
- A bug found along the way: the copy in `../2026-12-18_founding_lab/checks/c1_exact_check_independent.py` scales W by 125. That is exact only for s = 3/5, which is its only use there. The copy here uses exact rational entries for any s.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| No KKT point with m < m(p*) found at n = 3, s = 3/5 in 16,384 bifurcation-seeded and p*-kick runs | numerical (a search, not a certificate) | `checks/m3_search.py` | — | n/a |
| Random bifurcation-seeded continuation from u₁ bottoms out near m ≈ 0.02860 and misses B and p* | numerical | same | consistent with the Wave 4–6 multistart history | n/a |
| C1 > 0 at exact KKT points of p*'s branch at s = 3/5, 29/50, 57/100, 14/25 | computer-assisted (exact arithmetic) | `checks/c1_branch_exact.py` | C1(p*) matches the founding lab's independent `c1_at_pstar.py` | n/a |

## Closing summary

The corridor is unchanged. The F6 route survives every test made so far: C1 is positive at the lowest known minimisers and along p*'s branch. Its weak point is still that the global minimum is uncertified, and more search will not fix that.

What the next campaign should try:
- A certified lower bound on m₃(3/5) that reaches 0.0284380, for example a higher DNN or SOS level reduced by the symmetry group of C₇³ (order 16,464).
- Comparing p*'s branch with B's below s = 3/5 (B's branch is in W5_C1), to see which one is lowest where.
