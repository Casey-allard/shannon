# C1 at n = 5, s = 3/5: is anything below p*⊗p₂?

| Field | Value |
| :--- | :--- |
| Status | closed (2026-12-18) |
| Started | 2026-12-18 |
| Question | At n = 5 (16,807 states) the best product is p*⊗p₂ (m = m*·m₂ = 0.0026520437). Does a non-product point beat it, and is C1 positive at the lowest n = 5 points? |
| Builds on | `../2026-12-18_c1-at-n4/` (n = 4, and m₁ = 31/101); `../2026-12-18_m3-low-branch-search/` (p*); `../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_B3.md` (p*); the n = 2 branch support S20 |
| Assumption it breaks | None. This tests C1_alln at the next n |

## Result

1. **No n = 5 point below p*⊗p₂ in 256 runs:** 128 kicks of p*⊗p₂, 64 kicks of p₂⊗p₂⊗p₁ and 64 Dirichlet(0.3) starts, at 8,000 FISTA iterations each, giving 24 distinct KKT points. The lowest is p*⊗p₂ itself (support 1,740; λ_min(K_T) = 3.1e-6 > 0).
2. **The same soft cluster as at n = 4:** non-product KKT points sit 1.0e-9 to 6.5e-9 above p*⊗p₂, on supports of 1,706–1,724 states, with C1 = 0.6554–0.6564.
3. **The product rule checks out:** C1(p*⊗p₂) = 0.656545 = C1(p*) + C1(p₂) = 0.395918 + 0.260627.

Lowest points found at s = 3/5 for each n:

| n | point | m | m^(1/n) | C1 |
| :--- | :--- | ---: | ---: | ---: |
| 1 | p₁ | 0.3069306931 | 0.30693 | 0.2108 |
| 2 | p₂ (branch S20) | 0.0932570702 | 0.30538 | 0.2606 |
| 3 | p* (non-product) | 0.0284379907 | 0.30523 | 0.3959 |
| 4 | p₂⊗p₂ | 0.0086968811 | 0.30538 | 0.5213 |
| 5 | p*⊗p₂ | 0.0026520437 | 0.30529 | 0.6565 |

**A pattern, not a proof.** The per-coordinate value m^(1/n) is smallest for p*, so at large n the best products are built mostly from p* blocks. If no new non-product structure appeared at larger n, m_n(3/5)^(−1/n) would tend to about 3.2762, compared with ϑ(C₇) = 3.3177 at s = u₁. This describes the s = 3/5 profile, not Θ, and n = 3 shows that non-product points can win, so larger n may still hold surprises.

## A note for whoever certifies the global minima (W7-03)

A plain KKT-MILP for the global m₂(3/5) (49 binaries, one fixed by translation symmetry, big-M = 1, scipy's HiGHS) ran for 67 minutes and grew to 2.4 GB without finishing, so it was stopped. Its LP relaxation is too weak. A MILP route to certifying m₃ (343 binaries) would need much stronger cuts or symmetry handling.

## Files

`checks/n5_search.py` applies W as a tensor power, one 7×7 factor per axis, and first asserts the product baselines. Its output is in `checks/n5_out.json` and its log in `checks/n5_run.log`; it took about 17 minutes on CPU.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| No n = 5 KKT point below p*⊗p₂ at s = 3/5 in 256 runs | numerical (a search, not a certificate) | `checks/n5_search.py` | — | n/a |
| Non-product KKT points within 6.5e-9 above p*⊗p₂ have C1 ≈ 0.655–0.656 > 0 | numerical (float64) | same | — | n/a |
| C1 is additive at p*⊗p₂ | numerical | same | C1(p*) is exact (founding lab, two implementations); C1(p₂) is from Waves 3–4 | n/a |

## Closing summary

For n ≤ 5 at s = 3/5, every global-minimum candidate found has C1 > 0. Above n = 3 the lowest points are products of the n = 2 and n = 3 records, with soft clusters of non-product points just above them. What the C1 route lacks now is proofs (C1_alln, SP, G2) and certified global minima, not data.
