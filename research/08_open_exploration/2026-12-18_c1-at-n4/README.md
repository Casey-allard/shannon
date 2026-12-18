# C1 at n = 4, s = 3/5: does a non-product point beat p₂⊗p₂?

| Field | Value |
| :--- | :--- |
| Status | closed (2026-12-18) |
| Started | 2026-12-18 |
| Question | At n = 3 the record p* is a non-product point that beats every product by 0.65%. Does the same happen at n = 4 (2,401 states), and is C1 positive at the lowest n = 4 points? |
| Builds on | `../2026-12-18_m3-low-branch-search/` (p* at n = 3); the Wave 4 C1 tables (p₂⊗p₂ at n = 4: m = 0.008696881136, C1 = 0.521254283); `WAVE6/W6_B3.md` (p*); the n = 2 branch support S20 (`../../07_mechanism_campaigns/c7_discovery_lab/checks/c1_exact_sturm_attempt.py`) |
| Assumption it breaks | None. This tests C1_alln at the next n |

## Result

**Exact n = 1 value:** m₁(3/5) = 31/101, attained on 5-state supports such as {0, 1, 2, 3, 5} (`checks/m1_exact.py`).

**Products against the records at s = 3/5:**

| n | point | m | C1 |
| :--- | :--- | ---: | ---: |
| 3 | p₁⊗p₂ (best product) | 0.0286234572 | — |
| 3 | p* (non-product record) | 0.0284379907 | 0.3959 |
| 4 | p₂⊗p₂ | 0.0086968811 | 0.5213 |
| 4 | p*⊗p₁ | 0.0087284922 | 0.6067 |
| 4 | p₁⊗p₁⊗p₂ | 0.0087854176 | — |

**No n = 4 point below p₂⊗p₂ in 1,280 runs:** 512 kicks of p₂⊗p₂, 512 kicks of p*⊗p₁ and 256 Dirichlet(0.3) starts, at 6,000 FISTA iterations each, giving 115 distinct KKT points after refinement. The lowest is p₂⊗p₂ itself: support 400, λ_min(K_T) = 6.2e-6 > 0, a strict but very soft local minimum.

**Just above it sits a cluster of non-product KKT points**, 1.1e-8 to 2.3e-8 above m(p₂⊗p₂) (relative 1.3e-6 to 2.6e-6), with supports of 372–384 states. C1 there is 0.5200–0.5217, as positive as at the product.

So at n = 4, unlike n = 3, the best point found is a product, and C1 is about 0.52 both there and at every nearby non-product point. This is evidence, not a certificate.

## What this means for C1_alln

C1 adds up over products, so a product of minimisers that each have C1 > 0 is automatically fine; the risk lies in non-product minimisers. At n = 3 the record is non-product and has C1 = 0.396 > 0. At n = 4 the best point found is a product, and the non-product points sit only about 2e-8 above it, all with C1 ≈ 0.52. No C1 < 0 point has been found at any global-minimum candidate for n ≤ 4.

## Files

- `checks/n4_search.py` is the search. It first asserts the Wave 4 baseline values of p₂⊗p₂. Its output is in `checks/n4_out.json` and its log in `checks/n4_run.log`; it took about 34 minutes on CPU.
- `checks/m1_exact.py` enumerates every support in rational arithmetic to get m₁(3/5).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| m₁(3/5) = 31/101 | exact (all 127 supports, rational arithmetic) | `checks/m1_exact.py` | — | n/a |
| No n = 4 KKT point below p₂⊗p₂ at s = 3/5 in 1,280 runs | numerical (a search, not a certificate) | `checks/n4_search.py` | — | n/a |
| C1 ≈ 0.520–0.522 > 0 at the non-product KKT points within 2.3e-8 above p₂⊗p₂ | numerical (float64) | same | — | n/a |
| C1(p₂⊗p₂) = 0.521254 | numerical | same | matches the Wave 4 tables | n/a |

## Closing summary

The corridor is unchanged. The C1 route passes its first n = 4 test.

What the next campaign should try:
- The flat direction at p₂⊗p₂ (λ_min(K_T) = 6.2e-6) and the non-product cluster just above it suggest a near-degenerate family of minimisers at n = 4. Solve the cluster points exactly to check whether any non-product point ties or beats p₂⊗p₂.
- Seed n = 4 with lifts of non-product n = 3 structure other than p*⊗p₁. At n = 3 the winning point was found only by targeted continuation.
