# The golden point s = 1/φ and the Fibonacci convergents

| Field | Value |
| :--- | :--- |
| Status | closed (2026-12-18) |
| Started | 2026-12-18 |
| Question | Which parts of the s-interpolation feel the golden point s = 1/φ, and what happens at the Fibonacci convergents of 1/φ? |
| Builds on | `../2026-12-18_subproduct-c1-conjecture/` (the C1 < 0 basin ends exactly at 1/φ: `checks/golden_check.py`); `../2026-12-18_m3-low-branch-search/` (p* and the exact checker); `../2026-12-18_s-profiles/` |
| Assumption it breaks | None. This maps a structural boundary of the s-interpolation |

Prompted by Casey's observation that the deepest test point, s = 0.615, sits next to 1/φ, and his hunch about Fibonacci.

## Results

**1. n = 1 (exact, `checks/golden_n1.py`).**
- **Two formulas.** Below 1/φ the optimum uses 5 states and m₁(s) = (s² − s − 1)/(s² + s − 5). Above 1/φ it uses 4 states and m₁(s) = (s + 1)/(2(s + 2)).
- **A kink.** Both formulas equal (√5 − 1)/4 at 1/φ, but their slopes there are 0.11373 and 0.07295, so the n = 1 profile has a corner exactly at the golden point.
- **Fibonacci values at the convergents.** By Cassini's identity, s² + s − 1 = ±1/F_(k+1)² at s = F_k/F_(k+1), and the exact values become Fibonacci expressions:
  - below 1/φ: m₁ = (1 + 2F_k F_(k+1)) / (1 + 4F_(k+1)²), which gives 3/5 → 31/101, 8/13 → 209/677, 21/34 → 1429/4625;
  - above 1/φ: m₁ = F_(k+2) / (2F_(k+3)), which gives 2/3 → 5/16, 5/8 → 13/42, 13/21 → 34/110.
- **The limit.** F₁ = 1/m₁ approaches 1 + √5 = 2φ from both sides.

**2. n = 3, the record point p*** (`checks/golden_n3.py`, `checks/golden_pstar_degeneracy.py`).
- **Stability lost linearly.** p*'s 87-state branch is a strict local minimiser from s = 3/5 up to 1/φ. Its λ_min(K_T) = 0.0635·(1/φ − s) falls linearly to zero there.
- **Exact degeneracy (computed in ℚ(√5)).** At s = 1/φ, W_SS has rank 81 of 87. The null space is spanned by the golden path vector (1, −φ, φ, −1) on six 4-path fibers of the support, two along each coordinate direction. These are the same 4-path blocks as at n = 1, whose determinant carries the factor s² + s − 1. Just past 1/φ the record point restructures; the tracker jumps from 87 to 63 states.
- **C1 exact at the convergents.** It stays positive and runs continuously through the boundary, to about 0.345:

| s | side of 1/φ | states | exact KKT | C1 |
| :--- | :--- | ---: | :--- | ---: |
| 3/5 | below | 87 | yes | 0.395918 |
| 8/13 | below | 87 | yes | 0.354547 |
| 21/34 | below | 87 | yes | 0.346413 |
| 55/89 | below | 87 | yes | 0.345175 |
| 34/55 | above | 63 | yes, but a saddle (see the correction below) | 0.345061 |

**Correction (2026-12-18, `../2026-12-18_complex-riemannian-lens/`, confirmed by three independent verifiers and rechecked here):** the 63-state point at 34/55 is a KKT saddle, not a minimiser. W_SS has exact inertia (57, 6, 0): six negative directions, one for each golden 4-run by count. The point is the continuation of p*'s support past 1/φ. The strict minimiser there is a 57-state subset of S87 with longest run 2. It has m = 5507513210011/191586074692955, which is 1.93e-7 below the saddle, and C1 = 0.283968. So C1 at the true minimiser stays positive across 1/φ, but with less margin than the table suggests.

- **Still below the product line.** The record stays below m₁(s)·m₂(s) throughout, with the gap growing from 1.9e-4 at 3/5 to 3.2e-4 at 1/φ.

**3. The C1 < 0 basin also ends at 1/φ, by a different mechanism.** The 57-state basin stops being a KKT point exactly at 1/φ because an outside slack hits zero there (`../2026-12-18_subproduct-c1-conjecture/checks/golden_check.py`).

## What it means

- **s = 1/φ is a genuine structural point of the s-interpolation.** It is the convexity threshold of the 4-vertex path, the short diagonal of the regular pentagon. Any minimiser that contains 4-path fibers must restructure there. The n = 1 profile has a proven kink; the n = 3 record point degenerates exactly. Whether the limit curve F_∞ (whose endpoint is Θ) has a kink at 1/φ is open (speculation).
- **The Cassini gap needs care.** Anything smooth that vanishes at 1/φ automatically scales like 1/F² at the convergents, since s − 1/φ ≈ (s² + s − 1)/√5. The real content is which objects transition at 1/φ, not that something scales.
- **For the C1 route:** the window [u₁, 3/5] lies below 1/φ, and the working point 3/5 is the convergent F₄/F₅ just below it, where the 4-path factor is −1/25. C1 at the record point stays positive straight through the boundary.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| m₁ has the two closed forms above, meeting at 1/φ with different slopes; the convergent values are the stated Fibonacci expressions | computer-assisted (exact, symbolic) | `checks/golden_n1.py` | matches brute-force enumeration to 1e-12 | n/a |
| At s = 1/φ, p*'s W_SS has rank 81; its null space is spanned by the golden vectors on six 4-path fibers | computer-assisted (exact, ℚ(√5)) | `checks/golden_pstar_degeneracy.py` | — | n/a |
| λ_min(K_T) at p* = 0.0635·(1/φ − s) near 1/φ | numerical | same | — | n/a |
| C1 at the record point is positive at 3/5, 8/13, 21/34, 55/89 (87 states) and at 34/55 (63 states) | computer-assisted (exact KKT and C1); **corrected**: the 63-state point is a saddle, and the minimiser at 34/55 (57 states) has C1 = 0.284 | `checks/golden_n3.py` | C1(p*) at 3/5 matches the two independent implementations; the saddle is confirmed in `../2026-12-18_complex-riemannian-lens/` (TMP-9, G-16, CX-10) | n/a |

## Closing summary

The corridor is unchanged. 1/φ is a structural boundary of the s-interpolation. The record point at n = 3 is built partly from golden 4-path fibers, and C1 stays positive across the boundary.

What the next campaign should try:
- Check whether the 63-state point just above 1/φ is a strict local minimiser, and continue the record branch upward. (Done in `../2026-12-18_complex-riemannian-lens/`: it is a saddle; the branch restructures 87 → 57 → 51 → 45 at 1/φ, α and 1/√2.)
- Look for the same mechanism at the other path thresholds: 1/√3 for 5-paths lies inside the F6 window [u₁, 0.6], though nothing transitions there at n = 1.
- Test whether the limit curve has a kink at 1/φ, starting from F₂ and F₃.
