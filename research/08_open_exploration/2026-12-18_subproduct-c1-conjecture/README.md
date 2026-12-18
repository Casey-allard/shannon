# The below-product C1 conjecture (n = 3, s = 3/5)

| Field | Value |
| :--- | :--- |
| Status | closed (2026-12-18) |
| Started | 2026-12-18 |
| Question | Do strict local KKT minimisers that beat the best product value have C1 > 0? |
| Builds on | `../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md` (the C1 < 0 witness found by support-swap basin hopping, and the request for a genuinely global condition); `../2026-12-18_c1-at-n5/` (the lowest points for n = 1–5); `../2026-12-18_c1-at-n4/` (m₁ = 31/101) |
| Assumption it breaks | It tests whether the global condition "m(p) is at most every product value" is enough to separate C1 > 0 from the Wave 6 counterexample |

## The conjecture

**Below-product C1 conjecture, n = 3, s = 3/5.** Every strict local KKT minimiser p of m₃ with m(p) ≤ T = m₁·m₂ = 0.0286234572 has C1(p) > 0.

Why this threshold:
- A global minimiser must satisfy m ≤ every product value, so the conjecture would imply C1 at global minimisers, which is what the C1 route needs.
- Wave 6 asked for a genuinely global condition that excludes its local counterexample. This one does: the counterexample has m = 0.0287362 > T.
- The threshold must be the **best** product. The counterexample is below the weaker product value m₁³ = 0.0289149, so the conjecture fails with that line.

## Evidence

**First attempt (discarded).** The first version tried only 8 × 12 swaps per step. It barely moved, and its free control did not reach C1 < 0, so its result is not counted.

**Full-neighbourhood descent** (`checks/spc_test.py`, output in `checks/spc_out.json`). Each step tries every single drop, add and swap of a support state (about 19,000 moves) and takes the first one that improves C1, in random order. Only strict local minimisers (λ_min(K_T) > 1e-9) are accepted.
- **Free control:** starting from Wave 6's support-65 point, it walks 65 → 66 → 64 → 62 states in 3 steps and reaches the C1 < 0 witness (C1 = −0.002049, m = 0.0287362).
- **Constrained to m ≤ T:** 10 chains stopped at C1 ≥ 0.196.

**Stronger run** (`checks/spc_test2.py`, output in `checks/spc2_out.json`). The pool has 3,281 strict local minimisers, including kicks of p*, of which 123 are below T. Sixteen constrained chains each had 4 random 3-swap restarts. The minimum C1 reached below T was **0.180**, at m = 0.0285498. The free control reached C1 < 0 again.

Lowest C1 seen in each band of m (pool points plus every accepted step):

| band of m | entirely below T? | lowest C1 |
| :--- | :--- | ---: |
| 0.0284380 – 0.0284588 | yes | +0.3844 |
| 0.0284796 – 0.0285004 | yes | +0.3120 |
| 0.0285004 – 0.0285213 | yes | +0.2920 |
| 0.0285213 – 0.0285421 | yes | +0.2862 |
| 0.0285421 – 0.0285629 | yes | +0.1802 |
| 0.0285629 – 0.0285837 | yes | +0.2398 |
| 0.0285837 – 0.0286045 | yes | +0.2091 |
| 0.0286045 – 0.0286254 | straddles | +0.1962 |
| 0.0286254 – 0.0286462 | no | +0.2378 |
| 0.0286462 – 0.0286670 | no | +0.2115 |
| 0.0286670 – 0.0286878 | no | +0.2160 |
| 0.0286878 – 0.0287086 | no | +0.1565 |
| 0.0287086 – 0.0287294 | no | +0.1767 |
| 0.0287294 – 0.0287503 | no | -0.0020 |
| 0.0287503 – 0.0287711 | no | +0.1438 |
| 0.0287711 – 0.0287919 | no | +0.1978 |
| 0.0287919 – 0.0288127 | no | +0.1981 |
| 0.0288127 – 0.0288335 | no | +0.2038 |
| 0.0288335 – 0.0288544 | no | +0.2334 |
| 0.0288544 – 0.0288752 | no | +0.2171 |
| 0.0288752 – 0.0288960 | no | +0.2715 |
| 0.0288960 – 0.0289168 | no | +0.2358 |
| 0.0289168 – 0.0289376 | no | +0.3490 |

The only negative value anywhere is the Wave 6 witness, above T. The deepest points, near p* and B, have the largest C1 (about 0.38–0.40).

## Status and caveats

- **Numerical evidence only, at n = 3 and s = 3/5.** The C1 < 0 basin above T is rare: generic search never finds it, and it is reached only by descending from support 65. A similarly rare basin below T could exist and be missed.
- **Generalising.** For general n and s the threshold would be the best product value over all splits, min_k m_k·m_(n−k) (taken recursively). The conjecture is stronger than C1 at global minimisers, but it may be easier to prove because it uses a checkable global inequality.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| No strict local minimiser with m ≤ m₁·m₂ and C1 ≤ 0.18 was found at n = 3, s = 3/5 | numerical (an adversarial search; not a proof) | `checks/spc_test2.py` | the same search reaches C1 < 0 above the line (control) | n/a |
| The conjecture fails with the weaker threshold m₁³ | exact (the Wave 6 witness has m = 0.0287362 < m₁³ = 0.0289149 and C1 < 0) | W6_C1; `../2026-12-18_founding_lab/checks/c1_exact_check_independent.py` | — | n/a |

## Closing summary

The corridor is unchanged. The F6 route now has a sharper and more checkable target: prove that C1 > 0 below the best product line, or find a below-line point with C1 ≤ 0.

What the next campaign should try:
- Test the conjecture at other s in [u₁, 3/5] and at n = 4 (threshold m₂² or m₁·m₃).
- Look for a proof that uses m ≤ m₁·m₂ directly, for example by comparing p with the product of its own marginals.
