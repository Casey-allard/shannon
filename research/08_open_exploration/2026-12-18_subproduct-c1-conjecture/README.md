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


## Follow-up: the C1 < 0 basin across s, against the product line (`checks/witness_track.py`)

The Wave 6 witness (support 62) and the support-65 point were followed as branches in s, using an active-set KKT solve at each step of 0.0025, while they stayed strict local minimisers. Each was compared with the best-product line T(s) = m₁(s)·m₂(s). Here m₁(s) comes from enumerating all supports, and m₂(s) from n = 2 multistart, interpolated between grid points.

**Support-62 basin family.** Tracked in steps of 0.0025, the active set passes through supports 62 → 61 → 60 and then into a neighbouring 57-state basin. *Correction (2026-12-18):* this was first described as one branch. Finer tracking, in steps of 5e-5, shows that the original support-62 branch ends near s ≈ 0.6059, and the coarse steps then landed in the 57-state basin, which ends exactly at s = 1/φ (see the golden-ratio section below). Across all of these points C1 falls from +0.060 to −0.048, and every point stays above the line, by 1.0–1.25e-4 (about 0.4% relative):

| s | support | m | T(s) | m − T | C1 | λ_min(K_T) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5900 | 70 | 0.028487318 | 0.028363788 | +1.24e-04 | +0.05999 | 4.0e-04 |
| 0.5925 | 66 | 0.028551134 | 0.028429787 | +1.21e-04 | +0.03135 | 1.3e-03 |
| 0.5950 | 66 | 0.028613786 | 0.028495785 | +1.18e-04 | +0.01982 | 1.6e-04 |
| 0.5975 | 64 | 0.028675425 | 0.028559621 | +1.16e-04 | +0.00810 | 5.0e-04 |
| 0.6000 | 62 | 0.028736216 | 0.028623457 | +1.13e-04 | -0.00205 | 1.4e-03 |
| 0.6025 | 61 | 0.028796279 | 0.028685618 | +1.11e-04 | -0.01208 | 3.8e-03 |
| 0.6050 | 60 | 0.028855609 | 0.028747779 | +1.08e-04 | -0.02281 | 2.1e-03 |
| 0.6075 | 59 | 0.028914270 | 0.028809940 | +1.04e-04 | -0.02910 | 1.8e-05 |
| 0.6100 | 57 | 0.028972511 | 0.028867713 | +1.05e-04 | -0.03245 | 1.5e-02 |
| 0.6125 | 57 | 0.029030356 | 0.028925487 | +1.05e-04 | -0.03635 | 1.3e-02 |
| 0.6150 | 57 | 0.029087749 | 0.028983261 | +1.04e-04 | -0.04148 | 9.5e-03 |
| 0.6175 | 57 | 0.029144622 | 0.029041034 | +1.04e-04 | -0.04817 | 6.1e-03 |

**Support-65 branch.** It exists for s ∈ [0.600, 0.6175], with C1 from +0.020 to −0.020, and stays 1.4–1.5e-4 above the line:

| s | support | m | T(s) | m − T | C1 | λ_min(K_T) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.6000 | 65 | 0.028765473 | 0.028623457 | +1.42e-04 | +0.01993 | 1.1e-03 |
| 0.6025 | 63 | 0.028828061 | 0.028685618 | +1.42e-04 | +0.00832 | 3.3e-03 |
| 0.6050 | 63 | 0.028890071 | 0.028747779 | +1.42e-04 | +0.00224 | 2.5e-04 |
| 0.6075 | 62 | 0.028951622 | 0.028809940 | +1.42e-04 | -0.00167 | 3.9e-04 |
| 0.6100 | 61 | 0.029012811 | 0.028867713 | +1.45e-04 | -0.00531 | 1.6e-03 |
| 0.6125 | 60 | 0.029073669 | 0.028925487 | +1.48e-04 | -0.00929 | 1.0e-03 |
| 0.6150 | 60 | 0.029134181 | 0.028983261 | +1.51e-04 | -0.01407 | 1.9e-04 |
| 0.6175 | 59 | 0.029194284 | 0.029041034 | +1.53e-04 | -0.02040 | 3.2e-04 |

**Result.** None of these points lies below the line with C1 < 0. The known negative-C1 basins stay above the best-product line by a stable margin wherever they exist.

## The golden-ratio endpoint (`checks/golden_check.py`, output in `checks/golden_check.out.txt`)

Casey noticed that the deepest test point, s = 0.615, sits close to 1/φ = 0.6180340. It is not a coincidence. Two exact facts:

1. **n = 1.** The 5-state supports of m₁(s), for example {0,2,4,5,6}, which contains the 4-vertex path 4–5–6–0, have det W_SS = (s² − s − 1)(s² + s − 1). This vanishes at s = 1/φ, and the n = 1 optimum switches from 5 states to 4 exactly there.
2. **n = 3.** The 57-state C1 < 0 basin, at s = 1/φ computed exactly in ℚ(√5), has every weight positive and every outside slack positive except one: state (5,4,4) has slack exactly 0. The smallest other slack is 2.3e-4. So the basin stops being a KKT point exactly at s = 1/φ. Its matrix W_SS stays invertible there, so the mechanism differs from n = 1: here an outside state becomes tight.

So s = 1/φ is a structural boundary of the s-interpolation, and C1 < 0 basins can end exactly on it. The F6 window [u₁, 0.6] lies below it.

**Side result for G2.** At each grid point, n = 2 multistart (768 starts plus KKT refinement) was compared with the recorded n = 2 branch (supports S20/S21):

| s | global m₂ (multistart) | recorded branch | branch − global |
| :--- | ---: | ---: | ---: |
| 0.5575 | 0.0910111826 | 0.0910111826 | 2.8e-17 |
| 0.57 | 0.0917285731 | 0.0917285731 | 2.8e-17 |
| 0.5825 | 0.0923955447 | 0.0923955447 | 2.8e-17 |
| 0.595 | 0.0930201758 | 0.0930201758 | 1.4e-17 |
| 0.6 | 0.0932570702 | 0.0932570702 | 0.0e+00 |
| 0.6075 | 0.0935974461 | 0.0935974461 | 1.4e-17 |
| 0.62 | 0.0941220703 | 0.0941220703 | 2.8e-17 |
| 0.6325 | 0.0946099619 | 0.0946099619 | 0.0e+00 |
| 0.645 | 0.0950687719 | 0.0950687719 | 2.8e-17 |
| 0.6575 | 0.0954933369 | 0.0954933369 | 1.4e-17 |
| 0.67 | 0.0958258270 | 0.0958771578 | 5.1e-05 |
| 0.6825 | 0.0960335733 | 0.0962119206 | 1.8e-04 |
| 0.695 | 0.0962254530 | 0.0964867956 | 2.6e-04 |
| 0.7075 | 0.0964138772 | 0.0966909925 | 2.8e-04 |
| 0.72 | 0.0965989238 | 0.0969593546 | 3.6e-04 |
| 0.7325 | 0.0967806683 | 0.0972173951 | 4.4e-04 |
| 0.745 | 0.0969591843 | 0.0974649370 | 5.1e-04 |

On [0.5575, 0.6575] the recorded branch is the best point found, to about 1e-17. That covers the G2 window [u₁, 3/5] on this grid, from 0.5575 up. Beyond about s = 0.665 a lower point exists, but that is outside the window. This is numerical support for G2 on a grid, not a proof.


## Follow-up: the same test at s = 0.615, where the C1 < 0 basin is deepest (`checks/spc_test_s.py`)

The test was rerun with the same machinery at s = 0.615:
- **Setup:** m₁ = 0.3086709, m₂ = 0.0939187 (n = 2 branch, global on the grid), so the line is T = 0.0289899833. The pool has 3,228 strict local minimisers, 126 of them below T.
- **Free control:** the support-62 point re-solved at s = 0.615 sits at C1 = −0.0415, with m above T by 9.8e-5. The support-65 start descends to C1 = −0.0381, also above T.
- **Constrained below T:** 16 chains with 4 restarts each bottomed out at **C1 = 0.117**. The only negative values in the C1-by-m map are above T.

So the conjecture holds at s = 0.615 too. One trend needs watching: the lowest C1 found below the line falls from 0.180 at s = 0.60 to 0.117 at s = 0.615, so at larger s a below-line point with C1 < 0 may appear. The F6 route needs only the window [u₁, 0.6].

**Correction (2026-12-18, verified in `../2026-12-18_spc-proof-blackboard/`):** the below-line figures in this campaign (0.196 and 0.180 at 3/5, 0.117 at 0.615) were limits of this search, not of the landscape. Descents that cross the line from above, and Lagrangian seeds, found exact strict minimisers below the line with much lower C1:
- S57 at 3/5: C1 = +0.0696808, m − T = −6.316e-5. This was also rechecked with this repo's older exact checker (`../2026-12-18_m3-low-branch-search/checks/c1_exact_check.py`), which shares no code with the blackboard.
- S59: C1 = +0.0774.
- On S57's branch, C1 falls to 0.0116 at s = 249/400.

The conjecture is still unrefuted at 3/5, but its margin is far smaller. It is also not uniform in s: above 1/√2 there are exact strict minimisers with C1 < 0 below the best-known product line (blackboard claim hunter-1). In addition, the window must exclude its left endpoint: at s = u₁ the plane {z = 2x + 3y} is a global minimiser with C1 = −0.944 (basecases-6). So F6 should be stated on (u₁, 0.6].

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| No strict local minimiser with m ≤ m₁·m₂ and C1 ≤ 0.18 was found at n = 3, s = 3/5 | numerical (an adversarial search; not a proof); **superseded**: S57 lies below the line with C1 = 0.0697 | `checks/spc_test2.py` | the same search reaches C1 < 0 above the line (control); S57 is exact in `../2026-12-18_spc-proof-blackboard/` theory-8 | n/a |
| Along the tracked C1 < 0 basins (supports 62 → 57, s ∈ [0.590, 1/φ)) every point stays 1.0–1.25e-4 above m₁(s)·m₂(s) | numerical (float64 branch tracking) | `checks/witness_track.py` | — | n/a |
| The 57-state C1 < 0 basin ends exactly at s = 1/φ (outside state (5,4,4) has zero slack, everything else strict); the n = 1 optimum changes at 1/φ through det = (s² − s − 1)(s² + s − 1) | computer-assisted (exact, ℚ(√5)) | `checks/golden_check.py` | — | n/a |
| At s = 0.615 the constrained search below m₁·m₂ bottoms out at C1 = 0.117, while the free control is at −0.041 | numerical (an adversarial search); **superseded**: S57's branch is below the line at 123/200 = 0.615 with C1 = 0.0357 (exact) | `checks/spc_test_s.py` | `../2026-12-18_spc-proof-blackboard/` theory-9 | n/a |
| On a grid over [0.5575, 0.6575] the recorded n = 2 branch is the best n = 2 point found | numerical (multistart) | same | — | n/a |
| The conjecture fails with the weaker threshold m₁³ | exact (the Wave 6 witness has m = 0.0287362 < m₁³ = 0.0289149 and C1 < 0) | W6_C1; `../2026-12-18_founding_lab/checks/c1_exact_check_independent.py` | — | n/a |

## Closing summary

The corridor is unchanged. The F6 route now has a sharper and more checkable target: prove that C1 > 0 below the best product line, or find a below-line point with C1 ≤ 0.

What the next campaign should try:
- Test the conjecture at other s in [u₁, 3/5] and at n = 4 (threshold m₂² or m₁·m₃).
- Look for a proof that uses m ≤ m₁·m₂ directly, for example by comparing p with the product of its own marginals.
