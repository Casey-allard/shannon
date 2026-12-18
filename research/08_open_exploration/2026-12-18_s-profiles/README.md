# The s-profiles F_n(s) for n = 1, 2, 3

| Field | Value |
| :--- | :--- |
| Status | closed (2026-12-18) |
| Started | 2026-12-18 |
| Question | What do the profiles F_n(s) = m_n(s)^(−1/n) look like for n = 1, 2, 3 between u₁, where they equal ϑ, and s = 1, where they equal α(C₇ⁿ)^(1/n)? |
| Builds on | The s-interpolation behind the F6 route (`../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_SP.md` §2); `../2026-12-18_m3-low-branch-search/` (p*'s branch); `../2026-12-18_subproduct-c1-conjecture/checks/witness_track.py` (m₁, m₂ on a grid) |
| Assumption it breaks | None. This is a map of the objects the F6 route works with |

**Page:** [Between ϑ and Θ](https://claude.ai/artifact/B1WAMQwMqTWJT2FStrR5e4) (a claude.ai artifact, private to the owner). A static copy is in `profiles_page.html`.

## Facts the picture rests on (all standard)

- **F_n(u₁) = ϑ(C₇) for every n.** For s ≤ u₁ the matrix I + sA is positive semidefinite, so the uniform point is optimal and m_n(u₁) = ((1 + 2u₁)/7)ⁿ.
- **F_n(1) = α(C₇ⁿ)^(1/n)** by Motzkin–Straus, and F_n(s) ≥ α(C₇ⁿ)^(1/n) for every s, because uniform weight on an independent set gives m = 1/|I|.
- **Monotone and submultiplicative.** m_n(s) is non-decreasing in s and m_(a+b) ≤ m_a·m_b. So by Fekete's lemma the limit curve F_∞(s) = sup_n F_n(s) is non-increasing, equals ϑ at u₁ and equals Θ(C₇) at s = 1. Hence Θ < ϑ exactly when F_∞ drops somewhere in (u₁, 1].

## Values (each is the best point found, hence a lower bound on the true F_n)

| s | F₁ | F₂ | F₃ | best n = 3 point |
| :--- | ---: | ---: | ---: | :--- |
| u₁ | 3.31767 | 3.31767 | 3.31767 | uniform (convex point) |
| 0.5625 | 3.30721 | 3.30934 | 3.30863 | product p1 x p2 |
| 0.5750 | 3.29031 | 3.29690 | 3.29589 | search |
| 0.6000 | 3.25806 | 3.27461 | 3.27617 | search |
| 0.6500 | 3.21212 | 3.24029 | 3.24846 | continuation |
| 0.7000 | 3.17647 | 3.22243 | 3.23032 | search |
| 0.7500 | 3.14286 | 3.21032 | 3.21883 | continuation |
| 0.8000 | 3.11111 | 3.19915 | 3.20878 | search |
| 0.8125 | 3.10345 | 3.19650 | 3.20753 | 33-code (alpha = 33) |
| 0.9000 | 3.05263 | 3.17931 | 3.20753 | 33-code (alpha = 33) |
| 1.0000 | 3.00000 | 3.16228 | 3.20753 | 33-code (alpha = 33) |

The full grid has 37 points; see `checks/profiles.json`.

## Observations

1. **n = 3 overtakes n = 2 from about s = 0.575.** At s = 0.5625 the best n = 3 point found was only the product p₁⊗p₂, and F₂ is slightly higher there. From 0.575 on, F₃ > F₂ > F₁; at s = 3/5, F₃ = 3.27617 (p*) against F₂ = 3.27461.
2. **The n = 3 curve meets its code plateau early.** From about s = 0.81 to 1, the best n = 3 point found is uniform weight on a maximum (33-word) code, so F₃ stays at 33^(1/3) = 3.20753. No distribution found beats a maximum code there.

   **Correction (2026-12-18, verified in `../2026-12-18_spc-proof-blackboard/`, claim hunter-8):** this plateau is a search artifact, not the true F₃. No maximum 33-code is a KKT point for any s < 1: each has an outside state with exactly one code neighbour, whose slack is (s^d − 1)/33 < 0. Hence m₃(s) < 1/33 and F₃(s) > 33^(1/3) for every s < 1; only the endpoint s = 1 is the code value. At s = 3/4 an explicit family (a 33-code plus one outside state at distance 3) gives F₃ ≥ (3040/91)^(1/3) = 3.2207, above the value recorded here.
3. **The recorded n = 2 branch (S20/S21) stops being globally best near s ≈ 0.665**, outside the G2 window [u₁, 3/5] (see `../2026-12-18_subproduct-c1-conjecture/`).
4. **The drop is front-loaded.** Most of the descent from ϑ happens early: between u₁ and 0.6, F₃ falls by 0.0415, and over the much longer stretch from 0.6 to 1 it falls by 0.0686.

## Files

- `checks/profiles.py` computes the profiles. n = 1 is exact enumeration over all supports. n = 2 is multistart with KKT refinement. n = 3 combines continuation from p* in both directions, multistart, kicks, the products and the code value. Output is in `checks/profiles.json` and the log in `checks/profiles_run.log`.
- `profiles_page.html` is a static copy of the page.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| F_n(u₁) = ϑ and F_n(1) = α(C₇ⁿ)^(1/n) | exact (standard: convexity at u₁, Motzkin–Straus at 1) | text above | reproduced numerically at both ends | n/a |
| The tabulated F₂, F₃ are attained by explicit distributions | numerical (each point is a feasible p) | `checks/profiles.py` | — | n/a |
| From s ≈ 0.81 the best n = 3 point found is a maximum code | numerical (search); **superseded**: for every s < 1 a better point exists (no 33-code is a KKT point below s = 1) | same | refuted by `../2026-12-18_spc-proof-blackboard/` hunter-8 (verified) | n/a |

## Closing summary

The corridor is unchanged. This is a map, not a result: F_∞ lies above every curve shown, and the open question is how far it falls between u₁ and 1.
