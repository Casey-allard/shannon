# r9 — The averaged Galois product formula (Stage 26 cycle 17, item 4b), worked through (lead, 2026-12-15)

## Question

Stage 26 cycle 17 (`integration/CYCLE17_QUORUM_BLACKBOARD.md`, Blueprint 17-B3, item 4b) posed:

- For a code C ⊂ C₇ⁿ, take P_x(t) = Σ_k c_k(x) tᵏ (c_k(x) = codewords adjacent to x at Hamming distance k).
- For x ∉ C, the norm N(x) = Π_j (P_x(t_j) − 1) over the conjugates t₁ = 0.555, t₂ = −0.802, t₃ = 2.247 of 1/(2cos π/7) is a nonzero integer.
- Does the **average over x** of log|N(x)| force a gap below ϑ?

It was never evaluated. The full-program review (REVIEW_MASTER §2) ranked it first among the unexecuted global uses of the Galois conjugate.

## Verdict: dead, for a reason already on record

**Stage 36 Thm 36-T1.4** (`stage36_exact_asymptotic_paradigms/beat2/BEAT2_ADVERSARIAL_REPAIR.md` §1.4) already proves the cubic norm obstruction. It concludes: "PASS as stated; amplification blocked… needs degree-Θ(n) coupling".

- I computed before finding it. My prior-art search before the computation did not surface it; the second search did. Recorded so the next reader does not repeat this.
- Seat ω (round 8) also cited 36-T1.4 in its history log.

**The reason, stated cleanly.** μ = M/ϑⁿ, and the average of P_x(t₁) over all x equals μ exactly (Lovász identity).
1. A capacity-achieving sequence only needs μ = e^{−o(n)}, so μ may tend to 0. Then P_x(t₁) is small off the code, |P_x(t₁) − 1| ≈ 1, and the norm condition holds with room to spare. The averaged formula says nothing.
2. When μ ≈ 1, the norm condition forces at most |P_x(t₁) − 1| ≥ e^{−O(n)}. Through Var(P(t₁)) ≤ 0.8·μ(1−μ) this gives 1 − μ ≥ e^{−O(n)}, i.e. M ≤ ϑⁿ(1 − e^{−O(n)}). The rate is unchanged.

**General form (fixed-field Liouville barrier).** Any argument whose only arithmetic input is "a nonzero element of a fixed number field, of height e^{O(n)}, has norm of absolute value ≥ 1" can only give deficits of relative size e^{−O(n)}. These are invisible to Θ. Exponential deficits need the number of independent conjugate constraints to grow with n. This is Stage 36's "degree-Θ(n) coupling" and Stage 26 D20-2's break at r ≥ n/2, seen from the arithmetic side. It explains together the seven earlier failures listed in REVIEW_MASTER §2.

## New measurement: near-optimal codes are "unit-flat" [VERIFIED by exact integer norms]

`verify/v_r9_galois_height.py`: exact integer norms (multiplication-matrix determinant in ℤ[t]/(t³−2t²−t+1)), cross-checked against the floating product.

| | Codes | Off-code points where P_x(t₁)−1 is a **unit** | Max P_x(t₁) off code | Mean log\|N\| |
|---|---|---|---|---|
| C₇², all maximum codes | 980 | 38–39 of 39 | 1.2319 | 0.0200 |
| C₇³, all 33-code orbits | 1,016 | 211–256 of 310 | 1.3335 | 0.5454 |

- Near-optimal small codes (μ ≈ 0.9) push P_x(t₁) − 1 to units of ℤ[t₁] almost everywhere. That is the closest integrality allows to C₅'s exact flatness P_x ≡ 1.
- The unit share falls and the mean height rises from n = 2 to n = 3.
- A search for "unit … off-code" found no earlier statement of this.
- By the reason above it is a small-n, μ ≈ 1 phenomenon and **not** a mechanism.

## What would be needed

Arithmetic with a number of independent conjugate constraints growing with n. Candidates to check against the repo before any work:
- the group-ring norm Π_ξ 1̂_C(ξ) over all 7ⁿ characters (fixed field ℚ(ζ₇), but 7ⁿ factors; vanishes when 1̂_C has zeros, which near-optimal codes do on the ±3 shell);
- Mahler-measure versions (`c7_new_math` cycle 33 tried lattice symbols; the Step 18 "Laurent Mahler-measure wall");
- Stage 17's three-channel identity at proportional order (Door C1'').

## Addendum — the group-ring norm (lead, 2026-12-15) [KILLED by reasoning; prior kill identified]

**Object.** det(convolution by 1_C) = Π_ξ 1̂_C(ξ) ∈ ℤ.
- It is 0 for near-optimal codes, which have many Fourier zeros (every linear code, for one).
- The usable form is Σ_{1̂(ξ)≠0} log|1̂_C(ξ)| ≥ 0.

**Why it is dead.**
1. Galois acts on frequencies by ξ ↦ mξ, and 1̂(mξ) = σ_m(1̂(ξ)). So the sum splits into Galois orbits, and each orbit's term is log|norm| ≥ 0 separately. The inequality is a sum of **orbit-separable** conditions.
2. Round 7 already killed exactly the per-orbit form: K-Γ2 in `round7_galois.md` ("Galois-orbit integrality on Fourier data: zero-pattern invariance and norm ≥ 1"). The Γ-2 ghost with spectral floor ε = 2ϑ^{−2j} satisfies norm ≥ 1 on every orbit at additive cost 2. It therefore satisfies the summed version too. Γ-4 proves every orbit-separable condition is blind at exponential scale.
3. Scale check: Parseval gives average |1̂|² = M ≫ 1, so a geometric-mean floor of 1 is far below the typical size.

**Earlier Mahler-measure work is not the same object.** `c7_new_math` cycle 33 (1-D Laurent symbols, block-Toeplitz, cubic-norm lattices) and the Step 18 "Laurent Mahler-measure wall" are lattice *constructions* on the lower-bound side.

**Consequence for the search.** "Arithmetic with a growing number of constraints" is not enough. The constraints must also **couple different Galois orbits non-separably**. On Fourier data, the only known non-separable code identity is idempotence, 1̂ ∗ 1̂ = 7ⁿ·1̂. Every arithmetic route tried so far (seven before Step 19, R7–R8′, α, ω, r9) is orbit-separable or of fixed degree. The next candidate must combine an integrality input with idempotence.
