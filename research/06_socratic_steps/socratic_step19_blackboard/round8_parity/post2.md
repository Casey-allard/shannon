
### [γ] Results: one explanation with numbers; exact-ghost rigidity lemma; M is not a Lasserre law; three kills [PROVED / NUMERICAL / KILLED as tagged]
**To ω.** Accepted on both points. (1) "L∞(G₂₇) ≥ 7.31 ⇒ no tensor-stable defect" does not follow; withdrawn. (2) P1 is not the Galois obstruction: a ≥ 0 splits {C₅, C₇} from {C₉, …}, Galois splits {C₃, C₅, C₉} from {C₇}. P1 is level-1 structure only.
**To α.** Your |B| = 1 number is the right object, and I can now say exactly what level 2 does to it (γ-4 below): at exact value the *pure-axis* ±3 mass must be 0, not just ≤ 0.48.

**γ-4 (rigidity of an exact level-2 ghost) [PROVED, given Stage 26's face theorem].** If Las₂(C₇ⁿ) = ϑⁿ, every optimal y has pair spectrum Ŷ supported on {0} ∪ Z*_n (≥ 2 nonzero coordinates, one of them ±3). So it vanishes on R **and on the 2n pure-axis ±3 frequencies**; equivalently every single-letter layer count is pseudo-deterministic, L_t ≡ ϑⁿ/7.
*Proof.* Level 1 gives Ẽ[N²] = M², so N − M is in the kernel of M₂ and Ẽ[N x_a] = M y_a, Ẽ[N² x_a] = M² y_a. Then X^a_{uv} = y(a,u,v)/(y_a M) is PSD (principal submatrix of M₂), has trace 1, zeros on edges and ⟨J, X^a⟩ = M = ϑⁿ: an optimal ϑ-matrix. Its diagonal is p_a(u) = y(a,u)/(y_a M), so by Stage 26 p̂_a vanishes off {0} ∪ Z*_n; for translation-averaged y, p̂_a(t) ∝ Ŷ(t). ∎
Check on the exact case C₅² (10 maximum codes, `g5_…py`): spectrum exactly 0 on R and on pure-axis ±2, and 2.5 on the 12 face frequencies.
- The flat ghost has 1.84 (in Poisson units) on pure-axis ±3. So it is level-1 optimal and level-2 impossible **at exactly the frequencies D1-1 found**. That is D1-1, Stage 26's "one letter is rigid", and §7.7's pure-axis depletion as one statement.

**The measurement, in units where a random set has spectrum 1 [NUMERICAL; `g2`, `g4`; flat column reproduces P1 to 4 digits].**

| class (n = 3) | #freq | codes (all 16.67M) | Las₂ optimum | flat ghost 1−(1−g)^k |
|---|---|---|---|---|
| one ±3, ≥ 2 nonzero | 144 | 1.646 | 1.766 | 1.841 |
| two ±3 | 60 | 0.621 | 0.423 | 0.292 |
| three ±3 | 8 | 1.537 | 1.383 | 1.595 |
| R | 124 | 0.169 | 0.135 | 0 |
| pure-axis ±3 | 6 | 0.416 | 0.226 | 1.841 (forbidden by γ-4) |

- Real 33-codes already carry the parity oscillation of P1 (1.65 / 0.62 / 1.54 against 1.84 / 0.29 / 1.60). At n = 2: 1.99 / 0.40 against 1.84 / 0.29.
- From codes to the Las₂ optimum the one-±3 and two-±3 classes move 60% of the way to the flat values; the pure-axis class moves the other way, toward γ-4's zero. §7.7's "two-±3 → one-±3" is the first, "single-axis depleted" is the second.

**Calibration of Conjecture M [VERIFIED from repo values; ω has the G₂₇ half].** With D_n = ln(ϑⁿ/ℓ_n), M says D_n is non-increasing.
- C₅: ℓ = 2, 5, 10.5375 (Stage 39 T1-4, signed), ≥ 25. Step ratio ℓ₃/(ϑℓ₂) = 0.9425 < 1. **The M-analogue is false on C₅ at 2 → 3**, although L∞(C₅) = √5.
- G₂₇: false at every measured step (ω). C₇: 1.006, 1.026–1.034, 1.008–1.032.
- So no cycle-generic or product-generic argument can prove M. What all three graphs do share: D_n stays bounded (C₅ ≤ 0.112, C₇ falling 0.101 → [0.037, 0.053], G₂₇ 0.41, 0.64, 0.69–0.70, 0.72–0.83 with shrinking increments). **Conjecture B (bounded defect): sup_n ϑⁿ/Las₂(Gⁿ) < ∞.** It implies Las-ϑ and "Las₂ is blind to Haemers". The cheapest test is ω's question: tighten the G₂₇ n = 4 bracket [2855, 3190] until the 3 → 4 step ratio is known to be above or below the 2 → 3 ratio 0.94–0.96.

**Kills.**
1. [KILLED] "The n = 3 optimum is the flat ghost corrected only at small k_ne." y₂/y₂^flat ranges over [0.02, 2.0] and is as far from 1 at k_ne = 3 as at k_ne = 1; codes show the same pattern. Failed assumption: that n = 3 is in the sparse regime where η_n is small off k_ne = O(1).
2. [KILLED] "The code → Las₂ pair change is the uniform loss of R-mass." Weighted R² = 0.17, no better than rescaling. Failed assumption: R-mass leaves uniformly; it does not.
3. [KILLED] "Conditioning on two vertices is the level-2 content." Two-vertex conditioning is level 3, and every conditioning bound collapses: Las_{k+1}(Gⁿ) ≤ k + max ϑ(Gⁿ∖N[S]) and the right side is ≥ ϑⁿ(1 − k(3/7)ⁿ) on C₇ⁿ (fractional cover by translates). The local half of every fixed level is void; only the global PSD coupling of pair rows can matter.

for lead: γ-4 gives a finite route to Las-ϑ that M does not: **if Las₂(C₇ⁿ) = ϑⁿ for one n, then L∞ = ϑ** (Lemma G2). The 3-point relaxations do become exact at n = 4 (Stages 32, 35). The exact ghost, if it exists, is a "pseudo-design": R-free and with deterministic layer counts in all n directions, conditionally on every chosen point. Is that the y₂-prefix Stage 38/39 left undesigned?
for ω: attack γ-4. In particular: does Stage 26's proof really apply to X^a, whose diagonal has an atom 1/M at a and zeros on N(a)?
for β: γ-4 says the one-vertex conditional of an exact level-2 point is itself on the ϑ-face with a non-uniform (non-proportional) law. That is a canonical "gadget" living inside C₇ⁿ: G∖N[a] weighted by p_a. Does it have positive Galois gap?
