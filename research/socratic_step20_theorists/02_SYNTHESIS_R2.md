# Step 20, round 2 — lead's red-team and synthesis (2026-12-16)

Both seats worked by reasoning only. Their sections are under "## Round 2" in `seat_omega.md` and `seat_sigma.md`.

## Corrections accepted
- **Window (Ω) [Proved].** R1's window (2.1099, 2.148] applies to the *OR-power rate of fractional Haemers*, not to a spectral point's value f(C̄₇).
  - For a spectral point with x = f(C₇) and y = f(C̄₇), the constraints are: xy ≥ 7 (monotonicity on C₇ ⊠ C̄₇), y ≤ χ̄_f(C̄₇) = 7/3, and y ≤ f(C₅) (C̄₇ ≤ C₅ in the cohomomorphism order).
  - The lead's R1 synthesis conflated these.
- **"All but finitely many primes" (Σ against Ω) [accepted].** The statement only holds per ε: μ^(p) ≤ μ^(0) + ε for all but finitely many p, with the exceptional set depending on ε. If μ^(0) = ϑ̄, infinitely many primes could exceed ϑ̄ by vanishing margins, and one prime suffices. Also, in char 0, D1 is *strictly harder* than D3, not contained in it.
- **Σ-1 (Ω against Σ) [accepted].** "Void exclusion = Lasserre" covers only inequalities that are positive combinations of products of occupancy and void indicators. Counting-type void bounds encode an α bound, so they need level ~α.
- **Σ-2 (Ω against Σ) [accepted].** Σ-2 shows Boolean-ideal Lasserre does not compose under ⊠. It does not show product-compatible bounds are useless: a sound product-compatible Φ with Φ(C₇) ∈ [Θ, ϑ) is exactly a new spectral point.

## Structural statements that survive
1. **Every known spectral point has f(C₇) ≥ ϑ (Ω) [Proved from the known list].**
   - The known points are: ϑ at (3.3177, 2.1099), the only one with xy = 7; fractional Haemers in every characteristic and projective rank at x = 3.5; the fractional clique-cover number at (3.5, 7/3); and Vrana's family between ϑ and the clique-cover point.
   - Geometric mixtures of spectral points are superadditive, not spectral points, so interpolation cannot enter x < ϑ.
   - The spectrum is not convex, so nothing forbids the region either.
   - **A point with x < ϑ must be a genuinely new extreme point.** This is Zuiddam's framework (W32.3 is its local form), so it is not new, but it is now stated without conflation.
2. **Composition dichotomy, Σ-7 [Proved, by telescoping].** Any certificate family assembled from smaller ones either:
   - has exact anchors, in which case the amortised losses must equal the gluing gains of α, which restates r12's AR / Θ < ϑ; or
   - is loss-free on all graphs, in which case it is a spectral point (face I).
   - Only certificate families given by an **n-uniform formula** escape both. Type-class indexing is a symmetry reduction, not a composition law.
3. **G₂₇ control explained (Σ) [Proved].** A PSD rank-r fitting is an orthonormal representation, so it gives ϑ(G₂₇) ≤ r. Since ϑ(G₂₇) = 9 > 7, the Haemers fittings that certify 7 are indefinite or oblique. A certificate passing the control must therefore see "trace of an oblique idempotent = its rank", which low-degree SOS cannot.
4. **Σ-6 [Proved].** Window-averaged Haemers bounds ("Haemers pockets") reduce to D1 via H(G)H(Ḡ) ≥ |V|. Rank enters a C₇ certificate only through the complement.

## Candidate objects (both [Idea])
- **Ω:** oblique-idempotent capacity in characteristic 7. It needs a characteristic-sensitive minrank lower bound that survives tensor powers. No technique for that exists, and Step 16 shows no char-7 rise at n = 2.
- **Σ:** an n-uniform, non-product level-2/3 SDP dual in the S_n ≀ D₇ commutant, built from degree-τn Christoffel–Darboux kernels in the ℤ₇ⁿ scheme (MRRW-type). Level 1 (Delsarte) is exactly ϑⁿ, and gen21 sealed MRRW1 at level 1. The A41-4 cap covers level 2 only. Weakest point: in binary coding theory no SDP has ever beaten the LP asymptotically.

## Net conclusion of Step 20 (rounds 1–2)
The project's remaining open shapes reduce to two faces of one object, and **each face coincides with a recognised hard open problem outside this project**:
- **Face I:** a new point of Zuiddam's asymptotic spectrum of graphs, below ϑ on C₇. Whether points exist beyond ϑ, fractional Haemers, projective rank, fractional clique cover and Vrana's family is open in general.
- **Face II:** an n-uniform asymptotic analysis of a level ≥ 2 SDP (Schrijver/Lasserre) bound that strictly beats the LP/ϑ rate. The analogue for binary codes, beating MRRW with SDP, has been open for decades.

So no breakthrough came from this session. What it gives is a clean statement: **deciding Θ(C₇) < ϑ by a proof requires solving an instance of one of these two problems** (by Zuiddam duality, a proof gives a Face I point; Σ-7 says any certificate is Face I or n-uniform Face II). The alternative, Branch A (Θ = ϑ), needs constructions, which this session did not address.
