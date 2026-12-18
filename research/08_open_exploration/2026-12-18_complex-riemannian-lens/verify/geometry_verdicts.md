# Adversarial verification of seat GEOMETRY: verdicts

Campaign `research/08_open_exploration/2026-12-18_complex-riemannian-lens/`, 2026-12-18. Verifier for `seats/geometry.md` (claims G-1 … G-28 as listed by the orchestrator; G-8, G-27 and G-29 were not in the list).
**Corridor unchanged:** 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. Nothing below bears on Θ < ϑ or Θ = ϑ directly.

## How the checks were done

- **Zero shared code.** All scripts are new: `verify/geometry_adv_*.py` plus the helper module `verify/geometry_adv_lib.py`. Nothing is imported or copied from `checks/geometry_*.py`, the seat's own `verify/geometry_verify_independent.py`, or the sibling seats. Data (supports S20, S87/N87, S62, S57g, the 24 square states) were taken from the cited files only as input.
- **Different methods.**
  - Exact Sylvester inertia by symmetric congruence, over Q, Q(√5) and Q[t]/(t³ − 2t² − t + 1). The seat used real-root isolation and LDLᵀ.
  - Fraction-free Bareiss leading minors (Sylvester's criterion).
  - Polynomial identities proved by evaluating at more points than the degree.
  - A symmetry-reduced LP (HiGHS) for the ϑ hull program. The seat used a CLARABEL/SCS SDP.
  - Wolfe's minimum-norm-point algorithm.
  - CP-SAT for α(C₇⊠C₇).
  - An exact analytic-perturbation derivation (in Q(√5)) of the limit of the 87-state branch at 1/φ.
  - A structural run-pattern enumeration for C₉ and C₁₁, with exact rational bisection and exact number-field equalities.
  - Own multistart and active-set searches.
  - 40–60-digit mpmath for Fisher–Rao Hessians and transfer matrices.
- **Hygiene.** Run as `PYTHONDONTWRITEBYTECODE=1 TMPDIR=…/scratch CUDA_VISIBLE_DEVICES= python -B -W error`, CPU only. No files were written outside `verify/`, and `scratch/` holds only its `.gitkeep`.

## Summary

| Id | Verdict | One-line reason | Check |
| :--- | :--- | :--- | :--- |
| G-1 | confirmed | exact inertia at 16 rationals and at the 3 cubic roots; det = (2s+1)(s³−2s²−s+1)² | `geometry_adv_spectral.py` |
| G-2 | confirmed | exact inertia at 13 rationals; rank 3, inertia (3,0,2) at 1/φ in Q(√5) | `geometry_adv_spectral.py` |
| G-3 | confirmed | product-formula counts, numeric n ≤ 4; exact n = 2 at 3/5, 1, 5/2 and at u₁ | `geometry_adv_spectral.py` |
| G-4 | confirmed | 60-digit Gram error 4e-61; handle = ϑ(C₇); ϑ(C̄₇) = 1+2u₁; C₅ umbrella √5 | `geometry_adv_spectral.py`, `geometry_adv_convex.py` |
| G-5 | confirmed | proofs (a), (b), (c) checked line by line; α(C₇⊠C₇) = 10 by CP-SAT | `geometry_adv_spectral.py` |
| G-6 | confirmed | duality proof checked; symmetry-reduced LP = 1/ϑ on 5 graphs; 13 non-vertex-transitive graphs | `geometry_adv_convex.py` |
| G-7 | confirmed | proof checked; 400 exact rational KKT instances (340 indefinite, 140 singular), 0 violations | `geometry_adv_kkt.py` |
| G-9 | confirmed | proofs checked; Lemma 2.7 exact on 56 instances; parity and tan formula for k = 2..30 at 60 digits | `geometry_adv_kkt.py` |
| G-10 | **partially** | correct for axis runs; but "1/√2 cannot be a pin" fails for 2-D shapes at n ≥ 2 (the diagonal 4-cycle "diamond" pins at exactly 1/√2) | `geometry_adv_kkt.py`, `geometry_adv_n2.py`, `geometry_adv_counterexamples.py` |
| G-11 | confirmed | every change sits at an even threshold to ≤ 1.4e-16, with exact equality of pattern values there; no change at s₇, 1/√3, 1/√2 | `geometry_adv_n1.py` |
| G-12 | confirmed | exact at 71 rationals (the seat's 11 included); heptagon in the cubic field; golden segment exact in Q(√5) | `geometry_adv_n1.py` |
| G-13 | confirmed | topological argument checked; FR Hessian at uniform = (2/7)(I+sA) by finite differences to 2e-16 | `geometry_adv_n1.py` |
| G-14 | confirmed | 87 Bareiss leading minors positive; exact KKT; 256 exact slacks > 0 | `geometry_adv_n3.py 14` |
| G-15 | confirmed (upgraded to exact) | exact perturbation theory in Q(√5): rank 81; Gᵀ W′ G has inertia (0,6,0); exactly 24 zero limit weights = six squares, none on golden runs | `geometry_adv_n3.py 15` |
| G-16 | confirmed (index now exact) | exact inertia (57,6,0) of W_S63 at 34/55, 31/50, 5/8, 63/100, with exact KKT validity; C1(34/55) = 0.3450606 | `geometry_adv_n3.py 16` |
| G-17 | confirmed | exact m, slacks, minors and C1 = 0.283967668; product-line gap 3.168e-4; descent cluster C1 ∈ [0.2951, 0.3223] (one minimum missing from the seat's list) | `geometry_adv_n3.py 17` |
| G-18 | confirmed | own tracking reproduces the C1 < 0 basin; exact Q(√5) annihilation; the only zero slack is at (5,4,4) | `geometry_adv_n3.py 18` |
| G-19 | confirmed | pinwheel structure; weight formula proved (33-point identity); exact Q(√5) end at 1/φ; W_S20 positive definite there | `geometry_adv_n2.py` |
| G-20 | confirmed | 40-digit retraction second differences = 8m K_T ⊕ 4·slack to ≤ 4.5e-17 at four points (incl. the index-6 saddle) | `geometry_adv_kkt.py` |
| G-21 | confirmed | exact-rational finite differences match the response and second-variation formulas to ≤ 8e-16; C1 = Neumann form; Φ − C1 = D_res | `geometry_adv_kkt.py` |
| G-22 | **partially** | KKT, value, spectrum and slack formulas hold; "products of strict local minima are strict" holds only for non-degenerate minima: exact 3-state counterexample with zero slacks | `geometry_adv_kkt.py`, `geometry_adv_counterexamples.py` |
| G-23 | confirmed | handle proof checked (the m = 0 edge case is trivial); Wolfe algorithm on 30 random PSD pairs, relative error ≤ 3.5e-14 | `geometry_adv_convex.py` |
| G-24 | confirmed (as speculation) | all DOIs and arXiv ids verified; quoted facts match the papers; correctly labelled as an analogy | reference lookup (research-desk) |
| G-25 | confirmed | det identities proved for k ≤ 16, n ≤ 15; N(s_k)^{k+1} = −I first at power k+1, exactly, for k = 2,3,4,5,6,8; rotation angle 2θ | `geometry_adv_spectral.py` |
| G-26 | confirmed | traces, d_H, side length, {7,3} invariants, C₅ self-complementarity all reproduced; stronger negative: tr N(u)²N(1) = −2 for every u | `geometry_adv_spectral.py` |
| G-28 | **partially** | facts about the 5-cell shape F are exact and correct, but F does not occur in the n = 2 branch; the event at r is carried by two 6-cell zigzag paths with the same determinant | `geometry_adv_n2.py`, `geometry_adv_counterexamples.py` |

## Details

**G-1 (confirmed).**
- The eigenvalue formula is circulant diagonalisation. The zero of k = 2 is −1/(2cos(4π/7)) = u₂, and that of k = 3 is u₁. Both were checked to 60 digits.
- The identity det(I+sA(C₇)) = (2s+1)(s³−2s²−s+1)² was proved by equality at 20 rational points (degree 7).
- Exact inertia at 16 rationals matched the claimed table in every interval, including 56/25 < u₂ → (5,2,0) and 9/4 > u₂ → (3,4,0).
- Exact inertia in the cubic field at its three real embeddings: u₁ gives (5,0,2) and u₂ gives (3,2,2), both as claimed. The third root, −0.80194, gives (4,1,2); the claim lists only open intervals there, and the rank is 5 at all three roots.

**G-2 (confirmed).**
- Exact inertia at 13 rationals, including (5,0,0) at 617/1000 and (3,2,0) at 619/1000.
- At 1/φ (Q(√5)), the rank is 3 and the inertia (3,0,2).
- det = (1+2s)(1−s−s²)², proved by a 13-point identity.

**G-3 (confirmed).**
- The counts follow from products of λ_k: with 5 positive and 2 negative single-letter eigenvalues, n₋ = Σ_{j odd} C(n,j)2ʲ5^{n−j} = (7ⁿ−3ⁿ)/2. For s > u₂ (3 positive, 4 negative) the count is (7ⁿ−(−1)ⁿ)/2.
- Numerically, for n ≤ 4 at 9 values of s and at u₁, sign counts and the full spectrum agree with the product formula (maximum deviation 1.1e-11).
- Exact n = 2: (29,20,0) at 3/5 and at 1, (25,24,0) at 5/2, and (25,0,24) at u₁ (cubic field).

**G-4 (confirmed).**
- The explicit vectors have Gram error 3.9e-61 at 60 digits, with λ₃(u₁) = 0, λ₁ = 1.6920 and λ₂ = 0.7530.
- The handle value 1/(c·u_j)² equals ϑ(C₇) to 1e-60, and ϑ(C₇)(1+2u₁) = 7.
- ϑ(C̄₇) = 1+2u₁ is reproduced independently by the symmetry-reduced LP of G-6 (0.473952458199 = 1/(1+2u₁)).
- The C₅ umbrella at 1/φ has λ₂ = 0, handle value √5 and cos² = 1/√5, all exact to 60 digits.

**G-5 (confirmed).**
- (a) Both arguments are correct. Distinct codewords of an independent set differ, in some coordinate, by a distinct non-adjacent pair, so the tensor factors are orthogonal. In the ϑ ≤ d bound, u_i⊗v_i is orthonormal by the complementary orthogonality pattern; Bessel's inequality and averaging (c·u_i)² = 1/d over the sphere finish it. This uses Lovász 1979 Thm 5.
- (b) Each of the 7 steps uses only orthogonalities at cyclic distance 2 or 3. The pairs (0,2), (0,3), (0,4), (0,5), (2,4), (5,2), (3,5), (6,2), (6,4), (1,4), (1,6), (1,3) were checked mechanically.
- α(C₇⊠C₇) = 10: CP-SAT returned an optimal solution with bound 10.
- L-BFGS from 400 restarts: the minimum of Σ_{non-adjacent}(u_i·u_j)² is 0.6308 in R³ and 2.2e-17 in R⁴.
- (c) The clique-cover representation is valid.

**G-6 (confirmed).**
- The proof is correct:
  - the supporting-hyperplane handle gives the upper bound;
  - the Lagrange dual of max{t : M − tJ ⪰ 0, M ∈ 𝓜(G)} is min{tr B : B ⪰ 0, ⟨J,B⟩ = 1, B_ij = 0 on edges}, which rescales to 1/ϑ;
  - Slater holds at (I, 0);
  - M − tJ ⪰ 0 bounds the affine hull too.
- Independent checks:
  - The translation-invariant reduction (lossless for this convex program on Cayley graphs) gives an LP. It equals 1/ϑ to < 1e-9 on C₅, C₇, C̄₇, C₅⊠C₅ and C₇⊠C₇.
  - On 13 non-vertex-transitive graphs, the hull SDP value and Wolfe's min over the simplex at the optimal M both equal 1/ϑ from the separate Lovász SDP to ≤ 1e-6 relative. The graphs include the wheel W₅ (√5), C₇ + chord (1+√5) and C₉ + chord (2+√5).

**G-7 (confirmed).**
- The proof is correct:
  - the decomposition v = (𝟙ᵀv)p + d makes the form block-diagonal;
  - d = diag(√p)w is a bijection √p^⊥ → 𝟙^⊥;
  - 𝟙 = W_SS p/m ∈ range;
  - (c) and (d) are standard.
- Exact test: W = Πᵀ B Π + mJ, where p_i = r_i² for a rational point r on the unit sphere, so that K_T is rational. Over 400 instances (340 indefinite, 140 singular), inertia(W) = (1,0,0) + inertia(K_T) held in every case, and every exact kernel vector had zero sum.
- On the "new" label: the positivity special case K_T ≻ 0 ⇔ W_SS ≻ 0 is also stated in the parallel `2026-12-18_spc-proof-blackboard/seats/hunter.md` R3 (bordered inertia, same date). It is also in `WAVE6/W6_C1.md` §4.1, and bordered/Haynsworth inertia appears in WAVE1 (W1_SPEC, W1_CONIC). The full inertia identity at saddles appears new to the record.

**G-9 (confirmed).**
- Thm 2.6 (i)–(iii) are correct: PSD together with gᵀW_SS g = 0 gives W_SS g = 0, then use 2.3(b); w = diag(√p)⁻¹g lies in ker K_T and is ⊥ √p.
- Lemma 2.7: the two-way computation of gᵀWp is correct. On 56 exact random instances (W_TT built with a prescribed zero-sum kernel vector, g_y ≠ 0), slack_y = 0 exactly in all.
- Prop 2.8, for k = 2..30 at 60 digits:
  - residual < 1e-50 and a 1-dimensional kernel;
  - sum 0 for even k and tan(π/(2(k+1))) for odd k, to 1e-50;
  - reversal factor (−1)^{k+1}.
  - k = 1 has no threshold, since P₁ = [1].

**G-10 (partially).**
- **Confirmed:**
  - s_k = u₁(C_{k+1}) for even k;
  - the C_{k+1} null mode sin(2π(k/2)x/(k+1)) vanishes at x = 0 and restricts to the P_k null vector (k = 2..20, 60 digits);
  - the golden vector is (1,−φ,φ,−1);
  - the even run thresholds inside (u₁, 1) reduce to {1/φ};
  - axis 3-runs and 5-runs cannot pin.
- **Refuted as an unqualified statement:** "1/√2 cannot be a pin" fails for two-dimensional configurations at n ≥ 2.
  - The diamond {(0,1),(1,0),(2,1),(1,2)} ⊂ Z₇² has all four adjacencies diagonal, so its Gram is I + s²A(C₄).
  - Exactly at s² = 1/2 the kernel is 1-dimensional, spanned by (1,−1,1,−1), which has zero sum. The inertia is (4,0,0) at s² = 12/25 and (3,1,0) at 13/25.
  - So by the seat's own Thm 2.6(iii) the diamond can pin at s = 1/√2.
  - A census of king-connected shapes of ≤ 6 cells found 845 fixed shapes with threshold exactly 1/√2. Of these, 207 have a zero-sum kernel and contain no axis 3-run.
- **At 1/√3:** 22 shapes have that threshold, all contain an axis 5-run, and none has a zero-sum kernel. The claim survives there up to 6 cells.
- The seat's own Thm 2.9 text qualifies the non-pins as "(5-runs)" and "(3-runs)"; the claim line drops the qualifier.

**G-11 (confirmed).**
- Method: run-pattern reduction (exact). Every n = 1 support is a cycle of runs and gaps; the value is 1/Στ(k_i); validity means positive weights, P_k positive definite, and gap slacks (gap 1 or 2 only). This was scanned on an exact grid of step 1e-4, with each change located by exact rational bisection to 1e-15.
- C₉:
  - (1,6) → (1,1,4) at 0.554958132087371 (|Δ| from u₁(C₇) is 7.7e-17);
  - (1,1,4) → (1,1,1,2) at 0.618033988749895 (1.4e-16).
- C₁₁: changes at 0.532088886237956 = u₁(C₉) (3.3e-17), then at u₁(C₇) and at 1/φ.
- No change across s₇, 1/√3 or 1/√2.
- At each even threshold the two patterns' values are exactly equal: τ(k)(s_k) = 1 + τ(k−2)(s_k) for k = 4, 6, 8 in Q(√5), Q(u₁) and Q(u₁(C₉)), with the singular run handled by the bordered system.
- Cross-connection found here: τ(k)(s_k) = ϑ(C_{k+1}) (2.23607, 3.31767, 4.36009). At the pin, the run's KKT value is the ϑ-value of the cycle it completes, which is consistent with Thm 2.9.

**G-12 (confirmed).**
- Exhaustive exact enumeration of all 127 supports at 71 rationals in (u₁, 1), the seat's 11 included. At every point:
  - exactly 7 global minimisers, of type (1,4) below 1/φ and (1,1,2) above;
  - all strict (W_SS ≻ 0 exactly, slacks > 0);
  - all principal blocks nonsingular;
  - m₁ equal to the closed forms.
- At u₁ (cubic field): the P₄+P₁ point satisfies p − 𝟙/7 ∈ ker(I+u₁A) exactly, f = (1+2u₁)/7 exactly, and p₄ = p₆ = 0. Also |w| = |p̂(3)| = u₁ and min_x Re(wω^{3x}) = −1/2 (inradius 1/2, circumradius u₁).
- C₅ pentagon vertex: exact.
- Golden segment in Q(√5):
  - f(A) = f(B) = f(midpoint) = f(quarter point) = (s+1)/(2(s+2)) at 1/φ;
  - B − A ∝ (1,−φ,φ,−1) on {0,1,2,3};
  - the midpoint support is {0,1,2,3,5};
  - the slacks of A are exactly 0 at 2 and 6, and 0.0729 at 4.
- As stated, this is exact at sampled rationals, not a whole-interval proof.

**G-13 (confirmed).**
- The obstruction is sound:
  - quasi-convexity, or geodesic quasi-convexity, gives connected sublevel sets;
  - homeomorphisms preserve connectedness;
  - G-12 at 3/5 gives 7 isolated strict global minimisers, so small sublevel sets are disconnected (locally star-shaped, hence exactly 7 components).
- Softmax maps onto the open simplex; the components persist there.
- Fisher–Rao Hessian at uniform, by 40-digit second differences on the sphere (divided by 4), equals (2/7)(1+2s cos(2πk/7)), k = 1..6, to ≤ 1.7e-16 at s = 0.5, u₁, 0.6 and 1. There are 2 negative eigenvalues for s > u₁, with −0.0231893 at 3/5.

**G-14 (confirmed).**
- p* = N87/623985576 satisfies W_SS p* = m𝟙 exactly with m = 2218112/77998197; my own exact solve reproduces p* and m.
- All 87 Bareiss leading principal minors of 125·W_SS are positive.
- All 256 outside slacks are exactly positive (minimum 9.403e-4).
- So p* is a strict local minimiser (Thm 2.3(d)).

**G-15 (confirmed; status upgraded from numerical to exact).**
- The analysis was done exactly in Q(√5) at s* = 1/φ:
  - rank W_SS = 81 (prior), and the six golden vectors span the kernel;
  - Gᵀ(dW/ds)G has inertia (0,6,0), so exactly 6 eigenvalues cross zero linearly with negative slope;
  - z(s) = W(s)⁻¹𝟙 is analytic at s*, since 𝟙 ⊥ ker and Gᵀ W′ G is nonsingular. Its limit is fixed by W₀z₀ = 𝟙, GᵀW′z₀ = 0, and was solved exactly through the bordered system.
- **The limit has exactly 24 zero weights.** They form six disjoint 2×2 squares, identical to the complex seat's list, and none lies on a golden run.
- The first-order coefficients there are all negative (linear vanishing), and S₆₃ contains all six golden runs.
- Limit m = 0.028744838476699 = (165 − 4√5)/5429.
- Rational cross-check at 377/610 and 987/1597: relative error 1.5e-6 and 2.1e-7, proportional to δ.

**G-16 (confirmed; index exactly 6 is now exact).**
- On S63 = S87 minus the 24 squares, exact KKT holds at 34/55, 31/50, 5/8 and 63/100 (weights ≥ 1.1e-3, slacks ≥ 9.5e-6).
- Exact Sylvester inertia of W_SS is (57,6,0) at all four, so n₋(K_T) = 6 by G-7, with no negative slacks: Fisher–Rao index 6 (also seen in G-20 at 5/8).
- At 34/55, m = 20592591892231129/716335514811292115 and C1 = 0.3450606015, matching the golden-convergents row. That row is a saddle.

**G-17 (confirmed).**
- S57g ⊂ S63, with one interior state dropped from each golden run (positions 2,2,1,1,2,2).
- Exact KKT with m = 5507513210011/191586074692955; all 286 slacks > 0 (minimum 5.87e-6); all 57 Bareiss minors > 0.
- C1 = 0.2839676682 > 0 exactly; maximum run 2.
- **Product line.** m₁ = 89/288 exactly. My own multistart gives m₂ = 0.0940489402895 (16 states, exact KKT), so m₁m₂ − m = 3.168e-4 (absolute; 1.09 % relative).
- **Cluster.**
  - Active-set descents from all 4⁶ one-per-run deletions give 10 distinct local minima at 34/55 and 9 at 5/8, all with 57 states. The lowest are S57g and, at 5/8, 0.0288426892 (C1 0.28830), as claimed.
  - The next five distinct minima have C1 in [0.2951, 0.3223] over both s, inside the claimed [0.295, 0.322].
  - Minor: at 34/55 the seat's six-lowest list misses a minimum, m = 0.0287470492 with C1 = 0.30106; it lies inside the range.

**G-18 (confirmed).**
- My own active-set tracking from S62 (0.6 → 0.6175 in steps of 0.0025) gives 62 → 61 → 60 → 59 → 57 states. This is the C1 < 0 basin: m(0.615) = 0.029087748645886 and C1 = −0.041477, matching `witness_track.json`.
- In Q(√5) at 1/φ:
  - W restricted to S57 ∪ {(5,4,4)} annihilates (1,−φ,φ,−1) on (5,4,2..5);
  - all weights are positive;
  - the only zero slack is at (5,4,4), and there are no negative slacks (other slacks ≥ 2.26e-4).
- Lemma 2.7 therefore forces the zero slack.

**G-19 (confirmed).**
- Decoding, the pinwheel structure, the absence of adjacency to the other 12 states, mutually non-adjacent arms, and the square–arm coupling s² + s were all checked symbolically.
- The weight formula (s²+s−1)/((s−1)(s+1)³) was proved by exact agreement at 33 rationals (numerator degree ≤ 20). A hand derivation with the 4-fold pinwheel symmetry gives the same formula.
- S20 is a strict local minimum exactly at every checked s up to 61803/100000, and invalid at 6181/10000 (square weights negative).
- In Q(√5) at 1/φ:
  - the square weights are exactly 0;
  - W_S20 has inertia (20,0,0);
  - m(S20) = m(S16);
  - the square slacks against S16 are exactly 0.
- S16 is a strict local minimum at 6181/10000, 5/8 and 16/25. The maximum axis run is 3, so there is no P₄ minor.

**G-20 (confirmed).**
- The derivation is correct:
  - the Riemannian gradient is 4x∘(Wp − f𝟙);
  - Hess = P(∇²f − 4m I)P;
  - the support block is 8(p∘v)ᵀW(p∘v);
  - the normal blocks are 4·slack;
  - the cross terms vanish;
  - Fisher–Rao = round/4, since Σdp²/p = 4|dx|² (checked).
- 40-digit second differences along retractions match 8m K_T ⊕ diag(4·slack) to ≤ 4.5e-17 relative at the n = 1 optimum, at S20, at p* and at the 63-state saddle at 5/8. The full n = 1 spectrum agrees to 9.6e-16.
- λ_min(K_T) = λ_min(Hess_FR,S)/(2m), and the Morse index is 6 at the saddle.

**G-21 (confirmed).**
- The derivation is correct:
  - dW/dt = W∘a;
  - m′ = mE;
  - W p′ = −m(h − E), with u = h − E ∈ T;
  - E′ = Var_q(a) + 2p′ᵀh;
  - expanding Var_r gives C1 = 4Var_p(h) − 2E_q[(h_X−E)(h_Y−E)] − Var_q(a) + E = 2⟨u,(2I−K)u⟩_p − (Var_q(a) − E).
- Exact-rational central differences (ε = 1e-9) at n = 1, S20 and p*: dp/dt error ≤ 7.8e-16 and (log m)″ error ≤ 2.2e-16.
- C1 from its definition (exact) equals the Neumann form, and Φ − C1 = 2⟨u, K⁻¹(I−K)²u⟩_p = D_res, both to ≤ 4.4e-16.
- The (C1, Φ) values reproduce the seat's.

**G-22 (partially).**
- **Confirmed:**
  - Segre points;
  - p⊗q is KKT with value mm′;
  - all 243 outside slacks of p₁⊗p₂ at 3/5 (support 5 × 20 = 100 states) equal m′sl, m·sl′ and m·sl′ + m′·sl + sl·sl′ exactly;
  - the spectrum union holds (error 1.7e-15);
  - products of non-degenerate strict minima (K_T ≻ 0 and all slacks > 0) are strict, which is what the seat's argument proves and uses.
- **Refuted as stated for general symmetric W:**
  - W = ½J + [[0,0,0],[0,11/10,−1],[0,−1,11/10]] and V = ½J + [[0,0,0],[0,1/10,1],[0,1,1/10]].
  - e₁ is a strict (even global) minimiser of both, with zero slacks.
  - But P(t) = e₁₁ + t(−2e₁₁ + e₂₂ + e₃₃) is feasible and F(P(t)) = 1/4 − (29/50)t² exactly, so e₁⊗e₁ is not even a local minimiser.
- With nonnegative entries (the C₇ setting), no counterexample was found in 1296 random 3-state instances; the minimum critical form was +1.1e-4. The general degenerate case remains unproved.

**G-23 (confirmed).**
- The handle argument is correct; if δ_u = 0 the product hull also contains 0.
- Wolfe's min-norm point on 30 random PSD pairs with mixed-sign entries (26 with m₁m₂ > 0): maximum relative error 3.5e-14.
- C₇ at 3/5: the S20 value 0.0932571 is below m₁² = 0.0942065.

**G-24 (confirmed as speculation).**
- Verified with the research-desk reference lookup (OpenAlex, Crossref, arXiv):
  - Hastings, doi:10.1038/nphys1224, arXiv:0809.3972;
  - Hayden–Winter, doi:10.1007/s00220-008-0624-0, arXiv:0807.4753;
  - Werner–Holevo, doi:10.1063/1.1498491, quant-ph/0203003;
  - Shor, doi:10.1007/s00220-004-1071-1, quant-ph/0305035;
  - Lovász 1979, Motzkin–Straus 1965 and Bomze 1998, by DOI.
- The quoted facts match the papers. It is an analogy, correctly labelled.

**G-25 (confirmed).**
- det(I+sA(P_k)) = s^k U_k(1/(2s)) for k ≤ 16 and det(I+sA(C_n)) = 2sⁿ(T_n(1/(2s)) − (−1)ⁿ) for n ≤ 15, proved by evaluation at more points than the degree.
- In the exact fields for k = 2,3,4,5,6,8, the first power with N^j = −I is j = k+1. A proof: by Cayley–Hamilton, N^j = U_{j−1}N − U_{j−2}I at the trace 2cos(π/(k+1)).
- Fixed point s·e^{iθ}: error < 1e-60, |M′(z₀)| = 1, and rotation angle = 2θ to 1e-30.
- det log N > 0, so the axis is time-like.
- Wording: s·e^{iθ} is the eigenvalue of the unnormalised recursion D_k = D_{k−1} − s²D_{k−2}; N itself has eigenvalues e^{±iθ}.

**G-26 (confirmed).**
- Traces −0.5549581 and 2.3568959; d_H = 1.28000023 = ln(√3/tan(π/7)); the (2,3,7) side is 0.62067.
- The {7,3} invariants 1.19888, 1.15238 and 1.04035 match no ϑ-number to 1e-3.
- C₅ ≅ C̄₅ via x ↦ 2x, the diagonal code is independent, and among cycles with n < 200 only n = 5 is self-complementary.
- Stronger negative found here: N(u)²N(1) = [[1/u²−2, 1−1/u²],[1/u²−1, −1/u²]] has trace −2 for every u. So ⟨N(1), N(u₁)⟩ contains a parabolic element and cannot be a cocompact triangle group.

**G-28 (partially).**
- **Confirmed exactly:**
  - det W_FF = (s⁴−s³+s²+s−1)(s⁴+s³+s²−s−1) (25-point identity; the quartic is irreducible);
  - in Q(r) the kernel is 1-dimensional with exactly zero sum, with positive definiteness below r and one negative eigenvalue above;
  - F′: det = (s−1)(s+1)(s⁴+2s²−1), threshold 0.643594252906, kernel 1-dimensional with nonzero sum;
  - no event at 0.6435/0.6437, and my own multistart support changes 16 → 14 between 0.6609 and 0.6611.
- **Refuted, the attribution:**
  - S16 = S20 ∖ {2,3}², the branch past 1/φ, contains no image of F under the full automorphism group of C₇⊠C₇.
  - W_S16(r) has rank 14. Its kernel is spanned by the zero-sum null vectors of two 6-cell zigzag paths with edge weights (s, s², s, s², s): {(0,4),(0,5),(5,0),(5,1),(6,2),(6,3)} and {(0,0),(1,0),(2,6),(3,6),(4,5),(5,5)}.
  - Their determinant is 1 − 3s² + s⁴ + s⁶ + s⁸, the same as F's. That is why the threshold matched.
  - The states dropped at the event, (0,4) and (4,5), lie on these paths.
- The event is a genuine zero-sum pin (Thm 2.6(iii)), but of the zigzag, not of F.

## New findings worth recording

1. **G-22 counterexample.** For general symmetric W, the product of two strict local minima with zero slacks need not be a local minimum (exact 3-state example). At the golden events slacks vanish (Lemma 2.7), so any product argument at a pin needs the degenerate case separately.
2. **1/√2 is a pin value for n ≥ 2.** A diagonal even cycle (all adjacencies diagonal, non-consecutive cells non-adjacent; the diamond is the smallest) has Gram I + s²A(C_{2j}). It becomes singular exactly at s² = 1/2, which is the parabolic point of the diagonal transfer matrix N(s²), and its null vector alternates in sign, so it has zero sum. So beyond axis runs, the n ≥ 2 pin set includes 1/√2. This complements the seat's open question 3 (diagonal-run pins at √u₁ and √(1/φ)). On the n = 2 lowest branch no event occurs at 1/√2 (sibling event lists), so this is a candidate, not a realised pin.
3. **The 0.660993 event is a zigzag pin.** The responsible configuration is the alternating (axis, diagonal, axis, diagonal, axis) 6-path, a two-step transfer product. This refines Prop 2.14 and links the temporal seat's polyplet census to two-step transfer matrices.
4. **τ(k)(s_k) = ϑ(C_{k+1}) for even k.** At each pin the run's KKT value equals the ϑ-value of the odd cycle it completes (√5 at 1/φ, ϑ(C₇) at u₁, ϑ(C₉) at u₁(C₉)).
5. **Status upgrades.** G-15 (the 24 vanishing weights as six squares; 6 linear eigenvalue crossings) and G-16 (Morse index exactly 6) are now exact, computer-assisted results.

## Scripts and outputs (all in `verify/`)

| Script | Claims | Output |
| :--- | :--- | :--- |
| `geometry_adv_lib.py` | helpers: Q(√5), Q[x]/(f), exact inertia/solve/nullspace/Bareiss, C1 from the definition | — |
| `geometry_adv_spectral.py` | G-1, G-2, G-3, G-4, G-5, G-25, G-26 | `.out.txt`, `.json` |
| `geometry_adv_convex.py` | G-6, G-23 | `.out.txt`, `.json` |
| `geometry_adv_kkt.py` | G-7, G-9, G-10, G-20, G-21, G-22 | `.out.txt`, `.json` |
| `geometry_adv_n1.py` | G-11, G-12, G-13 | `.out.txt`, `.json` |
| `geometry_adv_n2.py` | G-19, G-28, G-10 shape census | `.out.txt`, `.json` |
| `geometry_adv_n3.py <14..18>` | G-14 … G-18 | `geometry_adv_n3_part<k>.out.txt`, `.json` |
| `geometry_adv_counterexamples.py` | G-22 counterexample, G-10 diamond, G-28 attribution | `.out.txt`, `.json` |
