# Adversarial verification of the COMPLEX seat (2026-12-18)

- **Seat checked:** `seats/complex.md`, claims CX-1 … CX-17.
- **Corridor (unchanged):** 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. Nothing below moves it.
- **Independence.** All checks are my own code in `verify/complex_*.py`, plus the helper `verify/complex_vlib.py` that I wrote for them. None of it imports or copies `checks/complex_*.py` or the seat's own `verify/verify_complex_*.py`. I read the seat's files only for definitions and for data: support lists, and the C1 definition in `2026-12-18_m3-low-branch-search/checks/c1_exact_check.py`.
- **Methods differ from the seat's** wherever possible:
  - The seat reconstructs polynomials by CRT; I test its claimed closed forms as polynomial identities.
  - Determinants come from exact integer evaluation plus exact interpolation, or are taken modulo 14 fresh primes below 2³⁰, with a Brégman permanent bound to make the identities exact over ℤ.
  - At 1/φ I use fraction-free elimination in ℤ[φ]; I wrote my own Q(√5) class.
  - Galois groups come from Frobenius cycle types and Jordan's theorem, not SymPy's `galois_group`.
  - Exact inertia comes from Jacobi minors of the bordered matrix.
  - The numerical global search uses replicator dynamics, not active-set continuation.
- **Run:** `PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B -W error <script>` from `verify/`. All six scripts exit 0. Total run time is about 6 minutes on CPU.

| script | claims | output |
| :-- | :-- | :-- |
| `complex_v_galois.py` | CX-1, CX-2, CX-3, CX-11 | `complex_v_galois.out.txt`, `.json` |
| `complex_v_n1.py` | CX-4, CX-5 (instances), CX-6, CX-14 | `complex_v_n1.out.txt`, `.json` |
| `complex_v_n2.py` | CX-7, CX-15 (n = 2), CX-16 | `complex_v_n2.out.txt`, `.json` |
| `complex_v_n3.py` | CX-8, CX-9, CX-10, CX-16 (n = 3) | `complex_v_n3.out.txt`, `.json` |
| `complex_v_leeyang.py` | CX-12, CX-13 | `complex_v_leeyang.out.txt`, `.json` |
| `complex_v_zero_n3.py` | CX-13 (n = 3 zero), CX-15 (n = 3) | `complex_v_zero_n3.out.txt`, `.json` |

## Summary

| id | verdict | one line |
| :-- | :-- | :-- |
| CX-1 | confirmed | Every factorisation, discriminant, minimal polynomial and g-orbit is exact. |
| CX-2 | confirmed | Conjugates, Hoffman form and resultant are exact; the resultant was rebuilt from a hand-made Sylvester matrix. |
| CX-3 | confirmed | Brute-force splitting agrees with p ≡ ±1, ±6 mod 35 for all primes < 5000; the mod-29 residues are right. |
| CX-4 | confirmed | The proof is correct; the identity holds exactly on all 441 pairs at n = 1, 300 random pairs at n = 2 and 120 at n = 3. |
| CX-5 | confirmed | The proof is correct. It silently needs N_S(s₀), N_{S+x}(s₀) ≠ 0, which holds for valid branches. |
| CX-6 | partially | (a)–(d) are exact. In (e) the minimiser segment runs p₄ → p₅ → p₄′, so p₅ is its midpoint, not an end. |
| CX-7 | confirmed | All four events, their types, slopes and Galois groups are exact; the independent global search finds nothing lower. m₂ also kinks at u₁ itself. |
| CX-8 | confirmed | det = −F_det and N = −F_N hold exactly over ℤ, with every stated consequence and the inertia ladder. |
| CX-9 | confirmed | Everything is exact in ℚ(√5): m(1/φ), both slopes, Q's spectrum, the 64 vertices, the 6 zeroed states and transversality. |
| CX-10 | confirmed | S57u is exact KKT, PD, with C1 = 0.283967668179. S63 is a saddle with 6 negative tangent directions, λ_min −4.3117e−4 / −6.8524e−5. |
| CX-11 | confirmed | The identity is exact for k ≤ 16, the zero ladder is checked to k = 30, and the four citations were verified. |
| CX-12 | confirmed | My own polymer enumeration matches det on 360 random supports and 7 named shapes. |
| CX-13 | partially | The sample facts reproduce. But at n = 3, det W_SS **does** vanish inside \|s\| < 1/2 (\|s\| = 0.36559, exact), while at n = 2 it provably cannot. |
| CX-14 | confirmed | The proof is correct and the numbers reproduce. |
| CX-15 | partially | The data reproduce, but the named nearest poles of m_S87 lie at distance 0.719830, which is inside the claimed bound 0.72. |
| CX-16 | confirmed | Every part reproduces. q₃'s positive root 0.848 is a second zero, not a PD threshold, of the shapes. |
| CX-17 | unverified | Speculation. Its embedded facts are right; "relative kinks add under tensor products" holds only for product candidates. |

## Per-claim verdicts

### CX-1: confirmed
Check: `complex_v_galois.py`.
- **Determinants.** det(I+sA(C₇)) is computed twice: from the matching + 7-cycle polymer expansion, and from exact integer determinants with interpolation. Both give 2s⁷−7s⁶+14s⁴−7s²+1 = (2s+1)(s³−2s²−s+1)². det(I+sA(C₅)) = (2s+1)(s²+s−1)².
- **The cubic.** Its discriminant is 49 and it is irreducible, so its Galois group is C₃. SymPy's `minimal_polynomial` of each of 1/(2cos π/7), 1/(2cos 3π/7) and −1/(2cos 2π/7) is exactly this cubic, with values 0.5549581321, 2.2469796037 and −0.8019377358.
- **Paths.** P₂ to P₈: every claimed factorisation of det(I+sA(P_k)) and every claimed minimal polynomial of 1/(2cos(π/(k+1))) matches. Each threshold is the first positive zero.
- **The map g.**
  - g maps s_j ↦ s_{2j} on C_N for every odd N from 3 to 15 (50 digits).
  - The remainder of numer(f(g(s))) by f is exactly 0, for the cubic and for s²+s−1.
  - The orbit is u₁ → −0.8019377358 → 2.2469796037 → u₁, and g swaps 1/φ and −φ.
  - g(1/(2cos θ)) − 1/(2cos(π−2θ)) simplifies to 0.

### CX-2: confirmed
Check: `complex_v_galois.py`.
- The minimal polynomial of ϑ is x³+7x²−49x+49, with roots 3.3176672074, 1.2741266791 and −11.5917938865.
- These equal 7/(1+2s_j) over the u₁-orbit, and −7λ_j/(2−λ_j) for j = 3, 2, 1, to 1e−12.
- The resultant was computed from a hand-built 4×4 Sylvester matrix: −7(x³+7x²−49x+49). It equals `sympy.resultant`.
- The {7/j} star-polygon reading is definitional. The j = 3 value is the Lovász ϑ.

### CX-3: confirmed
Check: `complex_v_galois.py`.
- For every prime p < 5000 other than 5 and 7, I counted roots of s²+s−1 and of the C₃ cubic mod p by brute force. This is valid because p does not divide either discriminant. "Splits completely" ⇔ p mod 35 ∈ {1, 6, 29, 34}, with no mismatches.
- The first such primes are 29, 41, 71, 139, 181, 211, 239, 251.
- Mod 29: {5, 23}, {4, 8, 19} and {4, 21, 26}. The map s ↦ 7/(1+2s) sends {4, 8, 19} onto {4, 21, 26}.
- The field has degree 6 because the degrees 2 and 3 are coprime.

### CX-4: confirmed
Check: `complex_v_n1.py`, section CX-4.
- **Proof check.** I checked the Schur-complement proof line by line:
  - the block inverse gives 1ᵀW'⁻¹1 = 1ᵀA⁻¹1 + (1−wᵀA⁻¹1)²/c;
  - multiplying by c·det A gives N_{S+x} = cN_S + det A·(1−wᵀA⁻¹1)²;
  - the last component gives u_x = det A·(1−wᵀA⁻¹1) = −σ̃.
  The extension from det A ≠ 0 to an identity is valid because det_S(0) = 1.
- **Exact checks.** The identity, and u_x(S+x) = −σ̃_x(S), were checked as polynomial identities at D+1 integer points, with N taken as −det of the bordered matrix and u from Cramer's rule. They hold on all 441 pairs at n = 1, 300 random pairs at n = 2 and 120 random pairs at n = 3.

### CX-5: confirmed (proof reviewed line by line)
Instances are in `complex_v_n1.py` (1/φ, case 2) and `complex_v_n2.py` (s*, case 1).
- From CX-4: m_S − m_{S+x} = σ̃²·m_S·m_{S+x}/(det_S·det_{S+x}).
- **Case 1** (both determinants nonzero, σ̃ with a simple zero) gives order exactly 2, provided m_S(s₀) and m_{S+x}(s₀) are finite and nonzero, i.e. N_S(s₀), N_{S+x}(s₀) ≠ 0. That hypothesis is not stated, but it holds for any valid KKT branch, whose value is finite and positive.
- **Case 2.** Write det_{S+x} = (s−s₀)D and N_{S+x} = (s−s₀)M. Then σ̃² = (s−s₀)(det_S·M − N_S·D), and m_{S+x} − m_S has a simple zero. On the PD side det_{S+x} > 0 gives m_{S+x} < m_S, and past s₀ the inequality reverses. So the minimum of the two has a corner.
- **The orthogonality clause.** It is correct: on the PD side 1ᵀW⁻¹1 = Σ(1ᵀv_i)²/λ_i stays bounded, because m ≥ m_n > 0, so the limiting null vectors are orthogonal to 1. A one-sided finite nonzero limit of det/N forces equal orders.
- **Wording nit (seat file §2.1).** "an outside slack … crossing zero" should say *vanishing*. With an even-order zero of σ̃ the slack touches zero without crossing.
- **Instances.**
  - Case 1 at n = 2's s*: det₂₁(s*) = 2.13e−4 and det₂₀(s*) = 5.47e−4, both nonzero, with multiplicity 2.
  - Case 2 at n = 1's 1/φ: det₅ has a simple zero there that cancels in N₅, and numer(m₅−m₄) contains s²+s−1 to the first power.

### CX-6: partially
Check: `complex_v_n1.py`, section CX-6.
- **Confirmed exactly:**
  - (a) All 127 det_S and N_S are real-rooted, counting real roots with multiplicity.
  - The exact KKT global minimum, over all supports with nonsingular W_SS at 200 rational points, equals m₇ on [0, u₁], m₅ on [u₁, 1/φ] and m₄ on [1/φ, 1). The support sizes are 7 up to 0.55, 5 from 0.555 to 0.615, and 4 from 0.62.
  - (b) Both difference formulas hold, with simple zeros.
  - (c) m₅'(u₁) = 0.127154819404, m₅'(1/φ) = (13−5√5)/16 and m₄'(1/φ) = (7−3√5)/4.
  - (d) det/N factorisations and gcds hold for the full support and for {0,2,4,5,6}.
  - The 5-state weights at 1/φ are exactly (1/4, (√5−1)/4, 1/4, (3−√5)/8, (3−√5)/8).
- **What does not survive as stated.** In (e), "the minimisers form the segment [p₅, p₄]" is wrong.
  - The golden line p₅ + t·v (exact: vᵀWv = vᵀWp₅ = 0) stays in the simplex for t ∈ [1/2−√5/4, √5/4−1/2].
  - Its two ends are the 4-point optimum on {0,2,4,5} and its mirror image on {0,2,4,6}. p₅ is the midpoint of that segment, not an end.
  - So the minimiser set at 1/φ contains the segment [p₄, p₄′] and its D₇ images. "Two phases coexist" is still right, but [p₅, p₄] is half the segment.
- **Terminology nit.** At u₁ the larger support is the whole 7-cycle. Its Gram determinant is a dimer **and 7-cycle** polymer gas (the term 2s⁷), not a dimer gas.

### CX-7: confirmed (events exact; global optimality numerical, independently reproduced)
Check: `complex_v_n2.py`.
- **Supports and branch functions.** The supports come from `checks/complex_n2_transitions.json` (data); S20 equals the brief's list. Exact interpolation gives reduced degrees 12/10, 8/8, 4/4, 0/2 and 2/2.
- **Events:**
  1. **s\*.** The weight numerator of (6,6) in S21 contains the sextic 4s⁶−4s⁵+3s⁴−s³−5s²+s+1 to the first power, with root 0.5635461759667168092476. The sextic has multiplicity 2 in numer(m₂₁−m₂₀). Both determinants are nonzero there, and both slopes are 0.0564494113263. The Galois group is S₆: the sextic is irreducible, and its Frobenius types include (5,1) and (2,1,1,1,1).
  2. **1/φ.** The four block weight numerators carry s²+s−1 once, while N₂₀ and the other weights do not. Its multiplicity in numer(m₂₀−m₁₆) is 2, and both slopes are 0.0403870520994.
  3. **q₂ root** 0.660992531890119978614. q₂ divides det₁₆ and N₁₆ exactly twice each and numer(m₁₆−m₁₄) once. The slopes are 0.0315020633513 → 0.0247890818986, and the dropped states are (0,4) and (4,5). S16 continued past the root has 2 negative tangent directions (exact). q₂ and q₃ have Galois group S₄ (types (3,1) and (2,1,1)).
  4. **Cubic root** 0.6714615413885851040274. numer(m₁₄−m₁₃) = −(s−1)(4s³+4s²−3s−1). The slopes are 0.0241524868849 → 0.0157429629940. The cubic's discriminant is 1264, not a square, so its Galois group is S₃.
- **Window formulas.** m_S14 = 1/(4s²−8s+14) and m_S13 = (s+1)²/(9s²+18s+13), both exact.
- **Validity.** At 4 to 6 rational points in every window, each branch is an exact strict local minimum: weights > 0, outside slacks ≥ 0, and the bordered matrix has exactly one negative eigenvalue. S21 is valid right from u₁ + 2e−5, and m_S21(u₁) = 1/ϑ².
- **Independent global search.** Replicator dynamics on J−W, 500 starts per point (random plus symmetry images), with an active-set polish, at 102 points in (u₁, 1), including u₁ + 1e−6 and ±1e−4 around each event. It never found a value below the claimed piecewise branch; the largest gap is 0.0. The best supports found are exactly S21, S20, S16, S14 and S13. The temporal seat's independent tracker found the same four events.
- **Note on "exactly four events on [u₁, 1)".** m₂ also has a kink **at u₁ itself**, where the uniform branch hands over to S21: the slope is 0.172238 on the left and 0.063530 on the right. On the open interval (u₁, 1) the list of four is complete, as far as a numerical search can tell. "(u₁, 1)", or "after the hand-over at u₁", would be the exact wording.

### CX-8: confirmed (now exact over ℤ, not only CRT-stable)
Check: `complex_v_n3.py`, section CX-8.
- **The identities.** I tested the claimed factorisations as identities:
  - det_S87 = −(s−1)³³(s+1)³³(s²−s−1)⁶(s²+s−1)⁶q₁¹²q₂⁶q₃⁶;
  - N_S87 = −F_det·den/num.
  Both hold mod 14 primes below 2³⁰ at 220 points, which is more than the degree bound 210. The product of the primes has 420 bits, against a Brégman coefficient bound of at most 152.3 bits, so both identities are exact over ℤ.
- **What follows.**
  - deg det = deg N = 186.
  - gcd(num, den) = 1, so gcd(det, N) has degree 176 and m_S87 = num/den is reduced, 10/10.
  - s²+s−1 has multiplicity 6 in det and in N.
- **m(3/5).** Exact integer Bareiss gives m_S87(3/5) = 2218112/77998197 = m*.
- **Inertia.** Exact Jacobi minors give 0 negative eigenvalues at 0.617, 6 at 0.619–0.643, 18 at 0.644–0.66, 24 at 0.662–0.848 and 30 from 0.849 on. Since det is fully factored, these are its only zeros in (0, 1). So the ladder 0→6→18→24→30 at 1/φ, q₁, q₂, q₃ is exact.

### CX-9: confirmed (exact in ℚ(√5); the kink is conditional, as stated)
Check: `complex_v_n3.py`, section CX-9. Everything is in ℤ[φ] or ℚ(√5).
- **Null space.** W_S87(1/φ) has rank 81. Exactly 6 maximal 4-runs lie along coordinate lines, and the golden vector on each is an exact null vector. The fibres overlap: 19 states carry 24 incidences, and 4 states lie on 2 or 3 fibres.
- **The limit point.** p*(1/φ) is the unique solution of W p = m·1, Σp = 1, VᵀW'p = 0. Nothing about which states vanish was presupposed; its zero set is exactly the 24 pinwheel-block states.
- **Value and left slope.**
  - m(1/φ) = (165−4√5)/5429.
  - The left slope p*ᵀW'p* = (2867343−1077726√5)/29474041. It equals d/ds(num/den) at 1/φ, using CX-8's verified function.
  - VᵀW'p* = 0 holds exactly.
- **Q and the polytope.**
  - Q's characteristic polynomial is (λ+2√5)³(λ+10+4√5)³.
  - Because the fibres overlap, T is not a box; enumerating its vertices exactly gives 64 vertices.
  - min_T tᵀQt = (−449175+183630√5)/29474041 = −0.001308467926.
  - So the right slope is (2418168−894096√5)/29474041, and the minimising vertex zeroes exactly (0,4,5), (0,4,6), (5,2,5), (5,3,0), (5,4,0), (6,2,5).
- **S57u at 1/φ.** It is an exact KKT point: weights > 0, no negative outside slack, and W_SS positive definite (all leading minors > 0 in ℤ[φ]). It has the same m, and m²·xᵀW'x equals the Danskin right slope exactly.
- **Transversality.** numer(m87−m57u) = 6(s+1)³(s²+s−1)q₃²(4s⁴+s³−13s²−s+5), so s²+s−1 appears once.
- **Note on the caveat.** The *existence* of a kink of m₃ needs only that p* is the global minimiser just below 1/φ: then the left slope is ≥ 0.015521 and the right slope is ≤ 0.014213. The exact right-slope *value* additionally needs no other global minimiser at 1/φ (the seat file states this; the JSON claim omits it).

### CX-10: confirmed
Check: `complex_v_n3.py`, section CX-10. Exact rationals at s = 34/55.
- **S57u:**
  - m = 5507513210011/191586074692955 = 0.028746939039477;
  - weights > 0, minimum outside slack 5.873e−6 > 0;
  - W_SS positive definite (0 negative eigenvalues, exact);
  - C1 = 0.283967668179 > 0 exactly, from the W4_C1N3 §1 definition.
- **S63 = S87 minus the 24 block states:**
  - exact KKT, with minimum outside slack 9.503e−6;
  - its bordered matrix has 7 negative eigenvalues, i.e. **6** negative tangent directions, so it is a saddle;
  - the float λ_min is −4.3117e−4 in the plain convention and −6.8524e−5 in the √p-scaled K_T convention.
- **Comparison.** m(S57u) − m(S63) = −1.933677e−7.
- **Tangential continuation.** The S63 branch at 1/φ has exactly m87's value and m87's *left* slope (the S63 reduced form was verified as a polynomial identity), so it is the C¹ continuation.
- **Local search.** 200 perturbations of S57u and S63, run with replicator dynamics, found nothing below S57u (gap +3e−12).
- The temporal seat's S57g equals S57u element for element (data check).

### CX-11: confirmed
- **Computation** (`complex_v_galois.py`). det(I+sA(P_k)) = I(P_{k−1}; −s²) exactly for k ≤ 16, comparing integer determinants with brute-force independent-set enumeration. The closest zero of I(P_{k−1}; λ) is real and equals −1/(4cos²(π/(k+1))) for k = 2 to 30. Its modulus decreases strictly (|λ₃₀| = 0.252585), and Shearer's radius for Δ = 2 is 1/4.
- **Citations** (verified with the reference-lookup tool against OpenAlex: title, authors, year, venue and DOI all match):
  - Shearer, Combinatorica 1985, doi 10.1007/bf02579368;
  - Scott and Sokal, J. Stat. Phys. 2005, doi 10.1007/s10955-004-2055-4;
  - Godsil and Gutman, J. Graph Theory 1981, doi 10.1002/jgt.3190050203;
  - Heilmann and Lieb, Comm. Math. Phys. 1972, doi 10.1007/bf01877590.
  The tool does not return volume and pages, so "5, 241–245" and "118, 1151–1261" were not tool-checked. They agree with standard references. The pointer to "Cor. 5.7" in Scott–Sokal was not checked.

### CX-12: confirmed
Check: `complex_v_leeyang.py`, section CX-12.
- **Proof.** I re-derived the permutation-cycle (Sachs) argument:
  - fixed points contribute 1;
  - a transposition contributes −s^{2a};
  - each undirected cycle of length ≥ 3 contributes twice (once per orientation), with sign (−1)^{L−1}.
  For forests only matchings remain, which are the independent sets of the line graph.
- **Exact check.** My own simple-cycle enumeration and memoised hard-core recursion matched det at integer points on:
  - 240 random n = 2 supports (25,210 cycles, 44 forests);
  - 120 random n = 3 supports (19,573 cycles, 23 forests);
  - the diagonal pair, the L-shape, the K₄ block, the bent P₅, the triangle-fork, the temporal seat's pinwheel (44 cycles), and the 2×2×2 block (8,018 cycles).
  All dets agree with the seat's named factorisations.

### CX-13: partially
Checks: `complex_v_leeyang.py` (CX-13 section) and `complex_v_zero_n3.py`.
- **Confirmed:**
  - Real-rootedness fails from n = 2; the diagonal pair gives 1−s⁴.
  - The seat's named supports reproduce exactly: minimum |zero| 0.618034 for both n = 2 supports, 0.556105 for the first n = 3 run, and 0.555470 at ∓0.55547i for the second.
  - My own samples also have frequent non-real zeros: 203/240 at n = 2 and 113/120 at n = 3. The exact counts 130/240 and 84/120 are properties of the seat's own random sampler and cannot be reproduced without it.
- **What does not survive.** The picture that the minimum |zero| sits near or above 1/2 is wrong at n = 3.
  - An adversarial local search found a 60-state support S ⊂ ℤ₇³ whose exact integer det W_SS(s), of degree 134, has **6 zeros inside |s| < 1/2**. The smallest is at s = −0.000175 − 0.365593i, with |s| = 0.3655935244.
  - This is confirmed three ways: factor-by-factor root finding on the exact polynomial; the argument principle on |s| = 1/2 (winding number 6, 50-digit arithmetic); and σ_min(W_SS(s₀)) = 3.4e−15, against 2.0e−2 nearby.
  - A 53-state subset still has |zero| = 0.365572. The support is stored in `complex_v_zero_n3.json`.
  - So the seat's open question 2 ("does Shearer's disc survive for all supports?") has a negative answer at n = 3.
- **In contrast, at n = 2 no support can have a zero in |s| < 1/2.**
  - W = M⊗M is normal, and the eigenvalues of M = I+sA are μ_j = 1+2s·cos(2πj/7).
  - Their arguments spread by less than π/2, because Re((1+z)(1+c·z̄)) ≥ (1−|z|)(1+0.901|z|) > 0 for |z| = |2s| < 1, with c = cos(6π/7). The grid maximum of the spread is 1.566 < π/2.
  - So all eigenvalues of W lie in an open half-plane, a rotation of W has positive definite Hermitian part, and every principal submatrix is nonsingular.
  - The bound 1/2 is attained (s = −1/2) by any support that is a full C₇ fibre, at every n.
  - So the seat's sample minimum 0.618 at n = 2 is not the true minimum (that is 1/2), and the n = 3 sample minimum 0.5555 is far from the true one, which lies in [0.303303, 0.365572]. The lower end comes from the same half-plane argument at n = 3, minimised over directions (`complex_v_zero_n3.py`, H3).

### CX-14: confirmed
Check: `complex_v_n1.py`, section CX-14.
- W_s ⪰ 0 on [0, u₁]: its smallest eigenvalue at u₁ is 0. So F_n = 7/(1+2s) there for every n.
- The left slope is −14/(1+2u₁)² = −(2/7)ϑ² = −3.144833. F₁(u₁) = ϑ, and the right slope of 1/m₅ is −1.399582.
- 1/m₅ − 7/(1+2s) = 2(s³−2s²−s+1)/((2s+1)(s²−s−1)) > 0 on (u₁, 1/φ].
- The argument only needs p₅ to be *feasible* there, so F_∞ ≥ F₁ ≥ 1/m₅. The Dini-derivative conclusion and non-analyticity follow, and the logic is sound.

### CX-15: partially
Checks: `complex_v_n2.py` (n = 2) and `complex_v_zero_n3.py` (n = 3).
- **Reduced degrees** reproduce: S21 12/10, S20 8/8, S16 4/4, S14 0/2, S13 2/2, S87 10/10, S57u 7/7. The maximum is 12.
- **Nearest non-real singularities:**

  | branch | nearest non-real zero or pole | distance to [u₁, 1] |
  | :-- | :-- | --: |
  | S21 | zero 0.0371 ∓ 0.8158i | 0.9663 |
  | S20 | pole −0.8699 ∓ 0.5187i | 1.5163 |
  | S16 | zero −0.5937 ∓ 1.1962i | 1.6584 |
  | S14 | pole 1 ∓ 1.5811i | 1.5811 |
  | S13 | pole −1 ∓ 0.6667i | 1.6918 |
  | S57u | pole −0.776939 ∓ 0.408409i | 1.393107 |
  | S87 | pole 1.522740 ∓ 0.494872i | **0.719830** |

- **Stabilisers.**
  - At n = 2, in D₇ ≀ S₂: 4/6, 4/5, 4/4, 1/14 and 4/4.
  - At n = 3, in D₇ ≀ S₃ (order 16464, each map checked to be an automorphism): S87 has stabiliser order 3 and 31 orbits; S57u has order 6 and 11 orbits.
- **What fails.** The sentence "None has a non-real zero or pole within distance 0.72; the nearest are poles 1.5227 ± 0.4949i of m_S87" contradicts itself: those poles lie at distance 0.719830 < 0.72. The correct bound is 0.7198, a rounding slip. "Not explained by symmetry" is an interpretation the stabiliser data support.

### CX-16: confirmed (with one clarification)
Checks: `complex_v_n2.py`, `complex_v_n3.py`, `complex_v_n1.py`.
- **1/φ events.** It is an event at n = 1 (kink, CX-6), at n = 2 (C¹, CX-7) and at n = 3 (kink along p*, conditional, CX-9).
- **The q₂ root at n = 3.**
  - det and N of S57u carry q₂ with multiplicity exactly 6. Interpolation mod two primes gives at most 6. The exact inertia jumps by 6 at the root, which gives at least 6 in det, and m_S57u is analytic and nonzero there, so N has the same order.
  - Exact bordered inertia shows S57u is a strict local minimum (0 negative tangent directions) at every checked point from 0.619 to 0.6609, including both sides of the q₁ root. At 0.6610 it has 6 negative tangent directions, and weights and slacks stay positive. So it loses second-order optimality exactly at the q₂ root, with no earlier event. q₁ does not divide det_S57u.
- **Galois groups.** The n = 2 kinks sit at S₄ and S₃ points. q₁ has Galois group D₄ (x⁴+ax²+b test: b = −1 and b(a²−4b) = −8 are not squares). q₂ and q₃ have S₄.
- **The shapes.**
  - A bent P₅ with one diagonal link, {(0,0),(1,0),(2,0),(3,1),(3,2)}, has det (s−1)(s+1)q₁, with PD threshold at the q₁ root.
  - 40 shapes of at most 7 cells in a 4×4 window have det = ±q₂q₃ (the "triangle-fork", e.g. {(0,0),(1,1),(1,2),(1,3),(2,1)}). Their PD interval is (−0.661, 0.661): the q₂ root on the right, and on the left −0.661, which is a root of q₃.
- **Clarification.** q₃'s *positive* root 0.848375, the one in S87's inertia step 24→30, is the triangle-fork's second zero, not a PD threshold. No shape of at most 7 cells in a 4×4 window has it as its first positive zero.

### CX-17: unverified (speculation)
- **Embedded facts that check out:**
  - the corner of F_∞ at u₁ (CX-14);
  - at s = 1/φ the fibre angle has cos θ = φ/2, so θ = π/5;
  - 1/(1−s−s²) has its poles at the 1/φ-orbit;
  - the n ≤ 3 lowest-branch singularities stay at distance ≥ 0.7198.
- **What is heuristic.** "Relative kinks add under tensor products" is true for the product candidate p_a⊗p_b, whose value is m_a·m_b. It need not hold for the actual minimiser at n = a+b. Whether F_∞ inherits corners at 1/φ or at the q₂ root is not established.
- **Caution from CX-13.** Complex zeros of support Gram determinants already enter |s| < 1/2 at n = 3. The minimisers' branch functions avoided them for n ≤ 3, but the n ≤ 3 picture does not rule out Lee–Yang-type accumulation at larger n.

## New facts from this verification (for the orchestrator)
1. **n = 2 zero-free disc, proved.** At n = 2, det W_SS(s) ≠ 0 for every support S ⊂ ℤ₇² and every |s| < 1/2 (the normal-matrix half-plane argument in CX-13). It is sharp: C₇ fibres vanish at s = −1/2.
2. **n = 3 counterexample.** At n = 3 there are supports with zeros inside |s| < 1/2, as small as |s| = 0.365572 (exact polynomial, argument principle). The same half-plane argument, minimised over the direction of s, proves every det W_SS zero-free at n = 3 only for |s| < 0.303303 (`complex_v_zero_n3.py`, H3). So the true n = 3 minimum |zero| over all supports lies in [0.303303, 0.365572].
3. **Kink of m₂ at u₁.** m₂ has a kink at u₁ itself, with slopes 0.172238 → 0.063530.
4. **The n = 1 coexistence segment** at 1/φ is [p₄, p₄′] with p₅ at its midpoint.
5. **T is not a box.** At n = 3 the six golden fibres overlap at 4 states, but T still has exactly 64 vertices, and the Danskin minimum is as claimed.

Hygiene: I wrote only `verify/complex_v*.py`, `verify/complex_vlib.py`, their outputs, and this file. No commits. `scratch/` holds only `.gitkeep`. There are no compiled files.
