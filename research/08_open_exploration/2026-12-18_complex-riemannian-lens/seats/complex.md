# COMPLEX seat: the complex s-plane, Lee–Yang zeros, and Galois structure of the s-interpolation (2026-12-18)

- **Campaign:** `research/08_open_exploration/2026-12-18_complex-riemannian-lens/`. Seat files: this note, `checks/complex_*.py` (with `.out.txt` / `.json` outputs), and three independent verifiers `verify/verify_complex_*.py`.
- **Corridor (unchanged):** 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. Nothing here moves it. Both Θ < ϑ and Θ = ϑ remain open.
- **Notation:** A = A(C₇), W_s = I + sA, W = W_s^{⊗n}, m_n(s) = min_Δ pᵀWp, F_n = m_n^{−1/n}, F_∞ = sup_n F_n, u₁ = 1/(2cos(π/7)). For a support S: det_S = det W_SS, N_S = 1ᵀadj(W_SS)1 = −det[[W_SS, 1],[1ᵀ, 0]], so the **branch function** is m_S = det_S/N_S = 1/(1ᵀW_SS^{−1}1). Weights p_S = adj(W_SS)1/N_S; outside slack numerators σ̃_y(S) = w_yᵀadj(W_SS)1 − det_S (slack = σ̃_y/N_S).
- **Statuses** as in the brief: proved (proof written here), computer-assisted (exact arithmetic), numerical, speculation, prior-result.

---

## 0. One screen

1. **Galois orbits (item 1).** The singular points of det(I + sA(C₇)) = (2s + 1)(s³ − 2s² − s + 1)² are −1/2 and the cyclic cubic orbit {u₁, 1/(2cos 3π/7), −1/(2cos 2π/7)}; the Galois generator acts on all odd-cycle thresholds as the rational map g(s) = s²/(2s² − 1). The three conjugates of ϑ are the uniform-branch value 7/(1 + 2s) at the three conjugate singular points, i.e. the Hoffman ratio taken with the Fourier mode that draws C₇ as {7/3} (ϑ), {7/2} (1.2741) or {7/1} (−11.5918). Primes split completely in ℚ(√5, cos 2π/7) ⊂ ℚ(ζ₃₅) iff p ≡ ±1, ±6 (mod 35); the first is 29.
2. **Branch functions are small rational functions (item 2).** After cancelling gcd(det_S, N_S) every branch on the lowest known branches has degree ≤ 12. The n = 3 record branch S87 has det of degree 186 but m_S87 is a degree-10/10 rational function, given in full in §2.5.
3. **What a kink is (item 2).** No support change for n ≤ 3 is a pole, zero or branch point of a branch function. A new exact identity, det_S·N_{S+x} − N_S·det_{S+x} = σ̃_x(S)², gives a dichotomy:
   - a weight or slack crossing with nonsingular Gram matrices is a **tangential C¹ junction** (no kink);
   - a **kink** is a transversal crossing. It happens either at a real zero of the larger support's Gram determinant that cancels against N (a real-axis zero of that support's polymer partition function, §3), or at a level crossing of unrelated branches.
   Proved at n = 1 (u₁ and 1/φ). Classified exactly at n = 2 (4 events) and at n = 3 near 1/φ.
4. **The golden point recurs; the n = 3 kink there is now exact.**
   - 1/φ is an event at n = 1 (kink, prior), n = 2 (C¹ junction, prior location) and n = 3 (kink).
   - At n = 3 the slopes along the p* branch are (2867343 − 1077726√5)/29474041 on the left and (2418168 − 894096√5)/29474041 on the right, a jump of 1.308468·10⁻³ (exact in ℚ(√5); a kink of m₃ itself if p* is the global minimiser near 1/φ).
   - The right-hand branch has 57 states. The 63-state point used by `2026-12-18_golden-convergents` is a **saddle**. The lowest known point at s = 34/55 has C1 = 0.283967668… > 0, not 0.345.
5. **Lee–Yang (item 3).** det(I + sA(P_k)) = I(P_{k−1}; −s²), so the path thresholds are the closest Lee–Yang zeros of the hard-core gas on paths; they decrease to Shearer's critical fugacity 1/4 (s = 1/2). For a general support, det W_SS is the partition function of a hard-core gas of dimers (activity −s^{2a(e)}) and cycles (activity 2(−1)^{|C|−1}s^{a(C)}) on the induced strong-product graph; for forests it is the line-graph independence polynomial. This is checked exactly on 360 random supports. Real-rootedness fails from n = 2 on.
6. **Complex plane view of F_∞ (item 4).**
   - Proved: F_∞ has a corner at u₁ (left slope −3.14483, lower right Dini derivative ≥ −1.39958).
   - For n ≤ 3 no complex singularity of a lowest-branch function comes within 0.72 of [u₁, 1], so there is no sign of Lee–Yang pinching in the s-plane.
   - Instead the real event points recur across n: 1/φ at n = 1, 2, 3, and the root 0.6609925… of s⁴ − s³ + s² + s − 1 at n = 2 and 3. They are real-axis zeros of small polymer gases.
   - Speculation: F_∞ inherits corners at such algebraic points.

---

## 1. History check and cross-pollination

**Queries run** (`scripts/archive_search.py`):
- Lee–Yang: "Lee-Yang"; "Lee Yang zeros"; "LY-Blindness"; "Lee-Yang split CRT"; "complex zeros fugacity".
- Hard core: "hard-core lattice gas"; "Shearer"; "independence polynomial".
- Galois: "Galois orbit cos(2pi/7)"; "Galois-silent R8"; "Galois C1 cross-pollination"; "Galois conjugate u1 singular points W_s".
- Cyclotomic and CRT: "cyclotomic Q(zeta_35)"; "6-prime CRT".
- The s-interpolation: "Theta_COP alpha melting"; "COP(alpha) L_alpha tensor power min p^T"; "melting transition alpha_melt 0.59"; "U21-2 Hoeffding"; "observer-load capacity Q(a) analytic 0.574002".
- Methods: "Danskin slope kink"; "Sachs determinant elementary subgraph polymer"; "rational function branch poles zeros complex s"; "Fibonacci generating function golden renewal".

**Prior results this seat builds on (prior-result).**
- `research/02_discovery_stages/stage18/round4/asymptotic_r4b.md`:
  - Thm 4B.1: the n = 1 closed forms and the switch at 1/φ.
  - Thm 4B.2: n = 2 switches 21→20 at 0.5635461760 and 20→16 at 1/φ, and the cascade "→ 13 for α ∈ [≈0.66, 1]".
  - Thm 4B.4: Danskin slopes at u₁.
  The n = 1 formulas and the two n = 2 switch points are therefore not new. New here: their complex-analytic and Galois structure, the C¹/kink classification, and the 14-state window (§2.4).
- `research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md` Prop. 2.2: a local minimiser has W_SS ⪰ 0, so no induced coordinate path P_k occurs past 1/(2cos(π/(k+1))) (the path ladder).
- `research/05_exact_theta_stages/stage30_exact_breakthrough/00_HISTORY_CHECK_STAGE30.md` §1.1: the record of Θ_COP(α) = F_∞, i.e. Fekete, the B5 catalytic interpolation, Wall 32B, and Iso VII (the Lovász min-face is degenerate).
- Lee–Yang in the fugacity variable z is a different object. It is the hard-core gas *on* C₇^⊠n, as opposed to the dimer and polygon gas on a support here:
  - Stage 17 6-prime CRT real-rootedness split;
  - Stage 37 sub-track 2B (I(C₇^⊠3, z) has 33 real negative zeros);
  - Stage 37 Thm LY-Blindness;
  - Stage 28 `synthesis/HISTORY_CHECK_ATTACK3.md` prong 1 (zeros pinch the real axis at O(2⁻ⁿ) through induced stars).
  None of it bears on det W_SS(s). The present link lives at negative activity −s², the Shearer / Lovász-local-lemma side (Scott–Sokal), not at z → +∞.
- Galois:
  - `research/07_mechanism_campaigns/c7_discovery_lab/GALOIS_C1_CROSS_POLLINATION_2026-12-17.md` already notes that the conjugates of u₁ are the other singular points.
  - Step 19 R7/R8/R8′ (`docs/BREAKTHROUGHS.md` §6.1): no finite vertex-transitive certificate of Θ = ϑ; the cause is the positive conjugate 1.2741 of ϑ.
  - `ShannonC7/NonPerronBarrier.lean`: the conjugate −11.59 is why ϑ is not Perron.
- 2026-12-18 campaigns: `2026-12-18_golden-convergents` (p*'s 6-fiber degeneracy at 1/φ), `2026-12-18_subproduct-c1-conjecture` (the 57-state C1 < 0 basin ending at 1/φ), `2026-12-18_s-profiles`.

**Parallel seats in this campaign (read, not edited).**
- `seats/prior_art.md` §6 confirms nobody had looked at the s-plane structure of the branches.
- `seats/temporal.md` and `checks/temporal_pinwheel.py`, `temporal_golden_exact.py` reach several of the same facts by independent code:
  - the transfer-matrix rotation and D_k = I(P_{k−1}; −s²);
  - the n = 2 pinwheel mechanism at 1/φ, with the Fibonacci renewal 1/(1 − s − s²);
  - at n = 3, the same 57-state support (their "S57g" equals my S57u element for element), the same m(1/φ), C1 = 0.283967668179 at 34/55, and the saddle status of the 63-state point.
  These are cross-confirmations from code that shares nothing with mine. My exact slopes in ℚ(√5) agree with their numerical slopes to 10⁻⁷.

---

## 2. Item 2: branch functions, where they meet, and what a kink is

### 2.1 The bordered identity (proved)

**Proposition B1.** For every support S and outside state x, as polynomials in s:

  det_S · N_{S+x} − N_S · det_{S+x} = σ̃_x(S)².

Equivalently, 1/m_{S+x} − 1/m_S = σ̃_x(S)² / (det_S · det_{S+x}). Moreover the weight numerator of x in S + x is u_x(S + x) = −σ̃_x(S).

*Proof.* Where A := W_SS is invertible, write w = W_{S,x} and W' = W_{S+x,S+x} = [[A, w],[wᵀ, 1]].
1. Let c = 1 − wᵀA⁻¹w be the Schur complement, so det W' = c·det A.
2. From the block inverse, 1ᵀW'⁻¹1 = 1ᵀA⁻¹1 + (1 − wᵀA⁻¹1)²/c.
3. Multiply by det W' to get N_{S+x} = c·N_S + det A·(1 − wᵀA⁻¹1)².
4. Hence det_S·N_{S+x} − N_S·det_{S+x} = (det A)²(1 − wᵀA⁻¹1)² = (det A − wᵀadj(A)1)² = σ̃_x(S)².
5. The last component of W'⁻¹1 is (1 − wᵀA⁻¹1)/c; multiplying by det W' gives u_x = −σ̃_x(S).
Both sides are polynomials that agree wherever det A ≠ 0, so they agree identically. ∎

Checked exactly for all 441 pairs (S, x) at n = 1 (`checks/complex_branches_n1.py` (d); independently, with N as a bordered determinant, in `verify/verify_complex_n1_galois.py` N3) and for (S20, x = (6,6)) at n = 2 (`checks/complex_branches_n2.py`).

**Corollary B2 (junction type).** Let s₀ be real with det_S(s₀) ≠ 0, and let σ̃_x(S) have a simple zero at s₀, so that the weight of x on the S + x branch changes sign there.
- If det_{S+x}(s₀) ≠ 0, then m_{S+x} − m_S has a zero of order exactly 2. The branches are tangent: a C¹ junction, with only m'' jumping.
- If det_{S+x} has a simple zero at s₀ that cancels in m_{S+x} (so m_{S+x} is analytic and nonzero there), then m_{S+x} − m_S has a simple zero. The branches cross transversally, and the lower envelope has a kink.

The same holds for several states X at once, with the matrix Schur complement C = W_XX − W_XS W_SS⁻¹ W_SX: 1/m_{S∪X} − 1/m_S = τᵀC⁻¹τ with τ = −σ_X(S)/m_S.

**Also forced.** At a real point where a valid branch S + x loses definiteness (det_{S+x}(s₀) = 0 approached from the positive-definite side), the null vector must be orthogonal to 1, since otherwise 1ᵀW⁻¹1 → ∞ would contradict m ≥ m_n > 0. So det and N vanish together (the zero cancels), and by B1 σ̃_x(S)² = det_S·N_{S+x} vanishes too. Loss of convexity of the larger support therefore always coincides with an outside slack of the smaller support crossing zero.

### 2.2 n = 1 (proved; the formulas are prior: Stage 18 Thm 4B.1)

Exhaustive exact KKT enumeration over all 127 supports on the grid s = k/400 (`checks/complex_branches_n1.py` (a)) reproduces the lower envelope:
- m₁ = m₇ = (2s + 1)/7 on [0, u₁];
- m₅ = (s² − s − 1)/(s² + s − 5) (support {0,2,4,5,6}) on [u₁, 1/φ];
- m₄ = (s + 1)/(2(s + 2)) (support {0,2,4,5}) on [1/φ, 1).
At s = 1 the 4-support is degenerate (P₂ threshold) and ties with the independent 3-sets at 1/3.

**Theorem N1.**
(a) **Analytic across the kinks.** Every n = 1 branch function has only real zeros and poles: all 127 det_S and N_S are real-rooted (exact count), as they must be for a linear pencil I + sA_S. m₇ has its zero at −1/2; m₅ has zeros at φ and −1/φ and poles at (−1 ± √21)/2; m₄ has its zero at −1 and pole at −2. So m₅ and m₄ are analytic in the disc |s − 1/φ| < 1.17 and nonzero in |s − 1/φ| < 1 (the nearest zero is m₅'s at φ). m₇ and m₅ are analytic in |s − u₁| < 1.23 and nonzero in |s − u₁| < 1.05.

(b) **The coincidence sets are Galois orbits.**
- m₇ − m₅ = 2(s³ − 2s² − s + 1) / (7(s² + s − 5)). The branches meet exactly on the u₁-orbit, each zero simple.
- m₅ − m₄ = (s − 1)(s² + s − 1) / (2(s + 2)(s² + s − 5)). The branches meet exactly on the 1/φ-orbit {1/φ, −φ} and at the P₂ threshold 1, each zero simple.
- Slopes: m₇' = 2/7 against m₅'(u₁) = 0.127154819404; m₅'(1/φ) = (13 − 5√5)/16 = 0.113728757 against m₄'(1/φ) = (7 − 3√5)/4 = 0.072949017.
- So m₁ has corners at u₁ and at 1/φ.

(c) **Cancellation.**
- det_{full} = (2s + 1)(s³ − 2s² − s + 1)² and N_{full} = 7(s³ − 2s² − s + 1)².
- det_{S5} = (s² − s − 1)(s² + s − 1) and N_{S5} = (s² + s − 5)(s² + s − 1).
- In each case the threshold factor cancels: the kink sits at a removable 0/0 point of the larger branch.
- det_{S5} = 1 − 3s² + s⁴ = I(P₃; −s²), the dimer gas on the 4-path fiber 4-5-6-0. Its eigenvalue 1 − sφ vanishes at 1/φ with eigenvector v = (1, −φ, φ, −1), and Σv = 0.

(d) **Coexistence.** At 1/φ the 5-state weights are (1/4, (√5 − 1)/4, 1/4, (3 − √5)/8, (3 − √5)/8), all positive. p₅ + tv has constant value (√5 − 1)/4 for every t, because W_SS v = 0 and v ⟂ 1. At t = 1/2 − √5/4 it equals the 4-state optimum ((√5 − 1)/4, (√5 − 1)/4, (3 − √5)/4, (3 − √5)/4).
- So at 1/φ the minimisers form the segment [p₅, p₄]: two phases coexist, as at a first-order transition.
- The 4-branch slacks at states 3 and 6 are −(s − 1)(s² + s − 1)/N₄ with N₄ = −2(s − 1)(s + 2). They vanish exactly at 1/φ, as §2.1 forces.

*Proof.* (a)–(d) are finite exact computations, re-derived independently in `verify/verify_complex_n1_galois.py`. The corner claims follow from (b), since a minimum of two analytic functions crossing transversally has a corner. ∎

**Answer to the brief at n = 1.** The kinks are not complex-analytic features of the branch functions: m₅, m₄ and m₇ are analytic and nonzero across them. They are also not plain weight crossings, since the 5-state weights stay positive. They are transversal crossings, pinned to a real zero of the larger support's Gram determinant (a Lee–Yang zero of its dimer gas, §3) which cancels in m. That is, they are visible as a common real root of det_S and N_S, and the set of crossing points is a full Galois orbit.

### 2.3 The Galois type of event points (computer-assisted)

| n | event | exact point | minimal polynomial | Galois group | type |
| :-- | :-- | :-- | :-- | :-- | :-- |
| 1 | full → 5 states | u₁ = 0.5549581321 | s³ − 2s² − s + 1 | C₃ (disc 49) | kink |
| 1 | 5 → 4 states | 1/φ | s² + s − 1 | C₂ | kink |
| 2 | 21 → 20, weight (6,6) | s* = 0.5635461759667168092 | 4s⁶ − 4s⁵ + 3s⁴ − s³ − 5s² + s + 1 | S₆ | C¹ (mult. 2) |
| 2 | 20 → 16, block {2,3}² | 1/φ | s² + s − 1 | C₂ | C¹ (mult. 2) |
| 2 | 16 → 14, S16 degenerates | 0.6609925318901199786 | q₂ = s⁴ − s³ + s² + s − 1 | S₄ | kink (mult. 1) |
| 2 | 14 → 13, level crossing | 0.6714615413885851040 | 4s³ + 4s² − 3s − 1 | S₃ | kink (mult. 1) |
| 3 | 87 → 57 (p* branch) | 1/φ | s² + s − 1 | C₂ | kink (mult. 1) |
| 3 | S57u loses 2nd order | 0.6609925… (q₂ root) | q₂ (det, N each ∝ q₂⁶) | S₄ | (degeneracy; continuation not followed) |

So kinks are **not** confined to cyclotomic points: n = 2 has kinks at S₄ and S₃ points. The 1D-fiber thresholds (P_k) are cyclotomic. The genuinely 2D thresholds are non-abelian: q₁ = s⁴ + 2s² − 1 (root √(√2 − 1) = 0.6435942529) has Galois group D₄, and q₂, q₃ = q₂(−s) have S₄. They are the positive-definiteness thresholds of a bent P₅ with one diagonal link and of a "triangle-fork" (§3).

**Full coincidence loci** (`checks/complex_coincidences.py`): numer(m_old − m_new) factors over ℚ.
- S21/S20: (s − 1)²(s + 1)⁶(sextic)². The branches are tangent at all six conjugates of s*, two of them complex: 0.2037 ± 1.1811i.
- S20/S16: (s² + s − 1)²(q₃)². Tangent at 1/φ and −φ, and at the roots of q₃, including −0.5937 ± 1.1962i.
- S16/S14: (2s² − 1)·q₂.
- S14/S13: (s − 1)(4s³ + 4s² − 3s − 1).
- S87/S57u: (s + 1)³(s² + s − 1)(4s⁴ + s³ − 13s² − s + 5)(q₃)².
The coincidence set of two neighbouring branches is always Galois-closed, and it carries the event point's whole orbit with the same multiplicity.

### 2.4 n = 2: the whole lowest known branch on [u₁, 1) (computer-assisted event analysis; numerical global optimality)

`checks/complex_n2_transitions.py` runs an active-set continuation in steps of 2·10⁻⁴ with a second-order check. It is compared every 0.002 with a 300-start multistart, and the continued branch was never above the multistart value except at the one level crossing it records. Every event is then classified exactly. The event points, types and Galois groups are in the table of §2.3.
- **Slopes:** s* 0.0564494113263 on both sides; 1/φ 0.0403870520994 on both sides; q₂ root 0.0315020633513 → 0.0247890818986; cubic root 0.0241524868849 → 0.0157429629940.
- **The q₂ event.** det_S16 and N_S16 each contain q₂² (cancelled). The continuation drops the states (0,4) and (4,5).
- **The 14-state window.** On (0.66099, 0.67146) the branch is m_S14 = 1/(4s² − 8s + 14), so 1/m = 10 + 4(1 − s)². Stage 18's cascade "→ 13 at ≈ 0.66" skips this window. Beyond it, m_S13 = (s + 1)²/(9s² + 18s + 13) is Stage 18's 9K₁ ⊔ (P₂ ⊠ P₂).

**Verification.** Independent Bareiss determinants over ℤ[s] confirm, in `verify/verify_complex_n2_events.py`:
- the multiplicities 2, 2, 1, 1;
- the Galois groups;
- exact KKT validity of S20 at 3/5, S16 at 16/25, S14 at 333/500 and S13 at 7/10;
- equal slopes at the first two points and different slopes at the last two.

**Reduced degrees.** S21 12/10, S20 8/8, S16 4/4, S14 0/2, S13 2/2.

**Caveat.** "Lowest known" is not "global" (G2 is open). The event analysis is exact for the recorded branch.

### 2.5 n = 3: the record branch S87 and what happens at 1/φ (computer-assisted)

**The branch function** (`checks/complex_branches_n3.py`).
- **Method.** det_S87, N_S87 and the 87 weight numerators were found by evaluation at 296 points modulo 12 primes near 2³¹, vectorised Newton interpolation, and CRT.
- **Checks.** 32 extra points per prime; 10 primes give the same result as 12; m_S87(3/5) = 2218112/77998197, the recorded m*, exactly.
- **Size.** det and N both have degree 186, with coefficients up to about 10²¹. gcd(det, N) has degree 176, so:

  m_S87(s) = (s − 1)(s + 1)³(s² − s − 1)(s⁴ + s³ + s² − s − 1) / (s¹⁰ − 40s⁹ + 29s⁸ + 181s⁷ − 82s⁶ − 360s⁵ − 46s⁴ + 413s³ + 177s² − 162s − 87).

- **Small factors.** The multiplicity of s² + s − 1 is 6 in det and 6 in N (cancelled). It is 6 in 63 of the weight numerators and 7 in the other 24.
- **Inertia scan of W_S87(s).** The number of negative eigenvalues goes 0 → 6 at 1/φ, 6 → 18 at the q₁ root 0.643594, 18 → 24 at the q₂ root 0.660993, and 24 → 30 at the q₃ root 0.848375. The same quartics appear at n = 2.

**The kink at 1/φ, by Danskin's theorem.** Exact in ℚ(√5) (`checks/complex_branches_n3.py` D, `checks/complex_n3_golden57.py`).
1. **The limit point.** p*(1/φ) := lim p*(s) is positive on 63 states. The 24 states whose weight numerators carry (s² + s − 1)⁷ vanish there: they are the 2×2 blocks of six "pinwheel" slice components, found independently by the temporal seat. m₈₇(1/φ) = (165 − 4√5)/5429 = 0.028744838476699.
2. **The null space.** W_S87(1/φ) has nullity 6, spanned by the golden vectors V on six 4-path fibers (as found by golden-convergents). Differentiating W p = m·1 and pairing with V gives Vᵀ W'(1/φ) p*(1/φ) = 0, which holds exactly for all six. At 1/φ every point of F = {p*(1/φ) + Vt ≥ 0} has the same value, because W_SS V = 0 and V ⟂ 1.
3. **The quadratic form.** Q = Vᵀ W'(1/φ) V has eigenvalues −(10 + 4√5) (three times) and −2√5 (three times). It is negative definite, as it must be for p*(1/φ) to maximise pᵀW'p over F.
4. **The slopes.**
   - The polytope T = {t : p*(1/φ) + Vt ≥ 0} has 64 vertices, and min_T tᵀQt = −0.001308467926.
   - Left slope: m₈₇'(1/φ) = (2867343 − 1077726√5)/29474041 = 0.015521265064.
   - Right slope: m₈₇'(1/φ) + min_T tᵀQt = (2418168 − 894096√5)/29474041 = 0.014212797139, which equals m_S57u'(1/φ).
   - numer(m_S87 − m_S57u) contains s² + s − 1 exactly once, so the crossing is transversal.
5. **The 57-state branch.** The minimising vertex zeroes (0,4,5), (0,4,6), (5,2,5), (5,3,0), (5,4,0), (6,2,5). The continuation then settles on 57 states (S57u, listed in `checks/complex_n3_golden57.json`). At s = 1/φ + ε its value is m* + ε·(right slope) − 0.0232ε² for ε from 10⁻⁶ to 10⁻³. Its reduced branch function is
   m_S57u = (s + 1)³q₃(s)/(25s⁷ + 64s⁶ + 115s⁵ + 206s⁴ + 128s³ − 105s² − 168s − 57), whose value at 34/55 is 0.028746939039477 and at 1/φ is (165 − 4√5)/5429.
6. **The 63-state saddle.** The golden-convergents tracker's 63-state point is p*(1/φ)'s own support continued, i.e. the C¹ (tangent) continuation. At s = 34/55 it has a negative tangent eigenvalue: −4.31·10⁻⁴ unscaled, −6.85·10⁻⁵ in the √p-scaled K_T convention. It is a saddle, 1.9337·10⁻⁷ above S57u.
7. **C1 at 34/55.** At s = 34/55, S57u is an exact KKT point: weights > 0, outside slacks ≥ 0, W_SS positive definite. C1 = 0.283967668179, positive exactly.
8. **Next event.** The S57u branch loses second-order optimality at the q₂ root 0.6609925 (det and N each contain q₂⁶), the same algebraic point as the n = 2 event.

Independent exact check (`verify/verify_complex_n3_golden.py`): p*(1/φ) from an augmented exact system on S63; KKT of S57u at 1/φ; both slopes; C1 at 34/55; the saddle in both conventions.

**Caveat.** This is a kink of m₃ only if p* is the global minimiser just below 1/φ, and nothing outside F is a global minimiser at 1/φ. That is W7-03 / G3, which is open.

**Cross-pollination for C1.**
- The `2026-12-18_golden-convergents` table entry "34/55, 63 states, C1 = 0.345061" is a saddle value. The lowest known point at 34/55 is S57u, with C1 = 0.28397 > 0. The C1 ≥ 0 premise still holds there, but with less margin.
- The subproduct campaign's 57-state C1 < 0 basin is a different support class: no symmetry of C₇³ maps it onto S57u, and the best overlap is 22 of 57. The two 57s are a coincidence.

---

## 3. Item 3: the Lee–Yang link

**L1 (proved; prior: Godsil–Gutman, Heilmann–Lieb; also the temporal seat's TMP-1).** For a forest the characteristic polynomial equals the matching polynomial. Hence

  det(I + sA(P_k)) = Σ_M (−s²)^{|M|} = I(L(P_k); −s²) = I(P_{k−1}; −s²).

Checked exactly for k ≤ 14 (`checks/complex_galois.py` §3; `verify/verify_complex_n1_galois.py` G3).

The closest zero is λ_k = −1/(4cos²(π/(k+1))) = −s_k², the path threshold. These decrease to −1/4: −1, −1/2, −0.381966 (= −1/φ²), −1/3, −0.307979 (= −u₁²), and so on.

**Shearer.** The independence polynomial of a graph of maximum degree Δ has no zeros in |λ| ≤ (Δ − 1)^{Δ−1}/Δ^Δ, and finite truncations of the infinite Δ-regular tree have negative real zeros tending to the boundary. For Δ = 2 this gives 1/4, the infinite path.
- Verified references: J. B. Shearer, *On a problem of Spencer*, Combinatorica 5 (1985) 241–245, doi:10.1007/bf02579368; A. D. Scott and A. D. Sokal, *The repulsive lattice gas, the independent-set polynomial, and the Lovász local lemma*, J. Stat. Phys. 118 (2005) 1151–1261, doi:10.1007/s10955-004-2055-4 (Cor. 5.7 and the remark on optimality).
- With λ = −s², Shearer's disc is |s| < 1/2, and the ladder u₁ (P₆), 1/√3, 1/φ, 1/√2, 1 consists of Lee–Yang zeros of the 1D hard-core gas, all outside that disc.
- **Time reading** (the temporal seat has the full treatment). The transfer matrix T(s) = [[1, −s²],[1, 0]] has eigenvalues s·e^{±iθ} with cos θ = 1/(2s) when s > 1/2. So D_k = s^k sin((k + 1)θ)/sin θ, and P_k fails exactly when (k + 1)θ = π. Thus 1/φ ⟺ θ = π/5, and u₁ ⟺ θ = π/7.
- For the cycle, det(I + sA(C₇)) = 2s⁷(cos 7θ + 1), which vanishes iff 7θ ∈ {π, 3π, 5π}: the three Galois conjugates are the three windings. The Galois generator acts on the angle as θ ↦ π − 2θ.
- The Fibonacci renewal 1/(1 − s − s²) = Σ F_{k+1}s^k has its poles exactly at the 1/φ-orbit. The dominant pole 1/φ is the n = 2 junction point, where the pinwheel slack is m(s² + s − 1) (temporal seat).

**L2 (proved, and checked exactly).** For any S ⊂ ℤ₇ⁿ, expanding det W_SS over permutations groups the terms by their cycles:
- fixed points contribute 1;
- a transposition along an edge e of the induced strong-product graph G[S] contributes −s^{2a(e)};
- each undirected cycle C of length ≥ 3 contributes 2(−1)^{|C|−1}s^{a(C)}, since its two orientations give equal products.

Hence **det W_SS = Σ over vertex-disjoint families of polymers (edges and cycles of G[S]) of the product of their activities**: the partition function of a hard-core polymer gas. If G[S] is a forest only dimers occur, and det W_SS is the multivariate independence polynomial of the line graph L(G[S]) at activities −s^{2a(e)}.

Checked exactly against an independent polymer enumeration (`checks/complex_leeyang.py`):
- n = 2: 240 random supports (1,689 cycles, 103 forests);
- n = 3: 120 random supports (862 cycles, 63 forests);
- six named examples:
  - diagonal pair: −(s − 1)(s + 1)(s² + 1);
  - K₄ block: (s − 1)⁴(s + 1)⁴;
  - bent P₅: (s − 1)(s + 1)·q₁;
  - triangle-fork: q₂·q₃;
  - pinwheel component (44 cycles): (s − 1)⁴(s + 1)⁴q₁².

**L3 (numerical).** Real-rootedness fails from n = 2 on. The simplest witness is the diagonal pair, whose det 1 − s⁴ has zeros at ±i.
- 130 of 240 random n = 2 supports and 84 of 120 random n = 3 supports have non-real zeros.
- The smallest |zero| found is 0.618034 at n = 2 (a P₄ fiber), and 0.555470 at n = 3 (a purely imaginary pair ±0.5555i).
- No zero inside |s| < 1/2 was found. Whether Shearer's disc survives for all supports at all n is open; the n = 3 minimum is already close to it.
- On the real axis the first positive zero of the polymer partition function is the positive-definiteness threshold of the support, by continuity from W = I at s = 0.

**What L1–L3 do and do not give.** They identify every loss-of-convexity event of §2 as a real zero of a finite polymer gas at negative activity. They give no bound on Θ. The low-fugacity seal (Stage 37 LY-Blindness) concerns the vertex-fugacity gas on C₇^⊠n and does not apply to this object, but nothing here escapes it either.

---

## 4. Item 4: the complex plane and F_∞

**F1 (proved): F_∞ has a corner at u₁.**
1. For s ∈ [0, u₁], W_s^{⊗n} ⪰ 0, so the uniform point is optimal and F_n(s) = 7/(1 + 2s) for every n. Hence F_∞(s) = 7/(1 + 2s) on [0, u₁], with left slope at u₁ equal to −(2/7)ϑ² = −3.144833.
2. For s ∈ (u₁, 1/φ], F_∞ ≥ F₁ = 1/m₅. By Theorem N1(b), 1/m₅ − 7/(1 + 2s) > 0 there, and F₁(u₁) = ϑ with right slope −1.399582.
3. So the lower right Dini derivative of F_∞ at u₁ is ≥ −1.399582 > −3.144833. In particular F_∞ is not real-analytic at u₁: an analytic function equal to 7/(1 + 2s) on [0, u₁] would equal it on a neighbourhood.
4. Whether F_∞ stays at ϑ on [u₁, 1] (Θ = ϑ) or drops (Θ < ϑ) is untouched.
(Elementary. The slope data are in the spirit of Stage 18 Thm 4B.2 and 4B.4. Checked in `verify/verify_complex_n1_galois.py` N2.)

**F2 (computer-assisted): no pinching in the s-plane for n ≤ 3.** Source: `checks/complex_singularities.py`, `complex_branches_n2.py`, `complex_branches_n3.py`.

| branch | reduced degree | nearest non-real zero or pole | distance to [u₁, 1] | stabiliser / orbits on S |
| :-- | :-- | :-- | :-- | :-- |
| n = 1: m₇, m₅, m₄ | 1/0, 2/2, 1/1 | none (all real) | — | — |
| S21 | 12/10 | zeros 0.0371 ± 0.8158i | 0.966 | 4 / 6 |
| S20 | 8/8 | poles −0.8699 ± 0.5187i | 1.516 | 4 / 5 |
| S16 | 4/4 | — | 1.658 | 4 / 4 |
| S14 | 0/2 | — | 1.581 | 1 / 14 |
| S13 | 2/2 | — | 1.692 | 4 / 4 |
| S87 | 10/10 | poles 1.5227 ± 0.4949i | 0.720 | 3 / 31 |
| S57u | 7/7 | — | 1.393 | 6 / 11 |

- The low reduced degree is **not** explained by symmetry: S87 has stabiliser order 3 and 31 orbits. It comes from the cancellation of local degenerate modes (golden fibers, pinwheel blocks, triangle-forks), whose null vectors are orthogonal to 1, so they enter det and N together.
- Real "dipoles" (a real zero with a real pole just above it) sit outside every validity window. Every branch from S20 on has a zero at the q₃ root 0.848375 with a pole at 0.8546–0.8571. S21 has one straddling 1/φ, at 0.617399 and 0.618124.

**F3 (computer-assisted): recurring real event points.** 1/φ is an event at n = 1 (kink), n = 2 (C¹) and n = 3 (kink). The q₂ root 0.6609925 is an event at n = 2 (kink) and at n = 3 (second-order failure of S57u). Both are thresholds of finite substructures: the 4-path fiber for 1/φ, and the triangle-fork / bent-path components for q₂.

The per-coordinate slope jump in −(1/n) log m_n at 1/φ is 0.13197 at n = 1, 0 at n = 2 and 0.01517 at n = 3.

**S1 (speculation).**
- The n ≤ 3 data do not support Lee–Yang pinching in the complex s-plane as the route to a singularity of F_∞ inside (u₁, 1): complex singularities stay at distance ≥ 0.72.
- The finite-n non-analyticities are already on the real axis, at algebraic points fixed by small substructures (the real zeros of their polymer gases), and these points repeat across n.
- If the minimisers at large n keep containing such substructures (as products of n ≤ 3 records do: the n = 4 and n = 5 records at s = 3/5 are products), the relative kinks add under tensor products. F_∞ would then have corners at 1/φ and at the q₂ root, as it provably has at u₁.
- That would be a "temporal" pin of 1/φ: the rotation angle π/5 per step of a fiber, or the pole of the Fibonacci renewal.
- Nothing here decides whether such corners exist or whether F_∞ drops at all. A corner at 1/φ would not by itself imply Θ < ϑ, since F_∞ could have a corner and still be constant.

---

## 5. Item 1 in full: singular points, Galois orbits, ϑ's conjugates, ℚ(ζ₃₅)

Source: `checks/complex_galois.py`, `.out.txt`, `.json`; independent check `verify/verify_complex_n1_galois.py` G1–G3.
- **C₇:** det(I + sA(C₇)) = (2s + 1)(s³ − 2s² − s + 1)². The cubic has discriminant 49 (a square), so its Galois group is cyclic of order 3. Its roots are u₁ = 0.5549581321, 2.2469796037 = 1/(2cos 3π/7) and −0.8019377358 = −1/(2cos 2π/7).
- **C₅:** det(I + sA(C₅)) = (2s + 1)(s² + s − 1)², giving the orbit {1/φ, −φ}.
- **Paths:** det(I + sA(P_k)) factors as
  - P₂: (1 − s)(1 + s);
  - P₃: 1 − 2s²;
  - P₄: (s² − s − 1)(s² + s − 1);
  - P₅: (s − 1)(s + 1)(3s² − 1);
  - P₆: −(s³ − 2s² − s + 1)(s³ + 2s² − s − 1);
  - P₇: −(2s² − 1)(2s⁴ − 4s² + 1);
  - P₈: (s − 1)(s + 1)(s³ − 3s² + 1)(s³ + 3s² − 1).
  The threshold 1/(2cos(π/(k+1))) has its Galois orbit in the real subfield of ℚ(ζ_{2(k+1)}).
- **Galois action:** ζ ↦ ζ² acts on eigenvalues as λ ↦ λ² − 2, hence on singular points as g(s) = s²/(2s² − 1). It cycles u₁ → −0.8019 → 2.2470 → u₁, swaps 1/φ ↔ −φ, and acts on the fiber angle as θ ↦ π − 2θ. (Proved: substitution; exact remainder checks.)
- **ϑ's conjugates (proved).** Apply the Galois automorphisms to ϑ = 7/(1 + 2u₁). Equivalently Res_s(s³ − 2s² − s + 1, x(1 + 2s) − 7) = −7(x³ + 7x² − 49x + 49).
  - The conjugates 3.3176672074, 1.2741266791 and −11.5917938865 are 7/(1 + 2s_j), and also −7λ_j/(2 − λ_j) with λ_j = 2cos(2πj/7) for j = 3, 2, 1.
  - The Fourier mode j places vertex x at angle 2πjx/7, drawing C₇ as the star polygon {7/j}: ϑ goes with the heptagram {7/3}, 1.2741 with {7/2}, and −11.59 with the heptagon {7/1}.
  - The fact that the u₁-orbit is the set of other singular points is prior (Discovery Lab note). The {7/j} reading is the "star heptagon" choice in the brief.
- **ℚ(ζ₃₅) and CRT (proved).** K = ℚ(√5, cos 2π/7) has degree 6 and cyclic Galois group, and lies in ℚ(ζ₃₅)⁺.
  - A prime p ∉ {5, 7} splits completely in K iff p ≡ ±1 (mod 5) and p ≡ ±1 (mod 7), i.e. iff p ≡ ±1, ±6 (mod 35). The first such primes are 29, 41, 71, 139, 181, 211, 239, 251, 281, 349, 379, 419.
  - Mod 29, the 1/φ-orbit is {5, 23}, the u₁-orbit is {4, 8, 19}, and ϑ's orbit is {4, 21, 26}. The map s ↦ 7/(1 + 2s) sends {4, 8, 19} onto {4, 21, 26}.
  - At a split prime the six embeddings of K become six residue pairs, so the Galois orbit becomes visible as distinct residues. This is how one would evaluate branch polynomials exactly at u₁ or 1/φ by CRT.
  - The branch polynomials here were themselves reconstructed by CRT over 3–12 primes. This is the brief's "carry the tuple through primes and back" done literally. For S87 the 186-degree data collapse to a 10/10 rational function.

---

## 6. Claims table

| id | claim | status | evidence | independent check |
| :-- | :-- | :-- | :-- | :-- |
| CX-1 | Singular points of det(I + sA) for C₇, C₅ and P₂..P₈ form Galois orbits; generator g(s) = s²/(2s² − 1) | proved | `checks/complex_galois.py` | `verify/verify_complex_n1_galois.py` G1, G3 |
| CX-2 | The conjugates of ϑ are 7/(1 + 2s_j) at the conjugate singular points, i.e. Hoffman ratios for the modes drawing {7/3}, {7/2}, {7/1} | proved | §5; `checks/complex_galois.py` §5 | G1 |
| CX-3 | p splits completely in ℚ(√5, cos 2π/7) iff p ≡ ±1, ±6 (mod 35); the first is 29 | proved | §5; complex_galois §6 | G2 |
| CX-4 | Bordered identity det_S N_{S+x} − N_S det_{S+x} = σ̃_x(S)², and u_x(S + x) = −σ̃_x(S) | proved | §2.1; complex_branches_n1 (d), complex_branches_n2 | N3 |
| CX-5 | Junction dichotomy: C¹ when the Gram determinants are nonzero, kink when the larger support degenerates (cancelled zero) | proved | §2.1 Cor. B2 | — |
| CX-6 | n = 1: the corners at u₁ and 1/φ are transversal crossings of analytic branches at cancelled real zeros of det; coincidence sets are Galois orbits; segment of minimisers at 1/φ | proved (formulas prior: Stage 18 4B.1) | §2.2; complex_branches_n1 | N1 |
| CX-7 | n = 2 lowest known branch on [u₁, 1): events at s* (S₆, C¹), 1/φ (C¹), q₂ root (S₄, kink), cubic root 0.67146 (S₃, kink); 14-state window with 1/m = 10 + 4(1 − s)² | computer-assisted (events); numerical (global optimality) | §2.4; complex_n2_transitions | `verify/verify_complex_n2_events.py` |
| CX-8 | m_S87 is the explicit degree-10/10 rational function of §2.5 (det and N of degree 186, gcd 176) | computer-assisted | complex_branches_n3 | m(3/5) equals the recorded m*; 10 vs 12 primes |
| CX-9 | n = 3 at 1/φ: m₈₇(1/φ) = (165 − 4√5)/5429; left slope (2867343 − 1077726√5)/29474041, right slope (2418168 − 894096√5)/29474041, a transversal crossing; the right branch is S57u | computer-assisted (exact; a kink of m₃ if p* is the global minimiser near 1/φ) | §2.5; complex_branches_n3, complex_n3_golden57 | `verify/verify_complex_n3_golden.py` V3a–c |
| CX-10 | The 63-state point at 34/55 (golden-convergents) is a saddle; the lowest known point there is S57u with C1 = 0.283967668179 > 0 exactly | computer-assisted (exact KKT and C1); numerical (eigenvalue) | complex_n3_golden57 §3 | V3d; also the temporal seat (`checks/temporal_golden_exact.py`) |
| CX-11 | det(I + sA(P_k)) = I(P_{k−1}; −s²); thresholds are Lee–Yang zeros decreasing to Shearer's 1/4 (s = 1/2) | proved (standard) + computer-assisted for k ≤ 14 | §3 L1 | G3 |
| CX-12 | det W_SS is the partition function of a hard-core gas of dimers and cycles on G[S]; for forests, the line-graph independence polynomial | proved + computer-assisted (360 random supports) | §3 L2; complex_leeyang | polymer enumeration vs Bareiss det |
| CX-13 | Real-rootedness fails for n ≥ 2; no zero with |s| < 1/2 found (minimum 0.618 at n = 2, 0.5555 at n = 3) | numerical | complex_leeyang | — |
| CX-14 | F_∞ has a corner at u₁: left slope −3.144833, lower right Dini derivative ≥ −1.399582 | proved | §4 F1 | N2 |
| CX-15 | For n ≤ 3 no non-real singularity of a lowest-branch function comes within 0.72 of [u₁, 1]; reduced degrees ≤ 12 | computer-assisted | §4 F2; complex_singularities | — |
| CX-16 | Recurring event points: 1/φ (n = 1, 2, 3) and the q₂ root 0.6609925 (n = 2, 3); kinks at n = 2 are at non-abelian points (S₄, S₃) | computer-assisted | §2.3, §4 F3 | N2c–d, V3 |
| CX-17 | F_∞ inherits corners at substructure thresholds (1/φ, q₂ root); s-plane pinching is not the mechanism | speculation | §4 S1 | — |
| CX-P | Prior results used: Stage 18 Thm 4B.1/4B.2; Stage 27 Prop. 2.2; Shearer 1985; Scott–Sokal 2005; Godsil–Gutman 1981; Heilmann–Lieb 1972; Danskin 1966 | prior-result | §1 | citations verified (OpenAlex) |

---

## 7. Open questions this seat leaves

1. Does the S57u branch (or the true n = 3 minimiser) lose second-order optimality at the q₂ root, as S16 does at n = 2? If so, what is the n = 3 continuation past 0.66099, and is it a kink?
2. Is there a support S ⊂ ℤ₇ⁿ, for some n, whose det W_SS has a zero with |s| < 1/2? Equivalently: does Shearer's disc survive for all supports?
3. Do corners of F_n at 1/φ persist in F_∞? A test is whether the per-coordinate jump stays bounded away from 0 along the best n = 4, 5 points near 1/φ.
4. Why does det W_SS reduce so far (186 → 10 at S87)? A structural description of the cancelled local modes (golden fibers, pinwheel blocks, triangle-forks) would give the branch functions directly.

## 8. Files

- `checks/complex_galois.py` (item 1)
- `checks/complex_branches_n1.py` (n = 1, the bordered identity)
- `checks/complex_branches_n2.py` (S21/S20 polynomials, s*)
- `checks/complex_n2_transitions.py` (the n = 2 event table)
- `checks/complex_branches_n3.py` (S87 polynomials, inertia, Danskin face analysis; integer coefficients in `complex_branches_n3_polys.json`)
- `checks/complex_n3_golden57.py` (S57u, C1 at 34/55, the 63-state saddle)
- `checks/complex_coincidences.py` (coincidence loci)
- `checks/complex_leeyang.py` (polymer identity, zeros)
- `checks/complex_singularities.py` (singularity table)
- `checks/complex_exactlib.py` (multi-modular helper shared by the checks)
- Independent verifiers sharing no code with `checks/`: `verify/verify_complex_n1_galois.py`, `verify/verify_complex_n2_events.py`, `verify/verify_complex_n3_golden.py`. All pass; outputs are in `verify/*.out.txt`.
