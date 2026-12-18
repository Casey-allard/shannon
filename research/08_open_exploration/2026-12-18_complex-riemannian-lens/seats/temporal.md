# TEMPORAL seat: the run as a time direction (transfer matrix, Möbius rotation, hyperbolic plane)

Campaign `2026-12-18_complex-riemannian-lens`. Date 2026-12-18. Corridor unchanged:
3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) ≈ 3.3176672073940954; neither Θ < ϑ nor Θ = ϑ is proved here.

Scripts and outputs are in `../checks/` (`temporal_*.py`, `temporal_*.out.txt`, `temporal_*.json`). Every script runs with
`PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch CUDA_VISIBLE_DEVICES= .venv/bin/python -B -W error`.

Run order (later scripts read earlier JSON): `temporal_paths_sympy.py`; `temporal_runs.py`; `temporal_shapes2d.py`;
`temporal_kinks.py` and `temporal_kinks_n3.py`; `temporal_golden_exact.py`; `temporal_pinwheel.py`;
`temporal_junctions_exact.py`. `temporal_lib.py` holds the shared helpers. Total CPU time is under 15 minutes.

## 0. Bottom line

1. **The lead hypothesis is correct as stated, with one refinement.** Along a run of k consecutive symbols, W restricts to
   T_k = I + sA(P_k). Its LDLᵀ pivots follow the Möbius map d ↦ 1 − s²/d (matrix [[1, −s²], [1, 0]]). det T_k obeys
   D_k = D_{k−1} − s²D_{k−2}, equals s^k sin((k+1)θ)/sin θ with cos θ = 1/(2s), and equals I(P_{k−1}; −s²). For s > 1/2 the
   map is an elliptic rotation of the hyperbolic plane by 2θ about s·e^{iθ}. T_k > 0 iff s < σ_k = 1/(2cos(π/(k+1))).
   All of this is proved below and checked exactly for k, n ≤ 12 (23 checks pass, `temporal_paths_sympy.out.txt`).
   The refinement: "five steps make a half-turn" holds in the plane ℝ², where the normalised transfer matrix N satisfies
   N⁵ = −I. In the hyperbolic plane those five steps make a full turn, and the pivot orbit ∞ → 1 → 1/φ → 1/φ² → 0 → ∞ has
   period 5.
2. **The Hecke link is exact and verified.** The normalised pivot map w ↦ λ − 1/w with λ = 1/s is Hecke's element S_λT.
   Hecke (1936) proved that ⟨S_λ, T⟩ is discrete exactly when λ ≥ 2 or λ = 2cos(π/q). So the ladder points in [u₁, 1],
   namely s = u₁, 1/√3, 1/φ, 1/√2, 1, are exactly the values of s at which the time-step group is a Hecke triangle group
   (2, q, ∞), for q = 7, 6, 5, 4, 3.
3. **Fibre run-length lemma (proved).** If p is a strict local minimiser of pᵀWp on the simplex, for any n, then W_SS is
   positive definite. Hence every fibre run of length k has s < σ_k, and no fibre holds all 7 symbols once s ≥ u₁. At s = 1
   the support must be an independent set, which is the code condition.

   Correction (my own archive search missed it; the parallel prior_art seat found it): the PSD form of this lemma and the
   P_k exclusion are prior, as **Stage 27 Prop 2.2** (`research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/
   round1_proposals/spectrum_proposals.md` L172–177; local minimiser ⇒ W_SS ⪰ 0 ⇒ no axis P_k once s > σ_k). New here: the
   strict ⇒ PD form and its converse, the equality of inertia between K_T and W_SS, and the time / Möbius / Hecke reading.
4. **Tests (Task 3).** No strict local minimiser violates the lemma: 0 violations among all n = 1 minima and the
   32 named n = 2 and n = 3 points. The lemma also caught a mislabelled point. The 63-state KKT point just past 1/φ (the
   34/55 row of golden-convergents) is a **saddle**, not a minimiser: exactly 6 negative pivots of W_SS, one for each golden
   4-run. Descending from it gives the true continuation, a 57-state strict minimiser S57g ⊂ S87 with longest run 2. At
   34/55 it has C1 = 0.283968 > 0 exactly, and its m is 1.93e−7 below the saddle. The geometry seat found the same saddle
   and minimiser independently (its Thm 2.10).
5. **Restructuring of the lowest branches (Task 4).**
   - n = 1, exact: the only kink in (u₁, 1] is at 1/φ. This is prior: Stage 18 Thm 4B.1.
   - n = 2, every event identified exactly: 0.563546 (a weight event, degree 6, no kink); **1/φ** (four weights vanish
     together, no kink); 0.660993 (a degeneracy of the 3-domino staircase, root of s⁴ − s³ + s² + s − 1, kink); 0.671462
     (a branch crossing, root of 4s³ + 4s² − 3s − 1, kink).

     Attribution: the cascade 21 → 20 at 0.5635461760 and 20 → 16 at 1/φ, with the core weight ∝ 1 − s − s², is prior
     (Stage 18 Thm 4B.2). The phases 14 on [≈0.665, ≈0.677] and 13 = 9K₁ ⊔ K₄ above, with 1/m₂ = 9 + 4/(1+s)², are prior
     numerics (Stage 30 Track 30-1; the 13-phase is MIP-certified for s ≥ 0.70). New here are the exact boundaries: the
     degree-6 polynomial, the pin at the root of s⁴ − s³ + s² + s − 1 (refining ≈0.665), and the crossing at the root of
     4s³ + 4s² − 3s − 1 = 0.671462 (refining Stage 30's 0.677).
   - n = 3: p*'s branch, the lowest known from 0.5875 to 0.806 (it matches every s-profiles value there to 1e−17), has
     exactly three structural events on (3/5, 0.806). Each is a concave kink at an exact degeneracy of six blocks:
     **1/φ** (six golden 4-runs), **α = 0.660993** (six 3-domino staircases, the same number as at n = 2), and **1/√2**
     (six 2-domino staircases, whose determinant is exactly 1 − 2s²). After that the branch meets the 33-code value 1/33 at
     s = 0.806444. All three are *pins* in the geometry seat's sense: the null vector of each block has sum exactly 0. The
     1/√2 pin is notable because an axis 3-run can never pin; here an even 2D window does (TMP-25).
   - Nothing happens at 1/√3 in any of the three, because no lowest branch contains a 5-run.
   - C1 stays positive along the whole n = 3 branch (minimum 0.1489, at 0.7075).
6. **Two golden mechanisms.** The pin 1/φ arises in two distinct ways, and both are "time" effects:
   - (a) the 4-window resonance (5θ = π), which is a degeneracy and gives a kink;
   - (b) a **pinwheel**: an 8-cell C₄-symmetric 2D shape whose central 2×2 block has KKT weight ∝ 1 − s − s². That weight
     vanishes when a tip's total coupling into the block, s (one step) + s² (two steps), reaches 1. The series
     Σ(s+s²)^k = ΣF_{k+1}s^k has radius 1/φ. This gives a weight event with no kink.

   At n = 2 only (b) occurs. At n = 3 both occur at the same s: p*'s 24 vanishing weights are exactly the 2×2 blocks of its
   six pinwheel slices, and its 6-dimensional null space comes from the six golden 4-runs (exact, Q(√5)).
7. **What the time picture implies (Task 5).** 1/φ is not a singular point of W. det(I + sA(C₇)) = (2s+1)(s³−2s²−s+1)², so
   the only singular point in (0, 1] is u₁, and the value at 1/φ is (47√5 − 105)/2 ≠ 0; the same holds for every tensor
   power. The golden pin is visible only after cutting the periodic cycle into open windows. Minimisers are forced to do
   this above u₁, since no fibre may be full. The picture fixes the shape of the minimisers: it predicts where every branch
   must restructure, and it explains why |F_n′| slows at each rung. It gives **no bound on m_n or F_∞**, so it cannot decide
   Θ versus ϑ. It also connects C₇ to C₅: σ₄ = 1/φ = u₁(C₅), the ϑ-point of C₅.
8. **One dimension up (Task 6).** The 648 king-connected shapes with at most 6 cells give 89 distinct thresholds below 1:
   - 4 are ladder values;
   - 9 are square roots of ladder values (diagonal and mixed windows);
   - **76 are new algebraic numbers**, with minimal-polynomial degrees 3 to 12. Of these, 9 lie in (u₁, 1/φ) and 64 in
     [1/φ, 1/√2).

   Rectangles, L-, T- and plus-shapes keep the Hecke value of their longest straight line. New values come from "broken"
   windows that mix rook steps (coupling s) with diagonal steps (s²), and from shapes containing triangles. The block-
   Riccati form of the time recursion is checked: inertia is additive (Haynsworth) on 5,176 cases, and the transfer is
   symplectic.

## 1. Prior art and cross-pollination (searched before and during the work)

`scripts/archive_search.py` was run on: transfer matrix Möbius; hyperbolic plane rotation; path threshold positive
definite; run length fiber support; Hecke group; independence polynomial path negative fugacity; golden mean shift;
continued fraction pivots; Chebyshev second kind determinant path; 4-path fiber; W_SS positive definite strict local;
local minimizer support positive definite principal submatrix; 1/sqrt3 five path; s-interpolation kink; Riccati
recursion; Siegel upper half; Maslov index; elliptic Mobius; tridiagonal determinant recursion; Shearer bound negative
fugacity; Lee–Yang zeros; open boundary Dirichlet path spectrum; Sturm oscillation count; rotation number; inertia
Haynsworth; C5 interpolation golden; Toeplitz path determinant; principal submatrix fiber run. I also grepped
`research/08_open_exploration/`, read the other workflow's seat files without changing them, and read the sources of
every point I rebuilt.

**Missed by my own searches, found by this campaign's parallel `seats/prior_art.md`, and now accounted for:**
- Stage 27 Prop 2.2 (the PSD lemma and P_k exclusion, with the ladder written out).
- Stage 18 round 4 `research/02_discovery_stages/stage18/round4/asymptotic_r4b.md`: Thm 4B.1 (the n = 1 closed forms and
  the golden switch, with λ_min on the P₄ block = 1 − sφ); Thm 4B.2 (the n = 2 cascade 21 → 20 → 16 → 13, the K₄-core
  weight (1 − s − s²)/((1 − s)(1 + s)³), and the 13-vertex phase 9K₁ ⊔ (P₂⊠P₂)).
- Stage 30 Track 30-1 (`stage30_exact_breakthrough/phase2_track1_coupling/S30_1_COUPLING_LAMBDA.md` L100–118): the n = 2
  phase list with boundaries ≈0.665 and ≈0.677, the MIP certificate of 1/m₂ = 9 + 4/(1+s)² for s ≥ 0.70, and Λ₁ jumping at
  1/φ.
- prior_art §8 also records that the per-run Chebyshev / rotation / Hecke picture appears nowhere in the record.

**Cross-pollination with the parallel geometry seat (`seats/geometry.md`).**
- Its Thm 2.6, Prop 2.8 and Thm 2.9: an axis run can *pin* a branch, that is, degenerate it in place, only if its null
  vector has zero sum, which holds exactly for even runs. So the axis pins are u₁, 1/φ and 1, the ϑ-points of C₇, C₅ and
  C₃, while 1/√3 and 1/√2 force a weight to vanish before σ_k. This explains why no lowest branch has an event at 1/√3.
- It also refines §5.3 here. The n = 3 kink at 1/√2 is **not** an axis run. It is the even 4-cell chain (s, s², s), the
  2-domino staircase, with det 1 − 2s² and null vector (−1, √2, −√2, 1), whose sum is exactly 0 (checked). So 1/√2 *is* a
  pin for n ≥ 3, through a 2D window. The α pin uses the 6-cell chain, whose null vector also has sum exactly 0 in ℚ(α).
- The geometry seat independently found the index-6 saddle and the same S57g minimiser at 34/55, with
  m = 5507513210011/191586074692955 and C1 = 0.283967668. That agrees with §4 here.
- Its Prop 2.14 shows that the 0.643594 pinwheel shape cannot pin (nonzero null sum) but the 0.660993 shape can. This
  matches the n = 2 and n = 3 events here.

What already existed, and how this seat builds on it:
- `../../2026-12-18_golden-convergents/` found p*'s exact degeneracy at 1/φ: rank 81, with golden vectors on six 4-path
  fibres. It said "any minimiser that contains 4-path fibers must restructure there" as an observation, and it listed the
  63-state point at 34/55 with "local-minimum status not checked". This seat proves the general lemma (§3), shows the
  63-state point is a saddle (§4), finds the true continuation S57g, and verifies the junction exactly (§5.3).
- `../../2026-12-18_subproduct-c1-conjecture/checks/golden_check.py` gave det W_SS = (s² − s − 1)(s² + s − 1) for the
  n = 1 support of type 4-run + 1, and found that the 57-state C1 < 0 basin ends at 1/φ through an outside slack (§5.5).
- WAVE1/W1_CONIC.md §2.2 has a proper-principal-block PD lemma for A_s = W − mJ in the G2 setting. WAVE5/W5_SP.md §4 uses
  "W_SS minimum eigenvalue > 0, so a strict local minimum on its face". WAVE6/W6_C1.md §2.1 certifies the tangent matrix
  by Bareiss pivots. These are the converse direction (KKT + W_SS PD ⇒ strict minimum) or special cases. The direction
  "strict local minimiser ⇒ W_SS PD ⇒ run ladder" is not recorded anywhere I found.
- `research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md` isolated the S21 → S20 switch to
  [0.5635461759667167, 0.5635461759667169]. Here it is identified exactly as the root of
  4s⁶ − 4s⁵ + 3s⁴ − s³ − 5s² + s + 1 (§5.2), consistent with that bracket.
- `../../2026-12-18_s-profiles/` (F_n data): the n = 3 values from 0.5875 to 0.8 lie on p*'s branch as followed here, to
  1e−17. Its observation "the drop is front-loaded" gets a mechanism: each rung is a concave kink of m_n, so a slowing of F_n
  (§6).
- Stage 26 `primal/cycle3_fibonacci/README.md` used Fibonacci and the golden mean shift as code-dimension ratios, a
  different use. Stage 38 Door 7 and the c7_frontier_v2 seminar used independence polynomials and Lee–Yang zeros of
  C₇^{⊠d} itself (hard-core gas on the product graph). Here the hard-core gas lives on the time window P_{k−1} at negative
  fugacity −s², which is a different object.
- Diagnostic map (WORKING_STATE §2): this seat maps the structure of the primal minimisers of the s-interpolation. It is
  not an upper-bound mechanism. It touches family 5 (finite-state / periodic primals) only in spirit. The run picture is
  finite-state along each fibre, but it constrains minimisers; it does not build codes. Its relevance to the F6 route
  (C1_alln ∧ SP ∧ G2) is that it says where the branches carrying C1 restructure, and it extends the record of C1 > 0
  along the lowest known n = 3 branch past 3/5, up to 0.806.

## 2. Task 1: the run as time (statements and proofs)

Notation: A(P_k) is the path on k vertices, T_k = I + sA(P_k), D_k = det T_k with D_0 = 1, and σ_k = 1/(2cos(π/(k+1))).

**Window identification.** Take x, y ∈ ℤ₇ⁿ that agree off coordinate i. Then W_xy = [x_i = y_i] + s·[x_i − y_i ≡ ±1].
Restricted to one line (coordinate i free, the rest fixed), W is I + sA(C₇) restricted to the set of symbols present. If that
set is not all of ℤ₇, it splits into maximal cyclic runs. Symbols in different runs differ by at least 2, so the matrix is
block diagonal. A run {a, …, a+k−1} with k ≤ 6 induces exactly P_k, because a and a+k−1 differ by k−1 ≢ ±1 for
3 ≤ k ≤ 6. So each block is T_k, and a full line gives I + sA(C₇).

**Proposition 1 (determinant, transfer matrix, pivots).**
(i) D_k = D_{k−1} − s²D_{k−2} with D_0 = D_1 = 1. Equivalently (D_k, D_{k−1})ᵀ = M^k (1, 0)ᵀ with M = [[1, −s²], [1, 0]].
(ii) D_k = s^k U_k(1/(2s)). For s > 1/2 this is s^k sin((k+1)θ)/sin θ with cos θ = 1/(2s).
(iii) D_k = I(P_{k−1}; −s²) = Σ_j m_j(P_k)(−s²)^j.
(iv) The LDLᵀ pivots are d_j = D_j/D_{j−1}, and d_{j+1} = 1 − s²/d_j.

*Proof.* (i) Expand the tridiagonal determinant along the last row. (ii) det(xI − A(P_k)) = U_k(x/2), and
det(I + sA) = (−s)^k U_k(−1/(2s)) = s^k U_k(1/(2s)) because U_k is odd or even with k; also U_k(cos θ) = sin((k+1)θ)/sin θ.
(iii) For a forest, det(I + sA) = Σ over matchings of (−s²)^{|M|}. This is the forest case of the matching-polynomial
identity of Godsil–Gutman: the characteristic polynomial equals the matching polynomial. Matchings of P_k are the
independent sets of its line graph P_{k−1}, which are the binary words of length k−1 with no "11". (iv) In the LDLᵀ form of a
tridiagonal matrix the Schur complement gives d_{j+1} = 1 − s²/d_j, and d_j = D_j/D_{j−1} by induction. ∎

Checked for k ≤ 12 by brute-force enumeration and SymPy `LDLdecomposition` (checks 1a–5a). At s = i the fugacity −s² is
+1, and D_k(i) = F_{k+1} (check 5b). That is the golden-mean shift, whose generating function is
Σ_k D_k t^k = 1/(1 − t + s²t²).

**Proposition 2 (rotation in the hyperbolic plane; ladder).** Let s > 1/2.
(i) The map g(d) = 1 − s²/d has determinant s² > 0, so it acts on the upper half-plane H. Its fixed point in H is
z₀ = (1 + i√(4s²−1))/2 = s·e^{iθ}: Re z₀ = 1/2, |z₀| = s, cos θ = 1/(2s). There g′(z₀) = s²/z₀² = e^{−2iθ}, so g is the
hyperbolic rotation by angle 2θ (clockwise) about z₀.
(ii) With w = d/s the map becomes w ↦ λ − 1/w, λ = 1/s, with matrix N = [[λ, −1], [1, 0]]. N has eigenvalues e^{±iθ} and is
conjugate to the Euclidean rotation by θ in ℝ².
(iii) T_k > 0 iff (k+1)θ < π iff s < σ_k. The eigenvalues of T_k are 1 + 2s·cos(jπ/(k+1)); the smallest is
1 − 2s·cos(π/(k+1)). For s ≤ 1/2 every T_k is positive definite.
(iv) At s = σ_k, N^{k+1} = −I and no smaller power is ±I. So the pivot orbit d₀ = ∞, d₁ = 1, … reaches d_k = 0 for the first
time after k steps and returns to ∞ at step k+1.
(v) For s > 1/2 off resonance, the number of negative eigenvalues of T_k equals the number of negative pivots, which is
⌊(k+1)θ/π⌋. This is the rotation number: a Sturm/Maslov count.

*Proof.* (i) and (ii) are direct computations. (iii) holds because the eigenvalues of A(P_k) are 2cos(jπ/(k+1)) and
cos θ = 1/(2s). (iv) N is diagonalisable with eigenvalues e^{±iπ/(k+1)}, so N^{k+1} = −I, and e^{ijπ/(k+1)} ≠ ±1 for
0 < j < k+1. Also M = [[1, −s²], [1, 0]] is conjugate to sN = [[1, −s], [s, 0]] by diag(s, 1), and
(D_j, D_{j−1}) = M^j(1, 0). So D_j = s^j sin((j+1)θ)/sin θ, which first vanishes at j = k. (v) Sylvester's law of inertia applied to the LDLᵀ form, together with (ii). ∎

Checked: 7a (fixed point, modulus, derivative, symbolic in r = √(4s²−1)); 7b (N^q = −I exactly in ℚ(λ_q), q = 3…12);
6 (smallest positive root of D_k is σ_k, by exact divisibility and root isolation, k = 2…12); 8 (pivot orbits in exact
radicals: at 1/φ they are 1, 1/φ, 1/φ², 0; at 1/√3 they are 1, 2/3, 1/2, 1/3, 0); 9 (inertia formula at 4,800 grid points).

**The ladder** (q = k + 1):

| run length k | q | σ_k | minimal polynomial | meaning |
| :---: | :---: | ---: | :--- | :--- |
| 6 | 7 | 0.554958132087 = u₁ | s³ − 2s² − s + 1 | the ϑ point: the full 7-cycle and the longest window die together |
| 5 | 6 | 0.577350269190 = 1/√3 | 3s² − 1 | |
| 4 | 5 | 0.618033988750 = 1/φ | s² + s − 1 | the golden rung, = u₁(C₅) |
| 3 | 4 | 0.707106781187 = 1/√2 | 2s² − 1 | |
| 2 | 3 | 1 | s − 1 | adjacent pairs die: the code condition |

**Hecke (prior result, verified).** Hecke, *Über die Bestimmung Dirichletscher Reihen durch ihre Funktionalgleichung*,
Math. Ann. 112 (1936) 664–699, DOI 10.1007/bf01565437 (verified via OpenAlex). The theorem, as stated for example in
W. Ressler, *On binary quadratic forms and the Hecke groups*, Int. J. Number Theory (2009), DOI 10.1142/s1793042109002730,
arXiv math/9905157 (verified): with S_λ: τ ↦ τ + λ and T: τ ↦ −1/τ, the group G(λ) = ⟨S_λ, T⟩ is discrete iff
λ = 2cos(π/q) (q ≥ 3) or λ ≥ 2. In the discrete case U = S_λT satisfies T² = U^q = I.

Our normalised pivot map is w ↦ λ − 1/w = S_λT(w) with λ = 1/s. So the ladder points are exactly the s ∈ [u₁, 1] at which
⟨S_{1/s}, T⟩ is discrete (q = 7, …, 3). This is a reformulation: the order of U is what the PD threshold measures. I do not
claim that the rest of the Hecke group acts on m_n.

Coincidence remark (labelled, not used): by Takeuchi, *Arithmetic triangle groups*, J. Math. Soc. Japan 29 (1977),
DOI 10.2969/jmsj/02910091 (verified), the (2, q, ∞) groups are arithmetic only for q = 3, 4, 6. The two non-arithmetic rungs
in our window are q = 5 (1/φ) and q = 7 (u₁), and those are where structure was seen first. I attach no meaning to this.

**Proposition 3 (cycles, the "spatial" picture).** det(I + sA(C_n)) = tr(M^n) − 2(−s)^n = 2s^n(cos nθ − (−1)^n).
For n = 7 it equals (2s+1)(s³ − 2s² − s + 1)². Its real roots are −1/2 and −1/(2cos(2πj/7)) for j = 1, 2, 3, which are
−0.80194, 2.24698 and **0.554958 = u₁**. The value at 1/φ is (47√5 − 105)/2 = 0.047597 ≠ 0.

*Proof.* The determinant of a periodic Jacobi matrix is the trace of the transfer product minus the boundary term
2(−1)^n∏(off-diagonal). Here tr M^n = 2s^n T_n(1/(2s)). The factorisation follows from the eigenvalues
1 + 2s·cos(2πj/7). Checked for n = 3…12 (10a, 10b). ∎

So closing time into a loop (periodic boundary) resonates only at 7θ = π, that is at u₁. Open windows resonate at
(k+1)θ = π. The eigenvalues of W_s^{⊗n} are products of the C₇ eigenvalues, so **W is nonsingular at 1/φ for every n**.

**The 4-window and the Fibonacci denominator (precise reading).**
det T_4 = (1 − s − s²)(1 + s − s²) = f(s)·f(−s), where f(s) = 1 − s − s² = det(I − sF) and F = [[1, 1], [1, 0]] is the
golden-mean-shift transfer matrix. The reason: A(P_4) = Q(F ⊕ (−F))Qᵀ with an explicit orthogonal Q. The modes that are even
under the mirror 1 ↔ 4 carry F; the odd modes carry −F (check 11c). Hence I + sA(P_4) ≅ (I + sF) ⊕ (I − sF). The mode that
dies at 1/φ is the odd golden vector (1, −φ, φ, −1) (11d). det(I − sF) is the denominator of the resolvent
(I − sF)^{−1} = Σ_t s^t F^t, whose (1, 2) entry is Σ F_t s^t = s/(1 − s − s²) (11b).

So **T_4 > 0 iff s < 1/ρ(F) = 1/φ iff the golden-mean-shift generating function converges at s.** In general T_k > 0 iff
s < 1/ρ(A(P_k)), the radius of convergence of the generating function Σ_t s^t A(P_k)^t of walks confined to a time window of
length k. Walks of length t from an end of P_4 number F_{t+1} (11e).

Two "times" appear here: the position along the run, which drives the Möbius pivot dynamics, and the walk length t, which is
the generating-function variable s.

## 3. Task 2: the fibre run-length lemma (proved)

**Definition (run).** Fix a support S ⊆ ℤ₇ⁿ, a coordinate i, and values c for the other n−1 coordinates. The *fibre* is
X_{i,c} = {x_i : x ∈ S, x_{−i} = c} ⊆ ℤ₇. A *run* is a maximal set of cyclically consecutive symbols in X_{i,c}; its length
is its size. If X_{i,c} = ℤ₇ the fibre is *full*.

**Lemma 2.** Let s ≥ 0 and W = (I + sA(C₇))^{⊗n}. Let p be a local minimiser of f(p) = pᵀWp on the simplex, with support
S and m = f(p). Then W_SS p_S = m·1 and W_SS is positive semidefinite. If p is a strict local minimiser, W_SS is positive
definite. Conversely, if p is a KKT point (W_SS p_S = m1 and (Wp)_y ≥ m off S) with W_SS positive definite and every
outside slack positive, then p is a strict local minimiser. At a KKT point, λ_min(K_T) > 0 iff W_SS is positive definite,
and K_T and W_SS have the same number of negative eigenvalues.

*Proof.*
1. **First-order condition.** For i, j ∈ S, the direction e_i − e_j is feasible in both signs because p_S > 0. So
   (Wp)_i = (Wp)_j on S. Multiplying by p_i and summing gives the common value m.
2. **Expansion on the face.** Let T_S = {v : supp v ⊆ S, Σv = 0}. For v ∈ T_S and |t| small, p + tv ∈ Δ and
   f(p + tv) − f(p) = 2t·vᵀWp + t²·vᵀWv = 2t·m·Σv + t²·vᵀW_SS v = t²·vᵀW_SS v.
3. **Second-order condition.** A local minimiser therefore has vᵀW_SS v ≥ 0 on T_S. A strict one has vᵀW_SS v > 0 for
   v ≠ 0, using homogeneity.
4. **Extension to all of ℝ^S.** Write x = αp_S + v with α = 1ᵀx and v ∈ T_S. Since W_SS p_S = m1 and 1ᵀv = 0,
   xᵀW_SS x = α²m + vᵀW_SS v. Also m ≥ Σp_i² > 0, because W has nonnegative entries and unit diagonal. This gives PSD,
   respectively PD, on all of ℝ^S.
5. **Converse.** For q = p + v ∈ Δ near p, write v = v_S + v_T. Then
   f(q) − f(p) = 2Σ_{y∉S} v_y((Wp)_y − m) + vᵀWv ≥ 2δ|v_T|₁ + λ_min(W_SS)|v_S|² − C|v_T|·|v|, with δ the smallest outside
   slack. This is positive for small v ≠ 0.
6. **K_T.** The matrix M = D^{1/2}W_SS D^{1/2}/m (D = diag p_S) is congruent to W_SS/m. It has the eigenvector √p with
   eigenvalue 1, and K_T is M on √p^⊥. Sylvester's law of inertia gives the remaining statements. ∎

**Corollary 3 (fibre run-length bounds).** Let p be a strict local minimiser at s.
- Every run of length k in every fibre of S (2 ≤ k ≤ 6) satisfies s < σ_k.
- If s ≥ u₁, no fibre is full.
- Equivalently, for s ∈ [σ_k, σ_{k−1}) every run has length at most k − 1: at most 5 on [u₁, 1/√3), 4 on [1/√3, 1/φ),
  3 on [1/φ, 1/√2), 2 on [1/√2, 1), and 1 at s = 1.
- For a local, not necessarily strict, minimiser: s ≤ σ_k.

*Proof.* By the window identification, T_k (or I + sA(C₇) for a full fibre) is a principal submatrix of W_SS, so it is
positive definite. Proposition 2(iii) finishes the proof, together with λ_min(I + sA(C₇)) = 1 − 2s·cos(π/7). ∎

**Corollary 4 (s = 1).** A strict local minimiser at s = 1 is supported on an independent set of C₇^{⊠n}. Any two adjacent
support points give the singular principal block [[1, 1], [1, 1]]. So W_SS = I, p is uniform, and KKT holds iff the set is
maximal. The top of the ladder (q = 3) is the code condition, and Motzkin–Straus is the endpoint of the time picture.

**Line counts (immediate).** A fibre with runs of length at most r has at most min(7 − j, j·r) symbols if it has j runs. So
|S ∩ line| ≤ 5 for s ∈ (u₁, 1/√2), ≤ 4 for s ∈ [1/√2, 1), and ≤ 3 at s = 1. These are true but weak.

**Prior-art status of the lemma.** The PSD form for local minimisers and the P_k exclusion are **Stage 27 Prop 2.2**. The P₂
rung is Stage 26 Thm U21-1 (per prior_art §3). My first draft wrongly said the lemma was absent from the record; this is
corrected here. What this section adds is the strict ⇒ PD form, its converse, the K_T/W_SS inertia equality, the
full-fibre case at u₁, and Corollary 4. The mathematics is elementary second-order theory of quadratic programming.

## 4. Task 3: tests on every recorded minimiser that could be rebuilt (`temporal_runs.py`)

n = 1: all 127 supports were enumerated at 49 values of s in (u₁, 1]. Every strict local minimiser satisfies the lemma
(0 violations). The optimum is "4-run + singleton" below 1/φ, "2+1+1" from 1/φ to 1, and the independent 3-set at s = 1.
Above 1/φ the 4-run + 1 supports are still KKT points, but they are saddles. This is the n = 1 version of the n = 3 saddle
below.

n = 2 and n = 3 (exact PD means Bareiss on the integer matrix b^n·W_SS at s = a/b; slack is σ(longest run) − s):

| point | n | s | \|S\| | runs per direction, length:count | longest | slack | W_SS | m |
| :--- | :-: | :-: | --: | :--- | :-: | --: | :--- | --: |
| S21 branch | 2 | 0.556 | 21 | 1:9 2:3 3:2 (both directions) | 3 | +0.151 | PD (exact) | 0.090918 |
| S20 branch | 2 | 0.600 | 20 | 1:8 2:3 3:2 | 3 | +0.107 | PD (exact) | 0.093257 |
| S16 (after 1/φ) | 2 | 0.620–0.6575 | 16 | 1:10 2:3 | 2 | +0.38 | PD (exact) | 0.094122–0.095493 |
| best n = 2, 0.70–0.99 | 2 | 0.7–0.99 | 13 | 1:9 2:2 | 2 | +0.30 … +0.01 | PD (exact) | |
| p* (W6_B3) | 3 | 3/5 | 87 | 1:37 2:9 3:8 4:2 (each direction) | 4 | +0.018 | PD (exact) | 0.028437990688 |
| B (W5_C1) | 3 | 3/5 | 85 | 1:37 2:10 3:8 4:1 \| 1:39 2:11 3:8 \| 1:39 2:9 3:8 4:1 | 4 | +0.018 | PD (exact) | 0.028438620866 |
| N85 (W4_C1N3) | 3 | 3/5 | 83 | … 4:2 in each direction | 4 | +0.018 | PD (exact) | 0.028541224620 |
| W6 witness S62 (C1 < 0) | 3 | 3/5 | 62 | 1:48 2:7 \| 1:41 2:9 3:1 \| 1:46 2:8 | 3 | +0.107 | PD (exact) | 0.028736215630 |
| S65 | 3 | 3/5 | 65 | … 4:1 in direction 0 | 4 | +0.018 | PD (exact) | 0.028765472533 |
| 57-state C1 < 0 basin | 3 | 0.6175 | 57 | 1:45 2:6 \| 1:39 2:9 \| 1:45 2:6 | 2 | +0.38 | PD | 0.029144621968 |
| p*'s branch | 3 | 29/50, 57/100, 14/25 | 90, 97, 109 | 4:2 in each direction | 4 | +0.038 … +0.058 | PD (exact) | |
| p*'s branch | 3 | 0.6175, 0.6180 | 87 | as p* | 4 | +5.3e−4, +3.4e−5 | PD | λ_min(K_T) = 3.4e−5, 2.2e−6 |
| **63-state KKT point** | 3 | 0.6185, **34/55** | 63 | 1:37 2:9 4:2 (each direction) | **4** | **−4.7e−4, −1.5e−4** | **not PD: 6 negative pivots (exact)** | saddle |
| **S57g (descent from it)** | 3 | 0.6185, 34/55 | 57 | 1:37 2:10 (each direction) | 2 | +0.38 | PD (exact) | 0.028746939039 at 34/55 |

Every rebuilt C1 reproduces the recorded value (p* 0.395918, B 0.384427, N85 0.383558, S62 −0.002049, S65 0.019934, and
the branch 0.428, 0.491, 0.545). Count: 0 violations among 32 named points.

Observations:
- The records p*, B, N85 and S65 use the longest allowed window at 3/5, which is 4.
- The C1 < 0 witness S62 has no 4-run.
- Above 1/φ, the lowest branches at n = 1, 2, 3 all have longest run 2, although runs of 3 would still be allowed.
- **Correction to golden-convergents' 34/55 row:** that point is an exact KKT saddle with Morse index 6, one negative
  direction per golden 4-run, as Lemma 2 predicts. The strict minimiser there is S57g, with C1 = 0.283967668179 > 0
  (exact sign, `temporal_golden_exact.py`).

## 5. Task 4: where the lowest branches restructure

### 5.1 n = 1 (exact, `temporal_kinks.py`; the closed forms and the golden switch are prior: Stage 18 Thm 4B.1)

m₁ is:
- (1+2s)/7 on [0, u₁];
- (s²−s−1)/(s²+s−5) on [u₁, 1/φ];
- (s+1)/(2(s+2)) on [1/φ, 1].

Kinks: at u₁ the slope goes from 2/7 to 0.127155, and at 1/φ from (13−5√5)/16 = 0.113729 to (7−3√5)/4 = 0.072949. There is
no event at 1/√3 or 1/√2, because the optimum never contains a 5-run or a 3-run.

### 5.2 n = 2 (all events identified exactly, `temporal_kinks.py`)

The branch is the best of multistart plus warm continuation at every 5e−4 from u₁ to 0.9995. Each event was bisected and
identified by an exact determinant identity over ℚ[s].

| s* | type | \|S\| | exact | m′ left → right |
| --: | :--- | :--- | :--- | :--- |
| 0.563546175966717 | weight → 0 | 21 → 20 | root of 4s⁶−4s⁵+3s⁴−s³−5s²+s+1 (new) | 0.056449, no kink |
| **0.618033988749895** | four weights → 0 together | 20 → 16 | **s² + s − 1 (1/φ)** | 0.040387, no kink |
| 0.660992531890120 | W_SS singular (two 3-domino staircases) | 16 → 14 | root of s⁴−s³+s²+s−1 (new) | 0.031502 → 0.024789, kink |
| 0.671461541388585 | branch crossing | 14 → 13 | root of 4s³+4s²−3s−1, discriminant 1264, not cyclic (new) | 0.024152 → 0.015743, kink |

Nothing happens at 1/√3 or 1/√2, and nothing after 0.6715 up to 0.9995. The 13-state branch is Stage 18 and Stage 30's
9K₁ ⊔ (P₂⊠P₂), with 1/m₂ = 9 + 4/(1+s)²; that matches here to 1e−10.

Prior versus new: the first two rows are Stage 18 Thm 4B.2, which gives 0.5635461760 numerically and 1/φ exactly. Stage 30
lists the 14-state phase on "[0.665, 0.677]". New here are the degree-6 polynomial of row 1 and the exact algebraic rows 3
and 4. Row 4 corrects Stage 30's boundary 0.677 to 0.671462: at s = 0.673, 0.675 and 0.677 the 13-state value is already
the lower one (direct check).

**The pinwheel (exact, `temporal_pinwheel.py`).** S20 splits into three king components: two 6-cell 3-domino staircases
and the 8-cell pinwheel P = {(1,2), (2,2), (2,3), (2,4), (3,1), (3,2), (3,3), (4,3)}. P is a 2×2 block B with four arm tips,
invariant under (a, b) ↦ (b, 5−a). Its KKT entries are
z_B = (1 − s − s²)/((1+s)³(1−s)) and z_tip = 1 − s(1+s)·z_B.
So the block weight vanishes exactly when a tip's total coupling into the block, s (rook) + s² (diagonal), reaches 1.

The core-weight formula is Stage 18 Thm 4B.2's "K₄ core". The geometry seat's Prop 2.11 gives the same slack reading,
s + s² − 1. What is added here is the factorisation over the whole S20 KKT system and the n = 3 identification below.
In S20 exactly the four block weights carry the factor s² + s − 1 (13975/6138044 at 3/5, −531/77236 at 2/3). At 1/φ the
S20 and S16 KKT points coincide in ℚ(√5), with m = 5/71 + 3√5/284. S16 is a strict minimiser at 16/25 (exact). The time
reading is that 1/(1 − (s + s²)) = Σ F_{k+1} s^k counts compositions of a time interval into steps of length 1 and 2, and
its radius is 1/φ. This is golden with no 4-run present and no degeneracy, so no kink.

### 5.3 n = 3 (p*'s branch, `temporal_kinks_n3.py`; exact junctions in `temporal_golden_exact.py`, `temporal_junctions_exact.py`)

p*'s branch was followed both ways from 3/5. The continuation drops exactly the state whose weight reaches 0, or adds
exactly the state whose slack reaches 0. At degeneracies it descends along the soft direction, evaluated 1e−5 past the
event.

Upward, the branch equals the s-profiles best m₃ at every grid point from 0.5875 to 0.8000 (differences ≤ 3e−17). Its only
events on (3/5, 0.806) are three degeneracy kinks:

| s* | blocks that degenerate (exact) | \|S\| | rank of W_S(before) at s* | m′ left → right | C1 left → right |
| --: | :--- | :--- | :--- | :--- | :--- |
| **1/φ** | six golden 4-runs (2 per direction); also the 24 pinwheel-block weights → 0 | 87 → 57 | 81 of 87 | 0.015521 → 0.014212 | 0.3450 → 0.2839 |
| **α = 0.660992531890** | six 3-domino staircases (path with couplings s, s², s, s², s), det g(s)g(−s), g = 1−s−s²+s³−s⁴ | 57 → 51 | 51 of 57 | 0.011587 → 0.009694 | 0.2946 → 0.2394 |
| **1/√2** | six 2-domino staircases (path s, s², s), det = 1 − 2s² exactly ("disguised 3-run") | 51 → 45 | 45 of 51 | 0.008710 → 0.006137 | 0.2504 → 0.1488 |
| 0.806443932359 | crossing with the uniform 33-code value 1/33 | 45 → code | — | 0.005446 → 0 | |

At each junction the following hold exactly, in ℚ(√5), ℚ(α) and ℚ(√2) respectively:
- S_after ⊂ S_before.
- The nullity of W_{S_before} at s* is 6, one null vector per degenerate block.
- The KKT point of S_after at s* has all weights positive and every dropped state tight, so it lies in the minimiser
  family of the degenerate face and **m is continuous with a concave kink**.
- S_after contains no block that is singular at s*.

The values are m(1/φ) = (165 − 4√5)/5429 and m(1/√2) = (209 + 124√2)/12929.

At the golden junction p*'s branch converges, as s ↑ 1/φ, to a face point p₀ with 24 zero weights. Those are exactly the
2×2 blocks of p*'s six 8-cell pinwheel slices (exact: the S87 null space at 1/φ is spanned by the golden-run vectors, so
every KKT solution on S87 vanishes on these 24 states). p₀ differs from the S57g point only along the golden null
directions (residual 4.5e−10).

So **both golden mechanisms fire at the same s at n = 3**.

Downward from 3/5 to u₁ + 6e−4 there are 72 continuous weight and slack events and no degeneracy. That is expected,
because positive definiteness only gets easier as s decreases. The support grows from 87 to 122, the longest run stays 4,
and nothing happens at 1/√3. There are 8 small non-simple continuations (m jumps of 3e−9 to 1.9e−6) near u₁. Below about
0.58 this branch is not the lowest known: the s-profiles product p₁⊗p₂ at 0.5625 and a search point at 0.575 are lower by
5.5e−6 and 9.4e−7.

C1 along the followed branch (every 0.0025 from 0.5575 to 0.85) is positive everywhere: minimum 0.1489 at 0.7075, just
after the 1/√2 kink. C1 drops at each kink.

The other branch, tracked up from near u₁ (higher, m = 0.028637 at 0.6), also degenerates exactly at 1/φ (a 94-state point
with 4-runs). It also has a degeneracy at 0.754877666 = 1/ρ_plastic, the root of s³ + s² − 1, which is the 4-cell monotone
staircase threshold (coincidence noted, mechanism the same). That run is reported for completeness only. Its slack-event
continuations were not continuous, so its other "kinks" are not used.

### 5.4 Verdict on the predicted restructuring

The prediction "a branch with k-runs must restructure at or before σ_k" holds wherever it applies:
- at n = 1, 3 at 1/φ, with a kink exactly at σ_4;
- the 63-state saddle is the failure mode when the active set does not restructure.

The full list of structural events of the lowest branches, however, contains more numbers than the ladder:
- 2D windows give new algebraic thresholds (α at n = 2 and n = 3);
- the pinwheel gives a golden weight event without degeneracy;
- crossings give further numbers (0.671462; the code crossing 0.806444);
- the 1/√2 event at n = 3 is a mixed 2D window whose determinant equals T_3's.

Nothing happens at 1/√3 in any recorded branch.

### 5.5 The 57-state C1 < 0 basin

It ends at 1/φ through a vanishing outside slack at (5,4,4) (subproduct campaign). Its longest run is 2 and its binding 2D
threshold is 0.6932 (§7), so that endpoint is not a degeneracy of its own support. The geometry seat explains it (its
Lemma 2.7, the "boundary pin"): the golden vector of the 4-run (5,4,2)–(5,4,5), which uses the outside state (5,4,4), is
annihilated exactly by W on S57 ∪ {(5,4,4)}. That forces the slack of (5,4,4) to vanish at 1/φ. So it is the same
4-window resonance, acting across the support boundary.

## 6. Task 5: what the time-window picture does and does not imply

**Implies (proved).**
- The shape of every strict local minimiser of every m_n(s): fibres are unions of open time windows whose lengths shrink
  rung by rung (5, 4, 3, 2, 1) as s crosses 1/√3, 1/φ, 1/√2, 1.
- Every branch carrying a k-run restructures at or before σ_k.
- For s > u₁, no distribution with a full fibre is a local minimiser: I + sA(C₇) has a negative eigenvalue, so W_SS is not
  PSD (Lemma 2). This includes the uniform point, and any KKT point of this kind is a saddle.
- At s = 1 the ladder ends in Motzkin–Straus codes (Corollary 4).
- Each degeneracy is a concave kink of m_n along the branch (Danskin; all observed ones verified), hence a slowdown of the
  descent of F_n = m_n^{−1/n}. This is the mechanism behind the s-profiles observation that the drop from ϑ is front-loaded.

**Does not imply.**
- Any lower bound on m_n(s) or upper bound on F_∞(s). The constraints are satisfied by the n = 1 products and by every known
  record, so they restrict Argmin, not min.
- Whether F_∞ has a kink at 1/φ. F₁ and the lowest known F₃ do; the lowest known F₂ does not (its golden event is C¹).
- Θ < ϑ or Θ = ϑ.

**1/φ is not in C₇'s spectrum (proved, §2 Prop. 3).** The singular s-values of I + sA(C₇) are −1/2 and
−1/(2cos(2πj/7)), of which only u₁ lies in (0, 1]. det at 1/φ = (47√5 − 105)/2 ≠ 0, and every W_s^{⊗n} is nonsingular there.

The golden pin needs the time window for this reason. The periodic ("spatial") spectrum is quantised by 2πj/7 and resonates
only when 7θ = π. Cutting the cycle into an open window changes the quantisation to jπ/(k+1). For k = 4 that is π/5, the
golden angle of the regular pentagon. Above u₁ the minimisers must make these cuts, because no full fibre is allowed. In
the second mechanism the "time" is the step length 1 or 2 of a composition, which is Fibonacci.

This bears out the user's remark that "the temporal dimension may be needed to get to that 1/φ pin". The pin cannot be
seen in the eigenvalues of W, for any n. It is seen only in open windows of the supports.

**Why the ladder "starts at C₇".** The longest window of C₇ has 6 symbols, and its resonance 7θ = π coincides with the full
cycle's antiperiodic resonance. So u₁ is both the ϑ-point and σ₆. In general u₁(C_N) = σ_{N−1} (checked for N = 5, 7, 9, 11).
In particular **1/φ = σ₄ = u₁(C₅)**: at the golden rung, the 4-windows of C₇ die exactly where the whole of C₅ reaches its own
ϑ-point. For C₅, Θ = ϑ and F_∞^{C₅} is flat on [1/φ, 1].

Speculation, labelled as such: whether F_∞^{C₇} near 1/φ feels this C₅ structure is an open question. Nothing here
supports or refutes it.

## 7. Task 6: one dimension up (`temporal_shapes2d.py`)

**Exact thresholds of all shapes with at most 6 cells.**
- The enumeration gives 648 free polyplets: 1, 2, 5, 22, 94, 524 by size, matching OEIS A030222.
- They have 89 distinct thresholds below 1:
  - **4 ladder values** (u₁, 1/√3, 1/φ, 1/√2);
  - **9 square roots of ladder values**. These come from diagonal windows I + s²A(P_k), and from mixed rook/diagonal paths
    whose determinant happens to be a ladder minimal polynomial in s². Example: a 6-cell zigzag with couplings
    (s, s², s², s², s²) has det = −m_{σ₁₀}(s²).
  - **76 new algebraic numbers**, with minimal-polynomial degrees 3 (3 of them), 4 (7), 5 (3), 6 (16), 8 (29), 10 (12)
    and 12 (6).
- By interval: 1 in (u₁, 1/√3), namely 0.571522 (a 5-run plus a diagonal extension); 8 in [1/√3, 1/φ) (0.591229, 0.595089,
  0.597408, 0.600919, 0.602935, 0.603881, 0.605000 = √((√3−1)/2) for a 4-run plus a diagonal extension, 0.613665); 64 in
  [1/φ, 1/√2); 3 in [1/√2, 1).

So 2D shapes interleave the ladder densely, mostly between 1/φ and 1/√2. They are not Hecke values. Some are simple
radicals:
- √(√2 − 1) = 0.643594 for the pinwheel (det (s−1)⁴(s+1)⁴(s⁴+2s²−1)²);
- √((√3−1)/2);
- 5^{−1/4} = 0.668740 for the diagonal X of arm 2;
- 0.754878 = 1/ρ_plastic for the 4-cell monotone staircase (coincidence noted).

**Families (exact).**
- Rectangle a×b: min(σ_a, σ_b), the product rule.
- L-shapes, T-shapes and plus shapes: the σ of their longest straight line. A perpendicular attachment never lowers a
  threshold.
- Diagonal windows: √σ_k, and the full torus diagonal gives √u₁ = 0.744955.
- Monotone staircases of 4, 5, 6, 7, 8, 9 cells: 0.754878, 1/√2, 1/√2, 0.669292, 0.659225, 0.655866.

The rule behind all of these: a 2D chain is a time window with **non-autonomous** steps. A rook step is the elliptic Möbius
step with coupling s. A diagonal step has coupling s², and it is hyperbolic for s < 1/√2 because s² < 1/2 there.

**Slices of the recorded points** (king components of all 2D slices; binding = smallest threshold):

| point | s | binding threshold | next thresholds |
| :--- | :-: | :--- | :--- |
| p*, p*'s branch 0.58–0.618 | 3/5 | 1/φ (6 golden 4-run components) | √(√2−1) = 0.643594 (6 pinwheels), α = 0.660993 (6), 1/√2 (18) |
| B, N85 | 3/5 | 1/φ | 0.643594, 0.660993, 1/√2 (N85 also 0.655866) |
| S65 | 3/5 | 1/φ (two components) | 0.639049, 1/√2 |
| p*'s branch at 14/25 | 0.56 | 0.569385, a new number of degree 28 | 0.571638, 0.574002, … |
| W6 witness S62 | 3/5 | 0.667115 (root of s⁶ − s⁴ − 2s² + 1) | 0.693205, 1/√2 |
| 57-state C1 < 0 basin | 0.6175 | 0.693205 | 1/√2 |
| 63-state saddle | 0.6185 | 1/φ < s (hence the saddle) | 0.660993 |
| S57g | 0.6185 | α = 0.660993 (six 3-domino staircases) | 1 |
| n = 2 S20 | 3/5 | 0.643594 (pinwheel) | α (two 3-domino staircases) |

At 3/5, p*'s nearest 2D threshold is 1/φ (distance 0.018034). No 2D shape in p* has a threshold in (3/5, 1/φ), which it must
not, since W_SS stays positive definite up to 1/φ. Every binding threshold above was later met by the followed branches
(§5).

**The block-Riccati ("matrix Möbius") recursion along one coordinate.**
- With Z₁ = B₁ and Z_{t+1} = B_{t+1} − C_tᵀZ_t^{−1}C_t, Haynsworth inertia additivity In(W_SS) = Σ_t In(Z_t) holds on
  5,176 (shape, s) pairs. So the Morse index of a 2D shape is a sum of block Maslov-type counts along the time direction.
- For constant-row shapes R × [k] the block transfer matrix [[BC^{−1}, −Cᵀ], [C^{−1}, 0]] is symplectic (MᵀJM = J). It acts on
  symmetric matrices by Z ↦ (PZ + Q)(RZ)^{−1}, the linear-fractional action of Sp(2r, ℝ) on the Siegel half-space.
- For products R × P_k the block pivots are exactly d_t·T_R, with d_t the scalar Möbius pivots.

Haynsworth, *Determination of the inertia of a partitioned Hermitian matrix*, Linear Algebra Appl. 1 (1968),
DOI 10.1016/0024-3795(68)90050-5 (verified).

## 8. Claims for verification

Statuses: proved (complete proof in this file), computer-assisted (exact arithmetic), numerical, prior-result,
speculation. Calibration quartet: not applicable. None of these is an upper bound or a capacity functional; they are
structural statements about the minimisers of the s-interpolation.

| id | statement | status | evidence |
| :--- | :--- | :--- | :--- |
| TMP-1 | Prop. 1: D_k recurrence; D_k = s^kU_k(1/(2s)) = s^k sin((k+1)θ)/sin θ; D_k = I(P_{k−1}; −s²) = matching sum; pivots d_{j+1} = 1 − s²/d_j; transfer M | proved, plus computer-assisted for k ≤ 12 | §2; `checks/temporal_paths_sympy.py` (1a–5b) |
| TMP-2 | Prop. 2: elliptic rotation by 2θ about s·e^{iθ}; T_k > 0 iff s < σ_k; N^{k+1} = −I at σ_k; inertia = ⌊(k+1)θ/π⌋ | proved, plus computer-assisted | §2; checks 6–9 |
| TMP-3 | Normalised pivot map = Hecke's S_λT, λ = 1/s; ⟨S_λ, T⟩ is discrete iff λ = 2cos(π/q) or λ ≥ 2, so the ladder = discreteness points | prior-result (Hecke 1936; Ressler 2009) plus a proved identification | §2; check 7b |
| TMP-4 | Prop. 3: det(I+sA(C_n)) = tr Mⁿ − 2(−s)ⁿ; det(I+sA(C₇)) = (2s+1)(s³−2s²−s+1)²; nonzero at 1/φ; W_s^{⊗n} nonsingular at 1/φ for all n | proved, plus computer-assisted | §2; checks 10a, 10b |
| TMP-5 | det T_4 = f(s)f(−s) with f = det(I−sF); A(P_4) = Q(F ⊕ −F)Qᵀ; dying mode = odd golden vector; T_k > 0 iff s < 1/ρ(A(P_k)) | proved, plus computer-assisted | §2; checks 11a–11e |
| TMP-6 | Lemma 2: local minimiser ⇒ W_SS PSD (**prior: Stage 27 Prop 2.2**); strict ⇒ PD; converse under strict complementarity; λ_min(K_T) > 0 iff W_SS PD, with the same inertia | proved here (the PSD part is a prior result) | §3 |
| TMP-7 | Corollaries 3–4: runs of strict local minimisers satisfy s < σ_k (**P_k exclusion prior: Stage 27 Prop 2.2**); no full fibre for s ≥ u₁; at s = 1 the support is an independent set (P₂ rung: Stage 26 Thm U21-1) | proved here; partly prior-result | §3 |
| TMP-8 | 0 lemma violations among all n = 1 strict minima and 32 named n = 2, 3 strict minimisers | computer-assisted (PD exact where s is rational) | `checks/temporal_runs.py`, `.out.txt` |
| TMP-9 | The 63-state KKT point at 34/55 (and 0.6185) is a saddle: W_SS has exactly 6 negative pivots, one per golden 4-run | computer-assisted (exact Bareiss) | `temporal_runs.out.txt` |
| TMP-10 | At 34/55 the strict minimiser on p*'s continued branch is S57g ⊂ S87 (57 states, longest run 2): exact KKT, W_SS PD, slacks > 0, m = 0.028746939039, C1 = 0.283967668179 > 0 | computer-assisted (exact) | `checks/temporal_golden_exact.py` |
| TMP-11 | At s = 1/φ the S57g KKT point lies on p*'s face family (all 30 dropped states tight, 6 extra tight states, no negative slack); m(1/φ) = (165−4√5)/5429; the 24 non-golden dropped states are exactly the 2×2 blocks of p*'s six 8-cell pinwheel slices | computer-assisted (ℚ(√5)); the pinwheel identification is exact combinatorics | `temporal_golden_exact.py`, `temporal_pinwheel.py` |
| TMP-12 | Pinwheel: z_B = (1−s−s²)/((1+s)³(1−s)) (**prior: Stage 18 Thm 4B.2 K₄ core**; slack reading also geometry Prop 2.11); in S20 exactly the four block weights carry s²+s−1; the S20 and S16 points coincide at 1/φ; the n = 2 branch is C¹ there | computer-assisted (exact); formula prior | `checks/temporal_pinwheel.py` |
| TMP-13 | n = 2 lowest-branch events on (u₁, 1): 0.563546175967 (root of 4s⁶−4s⁵+3s⁴−s³−5s²+s+1; the location is prior, Stage 18 0.5635461760), 1/φ (prior, Stage 18), 0.660992531890 (root of s⁴−s³+s²+s−1, pin, kink; refines Stage 30's ≈0.665), 0.671461541389 (root of 4s³+4s²−3s−1, crossing, kink; corrects Stage 30's 0.677); none at 1/√3 or 1/√2 | computer-assisted (exact polynomials); "lowest" is numerical (multistart) | `checks/temporal_kinks.py`, `.out.txt`, `.json` |
| TMP-14 | n = 1: kinks of m₁ on (u₁, 1] only at 1/φ, slopes (13−5√5)/16 vs (7−3√5)/4 | prior-result (Stage 18 Thm 4B.1) plus exact slopes here | `temporal_kinks.out.txt` |
| TMP-15 | p*'s branch equals the s-profiles best m₃ on [0.5875, 0.8] and has exactly three degeneracy kinks on (3/5, 0.806): 1/φ, α, 1/√2; it meets m = 1/33 at 0.806443932359 | numerical (event locations to ~1e−12); junctions exact (TMP-16) | `checks/temporal_kinks_n3.py`, `.out.txt`, `.json` |
| TMP-16 | At s* ∈ {1/φ, α, 1/√2}: S_after ⊂ S_before, nullity 6 = number of degenerate blocks, the S_after KKT point lies on the degenerate face (m continuous); blocks are golden 4-runs, 3-domino staircases, and 2-domino staircases with det 1−2s²; m(1/√2) = (209+124√2)/12929 | computer-assisted (ℚ(√5), ℚ(α), ℚ(√2)) | `checks/temporal_junctions_exact.py`, `.out.txt` |
| TMP-17 | C1 > 0 along p*'s followed branch on [0.5575, 0.85] (min 0.1489 at 0.7075), decreasing at each kink | numerical | `temporal_kinks_n3.json` (C1_track) |
| TMP-18 | 2D shapes with ≤ 6 cells: 89 distinct thresholds < 1 (4 ladder, 9 √ladder, 76 new of degree 3–12; 9 new in (u₁, 1/φ)); family rules (rectangle min; L/T/plus = longest line; diagonal √σ_k) | computer-assisted (exact polynomials; the classes are exact comparisons of minimal polynomials) | `checks/temporal_shapes2d.py`, `.out.txt`, `.json` |
| TMP-19 | Binding slice thresholds of the recorded points (table §7); p* has none in (3/5, 1/φ) | computer-assisted (exact factor for ≤ 24-cell components; bisection otherwise) | `temporal_shapes2d.out.txt` Part C |
| TMP-20 | Block Riccati: Haynsworth additivity on 5,176 cases; symplectic block transfer for R×[k]; product pivots d_t·T_R | numerical (symplecticity is also a two-line algebraic identity, §7) | `temporal_shapes2d.out.txt` Part D |
| TMP-21 | 1/φ = σ₄ = u₁(C₅); u₁(C_N) = σ_{N−1} for N = 5, 7, 9, 11 | proved (eigenvalues), plus computer-assisted | check 12a, 12b |
| TMP-22 | The time-window picture gives no bound on m_n or F_∞ and cannot by itself decide Θ vs ϑ | proved (the constraints hold for products and all records; they restrict Argmin only) | §6 |
| TMP-23 | Coincidences: q = 5, 7 are the non-arithmetic Hecke rungs (Takeuchi); the 4-cell staircase threshold is 1/ρ_plastic; a 6-cell zigzag has threshold √σ₁₀ | prior-result plus coincidence (no mechanism claimed) | §2, §7 |
| TMP-24 | Whether F_∞(C₇) feels C₅'s ϑ-point at 1/φ | speculation | §6 |
| TMP-25 | The n = 3 pins at 1/√2 and α are even 2D chains: (s, s², s) with null vector (−1, √2, −√2, 1), and (s, s², s, s², s); both null vectors have sum exactly 0. So 1/√2, an odd axis threshold that cannot pin (geometry Thm 2.9), is a pin for n ≥ 3 through a 2D window | computer-assisted (exact, ℚ(√2), ℚ(α), ℚ(√5)) | `checks/temporal_junctions_exact.py` part f, `.out.txt` (null vectors and exact zero sums; nullity 6 at each junction) |

## 9. Open questions and suggested next steps

1. **Kinks of F_∞.**
   - F₁ and the lowest known F₃ have concave kinks at 1/φ; the lowest known F₂ does not (C¹ pinwheel event).
   - At n = 4 the product p₂⊗p₂ is the record at 3/5. Its golden events: p₂ has no 4-run, but it has a pinwheel. So the
     n = 4 record should pass 1/φ C¹ as well, unless the record changes.
   - Does every n ≥ 3 record carry golden 4-runs?
2. **Answered by the geometry seat (Lemma 2.7):** the 57-state basin's golden slack at (5,4,4) is a boundary pin of a
   golden 4-run. Still open: whether p*'s 24 pinwheel weights at n = 3 vanish by the exact n = 2 identity. Their
   neighbourhoods differ (geometry Prop 2.11 lists the couplings s + s², s + 2s² and s + s² + s³). Here it is shown exactly
   only that every KKT solution on S87 at 1/φ vanishes on them (TMP-11).
3. **The 2D dictionary.**
   - Classify which 2D chains (sequences of rook and diagonal steps) give Hecke values exactly. The 2-domino staircase
     (s, s², s) is a disguised 3-run. Which other "disguised windows" exist?
   - The 3D analogue: blocks that are not contained in any 2D slice. None appeared at the three n = 3 junctions.
4. **C1 along the n = 3 record past 3/5.** C1 is positive (min 0.149) but drops at each kink. The largest drop is at 1/√2
   (0.250 → 0.149). The F6 window [u₁, 3/5] contains no degeneracy of p*'s branch. On [0.563, 3/5] its events are
   continuous weight and slack events, so C1 is continuous there. In [u₁ + 6e−4, 0.563] there are 8 small non-simple
   continuations, where C1 moves by up to 0.02. In the window the lowest known points below about 0.58 are not on this branch.
5. **Exact identification at n = 3** of the 72 downward events. They are weight and slack events, but the supports are too
   large for symbolic determinants; identifying their polynomials would need modular or CRT reconstruction (as in the
   repository's T-09 certificate).

## 10. Literature (all checked against OpenAlex or arXiv by the reference-lookup tool)

- E. Hecke, Math. Ann. 112 (1936) 664–699, DOI 10.1007/bf01565437.
- W. Ressler, *On binary quadratic forms and the Hecke groups*, Int. J. Number Theory (2009), DOI 10.1142/s1793042109002730,
  arXiv math/9905157 (statement of Hecke's theorem; U = S_λT, T² = U^q = I).
- K. Takeuchi, *Arithmetic triangle groups*, J. Math. Soc. Japan 29 (1977), DOI 10.2969/jmsj/02910091.
- C. D. Godsil, I. Gutman, *On the theory of the matching polynomial*, J. Graph Theory 5 (1981), DOI 10.1002/jgt.3190050203.
- O. J. Heilmann, E. H. Lieb, *Theory of monomer-dimer systems*, Comm. Math. Phys. (1972), DOI 10.1007/bf01877590.
- J. B. Shearer, *On a problem of Spencer*, Combinatorica (1985), DOI 10.1007/bf02579368. A. D. Scott, A. D. Sokal, *The
  repulsive lattice gas, the independent-set polynomial, and the Lovász local lemma*, J. Stat. Phys. (2005),
  DOI 10.1007/s10955-004-2055-4. Context only: the hard-core model on the infinite path has its closest zero at fugacity
  −1/4, that is s = 1/2, where the pivot map turns from hyperbolic to elliptic. Not used in any proof.
- E. V. Haynsworth, Linear Algebra Appl. 1 (1968), DOI 10.1016/0024-3795(68)90050-5.
