# Seat GEOMETRY: Euclidean, pseudo-Euclidean and Riemannian readings of the s-interpolation

Campaign `research/08_open_exploration/2026-12-18_complex-riemannian-lens/`, 2026-12-18.
**Corridor unchanged:** 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. Nothing here proves Θ < ϑ or Θ = ϑ.

Scripts, each run as `PYTHONDONTWRITEBYTECODE=1 python -B -W error <script>`, CPU only, with `.json` and `.out.txt` outputs beside them:

| Script | Content |
| :--- | :--- |
| `checks/geometry_signature.py` | Item 1: inertia of I + sA (exact), tensor-power counts |
| `checks/geometry_onr.py` | Items 1–2: explicit representations, handle values, hull SDP (CLARABEL and SCS), no R³ representation, α(C₇²) = 10 |
| `checks/geometry_spacelike.py` | Item 2: space-like support theorem and its consequences (n = 1, 2, 3; C₉, C₁₁) |
| `checks/geometry_fisher_rao.py` | Item 3: Fisher–Rao Hessian, response formulas, Segre points, multiplicativity |
| `checks/geometry_transfer.py` | Item 4: transfer matrices, ladder, {p,3} test, (2,3,7) test |
| `checks/geometry_polyplet_pins.py` | Prop 2.14: exact zero-sum test for two 2-D shapes, Q(r) arithmetic |
| `verify/geometry_verify_independent.py` | Independent verifier; shares no code with the checks (numpy, scipy and a hand-written Q(√5) class only); V1–V6 all pass |

Notation: A is the adjacency matrix of C₇, W_s = I + sA, W = W_s^{⊗n}, m_n(s) = min over the simplex Δ of pᵀWp, u₁ = 1/(2cos(π/7)), u₂ = 1/(2cos(3π/7)). At a KKT point p with support S, W_SS p_S = m·1. K_T is the operator whose smallest eigenvalue is `lam_min` in `../2026-12-18_golden-convergents/checks/golden_n3.py`, that is, √p W_SS √p / m restricted to the orthogonal complement of √p. The run threshold for the k-vertex path is s_k = 1/(2cos(π/(k+1))), and for s > 1/2, θ(s) = arccos(1/(2s)).

---

## 0. Bottom line

1. **Euclidean geometry ends at the ϑ point.** For s ≤ u₁ the seven letters are unit vectors in Euclidean space, and m_n(s) is the squared distance from the origin to their convex hull (Lovász). Past u₁ the letters live in R^{5,2}. The two time-like directions form one complex line, the Fourier mode χ₃ (frequency 3, the heptagon frequency). On C₇^{⊠n} there are (7ⁿ − 3ⁿ)/2 time-like directions on all of (u₁, 1]. This count was already known at s = 1 (S30-3C.2).
2. **Space-like support.** A local minimiser only uses states whose Gram block is Euclidean: W_SS ⪰ 0. This is a prior result, Stage 27 Prop 2.2, which also gives the path-exclusion consequence.
   - **Sharpened here (new).** At every KKT point, saddles included, inertia(W_SS) = (1,0,0) + inertia(K_T), and 𝟙 ⊥ ker W_SS.
   - **Run lengths, read in time.** Along any coordinate line the support's runs have length at most ⌊π/θ(s)⌋ − 1. Here θ(s) is the rotation angle of the 2×2 transfer matrix, so the bound counts how many transfer steps a run can take before its rotation passes a half-turn. This makes the "temporal" reading precise.
3. **New theorem (pins).** When a configuration's Gram matrix crosses the light cone, its null vector must have zero coordinate sum to be compatible with the KKT conditions.
   - For axis-parallel runs the sum is zero exactly when the run length is even. So runs can only pin a minimiser branch, that is, make it degenerate in place, at the even-run thresholds.
   - Those thresholds are the ϑ points of the smaller odd cycles: u₁(C₃) = 1, u₁(C₅) = 1/φ, u₁(C₇) = u₁.
   - **1/φ is the unique interior run-pin of C₇'s interpolation, and it is the Lovász point of C₅.** The golden vector (1, −φ, φ, −1) is C₅'s own Lovász null mode on C₅ minus a vertex. The odd thresholds 1/√3 and 1/√2 cannot be pins.
   - For n ≥ 2, two-dimensional shapes have their own thresholds and pin only when their null vector has zero sum. Example: the n = 2 event at 0.660993 found by the temporal and complex seats is a zero-sum pin of a 5-cell shape (exact, Prop 2.14).
4. **Tests of the pin theorem.**
   - C₉ and C₁₁ at n = 1: every change of the optimal support happens exactly at these values (to 4e-12), and never at the odd thresholds.
   - n = 2: the lowest branch S20 ends exactly at 1/φ. Four exact weights carry the factor s² + s − 1, through the pinwheel identity s + s² = 1.
   - n = 3: p* loses exactly 6 Gram directions at 1/φ, and six 2×2 squares of weight vanish there.
   - **Correction to `../2026-12-18_golden-convergents/`:** above 1/φ the 63-state continuation of p* is a saddle of index exactly 6. The C1 = 0.345061 reported at 34/55 is a saddle value. The true local minimum there has 57 states and exact C1 = 0.283967668 > 0. It lies 3.17e-4 below the product line, so the below-product C1 conjecture survives.
5. **Fisher–Rao.** The Riemannian Hessian at a KKT point is exactly 2m·K_T ⊕ diag(slacks). So the `lam_min` convention is intrinsic, and C1 is Φ with the inverse Fisher–Rao Hessian replaced by its first-order Neumann approximation.
6. **Products.** In the Euclidean regime m is exactly multiplicative, so a non-product minimiser needs an indefinite factor (s > u₁). The analogy with entangled-input superadditivity in quantum information (Hastings 2009) is only an analogy.
7. **Curvature trichotomy {5,3}/{6,3}/{7,3}: a coincidence.** The map s ↦ p(s) = π/θ(s) turns "hyperbolic versus spherical" into "s < 1/√3 versus s > 1/√3", which is a tautology.
   - C₈ and C₁₀ are hyperbolic but perfect.
   - C₅ is solved because it is self-complementary.
   - No (2,3,7) triangle-group configuration appears.
8. **Bearing on Θ vs ϑ: none directly.** Every quantitative use of the time-like cone falls into sealed families: inertia/rank (S26-A1(b), S30-3C.2) and signature plus handle (Step 19 Thm B2.5, M29-B2). What is new is structural. It shows where minimisers can live, and why 1/φ is the only run-pin between u₁ and 1. Two-dimensional shapes add pins for n ≥ 2 (0.660993 at n = 2), none of them inside the F6 window on the record branches.

---

## 1. Prior art and how this seat relates to it (history check, never a stop sign)

Queries run through `scripts/archive_search.py`: indefinite signature Gram pseudo-Euclidean; non-PSD indefinite quadratic; Fisher-Rao Riemannian sphere sqrt(p); orthonormal representation umbrella handle; inertia bound negative eigenvalues; Segre embedding product state entanglement minimiser; Hastings superadditivity minimum output entropy; hyperbolic tiling heptagon Klein quartic; transfer matrix Chebyshev path rotation angle; Minkowski fan timelike handle Lorentzian; coupling-constant integral m_n(s); support principal submatrix PSD local minimiser; path threshold 1/(2cos(π/(k+1))); uniform point saddle u1 symmetry breaking.

| Prior item (path) | What it established | Hidden assumption that failed | Relation to this seat |
| :--- | :--- | :--- | :--- |
| S30-3C.2, `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md` §4.2 | I + A(C₇) has signature (5,2,0); tensor powers have (7ⁿ ± 3ⁿ)/2 positive/negative eigenvalues; the inertia rate is 7 | inertia bounds grow like rankⁿ | Thm 1.3 gives the same count for every s ∈ (u₁, u₂); Cor 2.4 shows the support theorem's quantitative content is this sealed bound |
| S26-A1(b), `research/05_exact_theta_stages/stage26_theta_c7/synth/CYCLE1_AUDIT_SYNTHESIS.md` §2.3 | signature mixing: M₋⊗M₋ contributes to the positive part, so any ⊗-submultiplicative weight on the negative part collapses to the Schatten norm ‖M‖ or to rank | treating time-like parts as a separate resource | Explains why no lower bound on m_n(s) comes from the negative eigenspace (§3, last paragraph) |
| Step 19 Seat B, Thms B1, B1′, B2.5, `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_branchB.md` | a time-like handle turns S₂₇'s ϑ certificate into G₂₇'s Haemers matrix; C₇ has two non-adjacency classes, so the flip fails; boost lemma: every sound ⊠-submultiplicative "signature + handle" cost is ≥ min(Euclidean value, real minrank) ≥ ϑ on C₇ | angles and a time-like direction cannot coexist, because boosts erase the handle overlap | Remark 1.6: the R^{5,2} letters for s > u₁ are exactly a signed representation in B2.5's sense, so they give no upper bound |
| M29-B2, `research/01_spectral_and_upper_atlas/c7_new_math/cycle29/banach/cycle29_banach.md` §2 | Krein (p,q) representations: boost collapse; π₊(C₇) = 3 via I + 2.25A of signature (3,4); the tensor sign flip breaks submultiplicativity | same | Our s > u₂ regime has signature (3,4) (Thm 1.1) |
| gen4 Thm S7, `research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/spectrum/gen4_proposal.md` §2 | super-Lovász kernels M_U(t) with t > c₁ = u₁ that stay PSD on sparse U; critical exponent t*(U) | needs a fixed U; t*(whole grid) = u₁ | Thm 2.3: the support of a minimiser at s automatically has t*(S) ≥ s, and F_n(s)ⁿ is a maximum over such S (Cor 2.5) |
| gen17 W17-P1, `research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/redteam/gen17_final_verdict.md` | no non-PSD Schatten fitting matrix ψ_p beats 3.874 > 3.5 on C₇ | fitting-matrix spectral sums are rank-like | not used; same family as Cor 2.4 |
| D2-NONPSD-QV, `research/02_discovery_stages/stage22/cycle2/wedge_d_c2.md` §4 | single-graph non-PSD bound α(C_n) ≤ n/(4 − 2cos(π/n)) < ϑ(C_n) | not ⊠-submultiplicative | different object; nothing here tensorises either |
| FS-2, `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-analysis-dynamics.md` | the Prékopa–Leindler lift needs joint convexity of (p,s) ↦ pᵀWp; refuted at n = 1; suggested reviving it in Fisher–Rao or Hellinger coordinates | joint convexity | Prop 2.13 closes the revival in every coordinate system (topological obstruction) |
| `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_twistor/RIEMANNIAN_GRID.md` | the tensor representation at a = u₁ uniquely maximises the minimum confusable inner product; any PSD unit Gram with zero non-edges has average fully-diagonal entry ≤ u₁ⁿ | angular margin is not cardinality | "Euclidean geometry ends at u₁" holds even for non-product Grams |
| Stage 35 H3, `research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/00_ADVERSARIAL_DIRECTION_AUDIT.md` §2.3 | the C̄₇ umbrella in R³ with step π − π/7; ϑ(C̄₇) = 1 + 1/cos(π/7) | a 2-point object is ϑ | Thm 1.4: ϑ(C̄₇) = 1 + 2u₁ |
| W4_C1N3 §0.5 and §3, `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4/W4_C1N3.md` | bordered C1 pencil; Φ − C1 = D_res ≥ 0 from K⁻¹ ⪰ 2I − K | no positivity proof for C1 | Prop 3.2 gives the Fisher–Rao reading of C1 |
| 2026-12-18 golden-convergents, subproduct-c1-conjecture, s-profiles, m3-low-branch-search | the golden events at 1/φ; p*'s rank 81/87 at 1/φ; the 57-state basin's zero slack at (5,4,4) | n/a | All explained by Thms 2.6–2.10; one table row corrected (Thm 2.10) |
| **Stage 27 Prop 2.2** (`research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md` L172–177, found via this campaign's `seats/prior_art.md` §3; it also states the (7ⁿ − 3ⁿ)/2 count) | at a local minimiser, the second-order condition plus W_SS p = m𝟙 gives W_SS ⪰ 0; past 1/(2cos(π/(k+1))) no axis path P_k fits in the support | local, one fiber at a time; independent sets have W_II = I, so there is no bound on F_∞ | **Thm 2.3(c) and Cor 2.5 are this prior result.** New here: the inertia identity at every KKT point, 𝟙 ⊥ ker, the zero-sum parity, the pin and boundary-pin lemmas, and the transfer/time reading |
| Stage 15 Candidate B2, `research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md` §2 (via `seats/prior_art.md` §5) | hyperbolic (2,3,7) and de Sitter heptagonal representations; the dS² heptagonal Gram is the Galois conjugate of Lovász's; loses Lorentzian signature under ⊗ | killed | §5: our negative (2,3,7) test on the transfer matrices is a different object; this is the prior kill of the representation-side version |
| Stage 29 White Space 7 and W1-GAME-03 (via `seats/prior_art.md` §5) | Fisher–Rao and replicator geometry, and Morse-index counting, named but never built; C1 read as an ESS second variation | never run | Thm 3.1 builds the Fisher–Rao Hessian and the Morse index formula, used in Thm 2.10 (index 6); Prop 3.2 reads C1 as a Neumann truncation of the inverse Hessian |

---

## 2. Item 1: the Gram picture, signatures, orthonormal representations

**Theorem 1.1 (signature of W_s(C₇)) [proved; exact checks].**
- **Eigenvalues.** The eigenvalues are λ_k(s) = 1 + 2s·cos(2πk/7), k ∈ Z₇, by circulant diagonalisation.
- **Zeros.** They vanish at four values:
  - s = −1/(2cos(2π/7)) = −0.80194 (k = ±1);
  - s = −1/2 (k = 0);
  - u₁ = 0.55496 (k = ±3);
  - u₂ = 2.24698 (k = ±2).
  The values u₁, u₂ and −0.80194 are the three roots of u³ − 2u² − u + 1.
- **Inertia (n₊, n₋, n₀) on each range:**

  | s | inertia |
  | :--- | :--- |
  | s < −0.802 | (4,3,0) |
  | (−0.802, −1/2) | (6,1,0) |
  | s = −1/2 | (6,0,1), the affine Ã₆ null vector 𝟙 |
  | (−1/2, u₁) | (7,0,0), positive definite |
  | s = u₁ | (5,0,2), PSD of rank 5 |
  | (u₁, u₂) | (5,2,0) |
  | s = u₂ | (3,2,2) |
  | s > u₂ | (3,4,0) |

- **Check.** At a rational point of every interval, by exact real-root isolation of the characteristic polynomial (the closed form is not used). Exact ranks at u₁ and u₂ in Q(cos 2π/7) are 5 and 5 (`geometry_signature.py`).

**Theorem 1.2 (C₅) [proved; exact checks].**
- **Eigenvalues.** λ₀ = 1 + 2s, λ_{±1} = 1 + s/φ, λ_{±2} = 1 − sφ.
- **Signature.**
  - Positive definite on (−1/2, 1/φ).
  - At 1/φ: PSD of rank 3 (exact in Q(√5)).
  - Signature (3,2) for every s > 1/φ.
  - Negative side: (4,0,1) at −1/2, (4,1,0) on (−φ, −1/2), (2,3,0) below −φ.

**Theorem 1.3 (tensor powers) [proved; numerical check n ≤ 4].**
- **Eigenvalues.** The eigenvalues of W_s^{⊗n} are products of the λ_k.
- **Counts on (u₁, u₂), in particular on all of (u₁, 1]:**
  - n₋ = Σ_{j odd} C(n,j)·2ʲ·5^{n−j} = (7ⁿ − 3ⁿ)/2;
  - n₊ = (7ⁿ + 3ⁿ)/2.
- **At u₁:** PSD of rank 5ⁿ.
- **For s > u₂:** n₋ = (7ⁿ − (−1)ⁿ)/2.
- **Check.** Numerical for n = 1..4 at eight values of s, against the product formula to 1e-10 relative. Example: n = 4 at s = 0.56 gives (1241, 1160, 0).
- **Time-like directions.** They are spanned by the characters χ_k with an odd number of coordinates k_i ∈ {3, 4}.
- Prior result: S30-3C.2 at s = 1.

**Theorem 1.4 (Lovász at u₁) [computer-assisted, exact].**
- **The vectors.** Take u_j = (√(λ₀/7), √(2λ₁/7)·cos(2πj/7), √(2λ₁/7)·sin(2πj/7), √(2λ₂/7)·cos(4πj/7), √(2λ₂/7)·sin(4πj/7)) ∈ R⁵ with λ_k = λ_k(u₁).
  - Their Gram matrix is I + u₁A. The error is 6e-41 at 40 digits; the identity is exact by the inverse DFT, since λ₃(u₁) = 0.
  - Non-adjacent letters are orthogonal, so this is an orthonormal representation of C₇ in Lovász's sense.
- **The handle.** With handle c = e₁, every (c·u_j)² = (1 + 2u₁)/7. The handle value 7/(1 + 2u₁) equals ϑ(C₇) = 7cos(π/7)/(1 + cos(π/7)); the minimal polynomial of the difference is x.
- **The complement.** ϑ(C̄₇) = 1 + 2u₁ (exact), and ϑ(C₇)ϑ(C̄₇) = 7, as for every vertex-transitive graph (Lovász 1979).
- **C₅.** At 1/φ the rank-3 Gram is Lovász's umbrella in R³, with (c·u_j)² = 1/√5 and handle value 5/(1 + 2/φ) = √5 (exact).
- Script: `geometry_onr.py`.

**Theorem 1.5 (dimension of orthonormal representations) [proved].**
(a) If G has an orthonormal representation in R^d, then α(G^{⊠k}) ≤ d^k and ϑ(G) ≤ d.
(b) C₇ has no orthonormal representation in R³.
(c) The minimum dimension for C₇ is 4.

*Proof of (a).*
- **The α bound.** For an independent set I of G^{⊠k}, the vectors u_{x₁}⊗…⊗u_{x_k}, x ∈ I, are pairwise orthogonal: two distinct codewords have a coordinate where the letters are distinct and non-adjacent, so the factors there are orthogonal. They are unit vectors in R^{d^k}, so |I| ≤ d^k. This is Lovász's tensor argument.
- **The ϑ bound.** Let (v_i, d) attain ϑ(G) = Σ_i (d·v_i)² over representations of Ḡ. The vectors u_i ⊗ v_i are orthonormal, so Σ_i (c·u_i)²(d·v_i)² ≤ 1 for every unit c. Average over c uniformly on the sphere; E(c·u_i)² = 1/d gives ϑ(G)/d ≤ 1.

*Proof of (b).* Let u₀,…,u₆ ∈ R³ be unit vectors with u_i ⊥ u_j whenever i, j are at cyclic distance 2 or 3.
1. The vectors u₂, u₃, u₄, u₅ are orthogonal to u₀, so they lie in the plane u₀^⊥.
2. u₂ ⊥ u₄, so {u₀, u₂, u₄} is an orthonormal basis of R³.
3. u₅ ⊥ u₂ inside the plane u₀^⊥, so u₅ = ±u₄.
4. u₃ ⊥ u₅ inside u₀^⊥, so u₃ = ±u₂.
5. u₆ ⊥ u₂ and u₆ ⊥ u₄, so u₆ = ±u₀.
6. u₁ ⊥ u₄ and u₁ ⊥ u₆ = ±u₀, so u₁ = ±u₂ = ±u₃.
7. But 1 and 3 are at distance 2, so u₁ ⊥ u₃. That is impossible for parallel unit vectors. ∎

*Second proof of (b).* By (a), α(C₇^{⊠2}) ≤ 9, but α(C₇^{⊠2}) = 10 (exact branch and bound in `geometry_onr.py`). Equivalently, ϑ(C₇) ≤ 3 < 3.3177.

*Proof of (c).* The clique cover {0,1}, {2,3}, {4,5}, {6} gives an orthonormal representation in R⁴.

Numerics: over 300 restarts, the minimum of Σ_{non-adjacent} (u_i·u_j)² is 0.631 in R³ and 2e-17 in R⁴. The minimum rank of a circulant (Z₇-invariant) representation is 5 (prior: Step 19 Thm B1′(a)), attained exactly at s = u₁.

**Remark 1.6 (the letters become time-like) [proved; explicit check].**
- **The letters.** For s ∈ (u₁, u₂) the letters are unit space-like vectors in R^{5,2}. At s = 3/5 they are given explicitly, with Minkowski Gram error 2e-16 (`geometry_transfer.py`).
- **The time-like plane** is the complex line of χ₃.
- **Where they live.** They lie on the pseudo-sphere {Q = 1}, which has signature (4,2) and constant positive curvature, like de Sitter space. They do not lie on a hyperbolic space.
- **The handle bound fails.** The handle formula gives 7/(1 + 2s), which at s = 1 equals 7/3 < α(C₇) = 3. The reason is Step 19's boost lemma (Thm B2.5): with a time-like direction, a boost can move the handle overlap to any value.

---

## 3. Item 2: the convex hull, the light cone, and pins

**Theorem 2.1 (convex-hull form of ϑ) [proved; SDP check].** For every graph G, with 𝓜(G) the set of PSD matrices M having M_ii = 1 and M_ij = 0 for distinct non-adjacent i, j:

1/ϑ(G) = max_{M∈𝓜(G)} min_{p∈Δ} pᵀMp = max{ t : M − tJ ⪰ 0, M ∈ 𝓜(G) }.

So 1/ϑ(G) is the largest squared Euclidean distance from the origin to the convex hull of an orthonormal representation. The affine hull gives the same value.

*Proof.*
- **Upper bound.** For a representation (u_i) with δ = dist(0, conv u) > 0, the unit vector c = z*/δ along the nearest point z* satisfies c·u_i ≥ δ for all i, by the supporting-hyperplane property. Lovász's definition then gives ϑ(G) ≤ max_i 1/(c·u_i)² ≤ 1/δ².
- **Lower bound.** The SDP on the right has dual min{tr B : B ⪰ 0, ⟨J,B⟩ = 1, B_ij = 0 on edges}. By Lovász's formula ϑ(G) = max{⟨J,B⟩ : B ⪰ 0, tr B = 1, B_ij = 0 on edges}, this dual equals 1/ϑ(G). Strong duality holds because M = I is strictly feasible. Finally, M − tJ ⪰ 0 implies pᵀMp ≥ t on Δ. ∎

*Check.* CLARABEL and SCS agree with 1/ϑ to 1e-8 on C₅, C₇, C̄₇, C₅⊠C₅ and C₇⊠C₇. At the optimal M, the minimum over the simplex also equals 1/ϑ (`geometry_onr.py`).

For s ≤ u₁, W_s^{⊗n} ∈ 𝓜(C₇^{⊠n}), the uniform point is optimal, and m_n(s) = ((1 + 2s)/7)ⁿ. This is standard and was recorded in s-profiles. Equality with 1/ϑⁿ holds exactly at u₁.

**The pseudo-Euclidean picture.** For s > u₁, m_n(s) is the minimum of an indefinite form Q over conv{u_x}.
- The affine-hull relaxation is now −∞, because the sum-zero subspace contains time-like directions.
- The positivity constraints p ≥ 0 become essential.
- The problem becomes combinatorial: which face of the simplex carries the minimiser.

**Theorem 2.3 (space-like support; inertia identity) [proved; part (c) is the prior result Stage 27 Prop 2.2, while (a), (b) and the reading of (c) are new].** Let W be symmetric and let p ∈ Δ have support S, with p_S > 0, W_SS p_S = m·1 and m > 0. Then:
- (a) inertia(W_SS) = (1,0,0) + inertia(K_T). This holds at every KKT point, minimiser or not.
- (b) 𝟙_S ⊥ ker W_SS.
- (c) If p is a local minimiser of pᵀWp on Δ, then K_T ⪰ 0, equivalently W_SS ⪰ 0.
  - **Meaning.** The letters of the support span a space-like (positive semidefinite) subspace.
  - **The optimal point.** z* = Σ p_x u_x is space-like with Q(z*) = m. It is the Q-orthogonal foot of 0 on aff{u_x : x ∈ S}, and every letter lies in the half-space Q(z*, ·) ≥ m.
- (d) W_SS ≻ 0 together with all outside slacks > 0 implies a strict local minimum.

*Proof.*
- **(a)** For v ∈ R^S write v = (𝟙ᵀv)p_S + d with 𝟙ᵀd = 0.
  - Then vᵀW_SS v = m(𝟙ᵀv)² + dᵀW_SS d, because the cross term is 2(𝟙ᵀv)·m·𝟙ᵀd = 0.
  - The map v ↦ (𝟙ᵀv, d) is a linear bijection, so by Sylvester inertia(W_SS) = (1,0,0) + inertia(W_SS restricted to 𝟙^⊥).
  - Writing d = diag(√p)w with w ⊥ √p gives a bijection onto 𝟙^⊥ with dᵀW_SS d = m·wᵀKw.
- **(b)** 𝟙 = W_SS p_S/m lies in range(W_SS) = (ker W_SS)^⊥.
- **(c)** For 𝟙ᵀd = 0 and supp d ⊆ S, the point p + εd is feasible for small |ε|, and f(p + εd) = m + ε²·dᵀW_SS d. So local minimality forces dᵀW_SS d ≥ 0; then use (a).
- **(d)** Standard second-order sufficiency. ∎

*Checks.*
- n = 1: all global minimisers at 11 rational values of s have W_SS ≻ 0 exactly.
- n = 2: the branch S20 at 9 values of s.
- p* at s = 3/5: exact LDLᵀ over Q, all 87 pivots positive, exact slacks > 0. So **p* is an exact strict local minimiser**; earlier this was only numerical (λ_min(K_T) = 0.00123).
- The index-6 saddle of Thm 2.10.
- 300 random instances, 110 of them indefinite (verifier V1).

**Corollary 2.4 (inertia bound; sealed) [proved].** At every local minimiser, rank W_SS ≤ n₊(W) = (7ⁿ + 3ⁿ)/2. At s = 1 this is the inertia bound α ≤ n₊(I + A), whose n-th root tends to 7. It belongs to the sealed family (S30-3C.2, S26-A1(b), M29-B2) and has no quantitative use.

**Corollary 2.5 (run-length bound; the "time" a run can last) [proved; the path exclusion is prior, Stage 27 Prop 2.2, while the form ⌊π/θ(s)⌋ − 1 and the transfer-matrix reading are new to the record].**
- **Statement.** If F ⊆ S is an axis-parallel run of length k ≤ 6, then W_FF = I + sA(P_k) exactly, since the other coordinates contribute factor 1. For k = 7, W_FF = W_s(C₇).
  - So at a local minimiser s ≤ s_k, which for s > 1/2 is equivalent to k + 1 ≤ π/θ(s).
  - **Every axis-parallel run in the support of a local minimiser has length ≤ ⌊π/θ(s)⌋ − 1.**
  - On (u₁, 1] the bound is 5 on (u₁, 1/√3], 4 on (1/√3, 1/φ], 3 on (1/φ, 1/√2] and 2 on (1/√2, 1].
- **Diagonal runs.** A diagonal run moving j coordinates needs s^j ≤ s_k.
- **Reformulation.** F_n(s)ⁿ is the maximum, over supports S with W_SS(s) ⪰ 0, of the Lovász handle value 1/dist²(0, conv{u_x : x ∈ S}).
  - These are exactly the sets with gen4's super-Lovász exponent t*(S) ≥ s.
  - Each term is ≥ ϑ(G[S]), so the reformulation gives lower bounds only.
- **Checks.** Every tested minimiser obeys the bound.
  - p* at 3/5 has run histogram {1: 111, 2: 27, 3: 24, 4: 6}, and L(3/5) = 4.
  - The p* branch followed down to 0.556 (support 87 → 119) never contains a 5-run.

**Theorem 2.6 (pins) [proved].** Let F be a configuration whose Gram W_FF(s) is positive definite for s < s*, singular at s* with null vector g, and not PSD for s > s* (true for runs). Then:
- (i) no local minimiser at s > s* has F ⊆ S;
- (ii) if 𝟙ᵀg ≠ 0, no local minimiser at s = s* has F ⊆ S, so a branch carrying F must drop a state of F (its weight reaching 0) by s*;
- (iii) if 𝟙ᵀg = 0 and a local minimiser at s* has F ⊆ S, then g ∈ ker W_SS and diag(√p)⁻¹g ∈ ker K_T. The minimiser is degenerate there: this is a **pin**.

*Proof.*
- (i) follows from 2.3(c).
- (ii) W_SS ⪰ 0 by 2.3(c), and gᵀW_SS g = gᵀW_FF g = 0, so W_SS g = 0. Then 2.3(b) forces 𝟙ᵀg = 0.
- (iii) Same argument, together with 2.3(a). ∎

**Lemma 2.7 (boundary pin) [proved].** Let p be a KKT point on S and y ∉ S. If g is supported on S ∪ {y} with W g = 0 on S ∪ {y}, 𝟙ᵀg = 0 and g_y ≠ 0, then slack_y = 0.
*Proof.* Compute gᵀWp two ways.
- Row by row: gᵀWp = Σ_{x∈S∪{y}} g_x(Wp)_x = m·𝟙ᵀg + g_y·slack_y.
- Column by column: gᵀWp = Σ_{z∈S} p_z(Wg)_z = 0. ∎

**Proposition 2.8 (parity) [proved; checks exact up to k = 6, 50-digit up to k = 10, plus V3].**
- **The null vector.** The null vector of I + s_k A(P_k) is g_j = sin(jkπ/(k+1)) = (−1)^{j+1} sin(jπ/(k+1)).
- **Symmetry.** Reversing the run multiplies it by (−1)^{k+1}.
- **The sum.** Σ_j g_j = 0 for even k, and Σ_j g_j = tan(π/(2(k+1))) > 0 for odd k (geometric series).

**Theorem 2.9 (the pins are the Lovász points of the smaller odd cycles) [proved].**
- **Even runs.** For even k, s_k = u₁(C_{k+1}). The null vector of P_k is the null mode of C_{k+1} at its own ϑ point restricted to C_{k+1} minus a vertex: the sine mode vanishes at one vertex.
- **C₇'s pins.** Within a line of C₇ the even runs are 2, 4 and 6, and the 6-run threshold equals C₇'s own u₁. So **the axis-run pins of C₇'s interpolation are exactly u₁ = u₁(C₇), 1/φ = u₁(C₅) and 1 = u₁(C₃).**
- **The interior pin.** 1/φ is the unique interior axis-run pin (two-dimensional shapes add more for n ≥ 2, Prop 2.14), and (1, −φ, φ, −1) is C₅'s Lovász null mode on C₅ minus a vertex.
- **Non-pins.** The odd thresholds 1/√3 (5-runs) and 1/√2 (3-runs) are not pins.
- **General odd cycles.** The interior pins of C_n are u₁(C₅), …, u₁(C_{n−2}). C₅ has none, and C₇ is the first odd cycle with one.

*Checks.*
- **C₉ and C₁₁, n = 1.** Exhaustive search over all supports, with transitions located by bisection (`geometry_spacelike.py`, part E). Every change of the optimal support pattern sits at an even threshold, to ≤ 4e-12:
  - C₉ changes (1,6) → (1,1,4) at u₁(C₇) and (1,1,4) → (1,1,1,2) at 1/φ;
  - C₁₁ changes at u₁(C₉), u₁(C₇) and 1/φ;
  - independent V6: C₉ does not change across s₇, 1/√3 or 1/√2.
- **C₇, n = 1, exact.**
  - There are 7 strict minimisers with support P₄ ∪ P₁ on (u₁, 1/φ) and P₂ ∪ P₁ ∪ P₁ on (1/φ, 1), checked at 11 rational values.
  - At 1/φ, f is exactly constant along the golden segment from the 4-state point {0,1,3,5} through the 5-state point {0,1,2,3,5} to {0,2,3,5}.
  - The 4-state point has exactly zero slack at vertices 2 and 6, the ones that complete a 4-run (Lemma 2.7).
- **p*, n = 3.**
  - As s → 1/φ⁻, exactly 6 eigenvalues of W_SS vanish linearly. These are the six golden runs; the exact rank 81/87 is prior.
  - In addition, 24 weights vanish linearly: six disjoint 2×2 squares, none on the golden runs. So the branch passes 1/φ continuously onto 63 states, which still contain all six golden runs.
- **The C1 < 0 basin (57 states).** Its zero slack at (5,4,4) at 1/φ is Lemma 2.7. The golden vector of the run (5,4,2)–(5,4,5) is annihilated exactly, in Q(√5), by W restricted to S57 ∪ {(5,4,4)}. So both golden events in the earlier campaigns are one mechanism.

**Theorem 2.10 (above 1/φ the record continuation is a saddle) [≥ 1 negative direction: proved; index exactly 6: numerical, plus independent V5].**
- **Why it is a saddle.** For s > 1/φ, any KKT point whose support contains a 4-run has n₋(K_T) = n₋(W_SS) ≥ 1, by Thm 2.3 and Cor 2.5.
- **Its index.** The 63-state continuation of p* has n₋(K_T) = n₋(W_SS) = 6 at s = 34/55, 0.62, 0.625 and 0.63, one per golden run, so its Fisher–Rao Morse index is 6.
- **Correction.** The golden-convergents row "34/55, 63 states, C1 = 0.345061" (local-minimum status was not checked there) is a saddle value.
- **The true local minima.** Descent from the saddle along its negative directions gives a cluster of strict local minima with 57 states: one state is dropped from each golden run, and the maximum run length is 2.
- **The lowest one at s = 34/55** (exact arithmetic):
  - m = 5507513210011/191586074692955 = 0.0287469390, with exact KKT and positive slacks;
  - W_SS ≻ 0 by exact LDLᵀ;
  - **C1 = 0.283967668 > 0** (exact rational);
  - it lies 3.17e-4 below the product line m₁·m₂, with m₂ from a multistart.
- **The rest of the cluster** (the six lowest found at each s) has C1 between 0.295 and 0.322. Same picture at 0.625, where the lowest is 0.288.

**Proposition 2.11 (the square mechanism at 1/φ; the n = 2 branch) [computer-assisted, exact].**
- **Structure of S20.** S20 = pinwheel ⊔ 12 other states, with no adjacency between the two parts. The pinwheel is the 2×2 square {2,3}² plus four mutually non-adjacent arms (1,2), (2,4), (3,1), (4,3).
- **The vanishing weights.** The exact unnormalised KKT weights of the four square states are (s² + s − 1)/((s − 1)(s + 1)³), which vanish exactly at 1/φ.
- **The mechanism.** Each square state couples to the arms with total weight s + s². Its slack against the four independent arms is therefore s + s² − 1.
- **Consequence.** S20 ends exactly at 1/φ (bisection: 2e-16) and hands over to 16 states.
- **Same polynomial, different mechanism.** The 4-run determinant has the same factor, but here every Gram stays positive definite.
- **Answers `seats/prior_art.md` §9 item 6.** That item asks whether the n = 2 golden event, a weight extinction with Cramer numerator 1 − s − s², is forced by a P₄-type minor of the 8-block. It is not. It is the slack identity s + s² = 1 of the square against the four independent arms.
- **For p*.** The 24 vanishing weights are also six 2×2 squares (numerical). Their exact mechanism is not isolated; their neighbour patterns include s + s², s + 2s² and s + s² + s³.

**Proposition 2.12 (the heptagon at the ϑ point) [computer-assisted, exact in Q(cos 2π/7)].**
- **The minimiser set at s = u₁ (n = 1).** It is Δ ∩ (uniform + ker W_{u₁}) = {p_w = (1 + 2Re(w·ω^{3x}))/7 ≥ 0}. This is a filled regular heptagon in the complex w-plane, which is the χ₃ line, the light-like plane at u₁. It has inradius 1/2 and circumradius u₁.
- **Its vertices** (two zero coordinates at distance 2) are the seven P₄ ∪ P₁ points. They are exactly the minimisers for s just above u₁.
- **C₅ analogue.** A regular pentagon in the χ₂ line at 1/φ, whose vertices are the P₂ ∪ P₁ points (exact).
- **Topology of the minimiser set at n = 1:**

  | s | minimiser set |
  | :--- | :--- |
  | s = u₁ | filled heptagon |
  | u₁ < s < 1/φ | 7 points |
  | s = 1/φ | closed chain of 7 golden segments |
  | 1/φ < s < 1 | 7 points |
  | s = 1 | closed chain of 7 segments (Motzkin–Straus) |

**Proposition 2.13 (FS-2's revival is closed) [proved, using the exact enumeration at 3/5].**
- **The minimisers at 3/5.** At s = 3/5 (n = 1) every principal Gram is nonsingular, since its determinant is a product of path and cycle determinants, nonzero at rational s ≠ 1. The minimisers are therefore exactly seven isolated strict points.
- **The obstruction.** For small ε the sublevel set {f ≤ m₁ + ε} has seven components. So no homeomorphism of Δ onto a convex set makes f(·, 3/5) quasi-convex: Fisher–Rao, Hellinger and softmax coordinates all fail.
- **Consequence.** FS-2's joint convexity cannot be restored by reparametrising p.
- **Locally.** The Fisher–Rao Hessian at the uniform point is (2/7)(I + sA) on sum-zero vectors, with two negative eigenvalues for s > u₁ (−0.0232 at 3/5).

**Proposition 2.14 (pins of two-dimensional shapes) [computer-assisted, exact in Q(r); `checks/geometry_polyplet_pins.py`].** Thm 2.6 applies to any configuration F, not only to runs.
- **The 0.660993 shape is a pin.** F = {(0,0), (1,1), (1,2), (1,3), (2,1)} has det W_FF = (s⁴ − s³ + s² + s − 1)(s⁴ + s³ + s² − s − 1). At the root r = 0.660992531890 its kernel is one-dimensional, with a null vector whose sum is **exactly 0**.
  - So it can pin, and it does. The n = 2 lowest branch has a second-order failure (|S| 16 → 14) at exactly this value (`checks/temporal_kinks.out.txt`, `checks/complex_n2_transitions.out.txt`).
  - The complex seat also finds the 57-state n = 3 branch failing at s ≈ 0.6610 (`checks/complex_n3_golden57.out.txt`).
- **The 0.643594 shape is not.** F′ = {(0,0), (0,1), (0,2), (1,3), (1,4)} has threshold at the root of s⁴ + 2s² − 1. Its null-vector sum is nonzero, so it cannot pin, and the n = 2 branch has no event there, although S20's tightest shape threshold is 0.643594 (`checks/temporal_shapes2d.out.txt`).
- **Consequence.** For n ≥ 2 the pin set is larger than the run ladder. Within the F6 window [u₁, 0.6], however, no pin has been found on the n = 2 or n = 3 record branches. The n = 2 event at 0.5635 is a tangential weight event (S21 → S20: weight (6,6) reaches 0 with equal slopes), not a degeneracy.

**What the time-like cone does not give.** It gives no quantitative lower bound on m_n(s).
- Bounds that use the negative eigenspace with |p̂(k)| ≤ 1 are Delsarte- or ratio-type.
- Signature counts are inertia bounds.
- Both are sealed (S26-A1(b): negative⊗negative is positive; B2.5).
- The rigorous outputs here are structural: where minimisers live and where they pin.

---

## 4. Item 3: the Riemannian (Fisher–Rao) picture

**Setup.** Put x = √p on the unit sphere. The Fisher–Rao metric Σ dp_i²/p_i equals 4|dx|², so the simplex is the positive orthant of a sphere of radius 2. Write f(x) = (x∘x)ᵀW(x∘x).

**Theorem 3.1 (Fisher–Rao Hessian at KKT points) [proved; checked].**
- **Gradient.** grad_round f = 4x∘(Wp − f·𝟙). Critical points are exactly the points with (Wp)_x = m on the support: first-order KKT without the sign conditions on the slacks.
- **Hessian.** At a critical point with support S, split T_x into {ξ : supp ξ ⊆ S, ξ ⊥ x} ⊕ span{e_k : k ∉ S}. Then:
  - Hess_round = 8m·K_T ⊕ diag(4·slack_k);
  - Hess_FR = 2m·K_T ⊕ diag(slack_k).
- **Consequences.**
  - `lam_min` in `golden_n3.py` equals λ_min(Hess_FR on the S-block)/(2m) exactly.
  - The Morse index is n₋(K_T) + #{negative slacks}.
  - Local minima on the sphere are exactly the local minima on Δ.

*Proof.* Use the Euclidean Hessian 4diag(Wp) + 8XWX with X = diag(x), and the sphere formula Hess = P(∇²f − (x·∇f)I)P with x·∇f = 4m.
- **Support block.** For ξ = x∘v, v ∈ T, the map is an isometry from (T, ⟨·,·⟩_p), and Hess[ξ,ξ] = 8(p∘v)ᵀW(p∘v) = 8m⟨v, Kv⟩_p.
- **Normal directions.** For e_k, k ∉ S: 4(Wp)_k − 4m = 4·slack_k.
- **Cross terms** vanish because x_k = 0 off the support.
- **Fisher–Rao.** Multiplying the metric by 4 divides the Hessian operator by 4. ∎

*Checks.*
- The full spectrum (342 values at n = 3) matches {8m·K_T} ∪ {4·slack} to 1e-15 at the n = 1 optimum, S20, p* and the index-6 saddle.
- Geodesic finite differences agree to 5e-8 relative.
- Independent numerical Hessians in exponential coordinates agree to 1.4e-7 on 22 instances (V2).

**Proposition 3.2 (response, second variation, and C1) [proved; finite-difference checks at n = 1, 2, 3].**
- **Response.** Along a fixed-support branch, with t = log s, the implicit function theorem with the Fisher–Rao Hessian gives dp/dt = −p∘K_T⁻¹(h − E).
- **Second variation.** (log m)″ = Var_q(a) − 2⟨u, K_T⁻¹u⟩_p = E − Φ_n, where Φ_n = 2⟨u, K_T⁻¹u⟩_p − (Var_q(a) − E). This is FP-2's g″ = E − Φ, derived here as the second variation d²(min f) = ∂²f − ⟨∂ grad f, Hess⁻¹ ∂ grad f⟩.
- **C1.** Since K_T = Hess_FR/(2m), C1 = 2⟨u, (2I − K_T)u⟩_p − (Var_q(a) − E) is Φ with the inverse Fisher–Rao Hessian replaced by its first-order Neumann approximation 2I − K_T ≈ K_T⁻¹ around K_T = I.
- **The gap.** Φ − C1 = 2⟨u, K_T⁻¹(I − K_T)²u⟩_p ≥ 0 when K_T ≻ 0. This is W4_C1N3's D_res.
- **Values** (C1, Φ):
  - n = 1: (0.2108, 0.3050);
  - S20: (0.2606, 1.3127);
  - p*: (0.3959, 2.0334).

**Theorem 3.3 (Segre points) [proved; checked].**
- **The embedding.** √(p⊗q) = √p⊗√q, so the product distributions are exactly the Segre points of the orthant, and f_{W⊗W′}(x⊗y) = f_W(x)·f_{W′}(y).
- **Products of KKT points.** If p and q are KKT points with values m and m′, then p⊗q is a KKT point with value mm′.
- **Spectrum.** spec K_T(p⊗q) = spec K_T(p) ∪ spec K_T(q) ∪ {λμ}.
- **Slacks.** The outside slacks are m′·sl_x, m·sl′_y and m·sl′_y + m′·sl_x + sl_x·sl′_y.
- **Consequence.** Products of strict local minima are strict local minima.
- **Check.** p₁⊗p₂ at 3/5 has spectrum error 3e-15.

**Theorem 3.4 (Euclidean multiplicativity) [proved; checked].**
- **Statement.** If W and W′ are PSD, then m(W⊗W′) = m(W)·m(W′).
- **Proof.**
  - Let c and d be the unit vectors along the nearest points of the two hulls, so c·u_x ≥ δ_u and d·v_y ≥ δ_v.
  - Then (c⊗d)·(u_x⊗v_y) ≥ δ_u·δ_v on every product letter.
  - So the product hull is at distance ≥ δ_u·δ_v from the origin. ∎
- **Consequence for F_n.** Strict submultiplicativity m_{a+b} < m_a·m_b, the only way F_n can rise above F₁, needs an indefinite factor. For C₇ that means s > u₁; for s < u₁ the unique minimiser is the uniform product point.
- **Checks.**
  - Six random PSD pairs with entries of both signs: relative error ≤ 2.3e-7 (CLARABEL).
  - C₇ at 3/5: m₂ ≤ 0.093257 < m₁² = 0.094206.
- **Amplitude data for p*.**
  - √p* has Schmidt rank 7 across each cut 1|23, with entropy 1.799 nats; the classical I(X₁; X₂X₃) = 1.411 nats.
  - p₁⊗p₂ has Schmidt rank 1 across 1|23.
  - p* beats the best product by 0.65%.

**Analogy (not a theorem).**
- **Quantum information facts.**
  - Minimum output entropy is not additive: entangled inputs beat product inputs (Hastings 2009). By Shor 2004 this is equivalent to the non-additivity of the Holevo capacity.
  - Multiplicativity of the maximal output p-norm fails for every p > 1 (Hayden–Winter 2008). Werner–Holevo 2002 gave the first counterexample, for large p.
- **The parallel here.**
  - m is multiplicative in the convex regime (Thm 3.4).
  - Non-product minimisers, correlated or "amplitude-entangled", strictly beat products once W is indefinite.
  - Θ = lim F_n(1) is a regularised quantity, like a capacity.
- **Where the analogy breaks.**
  - (1) The inputs are classical distributions. The "entanglement" is that of the real amplitude √p, and the objective is quartic in √p, not an expectation value.
  - (2) Non-multiplicativity here is known and elementary (F₂ > F₁ just above u₁). The Θ vs ϑ question is about the size of the regularised gain, about which the analogy is silent.
  - (3) ϑ is itself multiplicative, and nothing in quantum information settles whether the single-letter value is already the right one.

---

## 5. Item 4: the curvature trichotomy (verdict: coincidence)

**Exact facts [proved; `geometry_transfer.py`].**
- **Determinants.** det(I + sA(P_k)) = s^k·U_k(1/(2s)) for k ≤ 12, and det(I + sA(C_n)) = 2sⁿ·(T_n(1/(2s)) − (−1)ⁿ) for n ≤ 11.
- **The transfer matrix.** N(s) = [[1/s, −s], [1/s, 0]] lies in SL(2,R) and has trace 1/s.
  - **s > 1/2: elliptic.** It is a rotation of the hyperbolic plane by 2θ(s) about z(s) = s·e^{iθ(s)}. That point is the transfer eigenvalue and lies on the line Re z = 1/2. Equivalently, N(s) is a rotation about a time-like axis of R^{2,1} ≅ sl(2,R).
  - **s = 1/2: parabolic**, a null rotation.
  - **s < 1/2: hyperbolic**, a boost.
- **Orders.** N(s_k)^{k+1} = −I exactly, with no smaller power equal to −I. So s_k is where N has order k + 1 in PSL(2,R).
- **Cycles.** Even cycles become singular at the parabolic point s = 1/2 (the bipartite mode). Odd cycles become singular at the elliptic point θ = π/n.

**The {p,3} map is a reparametrisation.**
- **The map.** Put p(s) = π/θ(s). Then s_p = u₁(C_p), and the (2,3,p) triangle is spherical, Euclidean or hyperbolic according as s_p is greater than, equal to, or less than 1/√3. That is just comparing p with 6.
- **The status table does not follow curvature:**

  | Curvature | Cycles and status |
  | :--- | :--- |
  | spherical | C₃, C₅ (solved) |
  | Euclidean | C₆ (perfect) |
  | hyperbolic | C₇, C₉, C₁₁ (open); C₈, C₁₀ (perfect) |

- **Why C₅ is solved.** C₅ is vertex-transitive and self-complementary.
  - ϑ(G)ϑ(Ḡ) = |V| for vertex-transitive G (Lovász 1979), so ϑ(C₅) = √5.
  - The diagonal code {(v, σv)}, with σ an isomorphism onto the complement, gives α(C₅^{⊠2}) ≥ 5.
  - Among cycles only n = 5 is self-complementary, since n = n(n−3)/2 forces n = 5.

**The (2,3,7) test is negative.**
- N(1) has order 3 and N(u₁) has order 7 in PSL(2,R).
- But N(u₁)·N(1)^{±1} have traces 2.357 and −0.555, while an order-2 element has trace 0.
- The distance between their fixed points is d_H(z(1), z(u₁)) = ln(√3/tan(π/7)) = 1.2800002. The (2,3,7) side between the order-3 and order-7 vertices is 0.6207.
- So these elements do not generate the Klein-quartic triangle group in this configuration.

**Angles.**
- cos² of the C₅ umbrella angle is 1/√5, which equals the cosine of the icosahedral central angle. Both are 1/√5 in Q(√5): a field coincidence.
- No {7,3} invariant (cosh R = 1.19888, cosh r = 1.15238, cosh ℓ/2 = 1.04035) matches a ϑ-number.

**What remains exact.** The odd-cycle ϑ points form the elliptic ladder u₁(C_n) ↓ 1/2. C₇'s interval (u₁, 1] contains exactly the ϑ points of C₅ and C₃, which are its pins (Thm 2.9). The labels "spherical" and "hyperbolic" add nothing to that.

---

## 6. The "temporal dimension" and the 1/φ pin

This reading of Casey's framing is precise; it is not a proof about Θ.

- **Time as steps along a run.** Read one coordinate direction as time. A run of consecutive letters is then a time series, and the 2×2 transfer matrix advances it one step.
  - For s > 1/2 each step rotates by θ(s), about a time-like axis in R^{2,1}, or equivalently about the point s·e^{iθ} of the hyperbolic upper half-plane.
  - A run stays Euclidean (space-like) until the accumulated rotation passes a half-turn. So the longest allowed run is ⌊π/θ(s)⌋ − 1 steps.
- **Where runs can pin.** The run length can only pin a minimiser when the half-turn closes after an odd number of steps, 3, 5 or 7. Those standing waves are antisymmetric and have zero sum, which is what the KKT condition 𝟙 ⊥ ker requires.
- **The three pins.** Orders 3, 5 and 7 are the cycles C₃, C₅ and C₇:
  - order 7 is the ϑ point u₁, where the whole heptagon becomes light-like and the minimiser set is a filled regular heptagon in the χ₃ complex plane;
  - order 3 is s = 1, the Motzkin–Straus or Θ end;
  - order 5 is 1/φ, the only stop in between.
- **What happens at 1/φ.** C₇'s minimisers carry C₅'s Lovász mode (1, −φ, φ, −1) on their 4-runs and must restructure. Exactly that is seen in the n = 1 kink, the end of S20, p*'s degeneration and the end of the 57-state basin.
- **Answer to "why does it start like that at C₇?"** C₇ is the first odd cycle long enough to contain C₅ minus a vertex as a run, so it is the first with an interior pin. C₉ has two interior pins, 1/φ and u₁(C₇), and the n = 1 computation confirms both.

### 6b. Cross-seat connections (this campaign; read from the sibling seats' outputs, none of their files edited)

- **Temporal seat** (`checks/temporal_*`).
  - It independently found the run lemma and the same corrected minimum above 1/φ: its "S57g" at 34/55 has m = 0.028746939039477 and exact C1 = 0.283967668179, identical to Thm 2.10. At 1/φ it reports m = (165 − 4√5)/5429.
  - Its polyplet census (king-connected shapes up to 6 cells, exact thresholds) supplies the shapes tested in Prop 2.14.
  - Its block Riccati / Haynsworth decomposition along a coordinate is a second, complementary inertia bookkeeping to Thm 2.3(a).
- **Complex seat** (`checks/complex_*`).
  - It independently found the same 57-state support ("S57u") and the same exact C1.
  - It computed the exact rational functions of the 87-state branch. m_{S87} and m_{S57u} meet at 1/φ with m = (165 − 4√5)/5429 and cross **transversally**: the slopes are 0.0155213 and 0.0142128, so the n = 3 lowest-known curve has a kink at 1/φ of slope jump 1.31e-3. That is the n = 3 analogue of the proved n = 1 kink. Pins (Thm 2.6) are the mechanism behind such kinks.
  - Its Galois analysis (det(I + sA(C₇)) = (2s + 1)(s³ − 2s² − s + 1)²; the Galois action on the ladder, θ → π − 2θ) is consistent with §5.
- **Prior-art seat** (`seats/prior_art.md`).
  - Found Stage 27 Prop 2.2, the prior result behind Thm 2.3(c) and Cor 2.5.
  - Noted the P_{2m} ↔ C_{2m+1} identity and the Hecke reading s_k = 1/λ_{k+1}, with λ_q = 2cos(π/q). The pin parity of Prop 2.8 and Thm 2.9 is what turns that identity into a statement about which thresholds can stop a minimiser branch.
  - Item 6 of its §9 is answered by Prop 2.11.

---

## 7. Claims

| Id | Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- | :--- |
| G-1 | Inertia of I + sA(C₇) on every interval (Thm 1.1); rank 5 at u₁ and u₂ | proved (exact checks) | `checks/geometry_signature.py` | exact Sturm/rank in script | n/a |
| G-2 | C₅: PD on (−1/2, 1/φ), rank 3 at 1/φ, (3,2) above | proved | same | same | C₅ control |
| G-3 | W_s^{⊗n} has (7ⁿ − 3ⁿ)/2 negative eigenvalues on (u₁, u₂); rank 5ⁿ at u₁ | proved; prior S30-3C.2 at s = 1 | same | numeric n ≤ 4 | n/a |
| G-4 | Explicit R⁵ representation at u₁ with handle value ϑ(C₇); C₅ umbrella √5; ϑ(C̄₇) = 1 + 2u₁ | computer-assisted (exact) | `checks/geometry_onr.py` | 40-digit Gram | n/a |
| G-5 | ONR in R^d gives α(G^{⊠k}) ≤ d^k and ϑ ≤ d; C₇ has none in R³; minimum dimension 4 | proved | seat §2; `geometry_onr.py` (α(C₇²) = 10 exact) | multistart 0.631 > 0 | n/a |
| G-6 | 1/ϑ(G) = max over ONR Grams of the squared distance from 0 to the convex hull = max{t : M − tJ ⪰ 0} | proved | seat Thm 2.1; `geometry_onr.py` | CLARABEL and SCS on 5 graphs | C₅ control ✓ |
| G-7 | Inertia identity inertia(W_SS) = (1,0,0) + inertia(K_T) and 𝟙 ⊥ ker W_SS at every KKT point (new); W_SS ⪰ 0 at local minimisers (prior: Stage 27 Prop 2.2) | proved (identity new) / prior result | seat Thm 2.3; `geometry_spacelike.py` | V1 (300 random, 110 indefinite) | n/a |
| G-8 | Axis-run length ≤ ⌊π/θ(s)⌋ − 1 at every local minimiser | prior result for the path exclusion (Stage 27 Prop 2.2); proved here in transfer form | Cor 2.5 | all tested minimisers | n/a |
| G-9 | Pin theorem and boundary-pin lemma; null vectors of path Grams at s_k have zero sum iff k is even | proved | Thm 2.6, Lemma 2.7, Prop 2.8 | V3 | n/a |
| G-10 | Axis-run pins of C₇'s interpolation are exactly u₁, 1/φ, 1 = ϑ points of C₇, C₅, C₃; 1/φ is the only interior one; the golden vector is C₅'s null mode on C₅ minus a vertex | proved | Thm 2.9 | — | n/a |
| G-11 | C₉ and C₁₁ at n = 1: every optimal-support change is at an even threshold (u₁(C₉), u₁(C₇), 1/φ) to ≤ 4e-12, none at odd thresholds | numerical (exhaustive enumeration and bisection) | `geometry_spacelike.py` part E | V6 | n/a |
| G-12 | C₇, n = 1: 7 isolated strict minimisers (exact at 11 rationals); heptagon minimiser set at u₁ with the P₄ ∪ P₁ points as vertices; exact golden segments at 1/φ | computer-assisted (exact) | parts A, B, D | V4 (slack at 1/φ) | n/a |
| G-13 | FS-2's revival is closed: no homeomorphic coordinates make f(·, 3/5) quasi-convex; the Fisher–Rao Hessian at uniform has 2 negative directions for s > u₁ | proved (uses G-12 at 3/5) | Prop 2.13; `geometry_fisher_rao.py` part 5 | — | n/a |
| G-14 | p* at 3/5 is an exact strict local minimiser (W_SS ≻ 0 by exact LDLᵀ, slacks > 0 exactly) | computer-assisted (exact) | part G | numeric λ_min(K_T) = 0.00123 | n/a |
| G-15 | As s → 1/φ⁻ on p*'s support, exactly 6 eigenvalues of W_SS vanish linearly, and 24 weights (six disjoint 2×2 squares off the golden runs) vanish linearly | numerical | part G | the complex seat derives the same 24 vanishing weights exactly from rational functions (`checks/complex_n3_golden57.out.txt` item 1) | n/a |
| G-16 | p*'s 63-state continuation above 1/φ is a saddle (≥ 1 negative direction proved; index exactly 6 numerical); the golden-convergents 34/55 entry (C1 = 0.345061) is that saddle | proved / numerical | Thm 2.10; part I | V5 | n/a |
| G-17 | At 34/55 the descended strict local minimum has 57 states, m = 5507513210011/191586074692955, W_SS ≻ 0, C1 = 0.283967668 > 0, and lies 3.17e-4 below m₁·m₂ | computer-assisted (exact; the product line is numerical) | part I exact block | identical exact m and C1 found independently by the temporal seat (S57g) and the complex seat (S57u) | n/a |
| G-18 | The 57-state C1 < 0 basin's zero slack at (5,4,4) at 1/φ is a boundary pin: the golden vector on (5,4,2)–(5,4,5) is annihilated exactly by W on S57 ∪ {(5,4,4)} | computer-assisted (exact, Q(√5)) | part D | — | n/a |
| G-19 | S20 ends exactly at 1/φ: the four square weights are (s² + s − 1)/((s − 1)(s + 1)³); pinwheel mechanism s + s² = 1 | computer-assisted (exact rational functions) | part J | V4 (exact Q(√5)) | n/a |
| G-20 | Fisher–Rao Hessian at KKT points = 2m·K_T ⊕ diag(slack); `lam_min` = λ_min(Hess_FR on the S-block)/(2m) | proved | Thm 3.1; `geometry_fisher_rao.py` | V2 | n/a |
| G-21 | dp/dlog s = −p∘K_T⁻¹(h − E); (log m)″ = E − Φ; C1 is the Neumann truncation of the inverse Fisher–Rao Hessian; Φ − C1 = 2⟨u, K⁻¹(I − K)²u⟩_p | proved | Prop 3.2 | finite differences | n/a |
| G-22 | Products of KKT points (strict local minima) are KKT points (strict local minima); K_T spectrum = union plus products | proved | Thm 3.3 | spectrum error 3e-15 | n/a |
| G-23 | m(W⊗W′) = m(W)m(W′) for PSD W, W′; strict submultiplicativity needs an indefinite factor (C₇: s > u₁) | proved | Thm 3.4 | 6 random pairs | n/a |
| G-24 | Analogy with quantum additivity violations (Hastings 2009 etc.) | analogy only (speculation) | §4 | citations verified | n/a |
| G-25 | Transfer facts: determinant formulas, elliptic rotation by 2θ(s) about s·e^{iθ}, N(s_k)^{k+1} = −I | proved (exact checks) | `checks/geometry_transfer.py` | — | n/a |
| G-26 | The {5,3}/{6,3}/{7,3} link is a reparametrisation; C₈ and C₁₀ break it; C₅ is explained by self-complementarity; (2,3,7) test negative | proved (negative statements); verdict: coincidence | §5 | — | n/a |
| G-27 | The time-like cone gives no quantitative lower bound on m_n(s) beyond sealed inertia and signature families | prior result (S26-A1(b), B2.5, M29-B2) | §1, §3 | — | n/a |
| G-28 | The 5-cell shape {(0,0),(1,1),(1,2),(1,3),(2,1)} has a zero-sum null vector at its threshold 0.660992531890 (root of s⁴ − s³ + s² + s − 1), so it is a pin; it matches the n = 2 second-order event found by the temporal and complex seats. The 0.643594 shape's null vector has nonzero sum (no pin, no event) | computer-assisted (exact in Q(r)) | `checks/geometry_polyplet_pins.py` | sibling seats' event lists | n/a |
| G-29 | S20's golden weight extinction is not a P₄-type minor: it is the slack identity s + s² = 1 of the 2×2 square against four independent arms (answers `seats/prior_art.md` §9.6) | computer-assisted (exact) | `geometry_spacelike.py` part J | V4 | n/a |

No claim here is an upper bound on Θ, so the W32.3, G0/A38-3 and G₂₇ gates do not apply. C₅ was used as the structural control (Thms 1.2, 1.4, Prop 2.12).

Literature (all verified with the research-desk reference lookup):
- Lovász, On the Shannon capacity of a graph, IEEE Trans. Inf. Theory 25 (1979), doi:10.1109/TIT.1979.1055985.
- Motzkin–Straus, Canad. J. Math. 17 (1965), doi:10.4153/CJM-1965-053-6.
- Hastings, Nature Physics 5 (2009), arXiv:0809.3972.
- Hayden–Winter, Commun. Math. Phys. 284 (2008), arXiv:0807.4753.
- Werner–Holevo, J. Math. Phys. 43 (2002), arXiv:quant-ph/0203003.
- Shor, Commun. Math. Phys. 246 (2004), arXiv:quant-ph/0305035.
- Bomze, On standard quadratic optimization problems, J. Global Optim. 13 (1998), doi:10.1023/A:1008369322970. Cited only as the general reference for the standard-quadratic-program setting; the lemmas here are proved directly.

---

## 8. Open questions and next tests

1. **A kink of F_∞ at 1/φ?** Every minimiser branch whose support contains 4-runs must restructure at 1/φ (Thm 2.6).
   - The n = 1 kink is proved.
   - The n = 3 lowest-known curve has an exact transversal crossing there, with slope jump 1.31e-3 (complex seat).
   - Whether the global m_n, and so F_∞, keeps a kink is open. Stage 27 H3.1, cited in `seats/prior_art.md` §9, says a kink or a negative initial slope is necessary if Θ < ϑ.
2. **The mechanism for p*'s six vanishing squares.** It is not yet explained. S20's pinwheel identity s + s² = 1 is the model case.
3. **Diagonal-run pins** at √u₁ ≈ 0.745 and √(1/φ) ≈ 0.786 for n ≥ 2. Do the record branches restructure there?
4. **C₉, the first cycle with two interior pins.** Does its F₂ profile show structure at u₁(C₇) and 1/φ?
5. **Re-evaluate C1 above 1/φ at true local minima** (the 57-state cluster) rather than at the index-6 saddle, for the below-product C1 conjecture beyond the F6 window.
6. **The actual question.** Whether F_∞(s) < ϑ for some s ∈ (u₁, 1] is untouched. The geometry shows where minimisers can live and where they pin, not how far F_∞ falls.
