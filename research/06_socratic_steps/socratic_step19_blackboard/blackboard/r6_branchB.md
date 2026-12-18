# Round 6 — Seat B report: complement asymmetry (Branch B, Θ(C₇) < ϑ(C₇))

Seat B, 2026-12-15. Working directory `research/06_socratic_steps/socratic_step19_blackboard/r6_branchB/`.
Status tags: `[PROVED]` (full proof below), `[VERIFIED]` (exact or two independent numerical methods),
`[NUMERIC]`, `[HEURISTIC]`, `[KILLED]`, `[OPEN]`. The corridor is unchanged:
3.2588407547 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074. Nothing here is a bound on Θ(C₇).

---

## 0. Plain-language summary

1. **Why Haemers is lopsided on (G₂₇, S₂₇).**
   - The graph G₂₇ is the "meet" graph of the 27 lines on a cubic surface. Its matrix A − I is the intersection form of the Picard lattice: rank 7, signature (1,6).
   - A single 6-dimensional eigenspace E_s serves both graphs:
     - With an ordinary (real) handle, it is the Lovász certificate for S₂₇: ϑ(S₂₇) = 3.
     - With a timelike (imaginary) handle, it is a rank-7 fitting matrix for G₂₇: Haemers gives 7 < 9 = ϑ(G₂₇).
   - Rank charges "dimension + 1" and does not care which way the handle points, so it pays 7 on both sides. ϑ charges by angle, and an imaginary handle is useless to it, so it pays 9 and 3.
   - The trick works when one eigenspace is constant and positive on the graph's single class of non-adjacent pairs, and is small. For any SRG the criterion is exact: (1 + m_s)·ϑ(Ḡ) < |V| (Thm B1).
2. **What C₇ lacks.**
   - C₇'s non-adjacent pairs come in two distance classes (2 and 3). The flipped ϑ(C̄₇) certificate zeroes only one of them. If it zeroed both, it would give Θ(C₇) ≤ 3, which is false.
   - The cheapest Lorentzian system that zeroes both classes has rank 5.
   - In powers it is worse: inside the symmetric algebra of C₇^⊠n, the best fitting rank is exactly 5ⁿ for n ≤ 4.
   - Over every field and division ring, linear algebra gains nothing over clique covers on C₇ or C̄₇.
3. **Theorems that restrict any Branch-B spectral point.**
   - Budget (B2.1): every point has a fixed "gain budget" ln(7/6) over the clique cover on the pair (C₇, C̄₇). ϑ spends all of it, 34.7% on C₇. On C₇, ϑ already captures ≥ 74.9% of the largest gain any point could possibly have. That is not protective: on Higman–Sims ϑ captures ≥ 76% and still loses to Haemers (§2).
   - Dichotomy (B2.5): every sound, tensor-submultiplicative "signature + handle" functional is ≥ min(Euclidean value, real minrank). On C₇ that is ≥ ϑ(C₇).
     - It covers Lovász, Haemers over ℝ, inertia-type costs and all their hybrids.
     - A timelike direction erases all angle information, and multiplicativity then forces full rank.
4. **Candidates.**
   - Killed, each with the exact failed assumption:
     - Lorentzian/indefinite-handle hybrids;
     - the G₂₇ eigenspace trick transplanted to C₇^⊠n;
     - topological (clique-complex) invariants, which are multiplicative and genuinely multi-body but unsound;
     - P-wise combinations of known points.
   - Not killed, but sharply specified:
     - the OR-power / chromatic route (Avenue 1);
     - growing-degree SOS;
     - Schatten-type (O_p) spectral-mass points.
5. **Most promising direction.** Every known way to beat the clique cover (angles, dimension, Schatten mass, LP) is now explained or closed on the odd-cycle pair. A Branch-B proof needs one of two things:
   - (a) a char-0, exactness-sensitive lower bound on fitting rank for C̄₇^{*n}. That is a minrank-rigidity statement, and its finite tests are listed in §5.
   - (b) a sound, multiplicative mechanism that sees several non-adjacency classes at once. Nothing of this kind exists in the literature.

---

## 1. Task 1 — anatomy of the Haemers asymmetry

### Theorem B1 (eigenspace duality on strongly regular graphs) `[PROVED; VERIFIED exact]`

Let G be a primitive srg(v,k,λ,μ). Its eigenvalues are k > r ≥ 0 > s, with multiplicities f, g and primitive idempotents E₀ = J/v, E_r, E_s. Assume s < −1. Then:

1. **Entries of E_s.** E_s has diagonal g/v, value g·s/(v·k) < 0 on G-edges, and value e := g(−1−s)/(v(v−k−1)) > 0 on G-non-edges.
2. **Euclidean side (Ḡ).** The Gram system E_s plus a real handle t² = −g s/(v k) is orthogonal on the non-edges of Ḡ (= edges of G). It certifies ϑ(Ḡ) ≤ 1 + k/(−s).
3. **Lorentzian side (G).** M := E_s − e·J vanishes on the non-edges of G, has nonzero diagonal, and has inertia (g, 1) and rank g + 1. Hence the real Haemers number satisfies H(G) ≤ 1 + g.
4. **The ϑ-optimal certificate of G** is E_r plus a real handle: ϑ(G) = 1 + (v−k−1)/(1+r) = v(−s)/(k−s).
5. **Criterion.** The in-algebra Haemers bound beats ϑ(G) iff 1 + g < ϑ(G), i.e. iff (1+g)·ϑ(Ḡ) < v.
   - G₂₇: E_s is the 6-dimensional E₆ minuscule system.
   - S₂₇: the same E_s gives ϑ(S₂₇) = 3 and a rank-7 PSD fitting matrix (rank 7 > 3 = ϑ).

*Proof.*
- Bose–Mesner algebra: E_s = (A − rI − (k−r)E₀)/(s−r). Its entries follow from A's values 0, 1, 0 on the diagonal, edge and non-edge classes; multiply by g/v using trace(E_s) = g.
- (2) Lovász vectors u_x = (column x of E_s^{1/2}, t)/‖·‖ have ⟨u_x,u_y⟩ ∝ E_s(x,y) + t². This is zero on G-edges for t² = −gs/(vk), and the handle value is (g/v + t²)/t² = 1 + k/(−s).
- (3) M = E_s − eJ is zero on the non-edge class by definition of e.
  - Its diagonal is g/v − e = (g/v)(1 − (−1−s)/(v−k−1)). This is > 0 because −1−s is a non-principal eigenvalue of the connected (k̄ = v−k−1)-regular graph Ḡ, so −1−s < v−k−1.
  - Since E_s J = 0, M = E_s − ev·E₀ has eigenvalue 1 on E_s (mult g), −ev on E₀ (mult 1) and 0 on E_r. So the inertia is (g, 1) and the rank is g + 1.
- (4) Same computation with E_r. Its non-edge entry f(−1−r)/(v(v−k−1)) is < 0, so the handle is real. The value 1 + (v−k−1)/(1+r) equals the standard SRG value v(−s)/(k−s).
- (5) uses only E_s, since an E_r-based fitting matrix needs a real handle and is PSD, hence of rank ≥ ϑ(G).
- (5) follows from (3) and (4), using ϑ(G)ϑ(Ḡ) = v for vertex-transitive graphs. ∎

**Verification.**
- `b1_anatomy_exact.py` (SymPy, exact rationals) builds G₂₇ from the Picard classes a_i = e_i, b_j = 2h − Σ_{k≠j} e_k, c_ij = h − e_i − e_j in I_{1,6}. It checks:
  - Gram = A − I, srg(27,10,1,5);
  - E_s entries (2/9, −1/9, +1/18);
  - M = E_s − J/18 = −(1/6)(A − I), rank 7, inertia (6,1);
  - E_r and a real handle give ϑ(G₂₇) ≤ 9; E_s and a real handle give ϑ(S₂₇) ≤ 3; product 27, so both are equalities.
- `b1_verify_float.py` shares no code. It builds G₂₇ from the combinatorial incidence rule (a_i meets b_j iff i≠j, …) and solves ϑ in primal and dual form with CLARABEL and SCS. Results: G₂₇ 9.0000000 / 9.0000000 / 8.9999998; S₂₇ 3.0000000 ×3; C₇ 3.3176672 ×3; C̄₇ 2.1099163 ×3; C₅ 2.2360680 ×3.

**SRG table** (parameters only; `b1_anatomy_exact.json`). Columns: ϑ(G), then 1+g (eigenspace E_s), then 1+f (eigenspace E_r).
- Rank beats ϑ:
  - G₂₇: ϑ 9; 1+g = **7**; 1+f = 21.
  - Higman–Sims: ϑ 80/3; 1+g = **23**; 1+f = 78.
  - McLaughlin: ϑ 55; 1+g = **23**; 1+f = 253.
- Rank does not beat ϑ:
  - C₅: ϑ √5; 3; 3.
  - Petersen: 4; 5; 6.
  - Clebsch: 6; 6; 11.
  - Paley13: √13; 7; 7.
  - Hoffman–Singleton: 15; 22; 29.
  - Gewirtz: 16; 21; 36.
  - M22: 21; 22; 56.

Higman–Sims and McLaughlin are known Haemers-type separations (McLaughlin's 23 is the p→0 limit of Li's O_p, 23.065 in Stage 37). These rows are calibration, not new results.

**Mechanism in one sentence.** One eigenspace is simultaneously Ḡ's Euclidean ϑ-certificate and G's Lorentzian rank certificate. Rank charges its dimension + 1 on both sides; ϑ charges by angle and cannot use the timelike handle. So rank undercuts ϑ on the side where ϑ is large.

Prior art:
- S37 Audit A §1.4 named the "tiny-multiplicity extreme eigenvalue" as Li's mechanism.
- Stage 25 Bridge 4 framed G₂₇ as a complement-sacrifice blueprint.
- The eigenspace-sign duality, the exact SRG criterion, and the Picard identification M ∝ −(A − I) are not in the archive (searches in §6).

### Theorem B1′ (what C₇ lacks) `[PROVED; VERIFIED exact]`

(a) **Circulant algebra.** In the ℤ₇ circulant algebra:
- every fitting matrix aI + bA of C₇ has rank ≥ 5;
- killing pair 1, 2 or 3 gives inertia (1,4), (3,2) or (5,0) respectively;
- every circulant fitting matrix of C̄₇ has rank ≥ 3, and rank 3 is attained.

(b) **The flip fails.**
- The ϑ(C̄₇) certificate is E_{±3} plus a real handle (dim 3). E_{±3} has entries (2/7)cos(6πd/7) = 0.2857, −0.2574, +0.1781, −0.0636 for d = 0, 1, 2, 3.
- A timelike handle can zero only one of the two C₇-non-adjacency classes (d = 2 or d = 3).
- The flipped rank-3 object is a fitting matrix of Cay(ℤ₇,{±1,±3}), not of C₇. Were C₇ a one-class graph, the flip would give rank 3 = α(C₇) and so Θ(C₇) ≤ 3, which contradicts Θ(C₇) ≥ 3.2588.
- The cheapest Lorentzian "constant on all non-adjacent classes" system is E_{±2} ⊕ E_{±3} plus a timelike handle, rank 5 > ϑ(C₇). The Euclidean one, E_{±1} ⊕ E_{±2} plus a real handle, is exactly the ϑ(C₇) certificate, 1 + 4.406/1.901 = 3.3177.
- Prior art: Stage 26 cycle 1 noted that Aut(C₇) splits non-edges into two orbits. New here: that split is what blocks the handle flip.

(c) **Powers.** In the D₇ⁿ ⋊ Sₙ-invariant algebra, fitting matrices of C₇^⊠n are Σ_k c_k e_k(A₁,…,Aₙ).
- Their exact minimum rank for n = 1, 2, 3, 4 is 5, 25, 125, 625, i.e. 5ⁿ (`b3_candidates.py`).
- Compare ϑⁿ = 3.32, 11.0, 36.5, 121.2 and (7/2)ⁿ.
- Caveat: the enumeration covers coefficient vectors fixed by n vanishing conditions (all vertices of the zero-pattern arrangement). That is the optimum unless e₁..eₙ are linearly dependent on types, which they are not for n ≤ 4.
- Tensor powers are optimal inside the symmetric algebra. Non-adjacency in C₇^⊠n has ~n³/6 type classes, so no single eigenspace is constant on all of them.

(d) **Fields.**
- H_f^D(C₇) = 7/2 = χ̄_f(C₇) and H_f^D(C̄₇) = 7/3 = χ̄_f(C̄₇) over every field and division ring (StructuralBounds.lean, Thm 34-T2.2).
- So "algebra beats clique covers" (H_f < χ̄_f), which is G₂₇'s ingredient (7 < 9 = χ̄_f(G₂₇)), is exactly zero on both C₇ and C̄₇.
- The Grassmann chain of Thm 34-T2.2 is the odd closed step-2 walk; it is the algebraic face of the same two-class obstruction.

---

## 2. Task 2 — necessary conditions on any F ∈ Δ(𝒢) with F(C₇) < ϑ(C₇)

Notation: g_F(G) := ln χ̄_f(G) − ln F(G) ≥ 0 is the gain of F over the clique cover. χ̄_f is the maximal point of Δ(𝒢) (Zuiddam).

### Theorem B2.1 (gain budget) `[PROVED]`

For every vertex-transitive G and F ∈ Δ(𝒢):

  g_F(G) + g_F(Ḡ) ≤ B(G) := ln(|V| / (α(G)ω(G))),

with equality iff F(G)F(Ḡ) = |V|.

*Proof.* For vertex-transitive G, χ̄_f(G) = |V|/ω(G) and χ̄_f(Ḡ) = |V|/α(G). The diagonal of G ⊠ Ḡ is independent, so F(G)F(Ḡ) ≥ |V|. Subtract logarithms. ∎

**Corollary B2.1a (capture ratio).** Define κ_F(G) := g_F(G) / ln(χ̄_f(G)/Θ(G)).
- C₇: B = ln(7/6) = 0.15415.
  - ϑ spends all of it: g_ϑ(C₇) = 0.05350 (34.7%) and g_ϑ(C̄₇) = 0.10065.
  - Since Θ(C₇) ≥ C23, κ_ϑ(C₇) ≥ 0.05350/0.07139 = **0.749**.
- G₂₇: κ_ϑ(G₂₇) = 0 and κ_{H_f}(G₂₇) ≥ ln(9/7)/ln(9/6) = 0.62.
- Every field rank point has κ = 0 on both C₇ and C̄₇.
- So Branch B needs a mechanism that beats on C₇ a ϑ which already captures ≥ 75% of the largest possible gain. On G₂₇, Haemers only had to beat a ϑ that captured nothing.
- Calibration (Seat A's J(9,3,1): 3-subsets of [9], adjacent iff |A∩B| = 1). Here ϑ = 147/13 < χ̄_f = 12, yet 𝔽₂-rank 9 beats ϑ, and κ_ϑ ≤ 0.207.
  - So "ϑ = χ̄_f" is not what makes G₂₇ fail.
  - **Correction (my own check):** capture ratio does NOT separate C₇ from known gap graphs.
    - Higman–Sims (triangle-free, χ̄_f = 50, ϑ = 80/3, Θ ∈ [22, 23] by Haemers via E_s) has κ_ϑ ∈ [0.765, 0.810]. That is as high as C₇'s ≥ 0.749, yet Haemers beats ϑ there.
    - So "ϑ already captures 75%" gives no protection to C₇. What still distinguishes C₇ from every SRG gap graph is structural (Thm B1′): no eigenspace is constant on all of its non-adjacency classes. The κ numbers are bookkeeping only.
- The tilt (share) must move toward C₇: from 34.7% to between 34.7% and 46.3% when complement-tight.
- Seat A's "TC → 0.053501" (Stage 28/29) equals g_ϑ(C₇) = ln(3.5/ϑ₇) exactly.

### Proposition B2.2 (incomparability; where Haemers-direction asymmetry can live) `[PROVED]`

1. A Branch-B point is incomparable with ϑ: F(C₇) < ϑ(C₇) and F(C̄₇) > ϑ(C̄₇).
   - In particular, no sound "relaxation" (F ≤ ϑ on C̄₇) or "restriction" (F ≥ ϑ on C₇) of ϑ is in the wedge. This is W32.3 / S39 §2.1 restated.
   - More generally, if F ≤ ϑ on both H and H̄ for a vertex-transitive H, then F = ϑ on both.
2. **Self-complementary vertex-transitive graphs** (C₅, Paley P_q): F ≥ ϑ = √|V| for every F. No Haemers-direction asymmetry is possible there; they carry no Branch-B information.
3. **Kneser graphs K(n,r).**
   - Θ = α = ϑ, so F(K) ≥ ϑ(K).
   - On the complement, ϑ(K̄) = n/r = χ̄_f(K̄), so F(K̄) ≤ ϑ(K̄) for every F. Kneser pairs admit only the mirror orientation.
   - If r | n, both sides have Θ = χ̄_f, the spectrum is a single point, and F = ϑ is forced on K and K̄.
4. **Any graph with Θ = χ̄_f** (perfect graphs, Kneser with r | n) has F = Θ for all F.

*Proof.*
- (1) The product bound plus F ≤ ϑ on both forces equality.
- (2) H ≅ H̄ gives F(H)² ≥ |V|.
- (3) Θ(K(n,r)) = ϑ (Lovász). ϑ(K̄) = |V|/ϑ(K) = C(n,r)/C(n−1,r−1) = n/r = |V|/ω(K̄) = χ̄_f(K̄), the maximal point.
- (4) Θ ≤ F ≤ χ̄_f. ∎

### Proposition B2.3 (direction cone along the Vrana segment) `[PROVED]`

Let F be a Branch-B point and F_t its Vrana interpolation with ϑ (Thm 34-T2.1). On vertex-transitive G, ln F_t(G) = ln ϑ(G) + t δ_G with δ_G := ln F(G) − ln ϑ(G). The vector δ must satisfy:
- −0.01789 ≤ δ_{C₇} < 0 (the lower limit is C23);
- δ_{C̄₇} ≥ −δ_{C₇};
- δ_{C̄₇} ≤ δ_{C₅} + ln(√5/ϑ̄₇) = δ_{C₅} + 0.05807, using C̄₇ ≤ C₅;
- δ_{C̄₇} ≤ ln((7/3)/ϑ̄₇) = 0.10065;
- δ_H ≥ 0 for every Θ = ϑ graph H;
- δ_H = 0 on every Θ = χ̄_f graph;
- δ_G + δ_{Ḡ} ≥ 0 for every vertex-transitive G;
- δ_{G₂₇} ∈ [ln(Θ(G₂₇)/9), 0].

The C₅ relation alone is weaker than C23 (0.058 vs 0.018). Seat S's squeeze relations are what can cut this cone.

### Theorem B2.5 (handle-sign dichotomy) `[PROVED; boost lemma VERIFIED numerically]`

**Setting.**
- A *signed orthonormal representation* of G in ℝ^{a,b} (form x₊·y₊ − x₋·y₋; similarly ℂ^{a,b}) is a family (p_x) with ⟨p_x,p_x⟩ = 1 and ⟨p_x,p_y⟩ = 0 for distinct non-adjacent x, y.
- A *handle* is a spacelike unit vector c.
- Let γ := min_x ⟨c,p_x⟩².
- Let Φ(G) := inf over (signed representations, handles) of φ(a, b, γ), for a cost φ that depends only on the signature and γ.

**Hypotheses.**
- (H1) Soundness on empty graphs: every representation of K̄_m has cost ≥ m.
- (H2) Tensor-submultiplicativity: φ(sig(R⊗R′), γγ′) ≤ φ(sig R, γ)·φ(sig R′, γ′). This is how submultiplicativity of such functionals is always proved.

**Conclusion.** φ(a, b, γ) ≥ a + b for all γ whenever b ≥ 1. Consequently Φ(G) ≥ min(Φ₀(G), minrk_ℝ(G)), where Φ₀ is the b = 0 (Euclidean) part. If Φ is ⊠-multiplicative, then Φ(C₇) ≥ min(liminf Φ₀(C₇ⁿ)^{1/n}, 7/2), which is ≥ ϑ(C₇) for every Euclidean cost sealed in handoff §3A Family 1.

*Proof.*
1. **Boost lemma.** Fix N ≥ 1 and P ≥ 1. Let e₁..e_P be an orthonormal basis of the positive part of ℝ^{P,N}, u = Σe_i/√P, and τ a timelike unit vector. The boost B_t of rapidity t in the plane (u, τ) preserves the form. So p_i := B_t e_i is a signed orthonormal representation of K̄_P, and ⟨u, p_i⟩² = cosh² t / P for every i.
   - Moving c continuously from e₁ (where the minimum overlap is 0) to u with t large varies the minimum overlap continuously from 0 to any value.
   - So every γ′ ∈ [0, ∞) is the minimum overlap of some representation of K̄_P with signature (P, N). By (H1), φ(P, N, γ′) ≥ P for all γ′.
2. **Tensor power.** Take any representation R of K̄_a with signature (a, b), b ≥ 1, and minimum overlap γ.
   - R^{⊗k} with handle c^{⊗k} (still unit and spacelike) represents K̄_{a^k}. Its signature is (P_k, N_k) with P_k = ((a+b)^k + (a−b)^k)/2 and N_k = ((a+b)^k − (a−b)^k)/2 ≥ 1, and its minimum overlap is γ^k.
   - By (H2), φ(a,b,γ)^k ≥ φ(P_k, N_k, γ^k).
   - By step 1 applied with P = P_k and N = N_k, φ(P_k, N_k, γ^k) ≥ P_k ≥ (a+b)^k/2.
   - Take k-th roots and let k → ∞: φ(a,b,γ) ≥ a + b.
3. **Consequence for every graph.** For any graph, a representation with b ≥ 1 costs ≥ a + b ≥ rank of its Gram matrix. That Gram matrix is a real fitting matrix (unit diagonal, zero on non-adjacent pairs), so its rank is ≥ minrk_ℝ(G).
4. **C₇.** By multiplicativity, Φ(C₇)ⁿ = Φ(C₇ⁿ) ≥ min(Φ₀(C₇ⁿ), minrk_ℝ(C₇ⁿ)), and minrk ≥ (7/2)ⁿ (gen1 Thm 1). ∎

**Calibration.**
- C₅: ≥ min(√5, 3) = √5.
- G₂₇: ≥ min(9, 7) = 7. The class contains Haemers-ℝ, so it reproduces the G₂₇ asymmetry and nothing more.
- C₇: ≥ ϑ.
- Boost check (`b3_candidates.json`): K̄₅ in ℝ^{5,1} has Gram = I exactly while 1/γ = 5, 2.10, 0.353, 0.049 for t = 0, 1, 2, 3. Any angle-based cost is unsound once a timelike direction exists.
- Relation to prior art:
  - S37 Thm 37-E6 (Minkowski fan) is the soundness half. New here: the upgrade, via multiplicativity, from "≥ positive index" to "≥ full rank", and the resulting classification.
  - Escapes: costs that see more than signature and handle. Li's O_p (Schatten spectral mass) is the known escape. It is sound and beats ϑ on SRGs with a small extreme eigenspace, but locks at χ̄_f on odd cycles in every probe (Conj 37-C1, unproved).

### Lemma B2.6 (OR-power / chromatic form; char-2 is Haemers asymmetry on the wrong side) `[PROVED]`

1. **Exact identity.** Θ(C₇) = 7 / lim_n χ(C₇^⊠n)^{1/n}, with χ the chromatic number.
   - Proof: χ_f(X) = |V|/α(X) for vertex-transitive X, and χ ≤ χ_f(1 + ln α) (Lovász 1975).
2. **Integer minrank suffices asymptotically.** For every field 𝔽: minrk_𝔽(C̄₇^{*n}) ≤ χ(C₇^⊠n). Hence Θ(C₇) ≤ 7 / limsup minrk_𝔽(C̄₇^{*n})^{1/n}.
   - Proof: a k-coloring of X gives the rank-k fitting matrix "1 iff same color" of X̄.
   - Integer minrank cannot be used per letter: minrk(C̄₇) = 3 > 7/3 = χ̄_f(C̄₇), and 7/3 < α(C₇).
   - The limit is fine, because minrank is OR-submultiplicative (lim = inf) and sandwiched below χ.
   - So Avenue 1's integer-minrank Nullstellensatz programme (2 ∈ I_r) is correctly aimed. One n with minrk_𝔽(C̄₇^{*n}) < ϑ̄ⁿ kills the field 𝔽 for good.
3. **Reading the char-2 record through Thm B1.** H_f^{𝔽₁₆}(C̄₇^{*8}) ≤ 365 < ϑ(C̄₇^{*8}) = 392.76 (Step 12) is a genuine Haemers asymmetry inside the C₇ family. But it sits on the OR-power side: algebra beats Lovász's colouring bound for C₇^⊠8.
   - By B2.1 applied to the vertex-transitive pair (C₇^⊠8, C̄₇^{*8}), char-2 rank must then sacrifice on C₇^⊠8: its value there is ≥ 7⁸/365.
   - Branch B via Avenue 1 needs the opposite in char 0: anti-Haemers rigidity, i.e. no low-rank "algebraic colourings" of C₇^⊠n.
   - Thm A2 (border minrank = 2ⁿ) shows this rigidity must be exactness-sensitive.

---

## 3. Task 3 — candidate sources of asymmetry

The calibration columns are: C₅ ≥ √5; G₂₇ < 9; sound and ⊠-submultiplicative; C₇ vs C̄₇.

### B3.1 Lorentzian / indefinite-handle ϑ hybrids

Example: "timelike rank + spacelike angle".
- C₅: ✓ (√5). G₂₇: 7. Sound and ⊠-submultiplicative: by hypothesis. C₇ vs C̄₇: ≥ ϑ on C₇.
- Status: **KILLED** (Thm B2.5).
- Failed assumption: angles and a timelike direction cannot coexist. Boosts erase γ, and multiplicativity forces full rank. The seal escaped is none: it reduces to Family 1/2.

### B3.2 Transplanted G₂₇ trick: kill large eigenspaces of the symmetric C₇ⁿ scheme

- C₅: ✓. G₂₇: = Haemers (7). Sound and ⊠-submultiplicative: ✓ (it is a rank). C₇ vs C̄₇: 5ⁿ, exact for n ≤ 4.
- Status: **KILLED** (Thm B1′(c)).
- Failed assumption: a single non-adjacency class.

### B3.3 Clique-complex topology

Total Betti number of Cl(G): Künneth-multiplicative (Cl(G⊠H) ≃ Cl(G)×Cl(H)), ⊔-additive, genuinely multi-body.
- C₅: 2 < √5 ✗ (unsound). G₂₇: not computed. Sound and ⊠-submultiplicative: multiplicative but **unsound**. C₇ vs C̄₇: β(Cl(C₇)) = 2 < 3.
- Status: **KILLED**.
- Failed assumption: homotopy invariance forgets independence. All C_{2k+1} have Cl ≃ S¹ while α grows. Verified: Betti numbers of C₅⊠C₅, C₇⊠C₇ and C₇⊠C̄₇ are (1,2,1), total 4 < 5 and < 10. Euler characteristic is likewise multiplicative and not ≥ α.

### B3.4 P-wise (Vrana) combinations Φ(F₁(G,P),…) of known points

- C₅: ✓. G₂₇: ≤ known. Sound and ⊠-submultiplicative: ✓. C₇ vs C̄₇: on vertex-transitive graphs it evaluates at uniform P.
- Status: **KILLED** (Barrier B2, `vrana_vt_simplex_collapse`, Thm 34-T2.1).
- Failed assumption: concave Aut-invariant refinements peak at uniform. Every known point has (F(C₇), F(C̄₇)) ∈ {(ϑ, ϑ̄), (7/2, 7/3)}, the latter for O_p under Conj 37-C1. A monotone normalised Φ (Φ(c,…,c) = c) therefore gives F(C₇) ≥ ϑ.

### B3.5 OR-power / chromatic route (Avenue 1) in char 0

- C₅: automatic. G₂₇: automatic (Ψ ≥ 27/7 > 3). Sound and ⊠-submultiplicative: automatic (any lower bound on χ). C₇ vs C̄₇: needs lim minrk_ℂ(C̄₇^{*n})^{1/n} > ϑ̄.
- Status: **OPEN**. Requirements in §5.
- My plain alternating-least-squares probe (`b4_or_power_minrank_search.py`) **failed calibration**. It cannot find the known rank-5 solution at n = 2 (it drifts to border-type degenerations with exploding norms), so it gives no evidence at n = 3. Recorded so nobody reuses it.
- Exact supplement (`b5_circulant_or_minrank.py`): over ℂ, the minimum rank of a ℤ₇ⁿ-circulant fitting matrix of C̄₇^{*n} is 3 at n = 1, and > 5 at n = 2 (exhaustive over every frequency set of size ≤ 5). The threshold is ϑ̄² = 4.45 and the true minrank is 5, attained by a non-circulant 5-colouring pulled back along C₇ → C₅.
  - So translation-invariant "algebraic colourings" do not undercut ϑ̄ⁿ at n = 2. Any char-0 collapse would have to break translation symmetry, as the 𝔽₁₆ constructions do.

### B3.6 Growing-degree non-univariate SOS (framing shape 1)

- C₅: automatic. G₂₇: must reach < 9; Las₂ gives ≥ 7.089, i.e. fails at fixed level. Sound and ⊠-submultiplicative: by construction. C₇ vs C̄₇: open.
- Status: **OPEN, constrained**.
- By Thm B1, G₂₇'s gap is a rank phenomenon (Lorentzian dimension 7ⁿ). Certifying a rank bound by positivity costs degree ~rank in the univariate case (CS41-Chebyshev, Ω(7^{n/2})). On C₇ rank bounds are useless (≥ 3.5ⁿ). So an SOS Branch-B certificate must encode a non-rank, non-angle mechanism, and its first test is to separate G₂₇ at growing level.

### B3.7 Schatten spectral-mass points (Li O_p and generalisations)

- C₅: ✓. G₂₇: ✓ (7.035 at p = 0.01). Sound and ⊠-submultiplicative: ✓ (S37-E1). C₇ vs C̄₇: 3.5 / 2.333 in every probe.
- Status: **OPEN (Conj 37-C1)**.
- This is the only known 2-body class that escapes B2.5. Proving O_p(C_{2k+1}) = k + ½ needs a Schatten analogue of the Grassmann chain, and superadditivity over independent sets gives only 3.

### B3.8 Universe-II statistical bounds (1RSB/OGP, transport)

Not a spectral source. Interpolation bounds need disorder; C₇^⊠n is a deterministic Cayley graph. It is outside the scope of a spectral-point search and is left to Seat A's/S's direct-asymptotic discussion.

Every killed item names its seal and the exact failed assumption, so the archive can record them.

---

## 4. Task 4 — red-team of Seat A (board posts at L39, L53)

1. **Block-Marton law: correct.** Λ(G,q) = H(q) + max_{TH(G)} Σ q log x equals H_{TH(Ḡ)}(q), by the Csiszár–Körner–Lovász–Marton–Simonyi antiblocker identity. So it is concave and its maximiser set S(G) is convex. Seat A's numerics agree: S(C₅), S(C₇), S(C̄₇), S(G₂₇) are the uniform distribution; S(S₂₇) and S(C₇²) are non-trivial faces.
2. **G₂₇ test (decisive).**
   - G₂₇^k is vertex-transitive, and S(G₂₇) = {uniform} exactly as for C₇.
   - Any existence engine that consumes only TH/Marton data, uniform marginals, Gram/umbrella statistics and vertex-transitivity therefore cannot tell G₂₇ from C₇. It would "prove" Θ(G₂₇) = 9, which is false.
   - By Thm B1, G₂₇'s obstruction is a Lorentzian rank-7 system: every G₂₇ⁿ code is an orthonormal spacelike set in a 7ⁿ-dimensional form space (and n₊ = (7ⁿ+5ⁿ)/2, CS41-G27-Inertia).
   - So a valid Branch-A engine must use a hypothesis that fails exactly when a sub-ϑ fitting system exists. The natural candidate is "H_f^𝔽(G) ≥ ϑ(G) for every 𝔽, and more generally every known point ≥ ϑ".
     - That hypothesis holds on C₇ (3.5 > 3.318) and fails on G₂₇ (7 < 9).
     - It cannot be sufficient on its own: Lemma B2.6(3) shows a char-2 Haemers asymmetry on C̄₇^{*8}. An engine keyed to fields must therefore also exclude char-2-type algebraic colourings.
3. **"θ-duality forces only 1-wise uniformity" (Seat A).** Consistent with B2.1: ϑ is complement-tight on vertex-transitive graphs and its dual is tight on "all-zero or some coordinate in E_min". That is the Euclidean (real-handle) eigenspace set of Thm B1 extended to powers. Any k ≥ 2 law must come from quietness, not from ϑ.
4. **"TC → 0.053501"** is exactly g_ϑ(C₇) = ln(3.5/ϑ₇), ϑ's gain over the clique cover (B2.1). It is a budget identity, not a property of codes.
5. **Pair-type law (Seat A Thm A1.4): checked.**
   - S_t ⊆ C² is independent in (C₇⊠C₇)ⁿ, so block-Marton applies.
   - The window contains the uniform histogram that real codes show, and passes C₅.
   - It is a necessary-only law, so it carries no G₂₇-test content by itself.
6. **J(9,3,1) (Seat A): its obstruction is characteristic 2 only.** The real Gram NN^T has entries 2 on |A∩B| = 2 pairs, so a Branch-A "absence of sub-ϑ fitting systems" hypothesis must be uniform over EVERY characteristic. In the C₇ family that uniformity already fails in char 2, on the OR-power side (B2.6(3)).
7. Seat A's correction (quiet sequences exist if Θ = ϑ, from Stage 26 cycle 5) stands. The resulting laws are "some near-ϑ family", not "every".

---

## 5. Most promising open direction, and exactly what it needs

**Diagnosis.**
- Every mechanism type known to beat the clique cover is now accounted for on (C₇, C̄₇):
  - angles (ϑ): optimal among Euclidean costs;
  - dimension (all fields and division rings): zero gain on odd cycles;
  - signature hybrids: B2.5;
  - Schatten mass (O_p): 3.5 in all probes;
  - LP covers: = χ̄_f.
- What G₂₇ has and C₇ lacks is a single eigenspace constant and positive on all non-adjacency classes.

**Direction 1 (most concrete): char-0 OR-power rigidity (Avenue 1, in B2.6 form).** It needs:
- (i) a lower bound minrk_ℂ(C̄₇^{*n}) ≥ (ϑ̄₇ + ε)ⁿ;
- (ii) that is false in char 2 (𝔽₁₆ already undercuts at n = 6, 87 < 88.22);
- (iii) and exactness-sensitive, i.e. false for border rank (= 2ⁿ, Thm A2).

Finite decision tests, each of which can kill the route over ℂ:
- n = 3: is minrk_ℂ(C̄₇^{*3}) ≤ 9? (ϑ̄³ = 9.393, while χ(C₇³) ≥ 11.)
- n = 4: is it ≤ 19? (ϑ̄⁴ = 19.82, while χ(C₇⁴) ≥ 22.)

A rank-≤9 or rank-≤19 complex fitting matrix would close Avenue 1 permanently. A Nullstellensatz certificate of ≥ 10 at n = 3 is weak evidence only, because the target is the limit. Structured searches (Fourier/coset ansätze, symmetric-group-reduced CP-SAT over the zero pattern), not plain ALS, are required; see B3.5.

**Direction 2 (conceptual): a multi-class mechanism.** A sound, ⊠-multiplicative invariant that uses different certificates on different non-adjacency classes and glues them. B1′(c) shows the gluing cannot be symmetric (5ⁿ) and cannot be a field rank (3.5ⁿ). So it must be non-2-body in the sense of S39 crack R3, or a Schatten-type cost that refutes Conj 37-C1.
- First test for any proposal: reproduce Haemers on G₂₇ (< 9) **and** stay ≥ √5 on C₅ **and** move the C₇/C̄₇ tilt past 34.7%.
- No candidate exists.

---

## 6. History-check log (`scripts/archive_search.py`)

| Query | What the hit says failed before |
|---|---|
| "complement asymmetric spectral point Haemers G27" | S34 calibration table, CS41-G27-Inertia: inertia is sound but not multiplicative |
| "eigenvalue multiplicity Haemers rank beats theta" | S37 Audit A §1.4: Li's mechanism needs a tiny-multiplicity extreme eigenvalue (closest prior to B1) |
| "inertia bound Cvetkovic" | S30-3C.2, c7_frontier_v2 Prune 4: tensor inertia rate → rank |
| "complement sacrifice W32.3 window" | ComplementDuality, S39 §2.1 refinements lemma |
| "association scheme Bose-Mesner multiplicity rank" | gen9 Lee–Hamming scheme; no eigenspace-sign duality |
| "Delsarte linear programming bound complement" | S34 HOC/Flat chokepoint |
| "Kneser Paley asymptotic spectrum" | Thm 34-T2.1(3): δ = 0 on Θ = ϑ graphs |
| "quantum independence number entanglement assisted capacity" | Li O_p; Θ*(C₇) = ϑ open |
| "Schrijver theta prime submultiplicative" | ϑ′ not submultiplicative |
| "Zuiddam asymptotic spectrum new point" | S29 White Space 3: only ϑ and field ranks ever built |
| "oblique idempotent OR-power duality" | Steps 1–6 duality, S39 T2-2 |
| "pole excluding char 2 collapse complement OR power minrank" | Avenue 1, Step 12 |
| "tropical rank Kapranov Boolean rank fitting" | S26 cycle 8 Thm F2-B: tropical ≥ k+1, Kapranov → Puiseux field |
| "Lorentzian hyperbolic orthogonal representation cubic surface 27 lines Picard" | none on Picard/Lorentzian anatomy |
| "two-distance set eigenspace E6 minuscule" | none relevant |
| "McLaughlin M275 Haemers multiplicity least eigenvalue" | S37 Li mechanism |
| "timelike handle Lorentzian Haemers" / "imaginary handle umbrella" | S37-E6 Minkowski fan (soundness half of B2.5) |
| "Minkowski spacetime fan no-go" | S37-E6 |
| raw "27 lines" | Lean `haemers27`, S39/S34 W(E₆) builds; no anatomy |
| "chromatic number strong power C7 lower bound minrank" / "minrank complement OR power chromatic" | S26 cycle 1 complement category (Δ as generalised chromatic numbers; 2-orbit split noted) |
| "fractional chromatic number 1 + ln alpha Lovasz coloring" | none on the integer-minrank asymptotic transfer (B2.6(2)) |
| "border minrank collapse Thm A2 2^n" | Step 12 Thm A2 |
| "char 0 minrank C7bar star 3 real search rank 9" / "zero collapse char 0 complex OR power" | no recorded n = 3 char-0 decision |

Other reading: CLAUDE.md, r6 framing and brief, handoff §3–5, Stage 34 Beat 1, Stage 37 §3/§5 and the O_p dossier, Stage 29 WS3/WS8, Step 16 synthesis, Stage 41 §3, S39 audit §1–2 and T2 §6, the prior barriers index, and Step 12 synthesis §2.

---

## 7. Files (all in `research/06_socratic_steps/socratic_step19_blackboard/r6_branchB/`)

- `b1_anatomy_exact.py` / `.json`: exact SymPy anatomy of G₂₇/S₂₇ (Thm B1), the SRG table, and the C₇ circulant analysis (B1′(a,b)).
- `b1_verify_float.py` / `.json`: independent float verifier (combinatorial G₂₇ build; ϑ by CLARABEL primal/dual and SCS).
- `b3_candidates.py` / `.json`: symmetric-algebra minrank on C₇ⁿ (B1′(c), B3.2), clique-complex Betti numbers (B3.3), and the boost lemma (B2.5).
- `b5_circulant_or_minrank.py` / `.json`: exact circulant minrank of C̄₇^{*n} over ℂ (n = 1: 3; n = 2: > 5).
- `b4_or_power_minrank_search.py` / `.json`: ALS probe for char-0 OR-power minrank. It failed calibration; it is recorded as a negative-method note, with no claim.
- `posts/post0{1,2,3}.md`: board posts as appended.
EOF
echo done