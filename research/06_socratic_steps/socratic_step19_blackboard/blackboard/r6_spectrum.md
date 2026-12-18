# Round 6 — Seat S (spectrum geometry and relations) — final report

Working directory: `research/06_socratic_steps/socratic_step19_blackboard/r6_spectrum/`. All paths below are relative to it
unless they start with `research/` or `ShannonC7/`.

## 0. Plain-language summary

1. **Convention.** The repo uses Zuiddam's preorder: G ≤ H iff there is a homomorphism Gᶜ → Hᶜ, i.e.
   distinct non-adjacent pairs go to distinct non-adjacent pairs (`ShannonC7/StructuralBounds.lean:1519`,
   `shannonCapacity_mono_cohom`). Every claimed relation below is checked by `check_relation.py`, a
   standalone checker that shares no code with any builder.
2. **The Stage-34 squeeze was never run** (archive search + grep; §6). I ran it. Both relations are FALSE:
   - **A1: C̄₇³ ≤ 2C₅² ⊔ K₁ is FALSE** [PROVED + VERIFIED two independent ways];
   - **A2: C̄₇⁴ ≤ 2C₅³ is FALSE** [PROVED + VERIFIED two independent enumerations].
   The proof is a counting lemma (Lemma S6-7) plus an exact theorem (Thm S6-8): for EVERY n, the largest
   induced piece of C̄₇ⁿ that maps into C₅ has exactly 7·3^{n−1} vertices. The upper bound comes from an
   exactly verified potential function.
3. **It would not have mattered.** Thm S6-1: any true relation C̄₇^a ≤ P(C₅) with a ≤ 8 can remove
   wedge *area* on the slice F(C₅) = √5 but can never shrink the F(C₇)-range of the wedge below what the
   audited C23 code already gives. Using only spectral necessary conditions the bound is a ≤ 6; the exact
   counting constraint of S6-8 raises it to a ≤ 8. The first a that could is a = 9 (40,353,607 left vertices).
4. **The bigger point (Thm S6-2, S6-3).** Relations are outer constraints, so they can only ever give
   Branch-A evidence. Their unconditional cuts are exactly code bounds (duality), so their "trend" is the
   code-rate trend, i.e. lower-bound engineering. And any finite set of *product-type* relations
   (codes, P17-1a-type cohomomorphisms, mixed products with ANY graphs, ϑ-cores included) leaves a whole
   neighbourhood of the wedge apex uncut, even on the G1-tight slice F(C₅) = √5. By Vrana convexity the
   branch question is decided entirely at the apex. So product-type relation maps are blind to the branch.
5. **Irrationality obstruction: proved in the product-type case, false in general.** For product-type
   relations it holds (Thm S6-3, the mirror and generalisation of P17-1a). With disjoint unions (sums) it is
   false as a statement about irrationality: one additive relation could pin ϑ₇ through its minimal
   polynomial y³+7y²−49y+49 (Prop S6-4). Seat A's example C₅ ⊔ K₁ (Θ = ϑ = 1+√5) shows that sums really do
   certify non-radical values. What remains is a precise loophole: ϑ-tight relations with ⊔ that are not
   balanced along the curve of S6-3. I killed the simplest family (Prop S6-6: left side of degree ≤ 1 in C₇;
   in particular the would-be one-line certificate K̄₄₉⊠C₇ ≤ C₇³ ⊔ 7C₇² ⊔ K̄₄₉ is false).
6. **Trend evidence (honest).** For this family exact relations lag the spectral envelope by a fixed factor
   at every size: each C₅^b block can absorb at most (14/15)·χ̄_f(C₅^b) clique-units of C̄₇ⁿ (all n, by
   S6-7 and S6-8). The factor does not shrink, but it is a constant, so it disappears in the asymptotic
   (Strassen) preorder. It is a statement about finite relations, not about Δ(𝒢). No relation computation in this round is evidence
   for either branch, and §1 explains why none can be at accessible sizes.
7. **Red-team of Seat B.** B posted no candidate functional for numerics. B's family-level kill (B2.5) and
   the kills B3.1–B3.4 need no numerics, and I agree with them. B's κ_ϑ contrast was killed by A (Higman–Sims),
   and B retracted it. Nothing was run through `calibration_suite.py` because nothing was submitted.

## 1. Theorems (with proofs)

### Lemma S6-0 (box-cover / "shadow" form of H^{⊠n} ≤ T) [PROVED]
For any base graph H, n ≥ 1 and any graph T: H^{⊠n} ≤ T iff there are maps σ_j : V(T) → Cliques(H)
(j = 1..n) with (a) σ_j(t) ∪ σ_j(t') a clique of H whenever t = t' or t ~_T t'; (b) V(H)ⁿ = ∪_t ∏_j σ_j(t).

*Proof.* (⇒) Given a cohomomorphism f, set σ_j(t) = π_j(f⁻¹(t)). If t = t' or t ~ t', then
f⁻¹(t) ∪ f⁻¹(t') is a clique of Hⁿ: two non-adjacent vertices in it would map to distinct non-adjacent
vertices. Projections of cliques of strong products are cliques, which gives (a); every vertex lies in its
own box, which gives (b). (⇐) Let f(p) be any t whose box contains p. If p ≠ q are non-adjacent, some
coordinate j has p_j ≠ q_j non-adjacent in H. If f(p) = f(q) or f(p) ~ f(q), then (a) makes
σ_j(f(p)) ∪ σ_j(f(q)) ∋ p_j, q_j a clique, a contradiction. □

### Lemma S6-7 (target-side fractional cover) [PROVED]
Let M₁(n, T) := max{|S| : C̄₇ⁿ[S] ≤ T}. For any graphs G, T: M₁(n, G⊠T) ≤ χ̄_f(G)·M₁(n, T).

*Proof.* Let f : C̄₇ⁿ[S] → G⊠T be a cohomomorphism and Q a clique of G. The restriction of f to
f⁻¹(Q×V(T)) maps into (G⊠T)[Q×V(T)] = K_{|Q|}⊠T, and the projection K_q⊠T → T is a cohomomorphism
(two non-adjacent distinct vertices of K_q⊠T differ non-adjacently in the T-coordinate). So
|f⁻¹(Q×V(T))| ≤ M₁(n,T). Take a fractional clique cover (w_Q) of G:
|S| = Σ_g |f⁻¹(g×T)| ≤ Σ_Q w_Q |f⁻¹(Q×T)| ≤ χ̄_f(G)·M₁(n,T). □

### Thm S6-8 (exact maximal C₅-pieces of C̄₇ⁿ, all n) [PROVED; finite certificate checked exactly]
For every n ≥ 1, M₁(n, C₅) = 7·3^{n−1}.

*Setup.* By Lemma S6-0 a piece is given by n maps τ_j : Z₅ → Ind(C₇) with τ_j(a) ∪ τ_j(a+1)
independent (29 independent sets of C₇; 435,709 valid maps; 917 maximal ones). For a tuple (τ₁..τ_n) let
c[X] = |∪_{a∈X} ∏_j τ_j(a)| for X ⊆ Z₅, and A_τ(i) = {a : i ∈ τ(a)}. Then exactly
c_{(τ₁..τ_n)}[X] = Σ_{i∈Z₇} c_{(τ₁..τ_{n−1})}[X ∩ A_{τ_n}(i)].

*Lower bound.* The product piece: one coordinate via C̄₇ ≤ C₅, the others inside the clique {0,2,4}.

*Upper bound.* Define φ(∅) = 0, φ(X) = 3·α(C₅[X]) for ∅ ≠ X ≠ Z₅, and φ(Z₅) = 7. For all 917 maximal
τ and all X it satisfies
(P1) #{i : A_τ(i) ∩ X ≠ ∅} ≤ φ(X) and
(P2) Σ_{i∈Z₇} φ(X ∩ A_τ(i)) ≤ 3·φ(X).
Both were checked in exact rational arithmetic (`potential_lp.py`; φ is the LP optimum, value exactly 7).
φ is monotone, and enlarging τ enlarges every A_τ(i), so (P1) and (P2) hold for all valid τ. Induction:
c ≤ φ for n = 1, and c_n[X] ≤ 3^{n−2} Σ_i φ(X∩A(i)) ≤ 3^{n−1}φ(X). So M₁(n,C₅) = c_n[Z₅] ≤ 7·3^{n−1}. □

*Independent cross-checks.*
- CP-SAT maximisation (`max_cover.py`): OPTIMAL 7, 21, 63 for n = 1..3.
- Enumeration A (`enum_cover_c5.py`; D₇-class prefixes): 7, 21, 63, 189.
- Enumeration B (`enum_cover_c5_split.py`; split decomposition ⟨c₁₂, m₃₄⟩, maps regenerated from scratch,
  no shared code): 21, 63, 189.
- Pareto recursion (`enum_cover_c5_rec.py`): 7·3^{n−1} for n ≤ 10.

### Cor S6-9 (A1 and A2 are false) [PROVED]
- A1. Suppose C̄₇³ ≤ 2C₅² ⊔ K₁. The K₁ fibre is a clique of C̄₇³, so it has ≤ ω(C̄₇)³ = 27 vertices.
  The other 316 vertices split into two pieces, each ≤ C₅², so one piece has ≥ 158 vertices. But by
  Lemma S6-7 (row pairs {a,a+1}×Z₅ of C₅⊠C₅, i.e. χ̄_f(C₅) = 5/2) and Thm S6-8,
  M₁(3, C₅²) ≤ (5/2)·63 = 157.5. Contradiction.
- A2. Suppose C̄₇⁴ ≤ 2C₅³. One copy covers ≥ 1201 of the 2401 vertices. But
  M₁(4, C₅³) ≤ (5/2)²·189 = 1181.25. Contradiction.
- More generally, for every n: C̄₇ⁿ ≤ c₀K̄₁ ⊔ ⊔_{b≥1} c_b·C₅^b requires
  (7/3)ⁿ ≤ c₀ + Σ_{b≥1} c_b·(7/3)·(5/2)^{b−1}. Compare χ̄_f, which requires
  (7/3)ⁿ ≤ c₀ + Σ c_b·(5/2)^b. The exact count charges each C₅^b block (14/15)·(5/2)^b.
  Example still open under this count: C̄₇⁴ ≤ 2C₅³ ⊔ K₁ (29.64 ≤ 30.17), which I did not decide.

### Thm S6-1 (size threshold for C₅-squeezes) [PROVED; exhaustive branch-and-bound, `squeeze_threshold2.py`]
Let P have nonnegative integer coefficients and suppose C̄₇^a ≤ P(C₅) is true. Then P(5/2) ≥ (7/3)^a
(χ̄_f ∈ Δ), P(√5) ≥ ϑ̄^a (ϑ ∈ Δ), and P(F₅(t)) ≥ F̄(t)^a along the Vrana segment ϑ → χ̄_f. Over all
such P, min P(√5)^{1/a} is:

| a | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| min P(√5)^{1/a} | 2.2361 | 2.2361 | 2.2240 | 2.1746 | 2.1631 | 2.1547 | **2.1405** | 2.1295 | 2.1134 |

Adding the exact counting constraint of Cor S6-9, which is also necessary for truth
(`squeeze_threshold3.py`), min P(√5)^{1/a} becomes:

| a | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|
| with counting | 2.2361 (only C₅³) | 2.1985 | 2.1867 | 2.1751 | 2.1652 | 2.1523 | **2.1411** | 2.1398 |

The audited code gives F(C₇) ≥ L = 3.2588407547 for every F, so every wedge point has
F(C̄₇) ≥ 7/F(C₇) and F(C₇) ≥ L. The cut F(C̄₇) ≤ P(F₅)^{1/a} can shrink the F(C₇)-range of the wedge
only if P(√5)^{1/a} < 7/L = 2.1480 (√5 is the most favourable slice, because P is increasing). So no
relation with a ≤ 6 can (spectral conditions alone), and none with a ≤ 8 can (adding the exact count).
The spectral-only minimiser at a = 7, C̄₇⁷ ≤ C₅⁴ ⊔ C₅⁵ ⊔ C₅⁶, is FALSE by the count:
(7/3)⁷ = 376.6 > (7/3)(2.5³ + 2.5⁴ + 2.5⁵) = 355.5. The first a that survives both is 9.
- Area actually removed on the slice F₅ = √5 (`wedge_area.py`, log coordinates, post-C23 wedge):
  C̄₇ ≤ C₅ leaves 53.6%; A1 would leave 47.7%; A2 would leave 23.2%. Both are now known false.

### Thm S6-2 (what relation maps can say) [PROVED]
Let R be any set of true relations and S_R the set of value vectors satisfying them, so Δ(𝒢)|_{𝒢₀} ⊆ S_R.
(a) *One-sided.* ϑ ∈ Δ, so no R certifies F(C₇) ≤ c < ϑ₇ for all F. Branch B is an inner statement
    (a point of 𝒦 in 𝒲); relations are outer. They can only give Branch-A evidence.
(b) *Unconditional cuts are codes.* "F(C₇) ≥ c for all F ∈ Δ" ⇔ Θ(C₇) ≥ c (Strassen–Zuiddam), so
    min_{S_R} F(C₇) ≤ Θ(C₇). The unconditional part of any relation map converges to Θ(C₇), whatever it is,
    and its trend is the code-rate trend.
(c) *Only conditional cuts are new.* For example, cuts on the G1-tight slice F₅ = √5. By S6-1 these need
    a ≥ 7 for C₅-squeezes.
(d) *The branch lives at the apex.* If F₁ ∈ 𝒦 ∩ 𝒲, the Vrana path F_t (Thm 34-T2.1) has log-image
    (1−t)θ + t·ln F₁ on vertex-transitive graphs. 𝒲 is an intersection of half-planes with θ on its
    boundary, so F_t ∈ 𝒲 for all t ∈ (0,1]. Hence 𝒦 ∩ 𝒲 ≠ ∅ iff it has points arbitrarily close to θ.
    (Seat A reached the same conclusion independently.) □

### Thm S6-3 (local blindness of product-type relations; mirror and generalisation of P17-1a) [PROVED]
*Setting.* 𝒢₀ is any finite family of graphs containing C₇: it may contain C̄₇, C₅, G₂₇, ϑ-cores, any
induced subgraphs. A *product-type relation* is a true relation
K̄_m ⊠ ∏_{G∈𝒢₀} G^{⊠e_G} ≤ K̄_{m'} ⊠ ∏_{G∈𝒢₀} G^{⊠e'_G}. For a finite set R of them, let
S_R = {f ∈ ℝ_{>0}^{𝒢₀} : m ∏ f_G^{e_G} ≤ m' ∏ f_G^{e'_G} ∀r ∈ R} and θ = (ϑ(G))_G ∈ S_R.

*Claim.* There are t₀ > 0 and d ∈ ℝ^{𝒢₀} with d_{C₇} = −1, d_{C̄₇} = +1, d_{C₅} = 0 such that
f(t) = (ϑ(G)e^{t·d_G})_G ∈ S_R for all t ∈ [0,t₀). Consequently:
- S_R contains wedge points (F₇F̄₇ = 7, F₇ < ϑ₇) on the slice F₅ = √5, arbitrarily close to the apex;
- min_{S_R} F(C₇) is q^{1/N} for some q ∈ ℚ_{>0} and N ∈ ℕ (or 0), hence strictly < ϑ₇.

*Proof.* Let Γ ⊂ (ℝ_{>0},·) be generated by ℚ_{>0} and {ϑ(G) : G ∈ 𝒢₀}, and V = (Γ/ℚ_{>0}) ⊗ ℝ.
The minimal polynomial of ϑ₇ is y³ + 7y² − 49y + 49 (SymPy, irreducible). Its real conjugates −11.5918,
1.2741, 3.3177 have distinct moduli, so ϑ₇^N ∉ ℚ for every N ≥ 1 (a rational value would force equal
moduli). Hence [ϑ₇] ≠ 0 in V. Choose a linear λ with λ[ϑ₇] = −1 and put d_G = λ[ϑ(G)]. Then
d_{C̄₇} = λ[7/ϑ₇] = +1, and d_{C₅} = λ[√5] = 0 because √5 is torsion modulo ℚ.
For r ∈ R let Δ_r(t) = ln RHS − ln LHS at f(t). Since ϑ is multiplicative and ϑ(K̄_m) = m,
Δ_r(t) = Δ_r(0) + t·λ[ϑ(B_r)/ϑ(A_r)], and Δ_r(0) ≥ 0 because ϑ ∈ Δ.
- If Δ_r(0) = 0, then ϑ(B_r)/ϑ(A_r) = 1 and Δ_r ≡ 0.
- Otherwise Δ_r > 0 on [0, Δ_r(0)/|slope|).
R is finite, so t₀ > 0.
For the global statement: in log coordinates S_R is a polyhedron {Mx ≥ c} with M integral and
c ∈ ln ℚ_{>0}. A finite minimum of x_{C₇} is attained at a vertex, which solves an integral square system,
so it is a ℚ-combination of logarithms of rationals. It is ≤ ln ϑ₇ (θ ∈ S_R) and ≠ ln ϑ₇, so < ln ϑ₇. □

*Exact hypotheses of the framing's obstruction.* (i) finitely many relations, (ii) each relation is
product-type (no ⊔ on either side), (iii) the graphs are arbitrary. Under (i)–(iii) the obstruction holds,
and in the strong local form. P17-1a is the special case 𝒢₀ = {C₇, C₅}, upper side, one relation.

### Prop S6-4 (irrationality is not an obstruction once ⊔ is allowed) [PROVED]
The hypothetical relation R_q : K̄₄₉ ⊠ C₇ ≤ C₇^{⊠3} ⊔ 7·C₇^{⊠2} ⊔ K̄₄₉ would give
q(F₇) = F₇³ + 7F₇² − 49F₇ + 49 ≥ 0. Since q is the minimal polynomial of ϑ₇ and q < 0 on (1.2741, ϑ₇), it
would force F₇ ≥ ϑ₇ on [3, 7/2], i.e. Θ(C₇) = ϑ(C₇) in one line. It is ϑ-tight and consistent with χ̄_f
(171.5 ≤ 177.625) and with the whole known segment. So the obstruction cannot rest on irrationality alone.
A real instance: Θ(C₅ ⊔ K₁) = 1 + √5, which is not of the form q^{1/N}, yet it is certified finitely by
K̄₅ ≤ C₅⊠C₅ together with additivity (Seat A's example).

### Lemma S6-5 (tight split) [PROVED]
If f : A → B = ⊔_c B_c is a cohomomorphism and A_c := A[f⁻¹(V(B_c))], then A ≤ ⊔_c A_c and A_c ≤ B_c.
So ϑ(A) ≤ Σ_c ϑ(A_c) ≤ ϑ(B), and if ϑ(A) = ϑ(B) then ϑ(A_c) = ϑ(B_c) for every component.
(*Proof:* the identity A → ⊔ A_c is a cohomomorphism, because pairs in different parts land in different
components; then use monotonicity and additivity of ϑ.)

### Prop S6-6 (the degree-≤1-left certificates are false) [PROVED]
No true relation a·C₇ ⊔ K̄_m ≤ P(C₇), with P having nonnegative integer coefficients, certifies
F(C₇) ≥ ϑ₇. In particular R_q is false.
*Proof.* A certificate must be ϑ-tight; if it were slack at ϑ₇ it would also hold slightly below ϑ₇. By
S6-5, each component C₇^{⊠k} of the right side receives an induced subgraph of a·C₇ ⊔ K̄_m with
ϑ = ϑ₇^k. Such subgraphs are disjoint unions of C₇'s and paths, so ϑ ∈ ℤ_{≥0} + ℤ_{≥0}ϑ₇.
Write ϑ₇^k = a_k + b_kϑ₇ + c_kϑ₇². Then c_k ≠ 0 for every k ≥ 2: otherwise the three conjugate points
(r_i, r_i^k) would be collinear. For even k this is impossible by strict convexity. For odd k ≥ 3 the
secant slope through r₁ = −11.59, r₂ = 1.274 is ≥ 11.59^k/12.87, and the slope through r₂, r₃ = 3.318
is ≤ 3.318^k/2.04; these differ because 3.49^k·0.158 > 1. (The exact integer recurrence confirms c_k ≠ 0
for k ≤ 400.) So every tight component has k ≤ 1, P_B − P_A is linear, and a linear integer polynomial
vanishing at the cubic irrational ϑ₇ is identically 0. □

### The remaining loophole, stated exactly [OPEN]
A finite certificate of Branch A must contain a ϑ-tight relation with ⊔ for which no admissible λ (as in
S6-3) makes the first-order variation Σ_{μ∈B} μ(θ)λ(μ) − Σ_{μ∈A} μ(θ)λ(μ) nonnegative. By S6-5 such a
relation contains a *tight vertex partition* A ≤ ⊔ A[V_c] with ϑ(A) = Σ ϑ(A[V_c]) of its left side.
For vertex-transitive A, ϑ(A[V_c]) ≥ |V_c|ϑ(A)/|V(A)|, with equality only if ϑ(Ā[V_c]) = ϑ(Ā)
(because ϑ(G[S]) ≥ |S|/ϑ(Ḡ[S]) ≥ |S|/ϑ(Ḡ)). So every part must be a "ϑ-core of the complement".
Seat A's 42-vertex ϑ-cores of C₇⊠C₇ are the natural raw material. This is the only place a finite object
could see the apex.

## 2. Computations (all decided relations)

### 2.1 Decided relations

| Relation | Verdict | Certification |
|---|---|---|
| C̄₇ ≤ C₅ | TRUE | witness, `check_relation.py` VALID |
| C₅ ≤ C₇ | TRUE | witness VALID |
| K̄₅ ≤ C₅², K̄₇ ≤ C₇⊠C̄₇ | TRUE | witness VALID |
| C₇ ≤ C₅, C₅ ≤ C̄₇ | FALSE | CP-SAT + CaDiCaL LRAT checked by `lrat_check.py` |
| C̄₇² ≤ 2C₅ | FALSE | CP-SAT + LRAT (7,483 lemmas) |
| C̄₇² ≤ 2C₅ ⊔ K₁ | FALSE | CP-SAT + shadow model + LRAT (914,592 lemmas) |
| C̄₇² ≤ C₅ ⊔ K̄₂ | FALSE | LRAT (798 lemmas) |
| C̄₇² ≤ C₅ ⊔ K̄₄ | FALSE | two CP-SAT encodings + LRAT (6,890,723 lemmas) |
| C̄₇² ≤ C₅ ⊔ K̄₅ | TRUE | witness VALID |
| C̄₇² ≤ 2C₅ ⊔ K̄₃ | TRUE | witness VALID |
| C̄₇² ≤ 2C₅ ⊔ K̄₂ | FALSE | two CP-SAT encodings agree (shadow model; direct encoding `relgraphs.py`). The count 2·21 + 2·9 = 60 ≥ 49 does not decide it. The LRAT run passed 21 GB of proof without finishing and was stopped, so no LRAT certificate. |
| C̄₇² ≤ K̄₆ / K̄₇ | FALSE / TRUE | two CP-SAT encodings agree for K̄₆; witness VALID for K̄₇ |
| C̄₇² ≤ C₅², C̄₇³ ≤ C₅³ | TRUE | product witness VALID (n = 2), product construction (n = 3) |
| **A1: C̄₇³ ≤ 2C₅² ⊔ K₁** | **FALSE** | Cor S6-9 (Lemma S6-7 + Thm S6-8; M₁(3,C₅) = 63 by potential proof, CP-SAT OPTIMAL, two enumerations) |
| **A2: C̄₇⁴ ≤ 2C₅³** | **FALSE** | Cor S6-9 (Lemma S6-7 + Thm S6-8; M₁(4,C₅) = 189 by potential proof + two independent enumerations) |

### 2.2 Spectral threshold vs exact threshold (the "lag")

| Shape | Smallest b allowed by ϑ and χ̄_f | Exact smallest b |
|---|---|---|
| C̄₇ ≤ K̄_b | 3 | 3 |
| C̄₇² ≤ K̄_b | 6 | 7 |
| C̄₇² ≤ C₅ ⊔ K̄_b | 3 | 5 |
| C̄₇² ≤ 2C₅ ⊔ K̄_b | 1 | 3 |
| C̄₇³ ≤ 2C₅² ⊔ K̄_b | 1 | ≥ 2 (A1 false; the count gives b ≥ ⌈(343 − 2·157)/27⌉ = 2) |

### 2.3 What failed and why (methods)
- Direct CP-SAT on A1 (17.5k booleans, 37k non-adjacent pairs): no answer in 25 minutes.
- The shadow model with sound symmetry breaking, both CP-SAT and CaDiCaL: no answer in the time given.
- CP-SAT maximisation of M₁(3, C₅²): stuck at 135 against a bound of 271 after 30 minutes. It even
  failed to find the product value 147.
- The Delsarte/Schrijver LP bound on M₁ (`delsarte_cover.py`, Cayley-graph formulation on Z₇ⁿ × Z₅^m)
  reproduces only the vertex-transitive ϑ bound (24.61, 182.59, 1354.5 for (n,m) = (2,1), (3,2), (4,3)).
  It is too weak, because the obstruction is clique-combinatorial, not spectral.
- What worked: Lemma S6-7 reduces C₅^m targets to a single C₅, where exhaustive enumeration over maximal
  shadow maps is tiny.

### 2.4 Second-method status
- M₁(4,C₅) = 189 has three certifications: the exact potential proof (all n), enumeration A and
  enumeration B. CP-SAT was not used for it: the decision run `cover_decide.py 4 190` was stopped, and it
  had already failed at n = 3, K = 64 (UNKNOWN after 280 s).
- LRAT proofs larger than 100 MB were deleted after `lrat_check.py` verified them; `run_lrat_batch.sh`
  regenerates them. Logs keep the checker output.

## 3. Trend (task 3)
- By Thm S6-2(b) the unconditional trend of any relation map is the code trend. Reproducing it would be
  lower-bound engineering, which this round excludes.
- Conditional trend on the slice F₅ = √5: the *best spectrally allowed* squeeze bound falls towards ϑ̄ =
  2.1099 as a grows: 2.2361 (a = 1, 2), 2.2240, 2.1746, 2.1631, 2.1547, 2.1405, 2.1295, 2.1294, 2.1243,
  2.1160, 2.1134 (a = 1..12).
- The exact count (S6-8) shifts this to 2.2361, 2.2361, 2.2361, 2.1985, 2.1867, 2.1751, 2.1652, 2.1523,
  2.1411, 2.1398 (a = 1..10). Exact relations lag the envelope by the fixed factor 14/15 per C₅ block, at
  every size. A1 and A2 (a = 3, 4) are false. The trend is a finite-size effect: a constant factor vanishes
  under n-th roots, so it says nothing about Δ(𝒢).
- Wider relations with graphs of known capacity (G₂₇, S₂₇, Kneser, Paley) were not computed. They are
  ruled out structurally:
  - Every known exact capacity is an integer or the square root of one. So by S6-3 (global part),
    product-type relations to such graphs give Θ(C₇)-bounds of the form q^{1/N} ≠ ϑ₇. These are strictly
    above ϑ₇ on the upper side (P17-1a generalised to any target family) and strictly below on the lower side.
  - Upper bounds via G₂₇ come from H_f, so they are ≥ H_f(C₇) = 3.5 (cf. c7_new_math cycle30 Thm A30.2a).
  - Running them would map nothing near the apex.
- Verdict: no evidence for either branch is obtainable from finite relations of product type at any size.
  ⊔-relations can carry evidence only through the ϑ-tight loophole of §1.

## 4. Red-team of Seat B (task 5)
- B submitted no candidate functional for numerical red-teaming. B's post: "B2.5 gives a family-level kill,
  so no numerics are needed for signature+handle functionals. The first real candidate for you will be
  posted when it survives on paper." None was posted before hand-off.
- Checked on paper:
  - B2.5 (handle-sign dichotomy): agree; the lead proof-read it too.
  - Kills B3.1–B3.4: agree. B3.3 (clique-complex Betti numbers) fails soundness, β(Cl(C₇)) = 2 < α = 3.
  - B2.6: Θ(C₇) ≤ 7/limsup minrk_F(C̄₇^{*n})^{1/n} is consistent with my convention, because the
    OR-power is the complement of the strong power.
- The lead's minrank test (is minrk_C(C̄₇^{*3}) ≤ 9?) is NOT decided. What I did on the pure
  Z₇ⁿ-circulant ansatz (fitting matrix M[x,y] = g(x−y), rank = |supp ĝ|):
  - n = 2: exhaustive search over Fourier supports containing 0 (`circ_min_n2.py`) finds no support of
    size 4, 5 or 6, and 6,094 of size 7. Size 7 was confirmed exactly: SymPy solves the system over
    ℚ(ζ₇) (`circ_verify.py`; rank 7, zero pattern to 3e−16). So the circulant minimum at n = 2 is 7,
    worse than the rank 5 B reports for the general problem.
  - Lines of characters (one-parameter supports) never work: every u ∈ Z₇ⁿ has u·d = 0 for some
    d ∈ {0,±1}ⁿ∖0.
  - Conclusion: the pure circulant ansatz is too weak for the n = 3 question. A coset/subgroup ansatz
    (B's) is needed. Lower bound α(C̄₇^{*3}) = ω(C₇^{⊠3}) = 8; product upper bound 5·3 = 15.

## 5. Kill list (precise failed assumptions)
- **Stage-34 squeeze A1/A2 as wedge evidence.** Failed assumption: that a small relation could reach the
  apex. They are false, and even if true S6-1 shows they could not shrink the F₇-range (a ≥ 9 needed
  once the exact count is used; a ≥ 7 from spectral conditions alone).
- **"Irrationality forbids finite certificates" (framing §2/§4) as stated.** It holds for product-type
  relations (S6-3) and fails for ⊔-relations (S6-4). The missing hypothesis is "no ⊔".
- **Univariate certificates with a degree-≤1 left side** (R_q and relatives): false by S6-6.
- **ϑ'/Delsarte LP as a decision tool for relations:** it reduces to the VT-ϑ count and misses the
  clique-combinatorial obstruction.

## 6. History-check log
- `archive_search.py` queries: "34-T2A cohomomorphism squeeze"; "Strassen ratio rho C7bar C5";
  "C7bar^3 2 C5^2 K1"; "cohomomorphism C7bar C5 CP-SAT"; "Target A1 343"; --code: "C7bar cohomomorphism C5
  power", "complement C7 strong cube homomorphism C5 square", "rho C7bar C5 0.927837"; --all:
  "asymptotic spectrum distance circular graph".
- Hits and what they say:
  - Stage 34 Beat 1 §4 proposed A1/A2. Beat 2 §2.5 ("side-bound only") and Quorum Blueprint L47/L99
    demoted them to optional idle-CPU. No execution record exists.
  - The "21/49 CP-SAT" claim had no script on disk; I reproduced it (21).
  - c7_frontier_v2 plane4 `fractional_K_C5_cover` is a different object (a fractional cover functional).
  - gen15 `0.92783` is a numerical coincidence.
  - Stage 34 T2B / gen24 W32.3 cover circular graphs (C₅ = G_{5/2}, C̄₇ ≅ G_{7/3}, C₇ = G_{7/2}).
  - c7_new_math cycle17 P17-1a is the model for S6-3; cycle30 A30.2a covers pullback relations into
    Haemers targets.
- Hidden assumption that failed before, and again here: that relation *size* is the bottleneck. The
  bottleneck is ϑ-tightness, which no product-type relation has in a way that can move C₇ (S6-3).

## 7. Files
- Builders: `relgraphs.py`, `run_squeeze.py` (direct CP-SAT); `shadow_model.py`, `a1_symbreak.py`
  (shadow model + symmetry breaking); `max_cover.py`, `cover_decide.py` (M₁ by CP-SAT);
  `enum_cover_c5.py`, `enum_cover_c5_split.py` (two independent exhaustive M₁ codes),
  `enum_cover_c5_rec.py` (Pareto recursion, n ≤ 10), `potential_lp.py` (all-n potential, exact check);
  `lag_table.py`; `circ_minrank.py`, `circ_min_n2.py`, `circ_verify.py` (B2.6 circulant test).
- Independent checkers: `check_relation.py` (witnesses); `cnf_encode.py` (independent direct CNF);
  `shadow_cnf.py`; `lrat_check.py` (standalone LRAT checker); `run_lrat_batch.sh`.
- Theory numerics: `squeeze_threshold2.py`, `squeeze_threshold3.py` (Thm S6-1 without/with count), `wedge_area.py`, `numtheory_check.py` (SymPy:
  minimal polynomials, conjugates, R_q tightness), `delsarte_cover.py` (negative result).
- Data: `specs/`, `witnesses/` (all checked VALID), `cnf/`, `proofs/` (LRAT), `logs/` (jsonl results,
  solver logs), `board_posts/`.
