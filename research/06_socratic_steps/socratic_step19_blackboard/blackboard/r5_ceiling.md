# Round 5 — Seat U (ceiling prover): zone-uniform ϑ-ceilings for P* and H₆

Scripts, certificates and logs: `research/06_socratic_steps/socratic_step19_blackboard/r5_ceiling/`.
Tags: [PROVED] proof written here; [VERIFIED] certificate re-checked by the independent script
`v_ceiling_cert.py` (no shared code with the builders); [NUMERICAL] solver output with a rigorous
dual bound but not yet independently re-checked; [CONJECTURE].

(SECTION 0 — verdict and table: filled in at the end of the round.)

---

## 1. Prior art (archive_search.py)

Queries: "pattern graph theta ceiling zone", "weighted theta quotient orthonormal representation class graph",
"theta upper bound multi-zone pattern codes", "Chernoff light letters theta tail bound",
"Poisson limit corner constant theta pattern graph".

- Only this step's own boards (r4 §4 "ϑ of the pattern graph" heuristic 1.1527/1.1632, levels ≤ 3 with a V-only tail,
  no tail bound, Poisson units) are about ceilings for zone codes.
- The orthonormal-sum ("quotient") representation used in Lemma Q below already appears in
  `stage28_direct_c7_attack/cycle2/S28_3` (Thm S3.1, atlas classes V_u = w^{-1/2} Σ v_x) and in
  `upper_attack_v6/gen16` (Thm W24.3(b)'). There it was used to show atlas codes cannot beat ϑ(C₇)^a;
  here the same device is used the other way round: classes that are LARGE make ϑ of the class graph
  strictly smaller than ϑ^m, and that gap is the ceiling.
- Diagnostic: the earlier uses had classes = all words of an atlas cell (no order constraint), so the
  class graph inherited ϑ exactly ("zero synergy"). Pattern classes force constant gap letters and a
  fixed label order; that is the hidden constraint that makes ϑ(G_m) < ϑ(Γ)^m.

## 2. Objects and theorems

**Base graphs.** Γ ∈ {P*, H₆}. P* = C₅[B 359, A 19, V 8, H 8, D 348] (cycle B-A-V-H-D);
H₆ = that pentagon with D = 26 plus a pendant N = 322 at B. Heavy clique 𝓗 = {B, D} (P*), {B, N} (H₆);
light letters 𝓛 = {A, V, H} (P*), {A, V, H, D} (H₆). Every pair of heavy letters is confusable.

**Definition 1 (pattern, class).** A pattern of level ℓ is P = (λ; g), λ ∈ 𝓛^ℓ, g ∈ 𝓗^{ℓ+1}.
For a zone length m ≥ ℓ its class C(P, m) is the set of length-m words whose lights sit on some ℓ-set
s₁ < … < s_ℓ with x_{s_i} = λ_i, and whose positions strictly between s_j and s_{j+1} (s₀ = 0,
s_{ℓ+1} = m+1) all carry g_j. |C(P,m)| = C(m, ℓ) distinct words, weight
W(P, m) = ∏ w(λ_i) · h_{m−ℓ}(w(g₀), …, w(g_ℓ)) (complete homogeneous polynomial).
For H₆ these are exactly Track P's marked skeletons; for P* they are round 4's patterns.

**Definition 2 (zone graph G_m).** Vertices: patterns with ℓ ≤ m that are *self-feasible at m*
(distinct words of C(P,m) pairwise non-confusable); for ℓ = m all gap choices give the same single word
and are identified. Weight W(P, m). P ~ Q (P ≠ Q) iff some x ∈ C(P,m), y ∈ C(Q,m) are equal or confusable.
Equivalently: some order-preserving merge of the two light supports with ties, using at most m positions,
has every light-vs-letter event confusable (heavy-vs-heavy positions are always confusable).
This is the *exact finite-m* relation; for levels ℓ₁ + ℓ₂ ≤ m it equals round 4's all-interleavings
relation, and for small m it has fewer edges and more vertices (so it is the safe object for a ceiling).

**Definition 3 (multi-zone pattern code).** Zone lengths m₁, …, m_k. A set 𝒮 of tuples
(P₁, …, P_k), P_i ∈ V(G_{m_i}), whose boxes C(P₁,m₁) × … × C(P_k,m_k) are pairwise disjoint and whose union is
an independent set of Γ^{⊠ Σm_i}. Weight Σ_𝒮 ∏ W(P_i, m_i).
This contains: every round-4 k-zone code (any level cap, including the V-only tails), Track P's
1-zone skeleton families at a fixed m and all their products, Seat C's 2- and 3-zone codes, and T's
"zones of zones" (T, r5_shared: an outer code over inner-zone patterns is a k-zone code at the inner length).

**Lemma B (box lemma) [PROVED].** 𝒮 is an independent set of G_{m₁} ⊠ … ⊠ G_{m_k}.
*Proof.* If two tuples P⃗ ≠ Q⃗ of 𝒮 were adjacent in the strong product, then in every zone either
P_i = Q_i (pick x_i = y_i) or P_i ~ Q_i (pick x_i, y_i equal or confusable). The concatenations x, y lie in the
two boxes, which are disjoint, so x ≠ y and x, y are confusable — contradicting that the union is a code. ∎

**Theorem U1 (zone-uniform ceiling) [PROVED].** Every multi-zone pattern code with zone lengths m₁..m_k has
weight ≤ ∏_i ϑ_w(G_{m_i}). Its rate per letter is at most ∏_i c(m_i)^{m_i/Σm_j} ≤ max_i c(m_i), where
c(m) := ϑ_w(G_m)^{1/m}. In particular every k-zone code with all zones of length m has rate ≤ c(m), **for every k**.
*Proof.* Lemma B, α_w ≤ ϑ_w, and multiplicativity of weighted ϑ under strong products. ∎
(The geometric-mean form was also posted by T.)

**Lemma R1 (domination is exact for ϑ) [PROVED].** If u ~ v, N[v] ⊆ N[u] and w_v ≥ w_u, then
ϑ_w(G) = ϑ_w(G − u). *Proof.* ≥ is monotonicity. For ≤, extend an optimal orthonormal representation
(u_x, handle c) of G − u by u_u := u_v: every non-neighbour of u is a non-neighbour of v, so orthogonality holds,
and w_u/(cᵀu_v)² ≤ w_v/(cᵀu_v)². ∎ (Applied with a strict tie-break, so every removed vertex is dominated by a
surviving one; the verifier checks exactly this.)

**Lemma R2 (clique merging) [PROVED].** If S is a clique, let G/S replace S by one vertex s of weight max_S w,
adjacent to x iff x is adjacent to *every* vertex of S. Then ϑ_w(G) ≤ ϑ_w(G/S). (Give every vertex of S the vector
of s.) Used only where stated.

**Lemma Q (orthonormal-sum quotient) [PROVED].** Let H be a weighted graph and, for each vertex P of G, let S_P be a
set of pairwise distinct, pairwise non-adjacent vertices of H with W(P) = Σ_{v∈S_P} w(v), such that P ≁ Q in G implies
S_P ∩ S_Q = ∅ and no edge between S_P and S_Q. Then ϑ_W(G) ≤ ϑ_w(H).
*Proof.* Take an optimal orthonormal representation (u_v, c) of H with w_v ≤ ϑ(H)(cᵀu_v)². Put
U_P = Σ_{v∈S_P} (cᵀu_v)u_v / ‖·‖. The u_v, v ∈ S_P, are orthonormal, so (cᵀU_P)² = Σ_{S_P}(cᵀu_v)² ≥ W(P)/ϑ(H),
and U_P ⊥ U_Q whenever P ≁ Q. ∎

**Theorem U2 (submultiplicativity) [PROVED].** ϑ_w(G_{a+b}) ≤ ϑ_w(G_a) · ϑ_w(G_b).
*Proof.* Splitting a zone of length a+b after position a gives
C(P, a+b) = ⊔_j C(P[0..j], a) × C(P[j..ℓ], b), where P[0..j] = (λ₁..λ_j; g₀..g_j) and P[j..ℓ] = (λ_{j+1}..λ_ℓ; g_j..g_ℓ)
(the straddling gap letter g_j is shared). The pieces are self-feasible (append a common suffix), the pairs
(P[0..j], P[j..ℓ]) for different j are distinct and non-adjacent in G_a ⊠ G_b (adjacency would produce two distinct
confusable words of C(P,a+b)), weights add up (h-polynomial splits), and P ≁ Q gives the cross condition
the same way. Apply Lemma Q with H = G_a ⊠ G_b. ∎

**Corollary U2'.** log ϑ(G_m) is subadditive, so c(m) ≤ c(1) = ϑ_w(Γ) and lim_m c(m) = inf_m c(m).
**Window criterion:** if c(m) < r for every m ∈ [m₀, 2m₀ − 1], then c(n) < r for every n ≥ m₀
(write n as a sum of parts in the window).

**Proposition U3 (tilted tail) [PROVED].** For L < m and every s ≥ 1,
ϑ_w(G_m[levels > L]) ≤ ϑ_w(Γ_s)^m / s^{L+1}, where Γ_s multiplies every light weight by s.
*Proof.* Lemma Q with H = Γ^{⊠m}, S_P = C(P,m) (self-feasibility = pairwise non-adjacent): ϑ(G_m[>L]) ≤ ϑ of the
word graph with weight w(x)·1[x has > L lights] ≤ w(x)·s^{#lights(x)}/s^{L+1}; ϑ is monotone in the weights and
multiplicative. ∎
With ϑ(G) ≤ ϑ(G[S]) + ϑ(G[V∖S]) (restrict an orthonormal representation) the certified ceiling is
ϑ(G_m) ≤ ϑ(G_m[levels ≤ L]) + min_s ϑ(Γ_s)^m / s^{L+1}.

**Certification.** For any symmetric Y supported on the edges, ϑ_w(G) ≤ λ_max(√w√wᵀ − Y) (weak duality).
λ_max is bounded rigorously: float Cholesky of tI − M and t + γ_{n+1}‖L‖_F² + (rounding of M and of tI − M) (Higham, Thm 10.3).
The tilted base duals (5×5 / 6×6) are certified the same way. Lower values come from the primal X with edge entries
zeroed and a diagonal shift (feasible after normalisation); they are reported only to show tightness.

## 3. P_K in the Poisson limit (item 2)

**Object.** G(T): all patterns self-feasible under every interleaving (zone length TK → ∞), weight T^ℓ/ℓ!
(the K → ∞ limit of W(P, TK)/K^{TK}). c_U(T) := (1/T) log ϑ(G(T)) caps the corner constant of every k-zone
pattern code with zone length T (Poisson units), for every k (Theorem U1 in the limit).

**Theorem U4 [PROVED].** (1/T) log(T·ϑ_w(C₅[1/T,1,1,1,1/T])) ≤ c_U(T) ≤ 4 − 2√2 for every T > 0, hence
c_U(T) → 4 − 2√2 = 1.171573 as T → 0 (from below).
*Proof.* Upper: Lemma Q into the word graph gives ϑ(G_{K,TK}) ≤ ϑ(P_K)^{TK}, and (ϑ(P_K)/K)^{TK} → e^{(4−2√2)T}.
Lower: {B̄, B|a|D, x|v|y, D|h|B, D̄} is an induced pentagon of G(T) with weights (1, T, T, T, 1)
(B̄ ~ a-patterns only, D̄ ~ h-patterns only, a~v and v~h at a tie, and B|a|D ≁ D|h|B because in either order the
light meets a gap letter it separates from), so ϑ(G(T)) ≥ ϑ(C₅[1,T,T,T,1]) = T·ϑ(P_{1/T}). ∎
(T found the same pentagon independently; numerically the whole level-≤1 graph has exactly this ϑ:
ϑ(G(0.1)[≤1]) = 1.1175875 = ϑ(P₁₀)/10.)
So pattern closure costs nothing to first order in T; the ceiling only bites at finite zone length.

**Tail in the limit.** Proposition U3 at finite K and K → ∞ (ϑ(C₅[K,s,s,s,K]) − K → s(4−2√2)) gives
ϑ(G(T)[levels > L]) ≤ min_{s≥1} e^{(4−2√2)sT}/s^{L+1} = (e(4−2√2)T/(L+1))^{L+1} when (L+1) ≥ (4−2√2)T.

## 4. H₆: the skeleton zone graph is (numerically) lossless

- c_H₆(1) = ϑ_w(H₆) = 367.8177545; c_H₆(2) ∈ [367.8177524, 367.8177563] (CLARABEL + ADMM, all levels);
  c_H₆(3) ∈ [367.817665, 367.817782] (ADMM, all levels, n = 178). [NUMERICAL; m = 1, 2 re-checked by v_ceiling_cert.py]
- So ϑ(S_m) = ϑ(H₆)^m to solver precision at m = 1, 2, 3. [CONJECTURE U5] ϑ(S_m) = ϑ(H₆)^m for every m.
  Supporting data at longer zones: lower bounds from levels ≤ 3 alone (table, §0) stay within the light-count
  tail of ϑ(H₆).
- Consequence [PROVED part]: by Theorem U2, c_H₆(m) ≤ ϑ(H₆) always, and the lower bounds show c_H₆(m) > 367.549380
  for every m in the table. **The zone-uniform ϑ-ceiling closes no H₆ zone length.** Every multi-zone marked-skeleton
  family on H₆ is capped only by ϑ(H₆) = 367.818 itself.
- Diagnostics (not proofs): the product certificate X₁^{⊗m} is infeasible on S_m (T), so a lossless certificate must be
  non-product; the tilted zone graphs give no tail gain either (u_tilt_test: ratio 1.000000 at s ≥ 3 for both bases).
  T's mechanism conjecture: on H₆ the heavy letters' light-acceptance sets are nested (N accepts no light, B accepts
  {A, D}); on P* they are incomparable (B accepts A, D accepts H), which creates the tournament (sign) structure that
  order-invariant closure cannot follow, and that is where ϑ is lost.
- Removing N (keeping only B as filler) collapses the zone graph to 367 exactly (u_lossless_test.py): the pendant is
  what carries H₆'s ϑ-excess through closure.

## 6. Items 3 and 4

**Item 3 (mixed zone lengths) [PROVED, Theorem U1].** A code with zone lengths (m₁, …, m_k) is an independent set of
G_{m₁} ⊠ … ⊠ G_{m_k}; its weight is ≤ ∏ ϑ(G_{m_i}) and its rate per letter ≤ ∏ c(m_i)^{m_i/Σm_j} (weighted geometric
mean; T posted the same refinement) ≤ max_i c(m_i). Zone length 1 is no constraint (G₁ = Γ), so a mixed code is capped
below the target only when the weighted geometric mean of its zone ceilings is.

**Item 4 (stretch: codes that are not pattern-closed) — honest status.**
- Theorem U1 and Lemma Q hold verbatim for ANY class system: fix, for each zone, a family 𝒦 of classes (sets of
  pairwise non-confusable words); codes that are disjoint unions of products of classes are capped by
  ∏ ϑ(class graph). Pattern classes are one instance; T's s-blocked patterns are another (their class graph is the
  pattern graph over the base Γ^{⊠s}; c^{(s)}(M) ≥ c(sM) by Lemma Q, so blocking can only re-open zones).
- The gap ϑ(class graph) < ϑ(Γ)^m exists only because classes are large and rigid (constant gap letters, all supports).
  For a code that is not a union of such classes the class system degenerates to singletons and the bound returns to
  ϑ(Γ)^m. **No bound below ϑ is obtained for unrestricted codes, and none is claimed.** A sub-ϑ bound on Θ needs a
  functional that is not ϑ of any class graph (round 4 §6: also not HTS/Haemers on weighted pentagons).
- What is decided: for P*, every family whose words are unions of full pattern classes on zones of length ≥ m₀
  (m₀ from §0) is closed for every k; the "hidden assumption" any P* construction must drop is *closure of each zone
  under all supports with constant gap letters* — e.g. domain walls inside gaps (blocked patterns), support-restricted
  classes, or zones shorter than m₀.
- Blocked P*² at M = 2, 3, 4 (T's request): M = 2 has ~800 vertices at all levels; M ≥ 3 has > 28,000 level-2
  super-patterns, beyond this round's SDP budget. Since c^{(2)}(M) ≥ c(2M), blocked zones are at least as open as plain
  ones; only M ≥ 4 (total length ≥ 8) could matter, and it is not computed. [open]
