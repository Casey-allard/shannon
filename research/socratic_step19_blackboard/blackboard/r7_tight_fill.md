# Lead reasoning, 2026-12-15 — what a finite proof of Θ(C₇) = ϑ(C₇) would have to look like

Done in conversation under the new compute discipline. The only computation was an exact/numeric
check of the arithmetic in §3 (`verify/v_r7_tightfill.py`, seconds).

## 0. Two corrections to round 6

- **"Rank-completeness at C₇" is not a reduction.** Thm 34-T2.2 already shows no field gives a fitting
  rank below ϑ on C₇. So "every spectral point below ϑ(C₇) comes from a field" is equivalent to
  Θ(C₇) = ϑ(C₇). It restates the problem.
- **My framing §2 was wrong** when it said Θ = ϑ "needs a limit object; no finite object can witness it".
  Seat S's Prop S6-4 shows that one finite relation using ⊔ could prove Θ = ϑ outright. Θ(C₅ ⊔ K₁) = 1 + √5
  is a real instance of this: a non-attained value certified finitely.

## 1. The object

- **Certificate:** a true cohomomorphism relation L ≤ R, where
  L = ⊔ₖ aₖ·C₇^{⊠k} and R = ⊔ⱼ bⱼ·C₇^{⊠j} (exponent 0 means K₁).
- **Its polynomial:** Q(y) = Σ bⱼ yʲ − Σ aₖ yᵏ, with Q(ϑ) = 0 and Q < 0 on [3.2588, ϑ).
- **Why it would settle the question:** every spectral point F is monotone, additive and multiplicative,
  so Q(F(C₇)) ≥ 0. That forces F(C₇) ≥ ϑ for every F, which proves Θ(C₇) = ϑ(C₇).
- **The polynomial:** m(y) = y³ + 7y² − 49y + 49 is the minimal polynomial of ϑ = ϑ(C₇). Its roots are
  ϑ = 3.3177, 1.2741 and −11.5918. Since Q has integer coefficients, m divides Q.

## 2. Tight-fill structure [PROVED]

**T1 — parts.** The relation is ϑ-tight, so by S6-5 every left copy of C₇^{⊠k} splits into parts S, and each
part goes to exactly one right component. Each part satisfies:
- ϑ(C̄₇^{*k}[S]) = ϑ̄ᵏ: the part keeps the *complement's* full ϑ;
- ϑ(C₇^{⊠k}[S]) = |S|(ϑ/7)ᵏ;
- consequently |S| ≥ ϑ̄ᵏ.

*Proof.* C₇^{⊠k} is vertex-transitive, so ϑ·ϑ̄ = |V|. Then
- ϑ(G[S]) ≥ |S|/ϑ(Ḡ[S]) ≥ |S|/ϑ(Ḡ);
- summing over the parts gives ≥ ϑ(G);
- tightness forces equality in every part. ∎

**T2 — the fill equation.** A right component C₇^{⊠j} receives parts with weights r = |S|/7ᵏ. Its weight
polynomial Pⱼ(y) = Σ r·yᵏ has rational coefficients and Pⱼ(ϑ) = ϑʲ. So m divides yʲ − Pⱼ(y), and
Pⱼ(ρ) = ρʲ at all three roots ρ of m.

**T3 — two-sided.** Unless the component is refilled only by parts of C₇^{⊠j} totalling 7ʲ vertices (the
trivial case), it must receive parts from a strictly *higher* power and from a strictly *lower* power.

*Proof.* If every part comes from a power ≥ j, or every part from a power ≤ j, then yʲ − Pⱼ has at most one
sign change. By Descartes it then has at most one positive root, but m forces two: ϑ and 1.2741. ∎

**T4 — even jump.** Some part must come from a power j + e with e even and e ≥ 2.

*Proof.*
- Write wₑ for the share of ϑ(component) carried by parts from power j + e. The shares sum to 1.
- Evaluating the fill equation at the negative root (σ = −11.59/ϑ = −3.494) gives Σ wₑσᵉ = 1.
- Combining the two: Σ wₑ(σᵉ − 1) = 0.
- σᵉ − 1 > 0 only for even e ≥ 2. Every other offset contributes a negative term, so some even e ≥ 2
  must carry weight. ∎

**T5 — canonical fill.** The simplest nontrivial fill of a component C₇^{⊠j} is the minimal polynomial
itself:
- 7u vertices from powers j+2 and j+1 each;
- 7ʲ − 7u vertices from power j;
- u vertices from power j−1.

As a check on the weights: ϑ³/49 + ϑ²/7 + 1 = ϑ.

**T6 — small targets.** Components K₁ (j = 0) and C₇ (j = 1) admit only trivial refills.
- j = 0: there is no lower power, so T3 forbids any other fill.
- j = 1: every part has ϑ ≥ 1 and the total is ϑ < 4, so there are at most 3 parts. An exact enumeration
  over exponent sets up to 40 finds only the trivial refill [NUMERICAL]. The canonical fill fails because a
  7-vertex part of C₇^{⊠3} would have ϑ = 0.745 < 1.
- A proof for all exponents is still missing.

## 3. What this means

A finite proof of Θ = ϑ inside ℕ[C₇] needs a **ϑ-tight compression** as its basic building block:
- a subset S of C₇^{⊠(j+e)}, with e even and ≥ 2;
- S keeps the full ϑ of the complement power;
- S maps cohomomorphically into a C₇^{⊠j} that it shares, confusion-free, with parts from lower powers;
- the shares satisfy m's arithmetic.

The smallest possible case is a C₇^{⊠2} target (49 vertices) receiving:
- 7u vertices of parts from C₇^{⊠4} (each part ≥ 20 vertices) and 7u from C₇^{⊠3};
- 49 − 7u vertices from C₇^{⊠2};
- u vertices from C₇;
- with u ∈ {3, …, 7}.

The two outcomes:
- **If compressions are impossible:** no finite ℕ[C₇] certificate exists. Branch A would then need a
  genuinely infinite argument, and that is a theorem in its own right.
- **If one exists:** it is the first brick of a finite proof that Θ(C₇) = ϑ(C₇).

## 4. Theorem R7 — compressions are impossible; no finite ℕ[C₇] certificate exists [PROVED]

**Theorem R7.** Let A be any vertex-transitive graph; A = K₁ is allowed. Let L = ⊔ₖ aₖ·C₇^{⊠k} and
R = ⊔ⱼ bⱼ·C₇^{⊠j}. If the relation A⊠L ≤ A⊠R is true and ϑ-tight, then aₖ = bₖ for every k.

**Corollary.** No finite set of such relations proves Θ(C₇) ≥ ϑ(C₇).
- Every nontrivial true relation of this kind has Q(ϑ) > 0, where Q is the relation's polynomial (§1).
- Every finite set of them therefore leaves an interval [ϑ − ε, ϑ] uncut.
- In ℕ[C₇], even with a vertex-transitive catalyst, the best finite certificate stays strictly below ϑ.

Setting the corollary up: to force F(C₇) ≥ ϑ, the relations must cut out points arbitrarily close below
ϑ. With finitely many relations, a single one must be negative arbitrarily close below ϑ. It is ≥ 0 at ϑ,
because ϑ is a spectral point, so it is ϑ-tight. By the theorem it is then trivial, which is a
contradiction.

### Proof

Notation: ϑ̄ = 7/ϑ, r₂ = 1.27413 (the second positive root of m), λ = 3.5/ϑ = ϑ̄/2 = 1.054958.

1. **Parts.** Tightness and S6-5 give the parts of §2 T1. For a part S of A⊠C₇^{⊠k}:
   ϑ(part) = |S|·ϑ(A)·ϑᵏ/(|A|·7ᵏ).
   This uses vertex-transitivity of A⊠C₇^{⊠k}: ϑ·ϑ̄ = |V|, ϑ(H)ϑ(H̄) ≥ |V(H)|, and monotonicity of ϑ under
   induced subgraphs. Every target A⊠C₇^{⊠j} receives parts whose ϑ-values sum to ϑ(A)ϑʲ. ϑ(A) cancels.

2. **Conjugate condition.** Pⱼ(y) = Σ (|S|/(|A|7ᵏ))·yᵏ has rational coefficients and Pⱼ(ϑ) = ϑʲ. So
   m(y) = y³ + 7y² − 49y + 49 divides yʲ − Pⱼ, and Pⱼ(r₂) = r₂ʲ. In terms of the ϑ-shares w_e of parts
   coming from power j + e:
   Σ w_e = 1 and Σ w_e (r₂/ϑ)^e = 1.

3. **Clique-cover budget.** χ̄_f is a spectral point, so χ̄_f(parts) ≤ χ̄_f(A⊠C₇^{⊠j}) = (|A|/ω(A))·3.5ʲ.
   - Each part has χ̄_f ≥ |S|/ω ≥ |S|/(ω(A)2ᵏ).
   - Since 7/(2ϑ) = λ, this becomes Σ w_e λ^e ≤ 1.

4. **Farkas.** With α = 0.05, define h(e) = (λ^e − 1) + α((r₂/ϑ)^e − 1). Then h(e) > 0 for every e ≠ 0:
   - for e ≥ 1: h ≥ λ − 1 − α = 0.00496;
   - for e = −n with n ≥ 1: h ≥ n(α(ϑ/r₂ − 1) − ln λ) = 0.0267·n.

   By steps 2 and 3, Σ w_e h(e) = (Σ w_e λ^e − 1) + α·0 ≤ 0. Hence w_e = 0 for every e ≠ 0: every target is
   filled only from its own power, with exactly |A|·7ʲ vertices.
   - Verification (`verify/v_r7_no_certificate.py`): 50-digit margins for |e| ≤ 500 plus the analytic tail
     bounds; an independent HiGHS LP is infeasible on windows |e| ≤ 8 and |e| ≤ 15.

5. **Counting.** All the power-k material on the left lands in power-k targets on the right and fills them
   exactly. So aₖ = bₖ. ∎

### Calibration and meaning

- **C₅ works, as it must.** ϑ(C₅) = √5 has the conjugate −√5 and no second positive conjugate. The same
  system is feasible: the LP returns OPTIMAL. K̄₅ ≤ C₅⊠C₅ is the real finite certificate of Θ(C₅) = √5.
- **Why the difference.** ϑ(C₇) is a cubic with a second positive conjugate, 1.274 < ϑ. Any finite tight
  relation must then balance lower-power material with higher-power material (step 2), and higher-power
  material costs fractional-clique-cover budget at rate λ = 1.055 per dimension (step 3). The budget runs
  out.
- **Why χ̄_f matters.** Dropping the χ̄_f constraint makes the LP feasible again.
- **The answer to "why did C₅ close finitely and C₇ didn't".** It is a Galois fact about ϑ, at least within
  the semiring generated by the graph itself.
- **Consequences:**
  - The compression bricks of §2–3 do not exist.
  - The S6-4/S6-5 loophole is closed for ℕ[C₇], including any single vertex-transitive catalyst.
  - A proof of Θ(C₇) = ϑ(C₇), if one exists, must be either infinite (a limit argument) or a finite relation
    involving other graphs.
  - The first open extension is ℕ[C₇, C̄₇]. There nontrivial ϑ-tight relations do exist, for example
    K̄₇ ≤ C₇⊠C̄₇. That is the W32.3 complement lock, and it needs a two-variable version of this argument.

## 5. Theorem R8 — the Galois-curve theorem (two variables and beyond) [PROVED]

### Statement

Hypotheses:
- 𝒢₀ is a finite family of vertex-transitive graphs containing C₇.
- K is a number field containing every ϑ(G) for G ∈ 𝒢₀.
- σ: K → ℝ is a field embedding with σ(ϑ(C₇)) = r₂ = 1.27413 and σ(ϑ(G)) > 0 for every G ∈ 𝒢₀.

Definitions:
- d_G := ln(ϑ(G)/σ(ϑ(G)))/τ*, where τ* = ln(ϑ/r₂) = 0.95703. This makes d_{C₇} = 1.
- The **Galois curve** f(τ) assigns to each G the value ϑ(G)·e^{−τ·d_G}, for 0 ≤ τ ≤ τ*.

**Theorem R8.** Every true relation L ≤ R in ℕ[𝒢₀] (disjoint unions of strong products of members of
𝒢₀) satisfies:
- Q(f(τ)) ≥ 0 for all τ ∈ [0, τ*], if it is ϑ-tight;
- Q(f(τ)) > 0 for all τ ∈ [0, τ₀), for some τ₀ > 0, if it is not ϑ-tight.

Here Q is the relation's polynomial in the values (F(G))_{G∈𝒢₀}.

**Consequence.** No finite set of relations in ℕ[𝒢₀] certifies Θ(C₇) ≥ ϑ(C₇): every point f(τ) with
0 < τ < min τ₀ satisfies all of them and has C₇-value ϑe^{−τ} < ϑ.

### Proof

1. **Parts.** As in T1, a ϑ-tight relation splits each left component M (a vertex-transitive monomial)
   into parts S, each going to one target T. Each part has ϑ(S) = (|S|/|V(M)|)·ϑ(M) — vertex-transitivity
   of M is all this uses — and Σ_{parts→T} ϑ(S) = ϑ(T).

2. **Exact identity along the curve.** Write each part's share as w = ϑ(S)/ϑ(T) and its offset as
   e = d_M − d_T. Since every monomial takes the value ϑ(M)e^{−τ d_M} on the curve,
   Q(f(τ)) = Σ_T ϑ(T)·e^{−τ d_T}·(1 − Σ_{parts→T} w·e^{−τe})   for every τ.

3. **The conjugate pins the far end.** Apply σ to the identity Σ (|S|/|V(M)|)ϑ(M) = ϑ(T), which has
   rational coefficients. Positivity of σ makes σ(ϑ(M))/ϑ(M) = e^{−τ* d_M}, so Σ w·e^{−τ* e} = 1.

4. **Convexity.** g_T(τ) = Σ w·e^{−τe} is convex in τ, with g_T(0) = 1 = g_T(τ*). Hence g_T ≤ 1 on
   [0, τ*], and every bracket in step 2 is ≥ 0.

5. **Non-tight relations.** If the relation is not ϑ-tight, then Q(θ) > 0, and continuity gives the
   positive τ₀. ∎

### Scope and calibration

- **Covered (σ can be chosen positive):**
  - C₇, C̄₇ and all products C₇^a ⊠ C̄₇^b; on these σ gives 7ᵇ·r₂^{a−b} > 0;
  - C₅ (σ fixes √5, since ℚ(√5) and ℚ(ϑ₇) = ℚ(cos 2π/7) are linearly disjoint);
  - G₂₇, S₂₇, perfect graphs and Kneser graphs (rational ϑ);
  - Paley graphs (√q);
  - any graph whose ϑ-field is linearly disjoint from ℚ(cos 2π/7);
  - vertex-transitive catalysts with such ϑ.
- **Not covered:**
  - non-vertex-transitive graphs, for example the 42-vertex ϑ-cores of C₇⊠C₇ and other induced subgraphs (step 1 fails);
  - vertex-transitive graphs whose ϑ lies in a field tied to ℚ(ϑ₇) so that every admissible σ makes some value negative.
- **C₅ sanity check.** K̄₅ ≤ C₅² and K̄₇ ≤ C₇⊠C̄₇ are ϑ-tight. On the curve they have Q ≡ 0, as the
  theorem predicts. The hypothetical R_q of S6-4 would have Q(f(τ)) = m(ϑe^{−τ}) < 0 for τ ∈ (0, τ*). R8
  therefore re-proves that R_q is false.
- **Relation to earlier results.** R8 contains S6-3 (product relations) and R7's corollary, and it closes
  the S6-4/S6-5 ⊔-loophole for every family covered above. It does not use χ̄_f. R7's stronger
  "tight ⇒ trivial" does.

### What this means

- **A finite proof of Θ(C₇) = ϑ(C₇)**, if one exists, must use a **non-vertex-transitive gadget**. An
  induced subgraph such as a ϑ-core is the natural candidate. The alternative is a vertex-transitive graph
  whose ϑ is Galois-entangled with cos(2π/7) in a sign-changing way. Otherwise the proof must be infinite.
- **Why Θ(C₅) closed finitely.** ϑ(C₅) = √5 has no positive conjugate below it, so its Galois curve is
  trivial (d_{C₅} = 0).
- **Reformulation [lead synthesis].** For C₇ the curve is a one-parameter family of assignments that
  survives every finite VT relation set. Θ(C₇) = ϑ(C₇) holds iff infinitely many non-tight relations (codes,
  in the end) cut the curve arbitrarily close to θ.

## 6. The gadget case (non-vertex-transitive graphs) — partial results

**Where R8 can fail.** Vertex-transitivity enters R8 only through step 1. That step is used for *left-hand
sources*: the parts of a vertex-transitive source carry the source's own Galois twist. A non-VT gadget G
used as a source can split tightly into parts whose twists d_P differ. On the source side the convexity in
step 4 then runs the wrong way:
- Σ ϑ(P)e^{−τ d_P} ≤ ϑ(G)e^{−τ d_G} on [0, τ*].
- A relation that uses such a split could cut the Galois curve.

Gadgets used only as right-hand targets remain harmless: step 4 needs only the targets' twists. [PROVED]

**G0 — equivalent gadgets are harmless [PROVED].** Suppose a gadget G satisfies both M ≤ G and G ≤ M for
some vertex-transitive M. Then F(G) = F(M) for every spectral point F, and composing cohomomorphisms
rewrites any relation using G as one using M, with the same polynomial. R8 then applies.

**G1 — the ϑ-cores of C₇⊠C₇ are not equivalent to C₇⊠C₇ [VERIFIED].**
- χ̄_f(core) = 12.000000 for the 45-, 42- and 44-vertex cores, with primal and dual LP agreeing.
- χ̄_f(C₇⊠C₇) = 12.25.
- χ̄_f is a spectral point, so C₇⊠C₇ ≤ core is impossible. (A direct 60-second CP-SAT fold search returned
  UNKNOWN; the χ̄_f argument settles it.)
- The cores sit strictly below C₇⊠C₇ in the preorder, while having the same ϑ.

**G2 — cores cannot be tightly filled from powers of C₇ [PROVED].**
- Statement: no ϑ-tight relation can fill a gadget target G from parts of C₇-powers alone when
  ϑ(G) = c·ϑʲ with c rational and χ̄_f(G) < c·3.5ʲ.
- Proof: R7's per-target Farkas argument with budget χ̄_f(G)/(c·3.5ʲ) < 1. The contradiction
  0 ≤ Σ w_e h(e) ≤ (budget − 1) < 0 holds even for the trivial share vector.
- Application: the cores (c = 1, j = 2, budget 48/49) can only be filled tightly from *other gadgets*.
  - This uses ϑ(core) = ϑ² *exactly*, which is numerical (agreement 2e-11). If it were only approximate,
    the cores would not be ϑ-tight with C₇⊠C₇ at all.

**G3 — χ̄_f cannot police fractional twists [PROVED, first order].**
- R7's Farkas margin depended on integer offsets e. Fractional offsets do arise: for example
  ϑ(part) = ϑ² − ϑ has twist ≈ 3.23.
- For real e near 0, h(e) ≈ e(ln λ − α·τ*), so no single α gives h > 0 on both sides.
- So the χ̄_f budget cannot rule out gadget parts with fractional twists.

**The remaining finite door, stated exactly.** A finite certificate of Θ(C₇) = ϑ(C₇) must include:
- a non-VT gadget used as a *source*, whose tight split has parts with *dispersed, non-integer Galois
  twists*;
- by G2, a chain of gadgets that feed each other, because gadgets with a χ̄_f deficit cannot be built
  tightly from C₇-powers.

Closing this door would need a new monotone quantity that controls twist dispersion of tight splits: a
"Galois-weighted ϑ" for non-VT graphs. Exploiting it would need a tight split of a core into parts with
dispersed twists. Both are open.

## 7. Twist control: the no-arbitrage form, elimination of one-sided gadgets, and the cancellation door

**N1 — first-order form [PROVED].**
- Along a curve Φ_τ with Φ_τ(G) = ϑ(G)(1 − τ d_G + o(τ)), a ϑ-tight relation survives to first order *if*, for
  every target T, the ϑ-weighted average twist of its incoming parts is ≥ d_T.
  - [Corrected in review: "iff" was overstated.] The exact first-order condition is a transport
    condition: part values may be redistributed freely within each source. So the relation survives iff, in
    every connected component of the source–target graph, Σ D(sources) ≤ Σ D(targets). Each part is valued at its
  source's twist; a non-VT source may use any twist on its parts that keeps their weighted average ≤ its own.
- Vertex-transitive monomials have Galois-fixed twists (R8). Gadget twists are free.
- So a finite certificate needs an *arbitrage*: a set of tight relations for which no choice of gadget
  prices satisfies every target.

**G4 — gadgets used linearly and one-sidedly are eliminable [PROVED].**
- *Setting:* the vertex-transitive graphs satisfy R8's hypotheses. A gadget g appears in every monomial
  with degree ≤ 1 and no other gadget, and in each relation on one side only.
- *Statement:* along the Galois curve near θ, some value of F(g) satisfies every relation. Iterating this,
  gadgets that can be eliminated one at a time without any of them ending up on both sides of a relation are
  harmless.
- *Proof:*
  1. On the curve, each relation gives an upper bound on g (g on the left) or a lower bound (g on the right).
     A relation with g on the left whose bound is negative reduces, by dropping its g-terms, to a VT relation
     A ≤ C. R8 makes that ≥ 0, so every upper bound is ≥ 0.
  2. One-dimensional infeasibility means some pair conflicts: s, A ≤ g⊠B ⊔ C, against r, g⊠B′ ⊔ A′ ≤ C′.
  3. Multiply s by B′ and r by B: B′⊠A ≤ g⊠B⊠B′ ⊔ B′⊠C and g⊠B′⊠B ⊔ B⊠A′ ≤ B⊠C′. The g-terms
     coincide exactly, so the cohomomorphisms compose: B′⊠A ⊔ B⊠A′ ≤ B′⊠C ⊔ B⊠C′, a true VT relation.
     Its polynomial is B(C′ − A′) + B′(C − A). [Corrected in review: the first version had the multipliers
     swapped.]
  4. Its polynomial is negative exactly when the two bounds conflict. R8 gives a τ₀ for each of the finitely
     many pairs, and below that the bounds are consistent. ∎
- *Corollary:* every gadget used only on one side across the whole certificate can be removed or made slack.

**The exact remaining door: non-cancellation.** Elimination breaks only when a gadget sits on *both sides
of one relation*, catalytically (G⊠X ⊔ Y ≤ G⊠Z ⊔ W), or appears nonlinearly (G⊠G, G⊠H).
- Every spectral point cancels G, but the exact cohomomorphism preorder does not: G ⊔ X ≤ G ⊔ Y does not
  imply X ≤ Y.
- So a finite certificate of Θ(C₇) = ϑ(C₇) must use a **non-VT gadget catalytically or nonlinearly** inside
  a ϑ-tight relation.
- The twist-controlling statement that would close every finite route: an *exact cancellation law at ϑ*.
  If G⊠X ⊔ Y ≤ G⊠Z ⊔ W is ϑ-tight with X, Y, Z, W vertex-transitive, the corresponding VT polynomial
  inequality should hold along the Galois curve.
- **Simplest unresolved test case:** a pure catalytic certificate G⊠L ≤ G⊠R with L, R ∈ ℕ[C₇] and G a
  ϑ-core of C₇⊠C₇. R8 does not apply because the components G⊠C₇^{⊠k} are not vertex-transitive.

## 8. The catalytic case: reduction to an extension problem for monotone derivations

**C1 — the ϑ-cores are not ϑ-balanced [VERIFIED]** (CLARABEL, primal and dual agree to 1e-7).

| core size | ϑ(G) | ϑ(Ḡ) | ϑ(G)·ϑ(Ḡ) | vertices |
|---|---|---|---|---|
| 42 | 11.0069160 | 4.0710129 | 44.809 | 42 |
| 45 | 11.0069160 | 4.2246140 | 46.500 | 45 |
| 44 | 11.0069158 | 4.2310894 | 46.571 | 44 |

So the shortcut fails.
- **The shortcut:** for ϑ-balanced graphs (ϑ(H)ϑ(H̄) = |V(H)|), R8's step 1 holds verbatim. Balance is preserved under ⊠, so R8 extends to catalytic relations with a *balanced* catalyst, with no positivity condition on the catalyst [PROVED].
- **Why it fails here:** the cores are not balanced.

**C2 — what a catalytic cut needs [PROVED].** Let G⊠L ≤ G⊠R be ϑ-tight, and let k_P, j_T be the C₇-exponents of a part's source and target. Then

d/dτ Q(ϑe^{−τ})|₀ ∝ Σ_parts ϑ(P)(k_P − j_T).

So the relation cuts the curve at first order iff ϑ-mass flows, on balance, from lower into higher powers: net *expansion*. For vertex-transitive sources, Galois and Jensen forbid net expansion (R8). For the cores, parts have ϑ(P) = W_G(P)(ϑ/7)ᵏ, where W_G is the mass that every optimal weighting in the face of TH(G) gives to the part. Those masses need not be rational multiples of ϑ(G), so the Galois step does not apply.

**C3 — the right object: a monotone derivation at ϑ [PROVED reformulation].**
- *Definition:* D: graphs → ℝ with
  - D(a⊔b) = D(a) + D(b);
  - D(a⊠b) = D(a)ϑ(b) + ϑ(a)D(b);
  - D(a) ≤ D(b) whenever a ≤ b with ϑ(a) = ϑ(b).
- *Equivalent form:* ϑ + εD is a monotone homomorphism into the lexicographically ordered dual numbers ℝ₊[ε]/(ε²).
- *Catalysts cancel:* if G⊠a ≤ G⊠b is ϑ-tight, then ϑ(G)(D(b) − D(a)) ≥ 0.
- *What we have so far:*
  - On vertex-transitive graphs (with R8's positivity), the Galois twist D(G) = −ϑ(G)·ln(ϑ(G)/σϑ(G))/τ* is such a derivation, with D(C₇) = −ϑ(C₇).
  - The naive extension of that formula to non-VT graphs is *anti-monotone* under tight splits. By the log-sum inequality, Σϑ(P)d_P ≥ ϑ(G)d_G, which is G3 in general form.
- **Conclusion [corrected in review]:**
  - *If* the Galois derivation extends from vertex-transitive graphs to a monotone ϑ-derivation on all graphs, then every finite certificate route (exact or catalytic, any gadgets) is closed at first order.
  - The converse does not follow. A finite obstruction to the extension only rules out curves whose vertex-transitive derivative is the Galois one. A real certificate must rule out every direction into the wedge.

**C4 — the literature, checked 2026-12-15.**
- T. Fritz, *Abstract Vergleichsstellensätze for preordered semifields and semirings II*, arXiv:2112.05949 (v5, Feb 2026), Thm 7.1. Catalytic certificates exist under:
  - *strict* inequalities at every non-degenerate monotone homomorphism, and
  - monotone derivations at *degenerate* homomorphisms.
- Part I (arXiv:2003.13835), Thm 7.17: monotone homomorphisms into ℝ₊ or the tropical reals extend from any subsemiring.
- Neither covers our case: equality at the non-degenerate point ϑ, with a derivation at that point. That is the boundary case of Fritz's theory. As far as this search shows, an extension theorem for monotone derivations at a non-degenerate point (lex-dual-number codomain) is not in the literature.
- **Next:** try to prove one by adapting Part I's proof of Thm 7.17 (compactness plus separation) to the lex-dual-number codomain, or find the obstruction.

## 9. Proof attempt for the extension theorem: a reduction, and the Galois-entropy candidate

**Theorem E — reduction [PROVED].** Setting: T is the vertex-transitive subsemiring (R8's hypotheses) and
D₀ is the Galois derivation on T.

*Statement [scope corrected in review]:* D₀ extends from T to a single one-graph extension T[G] iff the
**catalytic cancellation lemma at ϑ** holds for T[G], up to the realisability caveat below. A global
extension by Zorn needs the lemma relative to every intermediate extension T′[G], not only T[G]. That lemma says: for every ϑ-tight relation r in a one-graph extension T[G], if the
G-derivative Δβ_r of r at ϑ vanishes, then Δα_r ≥ 0. Here Δα_r is r's D₀-part, which is independent of D(G).

*Proof:*
- **Zorn.** It suffices to extend one graph at a time: compatible extensions form a chain-complete poset.
- **The constraints.** On T[G], D is fixed by c = D(G) through the Leibniz rule. Each tight relation
  imposes Δα_r + c·Δβ_r ≥ 0.
- **Rows with Δβ ≠ 0** are lower or upper bounds on c. Take a conflicting pair r₁ (Δβ₁ > 0) and r₂
  (Δβ₂ < 0). Multiply r₁ by s and r₂ by s′, with s, s′ ∈ T chosen so that ϑ(s)Δβ₁ + ϑ(s′)Δβ₂ = 0.
  - Exact cancellation needs the ratio of the two multipliers' ϑ-values to equal −Δβ₂/Δβ₁. That ratio is
    available whenever the coefficients are realised as graphs, as in G4's cross-multiplication.
  - The result is a tight relation with Δβ = 0 and Δα < 0, so it violates the lemma.
  - Conversely, the lemma excludes all such conflicts. Rows with Δβ = 0 are exactly the lemma's
    hypothesis. ∎
- **Caveat:** the cross-multiplication step needs the coefficients to be graph-realisable. Where they come
  only from real numbers, the reduction holds up to this realisability.

So the extension theorem is *equivalent* to the catalytic and zero-derivative case. It is not a separate
route around it.

**Galois entropy — candidate invariant [PROVED properties; definition incomplete].**
- *Definition:* for G with an algebraic optimal weighting x in F_G = {x ∈ TH(G) : Σx = ϑ(G)} and σ(x_v) > 0,
  J(G) := Σ_v x_v ln(x_v/σ(x_v)).
- *Exact additivity under tight splits.* Tightness forces ϑ(P) = x(P) for every optimal x. The restriction
  x|_P lies in TH(P), so it is optimal for P, and J(G) = Σ_P J(P). The log-sum loss of G3 disappears.
- *Matches Galois on VT:* J(C₇^{⊠k}) = kτ*ϑᵏ for uniform x.
- *Push-forward [proof clarified in review]:* a ϑ-tight cohomomorphism f: a → b maps F_a into F_b.
  - Take w ∈ TH(b̄). It comes from an orthonormal representation u of b̄'s complement-type, with u_t ⊥ u_s
    whenever t, s are distinct and non-adjacent in b.
  - Its pull-back u_{f(v)} is orthogonal on pairs that are distinct and non-adjacent in a, because f is a
    cohomomorphism. So f^*w ∈ TH(ā).
  - Hence ⟨f_*x, w⟩ = ⟨x, f^*w⟩ ≤ 1 for all w, so f_*x ∈ TH(b) by the antiblocker, with total ϑ(a) = ϑ(b).
- *Optimal weightings:* they are exactly x = ϑ·diag(B) over optimal B of the max-form SDP. The KKT
  condition (tI − J − Z)B = 0, with Z supported on edges, gives (B1)_i = ϑB_ii. That makes
  x_i = (B1)_i²/(ϑB_ii) = ϑB_ii. The converse construction is p_v = (d·b_v)b_v/√ϑ.
- *Gap:* J needs a canonical optimal weighting. Faces are usually large (dim 132 for C₇⊠C₇), and σ is not
  continuous, so J cannot simply be optimised over the face. A σ-compatible canonical point of the face is
  the missing ingredient.

**Unification [lead synthesis].**
- A monotone ϑ-derivation D with D(C₇) < 0 on all graphs is a *first-order Branch-B object*. It is an
  infinitesimal deformation of ϑ that respects every ϑ-tight relation but not necessarily non-tight ones
  (codes).
- So proving "no finite certificate of Θ = ϑ" and constructing an infinitesimal Θ < ϑ object are the same
  task.
- This is the precise point where the two branches meet: the boundary case of Fritz's Vergleichsstellensatz
  at ϑ.

## 10. Theorem R9 — Galois entropy, a monotone ϑ-derivation [PROVED, under admissibility]

### Definitions

- F_G = {x ∈ TH(G) : Σx = ϑ(G)}, the optimal ϑ-weighting face. Optimal weightings are x = ϑ·diag(B) for
  optimal B of the max-form SDP.
- A_G is the affine hull of F_G. It is semialgebraic over ℚ, hence defined over real algebraic numbers.
- Fix a number field K over which every affine hull in play is defined, together with a real embedding
  σ: K → ℝ such that σ(ϑ(C₇)) = r₂.
- **Galois entropy:**
  J(G) := inf { D(x‖z) : x ∈ F_G, z ∈ A_G^σ, z ≥ 0 },  D(x‖z) = Σ x_v ln(x_v/z_v).
  - This is a convex program, because D is jointly convex.
  - It matches the naive "x versus σ(x)": K is dense in K⊗ℝ, so pairs (x′, σx′) are dense among the pairs
    (x, z) with z in the conjugate affine set.
- **Admissible:** G is admissible if J(G) < ∞, i.e. some x ∈ F_G and z ∈ A_G^σ have z ≥ 0 and
  supp x ⊆ supp z.

### Properties [PROVED]

**(1) Monotone under every ϑ-tight cohomomorphism f: a → b, for all graphs:** J(b) ≤ J(a).
- f_*F_a ⊆ F_b, by the pairing and antiblocker argument of §9.
- f_* is a rational linear map, so f_*A_a^σ ⊆ A_b^σ.
- D does not increase under aggregation (log-sum, for unnormalised measures).

**(2) Additive on ⊔:** faces and affine hulls are products.

**(3) Galois on vertex-transitive graphs:** for vertex-transitive M with σ-positive ϑ, J(M) = ϑ(M)·ln(ϑ(M)/σϑ(M)).
- Lower bound: log-sum with Σx = ϑ(M) and Σz = σϑ(M). The hyperplane Σx = ϑ(M) contains A_M and is
  defined over K.
- Attained: by uniform x and z = (σϑ/ϑ)x.
- In particular J(C₇^{⊠k}) = kτ*ϑᵏ.

**(4) Exact Leibniz rule for a gadget times a vertex-transitive graph:** J(G⊠M) = ϑ(M)J(G) + ϑ(G)J(M).
- "≤": product points x⊗u, z⊗σ-u.
- "≥" (pairing lemma): for x ∈ TH(G⊠M) and w = (1/ϑ(M))·1 ∈ TH(M̄),
  - (Σ_m x_{gm}/ϑ(M))_g ∈ F_G. This holds because TH(Ḡ)⊗TH(M̄) ⊆ TH(complement of G⊠M), via tensoring
    orthonormal representations, and then taking antiblockers.
  - The z-marginal lies in σϑ(M)·A_G^σ, by the same rational linear map.
  - Data processing on the G-coordinate then gives ϑ(M)[D(x̃‖z̃) + ϑ(G)ln(ϑ(M)/σϑ(M))].

**Consequence.** Take the relations whose components each contain at most one gadget factor; this
includes the catalytic case G⊠L ≤ G⊠R with L, R ∈ ℕ[𝒢₀]. If every gadget is admissible, then
D := −J/τ* is a monotone ϑ-derivation with D(C₇) = −ϑ(C₇). Hence no such relation, and no finite set of
them, cuts the Galois curve at first order. This closes the catalytic door for admissible catalysts.

### The concrete core [NUMERICAL]

For the 42-vertex ϑ-core of C₇⊠C₇:
- **The optimal weighting face appears to be a single point x*** (numerical evidence, not proved). Spans of random linear functionals
  over the δ-optimal face scale like √δ: 0.034 at 10⁻⁵ and 0.015 at 10⁻⁶. The vertex-transitive control
  C₇⊠C₇ has span 0.66 at 10⁻⁷.
- **x* has 22 distinct values,** in 1 + 1 + 20×2 classes, from 0.0118 to 0.4469.
- **No small-height ℚ(ϑ) relation exists at this precision.** PSLQ at about 1e-6 returns only
  noise-level relations, with coefficients around 100. A genuine relation with coefficients ≲ 10 would have
  shown up first. This is evidence, not proof, that x* lies outside ℚ(ϑ).
- **So the core's canonical weighting lives in a larger number field.** Its admissibility asks whether some
  real embedding extending ϑ₇ ↦ r₂ keeps all 42 coordinates positive. Deciding that needs an exact
  algebraic solution of the core's ϑ-SDP. That is not a small computation.

### The finite question, now

A finite certificate of Θ(C₇) = ϑ(C₇) must use at least one of:
- a **Galois-inadmissible** gadget, whose optimal-face conjugate has no nonnegative point;
- a monomial with **two or more gadget factors**, where the Leibniz rule for gadget × gadget is unproved;
- a gadget field with **no real embedding** extending ϑ₇ ↦ r₂;
- **[added in review]** a gadget relation that is *first-order neutral*, D(R) = D(L), and cuts at second
  order. R9 is a first-order statement; only the vertex-transitive case, R7/R8, is exact to all orders.

Everything else is closed: R7/R8 exactly, and R9 at first order.


## 11. End-to-end review (lead, 2026-12-15)

Every proof was re-derived line by line. Verdicts:

| Item | Verdict |
|---|---|
| §0 corrections | correct |
| T1–T5 | correct |
| T6 | numerical, as labelled |
| **R7** | **correct**: parts, conjugate identity, χ̄_f budget, Farkas margins, counting, corollary logic |
| **R8** | **correct**: exact identity along the curve, conjugate step, convexity, scope list |
| G0, G1 | correct |
| G2 | correct, given exact ϑ(core) = ϑ², which is numerical |
| G3 | correct as a first-order observation |
| N1 | **overstated "iff"**, corrected: the per-target condition is sufficient; the exact condition is a transport condition |
| G4 | **typo in the composed relation** (multipliers swapped), corrected; the logic stands |
| C1, C2 | correct |
| C3 | **overstated "iff"**, corrected to one direction |
| Theorem E | **scope overstated**, corrected: single-step reduction only; Zorn needs the lemma relative to intermediate extensions; realisability caveat stays |
| **R9 (1)–(4)** | **correct**: push-forward via the antiblocker pull-back, conjugate affine hulls via rational maps, log-sum, Galois on VT, Leibniz for gadget × VT via the pairing lemma |
| R9 consequence | correct at first order |
| R9 remaining-door list | **was missing second-order cuts**, added |
| Core numerics | **wording softened** to "appears unique" and "no small-height ℚ(ϑ) relation at 6-digit precision" |

**Net standing.**
- **Proved exactly:** no finite relation among vertex-transitive graphs with positive Galois conjugate
  certifies Θ(C₇) = ϑ(C₇). That is R7 and R8.
- **Proved at first order:** catalytic and one-gadget-per-monomial relations with Galois-admissible gadgets
  cannot either (R9).
- **Open:** inadmissible gadgets, gadget × gadget monomials, fields without a compatible real embedding, and
  second-order cuts.

## 12. Theorem R10 — the Galois affinity: an exact curve that closes the second-order door [PROVED, under admissibility]

### Definition

Setting as in R9: a field K and a real embedding σ with σ(ϑ₇) = r₂. For s ∈ [0,1]:

Φ_s(G) := sup { Σ_v x_v^{1−s} z_v^{s} : x ∈ F_G, z ∈ A_G^σ, z ≥ 0 }.

**Admissible (weakened):** A_G^σ ∩ ℝ_{≥0}^V ≠ ∅. The supremum is over a compact set, because Σz = σϑ(G) is
fixed on A_G^σ and z ≥ 0.

### Properties [PROVED]

**(a) Endpoints and continuity.** Φ₀(G) = ϑ(G). For every graph, Φ_s(G) ≤ (Σx)^{1−s}(Σz)^s =
ϑ(G)^{1−s}σϑ(G)^s, by Hölder. Together with the value ≥ the value at any fixed admissible pair, this gives
Φ_s → ϑ(G) as s → 0.

**(b) Galois on vertex-transitive graphs.** Φ_s(M) = ϑ(M)^{1−s}σϑ(M)^s.
- The Hölder bound is attained by uniform x and z = (σϑ/ϑ)x.
- This is R8's curve at s = τ/τ*.
- Φ_s(C₇) = ϑ^{1−s}r₂^s, which is < ϑ for s > 0.

**(c) Monotone under every ϑ-tight cohomomorphism f: a → b, at every s, for all graphs:** Φ_s(a) ≤ Φ_s(b).
- (f_*x, f_*z) is admissible for b (R9 (1)).
- (x, z) ↦ x^{1−s}z^s is jointly concave and positively 1-homogeneous, hence superadditive. That is
  Hölder: (a+b)^{1−s}(c+d)^s ≥ a^{1−s}c^s + b^{1−s}d^s.
- So merging fibres does not decrease the affinity.

**(d) Additive on ⊔:** faces and hulls are products, so the supremum separates.

**(e) Exactly multiplicative for gadget × vertex-transitive:** Φ_s(G⊠M) = Φ_s(G)Φ_s(M).
- "≥": product points x⊗u, z⊗σu.
- "≤": Hölder within each row gives Σ_m x_{gm}^{1−s}z_{gm}^s ≤ (Σ_m x_{gm})^{1−s}(Σ_m z_{gm})^s. The row sums
  are ϑ(M)x̃_g and σϑ(M)z̃_g, with x̃ ∈ F_G and z̃ ∈ A_G^σ, by the pairing lemma of R9 (4). Hence
  Σ ≤ ϑ(M)^{1−s}σϑ(M)^s·Σ_g x̃^{1−s}z̃^s ≤ Φ_s(M)Φ_s(G).
- Gadget × gadget is only supermultiplicative, by product points. That is enough on the *left* side of a
  relation, not on the right.

**(f) Contains R9.** d/ds Φ_s(G)|₀ = −J(G), by Danskin over the compact admissible set: every admissible
pair is optimal at s = 0.

### Theorem R10

Take a finite family of graphs consisting of:
- vertex-transitive generators with σ-positive ϑ;
- admissible gadgets.

Consider any finite set of true relations whose components are monomials with at most one gadget factor.
Gadget × gadget monomials are also allowed on left-hand sides.

The point s ↦ (Φ_s(G))_G satisfies:
- every ϑ-tight relation, for all s ∈ [0,1];
- every non-tight relation, for all small s > 0.

At this point the C₇-value is ϑ^{1−s}r₂^s < ϑ. Hence **no such finite set certifies Θ(C₇) ≥ ϑ(C₇), to all
orders.**

### Checks

- K̄₇ ≤ C₇⊠C̄₇: Φ_s(C₇)Φ_s(C̄₇) = 7 for all s, so the relation stays tight along the curve.
- K̄₅ ≤ C₅²: Φ_s(C₅) = √5 for all s.
- Non-tight codes such as K̄₃₆₇ ≤ C₇^{⊠5} hold only for s ≲ 0.018. That is consistent: Φ_s is not a spectral
  point, only a curve that survives every finite set.

### The finite question after R10

A finite certificate of Θ(C₇) = ϑ(C₇) must use at least one of:
- a gadget with **A_G^σ ∩ ℝ_{≥0}^V = ∅**, for every compatible real σ;
- a **gadget × gadget monomial on a right-hand side**;
- a gadget field with **no real embedding** extending ϑ₇ ↦ r₂.

Second-order cuts are closed (R10 ⊇ R9).


## 13. Theorem R11 — multiplicativity with a Galois-proportional factor [PROVED]

### Key lemma: row sums work for every graph

**Lemma.** For any graphs G and H, and any x ∈ F_{G⊠H},

  (Σ_h x_{gh}/ϑ(H))_g ∈ F_G.

*Proof.*
- TH(H̄) is the antiblocker of TH(H).
- ⟨y, (1/ϑ(H))·1⟩ = Σy/ϑ(H) ≤ 1 for every y ∈ TH(H), since ϑ(H) = max Σ over TH(H). So (1/ϑ(H))·1 ∈ TH(H̄)
  for every H.
- The pairing lemma (R9 (4)) then puts the weighted row sums in TH(G), and their total is
  ϑ(G)ϑ(H)/ϑ(H) = ϑ(G). ∎

**z-side.** The row-sum map is rational. It sends A_{G⊠H} into ϑ(H)·A_G, hence A_{G⊠H}^σ into σϑ(H)·A_G^σ
(this needs σϑ(H) > 0).

*Correction to R9 (4) and R10 (e):* vertex-transitivity of M was never needed for the row-sum step. It was
used only to evaluate Φ_s(M), and J(M).

### Two bounds, for any graphs

- **(U)** Φ_s(G⊠H) ≤ Φ_s(G)·ϑ(H)^{1−s}σϑ(H)^s. Apply Hölder within each G-row, then the lemma.
- **(L)** Φ_s(G⊠H) ≥ Φ_s(G)·Φ_s(H). Use product points; A_G^σ ⊗ A_H^σ ⊆ A_{G⊠H}^σ.

### Galois-proportional graphs

**Definition.** H is *Galois-proportional* if F_H contains a point x with x/ϑ(H) ∈ ℚ^V.

For such H:
- σ(x) = (σϑ(H)/ϑ(H))·x lies in A_H^σ and is nonnegative, so H is admissible.
- Hölder is attained, so Φ_s(H) = ϑ(H)^{1−s}σϑ(H)^s and J(H) = ϑ(H)ln(ϑ(H)/σϑ(H)).
- Every vertex-transitive graph is Galois-proportional: take the uniform point.

### Theorem R11

If H is Galois-proportional, then Φ_s(G⊠H) = Φ_s(G)·Φ_s(H) for every G. Take (U) and (L) together.

### Upgrade of R10

The exact-curve theorem now holds for finite certificates in which:
- every **right-hand** component is a product of any number of Galois-proportional factors and at most one
  non-proportional gadget;
- **left-hand** components are unrestricted, because only supermultiplicativity (L) is needed there.

### What remains of gadget × gadget

Right-hand components with **two or more non-proportional gadgets**. There only (L) is available.
- The obstruction is concrete: F_{G⊠H} can be strictly larger than conv(F_G ⊗ F_H). C₇⊠C₇'s large face over
  C₇'s single point is an example.
- Row sums retain only one factor's structure.
- The 42-core is evidently *not* Galois-proportional: at 6-digit precision, no relation a·x_v = b·ϑ² with
  small a, b. So right-hand products of two such cores are a concrete instance of this door.

### The finite question after R11

A finite certificate of Θ(C₇) = ϑ(C₇) must use at least one of:
- a gadget with A_G^σ ∩ ℝ_{≥0}^V = ∅ for every compatible real σ;
- a right-hand monomial with **two or more non-Galois-proportional gadget factors**;
- a gadget field with no real embedding extending ϑ₇ ↦ r₂.


## 14. Gadget × gadget: conditional multiplicativity, and why the last door is probably real

### Dual formula [PROVED]

Weighted AM–GM gives x^{1−s}z^s = inf_u [(1−s)e^{su}x + s e^{(s−1)u}z], with equality at e^u = z/x. The
admissible (x, z) set is compact and convex, and the objective is convex in u, so Sion's minimax applies:

  Φ_s(G) = inf_u [ (1−s)·h_{F_G}(e^{su}) + s·h_{Z_G}(e^{(s−1)u}) ],

where h_S(a) = sup_{y∈S}⟨a, y⟩ and Z_G = A_G^σ ∩ ℝ_{≥0}^V. At a saddle, u* = ln(z*/x*) and both support
functions equal Φ_s(G).

### Theorem R12 — conditional multiplicativity [PROVED, modulo the cited standard fact]

Write a* = e^{su*} and b* = e^{(s−1)u*}, and the same with primes for H.

Suppose both conditions hold:
- **(★x)** The weighted Lovász number ϑ(G, a*) = h_{TH(G)}(a*) is attained on F_G, and likewise for H.
- **(★z)** h_{Z_{G⊠H}}(b*⊗b′*) ≤ h_{Z_G}(b*)·h_{Z_H}(b′*).

Then Φ_s(G⊠H) = Φ_s(G)Φ_s(H).

*Proof.*
- Evaluate the dual at u*⊕u′*.
- x-side: F_{G⊠H} ⊆ TH(G⊠H). Weighted ϑ is multiplicative for product weights (Lovász; Knuth 1994), so
  h_{F_{G⊠H}}(a*⊗a′*) ≤ ϑ(G,a*)ϑ(H,a′*). By (★x) this equals Φ_s(G)Φ_s(H).
- z-side: (★z).
- Combined with (L) from §13. ∎

**Cases where (★) holds:**
- vertex-transitive and Galois-proportional factors: u* is constant;
- disjoint unions of such factors: by additivity.

This recovers R11.

### Why (★) is expected to fail for connected non-proportional gadgets [lead analysis, not proved]

- For such gadgets u* is non-constant.
- **(★x):** TH(G) is a curved spectrahedral shadow. Tilting the weights from 1 to a* = 1 + O(s) generically
  moves the weighted-ϑ maximiser off F_G, at order s².
  - Witness that face-restricted support functions do not tensorise: max x₀₀ over F_{C₇⊠C₇} = 0.5928 (Seat A),
    against (ϑ/7)² = 0.2246 for products of C₇'s single-point face.
- **(★z):** Z_{G⊠H} is the nonnegative part of an affine hull containing aff(Z_G ⊗ Z_H). It can hold
  correlated couplings, which beat product points on b*⊗b′* by the rearrangement inequality.
- **Expectation:** Φ_s is *strictly* supermultiplicative on pairs of genuine gadgets, at order s², and
  possibly J is strictly sub-Leibniz at first order. The door is then genuine.

### Conclusion of the finite-certificate line

If a finite certificate of Θ(C₇) = ϑ(C₇) exists at all, it must exploit one of:
- curvature of the theta body off its optimal face;
- correlated Galois-conjugate couplings,

on a right-hand product of two or more connected, non-Galois-proportional gadgets. Or it uses one of the two
arithmetic escapes (§13).

Testing this needs a gadget with exactly computable ϑ-face data. The 42-core's field is beyond quick tools.
This line has reached diminishing returns.

## 15. Back to Branch B: derivations from spectral paths, and the Galois-twisted Lovász candidate

### Theorem BD — Branch B ⇒ a monotone ϑ-derivation exists [PROVED, assuming the one-sided derivative is finite]

Suppose Θ(C₇) < ϑ(C₇), and pick a spectral point F₁ with F₁(C₇) < ϑ.

- Vrana's path F_t(G) = max_P ϑ(G,P)^{1−t}F₁(G,P)^t is a spectral point for every t ∈ [0,1] (Thm 34-T2.1).
- ln F_t(G) is a maximum of log-linear functions of t, so it is convex, and the right derivative D(G) at
  t = 0 exists in [−∞, ∞).
- D inherits additivity from F_t and the Leibniz rule from multiplicativity.
- If a ≤ b and ϑ(a) = ϑ(b), then F_t(a) ≤ F_t(b) with equality at t = 0, so D(a) ≤ D(b).
- D(C₇) = ϑ·ln(F₁(C₇)/ϑ) < 0, since on vertex-transitive graphs P is uniform.

**Corollary — first-order tight certificates prove Θ = ϑ.** Suppose a finite set of ϑ-tight relations has
linearised constraints D(a) ≤ D(b) that force D(C₇) ≥ 0 for every monotone ϑ-derivation, by Farkas on the
finitely many graphs involved. Then Θ(C₇) = ϑ(C₇).

**What this means for R7–R12.**
- Each of those theorems exhibits the Galois derivation (or affinity), consistent with *all* tight relations
  in its class. So none of those classes contains a first-order certificate.
- The remaining doors (§13–14) are therefore the only places a first-order *proof* of Θ(C₇) = ϑ(C₇) could
  live:
  - right-hand products of two or more non-proportional gadgets (theta-body curvature, correlated
    couplings);
  - inadmissible gadgets;
  - incompatible fields.
- That raises the stakes of the gadget-pair door. It could hold a proof of the answer, not just an exact
  identity.

**Prior art.** Stage 34 had "one-sided path with d log F(C₇) < 0 ⟺ Θ < ϑ". The derivation corollary is new
here. Stage 36 Thm 36-T1.4 used *arithmetic* Galois norms and was correctly retired: norms only give a
Liouville-type anti-approach bound, which is irrelevant at exponential scale. The use below is geometric.

### The Galois-twisted Lovász candidate F_c [candidate, not proved]

**Definition (VT graphs).** F_c(G) := ϑ(G)^{1−c}·σϑ(G)^c. This is the Galois curve of R8 and R10 at s = c,
which is the direction of S6-3.

**Meaning [VERIFIED numerically].**
- The Galois group of ℚ(cos 2π/7) acts on ℤ₇ by x ↦ 2x. It cyclically permutes C₇'s distance classes
  {±1} → {±2} → {±3}, mixing the edge class with the two non-edge classes. Those two non-edge classes are
  exactly the obstruction found by Seat B (B1′).
- The three conjugates of ϑ(C₇) are the Hoffman/Lovász ratio −nλ/(k − λ) at the three eigenvalues
  λ = 2cos(2πj/7):
  - j = 3 (λ_min) gives ϑ = 3.3177;
  - j = 2 gives r₂ = 1.2741;
  - j = 1 gives r₁ = −11.59.

**Properties.**
- F_c(C₇)·F_c(C̄₇) = 7, so it lies on the W32.3 boundary.
- Complement-asymmetric in the Haemers direction: lower than ϑ on C₇, higher than ϑ̄ on C̄₇.
- F_c(C₅) = √5 (passes G1); F_c(G₂₇) = 9.

**Consistency with every relation recorded in the repo:**

| Relation | Requires |
|---|---|
| C23 code | c ≤ 0.018693 (binding) |
| C̄₇ ≤ C₅ | c ≤ 0.0607 |
| χ̄_f(C̄₇) = 7/3 | c ≤ 0.105 |
| S6-1 squeezes with a ≤ 8 | weaker than C23 |

**If F_c extends to a spectral point for some c > 0, then Θ(C₇) ≤ ϑ^{1−c}r₂^c < ϑ.**

**No shortcut.** By Fritz Part I Thm 7.17 (extension of monotone homomorphisms from subsemirings) and
Strassen on ℕ[C₇], "F_c is spectral for some c > 0" is equivalent to a Galois-shaped exponential gap for
codes: α(C₇^{⊠k}) ≤ ϑᵏ(r₂/ϑ)^{ck} for all k. So F_c is a precise target. Its proof would need geometric
content, presumably from the distance-class mixing, because arithmetic alone is provably too weak.

## 16. Attacking F_c: three blocked routes, and the Galois-silence classification of odd cycles

### Why F_c's code bound has no shortcut [PROVED as stated]

1. **Not a PSD bound.**
   - Entrywise σ applied to the optimal Lovász certificate keeps its zero pattern and unit diagonal, but is
     indefinite.
   - B2.5 shows signed or indefinite certificates cost at least the real minrank, which is ≥ 3.5 on C₇.
   - Every ⊗-closed PSD family is already sealed at ϑ (handoff §3A).
   - So F_c cannot come from an SDP.
2. **Not Galois transfer of identities.**
   - A code's indicator is rational, so only *exact* K-linear identities it satisfies can be conjugated.
   - Near-optimality (|S| ≥ ϑᵏe^{−o(k)}) is not an algebraic condition.
   - Galois norms of ϑᵏ − |S| only give Liouville-type gaps; Stage 36's Thm 36-T1.4 reached the same
     conclusion.
3. **Not refutable by known capacities.** A spectral point must be ≥ Θ everywhere, so F_c would be refuted
   by any graph with known Θ = ϑ whose ϑ has a smaller positive conjugate. But every exactly known capacity
   is Galois-silent (next theorem). So nothing currently known refutes F_c.

**Conclusion.** "F_c is spectral for some c > 0" is exactly the code-bound question, with no shortcut in
either direction. A proof would need a mechanism that is neither PSD nor algebraic-identity based.

### Theorem R8′ — the Galois obstruction, for any graph [PROVED]

Let G be vertex-transitive. Suppose some real embedding σ of the field of ϑ-values of a vertex-transitive
family 𝒢₀ ∋ G is positive on all of them and satisfies 0 < σϑ(G) < ϑ(G). Then no finite set of relations in
ℕ[𝒢₀] certifies Θ(G) ≥ ϑ(G).

*Proof:* R8 verbatim, with G in place of C₇. The curve moves G down at rate d_G > 0.

**Definition.** G is *Galois-silent* if ϑ(G) has no real conjugate in (0, ϑ(G)). Examples:
- rational ϑ: Kneser graphs, perfect graphs, G₂₇;
- √q: C₅, Paley graphs. Every Shannon capacity currently determined exactly is of this kind, which is
  consistent with R8′.

### Corollary — Galois-silent odd cycles [PROVED; table verified for n ≤ 45]

**C_n (n odd) is Galois-silent iff n ∈ {3, 5, 9}.**

*Proof.*
- ϑ(C_n) = f(cos π/n), with f(c) = nc/(1+c) a Möbius map over ℚ that is increasing on (−1, 1).
- So the conjugates of ϑ(C_n) are f(cos kπ/n), for odd k coprime to n.
- They are positive iff cos(kπ/n) > 0, i.e. k < n/2, and they are smaller than ϑ iff k > 1.
- So C_n is obstructed iff some odd k with 1 < k < n/2 is coprime to n.
  - n = 7: k = 3 works.
  - n = 9: the only odd k below 4.5 is 3, and 3 | 9. Silent.
  - n ≥ 11: the odd primes ≤ n/2 have product greater than n, so one of them does not divide n.
  - n = 3, 5: no such k exists. ∎

**Consequence.** C₉ is the *only* odd cycle beyond C₅ for which a finite vertex-transitive certificate of
Θ = ϑ, of C₅'s kind, is not excluded by the Galois obstruction. C₇, C₁₁, C₁₃, C₁₅, … are all obstructed.

**Speculative dichotomy [CONJECTURE, no evidence beyond C₃ and C₅].** Θ(C_n) = ϑ(C_n) iff C_n is
Galois-silent, i.e. iff n ∈ {3, 5, 9}. This would make Θ(C₇) < ϑ(C₇), with the Galois-twisted family F_c as
the natural witness direction. It is falsifiable either way through C₉ and C₇. It is recorded as a target,
not a claim.

## 17. Testing the dichotomy on C₉: the arithmetic layer [PROVED; LP-verified]

- **Minimal polynomial.** m₉(y) = y³ + 27y² − 81y − 243.
  - Roots: ϑ(C₉) = 4.3600896, −1.8912448 and −29.468845.
  - The only positive root is ϑ, so C₉ is Galois-silent.
- **Normalised constants.** ρ̂₁ = −29.4688/ϑ = −6.75877; ρ̂₂ = −1.8912/ϑ = −0.43376; clique-cover rate
  λ₉ = χ̄_f(C₉)/ϑ = 4.5/ϑ = 1.032089.

**(a) The R7-type obstruction disappears for C₉.** The per-target share system is feasible with and without
the χ̄_f budget, for windows |e| ≤ 2, …, 10 (HiGHS):
- Σw_e = 1;
- Σw_e ρ̂ᵢ^e = 1 for i = 1, 2;
- Σw_e λ₉^e ≤ 1.

Calibration: C₅ is feasible, giving K̄₅ ≤ C₅². C₇ was infeasible (R7).

**(b) C₉ cannot close one-sidedly, unlike C₅ [PROVED].** If every part comes from a lower power (e < 0), then
|ρ̂₁^e| ≤ 1/6.759, so Σw_e ρ̂₁^e = 1 is impossible. The LP confirms it for e ∈ [−16, −1]. So every tight
relation in ℕ[C₉] needs a *compression*: a part from C₉^{⊠(j+e)} with e ≥ 2 even, packed into a C₉^{⊠j}
target.

**(c) Minimal pattern.** The offsets {−2, −1, +2} have shares (0.4261, 0.5504, 0.0235). They come from the
exact identity

  m₉(y)(y − 27) = y⁴ − 810y² + 1944y + 6561, i.e. ϑ² = ϑ⁴/810 + (12/5)ϑ + 81/10.

- The naive candidate C₉^{⊠4} ⊔ 1944·C₉ ⊔ K̄₆₅₆₁ ≤ 810·C₉^{⊠2} has polynomial m₉(x)(27 − x), which would
  prove Θ(C₉) = ϑ(C₉). It is **false**: per target, the pattern forces |S_{j+2}| = 9ʲ/10, which is never an
  integer.
- So any real certificate mixes patterns, including same-power parts (e = 0), to restore integrality.
- Part sizes must satisfy |S| ≥ ϑ̄₉^k with ϑ̄₉ = 9/ϑ = 2.0642. Together with the forced 9ʲ/10-type sizes, this
  needs j ≥ 3.
- So the smallest conceivable C₉ certificate compresses complement-core parts of C₉^{⊠5} (59,049 vertices)
  into C₉^{⊠3}.

**(d) Status of the dichotomy test.** At the arithmetic level the conjecture's prediction holds:
- C₉ escapes both obstructions that kill C₇.
- But C₉ is strictly harder than C₅, because it needs 2-dimensional compressions.

The combinatorial layer has not been run: actual cohomomorphisms of that size, with exact ϑ preservation of
the complement on each part. It is a search over 59,049-vertex objects with a non-convex ϑ constraint, and is
not attempted without explicit sign-off.

## 18. Scoping a C₉ certificate search

**Correction to §17(c).** The bound "j ≥ 3" applied only to the 3-offset minimal pattern. With 4-offset
supports, a C₉^{⊠2} target already admits integral fills.

**Smallest integral fill with a compression** (exact fraction arithmetic over supports of size ≤ 4, target
powers j ≤ 6). For target C₉^{⊠2}, the incoming parts are:

| Source power k | Vertices N_k |
|---|---|
| 0 (single vertices) | 6 |
| 1 (one whole C₉) | 9 |
| 3 | 63 |
| 4 | 27 |

- **Exact ϑ:** 6 + ϑ + 63ϑ³/9³ + 27ϑ⁴/9⁴ = 19.0104 = ϑ². Lead hand check.
- **Piece-size floors:** ⌈ϑ̄₉^k⌉ = 1, 3, 9, 19. All pass, and the compression ceilings pass too.
- **Clique-cover budget:** 6 + 9/2 + 63/8 + 27/16 = 20.06 ≤ 20.25. Very thin.

The smallest fills for higher target powers:

| Target | Support (power: vertices) |
|---|---|
| C₉^{⊠3} | 0: 13, 1: 108, 2: 67, 5: 69 |
| C₉^{⊠4} | 0: 114, 1: 479, 3: 65, 6: 615 |

**Stages of a real search:**
- **A. Global skeleton.** An exact integer program for the leftovers (666 vertices of the C₉³ copy, 6534 of the
  C₉⁴ copy) and the other targets' fills. Seconds to minutes.
- **B. The pieces.** This is the bottleneck.
  - The hard piece is a 27-vertex S ⊂ ℤ₉⁴ with ϑ(C̄₉^{*4}[S]) = ϑ̄₉⁴ = 18.15 *exactly*, equivalently
    ϑ(C₉^{⊠4}[S]) = 27(ϑ/9)⁴ = 1.4872. The 63-vertex piece of C₉^{⊠3} is the other.
  - The exact-ϑ condition is not CP-expressible, so it needs structured ansätze plus an SDP check per candidate.
  - Products are excluded: the minimal ϑ-core of C̄₉ has ≥ 4 vertices, since 3-vertex subsets give ϑ ≤ 2 < 2.064.
    So products have ≥ 256 vertices.
  - Cost: hours of development, minutes to hours of CPU per candidate family.
- **C. Packing.** CP-SAT on about 105 part-vertices into 81 target vertices, with cross-part non-confusability.
  Seconds to minutes once the pieces are fixed.

**Odds [lead judgement].** Unknown, and plausibly low. Nothing arithmetic rules it out, but the χ̄_f margin
(20.06 vs 20.25) leaves almost no room, so the pieces must be extremely efficient.
