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
